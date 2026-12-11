#!/usr/bin/env python3
"""DIPLOMA / Part A / Stage 5.7 (provisional): improve global chromosome balance.

Inputs: previous Stage 5.4, 5.5B, 5.6 files in the existing program folder.
Does not select controls using GDU-EUR frequency differences.
Does not establish full matched genomic background, long-range LD independence,
LD-density equivalence or cross-platform callability equivalence.

Method: deterministic local swaps of already assigned controls for unused EUR LD
components. A swap is accepted only when it transfers a control from a
chromosome over-represented relative to the candidate panel to one that is
under-represented, while preserving eight controls/candidate, matching context,
EUR-MAF caliper, GDU/EUR genotype call rates and the original 1Mb exclusion.
This is a heuristic, NOT proof of a globally optimal matching.
"""
from __future__ import annotations
import collections
import csv
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent
SRC=HERE/'STAGE5_MATCHED_BACKGROUND_RESULTS'
PREV=SRC/'STAGE5_6_MATCHING_RESULTS'
OUT=SRC/'STAGE5_7_CHROMOSOME_BALANCE'
OUT.mkdir(parents=True, exist_ok=True)

def read(name, dirs=(SRC,)):
    for d in dirs:
        p=d/name
        if p.is_file():
            with p.open('r', encoding='utf-8-sig', newline='') as f:
                return list(csv.DictReader(f, delimiter='\t'))
    raise FileNotFoundError(f'Missing {name}; looked in {dirs}')

def write(path, rows, fields):
    with path.open('w', encoding='utf-8', newline='') as f:
        w=csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(rows)

def key(chrom,pos,ref,alt):
    return f'{str(chrom).removeprefix("chr")}:{int(pos)}:{ref}:{alt}'

def chrom_numbers(cand, selected):
    needed=collections.Counter(str(r['CHROM']) for r in cand if r['LD_representative']=='YES')
    target={str(c):8*needed[str(c)] for c in range(1,23)}
    actual=collections.Counter(str(row['control_CHROM']) for row in selected)
    return target,actual

def max_dev(target,actual):
    total=sum(target.values())
    return max(100*abs(actual[str(c)]-target[str(c)])/total for c in range(1,23))

def svg_comparison(path, balance):
    w,h=1140,540; L,R,T,B=80,35,80,125
    pw,ph=w-L-R,h-T-B
    vmax=max(max(float(r[k]) for r in balance) for k in ('candidate_pct','before_pct','after_pct'))*1.12
    arr=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
         '<rect width="100%" height="100%" fill="white"/>',
         '<text x="80" y="40" font-size="24" font-family="Arial" font-weight="bold">Chromosome balance: candidate vs controls</text>',
         '<text x="80" y="63" font-size="14" font-family="Arial" fill="#555">Provisional heuristic; percentages of variant sites</text>',
         f'<path d="M{L},{T}V{T+ph}H{L+pw}" stroke="#444" fill="none"/>']
    bar_step=pw/22
    colors=['#546e7a','#d98246','#3f8e78']
    for i,r in enumerate(balance):
        for j,col in enumerate(('candidate_pct','before_pct','after_pct')):
            val=float(r[col]); hh=ph*val/vmax
            x=L+i*bar_step+4+j*(bar_step-8)/3
            y=T+ph-hh
            arr.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{(bar_step-8)/3-1:.1f}" height="{hh:.1f}" fill="{colors[j]}"/>')
        arr.append(f'<text x="{L+(i+.5)*bar_step:.1f}" y="{T+ph+23}" font-size="12" font-family="Arial" text-anchor="middle">{r["CHROM"]}</text>')
    for j,lab in enumerate(('Candidate','Controls before','Controls after')):
        x=340+j*235
        arr.append(f'<rect x="{x}" y="{h-55}" width="14" height="14" fill="{colors[j]}"/>')
        arr.append(f'<text x="{x+21}" y="{h-43}" font-size="14" font-family="Arial">{lab}</text>')
    arr.append('</svg>')
    path.write_text('\n'.join(arr),encoding='utf-8')

def main():
    selected=read('matched_background_provisional.tsv',(PREV,))
    opts=read('step5_4_control_options_after_1Mb.tsv')
    candidates=read('step5_candidate_matching_targets.tsv')
    ld=read('step5_5B_EUR_LD_sites.tsv')
    pairs=read('step5_5B_EUR_high_LD_pairs.tsv')
    gdu=read('step5_GDU_background_pool_preEUR.tsv')
    eur=read('step5_EUR_background_sites_preQC.tsv')
    if len(selected)!=7896 or len({r['candidate_rsID'] for r in selected})!=987:
        raise ValueError('Unexpected preliminary matching size. Do not continue.')
    target,initial=chrom_numbers(candidates,selected)
    if sum(target.values())!=7896: raise ValueError('Wrong candidate chromosome totals')
    lds={r['SITE_KEY']:r for r in ld if r['TYPE']=='CONTROL'}
    genpool={key(r['CHROM'],r['POS_GRCh38'],r['REF'],r['ALT']):r for r in gdu}
    eurpool={}
    for r in eur:
        a=r['ALLELES'].split(',')
        if len(a)!=2 or any(len(x)!=1 or x not in 'ACGT' for x in a):continue
        k=key(r['CHROM'],r['POS'],a[0],a[1])
        if k in eurpool: raise ValueError(f'Duplicate EUR locus {k}')
        eurpool[k]=r
    selected_by_slot={}
    comps=set()
    for r in selected:
        slot=(r['candidate_rsID'],int(r['control_option']))
        comp=int(r['control_LD_component_id'])
        if slot in selected_by_slot or comp in comps: raise ValueError('Duplicate slot or LD component in baseline')
        selected_by_slot[slot]=dict(r)
        comps.add(comp)
    num_by_chr=collections.Counter(r['control_CHROM'] for r in selected)

    # Best option for each candidate x independent EUR local LD component.
    one_per_component=collections.defaultdict(dict)
    for r in opts:
        rid=r['candidate_rsID']
        if r['candidate_LD_representative']!='YES':continue
        k=key(r['control_CHROM'],r['control_POS_GRCh38'],r['control_REF'],r['control_ALT'])
        if k not in lds or k not in genpool or k not in eurpool:continue
        comp=int(lds[k]['EUR_LOCAL_LD_COMPONENT_ID'])
        if float(r['abs_EUR_MAF_difference'])>0.00500000001: continue
        if int(r['distance_to_nearest_mapped_candidate_bp'])<=1000000: continue
        if int(r['control_GDU_N_CALLED_after_DP_GQ'])<93 or int(r['control_EUR_N_CALLED'])<478:continue
        score=(float(r['abs_EUR_MAF_difference']),-int(r['control_GDU_N_CALLED_after_DP_GQ']),k)
        old=one_per_component[rid].get(comp)
        if old is None or score<old[0]:one_per_component[rid][comp]=(score,r,k)
    options_chr=collections.defaultdict(list)
    same_chr_have=set()
    candchr={r['rsID']:str(r['CHROM']) for r in candidates}
    for rid,by_component in one_per_component.items():
        for comp,(score,r,k) in by_component.items():
            ch=str(r['control_CHROM'])
            if ch==candchr[rid]:same_chr_have.add(rid)
            options_chr[ch].append((rid,comp,r,k,score))
    for chr_,items in options_chr.items():items.sort(key=lambda x:(x[4],x[0]))
    counts_before=dict(num_by_chr)
    changed=0
    for round_num in range(5):
        round_changed=0
        deficits=sorted([ch for ch in target if num_by_chr[ch]<target[ch]],
                        key=lambda ch:target[ch]-num_by_chr[ch],reverse=True)
        for deficit_chrom in deficits:
            for rid,comp,opt,k,score in options_chr[deficit_chrom]:
                if num_by_chr[deficit_chrom]>=target[deficit_chrom]:break
                if comp in comps: continue
                available=[(slot,row) for slot,row in selected_by_slot.items()
                           if slot[0]==rid and num_by_chr[str(row['control_CHROM'])]>target[str(row['control_CHROM'])]]
                if not available:continue
                slot,old=max(available,key=lambda x:(num_by_chr[str(x[1]['control_CHROM'])]-target[str(x[1]['control_CHROM'])],
                                                      float(x[1]['abs_EUR_MAF_difference'])-score[0]))
                oldcomp=int(old['control_LD_component_id'])
                if oldcomp not in comps:raise ValueError('Invalid old component')
                source=str(old['control_CHROM'])
                new=dict(old)
                gg=genpool[k]; ee=eurpool[k]; ll=lds[k]
                new.update({
                    'control_SITE_KEY':k,
                    'control_LD_component_id':str(comp),
                    'control_EUR_high_LD_neighbors_in_selected_31259_sites':ll['EUR_HIGH_LD_NEIGHBOR_COUNT'],
                    'control_CHROM':opt['control_CHROM'],
                    'control_POS_GRCh38':opt['control_POS_GRCh38'],
                    'control_REF':opt['control_REF'],'control_ALT':opt['control_ALT'],
                    'control_GDU_ANN_context':opt['control_GDU_ANN_context'],
                    'control_EUR_MAF':f"{float(opt['control_EUR_MAF']):.9f}",
                    'control_EUR_ALT_AF':f"{float(ee['EUR_ALT_AF']):.9f}",
                    'control_EUR_ALT_AC':ee['EUR_ALT_AC'],'control_EUR_AN':ee['EUR_AN'],
                    'control_EUR_n_called':ee['EUR_N_CALLED'],
                    'control_GDU_ALT_AC_after_DP_GQ':gg['GDU_ALT_AC_DP10_GQ20'],
                    'control_GDU_AN_after_DP_GQ':gg['GDU_AN_DP10_GQ20'],
                    'control_GDU_ALT_AF_after_DP_GQ':f"{int(gg['GDU_ALT_AC_DP10_GQ20'])/int(gg['GDU_AN_DP10_GQ20']):.9f}",
                    'control_GDU_n_called_after_DP_GQ':gg['GDU_n_called_DP10_GQ20'],
                    'abs_EUR_MAF_difference':f"{float(opt['abs_EUR_MAF_difference']):.9f}",
                    'distance_to_nearest_candidate_bp':opt['distance_to_nearest_mapped_candidate_bp'],
                    'matching_status':'PROVISIONAL_IMPROVED_GLOBAL_CHR_BALANCE_NOT_FINAL_LD_DENSITY'
                })
                selected_by_slot[slot]=new
                comps.remove(oldcomp); comps.add(comp)
                num_by_chr[source]-=1;num_by_chr[deficit_chrom]+=1
                changed+=1;round_changed+=1
        if round_changed==0:break

    result=[selected_by_slot[slot] for slot in sorted(selected_by_slot)]
    assert len(result)==7896 and len(set(r['control_SITE_KEY'] for r in result))==7896
    assert len(set(r['control_LD_component_id'] for r in result))==7896
    assert len(comps)==7896
    assert {r['candidate_rsID'] for r in result}=={r['candidate_rsID'] for r in selected}
    n_per=collections.Counter(r['candidate_rsID'] for r in result)
    assert set(n_per.values())=={8}
    assert all(float(r['abs_EUR_MAF_difference'])<=0.005000001 for r in result)
    assert all(int(r['distance_to_nearest_candidate_bp'])>1000000 for r in result)
    assert all(int(r['control_EUR_n_called'])>=478 and int(r['control_GDU_n_called_after_DP_GQ'])>=93 for r in result)
    assert all(r['candidate_GDU_ANN_context']==r['control_GDU_ANN_context'] for r in result)
    chosen={r['control_SITE_KEY'] for r in result}
    candidate_keys={r['SITE_KEY'] for r in ld if r['TYPE']=='CANDIDATE'}
    bad=[]
    for r in pairs:
        a,b=r['SITE1_KEY'],r['SITE2_KEY']
        if (a in chosen and (b in chosen or b in candidate_keys)) or (b in chosen and (a in chosen or a in candidate_keys)):
            bad.append((a,b))
    if bad:raise ValueError(f'Unexpected selected high-LD pairs: {bad[:3]}')

    balance=[]
    for c in range(1,23):
        ch=str(c)
        balance.append({
            'CHROM':ch, 'candidate_count':target[ch]//8,
            'candidate_pct':f'{100*target[ch]/7896:.4f}',
            'control_count_before':counts_before[ch],
            'before_pct':f'{100*counts_before[ch]/7896:.4f}',
            'control_count_after':num_by_chr[ch],
            'after_pct':f'{100*num_by_chr[ch]/7896:.4f}',
            'after_minus_candidate_pp':f'{100*(num_by_chr[ch]-target[ch])/7896:.4f}',
            'pool_supply_at_available_options':len({x[3] for x in options_chr[ch]}),
        })
    max_before=max_dev(target,counts_before)
    max_after=max_dev(target,num_by_chr)
    if max_after>max_before+1e-9:raise ValueError('Chromosome balance got worse')
    summary={
        'stage':'5.7_PROVISIONAL_GLOBAL_CHROMOSOME_REBALANCING_NOT_FINAL_MATCHED_BACKGROUND',
        'candidate_LD_representatives':987,
        'controls_per_candidate':8,
        'control_rows':7896,
        'control_swaps':changed,
        'max_absolute_chromosome_percentage_point_difference_before':round(max_before,4),
        'max_absolute_chromosome_percentage_point_difference_after':round(max_after,4),
        'L1_chromosome_count_imbalance_before':sum(abs(counts_before[str(c)]-target[str(c)]) for c in range(1,23)),
        'L1_chromosome_count_imbalance_after':sum(abs(num_by_chr[str(c)]-target[str(c)]) for c in range(1,23)),
        'candidates_with_any_same_chrom_control_among_CAPPED_options':len(same_chr_have),
        'candidates_without_same_chrom_control_among_CAPPED_options':987-len(same_chr_have),
        'max_MAF_pair_difference_after':max(float(r['abs_EUR_MAF_difference']) for r in result),
        'high_LD_pairs_selected_within_1Mb':len(bad),
        'uses_GDU_EUR_delta_AF_for_matching':False,
        'algorithm':'deterministic greedy swapping across chromosomes, preserves exact EUR MAF caliper/context/local high-LD component uniqueness; NOT globally optimal',
        'limitations':[
            'Chromosome balance cannot be exact with existing capped preLD option pool; some chromosome supplies are insufficient',
            'Neither per-pair chromosome matching nor comparable genome-wide LD density is established',
            'Local LD r2 >=0.8 within 1Mb is not a guarantee against long-range LD',
            'EUR GDS lacks per-genotype DP/GQ and site FILTER/QUAL; cross-platform callability remains uncertain',
            'Do not run matched-set significance test until final background is validated'
        ]
    }
    write(OUT/'matched_background_chromosome_improved_provisional.tsv',result,list(result[0]))
    write(OUT/'step5_7_chromosome_balance.tsv',balance,list(balance[0]))
    (OUT/'step5_7_summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    svg_comparison(OUT/'diagnostic_chromosome_balance_before_after.svg',balance)
    print('=== STAGE 5.7 GLOBAL CHROMOSOME REBALANCING (PROVISIONAL) ===')
    print('Candidates:',987,'Controls:',len(result),'Swaps:',changed)
    print('Max chromosome imbalance percentage points: %.4f -> %.4f'%(max_before,max_after))
    print('Selected high-LD pairs within 1Mb:',len(bad))
    print('Saved:',OUT)
    print('IMPORTANT: STAGE 5 IS NOT FINAL. LD density and technical comparability remain unresolved.')

if __name__=='__main__':main()
