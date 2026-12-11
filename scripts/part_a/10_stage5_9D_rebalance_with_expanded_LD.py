#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA | Part A | Stage 5.9D | 2026-11-05

Rebalance existing 987 x 8 candidate/control matched pairs after expanded
503-sample EUR high-LD analysis. Python 3 standard library only.

Corrects duplicate LD *components* in the old provisional panel, then
attempts chromosome balancing via same-chromosome expanded options, with
remaining options from the earlier 1-Mb-screened pool if necessary.

This is a heuristic, *not* a guarantee of optimal genomic balancing or full
matched LD-density. No GDU-EUR allele-frequency difference used to select SNPs.
Does not edit old results or run statistical inference.
"""
from __future__ import annotations
from collections import Counter, defaultdict
from pathlib import Path
import csv, json, hashlib, math

HERE = Path(__file__).resolve().parent
BASE = HERE / 'STAGE5_MATCHED_BACKGROUND_RESULTS'
OUT = BASE / 'STAGE5_9D_EXPANDED_MATCHING'
OUT.mkdir(parents=True, exist_ok=True)


def locate(name, dirs):
    for folder in dirs:
        path = folder/name
        if path.is_file(): return path
    raise FileNotFoundError(f'Required upstream file missing: {name} (looked in {dirs})')


def rows(path):
    with path.open('r', encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def save_rows(path, data, fields):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(data)


def make_key(chrom, pos, ref, alt):
    return f'{str(chrom).removeprefix("chr")}:{int(pos)}:{str(ref).upper()}:{str(alt).upper()}'


def sha256(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024), b''):
            h.update(b)
    return h.hexdigest()


def run():
    paths = {
        'old_panel':locate('matched_background_chromosome_improved_provisional.tsv',
                           [BASE/'STAGE5_7_CHROMOSOME_BALANCE', HERE]),
        'targets':locate('step5_candidate_matching_targets.tsv',[BASE,HERE]),
        'ld_sites':locate('step5_9C_EUR_LD_sites_expanded.tsv',
                          [BASE/'STAGE5_9C_EXPANDED_EUR_LD',HERE]),
        'ld_pairs':locate('step5_9C_EUR_high_LD_pairs_expanded.tsv',
                          [BASE/'STAGE5_9C_EXPANDED_EUR_LD',HERE]),
        'samechrom':locate('step5_9_samechrom_options_fullpool.tsv',
                           [BASE/'STAGE5_9_CHROM_EXPANSION',HERE]),
        'oldoptions':locate('step5_4_control_options_after_1Mb.tsv',[BASE,HERE]),
        'gdu':locate('step5_GDU_background_pool_preEUR.tsv',[BASE,HERE]),
        'eur':locate('step5_EUR_background_sites_preQC.tsv',[BASE,HERE]),
    }
    print('Reading expanded EUR LD components ...')
    ld={r['SITE_KEY']:r for r in rows(paths['ld_sites'])}
    assert len(ld)==36250, f'Expected 36,250 LD-characterized sites; got {len(ld)}'
    cand={r['rsID']:r for r in rows(paths['targets']) if r['LD_representative']=='YES'}
    assert len(cand)==987
    old=list(rows(paths['old_panel']))
    fields=list(old[0]); assert len(old)==7896
    slots={}
    for row in old:
        slot=(row['candidate_rsID'],int(row['control_option']))
        if slot in slots or slot[0] not in cand:raise ValueError('Duplicate/unknown candidate slot')
        slots[slot]=dict(row)
    assert len(slots)==7896
    for rid in cand:
        assert sum(slot[0]==rid for slot in slots)==8, f'Missing controls for {rid}'

    selected_candidates={r['candidate_SITE_KEY'] for r in old}
    candidate_components={ld[k]['EUR_LOCAL_LD_COMPONENT_ID'] for k in selected_candidates}
    assert len(selected_candidates)==987 and len(candidate_components)==987
    for row in slots.values():
        assert row['control_SITE_KEY'] in ld
        row['control_LD_component_id']=ld[row['control_SITE_KEY']]['EUR_LOCAL_LD_COMPONENT_ID']

    gdu={make_key(r['CHROM'],r['POS_GRCh38'],r['REF'],r['ALT']):r for r in rows(paths['gdu'])}
    eur={}
    for r in rows(paths['eur']):
        a=r['ALLELES'].upper().split(',')
        if len(a)!=2 or any(len(x)!=1 or x not in 'ACGT' for x in a): continue
        k=make_key(r['CHROM'],r['POS'],a[0],a[1]);
        if k in eur:raise ValueError('Duplicate EUR reference site '+k)
        eur[k]=r

    before_counts=Counter(str(r['control_CHROM']) for r in slots.values())
    target_counts={str(i):8*sum(str(r['CHROM'])==str(i) for r in cand.values()) for i in range(1,23)}
    control_count=Counter(r['control_LD_component_id'] for r in slots.values())
    double_before={k:v for k,v in control_count.items() if v>1}
    if sum(control_count.values())!=7896:raise AssertionError('LD count failure')
    assert not (set(control_count)&candidate_components), 'Old control shares candidate LD component'

    print('Indexing candidate-control matching options ...')
    # candidate -> LD_component -> best option (includes same-chromosome expansion).
    opts=defaultdict(dict)
    def addopt(r, same):
        rid=r['candidate_rsID']
        if rid not in cand: return
        if not same and r.get('candidate_LD_representative') != 'YES':return
        k = r['control_SITE_KEY'] if same else make_key(r['control_CHROM'],r['control_POS_GRCh38'],r['control_REF'],r['control_ALT'])
        if k not in ld or k not in gdu or k not in eur:raise ValueError('Missing exact option in input tables: '+k)
        if ld[k]['TYPE']!='CONTROL':raise ValueError('Non-control option '+k)
        comp=ld[k]['EUR_LOCAL_LD_COMPONENT_ID']
        if comp in candidate_components:return
        if r['control_GDU_ANN_context']!=cand[rid]['GDU_ANN_context']:raise ValueError('Mismatched genomic context')
        maf=float(r['control_EUR_MAF']); target_maf=float(cand[rid]['EUR_MAF_preliminary'])
        maf_diff=abs(maf-target_maf)
        if maf_diff>0.00500001:raise ValueError('MAF caliper exceeded: '+rid+' '+k)
        if int(r['distance_to_nearest_candidate_bp' if same else 'distance_to_nearest_mapped_candidate_bp'])<=1000000:
            raise ValueError('1 Mb distance rule failed: '+k)
        if int(r['control_EUR_n_called' if same else 'control_EUR_N_CALLED'])<478:raise ValueError('EUR call rate failure')
        if int(r['control_GDU_n_called_DP10_GQ20' if same else 'control_GDU_N_CALLED_after_DP_GQ'])<93:
            raise ValueError('GDU call rate failure')
        site_ch=k.split(':')[0]
        if same and str(cand[rid]['CHROM'])!=site_ch:raise ValueError('False same-chromosome option')
        # Preference is close MAF, high GDU callability, tie break site key.
        score=(round(maf_diff,12), -int(gdu[k]['GDU_n_called_DP10_GQ20']), k)
        oldopt=opts[rid].get(comp)
        if oldopt is None or score<oldopt[0]:
            opts[rid][comp]=(score,k,site_ch,maf_diff)
    for row in rows(paths['oldoptions']):addopt(row,False)
    for row in rows(paths['samechrom']):addopt(row,True)
    assert len(opts)==987, f'Missing candidate options: {987-len(opts)}'

    # Sort eligible options for each target chromosome, prioritizing matching
    # the candidate's own chromosome. Do not use outcome (GDU-EUR delta AF).
    same_by_chr=defaultdict(list)
    global_by_chr=defaultdict(list)
    for rid,components in opts.items():
        for comp,(score,k,chr_,maf_diff) in components.items():
            x=(score,rid,comp,k)
            global_by_chr[chr_].append(x)
            if chr_ == str(cand[rid]['CHROM']): same_by_chr[chr_].append(x)
    for arr in (same_by_chr,global_by_chr):
        for chromosome in arr:arr[chromosome].sort(key=lambda x:(x[0],x[1],x[3]))

    by_candidate=defaultdict(list)
    for slot in slots:by_candidate[slot[0]].append(slot)
    chrom_counts=Counter(str(r['control_CHROM']) for r in slots.values())

    def build_row(oldrow,rid,comp,k):
        gg=gdu[k]; ee=eur[k]; site=ld[k]
        ch,p,ref,alt=k.split(':')
        af=float(ee['EUR_ALT_AF'])
        control_maf=min(af,1-af)
        target_maf=float(cand[rid]['EUR_MAF_preliminary'])
        dist_key=(rid,comp)
        # Retrieve the exact source distance from old/expanded option rows later;
        # nearest candidate distance is recomputed from the pre-screened source
        # option record and stored in option_distance below.
        distance=option_distance[dist_key]
        new=dict(oldrow)
        new.update({
            'control_SITE_KEY':k,
            'control_LD_component_id':comp,
            'control_EUR_high_LD_neighbors_in_selected_31259_sites':site['EUR_HIGH_LD_NEIGHBOR_COUNT'],
            'control_CHROM':ch,'control_POS_GRCh38':p,
            'control_REF':ref,'control_ALT':alt,
            'control_GDU_ANN_context':gg['GDU_ANN_context'],
            'control_EUR_MAF':f'{control_maf:.9f}',
            'control_EUR_ALT_AF':f'{af:.9f}',
            'control_EUR_ALT_AC':ee['EUR_ALT_AC'],
            'control_EUR_AN':ee['EUR_AN'],
            'control_EUR_n_called':ee['EUR_N_CALLED'],
            'control_GDU_ALT_AC_after_DP_GQ':gg['GDU_ALT_AC_DP10_GQ20'],
            'control_GDU_AN_after_DP_GQ':gg['GDU_AN_DP10_GQ20'],
            'control_GDU_ALT_AF_after_DP_GQ':f'{int(gg["GDU_ALT_AC_DP10_GQ20"])/int(gg["GDU_AN_DP10_GQ20"]):.9f}',
            'control_GDU_n_called_after_DP_GQ':gg['GDU_n_called_DP10_GQ20'],
            'abs_EUR_MAF_difference':f'{abs(control_maf-target_maf):.9f}',
            'distance_to_nearest_candidate_bp':str(distance),
            'matching_status':'PROVISIONAL_EXPANDED_LD_SAFE_CHR_REBALANCED_NOT_LD_DENSITY_MATCHED',
        })
        return new

    # Option-specific distances, needed for correct provenance in output.
    option_distance={}
    for same, pth in ((False, paths['oldoptions']),(True, paths['samechrom'])):
        for r in rows(pth):
            rid=r['candidate_rsID']
            if rid not in opts: continue
            k=r['control_SITE_KEY'] if same else make_key(r['control_CHROM'],r['control_POS_GRCh38'],r['control_REF'],r['control_ALT'])
            if k not in ld: continue
            comp=ld[k]['EUR_LOCAL_LD_COMPONENT_ID']
            chosen=opts[rid].get(comp)
            if chosen and chosen[1]==k:
                option_distance[(rid,comp)]=int(r['distance_to_nearest_candidate_bp' if same else 'distance_to_nearest_mapped_candidate_bp'])
    assert sum(len(x) for x in opts.values())==len(option_distance), 'Missing selected-option distance'

    changed_log=[]
    def replace(slot,comp,k,reason):
        old=slots[slot]
        old_comp=old['control_LD_component_id']; old_ch=str(old['control_CHROM'])
        if comp in control_count or comp in candidate_components:return False
        new=build_row(old,slot[0],comp,k)
        chrom_counts[old_ch]-=1;chrom_counts[str(new['control_CHROM'])]+=1
        control_count[old_comp]-=1
        if control_count[old_comp]==0:del control_count[old_comp]
        control_count[comp]+=1
        slots[slot]=new
        changed_log.append({'reason':reason,'candidate_rsID':slot[0],
            'control_option':slot[1],'old_key':old['control_SITE_KEY'],
            'new_key':k,'old_chrom':old_ch,'new_chrom':new['control_CHROM'],
            'old_component':old_comp,'new_component':comp})
        return True

    # Repair duplicated old components first, choosing a replacement closest to
    # the candidate's own chromosome when possible. Avoid losing an option in
    # a chromosome already under-represented.
    for comp,count in sorted(double_before.items()):
        dup_slots=[s for s,r in slots.items() if r['control_LD_component_id']==comp]
        if len(dup_slots)<2:continue
        replacement_choices=[]
        for slot in dup_slots[1:] + dup_slots[:1]:
            rid=slot[0];old_ch=str(slots[slot]['control_CHROM'])
            for newcomp,(score,k,ch,_) in opts[rid].items():
                if newcomp in control_count or newcomp in candidate_components:continue
                old_surplus=chrom_counts[old_ch]-target_counts[old_ch]
                new_deficit=target_counts[ch]-chrom_counts[ch]
                delta=((-1 if old_surplus>0 else 0)+(1 if new_deficit>0 else 0))
                replacement_choices.append((-delta, ch!=str(cand[rid]['CHROM']),score,
                                             slot,newcomp,k))
        if not replacement_choices:raise ValueError('Cannot repair duplicated LD component '+str(comp))
        _,_,_,slot,newcomp,k=min(replacement_choices)
        assert replace(slot,newcomp,k,'FIX_DUPLICATE_EXPANDED_LD_COMPONENT')
    if any(v!=1 for v in control_count.values()):raise AssertionError('Duplicated LD components remained after repair')

    # Greedily reduce deviation by swapping controls on oversupplied
    # chromosomes for available controls on undersupplied chromosomes.
    # Phase 1 tries expanded *same-chromosome* alternatives, then phase 2
    # the earlier cross-chromosome screened pool.
    for phase,arr in [('SAME_CHROM_EXPANDED',same_by_chr),
                      ('OLD_POOL_ANY_CHROM',global_by_chr)]:
        for _round in range(5):
            changed=0
            deficits=sorted((ch for ch in target_counts if chrom_counts[ch]<target_counts[ch]),
                            key=lambda ch:(target_counts[ch]-chrom_counts[ch],int(ch)),reverse=True)
            if not deficits:break
            for ch in deficits:
                options=arr.get(ch,[])
                for score,rid,comp,k in options:
                    if chrom_counts[ch]>=target_counts[ch]:break
                    if comp in control_count:continue
                    available=[]
                    for slot in by_candidate[rid]:
                        old=slots[slot]
                        old_chr=str(old['control_CHROM'])
                        surplus=chrom_counts[old_chr]-target_counts[old_chr]
                        if surplus>0:
                            available.append((-surplus,float(old['abs_EUR_MAF_difference']),slot))
                    if not available:continue
                    _,_,slot=min(available)
                    if replace(slot,comp,k,phase):changed+=1
            if not changed:break

    final=[slots[slot] for slot in sorted(slots)]
    assert len(final)==7896 and len(control_count)==7896
    finalkeys={r['control_SITE_KEY'] for r in final}
    if len(finalkeys)!=7896:raise AssertionError('Duplicate control sites')
    if candidate_components.intersection(control_count):raise AssertionError('LD component shared between candidate and control')
    for r in final:
        key=r['control_SITE_KEY']; cid=r['candidate_rsID']
        if ld[key]['EUR_LOCAL_LD_COMPONENT_ID']!=r['control_LD_component_id']:
            raise AssertionError('LD component mismatch')
        if r['candidate_GDU_ANN_context']!=r['control_GDU_ANN_context']:raise AssertionError('Genomic context mismatch')
        if abs(float(r['candidate_EUR_MAF'])-float(r['control_EUR_MAF']))>0.00500001:raise AssertionError('MAF mismatch')
        if int(r['distance_to_nearest_candidate_bp'])<=1000000:raise AssertionError('Candidate distance mismatch')
        if int(r['control_GDU_n_called_after_DP_GQ'])<93 or int(r['control_EUR_n_called'])<478:raise AssertionError('Call-rate mismatch')
    selectedkeys=finalkeys | selected_candidates
    direct_ld_conflicts=[]
    for p in rows(paths['ld_pairs']):
        if p['SITE1_KEY'] in selectedkeys and p['SITE2_KEY'] in selectedkeys:
            direct_ld_conflicts.append(p)
    if direct_ld_conflicts:raise AssertionError('Direct high-LD pair(s) in selected panel!')

    # LD-neighbor counts must refer to the newly expanded graph, not the old 31,259-site graph.
    old_ld_field='control_EUR_high_LD_neighbors_in_selected_31259_sites'
    new_ld_field='control_EUR_high_LD_neighbors_in_expanded_36250_sites'
    if old_ld_field not in fields:raise AssertionError('Missing old LD neighbor column')
    fields=[new_ld_field if col==old_ld_field else col for col in fields]
    for row in final:
        row.pop(old_ld_field,None)
        row[new_ld_field]=ld[row['control_SITE_KEY']]['EUR_HIGH_LD_NEIGHBOR_COUNT']
    finalpath=OUT/'matched_background_expanded_provisional.tsv'
    save_rows(finalpath,final,fields)
    save_rows(OUT/'step5_9D_swap_log.tsv',changed_log,
              ['reason','candidate_rsID','control_option','old_key','new_key',
               'old_chrom','new_chrom','old_component','new_component'])
    chromrows=[]
    for ch in range(1,23):
        ch=str(ch)
        n_c=target_counts[ch]//8
        chromrows.append({'CHROM':ch,'candidate_count':n_c,
            'candidate_pct':round(100*n_c/987,6),
            'control_count_before':before_counts[ch],
            'control_pct_before':round(100*before_counts[ch]/7896,6),
            'control_count_after':chrom_counts[ch],
            'control_pct_after':round(100*chrom_counts[ch]/7896,6),
            'control_minus_candidate_pp_after':round(100*(chrom_counts[ch]-target_counts[ch])/7896,6)})
    save_rows(OUT/'step5_9D_chromosome_balance.tsv',chromrows,list(chromrows[0]))
    summary={
        'stage':'5.9D_EXPANDED_LD_SAFE_HEURISTIC_CHROMOSOME_MATCHING_PROVISIONAL',
        'selected_candidate_LD_representatives':len(selected_candidates),
        'selected_control_rows':len(final),'controls_per_candidate':8,
        'unique_control_sites':len(finalkeys),
        'unique_control_expanded_LD_components':len(control_count),
        'candidate_control_component_overlap':len(candidate_components.intersection(control_count)),
        'old_repeated_LD_components_repaired':sum(v-1 for v in double_before.values()),
        'new_direct_high_LD_pairs_in_selected_panel':len(direct_ld_conflicts),
        'swaps_total':len(changed_log),
        'swaps_by_reason':dict(Counter(x['reason'] for x in changed_log)),
        'maximum_chromosome_gap_pp_before':round(max(abs(before_counts[ch]-target_counts[ch]) for ch in target_counts)*100/7896,6),
        'maximum_chromosome_gap_pp_after':round(max(abs(chrom_counts[ch]-target_counts[ch]) for ch in target_counts)*100/7896,6),
        'chromosome_L1_count_imbalance_before':sum(abs(before_counts[ch]-target_counts[ch]) for ch in target_counts),
        'chromosome_L1_count_imbalance_after':sum(abs(chrom_counts[ch]-target_counts[ch]) for ch in target_counts),
        'pair_same_chromosome_after':sum(r['candidate_SITE_KEY'].split(':')[0]==str(r['control_CHROM']) for r in final),
        'max_abs_EUR_MAF_difference':max(abs(float(r['candidate_EUR_MAF'])-float(r['control_EUR_MAF'])) for r in final),
        'no_outcome_based_matching':True,
        'input_SHA256':{k:sha256(p) for k,p in paths.items()},
        'limitations':[
          'Matching is heuristic, NOT mathematically proven globally optimal.',
          'LD graph is computed only on the 36,250 ascertained EUR SNPs, not uniformly dense genome-wide LD scores.',
          'Chromosome matching per candidate/control pair remains incomplete.',
          'EUR DP/GQ and site FILTER/QUAL are not available; GDU and EUR callability differ.',
          'Do not treat LD components from sparse selected-marker graph as a genome-wide LD independence guarantee.',
          'The data include GDU-ascertained variants; variant ascertainment limits population comparison.',
          'Not yet a formal hypothesis test. No p-value is computed here.'
        ],
        'status':'PASS_INTERNAL_CHECKS_PROVISIONAL_PENDING_FINAL_METHODS_DECISION'
    }
    (OUT/'step5_9D_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print('\n=== STAGE 5.9D EXPANDED MATCHING COMPLETE ===')
    for k,v in summary.items():
        if k in ('input_SHA256','limitations'):continue
        print(f'{k}: {v}')
    print('Outputs:',OUT)
    print('Caution: internal LD constraints PASS; this is not LD-score-matched or fully callability-matched background.')

if __name__=='__main__':run()
