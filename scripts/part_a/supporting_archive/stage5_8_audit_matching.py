#!/usr/bin/env python3
"""DIPLOMA Part A Stage 5.8: verify preliminary matched-background,
no use of GDU-vs-EUR frequency differences for selection, no hypothesis test.
Python 3 standard library only.
"""
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from html import escape

BASE = (Path(__file__).resolve().parent / 'STAGE5_MATCHED_BACKGROUND_RESULTS')
SRC = BASE / 'STAGE5_7_CHROMOSOME_BALANCE'
TABLE = SRC / 'matched_background_chromosome_improved_provisional.tsv'
CHROM = SRC / 'step5_7_chromosome_balance.tsv'
LD_PAIRS = BASE / 'step5_5B_EUR_high_LD_pairs.tsv'
LD_SITES = BASE / 'step5_5B_EUR_LD_sites.tsv'
OUT = SRC / 'STEP5_8_VALIDATION'


def read_tsv(path):
    if not path.exists():
        raise FileNotFoundError(f'Потрібний файл відсутній: {path}')
    with path.open(encoding='utf-8-sig', newline='') as fh:
        yield from csv.DictReader(fh, delimiter='\t')


def fnum(s):
    return float(s)


def svg_bar_chart(chrom_rows, outfile):
    W,H=1020,580
    left,top,bottom=66,58,475
    plot_h=bottom-top
    labels=[str(x['CHROM']) for x in chrom_rows]
    mx=max(max(fnum(r['candidate_pct']),fnum(r['after_pct'])) for r in chrom_rows)
    maxy=math.ceil(mx/2)*2+2
    rects=[]
    for t in range(0,int(maxy)+1,2):
        y=bottom-t/maxy*plot_h
        rects.append(f'<line x1="{left}" y1="{y:.1f}" x2="{W-30}" y2="{y:.1f}" stroke="#e2e8f0"/>')
        rects.append(f'<text x="{left-9}" y="{y+4:.1f}" text-anchor="end" font-size="11" fill="#475569">{t}</text>')
    dx=(W-left-36)/len(chrom_rows)
    for i,row in enumerate(chrom_rows):
        cand=fnum(row['candidate_pct']); ctrl=fnum(row['after_pct'])
        x=left+i*dx+dx*0.14
        wc=dx*0.32
        for j,(v,color) in enumerate(((cand,'#334155'),(ctrl,'#14b8a6'))):
            y=bottom-v/maxy*plot_h
            rects.append(f'<rect x="{x+j*wc:.1f}" y="{y:.1f}" width="{wc:.1f}" height="{bottom-y:.1f}" fill="{color}"/>')
        rects.append(f'<text x="{left+(i+.5)*dx:.1f}" y="{bottom+18}" text-anchor="middle" font-size="10">{escape(labels[i])}</text>')
    body='\n'.join(rects)
    content=f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}">
<rect width="100%" height="100%" fill="white"/>
<text x="{left}" y="26" font-size="19" font-weight="bold" fill="#0f172a">Хромосомний баланс: кандидати та контроль</text>
<text x="{left}" y="43" font-size="11" fill="#475569">Частка SNP, %; лише описова перевірка після етапу 5.7</text>
{body}
<text x="{W/2:.1f}" y="{H-62}" text-anchor="middle" font-size="12" fill="#334155">Хромосома</text>
<rect x="330" y="{H-41}" width="14" height="14" fill="#334155"/><text x="350" y="{H-29}" font-size="12">Кандидати</text>
<rect x="505" y="{H-41}" width="14" height="14" fill="#14b8a6"/><text x="525" y="{H-29}" font-size="12">Контролі</text>
</svg>'''
    outfile.write_text(content,encoding='utf-8')


def svg_maf_hist(diffs, outfile):
    W,H=920,440
    bins=[0]*10
    for x in diffs:
        bins[min(9,int(x/0.005*10))]+=1
    maxn=max(bins)
    bars=[]
    left,top,bottom=80,64,350
    bw=(W-left-44)/len(bins)
    for i,n in enumerate(bins):
        bh=n/maxn*(bottom-top)
        x=left+bw*i+5; y=bottom-bh
        bars.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{bw-10:.1f}" height="{bh:.1f}" fill="#0d9488"/>')
        bars.append(f'<text x="{x+(bw-10)/2:.1f}" y="{y-6:.1f}" text-anchor="middle" font-size="12">{n}</text>')
        bars.append(f'<text x="{x+(bw-10)/2:.1f}" y="{bottom+17:.1f}" text-anchor="middle" font-size="10">{i*0.0005:.4f}</text>')
    outfile.write_text(f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}">
<rect width="100%" height="100%" fill="white"/>
<text x="{left}" y="30" font-size="19" font-weight="bold">Різниця EUR MAF між кандидатом і контролем</text>
<text x="{left}" y="50" font-size="12" fill="#475569">Кількість зіставлених пар у кожному інтервалі шириною 0,0005</text>
{''.join(bars)}
<text x="{W/2:.1f}" y="{H-25}" text-anchor="middle" font-size="12">|EUR MAF кандидата − EUR MAF контролю| (ліва межа інтервалу)</text>
</svg>''',encoding='utf-8')


def run():
    OUT.mkdir(parents=True,exist_ok=True)
    candidate_count=Counter()
    controls=set(); components=set(); selected_sites=set(); cand_sites=set(); differences=[]
    errors=[]; same_chr=0; rows=0; context_counts=Counter()
    ctrl_mafs=[]; cand_maf_once={}
    for r in read_tsv(TABLE):
        rows+=1
        cid=r['candidate_rsID']; key=r['control_SITE_KEY']; cmp=r['control_LD_component_id']
        candidate_count[cid]+=1
        if key in controls: errors.append('Повторний контрольний SITE_KEY: '+key)
        if cmp in components: errors.append('Повторний контрольний LD-компонент: '+cmp)
        controls.add(key); components.add(cmp)
        cand_sites.add(r['candidate_SITE_KEY']); selected_sites.add(key)
        if r['candidate_GDU_ANN_context'] != r['control_GDU_ANN_context']:
            errors.append('Контекст не збігається для '+cid)
        delta=abs(fnum(r['candidate_EUR_MAF'])-fnum(r['control_EUR_MAF']))
        reported_delta=fnum(r['abs_EUR_MAF_difference'])
        if abs(delta-reported_delta)>0.000003:
            errors.append('Невідповідність збереженої MAF-різниці: '+cid)
        differences.append(reported_delta)
        if delta>0.00500001: errors.append('MAF caliper: '+cid)
        if fnum(r['distance_to_nearest_candidate_bp'])<=1000000: errors.append('Дистанція <=1 Mb: '+cid)
        if fnum(r['control_GDU_n_called_after_DP_GQ'])<0.95*97:
            errors.append('GDU call-rate < 95%: '+cid)
        if fnum(r['control_EUR_n_called'])<0.95*503:
            errors.append('EUR call-rate < 95%: '+cid)
        candchr=r['candidate_SITE_KEY'].split(':')[0]
        same_chr+=(candchr==str(r['control_CHROM']))
        context_counts[r['candidate_GDU_ANN_context']]+=1
        ctrl_mafs.append(fnum(r['control_EUR_MAF']))
        cand_maf_once[cid]=fnum(r['candidate_EUR_MAF'])
    if len(candidate_count)!=987:errors.append(f'Очікували 987 кандидатів, є {len(candidate_count)}')
    if rows!=7896:errors.append(f'Очікували 7896 рядків, є {rows}')
    bad=[(cid,n) for cid,n in candidate_count.items() if n!=8]
    if bad:errors.append(f'Кандидати з кількістю контролів ≠8: {len(bad)}')
    chrom_rows=list(read_tsv(CHROM))
    if len(chrom_rows)!=22:errors.append('Очікували 22 хромосоми')
    if sum(int(r['control_count_after']) for r in chrom_rows)!=rows:errors.append('Неправильна сума контролів за хромосомами')
    if sum(int(r['candidate_count']) for r in chrom_rows)!=len(candidate_count):errors.append('Неправильна сума кандидатів за хромосомами')
    max_pp=max(abs(fnum(r['after_minus_candidate_pp'])) for r in chrom_rows)
    # One final independent check against the original genotype-based LD pairs.
    selected_sites.update(cand_sites)
    n_selected_highld=0
    for r in read_tsv(LD_PAIRS):
        if r['SITE1_KEY'] in selected_sites and r['SITE2_KEY'] in selected_sites:
            n_selected_highld+=1
    if n_selected_highld:errors.append(f'Відібрані SNP утворюють {n_selected_highld} високих LD-пар')
    ld_cand_count=[]; ld_control_count=[]
    for r in read_tsv(LD_SITES):
        key=r['SITE_KEY']; n=int(r['EUR_HIGH_LD_NEIGHBOR_COUNT'])
        if key in cand_sites:ld_cand_count.append(n)
        if key in controls:ld_control_count.append(n)
    if len(ld_cand_count)!=len(candidate_count) or len(ld_control_count)!=len(controls):
        errors.append('Порушена відповідність LD_sites і вибраних записів')
    payload={
        'stage':'5.8_AUDIT_PROVISIONAL_MATCHING_NOT_INFERENCE',
        'input':'matched_background_chromosome_improved_provisional.tsv',
        'checks_passed':not errors, 'errors_first_20':errors[:20],
        'candidate_count':len(candidate_count), 'selected_control_rows':rows,
        'controls_per_candidate_min':min(candidate_count.values()),
        'controls_per_candidate_max':max(candidate_count.values()),
        'unique_control_site_keys':len(controls), 'unique_control_ld_components':len(components),
        'selected_high_ld_pairs_within_1Mb':n_selected_highld,
        'same_chromosome_pairs':same_chr,
        'same_chromosome_pairs_pct':round(100*same_chr/rows,4),
        'max_abs_EUR_MAF_difference':round(max(differences),9),
        'mean_abs_EUR_MAF_difference':round(sum(differences)/len(differences),9),
        'mean_candidate_EUR_MAF':round(sum(cand_maf_once.values())/len(cand_maf_once),9),
        'mean_control_EUR_MAF':round(sum(ctrl_mafs)/len(ctrl_mafs),9),
        'max_chromosome_pct_point_gap_after':round(max_pp,4),
        'candidate_nonzero_high_LD_neighbor_fraction':round(sum(x>0 for x in ld_cand_count)/max(1,len(ld_cand_count)),6),
        'control_nonzero_high_LD_neighbor_fraction':round(sum(x>0 for x in ld_control_count)/max(1,len(ld_control_count)),6),
        'LD_density_warning':'Ці частки НЕ можна прямо порівнювати як matched LD density: кандидатні й контрольні SNP мають різну щільність у тестованій панелі з 31259 маркерів.',
        'not_yet_verified':['genome-wide LD-score/LD density matching using uniformly ascertained markers',
                            'same-chromosome matching at the pair level',
                            'EUR DP/GQ or site FILTER/QUAL; cross-platform callability',
                            'sensitivity to residual chromosome imbalance'],
        'status':'PASS_INTERNAL_AUDIT_BUT_BACKGROUND_NOT_FINAL_FOR_HYPOTHESIS_TEST' if not errors else 'FAIL_INTERNAL_AUDIT'
    }
    (OUT/'step5_8_audit_summary.json').write_text(json.dumps(payload,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    svg_bar_chart(chrom_rows,OUT/'diagnostic_stage5_8_chromosome_balance.svg')
    svg_maf_hist(differences,OUT/'diagnostic_stage5_8_MAF_pair_differences.svg')
    print('=== STAGE5.8 AUDIT ===')
    print('Internal checks:', 'PASS' if not errors else 'FAILED')
    print('Candidates:',len(candidate_count),'controls:',len(controls),'high-LD selected pairs:',n_selected_highld)
    print('Max chromosome gap (pp):',round(max_pp,4))
    print('Status: NOT FINAL — LD density and cross-platform callability are limitations.')
    print('Output:',OUT)
    if errors:
        for e in errors[:8]: print('ERROR:',e)
        sys.exit(1)

if __name__=='__main__':
    run()
