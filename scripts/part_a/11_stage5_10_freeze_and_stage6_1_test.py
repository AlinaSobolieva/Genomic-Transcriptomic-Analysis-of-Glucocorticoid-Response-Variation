#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA | Part A | Stage 5.10 + Stage 6.1 | 2026-11-05

Freeze independently audited 5.9D matched SNP panel and evaluate the
PREVIOUSLY DEFINED descriptive endpoint mean absolute GDU-EUR alternate-allele
frequency difference with a matched-background reference distribution.

Python 3 standard library only. Does not recalculate GDU VCF or EUR GDS.
Does NOT assert exchangeability / platform comparability; Monte Carlo tail area
is a conditional reference score, not an unconditional causal or population p.
"""
from __future__ import annotations
import csv, json, random, hashlib, math
from collections import Counter, defaultdict
from pathlib import Path

HOME = Path(__file__).resolve().parent
BASE = HOME / 'STAGE5_MATCHED_BACKGROUND_RESULTS'
OUT = BASE / 'STAGE5_10_FROZEN_BACKGROUND'
SEED = 20261105
N_NULL = 20000
N_BOOT = 10000


def locate(filename, *locations):
    for where in locations:
        p=where/filename
        if p.is_file():return p
    raise FileNotFoundError(f'Cannot find {filename} in any of {[str(x) for x in locations]}')


def read_tsv(path):
    with path.open('r',newline='',encoding='utf-8-sig') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def tsv(path,rows,fields):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=fields,extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):
            h.update(b)
    return h.hexdigest()


def assert_close(a,b,tol=0.00000012):
    if abs(float(a)-float(b))>tol:
        raise ValueError(f'Inconsistent numeric values {a} vs {b}')


def quantile(sorted_vals,p):
    i=p*(len(sorted_vals)-1);lo=int(i);hi=min(len(sorted_vals)-1,lo+1)
    return sorted_vals[lo]*(hi-i)+sorted_vals[hi]*(i-lo)


def mc_background(candidate_values, control_vectors, n, seed):
    assert len(candidate_values)==len(control_vectors)
    rnd=random.Random(seed)
    target_mean=sum(candidate_values)/len(candidate_values)
    dist=[]
    for _ in range(n):
        d=0.0
        for choices in control_vectors:
            d+=choices[rnd.randrange(len(choices))]
        dist.append(d/len(control_vectors))
    p_upper=(1+sum(v>=target_mean for v in dist))/(n+1)
    p_lower=(1+sum(v<=target_mean for v in dist))/(n+1)
    return target_mean,dist,p_upper,p_lower


def bootstrap_diff(paired_differences,n,seed):
    rnd=random.Random(seed)
    size=len(paired_differences)
    vals=[]
    for _ in range(n):
        s=0
        for j in range(size):s+=paired_differences[rnd.randrange(size)]
        vals.append(s/size)
    vals.sort()
    return quantile(vals,.025), quantile(vals,.975)


def audit():
    files={
      'panel':locate('matched_background_expanded_provisional.tsv',BASE/'STAGE5_9D_EXPANDED_MATCHING',HOME),
      'stage4':locate('allele_frequencies_QC_pass.tsv',HOME,HOME/'STAGE4_FREQUENCIES_RESULTS'),
      'targets':locate('step5_candidate_matching_targets.tsv',BASE,HOME),
      'ldsites':locate('step5_9C_EUR_LD_sites_expanded.tsv',BASE/'STAGE5_9C_EXPANDED_EUR_LD',HOME),
      'ldpairs':locate('step5_9C_EUR_high_LD_pairs_expanded.tsv',BASE/'STAGE5_9C_EXPANDED_EUR_LD',HOME),
      'summary':locate('step5_9D_summary.json',BASE/'STAGE5_9D_EXPANDED_MATCHING',HOME),
    }
    panel=read_tsv(files['panel'])
    target_rows=read_tsv(files['targets'])
    reps={r['rsID']:r for r in target_rows if r['LD_representative']=='YES'}
    af={r['rsID']:r for r in read_tsv(files['stage4'])}
    ld={r['SITE_KEY']:r for r in read_tsv(files['ldsites'])}
    pairs=read_tsv(files['ldpairs'])
    summary=json.loads(files['summary'].read_text(encoding='utf-8'))
    if len(panel)!=7896 or len(reps)!=987 or len(ld)!=36250:raise ValueError('Unexpected panel or LD matrix size')
    if not summary['no_outcome_based_matching']:raise ValueError('Selection used outcome: invalid')
    assert summary['unique_control_expanded_LD_components']==7896
    ids=defaultdict(list)
    ctrl_keys=[]; ctrl_comps=[];cand_keys=set();cand_comps=set()
    errors=[]
    for r in panel:
        rid=r['candidate_rsID'];ck=r['control_SITE_KEY']; rk=r['candidate_SITE_KEY']
        if rid not in reps:raise ValueError('Non-representative candidate '+rid)
        t=reps[rid]
        expected=f"{t['CHROM']}:{int(t['POS_GRCh38'])}:{t['REF']}:{t['ALT']}"
        if rk!=expected:raise ValueError('Candidate exact-allele key mismatch')
        if ck==rk:raise ValueError('Control is its own candidate')
        if r['control_GDU_ANN_context']!=t['GDU_ANN_context'] or r['candidate_GDU_ANN_context']!=t['GDU_ANN_context']:
            raise ValueError('Genomic context mismatch')
        if int(r['control_GDU_n_called_after_DP_GQ'])<93 or int(r['control_EUR_n_called'])<478:
            raise ValueError('Control QC call-rate failure')
        if int(r['distance_to_nearest_candidate_bp'])<=1000000:
            raise ValueError('Insufficient distance to candidate site')
        if float(r['abs_EUR_MAF_difference'])>0.00500001:
            raise ValueError('EUR MAF matching caliper failure')
        assert_close(r['control_GDU_ALT_AF_after_DP_GQ'],int(r['control_GDU_ALT_AC_after_DP_GQ'])/int(r['control_GDU_AN_after_DP_GQ']))
        assert_close(r['control_EUR_ALT_AF'],int(r['control_EUR_ALT_AC'])/int(r['control_EUR_AN']))
        assert_close(r['control_EUR_MAF'],min(float(r['control_EUR_ALT_AF']),1-float(r['control_EUR_ALT_AF'])))
        assert_close(r['candidate_EUR_MAF'],min(float(r['candidate_EUR_ALT_AF']),1-float(r['candidate_EUR_ALT_AF'])))
        assert_close(r['candidate_EUR_ALT_AF'],af[rid]['EUR_ALT_AF'])
        if int(af[rid]['GDU_n_called_postQC'])<93 or int(af[rid]['EUR_n_called_postQC'])<478:
            raise ValueError('Candidate QC failure')
        if ld[ck]['TYPE']!='CONTROL' or ld[rk]['TYPE']!='CANDIDATE':
            raise ValueError('LD site TYPE mismatch')
        if int(ld[ck]['EUR_N_CALLED'])!=503 or int(ld[rk]['EUR_N_CALLED'])!=503:
            raise ValueError('Unexpected incomplete EUR LD genotype matrix')
        if r['control_LD_component_id']!=ld[ck]['EUR_LOCAL_LD_COMPONENT_ID']:
            raise ValueError('LD component ID disagreement')
        # More recent source of LD neighbors, not stale fields copied from old panels
        if int(r['control_EUR_high_LD_neighbors_in_expanded_36250_sites'])!=int(ld[ck]['EUR_HIGH_LD_NEIGHBOR_COUNT']):
            raise ValueError('LD neighbor count mismatch')
        ids[rid].append(r)
        ctrl_keys.append(ck);ctrl_comps.append(r['control_LD_component_id'])
        cand_keys.add(rk);cand_comps.add(ld[rk]['EUR_LOCAL_LD_COMPONENT_ID'])
    if set(ids)!=set(reps) or any(len(v)!=8 for v in ids.values()):
        raise ValueError('Not eight controls per each candidate')
    if len(set(ctrl_keys))!=7896 or len(set(ctrl_comps))!=7896:
        raise ValueError('Repeated control sites or LD components')
    if len(cand_comps)!=987 or set(ctrl_comps)&cand_comps:
        raise ValueError('Candidate or control LD components overlap')
    if len(set(ctrl_keys)&cand_keys):raise ValueError('Candidate shares site with control')
    selected=set(ctrl_keys)|cand_keys
    direct_conflicts=[]
    for r in pairs:
        if r['SITE1_KEY'] in selected and r['SITE2_KEY'] in selected:
            direct_conflicts.append(r)
    if direct_conflicts:raise ValueError(f'Found {len(direct_conflicts)} directly high-LD selected pairs')
    chrom_c=Counter(str(reps[x]['CHROM']) for x in reps)
    chrom_b=Counter(str(r['control_CHROM']) for r in panel)
    max_gap=max(abs(100*chrom_c.get(c,0)/987-100*chrom_b.get(c,0)/7896) for c in set(chrom_c)|set(chrom_b))
    if abs(max_gap-float(summary['maximum_chromosome_gap_pp_after']))>0.0001:
        raise ValueError('Chromosome balance inconsistent with prior summary')
    return files,panel,af,ids,chrom_c,chrom_b,max_gap


def build_svg(vals,obs,path):
    n=30
    lo=min(min(vals),obs);hi=max(max(vals),obs)
    pad=(hi-lo)*.08 if hi>lo else 0.001
    lo-=pad;hi+=pad
    bins=[0]*n
    for x in vals:
        k=min(n-1,max(0,int(n*(x-lo)/(hi-lo))))
        bins[k]+=1
    width=860;height=390;L=65;R=30;T=44;B=65
    plotW=width-L-R;plotH=height-T-B
    ymax=max(bins) or 1
    parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
     '<rect x="0" y="0" width="860" height="390" fill="white"/>',
     '<text x="65" y="25" font-size="18" font-family="Arial" font-weight="bold">Matched-background reference (20,000 draws)</text>',
     f'<path d="M {L} {T} V {T+plotH} H {L+plotW}" fill="none" stroke="#4b5563" stroke-width="1.5"/>']
    for i,c in enumerate(bins):
        x=L+i*plotW/n+1;bw=plotW/n-2;h=c/ymax*plotH
        parts.append(f'<rect x="{x:.1f}" y="{T+plotH-h:.1f}" width="{bw:.1f}" height="{h:.1f}" fill="#8aa9ce"/>')
    x=L+(obs-lo)/(hi-lo)*plotW
    parts.append(f'<path d="M {x:.2f} {T} V {T+plotH}" stroke="#a72c4a" stroke-width="3"/>')
    parts.append(f'<text x="{min(x+7,650):.1f}" y="{T+14}" font-size="12" font-family="Arial" fill="#a72c4a">Observed candidate mean</text>')
    for i in range(5):
        val=lo+(hi-lo)*i/4
        xx=L+i*plotW/4
        parts.append(f'<text x="{xx:.1f}" y="{T+plotH+22}" font-size="12" font-family="Arial" text-anchor="middle">{100*val:.2f}</text>')
    parts.append(f'<text x="{L+plotW/2}" y="{height-13}" font-size="13" font-family="Arial" text-anchor="middle">Mean absolute delta AF (percentage points)</text>')
    parts.append('</svg>')
    path.write_text('\n'.join(parts),encoding='utf-8')


def run():
    files,panel,af,byid,chrom_c,chrom_b,max_gap=audit()
    OUT.mkdir(parents=True,exist_ok=True)
    # Stage 5 matching is now frozen BEFORE writing any stage 6 outcome files.
    frozen=OUT/'matched_background.tsv'
    frozen_rows=[dict(r, panel_freeze_status='FROZEN_OPERATIONAL_ANALYSIS_WITH_DECLARED_LIMITATIONS') for r in panel]
    tsv(frozen,frozen_rows,list(panel[0].keys())+['panel_freeze_status'])
    freeze_summary={
        'stage':'5.10_FROZEN_OPERATIONAL_MATCHED_BACKGROUND_WITH_DECLARED_LIMITATIONS',
        'audit_status':'PASS_INTERNAL_AUDIT',
        'eligible_candidates':987,'matched_pairs':7896,'controls_per_candidate':8,
        'unique_control_sites':7896,'unique_control_LD_components':7896,
        'direct_high_LD_conflicts_in_selected_panel':0,
        'EUR_MAF_absolute_caliper':0.005,
        'maximum_chromosome_percentage_point_gap':round(max_gap,6),
        'same_chromosome_pair_count':sum(str(r['control_CHROM'])==str(r['candidate_SITE_KEY']).split(':')[0] for r in panel),
        'allowed_for':'EXPLORATORY_MATCHED_REFERENCE_COMPARISON_WITH_SENSITIVITY_ANALYSES',
        'not_established':['whole-genome LD-density equivalence','perfect chromosome matching',
          'EUR per-genotype DP/GQ or site FILTER/QUAL','cross-platform callability equivalence',
          'full population representativeness after GDU ascertainment'],
        'input_SHA256':{k:sha(v) for k,v in files.items()},
        'matched_background_SHA256':sha(frozen),
    }
    (OUT/'step5_10_freeze_summary.json').write_text(json.dumps(freeze_summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')

    all_ids=sorted(byid)
    candidate=[];control_sets=[];within_chrom_control_sets=[];fullcall=[]
    candidate_contrasts=[]
    for rid in all_ids:
        ar=af[rid]
        outcome=abs(float(ar['GDU_ALT_AF'])-float(ar['EUR_ALT_AF']))
        grp=sorted(byid[rid],key=lambda x:int(x['control_option']))
        ctrls=[abs(float(r['control_GDU_ALT_AF_after_DP_GQ'])-float(r['control_EUR_ALT_AF'])) for r in grp]
        same=[abs(float(r['control_GDU_ALT_AF_after_DP_GQ'])-float(r['control_EUR_ALT_AF'])) for r in grp if r['control_CHROM']==r['candidate_SITE_KEY'].split(':')[0]]
        candidate.append(outcome);control_sets.append(ctrls)
        within_chrom_control_sets.append(same)
        fullcall.append(int(ar['GDU_n_called_postQC'])==97 and all(int(r['control_GDU_n_called_after_DP_GQ'])==97 for r in grp))
        candidate_contrasts.append({'rsID':rid,'CHROM':str(ar['CHROM']), 'candidate_abs_delta_AF':f'{outcome:.10f}',
          'mean_8_matched_controls_abs_delta_AF':f'{sum(ctrls)/8:.10f}',
          'candidate_minus_control_mean':f'{outcome-sum(ctrls)/8:.10f}',
          'candidate_GDU_n_called':int(ar['GDU_n_called_postQC']),
          'all_8_controls_GDU_n_called_97':int(fullcall[-1]),
          'same_chromosome_matched_control_count':len(same),
          'candidate_EUR_MAF':grp[0]['candidate_EUR_MAF']})
    tsv(OUT/'stage6_1_candidate_matched_contrasts.tsv',candidate_contrasts,list(candidate_contrasts[0]))

    observed,reference,p_upper,p_lower=mc_background(candidate,control_sets,N_NULL,SEED)
    pool_mean=sum(sum(x) for x in control_sets)/(len(all_ids)*8)
    diffs=[c-sum(xs)/8 for c,xs in zip(candidate,control_sets)]
    lower,upper=bootstrap_diff(diffs,N_BOOT,SEED+1)
    ref_sorted=sorted(reference)
    ref_mean=sum(reference)/N_NULL
    (OUT/'stage6_1_empirical_null_distribution.tsv').write_text('draw\tmean_abs_delta_AF\n'+''.join(f'{i+1}\t{x:.10f}\n' for i,x in enumerate(reference)),encoding='utf-8')
    build_svg(reference,observed,OUT/'stage6_1_matched_null_histogram.svg')
    sensitivity=[]
    masks={
     'all_987_primary':[True]*len(all_ids),
     'exclude_chr19':[str(af[rid]['CHROM'])!='19' for rid in all_ids],
     'GDU_97_calls_in_candidate_and_all_8_controls':fullcall,
     'only_candidates_with_at_least_1_same_chrom_control':[bool(xs) for xs in within_chrom_control_sets],
    }
    for name,mask in masks.items():
        idx=[i for i,y in enumerate(mask) if y]
        c=[candidate[i] for i in idx]
        controls=[within_chrom_control_sets[i] if name.endswith('same_chrom_control') else control_sets[i] for i in idx]
        # only the subset sensitivity uses same-chromosome controls for its reference.
        cobs,cnull,pr,_=mc_background(c,controls,10000,SEED+100+len(sensitivity))
        bc=sum(sum(x)/len(x) for x in controls)/len(controls)
        sensitivity.append({'analysis':name,'n_candidate_SNP':len(c),
          'n_control_options_sum':sum(map(len,controls)),
          'candidate_mean_abs_delta_AF':f'{cobs:.10f}',
          'matched_control_mean_abs_delta_AF':f'{bc:.10f}',
          'candidate_minus_control':f'{cobs-bc:.10f}',
          'empirical_upper_tail_probability_10000':f'{pr:.6f}',
          'nature':'sensitivity_not_confirmatory' if name!='all_987_primary' else 'primary_reference_check'})
    tsv(OUT/'stage6_1_sensitivity.tsv',sensitivity,list(sensitivity[0]))

    result={
      'stage':'6.1_EXPLORATORY_MATCHED_REFERENCE_TEST_NOT_CAUSAL_OR_FULLY_CALIBRATED',
      'endpoint':'mean absolute (GDU ALT AF - EUR ALT AF)',
      'n_LD_representative_candidates':987,'controls_per_candidate':8,
      'candidate_mean_abs_delta_AF':observed,'control_mean_abs_delta_AF':pool_mean,
      'candidate_minus_control_mean_abs_delta_AF':observed-pool_mean,
      'candidate_mean_abs_delta_AF_percentage_points':100*observed,
      'control_mean_abs_delta_AF_percentage_points':100*pool_mean,
      'difference_percentage_points':100*(observed-pool_mean),
      'n_random_one_control_per_candidate_reference_draws':N_NULL,
      'reference_draw_mean':ref_mean,
      'reference_draw_2_5percent':quantile(ref_sorted,.025),
      'reference_draw_97_5percent':quantile(ref_sorted,.975),
      'empirical_upper_tail_probability_candidate_at_least_as_divergent':p_upper,
      'empirical_lower_tail_probability':p_lower,
      'bootstrap_candidate_cluster_replicates':N_BOOT,
      'bootstrap_95percent_CI_candidate_minus_mean_8_controls':{'low':lower,'high':upper},
      'random_seed':SEED,
      'IMPORTANT_INTERPRETATION':[
        'One-sided hypothesis is enrichment of mean |delta AF| at literature SNPs vs matched reference.',
        'The reported Monte Carlo upper tail is a CONDITIONAL MATCHED-REFERENCE SCORE, not an exact random-label permutation test.',
        'The bootstrap interval describes uncertainty over the panel of SNP loci conditional on selected control choices, not full technical uncertainty.',
        'No genome-wide LD score matching, chromosome-perfect matching, or cross-platform DP/GQ equivalence has been established.',
        'GDU ascertainment and population history differences may confound the reference comparison.',
        'Null or contrary results do NOT imply glucocorticoid response has no genetic influences.',
      ],
      'matched_background_SHA256':sha(frozen),
    }
    (OUT/'stage6_1_results.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    readme='''# DIPLOMA · Частина A · Етапи 5.10 та 6.1 (05.11.2026)

## Етап 5.10: операційне замороження matched background

Вхід: `matched_background_expanded_provisional.tsv` (етап 5.9D).
Вхідна панель не змінювалася за результатом GDU–EUR AF; проведено незалежний аудит
схеми 987 кандидатів × 8 контролів, REF/ALT, геномного контексту, EUR MAF ±0.005,
виклику GDU ≥93/97, EUR ≥478/503, відстані >1 Mb від картованих кандидатів,
унікальності контролів і LD-компонентів, відсутності прямих високих LD-пар
(r² ≥0.8 у межах 1 Mb, на розширеній панелі 36 250 EUR SNP).

`matched_background.tsv` — операційно зафіксована таблиця для аналізу.
**Не** означає повну епідеміологічну чи технічну еквівалентність.

Відомі обмеження: хромосомний дисбаланс (макс. ~4.72 в.п., особливо chr19),
відсутність повноцінного genome-wide LD-score matching,
невідомі DP/GQ та FILTER/QUAL у EUR GDS, можливі ефекти різних платформ,
GDU-ascertained background, недостатня гарантія незалежності при далекому LD.

## Етап 6.1: перший зіставлений тест

**Попередньо вибрана характеристика** — середнє |AF_GDU − AF_EUR|.
Кандидати: 987 LD-представників. Контролі: 8 на кожен із тих самих класів
геномного контексту, з допуском ±0.005 за EUR MAF. Ніколи не підбираємо
контролі на основі GDU–EUR різниці (відгуку).

Порівнюємо середнє кандидатів із середнім восьми контролів у кожному стратумі.
Додатково генеруємо 20 000 реалізацій референсного значення, випадково
вибираючи по ОДНОМУ з восьми контролів на кандидата (фіксований seed 20261105).
Це **умовний matched-reference аналіз**, а не суворий перестановочний
p-value із доведеною обмінністю міток кандидатів/контролів.

Невизначеність середньої парної різниці: 10 000 bootstrap-повторень за
кандидатними локусами, 95% percentile CI.

Sensitivity: виключення chr19, повний GDU call-rate у кандидата і всіх 8
контролів, підгрупа кандидатів з принаймні одним контролем у тій самій
хромосомі (лише такі контролі для підгрупового аналізу).

## Подальша робота

Інтерпретувати результати як доказ *за/проти обраного enrichment-критерію*,
а не як доказ відсутності механістичного ефекту GC-response SNP. Потрібна
перевірка стійкості до різних LD-порогів, GDU/EUR технічних відмінностей,
EUR субпопуляцій і різних літературних класів SNP, де доступно.
'''
    (OUT/'README_STAGE5_10_STAGE6_1_UA.md').write_text(readme,encoding='utf-8')
    print('=== STAGE 5.10 AUDIT + STAGE 6.1 MATCHED REFERENCE COMPLETE ===')
    print('Candidates',len(all_ids),'controls',len(panel),'unique LD components',len(set(r['control_LD_component_id'] for r in panel)))
    print('Chromosome max percentage-point gap',round(max_gap,6))
    print('Candidate mean |delta AF|',round(observed,9),'Control mean',round(pool_mean,9))
    print('Candidate minus controls (percentage points)',round(100*(observed-pool_mean),6))
    print('Upper-tail matched-reference probability',round(p_upper,6),'NOT a calibrated causal p-value')
    print('Bootstrap 95% CI for difference',round(lower,7),round(upper,7))
    print('Saved outputs to',OUT)
    return result,sensitivity,freeze_summary

if __name__=='__main__':
    run()
