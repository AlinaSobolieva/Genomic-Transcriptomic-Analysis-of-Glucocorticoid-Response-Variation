#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA / Part A / Stage 7.4, final operational robustness audit.
Python 3 standard library only. Reads existing stage-5/6/7 data, and NEVER
reselects control SNPs based on the GDU-EUR outcome. No calibrated p-value.
All tests are conditional exploratory checks against the FROZEN background.
"""
from __future__ import annotations
import csv
import json
import math
import hashlib
import random
from collections import Counter,defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parent
BASE=ROOT/'STAGE5_MATCHED_BACKGROUND_RESULTS'
OUT=BASE/'STAGE7_4_FINAL_POPULATION_AUDIT'
OUT.mkdir(parents=True,exist_ok=True)
SEED=20261105
B=10000

def find_file(name):
    for directory in [ROOT,BASE,BASE/'STAGE5_10_FROZEN_BACKGROUND',BASE/'STAGE7_3_LITERATURE_EVIDENCE',BASE/'STAGE5_9C_EXPANDED_EUR_LD',BASE/'STAGE6_1_MATCHED_REFERENCE']:
        candidate=directory/name
        if candidate.exists():return candidate
    raise FileNotFoundError('Missing required input: '+name+'; place the original file in program or its stage folder.')

def load_tsv(file):
    with file.open('r',encoding='utf-8-sig',newline='') as fh:return list(csv.DictReader(fh,delimiter='\t'))

def to_tsv(file,items,cols):
    with file.open('w',encoding='utf-8',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=cols,delimiter='\t',extrasaction='ignore')
        w.writeheader();w.writerows(items)

def sha256(path):
    h=hashlib.sha256()
    with path.open('rb') as fh:
        for v in iter(lambda:fh.read(1024*1024),b''):h.update(v)
    return h.hexdigest()

def strict(cond, msg):
    if not cond:raise AssertionError(msg)

def floating(x):return float(x)

def pct_ci(values,seed):
    if len(values)<10:return (None,None)
    rng=random.Random(seed)
    n=len(values)
    reps=sorted(sum(rng.choices(values,k=n))/n for i in range(B))
    return reps[int(B*.025)],reps[int(B*.975)]

def main():
    paths={k:find_file(v) for k,v in {
        'matched':'matched_background.tsv',
        'contrasts':'stage6_1_candidate_matched_contrasts.tsv',
        'ld_sites':'step5_9C_EUR_LD_sites_expanded.tsv',
        'ld_pairs':'step5_9C_EUR_high_LD_pairs_expanded.tsv',
        'literature':'stage7_3_candidate_literature_classes.tsv',
        'stage7_2':'stage7_2_EUR_population_sensitivity.tsv',
        'stage6_sensitivity':'stage6_1_sensitivity.tsv'
    }.items()}
    print('Loading original tables...')
    m=load_tsv(paths['matched']); c=load_tsv(paths['contrasts'])
    l=load_tsv(paths['ld_sites']); edges=load_tsv(paths['ld_pairs'])
    liter=load_tsv(paths['literature']); s72=load_tsv(paths['stage7_2'])
    strict(len(m)==7896,'Expected 7896 frozen controls')
    strict(len(c)==987,'Expected 987 candidate contrasts')
    strict(len(l)==36250,'Expected 36250 genotyped LD sites')
    strict(len(edges)==9590,'Expected 9590 expanded high-LD edges')
    strict(len(liter)==987,'Expected 987 literature annotations')
    strict(len(s72)==5,'Expected five EUR subpopulations')
    byrs={r['rsID']:r for r in c}
    strict(len(byrs)==987,'Duplicate contrast rsID')
    bypanel=defaultdict(list)
    for row in m:bypanel[row['candidate_rsID']].append(row)
    strict(set(bypanel)==set(byrs),'Candidate identities differ')
    strict(all(len(v)==8 for v in bypanel.values()),'Controls per candidate !=8')
    strict(set(r['rsID'] for r in liter)==set(byrs),'Literature rsID coverage mismatch')
    control_keys=[r['control_SITE_KEY'] for r in m]
    candidate_keys={r['candidate_SITE_KEY'] for r in m}
    strict(len(set(control_keys))==7896,'Repeated control SNP keys')
    strict(len(candidate_keys)==987,'Not 987 candidate keys')
    strict(not candidate_keys.intersection(control_keys),'Candidate included as control')
    ldsite={r['SITE_KEY']:r for r in l}
    strict(len(ldsite)==36250,'Repeated LD site keys')
    components=[]
    for row in m:
        rid=row['candidate_rsID']; ctrl_key=row['control_SITE_KEY'];cand_key=row['candidate_SITE_KEY']
        strict(ctrl_key in ldsite and cand_key in ldsite,'Selected site absent LD lookup')
        strict(ldsite[ctrl_key]['TYPE']=='CONTROL','Control typed as candidate in LD file')
        strict(ldsite[cand_key]['TYPE']=='CANDIDATE','Candidate typed as control in LD file')
        ctrl_component=ldsite[ctrl_key]['EUR_LOCAL_LD_COMPONENT_ID']
        strict(ctrl_component==row['control_LD_component_id'],'Control component changed between stages')
        components.append(ctrl_component)
        strict(row['candidate_GDU_ANN_context']==row['control_GDU_ANN_context'],'Mismatch annotation context')
        strict(abs(floating(row['candidate_EUR_MAF'])-floating(row['control_EUR_MAF']))<0.00500001,'MAF outside primary tolerance')
        strict(int(row['distance_to_nearest_candidate_bp'])>1000000,'Control too close to literature SNP')
        strict(int(row['candidate_GDU_n_called_DP10_GQ20'])>=93,'Candidate GDU QC threshold fail')
        strict(int(row['control_GDU_n_called_after_DP_GQ'])>=93,'Control GDU QC threshold fail')
        strict(int(row['control_EUR_n_called'])>=478,'Control EUR QC threshold fail')
        strict(int(ldsite[cand_key]['EUR_N_CALLED'])>=478,'Candidate EUR callrate threshold fail')
        ctrl_af=int(row['control_GDU_ALT_AC_after_DP_GQ'])/int(row['control_GDU_AN_after_DP_GQ'])
        strict(abs(ctrl_af-floating(row['control_GDU_ALT_AF_after_DP_GQ']))<1e-7,'GDU AC/AN and AF disagree')
        strict(int(row['control_GDU_AN_after_DP_GQ'])==2*int(row['control_GDU_n_called_after_DP_GQ']),'GDU AN !=2*called')
        strict(int(row['control_EUR_AN'])==2*int(row['control_EUR_n_called']),'EUR AN !=2*called')
        strict(abs(int(row['control_EUR_ALT_AC'])/int(row['control_EUR_AN'])-floating(row['control_EUR_ALT_AF']))<1e-7,'EUR AC/AN and AF disagree')
        chrom,pos,ref,alt=ctrl_key.split(':')
        strict(chrom==row['control_CHROM'] and pos==row['control_POS_GRCh38'] and ref==row['control_REF'] and alt==row['control_ALT'],'Control site key mismatch')
    strict(len(set(components))==7896,'Controls share EUR LD component(s)')
    candidate_components={ldsite[x]['EUR_LOCAL_LD_COMPONENT_ID'] for x in candidate_keys}
    strict(len(candidate_components)==987,'Candidate LD representatives not 987 unique components')
    strict(not candidate_components.intersection(components),'Candidate and control share LD component')
    selected=set(control_keys)|candidate_keys
    conflicts=[x for x in edges if x['SITE1_KEY'] in selected and x['SITE2_KEY'] in selected]
    strict(not conflicts,'One or more high-LD edges in frozen panel')
    # Candidate measured delta from 6.1 and control allele-based delta independently recalculated.
    per=[]
    for rid,group in sorted(bypanel.items()):
        r=byrs[rid]
        cand=floating(r['candidate_abs_delta_AF'])
        controls=[abs(floating(x['control_GDU_ALT_AF_after_DP_GQ'])-floating(x['control_EUR_ALT_AF'])) for x in group]
        oldmean=floating(r['mean_8_matched_controls_abs_delta_AF'])
        strict(abs(oldmean-sum(controls)/8)<1e-7,'Stage 6 contrast control mean not reproduced')
        strict(abs(floating(r['candidate_minus_control_mean'])-(cand-oldmean))<1e-7,'Stage 6 contrast not reproduced')
        gdu_complete=int(r['candidate_GDU_n_called'])==97 and all(int(x['control_GDU_n_called_after_DP_GQ'])==97 for x in group)
        same=[i for i,x in enumerate(group) if x['candidate_SITE_KEY'].split(':')[0]==x['control_CHROM']]
        strict(len(same)==int(r['same_chromosome_matched_control_count']),'Same-chrom count mismatch stage6')
        per.append({'rsID':rid,'chrom':str(r['CHROM']),'candidate':cand,'ctrl':controls,'group':group,'complete':gdu_complete,'same':same})

    def estimate(title,selection,maf=None,chrom_only=False,minimum=1):
        diffs=[];n_controls=0;n_loci=0
        for x in selection:
            inds=range(8)
            if chrom_only:inds=x['same']
            if maf is not None:
                inds=[k for k in inds if floating(x['group'][k]['abs_EUR_MAF_difference'])<=maf+1e-9]
            vals=[x['ctrl'][i] for i in inds]
            if len(vals)<minimum:continue
            diffs.append(x['candidate']-sum(vals)/len(vals));n_controls+=len(vals);n_loci+=1
        strict(bool(diffs),'No candidate strata after rule '+title)
        low,high=pct_ci(diffs,SEED+len(title)*97+len(diffs))
        return {'sensitivity':title,'candidate_strata':n_loci,'eligible_control_rows':n_controls,
                'controls_per_candidate_mean':round(n_controls/n_loci,5),
                'candidate_minus_matched_controls':round(sum(diffs)/n_loci,10),
                'difference_percentage_points':round(100*sum(diffs)/n_loci,7),
                'cluster_bootstrap_95pct_low':None if low is None else round(low,10),
                'cluster_bootstrap_95pct_high':None if high is None else round(high,10),
                'bootstrap_draws':B if low is not None else 0,
                'notes':'Exploratory; conditional on frozen EUR-pooled matching. Not calibrated p-value.'}
    sens=[
       estimate('PRIMARY_FROZEN_987x8',per),
       estimate('EXCLUDE_CHR19', [x for x in per if x['chrom']!='19']),
       estimate('GDU_COMPLETE_97_OF_97_ALL_9_SITES', [x for x in per if x['complete']]),
       estimate('EUR_MAF_CALIPER_LE_0.0025_REQUIRE_GE4',per,maf=.0025,minimum=4),
       estimate('EUR_MAF_CALIPER_LE_0.001_REQUIRE_GE4',per,maf=.001,minimum=4),
       estimate('EUR_MAF_CALIPER_LE_0.0005_REQUIRE_GE4',per,maf=.0005,minimum=4),
       estimate('SAME_CHROMOSOME_CONTROLS_ONLY',per,chrom_only=True,minimum=1),
    ]
    strict(sens[0]['candidate_strata']==987,'Main panel size changed')
    strict(abs(sens[0]['candidate_minus_matched_controls']-(-0.0010104894))<2e-7,'Primary result not reproduced')
    strict(sens[1]['candidate_strata']==922,'chr19 exclusion candidate count mismatch')
    strict(sens[2]['candidate_strata']==777,'Strict GDU subset candidate count mismatch')
    strict(sens[-1]['candidate_strata']==301,'Same chromosome subset mismatch')

    n_candidate_chr=Counter(x['chrom'] for x in per)
    n_control_chr=Counter(x['control_CHROM'] for x in m)
    chrom_rows=[]
    for chrom in range(1,23):
        ch=str(chrom); a=n_candidate_chr[ch];b=n_control_chr[ch]
        chrom_rows.append({'CHROM':ch,'candidate_SNPs':a,'control_SNPs':b,
            'candidate_fraction':round(a/987,9),'control_fraction':round(b/7896,9),
            'control_minus_candidate_percentage_points':round(100*(b/7896-a/987),6)})
    max_chrom_gap=max(abs(float(x['control_minus_candidate_percentage_points'])) for x in chrom_rows)
    strict(abs(max_chrom_gap-4.723911)<0.00001,'Chromosome gap mismatch')
    n_cand_ld=[int(ldsite[x]['EUR_HIGH_LD_NEIGHBOR_COUNT']) for x in candidate_keys]
    n_ctrl_ld=[int(ldsite[x]['EUR_HIGH_LD_NEIGHBOR_COUNT']) for x in control_keys]
    ld_rows=[
        {'metric':'all_EUR_genotyped_sites_in_local_LD_graph','value':len(ldsite),'interpretation':'Ascertainment-limited SNP panel, not genome-wide LD scoring'},
        {'metric':'EUR_high_LD_pairs_r2_GE_0.8_within_1Mb','value':len(edges),'interpretation':'Only edges above recorded threshold are evaluated'},
        {'metric':'selected_candidate_LD_components','value':len(candidate_components),'interpretation':'Distinct only within this sparse thresholded LD graph'},
        {'metric':'selected_control_LD_components','value':len(set(components)),'interpretation':'Distinct only within this sparse thresholded LD graph'},
        {'metric':'selected_high_LD_edges','value':len(conflicts),'interpretation':'Exactly zero edges >=0.8 within 1Mb among selected sites'},
        {'metric':'candidate_neighbor_count_mean_sparse_graph','value':round(sum(n_cand_ld)/len(n_cand_ld),6),'interpretation':'NOT equivalent to LD-score; site ascertainment differs'},
        {'metric':'control_neighbor_count_mean_sparse_graph','value':round(sum(n_ctrl_ld)/len(n_ctrl_ld),6),'interpretation':'NOT comparable as genome-wide LD density to candidate statistic'},
        {'metric':'long_range_LD_gt_1Mb_evaluated','value':'NO','interpretation':'Not covered by this graph'},
        {'metric':'alternative_LD_r2_threshold_evaluated','value':'NO','interpretation':'Raw genotype reanalysis required below 0.8 threshold'},
        {'metric':'EUR_per_GT_DP_GQ_evaluated','value':'NO','interpretation':'Not available in utilized EUR GDS extract'},
        {'metric':'EUR_site_FILTER_QUAL_evaluated','value':'NO','interpretation':'Unavailable in utilized EUR GDS extract'},
        {'metric':'matched_to_subpopulation_MAF','value':'NO','interpretation':'EUR pooled match; EUR subgroup outputs are descriptive'}
    ]

    to_tsv(OUT/'stage7_4_sensitivity.tsv',sens,list(sens[0]))
    to_tsv(OUT/'stage7_4_chromosome_balance.tsv',chrom_rows,list(chrom_rows[0]))
    to_tsv(OUT/'stage7_4_LD_and_technical_limitations.tsv',ld_rows,['metric','value','interpretation'])
    summary={
      'stage':'7.4_Final_operational_audit_and_additional_robustness',
      'status':'PASS_INTERNAL_QC_AND_LD_AUDIT_EXPLORATORY_NO_CALIBRATED_P_VALUE',
      'frozen_candidate_SNPs':987,'frozen_control_SNPs':7896,
      'unique_candidate_LD_components':987,'unique_control_LD_components':7896,
      'selected_high_LD_pairs_r2_ge_0_8_within_1Mb':0,
      'chromosome_max_gap_percentage_points':max_chrom_gap,
      'primary_mean_difference_candidate_minus_background':sens[0]['candidate_minus_matched_controls'],
      'primary_difference_percentage_points':sens[0]['difference_percentage_points'],
      'fraction_candidate_GDU_complete_all_9':777/987,
      'sensitivity_overview':[{k:r[k] for k in ['sensitivity','candidate_strata','eligible_control_rows','difference_percentage_points','cluster_bootstrap_95pct_low','cluster_bootstrap_95pct_high']} for r in sens],
      'literature_SNP_coverage':len(liter),
      'EUR_subpopulations_descriptive_only':sorted(r['EUR_population'] for r in s72),
      'dataset_provenance_SHA256':{k:sha256(v) for k,v in paths.items()},
      'caveats':['Candidate/control sites do not have confirmed matched genome-wide LD scores or uniform ascertainment.',
        'LD edge absence is only for EUR r2>=0.8 within 1 Mb across 36250 assayed SNPs.',
        'GDU vs EUR platform/sample ascertainment differences not resolved.',
        'Pooled EUR matching does not transfer to distinct EUR subgroup MAF matching.',
        'Subgroup bootstrap draws SNP strata, not individual genotyped donors.',
        'Conditional matched-reference upper-tail share 0.9023 is not a calibrated permutation p-value.',
        'No evidence for elevated candidate differentiation under these specific matched-reference comparisons; does NOT rule out genotype-treatment effects or natural selection.'],
    }
    (OUT/'stage7_4_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print('\n=== STAGE 7.4 FINAL OPERATIONAL AUDIT COMPLETE ===')
    print('Status:',summary['status'])
    print('Panel candidates:',summary['frozen_candidate_SNPs'],'controls:',summary['frozen_control_SNPs'])
    print('Direct high LD edges:',summary['selected_high_LD_pairs_r2_ge_0_8_within_1Mb'])
    print('Max chromosome gap:',max_chrom_gap,'percentage points')
    for x in sens:
        print(x['sensitivity'],'n=',x['candidate_strata'],'delta_pp=',x['difference_percentage_points'],
              '95%CI=',x['cluster_bootstrap_95pct_low'],x['cluster_bootstrap_95pct_high'])
    print('Outputs:',OUT)
    print('CAUTION: Exploratory data, not calibrated causal/permutation p-values.')

if __name__=='__main__':main()
