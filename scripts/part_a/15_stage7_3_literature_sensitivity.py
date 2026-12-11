#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA stage 7.3: literature evidence-class sensitivity analysis.

Python standard library only. No genotypes fetched, no changes to frozen
987 x 8 background, and no calibrated p-value is claimed.

Inputs (bundled with the reproducibility ZIP):
- matched_background.tsv, frozen at stage 5.10
- stage6_1_candidate_matched_contrasts.tsv
- stage7_3_literature_source_index.tsv, normalized rows extracted from
  GC_response_Stage3_FINAL.xlsx using artifact_tool (source sheet names retained).

Outputs: STAGE5_MATCHED_BACKGROUND_RESULTS/STAGE7_3_LITERATURE_EVIDENCE/
"""
from __future__ import annotations
import csv, hashlib, json, random
from collections import defaultdict, Counter
from pathlib import Path

BASE=Path(__file__).resolve().parent
OUT=BASE/'STAGE5_MATCHED_BACKGROUND_RESULTS'/'STAGE7_3_LITERATURE_EVIDENCE'
OUT.mkdir(parents=True,exist_ok=True)
SEED=20261105
BOOTSTRAP=10000


def find(filename):
    for p in (BASE/'STAGE7_3_INPUT_SNAPSHOT'/filename,
              BASE/'STAGE5_MATCHED_BACKGROUND_RESULTS'/'STAGE5_10_FROZEN_BACKGROUND'/filename,
              BASE/'STAGE5_MATCHED_BACKGROUND_RESULTS'/'STAGE6_1_MATCHED_REFERENCE'/filename,
              BASE/filename):
        if p.is_file():return p
    raise FileNotFoundError(f'Cannot find {filename} in program or known output folders')


def read_tsv(p):
    with open(p,encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def write_tsv(p,rr,cols):
    with open(p,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter='\t',extrasaction='ignore')
        w.writeheader();w.writerows(rr)


def pct(values,prob):
    s=sorted(values);x=(len(s)-1)*prob;lo=int(x);hi=min(lo+1,len(s)-1)
    return s[lo]+(x-lo)*(s[hi]-s[lo])


def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()


def run():
    paths={name:find(name) for name in (
        'matched_background.tsv','stage6_1_candidate_matched_contrasts.tsv',
        'stage7_3_literature_source_index.tsv')}
    expected='ac9535e68388ec09f919341ca091ed6e422eb984d130c1739e3112c2b6d6975a'
    if sha(paths['matched_background.tsv'])!=expected:
        raise AssertionError('Frozen matched_background.tsv SHA256 mismatch: use exact stage 5.10 input panel')
    matched=read_tsv(paths['matched_background.tsv'])
    contrasts=read_tsv(paths['stage6_1_candidate_matched_contrasts.tsv'])
    evidence=read_tsv(paths['stage7_3_literature_source_index.tsv'])
    assert len(matched)==7896 and len(contrasts)==987
    panel={r['rsID']:r for r in contrasts}
    assert len(panel)==987
    bycandidate=defaultdict(list)
    for row in matched:bycandidate[row['candidate_rsID']].append(row)
    assert set(panel)==set(bycandidate)
    for rid,rr in bycandidate.items():
        assert len(rr)==8 and len({r['control_SITE_KEY'] for r in rr})==8
        ctrl_mean=sum(abs(float(r['control_GDU_ALT_AF_after_DP_GQ'])-float(r['control_EUR_ALT_AF'])) for r in rr)/8
        assert abs(ctrl_mean-float(panel[rid]['mean_8_matched_controls_abs_delta_AF']))<1e-7,(rid,ctrl_mean)
        assert abs(float(panel[rid]['candidate_abs_delta_AF'])-ctrl_mean-float(panel[rid]['candidate_minus_control_mean']))<1e-7,rid

    # Source rows can be SNP-gene or SNP-probe associations; deduplicate per
    # (candidate, study, stratum) for group membership, not for provenance.
    idx=defaultdict(list)
    for row in evidence:
        if row['rsID'] in panel:idx[row['rsID']].append(row)
    missing=sorted(set(panel)-set(idx))
    if missing:raise AssertionError(f'{len(missing)} of the 987 candidate rsIDs lack literature provenance: {missing[:20]}')

    # Non-exclusive diagnostic groups. No arbitrary assignment of multi-source
    # SNPs to one publication and no false claim of statistically independent groups.
    group_sets=defaultdict(set)
    candidate_rows=[]
    paper_n=Counter()
    for rid in sorted(panel):
        rr=idx[rid]
        study=set(); subgroups=set(); m_classes=set(); n_tier=set(); genes=set()
        for ev in rr:
            paper=ev['study']
            if paper.startswith('Maranville'):
                study.add('Maranville 2011')
                if 'Hierarchical' in ev['source_evidence_class']:m_classes.add('Hierarchical GC-only lead')
                elif 'Bayesian' in ev['source_evidence_class']:m_classes.add('Bayesian interaction scan')
            elif paper.startswith('Arloth'):study.add('Arloth 2015')
            elif paper.startswith('Moore'):
                study.add('Moore 2021'); subgroups.add(ev['source_stratum'])
            elif paper.startswith('Nguyen'):
                study.add('Nguyen 2022 (PGx-eQTL)')
                if ev['source_sheet']=='Nguyen_cortisol_review':
                    label=ev['evidence_tier'].split(' — ')[0].strip()
                    if label in ('A','B','C','D'):n_tier.add(label)
            g=ev['target_gene'].strip()
            if g and g.lower() not in ('nan','none'):genes.add(g)
        if not study:raise AssertionError('Unknown source '+rid)
        for paper in study:
            group_sets['Study | '+paper].add(rid)
            paper_n[paper]+=1
        if 'Moore 2021' in study:
            for s in subgroups:
                if s in ('Combined','Female-specific','Male-specific'):
                    group_sets['Moore stratum | '+s].add(rid)
        for s in m_classes:
            group_sets['Maranville evidence | '+s].add(rid)
        for tier in n_tier:
            group_sets['Nguyen evidence tier | '+tier].add(rid)
        if len(study)>1:group_sets['Across publications | Multiple studies'].add(rid)
        else:group_sets['Across publications | Single study'].add(rid)
        p=panel[rid]
        candidate_rows.append({
            'rsID':rid,'CHROM':p['CHROM'],
            'source_studies_semicolon':'; '.join(sorted(study)),
            'n_distinct_studies':len(study),
            'Maranville_evidence':'; '.join(sorted(m_classes)),
            'Moore_responding_strata':'; '.join(sorted(subgroups)),
            'Nguyen_PGx_eQTL_tier':'; '.join(sorted(n_tier)),
            'source_associated_genes_semicolon':'; '.join(sorted(genes)),
            'n_source_evidence_rows':len(rr),
            'candidate_abs_delta_AF':p['candidate_abs_delta_AF'],
            'mean_8_controls_abs_delta_AF':p['mean_8_matched_controls_abs_delta_AF'],
            'candidate_minus_control':p['candidate_minus_control_mean'],
            'note':'Source classes can overlap. SNP-gene association != proven causal SNP. Sex-stratum association != genotype-by-sex interaction.'
        })
    group_sets['All candidates | Reference 987']=set(panel)

    # Scientific audit: global summary must reproduce stage 6.1 to its
    # published precision. Bootstrap is over candidate matched sets, not people.
    global_mean=sum(float(r['candidate_minus_control_mean']) for r in contrasts)/987
    assert abs(global_mean+0.0010104894034954418)<2e-8,global_mean

    summary=[]
    for groupname in sorted(group_sets):
        subset=sorted(group_sets[groupname])
        n=len(subset)
        cand=[float(panel[r]['candidate_abs_delta_AF']) for r in subset]
        control=[float(panel[r]['mean_8_matched_controls_abs_delta_AF']) for r in subset]
        diffs=[float(panel[r]['candidate_minus_control_mean']) for r in subset]
        avgc=sum(cand)/n; avgctrl=sum(control)/n; diff=sum(diffs)/n
        lo=hi=None
        if n>=10:
            rng=random.Random(SEED+sum((i+1)*ord(v) for i,v in enumerate(groupname)))
            replicate=[sum(diffs[rng.randrange(n)] for _ in range(n))/n for _ in range(BOOTSTRAP)]
            lo,hi=pct(replicate,.025),pct(replicate,.975)
        summary.append({
            'group_type':groupname.split(' | ')[0],
            'group':groupname.split(' | ',1)[1],
            'n_unique_candidate_rsID':n,
            'candidate_mean_abs_delta_AF':f'{avgc:.10f}',
            'matched_control_mean_abs_delta_AF':f'{avgctrl:.10f}',
            'candidate_minus_control_mean':f'{diff:.10f}',
            'difference_percentage_points':f'{diff*100:.6f}',
            'bootstrap_95pct_low':f'{lo:.10f}' if lo is not None else '',
            'bootstrap_95pct_high':f'{hi:.10f}' if hi is not None else '',
            'bootstrap_replicates':BOOTSTRAP if lo is not None else 0,
            'CI_includes_zero':('YES' if lo<=0<=hi else 'NO') if lo is not None else 'NOT_ESTIMATED_N_LT_10',
            'inference_status':'EXPLORATORY_CANDIDATE_CLUSTER_BOOTSTRAP_NOT_CALIBRATED_P_VALUE',
        })
    write_tsv(OUT/'stage7_3_candidate_literature_classes.tsv',candidate_rows,list(candidate_rows[0]))
    write_tsv(OUT/'stage7_3_literature_class_sensitivity.tsv',summary,list(summary[0]))
    audit={
        'stage':'7.3 literature evidence classes and matched-background sensitivity',
        'status':'PASS_EXPLORATORY_SOURCE_COVERAGE_AND_NUMERIC_CHECKS',
        'n_candidate_rsID':987,
        'n_controls':7896,
        'candidate_rsID_with_any_source':len(idx),
        'candidate_rsID_missing_source':len(missing),
        'study_membership_counts_overlap':dict(paper_n),
        'candidate_rsID_with_multiple_studies':len(group_sets.get('Across publications | Multiple studies',set())),
        'source_evidence_rows_for_selected_SNPs':sum(map(len,idx.values())),
        'Maranville_GC_only_hierarchical_candidates':len(group_sets.get('Maranville evidence | Hierarchical GC-only lead',set())),
        'Maranville_Bayesian_scan_candidates':len(group_sets.get('Maranville evidence | Bayesian interaction scan',set())),
        'Nguyen_evidence_tier_A':len(group_sets.get('Nguyen evidence tier | A',set())),
        'Nguyen_evidence_tier_B':len(group_sets.get('Nguyen evidence tier | B',set())),
        'global_candidate_minus_control':global_mean,
        'random_seed_base':SEED,'bootstrap_replicates_per_group_n_ge_10':BOOTSTRAP,
        'input_SHA256':{name:sha(path) for name,path in paths.items()},
        'methodology_warnings':[
            'Study-level and Moore stratum subgroup sets overlap; sum of their counts is not 987.',
            'Moore female/male subset association is NOT a formal test of genotype-by-sex interaction.',
            'The Nguyen cortisol source in this inventory is pharmacogenomic expression eQTL (PGx-eQTL), NOT PGx-3-prime aQTL.',
            'Maranville hierarchical leads and SNP-level Bayesian interaction hits are different evidence strata.',
            'Candidate vs control matching is inherited from pooled EUR and is not re-optimized by study/tier.',
            'Bootstrap samples candidate matched sets, not genotype donors, and cannot resolve platform bias.',
            'No calibrated permutation p-values; any exploratory subgroup CI is conditional on original matched panel.',
            'Small groups have poor precision. This report is not an independent replication of the literature association.'
        ]
    }
    (OUT/'stage7_3_audit_summary.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print('\n=== STAGE 7.3 LITERATURE SUBGROUP SENSITIVITY COMPLETE ===')
    print('Candidates:',len(idx),'control rows:',len(matched),'multi-study candidates:',audit['candidate_rsID_with_multiple_studies'])
    print('Group type | Group | n | candidate-control mean (percentage points) | bootstrap CI includes zero')
    for row in summary:
        print(' | '.join(map(str,[row['group_type'],row['group'],row['n_unique_candidate_rsID'],row['difference_percentage_points'],row['CI_includes_zero']])))
    print('Saved to:',OUT)
    print('No group comparison is a calibrated hypothesis test.')

if __name__=='__main__':run()
