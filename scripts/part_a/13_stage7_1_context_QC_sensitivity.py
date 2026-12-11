#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA 2026-11-05 | Stage 7.1 | Exploratory sensitivity by genomic context / QC.
Uses only frozen stage5.10 panel and stage6.1 per-candidate matched contrasts.
No candidate/control re-selection; no outcome-based matching; no calibrated p-values.
Requirements: Python >=3.9, numpy, pandas; matplotlib optional for figures.
"""
from __future__ import annotations
from collections import Counter
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
BASE=ROOT/'STAGE5_MATCHED_BACKGROUND_RESULTS'
OUT=BASE/'STAGE7_1_CONTEXT_QC_SENSITIVITY'
B=10000
SEED=20261107

def locate(fname):
    for d in (BASE/'STAGE5_10_FROZEN_BACKGROUND',BASE/'STAGE6_2_CALIBRATION',BASE,ROOT):
        p=d/fname
        if p.is_file(): return p
    raise FileNotFoundError(f'Missing {fname}; required within diploma\\program or STAGE5_MATCHED_BACKGROUND_RESULTS')

def sha256(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()

def ci_bootstrap(x, rng, reps=B):
    x=np.asarray(x,dtype=float)
    out=np.empty(reps,dtype=float)
    for start in range(0,reps,500):
        end=min(reps,start+500)
        idx=rng.integers(0,len(x),(end-start,len(x)))
        out[start:end]=x[idx].mean(axis=1)
    return np.quantile(out,[0.025,0.975]).tolist()

def run():
    paths={name:locate(name) for name in (
        'matched_background.tsv','stage6_1_candidate_matched_contrasts.tsv',
        'stage6_1_results.json','step5_10_freeze_summary.json')}
    panel=pd.read_csv(paths['matched_background.tsv'],sep='\t',dtype={'candidate_rsID':'string'})
    cn=pd.read_csv(paths['stage6_1_candidate_matched_contrasts.tsv'],sep='\t',dtype={'rsID':'string'})
    old=json.loads(paths['stage6_1_results.json'].read_text(encoding='utf-8'))
    freeze=json.loads(paths['step5_10_freeze_summary.json'].read_text(encoding='utf-8'))
    assert len(panel)==7896 and len(cn)==987 and panel.candidate_rsID.nunique()==987
    assert panel.groupby('candidate_rsID').size().eq(8).all()
    assert panel.control_SITE_KEY.nunique()==7896 and panel.control_LD_component_id.nunique()==7896
    assert sha256(paths['matched_background.tsv'])==freeze['matched_background_SHA256']==old['matched_background_SHA256']
    panel=panel.sort_values(['candidate_rsID','control_option']).reset_index(drop=True)
    groups=panel.groupby('candidate_rsID',sort=True)
    mat=np.abs(panel.control_GDU_ALT_AF_after_DP_GQ.to_numpy()-panel.control_EUR_ALT_AF.to_numpy()).reshape(987,8)
    candidate_ids=panel.candidate_rsID.drop_duplicates().tolist()
    cn=cn.set_index('rsID').loc[candidate_ids].reset_index()
    candidate=cn.candidate_abs_delta_AF.to_numpy(float)
    control=mat.mean(axis=1)
    diff=candidate-control
    assert np.max(np.abs(control-cn.mean_8_matched_controls_abs_delta_AF.to_numpy(float)))<1e-7
    assert np.max(np.abs(diff-cn.candidate_minus_control_mean.to_numpy(float)))<1e-7
    assert abs(candidate.mean()-old['candidate_mean_abs_delta_AF'])<2e-8
    assert abs(mat.mean()-old['control_mean_abs_delta_AF'])<2e-8

    head=panel.drop_duplicates('candidate_rsID').reset_index(drop=True)
    assert head.candidate_rsID.tolist()==candidate_ids
    assert (groups.candidate_GDU_ANN_context.nunique()==1).all()
    context=head.candidate_GDU_ANN_context.astype(str).to_numpy()
    chr_=head.candidate_SITE_KEY.str.split(':').str[0].astype(str).to_numpy()
    gdu_ok=(head.candidate_GDU_n_called_DP10_GQ20.to_numpy(int)==97) & np.all(panel.control_GDU_n_called_after_DP_GQ.to_numpy(int).reshape(987,8)==97,axis=1)
    same_n=(panel.candidate_SITE_KEY.str.split(':').str[0]==panel.control_CHROM.astype(str)).to_numpy().reshape(987,8).sum(axis=1)
    rng=np.random.default_rng(SEED)
    definitions=[('ALL_987',np.ones(987,dtype=bool),'All candidates, 8 controls each'),
                 ('EXCLUDE_CHR19',chr_!='19','All controls for candidates except chr19'),
                 ('COMPLETE_GDU_CALLS',gdu_ok,'Candidate and all 8 controls with 97/97 GDU called genotypes'),
                 ('HAS_SAME_CHROM_OPTION',same_n>=1,'Candidate has >=1 selected control on same chromosome; still uses all 8 controls')]
    for typ in sorted(set(context)):
        definitions.append(('CONTEXT_'+typ,context==typ,'Same annotation context; 8 controls per candidate'))
    records=[]
    for name,mask,note in definitions:
        n=int(mask.sum())
        cc=float(candidate[mask].mean());rr=float(control[mask].mean());dd=float(diff[mask].mean())
        lo,hi=ci_bootstrap(diff[mask],rng)
        records.append({'analysis':name,'candidate_count':n,'control_count':n*8,
            'T_candidate_mean_abs_AF_difference':cc,'T_control_mean_abs_AF_difference':rr,
            'candidate_minus_control_abs_AF_difference':dd,'difference_percentage_points':100*dd,
            'bootstrap_95pct_CI_low':lo,'bootstrap_95pct_CI_high':hi,
            'bootstrap_repetitions':B,'interpretation':'EXPLORATORY_DESCRIPTIVE_NOT_CALIBRATED_P_VALUE',
            'notes':note})
    out=pd.DataFrame(records)
    OUT.mkdir(parents=True,exist_ok=True)
    out.to_csv(OUT/'stage7_1_context_QC_sensitivity.tsv',sep='\t',index=False,float_format='%.12g')
    detail=pd.DataFrame({'rsID':candidate_ids,'CHROM':chr_,'genomic_context':context,
        'GDU_all_called_in_candidate_and_8_controls':gdu_ok.astype(int),
        'n_same_chrom_controls':same_n,
        'candidate_abs_delta_AF':candidate,
        'matched_8_control_mean_abs_delta_AF':control,
        'candidate_minus_control_abs_delta_AF':diff})
    detail.to_csv(OUT/'stage7_1_per_candidate_diagnostics.tsv',sep='\t',index=False,float_format='%.12g')
    report={'stage':'7.1_EXPLORATORY_CONTEXT_QC_SENSITIVITY',
        'n_candidates':987,'n_controls':7896,'random_seed':SEED,'bootstrap_replicates':B,
        'main_effect_reproduced':float(diff.mean()),
        'n_candidates_by_context':dict(Counter(context)),
        'candidate_with_any_same_chrom_matched_control':int((same_n>0).sum()),
        'candidate_and_all_controls_GDU_97_of_97':int(gdu_ok.sum()),
        'all_subgroup_CI_cover_zero':bool(((out.bootstrap_95pct_CI_low<=0)&(out.bootstrap_95pct_CI_high>=0)).all()),
        'source_SHA256':{k:sha256(v) for k,v in paths.items()},
        'interpretation_limitations':[
            'CIs are SNP-cluster bootstrap on frozen matched controls; do not account for cross-platform callability or uncertain LD.',
            'Subgroups are not multiple-testing adjusted and results are exploratory; no enrichment p-values are claimed.',
            'No per-population EUR analysis is done here: that requires individual EUR dosages for *controls* as well.',
            'The HAS_SAME_CHROM_OPTION subgroup keeps all 8 controls; stage6.1 also reports a distinct same-chrom-only estimate.',
            'Genomic context labels derive from GDU ANN; uneven density and ascertainment remain.',
        ],'status':'COMPLETED_DESCRIPTIVE_CONTEXT_QC_SENSITIVITY'}
    (OUT/'stage7_1_summary.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        sub=out[out.analysis.str.startswith('CONTEXT_')].sort_values('candidate_count',ascending=True)
        y=np.arange(len(sub))
        f,ax=plt.subplots(figsize=(9.3,4.8))
        c=sub['difference_percentage_points'].to_numpy()
        low=sub['bootstrap_95pct_CI_low'].to_numpy()*100
        high=sub['bootstrap_95pct_CI_high'].to_numpy()*100
        ax.errorbar(c,y,xerr=np.vstack((c-low,high-c)),fmt='o',capsize=3)
        ax.axvline(0,linestyle='--',linewidth=1)
        ax.set_yticks(y,[f"{name.replace('CONTEXT_','')} (n={n})" for name,n in zip(sub.analysis,sub.candidate_count)])
        ax.set_xlabel('Candidate minus matched background (percentage points)')
        ax.set_title('Stage 7.1: Genomic-context sensitivity (cluster bootstrap 95% CI)')
        ax.grid(axis='x',alpha=0.25)
        f.tight_layout()
        f.savefig(OUT/'stage7_1_context_effects.svg')
        f.savefig(OUT/'stage7_1_context_effects.png',dpi=170)
        plt.close(f)
        report['plot_status']='CREATED'
    except ImportError:
        report['plot_status']='SKIPPED_MATPLOTLIB_NOT_INSTALLED'
    (OUT/'stage7_1_summary.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print('\n=== STAGE 7.1 CONTEXT AND QC SENSITIVITY COMPLETE ===')
    print(out[['analysis','candidate_count','difference_percentage_points','bootstrap_95pct_CI_low','bootstrap_95pct_CI_high']].to_string(index=False))
    print('Status',report['status'])
    print('Results',OUT)

if __name__=='__main__':run()
