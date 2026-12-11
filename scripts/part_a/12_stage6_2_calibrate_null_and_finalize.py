#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA · Part A · Stage 6.2 (2026-11-05)

Independent audit of 6.1, plus a DIAGNOSTIC within-set nine-label reference.
The latter has a valid randomization-test interpretation ONLY IF candidate and
all 8 controls are exchangeable within every matched stratum. That assumption
is NOT established here, so no calibrated permutation p-value is reported.

Required: Python 3, numpy, pandas (existing scientific Python environment).
Does not change frozen matched_background.tsv. No GDS reads.
"""
from __future__ import annotations
import csv
import hashlib
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
BASE = ROOT / 'STAGE5_MATCHED_BACKGROUND_RESULTS'
FROZEN = BASE / 'STAGE5_10_FROZEN_BACKGROUND'
OUTPUT = BASE / 'STAGE6_2_CALIBRATION'
SEED = 20261106
B_NULL = 20000
B_BOOT = 10000


def require(filename: str, places=None) -> Path:
    places = places if places is not None else (FROZEN, BASE, ROOT)
    for folder in places:
        path = folder / filename
        if path.is_file():
            return path
    raise FileNotFoundError(f'File {filename!r} not found in: {places}')


def sha256(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def check(test: bool, why: str):
    if not test:
        raise ValueError('AUDIT FAILED: ' + why)


def run():
    paths = {
        'background': require('matched_background.tsv'),
        'frozen_summary': require('step5_10_freeze_summary.json'),
        'stage6_1': require('stage6_1_results.json'),
        'stage6_1_contrasts': require('stage6_1_candidate_matched_contrasts.tsv'),
        'stage6_1_null': require('stage6_1_empirical_null_distribution.tsv'),
        'stage4': require('allele_frequencies_LD_representatives.tsv',
                          (ROOT, ROOT/'STAGE4_FREQUENCIES_RESULTS')),
        'LD_sites': require('step5_9C_EUR_LD_sites_expanded.tsv',
                            (BASE/'STAGE5_9C_EXPANDED_EUR_LD', ROOT)),
    }
    for name, path in paths.items():
        print('Input:', name, path)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    panel = pd.read_csv(paths['background'], sep='\t', dtype={'candidate_rsID':'string'})
    contrasts = pd.read_csv(paths['stage6_1_contrasts'], sep='\t', dtype={'rsID':'string'})
    old_null = pd.read_csv(paths['stage6_1_null'], sep='\t')
    stage4 = pd.read_csv(paths['stage4'], sep='\t', dtype={'rsID':'string'})
    ld = pd.read_csv(paths['LD_sites'], sep='\t')
    with paths['frozen_summary'].open(encoding='utf-8') as f: frozen = json.load(f)
    with paths['stage6_1'].open(encoding='utf-8') as f: prev = json.load(f)

    # Baseline validity and correspondence, not a substitute for full site callability audit.
    check(len(panel)==7896 and panel['candidate_rsID'].nunique()==987, '987x8 panel')
    check((panel.groupby('candidate_rsID').size()==8).all(), '8 controls per candidate')
    check(panel['control_SITE_KEY'].nunique()==7896, 'duplicate control site')
    check(panel['control_LD_component_id'].nunique()==7896, 'duplicate control LD component')
    check(panel.groupby('candidate_rsID')['candidate_SITE_KEY'].nunique().eq(1).all(), 'candidate site mapping')
    check(panel['candidate_SITE_KEY'].nunique()==987, 'candidate site count')
    check(set(panel['candidate_GDU_ANN_context'])==set(panel['control_GDU_ANN_context']), 'context set')
    check((panel['candidate_GDU_ANN_context']==panel['control_GDU_ANN_context']).all(), 'context differs within pair')
    check(np.all(np.abs(panel['candidate_EUR_MAF']-panel['control_EUR_MAF'])<=0.00500001), 'EUR MAF tolerance')
    check((panel['distance_to_nearest_candidate_bp']>1000000).all(), '1 Mb candidate exclusion')
    check((panel['candidate_GDU_n_called_DP10_GQ20']>=93).all(), 'GDU candidate call count')
    check((panel['control_GDU_n_called_after_DP_GQ']>=93).all(), 'GDU control call count')
    check((panel['control_EUR_n_called']>=478).all(), 'EUR control call count')
    check(len(contrasts)==987 and contrasts['rsID'].nunique()==987, '6.1 contrast matrix')
    check(len(old_null)==20000 and old_null['draw'].nunique()==20000, '6.1 reference draws')
    check(len(stage4)==987 and stage4['rsID'].nunique()==987, 'Stage4 candidate estimates')

    panel_sha=sha256(paths['background'])
    check(panel_sha==frozen['matched_background_SHA256']==prev['matched_background_SHA256'], 'frozen panel SHA-256')
    ldcomponents=ld.set_index('SITE_KEY')['EUR_LOCAL_LD_COMPONENT_ID']
    check(panel['control_SITE_KEY'].isin(ldcomponents.index).all() and panel['candidate_SITE_KEY'].isin(ldcomponents.index).all(), 'LD site presence')
    cand_components=set(panel['candidate_SITE_KEY'].drop_duplicates().map(ldcomponents))
    check(len(cand_components)==987, 'candidate LD components repeat')
    check(not cand_components.intersection(set(panel['control_LD_component_id'])), 'candidate-control LD component overlap')
    check(np.array_equal(panel['control_LD_component_id'].to_numpy(),panel['control_SITE_KEY'].map(ldcomponents).to_numpy()), 'LD component IDs wrong')

    # Reconcile precisely with Stage 6.1 candidate-level contrast table.
    panel=panel.sort_values(['candidate_rsID','control_option']).reset_index(drop=True)
    cids=panel['candidate_rsID'].drop_duplicates().tolist()
    mat_ctrl=(np.abs(panel['control_GDU_ALT_AF_after_DP_GQ'].to_numpy(dtype=float)-
                     panel['control_EUR_ALT_AF'].to_numpy(dtype=float))).reshape(987,8)
    ctrl_group_means=mat_ctrl.mean(axis=1)
    c_by_id=contrasts.set_index('rsID').loc[cids]
    s4_by_id=stage4.set_index('rsID').loc[cids]
    cand=c_by_id['candidate_abs_delta_AF'].to_numpy(dtype=float)
    check(np.max(np.abs(cand-s4_by_id['abs_delta_AF_GDU_EUR'].to_numpy(dtype=float)))<2e-7,'Stage4 vs 6.1 candidates')
    check(np.max(np.abs(ctrl_group_means-c_by_id['mean_8_matched_controls_abs_delta_AF'].to_numpy(dtype=float)))<1e-6,'6.1 control group means')
    contrast=cand-ctrl_group_means
    check(np.max(np.abs(contrast-c_by_id['candidate_minus_control_mean'].to_numpy(dtype=float)))<1e-6,'candidate-specific contrast')
    T_cand=float(cand.mean()); T_ctrl=float(mat_ctrl.mean()); diff=float(contrast.mean())
    check(abs(T_cand-prev['candidate_mean_abs_delta_AF'])<2e-8, 'Stage6.1 main candidate estimate')
    check(abs(T_ctrl-prev['control_mean_abs_delta_AF'])<2e-8, 'Stage6.1 main reference estimate')
    check(abs(diff-prev['candidate_minus_control_mean_abs_delta_AF'])<2e-8, 'Stage6.1 main contrast')

    oldref=old_null['mean_abs_delta_AF'].to_numpy(dtype=float)
    old_tail=(int(np.count_nonzero(oldref>=T_cand))+1)/(len(oldref)+1)
    check(abs(old_tail-prev['empirical_upper_tail_probability_candidate_at_least_as_divergent'])<1e-9, 'conditional tail probability')
    check(abs(float(oldref.mean())-prev['reference_draw_mean'])<1e-7, 'conditional draw mean')

    # Hypothetical null: each of 9 SNPs can be assigned candidate label with
    # equal 1/9 probability independently over 987 strata. This is a diagnostic
    # *only*, since actual literature SNPs were intentionally selected and are
    # not known exchangeable with unrelated GDU-ascertained controls.
    rng=np.random.default_rng(SEED)
    nine=np.column_stack((cand,mat_ctrl))
    hypothetical=np.empty(B_NULL, dtype=np.float64)
    ridx=np.arange(987)
    for j in range(B_NULL):
        hypothetical[j]=nine[ridx,rng.integers(0,9,size=987)].mean()
    hyp_ge=int(np.count_nonzero(hypothetical>=T_cand))
    hyp_tail=(hyp_ge+1)/(B_NULL+1)
    # Plus-one is a valid finite-simulation convention under VALID exchangeability,
    # but does NOT itself establish exchangeability. See Phipson & Smyth (2010).

    # Bootstrap over the 987 LD-thinned matched clusters. This only captures
    # across-SNP variation under fixed candidate/control assignments.
    bootstrap=np.empty(B_BOOT)
    for j in range(B_BOOT):
        ii=rng.integers(0,987,size=987)
        bootstrap[j]=contrast[ii].mean()
    ci_low,ci_high=[float(x) for x in np.quantile(bootstrap,[0.025,0.975])]

    same_chrom=np.array(panel['candidate_SITE_KEY'].str.split(':').str[0]==panel['control_CHROM'].astype(str))
    candidate_sample=panel.drop_duplicates('candidate_rsID')
    # Absolute distribution difference between chromosome shares
    chromrows=[]
    for c in range(1,23):
        can_n=int((candidate_sample['candidate_SITE_KEY'].str.split(':').str[0]==str(c)).sum())
        ctr_n=int((panel['control_CHROM'].astype(str)==str(c)).sum())
        chromrows.append((str(c),can_n,ctr_n,100*(ctr_n/7896-can_n/987)))
    chrom_max=max(abs(r[3]) for r in chromrows)

    assumptions=[
        ('Exact GRCh38 CHROM:POS:REF:ALT matching across cohorts','verified_in_previous_stage_5.10','Source harmonization and audit; checked frozen panel SHA256'),
        ('Eight matched controls per candidate; unique control LD components','passed_internal_checks','987x8; 7896 unique sites and components in measured EUR panel'),
        ('EUR MAF within 0.005 and matching annotated context','passed_internal_checks','Per candidate-control pair'),
        ('Genotype completeness comparable across cohorts','partially_supported','EUR all 503 called in this panel; GDU >=93/97; EUR DP/GQ and FILTER/QUAL not available'),
        ('Chromosome balance and within-set chromosomal alignment','not_established','Only '+str(int(same_chrom.sum()))+' of 7896 pairs have the same chromosome; maximum gap '+str(round(chrom_max,6))+' pp'),
        ('Uniformly measured genome-wide LD density/LD score','not_established','EUR LD threshold graph only from 36250 selected sites, not uniform full-genome LD scores'),
        ('Candidate and control exchangeability under label permutation','not_established','Literature candidates are non-random functionally ascertained loci; controls GDU ascertainment + other unmeasured covariates'),
        ('Conditional control-only resampling distribution exists','verified','Original 20000 one-of-eight reference replicates; fixed candidate outcome'),
        ('Conditional control-only tail is a calibrated null p-value','not_established','Candidate outcomes never generated under this reference mechanism; exchangeability unproven'),
        ('Within-set 9-label randomization produces a valid null p-value','only_if_exchangeability','Re-labeling candidate in each group is hypothetical; real labels not randomized/exchangeable'),
        ('95% candidate-level bootstrap includes technical uncertainty','not_established','Resamples loci, not sample-level population relatedness, platforms or ascertainment'),
    ]

    summary={
        'stage':'6.2_NULL_MODEL_AUDIT_AND_EXPLORATORY_FINALIZATION',
        'audit_status':'PASS_INTERNAL_RECONCILIATION',
        'classification':'EXPLORATORY_MATCHED_REFERENCE_NOT_CALIBRATED_SIGNIFICANCE_TEST',
        'n_candidates':987,'controls_per_candidate':8,'n_control_sites':7896,
        'T_GC_mean_abs_delta_AF':T_cand,
        'T_control_mean_abs_delta_AF':T_ctrl,
        'T_GC_minus_reference':diff,
        'T_GC_minus_reference_percentage_points':100*diff,
        'stage6_1_reference_draws':len(oldref),
        'stage6_1_reference_ge_observed':int(np.count_nonzero(oldref>=T_cand)),
        'conditional_control_only_upper_tail_score':old_tail,
        'conditional_control_only_tail_is_calibrated_p_value':False,
        'working_null_assumption':'hypothetical 1-in-9 candidate label independently exchangeable within each matched stratum',
        'working_null_exchangeability_confirmed':False,
        'working_null_label_randomization_draws':B_NULL,
        'working_null_label_randomization_tail_score_not_calibrated':hyp_tail,
        'working_null_label_randomization_ge_observed':hyp_ge,
        'working_null_mean':float(hypothetical.mean()),
        'working_null_95pct_central_range':[float(v) for v in np.quantile(hypothetical,[0.025,0.975])],
        'cluster_bootstrap_replicates':B_BOOT,
        'cluster_bootstrap_95pct_CI_for_difference':[ci_low,ci_high],
        'original_stage6_1_cluster_bootstrap_CI':list(prev['bootstrap_95percent_CI_candidate_minus_mean_8_controls'].values()),
        'candidate_control_same_chromosome_pairs':int(same_chrom.sum()),
        'max_absolute_chromosome_gap_pp':chrom_max,
        'sample_GDU_called_candidate_mean':float(candidate_sample['candidate_GDU_n_called_DP10_GQ20'].mean()),
        'sample_GDU_called_control_mean':float(panel['control_GDU_n_called_after_DP_GQ'].mean()),
        'calibrated_p_value':None,
        'reason_no_calibrated_p_value':'Neither the fixed-candidate control-only simulation nor a 9-label randomization gives a calibrated p-value without justified conditional candidate-control exchangeability; chromosome/LD/ascertainment and technical properties are not fully comparable.',
        'qualitative_conclusion':'Observed effect is slightly lower than reference; no excess differentiation in this constructed exploratory panel. Not a proof of equality, no clinical/selection conclusion.',
        'random_seed':SEED,
        'input_SHA256':{k:sha256(v) for k,v in paths.items()},
        'references':[
            {'citation':'Phipson B, Smyth GK. 2010. Permutation P-values Should Never Be Zero. Stat Appl Genet Mol Biol 9:Article39.','doi':'10.2202/1544-6115.1585'},
            {'citation':'Rosenbaum PR. 1988. Permutation Tests for Matched Pairs with Adjustments for Covariates. JRSS Series C 37:401–411.','doi':'10.2307/2347314'}
        ]
    }
    pd.DataFrame([{'METRIC':k,'VALUE':str(v) if v is not None else 'NA'} for k,v in summary.items()
                  if k not in ['input_SHA256','references','working_null_95pct_central_range','cluster_bootstrap_95pct_CI_for_difference','original_stage6_1_cluster_bootstrap_CI']]
                ).to_csv(OUTPUT/'stage6_2_audit_metrics.tsv',sep='\t',index=False)
    pd.DataFrame(assumptions,columns=['ASSUMPTION','EVALUATION','EVIDENCE']).to_csv(OUTPUT/'stage6_2_null_model_assumptions.tsv',sep='\t',index=False)
    pd.DataFrame({'draw':np.arange(1,B_NULL+1),
                  'mean_abs_delta_AF_assuming_9_label_exchangeability':hypothetical}
                ).to_csv(OUTPUT/'stage6_2_working_null_distribution.tsv',sep='\t',index=False,float_format='%.12f')
    pd.DataFrame(chromrows,columns=['CHROM','n_candidates','n_controls','control_minus_candidate_pp']).to_csv(
        OUTPUT/'stage6_2_chromosome_imbalance.tsv',sep='\t',index=False)
    pd.DataFrame([{
        'n_candidates':987,'n_controls':7896,'endpoint':'mean_abs_GDU_minus_EUR_ALT_AF',
        'candidate_mean':T_cand,'reference_mean':T_ctrl,'difference':diff,
        'difference_percentage_points':100*diff,
        'conditional_reference_draws':20000,
        'conditional_upper_tail_score_not_p_value':old_tail,
        'hypothetical_nine_label_tail_NOT_CALIBRATED':hyp_tail,
        'bootstrap_CI_low':ci_low,'bootstrap_CI_high':ci_high,
        'calibrated_p_value':'NA',
        'interpretation':'No observed enrichment relative to the selected reference; inferential p-value not calibrated.'
    }]).to_csv(OUTPUT/'population_test_results.tsv',sep='\t',index=False,float_format='%.12g')
    (OUTPUT/'stage6_2_results.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')

    notes=f'''# DIPLOMA · Частина A · Етап 6.2 — науковий аудит нульової моделі

**Дата:** 5 листопада 2026. Статус: аудит успішний, статистичний висновок **лише пошуковий (exploratory)**.

## Незалежно відтворені числа

- 987 кандидатів; 8 контрольних SNP на кожен; 7896 унікальних контролів.
- Попередньо визначена статистика `mean(|AF_GDU - AF_EUR|)` кандидатів: {T_cand:.10f}.
- Та сама статистика фонового набору: {T_ctrl:.10f}.
- Різниця кандидат мінус фон: {diff:.10f} ({100*diff:.6f} відсоткового пункту).
- У **20 000 попередніх** draw-ів, по одному з восьми контролів на кандидатний слот, умовна частка `T_ref >= T_GC`: **{old_tail:.9f}** (із конвенцією +1).
- 10 000 нових кластерних бутстрепів за кандидатами дають умовний 95% percentile CI різниці: **[{ci_low:.8f}; {ci_high:.8f}]**. Цей інтервал не містить усієї технічної чи популяційної невизначеності.

## Діагностика альтернативного нульового припущення

У 20 000 **діагностичних** ітерацій кожен із 987 наборів трактували як 9 SNP, з яких рівноймовірно вибирається 1 із 9 як *умовний кандидат*. Частка верхнього хвоста (+1) = **{hyp_tail:.9f}**. Такий тест був би умовним рандомізаційним тестом **лише якщо 9 міток справді обмінні** за всіма прогностично важливими коваріатами. Тут це не доведено: GC-кандидати відібрані з функціональних публікацій; контролі підібрані алгоритмічно, переважно не з тієї самої хромосоми, та походять із GDU-ascertained variant pool. Тому **{hyp_tail:.6f} не позначати як каліброване p-value**.

## Головне методологічне розмежування

1. Контроль-only draw із 8 відповідників характеризує *умовний розподіл референсної статистики за фіксованих кандидатів*. Він **не переставляє мітки** випадковим механізмом нульової гіпотези. Число {old_tail:.6f} — tail score, а не строгий p-value.
2. Перестановка 9 міток — інша, **гіпотетична** нульова модель. Вона не стає валідною лише від того, що чисельно дає високий tail score.
3. Матчинг EUR MAF ±0,005 і контексту, фільтр відстані >1 Mb, локальна EUR LD-перевірка r²≥0,8 та call-rate вимоги пройдені. Але chromosome matching, повний genome-wide LD-score matching і технічна зіставність BGISEQ/Illumina не встановлені.
4. Тому не заявляємо ні відсутність GC-специфічних біологічних ефектів, ні природний добір, ні клінічну різницю між популяціями. Лише: **за обраного matched-background не спостерігається надлишку середньої абсолютної диференціації**.

## Статус щодо плану

Етап 6.2 перевіряє калібровку і документує, чому **неможливо обґрунтувати каліброване p-value на наявній панелі**. Інференційна частина первинного плану не може бути заявлена як повністю реалізована. Водночас описове / пошукове matched-reference дослідження виконано та відтворено. Для етапу 7 потрібні підгрупи EUR (включно з контролями), літературні типи SNP, різні LD-правила, технічні обмеження та підсумкова інтерпретація.

## Файли

- `population_test_results.tsv`: головна статистика, CI, дві некалібровані хвостові частки, поле `calibrated_p_value = NA`.
- `stage6_2_results.json`: повний аудит із SHA256.
- `stage6_2_null_model_assumptions.tsv`: стан ключових припущень.
- `stage6_2_working_null_distribution.tsv`: діагностичні 20 000 реалізацій нульової моделі з 9 мітками.
- `stage6_2_chromosome_imbalance.tsv`: залишкова хромосомна незбігальність.
- `stage6_2_audit_metrics.tsv`: перевірені значення для журналу відтворюваності.

## Наукові джерела (методологія)

- Phipson B., Smyth G. K. (2010). *Permutation P-values Should Never Be Zero: Calculating Exact P-values When Permutations Are Randomly Drawn.* **Statistical Applications in Genetics and Molecular Biology** 9:Article 39. DOI: 10.2202/1544-6115.1585.
- Rosenbaum P. R. (1988). *Permutation Tests for Matched Pairs with Adjustments for Covariates.* **Journal of the Royal Statistical Society Series C** 37(3):401–411. DOI: 10.2307/2347314.
'''
    (OUTPUT/'README_STAGE6_2_UA.md').write_text(notes,encoding='utf-8')

    print('\n=== STAGE 6.2 NULL MODEL AUDIT COMPLETE ===')
    for name in ('audit_status','n_candidates','n_control_sites','T_GC_mean_abs_delta_AF',
                 'T_control_mean_abs_delta_AF','T_GC_minus_reference',
                 'conditional_control_only_upper_tail_score',
                 'working_null_label_randomization_tail_score_not_calibrated',
                 'cluster_bootstrap_95pct_CI_for_difference','calibrated_p_value'):
        print(f'{name}: {summary[name]}')
    print('IMPORTANT: no calibrated permutation p-value is justified.')
    print('Output:',OUTPUT)

if __name__=='__main__':
    run()
