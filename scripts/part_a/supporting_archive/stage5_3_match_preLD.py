#!/usr/bin/env python3
# DIPLOMA, Part A, Stage 5.3 — candidate-to-background MAF/context matching
# Generates OPTIONS for subsequent LD evaluation, not final matched_background.tsv.
# Python standard library only. Does not use GDU-vs-EUR delta_AF in matching.

from __future__ import annotations

import bisect
import collections
import csv
import hashlib
import json
import math
import os
import pathlib
import statistics
import sys
from datetime import datetime, timezone

ROOT = pathlib.Path(__file__).resolve().parent
OUT = ROOT / 'STAGE5_MATCHED_BACKGROUND_RESULTS'
P_POOL = OUT / 'step5_GDU_background_pool_preEUR.tsv'
P_TARGETS = OUT / 'step5_candidate_matching_targets.tsv'
P_EUR = OUT / 'step5_EUR_background_sites_preQC.tsv'

N_EUR = 503
MIN_EUR_CALLED = math.ceil(N_EUR * 0.95)  # 478
MAF_CALIPER = 0.005
MAX_OPTIONS_PER_CANDIDATE = 100


def load_tsv(p):
    if not p.is_file():
        raise FileNotFoundError(f'Missing input: {p}')
    with p.open('r', encoding='utf-8-sig', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def sha256(p):
    h = hashlib.sha256()
    with p.open('rb') as fh:
        for buf in iter(lambda: fh.read(1 << 20), b''):
            h.update(buf)
    return h.hexdigest()


def chr_clean(v):
    return str(v).removeprefix('chr').removeprefix('CHR')


def allele_key(chrom, pos, ref, alt):
    return (chr_clean(chrom), int(pos), ref.strip().upper(), alt.strip().upper())


def sitekey(row):
    return allele_key(row['CHROM'], row['POS_GRCh38'], row['REF'], row['ALT'])


def fnum(v):
    if v in ('', 'NA', 'NaN', 'nan', 'None', '.'):
        return None
    x = float(v)
    return x if math.isfinite(x) else None


def writerows(p, header, rows):
    with p.open('w', encoding='utf-8', newline='') as h:
        w = csv.DictWriter(h, fieldnames=header, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def main():
    OUT.mkdir(exist_ok=True)
    print('Loading local Step 5 inputs...')
    targets = load_tsv(P_TARGETS)
    pool = load_tsv(P_POOL)
    eur = load_tsv(P_EUR)
    if len(targets) != 1011 or len(pool) != 188994:
        raise ValueError(f'Unexpected row counts: candidates={len(targets)}, GDU pool={len(pool)}')

    eur_map = {}
    for r in eur:
        parts = [v.strip().upper() for v in r['ALLELES'].split(',')]
        if len(parts) != 2 or len(parts[0]) != 1 or len(parts[1]) != 1 or not all(v in 'ACGT' for v in parts):
            continue
        key = allele_key(r['CHROM'], r['POS'], parts[0], parts[1])
        if key in eur_map:
            # Never arbitrarily choose among duplicate exact allele records.
            eur_map[key] = None
        else:
            eur_map[key] = r

    all_candidate_keys = {sitekey(r) for r in targets}
    # Strictly leave candidate keys out even if a coding bug upstream included them.
    by_context = collections.defaultdict(list)
    unmatched = collections.Counter()
    eur_filter_unknown = 0
    valid_bg = 0
    for r in pool:
        key = sitekey(r)
        if key in all_candidate_keys:
            unmatched['candidate_exclusion'] += 1
            continue
        eu = eur_map.get(key)
        if eu is None:
            unmatched['no_unique_exact_EUR_REF_ALT'] += 1
            continue
        n = fnum(eu['EUR_N_CALLED'])
        af = fnum(eu['EUR_ALT_AF'])
        ac = fnum(eu['EUR_ALT_AC'])
        an = fnum(eu['EUR_AN'])
        if n is None or af is None or ac is None or an is None:
            unmatched['EUR_missing_genotypes_or_multiallelic'] += 1
            continue
        if int(n) < MIN_EUR_CALLED:
            unmatched['EUR_low_call_rate'] += 1
            continue
        if int(an) != 2 * int(n) or not (0 <= ac <= an) or abs(ac / an - af) > 1e-8:
            raise ValueError('EUR AC/AN inconsistency for ' + str(key))
        # Site-level FILTER and QUAL not represented in provided EUR GDS.
        if eu['EUR_FILTER'] in ('NA', '.', '') or eu['EUR_QUAL'] in ('NA', '.', ''):
            eur_filter_unknown += 1
        rec = dict(r)
        rec.update({'EUR_MAF': min(af, 1 - af), 'EUR_ALT_AF': af,
                    'EUR_N_CALLED': int(n), 'EUR_AN': int(an),
                    'EUR_ALT_AC': int(ac)})
        ctx = r['GDU_ANN_context']
        by_context[ctx].append(rec)
        valid_bg += 1

    for ctx in by_context:
        by_context[ctx].sort(key=lambda r: (r['EUR_MAF'], int(r['CHROM']), int(r['POS_GRCh38'])))

    context_mafs = {k: [x['EUR_MAF'] for x in v] for k, v in by_context.items()}
    options = []
    audit = []
    context_summary = collections.defaultdict(lambda: {'candidates': 0, 'options': 0, 'candidate_mafs': [], 'option_mafs': [], 'diffs': []})

    for t in targets:
        tk = sitekey(t)
        re = eur_map.get(tk)
        if re is None:
            raise ValueError('Candidate missing unique exact EUR allele match: ' + str(tk))
        eur_maf = fnum(re['EUR_ALT_AF'])
        n_eur = fnum(re['EUR_N_CALLED'])
        if eur_maf is None or n_eur is None or n_eur < MIN_EUR_CALLED:
            raise ValueError('Candidate EUR genotype data invalid: ' + str(tk))
        eur_maf = min(eur_maf, 1 - eur_maf)
        preliminary = fnum(t['EUR_MAF_preliminary'])
        if preliminary is None or abs(eur_maf - preliminary) > 0.00001:
            raise ValueError('Candidate EUR MAF differs from Stage 4: ' + t['rsID'])
        ctx = t['GDU_ANN_context']
        data = by_context.get(ctx, [])
        maf_values = context_mafs.get(ctx, [])
        left = bisect.bisect_left(maf_values, eur_maf - MAF_CALIPER - 1e-12)
        right = bisect.bisect_right(maf_values, eur_maf + MAF_CALIPER + 1e-12)
        eligible = data[left:right]
        # Matching uses EUR MAF, annotation and existing QC only.
        # No use of GDU AF or GDU-EUR allele frequency differentiation.
        eligible_sorted = sorted(eligible, key=lambda bg: (abs(bg['EUR_MAF'] - eur_maf),
                                int(bg['CHROM']), int(bg['POS_GRCh38'])))
        chosen = eligible_sorted[:MAX_OPTIONS_PER_CANDIDATE]
        ctx_stat = context_summary[ctx]
        ctx_stat['candidates'] += 1
        ctx_stat['candidate_mafs'].append(eur_maf)
        ctx_stat['options'] += len(chosen)
        for j, bg in enumerate(chosen, start=1):
            diff = abs(bg['EUR_MAF'] - eur_maf)
            ctx_stat['option_mafs'].append(bg['EUR_MAF'])
            ctx_stat['diffs'].append(diff)
            options.append({
                'candidate_rsID': t['rsID'],
                'candidate_CHROM': tk[0],
                'candidate_POS_GRCh38': tk[1],
                'candidate_REF': tk[2],
                'candidate_ALT': tk[3],
                'candidate_EUR_MAF': round(eur_maf, 9),
                'candidate_LD_representative': t['LD_representative'],
                'match_rank_by_MAF': j,
                'control_CHROM': bg['CHROM'],
                'control_POS_GRCh38': bg['POS_GRCh38'],
                'control_REF': bg['REF'],
                'control_ALT': bg['ALT'],
                'control_GDU_ANN_context': bg['GDU_ANN_context'],
                'control_EUR_MAF': round(bg['EUR_MAF'], 9),
                'abs_EUR_MAF_difference': round(diff, 9),
                'control_EUR_N_CALLED': bg['EUR_N_CALLED'],
                'control_GDU_N_CALLED_after_DP_GQ': bg['GDU_n_called_DP10_GQ20'],
                'control_GDU_VCF_ID': bg['GDU_VCF_ID'],
                'preliminary_status': 'PRE_LD_ONLY_NOT_FINAL'
            })
        audit.append({
            'candidate_rsID': t['rsID'],
            'CHROM': tk[0], 'POS_GRCh38': tk[1],
            'EUR_MAF': round(eur_maf, 9),
            'GDU_ANN_context': ctx,
            'LD_representative': t['LD_representative'],
            'eligible_controls_within_MAF_caliper': len(eligible),
            'preLD_options_retained': len(chosen),
            'max_abs_maf_diff_selected': (round(max(abs(x['EUR_MAF'] - eur_maf) for x in chosen), 9)
                                           if chosen else ''),
            'status': ('PRE_LD_MATCH_OPTIONS_AVAILABLE' if chosen else 'NO_PRE_LD_MATCH_OPTIONS')
        })

    writerows(OUT / 'step5_preLD_control_options.tsv', list(options[0]) if options else [], options)
    writerows(OUT / 'step5_preLD_candidate_coverage.tsv', list(audit[0]), audit)
    balance = []
    for ctx, st in sorted(context_summary.items()):
        balance.append({'genomic_context': ctx, 'candidate_count': st['candidates'],
                        'preLD_option_rows': st['options'],
                        'mean_candidate_EUR_MAF': round(statistics.mean(st['candidate_mafs']), 8),
                        'mean_option_EUR_MAF': round(statistics.mean(st['option_mafs']), 8),
                        'mean_pairwise_MAF_abs_error': round(statistics.mean(st['diffs']), 8),
                        'maximum_pairwise_MAF_abs_error': round(max(st['diffs']), 8)})
    writerows(OUT / 'step5_preLD_balance_by_context.tsv', list(balance[0]), balance)

    summary = {
        'stage': '5.3_PRE_LD_MATCHING_ONLY',
        'created_utc': datetime.now(timezone.utc).isoformat(),
        'n_candidates': len(targets),
        'background_pool_GDU_preEUR': len(pool),
        'background_exact_REF_ALT_EUR_with_GT_callrate95pct': valid_bg,
        'background_not_in_eligible_pool': dict(unmatched),
        'EUR_site_FILTER_QUAL_unknown_for_n_eligible_background': eur_filter_unknown,
        'EUR_MAF_caliper_absolute': MAF_CALIPER,
        'max_preLD_options_per_candidate': MAX_OPTIONS_PER_CANDIDATE,
        'candidate_count_with_options': sum(int(a['preLD_options_retained']) > 0 for a in audit),
        'min_options_per_candidate': min(int(a['preLD_options_retained']) for a in audit),
        'preLD_candidate_control_option_rows': len(options),
        'unique_control_variants_in_options': len({(o['control_CHROM'],o['control_POS_GRCh38'],o['control_REF'],o['control_ALT']) for o in options}),
        'matching_variables': ['EUR_MAF', 'GDU_ANN_context', 'site_REF_ALT_and_position', 'GDU_existing_DP_GQ_GT_QC', 'EUR_GT_call_rate'],
        'NOT_DONE': ['candidate_control_LD_proxy_exclusion_beyond_20kb', 'control_control_LD_evaluation', 'LD_density_matched', 'technical_platform_callability_equivalence', 'final_matched_background.tsv', 'matched_set_pvalue'],
        'DONT_INTERPRET_AS_FINAL': True,
        'input_sha256': {p.name: sha256(p) for p in [P_POOL, P_TARGETS, P_EUR]},
    }
    with (OUT / 'step5_preLD_matching_summary.json').open('w', encoding='utf-8') as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    print('=== STAGE 5.3 PRE-LD MATCHING COMPLETE ===')
    print('Eligible exact EUR REF/ALT control pool:', valid_bg)
    print('Candidate count:', len(targets))
    print('Candidates with preLD options:', summary['candidate_count_with_options'])
    print('Total candidate/control options:', len(options))
    print('Minimum options per candidate:', summary['min_options_per_candidate'])
    print('UNFINISHED: LD proxy checks, background technical comparability, final matching and balance diagnostics.')
    print('Summary:', OUT / 'step5_preLD_matching_summary.json')


if __name__ == '__main__':
    main()
