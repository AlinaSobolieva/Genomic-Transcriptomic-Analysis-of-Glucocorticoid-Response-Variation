#!/usr/bin/env python3
# DIPLOMA Part A, Stage 5.4 (distance-only safety screen)
# Filters preliminary candidate-control options against ALL mapped literature
# candidate positions (including candidates excluded by earlier genotype QC).
# This is NOT a computed-LD test or a final matched-background design.
# Python 3.9+ standard library; no additional packages required.

from __future__ import annotations

import bisect
import collections
import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'STAGE5_MATCHED_BACKGROUND_RESULTS'
OPTION_SOURCES = [OUT / 'step5_preLD_control_options.tsv', ROOT / 'step5_preLD_control_options.tsv']
MAPPING_SOURCES = [
    ROOT / 'GDU_1120_RESULTS' / 'STEP2_GRCh38_MAPPING' / 'candidate_1120_GRCh38_GDU_coordinate_audit.tsv',
    ROOT / 'candidate_1120_GRCh38_GDU_coordinate_audit.tsv',
]
EXCLUSION_BP = 1_000_000
EXPECTED_CANDIDATES = 1011


def choose_existing(paths, label):
    for p in paths:
        if p.is_file():
            return p
    raise FileNotFoundError(f'Missing {label}. Looked in:\n' + '\n'.join(map(str, paths)))


def chrom_normalize(x):
    x = str(x).strip().removeprefix('chr').removeprefix('CHR')
    if not x.isdigit() or not 1 <= int(x) <= 22:
        return None
    return str(int(x))


def sha256(p):
    hasher = hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            hasher.update(chunk)
    return hasher.hexdigest()


def load_mapped_candidate_positions(p):
    by_chrom = collections.defaultdict(set)
    by_rs = set()
    with p.open('r', encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for r in reader:
            chrom = chrom_normalize(r['GRCh38_chr'])
            pos = str(r['GRCh38_start_1based']).strip()
            if chrom is None or not pos.isdecimal() or int(pos) < 1:
                continue
            by_chrom[chrom].add(int(pos))
            by_rs.add(r['rsID'])
    if len(by_rs) < 1000:
        raise RuntimeError('Too few candidate coordinates in the mapping file; refusing unsafe screening')
    return {chrom: sorted(sites) for chrom, sites in by_chrom.items()}, len(by_rs)


def closest_distance(pos, ordered_positions):
    if not ordered_positions:
        return None
    j = bisect.bisect_left(ordered_positions, pos)
    distances = []
    if j < len(ordered_positions):
        distances.append(abs(pos - ordered_positions[j]))
    if j > 0:
        distances.append(abs(pos - ordered_positions[j - 1]))
    return min(distances)


def write_table(path, columns, records):
    with path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(records)


def main():
    OPTIONS = choose_existing(OPTION_SOURCES, 'step5_preLD_control_options.tsv')
    MAPPING = choose_existing(MAPPING_SOURCES, 'full 1120-SNP Ensembl mapping')
    OUT.mkdir(parents=True, exist_ok=True)

    sites, mapped_rsids = load_mapped_candidate_positions(MAPPING)
    n_unique_positions = sum(map(len, sites.values()))
    print(f'Mapped candidate rsIDs: {mapped_rsids}; unique positions: {n_unique_positions}')
    print('Filtering pre-LD options against +/-1Mb of ANY mapped literature candidate...')

    options_out = OUT / 'step5_4_control_options_after_1Mb.tsv'
    coverage_out = OUT / 'step5_4_candidate_coverage.tsv'
    controls_out = OUT / 'step5_4_unique_control_sites_after_1Mb.tsv'
    summary_out = OUT / 'step5_4_distance_screen_summary.json'

    counts_before = collections.Counter()
    counts_after = collections.Counter()
    candidate_attributes = {}
    controls = {}
    total_before = 0
    excluded_rows = 0
    with OPTIONS.open('r', encoding='utf-8-sig', newline='') as src, options_out.open('w', encoding='utf-8', newline='') as dest:
        reader = csv.DictReader(src, delimiter='\t')
        input_cols = reader.fieldnames
        needed = ['candidate_rsID', 'control_CHROM', 'control_POS_GRCh38', 'control_REF', 'control_ALT']
        if input_cols is None or any(k not in input_cols for k in needed):
            raise ValueError('Input options file lacks required fields')
        cols = input_cols + ['distance_to_nearest_mapped_candidate_bp', 'screen_status']
        w = csv.DictWriter(dest, fieldnames=cols, delimiter='\t')
        w.writeheader()
        cache = {}
        for record in reader:
            total_before += 1
            rsid = record['candidate_rsID']
            counts_before[rsid] += 1
            candidate_attributes.setdefault(rsid, {
                'CHROM': record.get('candidate_CHROM', ''),
                'POS_GRCh38': record.get('candidate_POS_GRCh38', ''),
                'genomic_context': record.get('control_GDU_ANN_context', ''),
            })
            ch = chrom_normalize(record['control_CHROM'])
            if ch is None:
                raise ValueError('Non-autosomal control in preliminary options: ' + str(record['control_CHROM']))
            pos = int(record['control_POS_GRCh38'])
            key = (ch, pos)
            if key not in cache:
                cache[key] = closest_distance(pos, sites.get(ch, ()))
            d = cache[key]
            if d is not None and d <= EXCLUSION_BP:
                excluded_rows += 1
                continue
            record['distance_to_nearest_mapped_candidate_bp'] = '' if d is None else str(d)
            record['screen_status'] = 'PASS_1MB_DISTANCE_SCREEN_NOT_LD_TESTED'
            w.writerow(record)
            counts_after[rsid] += 1
            control_key = (ch, pos, record['control_REF'], record['control_ALT'])
            controls[control_key] = {
                'CHROM': ch,
                'POS_GRCh38': str(pos),
                'REF': record['control_REF'],
                'ALT': record['control_ALT'],
                'min_distance_to_any_mapped_candidate_bp': '' if d is None else str(d),
            }
    if len(counts_before) != EXPECTED_CANDIDATES or total_before != 100230:
        raise RuntimeError(f'Unexpected input: {len(counts_before)} candidates / {total_before} options; review sources')
    all_rsids = sorted(counts_before)
    coverage = []
    for r in all_rsids:
        a = candidate_attributes[r]
        coverage.append({
            'candidate_rsID': r,
            'candidate_CHROM': a['CHROM'],
            'candidate_POS_GRCh38': a['POS_GRCh38'],
            'options_before_screen': counts_before[r],
            'options_after_screen': counts_after[r],
            'excluded_by_1Mb_screen': counts_before[r] - counts_after[r],
            'status': 'DISTANCE_SCREEN_OPTIONS_AVAILABLE' if counts_after[r] else 'NO_OPTIONS_AFTER_DISTANCE_SCREEN',
        })
    write_table(coverage_out, list(coverage[0]), coverage)
    unique_rows = sorted(controls.values(), key=lambda r: (int(r['CHROM']), int(r['POS_GRCh38']), r['REF'], r['ALT']))
    write_table(controls_out, ['CHROM', 'POS_GRCh38', 'REF', 'ALT', 'min_distance_to_any_mapped_candidate_bp'], unique_rows)
    summary = {
        'stage': '5.4_CONSERVATIVE_DISTANCE_SCREEN_ONLY_NOT_MEASURED_LD',
        'created_utc': datetime.now(timezone.utc).isoformat(),
        'candidate_Ensembl_mapped_rsIDs_screened': mapped_rsids,
        'candidate_unique_positions_screened': n_unique_positions,
        'exclusion_window_bp_inclusive': EXCLUSION_BP,
        'n_candidates_in_preLD_options': len(counts_before),
        'n_candidates_remaining_with_options': sum(n > 0 for n in counts_after.values()),
        'options_before': total_before,
        'options_excluded_near_any_literature_candidate': excluded_rows,
        'options_remaining': total_before - excluded_rows,
        'unique_control_variants_remaining': len(controls),
        'minimum_remaining_options_per_candidate': min(counts_after.get(x, 0) for x in all_rsids),
        'maximum_remaining_options_per_candidate': max(counts_after.get(x, 0) for x in all_rsids),
        'input_sha256': {OPTIONS.name: sha256(OPTIONS), MAPPING.name: sha256(MAPPING)},
        'IMPORTANT': [
            'Distance screening is not a genotype-based LD test and does not prove LD independence.',
            'Long-range LD, control-control LD, and LD-density matching remain to be evaluated.',
            'Do not use GDU–EUR delta_AF to select controls.',
            'EUR per-genotype DP/GQ and site FILTER/QUAL are missing from the selected GDS.',
            'Balance diagnostics, matched_background.tsv, and Stage6 inference NOT DONE.'
        ]
    }
    with summary_out.open('w', encoding='utf-8') as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    print('\n=== STAGE 5.4 DISTANCE SCREEN COMPLETE ===')
    print('Screened mapped candidate rsIDs:', mapped_rsids)
    print('Remaining candidate-control options:', summary['options_remaining'])
    print('Unique controls:', summary['unique_control_variants_remaining'])
    print('Candidates with options:', summary['n_candidates_remaining_with_options'])
    print('Minimum options per candidate:', summary['minimum_remaining_options_per_candidate'])
    print('Saved outputs:', OUT)
    print('IMPORTANT: LD genotype test and final matching are NOT complete.')


if __name__ == '__main__':
    main()
