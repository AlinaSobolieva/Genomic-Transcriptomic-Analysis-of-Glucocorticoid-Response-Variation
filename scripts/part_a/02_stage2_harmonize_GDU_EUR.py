#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA Part A / Stage 2: reproducible GDU–EUR GRCh38 harmonization.

Runs using Python 3 standard library only (no R, bcftools, pandas required).
Never reads the original ~12 GB GDU VCF or the ~2.5 GB EUR GDS.

Windows PowerShell:
    py -3 "C:/path/to/program\\stage2_harmonize_GDU_EUR.py"

Place this script and EUR_503_sample_population.tsv in the 'program' folder.
Keep previously generated data under GDU_1120_RESULTS and EUR_503_candidates_preQC.tsv
in the program folder. Output: program/STAGE2_FINAL_RESULTS/.

This is VARIANT HARMONIZATION, not genotype/variant quality filtering.
No missing variant is interpreted as AF=0; no matched variant is declared QC-PASS.
Any multiallelic/complex/discordant locus remains flagged for Stage 3 review.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import platform
import re
from datetime import datetime, timezone
from pathlib import Path

EXPECTED_GDU = {f"EG6000{i:02d}" for i in range(1, 99) if i != 58}
POPS = ['CEU', 'FIN', 'GBR', 'IBS', 'TSI']
EXPECTED_POP_COUNTS = {'CEU':99, 'FIN':99, 'GBR':91, 'IBS':107, 'TSI':107}
VALID_BASES = set('ACGT')


def read_tsv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(path, records, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(records)


def require_file(root, name, preferred=()):
    paths = [root / name] + [root / directory / name for directory in preferred]
    for p in paths:
        if p.is_file():
            return p
    # Accommodate nested folders or changed folder names (but no ZIP extraction).
    candidates = [p for p in root.rglob(name) if p.is_file() and 'STAGE2_FINAL_RESULTS' not in p.parts]
    if len(candidates) == 1:
        return candidates[0]
    if len(candidates) > 1:
        candidates.sort(key=lambda p: (len(p.parts), str(p)))
        return candidates[0]
    raise FileNotFoundError(f'Missing input: {name}. Put it in {root} or the original GDU_1120_RESULTS folders.')


def norm_chrom(text):
    return str(text or '').strip().upper().removeprefix('CHR')


def pos_key(chrom, pos):
    c = norm_chrom(chrom)
    p = str(pos or '').strip()
    if c not in {str(x) for x in range(1, 23)} or not p.isdecimal():
        return None
    return (c, int(p))


def load_gdu_vcf(path):
    samples = None
    records = []
    with gzip.open(path, 'rt', encoding='utf-8', newline='') as source:
        for line in source:
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                samples = line.rstrip('\r\n').split('\t')[9:]
                if len(samples) != 97 or set(samples) != EXPECTED_GDU or len(set(samples)) != 97:
                    raise ValueError(f'GDU VCF sample-ID mismatch in {path.name}')
                continue
            if line.startswith('#'):
                continue
            if samples is None:
                raise ValueError('Missing #CHROM line in ' + str(path))
            r = line.rstrip('\r\n').split('\t')
            if len(r) != 9 + len(samples):
                raise ValueError(f'Unexpected GDU VCF sample-column count: {r[:4]}')
            records.append({
                'key': pos_key(r[0], r[1]), 'ID': r[2], 'REF': r[3].upper(),
                'ALT': r[4].upper(), 'FILTER': r[6], 'FORMAT': r[8],
                'samples': r[9:], 'CHROM': r[0], 'POS': r[1],
            })
    return records, samples


def count_vcf_gt(record, n_samples):
    fmt = record['FORMAT'].split(':')
    if 'GT' not in fmt:
        return (0, n_samples, 0)
    gt_index = fmt.index('GT')
    valid = 0
    invalid = 0
    max_index = len(record['ALT'].split(','))
    for entry in record['samples']:
        vals = entry.split(':')
        if len(vals) <= gt_index:
            continue
        gt = vals[gt_index].replace('|', '/')
        parts = gt.split('/')
        if len(parts) != 2 or any(p in ('', '.') for p in parts):
            continue
        if not all(x.isdecimal() and int(x) <= max_index for x in parts):
            invalid += 1
            continue
        valid += 1
    return valid, n_samples - valid, invalid


def count_eur_gt(record, sample_cols):
    valid = 0
    invalid = 0
    max_index = len(record['ALLELES'].split(',')) - 1
    for col in sample_cols:
        gt = str(record[col]).strip().replace('|', '/')
        parts = gt.split('/')
        if len(parts) != 2 or any(p in ('', '.', 'NA', 'NaN', 'nan', '-1') for p in parts):
            continue
        if not all(x.isdecimal() and int(x) <= max_index for x in parts):
            invalid += 1
            continue
        valid += 1
    return valid, len(sample_cols) - valid, invalid


def is_snv(ref, alt):
    return len(ref) == 1 and ref in VALID_BASES and len(alt) == 1 and alt in VALID_BASES


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base', default=None, help='Folder containing the analysis outputs (default: script folder)')
    args = parser.parse_args()
    root = Path(args.base).expanduser().resolve() if args.base else Path(__file__).resolve().parent
    if not root.is_dir():
        raise FileNotFoundError(root)
    source = {
        'mapping': require_file(root, 'candidate_1120_GRCh38_GDU_coordinate_audit.tsv',
                                ['GDU_1120_RESULTS/STEP2_GRCh38_MAPPING']),
        'gdu_id_vcf': require_file(root, 'GDU_candidate_records_by_rsID_preQC.vcf.gz', ['GDU_1120_RESULTS']),
        'gdu_rescue_vcf': require_file(root, 'GDU_records_at_39_positions_preQC.vcf.gz',
                                    ['GDU_1120_RESULTS/STEP2_POSITION_RESCUE']),
        'eur_genotypes': require_file(root, 'EUR_503_candidates_preQC.tsv'),
        'eur_ids_confirmed': require_file(root, 'EUR_503_sampleIDs_confirmed.tsv'),
        'eur_population_metadata': require_file(root, 'EUR_503_sample_population.tsv'),
    }
    print('Reading 6 small input files (the original 12 GB VCF is NOT read)...', flush=True)
    mapping = read_tsv(source['mapping'])
    if len(mapping) != 1120 or len({r['rsID'] for r in mapping}) != 1120:
        raise ValueError('Expected exactly 1,120 unique mapped candidate rsIDs')
    gdu_id, gdu_sample_ids = load_gdu_vcf(source['gdu_id_vcf'])
    gdu_rescue, rescue_samples = load_gdu_vcf(source['gdu_rescue_vcf'])
    if gdu_sample_ids != rescue_samples:
        raise ValueError('GDU source files differ in sample column ordering')
    eur_rows = read_tsv(source['eur_genotypes'])
    confirmed_rows = read_tsv(source['eur_ids_confirmed'])
    pop_rows = read_tsv(source['eur_population_metadata'])
    if not eur_rows:
        raise ValueError('Empty EUR table')
    sample_cols = list(eur_rows[0])[5:]
    confirmed_ids = [r['sample_id'] for r in confirmed_rows]
    if len(sample_cols) != 503 or len(set(sample_cols)) != 503 or set(confirmed_ids) != set(sample_cols):
        raise ValueError('The EUR genotype columns and the 503 confirmed sample IDs do not agree')
    if len(pop_rows) != 503 or len({r['sample'] for r in pop_rows}) != 503:
        raise ValueError('EUR population metadata must contain 503 unique sample IDs')
    if set(r['sample'] for r in pop_rows) != set(sample_cols):
        raise ValueError('EUR population roster differs from the extracted EUR genotype columns')
    actual_pop_counts = collections.Counter(r['pop'] for r in pop_rows)
    if dict(actual_pop_counts) != EXPECTED_POP_COUNTS:
        raise ValueError(f'Unexpected EUR population membership: {dict(actual_pop_counts)}')
    if any(r['super_pop'] != 'EUR' for r in pop_rows):
        raise ValueError('Non-EUR sample found in the 503 sample roster')
    gdu_by_id = collections.defaultdict(list)
    for record in gdu_id:
        for match in re.findall(r'rs\d+', record['ID']):
            gdu_by_id[match].append(record)
    rescue_by_position = collections.defaultdict(list)
    for record in gdu_rescue:
        rescue_by_position[record['key']].append(record)
    eur_by_position = collections.defaultdict(list)
    for record in eur_rows:
        record['key'] = pos_key(record['CHROM'], record['POS'])
        record['REF'] = record['ALLELES'].split(',')[0].upper()
        record['ALTS'] = [a.upper() for a in record['ALLELES'].split(',')[1:]]
        eur_by_position[record['key']].append(record)

    final_rows = []
    for record in mapping:
        rsid = record['rsID']
        key = pos_key(record['GRCh38_chr'], record['GRCh38_start_1based'])
        gdu_source = 'VCF_ID' if rsid in gdu_by_id else ('COORDINATE_RESCUE' if key in rescue_by_position else 'NOT_FOUND')
        gdus = gdu_by_id.get(rsid, []) if rsid in gdu_by_id else rescue_by_position.get(key, [])
        eurs = eur_by_position.get(key, []) if key else []
        g = gdus[0] if len(gdus) == 1 else None
        ensembl_alleles = [x.upper() for x in record['Ensembl_alleles'].split('/') if x] if key else []
        ens_status = 'NOT_ASSESSED'
        gdu_n = gdu_missing = gdu_invalid = ''
        eur_n = eur_missing = eur_invalid = ''
        match = []
        e = None
        exact_alt = ''
        allele_match = 'NOT_ASSESSED'
        if g:
            gdu_n, gdu_missing, gdu_invalid = count_vcf_gt(g, len(gdu_sample_ids))
            alleles_here = [g['REF']] + g['ALT'].split(',')
            ens_status = ('ALLELE_SET_COMPATIBLE' if ensembl_alleles and set(alleles_here) <= set(ensembl_alleles)
                          else ('ENSEMBL_SET_DISCORDANT' if ensembl_alleles else 'NO_CANONICAL_MAPPING'))
            if len(g['ALT'].split(',')) == 1:
                exact_alt = g['ALT']
                match = [r for r in eurs if r['REF'] == g['REF'] and r['ALTS'] == [exact_alt]]
                if len(match) == 1:
                    e = match[0]
                    eur_n, eur_missing, eur_invalid = count_eur_gt(e, sample_cols)
                    allele_match = 'EXACT_REF_ALT'
                else:
                    allele_match = 'NO_UNIQUE_EXACT_REF_ALT'
            else:
                allele_match = 'GDU_MULTIALLELIC_REVIEW'
        elif key and eurs:
            allele_match = 'EUR_PRESENT_GDU_NOT_MATCHED'

        if key is None:
            status = 'NO_CANONICAL_GRCH38_MAPPING'
        elif len(gdus) > 1:
            status = 'AMBIGUOUS_GDU_RECORDS'
        elif not g:
            status = 'NO_GDU_RECORD_AT_GRCH38_POSITION'
        elif g['key'] != key:
            status = 'GDU_COORDINATE_DISCORDANCE'
        elif not all(is_snv(g['REF'], alt) for alt in g['ALT'].split(',')):
            status = 'COMPLEX_OR_SPANNING_DELETION_REVIEW'
        elif len(g['ALT'].split(',')) != 1:
            status = 'MULTIALLELIC_GDU_REVIEW'
        elif ens_status == 'ENSEMBL_SET_DISCORDANT':
            status = 'GDU_ENSEMBL_ALLELE_DISCORDANCE'
        elif not eurs:
            status = 'NO_EUR_RECORD_AT_GRCH38_POSITION'
        elif len(match) != 1:
            # A swap would require explicit genotype recoding. Do NOT silently flip.
            swapped = any(r['REF'] == exact_alt and r['ALTS'] == [g['REF']] for r in eurs)
            status = 'SWAPPED_REF_ALT_RECODING_NEEDED' if swapped else 'NO_EXACT_REF_ALT_IN_EUR'
        elif gdu_invalid or eur_invalid:
            status = 'INVALID_GENOTYPE_ALLELE_INDEX_REVIEW'
        elif gdu_n == 0 or eur_n == 0:
            status = 'NO_CALLABLE_GENOTYPES'
        elif len(eurs) > 1:
            status = 'EXACT_REF_ALT_EUR_MULTIPLE_SITE_RECORDS_REVIEW'
        else:
            status = 'EXACT_BIALLELIC_SNV_PREQC'

        all_eur_alleles = '|'.join(r['ALLELES'] for r in eurs)
        final_rows.append({
            'rsID': rsid,
            'GRCh38_CHROM': key[0] if key else '',
            'GRCh38_POS_1based': key[1] if key else '',
            'Ensembl_alleles': record['Ensembl_alleles'],
            'Ensembl_allele_status': ens_status,
            'GDU_source': gdu_source,
            'GDU_ID': g['ID'] if g else ('|'.join(r['ID'] for r in gdus) if gdus else ''),
            'GDU_REF': g['REF'] if g else '',
            'GDU_ALT': g['ALT'] if g else '',
            'GDU_FILTER_preQC': g['FILTER'] if g else '',
            'GDU_called_97_preQC': gdu_n,
            'GDU_missing_97_preQC': gdu_missing,
            'GDU_invalid_GT_count': gdu_invalid,
            'EUR_record_count_at_position': len(eurs),
            'EUR_alleles_at_position': all_eur_alleles,
            'EUR_exact_record_ID': e['ID'] if e else '',
            'EUR_exact_variant_ID': e['VARIANT_ID'] if e else '',
            'EUR_REF': e['REF'] if e else '',
            'EUR_ALT': e['ALTS'][0] if e else '',
            'EUR_called_503_preQC': eur_n,
            'EUR_missing_503_preQC': eur_missing,
            'EUR_invalid_GT_count': eur_invalid,
            'allele_match_status': allele_match,
            'harmonization_status': status,
            'stage3_QC_status': 'NOT_PERFORMED',
            'interpretation': ('COORDINATE_ALLELE_HARMONIZED_NOT_QC_PASSED' if status == 'EXACT_BIALLELIC_SNV_PREQC'
                               else 'REVIEW_OR_EXCLUSION_REASON_DOCUMENTED_NOT_AF_ZERO'),
        })

    if len(final_rows) != 1120 or len({r['rsID'] for r in final_rows}) != 1120:
        raise RuntimeError('Output row count or rsID uniqueness failed')
    out = root / 'STAGE2_FINAL_RESULTS'
    out.mkdir(exist_ok=True)
    variants_path = out / 'harmonized_variants.tsv'
    write_tsv(variants_path, final_rows, list(final_rows[0]))
    pop_composition = [{
        'dataset':'GDU', 'population':'GDU', 'n_samples':len(gdu_sample_ids),
        'roster_source':'GDU extracted VCF #CHROM',
        'roster_validation':'97 unique IDs; matches expected EG600001..EG600098 excluding EG600058',
        'individual_GT_status':'CONFIRMED_IN_CANDIDATE_VCF',
        'genotype_QC_status':'NOT_PERFORMED'
    }]
    for pop in POPS:
        pop_composition.append({
            'dataset':'1000_Genomes_2022_high_coverage', 'population':pop, 'n_samples':actual_pop_counts[pop],
            'roster_source':'1000 Genomes Phase3 2504 panel / 2022 3202 high-coverage GDS',
            'roster_validation':'All sample IDs present as EUR genotype table columns and in confirmed list',
            'individual_GT_status':'CONFIRMED_IN_EUR_503_CANDIDATES_TSV',
            'genotype_QC_status':'NOT_PERFORMED'
        })
    pop_composition.append({
        'dataset':'1000_Genomes_2022_high_coverage', 'population':'EUR_TOTAL', 'n_samples':sum(actual_pop_counts.values()),
        'roster_source':'Five EUR Phase3 subpopulations', 'roster_validation':'503 unique verified EUR sample IDs',
        'individual_GT_status':'CONFIRMED_IN_EUR_503_CANDIDATES_TSV',
        'genotype_QC_status':'NOT_PERFORMED'
    })
    sample_path = out / 'sample_composition.tsv'
    write_tsv(sample_path, pop_composition, list(pop_composition[0]))
    roster_path = out / 'EUR_503_sample_population_verified.tsv'
    write_tsv(roster_path, sorted(pop_rows, key=lambda r:r['sample']), list(pop_rows[0]))
    summary = {
        'run_utc': datetime.now(timezone.utc).isoformat(),
        'python_version': platform.python_version(),
        'stage': 'A2_genotype_acquisition_and_harmonization',
        'candidate_rsIDs':len(final_rows),
        'GDU_sample_ids_verified':len(gdu_sample_ids),
        'EUR_sample_ids_verified':len(sample_cols),
        'EUR_population_counts':{pop:actual_pop_counts[pop] for pop in POPS},
        'GDU_rsid_VCF_records':len(gdu_id),
        'GDU_positional_rescue_VCF_records':len(gdu_rescue),
        'EUR_variant_records':len(eur_rows),
        'EUR_unique_positions':len(eur_by_position),
        'harmonization_status_counts':dict(sorted(collections.Counter(r['harmonization_status'] for r in final_rows).items())),
        'source_files':{k:{'filename':str(v.name), 'sha256':sha256(v)} for k,v in source.items()},
        'rules':[
            'GRCh38 canonical Ensembl 1-based coordinates; autosomes 1..22',
            'GDU candidate matches first by rsID in VCF ID, then positional rescue only for missing IDs',
            'EUR matches exact chromosome, position, REF and ALT of a single biallelic GDU allele',
            'EUR positions with multiple distinct records are explicitly flagged for review',
            'Multiallelic / indel / coordinate-unknown / ambiguous records remain documented, not silently included',
            'GT calls counted from individual genotype strings, before GQ/DP or variant-QC filters',
            'Missing variant records are NOT assigned ALT AF=0',
            'Final variant QC, LD, population frequencies and matched-background are deferred to subsequent stages',
        ],
        'overall_stage2_deliverables_written':True,
        'variant_genotype_QC_performed':False,
    }
    summary_path = out / 'harmonization_summary.json'
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
    report_path = out / 'README_STAGE2_UA.md'
    report_path.write_text(
        '# Частина A. Етап 2 — гармонізація GDU / EUR\n\n'
        'Вхідні дані: 1 120 кандидатних rsID, 97 GDU геномів, 503 EUR геномів, '
        'Ensembl GRCh38 canonical mappings, два витягнуті GDU VCF та EUR GDS-derived TSV.\n\n'
        '## Отримано\n\n'
        '- `harmonized_variants.tsv`: рівно 1 120 rsID, окрема причина для кожного неоднозначного локусу.\n'
        '- `sample_composition.tsv`: фактично підтверджені набори зразків.\n'
        '- `EUR_503_sample_population_verified.tsv`: прив’язка EUR зразків до популяцій.\n'
        '- `harmonization_summary.json`: підрахунки, SHA256 вхідних файлів і алгоритм.\n\n'
        '## Застереження\n\n'
        'Це завершена **стадія отримання та первинного зіставлення генотипів**, '
        'але **не контроль якості етапу 3**. `EXACT_BIALLELIC_SNV_PREQC` означає '
        'точне зіставлення алелів до фільтрації, не QC-PASS. '
        'Відсутній SNP у VCF ≠ частота альтернативного алеля 0.\n'
        'При окремих EUR записах різних ALT на одній позиції локус маркується для перегляду.\n',
        encoding='utf-8'
    )
    print('\n=== STAGE 2 HARMONIZATION FINISHED ===', flush=True)
    print('GDU samples:', len(gdu_sample_ids), 'EUR samples:',len(sample_cols),flush=True)
    print('candidate rsIDs:',len(final_rows),flush=True)
    for key, cnt in sorted(collections.Counter(r['harmonization_status'] for r in final_rows).items(),key=lambda x:-x[1]):
        print(f'  {key}: {cnt}',flush=True)
    for p in (variants_path,sample_path,summary_path,roster_path,report_path):
        print('Saved:',p,flush=True)


if __name__ == '__main__':
    main()
