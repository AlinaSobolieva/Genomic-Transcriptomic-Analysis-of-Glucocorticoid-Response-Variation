#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA / Part A / Stage 4: QC-filtered ALT allele frequencies.

Pure Python 3 standard library, no original 12 GB GDU VCF or 2.4 GiB EUR GDS needed.
Reads Stage 2 small GDU VCFs + EUR candidate TSV and Stage 3 QC report.
Outputs a complete 1120-rsID audit and QC-PASS and LD-representative tables.
All AFs are for exactly matched biallelic REF/ALT on GRCh38.
Wilson 95% intervals are descriptive per-allele binomial approximations, NOT
kinship-adjusted population confidence limits. No between-population test here.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
import statistics
from pathlib import Path
from datetime import datetime, timezone

EXPECTED_POP = {'CEU': 99, 'FIN': 99, 'GBR': 91, 'IBS': 107, 'TSI': 107}
POP_ORDER = ['CEU', 'FIN', 'GBR', 'IBS', 'TSI']
EXPECTED_PASS = 1011
EXPECTED_LD = 987
Z_95 = 1.959963984540054


def read_tsv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def first_header(path):
    with path.open(encoding='utf-8-sig') as f:
        return f.readline().rstrip('\r\n').split('\t')


def write_tsv(path, rows, columns):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, delimiter='\t', fieldnames=columns, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def find_one(base, name, dirs=()):
    for d in dirs:
        p = base / d / name
        if p.is_file():
            return p
    p = base / name
    if p.is_file():
        return p
    matches = sorted((p for p in base.rglob(name) if p.is_file()), key=lambda x: (len(x.parts), str(x)))
    if not matches:
        raise FileNotFoundError(f'Не знайдено {name} у {base}. Перевір розташування файлів етапів 2–3.')
    return matches[0]


def chrom(c):
    c = str(c)
    return c.removeprefix('chr').removeprefix('CHR')


def key(c, pos, ref, alt):
    return chrom(c), int(pos), ref.upper(), alt.upper()


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def gdu_records(paths):
    res = collections.defaultdict(list)
    ids = None
    for path in paths:
        with gzip.open(path, mode='rt', encoding='utf-8') as f:
            got_header = False
            for line in f:
                if line.startswith('##'):
                    continue
                if line.startswith('#CHROM'):
                    h = line.rstrip('\r\n').split('\t')
                    names = h[9:]
                    if len(names) != 97 or len(set(names)) != 97:
                        raise ValueError('GDU must have 97 distinct sample IDs')
                    if ids is not None and names != ids:
                        raise ValueError('GDU order differs between small VCFs')
                    ids = names
                    got_header = True
                    continue
                if line.startswith('#'):
                    continue
                if not got_header:
                    raise ValueError(f'VCF header missing: {path}')
                vals = line.rstrip('\r\n').split('\t')
                if len(vals) != 9 + 97:
                    raise ValueError(f'Malformed GDU VCF: {path.name}')
                res[key(vals[0], vals[1], vals[3], vals[4])].append({
                    'filter': vals[6], 'format': vals[8].split(':'), 'calls': vals[9:],
                })
    return res, ids


def gt_dosage(s):
    parts = s.replace('|', '/').split('/')
    if len(parts) != 2 or not all(x in ('0', '1') for x in parts):
        return None
    return int(parts[0]) + int(parts[1])


def qc_gdu_dosages(record):
    positions = {field: i for i, field in enumerate(record['format'])}
    for field in ('GT', 'DP', 'GQ'):
        if field not in positions:
            raise ValueError(f'GDU FORMAT lacks {field}')
    out = []
    for genotype in record['calls']:
        cells = genotype.split(':')
        get = lambda field: cells[positions[field]] if positions[field] < len(cells) else '.'
        dosage = gt_dosage(get('GT'))
        if dosage is None:
            out.append(None)
            continue
        try:
            dp = int(get('DP'))
        except (ValueError, TypeError):
            out.append(None)
            continue
        if dp < 10:
            out.append(None)
            continue
        try:
            gq = float(get('GQ'))
        except (ValueError, TypeError):
            out.append(None)
            continue
        if not math.isfinite(gq) or gq < 20:
            out.append(None)
            continue
        out.append(dosage)
    return out


def allele_stats(dosages):
    vals = [d for d in dosages if d is not None]
    called = len(vals)
    alt_ac = sum(vals)
    an = 2 * called
    if not an:
        return {'called': called, 'alt_ac': alt_ac, 'an': an, 'af': None, 'ci_low': None, 'ci_high': None}
    af = alt_ac / an
    # Wilson 95% binomial score interval for 0 <= alt_ac <= an.
    z2 = Z_95 * Z_95
    den = 1.0 + z2 / an
    centre = (af + z2 / (2 * an)) / den
    halfwidth = (Z_95 / den) * math.sqrt(af * (1 - af) / an + z2 / (4 * an * an))
    return {'called': called, 'alt_ac': alt_ac, 'an': an, 'af': af,
            'ci_low': max(0.0, centre - halfwidth), 'ci_high': min(1.0, centre + halfwidth)}


def fmtn(x):
    return '' if x is None else f'{x:.7f}'


def group_direction(delta):
    if delta is None:
        return 'NOT_CALCULATED'
    if delta > 0:
        return 'GDU_HIGHER_ALT_AF'
    if delta < 0:
        return 'EUR_HIGHER_ALT_AF'
    return 'EQUAL_ALT_AF'


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--base', help='Root program directory; by default the folder containing this script')
    args = ap.parse_args()
    base = Path(args.base).expanduser().resolve() if args.base else Path(__file__).resolve().parent
    out = base / 'STAGE4_FREQUENCIES_RESULTS'
    paths = {
        'qc_report': find_one(base, 'SNP_QC_report.tsv', ('STAGE3_QC_RESULTS',)),
        'qc_rules': find_one(base, 'QC_rules_v1.json', ('STAGE3_QC_RESULTS',)),
        'gdu_rsid': find_one(base, 'GDU_candidate_records_by_rsID_preQC.vcf.gz', ('GDU_1120_RESULTS',)),
        'gdu_rescue': find_one(base, 'GDU_records_at_39_positions_preQC.vcf.gz', ('GDU_1120_RESULTS/STEP2_POSITION_RESCUE',)),
        'eur': find_one(base, 'EUR_503_candidates_preQC.tsv'),
        'eur_population': find_one(base, 'EUR_503_sample_population_verified.tsv', ('STAGE2_FINAL_RESULTS',)),
    }
    print('DIPLOMA A4: reading Stage 2/3 SMALL files only...', flush=True)
    qc = read_tsv(paths['qc_report'])
    if len(qc) != 1120 or len({r['rsID'] for r in qc}) != 1120:
        raise ValueError('QC report must include exactly 1120 unique candidate rsIDs')
    with paths['qc_rules'].open(encoding='utf-8-sig') as f:
        rules = json.load(f)
    if (rules['GDU']['per_genotype_DP_min_inclusive'] != 10 or
        rules['GDU']['per_genotype_GQ_min_inclusive'] != 20 or
        rules['GDU']['call_rate_min_inclusive'] != 0.95 or
        rules['EUR']['call_rate_min_inclusive'] != 0.95):
        raise ValueError('QC rules changed: revise Stage 4 script before proceeding')
    gdu, gdu_ids = gdu_records([paths['gdu_rsid'], paths['gdu_rescue']])
    eur_rows = read_tsv(paths['eur'])
    eur_ids = first_header(paths['eur'])[5:]
    if len(eur_ids) != 503 or len(set(eur_ids)) != 503:
        raise ValueError('Expected 503 unique EUR sample columns')
    memberships = read_tsv(paths['eur_population'])
    if len(memberships) != 503 or len({r['sample'] for r in memberships}) != 503:
        raise ValueError('EUR sample-to-population file must have 503 unique samples')
    id_to_pop = {r['sample']: r['pop'] for r in memberships}
    if set(eur_ids) != set(id_to_pop):
        raise ValueError('EUR 503 genotype columns do not equal metadata samples')
    if any(r['super_pop'] != 'EUR' for r in memberships):
        raise ValueError('Non-EUR sample in mapping')
    pop_counts = dict(collections.Counter(id_to_pop.values()))
    if pop_counts != EXPECTED_POP:
        raise ValueError(f'EUR population count mismatch: {pop_counts}')
    by_pop_indexes = {p: [i for i, sid in enumerate(eur_ids) if id_to_pop[sid] == p] for p in POP_ORDER}
    eur_by_key = collections.defaultdict(list)
    for row in eur_rows:
        allele_parts = row['ALLELES'].upper().split(',')
        if len(allele_parts) != 2:
            continue
        eur_by_key[key(row['CHROM'], row['POS'], *allele_parts)].append(row)

    audit = []
    per_pop = []
    differences = []
    qc_only = []
    ld_only = []
    for row in qc:
        rsid = row['rsID']
        is_pass = row['genotype_QC_status'] == 'PASS_GENOTYPE_QC'
        ld_rep = row.get('LD_representative_panel_include', '') == 'YES'
        result = {
            'rsID': rsid, 'CHROM': row['CHROM'], 'POS_GRCh38': row['POS_GRCh38'],
            'REF': row['REF'], 'ALT': row['ALT'],
            'genotype_QC_status': row['genotype_QC_status'], 'QC_reason': row['QC_reason'],
            'LD_representative_panel_include': row.get('LD_representative_panel_include', ''),
            'GDU_n_total': 97, 'EUR_n_total': 503,
            'GDU_n_called_postQC': '', 'GDU_ALT_AC': '', 'GDU_AN': '',
            'GDU_ALT_AF': '', 'GDU_ALT_AF_95CI_Wilson_low': '', 'GDU_ALT_AF_95CI_Wilson_high': '',
            'EUR_n_called_postQC': '', 'EUR_ALT_AC': '', 'EUR_AN': '',
            'EUR_ALT_AF': '', 'EUR_ALT_AF_95CI_Wilson_low': '', 'EUR_ALT_AF_95CI_Wilson_high': '',
            'delta_AF_GDU_minus_EUR': '', 'abs_delta_AF_GDU_EUR': '',
            'ALT_AF_direction': 'NOT_CALCULATED',
            'frequency_status': 'NOT_CALCULATED_NOT_QC_PASS',
        }
        if not is_pass:
            audit.append(result)
            continue
        k = key(row['CHROM'], row['POS_GRCh38'], row['REF'], row['ALT'])
        gr = gdu.get(k, [])
        er = eur_by_key.get(k, [])
        if len(gr) != 1 or len(er) != 1:
            raise ValueError(f'{rsid}: expected unique exact REF/ALT record GDU={len(gr)}, EUR={len(er)}')
        if gr[0]['filter'] != 'PASS':
            raise ValueError(f'{rsid}: GDU site FILTER is not PASS but QC status says PASS')
        gd = qc_gdu_dosages(gr[0])
        ed = [gt_dosage(er[0][sid]) for sid in eur_ids]
        gs, es = allele_stats(gd), allele_stats(ed)
        if len(gd) != 97 or len(ed) != 503:
            raise ValueError(f'{rsid}: wrong genotype vector lengths')
        if gs['called'] != int(row['GDU_called_after_DP_GQ']) or es['called'] != int(row['EUR_called_postQC']):
            raise ValueError(f'{rsid}: Stage 3 called counts disagree with recomputed GT/QC')
        if gs['called'] / 97 < 0.95 or es['called'] / 503 < 0.95:
            raise ValueError(f'{rsid}: Stage 3 QC PASS with low call rate')
        delta = gs['af'] - es['af']
        result.update({
            'GDU_n_called_postQC': gs['called'], 'GDU_ALT_AC': gs['alt_ac'], 'GDU_AN': gs['an'],
            'GDU_ALT_AF': fmtn(gs['af']), 'GDU_ALT_AF_95CI_Wilson_low': fmtn(gs['ci_low']),
            'GDU_ALT_AF_95CI_Wilson_high': fmtn(gs['ci_high']),
            'EUR_n_called_postQC': es['called'], 'EUR_ALT_AC': es['alt_ac'], 'EUR_AN': es['an'],
            'EUR_ALT_AF': fmtn(es['af']), 'EUR_ALT_AF_95CI_Wilson_low': fmtn(es['ci_low']),
            'EUR_ALT_AF_95CI_Wilson_high': fmtn(es['ci_high']),
            'delta_AF_GDU_minus_EUR': fmtn(delta), 'abs_delta_AF_GDU_EUR': fmtn(abs(delta)),
            'ALT_AF_direction': group_direction(delta),
            'frequency_status': 'CALCULATED_QC_PASS',
        })
        audit.append(result)
        qc_only.append(result)
        if ld_rep:
            ld_only.append(result)

        alt_sum = 0
        an_sum = 0
        called_sum = 0
        for pop in POP_ORDER:
            ps = allele_stats([ed[i] for i in by_pop_indexes[pop]])
            alt_sum += ps['alt_ac']
            an_sum += ps['an']
            called_sum += ps['called']
            dp = None if ps['af'] is None else gs['af'] - ps['af']
            pg = {
                'rsID':rsid, 'CHROM':row['CHROM'], 'POS_GRCh38':row['POS_GRCh38'],
                'REF':row['REF'], 'ALT':row['ALT'], 'EUR_population':pop,
                'EUR_population_n_total':pop_counts[pop], 'EUR_population_n_called':ps['called'],
                'EUR_population_ALT_AC':ps['alt_ac'], 'EUR_population_AN':ps['an'],
                'EUR_population_ALT_AF':fmtn(ps['af']),
                'EUR_population_ALT_AF_95CI_Wilson_low':fmtn(ps['ci_low']),
                'EUR_population_ALT_AF_95CI_Wilson_high':fmtn(ps['ci_high']),
                'GDU_ALT_AF':fmtn(gs['af']),
                'delta_AF_GDU_minus_EUR_population':fmtn(dp),
                'abs_delta_AF_GDU_EUR_population':fmtn(abs(dp)) if dp is not None else '',
                'direction':group_direction(dp),
                'LD_representative_panel_include':row['LD_representative_panel_include'],
            }
            per_pop.append(pg)
            differences.append({k:pg[k] for k in [
                'rsID', 'CHROM', 'POS_GRCh38', 'REF', 'ALT', 'EUR_population',
                'EUR_population_n_total', 'EUR_population_n_called', 'GDU_ALT_AF',
                'EUR_population_ALT_AF', 'delta_AF_GDU_minus_EUR_population',
                'abs_delta_AF_GDU_EUR_population', 'direction',
                'LD_representative_panel_include']})
        if (alt_sum, an_sum, called_sum) != (es['alt_ac'], es['an'], es['called']):
            raise ValueError(f'{rsid}: EUR population allele counts do not sum to EUR pooled counts')

    if len(audit) != 1120 or len(qc_only) != EXPECTED_PASS or len(ld_only) != EXPECTED_LD:
        raise ValueError(f'Unexpected panel size: audit={len(audit)}, QC={len(qc_only)}, LD={len(ld_only)}')
    if len(per_pop) != EXPECTED_PASS*5:
        raise ValueError('Incorrect per-population output row count')
    if len({r['rsID'] for r in audit}) != 1120:
        raise ValueError('Repeated rsID')

    out.mkdir(parents=True, exist_ok=True)
    main_cols = list(audit[0].keys())
    pop_cols = list(per_pop[0].keys())
    diff_cols = list(differences[0].keys())
    write_tsv(out/'allele_frequencies.tsv', audit, main_cols)
    write_tsv(out/'allele_frequencies_QC_pass.tsv', qc_only, main_cols)
    write_tsv(out/'allele_frequencies_LD_representatives.tsv', ld_only, main_cols)
    write_tsv(out/'EUR_population_allele_frequencies.tsv', per_pop, pop_cols)
    write_tsv(out/'population_differences_by_EUR_group.tsv', differences, diff_cols)

    pooled_abs = [float(r['abs_delta_AF_GDU_EUR']) for r in qc_only]
    ld_abs = [float(r['abs_delta_AF_GDU_EUR']) for r in ld_only]
    per_group_summary=[]
    for pop in POP_ORDER:
        abs_deltas=[float(r['abs_delta_AF_GDU_EUR_population']) for r in differences
                    if r['EUR_population']==pop and r['abs_delta_AF_GDU_EUR_population']!='']
        per_group_summary.append({
            'population': pop, 'n_samples':pop_counts[pop],
            'n_QC_pass_variants':len(abs_deltas),
            'mean_abs_AF_difference_descriptive':fmtn(statistics.mean(abs_deltas)),
            'median_abs_AF_difference_descriptive':fmtn(statistics.median(abs_deltas)),
        })
    write_tsv(out/'population_descriptive_summary.tsv', per_group_summary, list(per_group_summary[0].keys()))
    direction = collections.Counter(r['ALT_AF_direction'] for r in qc_only)
    summary = {
        'stage':'A4_descriptive_ALT_allele_frequencies',
        'generated_utc':datetime.now(timezone.utc).isoformat(),
        'inputs_sha256':{name:sha256(path) for name,path in paths.items()},
        'literature_candidates':1120,
        'QC_PASS_frequency_rows':len(qc_only),
        'not_QC_PASS_frequency_not_computed':1120-len(qc_only),
        'LD_representatives_preliminary':len(ld_only),
        'EUR_population_AF_rows':len(per_pop),
        'GDU_samples_total':97, 'EUR_samples_total':503,
        'EUR_population_sizes':pop_counts,
        'direction_counts_QC_pass':dict(direction),
        'pooled_EUR_mean_abs_delta_AF_QC_pass_descriptive':statistics.mean(pooled_abs),
        'pooled_EUR_median_abs_delta_AF_QC_pass_descriptive':statistics.median(pooled_abs),
        'pooled_EUR_mean_abs_delta_AF_LD_reps_descriptive':statistics.mean(ld_abs),
        'CI_method':'Wilson score 95%, z=1.95996398454, uses observed ALT alleles / total diploid called alleles; assumes simple binomial sampling of allele copies and does not adjust for genetic relatedness or structure.',
        'quality_filter':'GDU site PASS and diploid GT with per-genotype DP>=10 GQ>=20; EUR diploid GT only (individual EUR DP/GQ unavailable in GDS). QC report must confirm >=95% call rate in each group.',
        'AF_definition':'ALT_AC/(2*number_of_called_diploid_individuals), with ALT matching the Stage 2 harmonized biallelic variant',
        'comparison_sign':'delta_AF_GDU_minus_EUR = AF_GDU - AF_EUR; positive means higher ALT AF in GDU',
        'not_statistical_test':'Differences and means are DESCRIPTIVE, not p-values or matched-background significance. No multiple testing, matched background, F_ST, or per-SNP hypothesis tests performed.',
        'remaining_limitations':['EUR per-genotype DP/GQ not present in this GDS','EUR site FILTER/QUAL not yet applied as extra criterion', 'BGISEQ versus Illumina callability and mapping differences remain possible','Wilson CI is not kinship-adjusted', 'LD representatives are a provisional sensitivity panel'],
    }
    (out/'stage4_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    readme = f'''# DIPLOMA · Частина A · Етап 4 — частоти ALT-алелів (GRCh38)\n\n## Фактичний результат\n\n- 1120 літературних кандидатів у повному аудиті.\n- **{len(qc_only)}** варіантів після фіксованого Stage-3 QC — обчислено AF та 95% Wilson CI для GDU (97) і EUR (503).\n- **{1120-len(qc_only)}** варіантів не пройшли Stage-3 QC або не були однозначно зіставлені — AF залишено ПОРОЖНІМ, не нульовим.\n- **{len(ld_only)}** попередніх LD-представників — окрема таблиця.\n- **{len(per_pop)}** SNP×EUR-популяція рядків: CEU 99, FIN 99, GBR 91, IBS 107, TSI 107.\n\n## Формули\n\nДля двоалельного аутосомного локусу: ALT_AC = сума генотипних доз (0, 1, 2), AN = 2×число валідних генотипів, ALT_AF = ALT_AC/AN.\nРізниця = AF_GDU − AF_EUR; абсолютна різниця = |AF_GDU − AF_EUR|.\n\n95% довірчий інтервал Wilson score — описовий біноміальний CI для окремих алельних копій. ВАЖЛИВО: це **наближена оцінка** за припущенням біноміальної вибірки алелів. Вона не виправляє спорідненість, структуру популяцій, похибки секвенування або різницю платформ. У строгому аналізі невизначеності може бути потрібен бутстреп на рівні індивідів.\n\n## QC, що застосовано\n\nВикористовуємо **тільки Stage3 PASS_GENOTYPE_QC**; Stage3 правила зафіксовано до розрахунків: GDU site FILTER=PASS, DP≥10, GQ≥20, call rate≥95%; EUR GT call rate≥95%. EUR DP/GQ у GDS немає. Ці критерії не забезпечують ідентичної технічної придатності між платформами. Входи перевіряються проти Stage3 QC-звіту, REF/ALT та зразків EUR і їхнього походження.\n\n## Головні файли\n\n- `allele_frequencies.tsv` — усі 1120 кандидатів, їхній QC-статус, AF **лише** для 1011 QC-PASS.\n- `allele_frequencies_QC_pass.tsv` — тільки 1011 придатних за визначеним QC SNP з AF, AN та CI.\n- `allele_frequencies_LD_representatives.tsv` — 987 попередніх LD-представників.\n- `EUR_population_allele_frequencies.tsv` — GDU та п'ять окремих EUR популяцій, AC/AN/AF/CI.\n- `population_differences_by_EUR_group.tsv` — напрямок і абсолютні різниці GDU та кожної EUR-групи.\n- `population_descriptive_summary.tsv` — агреговані **описові** значення; вони не є тестом гіпотези.\n- `stage4_summary.json` — числовий аудит, порівнянність, SHA256 джерел.\n\n## Статус\n\n**Етап 4 виконаний на рівні описових частот.** Головну гіпотезу про надлишкову диференціацію НЕ тестовано: етап 5 — matched genomic background, етап 6 — matched-set resampling, етап 7 — sensitivity analyses. Перед головним висновком потрібно перевірити технічну зіставність кандидатів і контролю, site FILTER/QUAL EUR та можливий міжплатформний bias.\n'''
    (out/'README_STAGE4_UA.md').write_text(readme,encoding='utf-8')
    print(json.dumps({k:summary[k] for k in ('QC_PASS_frequency_rows', 'not_QC_PASS_frequency_not_computed','LD_representatives_preliminary','EUR_population_AF_rows','direction_counts_QC_pass')},ensure_ascii=False,indent=2),flush=True)
    print(f'Saved results: {out}',flush=True)

if __name__=='__main__':
    main()
