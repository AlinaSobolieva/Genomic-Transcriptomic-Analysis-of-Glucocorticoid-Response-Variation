# Part A: Population Genomic Differentiation Analysis (Chapter 3)

## 1. Scientific Overview & Theoretical Framework
Part A investigates whether a panel of 987 single-nucleotide polymorphisms (SNPs) associated with glucocorticoid-dependent transcription exhibits excess population differentiation between the Ukrainian cohort (**Genome Diversity in Ukraine, GDU**, =97$) and the 1000 Genomes European reference panel (**EUR**, =503$), compared to 7,896 matched background controls (1:8 ratio).

### Key Methodological Parameters
- **Candidate Panel:** 987 independent biallelic SNPs on GRCh38 (pruned at ^2 \ge 0.8$ within 1 Mb).
- **Matched Background:** 7,896 control SNPs matched by European MAF ($|\Delta	ext{MAF}| \le 0.005$), functional annotation, call rate $\ge 95\%$, and physical distance $>1$ Mb from any candidate locus.
- **Statistical Metric:** Mean absolute alternative-allele frequency difference ($|\Delta	ext{AF}| = |AF_{	ext{GDU}} - AF_{	ext{EUR}}|$).
- **Null Testing:** 20,000 Monte Carlo realizations + 10,000 cluster bootstrap iterations.

---

## 2. Complete Executable Code

### 2.1 Stage 4: Allele Frequency Calculation & Nominal Wilson 95% Intervals
**Script:** scripts/part_a_genomics/04_stage4_allele_frequencies_GDU_EUR.py

`python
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

`

---

### 2.2 Stage 5.10 & 6.1: Matched Background Evaluation & Monte Carlo Null Model
**Script:** scripts/part_a_genomics/11_stage5_10_freeze_and_stage6_1_test.py

`python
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

`

---

### 2.3 Stage 7.4: Final Population Sensitivity & Robustness Audit
**Script:** scripts/part_a_genomics/16_stage7_4_final_population_audit.py

`python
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

`
