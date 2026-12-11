#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA / Part A / Stage 3: auditable candidate-SNP genotype QC and LD.

Python 3 standard library only. Does not load original 12 GB GDU VCF or 2.4 GiB GDS.
Input data come from Stage 2. Run from the 'program' directory:
    py -3 "C:/path/to/program\\stage3_qc_GDU_EUR.py"
Or: python stage3_qc_GDU_EUR.py --base /path/to/program

* Exact biallelic SNP rows only; ambiguous Stage 2 cases remain in full audit.
* Per-genotype GDU: GT diploid 0/1, DP>=10, GQ>=20; site FILTER == PASS.
* EUR GT present, diploid 0/1; no EUR DP/GQ exist in extracted GDS table.
* Both sample call rates >=95% (after masking GDU low-DP/GQ calls).
* No MAF or HWE filtering imposed; separate Stage 4 for final AF summaries.
* LD = squared Pearson r of EUR genotype dosages, within 1 Mb, at least
  95% of 503 EUR samples with paired genotypes. Independent of GDU-EUR AF difference.
* Candidate LD-pruned set is a deterministic preliminary sensitivity panel,
  NOT a final background-matched test set. Apply analogous QC to matched background.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
from datetime import datetime, timezone

GDU_MIN_DP = 10
GDU_MIN_GQ = 20
MIN_CALL_RATE = 0.95
LD_MAX_DISTANCE_BP = 1_000_000
LD_R2_THRESHOLD = 0.80
LD_MIN_PAIRWISE = 478
ALLOWED_CHROM = {str(i) for i in range(1, 23)}


def read_tsv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(path, data, columns):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=columns, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(data)


def find_one(base, name, common_dirs=()):
    for d in ('', *common_dirs):
        p = base / d / name if d else base / name
        if p.is_file():
            return p
    matches = [p for p in base.rglob(name) if p.is_file() and 'STAGE3_QC_RESULTS' not in p.parts]
    if not matches:
        raise FileNotFoundError(f'Missing: {name}. Place it under {base} or its original Stage-2 folder.')
    return sorted(matches, key=lambda p: (len(p.parts), str(p)))[0]


def chrom(c):
    return str(c).removeprefix('chr').removeprefix('CHR')


def site_key(c, p, ref, alt):
    try: pi = int(p)
    except (TypeError, ValueError): return None
    return (chrom(c), pi, str(ref).upper(), str(alt).upper())


def read_gdu(paths):
    records = collections.defaultdict(list)
    sample_ids = None
    for path in paths:
        with gzip.open(path, 'rt', encoding='utf-8') as handle:
            h = None
            for line in handle:
                if line.startswith('##'): continue
                if line.startswith('#CHROM'):
                    h = line.rstrip('\r\n').split('\t')
                    ids = h[9:]
                    if len(ids) != 97 or len(set(ids)) != 97:
                        raise ValueError(f'GDU expected 97 unique sample IDs in {path}')
                    if sample_ids is not None and ids != sample_ids:
                        raise ValueError('GDU sample order differs between the two small VCFs')
                    sample_ids = ids
                    continue
                if line.startswith('#'): continue
                vals = line.rstrip('\r\n').split('\t')
                if h is None or len(vals) != 9 + 97:
                    raise ValueError(f'Bad GDU row in {path.name}')
                key = site_key(vals[0], vals[1], vals[3], vals[4])
                records[key].append({'filter': vals[6], 'format': vals[8].split(':'), 'calls': vals[9:], 'id': vals[2]})
    return records, sample_ids


def decode_gt(v, max_allele=1):
    x = str(v).replace('|', '/').split('/')
    if len(x) != 2 or any(not z.isdecimal() for z in x): return None
    a, b = map(int, x)
    if max(a,b) > max_allele: return None
    return a+b


def gdu_calls(record):
    fmt = record['format']
    idx = {k: i for i,k in enumerate(fmt)}
    if not all(k in idx for k in ['GT','DP','GQ']):
        raise ValueError('Selected GDU record lacks GT/DP/GQ; document and review before use')
    dosages = []
    c = collections.Counter()
    dps = []; gqs = []
    for entry in record['calls']:
        fields = entry.split(':')
        get = lambda k: fields[idx[k]] if idx[k] < len(fields) else '.'
        gt = decode_gt(get('GT'))
        if gt is None:
            c['raw_GT_missing_or_invalid'] += 1
            dosages.append(None)
            continue
        c['raw_GT_valid'] += 1
        dpraw, gqraw = get('DP'), get('GQ')
        try: dp = int(dpraw)
        except ValueError: dp = None
        try: gq = float(gqraw)
        except ValueError: gq = None
        if dp is None or dp < GDU_MIN_DP:
            c['missing_or_low_DP'] += 1
            dosages.append(None)
            continue
        if gq is None or not math.isfinite(gq) or gq < GDU_MIN_GQ:
            c['missing_or_low_GQ'] += 1
            dosages.append(None)
            continue
        dosages.append(gt)
        dps.append(dp)
        gqs.append(gq)
        c['qc_called'] += 1
    return dosages, c, dps, gqs


def fmt_ratio(x):
    return f'{x:.6f}'


def median(x):
    if not x: return ''
    y = sorted(x); n=len(y)
    return y[n//2] if n%2 else (y[n//2-1]+y[n//2])/2


def r2_pair(x, y):
    vx=[]; vy=[]
    for a,b in zip(x,y):
        if a is not None and b is not None: vx.append(a); vy.append(b)
    n=len(vx)
    if n < LD_MIN_PAIRWISE: return None,n
    ax=sum(vx)/n; by=sum(vy)/n
    xx=sum((v-ax)**2 for v in vx)
    yy=sum((v-by)**2 for v in vy)
    if xx == 0 or yy == 0: return None,n
    xy=sum((a-ax)*(b-by) for a,b in zip(vx,vy))
    return (xy*xy)/(xx*yy),n


def sha256(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20), b''): h.update(chunk)
    return h.hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--base', default=None, help='Default = folder containing this Python script')
    args=ap.parse_args()
    base=Path(args.base).resolve() if args.base else Path(__file__).resolve().parent
    out=base/'STAGE3_QC_RESULTS'
    out.mkdir(exist_ok=True)
    paths={
        'harmonized': find_one(base,'harmonized_variants.tsv',('STAGE2_FINAL_RESULTS',)),
        'gdu_rsid': find_one(base,'GDU_candidate_records_by_rsID_preQC.vcf.gz',('GDU_1120_RESULTS',)),
        'gdu_rescue': find_one(base,'GDU_records_at_39_positions_preQC.vcf.gz',('GDU_1120_RESULTS/STEP2_POSITION_RESCUE',)),
        'eur': find_one(base,'EUR_503_candidates_preQC.tsv'),
        'eur_confirmed': find_one(base,'EUR_503_sampleIDs_confirmed.tsv'),
    }
    print('Reading small Stage-2 files (NO full 12GB GDU scan)...',flush=True)
    harmonized=read_tsv(paths['harmonized'])
    if len(harmonized)!=1120 or len(set(r['rsID'] for r in harmonized))!=1120:
        raise ValueError('Stage-2 table must have 1,120 distinct rsIDs')
    gdu,gdu_ids=read_gdu([paths['gdu_rsid'],paths['gdu_rescue']])
    erows=read_tsv(paths['eur'])
    with paths['eur'].open(encoding='utf-8-sig') as f: eh=f.readline().rstrip('\r\n').split('\t')
    eur_ids=eh[5:]
    if len(eur_ids)!=503 or len(set(eur_ids))!=503: raise ValueError('EUR table must contain exactly 503 genotype columns')
    confirmed=read_tsv(paths['eur_confirmed'])
    if set(eur_ids) != {r['sample_id'] for r in confirmed} or len(confirmed)!=503:
        raise ValueError('EUR sample IDs do not agree with the independently confirmed list')
    eur=collections.defaultdict(list)
    for r in erows:
        parts=r['ALLELES'].split(',')
        if len(parts)!=2: continue
        k=site_key(r['CHROM'],r['POS'],parts[0],parts[1])
        eur[k].append(r)
    report=[]
    pass_records=[]
    for r in harmonized:
        status=r['harmonization_status']
        row={
            'rsID':r['rsID'], 'CHROM':chrom(r['GRCh38_CHROM']),
            'POS_GRCh38':r['GRCh38_POS_1based'], 'REF':r['GDU_REF'], 'ALT':r['GDU_ALT'],
            'stage2_status':status,'GDU_site_FILTER':r['GDU_FILTER_preQC'],
            'GDU_called_preQC':r['GDU_called_97_preQC'],
            'EUR_called_preQC':r['EUR_called_503_preQC'],
            'GDU_called_after_DP_GQ':'','GDU_missing_rate_postQC':'',
            'GDU_low_or_missing_DP':'','GDU_low_or_missing_GQ':'',
            'GDU_raw_missing_or_invalid_GT':'', 'GDU_median_DP_accepted':'', 'GDU_median_GQ_accepted':'',
            'EUR_called_postQC':'', 'EUR_missing_rate_postQC':'',
            'EUR_invalid_or_missing_GT':'', 'EUR_DP_GQ':'NOT_AVAILABLE_IN_EXTRACTED_GDS',
            'genotype_QC_status':'','QC_reason':'', 'LD_cluster':'','LD_representative':'',
            'LD_cluster_size':'','LD_max_r2_within_1Mb':'', 'LD_status':'',
            'LD_representative_panel_include':'',
        }
        if status != 'EXACT_BIALLELIC_SNV_PREQC':
            row.update(genotype_QC_status='NOT_EVALUATED_STAGE2_AMBIGUOUS',QC_reason='Stage2:'+status,
                       LD_status='NOT_EVALUATED');report.append(row);continue
        key=site_key(row['CHROM'],row['POS_GRCh38'],row['REF'],row['ALT'])
        if key is None or key[0] not in ALLOWED_CHROM or not(all(len(z)==1 and z in 'ACGT' for z in key[2:])):
            row.update(genotype_QC_status='FAIL',QC_reason='Nonautosomal_or_non_biallelic_SNV',LD_status='NOT_EVALUATED')
            report.append(row);continue
        gr=gdu.get(key,[]);er=eur.get(key,[])
        if len(gr)!=1 or len(er)!=1:
            row.update(genotype_QC_status='FAIL',QC_reason=f'Original_record_count_GDU_{len(gr)}_EUR_{len(er)}',LD_status='NOT_EVALUATED')
            report.append(row);continue
        gd, counts, dps, gqs=gdu_calls(gr[0])
        ed=[decode_gt(er[0][sample]) for sample in eur_ids]
        eur_called=sum(x is not None for x in ed)
        gd_called=counts['qc_called']; crg=gd_called/97; cre=eur_called/503
        row.update(GDU_site_FILTER=gr[0]['filter'],GDU_called_after_DP_GQ=gd_called,
                   GDU_missing_rate_postQC=fmt_ratio(1-crg),
                   GDU_low_or_missing_DP=counts['missing_or_low_DP'],
                   GDU_low_or_missing_GQ=counts['missing_or_low_GQ'],
                   GDU_raw_missing_or_invalid_GT=counts['raw_GT_missing_or_invalid'],
                   GDU_median_DP_accepted=median(dps),GDU_median_GQ_accepted=median(gqs),
                   EUR_called_postQC=eur_called,EUR_missing_rate_postQC=fmt_ratio(1-cre),
                   EUR_invalid_or_missing_GT=503-eur_called)
        reasons=[]
        if gr[0]['filter']!='PASS':reasons.append('GDU_SITE_FILTER_NOT_PASS')
        if crg < MIN_CALL_RATE: reasons.append('GDU_CALL_RATE_LT_0.95_AFTER_DP_GQ')
        if cre < MIN_CALL_RATE: reasons.append('EUR_CALL_RATE_LT_0.95')
        if reasons:
            row['genotype_QC_status']='FAIL'
            row['QC_reason']=';'.join(reasons)
            row['LD_status']='NOT_EVALUATED_QC_FAIL'
        else:
            row['genotype_QC_status']='PASS_GENOTYPE_QC'
            row['QC_reason']='PASS_DEFINED_QC_CHECKS'
            row['LD_status']='LD_PENDING'
            pass_records.append((row,ed,gd))
        report.append(row)
    print(f'Passing genotype QC: {len(pass_records)} of 1,051 exact candidate variants',flush=True)
    # Group by chromosome, and test pairwise LD only for positions within <=1 Mb.
    pass_records.sort(key=lambda x:(int(x[0]['CHROM']),int(x[0]['POS_GRCh38']),x[0]['rsID']))
    bychr=collections.defaultdict(list)
    for i,(r,ed,gd) in enumerate(pass_records):bychr[r['CHROM']].append(i)
    parent=list(range(len(pass_records)))
    def root(a):
        while parent[a]!=a:
            parent[a]=parent[parent[a]];a=parent[a]
        return a
    def merge(a,b):
        ra,rb=root(a),root(b)
        if ra!=rb:parent[rb]=ra
    pairs=[]
    max_r2=[None]*len(pass_records)
    for c,idxs in bychr.items():
        for ni,i in enumerate(idxs):
            ri,ei,_=pass_records[i]; p=int(ri['POS_GRCh38'])
            for j in idxs[ni+1:]:
                rj,ej,_=pass_records[j]
                if int(rj['POS_GRCh38'])-p>LD_MAX_DISTANCE_BP:break
                r2,n=r2_pair(ei,ej)
                if r2 is None:continue
                max_r2[i]=r2 if max_r2[i] is None else max(max_r2[i],r2)
                max_r2[j]=r2 if max_r2[j] is None else max(max_r2[j],r2)
                if r2>=LD_R2_THRESHOLD:
                    merge(i,j)
                    pairs.append({'rsID_1':ri['rsID'],'rsID_2':rj['rsID'],'CHROM':c,
                                  'POS_1':ri['POS_GRCh38'],'POS_2':rj['POS_GRCh38'],
                                  'distance_bp':abs(int(ri['POS_GRCh38'])-int(rj['POS_GRCh38'])),
                                  'EUR_pairwise_called_n':n,'EUR_genotype_dosage_r2':fmt_ratio(r2)})
    clusters=collections.defaultdict(list)
    for i in range(len(pass_records)):clusters[root(i)].append(i)
    # Choose LD representative by sample completeness, GQ, then genomic coordinate. No GDU-EUR AF difference used.
    cluster_order=sorted(clusters.values(),key=lambda ids:(int(pass_records[min(ids)][0]['CHROM']),int(pass_records[min(ids)][0]['POS_GRCh38'])))
    for ci,ids in enumerate(cluster_order,1):
        def priority(i):
            r=pass_records[i][0]
            return (-int(r['GDU_called_after_DP_GQ']),-int(r['EUR_called_postQC']),
                    -float(r['GDU_median_GQ_accepted'] or 0),int(r['POS_GRCh38']),r['rsID'])
        rep=min(ids,key=priority)
        name=f'LD{ci:04d}'
        for i in ids:
            r,ed,gd=pass_records[i]
            r.update(LD_cluster=name,LD_cluster_size=len(ids),LD_representative=pass_records[rep][0]['rsID'],
                     LD_max_r2_within_1Mb='' if max_r2[i] is None else fmt_ratio(max_r2[i]),
                     LD_status='LD_CONNECTED_COMPONENT_R2_GE_0.80' if len(ids)>1 else 'SINGLETON_OR_NO_MEASURABLE_LD',
                     LD_representative_panel_include='YES' if i==rep else 'NO')
    qc_columns=list(report[0].keys())
    write_tsv(out/'SNP_QC_report.tsv',report,qc_columns)
    passed=[r for r in report if r['genotype_QC_status']=='PASS_GENOTYPE_QC']
    pruned=[r for r in passed if r['LD_representative_panel_include']=='YES']
    write_tsv(out/'SNP_panel_QC_pass.tsv',passed,qc_columns)
    write_tsv(out/'SNP_panel_LD_representatives_preliminary.tsv',pruned,qc_columns)
    write_tsv(out/'LD_high_r2_pairs.tsv',pairs,['rsID_1','rsID_2','CHROM','POS_1','POS_2','distance_bp','EUR_pairwise_called_n','EUR_genotype_dosage_r2'])
    rules={
        'stage':'A3_candidate_genotype_QC_v1','date_utc':datetime.now(timezone.utc).isoformat(),
        'candidate_count':1120, 'exact_biallelic_input_count':1051,
        'GDU':{'n':97,'site_FILTER':'PASS','diploid_GT_alleles':[0,1], 'per_genotype_DP_min_inclusive':GDU_MIN_DP,
               'per_genotype_GQ_min_inclusive':GDU_MIN_GQ, 'call_rate_min_inclusive':MIN_CALL_RATE},
        'EUR':{'n':503,'diploid_GT_alleles':[0,1],'call_rate_min_inclusive':MIN_CALL_RATE,
               'per_genotype_DP_GQ':'not available in extracted GDS TSV; DO NOT assert tested'},
        'LD':{'population':'EUR_503','measure':'Pearson_r_squared_of_genotype_dosages','window_bp':LD_MAX_DISTANCE_BP,
              'threshold_r2_inclusive':LD_R2_THRESHOLD,'minimum_pairwise_called_samples':LD_MIN_PAIRWISE,
              'polymorphic_only':'r2 undefined if either marker is monomorphic',
              'selection':'connected components of thresholded pairs; highest GDU/EUR call rate, higher GDU median GQ, lower position',
              'role':'preliminary LD-thinned candidate panel; validate analogous background treatment before test'},
        'no_maf_filter':True,'no_HWE_filter':True,
        'important':'QC applies to candidates only. Matched-background SNP must undergo analogous QC at Stage5; platform-based biases unresolved.',
    }
    (out/'QC_rules_v1.json').write_text(json.dumps(rules,indent=2,ensure_ascii=False),encoding='utf-8')
    counts=collections.Counter(r['genotype_QC_status'] for r in report)
    fail_reasons=collections.Counter(reason for r in report if r['genotype_QC_status']=='FAIL' for reason in r['QC_reason'].split(';'))
    summary={
        'generated_utc':datetime.now(timezone.utc).isoformat(),
        'all_literature_candidates':len(report),'stage2_exact_biallelic_snv':1051,
        'QC_status_counts':dict(counts),'QC_failure_reasons_overlap':dict(fail_reasons),
        'candidate_QC_pass':len(passed),'EUR_LD_high_r2_pairs':len(pairs),
        'candidate_LD_clusters_including_singletons':len(cluster_order),
        'candidate_LD_representative_count':len(pruned),
        'source_sha256':{k:sha256(v) for k,v in paths.items()},
        'NOT_PERFORMED':['matched_background_candidate_equivalence','EUR_per_genotype_DP_GQ',
                         'genomic_mappability_coverage_assessment','final_matched_background_statistic','population_AF_effect_test'],
    }
    (out/'QC_summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding='utf-8')
    readme=f'''# DIPLOMA · Частина A · Етап 3 — кандидати QC v1\n\n## Результати за наявними даними\n\n- Усього літературних кандидатів: {len(report)}.\n- Попередньо однозначно зіставлених у двох вибірках: 1 051.\n- Пройшли визначені перевірки генотипів / site FILTER: **{len(passed)}**.\n- LD-зв'язаних пар із EUR r²≥0,8 в межах 1 Mb: **{len(pairs)}**.\n- Представників LD-кластерів: **{len(pruned)}** (попередня незалежна панель).\n\n## Що означає QC-PASS\n\nЛише точний бівалентний SNP, GDU site FILTER=PASS, GDU GT≥95% після індивідуальних DP≥10, GQ≥20; EUR GT≥95%. Неможливо перевірити EUR DP/GQ, оскільки їх немає у витягнутій GDS-таблиці. Порогів за MAF чи HWE не вводимо, щоб не усувати рідкісні кандидати без обґрунтування. Рівень LD визначено в EUR 503 за парними генотипними дозами, тільки на відстані до 1 Mb. Неінформативні (мономорфні) пари не трактуються як LD=0.\n\n## Файли\n\n- SNP_QC_report.tsv — **всі 1 120** кандидатів, включаючи всі причини невдалого зіставлення та відмови QC.\n- SNP_panel_QC_pass.tsv — кандидати, що пройшли визначені перевірки.\n- SNP_panel_LD_representatives_preliminary.tsv — по одному представнику на кластер високого LD; пріоритет якості, а не величини міжпопуляційної різниці.\n- LD_high_r2_pairs.tsv — усі виявлені пари r²≥0,8 у межах 1 Mb.\n- QC_rules_v1.json — критерії та правила, зафіксовані до обчислення основного порівняння частот.\n- QC_summary.json — перевірені підсумки.\n\n**Етап 3 щодо кандидатів опрацьований; перевірка такої самої технічної придатності matched background у майбутньому етапі 5 ще не виконана.** Для строгої популяційної порівнюваності потрібна також оцінка міжплатформних bias/спільної callability. Результати не доводять відмінності GDU–EUR.\n'''
    (out/'README_STAGE3_UA.md').write_text(readme,encoding='utf-8')
    print(json.dumps({k:summary[k] for k in ['QC_status_counts','candidate_QC_pass','EUR_LD_high_r2_pairs','candidate_LD_representative_count']},ensure_ascii=False,indent=2))
    print('Saved:',out,flush=True)

if __name__=='__main__':main()
