#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA Part A / Stage 5a: build a reproducible GDU QC-passed genomic null pool.

This DOES NOT create matched_background.tsv and DOES NOT run a population test.
Input: the original GDU annotated genome-wide VCF, Stage-4 allele_frequencies.tsv,
       the GRCh38 audit and two small candidate/rescue VCFs.
Output: random stratified pool with GDU genotype QC; candidate context table.
Uses only Python standard library and reads the original compressed VCF once.
"""
import bisect
import csv
import gzip
import json
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'STAGE5_MATCHED_BACKGROUND_RESULTS'
VCF = ROOT / 'Ukraine_bgi_all_ann_GWAS_Clinvar.vcf.gz'
FREQ = ROOT / 'STAGE4_FREQUENCIES_RESULTS' / 'allele_frequencies.tsv'
AUDIT = ROOT / 'GDU_1120_RESULTS' / 'STEP2_GRCh38_MAPPING' / 'candidate_1120_GRCh38_GDU_coordinate_audit.tsv'
VCF_CAND = ROOT / 'GDU_1120_RESULTS' / 'GDU_candidate_records_by_rsID_preQC.vcf.gz'
VCF_RESCUE = ROOT / 'GDU_1120_RESULTS' / 'STEP2_POSITION_RESCUE' / 'GDU_records_at_39_positions_preQC.vcf.gz'

SEED = 20261104
EXCLUSION_BP = 20_000  # PRELIMINARY near-candidate exclusion; EUR LD proxies excluded later
GDU_CALL_RATE_MIN = 0.95
GDU_DP_MIN = 10
GDU_GQ_MIN = 20

# Stratification means rare classes are not overwhelmed by intergenic variants.
# Selection is random WITHIN annotation class and does not depend on GDU-EUR delta AF.
# The acceptance probabilities reduce expensive parsing of 18M samples.
CLASS_CONFIG = {
    'CODING_SPLICE':      {'quota': 28000, 'p': 0.40},
    'UTR':                {'quota': 18000, 'p': 0.50},
    'INTRONIC':           {'quota': 60000, 'p': 0.065},
    'OTHER_GENIC':        {'quota': 25000, 'p': 0.28},
    'UPSTREAM_DOWNSTREAM':{'quota': 45000, 'p': 0.12},
    'INTERGENIC':         {'quota': 70000, 'p': 0.10},
    'UNANNOTATED':        {'quota': 12000, 'p': 0.20},
}

CODING = {
    'frameshift_variant','stop_gained','stop_lost','start_lost','start_retained_variant',
    'stop_retained_variant','missense_variant','synonymous_variant',
    'protein_altering_variant','inframe_insertion','inframe_deletion',
    'splice_acceptor_variant','splice_donor_variant','splice_region_variant',
    'splice_polypyrimidine_tract_variant','splice_donor_5th_base_variant',
}
UTR = {'3_prime_UTR_variant','5_prime_UTR_variant'}
INTRON = {'intron_variant','non_coding_transcript_intron_variant'}
UPDOWN = {'upstream_gene_variant','downstream_gene_variant'}
INTERGENIC = {'intergenic_region'}
GENIC = {
    'non_coding_transcript_exon_variant','non_coding_transcript_variant',
    'coding_sequence_variant','mature_miRNA_variant','regulatory_region_variant',
    'feature_elongation','feature_truncation','transcript_ablation',
}

def norm_chrom(s):
    s = str(s).removeprefix('chr')
    return s if s in {str(i) for i in range(1,23)} else None

def read_tsv(path):
    with path.open('r', encoding='utf-8-sig', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))

def annotations(info):
    # Several alternative transcripts may exist for each ALT allele.
    # Apply the most severe consequence category from the annotated record.
    for field in info.split(';'):
        if field.startswith('ANN='):
            terms = set()
            for ann in field[4:].split(','):
                chunks = ann.split('|')
                if len(chunks) >= 2:
                    terms.update(chunks[1].split('&'))
            return terms
    return set()

def context_class(info):
    terms = annotations(info)
    if terms & CODING: return 'CODING_SPLICE'
    if terms & UTR: return 'UTR'
    if terms & INTRON: return 'INTRONIC'
    if terms & GENIC: return 'OTHER_GENIC'
    if terms & UPDOWN: return 'UPSTREAM_DOWNSTREAM'
    if terms & INTERGENIC: return 'INTERGENIC'
    return 'UNANNOTATED'

def key_fields(fields):
    chrom = norm_chrom(fields[0])
    if not chrom: return None
    try: pos = int(fields[1])
    except (ValueError, IndexError): return None
    ref, alt = fields[3].upper(), fields[4].upper()
    if len(ref) != 1 or len(alt) != 1 or ref not in 'ACGT' or alt not in 'ACGT':
        return None
    return chrom, pos, ref, alt

def load_small_candidate_context(files):
    mapped = {}
    for path in files:
        if not path.is_file():
            raise FileNotFoundError(f'Missing small candidate VCF: {path}')
        with gzip.open(path,'rt',encoding='utf-8',errors='replace') as fh:
            for line in fh:
                if line.startswith('#'): continue
                fields = line.rstrip('\n').split('\t',8)
                if len(fields) < 8: continue
                key = key_fields(fields)
                if key:
                    mapped[key] = context_class(fields[7])
    return mapped

def gt_summary(fields, expected_n):
    if len(fields) < 10: return None
    fmt = fields[8].split(':')
    try:
        i_gt, i_dp, i_gq = fmt.index('GT'), fmt.index('DP'), fmt.index('GQ')
    except ValueError:
        return None
    sample_values = fields[9].rstrip('\r\n').split('\t')
    if len(sample_values) != expected_n:
        return None
    ac, n = 0, 0
    for value in sample_values:
        parts = value.split(':')
        if len(parts) <= max(i_gt,i_dp,i_gq): continue
        gt = parts[i_gt].replace('|','/')
        if gt not in ('0/0','0/1','1/0','1/1'): continue
        try:
            dp, gq = float(parts[i_dp]), float(parts[i_gq])
        except ValueError:
            continue
        if not (math.isfinite(dp) and math.isfinite(gq) and dp >= GDU_DP_MIN and gq >= GDU_GQ_MIN):
            continue
        n += 1
        ac += int(gt[0]) + int(gt[2])
    if n/expected_n < GDU_CALL_RATE_MIN:
        return None
    return n, ac, n*2

def check_paths():
    needed = [VCF,FREQ,AUDIT,VCF_CAND,VCF_RESCUE]
    missing = [str(p) for p in needed if not p.is_file()]
    if missing:
        raise SystemExit('Missing inputs (do not rename or move folders):\n'+'\n'.join(missing))

def main():
    check_paths()
    all_candidates = read_tsv(FREQ)
    if len(all_candidates) != 1120:
        raise ValueError(f'Expected 1120 candidates in Stage4 AF table; found {len(all_candidates)}')
    candidate_rsid = {r['rsID'] for r in all_candidates}
    if len(candidate_rsid) != 1120: raise ValueError('Duplicate rsIDs in Stage4 candidates')
    audit = read_tsv(AUDIT)
    excluded_positions = defaultdict(set)
    for row in audit:
        c = norm_chrom(row['GRCh38_chr'])
        try: p = int(row['GRCh38_start_1based'])
        except (ValueError,TypeError): continue
        if c and p > 0: excluded_positions[c].add(p)
    # Include all GDU coords, including those without canonical Ensembl mapping.
    for row in audit:
        c = norm_chrom(row['GDU_chr'])
        try: p = int(row['GDU_POS_1based'])
        except (ValueError,TypeError): continue
        if c and p > 0: excluded_positions[c].add(p)
    excluded_positions = {c: sorted(positions) for c,positions in excluded_positions.items()}
    candidate_context_lookup = load_small_candidate_context((VCF_CAND, VCF_RESCUE))

    targets = []
    absent_context = []
    for row in all_candidates:
        if row['genotype_QC_status'] != 'PASS_GENOTYPE_QC': continue
        chrom = norm_chrom(row['CHROM'])
        if chrom is None: raise ValueError(f'QC-PASS target not autosomal: {row["rsID"]}')
        key = chrom, int(row['POS_GRCh38']), row['REF'].upper(), row['ALT'].upper()
        ctx = candidate_context_lookup.get(key)
        if ctx is None: absent_context.append(row['rsID']);ctx = 'UNANNOTATED'
        eaf = float(row['EUR_ALT_AF'])
        targets.append(dict(rsID=row['rsID'], CHROM=chrom, POS_GRCh38=key[1], REF=key[2], ALT=key[3],
                            EUR_MAF_preliminary=min(eaf,1-eaf), EUR_ALT_AF_preliminary=eaf,
                            GDU_ANN_context=ctx, LD_representative=row['LD_representative_panel_include']))
    if len(targets) != 1011:
        raise ValueError(f'Expected 1011 Stage3-PASS candidates, got {len(targets)}')
    if absent_context:
        raise ValueError(f'Candidate VCF context missing for {len(absent_context)} QC-PASS SNPs; examples: {absent_context[:10]}')

    rng = random.Random(SEED)
    reservoirs = {c: [] for c in CLASS_CONFIG}
    seen_eligible = Counter()
    scanned = 0
    candidate_skips = 0
    nearby_skips = 0
    sampled_for_qc = 0
    qc_rejected = 0
    sample_ids = []
    if not VCF.is_file(): raise FileNotFoundError(VCF)
    print('Stage5a: reading original annotated GDU VCF (once).', flush=True)
    print('Existing candidate AFs are NOT used for pool selection.',flush=True)
    with gzip.open(VCF, 'rt', encoding='utf-8', errors='replace', newline='') as fh:
        for line in fh:
            if line.startswith('##'): continue
            if line.startswith('#CHROM'):
                sample_ids = line.rstrip('\r\n').split('\t')[9:]
                if len(sample_ids) != 97 or len(set(sample_ids)) != 97:
                    raise ValueError(f'Unexpected GDU sample count: {len(sample_ids)}')
                continue
            if line.startswith('#'): continue
            if not sample_ids: raise ValueError('VCF #CHROM header not found')
            scanned += 1
            if scanned % 1000000 == 0:
                print(f'  scanned {scanned:,} records; reservoir {sum(map(len,reservoirs.values())):,}', flush=True)
            # Fast sample before parsing expensive per-individual fields.
            header = line.split('\t', 9)
            if len(header) < 10 or header[6] != 'PASS': continue
            key = key_fields(header)
            if key is None: continue
            chrom,pos,ref,alt = key
            if header[2] not in ('.',''):
                present_rsids = set(header[2].replace(',',';').split(';'))
                if present_rsids & candidate_rsid:
                    candidate_skips += 1
                    continue
            positions = excluded_positions.get(chrom,())
            idx = bisect.bisect_left(positions,pos)
            if (idx < len(positions) and positions[idx]-pos <= EXCLUSION_BP) or (idx>0 and pos-positions[idx-1]<=EXCLUSION_BP):
                nearby_skips += 1
                continue
            if rng.random() > 0.23:  # cheap first-pass throttle; independent of population AF
                continue
            info_context = context_class(header[7])
            config = CLASS_CONFIG[info_context]
            if rng.random() > config['p']:
                continue
            sampled_for_qc += 1
            summary = gt_summary(header, expected_n=97)
            if summary is None:
                qc_rejected += 1
                continue
            n,ac,an = summary
            seen_eligible[info_context] += 1
            record = (chrom,pos,ref,alt,info_context,header[2],header[5],n,ac,an)
            reservoir = reservoirs[info_context]
            quota = config['quota']
            if len(reservoir) < quota:
                reservoir.append(record)
            else:
                j = rng.randrange(seen_eligible[info_context])
                if j < quota: reservoir[j] = record

    OUT.mkdir(parents=True, exist_ok=True)
    pool = [r for rs in reservoirs.values() for r in rs]
    pool.sort(key=lambda x: (int(x[0]),x[1],x[2],x[3]))
    pool_fields = ['CHROM','POS_GRCh38','REF','ALT','GDU_ANN_context','GDU_VCF_ID','GDU_VCF_QUAL',
                   'GDU_n_called_DP10_GQ20','GDU_ALT_AC_DP10_GQ20','GDU_AN_DP10_GQ20']
    with (OUT/'step5_GDU_background_pool_preEUR.tsv').open('w',encoding='utf-8',newline='') as f:
        wr=csv.writer(f,delimiter='\t');wr.writerow(pool_fields);wr.writerows(pool)
    with (OUT/'step5_candidate_matching_targets.tsv').open('w',encoding='utf-8',newline='') as f:
        fields = list(targets[0])
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(targets)
    summary = {
        'status':'STAGE5A_GDU_BACKGROUND_POOL_ONLY_NOT_MATCHED',
        'source_vcf':VCF.name,
        'source_stage4':str(FREQ.relative_to(ROOT)),
        'seed':SEED,
        'candidate_total':1120,
        'candidate_QC_PASS_targets':len(targets),
        'candidate_LD_representatives':sum(t['LD_representative']=='YES' for t in targets),
        'candidate_mapping_context_missing':len(absent_context),
        'original_VCF_records_scanned':scanned,
        'candidate_ID_skips':candidate_skips,
        'near_candidate_skips':nearby_skips,
        'near_candidate_exclusion_bp':EXCLUSION_BP,
        'variants_preselected_for_genotype_QC':sampled_for_qc,
        'variants_rejected_at_GDU_genotype_QC':qc_rejected,
        'background_pool_size_preEUR':len(pool),
        'background_context_counts':dict(Counter(r[4] for r in pool)),
        'selection_by_genotype_AF_difference':'NEVER',
        'QC':{'site_FILTER':'PASS', 'GDU_GT':'diploid 0/0,0/1,1/0,1/1',
              'GDU_DP_min':GDU_DP_MIN,'GDU_GQ_min':GDU_GQ_MIN,'GDU_call_rate_min':GDU_CALL_RATE_MIN},
        'next_steps':['extract EUR 503 AF/genotype callability, site FILTER and QUAL for pool',
                      'ensure REF/ALT exact match between cohorts',
                      'match EUR MAF and genomic annotation; validate LD/callability',
                      'remove high-LD proxies of candidate SNPs; evaluate balance',
                      'only then write matched_background.tsv'],
        'warning':'GDU VCF is variant-site ascertained. Site presence is not a callability mask; unrecorded variants are NOT coded AF=0. Technical platform biases remain possible.'
    }
    with (OUT/'step5_GDU_background_pool_summary.json').open('w',encoding='utf-8') as f:
        json.dump(summary,f,indent=2,ensure_ascii=False)
    print('\n=== STAGE5A GDU POOL COMPLETE ===')
    print('Original VCF records:',f'{scanned:,}')
    print('Candidate targets:',len(targets))
    print('Pre-EUR QC-passed background pool:',len(pool))
    print('Saved outputs to:',OUT)
    print('IMPORTANT: matched background has NOT been constructed yet; EUR AF, LD, balance pending.')

if __name__ == '__main__':
    try: main()
    except (FileNotFoundError,ValueError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr);sys.exit(1)
