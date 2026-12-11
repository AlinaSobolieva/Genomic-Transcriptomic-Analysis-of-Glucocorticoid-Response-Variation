#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA / Part A / Stage 5.9A.

Identify additional *eligible*, same-chromosome matched control options from
already harmonized GDU and EUR site-level tables. DOES NOT compute LD or replace
Stage 5.7 provisional matched background.

Matching uses only EUR MAF, functional category, sample callability and distance
from literature candidates; never GDU-EUR population frequency difference.
"""
from __future__ import annotations

import csv
import hashlib
import json
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE / "STAGE5_MATCHED_BACKGROUND_RESULTS"
OUT = BASE / "STAGE5_9_CHROM_EXPANSION"
CALIPER = 0.005
WINDOW = 1_000_000
MIN_GDU_CALLED = 93  # ceil(0.95 * 97)
MIN_EUR_CALLED = 478 # ceil(0.95 * 503)


def locate(name: str) -> Path:
    for root in (BASE, HERE,
                 HERE / "GDU_1120_RESULTS" / "STEP2_GRCh38_MAPPING"):
        path = root / name
        if path.is_file():
            return path
    raise FileNotFoundError(f"Missing {name}; leave original Stage 2/5 directories unchanged")


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write_rows(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, delimiter="\t", fieldnames=header, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def key(chrom, pos, ref, alt):
    return f"{str(chrom).removeprefix('chr')}:{int(pos)}:{ref}:{alt}"


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    inputs = {
        'gdu': locate('step5_GDU_background_pool_preEUR.tsv'),
        'eur': locate('step5_EUR_background_sites_preQC.tsv'),
        'targets': locate('step5_candidate_matching_targets.tsv'),
        'candidate_mappings': locate('candidate_1120_GRCh38_GDU_coordinate_audit.tsv'),
        'previous_LD_sites': locate('step5_5B_EUR_LD_sites.tsv'),
    }
    OUT.mkdir(parents=True, exist_ok=True)

    # Full 1120-rsID panel: 1112 canonically mapped positions, irrespective of QC.
    mapped_positions = defaultdict(set)
    for row in read_rows(inputs['candidate_mappings']):
        chrom = row['GRCh38_chr'].replace('chr', '')
        pos = row['GRCh38_start_1based']
        if chrom in [str(i) for i in range(1, 23)] and pos:
            mapped_positions[chrom].add(int(pos))
    mapped = {ch: sorted(pos) for ch, pos in mapped_positions.items()}

    # Enforce exact biallelic REF+ALT match. Never assign AF=0 for missing sites.
    eur = {}
    for row in read_rows(inputs['eur']):
        alleles = row['ALLELES'].upper().split(',')
        if len(alleles)!=2 or any(x not in {'A','C','G','T'} for x in alleles):
            continue
        try:
            n = int(row['EUR_N_CALLED'])
            af = float(row['EUR_ALT_AF'])
        except (ValueError, TypeError):
            continue
        if n < MIN_EUR_CALLED or not (0<=af<=1):
            continue
        k=key(row['CHROM'], row['POS'], alleles[0], alleles[1])
        if k in eur:
            raise ValueError('Duplicate exact REF/ALT in EUR file: '+k)
        eur[k]=(n, af)

    prev_LD_keys = {r['SITE_KEY'] for r in read_rows(inputs['previous_LD_sites'])}
    eligible = defaultdict(list)
    counts = Counter()
    for row in read_rows(inputs['gdu']):
        chrom = row['CHROM'].replace('chr','')
        if chrom not in mapped or not row['POS_GRCh38']:
            continue
        try:
            ngdu=int(row['GDU_n_called_DP10_GQ20'])
            pos=int(row['POS_GRCh38'])
        except ValueError:
            continue
        if ngdu < MIN_GDU_CALLED:
            continue
        k=key(chrom,pos,row['REF'],row['ALT'])
        if k not in eur:
            continue
        cp=mapped[chrom]
        i=bisect_left(cp,pos)
        dist=min((abs(cp[j]-pos) for j in (i-1,i) if 0<=j<len(cp)), default=10**12)
        if dist<=WINDOW:
            continue
        ne,af=eur[k]
        a={
            'control_SITE_KEY':k,'control_CHROM':chrom,
            'control_POS_GRCh38':str(pos),
            'control_REF':row['REF'],'control_ALT':row['ALT'],
            'control_GDU_ANN_context':row['GDU_ANN_context'],
            'control_EUR_MAF':min(af,1-af),
            'control_EUR_ALT_AF':af,
            'control_EUR_n_called':ne,'control_GDU_n_called_DP10_GQ20':ngdu,
            'control_distance_to_nearest_candidate_bp':dist,
            'existing_in_5_5B_LD_matrix':k in prev_LD_keys,
        }
        eligible[(chrom,row['GDU_ANN_context'])].append(a)
        counts['joint_GDU_EUR_eligible_gt1Mb']+=1

    # Sorted per-chromosome/annotation EUR-MAF vectors permit exact caliper search.
    maf_index={}
    for group, arr in eligible.items():
        arr.sort(key=lambda r:(r['control_EUR_MAF'],r['control_SITE_KEY']))
        maf_index[group]=[r['control_EUR_MAF'] for r in arr]

    options=[]
    coverage=[]
    new_sites={}
    known_sites={}
    for cand in read_rows(inputs['targets']):
        if cand['LD_representative'].strip().upper()!='YES':
            continue
        cid=cand['rsID']
        ch=cand['CHROM'].replace('chr','')
        cat=cand['GDU_ANN_context']
        try:
            maf=float(cand['EUR_MAF_preliminary'])
        except ValueError:
            raise ValueError('Missing EUR MAF for '+cid)
        arr=eligible.get((ch,cat),[])
        mafs=maf_index.get((ch,cat),[])
        lo=bisect_left(mafs,maf-CALIPER-1e-10)
        hi=bisect_right(mafs,maf+CALIPER+1e-10)
        matches=arr[lo:hi]
        n_old=0
        for opt in matches:
            is_old=opt['existing_in_5_5B_LD_matrix']
            n_old+=int(is_old)
            k=opt['control_SITE_KEY']
            if is_old:known_sites[k]=opt
            else:new_sites[k]=opt
            options.append({
                'candidate_rsID':cid,
                'candidate_CHROM':ch,
                'candidate_GDU_ANN_context':cat,
                'candidate_EUR_MAF':f'{maf:.9f}',
                'control_SITE_KEY':k,
                'control_CHROM':ch,
                'control_POS_GRCh38':opt['control_POS_GRCh38'],
                'control_REF':opt['control_REF'],
                'control_ALT':opt['control_ALT'],
                'control_GDU_ANN_context':cat,
                'control_EUR_MAF':f'{opt["control_EUR_MAF"]:.9f}',
                'abs_EUR_MAF_difference':f'{abs(maf-opt["control_EUR_MAF"]):.9f}',
                'control_EUR_n_called':opt['control_EUR_n_called'],
                'control_GDU_n_called_DP10_GQ20':opt['control_GDU_n_called_DP10_GQ20'],
                'distance_to_nearest_candidate_bp':opt['control_distance_to_nearest_candidate_bp'],
                'present_in_previous_5_5B_LD_matrix':int(is_old)
            })
        coverage.append({
            'candidate_rsID':cid,'candidate_CHROM':ch,'context':cat,
            'same_chrom_options_after_1Mb_and_MAF':len(matches),
            'options_with_existing_5_5B_LD':n_old,
            'new_options_needing_LD_genotypes':len(matches)-n_old,
        })

    if len(coverage)!=987:
        raise ValueError(f'Expected 987 LD representative candidates, got {len(coverage)}')

    opt_header=['candidate_rsID','candidate_CHROM','candidate_GDU_ANN_context',
        'candidate_EUR_MAF','control_SITE_KEY','control_CHROM','control_POS_GRCh38',
        'control_REF','control_ALT','control_GDU_ANN_context','control_EUR_MAF',
        'abs_EUR_MAF_difference','control_EUR_n_called',
        'control_GDU_n_called_DP10_GQ20','distance_to_nearest_candidate_bp',
        'present_in_previous_5_5B_LD_matrix']
    write_rows(OUT/'step5_9_samechrom_options_fullpool.tsv',opt_header,options)
    write_rows(OUT/'step5_9_candidate_chromosome_coverage.tsv',
        ['candidate_rsID','candidate_CHROM','context','same_chrom_options_after_1Mb_and_MAF',
         'options_with_existing_5_5B_LD','new_options_needing_LD_genotypes'],coverage)
    site_header=['control_SITE_KEY','control_CHROM','control_POS_GRCh38','control_REF','control_ALT',
        'control_GDU_ANN_context','control_EUR_MAF','control_EUR_ALT_AF','control_EUR_n_called',
        'control_GDU_n_called_DP10_GQ20','control_distance_to_nearest_candidate_bp',
        'existing_in_5_5B_LD_matrix']
    write_rows(OUT/'step5_9_new_samechrom_sites_for_EUR_LD.tsv',site_header,
        [new_sites[k] for k in sorted(new_sites)])

    summary={
        'stage':'5.9A_OPTION_EXPANSION_FEASIBILITY_ONLY_NOT_FINAL_MATCHED_BACKGROUND',
        'generated_UTC':datetime.now(timezone.utc).isoformat(timespec='seconds'),
        'LD_representative_candidates':len(coverage),
        'full_joint_pool_gt1Mb':counts['joint_GDU_EUR_eligible_gt1Mb'],
        'candidate_same_chromosome_options':len(options),
        'unique_same_chromosome_control_sites':len(known_sites)+len(new_sites),
        'control_sites_already_in_5_5B_LD_matrix':len(known_sites),
        'additional_control_sites_needing_individual_EUR_genotypes_for_LD':len(new_sites),
        'candidates_with_at_least_1_samechrom_option':sum(int(r['same_chrom_options_after_1Mb_and_MAF']>0) for r in coverage),
        'candidates_with_at_least_8_samechrom_options':sum(int(r['same_chrom_options_after_1Mb_and_MAF']>=8) for r in coverage),
        'candidates_with_no_samechrom_options':sum(int(r['same_chrom_options_after_1Mb_and_MAF']==0) for r in coverage),
        'candidates_with_at_least_1_already_LD_characterized_samechrom_option':sum(int(r['options_with_existing_5_5B_LD']>0) for r in coverage),
        'EUR_MAF_abs_tolerance':CALIPER,
        'minimum_called_GDU':MIN_GDU_CALLED,
        'minimum_called_EUR':MIN_EUR_CALLED,
        'minimum_distance_to_any_of_1112_mapped_literature_sites_exclusive_bp':WINDOW,
        'inputs_SHA256':{name:sha256(path) for name,path in inputs.items()},
        'WARNING':[
            'These are ELIGIBLE options only; extra controls lack LD genotype audit.',
            'No GDU-vs-EUR allele-frequency DIFFERENCE used for selection.',
            'Chromosome balance and LD density matching are not yet established.',
            'EUR FILTER/QUAL and per-genotype DP/GQ unavailable in supplied GDS; cross-platform comparability remains uncertain.',
            'DO NOT use this expanded pool for matched-set significance testing until validated.'
        ]
    }
    (OUT/'step5_9_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print('=== STAGE5.9A SAME-CHROMOSOME POOL EXPANSION ===')
    for name in ['full_joint_pool_gt1Mb','candidate_same_chromosome_options',
         'unique_same_chromosome_control_sites','control_sites_already_in_5_5B_LD_matrix',
         'additional_control_sites_needing_individual_EUR_genotypes_for_LD',
         'candidates_with_at_least_1_samechrom_option',
         'candidates_with_at_least_8_samechrom_options',
         'candidates_with_no_samechrom_options']:
        print(name+':',summary[name])
    print('Output:',OUT)
    print('IMPORTANT: no new LD computed, matched background is NOT FINAL')

if __name__=='__main__':
    main()
