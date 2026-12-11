#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA Stage 2: positional audit of 39 rsIDs not matched in GDU VCF ID.

Usage (Windows PowerShell):
    py -3 step2_rescue_39_GDU_positions.py

Place this script in the 'program' folder beside the large compressed GDU VCF.
The 41-row file from the previous stage should reside at:
   program/GDU_1120_RESULTS/STEP2_GRCh38_MAPPING/GDU_41_missing_rsID_GRCh38_positions.tsv

This script scans the original VCF.gz once, does not decompress to disk, does
not alter original files, and reports ALL records at target positions. A
positional match is not by itself evidence of variant/allele equivalence.
"""
import csv
import gzip
import json
import sys
from pathlib import Path
from collections import Counter, defaultdict
from datetime import datetime, timezone

BASE = Path(__file__).resolve().parent
VCF = BASE / 'Ukraine_bgi_all_ann_GWAS_Clinvar.vcf.gz'
POSITIONS = BASE / 'GDU_1120_RESULTS' / 'STEP2_GRCh38_MAPPING' / 'GDU_41_missing_rsID_GRCh38_positions.tsv'
OUT = BASE / 'GDU_1120_RESULTS' / 'STEP2_POSITION_RESCUE'


def norm_chr(s):
    return s.strip().removeprefix('chr').upper()


def allele_check(expected_string, ref, alt):
    expected = [a.upper() for a in expected_string.split('/') if a]
    found = [ref.upper()] + [a.upper() for a in alt.split(',')]
    if not expected:
        return 'NO_ENSEMBL_ALLELES'
    if not (len(ref) == 1 and all(len(a) == 1 and a in 'ACGT' for a in alt.upper().split(',')) and ref.upper() in 'ACGT'):
        return 'COMPLEX_OR_NON_SNV_REVIEW'
    if len(expected[0]) == 1 and ref.upper() == expected[0] and all(a in expected[1:] for a in found[1:]):
        return 'REF_AND_ALT_SUBSET_OF_ENSEMBL'
    if set(found).issubset(set(expected)):
        return 'ALLELE_SET_COMPATIBLE_REF_ORDER_REVIEW'
    return 'ALLELE_DISCORDANCE_REVIEW'


def genotype_calls(fields, sample_count):
    fmt=fields[8].split(':') if len(fields)>8 else []
    if 'GT' not in fmt:
        return 0, 0, 'NO_GT_IN_FORMAT'
    idx=fmt.index('GT')
    evaluated=0
    alt_copies=0
    for val in fields[9:]:
        v=val.split(':')
        if idx >= len(v):
            continue
        gt=v[idx].replace('|','/').split('/')
        alleles=[a for a in gt if a not in ('.','')]
        if len(alleles) != len(gt):
            continue
        if not alleles or any(not a.isdigit() for a in alleles):
            continue
        evaluated += 1
        alt_copies += sum(int(a) > 0 for a in alleles)
    return evaluated, alt_copies, ('GT_PRESENT' if len(fields[9:]) == sample_count else 'SAMPLE_COLUMNS_MISMATCH')


def main():
    print('Stage 2: positional rescue for GDU candidate rsIDs',flush=True)
    for p in (VCF,POSITIONS):
        if not p.is_file():
            sys.exit(f'ERROR: cannot find file: {p}\nPlace the script in the program folder and keep the previous stage output in its original location.')
    with POSITIONS.open(encoding='utf-8-sig',newline='') as fh:
        rsrows=list(csv.DictReader(fh,delimiter='\t'))
    coords=defaultdict(list)
    unmapped=[]
    for r in rsrows:
        if r['position_status']=='NOT_MATCHED_BY_GDU_VCF_ID_NEEDS_POSITION_SCAN':
            ch=norm_chr(r['GRCh38_chr'])
            pos=r['GRCh38_start_1based']
            if not ch or not pos.isdigit() or r['GRCh38_end_1based'] != pos:
                unmapped.append(r)
                continue
            coords[(ch,int(pos))].append(r)
        else:
            unmapped.append(r)
    print(f'Input records: {len(rsrows)}; distinct positions: {len(coords)}; without scannable coordinate: {len(unmapped)}',flush=True)
    if len(rsrows)!=41 or len(coords)!=39:
        print('WARNING: expected 41 rows and 39 unique positions. Review source TSV before interpretation.',flush=True)

    OUT.mkdir(parents=True,exist_ok=True)
    raw_out=OUT/'GDU_records_at_39_positions_preQC.vcf.gz'
    results=[]
    found_sites=set()
    nrecords=0
    sample_count=0
    site_counter=0
    with gzip.open(VCF,'rb') as src, gzip.open(raw_out,'wb',compresslevel=6) as dst:
        for line in src:
            if line.startswith(b'#'):
                dst.write(line)
                if line.startswith(b'#CHROM'):
                    sample_count=len(line.rstrip(b'\r\n').split(b'\t'))-9
                    if sample_count !=97:
                        print(f'WARNING: sample count is {sample_count}, not 97',flush=True)
                continue
            nrecords+=1
            if nrecords % 2_000_000==0:
                print(f'  processed {nrecords:,} VCF records; target sites observed {len(found_sites)}/{len(coords)}',flush=True)
            parts=line.split(b'\t',5)
            if len(parts)<5:
                continue
            try:
                key=(norm_chr(parts[0].decode('ascii')),int(parts[1]))
            except (UnicodeError,ValueError):
                continue
            if key not in coords:
                continue
            dst.write(line)
            found_sites.add(key)
            site_counter+=1
            fields=line.decode('utf-8',errors='replace').rstrip('\r\n').split('\t')
            ncalled,altcopies,gtstatus=genotype_calls(fields,sample_count)
            for r in coords[key]:
                results.append({
                    'rsID':r['rsID'], 'Ensembl_GRCh38_chr':r['GRCh38_chr'],
                    'Ensembl_GRCh38_pos':r['GRCh38_start_1based'],
                    'Ensembl_alleles':r['Ensembl_alleles'],
                    'GDU_CHROM':fields[0], 'GDU_POS':fields[1],
                    'GDU_ID':fields[2], 'GDU_REF':fields[3], 'GDU_ALT':fields[4],
                    'GDU_FILTER':fields[6],
                    'allele_assessment':allele_check(r['Ensembl_alleles'],fields[3],fields[4]),
                    'called_sample_count_preQC':ncalled,
                    'has_GT':gtstatus,
                    'note':'POSITIONAL_ASSOCIATION_ONLY_ALLELE_ID_AND_QUALITY_REVIEW_REQUIRED'
                })
    cols=['rsID','Ensembl_GRCh38_chr','Ensembl_GRCh38_pos','Ensembl_alleles','GDU_CHROM','GDU_POS','GDU_ID','GDU_REF','GDU_ALT','GDU_FILTER','allele_assessment','called_sample_count_preQC','has_GT','note']
    identified={r['rsID'] for r in results}
    for r in rsrows:
        if r['rsID'] in identified:
            continue
        results.append({
            'rsID':r['rsID'], 'Ensembl_GRCh38_chr':r['GRCh38_chr'],
            'Ensembl_GRCh38_pos':r['GRCh38_start_1based'], 'Ensembl_alleles':r['Ensembl_alleles'],
            'allele_assessment':('NO_CANONICAL_GRCH38_MAPPING' if r['position_status']=='NO_GRCH38_CANONICAL_MAPPING' else 'NO_RECORD_AT_GRCH38_POSITION_IN_GDU_VCF'),
            'note':'MISSING_RECORD_IS_NOT_EQUIVALENT_TO_ALT_AF_ZERO'
        })
    results.sort(key=lambda x:int(x['rsID'][2:]) if x['rsID'].startswith('rs') and x['rsID'][2:].isdigit() else x['rsID'])
    outtsv=OUT/'GDU_41_rsID_position_rescue_audit.tsv'
    with outtsv.open('w',encoding='utf-8',newline='') as fh:
        w=csv.DictWriter(fh,delimiter='\t',fieldnames=cols,extrasaction='ignore');w.writeheader();w.writerows(results)

    valid={'REF_AND_ALT_SUBSET_OF_ENSEMBL','ALLELE_SET_COMPATIBLE_REF_ORDER_REVIEW'}
    id_to_results=defaultdict(list)
    for r in results:
        id_to_results[r['rsID']].append(r)
    status=Counter()
    for r in rsrows:
        rr=id_to_results[r['rsID']]
        if any(x['allele_assessment'] in valid for x in rr):status['coordinate_and_Ensembl_allele_set_compatible_preQC']+=1
        elif any(x.get('GDU_CHROM') for x in rr):status['coordinate_found_but_alleles_complex_or_discordant']+=1
        elif r['position_status']=='NO_GRCH38_CANONICAL_MAPPING':status['no_canonical_GRCh38_mapping']+=1
        else:status['no_GDU_VCF_record_at_mapped_position']+=1
    summary={
        'created_utc':datetime.now(timezone.utc).isoformat(),
        'GDU_source_VCF':VCF.name,
        'whole_gzip_stream_read_successfully':True,
        'records_scanned':nrecords,
        'samples_detected':sample_count,
        'rsIDs_in_input_list':len(rsrows),
        'mapped_sites_scanned':len(coords),
        'VCF_records_at_target_positions':site_counter,
        'unique_positionally_found_rsIDs':len(identified),
        'per_rsID_status_counts':dict(status),
        'allele_assessment_record_counts':dict(Counter(r['allele_assessment'] for r in results)),
        'IMPORTANT':'Coordinate match alone does not guarantee biological rsID or effect allele identity. No final QC or population-frequency inference was performed. Absent VCF records are not AF=0.',
    }
    summ=OUT/'GDU_39_position_rescue_summary.json'
    summ.write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding='utf-8')
    print('\nFinished:',flush=True)
    print('  Candidate status:',dict(status),flush=True)
    print('  Saved:',outtsv,flush=True)
    print('  Saved:',summ,flush=True)
    print('  Saved:',raw_out,flush=True)
    print('Send the small JSON and TSV to ChatGPT; keep the candidate-position VCF locally.',flush=True)

if __name__=='__main__':
    try:main()
    except (OSError,ValueError,RuntimeError) as exc:sys.exit(f'ERROR: {exc}')
