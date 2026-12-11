#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Part C / Stage 12: traceable SNP -> published QTL target -> A549 RNA-seq join.

Input: only aggregate/publication-derived TSV tables, no individual genotypes.
Python 3.9+, standard library only. Reproducible; no imputation, annotation guesses,
or new DE tests. If a target-gene identifier is ambiguous, it remains ambiguous.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

HOURS = (1, 3, 5, 7, 9, 11)
SHORTLIST = ("CDC6", "MCM3", "E2F1", "CDKN1A", "CIDEC", "ACSL1", "ANGPTL4", "IGFBP3", "NR1D2", "C3", "MT2A")
FILE_NAMES = {
    'frequencies': 'stage12_candidate_frequencies.tsv',
    'background': 'stage12_matched_background.tsv',
    'literature': 'stage12_literature_source_index.tsv',
    'lrt': 'stage12_interaction_LRT.tsv',
    'time': 'stage12_DE_six_times.tsv',
    'clusters': 'stage12_temporal_clusters.tsv',
    'entrez_partial': 'stage12_existing_partial_entrez_mapping.tsv',
}


def rows(path):
    with path.open('r', encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def write_table(path, records, cols):
    with path.open('w', encoding='utf-8', newline='') as f:
        writer=csv.DictWriter(f, cols, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(records)


def sha256(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):
            h.update(block)
    return h.hexdigest()


def number(value):
    if value is None or str(value).strip() in ('', 'NA', 'NaN', 'nan', 'NULL'):
        return None
    x=float(value)
    return x if math.isfinite(x) else None


def bool_fdr(value):
    a=number(value)
    return a is not None and a < .05


def priority(row):
    fc=number(row.get('log2FoldChange'))
    return bool_fdr(row.get('padj_BH_within_time')) and fc is not None and abs(fc)>=1


def safe_join(items):
    return ';'.join(sorted(set(str(x) for x in items if x not in ('',None))))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    here=Path(__file__).resolve().parent.parent
    ap.add_argument('--input-dir',type=Path,default=here/'inputs')
    ap.add_argument('--out-dir',type=Path,default=here/'results')
    ap.add_argument('--full-entrez-map',type=Path,help='Optional stage12_full_entrez_map.tsv exported by R helper')
    args=ap.parse_args()
    out=args.out_dir.resolve();out.mkdir(parents=True,exist_ok=True)
    inp=args.input_dir.resolve()
    paths={name:inp/filename for name,filename in FILE_NAMES.items()}
    for kind,p in paths.items():
        if kind!='entrez_partial' and not p.is_file(): raise FileNotFoundError(f'Missing {kind}: {p}')
    if args.full_entrez_map:
        if not args.full_entrez_map.is_file(): raise FileNotFoundError(args.full_entrez_map)
        paths['entrez_full']=args.full_entrez_map.resolve()

    # Population table: no population statistic is imputed from another SNP.
    freq={}
    for row in rows(paths['frequencies']):
        rs=row['rsID'].strip()
        if rs in freq: raise ValueError('Duplicate candidate rsID in frequency table: '+rs)
        freq[rs]=row
    assert len(freq)==987, f'Expected frozen 987 candidate panel, found {len(freq)}'

    # Eight controls per SNP, with per-row GDU and EUR allele frequencies.
    controls=defaultdict(list)
    seen_control=set()
    for row in rows(paths['background']):
        rs=row['candidate_rsID']
        if rs not in freq: raise ValueError('Background for unknown candidate '+rs)
        key=row['control_SITE_KEY']
        if key in seen_control:raise ValueError('Control site repeated: '+key)
        seen_control.add(key)
        ga=number(row['control_GDU_ALT_AF_after_DP_GQ'])
        ea=number(row['control_EUR_ALT_AF'])
        if ga is None or ea is None:raise ValueError(f'Missing control AF: {rs}:{key}')
        controls[rs].append(abs(ga-ea))
    if len(seen_control)!=7896 or len(controls)!=987 or any(len(v)!=8 for v in controls.values()):
        raise ValueError('Final matched panel not 987 x 8 with unique controls')

    # RNA-seq models: link by tested Ensembl gene ID; gene symbols are not always unique.
    lrt={};by_symbol=defaultdict(list)
    for row in rows(paths['lrt']):
        gid=row['gene_id'].strip()
        if gid in lrt:raise ValueError('Duplicate gene id: '+gid)
        lrt[gid]=row
        name=row['gene_name'].strip()
        if name:by_symbol[name].append(gid)
    if len(lrt)!=16150:raise ValueError(f'Expected 16150 LRT genes, got {len(lrt)}')
    temporal=defaultdict(dict)
    for row in rows(paths['time']):
        gid=row['gene_id']
        hour=int(row['time_hours'])
        if gid not in lrt:raise ValueError('Time contrast for untested gene '+gid)
        if hour not in HOURS or hour in temporal[gid]:raise ValueError('Bad/duplicate hour '+gid)
        temporal[gid][hour]=row
    if len(temporal)!=len(lrt) or any(set(t)!=set(HOURS) for t in temporal.values()):
        raise ValueError('Six comparisons missing for one or more tested genes')

    clusters={}
    for row in rows(paths['clusters']):
        gid=row['gene_id']
        if gid in clusters or gid not in lrt:raise ValueError('Bad/duplicate cluster gene '+gid)
        clusters[gid]=row
    if len(clusters)!=2523:raise ValueError(f'Expected 2523 cluster genes, got {len(clusters)}')

    # Supplementary mapping for literature entries using literal 'Entrez Gene ID NNN'.
    # Conservative: a missing/one-to-many mapping is NOT substituted by a gene-name guess.
    entrez=defaultdict(set)
    for label in ('entrez_full','entrez_partial'):
        if label not in paths or not paths[label].is_file():continue
        for row in rows(paths[label]):
            if row.get('mapping_status') not in ('ONE_TO_ONE','UNIQUE','ONE_TO_ONE_CONFIRMED'):
                continue
            et=row.get('ENTREZID','').strip(); gid=row.get('gene_id','').strip()
            if et and gid in lrt:entrez[et].add(gid)

    def link_gene(name):
        name=name.strip()
        if not name:return None,'NO_PUBLISHED_TARGET_GENE'
        em=re.fullmatch(r'Entrez Gene ID\s+(\d+)',name)
        if em:
            hits=entrez.get(em.group(1),set())
            if len(hits)==1:return next(iter(hits)),'ENTREZ_ID_UNIQUE_MAPPED'
            if len(hits)>1:return None,'AMBIGUOUS_ENTREZ_TO_RNA'
            return None,'ENTREZ_ID_NOT_MAPPED_TO_TESTED_GENE'
        hits=by_symbol.get(name,[])
        if len(hits)==1:return hits[0],'EXACT_GENE_SYMBOL_UNIQUE'
        if len(hits)>1:return None,'AMBIGUOUS_SYMBOL_MULTIPLE_GENE_IDS'
        return None,'GENE_SYMBOL_NOT_TESTED_OR_SYMBOL_CHANGED'

    literature=[]; seen=set(); exact_dups=0
    for record in rows(paths['literature']):
        if record['rsID'] not in freq:continue
        signature=tuple((k,record[k]) for k in record.keys())
        if signature in seen:
            exact_dups+=1
            continue
        seen.add(signature);literature.append(record)
    if set(r['rsID'] for r in literature)!=set(freq):
        raise ValueError('Some frozen candidates have no literature provenance')

    base_cols=[
        'rsID','CHROM','POS_GRCh38','REF','ALT','candidate_SITE_KEY',
        'GDU_ALT_AF','EUR_ALT_AF','delta_AF_GDU_minus_EUR','abs_delta_AF_GDU_EUR',
        'mean_8_matched_controls_abs_AF_delta','candidate_minus_8control_mean_abs_AF_delta',
        'source_study','source_stratum','source_evidence_class','source_evidence_tier',
        'published_target_gene_raw','source_statistical_note','source_interpretation_note',
        'rna_gene_id','rna_gene_symbol','rna_gene_link_status',
        'rna_gene_tested','rna_gene_baseMean','rna_LRT_pvalue','rna_LRT_FDR',
        'rna_LRT_FDR_lt_0_05','rna_any_time_priority','rna_n_priority_times',
        'rna_temporal_cluster','rna_temporal_direction_heuristic','rna_peak_timing_heuristic',
        'rna_persistence_heuristic',
    ]
    for h in HOURS:
        base_cols.extend((f'rna_log2FC_{h}h',f'rna_pvalue_{h}h',f'rna_FDR_within_{h}h',f'rna_priority_{h}h'))
    outrows=[]
    for src in sorted(literature,key=lambda r:(r['rsID'],r['study'],r['target_gene'],r['source_stratum'])):
        rs=src['rsID']; a=freq[rs]
        gdu=number(a['GDU_ALT_AF']);eur=number(a['EUR_ALT_AF'])
        if gdu is None or eur is None:raise ValueError('Candidate AF missing for '+rs)
        cmean=sum(controls[rs])/8
        gene_id,status=link_gene(src['target_gene'])
        x={
            'rsID':rs, 'CHROM':a['CHROM'],'POS_GRCh38':a['POS_GRCh38'],
            'REF':a['REF'],'ALT':a['ALT'],
            'candidate_SITE_KEY':f"{a['CHROM']}:{a['POS_GRCh38']}:{a['REF']}:{a['ALT']}",
            'GDU_ALT_AF':a['GDU_ALT_AF'],'EUR_ALT_AF':a['EUR_ALT_AF'],
            'delta_AF_GDU_minus_EUR':f'{gdu-eur:.9f}',
            'abs_delta_AF_GDU_EUR':f'{abs(gdu-eur):.9f}',
            'mean_8_matched_controls_abs_AF_delta':f'{cmean:.9f}',
            'candidate_minus_8control_mean_abs_AF_delta':f'{abs(gdu-eur)-cmean:.9f}',
            'source_study':src['study'],'source_stratum':src['source_stratum'],
            'source_evidence_class':src['source_evidence_class'],
            'source_evidence_tier':src['evidence_tier'],
            'published_target_gene_raw':src['target_gene'],
            'source_statistical_note':src['statistical_note'],
            'source_interpretation_note':src['interpretation_note'],
            'rna_gene_id':gene_id or '', 'rna_gene_link_status':status,
            'rna_gene_tested':int(gene_id is not None),
        }
        if gene_id:
            b=lrt[gene_id]; tr=temporal[gene_id];cl=clusters.get(gene_id)
            pri=sum(priority(tr[h]) for h in HOURS)
            x.update({
                'rna_gene_symbol':b['gene_name'],'rna_gene_baseMean':b['baseMean'],
                'rna_LRT_pvalue':b['pvalue'],'rna_LRT_FDR':b['padj_BH'],
                'rna_LRT_FDR_lt_0_05':int(bool_fdr(b['padj_BH'])),
                'rna_any_time_priority':int(pri>0),'rna_n_priority_times':pri,
                'rna_temporal_cluster':cl['cluster'] if cl else '',
                'rna_temporal_direction_heuristic':cl['direction_heuristic'] if cl else '',
                'rna_peak_timing_heuristic':cl['peak_timing_heuristic'] if cl else '',
                'rna_persistence_heuristic':cl['persistence_heuristic'] if cl else '',
            })
            for h in HOURS:
                x[f'rna_log2FC_{h}h']=tr[h]['log2FoldChange']
                x[f'rna_pvalue_{h}h']=tr[h]['pvalue']
                x[f'rna_FDR_within_{h}h']=tr[h]['padj_BH_within_time']
                x[f'rna_priority_{h}h']=int(priority(tr[h]))
        outrows.append(x)
    write_table(out/'stage12_SNP_QTL_gene_RNAseq_integrated.tsv',outrows,base_cols)

    # Single SNP rows for a concise integrated browser. Data are not aggregated across study strata.
    by_rs=defaultdict(list)
    for r in outrows:by_rs[r['rsID']].append(r)
    snp_rows=[]
    for rs in sorted(freq):
        rr=by_rs[rs];matched=[x for x in rr if x.get('rna_gene_id')]
        snp_rows.append({
            'rsID':rs,'candidate_SITE_KEY':rr[0]['candidate_SITE_KEY'],
            'GDU_ALT_AF':rr[0]['GDU_ALT_AF'],'EUR_ALT_AF':rr[0]['EUR_ALT_AF'],
            'abs_delta_AF_GDU_EUR':rr[0]['abs_delta_AF_GDU_EUR'],
            'candidate_minus_matched_controls':rr[0]['candidate_minus_8control_mean_abs_AF_delta'],
            'number_of_publication_rows':len(rr),
            'source_studies':safe_join(r['source_study'] for r in rr),
            'associated_genes_published':safe_join(r['published_target_gene_raw'] for r in rr),
            'matched_RNAseq_genes':safe_join(r['rna_gene_symbol'] for r in matched),
            'n_unique_RNAseq_genes':len(set(r['rna_gene_id'] for r in matched)),
            'n_RNAseq_priority_genes':len(set(r['rna_gene_id'] for r in matched if r['rna_any_time_priority']==1)),
            'n_RNAseq_LRT_FDR_genes':len(set(r['rna_gene_id'] for r in matched if r['rna_LRT_FDR_lt_0_05']==1)),
            'source_to_RNA_match_statuses':safe_join(r['rna_gene_link_status'] for r in rr),
        })
    write_table(out/'stage12_987_SNP_summary.tsv',snp_rows,list(snp_rows[0]))

    # Gene-centric summary: only linked, uniquely resolved RNA genes. A per-gene
    # SNP count does not imply causal independent loci.
    by_gene=defaultdict(list)
    for r in outrows:
        if r.get('rna_gene_id'):by_gene[r['rna_gene_id']].append(r)
    gene_rows=[]
    for gid,rr in sorted(by_gene.items(),key=lambda z:z[1][0]['rna_gene_symbol']):
        base=rr[0];unique_snps={r['rsID'] for r in rr}
        row={'gene_id':gid,'gene_name':base['rna_gene_symbol'],
             'n_unique_literature_SNP':len(unique_snps),'source_rsIDs':safe_join(unique_snps),
             'studies':safe_join(r['source_study'] for r in rr),
             'evidence_classes':safe_join(r['source_evidence_class'] for r in rr),
             'rna_LRT_FDR':base['rna_LRT_FDR'],
             'rna_any_time_priority':base['rna_any_time_priority'],
             'rna_n_priority_times':base['rna_n_priority_times'],
             'rna_cluster':base['rna_temporal_cluster'],
             'rna_direction':base['rna_temporal_direction_heuristic']}
        for h in HOURS:
            row[f'log2FC_{h}h']=base.get(f'rna_log2FC_{h}h','')
            row[f'FDR_{h}h']=base.get(f'rna_FDR_within_{h}h','')
        gene_rows.append(row)
    write_table(out/'stage12_gene_centric_join.tsv',gene_rows,list(gene_rows[0]))

    shortlist=[]
    for gene in SHORTLIST:
        hits=by_symbol.get(gene,[])
        links=[r for r in outrows if r.get('rna_gene_symbol')==gene]
        shortlist.append({
            'gene':gene,'tested_in_A549':int(len(hits)>0),
            'RNA_gene_ids':safe_join(hits),
            'n_literature_SNP_linked_in_987_panel':len(set(r['rsID'] for r in links)),
            'published_SNP_ids':safe_join(r['rsID'] for r in links),
            'has_direct_literature_link_in_this_panel':int(len(links)>0),
            'interpretation':'NO_DIRECT_PUBLISHED_LINK_IN_THIS_987_SNP_PANEL' if not links else 'LITERATURE_ASSOCIATION_NEEDS_CONTEXT_VALIDATION',
        })
    write_table(out/'stage12_eleven_biomedical_genes_link_audit.tsv',shortlist,list(shortlist[0]))

    n_priority_snp=sum(x['n_RNAseq_priority_genes']>0 for x in snp_rows)
    n_lrt_snp=sum(x['n_RNAseq_LRT_FDR_genes']>0 for x in snp_rows)
    priority_genes=[r for r in gene_rows if r['rna_any_time_priority']==1]
    lrt_genes=[r for r in gene_rows if bool_fdr(r['rna_LRT_FDR'])]
    check={
        'stage':'12.1_SNP_source_target_gene_to_A549_exploratory_join',
        'status':'PASS_INTERNAL_INTEGRATION_NOT_CAUSAL_QTL_VALIDATION',
        'n_frozen_candidate_SNP':len(freq),
        'n_final_matched_control_sites':len(seen_control),
        'n_published_source_records_for_987_SNP_before_dedup':len(literature)+exact_dups,
        'n_exact_duplicate_source_records_collapsed':exact_dups,
        'n_unique_source_evidence_rows':len(literature),
        'n_source_SNPs':len(by_rs),
        'n_tested_A549_genes':len(lrt),
        'n_A549_gene_time_contrasts':sum(len(t) for t in temporal.values()),
        'n_A549_temporal_cluster_genes':len(clusters),
        'n_source_evidence_rows_by_link_status':dict(sorted(Counter(r['rna_gene_link_status'] for r in outrows).items())),
        'n_SNPs_with_at_least_one_unique_A549_gene_link':sum(x['n_unique_RNAseq_genes']>0 for x in snp_rows),
        'n_unique_matched_A549_genes':len(gene_rows),
        'n_SNPs_with_priority_A549_gene':n_priority_snp,
        'n_unique_priority_A549_genes_with_published_SNP_link':len(priority_genes),
        'n_SNPs_with_LRT_FDR_gene':n_lrt_snp,
        'n_unique_LRT_FDR_genes_with_published_SNP_link':len(lrt_genes),
        'n_of_11_shortlist_with_published_gene_link':sum(x['has_direct_literature_link_in_this_panel'] for x in shortlist),
        'reference_assemblies':'SNP positions are GRCh38; RNA gene IDs are GENCODE v19/GRCh37; joined by curated source gene symbol / selected Entrez mapping, never position liftover',
        'inference_limitations':[
            'Published SNP-to-target association is not proof of causal effect.',
            'Source QTL cell type/stimulus differs from A549 bulk time-series context; transfer is not demonstrated.',
            'Expression change without within-dataset genotypes cannot establish a response-eQTL.',
            'Source gene symbols may change across annotation versions; non-unique or absent names remain unmatched.',
            'Two replicates per group and transcript idxstats-derived gene alignment counts make DESeq2 p-values exploratory.',
            'Source variant-gene link and RNA response are not independent validation of drug-response causality.',
            'Matched-control population probability is not a calibrated p-value.',
        ],
        'input_sha256':{name:sha256(p) for name,p in paths.items() if p.is_file()}
    }
    (out/'stage12_join_audit.json').write_text(json.dumps(check,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    summary=[
        {'metric':'frozen_SNP_candidates','value':len(freq)},
        {'metric':'published_SNP_gene_evidence_rows','value':len(literature)},
        {'metric':'unique_SNP_with_RNAseq_gene','value':check['n_SNPs_with_at_least_one_unique_A549_gene_link']},
        {'metric':'unique_linked_RNAseq_genes','value':len(gene_rows)},
        {'metric':'SNP_with_priority_DE_gene','value':n_priority_snp},
        {'metric':'unique_linked_priority_DE_gene','value':len(priority_genes)},
        {'metric':'SNP_with_LRT_FDR_gene','value':n_lrt_snp},
        {'metric':'unique_linked_LRT_FDR_gene','value':len(lrt_genes)},
        {'metric':'shortlist_11_direct_literature_links','value':check['n_of_11_shortlist_with_published_gene_link']},
    ]
    write_table(out/'STAGE12_SUMMARY.tsv',summary,['metric','value'])
    print('STAGE12 INTERNAL JOIN PASS')
    print('Candidate SNPs:',len(freq),'| Source evidence rows:',len(literature))
    print('SNPs mapped to at least one RNA-seq gene:',check['n_SNPs_with_at_least_one_unique_A549_gene_link'])
    print('Distinct matched RNA-seq genes:',len(gene_rows))
    print('SNPs linked to an exploratory priority-expression gene:',n_priority_snp)
    print('SNPs linked to an exploratory interaction-LRT gene:',n_lrt_snp)
    print('11-gene biomedical shortlist with direct source links:',check['n_of_11_shortlist_with_published_gene_link'])
    print('Output:',out)


if __name__=='__main__':main()
