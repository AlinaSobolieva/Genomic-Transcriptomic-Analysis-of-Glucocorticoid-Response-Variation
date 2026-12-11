# Part C: Multi-Omics Genomic–Transcriptomic Integration (Chapter 4.4)

## 1. Scientific Overview & Integration Methodology
Part C evaluates concordance between population genetic regulatory markers (Part A) and time-resolved transcriptomic responses (Part B):
- **Candidate Index:** 987 candidate SNPs $	o$ 1,277 literature evidence records $	o$ **787 unique genes** evaluated in the RNA-seq background ( = 25,074$).
- **Overlap Significance:**
  - Unadjusted comparison: 138/787 literature genes in LRT set (.5\%$ vs .4\%$ background;  = 1.50, p = 5.04 \times 10^{-5}$).
  - **Baseline-Expression Adjusted Monte Carlo (20,000 Draws):** Genes stratified into 10 aseMean deciles. Observed: 138 vs Expected: 151.3 (95% CI: [131, 172], upper-tail  = 0.905$). Apparent enrichment is accounted for by baseline transcript abundance.
- **Source Verification:** Focused biological validation of **9 SNP–gene pairs** across 5 genes: *SGK1*, *ZNF367*, *SLC7A7*, *ENC1*, *PDK4*.

---

## 2. Complete Executable Code

### 2.1 Multi-Omics Data Join (SNPs + QTLs + RNA-seq)
**Script:** scripts/part_c_integration/01_stage12_integrate_partA_partB.py

`python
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

`

---

### 2.2 Baseline-Expression Adjusted Monte Carlo Permutation Test (20,000 Draws)
**Script:** scripts/part_c_integration/02_stage12_3_test_overlap.py

`python
#!/usr/bin/env python3
"""Stage 12.3: conditional gene-set overlap audit of GDU/EUR-linked QTL targets and A549 response.

No third-party Python dependencies. Input tables are aggregated, not individual genotypes.
Tests are exploratory: RNA-seq counts originate from transcript-alignment idxstats.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import statistics
from collections import Counter
from pathlib import Path

TIMES = ("1", "3", "5", "7", "9", "11")
FDR = 0.05
LFC = 1.0

def read_tsv(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def write_tsv(path: Path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

def sha256(path: Path):
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()

def optional_number(value):
    if value is None or str(value).strip() in ("", "NA", "NaN", "None"):
        return None
    n = float(value)
    return n if math.isfinite(n) else None

def lchoose(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n+1) - math.lgamma(k+1) - math.lgamma(n-k+1)

def fisher_exact(a, b, c, d):
    """Conditional hypergeometric, two-sided probability convention of scipy fisher_exact."""
    N = a+b+c+d
    n = a+b
    K = a+c
    lo = max(0, n-(N-K))
    hi = min(n, K)
    log_den = lchoose(N, n)
    probs = [math.exp(lchoose(K,z)+lchoose(N-K,n-z)-log_den) for z in range(lo,hi+1)]
    observed = probs[a-lo]
    p_less = math.fsum(probs[:a-lo+1])
    p_greater = math.fsum(probs[a-lo:])
    p_two = math.fsum(p for p in probs if p <= observed*(1+1e-8))
    return min(1,p_two), min(1,p_greater), min(1,p_less)

def bh_adjust(pvalues):
    n=len(pvalues)
    order=sorted(range(n), key=lambda i:pvalues[i])
    out=[None]*n
    running=1.0
    for j in range(n-1,-1,-1):
        i=order[j]
        running=min(running,pvalues[i]*n/(j+1))
        out[i]=running
    return out

def table_and_stats(universe, linked, hits):
    n = len(universe)
    q = len(linked)
    a=len(linked & hits); b=q-a; c=len(hits-linked);d=n-q-c
    assert a+b+c+d==n
    p_two,p_upper,p_lower = fisher_exact(a,b,c,d)
    odds_ratio = (a*d)/(b*c) if b*c else None
    ci_low=ci_high=None
    if min(a,b,c,d)>0:
        se=math.sqrt(1/a+1/b+1/c+1/d)
        ci_low=math.exp(math.log(odds_ratio)-1.96*se)
        ci_high=math.exp(math.log(odds_ratio)+1.96*se)
    return dict(linked_hit=a, linked_nonhit=b, other_hit=c, other_nonhit=d,
                n_linked=q, n_other=n-q, n_hits=len(hits),
                linked_rate=a/q, other_rate=c/(n-q),
                rate_difference_percentage_points=100*(a/q-c/(n-q)),
                odds_ratio=odds_ratio, odds_ratio_CI95_Wald_low=ci_low,
                odds_ratio_CI95_Wald_high=ci_high,
                fisher_two_sided_p=p_two, fisher_upper_enrichment_p=p_upper,
                fisher_lower_depletion_p=p_lower)

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[1],help="Stage 12.3 package root")
    cli.add_argument("--draws",type=int,default=20000,help="Expression-stratified permutations")
    cli.add_argument("--seed",type=int,default=20261106)
    args=cli.parse_args()
    if args.draws < 1000: cli.error("--draws must be at least 1000")
    root=args.root.resolve()
    inp=root/"inputs"
    out=root/"results"
    out.mkdir(parents=True,exist_ok=True)
    paths={
        "lrt":inp/"stage12_interaction_LRT.tsv",
        "time":inp/"stage12_DE_six_times.tsv",
        "linked":inp/"stage12_gene_centric_join.tsv",
    }
    for name,path in paths.items():
        if not path.is_file():
            raise SystemExit(f"Missing input {name}: {path}")

    lrt=read_tsv(paths["lrt"])
    de=read_tsv(paths["time"])
    assoc=read_tsv(paths["linked"])
    by_id={r["gene_id"]:r for r in lrt}
    assert len(by_id)==len(lrt)==16150, "LRT gene universe not 16,150 unique genes"
    universe=set(by_id)
    assoc_map={r["gene_id"]:r for r in assoc}
    assert len(assoc_map)==len(assoc), "Duplicate linked gene rows"
    linked=set(assoc_map)
    assert len(linked)==742 and linked<=universe, "Literature linked gene set incomplete"
    assert len(de)==len(universe)*len(TIMES), "Six contrasts do not cover gene universe"
    by_gene_times={gid:{} for gid in universe}
    hits_by_time={t:set() for t in TIMES}
    for r in de:
        gid=r["gene_id"]
        t=r["time_hours"]
        assert gid in universe and t in TIMES, (gid,t)
        assert t not in by_gene_times[gid],f"Duplicate gene-time: {gid} {t}"
        q=optional_number(r["padj_BH_within_time"])
        fc=optional_number(r["log2FoldChange"])
        flag=q is not None and q<FDR and fc is not None and abs(fc)>=LFC
        by_gene_times[gid][t]=flag
        if flag: hits_by_time[t].add(gid)
    assert all(len(t)==6 for t in by_gene_times.values()), "Missing some gene timepoints"
    any_priority=set().union(*hits_by_time.values())
    interaction={r["gene_id"] for r in lrt if (lambda q: q is not None and q<FDR)(optional_number(r["padj_BH"]))}
    assert len(any_priority)==1358 and len(interaction)==1943, "Unexpected Stage 10 indicators"
    assert len(linked & any_priority)==48 and len(linked & interaction)==103, "Stage 12 mapping mismatch"

    modes=[("Priority at >=1 timepoint",any_priority),("Treatment-by-time LRT",interaction)]
    primary=[]
    for label,hitset in modes:
        primary.append({"outcome":label,**table_and_stats(universe,linked,hitset)})
    adjusted=bh_adjust([r["fisher_two_sided_p"] for r in primary])
    for r,padj in zip(primary,adjusted):r["fisher_two_sided_BH_two_outcomes"]=padj

    per_time=[]
    for t in TIMES:
        per_time.append({"hour":t,**table_and_stats(universe,linked,hits_by_time[t])})
    time_bh=bh_adjust([r["fisher_two_sided_p"] for r in per_time])
    for r,q in zip(per_time,time_bh):r["fisher_two_sided_BH_six_times"]=q

    # Pre-specified expression-only covariate; equal-size bins over log(1+baseMean).
    ranked=sorted(lrt,key=lambda r:(math.log1p(float(r["baseMean"])),r["gene_id"]))
    bins=[ranked[b*len(ranked)//10:(b+1)*len(ranked)//10] for b in range(10)]
    assert sum(len(x) for x in bins)==len(universe)
    bin_rows=[]
    flags=[]
    expected=[0.0,0.0]
    observed=[len(linked & any_priority),len(linked & interaction)]
    for b,records in enumerate(bins,1):
        k=sum(r["gene_id"] in linked for r in records)
        values=[(int(r["gene_id"] in any_priority),int(r["gene_id"] in interaction)) for r in records]
        flags.append((values,k))
        succ=[sum(v[i] for v in values) for i in (0,1)]
        exp=[k*succ[i]/len(records) for i in (0,1)]
        expected[0]+=exp[0];expected[1]+=exp[1]
        observed_bin=[sum(v[i] for v,r in zip(values,records) if r["gene_id"] in linked) for i in (0,1)]
        bin_rows.append(dict(bin=b,n_genes=len(records),min_baseMean=min(float(r["baseMean"]) for r in records),
                             max_baseMean=max(float(r["baseMean"]) for r in records),n_linked=k,
                             linked_priority=observed_bin[0],linked_interaction=observed_bin[1],
                             total_priority=succ[0],total_interaction=succ[1],
                             expected_linked_priority_under_bin_null=exp[0],
                             expected_linked_interaction_under_bin_null=exp[1]))
    rng=random.Random(args.seed)
    simulations=[[],[]]
    for _ in range(args.draws):
        sums=[0,0]
        for values,k in flags:
            for i in rng.sample(range(len(values)),k):
                pair=values[i]
                sums[0]+=pair[0];sums[1]+=pair[1]
        for i in range(2):simulations[i].append(sums[i])
    permutation=[]
    for idx,(label,_) in enumerate(modes):
        samples=sorted(simulations[idx])
        hi=sum(v>=observed[idx] for v in samples)
        lo=sum(v<=observed[idx] for v in samples)
        p_hi=(hi+1)/(len(samples)+1)
        p_lo=(lo+1)/(len(samples)+1)
        permutation.append(dict(outcome=label,n_linked=len(linked),observed_linked_hits=observed[idx],
                                expected_linked_hits_conditional_on_baseMean_decile=expected[idx],
                                observed_minus_expected=observed[idx]-expected[idx],
                                permutation_median=samples[len(samples)//2],
                                permutation_percentile_2_5=samples[int(.025*(len(samples)-1))],
                                permutation_percentile_97_5=samples[int(.975*(len(samples)-1))],
                                permutation_upper_p=(hi+1)/(len(samples)+1),
                                permutation_lower_p=(lo+1)/(len(samples)+1),
                                permutation_two_sided_2x_min_tail=min(1,2*min(p_hi,p_lo)),
                                n_permutations=args.draws,seed=args.seed,
                                limitation="Exchangeability assumed within baseMean deciles; not adjusted for gene length, source ascertainment, and unvalidated idxstats counts"))

    gene_records=[]
    for row in sorted(lrt,key=lambda x:x["gene_id"]):
        gid=row["gene_id"]
        assocrow=assoc_map.get(gid,{})
        gene_records.append(dict(gene_id=gid,gene_symbol=row["gene_name"],baseMean=row["baseMean"],
                                 linked_literature_QTL=int(gid in linked),
                                 n_unique_source_SNP=assocrow.get("n_unique_literature_SNP","0"),
                                 source_rsIDs=assocrow.get("source_rsIDs",""),
                                 source_studies=assocrow.get("studies",""),
                                 priority_at_any_time=int(gid in any_priority),
                                 interaction_LRT_FDR_lt_0_05=int(gid in interaction),
                                 LRT_FDR=row["padj_BH"],
                                 **{f"priority_{t}h":int(by_gene_times[gid][t]) for t in TIMES}))

    write_tsv(out/"stage12_3_overall_overlap.tsv",primary,list(primary[0]))
    write_tsv(out/"stage12_3_six_time_overlap.tsv",per_time,list(per_time[0]))
    write_tsv(out/"stage12_3_expression_deciles.tsv",bin_rows,list(bin_rows[0]))
    write_tsv(out/"stage12_3_expression_matched_permutation.tsv",permutation,list(permutation[0]))
    write_tsv(out/"stage12_3_gene_universe.tsv",gene_records,list(gene_records[0]))
    candidate_rows=[r for r in gene_records if r["linked_literature_QTL"] and (r["priority_at_any_time"] or r["interaction_LRT_FDR_lt_0_05"])]
    candidate_rows.sort(key=lambda r:(-r["priority_at_any_time"],-r["interaction_LRT_FDR_lt_0_05"], r["gene_symbol"]))
    write_tsv(out/"stage12_3_overlapping_gene_candidates.tsv",candidate_rows,list(gene_records[0]))

    audit={"stage":"12.3","status":"EXPLORATORY_ASSOCIATION_BENCHMARK_ONLY",
           "n_gene_universe":len(universe),"n_literature_linked_genes":len(linked),
           "n_priority_genes":len(any_priority),"n_interaction_genes":len(interaction),
           "n_expression_deciles":10,"expression_proxy":"DESeq2 baseMean (from Stage 10 LRT)",
           "predefined_primary_outcomes":[r["outcome"] for r in primary],
           "permutation_draws":args.draws,"seed":args.seed,
           "input_sha256":{name:sha256(path) for name,path in paths.items()},
           "limits":["Published QTL target genes were not selected at random from tested genes.",
                     "Expression strata do not adjust for gene length, exon architecture, annotation or cell-type context.",
                     "The pooled literature target set is not a direct A549 genotype-by-treatment test.",
                     "Original transcript-alignment idxstats are not validated fragment-level gene counts.",
                     "Gene-set counts are the unit of analysis, not publication/SNP row counts."]}
    (out/"stage12_3_audit.json").write_text(json.dumps(audit,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print("STAGE12.3 EXPLORATORY OVERLAP AUDIT PASS")
    for r,p in zip(primary,permutation):
        print(f"{r['outcome']}: {r['linked_hit']}/{r['n_linked']} vs {r['other_hit']}/{r['n_other']}; "+
              f"OR={r['odds_ratio']:.3f}; Fisher p={r['fisher_two_sided_p']:.5g}, "+
              f"BH(2)={r['fisher_two_sided_BH_two_outcomes']:.5g}; "+
              f"expression-conditioned expected={p['expected_linked_hits_conditional_on_baseMean_decile']:.1f}, "+
              f"observed={p['observed_linked_hits']}; perm upper/lower={p['permutation_upper_p']:.4g}/{p['permutation_lower_p']:.4g}")
    print("Outputs:",out)

if __name__=="__main__":main()

`

---

### 2.3 Synthesis, Figure & Table Regeneration
**Script:** scripts/part_c_integration/04_recalculate_practical_synthesis.py

`python
#!/usr/bin/env python3
# Reproducible postprocessing of exported DESeq2 results from recount3.
# Does not recompute DESeq2, pretend to derive Salmon counts, or infer response eQTL.
from pathlib import Path
import os, hashlib, json, shutil, warnings
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, spearmanr
from sklearn.cluster import KMeans
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = Path(os.environ.get('DIPLOMA_ROOT', str(Path(__file__).resolve().parents[1])))
R3 = BASE/'RECOUNT3_FINAL_RESULTS'
OLD = BASE/'_work_stage12'/'DIPLOMA_STAGE12_INTEGRATION'
VER = BASE/'_work_verified'
OUT = BASE
T = OUT/'tables'; F=OUT/'figures'; DOCS=OUT/'docs'
for p in (T,F,DOCS):p.mkdir(parents=True,exist_ok=True)
TIMES=(1,3,5,7,9,11)
SEED=20261106
C = {'ink':'#332C28','terracotta':'#A45C49','sand':'#D5B7A3','muted':'#988B81','slate':'#5E6A75','paper':'#FCFAF8','light':'#EAE3DE','green':'#537669'}
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':C['ink'],'text.color':C['ink'],'savefig.dpi':180, 'font.family':'DejaVu Sans'})

def sha(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()

def put(df,name):
 df.to_csv(T/name,sep='\t',index=False,na_rep='NA',float_format='%.10g')

def savefig(name):
 plt.savefig(F/(name+'.png'),dpi=200,bbox_inches='tight')
 plt.savefig(F/(name+'.svg'),bbox_inches='tight')
 plt.close()

# (1) Existing DESeq2 export, not a new DESeq2 fit.
lrt=pd.read_csv(R3/'RECOUNT3_treatment_time_interaction_LRT.tsv.gz',sep='\t')
assert len(lrt)==25074 and lrt.gene_id.is_unique
id_universe=set(lrt.gene_id)
lrt['gene_base']=lrt.gene_id.str.split('.').str[0]
assert lrt.gene_base.is_unique
lrtsig=set(lrt.loc[lrt.padj<.05,'gene_id'])
assert len(lrtsig)==3157
joined=lrt[['gene_id','gene_base','gene_symbol','baseMean','padj']].rename(columns={'padj':'LRT_FDR'}).copy()
all_priority=set(); per_time=[]; wide=joined.copy(); all_time=[]
for h in TIMES:
 de=pd.read_csv(R3/f'DEX_vs_EtOH_{h:02d}h_gene_DESeq2.tsv.gz',sep='\t')
 assert de.gene_id.is_unique and set(de.gene_id)==id_universe, f'Unmatched genes at {h}'
 de['hour']=h
 de['priority']=(de.padj<.05)&(de.log2FoldChange.abs()>=1)
 de['fdr05']=de.padj<.05
 all_priority.update(de.loc[de.priority,'gene_id'])
 per_time.append({'hour':h,'tested':len(de),'FDR05':int(de.fdr05.sum()),'priority_total':int(de.priority.sum()),'priority_higher':int((de.priority&(de.log2FoldChange>0)).sum()),'priority_lower':int((de.priority&(de.log2FoldChange<0)).sum()),'FDR_missing':int(de.padj.isna().sum())})
 tab=de[['gene_id','log2FoldChange','padj','priority']].rename(columns={'log2FoldChange':f'log2FC_{h}h','padj':f'FDR_{h}h','priority':f'priority_{h}h'})
 wide=wide.merge(tab,on='gene_id',how='left',validate='one_to_one')
 all_time.append(de)

pt=pd.DataFrame(per_time)
old_status = pd.read_csv(OLD/'inputs'/'stage12_DE_six_times.tsv',sep='\t',usecols=['gene_id','time_hours','log2FoldChange','padj_BH_within_time'])
old_status['gene_base']=old_status.gene_id.str.split('.').str[0]
comparisons=[]
for h in TIMES:
 a=old_status.loc[old_status.time_hours==h].copy()
 b=wide[['gene_base',f'log2FC_{h}h',f'FDR_{h}h']]
 both=a.merge(b,on='gene_base',how='inner',validate='one_to_one')
 good=both[['log2FoldChange',f'log2FC_{h}h']].dropna()
 r,p=(spearmanr(good.iloc[:,0],good.iloc[:,1]) if len(good)>2 else (np.nan,np.nan))
 sigold=(both.padj_BH_within_time<.05)&(both.log2FoldChange.abs()>=1)
 signew=(both[f'FDR_{h}h']<.05)&(both[f'log2FC_{h}h'].abs()>=1)
 comparisons.append({'hour':h,'old_new_stable_Ensembl_matched':len(both),'old_priority_on_common':int(sigold.sum()),'new_priority_on_common':int(signew.sum()),'both_priority':int((sigold&signew).sum()),'spearman_log2FC':r,'opposite_sign_when_both_FDR05':int(((np.sign(both.log2FoldChange)!=np.sign(both[f'log2FC_{h}h'])) &(both.padj_BH_within_time<.05)&(both[f'FDR_{h}h']<.05)).sum())})
put(pd.DataFrame(comparisons),'B_old_idxstats_vs_recount3_comparison.tsv')
put(pt,'B_six_time_DE_summary_RECOUNT3.tsv')
wide['priority_any']=wide[[f'priority_{x}h' for x in TIMES]].any(axis=1)
wide['priority_n_times']=wide[[f'priority_{x}h' for x in TIMES]].sum(axis=1)
wide['LRT_sig']=wide.LRT_FDR<.05
assert int(wide.priority_any.sum())==len(all_priority)
put(wide,'B_gene_level_full_25074_times_LRT.tsv.gz')

# (2) Fully specified alternative clustering of DESeq2 log2FCs, not old VST pipeline.
selected=wide.loc[wide.priority_any|wide.LRT_sig].copy()
fc_cols=[f'log2FC_{h}h' for h in TIMES]
fc=selected[fc_cols].to_numpy(dtype=float)
assert np.isfinite(fc).all(),'Nonfinite effect matrix; clustering unsafe'
fc_clip=np.clip(fc,-6,6)
# k-means on signed, unscaled and winsorized fold-change vectors preserves up/down distinction.
km=KMeans(n_clusters=3,n_init=30,random_state=SEED,max_iter=500).fit(fc_clip)
centers=pd.DataFrame(km.cluster_centers_,columns=TIMES)
center_mean=centers.mean(axis=1)
cluster_ids={int(i):'Lower' if i==center_mean.idxmin() else 'StrongHigher' if i==center_mean.idxmax() else 'ModerateHigher' for i in range(3)}
selected['profile_cluster']=[cluster_ids[x] for x in km.labels_]
selected['peak_hour_absFC']=[TIMES[i] for i in np.argmax(np.abs(fc),axis=1)]
selected['FC_direction_at_peak']=[np.sign(v) for v in fc[np.arange(len(fc)),np.argmax(np.abs(fc),axis=1)]]
put(selected,'B_log2FC_temporal_clusters_RECOUNT3.tsv.gz')
clusterstats=[]
for name in ('Lower','ModerateHigher','StrongHigher'):
 w=selected[selected.profile_cluster==name]
 med=np.median(w[fc_cols].to_numpy(),axis=0)
 st={'cluster':name,'n_genes':len(w),'LRT_FDR05':int(w.LRT_sig.sum()),'priority_any':int(w.priority_any.sum())}
 st.update({f'median_log2FC_{h}h':float(v) for h,v in zip(TIMES,med)})
 clusterstats.append(st)
put(pd.DataFrame(clusterstats),'B_temporal_cluster_summary_RECOUNT3.tsv')

# (3) Reconstruct source 1277 rows and map exact symbols + archived stable IDs.
snp=pd.read_csv(OLD/'inputs'/'stage12_candidate_frequencies.tsv',sep='\t')
assert len(snp)==987 and snp.rsID.is_unique
src=pd.read_csv(OLD/'inputs'/'stage12_literature_source_index.tsv',sep='\t',dtype=str)
src=src[src.rsID.isin(snp.rsID)].drop_duplicates().copy()
assert len(src)==1277 and src.rsID.nunique()==987
oldgene=pd.read_csv(OLD/'results'/'stage12_gene_centric_join.tsv',sep='\t',dtype=str)
assert len(oldgene)==742
# Determine mapping for source names using exact, unique current gene symbols.
name_counts=wide.gene_symbol.value_counts(dropna=True)
uniquenames=set(name_counts[name_counts==1].index)
name_to_gid=dict(zip(wide.gene_symbol,wide.gene_id))
source_names=set(src.target_gene.dropna())
old_to_new={b:g for b,g in zip(wide.gene_base,wide.gene_id)}
archived_symbol_to_new={}
for _,r in oldgene.iterrows():
 b=str(r.gene_id).split('.')[0]
 if b in old_to_new:archived_symbol_to_new.setdefault(r.gene_name,old_to_new[b])
source_map={}
for s in source_names:
 if s in uniquenames: source_map[s]=name_to_gid[s]
 elif s in archived_symbol_to_new:source_map[s]=archived_symbol_to_new[s]
# No fuzzy symbol mapping. Record unresolved names independently.
src['new_gene_id']=src.target_gene.map(source_map)
src['mapping_status']=np.where(src.new_gene_id.notna(),'MATCHED_TO_TESTED_RECOUNT3_GENE','NO_UNAMBIGUOUS_MATCH')
newlink=src.loc[src.new_gene_id.notna()].copy()
linked=set(newlink.new_gene_id)
linked_ids={gid:group for gid,group in newlink.groupby('new_gene_id')}
assert linked<=id_universe
# New sample-specific annotations and DE behavior
src=src.merge(wide.drop(columns=['gene_base']),left_on='new_gene_id',right_on='gene_id',how='left',validate='many_to_one')
put(src,'C_1277_published_evidence_rows_with_RECOUNT3.tsv.gz')
linkedsummary=[]
for gid,group in newlink.groupby('new_gene_id'):
 rr=wide.set_index('gene_id').loc[gid]
 row={'gene_id':gid,'gene_symbol':rr.gene_symbol,'n_source_SNP':group.rsID.nunique(),'source_rsIDs':';'.join(sorted(group.rsID.unique())),'source_studies':';'.join(sorted(group.study.dropna().unique())),'LRT_FDR':rr.LRT_FDR,'LRT_FDR05':int(rr.LRT_sig),'priority_any_time':int(rr.priority_any),'priority_n_times':int(rr.priority_n_times)}
 for h in TIMES: row.update({f'log2FC_{h}h':rr[f'log2FC_{h}h'],f'FDR_{h}h':rr[f'FDR_{h}h']})
 linkedsummary.append(row)
linktab=pd.DataFrame(linkedsummary)
put(linktab,'C_literature_linked_genes_RECOUNT3.tsv.gz')
source_names_matched=src.loc[src.mapping_status=='MATCHED_TO_TESTED_RECOUNT3_GENE','target_gene'].nunique()
source_snps_matched=newlink.rsID.nunique()
# 987 SNP summary
cnt_per_snp=newlink.groupby('rsID').agg(n_tested_linked_genes=('new_gene_id','nunique'),n_any_time_priority_genes=('priority_any','sum'),n_LRT_FDR05_genes=('LRT_sig','sum')).reset_index() if 'priority_any' in newlink else None
# above join via wide manually (because newlink is only source data); no false multisource sum
nlinkedmap={rs:set(g.new_gene_id) for rs,g in newlink.groupby('rsID')}
flags=wide.set_index('gene_id')[['priority_any','LRT_sig']]
sp=[]
for row in snp.itertuples(index=False):
  g=nlinkedmap.get(row.rsID,set())
  sp.append({'rsID':row.rsID,'GDU_ALT_AF':row.GDU_ALT_AF,'EUR_ALT_AF':row.EUR_ALT_AF,'abs_delta_AF':row.abs_delta_AF_GDU_EUR,'n_literature_source_genes_tested_recount3':len(g),'any_linked_priority_gene':int(any(bool(flags.at[x,'priority_any']) for x in g)),'any_linked_LRT_gene':int(any(bool(flags.at[x,'LRT_sig']) for x in g)),'linked_genes':';'.join(sorted(wide.set_index('gene_id').loc[list(g),'gene_symbol'])) if g else ''})
put(pd.DataFrame(sp),'C_987_candidate_SNPs_updated_RECOUNT3.tsv')

# (4) Gene-level enrichment, Fisher and expression-decile-conditioned hypergeometric Monte Carlo.
N=len(wide); K=len(linked)
flags_by_time={h:set(wide.loc[wide[f'priority_{h}h'],'gene_id']) for h in TIMES}
outcomes={'Priority_any_time':all_priority,'Time_by_treatment_LRT':lrtsig}
outcomes.update({f'Priority_{h}h':v for h,v in flags_by_time.items()})
rows=[]; permutations=[]
for label,hits in outcomes.items():
 a=len(linked&hits); b=K-a; c=len(hits-linked); d=N-K-c
 assert min(a,b,c,d)>=0
 odds,p_two=fisher_exact([[a,b],[c,d]],alternative='two-sided')
 _,p_up=fisher_exact([[a,b],[c,d]],alternative='greater')
 rows.append({'outcome':label,'universe':N,'literature_linked_genes':K,'all_hit_genes':len(hits),'linked_hit':a,'linked_nonhit':b,'notlinked_hit':c,'notlinked_nonhit':d,'linked_hit_percent':100*a/K,'nonlinked_hit_percent':100*c/(N-K),'odds_ratio':odds,'fisher_two_sided_p':p_two,'fisher_enrichment_upper_p':p_up})
put(pd.DataFrame(rows),'C_gene_set_overlap_fisher_RECOUNT3.tsv')
# BH adjustment across two prespecified exploratory outcomes only.
from statsmodels.stats.multitest import multipletests
primary_p=[rows[i]['fisher_two_sided_p'] for i in (0,1)]
primary_q=multipletests(primary_p,method='fdr_bh')[1]
for i,q in zip((0,1),primary_q): rows[i]['fisher_BH_two_outcomes']=float(q)
put(pd.DataFrame(rows),'C_gene_set_overlap_fisher_RECOUNT3.tsv')
# Monte Carlo by decile, hypergeom gives exact marginal random-label distribution for each decile.
order=wide.sort_values(['baseMean','gene_id']).reset_index(drop=True)
order['bin']=np.repeat(np.arange(10),np.diff(np.linspace(0,len(order),11,dtype=int)))
rng=np.random.default_rng(SEED)
for label,hits in list(outcomes.items())[:2]:
 sims=np.zeros(20000,dtype=np.int32)
 expected=0.
 for binno,bgrp in order.groupby('bin'):
  n=len(bgrp); k=int(bgrp.gene_id.isin(linked).sum()); tot=int(bgrp.gene_id.isin(hits).sum())
  expected+=k*tot/n
  if k: sims+=rng.hypergeometric(ngood=tot,nbad=n-tot,nsample=k,size=len(sims))
 obs=len(linked&hits)
 hi=(1+int(np.sum(sims>=obs)))/(1+len(sims))
 lo=(1+int(np.sum(sims<=obs)))/(1+len(sims))
 permutations.append({'outcome':label,'observed_linked_hits':obs,'expected_under_baseMean_decile_matching':expected,'observed_minus_expected':obs-expected,'MC_upper_tail_excess_p':hi,'MC_lower_tail_depletion_p':lo,'MC_two_sided_twice_min_tail':min(1.,2*min(hi,lo)),'reference_2_5_percentile':float(np.percentile(sims,2.5)),'reference_median':float(np.median(sims)),'reference_97_5_percentile':float(np.percentile(sims,97.5)),'draws':len(sims),'seed':SEED,'limits':'Conditional on expression decile only; selection bias, gene length, eQTL ascertainment and cell-type effects remain'})
put(pd.DataFrame(permutations),'C_expression_matched_overlap_20000_simulations_RECOUNT3.tsv')

# (5) Verified primary-source SNP-gene pairs, with new recount3 results (no genomic genotype interaction).
verified=pd.read_csv(VER/'stage12_4_nine_verified_pairs_summary.tsv',sep='\t',dtype=str)
assert len(verified)==9
verified['new_recount3_gene_id']=verified.gene.map(source_map)
v=verified.merge(wide[['gene_id','gene_symbol','LRT_FDR','LRT_sig','priority_any','priority_n_times']+fc_cols+[f'FDR_{x}h' for x in TIMES]],left_on='new_recount3_gene_id',right_on='gene_id',how='left',validate='many_to_one')
v['interpretation']='Published SNP–gene association in another system; A549 is ungenotyped. NOT a newly detected response-eQTL.'
put(v,'C_nine_source_verified_SNP_gene_pairs_updated_RECOUNT3.tsv')

# (6) 11 biomedical genes + six canonical GC response markers.
priority_genes=['CDC6','MCM3','E2F1','CDKN1A','CIDEC','ACSL1','ANGPTL4','IGFBP3','NR1D2','C3','MT2A']
canonical=['FKBP5','TSC22D3','KLF9','DUSP1','PER1','SGK1']
gene_records=[]
for symbol in priority_genes+canonical:
 x=wide.loc[wide.gene_symbol==symbol]
 if len(x)!=1:
  gene_records.append({'gene_symbol':symbol,'mapping_warning':f'{len(x)} matches'})
  continue
 r=x.iloc[0]
 peak_h=max(TIMES,key=lambda t:abs(r[f'log2FC_{t}h']))
 gene_records.append({'gene_symbol':symbol,'gene_id':r.gene_id,'LRT_FDR':r.LRT_FDR,'LRT_sig':int(r.LRT_sig),'any_time_priority':int(r.priority_any),'priority_n_times':int(r.priority_n_times),'peak_hour':peak_h,'peak_log2FC':r[f'log2FC_{peak_h}h'],**{f'log2FC_{t}h':r[f'log2FC_{t}h'] for t in TIMES},**{f'FDR_{t}h':r[f'FDR_{t}h'] for t in TIMES}})
put(pd.DataFrame(gene_records),'B_17_predefined_biomedical_GC_genes.tsv')

# (7) PCA, temporal heatmap, median clusters, 11 gene profile plot, 6h contrast counts, overlap.
pca=pd.read_csv(R3/'RECOUNT3_PCA_coordinates.tsv',sep='\t')
fig,ax=plt.subplots(figsize=(8.2,6.2))
for tr,marker,color in [('DEX','o',C['terracotta']),('EtOH','s',C['slate'])]:
 p=pca[pca.treatment==tr]
 ax.scatter(p.PC1,p.PC2,s=34+3*p.time_hours,c=color,marker=marker,alpha=.8,edgecolor='white',linewidth=.7,label=tr)
 for z in p.itertuples():ax.annotate(f'{z.time_hours}h', (z.PC1,z.PC2),fontsize=6,xytext=(3,3),textcoords='offset points',alpha=.75)
ax.set_title('GSE104714 · recount3 gene-level · sample PCA',fontweight='bold')
ax.set_xlabel('PC1 (80.33% variance)'); ax.set_ylabel('PC2 (5.15% variance)')
ax.legend(frameon=False); fig.tight_layout();savefig('B_recount3_PCA_24samples')

fig,ax=plt.subplots(figsize=(9,4.6))
x=np.arange(len(TIMES));ax.bar(x-.2,pt.priority_lower,width=.4,label='Lower in DEX',color=C['slate'])
ax.bar(x+.2,pt.priority_higher,width=.4,label='Higher in DEX',color=C['terracotta'])
ax.set_xticks(x,[f'{t} h' for t in TIMES]);ax.set_ylabel('Genes |log2FC| ≥ 1, FDR < 0.05')
ax.set_title('DEX vs EtOH · recount3 DESeq2 · six time points',fontweight='bold');ax.legend(frameon=False);fig.tight_layout();savefig('B_recount3_DE_gene_counts_by_time')

cluster_order=['Lower','ModerateHigher','StrongHigher']; profile_color={'Lower':C['slate'],'ModerateHigher':C['muted'],'StrongHigher':C['terracotta']}
fig,ax=plt.subplots(figsize=(9,4.7))
for name in cluster_order:
 w=selected[selected.profile_cluster==name]
 arr=w[fc_cols].to_numpy()
 med=np.median(arr,axis=0)
 ax.plot(TIMES,med,marker='o',lw=2.4,color=profile_color[name],label=f'{name} (n={len(w)})')
 ax.fill_between(TIMES,np.percentile(arr,25,axis=0),np.percentile(arr,75,axis=0),alpha=.10,color=profile_color[name])
ax.axhline(0,ls=':',lw=1,color='gray');ax.set_xticks(TIMES);ax.set_xlabel('Time after treatment (h)');ax.set_ylabel('Median DESeq2 log2FC (DEX/EtOH)')
ax.set_title('Descriptive temporal clusters · signed DESeq2 effects',fontweight='bold');ax.legend(frameon=False);fig.tight_layout();savefig('B_recount3_cluster_median_profiles')

ordered=selected.sort_values('profile_cluster',key=lambda s:pd.Categorical(s,categories=cluster_order,ordered=True)).copy()
# within each cluster order by mean effect to reveal progression
ordered['avgfc']=ordered[fc_cols].mean(axis=1)
ordered=ordered.sort_values(['profile_cluster','avgfc'],key=lambda s:pd.Categorical(s,categories=cluster_order,ordered=True) if s.name=='profile_cluster' else s)
mat=np.clip(ordered[fc_cols].to_numpy(),-3,3)
fig,ax=plt.subplots(figsize=(8,8.7)); im=ax.imshow(mat,aspect='auto',interpolation='nearest',vmin=-3,vmax=3,cmap='RdBu_r')
ax.set_xticks(range(6),[f'{t} h' for t in TIMES]);ax.set_yticks([]);ax.set_ylabel('Selected genes')
ax.set_title('recount3 · temporal DEX / EtOH log2 fold changes',fontweight='bold')
run=0; centers_y=[]; labels_y=[]
for name in cluster_order:
 n=int((ordered.profile_cluster==name).sum())
 if run>0:ax.axhline(run-.5,color='white',lw=2)
 centers_y.append(run+(n-1)/2); labels_y.append(f'{name} ({n})')
 run+=n
ax.set_yticks(centers_y, labels_y);ax.tick_params(axis='y',length=0,labelsize=8)
fig.colorbar(im,ax=ax,shrink=.66,label='log2FC (clipped ±3)');fig.tight_layout();savefig('B_recount3_temporal_log2FC_heatmap')

profiles=pd.read_csv(R3/'RECOUNT3_priority_gene_VST_group_means.tsv',sep='\t')
fig,axs=plt.subplots(4,3,figsize=(11,10),sharex=True)
for ax,s in zip(axs.ravel(),priority_genes):
 p=profiles[profiles.gene_symbol==s]
 for tr,color in [('DEX',C['terracotta']),('EtOH',C['slate'])]:
  pr=p[p.treatment==tr].sort_values('time_hours')
  if len(pr):ax.plot(pr.time_hours,pr.VST_expression,marker='o',ms=3,color=color,label=tr)
 ax.set_title(s,fontsize=10,fontweight='bold');ax.set_xticks(TIMES)
for ax in axs.ravel()[len(priority_genes):]:ax.axis('off')
handles=[Line2D([0],[0],color=C['terracotta'],marker='o',label='DEX'),Line2D([0],[0],color=C['slate'],marker='o',label='EtOH')]
fig.legend(handles=handles,loc='lower center',ncol=2,frameon=False)
fig.suptitle('Eleven predefined biomedical genes · recount3 VST (group means)',fontweight='bold',fontsize=13)
fig.supxlabel('Time (h)');fig.supylabel('VST expression');fig.tight_layout(rect=[0,.045,1,.96]);savefig('B_recount3_11_biomedical_gene_timecourses')

fig,ax=plt.subplots(figsize=(7.8,4.8))
plotset=pd.DataFrame(rows).iloc[:2]
x=np.arange(2);wd=.31
ax.bar(x-wd/2,plotset.linked_hit_percent,width=wd,color=C['terracotta'],label=f'Literature-linked (n={K})')
ax.bar(x+wd/2,plotset.nonlinked_hit_percent,width=wd,color=C['slate'],label=f'Other tested (n={N-K})')
ax.set_xticks(x,['Time-specific priority','Treatment × time LRT']);ax.set_ylabel('Proportion of genes (%)');ax.set_title('Literature-linked targets vs other expressed genes',fontweight='bold');ax.legend(frameon=False);fig.tight_layout();savefig('C_recount3_literature_gene_overlap')

# (8) JSON audit, counts of overlaps with old analysis, checksums, data scope.
old_linked=set(oldgene.gene_id.str.split('.').str[0])
now_linked={x.split('.')[0] for x in linked}
new_lrt_bases={x.split('.')[0] for x in lrtsig}
old_lrt=pd.read_csv(OLD/'inputs'/'stage12_interaction_LRT.tsv',sep='\t')
old_lrt_bases={x.split('.')[0] for x in old_lrt.loc[old_lrt.padj_BH<.05,'gene_id']}
priority_bases={x.split('.')[0] for x in all_priority}
old_de=old_status.copy()
old_de['flag']=((old_de.padj_BH_within_time<.05)&(old_de.log2FoldChange.abs()>=1))
old_pr_bases=set(old_de.loc[old_de.flag,'gene_base'])
manifest={'status':'RECOUNT3_BC_POSTPROCESSING_COMPLETED_GO_REACTOME_NEED_CURATED_SETS','timestamp':'2026-11-06',
          'source':{'GEO':'GSE104714','SRA':'SRP119557','libraries':24,'expression_source':'recount3 scaled gene-body coverage AUC, counts approximations; not independent fragment counts',
                   'DE_results':'From user-run R DESeq2; not refit by Python'},
          'parameters':{'count_filter':'count>=10 in >=2 libraries','priority':'padj <0.05 AND |log2FC|>=1 at any time','LRT':'time:treatment interaction; padj<0.05','clustering':'k=3 k-means on signed six DESeq2 log2FC; clipping at ±6; seed 20261106; candidate union of LRT or any-time priority; NOT original VST cluster method', 'permutation':'20,000 independent hypergeometric draws by 10 baseMean deciles; seed 20261106'},
          'B':{'genes_before':63856,'tested':N,'LRT_FDR05':len(lrtsig),'any_time_priority':len(all_priority),'cluster_membership':{x:int((selected.profile_cluster==x).sum()) for x in cluster_order},'old_new_LRT_gene_overlap_stable_Ensembl':len(new_lrt_bases&old_lrt_bases),'old_new_priority_overlap_stable_Ensembl':len(priority_bases&old_pr_bases)},
          'C':{'frozen_SNP':987,'literature_evidence_unique_rows':len(src),'published_target_names':len(source_names),'mapped_unique_target_names':int(source_names_matched),'new_linked_gene_count':K,'SNP_with_mapped_literature_gene':int(source_snps_matched),'mapped_linked_priority_genes':len(linked&all_priority),'mapped_linked_LRT_genes':len(linked&lrtsig),'SNP_with_priority_linked_gene':int(sum(any(bool(flags.at[x,'priority_any']) for x in nlinkedmap.get(rs,set())) for rs in snp.rsID)),'SNP_with_LRT_linked_gene':int(sum(any(bool(flags.at[x,'LRT_sig']) for x in nlinkedmap.get(rs,set())) for rs in snp.rsID)),'source_verified_pairs':len(verified),'unambiguous_gene_mapping':'Exact current gene symbol or old archived Ensembl stable ID only; unambiguous matches; no fuzzy matching','old_source_linked_gene_count':len(oldgene)},
          'experimental_limits':['No individual donor genotype information for A549; cannot detect GC response-eQTL','Cross-cell-line evidence inventory not causal verification','recount3 uses coverage-derived scaled count approximations; confirmatory FASTQ quantification remains optional stronger evidence','Time point replicates n=2 per treatment/time','GO/Reactome recalculation requires organism-specific curated annotation libraries and R execution; original idxstats GO does not validate new clusters','Temporal clustering is separately specified and not identical to old VST-based clusters','Overlap permutation adjusts expression deciles only, not gene length/ascertainment/cell-type context'],
          'input_sha256':{p.name:sha(p) for p in [R3/'RECOUNT3_treatment_time_interaction_LRT.tsv.gz',R3/'GEO_to_recount3_verified_crosswalk.tsv',OLD/'inputs'/'stage12_literature_source_index.tsv',OLD/'inputs'/'stage12_candidate_frequencies.tsv',VER/'stage12_4_nine_verified_pairs_summary.tsv']}}
(DOCS/'FINAL_ANALYSIS_AUDIT.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print(json.dumps({'B':manifest['B'],'C':manifest['C'],'overlap':permutations},ensure_ascii=False,indent=2))

`
