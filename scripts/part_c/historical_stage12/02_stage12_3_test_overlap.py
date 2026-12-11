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
