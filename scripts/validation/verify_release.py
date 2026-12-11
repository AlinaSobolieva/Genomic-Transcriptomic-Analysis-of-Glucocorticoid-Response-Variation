#!/usr/bin/env python3
"""Verify cross-table consistency of the frozen final research release.

This is an aggregate-data integrity/consistency check, NOT a raw-data reanalysis.
External packages are not required; no personal genotypes are read.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
T = ROOT / "results" / "tables"


def table(name):
    p = T / name
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def require(actual, expected, name, atol=1e-8):
    if isinstance(expected, float):
        passed = math.isclose(actual, expected, abs_tol=atol, rel_tol=0)
    else:
        passed = actual == expected
    if not passed:
        raise AssertionError(f"{name}: observed {actual!r} != expected {expected!r}")
    return {"test": name, "observed": actual, "status": "PASS"}


def verify():
    results = []
    add = lambda actual, expected, name, atol=1e-8: results.append(require(actual, expected, name, atol))
    a = table("stage12_candidate_frequencies.tsv")
    b = table("matched_background.tsv")
    q = table("SNP_panel_QC_pass.tsv")
    add(len(q), 1011, "QC-passed SNPs")
    add(sum(r["LD_representative_panel_include"] == "YES" for r in q), 987, "Final representative SNPs")
    add(len(a), 987, "Final frequency rows")
    add(len({x["rsID"] for x in a}), 987, "Unique SNP rsIDs")
    add(len(b), 7896, "Matched background rows")
    add(len({x["control_SITE_KEY"] for x in b}), 7896, "Unique controls")
    add(len({x["candidate_rsID"] for x in b}), 987, "Matched candidates")
    multiplicities = Counter(x["candidate_rsID"] for x in b)
    add(set(multiplicities.values()), {8}, "Controls per candidate")
    add({x["GDU_n_total"] for x in a}, {"97"}, "GDU cohort size")
    add({x["EUR_n_total"] for x in a}, {"503"}, "EUR cohort size")
    af = sum(float(x["abs_delta_AF_GDU_EUR"]) for x in a) / len(a)
    bf = sum(abs(float(x["control_GDU_ALT_AF_after_DP_GQ"]) - float(x["control_EUR_ALT_AF"])) for x in b) / len(b)
    add(af, .03316528885511651, "Candidate mean |delta AF|", 1e-9)
    add(bf, .03417577744807498, "Control mean |delta AF|", 1e-9)
    full = table("B_gene_level_full_25074_times_LRT.tsv.gz")
    clusters = table("B_log2FC_temporal_clusters_RECOUNT3.tsv.gz")
    add(len(full), 25074, "Filtered genes")
    add(len({x["gene_id"] for x in full}), 25074, "Unique gene identifiers")
    add(sum(x["LRT_sig"].lower() == "true" for x in full), 3157, "Significant LRT genes")
    add(sum(x["priority_any"].lower() == "true" for x in full), 2341, "Time-specific priority genes")
    add(sum(x["priority_5h"].lower() == "true" for x in full), 1343, "5-hour priority genes")
    s = table("B_six_time_DE_summary_RECOUNT3.tsv")
    five = [x for x in s if x["hour"] == "5"]
    add(len(five), 1, "5-hour summary exists")
    add(int(five[0]["FDR05"]), 3728, "5-hour FDR<0.05 genes")
    add(len(clusters), 4311, "Temporally clustered genes")
    counts = Counter(x["profile_cluster"] for x in clusters)
    add(dict(counts), {"Lower": 2019, "ModerateHigher": 1993, "StrongHigher": 299}, "Cluster membership counts")
    linked = table("C_literature_linked_genes_RECOUNT3.tsv.gz")
    add(len(linked), 787, "Unambiguously mapped literature-linked genes")
    overlap = {x["outcome"]: x for x in table("C_gene_set_overlap_fisher_RECOUNT3.tsv")}
    add(int(overlap["Priority_any_time"]["linked_hit"]), 63, "Priority overlap")
    add(int(overlap["Time_by_treatment_LRT"]["linked_hit"]), 138, "Treatment-time overlap")
    perm = {x["outcome"]: x for x in table("C_expression_matched_overlap_20000_simulations_RECOUNT3.tsv")}
    for key, hits, exp, p in [("Priority_any_time", 63, 61.86347207, .4567771611),
                             ("Time_by_treatment_LRT", 138, 151.3443672, .9051547423)]:
        x = perm[key]
        add(int(x["draws"]), 20000, f"Simulations: {key}")
        add(int(x["observed_linked_hits"]), hits, f"Observed genes: {key}")
        add(float(x["expected_under_baseMean_decile_matching"]), exp, f"Expected genes: {key}", 1e-7)
        add(float(x["MC_upper_tail_excess_p"]), p, f"Upper-tail score: {key}", 1e-9)
    add(len(table("C_nine_source_verified_SNP_gene_pairs_updated_RECOUNT3.tsv")), 9, "Source-verified candidate SNP-gene pairs")
    return results


if __name__ == "__main__":
    checks = verify()
    print(json.dumps({"status": "PASS", "checks": len(checks),
                      "note": "Aggregate-table consistency only; NOT a full raw-data reanalysis."}, indent=2))
