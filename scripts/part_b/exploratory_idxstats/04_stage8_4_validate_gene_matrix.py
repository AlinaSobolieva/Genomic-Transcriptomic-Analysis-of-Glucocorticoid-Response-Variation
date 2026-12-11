#!/usr/bin/env python3
"""Independent validation of GSE104714 transcript-to-gene aggregation.

Does not make assumptions about the inferential suitability of samtools idxstats
counts. Requires only the Python standard library. Does not alter upstream data.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

N_SAMPLES = 24
N_TRANSCRIPTS = 119207
N_GENES = 34608
EXPECTED_GENES_SHA = "c67c0aeb85863ed9e455b5c07fead0daeaf7e82b240633950dfbf2295baa9f06"
EXPECTED_TRANSCRIPTS_SHA = "2bf6dd9fc53921b6392d37da455dd4ea01316915e52f047b25656c3b320022ac"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def locate(root, filename):
    dirs = [root, root / "PART_B_RNASEQ" / "STAGE8_DATA_AUDIT" / "clean",
            root / "PART_B_RNASEQ" / "STAGE8_DATA_AUDIT" / "gene_mapping",
            root / "PART_B_RNASEQ" / "STAGE8_DATA_AUDIT" / "reports",
            root / "STAGE8_2_VERIFIED" / "data"]
    matches = [d / filename for d in dirs if (d / filename).is_file()]
    if not matches:
        matches = [p for p in root.rglob(filename) if p.is_file() and "STAGE8_4" not in str(p)]
    if not matches:
        raise FileNotFoundError(f"Missing input: {filename} under {root}")
    hashes = {sha256(p) for p in matches}
    if len(hashes) > 1:
        raise RuntimeError(f"Conflicting copies of {filename}: {matches}. Resolve explicitly.")
    return matches[0]


def reader(path):
    f = gzip.open(path, "rt", encoding="utf-8-sig", newline="") if path.suffix == ".gz" else open(path, "r", encoding="utf-8-sig", newline="")
    return f


def load_tsv(path):
    with reader(path) as h:
        return list(csv.DictReader(h, delimiter="\t"))


def record(x, field):
    try:
        v = int(x)
    except (TypeError, ValueError):
        raise ValueError(f"Noninteger count {x!r} at {field}") from None
    if v < 0:
        raise ValueError(f"Negative count {x!r} at {field}")
    return v


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", required=True, type=Path, help="Path to 'program 2'")
    ap.add_argument("--out", type=Path, help="Optional output directory")
    args = ap.parse_args()
    root = args.root.resolve()
    out = (args.out or root / "PART_B_RNASEQ" / "STAGE8_DATA_AUDIT" / "STAGE8_4_VALIDATION").resolve()
    out.mkdir(parents=True, exist_ok=True)

    paths = {key: locate(root, filename) for key, filename in {
        "transcripts": "stage8_clean_transcript_counts.tsv.gz",
        "mapping": "stage8_3_transcript_gene_mapping.tsv.gz",
        "genes": "stage8_3_gene_counts_from_transcripts.tsv.gz",
        "annotation": "stage8_3_gene_annotation.tsv",
        "metadata": "stage8_expected_sample_metadata.tsv",
        "stage8_3_audit": "stage8_3_gene_mapping_audit.json",
    }.items()}
    audit = json.loads(paths["stage8_3_audit"].read_text(encoding="utf-8"))
    assert sha256(paths["transcripts"]) == audit["transcript_count_sha256"] == EXPECTED_TRANSCRIPTS_SHA, "Transcript SHA differs"
    assert sha256(paths["genes"]) == audit["gene_counts_sha256"] == EXPECTED_GENES_SHA, "Gene count SHA differs"

    metadata = load_tsv(paths["metadata"])
    samples = [x["sample_title"] for x in metadata]
    assert len(samples) == N_SAMPLES and len(set(samples)) == N_SAMPLES
    assert len({(x["treatment"], x["time_hours"], x["replicate"]) for x in metadata}) == N_SAMPLES

    annotations = load_tsv(paths["annotation"])
    genes_to_symbol = {r["gene_id"]: r["gene_name"] for r in annotations}
    assert len(annotations) == len(genes_to_symbol) == N_GENES, "Duplicate genes or wrong annotation count"
    mapping = load_tsv(paths["mapping"])
    transcript_to_gene = {}
    for row in mapping:
        tx, gene = row["transcript"], row["gene_id"]
        assert tx not in transcript_to_gene, f"Duplicate transcript mapping: {tx}"
        assert gene in genes_to_symbol and genes_to_symbol[gene] == row["gene_name"], f"Gene annotation mismatch {tx}"
        assert row["mapping_status"] == "EXACT_VERSIONED", f"Unexpected mapping status {tx}"
        transcript_to_gene[tx] = gene
    assert len(transcript_to_gene) == N_TRANSCRIPTS, "Wrong transcript mapping count"

    aggregated = defaultdict(lambda: [0] * N_SAMPLES)
    seen = set()
    sample_totals = [0] * N_SAMPLES
    with reader(paths["transcripts"]) as f:
        r = csv.reader(f, delimiter="\t")
        head = next(r)
        assert head[0] == "transcript" and head[1:] == samples, "Transcript sample order differs from metadata"
        for row in r:
            assert len(row) == N_SAMPLES + 1
            tx = row[0]
            assert tx in transcript_to_gene and tx not in seen, f"Unmapped or duplicated transcript: {tx}"
            seen.add(tx)
            vals = [record(x, tx) for x in row[1:]]
            tgt = aggregated[transcript_to_gene[tx]]
            for j, v in enumerate(vals):
                tgt[j] += v
                sample_totals[j] += v
    assert len(seen) == N_TRANSCRIPTS and len(aggregated) == N_GENES

    n_genes = 0
    seen_gene = set()
    all_zero = 0
    mismatch = []
    gene_totals = [0] * N_SAMPLES
    with reader(paths["genes"]) as f:
        r = csv.reader(f, delimiter="\t")
        head = next(r)
        assert head[0] == "gene_id" and head[1:] == samples, "Gene sample order differs from metadata"
        for row in r:
            assert len(row) == N_SAMPLES + 1
            gene_id = row[0]
            assert gene_id in aggregated and gene_id not in seen_gene, f"Unexpected or duplicate gene ID: {gene_id}"
            seen_gene.add(gene_id)
            values = [record(x, gene_id) for x in row[1:]]
            if values != aggregated[gene_id]:
                mismatch.append(gene_id)
            n_genes += 1
            all_zero += int(not any(values))
            for j, v in enumerate(values):
                gene_totals[j] += v
    assert n_genes == N_GENES and seen_gene == set(aggregated) and len(mismatch) == 0, f"Failed aggregate comparison: {mismatch[:10]}"
    assert gene_totals == sample_totals, "Gene sums differ from transcript totals"
    assert sum(gene_totals) == audit["counts_total_all_samples"] == 244486533

    report = {
        "stage": "8.4_independent_gene_matrix_validation",
        "status": "PASS_AGGREGATION_REPRODUCED_EXPLORATORY",
        "samples": N_SAMPLES,
        "transcripts": len(seen),
        "genes": n_genes,
        "genes_all_zero": all_zero,
        "mismatched_gene_rows": len(mismatch),
        "counts_total": sum(gene_totals),
        "gene_counts_equal_transcript_sums_for_every_sample": True,
        "gene_counts_equal_sum_of_mapped_transcripts_for_every_gene": True,
        "sample_library_sizes": dict(zip(samples, gene_totals)),
        "input_sha256": {k: sha256(p) for k, p in paths.items()},
        "interpretation": (
            "Only verifies internal transcript-to-gene consistency. GEO values were produced with "
            "samtools idxstats against a transcriptome; this audit DOES NOT validate independent "
            "read/fragment assignment to genes or suitability for DESeq2 differential expression."
        ),
    }
    path = out / "stage8_4_validation_summary.json"
    path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("8.4 VALIDATION PASS:", len(seen), "transcripts ->", n_genes, "genes;", sum(gene_totals), "counts")
    print("All-zero genes:", all_zero)
    print("Output:", path)


if __name__ == "__main__":
    main()
