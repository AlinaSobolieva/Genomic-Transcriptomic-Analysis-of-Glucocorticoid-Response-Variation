#!/usr/bin/env python3
"""GSE104714 Stage 8.3: map GENCODE v19 transcripts to genes and sum counts.

Inputs: audited transcript-level integer counts and official GENCODE v19 GTF.
The source GEO expression matrix was quantified with samtools idxstats against
transcript sequences; summing transcript-alignment counts is a *derived measure*,
not a substitute for independent gene-level read assignment. Review this caveat
before treating the output as valid DESeq2 gene-level counts.

Python >=3.10, standard library only. No implicit annotation update or liftover.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
from contextlib import contextmanager
import re
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

GTF_URL = ("https://ftp.ebi.ac.uk/pub/databases/gencode/"
           "Gencode_human/release_19/gencode.v19.annotation.gtf.gz")
GTF_BASENAME = "gencode.v19.annotation.gtf.gz"
ATTR = re.compile(r'([A-Za-z][A-Za-z0-9_]*)\s+"([^"]*)"')


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open("r", encoding="utf-8")


@contextmanager
def deterministic_gzip_text(path: Path):
    """Write UTF-8 gzip with a fixed header timestamp."""
    with path.open("wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0, compresslevel=6) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as handle:
                yield handle


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_gtf(root: Path) -> Path:
    dest = root / "PART_B_RNASEQ" / "reference" / GTF_BASENAME
    if dest.exists() and dest.stat().st_size > 100000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".gz.partial")
    req = urllib.request.Request(GTF_URL, headers={"User-Agent": "Master-thesis-RNAseq/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=180) as src, tmp.open("wb") as dst:
            while True:
                data = src.read(1 << 20)
                if not data:
                    break
                dst.write(data)
        with gzip.open(tmp, "rb") as check:
            head = check.read(100)
            if b"description" not in head and b"##" not in head:
                raise ValueError("Unexpected GENCODE annotation content")
        tmp.replace(dest)
    except Exception:
        tmp.unlink(missing_ok=True)
        raise
    return dest


def parse_gtf(path: Path) -> tuple[dict, dict, dict]:
    by_exact: dict[str, tuple[str, str]] = {}
    by_root: dict[str, set[tuple[str, str]]] = defaultdict(set)
    seen_transcript_rows = 0
    with open_text(path) as source:
        for line in source:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t", 8)
            if len(cols) != 9 or cols[2] != "transcript":
                continue
            fields = dict(ATTR.findall(cols[8]))
            tid, gid = fields.get("transcript_id"), fields.get("gene_id")
            if not tid or not gid:
                continue
            label = (gid, fields.get("gene_name", ""))
            if tid in by_exact and by_exact[tid] != label:
                raise ValueError(f"Conflicting GTF annotations for transcript {tid}")
            by_exact[tid] = label
            by_root[tid.split(".", 1)[0]].add(label)
            seen_transcript_rows += 1
    if seen_transcript_rows < 100000:
        raise ValueError(f"GTF has only {seen_transcript_rows} transcript records: not a complete GENCODE v19 annotation")
    return by_exact, by_root, {"gtf_transcript_rows": seen_transcript_rows, "unique_transcripts": len(by_exact)}


def aggregate(counts_path: Path, gtf_path: Path, outdir: Path, min_read_coverage: float):
    outdir.mkdir(parents=True, exist_ok=True)
    exact, rootmap, gtf_stats = parse_gtf(gtf_path)
    n = 0
    n_class = Counter()
    total_counts = 0
    mapped_counts = 0
    lib_totals = None
    mapped_totals = None
    all_headers = None
    genecounts: dict[str, list[int]] = {}
    gene_names: dict[str, str] = {}
    mapping_path = outdir / "stage8_3_transcript_gene_mapping.tsv.gz"
    with open_text(counts_path) as handle, deterministic_gzip_text(mapping_path) as target:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        if header[0] != "transcript" or len(header) != 25 or len(set(header)) != 25:
            raise ValueError("Expected cleaned transcript + 24 samples matrix")
        all_headers = header[1:]
        lib_totals = [0] * 24
        mapped_totals = [0] * 24
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow(["transcript", "gene_id", "gene_name", "mapping_status"])
        for row in reader:
            if len(row) != 25:
                raise ValueError(f"Malformed count row for transcript {row[0]!r}")
            transcript = row[0]
            values = [int(v) for v in row[1:]]
            if any(v < 0 for v in values):
                raise ValueError(f"Negative count at {transcript}")
            total = sum(values)
            total_counts += total
            for j, v in enumerate(values):
                lib_totals[j] += v
            n += 1
            if transcript in exact:
                label = exact[transcript]
                status = "EXACT_VERSIONED"
            else:
                labels = rootmap.get(transcript.split(".", 1)[0], set())
                if len(labels) == 1:
                    label = next(iter(labels))
                    status = "UNIQUE_VERSIONLESS_FALLBACK"
                else:
                    label = ("", "")
                    status = "AMBIGUOUS_VERSIONLESS" if len(labels) > 1 else "NOT_FOUND_IN_GENCODE_V19"
            n_class[status] += 1
            gene_id, gene_name = label
            writer.writerow([transcript, gene_id, gene_name, status])
            if not gene_id:
                continue
            mapped_counts += total
            for j, v in enumerate(values):
                mapped_totals[j] += v
            if gene_id not in genecounts:
                genecounts[gene_id] = [0] * 24
                gene_names[gene_id] = gene_name
            for j, v in enumerate(values):
                genecounts[gene_id][j] += v
    read_coverage = mapped_counts / total_counts if total_counts else 0.0
    report = {
        "stage": "8.3_GENCODE_v19_transcript_to_gene",
        "reference_annotation": GTF_URL,
        "gtf_sha256": sha256(gtf_path),
        "transcript_count_sha256": sha256(counts_path),
        "transcripts_read": n,
        "transcript_mapping_status_counts": dict(n_class),
        "unique_genes_mapped": len(genecounts),
        "mapped_count_fraction_total": read_coverage,
        "counts_total_all_samples": total_counts,
        "counts_mapped_all_samples": mapped_counts,
        "library_sizes_original": dict(zip(all_headers, lib_totals)),
        "library_sizes_mapped": dict(zip(all_headers, mapped_totals)),
        "gtf_stats": gtf_stats,
        "minimum_read_coverage": min_read_coverage,
        "caveat": "GENCODE v19 annotation of samtools idxstats transcript alignment counts; summing transcript counts is not independently validated gene-level read assignment.",
    }
    report_file = outdir / "stage8_3_gene_mapping_audit.json"
    if read_coverage < min_read_coverage:
        report["status"] = "FAILED_INSUFFICIENT_MAPPED_READ_COVERAGE_GENE_COUNTS_NOT_WRITTEN"
        report_file.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        raise RuntimeError(f"Mapped only {read_coverage:.2%} of counts; inspect {report_file}")
    gene_path = outdir / "stage8_3_gene_counts_from_transcripts.tsv.gz"
    with deterministic_gzip_text(gene_path) as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", *all_headers])
        for gene_id in sorted(genecounts):
            writer.writerow([gene_id, *genecounts[gene_id]])
    with (outdir / "stage8_3_gene_annotation.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", "gene_name"])
        for gene_id in sorted(gene_names):
            writer.writerow([gene_id, gene_names[gene_id]])
    report["status"] = "PASS_ANNOTATION_AGGREGATION_EXPLORATORY_REVIEW_QUANTIFICATION"
    report["gene_counts_sha256"] = sha256(gene_path)
    report_file.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("PASS 8.3 | genes:", len(genecounts), "| mapped count fraction:", f"{read_coverage:.2%}")
    print("Derived gene count matrix:", gene_path)
    print("WARNING: derived from transcript alignments; review quantification limitations before DESeq2")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=".", help="Local program 2 root directory")
    parser.add_argument("--counts", help="Cleaned transcript count matrix (tsv.gz)")
    parser.add_argument("--gtf", help="Path to GENCODE v19 GTF or GTF.gz")
    parser.add_argument("--download-gtf", action="store_true", help="Download official GENCODE v19 GTF if absent")
    parser.add_argument("--min-read-coverage", type=float, default=0.95)
    args = parser.parse_args()
    if not 0 < args.min_read_coverage <= 1:
        parser.error("--min-read-coverage must be within (0, 1]")
    root = Path(args.root).expanduser().resolve()
    counts = Path(args.counts).expanduser().resolve() if args.counts else root / "PART_B_RNASEQ" / "STAGE8_DATA_AUDIT" / "clean" / "stage8_clean_transcript_counts.tsv.gz"
    if args.gtf:
        gtf = Path(args.gtf).expanduser().resolve()
    else:
        gtf = root / "PART_B_RNASEQ" / "reference" / GTF_BASENAME
        if not gtf.is_file() and args.download_gtf:
            gtf = download_gtf(root)
    for path in (counts, gtf):
        if not path.is_file():
            raise FileNotFoundError(f"Input absent: {path}; use --download-gtf or --gtf as appropriate")
    aggregate(counts, gtf, root / "PART_B_RNASEQ" / "STAGE8_DATA_AUDIT" / "gene_mapping", args.min_read_coverage)


if __name__ == "__main__":
    main()
