#!/usr/bin/env python3
"""Download and audit GSE104714 transcript-level count matrix and sample design.

Requires Python >=3.9, standard library only. No normalization or DE testing.
Output directory: PART_B_RNASEQ/STAGE8_DATA_AUDIT under the script directory.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import re
import sys
import time
import urllib.request
from collections import Counter
from pathlib import Path

ACCESSION = "GSE104714"
FILE_NAME = "GSE104714_DEX_EtOH_expression.tsv.gz"
SOURCE_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/"
    "GSE104714/suppl/" + FILE_NAME
)
ROOT = Path(__file__).resolve().parent
OUT = ROOT / "PART_B_RNASEQ" / "STAGE8_DATA_AUDIT"
RAW = OUT / "data"
REPORTS = OUT / "reports"
TIME_POINTS = (1, 3, 5, 7, 9, 11)


def expected_samples():
    result = []
    idx = 2806559
    for treatment in ("DEX", "EtOH"):
        for hour in TIME_POINTS:
            for rep in (1, 2):
                result.append({
                    "geo_accession": f"GSM{idx}",
                    "sample_title": f"{treatment}_{hour}hr_Rep{rep}",
                    "treatment": treatment,
                    "time_hours": str(hour),
                    "replicate": str(rep),
                    "cell_line": "A549",
                })
                idx += 1
    assert len(result) == 24 and result[-1]["geo_accession"] == "GSM2806582"
    return result


def norm(v):
    return re.sub(r"[^a-z0-9]", "", v.casefold())


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def download_if_absent(path):
    if path.is_file() and path.stat().st_size > 1000:
        print("Using existing file:", path)
        return
    tmp = path.with_name(path.name + ".partial")
    for attempt in range(1, 4):
        try:
            req = urllib.request.Request(SOURCE_URL, headers={
                "User-Agent": "Academic-RNAseq-GEO-audit/1.0",
                "Accept": "application/octet-stream",
            })
            with urllib.request.urlopen(req, timeout=120) as incoming, tmp.open("wb") as out:
                while True:
                    block = incoming.read(1024 * 1024)
                    if not block:
                        break
                    out.write(block)
            with tmp.open("rb") as fh:
                if fh.read(2) != b"\x1f\x8b":
                    raise ValueError("Downloaded file is not gzip (possibly an HTML error page)")
            tmp.replace(path)
            print("Downloaded:", path, f"({path.stat().st_size:,} bytes)")
            return
        except Exception as e:
            print(f"Download attempt {attempt}/3: {type(e).__name__}: {e}", file=sys.stderr)
            if tmp.exists():
                tmp.unlink()
            if attempt == 3:
                raise
            time.sleep(attempt * 2)


def resolve_columns(headers, sample_rows):
    tokens = {}
    for r in sample_rows:
        tokens[norm(r["geo_accession"])] = r["geo_accession"]
        tokens[norm(r["sample_title"])] = r["geo_accession"]
    resolved = {}
    duplicate_ids = set()
    for col in headers:
        key = norm(col)
        hit = tokens.get(key)
        if not hit:
            gsm = re.findall(r"GSM\d{7}", col, flags=re.IGNORECASE)
            if len(gsm) == 1 and gsm[0].upper() in {r["geo_accession"] for r in sample_rows}:
                hit = gsm[0].upper()
        if hit:
            if hit in resolved.values():
                duplicate_ids.add(hit)
            resolved[col] = hit
    complete = len(resolved) == 24 and len(set(resolved.values())) == 24 and not duplicate_ids
    return resolved, complete, sorted(duplicate_ids)


def inspect_matrix(path, expected):
    result = {
        "matrix_file": path.name,
        "compressed_bytes": path.stat().st_size,
        "sha256": sha256(path),
        "status": "NEEDS_REVIEW",
    }
    preview = []
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="strict", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        if len(set(header)) != len(header):
            raise ValueError("Duplicate matrix header values; cannot safely map samples")
        result["header"] = header
        result["n_columns"] = len(header)
        mapping, complete, duplicates = resolve_columns(header[1:], expected)
        result["sample_column_mapping"] = mapping
        result["sample_mapping_complete"] = complete
        result["sample_mapping_duplicates"] = duplicates
        result["unresolved_columns"] = [c for c in header[1:] if c not in mapping]
        result["missing_GSM"] = sorted({s["geo_accession"] for s in expected} - set(mapping.values()))
        sample_idx = [j for j, v in enumerate(header) if v in mapping]
        library_totals = {h: 0 for h in mapping}
        zero_count = 0
        invalid_count = 0
        fractional_count = 0
        negative_count = 0
        feature_id_looks_transcript = 0
        n = 0
        for row in reader:
            if not row or all(x == "" for x in row):
                continue
            n += 1
            if len(row) != len(header):
                raise ValueError(f"Row {n+1}: {len(row)} columns, expected {len(header)}")
            if n <= 5:
                preview.append(row[:min(5, len(row))])
            if re.match(r"^ENS(T|G)\d+", row[0]):
                feature_id_looks_transcript += int(row[0].startswith("ENST"))
            for j in sample_idx:
                v = row[j].strip()
                try:
                    x = float(v)
                except ValueError:
                    invalid_count += 1
                    continue
                if not math.isfinite(x):
                    invalid_count += 1
                elif x < 0:
                    negative_count += 1
                elif not x.is_integer():
                    fractional_count += 1
                else:
                    zero_count += int(x == 0)
                    library_totals[header[j]] += int(x)
    result.update({
        "feature_rows": n,
        "feature_id_column": header[0],
        "first_five_rows_first_five_columns": preview,
        "rows_with_ENST_prefix": feature_id_looks_transcript,
        "invalid_sample_values": invalid_count,
        "fractional_sample_values": fractional_count,
        "negative_sample_values": negative_count,
        "zero_sample_values": zero_count,
        "sample_total_counts": library_totals,
    })
    result["status"] = (
        "PASS_COUNTS_AND_24_SAMPLE_MAPPING"
        if complete and n > 0 and invalid_count == fractional_count == negative_count == 0
        else "NEEDS_REVIEW_BEFORE_DESEQ2"
    )
    return result


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    REPORTS.mkdir(parents=True, exist_ok=True)
    expected = expected_samples()
    metadata_path = REPORTS / "stage8_expected_sample_metadata.tsv"
    with metadata_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(expected[0]), delimiter="\t")
        w.writeheader()
        w.writerows(expected)
    path = RAW / FILE_NAME
    download_if_absent(path)
    report = inspect_matrix(path, expected)
    report["geo_accession"] = ACCESSION
    report["source_url"] = SOURCE_URL
    report["expected_design"] = "6 time points x 2 treatments x 2 replicates = 24 samples"
    report["original_quantification"] = "Transcript-level counts; GENCODE v19 / hg19 according to GEO GSM processing notes"
    report["important_note"] = "This is an input audit only; sample replicate numbers do not prove a paired-donor design. Do not start DESeq2 before feature-level mapping is resolved."
    report_path = REPORTS / "stage8_matrix_audit.json"
    report_path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("\nSTAGE 8.1 / DATA AUDIT")
    print("Count matrix:", path)
    print("Matrix dimensions:", report["feature_rows"], "features x", report["n_columns"]-1, "non-ID columns")
    print("Feature ID examples:", [r[0] for r in report["first_five_rows_first_five_columns"]])
    print("Sample mapping:", len(report["sample_column_mapping"]), "/ 24")
    print("Fractional / negative / invalid sample entries:", report["fractional_sample_values"], report["negative_sample_values"], report["invalid_sample_values"])
    print("Status:", report["status"])
    print("Report:", report_path)
    print("Metadata:", metadata_path)
    if report["status"] != "PASS_COUNTS_AND_24_SAMPLE_MAPPING":
        print("ACTION: send stage8_matrix_audit.json and the matrix header before downstream analysis.")


if __name__ == "__main__":
    main()
