#!/usr/bin/env python3
"""GSE104714 Stage 8.2: validate and clean the published transcript-count matrix.

Removes only the entirely empty unnamed column and the zero-count '*' row.
ENST and ENSTR transcripts are retained. No normalization or gene aggregation.
Python 3.10+ standard library; original input is never modified.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
from contextlib import contextmanager
from collections import Counter
from pathlib import Path

EXPECTED_TIMES = (1, 3, 5, 7, 9, 11)
EXPECTED_SAMPLES = [f"{t}_{h}hr_Rep{r}" for t in ("DEX", "EtOH")
                    for h in EXPECTED_TIMES for r in (1, 2)]


@contextmanager
def deterministic_gzip_text(path: Path):
    """Write UTF-8 gzip with a fixed mtime for reproducible SHA-256 hashes."""
    with path.open("wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0, compresslevel=6) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as handle:
                yield handle


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def locate_input(root: Path, supplied: str | None) -> Path:
    if supplied:
        path = Path(supplied).expanduser().resolve()
        if not path.is_file():
            raise FileNotFoundError(path)
        return path
    filename = "GSE104714_DEX_EtOH_expression.tsv.gz"
    candidates = [root / "PART_B_RNASEQ" / "STAGE8_DATA_AUDIT" / "data" / filename,
                  root / filename]
    found = [p for p in candidates if p.is_file()]
    if len(found) != 1:
        raise RuntimeError(f"Expected exactly one input file, found {len(found)}. "
                           f"Use --input to specify it. Searched: {candidates}")
    return found[0]


def write_report(path: Path, data: dict) -> None:
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def clean(input_path: Path, outdir: Path) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    dest = outdir / "stage8_clean_transcript_counts.tsv.gz"
    partial = dest.with_suffix(dest.suffix + ".partial")
    info = {
        "accession": "GSE104714",
        "input_file": input_path.name,
        "input_sha256": sha256(input_path),
        "reference": "GENCODE v19 / GRCh37 (annotation mapping pending)",
        "removed_columns": [],
        "removed_rows": [],
        "stage": "8.2_clean_transcript_counts",
        "status": "FAILED",
    }
    row_count = 0
    all_zero = 0
    count_totals = [0] * 24
    detected = [0] * 24
    transcript_kinds = Counter()
    seen_ids = set()
    try:
        with gzip.open(input_path, "rt", encoding="utf-8-sig", newline="") as source, \
             deterministic_gzip_text(partial) as target:
            reader = csv.reader(source, delimiter="\t")
            writer = csv.writer(target, delimiter="\t", lineterminator="\n")
            header = next(reader)
            if len(header) != 26 or header[0] != "transcript" or header[1] != "":
                raise ValueError(f"Unexpected published file layout ({len(header)} columns): {header[:4]}")
            if header[2:] != EXPECTED_SAMPLES:
                raise ValueError("Sample titles/order do not match the validated 24-sample GEO design")
            writer.writerow(["transcript", *EXPECTED_SAMPLES])
            for line_number, row in enumerate(reader, start=2):
                if not row:
                    continue
                if len(row) != len(header):
                    raise ValueError(f"Line {line_number}: expected {len(header)} columns, got {len(row)}")
                if row[1] != "":
                    raise ValueError(f"Line {line_number}: unnamed column contains information; cannot drop")
                tid = row[0]
                if tid == "*":
                    if any(value != "0" for value in row[2:]):
                        raise ValueError("'*' has nonzero counts; not safe to remove")
                    info["removed_rows"].append({"identifier": "*", "reason": "zero-count samtools idxstats summary"})
                    continue
                if not (tid.startswith("ENST") or tid.startswith("ENSTR")):
                    raise ValueError(f"Unexpected transcript identifier on line {line_number}: {tid!r}")
                if tid in seen_ids:
                    raise ValueError(f"Duplicated transcript identifier: {tid}")
                seen_ids.add(tid)
                transcript_kinds["ENSTR" if tid.startswith("ENSTR") else "ENST"] += 1
                try:
                    values = [int(x) for x in row[2:]]
                except ValueError as exc:
                    raise ValueError(f"Non-integer count on line {line_number}") from exc
                if len(values) != 24 or any(v < 0 for v in values):
                    raise ValueError(f"Negative/missing sample counts on line {line_number}")
                for i, val in enumerate(values):
                    count_totals[i] += val
                    detected[i] += val > 0
                all_zero += not any(values)
                row_count += 1
                writer.writerow([tid, *values])
        if row_count != 119207 or transcript_kinds != {"ENST": 119115, "ENSTR": 92}:
            raise ValueError(f"Unexpected feature inventory: rows={row_count}, counts={dict(transcript_kinds)}")
        if not info["removed_rows"]:
            raise ValueError("Expected zero-count '*' summary row is absent")
        partial.replace(dest)
    except Exception:
        partial.unlink(missing_ok=True)
        raise
    info.update({
        "status": "PASS_CLEAN_TRANSCRIPT_COUNTS_NOT_YET_GENE_LEVEL",
        "removed_columns": [{"index_0based": 1, "original_header": "", "reason": "all values empty"}],
        "features_retained": row_count,
        "features_all_zero": all_zero,
        "feature_types": dict(transcript_kinds),
        "samples": len(EXPECTED_SAMPLES),
        "cleaned_file": dest.name,
        "cleaned_sha256": sha256(dest),
        "sample_library_sizes": dict(zip(EXPECTED_SAMPLES, count_totals)),
        "sample_detected_transcripts": dict(zip(EXPECTED_SAMPLES, detected)),
        "interpretation": "Transcript alignment counts from samtools idxstats; not yet validated gene-level count input for DESeq2.",
    })
    write_report(outdir / "stage8_2_cleaning_audit.json", info)
    with (outdir / "stage8_2_library_summary.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "library_size_counts", "transcripts_with_nonzero_counts"])
        for sample, total, nonzero in zip(EXPECTED_SAMPLES, count_totals, detected):
            writer.writerow([sample, total, nonzero])
    print(f"PASS 8.2 | {row_count:,} transcripts, {len(EXPECTED_SAMPLES)} samples")
    print("Removed: empty unnamed column and zero-count '*' row")
    print("Retained: 92 ENSTR transcript IDs")
    print("Output:", dest)
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=".", help="Local program 2 root directory")
    parser.add_argument("--input", help="Explicit path to original GSE104714 .tsv.gz")
    parser.add_argument("--outdir", help="Output directory (default: PART_B_RNASEQ/STAGE8_DATA_AUDIT/clean)")
    args = parser.parse_args()
    root = Path(args.root).expanduser().resolve()
    src = locate_input(root, args.input)
    outdir = Path(args.outdir).expanduser().resolve() if args.outdir else root / "PART_B_RNASEQ" / "STAGE8_DATA_AUDIT" / "clean"
    clean(src, outdir)


if __name__ == "__main__":
    main()
