#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DIPLOMA stage 2: map candidate rsIDs to GRCh38 with Ensembl REST.

Usage on Windows: put this file next to the folder GDU_1120_RESULTS, then run
    py -3 step2_map_1120_GRCh38.py

Reads existing small TSVs only; NEVER reads the 12 GB GDU VCF.
Uses the public Ensembl REST service. No pip dependencies.
"""
import collections
import csv
import json
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "GDU_1120_RESULTS"
if not (DATA_DIR / "GDU_candidate_hits_preQC.tsv").exists():
    DATA_DIR = HERE
OUT = DATA_DIR / "STEP2_GRCh38_MAPPING"
BASE_URL = "https://rest.ensembl.org/variation/human"
BATCH_SIZE = 75   # Ensembl maximum is 200; smaller batches reduce server errors.


def load_tsv(path):
    if not path.is_file():
        raise FileNotFoundError("Missing input file: " + str(path))
    with path.open("r", encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp, delimiter="\t"))


def write_tsv(path, rows, columns):
    with path.open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, delimiter="\t", fieldnames=columns, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def request_ensembl(ids):
    payload = json.dumps({"ids": ids}).encode("utf-8")
    for attempt in range(5):
        req = urllib.request.Request(
            BASE_URL,
            data=payload,
            headers={
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": "Academic-variant-harmonization/1.0",
            },
            method="POST",
        )
        try:
            with urllib.request.urlopen(req, timeout=75) as response:
                raw = response.read()
            result = json.loads(raw.decode("utf-8"))
            if not isinstance(result, dict):
                raise ValueError("Unexpected Ensembl JSON type")
            return result
        except urllib.error.HTTPError as exc:
            if exc.code in (400, 404, 413) and len(ids) > 1:
                midpoint = len(ids) // 2
                left = request_ensembl(ids[:midpoint])
                right = request_ensembl(ids[midpoint:])
                return {**left, **right}
            if exc.code in (400, 404) and len(ids) == 1:
                return {ids[0]: {"error": f"HTTP_{exc.code}"}}
            if exc.code in (429, 500, 502, 503, 504):
                print(f"  Ensembl returned HTTP {exc.code}. Retrying {attempt+1}/5...", flush=True)
            else:
                raise
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            print(f"  Network error: {str(exc)[:120]}. Retrying {attempt+1}/5...", flush=True)
        time.sleep(min(2 ** attempt + 2, 20))
    raise ConnectionError("Ensembl REST remained unavailable after 5 retries; please retry later rather than issuing excessive requests")


def canonical_mappings(variation):
    mappings = variation.get("mappings", []) if isinstance(variation, dict) else []
    return [m for m in mappings if
            isinstance(m, dict)
            and str(m.get("assembly_name", "")).startswith("GRCh38")
            and str(m.get("seq_region_name", "")) in {str(i) for i in range(1, 23)}
            and m.get("coord_system") == "chromosome"
            and m.get("start") is not None]


def main():
    hits = load_tsv(DATA_DIR / "GDU_candidate_hits_preQC.tsv")
    missing = load_tsv(DATA_DIR / "GDU_rsIDs_not_matched_by_VCF_ID.tsv")
    hit_by_id = {x["rsID"]: x for x in hits}
    missing_ids = {x["rsID"] for x in missing}
    ids = sorted(set(hit_by_id) | missing_ids, key=lambda x: int(x[2:]) if x.startswith("rs") and x[2:].isdigit() else x)
    print(f"Read {len(hits)} GDU hits and {len(missing)} rsIDs without VCF ID match.")
    if len(ids) != 1120:
        print(f"WARNING: expected 1120 distinct rsIDs, found {len(ids)}. Review before using output.", flush=True)

    OUT.mkdir(exist_ok=True, parents=True)
    mapped = {}
    print(f"Fetching GRCh38 mappings from {BASE_URL} (internet required)...", flush=True)
    for first in range(0, len(ids), BATCH_SIZE):
        batch = ids[first:first+BATCH_SIZE]
        result = request_ensembl(batch)
        mapped.update(result)
        print(f"  queried {min(first+BATCH_SIZE,len(ids))}/{len(ids)} rsIDs", flush=True)
        time.sleep(0.4)

    rows = []
    for rs in ids:
        source = mapped.get(rs, {})
        gdu = hit_by_id.get(rs)
        variant = source if isinstance(source, dict) else {}
        possible = canonical_mappings(variant)
        if gdu:
            matching = [m for m in possible if str(m.get("seq_region_name")) == gdu["CHROM"].removeprefix("chr")
                       and str(m.get("start")) == gdu["POS"]]
            chosen = matching[0] if matching else (possible[0] if possible else {})
        else:
            chosen = possible[0] if possible else {}
        chr38 = str(chosen.get("seq_region_name", ""))
        pos38 = str(chosen.get("start", ""))
        ends38 = str(chosen.get("end", ""))
        allele_string = str(chosen.get("allele_string", ""))
        alleles = allele_string.split("/") if allele_string else []
        if not chosen:
            site_status = "NO_GRCH38_CANONICAL_MAPPING"
        elif not gdu:
            site_status = "NOT_MATCHED_BY_GDU_VCF_ID_NEEDS_POSITION_SCAN"
        elif chr38 == gdu["CHROM"].removeprefix("chr") and pos38 == gdu["POS"]:
            site_status = "CHR_POS_MATCH"
        else:
            site_status = "CHR_POS_MISMATCH_REVIEW"

        if not gdu or not chosen:
            allele_status = "NOT_CHECKED"
        elif len(gdu["REF"]) != 1 or any(len(a) != 1 for a in gdu["ALT"].split(",")):
            allele_status = "COMPLEX_ALLELES_REVIEW"
        elif not alleles:
            allele_status = "ENSEMBL_ALLELES_MISSING"
        elif gdu["REF"] == alleles[0] and all(a in alleles[1:] for a in gdu["ALT"].split(",") if a != "*"):
            allele_status = "VCF_ALLELES_SUBSET_OF_ENSEMBL"
        elif set([gdu["REF"], *[a for a in gdu["ALT"].split(",") if a != "*"]]).issubset(set(alleles)):
            allele_status = "ALLELE_SET_MATCH_ORDER_REVIEW"
        else:
            allele_status = "ALLELE_DISCORDANCE_REVIEW"
        rows.append({
            "rsID": rs,
            "GRCh38_chr": chr38,
            "GRCh38_start_1based": pos38,
            "GRCh38_end_1based": ends38,
            "Ensembl_alleles": allele_string,
            "GDU_chr": gdu["CHROM"] if gdu else "",
            "GDU_POS_1based": gdu["POS"] if gdu else "",
            "GDU_REF": gdu["REF"] if gdu else "",
            "GDU_ALT": gdu["ALT"] if gdu else "",
            "position_status": site_status,
            "allele_status": allele_status,
            "Ensembl_error": str(variant.get("error", "")),
            "notes": "ASSEMBLY_COORDINATE_CHECK_ONLY_NOT_FINAL_QC",
        })
    fields = list(rows[0]) if rows else []
    write_tsv(OUT / "candidate_1120_GRCh38_GDU_coordinate_audit.tsv", rows, fields)
    need_scan = [r for r in rows if r["rsID"] in missing_ids]
    write_tsv(OUT / "GDU_41_missing_rsID_GRCh38_positions.tsv", need_scan, fields)
    status = collections.Counter(r["position_status"] for r in rows)
    allele = collections.Counter(r["allele_status"] for r in rows)
    summary = {
        "source": "Ensembl REST POST /variation/human (GRCh38 canonical chromosome mappings)",
        "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        "unique_candidate_rsIDs": len(ids),
        "GDU_prior_ID_matches": len(hits),
        "GDU_unmatched_ID_prior": len(missing),
        "position_status_counts": dict(status),
        "allele_status_counts": dict(allele),
        "important": "This compares Ensembl mappings with GDU VCF positions; it does not prove genotype quality, causal variants, or frequency differences. Missing rsID requires positional check in full GDU VCF.",
    }
    (OUT / "GRCh38_mapping_summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf-8")
    print("\n=== FINISHED ===")
    print("Position status:", dict(status))
    print("Allele status:", dict(allele))
    print("Results:", OUT)
    print("Send GRCh38_mapping_summary.json and GDU_41_missing_rsID_GRCh38_positions.tsv to ChatGPT.")

if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("\nERROR:", repr(exc), file=sys.stderr)
        print("Verify internet, source TSV files, and Ensembl availability. No original data was modified.", file=sys.stderr)
        sys.exit(1)
