# Reproducibility: verified outputs versus full raw-data rerun

**Supported and tested in this release:** checking the bundled final Part A/B/C result tables using Python's standard library (offline). The verification is a **consistency test**, not an independent rerun of all statistical analyses.

```bash
python scripts/validation/verify_release.py
python -m unittest discover -s tests -v
```

## Recreate the final Part B/C synthesis from exported DESeq2 tables

The original analysis's 2026-11-06 input bundle has been preserved under `data/recount3_exports`, `data/stage12_reference`, and `data/source_verified`. For this stage, set up Python dependencies:

```bash
conda env create -f environment.yml
conda activate gc-response-research
DIPLOMA_ROOT="$PWD" python scripts/part_c/final/04_recalculate_practical_synthesis.py
python scripts/validation/verify_release.py
```

This postprocessing step reuses **already computed DESeq2 contrasts**, recalculates clustering/overlap, and redraws B/C figures. It does **not** recompute DESeq2 from RNA-seq reads or test genotype-by-treatment effects. Generated output is placed in `results/`; review changes with `git diff` before committing.

## R: recount3 gene-level analysis (optional, compute + network required)

```bash
export DIPLOMA_ROOT="$PWD"
Rscript scripts/part_b/final/05_01_recount3_gene_reanalysis.R
```

The expected metadata manifest is in `GSE104714_REQUANT_VALIDATION/reference/`. This script retrieves public recount3 data and writes to `PART_B_RNASEQ/RECOUNT3_VALIDATION`. Network and Bioconductor packages are required. Outputs depend on package/data-release versions; the Conda environment provides **version ranges, not an exact lockfile**. See the archived `R_sessionInfo.txt` to compare versions. The author should independently confirm a clean-environment rerun before describing the full workflow as exactly reproduced.

## R: GO BP / Reactome enrichment (conditional rerun)

```bash
export DIPLOMA_ROOT="$PWD"
Rscript scripts/part_b/final/09_02_GO_Reactome_recount3.R
```

The script uses the bundled `results/tables/B_*` gene-level tables, retains exact identifier-mapping restrictions, and outputs into `results/tables/GO_Reactome_RECOUNT3/`. It can contact Bioconductor for package installation; results may change with annotation database versions. The existing outputs from `FINAL_GO_REACTOME_RESULTS.zip` are preserved.

## Part A genotype-level reproduction

The Part A scripts under `scripts/part_a/` are the original algorithmic stages plus supporting scripts from `DIPLOMA_PART_A_CODE.zip`. Many expect the **original native folder structure** (e.g. `STAGE5_MATCHED_BACKGROUND_RESULTS`) and inputs not licensed for redistribution. They are reference implementation code, **not** a single portable command for a clean GitHub clone. With authorized raw inputs, restore the local folder structure and follow each script's header/arguments and the archived stage notes. The final, aggregate outputs can be checked offline.

## Legacy separation

`scripts/part_b/exploratory_idxstats/` and `scripts/part_c/historical_stage12/` document preceding exploratory analysis. Their historical p-values or VST-based clusters should not replace the recount3-derived final thesis results.

## Caveats

- No raw individual GDU genotypes are included.
- No computational run of the **full** R/DESeq2 + Part A genotype pipeline has been executed in this packaged repository.
- `data/recount3_exports/` includes a cached exported matrix; there is no guarantee of bit-for-bit identity after updating Bioconductor or recount3.
- Re-running k-means across different numerical library versions can produce changes in assignments; compare outputs numerically rather than assuming identical cluster labels.
