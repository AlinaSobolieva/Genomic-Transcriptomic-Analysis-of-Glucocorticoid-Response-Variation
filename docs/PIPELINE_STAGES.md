# Pipeline stages: original research scripts

Status labels describe **what the preserved scripts are for**, not whether a fresh clone can execute every stage without external input.

## Part A — population genomics

| Step | File | Purpose | Input/dependency status |
|---|---|---|---|
| A1 | `01_extract_GDU_1120.py` | Start from 1,120 literature rsIDs in GDU variant calls | Restricted/authorized original GDU VCF is not redistributed |
| A2 | `02_stage2_harmonize_GDU_EUR.py` | GRCh38 and GDU/EUR allele harmonization | Needs Stage 1 extracts plus EUR genotype-derived candidate table |
| A3 | `03_stage3_qc_GDU_EUR.py` | Diploid/site QC, genotype depth/quality filters, LD preliminary screen | Original intermediate Stage 2 files and dosages |
| A4 | `04_stage4_allele_frequencies_GDU_EUR.py` | Oriented ALT AF and sampling intervals | Stage 2/3 native folder layout |
| A5 | `05_stage5_1_build_GDU_background_pool.py` | Build candidate-background comparison pool | GDU genotype background inputs |
| A6 | `06_stage5_4_distance_screen.py` | Physical separation screening | Intermediate pre-LD matched control options |
| A7–8 | `07_stage5_5A_export_EUR_dosages.R`, `08_stage5_5B_calculate_EUR_LD.R` | EUR dosage export and LD screening | Requires separately obtained 1000 Genomes GDS and sample selection |
| A9–10 | `09_stage5_6_select_matched_controls.py`, `10_stage5_9D_rebalance_with_expanded_LD.py` | Match controls and balance LD/chromosomes | Requires previous LD and pool files |
| A11–12 | `11_stage5_10_freeze_and_stage6_1_test.py`, `12_stage6_2_calibrate_null_and_finalize.py` | Freeze 1:8 matched controls, run matched-null + bootstrap | Requires full native Stage 5 folder layout |
| A13–16 | `13_stage7_1_context_QC_sensitivity.py` ... `16_stage7_4_final_population_audit.py` | Sensitivity by genomic context, EUR subpopulation, literature evidence; final audit | Archived Stage 7 outputs and original working directories |

Additional scripts reconstructed **from the user's `DIPLOMA_PART_A_CODE.zip`** are in `scripts/part_a/supporting_archive/`. They cover skipped transition steps (Stage 2 coordinate mapping, 5.3/5.7/5.8/5.9) and were not presented as independently run in this repo.

**Available final outputs:** `results/tables/stage12_candidate_frequencies.tsv`, `results/tables/matched_background.tsv`, and related audit tables. Run `python scripts/validation/verify_release.py` for an offline consistency check.

## Part B — A549 transcriptomic response

| Stage | Script | Notes |
|---|---|---|
| 8.1–8.4 | `scripts/part_b/exploratory_idxstats/01...04` | GEO download/validation and **pre-recount3 transcript-derived** exploratory preparation; retained for historical context |
| Recount3 | `scripts/part_b/final/05_01_recount3_gene_reanalysis.R` | Current gene-level recount3 RNA-seq + six timewise DESeq2 contrasts and treatment × time LRT |
| 9–11 (earlier) | `scripts/part_b/exploratory_idxstats/06...08` | Historical exploratory VST, DESeq2, k-means based on prior quantification; not interchangeable with final 4,311-gene clusters |
| GO/Reactome | `scripts/part_b/final/09_02_GO_Reactome_recount3.R` | GO BP and Reactome on **final** recount3-derived gene sets; archived results in `results/tables/GO_Reactome_RECOUNT3` |

## Part C — independent dataset integration

| Stage | Script | Notes |
|---|---|---|
| 12.1–12.4 (original) | `scripts/part_c/historical_stage12/01...03` | Earlier source joins, overlap audit, and literature supplement verification; depends on historical Stage 12 layout |
| Final synthesis | `scripts/part_c/final/04_recalculate_practical_synthesis.py` | Rerunnable B/C from **provided processed recount3 DESeq2 exports**, with 20,000 expression-matched Monte Carlo replicates and figures |

## What was changed in GitHub packaging

Only file/folder paths and local username-bearing working paths were made portable in a small number of copied scripts. No formulas, test thresholds, statistical models, simulated values, gene selection logic, or gene identifiers were intentionally changed. Independent validation of complete raw-data reruns remains to be done.
