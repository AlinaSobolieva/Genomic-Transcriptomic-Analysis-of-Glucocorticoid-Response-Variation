# Script map

| Directory | Purpose | Execution status |
|---|---|---|
| `part_a/` | 16 numbered population-genomic stages (plus original supporting archive) | Requires native folder layout and unavailable authorized genotype inputs. |
| `part_a/supporting_archive/` | 8 supporting stages recovered from the original Part A script ZIP | Provenance / may need original folder layout. |
| `part_b/final/05_01_recount3_gene_reanalysis.R` | Independent recount3 gene-level reanalysis + DESeq2 | R/Bioconductor network; external reanalysis required. |
| `part_b/final/09_02_GO_Reactome_recount3.R` | Final functional enrichment from recount3 gene sets | Can be rerun against bundled gene-level tables in R. |
| `part_b/exploratory_idxstats/` | Earlier transcript-alignment/idxstats QC and statistical exploration | Archive; NOT source for final results. |
| `part_c/final/04_recalculate_practical_synthesis.py` | Final recalculation of B/C tables and figures from exported recount3 outputs | Offline rerun from bundled processed archives (scientific calculation unchanged, paths made relative). |
| `part_c/historical_stage12/` | Earlier integration/reference source-verification steps | Archive; some depend on historical indexes/inputs. |
| `validation/verify_release.py` | Source-table consistency checks for frozen release | Runnable offline, standard Python library only. |
