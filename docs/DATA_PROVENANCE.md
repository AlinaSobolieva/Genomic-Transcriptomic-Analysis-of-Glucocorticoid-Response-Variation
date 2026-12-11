# Data provenance and access

| Asset | Origin | Repo status | Notes |
|---|---|---|---|
| GDU individual genotypes | Genome Diversity in Ukraine (GDU) | **Not distributed** | Original genotype VCF and per-sample data require separate access and appropriate permissions. |
| EUR individual genotypes | 1000 Genomes Project EUR superpopulation | **Not distributed** | Large genotype GDS and dosage RDS must be obtained separately; reference sample composition is CEU, FIN, GBR, IBS, and TSI. |
| Candidate SNP evidence | Studies and frozen literature selection | Aggregated panel/source index only | Check original publication and supplementary-data licenses before further redistribution. |
| GSE104714 | NCBI GEO / SRA | Public metadata provided | 24 A549 libraries, DEX/EtOH at 1–11 h; metadata reconciled with SRR runs. |
| recount3 | Publicly processed gene-body coverage data | Exported aggregate/scaled expression matrix and DESeq2 results | Not equivalent to raw-read fragment assignment. See `scripts/part_b/final/05_01_recount3_gene_reanalysis.R`. |
| Part C published SNP–gene links | Literature/supplements | Aggregated annotations and verified candidate pairs | The same individuals were **not** observed in both GDU/EUR and A549 experiments. |

## Restrictions and disclosure

Do **not** commit identifiable/individual-level GDU genotypes, local VCF/GDS/RDS, credentials, unpublished source material lacking redistributable rights, or a full copy of the thesis without author/institutional approval. The bundled matrices are gene-level public-experiment aggregates and documented derived tables. Always check source licenses and terms before public release.

## Reanalysis prerequisites

- **Part A** from raw material: appropriate GDU VCF + 1000 Genomes EUR GDS and build harmonization resources, alongside Stage 1–7 supporting inputs.
- **Part B** from public processed RNA-seq: internet to fetch recount3 data, R/Bioconductor environment, an explicit sample manifest, and archived package versions.
- **Part C** from exported DESeq2 results: bundled files in `data/recount3_exports`, `data/stage12_reference`, and `data/source_verified`.

For detailed technical notes see `docs/source_notes/`. The original notes are retained as provenance and may contain preliminary code sections or formatting artifacts; they are **not** executable setup manuals.
