# Genomic and transcriptomic analysis of glucocorticoid response variation

Research archive supporting the Master's thesis:

> **Genomic and transcriptomic analysis of genetic variants associated with interindividual variation in the transcriptional response to glucocorticoids in a population and evolutionary context**

**Author:** Alina Sobolieva · **Supervisors:** Khrystyna Malysheva and Taras Oleksyk · **Year:** 2026

This repository preserves the three connected research components, audited result tables, scientific visualizations, primary scripts, and clear provenance/limitations. It deliberately distinguishes **previous exploratory analysis**, **final recount3-derived output**, and **steps that cannot be rerun without separately authorized raw data**.

## Study overview

| Research component | Design | Core result |
|---|---|---|
| **A · Population genomics** | GDU **n=97** versus 1000 Genomes EUR **n=503**; **987** final candidate SNPs and **7,896** context/MAF-matched controls | Mean absolute alternative-allele frequency difference **3.3165 pp** for candidates versus **3.4176 pp** for controls: no convincing panel-wide excess differentiation |
| **B · Time-resolved RNA-seq** | GSE104714, 24 A549 libraries (DEX versus EtOH), six time points (1–11 h), recount3 + DESeq2 | **25,074** filtered genes, **3,157** treatment-by-time LRT significant, **2,341** time-prioritized genes; three descriptive temporal clusters total **4,311** |
| **C · Integrated literature evidence** | **787** unambiguously linked literature target genes and independent A549 response measures; expression-decile matched simulation | Unadjusted LRT overlap was elevated, but **no convincing excess after baseline-expression matching** (138 observed; ~151.3 expected; 20,000 simulations) |

The A549 experiment does **not** contain matched genotypes from the Ukrainian or EUR cohorts. Results do not demonstrate new response-eQTLs, clinical drug-response differences, or validated biomarkers. See [Research scope](docs/RESEARCH_SCOPE.md).

## Research workflow

```text
Part A — Population genomics                Part B — Transcriptomics
GDU (97) / EUR (503)                       GSE104714 / recount3 (24 libraries)
1120 starting SNPs                         25074 filtered genes
  -> 1051 harmonized                         -> DESeq2 six time contrasts + LRT
  -> 1011 genotype QC passed                 -> descriptive temporal clustering (k=3)
  -> 987 final representative SNPs           -> GO Biological Process + Reactome
  -> 7896 matched control SNPs
              \                             /
               \                           /
                 Part C — Gene-level integration
                 literature SNP–gene mapping (787 genes)
                 unadjusted overlap + baseMean-adjusted Monte Carlo
```

## Folder map

```text
.
├── README.md · CITATION.cff · environment.yml
├── .github/workflows/          # checks for frozen research results
├── data/                       # public/derived reanalysis inputs, not individual genotypes
│   ├── recount3_exports/       # original gene-level DESeq2 exports
│   ├── stage12_reference/      # archived gene-level integration reference
│   ├── source_verified/        # literature cross-verification input
│   ├── literature_panel/       # candidate SNP source selection
│   └── public_sample_metadata/
├── scripts/
│   ├── part_a/                 # 16 numbered core stages + supporting archive
│   ├── part_b/final/           # recount3/DESeq2 and GO/Reactome
│   ├── part_b/exploratory_idxstats/  # historical, do not use as final evidence
│   ├── part_c/final/           # verified B/C recount3 recalculation
│   ├── part_c/historical_stage12/
│   └── validation/            # fast offline verification
├── results/
│   ├── tables/                # frozen final A/B/C tables + GO/Reactome
│   └── figures/               # thesis-quality study plots
├── docs/                       # protocols, limitations, provenance, Ukrainian setup
│   ├── source_notes/          # original extensive notes (historical)
│   └── audits/
└── tests/                      # smoke test for verification
```

## Quick start: verify results (no raw data needed)

Python 3.10+:

```bash
python scripts/validation/verify_release.py
python -m unittest discover -s tests -v
```

This independently checks numerical **consistency of the frozen aggregate tables**; it is not a full rerun from primary sequence reads/genotypes.

## Rerun final B/C summary from archived DESeq2 outputs

```bash
conda env create -f environment.yml
conda activate gc-response-research
DIPLOMA_ROOT="$PWD" python scripts/part_c/final/04_recalculate_practical_synthesis.py
python scripts/validation/verify_release.py
```

This step regenerates secondary tables/figures and needs the bundled `data/recount3_exports` and `data/stage12_reference`. It does **not** refit DESeq2 or infer response-eQTLs. Full raw-data reanalysis is a separate task with additional inputs; see [Reproducibility](docs/REPRODUCIBILITY.md).

## Selected figures

The figures below are **derived from the study analyses**, not illustrative stock images. Click an image to open the source file.

### Part A · Population-genomic comparison

![Matched-background reference distribution for candidate SNP differentiation](results/figures/stage6_1_matched_null_histogram.svg)

*Matched-control null reference used to evaluate whether the candidate panel shows excess GDU–EUR allele-frequency differentiation.*

### Part B · Time-resolved transcriptomic response

![Principal component analysis of the 24 GSE104714 RNA-seq samples](results/figures/B_recount3_PCA_24samples.png)

*PCA of 24 A549 samples: dexamethasone-treated (DEX) and ethanol-control (EtOH) libraries.*

![Median temporal expression profiles for the three descriptive gene clusters](results/figures/B_recount3_cluster_median_profiles.png)

*Three descriptive temporal clusters, based on signed DESeq2 treatment effects at six time points. The profiles are not independent functional validations.*

### Part C · Literature-linked SNP–gene integration

![Unadjusted overlap of literature-linked genes and responsive genes](results/figures/C_recount3_literature_gene_overlap.png)

*Descriptive unadjusted overlap. The baseline-expression-matched analysis did **not** establish convincing enrichment; see [research scope](docs/RESEARCH_SCOPE.md).*

Additional plots: [temporal log2FC heatmap](results/figures/B_recount3_temporal_log2FC_heatmap.png) · [biomedical gene time courses](results/figures/B_recount3_11_biomedical_gene_timecourses.png) · [all figures](results/figures/).

## Documentation

- [Reproducibility](docs/REPRODUCIBILITY.md)
- [Data provenance and access](docs/DATA_PROVENANCE.md)
- [Scientific scope and limitations](docs/RESEARCH_SCOPE.md)
- [Audit findings (Ukrainian)](docs/AUDIT_FINDINGS_UA.md)
- [GitHub upload steps (Ukrainian)](docs/GITHUB_SETUP_UA.md)
- [Pipeline stages](docs/PIPELINE_STAGES.md)
- [Scripts map](scripts/README.md)

## Citation and rights

See [CITATION.cff](CITATION.cff) and the official thesis. Original analysis scripts and validation code in this repository are released under the [MIT License](LICENSE). Third-party datasets, derived literature indices, and public sources (including 1000 Genomes Project, GSE104714 / recount3, and published supplemental tables) retain their original licenses and access terms. Restricted individual-level genotype data are not distributed.
