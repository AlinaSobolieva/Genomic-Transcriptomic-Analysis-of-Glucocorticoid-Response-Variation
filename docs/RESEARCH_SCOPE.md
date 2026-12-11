# Research scope and interpretation guardrails

**Official Master's thesis title (unchanged):**

> Genomic and transcriptomic analysis of genetic variants associated with interindividual variation in the transcriptional response to glucocorticoids in a population and evolutionary context

## Design

- **Part A:** GDU (97 individuals) versus 1000 Genomes EUR superpopulation (503 individuals) at 987 selected candidate SNPs and 7,896 matched background controls. EUR is a pooled reference cohort rather than a claim about every European population.
- **Part B:** Independent A549 cancer-cell-line dexamethasone (DEX) versus ethanol (EtOH) time course, accession GSE104714, 24 RNA-seq libraries, with six time points (1, 3, 5, 7, 9, 11 h) and two biological replicates in each treatment-by-time group.
- **Part C:** Published SNP–gene relationships linked computationally to an **independent** A549 transcriptomic experiment. These are not matched genotype/expression observations from the same people.

## Interpretation boundaries

1. **ALT allele frequency** (fraction of called chromosomes) is not the same quantity as **ALT carrier prevalence** (fraction of people with >=1 ALT allele); neither directly measures drug response.
2. A SNP rsID identifies a variant locus, not the nucleotide identity of the ALT allele.
3. Mean GDU–EUR differentiation at candidate loci did not exceed the matched reference. Sensitivity intervals and matched-null scores should be described according to their specific calibration and limitations; no evidence of natural selection or clinical phenotype is established.
4. recount3 scaled gene-body coverage counts are **coverage-derived proxies** for read counts, not a direct re-run of featureCounts/Salmon from raw reads. RNA-seq inferences are conditional on the quantification/model used.
5. Clustering is descriptive. GO/Reactome over-representation does not prove pathway activity, cell-cycle arrest, or clinical outcomes.
6. Unadjusted LRT overlap can appear significant, but baseline-expression-matched Monte Carlo does **not** support convincing enrichment. No novel response-eQTL or predictive clinical biomarker was detected.
7. Older `samtools idxstats`-based exploratory analyses are retained for provenance only, **not** mixed with final recount3 metrics.
