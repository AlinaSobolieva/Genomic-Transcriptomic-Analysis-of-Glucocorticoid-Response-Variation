# Part B: Time-Resolved Transcriptomic Analysis (Chapter 4.1-4.3)

## 1. Scientific Overview & Analytical Pipeline
Part B analyzes glucocorticoid response kinetics in human A549 lung adenocarcinoma cells using **GSE104714** re-analyzed via **recount3**:
- **Dataset Design:** 24 RNA-seq libraries (Dexamethasone vs EtOH vehicle across 1, 3, 5, 7, 9, 11 hours; 2 biological replicates).
- **Filtering:** 25,074 genes retained ($\ge 10$ scaled counts in $\ge 2$ libraries).
- **Normalization:** poscounts size-factor estimation in DESeq2.
- **Differential Contrasts:** Wald tests at 6 timepoints; Likelihood Ratio Test (LRT) for treatment $	imes$ time interaction ( = 3,157$ genes,  < 0.05$).
- **Temporal Clustering:** k-means ( = 3$) on signed $\log_2	ext{FC}$ for 4,311 dynamic genes:
  - **Lower ( = 2,019$):** Proliferation/DNA replication repression (*CDC6*, *MCM3*, *E2F1*).
  - **ModerateHigher ( = 1,993$):** Progressive adaptive remodeling (*CDKN1A*, *C3*).
  - **StrongHigher ( = 299$):** Robust glucocorticoid induction & lipid metabolism (*CIDEC*, *ACSL1*, *ANGPTL4*, *MT2A*).
- **Functional ORA:** Over-representation analysis in clusterProfiler and ReactomePA.

---

## 2. Complete Executable Code

### 2.1 recount3 Reanalysis & DESeq2 Timecourse Modeling
**Script:** scripts/part_b_transcriptomics/05_01_recount3_gene_reanalysis.R

`R
# INDEPENDENT RNA-seq REANALYSIS: GSE104714 / SRP119557
# Uses recount3 gene-level processed data, NOT the GEO samtools idxstats-derived counts.
# Must pass strict 24-sample title/GSM matching before statistical testing.
# NOTE: recount3 transform_counts yields AUC-scaled coverage-derived count proxies;
# not equivalent to raw unique-fragment featureCounts or Salmon quantification.

options(recount3_url = 'https://recount-opendata.s3.amazonaws.com/recount3/release')
needed <- c('recount3', 'SummarizedExperiment', 'DESeq2')
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop('Missing Bioconductor packages: ', paste(missing_pkgs, collapse = ', '),
       '. Install via BiocManager::install(...)')
}

# User's local working folder. Modify ONLY this path if needed.
work <- 'C:/path/to/project'
pkgdir <- file.path(work, 'GSE104714_REQUANT_VALIDATION')
expected_path <- file.path(pkgdir, 'reference', 'stage8_expected_sample_metadata.tsv')
out <- file.path(work, 'PART_B_RNASEQ', 'RECOUNT3_VALIDATION')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(expected_path)) stop('Expected sample manifest missing: ', expected_path)

write_tsv <- function(x, path) {
  con <- if (grepl('\\.gz$', path)) gzfile(path, 'wt') else file(path, 'wt')
  on.exit(close(con))
  write.table(x, con, sep = '\t', quote = FALSE, row.names = FALSE,
              col.names = TRUE, na = 'NA')
}

expected <- read.delim(expected_path, sep = '\t', check.names = FALSE,
                       stringsAsFactors = FALSE)
stopifnot(nrow(expected) == 24L,
          length(unique(expected$geo_accession)) == 24L,
          length(unique(expected$sample_title)) == 24L,
          all(expected$treatment %in% c('DEX','EtOH')),
          all(expected$time_hours %in% c(1, 3, 5, 7, 9, 11)))
cat('CHECK 1/5: expected 24 GEO sample identities verified.\n')

projects <- recount3::available_projects(organism = 'human')
hits <- projects[!is.na(projects$project) & projects$project == 'SRP119557' &
                    projects$project_type == 'data_sources', , drop = FALSE]
if (nrow(hits) < 1L) stop('SRP119557 not indexed by recount3; no analysis performed.')
# Disambiguate the SRA home; avoid selecting compilations or mixed accessions.
if ('project_home' %in% names(hits)) {
  sra <- grepl('sra', hits$project_home, fixed = TRUE)
  if (sum(sra) == 1L) hits <- hits[sra, , drop = FALSE]
}
if (nrow(hits) != 1L) stop('Ambiguous recount3 project records. Inspect 00_check output.')
write_tsv(hits, file.path(out, 'recount3_project_record.tsv'))
cat('CHECK 2/5: SRP119557 is indexed; requesting gene-level recount3 object.\n')
rse <- recount3::create_rse(hits, type = 'gene')
if (ncol(rse) < 24L) stop('recount3 project has fewer than 24 libraries.')
if (!('raw_counts' %in% SummarizedExperiment::assayNames(rse))) {
  stop('Missing expected recount3 raw_counts assay.')
}

meta <- as.data.frame(SummarizedExperiment::colData(rse),
                      stringsAsFactors = FALSE, check.names = FALSE)
meta$recount3_run_accession <- colnames(rse)
write_tsv(meta, file.path(out, 'recount3_original_sample_metadata.tsv'))

# Match independently to the GEO manifest; never assign treatment by column order.
fields <- intersect(c('sra.sample_name', 'sra.sample_title', 'sra.sample_description',
                      'sra.experiment_title', 'sra.experiment_acc', 'sra.library_name',
                      'sra.sample_attributes', 'sra.experiment_attributes'), names(meta))
if (length(fields) == 0L) stop('No recognized SRA identity fields; inspect exported metadata.')
textrows <- vapply(seq_len(nrow(meta)), function(j) {
  paste(vapply(meta[j, fields, drop = FALSE], function(z) as.character(z[[1L]]),
               character(1)), collapse = ' | ')
}, character(1))
normalize <- function(x) gsub('[^a-z0-9]', '', tolower(x))
textrows_norm <- normalize(textrows)
matched_idx <- integer(nrow(expected))
for (i in seq_len(nrow(expected))) {
  gsm <- expected$geo_accession[i]
  short_title <- normalize(expected$sample_title[i])
  by_gsm <- which(grepl(tolower(gsm), tolower(textrows), fixed = TRUE))
  by_title <- which(grepl(short_title, textrows_norm, fixed = TRUE))
  possible <- if (length(by_gsm)) by_gsm else by_title
  if (length(possible) != 1L) {
    cat('AMBIGUOUS OR MISSING GEO mapping for ', gsm, ' / ',
        expected$sample_title[i], ' : ', length(possible), ' recount3 runs.\n', sep = '')
    stop('Sample crosswalk could not be established unambiguously.\n',
         'Send recount3_original_sample_metadata.tsv; analysis was stopped BEFORE DE testing.')
  }
  matched_idx[i] <- possible
}
if (anyDuplicated(matched_idx)) stop('Two GEO libraries map to the same recount3 run; stopped.')
matched <- expected
matched$run_accession <- colnames(rse)[matched_idx]
write_tsv(matched, file.path(out, 'GEO_to_recount3_verified_crosswalk.tsv'))
cat('CHECK 3/5: exactly 24 unique runs mapped to the 24 GEO samples.\n')

# Independent gene coverage count scaling, per recount3 official documentation.
# The AUC-normalized counts are APPROXIMATIONS, not independent uniquely assigned fragments.
scaled <- recount3::transform_counts(rse, by = 'auc', targetSize = 4e7, round = TRUE)
counts <- scaled[, matched_idx, drop = FALSE]
colnames(counts) <- matched$sample_title
if (any(!is.finite(counts)) || any(counts < 0) || any(abs(counts - round(counts)) > 1e-6)) {
  stop('Invalid recount3 transformed gene counts; stopped.')
}
storage.mode(counts) <- 'integer'

gene_data <- as.data.frame(SummarizedExperiment::rowData(rse), check.names = FALSE)
gene_data$ensembl_id <- rownames(rse)
if (!('gene_name' %in% names(gene_data))) {
  gene_data$gene_name <- NA_character_
}
write_tsv(gene_data, file.path(out, 'recount3_gene_annotation.tsv.gz'))
# Preserve recount3 Ensembl gene IDs, version suffix included if given.
write_tsv(data.frame(gene_id = rownames(counts), counts, check.names = FALSE),
          file.path(out, 'RECOUNT3_scaled_gene_counts_24samples.tsv.gz'))

sample_info <- data.frame(
  row.names = matched$sample_title,
  treatment = factor(matched$treatment, levels = c('EtOH', 'DEX')),
  time = factor(matched$time_hours, levels = c(1, 3, 5, 7, 9, 11)),
  group = factor(paste(matched$treatment, matched$time_hours, sep = '_'))
)
if (anyNA(sample_info) || any(table(sample_info$group) != 2L)) {
  stop('Experimental design is not balanced: expected two replicates per group.')
}

# Match filtering logic from the exploratory Stage 10 (count>=10 in >=2 libraries).
keep <- rowSums(counts >= 10L) >= 2L
counts_qc <- counts[keep, , drop = FALSE]
if (nrow(counts_qc) < 1000L) stop('Unexpectedly few genes after filtering.')
cat('CHECK 4/5: ', nrow(counts_qc), ' genes pass expression filtering.\n', sep = '')

# 6 DEX vs EtOH comparisons, each time; no paired-donor assumption.
cat('Running DESeq2 six-group contrasts ...\n')
dds_group <- DESeq2::DESeqDataSetFromMatrix(
  countData = counts_qc, colData = sample_info, design = ~group)
dds_group <- DESeq2::DESeq(dds_group, sfType = 'poscounts', quiet = TRUE)
times <- c(1, 3, 5, 7, 9, 11)
summary_data <- vector('list', length(times))
for (i in seq_along(times)) {
  h <- times[i]
  rs <- DESeq2::results(dds_group, contrast = c('group', paste0('DEX_', h),
                                                paste0('EtOH_', h)), alpha = 0.05)
  tab <- as.data.frame(rs)
  tab$gene_id <- rownames(tab)
  tab$gene_symbol <- gene_data$gene_name[match(tab$gene_id, gene_data$ensembl_id)]
  tab <- tab[, c('gene_id', 'gene_symbol', setdiff(names(tab), c('gene_id','gene_symbol')))]
  write_tsv(tab, file.path(out, sprintf('DEX_vs_EtOH_%02dh_gene_DESeq2.tsv.gz', h)))
  prioritized <- !is.na(tab$padj) & tab$padj < 0.05 &
    !is.na(tab$log2FoldChange) & abs(tab$log2FoldChange) >= 1
  summary_data[[i]] <- data.frame(
    time_hours = h, tested_genes = nrow(tab),
    model_FDR_0.05 = sum(!is.na(tab$padj) & tab$padj < 0.05),
    priority_up = sum(prioritized & tab$log2FoldChange >= 1),
    priority_down = sum(prioritized & tab$log2FoldChange <= -1))
}
write_tsv(do.call(rbind, summary_data),
          file.path(out, 'RECOUNT3_six_time_DE_summary.tsv'))

# Interaction: full time*treatment vs additive main-effects design (5 df).
cat('Running DESeq2 time-by-treatment interaction LRT ...\n')
dds_lrt <- DESeq2::DESeqDataSetFromMatrix(
  countData = counts_qc, colData = sample_info, design = ~time*treatment)
dds_lrt <- DESeq2::DESeq(dds_lrt, test = 'LRT', reduced = ~time+treatment,
                        sfType = 'poscounts', quiet = TRUE)
lrt <- as.data.frame(DESeq2::results(dds_lrt, alpha = 0.05))
lrt$gene_id <- rownames(lrt)
lrt$gene_symbol <- gene_data$gene_name[match(lrt$gene_id, gene_data$ensembl_id)]
lrt <- lrt[, c('gene_id', 'gene_symbol', setdiff(names(lrt), c('gene_id','gene_symbol')))]
write_tsv(lrt, file.path(out, 'RECOUNT3_treatment_time_interaction_LRT.tsv.gz'))

# Descriptive VST profiles for predefined biological follow-up genes.
cat('Writing VST time-course profiles ...\n')
vst <- DESeq2::varianceStabilizingTransformation(dds_group, blind = TRUE)
vm <- SummarizedExperiment::assay(vst)
priority_genes <- c('FKBP5','TSC22D3','KLF9','DUSP1','PER1','SGK1',
                    'CDC6','MCM3','E2F1','CDKN1A','CIDEC','ACSL1',
                    'ANGPTL4','IGFBP3','NR1D2','C3','MT2A',
                    'ZNF367','SLC7A7','ENC1','PDK4')
ann <- gene_data[match(rownames(vm), gene_data$ensembl_id), , drop = FALSE]
profile_rows <- list()
for (s in priority_genes) {
  idx <- which(!is.na(ann$gene_name) & ann$gene_name == s)
  if (!length(idx)) next
  if (length(idx) > 1L) idx <- idx[which.max(rowMeans(counts_qc[idx, , drop = FALSE]))]
  for (j in seq_len(ncol(vm))) {
    profile_rows[[length(profile_rows)+1L]] <- data.frame(
      gene_symbol = s, gene_id = rownames(vm)[idx],
      sample_title = colnames(vm)[j],
      treatment = as.character(sample_info$treatment[j]),
      time_hours = as.integer(as.character(sample_info$time[j])),
      replicate = matched$replicate[j], VST_expression = vm[idx, j])
  }
}
if (length(profile_rows)) {
  prof <- do.call(rbind, profile_rows)
  write_tsv(prof, file.path(out, 'RECOUNT3_priority_gene_VST_samples.tsv'))
  groupmeans <- aggregate(VST_expression ~ gene_symbol + gene_id + treatment + time_hours,
                          prof, mean)
  write_tsv(groupmeans, file.path(out, 'RECOUNT3_priority_gene_VST_group_means.tsv'))
}

# PCA of top 1000 most variable genes; each point is an independent library.
sel <- order(apply(vm, 1, var), decreasing = TRUE)
sel <- head(sel, min(1000L, length(sel)))
pca <- prcomp(t(vm[sel, , drop = FALSE]), center = TRUE, scale. = FALSE)
coords <- data.frame(sample_title = rownames(pca$x),
                     PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                     treatment = matched$treatment,
                     time_hours = matched$time_hours,
                     replicate = matched$replicate)
write_tsv(coords, file.path(out, 'RECOUNT3_PCA_coordinates.tsv'))
qc <- data.frame(genes_before = nrow(counts), genes_after_filter = nrow(counts_qc),
                 libraries = ncol(counts),
                 pca_PC1_percent = 100 * summary(pca)$importance[2, 1],
                 pca_PC2_percent = 100 * summary(pca)$importance[2, 2],
                 LRT_model_FDR_0.05 = sum(!is.na(lrt$padj) & lrt$padj < 0.05))
write_tsv(qc, file.path(out, 'RECOUNT3_analysis_QC_summary.tsv'))
writeLines(capture.output(sessionInfo()), file.path(out, 'R_sessionInfo.txt'))
cat('CHECK 5/5: RECOUNT3 GENE-LEVEL REANALYSIS COMPLETED.\n',
    'Output folder: ', out, '\n', sep = '')
print(qc)

`

---

### 2.2 Temporal k-Means Clustering ( = 3$)
**Script:** scripts/part_b_transcriptomics/08_stage11_4_11_5_R_clustering.R

`R
# GSE104714 | Stage 11.4–11.5 | temporal clustering and reproducible plots
# Exploratory analysis of gene-level aggregates derived from transcript idxstats.
# Uses NO new differential expression p-values, no gene removal, no eQTL analysis.
# Requires: ggplot2, pheatmap, cluster (R recommended package).
# Use in RStudio:
#   setwd("C:/.../program 2")
#   source("GSE104714_STAGE11_4_11_5_CLUSTERING/scripts/stage11_4_11_5_R_clustering.R")

options(stringsAsFactors = FALSE)
ROOT <- Sys.getenv("STAGE11_CLUSTER_ROOT", unset = "")
if (!nzchar(ROOT)) ROOT <- file.path(getwd(), "GSE104714_STAGE11_4_11_5_CLUSTERING")
ROOT <- normalizePath(ROOT, mustWork = TRUE)
INPUT <- file.path(ROOT, "reference")
OUTPUT <- file.path(ROOT, "R_results")
FIG <- file.path(ROOT, "R_figures")
dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

required <- c("ggplot2", "pheatmap", "cluster")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))

read_tsv <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path)
  read.delim(if (grepl("\\.gz$", path)) gzfile(path, "rt") else path,
             sep = "\t", check.names = FALSE, quote = "", comment.char = "",
             stringsAsFactors = FALSE)
}
write_tsv <- function(df, file) write.table(df, file, sep = "\t", quote = FALSE,
                                             row.names = FALSE, na = "NA")

pr <- read_tsv(file.path(INPUT, "stage10_5_priority_gene_profiles.tsv"))
vst_data <- read_tsv(file.path(INPUT, "stage11_4_priority_2523_VST.tsv.gz"))
metadata <- read_tsv(file.path(INPUT, "stage8_expected_sample_metadata.tsv"))
stopifnot(nrow(pr) == 2523L, nrow(vst_data) == 2523L,
          nrow(metadata) == 24L,
          !anyDuplicated(pr$gene_id), !anyDuplicated(vst_data$gene_id),
          setequal(pr$gene_id, vst_data$gene_id),
          !anyDuplicated(metadata$sample_title),
          setequal(colnames(vst_data)[-1L], metadata$sample_title))

vst_data <- vst_data[match(pr$gene_id, vst_data$gene_id), , drop = FALSE]
mat <- as.matrix(vst_data[, -1L, drop = FALSE])
storage.mode(mat) <- "double"
rownames(mat) <- vst_data$gene_id
stopifnot(all(is.finite(mat)), all(rownames(mat) == pr$gene_id))
HOURS <- c(1L, 3L, 5L, 7L, 9L, 11L)
COLS <- c(EtOH = "#827770", DEX = "#B1644F")
CLUSTER_COLORS <- c(C1 = "#766C67", C2 = "#CDAE9A", C3 = "#B26450")

# Each column is mean(DEX biological replicates) - mean(EtOH biological replicates).
# Rep1 and Rep2 across conditions are NOT assumed to be donor matched.
delta <- sapply(HOURS, function(h) {
  d <- c(paste0("DEX_", h, "hr_Rep1"), paste0("DEX_", h, "hr_Rep2"))
  e <- c(paste0("EtOH_", h, "hr_Rep1"), paste0("EtOH_", h, "hr_Rep2"))
  stopifnot(all(c(d,e) %in% colnames(mat)))
  rowMeans(mat[, d, drop = FALSE]) - rowMeans(mat[, e, drop = FALSE])
})
colnames(delta) <- paste0(HOURS, "h")
rownames(delta) <- rownames(mat)
stopifnot(nrow(delta) == 2523L, ncol(delta) == 6L)

# Normalization removes gene-specific amplitude for shape-based clustering,
# while preserving direction; original VST deltas remain in all output tables.
norm <- sqrt(rowSums(delta ^ 2))
stopifnot(all(norm > 0))
shapes <- delta / norm
hc <- hclust(dist(shapes, method = "euclidean"), method = "ward.D2")

# Silhouette is computed on the same deterministic, evenly spaced 1200 genes
# for each candidate resolution; label assignments are based on ALL 2523 genes.
indices <- unique(as.integer(round(seq(1, nrow(delta), length.out = 1200))))
d_subset <- dist(shapes[indices, , drop = FALSE])
scan <- lapply(3:8, function(k) {
  lb <- cutree(hc, k = k)
  ss <- cluster::silhouette(as.integer(lb[indices]), d_subset)
  data.frame(k = k,
             mean_silhouette_sample1200 = mean(ss[, "sil_width"]),
             min_cluster_n = min(table(lb)),
             cluster_sizes = paste(as.integer(table(lb)), collapse = ","),
             admissible = min(table(lb)) >= 50L)
})
scan <- do.call(rbind, scan)
stopifnot(any(scan$admissible))
admissible <- scan[scan$admissible, , drop = FALSE]
k_final <- admissible$k[which.max(admissible$mean_silhouette_sample1200)]
write_tsv(scan, file.path(OUTPUT, "stage11_4_cluster_resolution.tsv"))

raw_labels <- cutree(hc, k = k_final)
# Stable, biological-description-neutral ordering by median 5h difference.
clusters <- sort(unique(raw_labels))
med5 <- vapply(clusters, function(c) median(delta[raw_labels == c, "5h"]), numeric(1))
cluster_order <- clusters[order(med5, clusters)]
cluster_names <- paste0("C", seq_along(cluster_order))
label_map <- stats::setNames(cluster_names, as.character(cluster_order))
labels <- unname(label_map[as.character(raw_labels)])
stopifnot(length(labels) == nrow(delta))

annot <- pr[, c("gene_id", "gene_name", "lrt_fdr", "n_priority_times", "max_abs_log2FC")]
for (j in seq_along(HOURS)) {
  annot[[paste0("VST_DexMinusEtOH_", HOURS[j], "h")]] <- delta[, j]
}
annot$cluster <- labels
annot$max_abs_VST_difference <- apply(abs(delta), 1L, max)
annot$peak_absolute_effect_hour <- HOURS[max.col(abs(delta), ties.method = "first")]
annot$n_timepoints_abs_VST_difference_ge_0_5 <- rowSums(abs(delta) >= 0.5)
annot$bidirectional_VST_difference_ge_0_5 <- rowSums(delta >= 0.5) > 0 & rowSums(delta <= -0.5) > 0
# Heuristic annotations of the six VST contrasts; NOT inferential classes.
# |DEX-EtOH| >= 0.5 VST units is a descriptive scale, not |log2FC| >= 0.5.
peak_col <- max.col(abs(delta), ties.method = "first")
peak_val <- delta[cbind(seq_len(nrow(delta)), peak_col)]
peak_hour <- HOURS[peak_col]
annot$direction_heuristic <- ifelse(annot$bidirectional_VST_difference_ge_0_5,
  "bidirectional", ifelse(abs(peak_val) < .5, "weak_by_0.5_VST_threshold",
  ifelse(peak_val > 0, "higher", "lower")))
annot$peak_timing_heuristic <- ifelse(peak_hour <= 3, "early_1_to_3h",
  ifelse(peak_hour <= 7, "middle_5_to_7h", "late_9_to_11h"))
sustained <- rowSums(sweep(delta[, 3:6, drop = FALSE], 1L, sign(peak_val), `*`) >= .5) == 4L
recovering <- abs(delta[,6]) < .5*abs(peak_val) & peak_hour != 11L & abs(peak_val) >= .5
annot$persistence_heuristic <- ifelse(sustained, "sustained_5_to_11h",
  ifelse(recovering, "temporary_or_recovering", "variable_or_other"))
patterns <- aggregate(rep(1L, nrow(annot)),
  by = list(direction_heuristic = annot$direction_heuristic,
            peak_timing_heuristic = annot$peak_timing_heuristic,
            persistence_heuristic = annot$persistence_heuristic), FUN = sum)
colnames(patterns)[ncol(patterns)] <- "n_genes"
write_tsv(patterns, file.path(OUTPUT, "stage11_4_descriptive_pattern_counts.tsv"))
write_tsv(annot, file.path(OUTPUT, "stage11_4_all_2523_gene_clusters.tsv"))

centroid <- do.call(rbind, lapply(sort(unique(labels)), function(c) {
  a <- delta[labels == c, , drop = FALSE]
  rr <- data.frame(cluster = c, n_genes = nrow(a), k_selected = k_final)
  for (j in seq_along(HOURS)) {
    rr[[paste0("median_VST_delta_", HOURS[j], "h")]] <- median(a[,j])
    rr[[paste0("Q25_VST_delta_", HOURS[j], "h")]] <- unname(quantile(a[,j],.25))
    rr[[paste0("Q75_VST_delta_", HOURS[j], "h")]] <- unname(quantile(a[,j],.75))
  }
  rr
}))
write_tsv(centroid, file.path(OUTPUT, "stage11_4_cluster_temporal_summary.tsv"))

TARGET <- c("CDC6", "MCM3", "E2F1", "CDKN1A", "CIDEC", "ACSL1", "ANGPTL4",
            "IGFBP3", "NR1D2", "C3", "MT2A")
target_rows <- annot[match(TARGET, annot$gene_name), , drop = FALSE]
stopifnot(nrow(target_rows) == 11L, all(target_rows$gene_name == TARGET))
write_tsv(target_rows, file.path(OUTPUT, "stage11_5_eleven_priority_genes.tsv"))

# Independent check against the bundled Python results. Differences in small
# groups may occur if tied distances are resolved differently in SciPy and R.
ref_file <- file.path(ROOT, "results", "stage11_4_all_2523_gene_clusters.tsv")
if (file.exists(ref_file)) {
  ref <- read_tsv(ref_file)
  old <- ref$cluster[match(annot$gene_id, ref$gene_id)]
  match_fraction <- mean(old == labels)
  message("Agreement with bundled independent clusters: ",
          round(100 * match_fraction, 2), "%")
  write_tsv(data.frame(k_selected = k_final, agreement_fraction = match_fraction),
            file.path(OUTPUT, "stage11_4_python_R_cluster_agreement.tsv"))
  if (match_fraction < .95) warning("Cross-language cluster disagreement >5%: inspect ties and sample order")
}

# Plot 1: signed VST effect heatmap, all 2523 selected genes; warm palette.
heat <- delta
cap <- unname(quantile(abs(heat), .99))
breaks <- seq(-cap, cap, length.out = 202L)
warm <- grDevices::colorRampPalette(c("#766C67", "#D1C5BA", "#FAF7F2", "#DDAF9B", "#B26450"))(201L)
row_annotation <- data.frame(Cluster = factor(labels, levels = cluster_names))
rownames(row_annotation) <- rownames(heat)
annotation_colors <- list(Cluster = CLUSTER_COLORS[cluster_names])

heatmap_args <- list(mat = heat, color = warm, breaks = breaks,
  cluster_rows = hc, cutree_rows = k_final, cluster_cols = FALSE,
  annotation_row = row_annotation, annotation_colors = annotation_colors,
  show_rownames = FALSE, show_colnames = TRUE, labels_col = paste0(HOURS, " h"),
  fontsize_col = 11, border_color = NA, main = "GSE104714 | temporal response clusters",
  fontsize = 10, silent = TRUE)
p <- do.call(pheatmap::pheatmap, heatmap_args)
ggplot2::ggsave(file.path(FIG, "GSE104714_stage11_4_clustered_temporal_heatmap.pdf"),
               p$gtable, width = 9.5, height = 11.7, bg = "#FFFCF9")
ggplot2::ggsave(file.path(FIG, "GSE104714_stage11_4_clustered_temporal_heatmap.png"),
               p$gtable, width = 9.5, height = 11.7, dpi = 240, bg = "#FFFCF9")

# Plot 2: cluster median + IQR; descriptive dispersion across genes (not CI).
profile <- do.call(rbind, lapply(cluster_names, function(c) {
  a <- delta[labels == c, , drop = FALSE]
  data.frame(cluster = c, hour = HOURS,
             median = apply(a, 2L, median),
             q25 = apply(a, 2L, quantile, probs = .25),
             q75 = apply(a, 2L, quantile, probs = .75),
             n_genes = nrow(a))
}))
profile$cluster <- factor(profile$cluster, levels = cluster_names)
g <- ggplot2::ggplot(profile, ggplot2::aes(x = hour, y = median, color = cluster, fill = cluster)) +
  ggplot2::geom_hline(yintercept = 0, color = "#B9ACA4", linetype = "dashed") +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = q25, ymax = q75), alpha = .17, color = NA) +
  ggplot2::geom_line(linewidth = .85) + ggplot2::geom_point(size = 1.9) +
  ggplot2::facet_wrap(~cluster, nrow = 1) +
  ggplot2::scale_x_continuous(breaks = HOURS) +
  ggplot2::scale_color_manual(values = CLUSTER_COLORS) +
  ggplot2::scale_fill_manual(values = CLUSTER_COLORS) +
  ggplot2::labs(title = "Temporal response within data-derived clusters",
                subtitle = "Median signed VST contrast; shaded band = across-gene IQR",
                x = "Hours after treatment", y = "DEX − EtOH (VST units)") +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(legend.position = "none", plot.background = ggplot2::element_rect(fill = "#FFFCF9",color = NA),
       panel.background = ggplot2::element_rect(fill = "#FFFCF9",color = NA),
       strip.text = ggplot2::element_text(face = "bold"),
       panel.grid.minor = ggplot2::element_blank())
ggplot2::ggsave(file.path(FIG, "GSE104714_stage11_4_cluster_median_profiles.pdf"),g,width=12.5,height=4.6)
ggplot2::ggsave(file.path(FIG, "GSE104714_stage11_4_cluster_median_profiles.png"),g,width=12.5,height=4.6,dpi=240)

# Plot 3: eleven candidate genes, two pages, all individual replicate values.
long <- do.call(rbind, lapply(TARGET, function(gene) {
  id <- pr$gene_id[match(gene, pr$gene_name)]
  row <- mat[id, ]
  data.frame(gene = gene, sample = names(row), vst = as.numeric(row),
             stringsAsFactors = FALSE)
}))
map <- metadata[,c("sample_title", "treatment", "time_hours", "replicate")]
long <- merge(long, map, by.x = "sample", by.y = "sample_title", sort = FALSE)
stopifnot(nrow(long) == 11L*24L)
long$hour <- as.integer(long$time_hours)
long$treatment <- factor(long$treatment, levels = c("EtOH", "DEX"))
long$replicate <- factor(long$replicate)
mean_rows <- aggregate(vst ~ gene + treatment + hour, data = long, FUN = mean)
write_tsv(long[order(match(long$gene,TARGET),long$treatment,long$hour,long$replicate),],
          file.path(OUTPUT, "stage11_5_eleven_genes_individual_VST_samples.tsv"))

for (page in 1:2) {
  subset <- if (page == 1L) TARGET[1:6] else TARGET[7:11]
  vals <- long[long$gene %in% subset, ,drop=FALSE]
  means <- mean_rows[mean_rows$gene %in% subset, ,drop=FALSE]
  vals$gene <- factor(vals$gene,levels=subset)
  means$gene <- factor(means$gene,levels=subset)
  gp <- ggplot2::ggplot(vals, ggplot2::aes(x = hour, y = vst, color = treatment)) +
    ggplot2::geom_line(data = means, ggplot2::aes(group = treatment), linewidth = .72) +
    ggplot2::geom_point(ggplot2::aes(shape=replicate), size = 1.6, alpha = .85,
                         position=ggplot2::position_dodge(width=.23)) +
    ggplot2::facet_wrap(~gene,ncol=3,scales="free_y") +
    ggplot2::scale_x_continuous(breaks = HOURS) +
    ggplot2::scale_color_manual(values = COLS, labels=c("Vehicle (EtOH)", "Dexamethasone")) +
    ggplot2::scale_shape_manual(values=c("1"=16,"2"=17)) +
    ggplot2::labs(title = "Selected genes | observed transcriptome response",
                  subtitle = "VST expression of each replicate; lines link condition means, not matched donors",
                  x = "Hours after treatment", y = "VST expression", color = "Treatment",shape="Replicate") +
    ggplot2::theme_minimal(base_size=12) +
    ggplot2::theme(plot.background=ggplot2::element_rect(fill="#FFFCF9",color=NA),
                   panel.background=ggplot2::element_rect(fill="#FFFCF9",color=NA),
                   strip.background=ggplot2::element_rect(fill="#F5EFE8",color=NA),
                   strip.text=ggplot2::element_text(face="bold"),
                   panel.grid.minor=ggplot2::element_blank(),legend.position="bottom")
  ggplot2::ggsave(file.path(FIG,sprintf("GSE104714_stage11_5_eleven_genes_page%d.pdf",page)),
                  gp,width=13,height=8.5)
  ggplot2::ggsave(file.path(FIG,sprintf("GSE104714_stage11_5_eleven_genes_page%d.png",page)),
                  gp,width=13,height=8.5,dpi=240)
}

capture.output(sessionInfo(), file = file.path(OUTPUT, "stage11_R_sessionInfo.txt"))
writeLines(c(
  "STAGE11_4_11_5_EXPLORATORY_COMPLETE",
  paste("Input genes:", nrow(pr)),paste("Samples:", nrow(metadata)),
  paste("Silhouette-selected k:", k_final),
  paste("Cluster sizes:", paste(paste0(cluster_names,"=",vapply(cluster_names,function(c)sum(labels==c),numeric(1))),collapse=", ")),
  "No new DE p-values were computed; counts originate from transcript-alignment idxstats."
), con=file.path(OUTPUT, "STAGE11_4_11_5_STATUS.txt"))
message("Stage 11.4–11.5 complete. Selected k=",k_final,"; outputs: ",OUTPUT)

`

---

### 2.3 Functional Over-Representation Analysis (GO BP & Reactome)
**Script:** scripts/part_b_transcriptomics/09_02_GO_Reactome_recount3.R

`R
# FINAL functional enrichment: recount3 DESeq2 log2FC groups, GO BP and Reactome.
# This MUST be run locally in RStudio; old idxstats-based GO is not reused.
# RStudio: setwd('.../DIPLOMA_FINAL_PRACTICAL_2026-11-06'); source('scripts/02_GO_Reactome_recount3.R')
options(stringsAsFactors=FALSE)
root <- normalizePath(getwd(),winslash='/',mustWork=TRUE)
p1 <- file.path(root,'tables/B_log2FC_temporal_clusters_RECOUNT3.tsv.gz')
p2 <- file.path(root,'tables/B_gene_level_full_25074_times_LRT.tsv.gz')
stopifnot(file.exists(p1),file.exists(p2))
if (!requireNamespace('BiocManager',quietly=TRUE)) install.packages('BiocManager')
needed <- c('AnnotationDbi','org.Hs.eg.db','clusterProfiler','ReactomePA')
missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) BiocManager::install(missing,ask=FALSE,update=FALSE)
cl <- read.delim(gzfile(p1),check.names=FALSE)
bg <- read.delim(gzfile(p2),check.names=FALSE)
stopifnot(nrow(bg)==25074,length(unique(bg$gene_id))==25074)
stripver <- function(x) sub('\\.[0-9]+$','',x)
bg$ens <- stripver(bg$gene_id)
cl$ens <- stripver(cl$gene_id)
# Do not arbitrarily select among one-to-many and many-to-one mapping records.
map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db,
         keys=unique(bg$ens),columns='ENTREZID',keytype='ENSEMBL'))
map <- unique(map[!is.na(map$ENTREZID) & !is.na(map$ENSEMBL),c('ENSEMBL','ENTREZID')])
map <- map[!duplicated(map$ENSEMBL) & !duplicated(map$ENSEMBL,fromLast=TRUE),]
map <- map[!duplicated(map$ENTREZID) & !duplicated(map$ENTREZID,fromLast=TRUE),]
stopifnot(nrow(map)>5000)
out <- file.path(root,'tables/GO_Reactome_RECOUNT3')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.table(map,file.path(out,'unique_ENSEMBL_to_ENTREZ.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
ens2entrez <- setNames(as.character(map$ENTREZID),map$ENSEMBL)
bguniv <- unname(ens2entrez[intersect(bg$ens,names(ens2entrez))])
bguniv <- unique(bguniv[!is.na(bguniv)])
sets <- list(LRT_FDR05=bg$ens[!is.na(bg$LRT_FDR)&bg$LRT_FDR<0.05],
             Time_priority=bg$ens[!is.na(bg$priority_any) & tolower(trimws(as.character(bg$priority_any))) %in% c('true','1')])
for(cn in c('Lower','ModerateHigher','StrongHigher')) {
  sets[[paste0('Cluster_',cn)]] <- cl$ens[cl$profile_cluster==cn]
}
summary_rows <- list()
for(nm in names(sets)) {
  ids <- unique(unname(ens2entrez[intersect(sets[[nm]],names(ens2entrez))]))
  ids <- ids[!is.na(ids)]
  stopifnot(length(ids)>15)
  ego <- suppressMessages(clusterProfiler::enrichGO(
     gene=ids,OrgDb=org.Hs.eg.db::org.Hs.eg.db,keyType='ENTREZID',
     ont='BP',universe=bguniv,pAdjustMethod='BH',pvalueCutoff=1,
     qvalueCutoff=1,minGSSize=10,maxGSSize=500,readable=FALSE))
  ere <- suppressMessages(ReactomePA::enrichPathway(
     gene=ids,organism='human',universe=bguniv,pAdjustMethod='BH',
     pvalueCutoff=1,qvalueCutoff=1,minGSSize=10,maxGSSize=500,readable=FALSE))
  to_df <- function(obj) if (is.null(obj)) data.frame() else as.data.frame(obj)
  a <- to_df(ego); b <- to_df(ere)
  write.table(a,file.path(out,paste0(nm,'_GO_BP_all.tsv')),sep='\t',row.names=FALSE,quote=FALSE,na='')
  write.table(b,file.path(out,paste0(nm,'_Reactome_all.tsv')),sep='\t',row.names=FALSE,quote=FALSE,na='')
  a05 <- if ('p.adjust' %in% names(a)) a[!is.na(a$p.adjust)&a$p.adjust<0.05,,drop=FALSE] else a
  b05 <- if ('p.adjust' %in% names(b)) b[!is.na(b$p.adjust)&b$p.adjust<0.05,,drop=FALSE] else b
  write.table(a05,file.path(out,paste0(nm,'_GO_BP_FDR05.tsv')),sep='\t',row.names=FALSE,quote=FALSE,na='')
  write.table(b05,file.path(out,paste0(nm,'_Reactome_FDR05.tsv')),sep='\t',row.names=FALSE,quote=FALSE,na='')
  summary_rows[[length(summary_rows)+1L]] <- data.frame(set=nm,input_genes=length(sets[[nm]]),
        mapped_ENTREZ=length(ids),GO_BP_FDR05=nrow(a05),Reactome_FDR05=nrow(b05))
  cat('DONE:',nm,'GO:',nrow(a05),'Reactome:',nrow(b05),'\n')
}
write.table(do.call(rbind,summary_rows),file.path(out,'GO_Reactome_RNAseq_final_summary.tsv'),
            sep='\t',row.names=FALSE,quote=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo_GO_Reactome.txt'))
cat('FINAL_GO_REACTOME_RECOUNT3_COMPLETED |',out,'\n')

`
