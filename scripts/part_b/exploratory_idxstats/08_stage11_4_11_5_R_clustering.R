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
