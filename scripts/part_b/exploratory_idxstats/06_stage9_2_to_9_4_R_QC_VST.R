#!/usr/bin/env Rscript
# GSE104714 | Part B, stages 9.2–9.4
# Descriptive QC on transcript-derived gene alignment totals.
# NO differential expression tests, NO batch correction, NO automatic sample exclusion.
# Tested input layout: diploma/program 2/PART_B_RNASEQ/STAGE8_DATA_AUDIT/...
# Packages: DESeq2, ggplot2, pheatmap (see README_UA.md).

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
root_arg <- grep('^--root=', args, value = TRUE)
if (length(root_arg) > 1L) stop('Provide at most one --root=... argument')
root <- if (length(root_arg)) sub('^--root=', '', root_arg[1L]) else
  Sys.getenv('DIPLOMA_PROGRAM_ROOT', unset = getwd())
root <- normalizePath(root, mustWork = TRUE)

need <- c('DESeq2', 'ggplot2', 'pheatmap')
missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop('Missing R packages: ', paste(missing, collapse = ', '), '\n',
       'In RStudio: install.packages(c("ggplot2", "pheatmap")); ',
       'if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager"); ',
       'BiocManager::install("DESeq2")')
}

out <- file.path(root, 'PART_B_RNASEQ', 'STAGE9', 'STAGE9_2_9_4_R_QC')
fig <- file.path(out, 'figures')
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

locate <- function(name, folders) {
  candidates <- file.path(folders, name)
  found <- candidates[file.exists(candidates)]
  if (!length(found)) {
    stop('Missing input: ', name, '\nSearched:\n',
         paste(candidates, collapse = '\n'), '\nSee README_UA.md')
  }
  # Paths are prioritized. Do not recursively select random similarly named files.
  normalizePath(found[1L], mustWork = TRUE)
}

stage8 <- file.path(root, 'PART_B_RNASEQ', 'STAGE8_DATA_AUDIT')
counts_path <- locate('stage8_3_gene_counts_from_transcripts.tsv.gz',
                      c(file.path(stage8, 'gene_mapping'), root))
meta_path <- locate('stage8_expected_sample_metadata.tsv',
                    c(file.path(stage8, 'reports'), file.path(stage8, 'gene_mapping'), root))

cat('[9.2] Reading input matrices ...\n')
counts_df <- utils::read.delim(gzfile(counts_path, open = 'rt'),
                               check.names = FALSE, row.names = 1,
                               quote = '', comment.char = '')
counts <- as.matrix(counts_df)
rm(counts_df)
metadata <- utils::read.delim(meta_path, check.names = FALSE)
required_meta <- c('sample_title', 'geo_accession', 'treatment', 'time_hours', 'replicate')
if (!all(required_meta %in% names(metadata))) stop('Unexpected metadata columns')
if (nrow(metadata) != 24L || nrow(counts) != 34608L || ncol(counts) != 24L)
  stop('Input dimensions differ from the audited 34,608 genes x 24 samples')
if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0) ||
    any(counts != round(counts))) stop('Counts must be nonnegative finite integers')
if (anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts)))
  stop('Duplicate gene or sample identifiers')
if (anyDuplicated(metadata$sample_title) ||
    !setequal(colnames(counts), metadata$sample_title))
  stop('Sample names in metadata and count matrix do not agree')
counts <- counts[, metadata$sample_title, drop = FALSE]
storage.mode(counts) <- 'integer'
metadata$treatment <- factor(metadata$treatment, levels = c('EtOH', 'DEX'))
metadata$time_hours <- as.integer(metadata$time_hours)
metadata$replicate <- as.integer(metadata$replicate)
if (anyNA(metadata$treatment) || !setequal(metadata$time_hours, c(1L,3L,5L,7L,9L,11L)) ||
    anyNA(metadata$replicate)) stop('Unexpected sample conditions')
expected_groups <- table(metadata$treatment,
                         factor(metadata$time_hours, levels=c(1,3,5,7,9,11)))
if (!all(expected_groups == 2L)) stop('Expected two libraries per treatment/time cell')
metadata$time <- factor(paste0(metadata$time_hours, ' h'),
                        levels = paste0(c(1,3,5,7,9,11), ' h'))
rownames(metadata) <- metadata$sample_title

library_counts <- colSums(counts)
if (any(library_counts <= 0)) stop('Zero total count in one or more samples')
total <- sum(library_counts)
if (total != 244486533) stop('Sum of counts differs from Stage 8.3 audit')
all_zero <- rowSums(counts) == 0L
cpm <- sweep(counts, 2L, library_counts / 1e6, '/')
qc_keep <- rowSums(cpm >= 1) >= 2L
if (sum(all_zero) != 6804L || sum(qc_keep) != 15921L) {
  stop('Low-expression QC gene counts do not match the audited 9.1 inputs; review inputs')
}
cat('Input verified: 34,608 genes, 24 samples; 15,921 QC genes.\n')

# Full raw count matrix is used for size factors. The CPM criterion is ONLY a
# visualization filter, not an approved differential-expression filter.
cat('[9.3] Estimating size factors (poscounts) and VST ...\n')
dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts,
                                     colData = metadata,
                                     design = ~ 1)
# 'poscounts' handles many all-zero/partly-zero rows in this dataset.
dds <- DESeq2::estimateSizeFactors(dds, type = 'poscounts')
sf <- DESeq2::sizeFactors(dds)
if (any(!is.finite(sf)) || any(sf <= 0)) stop('Invalid size factors')
norm <- DESeq2::counts(dds, normalized = TRUE)
if (anyNA(norm) || any(!is.finite(norm)) || any(norm < 0))
  stop('Invalid normalized matrix')

# Sample QC: blind=TRUE, deliberately not claiming a treatment/time DE model.
# If the parametric mean-dispersion fit fails, document the local fallback.
fit_used <- 'parametric'
dds_qc <- dds[qc_keep, ]
vsd <- tryCatch(DESeq2::vst(dds_qc, blind = TRUE, fitType = 'parametric'),
  error = function(e) {
    message('VST parametric fit failed: ', conditionMessage(e),
            '; attempting local fit for descriptive QC only.')
    fit_used <<- 'local (fallback)'
    DESeq2::vst(dds_qc, blind = TRUE, fitType = 'local')
  })
vmat <- SummarizedExperiment::assay(vsd)
if (!identical(colnames(vmat), colnames(counts)) ||
    nrow(vmat) != 15921L || any(!is.finite(vmat)))
  stop('Unexpected VST output matrix')

write_tsv <- function(tab, target, row_names = FALSE) {
  utils::write.table(tab, file = target, sep = '\t', quote = FALSE,
                     row.names = row_names, col.names = TRUE, na = 'NA')
}
write_matrix_gz <- function(mat, path) {
  con <- gzfile(path, open = 'wt')
  on.exit(close(con), add = TRUE)
  tab <- data.frame(gene_id = rownames(mat), mat, check.names = FALSE)
  utils::write.table(tab, con, sep = '\t', row.names = FALSE,
                     col.names = TRUE, quote = FALSE, na = 'NA')
}
write_matrix_gz(norm, file.path(out, 'stage9_3_sizefactor_normalized_gene_counts.tsv.gz'))
write_matrix_gz(vmat, file.path(out, 'stage9_3_VST_15921_QC_genes.tsv.gz'))
saveRDS(vsd, file.path(out, 'stage9_3_vsd_QC_exploratory.rds'))
# Do not label the serialized dds as an approved inferential model.
saveRDS(dds, file.path(out, 'stage9_3_dds_sizefactors_only_NO_DE.rds'))

sample_table <- metadata[, c('geo_accession','sample_title','treatment','time_hours','replicate'), drop = FALSE]
sample_table$library_alignment_count_total <- as.numeric(library_counts)
sample_table$detected_genes_count_positive <- colSums(counts > 0)
sample_table$DESeq2_size_factor_poscounts <- unname(sf)
sample_table$normalized_count_sum <- unname(colSums(norm))

# PCA consistent with the DESeq2 vignette: top variable VST genes, centered
# without per-gene standardization (no artificially unit-variance scaled genes).
cat('[9.4] PCA, correlations, hierarchical sample clustering ...\n')
ntop <- 1000L
rv <- apply(vmat, 1L, stats::var)
ranked <- order(-rv, rownames(vmat))
top_ids <- rownames(vmat)[ranked[seq_len(ntop)]]
vtop <- vmat[top_ids, , drop = FALSE]
pc <- stats::prcomp(t(vtop), center = TRUE, scale. = FALSE)
var_fraction <- pc$sdev^2 / sum(pc$sdev^2)
sample_table$PC1_VST <- pc$x[,1L]
sample_table$PC2_VST <- pc$x[,2L]

# Use all 15,921 QC genes in sample distances as recommended by DESeq2 vignette.
sample_dist <- stats::dist(t(vmat), method = 'euclidean')
distmat <- as.matrix(sample_dist)
hc <- stats::hclust(sample_dist, method = 'complete')
cor_mat <- stats::cor(vtop, method = 'pearson')

rep_cor <- numeric(nrow(metadata))
for (tr in levels(metadata$treatment)) {
  for (h in c(1L,3L,5L,7L,9L,11L)) {
    ids <- which(metadata$treatment == tr & metadata$time_hours == h)
    if (length(ids) != 2L) stop('Unexpected replicate pair')
    rep_cor[ids] <- cor_mat[ids[1L], ids[2L]]
  }
}
sample_table$replicate_pair_Pearson_top1000_VST <- rep_cor
# Robust screening for review; never interpret as confirmed contamination/batch.
log_lib <- log2(library_counts)
med <- stats::median(log_lib)
mad_val <- stats::mad(log_lib, constant = 1.4826)
robust_z <- if (mad_val > 0) (log_lib - med) / mad_val else rep(NA_real_, 24L)
sample_table$library_size_robust_z <- unname(robust_z)
sample_table$review_flag_descriptive <- ifelse(
  (is.finite(robust_z) & abs(robust_z) > 3.5) | rep_cor < 0.95,
  'REVIEW', 'NO_AUTOMATIC_EXCLUSION')
write_tsv(sample_table,
          file.path(out, 'stage9_2_to_9_4_sample_QC_metrics.tsv'))
write_tsv(data.frame(sample_title = rownames(pc$x), PC1 = pc$x[,1], PC2 = pc$x[,2],
                     treatment = as.character(metadata$treatment), time_hours = metadata$time_hours),
          file.path(out, 'stage9_4_PCA_coordinates_VST.tsv'))
write_tsv(data.frame(sample_title = names(sf), size_factor = as.numeric(sf)),
          file.path(out, 'stage9_3_size_factors.tsv'))
write_tsv(data.frame(sample_title = rownames(distmat), distmat, check.names = FALSE),
          file.path(out, 'stage9_4_sample_distances_VST.tsv'))
write_tsv(data.frame(sample_title = rownames(cor_mat), cor_mat, check.names = FALSE),
          file.path(out, 'stage9_4_sample_correlations_top1000_VST.tsv'))
write_tsv(data.frame(sample_title = metadata$sample_title[hc$order],
                     hclust_order = seq_along(hc$order)),
          file.path(out, 'stage9_4_dendrogram_leaf_order.tsv'))

# Publication-style figures: restrained nude/taupe palette, explicit scales,
# no trajectory lines, color-independent time shapes.
colors <- c('EtOH'='#93887F', 'DEX'='#A65C49')
ink <- '#302B28'
muted <- '#71655C'
light_grid <- '#ECE5E0'
base_theme <- function() {
  ggplot2::theme_classic(base_size = 11, base_family = 'sans') +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = 'bold', color=ink, size = 13),
      plot.subtitle = ggplot2::element_text(color=muted, size=9.5, margin=ggplot2::margin(b=12)),
      plot.caption = ggplot2::element_text(color=muted, size=8, hjust=0),
      axis.text = ggplot2::element_text(color=ink),
      axis.title = ggplot2::element_text(color=ink),
      axis.line = ggplot2::element_line(color='#AFA39A', linewidth=.32),
      panel.grid.major = ggplot2::element_line(color=light_grid, linewidth=.25),
      legend.position = 'right', legend.title=ggplot2::element_text(size=9),
      legend.text=ggplot2::element_text(size=9),
      plot.margin=ggplot2::margin(12, 15, 12, 12))
}
save_gg <- function(plot, filename, width, height) {
  ggplot2::ggsave(file.path(fig, paste0(filename, '.png')), plot=plot,
                  width=width, height=height, units='in', dpi=320, bg='white')
  ggplot2::ggsave(file.path(fig, paste0(filename, '.pdf')), plot=plot,
                  width=width, height=height, units='in', device='pdf', bg='white')
  if (isTRUE(capabilities('cairo'))) {
    tryCatch({
      grDevices::svg(file.path(fig, paste0(filename, '.svg')), width=width, height=height)
      print(plot)
      grDevices::dev.off()
    }, error=function(e) {message('Optional SVG unavailable: ', conditionMessage(e))})
  }
}

pca_df <- data.frame(PC1 = unname(pc$x[,1]), PC2 = unname(pc$x[,2]),
                     treatment = metadata$treatment, time = metadata$time,
                     sample_title = metadata$sample_title)
pca_plot <- ggplot2::ggplot(pca_df,
             ggplot2::aes(x=PC1, y=PC2, colour=treatment, shape=time)) +
  ggplot2::geom_point(size=3.4, stroke=.6, alpha=.94) +
  ggplot2::scale_color_manual(values=colors, labels=c('Vehicle (EtOH)','Dexamethasone')) +
  ggplot2::scale_shape_manual(values=c('1 h'=16,'3 h'=17,'5 h'=15,
                                      '7 h'=18,'9 h'=8,'11 h'=3)) +
  ggplot2::labs(title='GSE104714 | sample PCA',
    subtitle='A549 · VST (blind) · 1,000 most variable genes · n = 24',
    x=sprintf('PC1 (%.1f%% of variance)', 100*var_fraction[1L]),
    y=sprintf('PC2 (%.1f%% of variance)', 100*var_fraction[2L]),
    colour='Treatment', shape='Exposure time',
    caption='Each point is one library. No temporal trajectories or donor pairing are assumed.\nExploratory QC on GEO transcript-derived counts.') +
  ggplot2::coord_equal() + base_theme()
save_gg(pca_plot, 'GSE104714_VST_PCA_24samples', 8.8, 6.0)

# Boxplots built from exact per-sample percentiles of 15,921 expressed QC genes.
# Whiskers are empirical 5th/95th percentiles, not Tukey 1.5×IQR whiskers.
qfive <- function(x) unname(stats::quantile(x,c(.05,.25,.5,.75,.95),names=FALSE))
distrows <- vector('list', 48L)
for (j in seq_len(24L)) {
  a <- qfive(log2(as.numeric(counts[qc_keep,j])+1))
  b <- qfive(log2(as.numeric(norm[qc_keep,j])+1))
  for (k in 1:2) {
    vals <- if (k==1) a else b
    distrows[[(j-1L)*2L+k]] <- data.frame(sample_title=metadata$sample_title[j],
      treatment=metadata$treatment[j], stage=if (k==1) 'Raw alignment counts' else 'Size-factor normalized',
      low=vals[1L], q25=vals[2L], median=vals[3L], q75=vals[4L], high=vals[5L])
  }
}
distframe <- do.call(rbind, distrows)
distframe$sample_title <- factor(distframe$sample_title,
                                  levels=metadata$sample_title)
distframe$stage <- factor(distframe$stage,
                          levels=c('Raw alignment counts','Size-factor normalized'))
distrib <- ggplot2::ggplot(distframe, ggplot2::aes(x=sample_title, ymin=low,
              lower=q25, middle=median, upper=q75, ymax=high, fill=treatment)) +
  ggplot2::geom_boxplot(stat='identity', width=.72, alpha=.85, color=ink, linewidth=.22) +
  ggplot2::facet_wrap(~stage, ncol=1, scales='fixed') +
  ggplot2::scale_fill_manual(values=colors, labels=c('Vehicle (EtOH)','Dexamethasone')) +
  ggplot2::labs(title='GSE104714 | expression distributions',
    subtitle='15,921 QC genes · empirical 5–95% whiskers and interquartile ranges',
    x=NULL, y='log2(count + 1)', fill='Treatment',
    caption='Descriptive diagnostic only. DESeq2 normalization does not validate underlying read assignment.') +
  base_theme() + ggplot2::theme(
    axis.text.x=ggplot2::element_text(angle=65, hjust=1, vjust=1, size=7.3),
    strip.background=ggplot2::element_rect(fill='#F6F0EB',color=NA),
    strip.text=ggplot2::element_text(face='bold', color=ink),
    panel.spacing=grid::unit(.25,'in'))
save_gg(distrib, 'GSE104714_count_distributions_before_after', 13.0, 8.1)

# Plot true hierarchical sample-distance heatmap, clustered according to the
# exact same Euclidean sample distance matrix. Do NOT force treatment blocks.
ann <- data.frame(Treatment=metadata$treatment, Time=metadata$time)
rownames(ann) <- metadata$sample_title
short_labels <- sprintf('%s %02dh-%s',as.character(metadata$treatment),
                        metadata$time_hours, metadata$replicate)
ann_colors <- list(Treatment=colors,
  Time=c('1 h'='#EAD8CA','3 h'='#DDBCA9','5 h'='#CF9D85',
         '7 h'='#BC8069','9 h'='#9B6352','11 h'='#784C44'))
heat <- pheatmap::pheatmap(distmat,
  cluster_rows=hc, cluster_cols=hc,
  labels_row=short_labels, labels_col=short_labels,
  annotation_row=ann, annotation_col=ann,
  annotation_colors=ann_colors,
  color=colorRampPalette(c('#FFFDFC','#F1E4DB','#D2AE98','#8F6254'))(101),
  border_color=NA, fontsize=8, fontsize_row=7.1, fontsize_col=7.1,
  angle_col=45, cellwidth=15.5, cellheight=15.5,
  main='GSE104714 | VST sample-to-sample distances',
  legend=TRUE, silent=TRUE)
save_heat <- function(filename, device) {
  if (device=='png') grDevices::png(filename, width=3300,height=3000,res=300,bg='white')
  else if (device=='pdf') grDevices::pdf(filename,width=11,height=10, bg='white',useDingbats=FALSE)
  else stop('Unsupported device')
  grid::grid.newpage()
  grid::grid.draw(heat$gtable)
  grDevices::dev.off()
}
save_heat(file.path(fig,'GSE104714_VST_sample_distance_heatmap.png'),'png')
save_heat(file.path(fig,'GSE104714_VST_sample_distance_heatmap.pdf'),'pdf')
if (isTRUE(capabilities('cairo'))) tryCatch({
  grDevices::svg(file.path(fig,'GSE104714_VST_sample_distance_heatmap.svg'),width=11,height=10)
  grid::grid.newpage(); grid::grid.draw(heat$gtable); grDevices::dev.off()
},error=function(e) message('Optional heatmap SVG unavailable: ', conditionMessage(e)))

report <- c(
  '# GSE104714 | Part B, stage 9: QC report', '',
  'Status: EXPLORATORY_QC_ONLY; NO_DESEQ2_DIFFERENTIAL_TEST_APPROVAL.', '',
  '## Inputs',
  sprintf('- Counts: %s', counts_path),
  sprintf('- Metadata: %s', meta_path),
  '- Transcript mapping: GENCODE v19; original GEO quantification is samtools idxstats.',
  sprintf('- Gene matrix: %d genes x %d samples', nrow(counts), ncol(counts)),
  sprintf('- Total reported transcript alignments: %d', total),
  sprintf('- All-zero genes: %d', sum(all_zero)),
  sprintf('- CPM >=1 in >=2 libraries (descriptive filter): %d', sum(qc_keep)), '',
  '## Descriptive normalization and transformations',
  '- Size factors estimated with DESeq2, method=poscounts, using the full gene count matrix.',
  sprintf('- VST: blind=TRUE, fitted trend=%s; %d QC genes.', fit_used, nrow(vmat)),
  '- VST and normalized counts were produced for QC, not approved as formal likelihood-based DE input.',
  sprintf('- VST PCA: %d most variable genes; PC1 %.2f%%, PC2 %.2f%%.',
          ntop,100*var_fraction[1],100*var_fraction[2]),
  sprintf('- VST replicate-pair Pearson correlation (top %d): %.4f–%.4f.',
          ntop, min(rep_cor), max(rep_cor)),
  sprintf('- Descriptive review flags: %d; no samples removed.',
          sum(sample_table$review_flag_descriptive=='REVIEW')), '',
  '## Interpretation and limitations',
  '- PCA points represent independent sample libraries; lines are intentionally omitted.',
  '- Heatmap and dendrogram use unsupervised Euclidean distances on all expressed QC genes.',
  '- No batch metadata are available. Do not interpret PCA as evidence of a known batch or apply blind batch correction.',
  '- No matched-donor design is inferred from replicate labels.',
  '- These are alignment counts from samtools idxstats on transcripts. Summation to genes may overcount ambiguous/multimapped alignments.',
  '- Neither size factors nor VST validate read/fragment assignment. No DESeq(), results(), p-values, or FDR are computed.',
  '- For publishable gene-level differential expression, revisit raw SRA FASTQ quantification with validated gene-level counting or transcript abundance estimation.', '',
  '## Output',
  '- stages 9.2–9.4 tables, normalized matrix, VST matrix, sessionInfo, and figure files.'
)
writeLines(report, file.path(out,'STAGE9_QC_REPORT.md'), useBytes=TRUE)
capture.output(sessionInfo(), file=file.path(out,'R_sessionInfo.txt'))
summary <- data.frame(
  metric = c('status','samples','genes_input','genes_all_zero','genes_qc_filtered',
             'pca_top_genes','PC1_variance_fraction','PC2_variance_fraction',
             'min_replicate_correlation','max_replicate_correlation',
             'normalization','VST_blind','VST_fit','DE_test_run','n_samples_excluded'),
  value = c('EXPLORATORY_QC_ONLY_NO_DE_TEST_APPROVAL', 24, nrow(counts),sum(all_zero),
            sum(qc_keep),ntop,sprintf('%.12g',var_fraction[1]),
            sprintf('%.12g',var_fraction[2]),sprintf('%.12g',min(rep_cor)),
            sprintf('%.12g',max(rep_cor)), 'DESeq2_poscounts','TRUE',fit_used,'FALSE','0'))
write_tsv(summary, file.path(out,'STAGE9_SUMMARY.tsv'))
cat('Stage 9 QC complete (exploratory only):\n',
    '  VST PCA: PC1=',round(var_fraction[1]*100,2),'%, PC2=',
    round(var_fraction[2]*100,2),'%\n',
    '  Replicate Pearson r:',sprintf('%.4f–%.4f',min(rep_cor),max(rep_cor)),'\n',
    '  Results: ', out,'\n',sep='')
