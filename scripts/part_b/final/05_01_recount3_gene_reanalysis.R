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

# Project root from DIPLOMA_ROOT; defaults to current working directory.
work <- Sys.getenv("DIPLOMA_ROOT", unset = getwd())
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
