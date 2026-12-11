#!/usr/bin/env Rscript
# GSE104714 | Part B | Stage 10.2–10.4 | exploratory only
# Six DEX versus EtOH contrasts and a time-by-treatment interaction test.
# NOTE: GEO reports transcript-alignment counts from samtools idxstats, summed here
# to genes. This does NOT establish valid read/fragment assignment for DESeq2.
# Consequently all p-values / FDR are CONDITIONAL, exploratory model outputs.
# No sample exclusion, no batch correction, no claim of validated inference.

options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
root_flag <- grep('^--root=', args, value = TRUE)
if (length(root_flag) > 1L) stop('Specify at most one --root=...')
root <- if (length(root_flag)) sub('^--root=', '', root_flag) else
  Sys.getenv('DIPLOMA_PROGRAM_ROOT', unset = getwd())
root <- normalizePath(root, mustWork = TRUE)

for (pkg in c('DESeq2', 'ggplot2')) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop('Missing R package: ', pkg, '. See README_UA.md')
}

stage8 <- file.path(root, 'PART_B_RNASEQ', 'STAGE8_DATA_AUDIT')
stage9 <- file.path(root, 'PART_B_RNASEQ', 'STAGE9', 'STAGE9_2_9_4_R_QC')
out <- file.path(root, 'PART_B_RNASEQ', 'STAGE10', 'STAGE10_EXPLORATORY_DE')
fig <- file.path(out, 'figures', 'volcano')
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

locate <- function(fname, directories) {
  files <- file.path(directories, fname)
  found <- files[file.exists(files)]
  if (!length(found)) stop('Missing input ', fname, '\nSearched:\n',
                           paste(files, collapse = '\n'))
  normalizePath(found[1L], mustWork = TRUE)
}
write_tsv <- function(df, path) {
  utils::write.table(df, path, sep = '\t', row.names = FALSE,
                     col.names = TRUE, quote = FALSE, na = 'NA')
}

counts_path <- locate('stage8_3_gene_counts_from_transcripts.tsv.gz',
                      c(file.path(stage8, 'gene_mapping'), root))
meta_path <- locate('stage8_expected_sample_metadata.tsv',
                    c(file.path(stage8, 'reports'), root))
sf_path <- locate('stage9_3_size_factors.tsv', c(stage9, root))
annotation_path <- locate('stage8_3_gene_annotation.tsv',
                          c(file.path(stage8, 'gene_mapping'), root))

cat('[10.1] Auditing gene matrix, design, and frozen QC size factors ...\n')
raw_df <- utils::read.delim(gzfile(counts_path, open='rt'),
                            row.names=1, check.names=FALSE,
                            quote='', comment.char='')
counts <- as.matrix(raw_df)
rm(raw_df)
meta <- utils::read.delim(meta_path, check.names=FALSE)
sf_tab <- utils::read.delim(sf_path, check.names=FALSE)
anno <- utils::read.delim(annotation_path, check.names=FALSE)

required <- c('sample_title', 'geo_accession', 'treatment', 'time_hours', 'replicate')
if (!all(required %in% names(meta))) stop('Metadata columns missing')
if (!all(c('sample_title', 'size_factor') %in% names(sf_tab)))
  stop('Stage 9 size-factor table schema mismatch')
if (!all(c('gene_id','gene_name') %in% names(anno)))
  stop('Stage 8 gene annotation table schema mismatch')
if (nrow(counts) != 34608L || ncol(counts) != 24L || nrow(meta) != 24L)
  stop('Expected 34608 genes x 24 libraries')
if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0) ||
    any(counts != round(counts))) stop('Counts must be nonnegative integers')
if (anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts)) ||
    anyDuplicated(meta$sample_title) ||
    !setequal(colnames(counts), meta$sample_title))
  stop('Duplicated / mismatched gene or sample identities')
counts <- counts[, meta$sample_title, drop=FALSE]
storage.mode(counts) <- 'integer'
if (sum(counts) != 244486533) stop('Counts do not match 8.3 audit')
if (sum(rowSums(counts)==0) != 6804L) stop('All-zero genes differ from 8.4 audit')
if (nrow(anno)!=34608L || anyDuplicated(anno$gene_id) ||
    !setequal(anno$gene_id, rownames(counts))) stop('Annotation is incomplete')

times <- c(1L,3L,5L,7L,9L,11L)
meta$treatment <- factor(as.character(meta$treatment), levels=c('EtOH','DEX'))
meta$time_hours <- as.integer(meta$time_hours)
meta$replicate <- as.integer(meta$replicate)
if (anyNA(meta$treatment) || anyNA(meta$time_hours) ||
    !setequal(unique(meta$time_hours), times) ||
    anyNA(meta$replicate) ||
    !setequal(unique(meta$replicate), c(1L,2L)))
  stop('Unexpected treatment, time, or replicate levels')
meta$time <- factor(as.character(meta$time_hours), levels=as.character(times))
meta$group <- factor(paste0(meta$treatment, '_', meta$time_hours, 'h'),
   levels=as.vector(rbind(paste0('EtOH_',times,'h'), paste0('DEX_',times,'h'))))
if (any(table(meta$group)!=2L)) stop('Exactly two libraries per cell required')
rownames(meta) <- meta$sample_title
if (anyDuplicated(sf_tab$sample_title) ||
    !setequal(sf_tab$sample_title, colnames(counts)))
  stop('Stage 9 size factor sample mapping fails')
sf <- stats::setNames(as.numeric(sf_tab$size_factor), sf_tab$sample_title)
sf <- sf[colnames(counts)]
if (anyNA(sf) || any(!is.finite(sf)) || any(sf <= 0))
  stop('Invalid Stage 9 size factors')

full_model <- stats::model.matrix(~ time * treatment, data=meta)
reduced_model <- stats::model.matrix(~ time + treatment, data=meta)
group_model <- stats::model.matrix(~ group, data=meta)
if (qr(full_model)$rank != ncol(full_model) ||
    qr(reduced_model)$rank != ncol(reduced_model) ||
    qr(group_model)$rank != ncol(group_model) ||
    nrow(full_model) <= ncol(full_model) ||
    ncol(full_model)-ncol(reduced_model) != 5L)
  stop('Design has rank or degrees-of-freedom problem')
write_tsv(data.frame(sample_title=rownames(meta), full_model,
                     check.names=FALSE), file.path(out,'stage10_1_full_design_matrix.tsv'))

# Predeclared, outcome-independent bulk-RNA-seq filter. We keep any gene with
# >=10 raw counts in >=2 of the 24 samples (the smallest cell size is two).
# NOT the earlier visualisation-only 1-CPM filter.
keep <- rowSums(counts >= 10L) >= 2L
if (sum(keep) < 1000L) stop('Unexpectedly few genes retained')
cat('Genes retained for EXPLORATORY model:', sum(keep), '/', nrow(counts), '\n')

# Fit on untransformed *integer* inputs. Use the exact size factors computed
# with poscounts over ALL 34608 genes in Stage 9, before filtering.
# Dispersion fit is pooled across genes; n=2 per condition/time cell remains a
# major sensitivity limitation. Outlier replacement explicitly disabled.
base <- DESeq2::DESeqDataSetFromMatrix(
  countData=counts[keep,,drop=FALSE], colData=meta, design=~ group)
DESeq2::sizeFactors(base) <- sf

cat('[10.2] Fitting group model (Wald tests for DEX vs EtOH at each time) ...\n')
dds_wald <- DESeq2::DESeq(base, test='Wald', fitType='parametric',
                          minReplicatesForReplace=Inf, parallel=FALSE,
                          quiet=FALSE)
write_tsv(data.frame(coefficient=DESeq2::resultsNames(dds_wald)),
          file.path(out,'stage10_2_Wald_coefficient_names.tsv'))

ann <- stats::setNames(as.character(anno$gene_name), as.character(anno$gene_id))
make_result <- function(res) {
  df <- as.data.frame(res)
  data.frame(gene_id=rownames(df), gene_name=unname(ann[rownames(df)]),
             baseMean=as.numeric(df$baseMean),
             log2FoldChange=as.numeric(df$log2FoldChange),
             lfcSE=as.numeric(df$lfcSE), statistic=as.numeric(df$stat),
             pvalue=as.numeric(df$pvalue), padj_BH_within_time=as.numeric(df$padj),
             stringsAsFactors=FALSE)
}

results_list <- list()
for (h in times) {
  treatment_name <- paste0('DEX_',h,'h')
  control_name <- paste0('EtOH_',h,'h')
  r <- DESeq2::results(dds_wald, contrast=c('group',treatment_name,control_name),
                       alpha=0.05, independentFiltering=TRUE)
  df <- make_result(r)
  df$time_hours <- h
  df$comparison <- paste0('DEX_vs_EtOH_',h,'h')
  results_list[[as.character(h)]] <- df
}
# Also provide BH over ALL six time-contrast p-values as an additional,
# more conservative, family-wide descriptive multiplicity check.
combined <- do.call(rbind, results_list)
rownames(combined) <- NULL
combined$padj_BH_all_6_contrasts <- stats::p.adjust(combined$pvalue, method='BH')

cat('[10.3] Fitting interaction LRT (five time-by-treatment terms) ...\n')
dds_lrt <- base
DESeq2::design(dds_lrt) <- ~ time * treatment
dds_lrt <- DESeq2::DESeq(dds_lrt, test='LRT', reduced=~ time + treatment,
                          fitType='parametric', minReplicatesForReplace=Inf,
                          parallel=FALSE, quiet=FALSE)
lrt <- as.data.frame(DESeq2::results(dds_lrt, alpha=0.05,
                                      independentFiltering=TRUE))
lrt_tab <- data.frame(gene_id=rownames(lrt),
    gene_name=unname(ann[rownames(lrt)]),
    baseMean=as.numeric(lrt$baseMean),
    LRT_deviance=as.numeric(lrt$stat), pvalue=as.numeric(lrt$pvalue),
    padj_BH=as.numeric(lrt$padj), stringsAsFactors=FALSE)
# The LRT covers a JOINT 5-degree-of-freedom interaction; the arbitrary
# coefficient that `results(dds_lrt)` might show as LFC is intentionally OMITTED.
write_tsv(lrt_tab, file.path(out,'stage10_3_treatment_by_time_LRT.tsv'))
write_tsv(data.frame(coefficient=DESeq2::resultsNames(dds_lrt)),
          file.path(out,'stage10_3_interaction_coefficient_names.tsv'))

cat('[10.4] Exporting tables and volcano plots ...\n')
for (h in times) {
  key <- paste0('DEX_vs_EtOH_', h, 'h')
  df <- combined[combined$time_hours==h,,drop=FALSE]
  df <- df[order(df$padj_BH_within_time, df$pvalue, na.last=TRUE),]
  write_tsv(df, file.path(out, paste0('stage10_2_',key,'_exploratory.tsv')))
}
write_tsv(combined, file.path(out,'stage10_2_all_six_time_contrasts_long.tsv'))

palette <- c('Higher after DEX'='#A85F4B',
             'Lower after DEX'='#87776C', 'Not prioritized'='#D7CEC7')
ink <- '#302B28'; muted <- '#756A62'; grid <- '#EAE3DE'
volcano <- function(h) {
  df <- combined[combined$time_hours==h,,drop=FALSE]
  df$classification <- 'Not prioritized'
  ix <- which(is.finite(df$padj_BH_within_time) &
              is.finite(df$log2FoldChange) &
              df$padj_BH_within_time < 0.05 &
              abs(df$log2FoldChange) >= 1)
  df$classification[ix[df$log2FoldChange[ix] > 0]] <- 'Higher after DEX'
  df$classification[ix[df$log2FoldChange[ix] < 0]] <- 'Lower after DEX'
  df$classification <- factor(df$classification, levels=names(palette))
  df$yval <- ifelse(is.finite(df$padj_BH_within_time),
                     -log10(pmax(df$padj_BH_within_time,1e-300)), NA_real_)
  valid <- is.finite(df$log2FoldChange) & is.finite(df$yval)
  df <- df[valid,,drop=FALSE]
  nup <- sum(df$classification=='Higher after DEX')
  ndown <- sum(df$classification=='Lower after DEX')
  ggplot2::ggplot(df, ggplot2::aes(x=log2FoldChange,y=yval,color=classification)) +
    ggplot2::geom_point(size=.75, alpha=.63, stroke=0) +
    ggplot2::geom_vline(xintercept=c(-1,1),color='#B7ACA4',linetype='dotted',linewidth=.32) +
    ggplot2::geom_hline(yintercept=-log10(.05),color='#B7ACA4',linetype='dashed',linewidth=.35) +
    ggplot2::scale_color_manual(values=palette, drop=FALSE) +
    ggplot2::labs(title=sprintf('DEX vs EtOH | %d h',h),
        subtitle=sprintf('A549 · exploratory gene-level analysis · %d prioritized higher / %d lower',nup,ndown),
        x=expression(log[2]~'fold change (DEX / EtOH)'),
        y=expression(-log[10]~'BH FDR within this time contrast'),
        color='Exploratory classification',
        caption='FDR < 0.05 and |log2FC| >= 1 for prioritization only.\nTranscript idxstats-derived counts: statistical calibration not validated.') +
    ggplot2::theme_classic(base_size=11,base_family='sans') +
    ggplot2::theme(plot.title=ggplot2::element_text(face='bold',color=ink,size=14),
        plot.subtitle=ggplot2::element_text(color=muted,size=9),
        plot.caption=ggplot2::element_text(color=muted,size=8,hjust=0),
        legend.position='bottom',legend.title=ggplot2::element_text(size=9),
        panel.grid.major=ggplot2::element_line(color=grid,linewidth=.2),
        axis.text=ggplot2::element_text(color=ink),
        plot.margin=ggplot2::margin(15,14,12,14))
}

for (h in times) {
  p <- volcano(h)
  name <- sprintf('GSE104714_stage10_volcano_DEX_vs_EtOH_%02dh',h)
  ggplot2::ggsave(file.path(fig,paste0(name,'.png')),
                  plot=p,width=8.0,height=6.1,units='in',dpi=320,bg='white')
  ggplot2::ggsave(file.path(fig,paste0(name,'.pdf')),
                  plot=p,width=8.0,height=6.1,units='in',bg='white')
}

summary_rows <- lapply(times, function(h) {
  df <- combined[combined$time_hours==h,,drop=FALSE]
  good <- is.finite(df$padj_BH_within_time) & is.finite(df$log2FoldChange)
  hit <- good & df$padj_BH_within_time < .05
  strong <- hit & abs(df$log2FoldChange) >= 1
  data.frame(time_hours=h, n_gene_models=nrow(df),
             n_pvalues_available=sum(is.finite(df$pvalue)),
             n_FDR_available=sum(is.finite(df$padj_BH_within_time)),
             n_FDR_lt_0_05=sum(hit),
             n_FDR_lt_0_05_and_abs_log2FC_ge_1=sum(strong),
             n_higher_after_DEX=sum(strong & df$log2FoldChange>0),
             n_lower_after_DEX=sum(strong & df$log2FoldChange<0),
             n_BH_all_6_contrasts_lt_0_05=sum(is.finite(df$padj_BH_all_6_contrasts) &
                                               df$padj_BH_all_6_contrasts<0.05))
})
write_tsv(do.call(rbind,summary_rows),
          file.path(out,'stage10_4_six_time_DE_summary.tsv'))

interaction_summary <- data.frame(
  test='LRT_treatment_by_time_5_df',
  n_genes_tested=nrow(lrt_tab),
  n_pvalues_available=sum(is.finite(lrt_tab$pvalue)),
  n_fdr_available=sum(is.finite(lrt_tab$padj_BH)),
  n_fdr_lt_0_05=sum(is.finite(lrt_tab$padj_BH)&lrt_tab$padj_BH<.05))
write_tsv(interaction_summary,
          file.path(out,'stage10_3_interaction_summary.tsv'))

# Model diagnostics: report scale/dispersion and Cook's distances, without
# treating them as a validation of GEO alignment-based read assignment.
extract_diagnostics <- function(object, model_name) {
  disp <- as.numeric(DESeq2::dispersions(object))
  disp <- disp[is.finite(disp) & disp > 0]
  cook <- SummarizedExperiment::assays(object)[['cooks']]
  max_cook <- if (is.null(cook)) numeric() else
    apply(cook, 1L, function(v) {
      v <- v[is.finite(v)]
      if (length(v)) max(v) else NA_real_
    })
  max_cook <- max_cook[is.finite(max_cook)]
  n_parameters <- if (model_name == 'Wald_group') ncol(group_model) else ncol(full_model)
  data.frame(model=model_name, n_genes=nrow(object),
    n_dispersion_estimates=length(disp),
    dispersion_median=if (length(disp)) stats::median(disp) else NA_real_,
    dispersion_95pct=if (length(disp)) as.numeric(stats::quantile(disp,.95)) else NA_real_,
    n_max_Cook_distance=length(max_cook),
    Cook_distance_median=if (length(max_cook)) stats::median(max_cook) else NA_real_,
    Cook_distance_95pct=if (length(max_cook)) as.numeric(stats::quantile(max_cook,.95)) else NA_real_,
    design_parameters=n_parameters,
    residual_df=24L - n_parameters)
}
write_tsv(rbind(extract_diagnostics(dds_wald,'Wald_group'),
                extract_diagnostics(dds_lrt,'LRT_interaction')),
          file.path(out,'stage10_model_diagnostics.tsv'))

# Dispersion fit is a useful model diagnostic. These are not proof of correct
# upstream read assignment or of a well-calibrated biological test.
for (pair in list(list(dds_wald,'Wald'),list(dds_lrt,'interaction_LRT'))) {
  name <- pair[[2L]]
  grDevices::pdf(file.path(out,paste0('stage10_dispersion_',name,'.pdf')),
                 width=7,height=5.5)
  DESeq2::plotDispEsts(pair[[1L]], main=paste('Dispersion estimates:',name))
  grDevices::dev.off()
}

saveRDS(dds_wald, file.path(out,'stage10_Wald_model_exploratory.rds'))
saveRDS(dds_lrt, file.path(out,'stage10_interaction_LRT_model_exploratory.rds'))
utils::capture.output(sessionInfo(), file=file.path(out,'stage10_R_sessionInfo.txt'))
write_tsv(data.frame(
  item=c('STATUS','INFERENCE_APPROVAL','COHORT','GENES_INPUT','GENES_PRE_FILTERED',
         'FILTER_RULE','REPLICATES_PER_TIME_TREATMENT','WALD_DESIGN','LRT_FULL','LRT_REDUCED',
         'LRT_DF','SIZE_FACTORS','DISPERSION_FIT','OUTLIER_REPLACEMENT',
         'FDR_PER_TIME','FDR_ACROSS_SIX','CAVEAT','INPUT_COUNTS_MD5','INPUT_METADATA_MD5'),
  value=c('EXPLORATORY_RESULTS_NOT_VALIDATED_FOR_FINAL_DE_INFERENCE','NO',
          'A549: 24 libraries; 6 times; DEX and EtOH',as.character(nrow(counts)),
          as.character(sum(keep)),'>=10 raw counts in >=2 libraries','2',
          '~ group','~ time*treatment','~ time+treatment','5',
          'frozen DESeq2 poscounts factors from Stage 9','parametric','disabled',
          'BH, separately within each time contrast',
          'Additional BH over all six contrast p-values',
          'samtools idxstats transcript alignment counts may double-count multimappers; gene aggregation not independently validated',
          unname(tools::md5sum(counts_path)),unname(tools::md5sum(meta_path)))),
  file.path(out,'STAGE10_METHODS_AND_STATUS.tsv'))
cat('\nSTAGE 10 EXPLORATORY MODEL COMPLETED — NOT VALIDATED FOR FORMAL DE CLAIMS\n')
cat('Output: ',out,'\n',sep='')
cat('Genes modeled: ',sum(keep),'\n',sep='')
cat('Contrast summary and interaction summary saved. No biological significance claims made.\n')
