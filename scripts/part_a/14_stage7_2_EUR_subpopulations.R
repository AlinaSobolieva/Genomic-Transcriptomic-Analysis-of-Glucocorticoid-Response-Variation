# DIPLOMA | Part A | Stage 7.2 | EUR subgroup sensitivity | 2026-11-05
# R >= 4.1 (base R only). Input is the audited Stage 5.9C EUR dosage cache.
# Candidate frequencies are cross-checked against Stage4 published project output.
# Important: population-specific matching (MAF/chromosome) was NOT enforced in
# the pooled EUR matched background. Report mismatch diagnostics. No calibrated p-values.

script_dir <- getwd()
file_args <- grep('^--file=', commandArgs(trailingOnly=FALSE), value=TRUE)
if (length(file_args)) script_dir <- dirname(normalizePath(sub('^--file=', '', file_args[1]), mustWork=TRUE))
if (!file.exists(file.path(script_dir,'matched_background.tsv'))) {
  all_frames <- sys.frames()
  ofiles <- vapply(all_frames, function(fr) { z<-fr$ofile; if (is.null(z)) '' else as.character(z)[1] }, '')
  ofiles <- ofiles[nzchar(ofiles)]
  if (length(ofiles)) script_dir <- dirname(normalizePath(tail(ofiles,1), mustWork=TRUE))
}
root <- script_dir
base <- file.path(root, 'STAGE5_MATCHED_BACKGROUND_RESULTS')
outdir <- file.path(base,'STAGE7_2_EUR_SUBPOPULATIONS')
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

locate <- function(filename, folderlist=c(file.path(base,'STAGE5_9C_EXPANDED_EUR_LD'),
                                            file.path(base,'STAGE5_10_FROZEN_BACKGROUND'),
                                            file.path(root,'STAGE4_FREQUENCIES_RESULTS'),
                                            root,base)) {
  for (d in folderlist) {
    f <- file.path(d, filename)
    if (file.exists(f)) return(f)
  }
  stop('Missing input: ',filename,' searched ',paste(folderlist,collapse='; '))
}
readtab <- function(p) read.delim(p, sep='\t', check.names=FALSE, stringsAsFactors=FALSE)
writetab <- function(x,p) write.table(x,p,sep='\t',quote=FALSE,row.names=FALSE,na='NA')
assert <- function(ok,reason) if (!isTRUE(ok)) stop('STAGE7_2 VALIDATION FAILED: ',reason)

cat('Reading frozen matched panel and stage 4 candidate population frequencies ...\n')
matched_path <- locate('matched_background.tsv')
panel <- readtab(matched_path)
stage4 <- readtab(locate('EUR_population_allele_frequencies.tsv'))
assert(nrow(panel)==7896 && length(unique(panel$candidate_rsID))==987, '987 x 8 design')
assert(all(as.integer(table(panel$candidate_rsID))==8), '8 controls per candidate')
assert(length(unique(panel$control_SITE_KEY))==7896,'control sites unique')
panel <- panel[order(panel$candidate_rsID,as.integer(panel$control_option)), ,drop=FALSE]
ids <- unique(panel$candidate_rsID)
cand_table <- panel[!duplicated(panel$candidate_rsID),,drop=FALSE]
assert(identical(cand_table$candidate_rsID,ids), 'Candidate table ordering')

cat('Reading Stage 5.9C merged EUR individual dosages ...\n')
cache_path <- locate('step5_9C_EUR_merged_dosages.rds')
x <- readRDS(cache_path)
assert(is.list(x) && all(c('site_key','sample_ids','dosage') %in% names(x)), 'Expected RDS fields site_key/sample_ids/dosage')
sitekeys <- as.character(x$site_key)
ids503 <- as.character(x$sample_ids)
geno <- x$dosage
assert(is.matrix(geno), 'RDS dosage should be matrix')
if (nrow(geno)==length(ids503) && ncol(geno)==length(sitekeys)) geno <- t(geno)
assert(nrow(geno)==length(sitekeys) && ncol(geno)==length(ids503), 'Dosage orientation')
assert(length(sitekeys)==36250 && length(ids503)==503, 'Expected 36,250 by 503 EUR cache')
assert(anyDuplicated(sitekeys)==0 && anyDuplicated(ids503)==0,'Duplicate genomic site or EUR individual')
assert(!any(!(geno %in% c(0,1,2)) & !is.na(geno)), 'Dosage outside 0/1/2/NA')

# Standard 1000 Genomes Project Phase3 panel matches the selected 503 IDs.
# Download metadata only (small ~55 KB); this script NEVER downloads genotype data.
panel_samples <- file.path(root,'integrated_call_samples_v3.20130502.ALL.panel')
url <- 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel'
if (!file.exists(panel_samples)) {
  cat('Downloading public 1000G Phase3 sample-to-population mapping ...\n')
  old_timeout <- getOption('timeout')
  options(timeout=max(old_timeout,120))
  ok <- tryCatch({
      status <- suppressWarnings(download.file(url,panel_samples,method='libcurl',mode='wb',quiet=TRUE))
      isTRUE(status == 0)
    },error=function(e) {message('Panel download failed: ', conditionMessage(e));FALSE})
  options(timeout=old_timeout)
  if (!ok || !file.exists(panel_samples) || file.info(panel_samples)$size < 1000) {
    stop('Download official sample panel manually from: ',url,
         '\nSave next to script as integrated_call_samples_v3.20130502.ALL.panel')
  }
}
meta <- readtab(panel_samples)
assert(all(c('sample','pop') %in% names(meta)),'Official panel columns sample/pop missing')
assert(anyDuplicated(meta$sample)==0,'Duplicate sample IDs in sample panel')
ix <- match(ids503,meta$sample)
assert(!anyNA(ix),'One or more EUR RDS sample IDs not in official sample panel')
pop <- meta$pop[ix]
expected <- c(CEU=99L,FIN=99L,GBR=91L,IBS=107L,TSI=107L)
counts <- table(factor(pop, levels=names(expected)))
assert(identical(as.integer(counts),as.integer(expected)) && all(pop %in% names(expected)),
       'Sample composition differs from Stage 4 EUR populations')
cat('EUR groups: ',paste(paste(names(counts),counts,sep='='),collapse=', '),'\n',sep='')

# Match exact CHROM:POS:REF:ALT represented in dosage cache.
cand_ix <- match(cand_table$candidate_SITE_KEY,sitekeys)
ctrl_ix <- match(panel$control_SITE_KEY,sitekeys)
assert(!anyNA(cand_ix) && !anyNA(ctrl_ix), 'Candidate/control site absent in 5.9C RDS')
assert(!anyDuplicated(cand_ix) && !anyDuplicated(ctrl_ix),'Repeated site in selection')
needed <- unique(c(cand_ix,ctrl_ix))
D <- geno[needed,,drop=FALSE]
rm(geno,x)
gc(verbose=FALSE)
rowpos <- match(c(cand_ix,ctrl_ix),needed)
Dc <- D[rowpos[seq_len(987)],,drop=FALSE]
Db <- D[rowpos[987+seq_len(7896)],,drop=FALSE]

# Cross-check pooled EUR ALT AF from the exact dosage matrix against frozen values.
calc_af <- function(mm, subcols) {
  sub <- mm[,subcols,drop=FALSE]
  called <- rowSums(!is.na(sub))
  assert(all(called>0),'No called genotypes in some candidate/control site')
  list(af=rowSums(sub,na.rm=TRUE)/(2*called), called=called, altac=rowSums(sub,na.rm=TRUE))
}
pooled_can <- calc_af(Dc,seq_len(503))
pooled_ctr <- calc_af(Db,seq_len(503))
assert(max(abs(pooled_can$af-as.numeric(cand_table$candidate_EUR_ALT_AF)))<2e-7,
       'Candidate pooled ALT_AF does not match Stage5.10')
assert(max(abs(pooled_ctr$af-as.numeric(panel$control_EUR_ALT_AF)))<2e-7,
       'Control pooled ALT_AF does not match Stage5.10')

# Stage4 GDU allele AF for each candidate; controls use the frozen stage5.10 GDU AF.
can_s4 <- stage4[stage4$LD_representative_panel_include=='YES',,drop=FALSE]
assert(nrow(can_s4)==987*5 && length(unique(can_s4$rsID))==987, 'Stage 4 candidate x subgroup coverage')
gdu_candidate <- rep(NA_real_,987)
for (i in seq_along(ids)) {
  afs <- unique(as.numeric(can_s4$GDU_ALT_AF[can_s4$rsID==ids[i]]))
  assert(length(afs)==1 && is.finite(afs),'Inconsistent Stage 4 candidate GDU ALT AF')
  gdu_candidate[i] <- afs
}
gdu_controls <- as.numeric(panel$control_GDU_ALT_AF_after_DP_GQ)
assert(all(is.finite(gdu_controls)),'Nonfinite control GDU AF')

set.seed(20261107)
boot_ci <- function(z,nrep=10000L) {
  n <- length(z)
  sims <- replicate(nrep, mean(z[sample.int(n,n,replace=TRUE)]))
  as.numeric(quantile(sims,probs=c(.025,.975),names=FALSE,type=7))
}

out_rows <- vector('list',length(expected))
details_can <- list();details_ctr <- list()
for (j in seq_along(expected)) {
  grp <- names(expected)[j]
  ix_grp <- which(pop==grp)
  ca <- calc_af(Dc,ix_grp)
  co <- calc_af(Db,ix_grp)
  s4g <- can_s4[can_s4$EUR_population==grp, ,drop=FALSE]
  s4g <- s4g[match(ids,s4g$rsID),,drop=FALSE]
  assert(identical(as.character(s4g$rsID),as.character(ids)),'Stage 4 rsIDs for '+grp)
  assert(all(ca$called==as.integer(s4g$EUR_population_n_called)), 'Stage4 subgroup call rates differ for '+grp)
  assert(all(ca$altac==as.integer(s4g$EUR_population_ALT_AC)), 'Stage4 ALT AC differs for '+grp)
  assert(max(abs(ca$af-as.numeric(s4g$EUR_population_ALT_AF)))<2e-7,
         'Stage4 subgroup candidate AF differs for '+grp)
  cdelta <- abs(gdu_candidate-ca$af)
  kdelta <- abs(gdu_controls-co$af)
  cmeans <- rowMeans(matrix(kdelta,nrow=987,ncol=8,byrow=TRUE))
  diff <- cdelta-cmeans
  ci <- boot_ci(diff)
  grp_can_maf <- pmin(ca$af,1-ca$af)
  grp_ctr_maf <- pmin(co$af,1-co$af)
  maf_dist <- abs(rep(grp_can_maf,each=8)-grp_ctr_maf)
  out_rows[[j]] <- data.frame(
    EUR_population=grp, EUR_n_samples=length(ix_grp),
    candidate_n=987,control_n=7896,
    candidate_mean_abs_delta_AF=mean(cdelta),
    control_mean_abs_delta_AF=mean(kdelta),
    candidate_minus_control=mean(diff),
    difference_percentage_points=100*mean(diff),
    bootstrap_95pct_low=ci[1],bootstrap_95pct_high=ci[2],
    EUR_group_MAF_difference_mean=mean(maf_dist),
    EUR_group_MAF_difference_max=max(maf_dist),
    EUR_group_MAF_diff_above_pooled_0.005_count=sum(maf_dist>0.005),
    EUR_group_MAF_diff_above_pooled_0.005_fraction=mean(maf_dist>0.005),
    EUR_candidate_callrate_min=min(ca$called)/length(ix_grp),
    EUR_control_callrate_min=min(co$called)/length(ix_grp),
    inference_status='EXPLORATORY_NOT_CALIBRATED_GROUP_SPECIFIC_P_VALUE',
    stringsAsFactors=FALSE)
  details_can[[j]] <- data.frame(
    candidate_rsID=ids,EUR_population=grp,site_key=cand_table$candidate_SITE_KEY,
    candidate_GDU_ALT_AF=gdu_candidate,
    candidate_EUR_group_ALT_AC=ca$altac,
    candidate_EUR_group_n_called=ca$called,
    candidate_EUR_group_ALT_AF=ca$af,
    candidate_abs_delta_AF=cdelta,
    matched_control_mean_abs_delta_AF=cmeans,
    candidate_minus_control_mean=diff,
    stringsAsFactors=FALSE)
  details_ctr[[j]] <- data.frame(
    candidate_rsID=panel$candidate_rsID,
    control_option=panel$control_option,
    control_SITE_KEY=panel$control_SITE_KEY,
    EUR_population=grp,
    control_GDU_ALT_AF=gdu_controls,
    control_EUR_group_ALT_AC=co$altac,
    control_EUR_group_n_called=co$called,
    control_EUR_group_ALT_AF=co$af,
    control_abs_delta_AF=kdelta,
    candidate_control_group_MAF_distance=maf_dist,
    stringsAsFactors=FALSE)
  cat(sprintf(' %-3s | candidate mean %.6f | control mean %.6f | difference %.6f (pp %.3f) | group-specific MAF outside pooled caliper %.1f%%\n',
              grp,mean(cdelta),mean(kdelta),mean(diff),100*mean(diff),100*mean(maf_dist>0.005)))
}
summary <- do.call(rbind,out_rows)
can_out <- do.call(rbind,details_can)
ctr_out <- do.call(rbind,details_ctr)
writetab(summary,file.path(outdir,'stage7_2_EUR_population_sensitivity.tsv'))
writetab(can_out,file.path(outdir,'stage7_2_candidate_population_matched_contrasts.tsv'))
writetab(ctr_out,file.path(outdir,'stage7_2_control_population_allele_frequencies.tsv'))
audit <- data.frame(check=c('Exact site keys','Sample order and population composition',
                            'Stage4 candidate subgroup ALT_AC and n_called',
                            'Pooled Stage5.10 candidate/control ALT_AF',
                            'Reference matching performed at pooled EUR not subgroup MAF',
                            'Subpopulation permutation p-values computed'),
                    status=c('PASS','PASS','PASS','PASS','WARNING','NOT_COMPUTED'),
                    details=c('987 candidates + 7896 controls in Stage5.9C cache',
                              '503 IDs, 99 CEU, 99 FIN, 91 GBR, 107 IBS, 107 TSI',
                              'Verified 4935 candidate-by-EUR-pop entries',
                              'Max abs difference below 2e-7',
                              'Group-specific MAF calipers may be violated; diagnose in summary',
                              'No claim of calibrated significance'),stringsAsFactors=FALSE)
writetab(audit,file.path(outdir,'stage7_2_audit.tsv'))
cat('\n=== STAGE 7.2 FIVE EUR POPULATION CONTRASTS COMPLETE ===\n')
cat('Main table: ', file.path(outdir,'stage7_2_EUR_population_sensitivity.tsv'),'\n',sep='')
cat('Caution: this is exploratory sensitivity of the FROZEN pooled-EUR matched panel, not re-matched population-specific panels.\n')
