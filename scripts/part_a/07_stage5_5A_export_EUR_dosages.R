# DIPLOMA | Part A | Stage 5.5A
# Extract exactly matched biallelic EUR genotypes for LD analyses.
# Reads the existing 1000 Genomes GDS, never the large GDU VCF.
# Output is a compact local .rds, plus small QC/summary TSV files.

if (!requireNamespace("SeqArray", quietly=TRUE)) {
  stop("SeqArray is not installed. Run BiocManager::install('SeqArray')")
}
library(SeqArray)

work <- Sys.getenv("DIPLOMA_PART_A_WORK", unset = getwd())
outdir <- file.path(work, "STAGE5_MATCHED_BACKGROUND_RESULTS")
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

controls_path <- file.path(outdir, "step5_4_unique_control_sites_after_1Mb.tsv")
candidates_path <- file.path(outdir, "step5_candidate_matching_targets.tsv")
ids_path <- file.path(work, "EUR_503_sampleIDs.txt")
gds_path <- file.path(work,
  "1kGP_high_coverage_Illumina.allchr.filtered.SNV_INDEL_SV_phased_panel.gds")

inputs <- c(controls_path, candidates_path, ids_path, gds_path)
if (!all(file.exists(inputs))) {
  stop("Missing input file(s):\n", paste(inputs[!file.exists(inputs)], collapse="\n"))
}

controls <- read.delim(controls_path, stringsAsFactors=FALSE, check.names=FALSE)
candidates <- read.delim(candidates_path, stringsAsFactors=FALSE, check.names=FALSE)
required <- c("CHROM", "POS_GRCh38", "REF", "ALT")
stopifnot(all(required %in% names(controls)), all(required %in% names(candidates)))

controls <- controls[, required, drop=FALSE]
controls$TYPE <- "CONTROL"
controls$rsID <- NA_character_
candidates2 <- candidates[, required, drop=FALSE]
candidates2$TYPE <- "CANDIDATE"
candidates2$rsID <- candidates$rsID
targets <- rbind(candidates2, controls)
targets$CHROM <- sub("^chr", "", as.character(targets$CHROM))
targets$POS_GRCh38 <- as.integer(targets$POS_GRCh38)
targets$REF <- toupper(as.character(targets$REF))
targets$ALT <- toupper(as.character(targets$ALT))
targets$key <- paste(targets$CHROM, targets$POS_GRCh38,
                     targets$REF, targets$ALT, sep=":")

stopifnot(nrow(candidates2)==1011L, nrow(controls)==30248L,
          !anyNA(targets$POS_GRCh38),
          all(targets$CHROM %in% as.character(1:22)),
          all(grepl("^[ACGT]$", targets$REF)),
          all(grepl("^[ACGT]$", targets$ALT)),
          !anyDuplicated(targets$key))

ids <- scan(ids_path, what=character(), quiet=TRUE)
stopifnot(length(ids)==503L, !anyDuplicated(ids))
cat("Targets:", nrow(targets), "(1011 candidates + 30248 controls)\n")

# Close the GDS even if extraction fails.
gds <- seqOpen(gds_path, readonly=TRUE)
tryCatch({
  all_ids <- seqGetData(gds, "sample.id")
  if (!all(ids %in% all_ids)) stop("Some EUR sample IDs are absent from GDS")

  cat("Selecting target positions in GDS ...\n")
  positions <- unique(targets[, c("CHROM", "POS_GRCh38")])
  seqSetFilterPos(gds,
    chr=as.character(positions$CHROM),
    pos=as.integer(positions$POS_GRCh38),
    multi.pos=TRUE, verbose=FALSE)
  seqSetFilter(gds, sample.id=ids, action="intersect", verbose=FALSE)
  selected_ids <- seqGetData(gds, "sample.id")
  if (length(selected_ids)!=503L || !setequal(selected_ids, ids)) {
    stop("EUR subset is not exactly 503 expected IDs")
  }
  cat("GDS records at target positions:",
      length(seqGetData(gds, "position")), "\n")

  # Matrix: rows = exact CHROM:POS:REF:ALT variants, columns = actual EUR samples.
  # 31259 x 503 integers fits in memory; never load the whole GDS matrix.
  dosage <- matrix(NA_integer_, nrow=nrow(targets), ncol=length(selected_ids))
  colnames(dosage) <- selected_ids
  matched_counts <- integer(nrow(targets))
  extracted_records <- 0L

  seqBlockApply(gds,
    c(CHROM="chromosome", POS="position", ALLELE="allele", DOS="$dosage_alt"),
    FUN=function(x) {
      nvar <- length(x$POS)
      d <- x$DOS
      if (is.null(dim(d))) d <- matrix(d, nrow=length(selected_ids))
      if (nrow(d)!=length(selected_ids) && ncol(d)==length(selected_ids)) {
        d <- t(d)
      }
      stopifnot(nrow(d)==length(selected_ids), ncol(d)==nvar)

      # Exact allele match only. Extra ALT records at same position are skipped.
      key <- paste(sub("^chr", "", as.character(x$CHROM)),
                   as.integer(x$POS),
                   gsub(",", ":", toupper(as.character(x$ALLELE)), fixed=TRUE),
                   sep=":")
      idx <- match(key, targets$key)
      good <- which(!is.na(idx))
      for (j in good) {
        i <- idx[j]
        matched_counts[i] <<- matched_counts[i] + 1L
        if (matched_counts[i]==1L) {
          v <- as.integer(d[, j])
          v[is.na(v) | !(v %in% 0:2)] <- NA_integer_
          dosage[i, ] <<- v
        } else {
          # A duplicate exact variant is ambiguous, not silently accepted.
          dosage[i, ] <<- NA_integer_
        }
      }
      extracted_records <<- extracted_records + nvar
      invisible(NULL)
    },
    bsize=128L, as.is="none", .useraw=FALSE, .progress=TRUE)

  n_called <- rowSums(!is.na(dosage))
  alt_ac <- rowSums(replace(dosage, is.na(dosage), 0L))
  an <- 2L*n_called
  af <- ifelse(an > 0L, alt_ac/an, NA_real_)
  status <- ifelse(matched_counts==0L, "NOT_FOUND_IN_GDS",
                   ifelse(matched_counts==1L, "EXACT_BIALLELIC_MATCH",
                          "DUPLICATE_EXACT_RECORD_REVIEW"))
  site_report <- data.frame(
    TYPE=targets$TYPE, rsID=targets$rsID,
    CHROM=targets$CHROM, POS_GRCh38=targets$POS_GRCh38,
    REF=targets$REF, ALT=targets$ALT,
    EUR_VCF_RECORD_COUNT=matched_counts,
    STATUS=status,
    EUR_N_CALLED=n_called, EUR_CALL_RATE=n_called/length(selected_ids),
    EUR_ALT_AC=ifelse(matched_counts==1L, alt_ac, NA_integer_),
    EUR_AN=ifelse(matched_counts==1L, an, NA_integer_),
    EUR_ALT_AF=ifelse(matched_counts==1L, af, NA_real_),
    stringsAsFactors=FALSE)
  write.table(site_report,
    file=file.path(outdir, "step5_5_EUR_exact_site_audit.tsv"),
    sep="\t", row.names=FALSE, quote=FALSE, na="NA")

  summary <- data.frame(
    TYPE=c("CANDIDATE","CONTROL"),
    REQUESTED=c(sum(targets$TYPE=="CANDIDATE"),sum(targets$TYPE=="CONTROL")),
    MATCHED_EXACT=c(sum(targets$TYPE=="CANDIDATE" & matched_counts==1L),
                    sum(targets$TYPE=="CONTROL" & matched_counts==1L)),
    EUR_CALLRATE_GE_95PCT=c(
      sum(targets$TYPE=="CANDIDATE" & matched_counts==1L & n_called>=478L),
      sum(targets$TYPE=="CONTROL" & matched_counts==1L & n_called>=478L)),
    MISSING=c(sum(targets$TYPE=="CANDIDATE" & matched_counts==0L),
              sum(targets$TYPE=="CONTROL" & matched_counts==0L)),
    DUPLICATE_EXACT=c(sum(targets$TYPE=="CANDIDATE" & matched_counts>1L),
                      sum(targets$TYPE=="CONTROL" & matched_counts>1L)))
  write.table(summary,
    file=file.path(outdir, "step5_5_EUR_export_summary.tsv"),
    sep="\t", row.names=FALSE, quote=FALSE)

  # Local dosage cache for LD; do not upload this unless requested.
  cache <- file.path(outdir, "step5_5_EUR_dosages_exact.rds")
  tmp <- paste0(cache, ".tmp")
  saveRDS(list(targets=targets, sample_ids=selected_ids,
               dosage=dosage, site_report=site_report),
          file=tmp, compress="gzip")
  if (file.exists(cache)) file.remove(cache)
  if (!file.rename(tmp, cache)) stop("Cannot rename completed dosage cache")

  cat("\n=== STAGE 5.5A EUR GENOTYPES EXPORTED ===\n")
  print(summary, row.names=FALSE)
  cat("Cache:", cache, "\n")
  cat("Audit:", file.path(outdir,"step5_5_EUR_exact_site_audit.tsv"), "\n")
  cat("NEXT: calculate genotype-based LD and matching balance; NOT DONE yet.\n")
}, finally={
  seqClose(gds)
})
