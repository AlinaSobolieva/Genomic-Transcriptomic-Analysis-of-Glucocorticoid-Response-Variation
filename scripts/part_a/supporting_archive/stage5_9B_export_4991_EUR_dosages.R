# DIPLOMA | PART A | STAGE 5.9B
# Targeted EUR genotype extraction for exactly 4,991 NEW same-chromosome controls.
# Uses the existing 1000 Genomes high-coverage GDS and the Stage 5.5A dosage cache.
# Does NOT change previously completed results and does NOT infer LD by itself.
# No R Workspace (.RData) saving is needed.

if (!requireNamespace("SeqArray", quietly = TRUE)) {
  stop("SeqArray is not installed; install Bioconductor SeqArray first.")
}
library(SeqArray)

work <- Sys.getenv("DIPLOMA_PART_A_WORK", unset = getwd())
base_dir <- file.path(work, "STAGE5_MATCHED_BACKGROUND_RESULTS")
expand_dir <- file.path(base_dir, "STAGE5_9_CHROM_EXPANSION")
outdir <- file.path(base_dir, "STAGE5_9B_NEW_EUR_DOSAGES")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

new_path <- file.path(expand_dir, "step5_9_new_samechrom_sites_for_EUR_LD.tsv")
old_path <- file.path(base_dir, "step5_5_EUR_dosages_exact.rds")
gds_path <- file.path(work,
  "1kGP_high_coverage_Illumina.allchr.filtered.SNV_INDEL_SV_phased_panel.gds")
needed <- c(new_path, old_path, gds_path)
if (!all(file.exists(needed))) {
  stop("Missing required input(s):\n", paste(needed[!file.exists(needed)], collapse = "\n"))
}

new <- read.delim(new_path, stringsAsFactors = FALSE, check.names = FALSE)
required_cols <- c("control_SITE_KEY", "control_CHROM", "control_POS_GRCh38",
                   "control_REF", "control_ALT", "control_EUR_ALT_AF", "control_EUR_n_called")
if (!all(required_cols %in% names(new))) stop("Unexpected columns in the Stage 5.9A TSV")
if (nrow(new) != 4991L) stop("Expected 4,991 new control loci; got ", nrow(new))

new$CHROM <- sub("^chr", "", as.character(new$control_CHROM))
new$POS <- as.integer(new$control_POS_GRCh38)
new$REF <- toupper(as.character(new$control_REF))
new$ALT <- toupper(as.character(new$control_ALT))
new$KEY <- paste(new$CHROM, new$POS, new$REF, new$ALT, sep = ":")
if (anyNA(new$POS) || !all(new$CHROM %in% as.character(1:22)) ||
    !all(grepl("^[ACGT]$", new$REF)) || !all(grepl("^[ACGT]$", new$ALT)) ||
    anyDuplicated(new$KEY) || !identical(new$KEY, as.character(new$control_SITE_KEY))) {
  stop("Nonunique / invalid / inconsistent CHROM:POS:REF:ALT in the 5.9A file")
}

cat("Reading previous EUR sample order and site keys ...\n")
old <- readRDS(old_path)
stopifnot(is.list(old), is.matrix(old$dosage), length(old$sample_ids) == 503L,
          ncol(old$dosage) == 503L)
old_targets <- old$targets
old_keys <- paste(sub("^chr", "", as.character(old_targets$CHROM)),
                  as.integer(old_targets$POS_GRCh38),
                  toupper(as.character(old_targets$REF)),
                  toupper(as.character(old_targets$ALT)), sep = ":")
if (any(new$KEY %in% old_keys)) {
  stop("Some 'new' loci already exist in Stage 5.5A cache. Check 5.9A inputs.")
}
old_ids <- as.character(old$sample_ids)
if (anyDuplicated(old_ids)) stop("Duplicate sample IDs in old cache")
rm(old)
gc(verbose = FALSE)

# Read only exact target positions, never the whole ~74 million site genotype matrix.
gds <- seqOpen(gds_path, readonly = TRUE)
tryCatch({
  all_ids <- seqGetData(gds, "sample.id")
  if (!all(old_ids %in% all_ids)) stop("Some old EUR sample IDs are missing in the GDS")

  positions <- unique(data.frame(chr = new$CHROM, pos = new$POS))
  cat("Filtering GDS for", nrow(positions), "target positions ...\n")
  seqSetFilterPos(gds, chr = positions$chr, pos = positions$pos,
                  multi.pos = TRUE, verbose = FALSE)
  seqSetFilter(gds, sample.id = old_ids, action = "intersect", verbose = FALSE)
  selected_ids <- as.character(seqGetData(gds, "sample.id"))
  if (length(selected_ids) != 503L || !setequal(selected_ids, old_ids)) {
    stop("Selected GDS sample IDs are not the 503 previously used EUR individuals")
  }
  to_old_order <- match(old_ids, selected_ids)
  n_records <- length(seqGetData(gds, "position"))
  cat("GDS records at target positions:", n_records, "\n")
  if (n_records == 0L) stop("No GDS records found; check chromosome notation")

  dosages <- matrix(NA_integer_, nrow = nrow(new), ncol = length(old_ids))
  colnames(dosages) <- old_ids
  matched_counts <- integer(nrow(new))
  read_count <- 0L

  seqBlockApply(
    gds,
    c(CHROM = "chromosome", POS = "position", ALLELE = "allele", DOS = "$dosage_alt"),
    FUN = function(x) {
      nv <- length(x$POS)
      d <- x$DOS
      if (is.null(dim(d))) d <- matrix(d, nrow = length(selected_ids))
      if (nrow(d) != length(selected_ids) && ncol(d) == length(selected_ids)) d <- t(d)
      if (nrow(d) != length(selected_ids) || ncol(d) != nv) {
        stop("Unexpected dosage dimensions in SeqArray block")
      }
      d <- d[to_old_order, , drop = FALSE]
      keys <- paste(sub("^chr", "", as.character(x$CHROM)), as.integer(x$POS),
                    gsub(",", ":", toupper(as.character(x$ALLELE)), fixed = TRUE),
                    sep = ":")
      idx <- match(keys, new$KEY)
      hits <- which(!is.na(idx))
      for (j in hits) {
        i <- idx[j]
        matched_counts[i] <<- matched_counts[i] + 1L
        if (matched_counts[i] == 1L) {
          v <- as.integer(d[, j])
          v[is.na(v) | !(v %in% 0:2)] <- NA_integer_
          dosages[i, ] <<- v
        } else {
          dosages[i, ] <<- NA_integer_  # Duplicate exact record is ambiguous
        }
      }
      read_count <<- read_count + nv
      invisible(NULL)
    },
    bsize = 128L, as.is = "none", .useraw = FALSE, .progress = TRUE
  )

  n_called <- rowSums(!is.na(dosages))
  ac <- rowSums(replace(dosages, is.na(dosages), 0L))
  an <- 2L * n_called
  af <- ifelse(an > 0L, ac / an, NA_real_)
  status <- ifelse(matched_counts == 0L, "NOT_FOUND_IN_GDS",
                   ifelse(matched_counts == 1L, "EXACT_BIALLELIC_MATCH",
                          "DUPLICATE_EXACT_RECORD_REVIEW"))
  af_difference <- abs(af - as.numeric(new$control_EUR_ALT_AF))
  af_discordant <- matched_counts == 1L & is.finite(af_difference) & af_difference > 1e-6
  call_discordant <- matched_counts == 1L &
    n_called != as.integer(new$control_EUR_n_called)
  audit <- data.frame(
    SITE_KEY = new$KEY, CHROM = new$CHROM, POS_GRCh38 = new$POS,
    REF = new$REF, ALT = new$ALT,
    MATCHED_EXACT_RECORDS = matched_counts, STATUS = status,
    EUR_N_CALLED = n_called, EUR_CALL_RATE = n_called / length(old_ids),
    EUR_ALT_AC = ifelse(matched_counts == 1L, ac, NA_integer_),
    EUR_AN = ifelse(matched_counts == 1L, an, NA_integer_),
    EUR_ALT_AF = ifelse(matched_counts == 1L, af, NA_real_),
    PREVIOUS_EUR_ALT_AF = as.numeric(new$control_EUR_ALT_AF),
    ABS_AF_DIFFERENCE = ifelse(matched_counts == 1L, af_difference, NA_real_),
    AF_DISCORDANT = af_discordant, CALLED_COUNT_DISCORDANT = call_discordant,
    stringsAsFactors = FALSE
  )

  output_rds <- file.path(outdir, "step5_9B_new_EUR_dosages_exact.rds")
  tmp_rds <- paste0(output_rds, ".tmp")
  saveRDS(list(targets = new[, c("KEY", "CHROM", "POS", "REF", "ALT")],
               sample_ids = old_ids, dosage = dosages, audit = audit),
          file = tmp_rds, compress = "gzip")
  if (file.exists(output_rds) && !file.remove(output_rds)) stop("Cannot replace existing RDS")
  if (!file.rename(tmp_rds, output_rds)) stop("Cannot finalize the RDS cache")

  write.table(audit, file = file.path(outdir, "step5_9B_exact_site_audit.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  summary <- data.frame(
    METRIC = c("NEW_TARGET_SITES", "EUR_SAMPLES", "GDS_RECORDS_AT_POSITIONS",
               "EXACT_MATCHED_ONCE", "NO_EXACT_RECORD", "DUPLICATE_EXACT_RECORD",
               "CALL_RATE_GE_95PCT", "EUR_AF_DISCORDANT", "EUR_CALLED_COUNT_DISCORDANT"),
    VALUE = as.character(c(nrow(new), length(old_ids), read_count,
                           sum(matched_counts == 1L), sum(matched_counts == 0L),
                           sum(matched_counts > 1L),
                           sum(matched_counts == 1L & n_called >= 478L),
                           sum(af_discordant), sum(call_discordant))),
    stringsAsFactors = FALSE
  )
  write.table(summary, file = file.path(outdir, "step5_9B_export_summary.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)

  cat("\n=== STAGE 5.9B EUR DOSAGE EXPORT COMPLETE ===\n")
  print(summary, row.names = FALSE)
  cat("Saved files to:", outdir, "\n")
  if (any(matched_counts != 1L) || any(n_called < 478L) ||
      any(af_discordant) || any(call_discordant)) {
    cat("WARNING: Some new controls need review. Do NOT assume 4,991 are all LD-ready.\n")
  } else {
    cat("All 4,991 new controls have exact alleles, sufficient call rate and consistent EUR AF.\n")
  }
  cat("Next: merge RDS caches and calculate LD, then re-optimize chromosome balance.\n")
}, finally = {
  seqClose(gds)
})
