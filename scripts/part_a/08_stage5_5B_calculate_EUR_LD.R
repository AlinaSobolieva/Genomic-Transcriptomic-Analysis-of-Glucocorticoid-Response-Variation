# DIPLOMA | Part A | Stage 5.5B — genotype-based EUR LD audit
# Input: Stage 5.5A local RDS cache; no GDS/large VCF reading.
# Output: high-LD pair list, per-site LD cluster table and summary.
# Important: this is an LD screening step, NOT final matched background.

work <- Sys.getenv("DIPLOMA_PART_A_WORK", unset = getwd())
outdir <- file.path(work, "STAGE5_MATCHED_BACKGROUND_RESULTS")
cache_path <- file.path(outdir, "step5_5_EUR_dosages_exact.rds")
if (!file.exists(cache_path)) stop("Cannot find local dosage cache: ", cache_path)

ld_window <- 1000000L
ld_r2_threshold <- 0.80
expected_samples <- 503L

cat("Loading 5.5A dosage cache ...\n")
cache <- readRDS(cache_path)
stopifnot(is.list(cache), all(c("targets", "sample_ids", "dosage", "site_report") %in% names(cache)))
targets <- cache$targets
gt <- cache$dosage
stopifnot(is.matrix(gt), nrow(gt) == nrow(targets), ncol(gt) == expected_samples,
          length(cache$sample_ids) == expected_samples,
          sum(targets$TYPE == "CANDIDATE") == 1011L,
          sum(targets$TYPE == "CONTROL") == 30248L)

# We require complete genotypes for this optimized, exact Pearson LD algorithm.
# The 5.5A report says all genotypes are available, but verify the RDS itself.
if (anyNA(gt) || any(!is.finite(gt)) || any(!(gt %in% 0:2))) {
  stop("Dosage cache contains missing/invalid genotypes. Do not impute them as 0. Ask for a missing-aware LD calculation.")
}
if (any(cache$site_report$EUR_N_CALLED != expected_samples)) {
  stop("Some target sites have incomplete EUR call rates. Check the 5.5A audit.")
}

chrom <- sub("^chr", "", as.character(targets$CHROM))
pos <- as.integer(targets$POS_GRCh38)
kind <- as.character(targets$TYPE)
key <- paste(chrom, pos, targets$REF, targets$ALT, sep=":")
stopifnot(!anyNA(pos), all(chrom %in% as.character(1:22)), !anyDuplicated(key))

cat("Preparing standardized genotypes ...\n")
# Standardizing rows by the square root of sum of squared deviations yields
# r = z_i %*% z_j; no approximation, because all 503 individuals are called.
z <- gt
rm(gt)
gc(verbose=FALSE)
storage.mode(z) <- "double"
mu <- rowMeans(z)
z <- sweep(z, 1L, mu, "-")
ss <- rowSums(z * z)
polymorphic <- is.finite(ss) & ss > 0
z <- sweep(z, 1L, ifelse(polymorphic, sqrt(ss), 1), "/")
z[!polymorphic, ] <- 0
rm(mu, ss)
gc(verbose=FALSE)
cat("Polymorphic sites:", sum(polymorphic), "/", length(polymorphic), "\n")

# Compute only local pairs within 1 Mb. Adjacent genomic 1-Mb bins are enough.
# Avoid all-by-all 31k x 31k matrices.
pair_chunks <- list()
chunk_id <- 0L
for (c in as.character(1:22)) {
  idx_chr <- which(chrom == c & polymorphic)
  if (length(idx_chr) < 2L) next
  site_bins <- (pos[idx_chr] - 1L) %/% ld_window
  bin_groups <- split(idx_chr, site_bins)
  bin_names <- as.integer(names(bin_groups))
  for (b in bin_names) {
    A <- bin_groups[[as.character(b)]]
    B <- c(A, bin_groups[[as.character(b + 1L)]])
    if (length(A) == 0L || length(B) == 0L) next
    r2 <- tcrossprod(z[A, , drop=FALSE], z[B, , drop=FALSE])^2
    hits <- which(r2 >= ld_r2_threshold - 1e-12, arr.ind=TRUE)
    if (nrow(hits) == 0L) next
    i <- A[hits[, 1L]]
    j <- B[hits[, 2L]]
    # Each undirected pair is recorded once, and only if its genomic span <= 1 Mb.
    keep <- i < j & abs(pos[j] - pos[i]) <= ld_window
    if (!any(keep)) next
    i <- i[keep]; j <- j[keep]
    chunk_id <- chunk_id + 1L
    pair_chunks[[chunk_id]] <- data.frame(
      i=i, j=j, r2=as.numeric(r2[hits[keep, , drop=FALSE]]),
      stringsAsFactors=FALSE)
  }
  cat("Chromosome", c, "done\n")
}

if (length(pair_chunks)) {
  pairs <- do.call(rbind, pair_chunks)
} else {
  pairs <- data.frame(i=integer(), j=integer(), r2=double())
}
rm(pair_chunks, z)
gc(verbose=FALSE)

if (nrow(pairs)) {
  pair_id <- paste(pairs$i, pairs$j, sep=":")
  if (anyDuplicated(pair_id)) stop("LD pair reported twice: bin pairing bug")
}

# Build an LD graph using all high-r2 local pairs. Components may include
# both controls and candidates, although candidate-control local edges should
# normally be absent after the conservative 1 Mb distance screen.
n <- nrow(targets)
parent <- seq_len(n)
rankv <- integer(n)
root <- function(x) {
  while (parent[x] != x) {
    parent[x] <<- parent[parent[x]]
    x <- parent[x]
  }
  x
}
merge_roots <- function(a, b) {
  ra <- root(a); rb <- root(b)
  if (ra == rb) return(invisible(NULL))
  if (rankv[ra] < rankv[rb]) parent[ra] <<- rb
  else if (rankv[ra] > rankv[rb]) parent[rb] <<- ra
  else { parent[rb] <<- ra; rankv[ra] <<- rankv[ra] + 1L }
  invisible(NULL)
}
if (nrow(pairs)) for (k in seq_len(nrow(pairs))) merge_roots(pairs$i[k], pairs$j[k])
root_ids <- vapply(seq_len(n), root, integer(1))
component_id <- match(root_ids, unique(root_ids))
degree <- tabulate(c(pairs$i, pairs$j), nbins=n)

pair_report <- data.frame(
  CHROM=chrom[pairs$i],
  SITE1_KEY=key[pairs$i], SITE1_TYPE=kind[pairs$i],
  SITE2_KEY=key[pairs$j], SITE2_TYPE=kind[pairs$j],
  DISTANCE_BP=abs(pos[pairs$i] - pos[pairs$j]),
  EUR_R2=round(pairs$r2, 8), EUR_PAIRWISE_SAMPLES=expected_samples,
  stringsAsFactors=FALSE
)
site_report <- data.frame(
  TYPE=kind, rsID=as.character(targets$rsID),
  CHROM=chrom, POS_GRCh38=pos,
  REF=as.character(targets$REF), ALT=as.character(targets$ALT),
  SITE_KEY=key, EUR_N_CALLED=expected_samples,
  EUR_POLYMORPHIC=polymorphic,
  EUR_HIGH_LD_NEIGHBOR_COUNT=degree,
  EUR_LOCAL_LD_COMPONENT_ID=component_id,
  stringsAsFactors=FALSE
)

pair_type <- if (nrow(pair_report)) {
  ifelse(pair_report$SITE1_TYPE=="CANDIDATE" & pair_report$SITE2_TYPE=="CANDIDATE", "CANDIDATE_CANDIDATE",
    ifelse(pair_report$SITE1_TYPE=="CONTROL" & pair_report$SITE2_TYPE=="CONTROL", "CONTROL_CONTROL", "CANDIDATE_CONTROL"))
} else character()
summary <- data.frame(
  METRIC=c("EUR_SAMPLES", "ALL_SITES", "CANDIDATES", "CONTROLS",
           "POLYMORPHIC_SITES", "MONOMORPHIC_SITES", "LOCAL_LD_WINDOW_BP",
           "HIGH_LD_R2_THRESHOLD", "HIGH_LD_PAIRS_TOTAL",
           "HIGH_LD_CANDIDATE_CANDIDATE", "HIGH_LD_CONTROL_CONTROL",
           "HIGH_LD_CANDIDATE_CONTROL", "SITES_WITH_HIGH_LD_NEIGHBOR",
           "CONTROL_COMPONENTS", "CANDIDATE_COMPONENTS"),
  VALUE=as.character(c(expected_samples, n,
          sum(kind=="CANDIDATE"), sum(kind=="CONTROL"),
          sum(polymorphic), sum(!polymorphic), ld_window, ld_r2_threshold,
          nrow(pair_report), sum(pair_type=="CANDIDATE_CANDIDATE"),
          sum(pair_type=="CONTROL_CONTROL"), sum(pair_type=="CANDIDATE_CONTROL"),
          sum(degree>0), length(unique(component_id[kind=="CONTROL"])),
          length(unique(component_id[kind=="CANDIDATE"])))),
  stringsAsFactors=FALSE
)

write.table(pair_report, file=file.path(outdir, "step5_5B_EUR_high_LD_pairs.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE, na="")
write.table(site_report, file=file.path(outdir, "step5_5B_EUR_LD_sites.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE, na="")
write.table(summary, file=file.path(outdir, "step5_5B_LD_summary.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE, na="")

cat("\n=== STAGE 5.5B EUR LD SCREEN COMPLETE ===\n")
print(summary, row.names=FALSE)
cat("Saved: step5_5B_LD_summary.tsv, step5_5B_EUR_high_LD_pairs.tsv, step5_5B_EUR_LD_sites.tsv\n")
cat("IMPORTANT: local LD screening is not LD-density matching. The marker set was sampled differently around candidate sites.\n")
cat("NEXT: validate LD-density comparability, perform final candidate-control matching and balance diagnostics.\n")
