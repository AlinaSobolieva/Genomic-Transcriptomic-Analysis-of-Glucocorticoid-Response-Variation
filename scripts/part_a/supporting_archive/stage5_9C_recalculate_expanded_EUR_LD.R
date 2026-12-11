# DIPLOMA | Part A | Stage 5.9C | 2026-11-05
# Full recalculation of EUR local LD from the 5.5A and 5.9B RDS caches.
# Does NOT reread large GDS or GDU VCF. Does NOT perform significance testing.
# Corrected algorithm: for adjacent 1-Mb bins, consider ALL cross-bin row pairs,
# not merely pairs with an increasing original row index.
# Required base R only. Outputs are placed in a NEW directory.

work <- Sys.getenv("DIPLOMA_PART_A_WORK", unset = getwd())
base_dir <- file.path(work, "STAGE5_MATCHED_BACKGROUND_RESULTS")
new_dir <- file.path(base_dir, "STAGE5_9B_NEW_EUR_DOSAGES")
outdir <- file.path(base_dir, "STAGE5_9C_EXPANDED_EUR_LD")
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

old_path <- file.path(base_dir, "step5_5_EUR_dosages_exact.rds")
new_path <- file.path(new_dir, "step5_9B_new_EUR_dosages_exact.rds")
prev_pairs_path <- file.path(base_dir, "step5_5B_EUR_high_LD_pairs.tsv")
selected_path <- file.path(base_dir, "STAGE5_7_CHROMOSOME_BALANCE",
                           "matched_background_chromosome_improved_provisional.tsv")
needed <- c(old_path, new_path, prev_pairs_path, selected_path)
if (!all(file.exists(needed))) {
  stop("Missing required input(s):\n", paste(needed[!file.exists(needed)], collapse="\n"))
}

cat("Reading two EUR dosage caches ...\n")
old <- readRDS(old_path)
new <- readRDS(new_path)
stopifnot(is.list(old), is.list(new), is.matrix(old$dosage),
          is.matrix(new$dosage), nrow(old$dosage)==31259L,
          nrow(new$dosage)==4991L, ncol(old$dosage)==503L,
          ncol(new$dosage)==503L,
          length(old$sample_ids)==503L, length(new$sample_ids)==503L,
          identical(as.character(old$sample_ids), as.character(new$sample_ids)),
          identical(colnames(old$dosage), colnames(new$dosage)))

if (anyNA(old$dosage) || anyNA(new$dosage) ||
    any(!(old$dosage %in% 0:2)) || any(!(new$dosage %in% 0:2))) {
  stop("Missing/invalid genotypes detected. This optimized LD method requires complete 0/1/2 dosages.")
}
if (any(old$site_report$EUR_N_CALLED != 503L) ||
    any(new$audit$EUR_N_CALLED != 503L) ||
    any(new$audit$MATCHED_EXACT_RECORDS != 1L) ||
    any(new$audit$AF_DISCORDANT) ||
    any(new$audit$CALLED_COUNT_DISCORDANT)) {
  stop("Unexpected QC result in dosage cache: check 5.5A and 5.9B audits.")
}

old_meta <- old$targets
new_meta <- new$targets
old_chr <- sub("^chr", "", as.character(old_meta$CHROM))
new_chr <- sub("^chr", "", as.character(new_meta$CHROM))
old_pos <- as.integer(old_meta$POS_GRCh38)
new_pos <- as.integer(new_meta$POS)
old_key <- paste(old_chr, old_pos, toupper(old_meta$REF), toupper(old_meta$ALT), sep=":")
new_key <- paste(new_chr, new_pos, toupper(new_meta$REF), toupper(new_meta$ALT), sep=":")
if (!identical(new_key, as.character(new_meta$KEY)) ||
    anyDuplicated(c(old_key, new_key)) ||
    !all(c(old_chr, new_chr) %in% as.character(1:22)) ||
    anyNA(c(old_pos, new_pos))) {
  stop("Invalid or duplicate exact CHROM:POS:REF:ALT keys across RDS caches.")
}
stopifnot(sum(old_meta$TYPE=="CANDIDATE")==1011L,
          sum(old_meta$TYPE=="CONTROL")==30248L)

key <- c(old_key, new_key)
chrom <- c(old_chr, new_chr)
pos <- c(old_pos, new_pos)
kind <- c(as.character(old_meta$TYPE), rep("CONTROL", length(new_key)))
rsid <- c(as.character(old_meta$rsID), rep(NA_character_, length(new_key)))
expected_total <- 36250L
stopifnot(length(key)==expected_total, length(chrom)==expected_total)

cat("Combining", nrow(old$dosage), "old +", nrow(new$dosage),
    "new sites for", ncol(old$dosage), "EUR individuals ...\n")
# A merged RDS is useful for reproducibility of subsequent analysis.
combined_gt <- rbind(old$dosage, new$dosage)
colnames(combined_gt) <- as.character(old$sample_ids)
saveRDS(list(site_key=key, chrom=chrom, pos=pos, type=kind,
             rsID=rsid, sample_ids=as.character(old$sample_ids), dosage=combined_gt),
        file=file.path(outdir, "step5_9C_EUR_merged_dosages.rds"), compress="gzip")
rm(old, new, old_meta, new_meta)
gc(verbose=FALSE)

window_bp <- 1000000L
r2_threshold <- 0.8
n <- length(key)
cat("Standardizing EUR genotypes ...\n")
z <- combined_gt
rm(combined_gt)
storage.mode(z) <- "double"
means <- rowMeans(z)
z <- sweep(z, 1L, means, "-")
ss <- rowSums(z*z)
polymorphic <- is.finite(ss) & ss > 0
z <- sweep(z, 1L, ifelse(polymorphic, sqrt(ss), 1.0), "/")
z[!polymorphic, ] <- 0
rm(means, ss)
gc(verbose=FALSE)

# IMPORTANT: In old script 5.5B, i<j was used also for adjacent bins.
# Candidate rows are NOT sorted by position, so that could silently miss LD edges.
# Here we handle same-bin and next-bin blocks separately and canonicalize indices.
pair_chunks <- list()
chunk_n <- 0L
num_compared <- 0
add_block <- function(A, B, within) {
  if (length(A)==0L || length(B)==0L) return(invisible(NULL))
  r2 <- tcrossprod(z[A, , drop=FALSE], z[B, , drop=FALSE])^2
  if (within) {
    # Identical sites on the diagonal are discarded.
    hits <- which(upper.tri(r2, diag=FALSE) & r2 >= r2_threshold-1e-12,
                  arr.ind=TRUE)
  } else {
    hits <- which(r2 >= r2_threshold-1e-12, arr.ind=TRUE)
  }
  if (nrow(hits)==0L) return(invisible(NULL))
  ia <- A[hits[,1L]]
  ib <- B[hits[,2L]]
  keep <- ia != ib & abs(pos[ia]-pos[ib]) <= window_bp
  if (!any(keep)) return(invisible(NULL))
  ia <- ia[keep]
  ib <- ib[keep]
  vals <- r2[hits[keep,,drop=FALSE]]
  chunk_n <<- chunk_n + 1L
  pair_chunks[[chunk_n]] <<- data.frame(
    i=pmin(ia,ib), j=pmax(ia,ib), r2=as.numeric(vals))
  invisible(NULL)
}

cat("Recomputing EUR LD in 1-Mb windows on all", n, "sites ...\n")
for (chr in as.character(1:22)) {
  ix <- which(chrom==chr & polymorphic)
  if (length(ix)<2L) next
  bins <- split(ix, (pos[ix]-1L) %/% window_bp)
  for (b in as.integer(names(bins))) {
    A <- bins[[as.character(b)]]
    # Same bin: upper triangular block (one undirected pair each).
    num_compared <- num_compared + length(A)*(length(A)-1)/2
    if (length(A)>=2L) add_block(A,A,TRUE)
    # Adjacent next bin: all cross-bin pairs irrespective of row order.
    B <- bins[[as.character(b+1L)]]
    if (!is.null(B) && length(B)) {
      num_compared <- num_compared + length(A)*length(B)
      add_block(A,B,FALSE)
    }
  }
  cat("  chr", chr, "done\n")
}
rm(z)
gc(verbose=FALSE)

if (length(pair_chunks)) {
  pairs <- do.call(rbind,pair_chunks)
} else {
  pairs <- data.frame(i=integer(),j=integer(),r2=double())
}
rm(pair_chunks)
if (nrow(pairs)) {
  pid <- paste(pairs$i, pairs$j, sep="|")
  if (anyDuplicated(pid)) stop("Duplicate LD pair in corrected bin calculation")
}

cat("Building LD graph ...\n")
parent <- seq_len(n)
rankv <- integer(n)
find_root <- function(x) {
  while (parent[x]!=x) {
    parent[x] <<- parent[parent[x]]
    x <- parent[x]
  }
  x
}
union_roots <- function(a,b) {
  ra <- find_root(a); rb <- find_root(b)
  if (ra==rb) return(invisible(NULL))
  if (rankv[ra]<rankv[rb]) parent[ra] <<- rb
  else if (rankv[ra]>rankv[rb]) parent[rb] <<- ra
  else {
    parent[rb] <<- ra
    rankv[ra] <<- rankv[ra]+1L
  }
  invisible(NULL)
}
if (nrow(pairs)) {
  for (k in seq_len(nrow(pairs))) union_roots(pairs$i[k],pairs$j[k])
}
roots <- vapply(seq_len(n),find_root,integer(1))
comp_id <- match(roots,unique(roots))
degree <- tabulate(c(pairs$i,pairs$j),nbins=n)

report <- data.frame(
  CHROM=chrom[pairs$i],
  SITE1_KEY=key[pairs$i],SITE1_TYPE=kind[pairs$i],
  SITE2_KEY=key[pairs$j],SITE2_TYPE=kind[pairs$j],
  DISTANCE_BP=abs(pos[pairs$i]-pos[pairs$j]),
  EUR_R2=round(pairs$r2,8), EUR_PAIRWISE_SAMPLES=503L,
  stringsAsFactors=FALSE)
site_report <- data.frame(
  TYPE=kind, rsID=rsid, CHROM=chrom, POS_GRCh38=pos,
  SITE_KEY=key, EUR_N_CALLED=503L,
  EUR_POLYMORPHIC=polymorphic,
  EUR_HIGH_LD_NEIGHBOR_COUNT=degree,
  EUR_LOCAL_LD_COMPONENT_ID=comp_id,
  stringsAsFactors=FALSE)

# Backward compatibility audit: every edge reported by 5.5B must be present.
prev <- read.delim(prev_pairs_path,stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(all(c("SITE1_KEY","SITE2_KEY") %in% names(prev)))
prev_ids <- paste(pmin(prev$SITE1_KEY,prev$SITE2_KEY),
                  pmax(prev$SITE1_KEY,prev$SITE2_KEY),sep="|")
old_old_mask <- pairs$i<=31259L & pairs$j<=31259L
old_ids_new <- paste(pmin(key[pairs$i[old_old_mask]],key[pairs$j[old_old_mask]]),
                     pmax(key[pairs$i[old_old_mask]],key[pairs$j[old_old_mask]]),sep="|")
missing_old_edges <- sum(!prev_ids %in% old_ids_new)
newly_recovered_old_edges <- sum(!old_ids_new %in% prev_ids)
if (missing_old_edges>0L) {
  stop("Some previously reported LD edges were NOT reproduced: ",missing_old_edges,
       ". Check order and RDS input consistency.")
}

# Check original selected 987-candidate / 7896-control panel against CORRECTED LD.
selected <- read.delim(selected_path,stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(all(c("candidate_SITE_KEY","control_SITE_KEY") %in% names(selected)),
          nrow(selected)==7896L)
selected_candidates <- unique(as.character(selected$candidate_SITE_KEY))
selected_controls <- unique(as.character(selected$control_SITE_KEY))
stopifnot(length(selected_candidates)==987L,length(selected_controls)==7896L,
          all(c(selected_candidates,selected_controls) %in% key))
cand_pair <- report$SITE1_KEY %in% selected_candidates &
             report$SITE2_KEY %in% selected_candidates
ctrl_pair <- report$SITE1_KEY %in% selected_controls &
             report$SITE2_KEY %in% selected_controls
cross_pair <- (report$SITE1_KEY %in% selected_candidates &
               report$SITE2_KEY %in% selected_controls) |
              (report$SITE1_KEY %in% selected_controls &
               report$SITE2_KEY %in% selected_candidates)
conflicts <- report[cand_pair | ctrl_pair | cross_pair,,drop=FALSE]
conflicts$SELECTED_PANEL_CONFLICT_TYPE <- ifelse(
  cand_pair[cand_pair | ctrl_pair | cross_pair],"SELECTED_CANDIDATES",
  ifelse(ctrl_pair[cand_pair | ctrl_pair | cross_pair],
         "SELECTED_CONTROLS","CANDIDATE_CONTROL"))

pair_type <- ifelse(report$SITE1_TYPE=="CANDIDATE" &
                    report$SITE2_TYPE=="CANDIDATE","CANDIDATE_CANDIDATE",
             ifelse(report$SITE1_TYPE=="CONTROL" &
                    report$SITE2_TYPE=="CONTROL","CONTROL_CONTROL",
                    "CANDIDATE_CONTROL"))
metrics <- c(
  EUR_SAMPLES=503L, ALL_SITES=n,
  ORIGINAL_CANDIDATE_SITES=sum(kind=="CANDIDATE"),
  ORIGINAL_CONTROL_SITES=sum(kind=="CONTROL")-4991L,
  NEW_CONTROL_SITES=4991L,
  POLYMORPHIC_SITES=sum(polymorphic),
  MONOMORPHIC_SITES=sum(!polymorphic),
  LOCAL_LD_WINDOW_BP=window_bp,
  HIGH_LD_R2_THRESHOLD=r2_threshold,
  HIGH_LD_PAIRS_TOTAL=nrow(report),
  HIGH_LD_CANDIDATE_CANDIDATE=sum(pair_type=="CANDIDATE_CANDIDATE"),
  HIGH_LD_CONTROL_CONTROL=sum(pair_type=="CONTROL_CONTROL"),
  HIGH_LD_CANDIDATE_CONTROL=sum(pair_type=="CANDIDATE_CONTROL"),
  OLD_5_5B_REPORTED_PAIRS=length(prev_ids),
  OLD_OLD_EDGES_RECOVERED_IN_5_9C=newly_recovered_old_edges,
  OLD_5_5B_EDGES_NOT_REPRODUCED=missing_old_edges,
  SELECTED_CANDIDATES=length(selected_candidates),
  SELECTED_CONTROLS=length(selected_controls),
  SELECTED_CANDIDATE_CONFLICT_PAIRS=sum(cand_pair),
  SELECTED_CONTROL_CONFLICT_PAIRS=sum(ctrl_pair),
  SELECTED_CANDIDATE_CONTROL_CONFLICT_PAIRS=sum(cross_pair),
  SELECTED_CONTROLS_UNIQUE_LD_COMPONENTS=length(unique(comp_id[match(selected_controls,key)])),
  SELECTED_CANDIDATES_UNIQUE_LD_COMPONENTS=length(unique(comp_id[match(selected_candidates,key)])),
  LD_COMPARISON_PAIRS_BEFORE_DISTANCE_FILTER=num_compared)
summary <- data.frame(METRIC=names(metrics),VALUE=as.character(metrics),
                      stringsAsFactors=FALSE)

write.table(report,file=file.path(outdir,"step5_9C_EUR_high_LD_pairs_expanded.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE,na="")
write.table(site_report,file=file.path(outdir,"step5_9C_EUR_LD_sites_expanded.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE,na="")
write.table(summary,file=file.path(outdir,"step5_9C_LD_summary.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE,na="")
write.table(conflicts,file=file.path(outdir,"step5_9C_selected_panel_LD_conflicts.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE,na="")

cat("\n=== STAGE 5.9C EXPANDED EUR LD RECOMPUTATION COMPLETE ===\n")
print(summary,row.names=FALSE)
cat("Output folder:",outdir,"\n")
if (sum(cand_pair)>0L || sum(ctrl_pair)>0L || sum(cross_pair)>0L) {
  cat("IMPORTANT: High-LD conflicts detected in the OLD provisional panel. Re-select LD representatives / controls.\n")
} else {
  cat("Old provisional panel passes corrected local high-LD screening, still NOT a final matched background.\n")
}
cat("Caution: screen on selected loci does NOT establish equivalent LD density, full genomic callability, or lack of long-range LD.\n")
cat("NEXT: evaluate corrected results, then re-optimize chromosome matching without using GDU-EUR delta-AF.\n")
