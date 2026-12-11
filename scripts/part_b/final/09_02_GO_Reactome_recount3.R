# FINAL functional enrichment: recount3 DESeq2 log2FC groups, GO BP and Reactome.
# This MUST be run locally in RStudio; old idxstats-based GO is not reused.
# RStudio: setwd('.../glucocorticoid-response-research'); source('scripts/part_b/final/09_02_GO_Reactome_recount3.R')
options(stringsAsFactors=FALSE)
root <- normalizePath(Sys.getenv('DIPLOMA_ROOT', unset=getwd()),winslash='/',mustWork=TRUE)
p1 <- file.path(root,'results/tables/B_log2FC_temporal_clusters_RECOUNT3.tsv.gz')
p2 <- file.path(root,'results/tables/B_gene_level_full_25074_times_LRT.tsv.gz')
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
out <- file.path(root,'results/tables/GO_Reactome_RECOUNT3')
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
