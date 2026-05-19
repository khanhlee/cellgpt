scalematrix <- function(data) {
  cm <- rowMeans(data)
  csd <- sqrt((rowMeans(data*data) - cm^2) / (ncol(data) - 1) * ncol(data))
  (data - cm) / csd
}

lapply(c("dplyr","Seurat","HGNChelper","openxlsx"), library, character.only = T)
#source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R"); source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")
download.file(
  "https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R",
  destfile = "gene_sets_prepare.R",
  method = "curl"
)
download.file(
  "https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R",
  destfile = "sctype_score_.R",
  method = "curl"
)
source("/data1/xty/zwm/gene_sets_prepare.R")
source("/data1/xty/zwm/sctype_score_.R")
source('/data1/xty/zwm/sctype_score.R')

af <- list.files('/data1/xty/zwm/TS/norm')
dir.create('/data1/xty/zwm/TS/sctype/res', recursive = TRUE, showWarnings = FALSE)
for (f in af) {
  a <- readRDS(paste0('/data1/xty/zwm/TS/meta/',f))
  d <- readRDS(paste0('/data1/xty/zwm/TS/norm/',f))
  
  d <- scalematrix(d)
  # get cell-type-specific gene sets from our in-built database (DB)
  gs_list = gene_sets_prepare("/data1/xty/zwm/ScTypeDB_full.xlsx", "All") # e.g. Immune system, Liver, Pancreas, Kidney, Eye, Brain
  rt <- system.time({
    es.max = sctype_score(scRNAseqData = d, scaled = TRUE, gs = gs_list$gs_positive, gs2 = gs_list$gs_negative)
    clu <- a[match(colnames(es.max),a[,1]),'cell_ontology_class']
    ss <- rowsum(t(es.max),clu)
    ct <- colnames(ss)[apply(ss,1,which.max)]
    ct <- data.frame(orict=rownames(ss),predct=ct)
  })
  f <- sub('.rds','',f)
  dir.create(paste0('/data1/xty/zwm/TS/sctype/res/',f))
  saveRDS(rt,file=paste0('/data1/xty/zwm/TS/sctype/res/',f,'/time.rds'))
  saveRDS(ct,file=paste0('/data1/xty/zwm/TS/sctype/res/',f,'/res.rds'))
  # k <- unique(a[,c('cluster','celltype')])
  # res <- cbind(ct,k[match(as.numeric(rownames(ss)),k[,1]),2])
}