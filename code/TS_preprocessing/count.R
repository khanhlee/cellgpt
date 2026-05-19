library(data.table)
d <- fread('/data1/xty/zwm/TS/meta.tsv',data.table=F)
m <- fread('/data1/xty/zwm/TS/exprMatrix.tsv.gz',data.table=F)
rownames(m) <- m[,1]
m <- as.matrix(m[,-1])
dir.create('/data1/xty/zwm/TS/meta', recursive = TRUE, showWarnings = FALSE)
dir.create('/data1/xty/zwm/TS/count',  recursive = TRUE, showWarnings = FALSE)
for (k in unique(d$organ_tissue)) {
  id <- which(d$organ_tissue==k)
  sd <- d[id,]
  sm <- m[,id]
  saveRDS(sd,file=paste0('/data1/xty/zwm/TS/meta/',k,'.rds'))
  saveRDS(sm,file=paste0('/data1/xty/zwm/TS/count/',k,'.rds'))
}