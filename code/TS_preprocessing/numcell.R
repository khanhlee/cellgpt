library(data.table)
# Run from the TS raw data directory containing meta.tsv
d <- fread('meta.tsv',data.table=F)
for (k in unique(d$organ_tissue)) {
  id <- which(d$organ_tissue==k)
  sd <- d[id,]
  saveRDS(sd,file=paste0('meta/',k,'.rds'))
}

tsf <- list.files('meta/')
ts <- sapply(tsf,function(sf) {
  table(readRDS(paste0('meta/',sf))$cell_ontology_class)
},simplify = F)
ts <- do.call(rbind,sapply(names(ts),function(i) {
  data.frame(dataset='tabulasapiens',tissue=sub('.rds','',i),celltype=names(ts[[i]]),number=as.vector(ts[[i]]),stringsAsFactors = F)
},simplify = F))

d <- rbind(ts)
saveRDS(d,file='numcell_TS.rds')