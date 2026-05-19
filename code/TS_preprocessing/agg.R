# ------SingleR_TS.csv------
af <- list.files('/data1/xty/zwm/TS/SingleR/res/')
d <- do.call(rbind,sapply(af,function(f) {
  k <- readRDS(paste0('/data1/xty/zwm/TS/SingleR/res/',f,'/res.rds'))
  data.frame(dataset='TS',tissue=sub('_',' ',f),celltype=k[,1],annotation=k[,2])
},simplify = F))

write.csv(d,file='/data1/xty/zwm/TS/SingleR_TS.csv',row.names=F)

# ------sctype_TS.csv------
af <- list.files('/data1/xty/zwm/TS/sctype/res/')
d <- do.call(rbind,sapply(af,function(f) {
  k <- readRDS(paste0('/data1/xty/zwm/TS/sctype/res/',f,'/res.rds'))
  data.frame(dataset='TS',tissue=sub('_',' ',f),celltype=k[,1],annotation=k[,2])
},simplify = F))

write.csv(d,file='/data1/xty/zwm/TS/sctype_TS.csv',row.names=F)

# ------template_TS.csv------
af <- list.files('/data1/xty/zwm/TS/diff/res')
res <- NULL
for (f in af) {
  d <- readRDS(paste0('/data1/xty/zwm/TS/diff/res/',f))	
  for (n in 10) {
    tmp <- tapply(d$gene,list(d$cluster),function(i) paste0(i[1:n],collapse=','))
    res <- rbind(res,data.frame(dataset=paste0('TS'),tissue=sub('.rds','',f),celltype=names(tmp),marker=unname(tmp),stringsAsFactors = F))
  }
}

write.csv(res,file='/data1/xty/zwm/TS/template_TS.csv',row.names=F)