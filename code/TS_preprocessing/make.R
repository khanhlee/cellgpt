af <- list.files('/data1/xty/zwm/TS/diff/res')
res <- NULL
for (f in af) {
  d <- readRDS(paste0('/data1/xty/zwm/TS/diff/res',f))	
  for (n in c(10,20,30)) {
    tmp <- tapply(d$gene,list(d$cluster),function(i) paste0(i[1:n],collapse=','))
    res <- rbind(res,data.frame(dataset=paste0('tabulasapiens_top',n),tissue=sub('.rds','',f),celltype=names(tmp),marker=unname(tmp),stringsAsFactors = F))
  }
}

write.csv(res,file='/data1/xty/zwm/TS/template.csv',row.names=F)