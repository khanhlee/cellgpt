setDTthreads(threads = 99)
dir.create('/data1/xty/zwm/TS/norm',  recursive = TRUE, showWarnings = FALSE)
af <- list.files('/data1/xty/zwm/TS/count')
ef <- list.files('/data1/xty/zwm/TS/norm')
af <- setdiff(af,ef)
for (f in af) {
  d <- readRDS(paste0('/data1/xty/zwm/TS/count/',f))
  d <- t(log2(t(d)/colSums(d)*10000+1))	
  saveRDS(d,file=paste0('/data1/xty/zwm/TS/norm/',f))
}