library(Seurat)
library(SeuratObject)
library(future)
plan(sequential)

meta_dir <- '/data1/xty/zwm/TS/meta'
norm_dir <- '/data1/xty/zwm/TS/norm'
res_dir  <- '/data1/xty/zwm/TS/diff/res'

dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

af <- list.files(norm_dir)

for (f in af) {
  if (file.exists(paste0(res_dir, "/", f))) {
    next
  }
  
  ct <- readRDS(paste0('/data1/xty/zwm/TS/meta/', f))
  d  <- readRDS(paste0('/data1/xty/zwm/TS/norm/', f))  
  
  k <- CreateSeuratObject(counts = d)
  k@meta.data$orig.ident <- ct$cell_ontology_class
  Idents(k) <- k@meta.data$orig.ident

  k[["RNA"]] <- SeuratObject::SetAssayData(
    k[["RNA"]],
    layer    = "data",
    new.data = as(d, "dgCMatrix")
  )
  
  message("Layers: ", paste(Layers(k[["RNA"]]), collapse = ", "))

  g <- FindAllMarkers(
    k,
    test.use        = "wilcox", 
    min.pct         = 0.10,
    logfc.threshold = 0.25,
    slot            = "data"
  )
  
  saveRDS(g, file = paste0('/data1/xty/zwm/TS/diff/res/', f))
}
