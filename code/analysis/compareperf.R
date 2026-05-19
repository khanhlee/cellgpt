rm(list = ls())
options(warn = 1)

# Switch infile/outfile between strict and graded as needed:
# For Fig 3 (method comparison): use data_different_anno_methods*.csv
# For Fig 6 (capacity x prompt):  use optimal_parameters*.csv
infile  <- "data/data_different_anno_methods_strict.csv"
#infile <- "data/data_different_anno_methods.csv"
#infile <- "data/optimal_parameters_strict.csv"
#infile <- "data/optimal_parameters.csv"
outfile <- "output/Fig5_strict.pdf"
#outfile <- "output/Fig5_graded.pdf"
#outfile <- "output/Fig6_strict.pdf"
#outfile <- "output/Fig6_graded.pdf"

suppressMessages({
  library(data.table)
  library(ggplot2)
})

r <- fread(infile, data.table = FALSE)

agree_cols <- grep("_agreement$", names(r), value = TRUE)
r2 <- r[, c("dataset", agree_cols)]

blank_to_na <- function(x) { x[!is.na(x) & trimws(x) == ""] <- NA; x }
for (cn in agree_cols[grepl("^(SingleR|ScType)_agreement$", agree_cols)]) {
  r2[[cn]] <- blank_to_na(r2[[cn]])
}

d <- sapply(agree_cols, function(col) tapply(r2[[col]], r2$dataset, mean, na.rm = TRUE))

rownames(d)[rownames(d) == "literature"] <- "Literature"
rownames(d)[rownames(d) == "mammal"] <- "Non-model mammal"
rownames(d)[rownames(d) == "coloncancer"] <- "Coloncancer"
rownames(d)[rownames(d) == "lungcancer"] <- "Lungcancer"

d <- rbind(d, "Mean" = colMeans(d, na.rm = TRUE))

md <- data.table::as.data.table(as.data.frame(d), keep.rownames = "dataset")
md <- data.table::melt(md, id.vars = "dataset", variable.name = "method", value.name = "score")
md$score <- round(md$score, 2)

md$method <- sub("_agreement$", "", md$method)
map_name <- c("gpt3.5" = "GPT-3.5", "gpt4"   = "GPT-4", "gpt4o"  = "GPT-4o", "gpt5"   = "GPT-5", "SingleR"= "SingleR", "ScType" = "ScType")
#map_name <- c(
#  "gpt5+repeated" = "GPT-5 + Repeated",
#  "gpt5+basic"   = "GPT-5 + Basic",
#  "gpt4+repeated"  = "GPT-4 + Repeated",
#  "gpt4+basic"   = "GPT-4 + Basic"
#)

md$method <- ifelse(md$method %in% names(map_name), map_name[md$method], md$method)

#ord_dataset <- names(sort(tapply(md$score, md$dataset, mean, na.rm = TRUE)))
#md$dataset  <- factor(md$dataset, levels = ord_dataset)
dataset_order <- c("HCL", "Azimuth", "GTEx", "MCA", "Coloncancer", "TS", "BCL", "Lungcancer", "Literature", "Non-model mammal", "Mean")
md$dataset <- factor(md$dataset, levels = intersect(dataset_order, unique(md$dataset)))
method_order <- c("GPT-5","GPT-4o","GPT-4","GPT-3.5","SingleR","ScType")
#method_order <- c("GPT-5 + Repeated","GPT-5 + Basic","GPT-4 + Repeated","GPT-4 + Basic")
md$method    <- factor(md$method, levels = intersect(method_order, unique(md$method)))

md_nona <- md[!is.na(md$score), ]

p <- ggplot(md_nona, aes(x = method, y = dataset, fill = score, label = score)) +
  geom_tile(color = NA) +  
  geom_text(aes(label = sprintf("%.2f", score)), size = 2) +                             
  scale_fill_gradient2(low = "white", high = "pink1", midpoint = 0, name = "Strict\nAverage Score") +
  # pink1 skyblue Strict\nAverage Score
  #xlab("Methods") +
  xlab("Versions + Prompt Strategies") +
  ylab("Datasets") +                
  theme_classic(base_size = 8) +                  
  theme(
    legend.position = "right",
    legend.title = element_text(size = 6, hjust = 0.5),         
    legend.text  = element_text(size = 5),        
    legend.spacing = unit(0.1, "cm"),
    legend.key.size = unit(0.25, "cm"),
    axis.text.x  = element_text(size = 6),
    axis.text.y  = element_text(size = 6),
    axis.title.x = element_text(size = 7, margin = margin(t = 5)),
    axis.title.y = element_text(size = 7, margin = margin(r = 5)),
    axis.ticks   = element_line(linewidth = 0.3),
    panel.grid   = element_blank()
  ) +
  scale_x_discrete(expand = expansion(mult = c(0.18, 0.03)))

try(unlink(outfile), silent = TRUE)
ggplot2::ggsave(
  filename  = outfile,
  plot      = p,
  width     = 5, height = 2,
  device    = grDevices::cairo_pdf, 
  limitsize = FALSE
)