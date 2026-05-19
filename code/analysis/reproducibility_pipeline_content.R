suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)  
  library(ggsci)
})

options(scipen = 999, warn = 1)

r <- fread('data/pipeline_reproducibility_TS.csv', data.table = FALSE)

name_map <- c(
  "gpt4_annotation_agreement" = "GPT-4",
  "SingleR_annotation_agreement" = "SingleR",
  "ScType_annotation_agreement" = "ScType"
)

for (old in names(name_map)) {
  if (old %in% names(r)) {
    names(r)[names(r) == old] <- name_map[old]
  }
}

score_cols <- intersect(name_map, names(r)) 
stopifnot(length(score_cols) > 0)

tab_list <- lapply(score_cols, function(col) {
  vv <- r[[col]]
  vv <- vv[!is.na(vv)]
  if (length(vv) == 0) return(NULL)
  v <- table(vv); v <- v / sum(v)
  data.frame(
    method = col,
    score  = as.character(names(v)),
    count  = as.numeric(v),
    stringsAsFactors = FALSE
  )
})
tab_list <- Filter(Negate(is.null), tab_list)
d <- do.call(rbind, tab_list)

pd <- data.frame(
  method = score_cols,
  score  = sapply(score_cols, function(col) mean(r[[col]], na.rm = TRUE)),
  stringsAsFactors = FALSE
)

d$agreement <- factor(
  ifelse(d$score == '0', 'Mismatch',
         ifelse(d$score == '1', 'Fully match', 'Partially match')),
  levels = rev(c('Fully match','Partially match','Mismatch'))
)

d$cb  <- d$method
pd$cb <- pd$method

d$cb  <- factor(d$cb,  levels = pd$cb)
pd$cb <- factor(pd$cb, levels = pd$cb)

base_cols <- pal_npg(palette = "nrc")(length(score_cols))
method_colors <- setNames(base_cols, score_cols)

method_colors["GPT-4"]  <- "pink1" 
method_colors["SingleR"]  <- "skyblue"  
method_colors["ScType"] <- "#A4C639" 

p <- ggplot() +
  geom_bar(
    data = d,
    aes(x = count, y = cb, fill = cb, alpha = agreement), 
    stat = 'identity'
  ) +
  geom_point(
    data = pd,
    aes(x = score, y = cb),
    size = 1.5
  ) +
  xlab('Proportion') + ylab('Consistency') +
  theme(
    axis.line        = element_line(), 
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    legend.position    = 'top',
    legend.box         = 'vertical',
    legend.key.width   = unit(0.3, "cm"),
    legend.key.height  = unit(0.3, "cm"),
    legend.text        = element_text(size = 6, margin = margin(l = 2)),
    legend.spacing.x   = unit(0.05, "cm"),
    legend.spacing.y   = unit(0.05, "cm"),
    legend.box.margin  = margin(1, 0, 1, 0),
    legend.margin      = margin(0, 0, 0, 0),
    plot.margin      = grid::unit(c(0.1, 2, 0.1, 0.1), "cm"),
    #axis.text.x      = element_text(size = 10.5),
    #axis.text.y      = element_text(size = 10.5, lineheight = 1.5),
    legend.title     = element_blank()
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.02))) +
  scale_fill_manual(
    values = method_colors,
    breaks = score_cols,
    name   = "Annotation column"
  )

stopifnot(nrow(d) > 0L, nrow(pd) > 0L)

outfile_pdf <- file.path('Reproducibility.pdf')
try(unlink(outfile_pdf), silent = TRUE)
ggplot2::ggsave(
  filename  = outfile_pdf,
  plot      = p,
  width     = 3, height = 2,
  device    = grDevices::cairo_pdf, 
  limitsize = FALSE
)