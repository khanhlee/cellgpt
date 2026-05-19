# Run from project root (Capstone_CC/)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)   # for unit()
})

options(scipen = 999, warn = 1)

melt_from_matrix <- function(mat) {
  if (is.null(mat) || length(mat) == 0) {
    return(data.frame(cb=character(), score=character(), count=numeric()))
  }
  df <- data.frame(
    cb = rownames(mat),
    as.data.frame.matrix(mat),
    check.names = FALSE
  )
  dt <- as.data.table(df)
  data.table::melt(dt, id.vars = "cb", variable.name = "score", value.name = "count")
}

r <- fread('all_data.csv', data.table = FALSE)

r$tissue[is.na(r$tissue) | r$tissue == 'NA'] <- 'Mixed tissue'

r$dataset[r$dataset == 'literature'] <- 'Literature'
r$dataset[r$dataset == 'mammal'] <- 'Non-model mammal'

cb <- paste0(r$dataset, ':', r$tissue)
cb[cb == 'BCL:B cell lymphoma'] <- 'BCL'
cb[cb == 'coloncancer:colon cancer'] <- 'colon cancer'
cb[cb == 'lungcancer:lung cancer and brain metastasis'] <- 'lung cancer'
r$cb <- cb

tab_list_A <- lapply(unique(r$cb), function(i) {
  vv <- r$gpt4_agreement[r$cb == i]
  vv <- vv[!is.na(vv)]
  if (length(vv) == 0) return(NULL)
  v <- table(vv); v <- v / sum(v)
  data.frame(
    dataset = sub(':.*', '', i),
    tissue  = sub('.*:', '', i),
    score   = as.character(names(v)),
    count   = as.vector(v),
    stringsAsFactors = FALSE
  )
})
tab_list_A <- Filter(Negate(is.null), tab_list_A)
d1 <- do.call(rbind, tab_list_A)

score_A <- sapply(unique(r$cb), function(i) mean(r$gpt4_agreement[r$cb == i], na.rm = TRUE))

d1$cb <- paste0(d1$dataset, ':', d1$tissue)
d1$cb[d1$cb == 'BCL:BCL'] <- 'BCL'
d1$cb[d1$cb == 'colon cancer:colon cancer'] <- 'colon cancer'
d1$cb[d1$cb == 'lung cancer:lung cancer'] <- 'lung cancer'

d1$agreement <- factor(
  ifelse(d1$score == '0', 'Mismatch',
         ifelse(d1$score == '1', 'Fully match', 'Partially match')),
  levels = rev(c('Fully match','Partially match','Mismatch'))
)

pd1 <- data.frame(cb = names(score_A), score = as.numeric(score_A))
pd1 <- pd1[order(pd1$score), ]
d1$cb <- factor(d1$cb, levels = pd1$cb)

d1$dataset[d1$dataset %in% c('BCL','colon cancer','lung cancer')] <- 'Cancer'
d1$type <- 'study and tissue'
pd1$type <- 'study and tissue'

rB <- r
rB <- rB[!is.na(rB$manual_broadtype) & trimws(rB$manual_broadtype) != '', ]
keep_broad <- names(head(sort(table(rB$manual_broadtype), decreasing = TRUE), 10))
rB <- rB[rB$manual_broadtype %in% keep_broad, ]

tab_list_B <- lapply(unique(rB$manual_broadtype), function(i) {
  vv <- rB$gpt4_agreement[rB$manual_broadtype == i]
  vv <- vv[!is.na(vv)]
  if (length(vv) == 0) return(NULL)
  v <- table(vv); v <- v / sum(v)
  data.frame(celltype = i, score = as.character(names(v)), count = as.vector(v))
})
tab_list_B <- Filter(Negate(is.null), tab_list_B)
d2 <- do.call(rbind, tab_list_B)

score_B <- sapply(unique(rB$manual_broadtype), function(i) mean(rB$gpt4_agreement[rB$manual_broadtype == i], na.rm = TRUE))

d2$agreement <- factor(
  ifelse(d2$score == '0', 'Mismatch',
         ifelse(d2$score == '1', 'Fully match', 'Partially match')),
  levels = rev(c('Fully match','Partially match','Mismatch'))
)

pd2 <- data.frame(cb = names(score_B), score = as.numeric(score_B))
pd2 <- pd2[order(pd2$score), ]
d2$cb <- factor(d2$celltype, levels = pd2$cb)
d2$dataset <- 'ct'
d2$type    <- 'cell type'
pd2$type   <- 'cell type'

d3 <- NULL; pd3 <- NULL
numcell_path <- 'Data/numcell_TS.rds'
if (file.exists(numcell_path)) {
  dnum <- readRDS(numcell_path)
  dnum[,2] <- sub('_', ' ', dnum[,2])
  
  a <- r
  a$dataset_fix <- sub('^TS$', 'tabulasapiens', a$dataset)
  dp <- paste0(dnum$dataset, '_', dnum$tissue, '_', dnum$celltype)
  ap <- paste0(a$dataset_fix,  '_', a$tissue,  '_', a$manual_annotation)
  
  a$num <- dnum[match(ap, dp), 'number']
  
  g <- as.character(cut(a$num, c(0,10,100,80000)))
  g[g == '(100,8e+04]'] <- '>100'
  g <- paste0(g, ' cells')
  g <- factor(g, levels = c('(0,10] cells', '(10,100] cells', '>100 cells'))
  
  pdC <- tapply(a$gpt4_agreement, list(g), mean, na.rm = TRUE)
  k   <- table(g, a$gpt4_agreement)
  dC  <- k / rowSums(k)
  
  dC_m <- melt_from_matrix(dC)
  dC_m$agreement <- factor(
    ifelse(dC_m$score == '0', 'Mismatch',
           ifelse(dC_m$score == '1', 'Fully match', 'Partially match')),
    levels = rev(c('Fully match','Partially match','Mismatch'))
  )
  
  d3  <- data.frame(dC_m, dataset = 'num', type = 'cell number')[, c('count','cb','dataset','agreement','type')]
  pd3 <- data.frame(cb = names(pdC), score = as.vector(pdC), type = 'cell number')
}

d4 <- NULL; pd4 <- NULL
subtype_path <- 'Data/list.csv'
if (file.exists(subtype_path)) {
  dsub <- fread(subtype_path, data.table = FALSE)
  
  a <- r
  a$subset <- dsub[match(sub('cells','cell', tolower(a$manual_annotation)), dsub[,1]), 2]
  a$subset <- sub('no',  'major cell type', sub('yes', 'cell subtype', a$subset))
  
  pdD <- tapply(a$gpt4_agreement, list(a$subset), mean, na.rm = TRUE)
  k   <- table(a$subset, a$gpt4_agreement)
  dD  <- k / rowSums(k)
  
  dD_m <- melt_from_matrix(dD)
  dD_m$cb <- factor(as.character(dD_m$cb), levels = rev(c('major cell type','cell subtype')))
  dD_m$agreement <- factor(
    ifelse(dD_m$score == '0', 'Mismatch',
           ifelse(dD_m$score == '1', 'Fully match', 'Partially match')),
    levels = rev(c('Fully match','Partially match','Mismatch'))
  )
  
  d4  <- data.frame(dD_m, dataset = 'subtype', type = 'subtype')[, c('count','cb','dataset','agreement','type')]
  pd4 <- data.frame(cb = names(pdD), score = as.vector(pdD), type = 'subtype')
  pd4$cb <- factor(as.character(pd4$cb), levels = rev(c('major cell type','cell subtype')))
}

d_list  <- list(d1[, c('count','cb','dataset','agreement','type')],
                d2[, c('count','cb','dataset','agreement','type')])
pd_list <- list(pd1, pd2)
if (!is.null(d3))  d_list  <- c(d_list,  list(d3))
if (!is.null(pd3)) pd_list <- c(pd_list, list(pd3))
if (!is.null(d4))  d_list  <- c(d_list,  list(d4))
if (!is.null(pd4)) pd_list <- c(pd_list, list(pd4))

d  <- do.call(rbind, d_list)
pd <- do.call(rbind, pd_list)

panel_order_all <- c('study and tissue','cell type','cell number','subtype')
present_panels  <- intersect(panel_order_all, unique(d$type))
d$type  <- factor(d$type,  levels = present_panels)
pd$type <- factor(pd$type, levels = present_panels)

library(ggsci)
v <- pal_npg(palette = c("nrc"), alpha = 0.9)(10)
v[1] <- 'orange'

coldf <- data.frame(
  method = c('GTEx','Azimuth', 'BCL','Colon cancer', 'TS', 'Cancer','MCA','HCL', 'Literature','Non-model mammal'),
  color = v,
  stringsAsFactors = FALSE
)
colv <- coldf$color
names(colv) <- coldf$method
extra_cols <- c('ct'='pink1','num'='skyblue','subtype'='#A4C639')
colv2 <- c(colv, extra_cols)

p <- ggplot() +
  geom_bar(data = d, aes(x = count, y = cb, fill = dataset, alpha = agreement),
           stat = 'identity') +
  facet_grid(type ~ ., scale = 'free', space = 'free') +
  geom_point(data = pd, aes(x = score, y = cb)) +
  xlab('Proportion') + ylab('') +
  theme(
    axis.line        = element_line(), 
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    legend.position = 'top',
    legend.box      = 'vertical',
    legend.key.size = unit(0.5, "cm"),     
    legend.text = element_text(size = 8),    
    legend.spacing = unit(0.05, "cm"), 
    legend.box.margin = margin(0, 0, 5, 0),
    #legend.margin = margin(-2, 0, -2, 0),  
    #plot.margin     = grid::unit(c(0, 0, 0, 0), 'cm'),
    plot.margin     = grid::unit(c(0.1, 2, 0.1, 0.1), "cm"),
    axis.text.x      = element_text(size = 10.5),
    axis.text.y      = element_text(size = 10.5, lineheight = 1.5),
    panel.spacing.y  = grid::unit(1.5, "lines"),
    legend.title    = element_blank(),
    strip.background= element_blank(),
    strip.text      = element_blank()
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_discrete(breaks = pd$cb, labels = sub('.*:', '', pd$cb)) +
  scale_fill_manual(
    values = colv2,
    breaks = names(colv)
  )

stopifnot(nrow(d) > 0L, nrow(pd) > 0L)

outfile_pdf <- file.path(getwd(), 'gptperf_from_all_data.pdf')
try(unlink(outfile_pdf), silent = TRUE)
ggplot2::ggsave(
  filename  = outfile_pdf,
  plot      = p,
  width     = 6, height = 15,
  device    = grDevices::cairo_pdf, 
  limitsize = FALSE
)

outfile_png <- file.path(getwd(), 'gptperf_from_all_data.png')
try(unlink(outfile_png), silent = TRUE)
ggplot2::ggsave(
  filename  = outfile_png,
  plot      = p,
  width     = 6, height = 15,
  dpi       = 300,
  device    = "png",
  limitsize = FALSE
)
