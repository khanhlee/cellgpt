rm(list = ls())
# Run from project root (Capstone_CC/)

library(ggsci)
v <- pal_npg(palette = c("nrc"), alpha = 0.9)(10)
v[1] <- 'orange' 
coldf <- data.frame(
  method = c('GTEx','Azimuth', 'BCL','Colon cancer', 'TS', 'Lung cancer','MCA','HCL', 'Literature','Non-model mammal'),
  color = v,
  stringsAsFactors = FALSE
)
colv <- coldf$color
names(colv) <- coldf$method

library(data.table)
r <- fread('methods.csv', data.table = FALSE)

agree_col <- 'gpt4_agreement'

norm_ds <- function(x){
  x0 <- trimws(tolower(x))
  if (x0 %in% c('hca'))                        return('GTEx')
  if (x0 %in% c('tabulasapiens','ts'))         return('TS')
  if (x0 %in% c('colon cancer','coloncancer')) return('Colon cancer')
  if (x0 %in% c('lung cancer','lungcancer','lung cancer and brain metastasis')) return('Lung cancer')
  if (x0 %in% c('literature'))                 return('Literature')
  if (x0 %in% c('bcl'))                        return('BCL')
  if (x0 %in% c('azimuth'))                    return('Azimuth')
  if (x0 %in% c('mca'))                        return('MCA')
  if (x0 %in% c('hcl'))                        return('HCL')
  if (x0 %in% c('mammal'))                     return('Non-model mammal')
  return(trimws(x))
}
r$dataset <- vapply(r$dataset, norm_ds, character(1))

agg <- aggregate(r[[agree_col]],
                 by = list(dtest = r$DifferentialTest, dataset = r$dataset),
                 FUN = function(z) mean(z, na.rm = TRUE))
names(agg) <- c('dtest','dataset','score')

library(ggplot2)

#agg$dtest <- factor(agg$dtest, levels = sort(unique(agg$dtest)))
#agg$dtest <- factor(agg$dtest, levels = c("Wilcoxon test", "t-test"))
stat_tmp <- aggregate(score ~ dtest, data = agg,
                      FUN = function(z) mean(z, na.rm = TRUE))

ord <- stat_tmp[order(stat_tmp$score, decreasing = TRUE), "dtest"]

agg$dtest <- factor(agg$dtest, levels = ord)

agg$dtest_num <- as.numeric(agg$dtest)

stat <- aggregate(score ~ dtest, data = agg,
                  FUN = function(z) c(mean = mean(z, na.rm = TRUE),
                                      sd   = sd(z,   na.rm = TRUE)))
stat$mean <- stat$score[, "mean"]
stat$sd   <- stat$score[, "sd"]
stat$score <- NULL

stat$dtest <- factor(stat$dtest, levels = levels(agg$dtest))
stat$dtest_num <- as.numeric(stat$dtest)

p <- ggplot(agg, aes(x = dtest_num, y = score)) +
  geom_ribbon(
    data = stat,
    aes(x = dtest_num,
        ymin = mean - sd,
        ymax = mean + sd,
        group = 1),
    inherit.aes = FALSE,
    fill = "grey80",
    alpha = 0.3
  ) +
  #geom_line(aes(color = dataset), linewidth = 0.4, alpha = 0.6) +
  geom_point(aes(color = dataset), size = 2.5) +

  geom_line(
    data = stat,
    aes(x = dtest_num, y = mean, group = 1),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.5,
    alpha = 0.8
  ) +
  geom_point( 
    data = stat,
    aes(x = dtest_num, y = mean),
    inherit.aes = FALSE,
    color = "black",
    size = 2.5,
    alpha = 0.8
  ) +
  xlab('Differential methods') +
  #xlab('Numbers of top differential genes') +
  #xlab('Prompt strategies') +
  ylab('Averaged score') +
  scale_color_manual(values = colv, drop = FALSE) +
  scale_x_continuous(
    breaks = seq_along(levels(agg$dtest)),
    labels = tools::toTitleCase(levels(agg$dtest))
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.1)
  ) +
  theme_classic(base_size = 8) +               
  theme(
    axis.text = element_text(color = 'black'),
    axis.title = element_text(size = 8),
    legend.title = element_blank(),
    legend.position = "top",         
    legend.key = element_blank(),
    panel.border = element_blank(),             
    axis.line = element_line(color = "black"),  
    axis.line.y.right = element_blank(),
    axis.line.x.top = element_blank()
  )


p <- p +
  theme(text = element_text(family = "Arial")) 

ggsave(
  "Fig2_methods.tif",
  plot = p,
  device = "tiff",
  width = 3.6, height = 4, units = 'in',
  dpi = 600,
  compression = "lzw"
)
print(p)

