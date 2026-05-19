rm(list=ls())
library(data.table)
library(psych)     
library(ggplot2) 

d <- fread('data/pipeline_reproducibility_TS.csv', data.table = FALSE)
d <- table(d$orig_gpt4_agreement, d$new_gpt4_agreement)
#k <- round(psych::cohen.kappa(d)$kappa, 2)
ow <- options(warn = 0)
k <- suppressWarnings(round(psych::cohen.kappa(d)$kappa, 2))
options(ow)

d <- as.data.frame(as.table(d))
colnames(d) <- c('old_data','new_data','number')

pdf('GPT4_score_reproducibility.pdf', width = 3, height = 3)
p <- ggplot(d, aes(x = old_data, y = new_data, fill = number, label = number)) +
  geom_tile() +
  geom_text(size = 3) +
  scale_fill_gradient2(low = 'white', high = 'pink1') +
  xlab('GPT-4 (New data) score') +
  ylab('GPT-4 (Original data) score') +
  theme(
    panel.background = element_blank(),         
    plot.background = element_blank(),         
    panel.border = element_blank(),             
    axis.line = element_line(),  
    legend.position = 'none',
    plot.title = element_text(hjust = 0.5, size = 9),
    axis.title = element_text(size = 10),  
    axis.text  = element_text(size = 10)   
  ) +
  ggtitle(paste0('K = ', k))
print(p)
dev.off()