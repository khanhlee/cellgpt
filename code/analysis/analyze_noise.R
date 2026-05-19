options(warn = 1)

suppressPackageStartupMessages({
  library(ggplot2)
})

d <- read.csv("data/noise_scored.csv",
              as.is = TRUE, stringsAsFactors = FALSE)

d$dataset_label <- NA_character_
d$dataset_label[d$dataset == "literature"] <- "Skeletal muscle"
d$dataset_label[d$dataset == "lungcancer"] <- "Lung cancer"
d$dataset_label[d$dataset == "TS"]         <- "Vasculature"

# one point = mean agreement score per (dataset, noise_level, repeat_index)
point_df <- aggregate(gpt4_agreement ~ dataset_label + noise_level + repeat_index,
                      data = d[!is.na(d$gpt4_agreement), ], FUN = mean)
point_df$dataset_label <- factor(point_df$dataset_label,
                                  levels = c("Skeletal muscle", "Lung cancer", "Vasculature"))
point_df$noise_pct <- point_df$noise_level * 100

# mean ± SD per noise level across all dataset × repeat combinations
stat <- data.frame(noise_pct = sort(unique(point_df$noise_pct)))
stat$mean <- tapply(point_df$gpt4_agreement, point_df$noise_pct, mean, na.rm = TRUE)
stat$sd   <- tapply(point_df$gpt4_agreement, point_df$noise_pct, sd,   na.rm = TRUE)

colv <- c(
  "Skeletal muscle" = "#00A087",
  "Lung cancer" = "#F5A96A",
  "Vasculature" = "#B39BC8"
)

p <- ggplot(point_df, aes(x = noise_pct, y = gpt4_agreement)) +
  geom_ribbon(
    data = stat,
    aes(x = noise_pct, ymin = mean - sd, ymax = mean + sd, group = 1),
    inherit.aes = FALSE, fill = "grey80", alpha = 0.3
  ) +
  geom_point(aes(color = dataset_label), size = 2.5) +
  geom_line(
    data = stat,
    aes(x = noise_pct, y = mean, group = 1),
    inherit.aes = FALSE, color = "black", linewidth = 0.5, alpha = 0.8
  ) +
  geom_point(
    data = stat,
    aes(x = noise_pct, y = mean),
    inherit.aes = FALSE, color = "black", size = 2.5, alpha = 0.8
  ) +
  scale_color_manual(values = colv) +
  scale_x_continuous(breaks = c(0, 25, 50, 75),
                     labels = c("0%", "25%", "50%", "75%")) +
  scale_y_continuous(breaks = seq(0.70, 1.00, 0.10)) +
  coord_cartesian(ylim = c(0.65, 1.00)) +
  xlab("Noise level") +
  ylab("Average agreement score") +
  theme_classic(base_size = 8) +
  theme(
    axis.text         = element_text(color = "black"),
    axis.title        = element_text(size = 8),
    legend.title      = element_blank(),
    legend.position   = "top",
    legend.key        = element_blank(),
    panel.border      = element_blank(),
    axis.line         = element_line(color = "black"),
    axis.line.y.right = element_blank(),
    axis.line.x.top   = element_blank()
  )

p <- p + theme(text = element_text(family = "Arial"))

outfile <- "output/Fig_noise.pdf"
try(unlink(outfile), silent = TRUE)
ggplot2::ggsave(
  filename  = outfile,
  plot      = p,
  width     = 3.6, height = 4,
  device    = grDevices::cairo_pdf,
  limitsize = FALSE
)
cat(sprintf("Saved to %s\n", outfile))