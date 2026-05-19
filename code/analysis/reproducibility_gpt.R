# =============================================================================
# Reproducibility analysis: repeated GPT-4 queries on Tabula Sapiens
#
# Computes per-temperature (0, 0.5, 1.0):
#   B. Content Fleiss' κ  — multi-rater label agreement (irr)
#   D. Score ICC(2,1)     — two-way random, single measures, absolute (irr)
#
# Input:  data/repeated_query_TS_scored.csv
# Output: Graphs/PDF/Fig_reproducibility_gpt.pdf
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(irr)
  library(ggplot2)
})

options(warn = 1)
# Run from project root (Capstone_CC/)
# =============================================================================
# Load scored data
# =============================================================================

d <- fread("data/repeated_query_TS_scored.csv", data.table = FALSE)
cat(sprintf("Loaded %d rows  |  temps: %s  |  runs: %d\n",
            nrow(d),
            paste(sort(unique(d$temperature)), collapse = ", "),
            length(unique(d$run_index))))

d$gpt4_annotation <- tolower(trimws(d$gpt4_annotation))
d$cluster_id <- paste(d$tissue, d$manual_annotation, sep = "||")

# =============================================================================
# Analysis loop
# =============================================================================

temps   <- sort(unique(d$temperature))
results <- list()

for (temp in temps) {

  sub        <- d[d$temperature == temp, ]
  clusters   <- sort(unique(sub$cluster_id))
  runs       <- sort(unique(sub$run_index))
  n_clusters <- length(clusters)
  n_runs     <- length(runs)

  mat_label <- matrix(NA_character_, nrow = n_clusters, ncol = n_runs,
                      dimnames = list(clusters, paste0("run", runs)))
  mat_score <- matrix(NA_real_,      nrow = n_clusters, ncol = n_runs,
                      dimnames = list(clusters, paste0("run", runs)))
  for (ri in seq_along(runs)) {
    rs  <- sub[sub$run_index == runs[ri], ]
    idx <- match(clusters, rs$cluster_id)
    mat_label[, ri] <- rs$gpt4_annotation[idx]
    mat_score[, ri] <- rs$gpt4_agreement[idx]
  }

  # B. Content Fleiss' κ
  all_labels    <- sort(unique(as.vector(mat_label)))
  mat_label_int <- matrix(match(mat_label, all_labels), nrow = n_clusters)
  kappa_content <- tryCatch(
    round(irr::kappam.fleiss(mat_label_int)$value, 4),
    error = function(e) NA_real_
  )

  # D. Score ICC(2,1)
  score_icc <- tryCatch(
    round(irr::icc(mat_score, model = "twoway",
                   type = "agreement", unit = "single")$value, 4),
    error = function(e) NA_real_
  )

  cat(sprintf("temp=%.1f  |  Content Fleiss' κ = %.4f  |  Score ICC(2,1) = %.4f\n",
              temp, kappa_content, score_icc))

  results[[length(results) + 1]] <- data.frame(
    temperature          = temp,
    content_fleiss_kappa = kappa_content,
    score_icc21          = score_icc,
    stringsAsFactors     = FALSE
  )
}

summary_df <- do.call(rbind, results)

# =============================================================================
# Plot
# =============================================================================

plot_df <- data.frame(
  temperature = rep(summary_df$temperature, 2),
  metric      = c(rep("Content consistency (Fleiss' κ)", nrow(summary_df)),
                  rep("Score consistency (ICC(2,1))",         nrow(summary_df))),
  value       = c(summary_df$content_fleiss_kappa, summary_df$score_icc21)
)
plot_df$metric <- factor(plot_df$metric,
                         levels = c("Content consistency (Fleiss' κ)",
                                    "Score consistency (ICC(2,1))"))

p <- ggplot(plot_df, aes(x = temperature, y = value, color = metric, group = metric)) +
  geom_line(linewidth = 0.5, alpha = 0.8) +
  geom_point(size = 2.5) +
  # geom_text(aes(label = sprintf("%.3f", value)),vjust = -0.8, size = 2, color = "black") +
  scale_color_manual(values = c(
    "Content consistency (Fleiss' κ)" = "#C96038",
    "Score consistency (ICC(2,1))"    = "#F39B7FE6"
  )) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.5)) +
  scale_y_continuous(limits = c(0.5, 1.0), breaks = seq(0.5, 1.0, 0.1)) +
  xlab("Temperature") +
  ylab("Consistency") +
  guides(color = guide_legend(ncol = 1, override.aes = list(linetype = 0))) +
  theme_classic(base_size = 8) +
  theme(
    legend.position   = "top",
    legend.title      = element_blank(),
    legend.key        = element_blank(),
    axis.text         = element_text(color = "black"),
    axis.title        = element_text(size = 8),
    panel.border      = element_blank(),
    axis.line         = element_line(color = "black"),
    axis.line.y.right = element_blank(),
    axis.line.x.top   = element_blank()
  )

p <- p + theme(text = element_text(family = "Arial"))

outfile <- "output/Fig_reproducibility_gpt.pdf"
try(unlink(outfile), silent = TRUE)
ggplot2::ggsave(
  filename  = outfile,
  plot      = p,
  width     = 3.5, height = 4,
  device    = grDevices::cairo_pdf,
  limitsize = FALSE
)
cat(sprintf("\nSaved to %s\n", outfile))
