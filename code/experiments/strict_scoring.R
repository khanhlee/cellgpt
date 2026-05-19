# B1: Recompute strict exact-match scores (1/0 only) from existing graded scores.
# Rule: score == 1 → 1, score == 0.5 or 0 → 0.
# Original files are NOT modified; strict versions saved with _strict suffix.

strict <- function(x) ifelse(x == 1, 1L, 0L)

files <- c(
  "data/data_different_factors.csv",
  "data/data_different_anno_methods.csv"
)

for (f in files) {
  d_orig <- read.csv(f, as.is = TRUE, stringsAsFactors = FALSE)
  d      <- d_orig

  agr_cols <- grep("_agreement$", colnames(d), value = TRUE)
  cat(sprintf("\n%s\n", basename(f)))

  for (col in agr_cols) {
    n_half <- sum(d[[col]] == 0.5, na.rm = TRUE)
    graded_mean <- mean(d[[col]], na.rm = TRUE)
    d[[col]] <- strict(d[[col]])
    strict_mean <- mean(d[[col]], na.rm = TRUE)
    cat(sprintf("  %-22s graded=%.4f  strict=%.4f  (0.5→0: %d rows)\n",
                col, graded_mean, strict_mean, n_half))
  }

  out <- sub("\\.csv$", "_strict.csv", f)
  write.csv(d, file = out, row.names = FALSE)
  cat(sprintf("  Saved: %s\n", basename(out)))
}
