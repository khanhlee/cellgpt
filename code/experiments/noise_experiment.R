# =============================================================================
# C2 Noise experiment: Hou & Ji 2024 protocol
#
# For each template cluster (GTEx Skeletal muscle / lungcancer / TS Vasculature),
# randomly add 25% / 50% / 75% irrelevant human genes to the marker list,
# repeat 5 times (different random draws each repeat), query GPT-4 once per
# noisy list, and score against manual annotation.
#
# 0% baseline taken directly from Data/data (different_factors).csv (no API).
#
# Pipeline:
#   1. Noise injection + GPT query  → Data/noise_raw.csv
#   2. source update_cl.R           → updates compiled.csv with new cell types
#   3. source match&score.R         → Data/noise_scored.csv (with agreement cols)
#
# Usage (from project root Capstone_CC/):
#   $ Rscript Zhang_Jingyuan_Code/noise_experiment.R
# =============================================================================

project_root <- getwd()   # saved before any setwd() in sourced scripts

source("code/core/get_gptanno.R")

suppressPackageStartupMessages(library(org.Hs.eg.db))

if (Sys.getenv("OPENAI_API_KEY") == "")
  stop("OPENAI_API_KEY not set. Aborting.")

# ---- 0. Config --------------------------------------------------------------
input_path   <- "data/data_different_factors.csv"
raw_path     <- "data/noise_raw.csv"
scored_path  <- "data/noise_scored.csv"
noise_levels <- c(0, 0.25, 0.50, 0.75)
n_repeats    <- 5
model_name   <- "gpt-4"
set.seed(42)

# Columns written by this script; match&score.R expects 'marker' and derives
# manual_clname / manual_broadtype from manual_annotation via compiled.csv.
out_cols <- c("dataset", "tissue", "manual_annotation",
              "marker",           # noisy marker list sent to GPT
              "original_marker",  # original top-10 DE genes
              "noise_level", "repeat_index",
              "gpt4_annotation")

# ---- 1. Load templates ------------------------------------------------------
d_all <- read.csv(input_path, as.is = TRUE, stringsAsFactors = FALSE)

templates <- d_all[
  d_all$GeneNumber        == 10              &
  d_all$PromptStrategy    == "basic"         &
  d_all$DifferentialTest  == "Wilcoxon test" &
  (
    (d_all$dataset == "literature"       & d_all$tissue == "Skeletal muscle") |
    (d_all$dataset == "lungcancer"                                     ) |
    (d_all$dataset == "TS"         & d_all$tissue == "Vasculature"    )
  ),
]
cat(sprintf("Templates: %d clusters\n", nrow(templates)))
print(table(templates$dataset, templates$tissue))

# ---- 2. Human gene pool -----------------------------------------------------
all_human_genes <- keys(org.Hs.eg.db, keytype = "SYMBOL")
cat(sprintf("Human gene pool: %d symbols\n", length(all_human_genes)))

# ---- 3. Resume --------------------------------------------------------------
done_keys <- character(0)
if (file.exists(raw_path)) {
  prev <- read.csv(raw_path, as.is = TRUE, stringsAsFactors = FALSE)
  if (nrow(prev) > 0)
    done_keys <- unique(paste(prev$noise_level, prev$repeat_index,
                               prev$dataset,    prev$tissue, sep = "|"))
  cat(sprintf("Resume: %d (noise, repeat, group) units already done.\n",
              length(done_keys)))
} else {
  write.table(matrix(out_cols, nrow = 1), file = raw_path,
              sep = ",", row.names = FALSE, col.names = FALSE, qmethod = "double")
  cat(sprintf("Created: %s\n", raw_path))
}

# Pre-populate noise=0 rep=1 from existing annotations (no API call needed).
# This puts rep=1 into done_keys so the main loop skips it and only runs reps 2-5.
zero_keys <- unique(paste(0, 1, templates$dataset, templates$tissue, sep = "|"))
if (!any(zero_keys %in% done_keys)) {
  zero_rows <- data.frame(
    dataset           = templates$dataset,
    tissue            = templates$tissue,
    manual_annotation = templates$manual_annotation,
    marker            = templates$marker,
    original_marker   = templates$marker,
    noise_level       = 0,
    repeat_index      = 1,
    gpt4_annotation   = templates$gpt4_annotation,
    stringsAsFactors  = FALSE
  )
  write.table(zero_rows[, out_cols], file = raw_path,
              sep = ",", row.names = FALSE, col.names = FALSE,
              append = TRUE, qmethod = "double")
  done_keys <- c(done_keys, zero_keys)
  cat(sprintf("Pre-populated %d noise=0 rep=1 rows from existing data.\n", nrow(zero_rows)))
}

# ---- 4. Group definitions with precomputed invariants ----------------------
groups <- list(
  list(dataset = "literature",       tissue = "Skeletal muscle"),
  list(dataset = "lungcancer", tissue = NULL),
  list(dataset = "TS",         tissue = "Vasculature")
)

group_subs <- lapply(groups, function(grp) {
  if (is.null(grp$tissue)) templates[templates$dataset == grp$dataset, ]
  else templates[templates$dataset == grp$dataset & templates$tissue == grp$tissue, ]
})
group_tissue_names <- vapply(group_subs, function(s) unique(s$tissue)[1], character(1))
stopifnot(all(vapply(group_subs, nrow, integer(1)) > 0))
group_pools <- lapply(group_subs, function(sub) {
  setdiff(all_human_genes,
          unique(trimws(unlist(strsplit(sub$marker, ",\\s*")))))
})

# ---- 5. Main loop -----------------------------------------------------------
total_units  <- length(noise_levels) * n_repeats * length(groups)
unit_counter <- length(done_keys)
missing_units <- list()

for (noise_level in noise_levels) {
  for (gi in seq_along(groups)) {
    grp         <- groups[[gi]]
    sub         <- group_subs[[gi]]
    tissue_name <- group_tissue_names[[gi]]
    pool        <- group_pools[[gi]]

    for (rep_idx in 1:n_repeats) {

      key <- paste(noise_level, rep_idx, grp$dataset, tissue_name, sep = "|")
      if (key %in% done_keys) next
      unit_counter <- unit_counter + 1

      cat(sprintf("[%d/%d] noise=%.2f rep=%d | %s · %s (%d clusters)...\n",
                  unit_counter, total_units,
                  noise_level, rep_idx, grp$dataset, tissue_name, nrow(sub)))
      
      gl_noisy <- lapply(seq_len(nrow(sub)), function(i) {
        orig <- trimws(strsplit(sub$marker[i], ",\\s*")[[1]])
        k    <- round(length(orig) * noise_level)
        c(orig, sample(pool, k))
      })

      ann <- tryCatch(
        gptcelltype(
          input           = gl_noisy,
          tissuename      = tissue_name,
          model           = model_name,
          temperature     = 1,
          prompt_template = "basic"
        ),
        error = function(e) {
          cat(sprintf("[ERROR] noise=%.2f rep=%d %s·%s: %s\n",
                      noise_level, rep_idx, grp$dataset, tissue_name,
                      conditionMessage(e)), file = stderr())
          NULL
        }
      )

      if (is.null(ann)) {
        missing_units[[length(missing_units) + 1]] <-
          list(noise_level = noise_level, rep = rep_idx,
               group = paste(grp$dataset, tissue_name), reason = "ERROR (NULL)")
        next
      }
      if (length(ann) != nrow(sub)) {
        cat(sprintf("[MISSING] length mismatch sent=%d got=%d — skipping.\n",
                    nrow(sub), length(ann)), file = stderr())
        missing_units[[length(missing_units) + 1]] <-
          list(noise_level = noise_level, rep = rep_idx,
               group = paste(grp$dataset, tissue_name),
               reason = sprintf("mismatch sent=%d got=%d", nrow(sub), length(ann)))
        next
      }

      out_rows <- data.frame(
        dataset           = sub$dataset,
        tissue            = sub$tissue,
        manual_annotation = sub$manual_annotation,
        marker            = vapply(gl_noisy, paste, character(1), collapse = ", "),
        original_marker   = sub$marker,
        noise_level       = noise_level,
        repeat_index      = rep_idx,
        gpt4_annotation   = unname(ann),
        stringsAsFactors  = FALSE
      )

      write.table(out_rows[, out_cols], file = raw_path,
                  sep = ",", row.names = FALSE, col.names = FALSE,
                  append = TRUE, qmethod = "double")
      done_keys <- c(done_keys, key)
    }
  }
}

# ---- 6. GPT query summary ---------------------------------------------------
cat("\n========== GPT query summary ==========\n")
if (length(missing_units) == 0) {
  cat("All units completed. Proceeding to scoring.\n")
} else {
  cat(sprintf("WARNING: %d unit(s) failed — re-source to retry before scoring.\n",
              length(missing_units)))
  print(do.call(rbind, lapply(missing_units, as.data.frame)), row.names = FALSE)
  stop("Fix missing units before scoring.")
}

# ---- 7. Update compiled.csv with any new GPT-returned cell type names -------
input_path    <- raw_path
compiled_path <- "data/compiled.csv"
source("code/core/update_cl.R")
rm(input_path)

# ---- 8. Score via match_score.R ---------------------------------------------
# match_score.R calls setwd(); restore project_root afterwards.
input_path      <- raw_path
output_path     <- scored_path
relation_path   <- "data/relation.csv"
extra_base_cols <- c("noise_level", "repeat_index", "original_marker")
source("code/core/match_score.R")
setwd(project_root)
rm(input_path, output_path, compiled_path, relation_path, extra_base_cols)

cat(sprintf("\nScored output written to: %s\n", scored_path))

# noise=0 rows (all 5 repeats) are now in noise_raw.csv and scored by match&score.R above.
