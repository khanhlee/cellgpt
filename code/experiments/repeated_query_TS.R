# =============================================================================
# Repeated GPT-4 queries on the Tabula Sapiens (TS) dataset for reproducibility
# assessment.
#
# Annotates each TS cluster multiple times across different sampling
# temperatures, producing a long-format table that can be analyzed downstream
# for content consistency and Cohen's kappa.
#
# Defaults:
#   - temperature in {0, 0.5, 1.0}
#   - 20 independent repeats per temperature
#   - model = gpt-4
#
# Output: Data/repeated_query_TS.csv (long format)
#   columns: dataset, tissue, manual_annotation, marker, temperature,
#            run_index, gpt4_annotation
#
# Design:
#   - Incremental append: after each (temperature, run, tissue) unit completes,
#     rows are appended to disk immediately. Process can be killed/crashed at
#     any point without losing already-written data.
#   - Resume on restart: scans existing output CSV at startup, builds set of
#     completed (temp, run, tissue) keys, and skips them.
#   - tryCatch around each tissue call: a single tissue failure does not abort
#     the whole experiment; error is logged and loop continues.
#
# Usage (from repo root):
#   $ export OPENAI_API_KEY="sk-..."   # or set inside the R session
#   $ Rscript code/experiments/repeated_query_TS.R
# =============================================================================

# ---- 0. Load gptcelltype and check API key ----------------------------------
source("code/core/get_gptanno.R")

if (Sys.getenv("OPENAI_API_KEY") == "") {
  stop("OPENAI_API_KEY environment variable is not set. Aborting.")
}

# ---- 1. Config --------------------------------------------------------------
input_path  <- "data/TS.csv"
output_path <- "data/repeated_query_TS.csv"

# Allow caller (e.g., RStudio console) to override before source()ing this file.
# Smoke test example:
#   temperatures <- c(0)
#   n_repeats    <- 1
#   source("code/experiments/repeated_query_TS.R")
if (!exists("temperatures")) temperatures <- c(0, 0.5, 1.0)
if (!exists("n_repeats"))    n_repeats    <- 20
if (!exists("model_name"))   model_name   <- "gpt-4"

out_cols <- c("dataset", "tissue", "manual_annotation", "marker",
              "temperature", "run_index", "gpt4_annotation")

# ---- 2. Read input ----------------------------------------------------------
ts <- read.csv(input_path, as.is = TRUE, stringsAsFactors = FALSE)
stopifnot(all(c("dataset", "tissue", "marker", "manual_annotation") %in% colnames(ts)))

tissues_all <- unique(ts$tissue)
cat(sprintf("Loaded %d clusters across %d tissues from %s\n",
            nrow(ts), length(tissues_all), input_path))

# ---- 3. Resume: scan existing output for completed (temp, run, tissue) ------
done_keys <- character(0)
if (file.exists(output_path)) {
  prev <- read.csv(output_path, as.is = TRUE, stringsAsFactors = FALSE)
  if (nrow(prev) > 0) {
    done_keys <- unique(paste(prev$temperature, prev$run_index, prev$tissue,
                              sep = "|"))
  }
  cat(sprintf("Resume mode: %d (temp, run, tissue) units already complete.\n",
              length(done_keys)))
} else {
  # First run: write header
  write.table(matrix(out_cols, nrow = 1),
              file = output_path,
              sep = ",", row.names = FALSE, col.names = FALSE,
              qmethod = "double")
  cat(sprintf("Created new output file: %s\n", output_path))
}

# ---- 4. Main loop -----------------------------------------------------------
total_units    <- length(temperatures) * n_repeats * length(tissues_all)
done_units     <- length(done_keys)
unit_counter   <- done_units

# Track units that failed in this session, for end-of-run summary.
missing_units  <- list()  # each element: list(temp, run, tissue, reason)

t_start <- Sys.time()

for (temp in temperatures) {
  for (run_idx in 1:n_repeats) {
    for (tis in tissues_all) {

      key <- paste(temp, run_idx, tis, sep = "|")
      if (key %in% done_keys) next

      unit_counter <- unit_counter + 1
      cat(sprintf("[%d/%d] temp=%s run=%d tissue=%s ...\n",
                  unit_counter, total_units, temp, run_idx, tis))

      idx <- which(ts$tissue == tis)
      gl  <- strsplit(ts$marker[idx], ", ")  # match original driver: no-op pass-through

      ann <- tryCatch({
        gptcelltype(
          input           = gl,
          tissuename      = tis,
          model           = model_name,
          temperature     = temp,
          prompt_template = "basic"
        )
      }, error = function(e) {
        msg <- sprintf("[ERROR] temp=%s run=%d tissue=%s : %s\n",
                       temp, run_idx, tis, conditionMessage(e))
        cat(msg, file = stderr())
        NULL
      })

      if (is.null(ann)) {
        cat(sprintf("[MISSING] temp=%s run=%d tissue=%s : function returned NULL (caught error above) — %d clusters not annotated. Will retry on next resume.\n",
                    temp, run_idx, tis, length(idx)), file = stderr())
        missing_units[[length(missing_units) + 1]] <-
          list(temp = temp, run = run_idx, tissue = tis,
               n_clusters = length(idx), reason = "ERROR (NULL ann)")
        next
      }

      if (length(ann) != length(idx)) {
        cat(sprintf("[MISSING] temp=%s run=%d tissue=%s : length mismatch (sent=%d, returned=%d) — skipping. Will retry on next resume.\n",
                    temp, run_idx, tis, length(idx), length(ann)),
            file = stderr())
        missing_units[[length(missing_units) + 1]] <-
          list(temp = temp, run = run_idx, tissue = tis,
               n_clusters = length(idx),
               reason = sprintf("length mismatch (sent=%d, returned=%d)",
                                length(idx), length(ann)))
        next
      }

      out_rows <- data.frame(
        dataset           = ts$dataset[idx],
        tissue            = ts$tissue[idx],
        manual_annotation = ts$manual_annotation[idx],
        marker            = ts$marker[idx],
        temperature       = temp,
        run_index         = run_idx,
        gpt4_annotation   = unname(ann),
        stringsAsFactors  = FALSE
      )

      write.table(out_rows[, out_cols],
                  file = output_path,
                  sep = ",", row.names = FALSE, col.names = FALSE,
                  append = TRUE, qmethod = "double")

      done_keys <- c(done_keys, key)
    }
  }
}

t_end <- Sys.time()

# ---- 5. End-of-run summary --------------------------------------------------
cat(sprintf("\n========== Run summary ==========\n"))
cat(sprintf("Elapsed: %s\n", format(t_end - t_start)))
cat(sprintf("Output : %s\n", output_path))

if (length(missing_units) == 0) {
  cat("All attempted units completed successfully. No missing data.\n")
} else {
  cat(sprintf("WARNING: %d (temp, run, tissue) unit(s) FAILED and need retry:\n",
              length(missing_units)))
  miss_df <- do.call(rbind, lapply(missing_units, as.data.frame))
  print(miss_df, row.names = FALSE)
  cat(sprintf("\nTotal missing cluster-level annotations: %d\n",
              sum(miss_df$n_clusters)))
  cat("Re-source this script to auto-retry failed units (resume logic will skip completed ones).\n")
}
