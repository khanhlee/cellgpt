library(openai)

# gptcelltype() — GPT-based cell type annotation.
# prompt_template: "basic" | "repeated" | "cot" | "role" | "structured"
# See GPTCelltype2.0.R for full parameter documentation.

gptcelltype <- function(input,
                        tissuename      = NULL,
                        model           = 'gpt-4',
                        topgenenumber   = 10,
                        prompt_template = c("basic", "repeated", "cot",
                                            "role", "structured"),
                        n_repeats       = 5,
                        temperature     = 1,
                        max_retry       = 10,
                        base_wait       = 2) {

  prompt_template <- match.arg(prompt_template)

  ## 1. Check API Key ---------------------------------------------------------
  OPENAI_API_KEY <- Sys.getenv("OPENAI_API_KEY")
  if (OPENAI_API_KEY == "") {
    message("Note: OpenAI API key not found. Returning the prompt text for debugging.")
    API.flag <- 0
  } else {
    API.flag <- 1
  }

  ## 2. Standardize input shape -----------------------------------------------
  if (class(input) == 'list') {
    input_vec <- sapply(input, paste, collapse = ',')
    if (is.null(names(input_vec)) ||
        any(is.na(names(input_vec)) | names(input_vec) == "")) {
      names(input_vec) <- paste0("row", seq_along(input_vec))
    }
  } else {
    input     <- input[input$avg_log2FC > 0, , drop = FALSE]
    input_vec <- tapply(
      input$gene,
      list(input$cluster),
      function(i) paste0(i[1:topgenenumber], collapse = ',')
    )
  }

  if (is.null(tissuename) ||
      is.na(tissuename)   ||
      trimws(tissuename) == "" ||
      tolower(trimws(tissuename)) %in% c("na", "nan", "null")) {
    tissuename <- ""
  }

  ## 3. Prompt builder --------------------------------------------------------
  make_prompt <- function(id) {
    markers <- paste(input_vec[id], collapse = '\n')
    switch(prompt_template,
      basic = ,
      repeated = paste0(
        'Identify cell types of ', tissuename,
        ' cells using the following markers separately for each row.\n',
        'Only provide the cell type name. Do not show numbers before the name.\n',
        'Some can be a mixture of multiple cell types.\n',
        markers
      ),
      cot = paste0(
        'Because CD3 gene is a marker gene of T cells, if CD3 gene is included',
        ' in the marker gene list of an unknown cell type, the cell type is',
        ' likely to be T cells, a subtype of T cells, or a mixed cell type',
        ' containing T cells.\n',
        'Identify cell types of ', tissuename,
        ' cells using the following markers separately for each row.\n',
        'Only provide the cell type name. Do not show numbers before the name.\n',
        'Some can be a mixture of multiple cell types.\n',
        markers
      ),
      role = paste0(
        'You are an experienced cell biologist specializing in single-cell RNA',
        ' sequencing data analysis.\n',
        'Your task is to identify cell types of ', tissuename,
        ' cells using the following markers separately for each row.\n',
        'Only provide the cell type name. Do not show numbers before the name.\n',
        'Some can be a mixture of multiple cell types.\n',
        markers
      ),
      structured = paste0(
        'Task:\n',
        'Identify cell types of ', tissuename,
        ' cells using the following marker genes separately for each row.\n',
        'Instructions:\n',
        '- Output only the cell type name.\n',
        '- Do not show numbers before the name.\n',
        '- Some can be a mixture of multiple cell types.\n',
        'Marker genes:\n',
        markers
      )
    )
  }

  ## 4. No API key: return debug prompt ---------------------------------------
  if (!API.flag) {
    markers_debug <- paste0(names(input_vec), ':', unlist(input_vec),
                            collapse = "\n")
    debug_txt <- switch(prompt_template,
      basic = , repeated = paste0(
        'Identify cell types of ', tissuename,
        ' cells using the following markers separately for each row.\n',
        'Only provide the cell type name. Do not show numbers before the name.\n',
        'Some can be a mixture of multiple cell types.\n',
        markers_debug
      ),
      cot = paste0(
        'Because CD3 gene is a marker gene of T cells...\n',
        'Identify cell types of ', tissuename,
        ' cells using the following markers separately for each row.\n',
        'Only provide the cell type name. Do not show numbers before the name.\n',
        'Some can be a mixture of multiple cell types.\n',
        markers_debug
      ),
      role = paste0(
        'You are an experienced cell biologist...\n',
        'Your task is to identify cell types of ', tissuename,
        ' cells using the following markers separately for each row.\n',
        'Only provide the cell type name. Do not show numbers before the name.\n',
        'Some can be a mixture of multiple cell types.\n',
        markers_debug
      ),
      structured = paste0(
        'Task:\nIdentify cell types of ', tissuename,
        ' cells using the following marker genes separately for each row.\n',
        'Instructions:\n- Output only the cell type name.\n',
        '- Do not show numbers before the name.\n',
        '- Some can be a mixture of multiple cell types.\n',
        'Marker genes:\n', markers_debug
      )
    )
    return(debug_txt)
  }

  ## 5. API key found: batch processing ---------------------------------------
  message("Note: OpenAI API key found. Returning cell type annotations.")

  cutnum <- ceiling(length(input_vec) / 30)
  cid <- if (cutnum > 1) {
    as.numeric(cut(seq_along(input_vec), cutnum))
  } else {
    rep(1L, length(input_vec))
  }

  call_once <- function(id) {
    flag             <- 0
    res              <- NULL
    mismatch_attempt <- 0

    while (flag == 0) {
      prompt_now <- make_prompt(id)

      attempt <- 1
      k <- NULL
      repeat {
        k_try <- tryCatch(
          openai::create_chat_completion(
            model       = model,
            temperature = temperature,
            messages    = list(list(
              "role"    = "user",
              "content" = prompt_now
            ))
          ),
          error = function(e) e
        )

        if (!inherits(k_try, "error")) {
          k <- k_try
          break
        } else if (grepl("Rate limit reached|429", k_try$message)) {
          wait_time <- base_wait * attempt
          message(sprintf(
            "Rate limit reached. Retrying attempt %d after %d seconds...",
            attempt, wait_time
          ))
          Sys.sleep(wait_time)
          attempt <- attempt + 1
          if (attempt > max_retry)
            stop("Rate limit reached repeatedly. Exceeded maximum retry attempts.")
        } else {
          stop(k_try)
        }
      }

      res <- strsplit(k$choices[, 'message.content'], '\n')[[1]]
      res <- res[res != ""]

      if (length(res) == length(id)) {
        flag <- 1
      } else {
        mismatch_attempt <- mismatch_attempt + 1
        message(sprintf(
          "[MISMATCH] tissue=%s sent=%d returned=%d (retry %d/%d)",
          ifelse(nchar(tissuename) == 0, "<no tissue>", tissuename),
          length(id), length(res),
          mismatch_attempt, max_retry
        ))
        if (mismatch_attempt >= max_retry)
          stop(sprintf(
            "[MISMATCH-FATAL] sent %d clusters but GPT returned %d rows after %d retries.",
            length(id), length(res), max_retry
          ))
      }
    }

    names(res) <- names(input_vec)[id]
    res
  }

  ## 6. Run across all batches ------------------------------------------------
  allres <- sapply(
    seq_len(cutnum),
    function(i) {
      id <- which(cid == i)
      if (prompt_template != "repeated") {
        call_once(id)
      } else {
        reps <- lapply(seq_len(n_repeats), function(x) call_once(id))
        mat  <- do.call(cbind, reps)
        res_major <- apply(mat, 1, function(v) {
          v_trim <- trimws(v)
          v_trim <- v_trim[v_trim != ""]
          if (length(v_trim) == 0) return("")
          names(which.max(table(v_trim)))
        })
        names(res_major) <- names(input_vec)[id]
        res_major
      }
    },
    simplify = FALSE
  )

  message(
    'Note: Please manually check GPT annotations for potential hallucinations ',
    'before proceeding to downstream analysis.'
  )

  ## 7. Clean up output -------------------------------------------------------
  final_res <- unlist(allres, use.names = TRUE)
  final_res <- gsub("^[\\s=~:'\"''""\\-]+|[\\s=~:'\"''"",\\-]+$",
                    "", final_res)
  final_res <- gsub('^\\s*[0-9]+[\\.|\\)|-]*\\s*', '', final_res)
  final_res <- gsub(',$', '', final_res)
  final_res <- trimws(final_res)

  final_res
}


# =============================================================================
# Main workflow — annotate a dataset CSV using gptcelltype()
#
# Input CSV format (one row per cluster):
#   dataset, tissue, manual_annotation, marker, [optional: gpt4_annotation]
#   where 'marker' is a comma-separated list of top differential genes.
#
# Usage: Rscript code/core/get_gptanno.R   (from repo root)
#        or source("code/core/get_gptanno.R") in an interactive session.
#
# Set your API key first:
#   Sys.setenv(OPENAI_API_KEY = "sk-...")
# =============================================================================

if (Sys.getenv("OPENAI_API_KEY") == "")
  stop("OPENAI_API_KEY not set. Aborting.")

# ---- Config -----------------------------------------------------------------
input_file      <- "data/TS.csv"
output_file     <- "data/TS_anno.csv"
model_name      <- "gpt-4"
prompt_strategy <- "basic"   # one of: basic | repeated | cot | role | structured

# ---- Load data --------------------------------------------------------------
d <- read.csv(input_file, as.is = TRUE)

# ---- Resume: skip groups that already have annotations ----------------------
k <- paste0(d$dataset, "_", d$tissue)
has_annotation <- !is.na(d$gpt4_annotation) & trimws(d$gpt4_annotation) != ""
done <- unique(k[has_annotation])

# ---- Annotate group by group ------------------------------------------------
for (grp in setdiff(unique(k), done)) {
  cat("Processing group:", grp, "\n")

  idx         <- which(k == grp)
  tissue_name <- unique(d$tissue[idx])[1]
  gl          <- strsplit(d$marker[idx], ', ')

  ct_vec <- tryCatch(
    gptcelltype(
      input           = gl,
      tissuename      = tissue_name,
      model           = model_name,
      prompt_template = prompt_strategy
    ),
    error = function(e) {
      cat(sprintf("[ERROR] %s: %s\n", grp, conditionMessage(e)), file = stderr())
      rep(NA_character_, length(idx))
    }
  )

  d$gpt4_annotation[idx] <- ct_vec

  # Write after each group so progress is not lost on interruption
  write.csv(d, file = output_file, row.names = FALSE)
}

cat("Done. Output written to:", output_file, "\n")
