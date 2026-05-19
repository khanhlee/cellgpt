library(openai)

#' GPT-based cell type annotation for single-cell RNA-seq
#'
#' Annotates cell clusters using GPT language models. Accepts either the
#' differential gene table from Seurat \code{FindAllMarkers()} or a custom
#' named list of marker gene vectors. Five prompting strategies are available
#' via the \code{prompt_template} argument.
#'
#' The function reads the OpenAI API key from the environment variable
#' \code{OPENAI_API_KEY}. Set it with \code{Sys.setenv(OPENAI_API_KEY = "sk-...")}
#' before calling the function. If the variable is empty, the constructed prompt
#' is returned as a character string for inspection (debug mode, no API call).
#'
#' @param input Either the differential gene table returned by Seurat
#'   \code{FindAllMarkers()}, or a named list where each element is a character
#'   vector of marker genes for one cell cluster.
#' @param tissuename Optional tissue or organ name to provide biological context
#'   (e.g., \code{"human PBMC"}). Ignored if \code{NULL} or empty.
#' @param model A valid OpenAI model name. Default is \code{"gpt-4"}.
#'   Other options include \code{"gpt-4o"}, \code{"gpt-4-turbo"}, \code{"gpt-3.5-turbo"}.
#' @param topgenenumber Number of top differential genes to use per cluster when
#'   \code{input} is a Seurat differential gene table. Default is 10.
#' @param prompt_template Prompting strategy. One of:
#'   \describe{
#'     \item{\code{"basic"}}{Standard instruction prompt (recommended default).}
#'     \item{\code{"repeated"}}{Submits the basic prompt \code{n_repeats} times
#'       and returns the majority-vote annotation. Improves stability at the
#'       cost of additional API calls.}
#'     \item{\code{"cot"}}{Chain-of-thought: prepends a short biological
#'       reasoning example before the annotation request.}
#'     \item{\code{"role"}}{Role-based: frames the model as an experienced cell
#'       biologist before issuing the annotation request.}
#'     \item{\code{"structured"}}{Structured Task / Instructions / Input format.}
#'   }
#' @param n_repeats Number of independent queries when
#'   \code{prompt_template = "repeated"}. Default is 5.
#' @param temperature OpenAI sampling temperature (0 to 2). Lower values yield
#'   more deterministic outputs. Default is 1 (R \code{openai} package default,
#'   consistent with Hou & Ji 2024).
#' @param max_retry Maximum retry attempts on rate-limit errors or output-length
#'   mismatches. Default is 10.
#' @param base_wait Base wait time in seconds for exponential back-off on
#'   rate-limit errors. Default is 2.
#'
#' @return A named character vector of cell type annotations, one per cluster.
#'   When \code{OPENAI_API_KEY} is empty, returns the debug prompt string.
#'
#' @import openai
#' @export
#'
#' @author Jingyuan Zhang, Nguyen Quoc Khanh Le, Matthew Chin Heng Chua
#'
#' @examples
#' # --- Example 1: custom gene list (debug mode, no API key needed) ---
#' Sys.setenv(OPENAI_API_KEY = "")
#' gptcelltype(
#'   input      = list(cluster1 = c("CD3D", "CD4", "IL7R"),
#'                     cluster2 = c("CD14", "LYZ", "CST3")),
#'   tissuename = "human PBMC"
#' )
#'
#' # --- Example 2: Seurat workflow ---
#' # library(Seurat)
#' # data("pbmc_small")
#' # markers <- FindAllMarkers(pbmc_small)
#' # Sys.setenv(OPENAI_API_KEY = "sk-...")
#' # annotations <- gptcelltype(markers, tissuename = "human PBMC")
#'
#' # --- Example 3: repeated prompting for improved stability ---
#' # annotations <- gptcelltype(
#' #   input           = markers,
#' #   tissuename      = "human PBMC",
#' #   prompt_template = "repeated",
#' #   n_repeats       = 5
#' # )
gptcelltype <- function(input,
                        tissuename      = NULL,
                        model           = 'gpt-4',
                        topgenenumber   = 10,
                        prompt_template = c("basic", "repeated", "cot",
                                            "role", "structured"),
                        n_repeats       = 5,   # only used for prompt_template = "repeated"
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
    id_all <- seq_along(input_vec)
    markers_debug <- paste0(names(input_vec), ':', unlist(input_vec),
                            collapse = "\n")
    # Build same prefix as make_prompt but with cluster labels for readability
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

  ## Helper: one API call for a batch of indices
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
  final_res <- gsub("^[\\s=~:'\"''“”\\-]+|[\\s=~:'\"''“”,\\-]+$",
                    "", final_res)
  final_res <- gsub('^\\s*[0-9]+[\\.|\\)|-]*\\s*', '', final_res)
  final_res <- gsub(',$', '', final_res)
  final_res <- trimws(final_res)

  final_res
}
