library(rols)
library(data.table)
options(warn = 2)

if (!exists("input_path"))    input_path    <- "data/TS_anno.csv"
if (!exists("compiled_path")) compiled_path <- "data/compiled.csv"

d <- fread(
  input_path,
  encoding = "UTF-8",
  data.table = FALSE,
  na.strings = NULL,
  header = TRUE
)

ann_cols_idx <- grep("annotation", colnames(d), ignore.case = TRUE)
if (length(ann_cols_idx) == 0) {
  stop("No column name containing 'annotation' was found. Please confirm the column name, such as manual_annotation or gpt4_annotation.")
}

ctlist <- unlist(d[, ann_cols_idx])

ctlist <- ctlist[!is.na(ctlist) & ctlist != ""]

ct_clean <- ctlist
ct_clean <- tolower(ct_clean)
ct_clean <- gsub("cells\\b", "cell", ct_clean)
ct_clean <- trimws(ct_clean)

ct_unique <- sort(unique(ct_clean))

ex <- fread(
  compiled_path,
  encoding = "UTF-8",
  data.table = FALSE,
  na.strings = NULL
)

expected_cols <- c("originalname", "CLname", "CLID", "type")
if (!all(expected_cols %in% colnames(ex))) {
  stop(paste0(
    "compiled.csv expected: ",
    paste(expected_cols, collapse=", "),
    "\ncompiled.csv actual: ",
    paste(colnames(ex), collapse=", ")
  ))
}

already <- ex$originalname
new_ct <- ct_unique[ !(ct_unique %in% already) ]

if (length(new_ct) == 0) {
  message("There are no new cell types that need to be added; compiled.csv already contains all of them.")
} else {
  
  lookup_res <- lapply(new_ct, function(term) {
    message("Query: ", term)
    
    df <- tryCatch({
      tmp <- olsSearch(OlsSearch(q = term, ontology = "cl"))
      as(tmp, "data.frame")
    }, error = function(e) {
      NULL
    })
    
    if (is.null(df) || nrow(df) == 0) {
      return(data.frame(
        originalname = term,
        CLname       = NA,
        CLID         = NA,
        type         = NA,
        stringsAsFactors = FALSE
      ))
    }
    
    df <- df[grep("CL:", df$obo_id), , drop = FALSE]
    
    if (nrow(df) == 0) {
      return(data.frame(
        originalname = term,
        CLname       = NA,
        CLID         = NA,
        type         = NA,
        stringsAsFactors = FALSE
      ))
    }

    data.frame(
      originalname = term,
      CLname       = df$label[1],
      CLID         = df$obo_id[1],
      type         = NA,
      stringsAsFactors = FALSE
    )
  })

  cv <- do.call(rbind, lookup_res)
  
  merged <- rbind(ex, cv)

  fwrite(
    merged,
    file = compiled_path
  )
  
  message("Update completed, ", nrow(cv), " rows added.")
}