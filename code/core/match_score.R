library(data.table)

# Configurable paths — set these before source()ing this file to override.
# Defaults reproduce the original standalone behaviour.
if (!exists("input_path"))      input_path      <- "TS_anno.csv"
if (!exists("output_path"))     output_path     <- "all_TS.csv"
if (!exists("compiled_path"))   compiled_path   <- "compiled.csv"
if (!exists("relation_path"))   relation_path   <- "relation.csv"
if (!exists("extra_base_cols")) extra_base_cols <- character(0)

# Run from project root (Capstone_CC/)

clean_string <- function(x) {
  if (is.null(x)) return(x)
  x <- tolower(x)
  x <- gsub("cells", "cell", x)
  x <- trimws(x)
  x <- sub('^\\s*[0-9]+[\\.|\\)|-]+\\s*', '', x)
  return(x)
}

match_clean <- function(query_vec, dict_key_vec, dict_return_vec) {
  q_clean  <- clean_string(query_vec)
  # d_clean  <- clean_string(dict_key_vec)
  # idx <- match(q_clean, d_clean)
  idx <- match(q_clean, dict_key_vec)
  out <- dict_return_vec[idx]
  return(out)
}

is_missing_str <- function(x) {
  bad <- is.na(x) | trimws(x) == "" | tolower(trimws(x)) == "na"
  return(bad)
}

d_raw <- fread(input_path,
               data.table = FALSE,
               na.strings = NULL,
               encoding = "UTF-8")

d <- d_raw

if ("tissue" %in% colnames(d)) {
  d$tissue <- sub('_', ' ', d$tissue)
}

cl <- fread(compiled_path,
            data.table = FALSE,
            na.strings = NULL,
            encoding = "UTF-8")

hier_raw <- as.matrix(read.csv(relation_path, as.is = TRUE, header = FALSE))
hier <- rbind(hier_raw, hier_raw[, 2:1, drop = FALSE])

child_vec <- hier[, 2]
parent_vec <- hier[, 1]

hv_list <- tapply(parent_vec, child_vec, function(v) unique(v), simplify = FALSE)

expand_bt <- function(bt_vec) {
  if (is.null(bt_vec) || length(bt_vec) == 0) return(character(0))
  parents <- hv_list[bt_vec]
  parents <- parents[!vapply(parents, is.null, logical(1))]
  unique(c(bt_vec, unlist(parents, use.names = FALSE)))
}

ann_cols <- grep('_annotation$', colnames(d), value = TRUE)

for (ann_col in ann_cols) {
  new_clname_col    <- sub('_annotation$','_clname', ann_col)
  new_clid_col      <- sub('_annotation$','_clid', ann_col)
  new_broadtype_col <- sub('_annotation$','_broadtype', ann_col)
  
  d[, new_clname_col]    <- match_clean(d[, ann_col], cl[,1], cl[,2])
  d[, new_clid_col]      <- match_clean(d[, ann_col], cl[,1], cl[,3])
  d[, new_broadtype_col] <- match_clean(d[, ann_col], cl[,1], cl[,4])
}

d <- d[!is_missing_str(d$manual_broadtype), ]
d <- d[!is_missing_str(d$marker), ]

score_cols <- setdiff(ann_cols, "manual_annotation")

for (ann_col in score_cols) {
  
  agreement_col <- sub('_annotation$','_agreement', ann_col)

  agg <- rep(NA_real_, nrow(d))
  
  for (j in seq_len(nrow(d))) {

    pred_raw <- d[j, ann_col]

    if (is_missing_str(pred_raw)) {
      agg[j] <- NA_real_
      next
    }
    
    if (is_missing_str(d[j, 'manual_annotation']) ||
        is_missing_str(d[j, 'manual_broadtype'])) {
      agg[j] <- NA_real_
      next
    }
    
    
    bt_pred_col <- sub('_annotation$','_broadtype', ann_col)
    
    t1_raw <- strsplit(d[j, 'manual_broadtype'], ',|, ')[[1]]
    t2_raw <- strsplit(d[j, bt_pred_col],          ',|, ')[[1]]
    
    t1_clean <- clean_string(t1_raw)
    t2_clean <- clean_string(t2_raw)
    
    t1_ext <- expand_bt(t1_clean)
    t2_ext <- expand_bt(t2_clean)
    
    t1_ext <- t1_ext[!is_missing_str(t1_ext)]
    t2_ext <- t2_ext[!is_missing_str(t2_ext)]
    
    partscore_flag <- FALSE
    if (length(t1_ext) > 0 && length(t2_ext) > 0) {
      partscore_flag <- length(intersect(t1_ext, t2_ext)) > 0
    }
    
    cln_pred_col <- sub('_annotation$','_clname', ann_col)
    t1_raw_cln <- strsplit(d[j, 'manual_clname'], ',|, ')[[1]]
    t2_raw_cln <- strsplit(d[j, cln_pred_col],    ',|, ')[[1]]
    
    t1_clean_cln <- clean_string(t1_raw_cln)
    t2_clean_cln <- clean_string(t2_raw_cln)

    t1_clean_cln <- t1_clean_cln[!is_missing_str(t1_clean_cln)]
    t2_clean_cln <- t2_clean_cln[!is_missing_str(t2_clean_cln)]
    
    if (length(t1_clean_cln) == 0 && length(t2_clean_cln) == 0) {
      s1 <- FALSE
    } else {
      inter_len <- length(intersect(t1_clean_cln, t2_clean_cln))
      union_len <- length(union(t1_clean_cln, t2_clean_cln))
      s1 <- (union_len > 0 && (inter_len / union_len == 1))
      if (is.na(s1)) s1 <- FALSE
    }
    
    ct_manual_clean <- clean_string(d[j, 'manual_annotation'])
    ct_pred_clean   <- clean_string(pred_raw)
    s2 <- sub('s$','', ct_manual_clean) == sub('s$','', ct_pred_clean)
    
    bt_manual_clean <- clean_string(d[j, 'manual_broadtype'])
    bt_pred_clean   <- clean_string(d[j, bt_pred_col])
    s3 <- (!is_missing_str(bt_manual_clean) &&
             !is_missing_str(bt_pred_clean) &&
             bt_manual_clean == 'malignant cell' &&
             bt_pred_clean   == 'malignant cell')
    
    fullscore_flag <- (s1 | s2 | s3)

    if (fullscore_flag) {
      agg[j] <- 1
    } else if (partscore_flag) {
      agg[j] <- 0.5
    } else {
      agg[j] <- 0
    }
  }
  
  d[, agreement_col] <- agg
}


method_names <- sub('_annotation$','', ann_cols)  # e.g. "manual", "gpt4", "gpt5", ...

collect_cols <- c()
for (m in method_names) {
  ann_col    <- paste0(m, "_annotation")
  cln_col    <- paste0(m, "_clname")
  clid_col   <- paste0(m, "_clid")
  bt_col     <- paste0(m, "_broadtype")
  agr_col    <- paste0(m, "_agreement")

  if (m == "manual") {
    collect_cols <- c(collect_cols,
                      ann_col, cln_col, clid_col, bt_col)
  } else {
    collect_cols <- c(collect_cols,
                      ann_col, cln_col, clid_col, bt_col, agr_col)
  }
}

#base_cols <- c('GeneNumber','PromptStrategy','DifferentialTest','dataset','tissue','marker')
base_cols <- c('dataset', 'tissue', 'marker', extra_base_cols)
out_cols  <- c(base_cols, collect_cols)
out_cols  <- intersect(out_cols, colnames(d)) 

write.csv(d[, out_cols],
          file = output_path,
          row.names = FALSE)