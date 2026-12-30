#!/usr/bin/env Rscript
# ==============================================================================
# Export Main Tables (1-3), Supplementary Tables (S1-S5), and Figure 1
# directly from official OpenNeuro datasets (ds000030, ds005237) and the
# archived component-plane results (LA5c, TCP).
#
# Usage:
#   Rscript Scripts/tools/export_tables_figures.R \
#     --ds000030 /path/to/ds000030 \
#     --ds005237 /path/to/ds005237 \
#     --la5c-results /path/to/LA5c \
#     --tcp-results /path/to/TCP \
#     [--output-dir figures_tables] \
#     [--la5c-schema Scripts/schemas/la5c_item_response_schema_591.csv] \
#     [--tcp-schema Scripts/schemas/tcp_item_response_schema_719.csv]
# ==============================================================================

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OMP_THREAD_LIMIT = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  BLIS_NUM_THREADS = "1",
  BLAS_NUM_THREADS = "1",
  RCPP_PARALLEL_NUM_THREADS = "1",
  R_DATATABLE_NUM_THREADS = "1"
)
options(mc.cores = 1L, warn = 1L)

omp_lib <- file.path(R.home("lib"), "libomp.dylib")
if (file.exists(omp_lib)) dyn.load(omp_lib, local = FALSE)

suppressPackageStartupMessages({
  library(RhpcBLASctl)
  library(mgcv)
  library(data.table)
  library(dplyr)
  library(tibble)
  library(jsonlite)
  library(xml2)
  library(flextable)
  library(officer)
  library(ggplot2)
  library(patchwork)
  library(scico)
  library(metR)
  library(scales)
  library(grid)
})

RhpcBLASctl::blas_set_num_threads(1L)
RhpcBLASctl::omp_set_num_threads(1L)
data.table::setDTthreads(1L)

# ==============================================================================
# CLI Argument Parsing (No Hardcoded Local Directories)
# ==============================================================================
get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = TRUE)))
  }
  getwd()
}

parse_cli_args <- function(args) {
  opts <- list(
    ds000030     = Sys.getenv("DS000030_DIR", unset = ""),
    ds005237     = Sys.getenv("DS005237_DIR", unset = ""),
    la5c_results = Sys.getenv("LA5C_RESULTS_DIR", unset = ""),
    tcp_results  = Sys.getenv("TCP_RESULTS_DIR", unset = ""),
    output_dir   = Sys.getenv("JPCS_OUTPUT_DIR", unset = "figures_tables"),
    la5c_schema  = "",
    tcp_schema   = ""
  )

  key_map <- c(
    "--ds000030"     = "ds000030",
    "--ds005237"     = "ds005237",
    "--la5c-results" = "la5c_results",
    "--tcp-results"  = "tcp_results",
    "--output-dir"   = "output_dir",
    "--la5c-schema"  = "la5c_schema",
    "--tcp-schema"   = "tcp_schema"
  )

  i <- 1L
  pos_args <- character(0)
  while (i <= length(args)) {
    a <- args[i]
    if (grepl("^--[^=]+=", a)) {
      flag <- sub("=.*$", "", a)
      val  <- sub("^--[^=]+=", "", a)
      if (!flag %in% names(key_map)) stop("Unknown option: ", flag)
      opts[[key_map[[flag]]]] <- val
      i <- i + 1L
    } else if (a %in% names(key_map)) {
      if (i == length(args)) stop("Missing value for option: ", a)
      opts[[key_map[[a]]]] <- args[i + 1L]
      i <- i + 2L
    } else if (a %in% c("-h", "--help")) {
      cat(
        "Usage:\n",
        "  Rscript Scripts/tools/export_tables_figures.R \\\n",
        "    --ds000030 <path> --ds005237 <path> \\\n",
        "    --la5c-results <path> --tcp-results <path> \\\n",
        "    [--output-dir <path>]\n",
        sep = ""
      )
      quit(save = "no", status = 0L)
    } else if (grepl("^-", a)) {
      stop("Unknown option: ", a)
    } else {
      pos_args <- c(pos_args, a)
      i <- i + 1L
    }
  }

  if (length(pos_args) >= 4L) {
    if (!nzchar(opts$ds000030))     opts$ds000030     <- pos_args[1L]
    if (!nzchar(opts$ds005237))     opts$ds005237     <- pos_args[2L]
    if (!nzchar(opts$la5c_results)) opts$la5c_results <- pos_args[3L]
    if (!nzchar(opts$tcp_results))  opts$tcp_results  <- pos_args[4L]
    if (length(pos_args) >= 5L)     opts$output_dir   <- pos_args[5L]
  }

  sdir <- get_script_dir()
  default_schema_dir <- file.path(dirname(sdir), "schemas")
  if (!nzchar(opts$la5c_schema)) {
    cand <- file.path(default_schema_dir, "la5c_item_response_schema_591.csv")
    if (file.exists(cand)) opts$la5c_schema <- cand
  }
  if (!nzchar(opts$tcp_schema)) {
    cand <- file.path(default_schema_dir, "tcp_item_response_schema_719.csv")
    if (file.exists(cand)) opts$tcp_schema <- cand
  }

  req <- c("ds000030", "ds005237", "la5c_results", "tcp_results")
  miss <- req[!vapply(req, function(k) nzchar(opts[[k]]), logical(1L))]
  if (length(miss) > 0L) {
    stop(
      "Missing required path argument(s): ", paste(miss, collapse = ", "), "\n",
      "Supply --ds000030, --ds005237, --la5c-results, and --tcp-results."
    )
  }
  if (!nzchar(opts$tcp_schema) || !file.exists(opts$tcp_schema)) {
    stop("Missing 719-item TCP schema CSV; supply --tcp-schema <path>.")
  }
  opts
}

cli <- parse_cli_args(commandArgs(trailingOnly = TRUE))
ds30_dir <- normalizePath(cli$ds000030, mustWork = TRUE)
ds37_dir <- normalizePath(cli$ds005237, mustWork = TRUE)
la5c_res <- normalizePath(cli$la5c_results, mustWork = TRUE)
tcp_res  <- normalizePath(cli$tcp_results, mustWork = TRUE)
tcp_schema_719_path  <- normalizePath(cli$tcp_schema, mustWork = TRUE)
la5c_schema_591_path <- if (nzchar(cli$la5c_schema) && file.exists(cli$la5c_schema)) {
  normalizePath(cli$la5c_schema, mustWork = TRUE)
} else {
  ""
}
out_dir <- cli$output_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir, mustWork = TRUE)

# ==============================================================================
# I/O and Formatting Helpers (Primary OpenNeuro & Archived Results Only)
# ==============================================================================
na_tokens <- c("", "NA", "n/a", "N/A", "NaN", "nan", "#N/A", ".")

read_delim_auto <- function(path) {
  first_ln <- readLines(path, n = 1L, warn = FALSE, encoding = "UTF-8")
  is_semi <- grepl(";", first_ln, fixed = TRUE)
  df <- as.data.frame(data.table::fread(
    path,
    sep = if (is_semi) ";" else ",",
    dec = if (is_semi) "," else ".",
    na.strings = na_tokens,
    encoding = "UTF-8"
  ))
  names(df) <- sub("^\ufeff", "", names(df))
  num_pat <- "^[-+]?[0-9]*[.,]?[0-9]+([eE][-+]?[0-9]+)?$"
  for (nm in names(df)) {
    if (is.character(df[[nm]])) {
      v <- trimws(df[[nm]])
      ne <- v[nzchar(v) & !is.na(v)]
      if (length(ne) > 0L && all(grepl(num_pat, ne))) {
        df[[nm]] <- as.numeric(gsub(",", ".", v, fixed = TRUE))
      }
    }
  }
  df
}

read_bids_tsv <- function(path, skip_first = FALSE, enc = "UTF-8") {
  lns <- readLines(path, warn = FALSE, encoding = enc)
  lns[1L] <- sub("^\ufeff", "", lns[1L])
  if (skip_first) lns <- lns[-1L]
  df <- utils::read.delim(
    text = paste(lns, collapse = "\n"),
    sep = "\t", quote = "", na.strings = na_tokens,
    stringsAsFactors = FALSE, check.names = FALSE
  )
  names(df) <- gsub('^"|"$', "", trimws(names(df)))
  for (nm in names(df)) {
    if (is.character(df[[nm]])) {
      v <- gsub('^"|"$', "", trimws(df[[nm]]))
      v[v %in% na_tokens] <- NA_character_
      df[[nm]] <- v
    }
  }
  df
}

read_bids_definitions_tsv <- function(path, enc = "latin1") {
  df <- utils::read.delim(
    path, sep = "\t", quote = "\"", fileEncoding = enc,
    stringsAsFactors = FALSE, check.names = FALSE
  )
  names(df) <- gsub('^"|"$', "", trimws(names(df)))
  df
}

to_num <- function(x) {
  if (is.numeric(x)) return(x)
  v <- trimws(as.character(x))
  v[v %in% na_tokens] <- NA_character_
  suppressWarnings(as.numeric(gsub(",", ".", v, fixed = TRUE)))
}

fmt_mean_sd <- function(x, digits = 1) {
  x <- x[is.finite(x)]
  sprintf(paste0("%.", digits, "f (%.", digits, "f)"), mean(x), stats::sd(x))
}

fmt_npct <- function(k, n) {
  pct <- 100 * k / n
  if (k == 0L) return("0 (0%)")
  if (pct < 10) sprintf("%d (%.1f%%)", k, pct) else sprintf("%d (%.0f%%)", k, pct)
}

fmt_est <- function(x, digits = 3) {
  ifelse(is.na(x), "\u2014", sprintf(paste0("%.", digits, "f"), x))
}

fmt_signed <- function(x, digits = 2) {
  vapply(x, function(v) {
    if (!is.finite(v)) return("\u2014")
    r <- round(v, digits)
    z_str <- sprintf(paste0("%.", digits, "f"), 0)
    if (abs(r) < 1e-9) return(z_str)
    if (r > 0) sprintf(paste0("+%.", digits, "f"), r) else sub("^-", "\u2212", sprintf(paste0("%.", digits, "f"), r))
  }, character(1))
}

fmt_bound <- function(x, digits = 3) {
  vapply(x, function(v) {
    if (!is.finite(v)) return("\u2014")
    r <- round(v, digits)
    if (abs(r) < 1e-9) return(sprintf(paste0("%.", digits, "f"), 0))
    sub("^-", "\u2212", sprintf(paste0("%.", digits, "f"), r))
  }, character(1))
}

fmt_interval <- function(lo, hi, sep = " to ") {
  paste0(fmt_bound(lo, 3), sep, fmt_bound(hi, 3))
}

fmt_p <- function(p) {
  vapply(p, function(v) {
    if (!is.finite(v)) return("\u2014")
    if (v < 0.001) "< .001" else sub("^0", "", sprintf("%.3f", v))
  }, character(1))
}

spearman_vec <- function(score_mat, y) {
  yv <- to_num(y)
  keep <- is.finite(yv)
  stopifnot(sum(keep) >= 10L)
  as.numeric(stats::cor(score_mat[keep, , drop = FALSE], yv[keep], method = "spearman"))
}

cohen_d_vec <- function(score_mat, y_bin) {
  yv <- to_num(y_bin)
  keep <- is.finite(yv)
  y <- as.integer(yv[keep])
  stopifnot(all(y %in% 0:1))
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  vapply(seq_len(ncol(score_mat)), function(j) {
    s <- as.numeric(score_mat[keep, j])
    x1 <- s[y == 1L]; x0 <- s[y == 0L]
    sp <- sqrt(((n1 - 1L) * stats::var(x1) + (n0 - 1L) * stats::var(x0)) / (n1 + n0 - 2L))
    (mean(x1) - mean(x0)) / sp
  }, numeric(1))
}

compute_response_styles <- function(mat_num) {
  mins <- apply(mat_num, 2L, min, na.rm = TRUE)
  maxs <- apply(mat_num, 2L, max, na.rm = TRUE)
  rngs <- maxs - mins
  stopifnot(all(rngs > 0))
  scaled01 <- sweep(sweep(mat_num, 2L, mins, "-"), 2L, rngs, "/")
  acq_raw <- rowMeans(scaled01)
  acq_norm <- (acq_raw - min(acq_raw)) / (max(acq_raw) - min(acq_raw))
  longstr <- apply(mat_num, 1L, function(r) max(rle(as.character(r))$lengths))
  list(acquiescence = acq_norm, longstring = as.numeric(longstr))
}

a4_text_w <- (21.0 - 2 * 2.54) / 2.54  # 15.92 cm = 6.2677 in (A4 with 2.54 cm margins)

fit_ft_width <- function(ft, max_width = a4_text_w) {
  ft <- flextable::autofit(ft)
  w <- flextable::flextable_dim(ft)$widths
  if (sum(w) > max_width) {
    ft <- flextable::width(ft, width = w * (max_width / sum(w)))
  }
  ft
}

style_clean_ft <- function(ft, section_rows = integer(0), indent_rows = integer(0),
                           rule_above_rows = integer(0), font_sz = 11, max_width = a4_text_w) {
  nc <- flextable::ncol_keys(ft)
  ft <- ft %>%
    flextable::font(fontname = "Times New Roman", part = "all") %>%
    flextable::fontsize(size = font_sz, part = "all") %>%
    flextable::bold(part = "header", bold = TRUE) %>%
    flextable::align(j = 1, align = "left", part = "all")
  if (nc >= 2L) ft <- flextable::align(ft, j = 2:nc, align = "center", part = "all")
  ft <- ft %>%
    flextable::padding(padding.top = 2.0, padding.bottom = 2.0, padding.left = 5, padding.right = 5, part = "all") %>%
    flextable::border_remove() %>%
    flextable::hline_top(part = "header", border = officer::fp_border(color = "black", width = 1.2)) %>%
    flextable::hline(part = "header", border = officer::fp_border(color = "black", width = 0.8)) %>%
    flextable::hline_bottom(part = "body", border = officer::fp_border(color = "black", width = 1.2))
  if (length(indent_rows)) {
    ft <- flextable::padding(ft, i = indent_rows, j = 1, padding.left = 16, part = "body")
  }
  if (length(section_rows)) {
    ft <- flextable::italic(ft, i = section_rows, j = 1, italic = TRUE, part = "body")
    ft <- flextable::padding(ft, i = section_rows, padding.top = 4.5, padding.bottom = 1.5, part = "body")
  }
  if (length(rule_above_rows)) {
    for (ri in rule_above_rows) {
      if (ri > 1L) {
        ft <- flextable::hline(ft, i = ri - 1L, border = officer::fp_border(color = "grey70", width = 0.5), part = "body")
      }
    }
  }
  fit_ft_width(ft, max_width = max_width)
}

strip_docx_author_metadata <- function(docx_path) {
  td <- tempfile("docx_clean_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  utils::unzip(docx_path, exdir = td)
  core_p <- file.path(td, "docProps", "core.xml")
  if (file.exists(core_p)) {
    txt <- paste(readLines(core_p, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    txt <- gsub("<dc:creator>.*?</dc:creator>", "<dc:creator/>", txt)
    txt <- gsub("<cp:lastModifiedBy>.*?</cp:lastModifiedBy>", "<cp:lastModifiedBy/>", txt)
    writeLines(txt, core_p, useBytes = TRUE)
  }
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(td)
  all_f <- list.files(".", recursive = TRUE, all.files = TRUE, no.. = TRUE)
  all_f <- all_f[!file.info(all_f)$isdir]
  unlink(docx_path)
  utils::zip(docx_path, files = all_f, flags = "-q")
}

load_checkpoint_for_key <- function(plane_subdir, target_key) {
  rds_files <- list.files(file.path(plane_subdir, "pass1_checkpoints"), pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
  for (f in rds_files) {
    cp <- base::readRDS(f); res <- cp$result[[1L]]
    if (identical(res$job$key, target_key)) return(res)
  }
  stop("Checkpoint not found for ", target_key)
}

extract_checkpoint_vector <- function(cp_dir, scores_df, B_mat, all_ids, subfolder, target_key, expected_cases = NULL) {
  cp_res <- load_checkpoint_for_key(file.path(cp_dir, "b1b2", subfolder), target_key)
  y_all  <- as.numeric(cp_res$job$pd_points$y)
  pts    <- cp_res$job$points
  stopifnot(length(y_all) == length(all_ids), all(is.finite(y_all)), is.null(cp_res$job$restore))
  pts_id <- vapply(seq_len(nrow(pts)), function(j) {
    d2 <- (B_mat[, "b1"] - pts$b1[j])^2 + (B_mat[, "b2"] - pts$b2[j])^2
    i <- which.min(d2)
    stopifnot(d2[i] < 1e-12)
    all_ids[i]
  }, character(1))
  order_candidates <- list(
    dt     = all_ids[data.table::chorder(all_ids)],
    sorted = sort(all_ids),
    scores = trimws(as.character(scores_df$participant_id))
  )
  matched_order <- NULL
  for (cand in order_candidates) {
    if (all(abs(y_all[match(pts_id, cand)] - pts$y) < 1e-9)) {
      matched_order <- cand
      break
    }
  }
  stopifnot(!is.null(matched_order))
  vec <- y_all[match(all_ids, matched_order)]
  if (!is.null(expected_cases) && is.finite(expected_cases)) {
    stopifnot(sum(as.integer(round(vec)) == 1L) == as.integer(expected_cases))
  }
  vec
}

# ==============================================================================
# 1. Load Archived Component Results and Official OpenNeuro BIDS Files
# ==============================================================================
la_emb  <- read_delim_auto(file.path(la5c_res, "uniform/embedding_base_b1b2b3.csv"))
tcp_emb <- read_delim_auto(file.path(tcp_res, "uniform/embedding_base_b1b2b3.csv"))
la_ids  <- trimws(as.character(la_emb$participant_id))
tcp_ids <- trimws(as.character(tcp_emb$participant_id))
stopifnot(length(la_ids) == 271L, length(tcp_ids) == 175L)

la_B  <- as.matrix(la_emb[, c("b1", "b2", "b3")]); rownames(la_B) <- la_ids
tcp_B <- as.matrix(tcp_emb[, c("b1", "b2", "b3")]); rownames(tcp_B) <- tcp_ids

la_cp_dir  <- list.dirs(file.path(la5c_res, "uniform/component_planes"), recursive = FALSE, full.names = TRUE)[1L]
tcp_cp_dir <- list.dirs(file.path(tcp_res, "uniform/component_planes"), recursive = FALSE, full.names = TRUE)[1L]
la_scores  <- read_delim_auto(file.path(la_cp_dir, "scores.csv")); rownames(la_scores) <- trimws(la_scores$participant_id)
tcp_scores <- read_delim_auto(file.path(tcp_cp_dir, "scores.csv")); rownames(tcp_scores) <- trimws(tcp_scores$participant_id)

ci_la  <- read_delim_auto(file.path(la5c_res, "uniform/component_items.csv"))
ci_tcp <- read_delim_auto(file.path(tcp_res, "uniform/component_items.csv"))
la_591_set  <- subset(ci_la, component == "b1")$item
tcp_581_set <- subset(ci_tcp, component == "b1")$item
stopifnot(length(la_591_set) == 591L, length(tcp_581_set) == 581L)

# Reconstruct complete LA5c 271 x 591 matrix directly from official OpenNeuro ds000030 TSVs
inst_json_map <- c(
  asrs = "asrs", barratt = "barratt", bipolarii = "bipolar_ii",
  chaphyp = "chaphyp", chapinf = "chapinf", chapper = "chapper",
  chapphy = "chapphy", chapsoc = "chapsoc", dickman = "dickman",
  eysenck = "eysenck", golden = "golden", hopkins = "hopkins",
  mpq = "mpq", tci = "tci"
)

read_ds30_aligned <- function(fname) {
  df <- read_bids_tsv(file.path(ds30_dir, fname))
  df[match(la_ids, trimws(as.character(df$participant_id))), , drop = FALSE]
}

la_tsv_cache <- lapply(inst_json_map, function(stem) {
  read_ds30_aligned(file.path("phenotype", paste0(stem, ".tsv")))
})
names(la_tsv_cache) <- names(inst_json_map)

if (nzchar(la5c_schema_591_path)) {
  la_schema_591 <- read_delim_auto(la5c_schema_591_path)
  la_item_cols  <- la_schema_591$var
  stopifnot(length(la_item_cols) == 591L, setequal(la_item_cols, la_591_set))
} else {
  la_item_cols <- la_591_set
}

la_X <- vapply(la_item_cols, function(col) {
  parts <- strsplit(col, "\\.")[[1L]]
  to_num(la_tsv_cache[[parts[2L]]][[parts[3L]]])
}, numeric(length(la_ids)))
rownames(la_X) <- la_ids
stopifnot(nrow(la_X) == 271L, ncol(la_X) == 591L, !anyNA(la_X))

# Reconstruct complete TCP 175 x 581 matrix directly from official OpenNeuro ds005237 TSVs
tcp_schema_719 <- read_delim_auto(tcp_schema_719_path)
stopifnot(nrow(tcp_schema_719) == 719L, all(tcp_581_set %in% tcp_schema_719$var))
tcp_schema_581 <- tcp_schema_719[tcp_schema_719$var %in% tcp_581_set, , drop = FALSE]
tcp_item_cols  <- tcp_schema_581$var
stopifnot(length(tcp_item_cols) == 581L)

tcp_inst_tsv_map <- c(
  asi     = "anxsi01.tsv",
  bapq    = "bapq01.tsv",
  bis     = "bis01.tsv",
  bisbas  = "bisbas01.tsv",
  cerq    = "cerq01.tsv",
  cogfq   = "cogfq01.tsv",
  ctq     = "ctq01.tsv",
  dass    = "dass01.tsv",
  dospert = "dospert01.tsv",
  ecr     = "ecr01.tsv",
  mspss   = "mspss01.tsv",
  nffi    = "nffi01.tsv",
  poms    = "poms01.tsv",
  pss     = "pss01.tsv",
  pum     = "pum01.tsv",
  rrs     = "rrs01.tsv",
  rsri    = "rsri01.tsv",
  shaps   = "shaps01.tsv",
  stai    = "stai01.tsv",
  tci     = "tci01.tsv",
  teps    = "teps01.tsv"
)

read_ds37_pheno_aligned <- function(fname) {
  df <- read_bids_tsv(file.path(ds37_dir, "phenotype", fname), skip_first = FALSE, enc = "latin1")
  sk <- trimws(as.character(df$subjectkey))
  df <- df[!is.na(sk) & grepl("^NDAR_", sk), , drop = FALSE]
  df[match(tcp_ids, trimws(as.character(df$subjectkey))), , drop = FALSE]
}

tcp_tsv_cache <- lapply(tcp_inst_tsv_map, read_ds37_pheno_aligned)
names(tcp_tsv_cache) <- names(tcp_inst_tsv_map)

tcp_X <- vapply(seq_along(tcp_item_cols), function(j) {
  col <- tcp_item_cols[j]
  parts <- strsplit(col, "\\.")[[1L]]
  inst <- parts[2L]
  code <- paste(parts[-c(1L, 2L)], collapse = ".")
  valid_lv <- as.integer(strsplit(as.character(tcp_schema_581$valid_levels[j]), "\\|")[[1L]])
  v <- to_num(tcp_tsv_cache[[inst]][[code]])
  iv <- as.integer(round(v))
  stopifnot(all(is.finite(v)), all(abs(v - iv) < 1e-8), all(iv %in% valid_lv))
  as.numeric(iv)
}, numeric(length(tcp_ids)))
colnames(tcp_X) <- tcp_item_cols
rownames(tcp_X) <- tcp_ids
stopifnot(nrow(tcp_X) == 175L, ncol(tcp_X) == 581L, !anyNA(tcp_X))

la_styles  <- compute_response_styles(la_X)
tcp_styles <- compute_response_styles(tcp_X)

# Diagnostic coverage & eligible binary outcome vectors from archived GAM checkpoints
la_cov  <- read_delim_auto(file.path(la5c_res, "diagnostic_coverage.csv"))
tcp_cov <- read_delim_auto(file.path(tcp_res, "diagnostic_coverage.csv"))
la_nodiag  <- la_cov$cases[la_cov$outcome == "NODIAG"]
tcp_nodiag <- tcp_cov$cases[tcp_cov$outcome == "NODIAG"]

la_elig_keys  <- la_cov$outcome[as.logical(la_cov$eligible)]
tcp_elig_keys <- tcp_cov$outcome[as.logical(tcp_cov$eligible)]

la_dx_wide <- as.data.frame(lapply(stats::setNames(la_elig_keys, la_elig_keys), function(k) {
  exp_c <- la_cov$cases[match(k, la_cov$outcome)]
  as.integer(round(extract_checkpoint_vector(la_cp_dir, la_scores, la_B, la_ids, "wide_diagnoses", k, exp_c)))
}), check.names = FALSE)
rownames(la_dx_wide) <- la_ids

tcp_dx_wide <- as.data.frame(lapply(stats::setNames(tcp_elig_keys, tcp_elig_keys), function(k) {
  exp_c <- tcp_cov$cases[match(k, tcp_cov$outcome)]
  as.integer(round(extract_checkpoint_vector(tcp_cp_dir, tcp_scores, tcp_B, tcp_ids, "wide_diagnoses", k, exp_c)))
}), check.names = FALSE)
rownames(tcp_dx_wide) <- tcp_ids

# LA5c primary BIDS phenotype TSVs (ds000030)
la_pt      <- read_ds30_aligned("participants.tsv")
la_dm      <- read_ds30_aligned("phenotype/demographics.tsv")
la_hopkins <- la_tsv_cache[["hopkins"]]
la_dickman <- la_tsv_cache[["dickman"]]
la_barratt <- la_tsv_cache[["barratt"]]
la_tci     <- la_tsv_cache[["tci"]]
la_chaphyp <- la_tsv_cache[["chaphyp"]]
la_chapper <- la_tsv_cache[["chapper"]]
la_chapsoc <- la_tsv_cache[["chapsoc"]]
la_chapphy <- la_tsv_cache[["chapphy"]]
la_bprs    <- read_ds30_aligned("phenotype/bprs.tsv")
la_hlth    <- read_ds30_aligned("phenotype/health.tsv")

la_edu <- to_num(la_dm$school_yrs); la_edu[la_edu >= 99] <- NA_real_
la_emp <- as.integer(to_num(la_hlth$la2khealth19) == 1)
stopifnot(!anyNA(la_emp), sum(la_emp == 1L) == 112L)
stopifnot(sum(is.finite(to_num(la_bprs$bprs_positive))) == 141L)

la_polypharmacy <- extract_checkpoint_vector(la_cp_dir, la_scores, la_B, la_ids, "med_poly", "polypharmacy")

# Official LA5c item wordings and response levels from OpenNeuro ds000030/phenotype/*.json
la_json_cache <- lapply(inst_json_map, function(stem) {
  jsonlite::fromJSON(file.path(ds30_dir, "phenotype", paste0(stem, ".json")), simplifyVector = FALSE)
})
names(la_json_cache) <- names(inst_json_map)

wording_la <- vapply(la_item_cols, function(col) {
  parts <- strsplit(col, "\\.")[[1L]]
  inst <- parts[2L]; code <- parts[3L]
  desc <- la_json_cache[[inst]][[code]]$Description
  stopifnot(is.character(desc), length(desc) == 1L, nzchar(desc))
  desc <- sub("^[0-9]+\\.\\s*", "", trimws(desc))
  sub('anything"$', "anything?", desc)
}, character(1))

describe_levels <- function(lev_nums) {
  lev_nums <- sort(unique(as.integer(lev_nums)))
  if (length(lev_nums) == 2L) {
    sprintf("Binary (%d/%d)", lev_nums[1L], lev_nums[2L])
  } else {
    sprintf("%d ordered categories (%d\u2013%d)", length(lev_nums), lev_nums[1L], lev_nums[length(lev_nums)])
  }
}

la_scale_desc <- vapply(names(inst_json_map), function(inst) {
  cols_i <- la_item_cols[vapply(strsplit(la_item_cols, "\\."), `[`, character(1), 2L) == inst]
  jobj <- la_json_cache[[inst]]
  descs <- vapply(cols_i, function(col) {
    code <- strsplit(col, "\\.")[[1L]][3L]
    lv <- jobj[[code]]$Levels
    if (is.list(lv) && length(lv) >= 2L) {
      ks <- suppressWarnings(as.numeric(names(lv)))
      if (all(is.finite(ks))) return(describe_levels(ks))
    }
    describe_levels(la_X[, col])
  }, character(1))
  paste(sort(unique(descs)), collapse = ", ")
}, character(1))

# TCP primary BIDS phenotype files (ds005237)
tcp_pt_raw <- read_bids_tsv(file.path(ds37_dir, "participants.tsv"))
tcp_pt_raw$ndar <- sub("^sub-NDARINV", "NDAR_INV", trimws(as.character(tcp_pt_raw$participant_id)))
tcp_pt <- tcp_pt_raw[match(tcp_ids, tcp_pt_raw$ndar), , drop = FALSE]

tcp_dm_all <- read_bids_tsv(file.path(ds37_dir, "phenotype/demos.tsv"), skip_first = TRUE, enc = "latin1")
tcp_dm <- tcp_dm_all[match(tcp_ids, trimws(as.character(tcp_dm_all$subjectkey))), , drop = FALSE]
tcp_edu <- to_num(tcp_dm$grade_completed); tcp_edu[tcp_edu >= 99] <- NA_real_

tcp_madrs_df <- read_ds37_pheno_aligned("madrs01.tsv")
tcp_panss_df <- read_ds37_pheno_aligned("panss01.tsv")
tcp_nffi_df  <- tcp_tsv_cache[["nffi"]]
tcp_tci_df   <- tcp_tsv_cache[["tci"]]

get_tcp_verified_interview <- function(df, item_cols, tot_col, lo_v, hi_v) {
  imat <- sapply(df[, item_cols, drop = FALSE], to_num)
  tot  <- to_num(df[[tot_col]])
  ok <- apply(imat, 1L, function(r) all(is.finite(r) & r >= lo_v & r <= hi_v)) &
        is.finite(tot) & (abs(rowSums(imat) - tot) < 1e-6)
  ifelse(ok, tot, NA_real_)
}

tcp_madrs <- get_tcp_verified_interview(
  tcp_madrs_df,
  c("madrssad", "madrspes", "madrssui", "madrsslp", "madrsfee",
    "madrslas", "madrscon", "madrsten", "madrsapp", "madrsaps"),
  "madrstot", 0, 6
)
tcp_panss_pos <- get_tcp_verified_interview(tcp_panss_df, sprintf("pos_p%d", 1:7), "panss_positive", 1, 7)
tcp_panss_neg <- get_tcp_verified_interview(tcp_panss_df, sprintf("neg_n%d", 1:7), "panss_negative", 1, 7)
tcp_panss_gen <- get_tcp_verified_interview(tcp_panss_df, sprintf("gps_g%d", 1:16), "panss_general", 1, 7)
stopifnot(sum(is.finite(tcp_madrs)) == 166L, sum(is.finite(tcp_panss_pos)) == 166L,
          sum(is.finite(tcp_panss_neg)) == 162L, sum(is.finite(tcp_panss_gen)) == 165L)

clean_tcp_scale_vec <- function(raw_vec) {
  v <- to_num(raw_vec)
  v[!is.finite(v) | v < -5 | v %in% c(888, 999, 9999)] <- NA_real_
  v
}

# Official TCP item wordings directly from OpenNeuro ds005237/phenotype/*_definitions.tsv
wording_tcp <- character(0)
for (inst in names(tcp_inst_tsv_map)) {
  def_fn <- sub("\\.tsv$", "_definitions.tsv", tcp_inst_tsv_map[[inst]])
  ddf <- read_bids_definitions_tsv(file.path(ds37_dir, "phenotype", def_fn), enc = "latin1")
  en <- trimws(as.character(ddf$ElementName))
  ed <- trimws(as.character(ddf$ElementDescription))
  keep <- !is.na(en) & nzchar(en)
  ed_clean <- sub("^[0-9]+\\.\\s*", "", ifelse(is.na(ed[keep]), "", ed[keep]))
  wording_tcp <- c(wording_tcp, stats::setNames(ed_clean, paste0("psy.", inst, ".", en[keep])))
}

# ==============================================================================
# 2. TABLE 1 (Sample Characteristics and Questionnaire Coverage)
# ==============================================================================
la_race <- trimws(as.character(la_dm$race_main))
la_race_na <- is.na(la_race) | !nzchar(la_race)
tcp_race <- trimws(as.character(tcp_dm$racial))
tcp_race_na <- is.na(tcp_race) | tcp_race == "999"

t1_df <- tribble(
  ~Characteristic,                          ~LA5c,                                                    ~TCP,                                                     ~indent,
  "Age, years",                             fmt_mean_sd(to_num(la_pt$age), 1),                        fmt_mean_sd(to_num(tcp_pt$age), 1),                       0L,
  "Education, years",                       fmt_mean_sd(la_edu, 1),                                   fmt_mean_sd(tcp_edu, 1),                                  0L,
  "Sex",                                    "",                                                       "",                                                       0L,
  "Female",                                 fmt_npct(sum(la_pt$gender == "F", na.rm = TRUE), 271),    fmt_npct(sum(tcp_pt$sex == "F", na.rm = TRUE), 175),      1L,
  "Male",                                   fmt_npct(sum(la_pt$gender == "M", na.rm = TRUE), 271),    fmt_npct(sum(tcp_pt$sex == "M", na.rm = TRUE), 175),      1L,
  "Other",                                  fmt_npct(0L, 271),                                        fmt_npct(sum(tcp_pt$sex == "O", na.rm = TRUE), 175),      1L,
  "Race",                                   "",                                                       "",                                                       0L,
  "American Indian or Alaska Native",       fmt_npct(sum(la_race == "1", na.rm = TRUE), 271),         fmt_npct(sum(tcp_race == "1", na.rm = TRUE), 175),        1L,
  "Asian",                                  fmt_npct(sum(la_race == "2", na.rm = TRUE), 271),         fmt_npct(sum(tcp_race == "2", na.rm = TRUE), 175),        1L,
  "Black or African American",              fmt_npct(sum(la_race == "4", na.rm = TRUE), 271),         fmt_npct(sum(tcp_race == "4", na.rm = TRUE), 175),        1L,
  "More than one race",                     fmt_npct(sum(la_race == "6", na.rm = TRUE), 271),         fmt_npct(0L, 175),                                        1L,
  "Native Hawaiian or Pacific Islander",    fmt_npct(sum(la_race == "3", na.rm = TRUE), 271),         fmt_npct(sum(tcp_race == "3", na.rm = TRUE), 175),        1L,
  "White",                                  fmt_npct(sum(la_race == "5", na.rm = TRUE), 271),         fmt_npct(sum(tcp_race == "5", na.rm = TRUE), 175),        1L,
  "Not reported",                           fmt_npct(sum(la_race_na), 271),                           fmt_npct(sum(tcp_race_na), 175),                          1L,
  "Ethnicity",                              "",                                                       "",                                                       0L,
  "Hispanic or Latino",                     fmt_npct(sum(to_num(la_dm$ethnicity) == 1, na.rm = TRUE), 271), fmt_npct(sum(to_num(tcp_dm$ethnic) == 2, na.rm = TRUE), 175), 1L,
  "Not Hispanic or Latino",                 fmt_npct(sum(to_num(la_dm$ethnicity) == 2, na.rm = TRUE), 271), fmt_npct(sum(to_num(tcp_dm$ethnic) == 1, na.rm = TRUE), 175), 1L,
  "Recruitment group",                      "",                                                       "",                                                       0L,
  "General population",                     fmt_npct(sum(la_pt$diagnosis == "CONTROL"), 271),         fmt_npct(sum(tcp_pt$Group == "GenPop"), 175),             1L,
  "Clinical group",                         fmt_npct(sum(la_pt$diagnosis != "CONTROL"), 271),         fmt_npct(sum(tcp_pt$Group == "Patient"), 175),            1L,
  "Clinical status (SCID)",                 "",                                                       "",                                                       0L,
  "No diagnosis",                           fmt_npct(la_nodiag, 271),                                 fmt_npct(tcp_nodiag, 175),                                1L,
  "Any lifetime diagnosis",                 fmt_npct(271L - la_nodiag, 271),                          fmt_npct(175L - tcp_nodiag, 175),                         1L,
  "Questionnaire battery",                  "",                                                       "",                                                       0L,
  "Questionnaires",                         "14",                                                     "20",                                                     1L,
  "Complete items",                         "591",                                                    "581",                                                    1L
)

ft1 <- flextable::flextable(t1_df[, c("Characteristic", "LA5c", "TCP")]) %>%
  flextable::compose(part = "header", j = "LA5c",
                     value = flextable::as_paragraph("LA5c (", flextable::as_i("N"), " = 271)")) %>%
  flextable::compose(part = "header", j = "TCP",
                     value = flextable::as_paragraph("TCP (", flextable::as_i("N"), " = 175)")) %>%
  style_clean_ft(indent_rows = which(t1_df$indent == 1L), font_sz = 11)

# ==============================================================================
# 3. TABLE 2 (Component Associations: Spearman rho and Cohen's d)
# ==============================================================================
la_quant_vecs <- list(
  hopkins_globalseverity  = to_num(la_hopkins$hopkins_globalseverity),
  dysfunc_total           = to_num(la_dickman$dysfunc_total),
  bis_2npimp              = to_num(la_barratt$bis_2npimp),
  harmavoidance           = to_num(la_tci$harmavoidance),
  chaphypo_total          = to_num(la_chaphyp$chaphypo_total),
  novelty                 = to_num(la_tci$novelty),
  persistance             = to_num(la_tci$persistance),
  reward_dependence       = to_num(la_tci$reward_dependence),
  chapper_total           = to_num(la_chapper$chapper_total),
  chapsoc_total           = to_num(la_chapsoc$chapsoc_total),
  chapphy_total           = to_num(la_chapphy$chapphy_total),
  polypharmacy            = la_polypharmacy,
  bprs_depanx             = to_num(la_bprs$bprs_depanx),
  bprs_negative           = to_num(la_bprs$bprs_negative),
  bprs_mania              = to_num(la_bprs$bprs_mania),
  bprs_positive           = to_num(la_bprs$bprs_positive),
  acquiescence_score_norm = la_styles$acquiescence,
  longstring              = la_styles$longstring
)

tcp_quant_vecs <- list(
  neo_ne        = clean_tcp_scale_vec(tcp_nffi_df$neo2_score_ne),
  neo_ex        = clean_tcp_scale_vec(tcp_nffi_df$neo2_score_ex),
  neo_op        = clean_tcp_scale_vec(tcp_nffi_df$neo2_score_op),
  neo_ag        = clean_tcp_scale_vec(tcp_nffi_df$neo2_score_ag),
  neo_co        = clean_tcp_scale_vec(tcp_nffi_df$neo2_score_co),
  tci_ns        = clean_tcp_scale_vec(tcp_tci_df$tci_ns_sum),
  tci_ha        = clean_tcp_scale_vec(tcp_tci_df$tci_ha_sum),
  tci_rd        = clean_tcp_scale_vec(tcp_tci_df$tci_rd_sum),
  tci_p         = clean_tcp_scale_vec(tcp_tci_df$tci_p_sum),
  tci_sd        = clean_tcp_scale_vec(tcp_tci_df$tci_sd_sum),
  tci_c         = clean_tcp_scale_vec(tcp_tci_df$tci_c_sum),
  tci_st        = clean_tcp_scale_vec(tcp_tci_df$tci_st_sum),
  madrs         = tcp_madrs,
  panss_gen     = tcp_panss_gen,
  panss_neg     = tcp_panss_neg,
  panss_pos     = tcp_panss_pos,
  acquiescence  = tcp_styles$acquiescence,
  longstring    = tcp_styles$longstring
)

add_t2_sec <- function(lbl) tibble(Measure = lbl, b1 = "", b2 = "", b3 = "", is_sec = TRUE, indent = 0L)
add_t2_row <- function(lbl, vals3) tibble(Measure = lbl, b1 = vals3[1], b2 = vals3[2], b3 = vals3[3], is_sec = FALSE, indent = 1L)
la_rho_row <- function(lbl, key) add_t2_row(lbl, fmt_signed(spearman_vec(la_B, la_quant_vecs[[key]]), 2))
tcp_rho_row <- function(lbl, key) add_t2_row(lbl, fmt_signed(spearman_vec(tcp_B, tcp_quant_vecs[[key]]), 2))
la_d_row <- function(lbl, col) add_t2_row(lbl, fmt_signed(cohen_d_vec(la_B, la_dx_wide[[col]]), 2))
tcp_d_row <- function(lbl, col) add_t2_row(lbl, fmt_signed(cohen_d_vec(tcp_B, tcp_dx_wide[[col]]), 2))

t2_df <- bind_rows(
  add_t2_sec("LA5c questionnaire scales (\u03c1, N = 271)"),
  la_rho_row("Hopkins symptom severity\u2020",          "hopkins_globalseverity"),
  la_rho_row("Dickman dysfunctional impulsivity\u2020", "dysfunc_total"),
  la_rho_row("BIS-11 non-planning impulsiveness\u2020", "bis_2npimp"),
  la_rho_row("TCI harm avoidance\u2020",                "harmavoidance"),
  la_rho_row("Chapman hypomanic personality\u2020",     "chaphypo_total"),
  la_rho_row("TCI novelty seeking\u2020",               "novelty"),
  la_rho_row("TCI persistence\u2020",                   "persistance"),
  la_rho_row("Chapman perceptual aberration\u2020",     "chapper_total"),

  add_t2_sec("LA5c clinical measures and interview ratings"),
  la_rho_row("Prescribed medications (\u03c1, N = 271)",        "polypharmacy"),
  add_t2_row("Paid employment \u226520 hr/wk (d, 112)",         fmt_signed(cohen_d_vec(la_B, la_emp), 2)),
  la_rho_row("BPRS depression and anxiety (\u03c1, n = 141)",   "bprs_depanx"),
  la_rho_row("BPRS negative symptoms (\u03c1, n = 141)",        "bprs_negative"),
  la_rho_row("BPRS mania (\u03c1, n = 141)",                    "bprs_mania"),
  la_rho_row("BPRS positive symptoms (\u03c1, n = 141)",        "bprs_positive"),

  add_t2_sec("LA5c lifetime SCID-IV diagnoses (d, N = 271)"),
  la_d_row("No lifetime diagnosis (66)",    "NODIAG"),
  la_d_row("ADHD (70)",                     "SCID.DIAG.ADHD"),
  la_d_row("Bipolar I disorder (48)",       "SCID.DIAG.BipolarI"),
  la_d_row("Alcohol dependence (57)",       "SCID.DIAG.AlcDepend"),
  la_d_row("Major depressive disorder (45)","SCID.DIAG.MDD"),
  la_d_row("Alcohol abuse (43)",            "SCID.DIAG.AlcAbuse"),
  la_d_row("Schizophrenia (39)",            "SCID.DIAG.Schizophrenia"),

  add_t2_sec("TCP questionnaire scales and interviews (\u03c1, N = 175)"),
  tcp_rho_row("NEO-FFI neuroticism\u2020",               "neo_ne"),
  tcp_rho_row("TCI self-directedness\u2020",             "tci_sd"),
  tcp_rho_row("NEO-FFI conscientiousness\u2020",         "neo_co"),
  tcp_rho_row("NEO-FFI extraversion\u2020",              "neo_ex"),
  tcp_rho_row("NEO-FFI openness\u2020",                  "neo_op"),
  tcp_rho_row("NEO-FFI agreeableness\u2020",             "neo_ag"),
  tcp_rho_row("TCI cooperativeness\u2020",               "tci_c"),
  tcp_rho_row("MADRS depression (n = 166)",              "madrs"),
  tcp_rho_row("PANSS general psychopathology (n = 165)", "panss_gen"),
  tcp_rho_row("PANSS negative symptoms (n = 162)",       "panss_neg"),
  tcp_rho_row("PANSS positive symptoms (n = 166)",       "panss_pos"),

  add_t2_sec("TCP lifetime SCID-5 diagnoses (d, N = 175)"),
  tcp_d_row("No lifetime diagnosis (72)",          "NODIAG"),
  tcp_d_row("Generalised anxiety disorder (34)",   "SCID_DIAG_GENERALISED_ANXIETY"),
  tcp_d_row("Social anxiety disorder (14)",        "SCID_DIAG_SOCIAL_ANXIETY"),
  tcp_d_row("Post-traumatic stress disorder (28)", "SCID_DIAG_PTSD"),
  tcp_d_row("Major depressive disorder (60)",      "SCID_DIAG_MAJOR_DEPRESSIVE"),
  tcp_d_row("Alcohol use disorder (28)",           "SCID_DIAG_ALCOHOL_USE")
)

sec_t2 <- which(t2_df$is_sec)
ft2 <- flextable::flextable(t2_df[, c("Measure", "b1", "b2", "b3")]) %>%
  flextable::compose(part = "header", j = "b1", value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("1"))) %>%
  flextable::compose(part = "header", j = "b2", value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("2"))) %>%
  flextable::compose(part = "header", j = "b3", value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("3"))) %>%
  style_clean_ft(
    section_rows = sec_t2,
    indent_rows = which(t2_df$indent == 1L),
    rule_above_rows = sec_t2[4L],
    font_sz = 11
  )

# ==============================================================================
# 4. TABLE 3 (LA5c Third Component: Questionnaire Medians)
# ==============================================================================
y_sz_la   <- to_num(la_dx_wide$SCID.DIAG.Schizophrenia)
y_bpos_la <- la_quant_vecs$bprs_positive

ci_b3 <- subset(ci_la, component == "b3")
ci_b3$inst <- vapply(strsplit(ci_b3$item, "\\."), `[`, character(1), 2L)
ci_b3$code <- vapply(strsplit(ci_b3$item, "\\."), `[`, character(1), 3L)
ci_b3$rho_sz <- vapply(ci_b3$item, function(it) {
  stats::cor(la_X[, it], y_sz_la, use = "pairwise.complete.obs", method = "spearman")
}, numeric(1))
ci_b3$rho_bp <- vapply(ci_b3$item, function(it) {
  stats::cor(la_X[, it], y_bpos_la, use = "pairwise.complete.obs", method = "spearman")
}, numeric(1))

inst_short <- c(
  mpq = "MPQ", chapper = "Chapman Perceptual Aberration", barratt = "BIS-11",
  asrs = "ASRS", tci = "TCI", hopkins = "HSCL-58", eysenck = "EPQ",
  dickman = "Dickman Impulsivity", golden = "Golden & Meehl",
  chapsoc = "Chapman Social Anhedonia", bipolarii = "Bipolar II",
  chaphyp = "Chapman Hypomanic", chapphy = "Chapman Physical Anhedonia",
  chapinf = "Chapman Infrequency"
)

inst_sum_all <- ci_b3 %>%
  group_by(inst) %>%
  summarise(
    n_items = n(),
    med_b3 = stats::median(abs(spearman)),
    med_sz = stats::median(abs(rho_sz)),
    med_bp = stats::median(abs(rho_bp)),
    .groups = "drop"
  ) %>%
  arrange(desc(med_b3))

top6_inst <- head(inst_sum_all, 6L)
rem8_inst <- tail(inst_sum_all, -6L)
fmt_rng <- function(v) sprintf("%.3f\u2013%.3f", min(v), max(v))

t3b_df <- bind_rows(
  tibble(
    Questionnaire = unname(inst_short[top6_inst$inst]),
    Items = as.character(top6_inst$n_items),
    With_b3 = fmt_est(top6_inst$med_b3, 3),
    With_sz = fmt_est(top6_inst$med_sz, 3),
    With_bp = fmt_est(top6_inst$med_bp, 3)
  ),
  tibble(
    Questionnaire = "Remaining 8 questionnaires (range)",
    Items = as.character(sum(rem8_inst$n_items)),
    With_b3 = fmt_rng(rem8_inst$med_b3),
    With_sz = fmt_rng(rem8_inst$med_sz),
    With_bp = fmt_rng(rem8_inst$med_bp)
  )
)
ft3b <- flextable::flextable(t3b_df) %>%
  flextable::compose(part = "header", j = "With_b3",
                     value = flextable::as_paragraph("With ", flextable::as_i("b"), flextable::as_sub("3"))) %>%
  flextable::set_header_labels(
    Questionnaire = "Questionnaire", Items = "Items",
    With_sz = "With schizophrenia", With_bp = "With BPRS positive"
  ) %>%
  style_clean_ft(rule_above_rows = 7L, font_sz = 11)

fp_num <- officer::fp_text(font.size = 11, bold = TRUE, font.family = "Times New Roman")
fp_ttl <- officer::fp_text(font.size = 11, italic = TRUE, font.family = "Times New Roman")
fp_sub <- officer::fp_text(font.size = 11, italic = TRUE, font.family = "Times New Roman")
fp_nte <- officer::fp_text(font.size = 10.5, font.family = "Times New Roman")
fp_nti <- officer::fp_text(font.size = 10.5, italic = TRUE, font.family = "Times New Roman")

a4_portrait_sec <- officer::prop_section(
  page_size = officer::page_size(width = 21.0 / 2.54, height = 29.7 / 2.54, orient = "portrait"),
  page_margins = officer::page_mar(top = 1, bottom = 1, left = 1, right = 1)
)

add_apa_heading <- function(doc, num_txt, title_txt) {
  doc %>%
    officer::body_add_fpar(officer::fpar(officer::ftext(num_txt, fp_num))) %>%
    officer::body_add_fpar(officer::fpar(officer::ftext(title_txt, fp_ttl)))
}
add_apa_note <- function(doc, note_txt) {
  doc %>%
    officer::body_add_fpar(officer::fpar(
      officer::ftext("Note. ", fp_nti),
      officer::ftext(note_txt, fp_nte)
    ))
}

doc_main <- officer::read_docx() %>%
  add_apa_heading("Table 1", "Sample characteristics and questionnaire coverage") %>%
  flextable::body_add_flextable(ft1, align = "center") %>%
  add_apa_note("Values are mean (SD) or n (%). Recruitment group distinguishes community recruits from targeted clinical groups, whereas clinical status reflects lifetime diagnoses on the Structured Clinical Interview for DSM-IV (LA5c) or DSM-5 (TCP).") %>%
  officer::body_add_break() %>%
  add_apa_heading("Table 2", "Associations of questionnaire scales, clinical ratings, and diagnoses with component scores") %>%
  flextable::body_add_flextable(ft2, align = "center") %>%
  add_apa_note("Entries are Spearman rank correlations (\u03c1) for quantitative measures and standardised mean differences (Cohen\u2019s d, cases minus remaining participants) for binary indicators (case count in parentheses). In LA5c, Brief Psychiatric Rating Scale (BPRS) ratings were collected in the 141 clinically recruited participants. Complete diagnostic and scale associations are reported in Supplementary Tables S3 and S5. \u2020Derived from items included in the questionnaire matrix.") %>%
  officer::body_add_break() %>%
  add_apa_heading("Table 3", "Median absolute item associations across questionnaires for the third component in LA5c") %>%
  flextable::body_add_flextable(ft3b, align = "center") %>%
  add_apa_note("Entries are median absolute Spearman rank correlations (|\u03c1|) across all retained items of each questionnaire using observed ordered responses (N = 271; n = 141 clinically recruited participants for Brief Psychiatric Rating Scale [BPRS] positive symptoms). Individual item associations and summaries for all 14 LA5c questionnaires are reported in Supplementary Table S5.") %>%
  officer::body_set_default_section(a4_portrait_sec)

main_docx_path <- file.path(out_dir, "JPCS_Main_Tables.docx")
print(doc_main, target = main_docx_path)
strip_docx_author_metadata(main_docx_path)

# ==============================================================================
# 5. Supplementary Tables S1-S5
# ==============================================================================
la5c_inst_full <- c(
  mpq       = "Multidimensional Personality Questionnaire (control/constraint subset)",
  chapper   = "Chapman Perceptual Aberration Scale",
  barratt   = "Barratt Impulsiveness Scale (BIS-11)",
  asrs      = "Adult ADHD Self-Report Scale (ASRS)",
  tci       = "Temperament and Character Inventory (TCI)",
  hopkins   = "Hopkins Symptom Checklist (HSCL-58)",
  eysenck   = "Eysenck Personality Questionnaire",
  dickman   = "Dickman Impulsivity Inventory",
  golden    = "Golden & Meehl Schizoidia Items",
  chapsoc   = "Chapman Social Anhedonia Scale",
  bipolarii = "Temperament Evaluation / Bipolar II Scale",
  chaphyp   = "Chapman Hypomanic Personality Scale",
  chapphy   = "Chapman Physical Anhedonia Scale",
  chapinf   = "Chapman Infrequency Scale"
)

tcp_inst_full <- c(
  asi     = "Anxiety Sensitivity Index (ASI)",
  bapq    = "Broad Autism Phenotype Questionnaire (BAPQ)",
  bis     = "Barratt Impulsiveness Scale (BIS-11)",
  bisbas  = "Behavioral Inhibition / Behavioral Activation Scales (BIS/BAS)",
  cerq    = "Cognitive Emotion Regulation Questionnaire (CERQ)",
  cogfq   = "Cognitive Failures Questionnaire (CFQ)",
  ctq     = "Childhood Trauma Questionnaire (CTQ)",
  dass    = "Depression Anxiety Stress Scales (DASS)",
  dospert = "Domain-Specific Risk-Taking Scale (DOSPERT)",
  ecr     = "Experiences in Close Relationships Inventory (ECR-R)",
  mspss   = "Multidimensional Scale of Perceived Social Support (MSPSS)",
  nffi    = "NEO Five-Factor Inventory (NEO-FFI)",
  poms    = "Profile of Mood States (POMS)",
  pss     = "Perceived Stress Scale (PSS)",
  pum     = "Positive Urgency Measure (PUM)",
  rrs     = "Ruminative Responses Scale (RRS)",
  rsri    = "Retrospective Self-Report of Inhibition (RSRI)",
  shaps   = "Snaith\u2013Hamilton Pleasure Scale (SHAPS)",
  stai    = "State\u2013Trait Anxiety Inventory (STAI)",
  tci     = "Temperament and Character Inventory (TCI)",
  teps    = "Temporal Experience of Pleasure Scale (TEPS)"
)

# Table S1: Questionnaires and Response Categories
la_inst_ord <- names(sort(la5c_inst_full))
la_s1_rows <- lapply(la_inst_ord, function(k) {
  n_it <- sum(ci_b3$inst == k)
  tibble(
    Questionnaire = unname(la5c_inst_full[k]),
    Candidate = as.character(n_it),
    Retained = as.character(n_it),
    Categories = unname(la_scale_desc[k]),
    is_sec = FALSE, indent = 1L
  )
})

tcp_cand_inst <- vapply(strsplit(tcp_schema_719$var, "\\."), `[`, character(1), 2L)
tcp_ret_inst  <- vapply(strsplit(tcp_schema_581$var, "\\."), `[`, character(1), 2L)
tcp_inst_keys <- unique(tcp_cand_inst)
tcp_inst_keys <- tcp_inst_keys[order(unname(tcp_inst_full[tcp_inst_keys]))]

tcp_s1_rows <- lapply(tcp_inst_keys, function(k) {
  nc <- sum(tcp_cand_inst == k)
  idx_r <- which(tcp_ret_inst == k)
  nr <- length(idx_r)
  cat_txt <- if (nr == 0L) {
    "Excluded (incomplete responses in candidate matrix)"
  } else {
    descs <- vapply(tcp_schema_581$valid_levels[idx_r], function(s) {
      describe_levels(as.integer(strsplit(as.character(s), "\\|")[[1L]]))
    }, character(1))
    paste(sort(unique(descs)), collapse = ", ")
  }
  tibble(
    Questionnaire = unname(tcp_inst_full[k]),
    Candidate = as.character(nc),
    Retained = as.character(nr),
    Categories = cat_txt,
    is_sec = FALSE, indent = 1L
  )
})

tS1_df <- bind_rows(
  tibble(Questionnaire = "LA5c complete matrix (N = 271, 591 items across 14 questionnaires)",
         Candidate = "", Retained = "", Categories = "", is_sec = TRUE, indent = 0L),
  bind_rows(la_s1_rows),
  tibble(Questionnaire = "TCP complete submatrix (N = 175, 581 retained of 719 candidate items across 21 questionnaires)",
         Candidate = "", Retained = "", Categories = "", is_sec = TRUE, indent = 0L),
  bind_rows(tcp_s1_rows)
)
sec_s1 <- which(tS1_df$is_sec)
ft_s1 <- flextable::flextable(tS1_df[, c("Questionnaire", "Candidate", "Retained", "Categories")]) %>%
  flextable::set_header_labels(
    Candidate = "Candidate items", Retained = "Retained items", Categories = "Response categories"
  ) %>%
  style_clean_ft(section_rows = sec_s1, indent_rows = which(tS1_df$indent == 1L),
                 rule_above_rows = sec_s1[-1L], font_sz = 8.5) %>%
  flextable::align(j = 4L, align = "left", part = "all") %>%
  flextable::width(j = c(1L, 2L, 3L, 4L), width = c(2.46, 0.85, 0.85, 2.10))

# Table S2: Full SCID Diagnostic Counts and Eligibility
outcome_names <- c(
  "NODIAG" = "No lifetime diagnosis",
  "SCID.DIAG.ADHD" = "ADHD",
  "SCID.DIAG.AlcAbuse" = "Alcohol abuse",
  "SCID.DIAG.AlcDepend" = "Alcohol dependence",
  "SCID.DIAG.AmpDepend" = "Amphetamine dependence",
  "SCID.DIAG.BipolarI" = "Bipolar I disorder",
  "SCID.DIAG.CanAbuse" = "Cannabis abuse",
  "SCID.DIAG.CanDepend" = "Cannabis dependence",
  "SCID.DIAG.CocAbuse" = "Cocaine abuse",
  "SCID.DIAG.CocDepend" = "Cocaine dependence",
  "SCID.DIAG.DepressNOS" = "Depressive disorder NOS",
  "SCID.DIAG.MDD" = "Major depressive disorder",
  "SCID.DIAG.Schizoaffective" = "Schizoaffective disorder",
  "SCID.DIAG.Schizophrenia" = "Schizophrenia",
  "SCID.DIAG.Agora" = "Agoraphobia without panic disorder",
  "SCID.DIAG.Anorexia" = "Anorexia nervosa",
  "SCID.DIAG.AnxietyNOS" = "Anxiety disorder NOS",
  "SCID.DIAG.BipolarII" = "Bipolar II disorder",
  "SCID.DIAG.BipolarNOS" = "Bipolar disorder NOS",
  "SCID.DIAG.BriefPsych" = "Brief psychotic disorder",
  "SCID.DIAG.Bulimia" = "Bulimia nervosa",
  "SCID.DIAG.Delusional" = "Delusional disorder",
  "SCID.DIAG.Dysthymia" = "Dysthymic disorder",
  "SCID.DIAG.EatNOS" = "Eating disorder NOS",
  "SCID.DIAG.GAD" = "Generalised anxiety disorder",
  "SCID.DIAG.HalAbuse" = "Hallucinogen abuse",
  "SCID.DIAG.HalDepend" = "Hallucinogen dependence",
  "SCID.DIAG.MoodNOS" = "Mood disorder NOS",
  "SCID.DIAG.OCD" = "Obsessive-compulsive disorder",
  "SCID.DIAG.OpiAbuse" = "Opioid abuse",
  "SCID.DIAG.OpiDepend" = "Opioid dependence",
  "SCID.DIAG.PTSD" = "Post-traumatic stress disorder",
  "SCID.DIAG.PanicAgor" = "Panic disorder with agoraphobia",
  "SCID.DIAG.PanicNoAgor" = "Panic disorder without agoraphobia",
  "SCID.DIAG.PsychNOS" = "Psychotic disorder NOS",
  "SCID.DIAG.SedAbuse" = "Sedative-hypnotic abuse",
  "SCID.DIAG.SedDepend" = "Sedative-hypnotic dependence",
  "SCID.DIAG.SocialPhob" = "Social phobia",
  "SCID.DIAG.SpecPhob" = "Specific phobia",
  "SCID.DIAG.SubMood" = "Substance-induced mood disorder",
  "SCID.DIAG.SubPsych" = "Substance-induced psychotic disorder",
  "bprs_positive" = "BPRS positive symptoms",
  "bprs_negative" = "BPRS negative symptoms",
  "bprs_depanx" = "BPRS depression and anxiety",
  "bprs_mania" = "BPRS mania",
  "polypharmacy" = "Prescribed medications",
  "la2khealth19" = "Paid employment (\u226520 hr/wk)",
  "hopkins_globalseverity" = "Hopkins symptom severity\u2020",
  "bis_2npimp" = "BIS-11 non-planning\u2020",
  "SCID_DIAG_GENERALISED_ANXIETY" = "Generalised anxiety disorder",
  "SCID_DIAG_SOCIAL_ANXIETY" = "Social anxiety disorder",
  "SCID_DIAG_PTSD" = "Post-traumatic stress disorder",
  "SCID_DIAG_MAJOR_DEPRESSIVE" = "Major depressive disorder",
  "SCID_DIAG_PERSISTENT_DEPRESSIVE" = "Persistent depressive disorder",
  "SCID_DIAG_OCD" = "Obsessive-compulsive disorder",
  "SCID_DIAG_ALCOHOL_USE" = "Alcohol use disorder",
  "SCID_DIAG_CANNABIS_USE" = "Cannabis use disorder"
)

pretty_dx <- function(code) {
  if (code %in% names(outcome_names)) return(unname(outcome_names[code]))
  s <- tolower(gsub("_", " ", sub("^SCID[._]DIAG[._]", "", code)))
  paste0(toupper(substr(s, 1L, 1L)), substr(s, 2L, nchar(s)))
}

make_s2_block <- function(cov_df, n_tot, hdr) {
  cov_ord <- cov_df[order(-cov_df$cases, cov_df$outcome), ]
  bind_rows(
    tibble(Indicator = hdr, Cases = "", NonCases = "", Eligible = "", is_sec = TRUE, indent = 0L),
    tibble(
      Indicator = vapply(cov_ord$outcome, pretty_dx, character(1)),
      Cases = sprintf("%d (%.1f%%)", cov_ord$cases, 100 * cov_ord$cases / n_tot),
      NonCases = as.character(cov_ord$controls),
      Eligible = ifelse(as.logical(cov_ord$eligible), "Yes", "No"),
      is_sec = FALSE, indent = 1L
    )
  )
}
tS2_df <- bind_rows(
  make_s2_block(la_cov, 271L, "LA5c lifetime SCID-IV indicators (N = 271)"),
  make_s2_block(tcp_cov, 175L, "TCP lifetime SCID-5 indicators (N = 175)")
)
sec_s2 <- which(tS2_df$is_sec)
ft_s2 <- flextable::flextable(tS2_df[, c("Indicator", "Cases", "NonCases", "Eligible")]) %>%
  flextable::set_header_labels(
    Indicator = "Diagnostic indicator", Cases = "Cases (%)", NonCases = "Non-cases", Eligible = "Eligible"
  ) %>%
  style_clean_ft(section_rows = sec_s2, indent_rows = which(tS2_df$indent == 1L),
                 rule_above_rows = sec_s2[-1L], font_sz = 8.5)

# Table S3: Full Axis Effect Sizes (d / rho) + Paired 2 vs 3 GAM Check
la_disc  <- subset(read_delim_auto(file.path(la5c_res, "component_discrimination.csv")), arm == "uniform")
tcp_disc <- subset(read_delim_auto(file.path(tcp_res, "component_discrimination.csv")), arm == "uniform")

make_s3_block <- function(df, hdr_label, is_la5c = TRUE, is_dx = TRUE) {
  hdr <- tibble(
    Outcome = hdr_label, Cases = "", b1 = "", b2 = "", b3 = "",
    Two = "", Three = "", Change = "", Interval = "", is_sec = TRUE, indent = 0L
  )
  rows <- lapply(seq_len(nrow(df)), function(i) {
    k <- df$outcome[i]
    if (is_dx) {
      d3 <- fmt_signed(cohen_d_vec(if (is_la5c) la_B else tcp_B,
                                   (if (is_la5c) la_dx_wide else tcp_dx_wide)[[k]]), 2)
    } else if (k == "la2khealth19") {
      d3 <- fmt_signed(cohen_d_vec(la_B, la_emp), 2)
    } else {
      d3 <- fmt_signed(spearman_vec(la_B, la_quant_vecs[[k]]), 2)
    }
    cs_txt <- if (!is.na(df$cases[i])) as.character(as.integer(df$cases[i])) else if (k == "la2khealth19") "112" else ""
    tibble(
      Outcome = unname(outcome_names[k]),
      Cases = cs_txt,
      b1 = d3[1], b2 = d3[2], b3 = d3[3],
      Two = fmt_est(df$b1b2[i], 3),
      Three = fmt_est(df$b1b2b3[i], 3),
      Change = fmt_signed(df$delta[i], 3),
      Interval = fmt_interval(df$delta_lo[i], df$delta_hi[i], " to "),
      is_sec = FALSE, indent = 1L
    )
  })
  bind_rows(hdr, bind_rows(rows))
}

la_dx_all    <- subset(la_disc, outcome == "NODIAG" | grepl("^SCID\\.", outcome))
la_dx_all    <- la_dx_all[order(-la_dx_all$delta), ]
la_bprs_all  <- la_disc[match(c("bprs_positive", "bprs_negative", "bprs_depanx", "bprs_mania"), la_disc$outcome), ]
la_other_all <- la_disc[match(c("hopkins_globalseverity", "bis_2npimp", "polypharmacy", "la2khealth19"), la_disc$outcome), ]
tcp_dx_all   <- tcp_disc[order(-tcp_disc$b1b2), ]

tS3_df <- bind_rows(
  make_s3_block(la_dx_all,    "LA5c diagnoses (Cohen\u2019s d on axes; GAM AUROC, N = 271)", TRUE, TRUE),
  make_s3_block(la_bprs_all,  "LA5c BPRS domains (Spearman \u03c1 on axes; GAM C, n = 141)", TRUE, FALSE),
  make_s3_block(la_other_all, "LA5c clinical and functional measures (N = 271)", TRUE, FALSE),
  make_s3_block(tcp_dx_all,   "TCP diagnoses (Cohen\u2019s d on axes; GAM AUROC, N = 175)", FALSE, TRUE)
)
sec_s3 <- which(tS3_df$is_sec)
ft_s3 <- flextable::flextable(tS3_df[, c("Outcome", "Cases", "b1", "b2", "b3", "Two", "Three", "Change", "Interval")]) %>%
  flextable::compose(part = "header", j = "b1", value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("1"))) %>%
  flextable::compose(part = "header", j = "b2", value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("2"))) %>%
  flextable::compose(part = "header", j = "b3", value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("3"))) %>%
  flextable::set_header_labels(Interval = "95% interval") %>%
  style_clean_ft(section_rows = sec_s3, indent_rows = which(tS3_df$indent == 1L),
                 rule_above_rows = sec_s3[-1L], font_sz = 8.2) %>%
  flextable::width(j = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L),
                   width = c(1.75, 0.43, 0.44, 0.44, 0.44, 0.50, 0.50, 0.56, 1.20))

# Table S4: Separate Two-Coordinate GAM Metrics Across Planes
collect_plane_metrics <- function(cp_root, subfolders) {
  out <- list()
  for (pl in c("b1b2", "b1b3", "b2b3")) {
    for (sf in subfolders) {
      mf <- read_delim_auto(file.path(cp_root, pl, sf, "behaviour_map_metrics.csv"))
      mf$plane <- pl
      mf$subfolder <- sf
      out[[length(out) + 1L]] <- mf
    }
  }
  df <- bind_rows(out)
  is_dx <- df$subfolder == "wide_diagnoses"
  df$q_family <- df$q_oof
  df$q_family[is_dx] <- stats::p.adjust(df$p_oof[is_dx], method = "BH")
  df
}

la_pm  <- collect_plane_metrics(la_cp_dir, c("wide_diagnoses", "bprs", "health", "med_poly", "hopkins", "barratt"))
tcp_pm <- collect_plane_metrics(tcp_cp_dir, "wide_diagnoses")

fmt_plane_row <- function(pm_df, key) {
  sub_df <- subset(pm_df, var == key)
  cells <- vapply(c("b1b2", "b1b3", "b2b3"), function(pl) {
    r <- sub_df[sub_df$plane == pl, ][1L, ]
    sprintf("%s (D\u00b2=%s, q=%s)", fmt_est(r$oof_point, 3), fmt_est(r$dev_expl_add, 3), fmt_p(r$q_family))
  }, character(1))
  tibble(Outcome = unname(outcome_names[key]), b1b2 = cells[1], b1b3 = cells[2], b2b3 = cells[3],
         is_sec = FALSE, indent = 1L)
}

la_s4_keys <- c(la_dx_all$outcome, la_bprs_all$outcome, la_other_all$outcome)
tS4_df <- bind_rows(
  tibble(Outcome = "LA5c outcomes across separate two-coordinate GAMs", b1b2 = "", b1b3 = "", b2b3 = "", is_sec = TRUE, indent = 0L),
  bind_rows(lapply(la_s4_keys, function(k) fmt_plane_row(la_pm, k))),
  tibble(Outcome = "TCP diagnostic indicators across separate two-coordinate GAMs", b1b2 = "", b1b3 = "", b2b3 = "", is_sec = TRUE, indent = 0L),
  bind_rows(lapply(tcp_dx_all$outcome, function(k) fmt_plane_row(tcp_pm, k)))
)
sec_s4 <- which(tS4_df$is_sec)
ft_s4 <- flextable::flextable(tS4_df[, c("Outcome", "b1b2", "b1b3", "b2b3")]) %>%
  flextable::compose(part = "header", j = "b1b2",
                     value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("1"), " \u00d7 ", flextable::as_i("b"), flextable::as_sub("2"))) %>%
  flextable::compose(part = "header", j = "b1b3",
                     value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("1"), " \u00d7 ", flextable::as_i("b"), flextable::as_sub("3"))) %>%
  flextable::compose(part = "header", j = "b2b3",
                     value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("2"), " \u00d7 ", flextable::as_i("b"), flextable::as_sub("3"))) %>%
  style_clean_ft(section_rows = sec_s4, indent_rows = which(tS4_df$indent == 1L),
                 rule_above_rows = sec_s4[-1L], font_sz = 8.0)

# Table S5: Full 14-Questionnaire Medians on LA5c b3, Top 8 Items per Axis, and Complete Scale/Style Correlations
tS5a_df <- inst_sum_all %>%
  transmute(
    Questionnaire = unname(la5c_inst_full[inst]),
    Items = as.character(n_items),
    With_b3 = fmt_est(med_b3, 3),
    With_sz = fmt_est(med_sz, 3),
    With_bp = fmt_est(med_bp, 3)
  )
ft_s5a <- flextable::flextable(tS5a_df) %>%
  flextable::compose(part = "header", j = "With_b3",
                     value = flextable::as_paragraph("With ", flextable::as_i("b"), flextable::as_sub("3"))) %>%
  flextable::set_header_labels(With_sz = "With schizophrenia", With_bp = "With BPRS positive") %>%
  style_clean_ft(font_sz = 8.5)

make_top_items_block <- function(cohort_lbl, ci_df, w_map) {
  out <- list()
  for (ax in c("b1", "b2", "b3")) {
    sub_ax <- subset(ci_df, component == ax)
    sub_ax <- head(sub_ax[order(-sub_ax$adjusted_eta2), ], 8L)
    w_txt <- unname(w_map[sub_ax$item])
    w_txt[is.na(w_txt)] <- ""
    w_txt <- ifelse(nchar(w_txt) > 105L, paste0(trimws(substr(w_txt, 1L, 102L)), "..."), w_txt)
    out[[length(out) + 1L]] <- bind_rows(
      tibble(Item = sprintf("%s \u2014 Component %s", cohort_lbl, ax), Content = "", Eta2 = "", Rho = "",
             is_sec = TRUE, indent = 0L),
      tibble(
        Item = sub_ax$item,
        Content = w_txt,
        Eta2 = fmt_est(sub_ax$adjusted_eta2, 3),
        Rho = fmt_signed(sub_ax$spearman, 3),
        is_sec = FALSE, indent = 1L
      )
    )
  }
  bind_rows(out)
}
tS5b_df <- bind_rows(
  make_top_items_block("LA5c (N = 271)", ci_la, wording_la),
  make_top_items_block("TCP (N = 175)", ci_tcp, wording_tcp)
)
sec_s5b <- which(tS5b_df$is_sec)
ft_s5b <- flextable::flextable(tS5b_df[, c("Item", "Content", "Eta2", "Rho")]) %>%
  flextable::compose(part = "header", j = "Eta2",
                     value = flextable::as_paragraph("\u03b7\u00b2", flextable::as_sub("adj"))) %>%
  flextable::set_header_labels(Rho = "Spearman \u03c1") %>%
  style_clean_ft(section_rows = sec_s5b, indent_rows = which(tS5b_df$indent == 1L),
                 rule_above_rows = sec_s5b[-1L], font_sz = 8.2) %>%
  flextable::align(j = 2L, align = "left", part = "all") %>%
  flextable::width(j = c(1L, 2L, 3L, 4L), width = c(1.60, 3.20, 0.68, 0.78))

la_s5_specs <- tribble(
  ~key,                      ~lbl,
  "bprs_positive",           "BPRS positive symptoms (interview)",
  "bprs_negative",           "BPRS negative symptoms (interview)",
  "bprs_depanx",             "BPRS depression and anxiety (interview)",
  "bprs_mania",              "BPRS mania (interview)",
  "polypharmacy",            "Prescribed medication count",
  "hopkins_globalseverity",  "Hopkins global symptom severity\u2020",
  "bis_2npimp",              "BIS-11 non-planning impulsiveness\u2020",
  "dysfunc_total",           "Dickman dysfunctional impulsivity\u2020",
  "novelty",                 "TCI novelty seeking\u2020",
  "harmavoidance",           "TCI harm avoidance\u2020",
  "persistance",             "TCI persistence\u2020",
  "reward_dependence",       "TCI reward dependence\u2020",
  "chaphypo_total",          "Chapman Hypomanic Personality total\u2020",
  "chapper_total",           "Chapman Perceptual Aberration total\u2020",
  "chapsoc_total",           "Chapman Social Anhedonia total\u2020",
  "chapphy_total",           "Chapman Physical Anhedonia total\u2020",
  "acquiescence_score_norm", "Normalised acquiescence index\u2020",
  "longstring",              "Maximum longstring length\u2020"
)

tcp_s5_specs <- tribble(
  ~key,           ~lbl,
  "madrs",        "MADRS total (interview, sum-verified)",
  "panss_gen",    "PANSS general psychopathology (interview, sum-verified)",
  "panss_neg",    "PANSS negative symptoms (interview, sum-verified)",
  "panss_pos",    "PANSS positive symptoms (interview, sum-verified)",
  "neo_ne",       "NEO-FFI neuroticism\u2020",
  "neo_ex",       "NEO-FFI extraversion\u2020",
  "neo_op",       "NEO-FFI openness\u2020",
  "neo_ag",       "NEO-FFI agreeableness\u2020",
  "neo_co",       "NEO-FFI conscientiousness\u2020",
  "tci_ns",       "TCI novelty seeking\u2020",
  "tci_ha",       "TCI harm avoidance\u2020",
  "tci_rd",       "TCI reward dependence\u2020",
  "tci_p",        "TCI persistence\u2020",
  "tci_sd",       "TCI self-directedness\u2020",
  "tci_c",        "TCI cooperativeness\u2020",
  "tci_st",       "TCI self-transcendence\u2020",
  "acquiescence", "Normalised acquiescence index\u2020",
  "longstring",   "Maximum longstring length\u2020"
)

make_s5c_rows <- function(specs, score_mat, vec_list) {
  lapply(seq_len(nrow(specs)), function(i) {
    v <- vec_list[[specs$key[i]]]
    nv <- sum(is.finite(v))
    r3 <- fmt_signed(spearman_vec(score_mat, v), 3)
    tibble(
      Measure = sprintf("%s (n = %d)", specs$lbl[i], nv),
      b1 = r3[1], b2 = r3[2], b3 = r3[3],
      is_sec = FALSE, indent = 1L
    )
  }) %>% bind_rows()
}

tS5c_df <- bind_rows(
  tibble(Measure = "LA5c clinical, scale, and response-style correlations (Spearman \u03c1)",
         b1 = "", b2 = "", b3 = "", is_sec = TRUE, indent = 0L),
  make_s5c_rows(la_s5_specs, la_B, la_quant_vecs),
  tibble(Measure = "TCP clinical, scale, and response-style correlations (Spearman \u03c1)",
         b1 = "", b2 = "", b3 = "", is_sec = TRUE, indent = 0L),
  make_s5c_rows(tcp_s5_specs, tcp_B, tcp_quant_vecs)
)
sec_s5c <- which(tS5c_df$is_sec)
ft_s5c <- flextable::flextable(tS5c_df[, c("Measure", "b1", "b2", "b3")]) %>%
  flextable::compose(part = "header", j = "b1", value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("1"))) %>%
  flextable::compose(part = "header", j = "b2", value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("2"))) %>%
  flextable::compose(part = "header", j = "b3", value = flextable::as_paragraph(flextable::as_i("b"), flextable::as_sub("3"))) %>%
  style_clean_ft(section_rows = sec_s5c, indent_rows = which(tS5c_df$indent == 1L),
                 rule_above_rows = sec_s5c[-1L], font_sz = 8.5)

doc_supp <- officer::read_docx() %>%
  add_apa_heading("Supplementary Table S1", "Self-report questionnaires and response categories in the complete matrices") %>%
  flextable::body_add_flextable(ft_s1, align = "center") %>%
  officer::body_add_break() %>%
  add_apa_heading("Supplementary Table S2", "Lifetime SCID diagnostic counts and modelling eligibility") %>%
  flextable::body_add_flextable(ft_s2, align = "center") %>%
  officer::body_add_break() %>%
  add_apa_heading("Supplementary Table S3", "Component associations and paired two- versus three-component GAM comparisons across all eligible outcomes") %>%
  flextable::body_add_flextable(ft_s3, align = "center") %>%
  add_apa_note("Axis columns report Cohen\u2019s d for binary diagnoses and paid employment (112 employed) and Spearman \u03c1 for quantitative measures. Two and Three report five-fold out-of-fold AUROC or concordance C from additive generalised additive models. \u2020Summary scores derived from items included in the questionnaire matrix.") %>%
  officer::body_add_break() %>%
  add_apa_heading("Supplementary Table S4", "Separate two-coordinate generalised additive model performance across planes") %>%
  flextable::body_add_flextable(ft_s4, align = "center") %>%
  add_apa_note("Cells report five-fold out-of-fold AUROC (or concordance C), additive deviance explained (D\u00b2), and Benjamini\u2013Hochberg false discovery rate q-values across diagnostic planes within each cohort.") %>%
  officer::body_add_break() %>%
  add_apa_heading("Supplementary Table S5", "Questionnaire medians on LA5c b3, top items per axis, and scale correlations") %>%
  officer::body_add_fpar(officer::fpar(officer::ftext("Median absolute Spearman correlation across all 14 LA5c questionnaires", fp_sub))) %>%
  flextable::body_add_flextable(ft_s5a, align = "center") %>%
  officer::body_add_par("", style = "Normal") %>%
  officer::body_add_fpar(officer::fpar(officer::ftext("Top eight items per component by adjusted correlation ratio", fp_sub))) %>%
  flextable::body_add_flextable(ft_s5b, align = "center") %>%
  officer::body_add_par("", style = "Normal") %>%
  officer::body_add_fpar(officer::fpar(officer::ftext("Clinical, questionnaire scale, and response-style correlations", fp_sub))) %>%
  flextable::body_add_flextable(ft_s5c, align = "center") %>%
  officer::body_set_default_section(a4_portrait_sec)

supp_docx_path <- file.path(out_dir, "JPCS_Supplementary_Tables.docx")
print(doc_supp, target = supp_docx_path)
strip_docx_author_metadata(supp_docx_path)

# ==============================================================================
# 6. FIGURE 1 (Cohort-Specific Palettes: lipari for LA5c, lapaz for TCP;
#              Italic Variables & Subscript Indices for b1..b3 and u1..u2)
# ==============================================================================
standardise_to_circle <- function(Base2, cover = 0.95) {
  X <- as.matrix(Base2[, 1:2, drop = FALSE]); storage.mode(X) <- "double"
  mu <- colMeans(X); S <- stats::cov(X)
  if (!all(is.finite(S)) || det(S) <= 0) S <- S + diag(1e-8, 2)
  eig <- eigen(S, symmetric = TRUE)
  V <- eig$vectors; L <- pmax(eig$values, 1e-12)
  S_half <- V %*% diag(sqrt(L), 2) %*% t(V)
  S_hi   <- V %*% diag(1 / sqrt(L), 2) %*% t(V)
  Xc <- sweep(X, 2, mu, "-"); U0 <- Xc %*% t(S_hi)
  r  <- sqrt(rowSums(U0^2))
  s  <- as.numeric(stats::quantile(r, probs = cover, na.rm = TRUE))
  if (!is.finite(s) || s <= 0) s <- max(r, na.rm = TRUE)
  fwd <- function(xb1, xb2) {
    Uq <- (sweep(cbind(as.numeric(xb1), as.numeric(xb2)), 2, mu, "-") %*% t(S_hi)) / s
    colnames(Uq) <- c("u1", "u2"); Uq
  }
  inv <- function(u1, u2) {
    Unew <- cbind(as.numeric(u1), as.numeric(u2)) * s
    Xq <- Unew %*% t(S_half) + matrix(mu, nrow(Unew), 2, byrow = TRUE)
    colnames(Xq) <- c("b1", "b2"); Xq
  }
  list(mu = mu, s = s, fwd = fwd, inv = inv)
}

eval_plane_surface <- function(scores_df, plane_cols, plane_subdir, target_key, grid_n = 300L) {
  Base2 <- scores_df[, plane_cols, drop = FALSE]; colnames(Base2) <- c("b1", "b2")
  xstd <- standardise_to_circle(Base2, cover = 0.95)
  u_seq <- seq(-1, 1, length.out = grid_n); u_grid <- expand.grid(u1 = u_seq, u2 = u_seq)
  ub <- as.data.frame(xstd$inv(u_grid$u1, u_grid$u2)); names(ub) <- c("b1", "b2")

  res <- load_checkpoint_for_key(plane_subdir, target_key)
  p <- as.numeric(stats::predict(res$fit, newdata = ub, type = "response"))
  if (is.list(res$job$restore)) p <- p * res$job$restore$sigma + res$job$restore$mu
  grid_df <- data.frame(u1 = u_grid$u1, u2 = u_grid$u2, p = p)

  pts <- res$job$points; u_pts <- as.data.frame(xstd$fwd(pts$b1, pts$b2))
  y_obs <- as.numeric(pts$y)
  if (is.list(res$job$restore)) y_obs <- y_obs * res$job$restore$sigma + res$job$restore$mu
  pts_df <- data.frame(u1 = u_pts$u1, u2 = u_pts$u2, y = y_obs)
  pts_in <- subset(pts_df, is.finite(u1) & is.finite(u2) & abs(u1) <= 1 & abs(u2) <= 1)
  list(grid = grid_df, points_in = pts_in)
}

make_field_panel <- function(surf, panel_tag, idx1, idx2,
                             palette_name = "lipari", lims = c(0, 1),
                             legend_title = "LA5c probability",
                             guide_order = 1L,
                             show_x_lab = FALSE, show_y_lab = FALSE,
                             row_lbl = NULL) {
  gdf <- surf$grid; pdf_pts <- surf$points_in; vf <- gdf$p[is.finite(gdf$p)]
  cand <- c(0.10, 0.25, 0.50, 0.75, 0.90)
  br <- cand[cand >= min(vf) + 0.01 & cand <= max(vf) - 0.01]
  contour_layer <- NULL
  if (length(br) > 0L) {
    contour_layer <- metR::geom_contour2(
      data = gdf, mapping = aes(x = u1, y = u2, z = p, label = after_stat(sprintf("%d%%", round(..level.. * 100)))),
      breaks = br, colour = "white", linewidth = 0.38, label_colour = "white",
      label_size = 3.2, skip = 0, label.placer = metR::label_placer_fraction(0.5), na.rm = TRUE, inherit.aes = FALSE
    )
  }
  mid_pt <- lims[1] + 0.62 * (lims[2] - lims[1])
  pdf_pts$rim <- ifelse(pdf_pts$y >= mid_pt, "#1e293b", "#f8fafc")
  pdf_pts <- pdf_pts[order(pdf_pts$y), ]

  title_expr <- bquote(bold(.(panel_tag)) ~ " " ~ italic(b)[.(idx1)] %*% italic(b)[.(idx2)])
  x_expr <- if (show_x_lab) expression(italic(u)[1] ~ "(whitened)") else NULL
  y_expr <- if (show_y_lab && !is.null(row_lbl)) {
    bquote(atop(bold(.(row_lbl)), italic(u)[2] ~ "(whitened)"))
  } else if (show_y_lab) {
    expression(italic(u)[2] ~ "(whitened)")
  } else {
    NULL
  }
  y_title_sz <- if (show_y_lab && !is.null(row_lbl)) 15.0 else 10.5

  ggplot(gdf, aes(x = u1, y = u2)) +
    geom_raster(aes(fill = p), interpolate = TRUE) +
    geom_point(
      data = pdf_pts, aes(x = u1, y = u2, fill = y, colour = I(rim)),
      shape = 21, size = 1.45, stroke = 0.22, alpha = 0.92, inherit.aes = FALSE
    ) +
    contour_layer +
    coord_equal(xlim = c(-1, 1), ylim = c(-1, 1), expand = FALSE) +
    scico::scale_fill_scico(
      palette = palette_name, direction = 1, limits = lims, oob = scales::squish,
      breaks = seq(0, 1, 0.25), labels = function(x) sprintf("%d%%", round(x * 100)), name = legend_title,
      guide = guide_colourbar(
        order = guide_order,
        title.position = "top", title.hjust = 0.5,
        barwidth = unit(106, "pt"), barheight = unit(7.5, "pt")
      )
    ) +
    scale_x_continuous(breaks = c(-1, 0, 1), labels = c("\u22121", "0", "1")) +
    scale_y_continuous(breaks = c(-1, 0, 1), labels = c("\u22121", "0", "1")) +
    labs(
      title = title_expr,
      x = x_expr,
      y = y_expr
    ) +
    theme_minimal(base_size = 11, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "#334155", fill = NA, linewidth = 0.35),
      axis.ticks = element_line(colour = "#334155", linewidth = 0.3),
      axis.ticks.length = unit(2.2, "pt"),
      axis.text = element_text(size = 9.5, colour = "#334155"),
      axis.title.x = element_text(size = 10.5, colour = "#0f172a", margin = margin(t = 4)),
      axis.title.y = element_text(size = y_title_sz, colour = "#0f172a", margin = margin(r = 3)),
      plot.title = element_text(size = 11, hjust = 0, colour = "#0f172a", margin = margin(b = 3)),
      legend.title = element_text(size = 10, face = "bold", colour = "#0f172a", margin = margin(b = 2)),
      legend.text = element_text(size = 9.5, colour = "#1e293b"),
      plot.margin = margin(t = 4, r = 4, b = 4, l = 4)
    )
}

planes_spec <- list(
  list(tag = "b1b2", cols = c("b1", "b2"), i1 = 1L, i2 = 2L),
  list(tag = "b1b3", cols = c("b1", "b3"), i1 = 1L, i2 = 3L),
  list(tag = "b2b3", cols = c("b2", "b3"), i1 = 2L, i2 = 3L)
)

fig1_rows <- list(
  list(scores = la_scores, cp = la_cp_dir, sub = "wide_diagnoses",
       key = "SCID.DIAG.ADHD", row_lbl = "LA5c: ADHD", letters = c("a", "b", "c"),
       palette = "lipari", legend_title = "LA5c probability", order = 1L),
  list(scores = la_scores, cp = la_cp_dir, sub = "wide_diagnoses",
       key = "SCID.DIAG.Schizophrenia", row_lbl = "LA5c: Schizophrenia", letters = c("d", "e", "f"),
       palette = "lipari", legend_title = "LA5c probability", order = 1L),
  list(scores = tcp_scores, cp = tcp_cp_dir, sub = "wide_diagnoses",
       key = "SCID_DIAG_GENERALISED_ANXIETY", row_lbl = "TCP: GAD", letters = c("g", "h", "i"),
       palette = "lapaz", legend_title = "TCP probability", order = 2L)
)

fig1_panels <- list()
for (r_i in seq_along(fig1_rows)) {
  rspec <- fig1_rows[[r_i]]
  for (c_i in seq_along(planes_spec)) {
    ps <- planes_spec[[c_i]]
    surf <- eval_plane_surface(rspec$scores, ps$cols, file.path(rspec$cp, ps$tag, rspec$sub), rspec$key, grid_n = 300L)
    fig1_panels[[length(fig1_panels) + 1L]] <- make_field_panel(
      surf = surf, panel_tag = rspec$letters[c_i], idx1 = ps$i1, idx2 = ps$i2,
      palette_name = rspec$palette, lims = c(0, 1),
      legend_title = rspec$legend_title, guide_order = rspec$order,
      show_x_lab = (r_i == 3L), show_y_lab = (c_i == 1L),
      row_lbl = rspec$row_lbl
    )
  }
}

fig1_h <- 6.80
fig1_plot <- wrap_plots(fig1_panels, nrow = 3, ncol = 3, guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.spacing.x = unit(32, "pt"),
    legend.margin = margin(t = 4, r = 10, b = 0, l = 10)
  )
ggplot2::ggsave(file.path(out_dir, "Figure1_Diagnostic_Probability_Fields.pdf"),
                plot = fig1_plot, width = a4_text_w, height = fig1_h, device = grDevices::cairo_pdf)
if (requireNamespace("ragg", quietly = TRUE)) {
  ggplot2::ggsave(file.path(out_dir, "Figure1_Diagnostic_Probability_Fields.png"),
                  plot = fig1_plot, width = a4_text_w, height = fig1_h, dpi = 600L, device = ragg::agg_png)
} else {
  ggplot2::ggsave(file.path(out_dir, "Figure1_Diagnostic_Probability_Fields.png"),
                  plot = fig1_plot, width = a4_text_w, height = fig1_h, dpi = 600L)
}

message("Export completed: JPCS_Main_Tables.docx, JPCS_Supplementary_Tables.docx, Figure1_Diagnostic_Probability_Fields.{pdf,png}")
