#!/usr/bin/env Rscript
## ============================================================
## High-information complete submatrix finder (entropy / bits)
##
## Goal:
##   Find a strictly complete (no-NA) numeric submatrix that maximises
##   total information in bits, defined as total code-length (surprisal)
##   under per-column empirical models:
##
##     TotalBits(R,C) = sum_{i in R} sum_{j in C}  -log2 p_j(x_ij)
##
##   The greedy step drops the row or column (among those implicated in
##   missingness) that loses the least total bits per missing cell eliminated.
##
## Usage:
##   Rscript Scripts/tools/complete_submatrix.R <input_csv> [output_prefix]
## ============================================================

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OMP_THREAD_LIMIT = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  BLIS_NUM_THREADS = "1",
  BLAS_NUM_THREADS = "1"
)
options(mc.cores = 1L)

safe_log2 <- function(x) log(x) / log(2)

make_breaks_fd <- function(v, min_bins = 5, max_bins = 32) {
  v <- v[is.finite(v)]
  if (length(v) < 2L) return(NULL)

  qs <- stats::quantile(v, probs = c(0.25, 0.75), na.rm = TRUE, names = FALSE, type = 7)
  iqr <- qs[2] - qs[1]

  if (!is.finite(iqr) || iqr <= 0) {
    nb <- ceiling(log2(length(v)) + 1)
    nb <- max(min_bins, min(max_bins, nb))
  } else {
    h <- 2 * iqr / (length(v)^(1/3))
    if (!is.finite(h) || h <= 0) {
      nb <- ceiling(log2(length(v)) + 1)
      nb <- max(min_bins, min(max_bins, nb))
    } else {
      nb <- ceiling((max(v) - min(v)) / h)
      nb <- max(min_bins, min(max_bins, nb))
    }
  }

  br <- unique(pretty(v, n = nb))
  if (length(br) < 2L) return(NULL)

  c(-Inf, br[-c(1, length(br))], Inf)
}

build_col_model <- function(v,
                            max_bins_cont = 32,
                            min_bins_cont = 5,
                            alpha = 0.5,
                            prob_floor = 1e-12) {
  v[!is.finite(v)] <- NA_real_

  non_na <- !is.na(v)
  v2 <- v[non_na]

  if (length(v2) <= 1L) {
    return(list(
      kind = "degenerate",
      entropy_bits = 0,
      frac_non_missing = mean(non_na),
      prob = function(x) 1
    ))
  }

  u <- unique(v2)

  if (length(u) <= max_bins_cont) {
    tab <- table(v2, useNA = "no")
    counts <- as.numeric(tab)
    K <- length(counts)
    probs <- (counts + alpha) / (sum(counts) + alpha * K)
    H <- -sum(probs * safe_log2(probs))

    levels_vals <- as.numeric(names(tab))

    prob_fun <- function(x) {
      if (is.na(x) || !is.finite(x)) return(NA_real_)
      idx <- match(x, levels_vals)
      if (is.na(idx)) {
        p <- alpha / (sum(counts) + alpha * (K + 1L))
        return(max(p, prob_floor))
      }
      max(probs[idx], prob_floor)
    }

    return(list(
      kind = "discrete",
      entropy_bits = ifelse(is.finite(H), H, 0),
      frac_non_missing = mean(non_na),
      prob = prob_fun
    ))
  }

  br <- make_breaks_fd(v2, min_bins = min_bins_cont, max_bins = max_bins_cont)
  if (is.null(br)) {
    qs <- stats::quantile(v2, probs = seq(0, 1, length.out = max_bins_cont + 1), na.rm = TRUE, type = 7)
    br <- unique(qs)
    if (length(br) < 2L) {
      return(list(
        kind = "degenerate_fallback",
        entropy_bits = 0,
        frac_non_missing = mean(non_na),
        prob = function(x) 1
      ))
    }
    br <- c(-Inf, br[-c(1, length(br))], Inf)
  }

  bins <- cut(v2, breaks = br, include.lowest = TRUE, right = TRUE)
  bin_levels <- levels(bins)

  tab <- table(bins, useNA = "no")
  tab_full <- setNames(rep(0, length(bin_levels)), bin_levels)
  tab_full[names(tab)] <- as.numeric(tab)

  counts_full <- as.numeric(tab_full)
  K <- length(counts_full)
  probs_full <- (counts_full + alpha) / (sum(counts_full) + alpha * K)
  H <- -sum(probs_full * safe_log2(probs_full))

  prob_fun <- function(x) {
    if (is.na(x) || !is.finite(x)) return(NA_real_)
    b <- cut(x, breaks = br, include.lowest = TRUE, right = TRUE)
    if (is.na(b)) return(prob_floor)
    p <- probs_full[match(as.character(b), names(tab_full))]
    max(p, prob_floor)
  }

  list(
    kind = "binned_continuous",
    entropy_bits = ifelse(is.finite(H), H, 0),
    frac_non_missing = mean(non_na),
    prob = prob_fun
  )
}

build_models <- function(X,
                         max_bins_cont = 32,
                         min_bins_cont = 5,
                         alpha = 0.5,
                         prob_floor = 1e-12) {
  n_cols <- ncol(X)
  models <- vector("list", n_cols)
  for (j in seq_len(n_cols)) {
    models[[j]] <- build_col_model(
      X[, j],
      max_bins_cont = max_bins_cont,
      min_bins_cont = min_bins_cont,
      alpha = alpha,
      prob_floor = prob_floor
    )
  }
  models
}

compute_surprisal_matrix <- function(X, models, prob_floor = 1e-12) {
  n_rows <- nrow(X); n_cols <- ncol(X)
  S <- matrix(NA_real_, n_rows, n_cols)

  for (j in seq_len(n_cols)) {
    pj <- models[[j]]$prob
    for (i in seq_len(n_rows)) {
      x <- X[i, j]
      if (is.na(x)) next
      p <- pj(x)
      if (is.na(p) || !is.finite(p) || p <= 0) p <- prob_floor
      S[i, j] <- -safe_log2(p)
    }
  }
  S
}

find_optimal_complete_submatrix_bits <- function(X, S,
                                                 row_penalty = 1.0,
                                                 col_penalty = 1.0) {
  X <- as.matrix(X)
  n_rows <- nrow(X); n_cols <- ncol(X)
  if (n_rows == 0 || n_cols == 0) stop("Empty matrix after preprocessing.")

  R <- seq_len(n_rows)
  C <- seq_len(n_cols)

  if (!anyNA(X)) return(list(submatrix = X, row_idx = R, col_idx = C))

  repeat {
    sub <- X[R, C, drop = FALSE]
    if (!anyNA(sub)) break

    na_pos <- which(is.na(sub), arr.ind = TRUE)
    if (nrow(na_pos) == 0) break

    rows_with_na_sub <- unique(na_pos[, 1])
    cols_with_na_sub <- unique(na_pos[, 2])

    candidate_rows <- R[rows_with_na_sub]
    candidate_cols <- C[cols_with_na_sub]

    if (length(C) == 1L) candidate_cols <- integer(0L)
    if (length(candidate_rows) == 0 && length(candidate_cols) == 0) break

    row_na_counts <- if (length(candidate_rows) > 0) {
      vapply(rows_with_na_sub, function(rr) sum(is.na(sub[rr, , drop = TRUE])), integer(1L))
    } else integer(0L)

    col_na_counts <- if (length(candidate_cols) > 0) {
      vapply(cols_with_na_sub, function(cc) sum(is.na(sub[, cc, drop = TRUE])), integer(1L))
    } else integer(0L)

    row_scores <- if (length(candidate_rows) > 0) {
      vapply(seq_along(candidate_rows), function(k) {
        i <- candidate_rows[k]
        na_k <- max(row_na_counts[k], 1L)
        row_penalty * (sum(S[i, C], na.rm = TRUE) / na_k)
      }, numeric(1L))
    } else numeric(0)

    col_scores <- if (length(candidate_cols) > 0) {
      vapply(seq_along(candidate_cols), function(k) {
        j <- candidate_cols[k]
        na_k <- max(col_na_counts[k], 1L)
        col_penalty * (sum(S[R, j], na.rm = TRUE) / na_k)
      }, numeric(1L))
    } else numeric(0)

    if ((length(row_scores) > 0 && all(row_scores == 0)) &&
        (length(col_scores) > 0 && all(col_scores == 0))) {

      if (length(row_na_counts) > 0 &&
          (length(col_na_counts) == 0 || max(row_na_counts) >= max(col_na_counts))) {
        R <- setdiff(R, candidate_rows[which.max(row_na_counts)])
      } else if (length(col_na_counts) > 0) {
        C <- setdiff(C, candidate_cols[which.max(col_na_counts)])
      } else break

      if (length(R) == 0 || length(C) == 0) break
      next
    }

    min_row <- if (length(row_scores) > 0) min(row_scores) else Inf
    min_col <- if (length(col_scores) > 0) min(col_scores) else Inf

    if (min_row <= min_col) {
      R <- setdiff(R, candidate_rows[which.min(row_scores)])
    } else {
      C <- setdiff(C, candidate_cols[which.min(col_scores)])
    }

    if (length(R) == 0 || length(C) == 0) break
  }

  submatrix <- if (length(R) == 0 || length(C) == 0) NULL else X[R, C, drop = FALSE]
  list(submatrix = submatrix, row_idx = R, col_idx = C)
}

best_single_cell_submatrix <- function(X, S) {
  if (all(is.na(X))) return(NULL)
  if (all(is.na(S))) {
    idx <- which(!is.na(X), arr.ind = TRUE)[1, , drop = FALSE]
    i <- idx[1, 1]; j <- idx[1, 2]
    return(list(submatrix = matrix(X[i, j], nrow = 1, ncol = 1),
                row_idx = i, col_idx = j))
  }
  idx <- which(!is.na(S), arr.ind = TRUE)
  if (nrow(idx) == 0) {
    idx2 <- which(!is.na(X), arr.ind = TRUE)[1, , drop = FALSE]
    i <- idx2[1, 1]; j <- idx2[1, 2]
    return(list(submatrix = matrix(X[i, j], nrow = 1, ncol = 1),
                row_idx = i, col_idx = j))
  }
  k <- which.max(S[idx])
  i <- idx[k, 1]; j <- idx[k, 2]
  list(submatrix = matrix(X[i, j], nrow = 1, ncol = 1),
       row_idx = i, col_idx = j)
}

run_complete_submatrix <- function(input_file,
                                   output_prefix = NULL,
                                   max_bins_continuous = 32,
                                   min_bins_continuous = 5,
                                   alpha_smoothing = 0.5,
                                   min_prob_floor = 1e-12,
                                   row_penalty = 1.0,
                                   col_penalty = 1.0) {
  if (!file.exists(input_file)) {
    stop("Input file not found: ", input_file)
  }

  dat <- utils::read.csv2(input_file, check.names = FALSE, stringsAsFactors = FALSE)

  if (nrow(dat) == 0L) stop("Input CSV has no rows.")
  if (ncol(dat) == 0L) stop("Input CSV has no columns.")

  orig_row_names <- rownames(dat)
  if (is.null(orig_row_names) || all(orig_row_names == "")) {
    orig_row_names <- as.character(seq_len(nrow(dat)))
  }
  orig_col_names <- colnames(dat)

  id_col_index <- 1L
  id_col_name  <- orig_col_names[id_col_index]

  is_num <- vapply(dat, is.numeric, logical(1L))
  is_num[id_col_index] <- FALSE

  if (!any(is_num)) {
    stop("No numeric columns found (after excluding ID); need at least one numeric column.")
  }

  dat_num <- dat[, is_num, drop = FALSE]
  numeric_col_names <- colnames(dat_num)

  dat_num[] <- lapply(dat_num, function(v) { v[!is.finite(v)] <- NA_real_; v })

  is_constant_num <- vapply(dat_num, function(v) {
    v2 <- v[!is.na(v)]
    if (length(v2) <= 1L) TRUE else all(v2 == v2[1L])
  }, logical(1L))

  if (any(is_constant_num)) {
    dropped_const <- numeric_col_names[is_constant_num]
    warning("Dropping constant numeric columns (zero information): ",
            paste(dropped_const, collapse = ", "))
    dat_num <- dat_num[, !is_constant_num, drop = FALSE]
    numeric_col_names <- colnames(dat_num)
  }

  if (ncol(dat_num) == 0L) {
    stop("All numeric columns are constant; nothing informative to keep.")
  }

  X <- as.matrix(dat_num)

  models <- build_models(
    X,
    max_bins_cont = max_bins_continuous,
    min_bins_cont = min_bins_continuous,
    alpha = alpha_smoothing,
    prob_floor = min_prob_floor
  )

  S <- compute_surprisal_matrix(X, models, prob_floor = min_prob_floor)

  res <- find_optimal_complete_submatrix_bits(X, S,
                                              row_penalty = row_penalty,
                                              col_penalty = col_penalty)
  submatrix_num <- res$submatrix
  R_idx <- res$row_idx
  C_idx_num <- res$col_idx

  if (is.null(submatrix_num) || length(R_idx) == 0 || length(C_idx_num) == 0) {
    fb <- best_single_cell_submatrix(X, S)
    if (is.null(fb)) {
      stop("No observed numeric data exist after preprocessing; cannot form any complete submatrix.")
    }
    submatrix_num <- fb$submatrix
    R_idx <- fb$row_idx
    C_idx_num <- fb$col_idx
    warning("Greedy search returned empty; falling back to best 1x1 complete submatrix.")
  }

  if (is.null(output_prefix) || !nzchar(output_prefix)) {
    input_noext <- sub("\\.[^.]*$", "", basename(input_file))
    output_prefix <- file.path(dirname(input_file), paste0(input_noext, "_optimal"))
  }

  colnames(submatrix_num) <- numeric_col_names[C_idx_num]
  rownames(submatrix_num) <- orig_row_names[R_idx]

  id_col_for_rows <- dat[R_idx, id_col_name, drop = FALSE]
  submatrix_out <- cbind(id_col_for_rows, submatrix_num)
  colnames(submatrix_out)[1] <- id_col_name

  submatrix_file <- paste0(output_prefix, "_numeric_submatrix.csv")
  utils::write.csv2(submatrix_out, file = submatrix_file, row.names = FALSE)
  message("Wrote complete NUMERIC submatrix (with ID column) to: ", submatrix_file)

  full_rows <- dat[R_idx, , drop = FALSE]
  rownames(full_rows) <- orig_row_names[R_idx]
  fullrows_file <- paste0(output_prefix, "_fullrows_allcols.csv")
  utils::write.csv2(full_rows, file = fullrows_file, row.names = FALSE)
  message("Wrote ALL columns for selected rows to: ", fullrows_file)

  rows_file <- paste0(output_prefix, "_rows.txt")
  row_df <- data.frame(
    original_index = R_idx,
    original_name  = orig_row_names[R_idx],
    stringsAsFactors = FALSE
  )
  utils::write.table(row_df, file = rows_file, row.names = FALSE,
                     col.names = TRUE, sep = "\t", quote = FALSE)

  numeric_indices_in_full <- which(is_num)[!is_constant_num][C_idx_num]
  cols_file <- paste0(output_prefix, "_numeric_cols.txt")
  col_df <- data.frame(
    original_index = numeric_indices_in_full,
    original_name  = numeric_col_names[C_idx_num],
    stringsAsFactors = FALSE
  )
  utils::write.table(col_df, file = cols_file, row.names = FALSE,
                     col.names = TRUE, sep = "\t", quote = FALSE)

  diag_file <- paste0(output_prefix, "_diagnostics_bits.txt")
  ret_models <- models[C_idx_num]
  entropy_bits <- vapply(ret_models, function(m) m$entropy_bits, numeric(1L))
  frac_nm <- vapply(ret_models, function(m) m$frac_non_missing, numeric(1L))
  total_bits <- sum(S[R_idx, C_idx_num], na.rm = TRUE)

  diag_df <- data.frame(
    original_index = numeric_indices_in_full,
    original_name  = numeric_col_names[C_idx_num],
    entropy_bits   = entropy_bits,
    frac_non_missing_fullcol = frac_nm,
    stringsAsFactors = FALSE
  )
  utils::write.table(diag_df, file = diag_file, row.names = FALSE,
                     col.names = TRUE, sep = "\t", quote = FALSE)
  message("Total bits in final numeric submatrix (sum surprisal): ", format(total_bits, digits = 8))
  invisible(list(submatrix_file = submatrix_file, nrow = nrow(submatrix_num), ncol = ncol(submatrix_num), total_bits = total_bits))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 1L || length(args) > 2L) {
    stop("Usage: Rscript Scripts/tools/complete_submatrix.R <input_csv> [output_prefix]")
  }
  run_complete_submatrix(args[1L], if (length(args) == 2L) args[2L] else NULL)
} else if (exists("input_file", inherits = FALSE) && !is.null(input_file) && nzchar(input_file)) {
  out_pref <- if (exists("output_prefix", inherits = FALSE)) output_prefix else NULL
  run_complete_submatrix(input_file, out_pref)
}
