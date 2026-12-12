fit_map_components <- function(Z, k = 3L, method = c("robust_pca", "pca"), seed = 42L) {
  method <- match.arg(method)
  ids <- rownames(Z)
  if (!is.matrix(Z) || !is.numeric(Z) || any(!is.finite(Z)) || is.null(ids) ||
      anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop("Z must be a finite numeric matrix with unique participant IDs.")
  if (length(k) != 1L || !is.numeric(k) || !is.finite(k) || k != floor(k) ||
      k < 2L || k > min(nrow(Z) - 1L, ncol(Z))) stop("Invalid component count.")
  scores <- if (method == "robust_pca") {
    withr::with_seed(seed, rrcov::PcaHubert(Z, k = k, kmax = k, scale = FALSE,
                                           signflip = TRUE)@scores)
  } else {
    stats::prcomp(Z, center = FALSE, scale. = FALSE, rank. = k)$x
  }
  if (nrow(scores) != length(ids) || ncol(scores) < k) stop("Insufficient component scores.")
  scores <- scores[, seq_len(k), drop = FALSE]
  if (any(!is.finite(scores)) || any(apply(scores, 2, stats::sd) <= sqrt(.Machine$double.eps)))
    stop("A requested component has no usable variation.")
  dimnames(scores) <- list(ids, paste0("b", seq_len(k)))
  scores
}

run_component_planes <- function(scores, outcome_file, folds, targets = NULL,
                                 planes = list(c(1L, 2L), c(1L, 3L), c(2L, 3L)),
                                 script = "3_dimension_contplot.R",
                                 context = parent.frame()) {
  ids <- rownames(scores)
  if (!is.matrix(scores) || !is.numeric(scores) || any(!is.finite(scores)) ||
      is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) ||
      !identical(colnames(scores), paste0("b", seq_len(ncol(scores)))))
    stop("Expected named component scores with one row per participant.")
  if (!is.numeric(folds) || is.null(names(folds)) || anyDuplicated(names(folds)) ||
      !all(ids %in% names(folds)) || any(!is.finite(folds[ids])) ||
      length(unique(folds[ids])) < 2L) stop("Supply fold assignments named by participant ID.")
  valid_plane <- function(x) is.numeric(x) && length(x) == 2L && all(is.finite(x)) &&
    all(x == floor(x)) && x[1L] < x[2L] && x[1L] >= 1L && x[2L] <= ncol(scores)
  if (!length(planes) || !all(vapply(planes, valid_plane, logical(1)))) stop("Invalid component planes.")
  tags <- vapply(planes, function(x) paste0(colnames(scores)[x], collapse = ""), character(1))
  if (anyDuplicated(tags)) stop("Duplicated component plane.")
  outcome_file <- normalizePath(outcome_file, mustWork = TRUE)
  script <- normalizePath(script, mustWork = TRUE)
  header <- names(data.table::fread(outcome_file, sep = ";", nrows = 0L))
  if (!"participant_id" %in% header || any(!targets %in% setdiff(header, "participant_id")))
    stop("Missing participant_id or requested outcome.")
  outcome <- tools::file_path_sans_ext(basename(outcome_file))
  root <- get("OUTPUTS_DIR", envir = context)
  signature <- digest::digest(scores, algo = "xxhash64")
  subdir <- file.path("component_planes", paste0("k", ncol(scores), "_", signature))
  dir.create(file.path(root, subdir), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv2(data.frame(participant_id = ids, scores, row.names = NULL),
                    file.path(root, subdir, "scores.csv"))
  dirs <- file.path(subdir, tags, outcome)
  for (i in seq_along(planes)) {
    e <- new.env(parent = context)
    e$plane_axes <- colnames(scores)[planes[[i]]]
    e$Base_A <- as.data.frame(scores[, planes[[i]], drop = FALSE])
    names(e$Base_A) <- c("b1", "b2")
    e$geom <- get("build_geometry", envir = context)(
      e$Base_A, get("GRID_N_B", envir = context), get("GRID_N_U", envir = context))
    e$fold_id <- unname(folds[ids])
    e$behaviour_csv <- outcome_file
    e$OUT_SUBDIR <- dirs[i]
    e$vars_keep <- targets
    dir.create(file.path(root, dirs[i]), recursive = TRUE, showWarnings = FALSE)
    overrides <- file.path(root, outcome, "model_overrides.csv")
    if (file.exists(overrides) &&
        !file.copy(overrides, file.path(root, dirs[i], "model_overrides.csv"), overwrite = TRUE))
      stop("Could not copy outcome family specifications.")
    sys.source(script, envir = e)
    if (!is.null(targets) && !all(targets %in% names(e$DX))) stop("Requested outcome missing.")
    if (!NROW(e$MET)) stop("No model fitted for plane ", tags[i], ".")
  }
  invisible(setNames(file.path(root, dirs), tags))
}
