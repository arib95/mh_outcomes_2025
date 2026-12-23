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

component_item_stats <- function(items, scores, weights) {
  do.call(rbind, lapply(colnames(scores), function(axis) {
    stats <- do.call(rbind, lapply(names(weights), function(item) {
      keep <- !is.na(items[[item]])
      x <- droplevels(items[[item]][keep])
      y <- scores[keep, axis]
      mu <- as.numeric(tapply(y, x, mean))
      eta2 <- sum(as.numeric(table(x)) * (mu - mean(y))^2) / sum((y - mean(y))^2)
      data.frame(component = axis, item = item, n = length(y), weight = unname(weights[item]),
                 adjusted_eta2 = 1 - (1 - eta2) * (length(y) - 1) / (length(y) - length(mu)),
                 spearman = cor(as.integer(x), y, method = "spearman"))
    }))
    stats <- stats[order(-stats$adjusted_eta2), ]
    stats$rank <- seq_len(nrow(stats))
    stats
  }))
}

pair_concordance <- function(y, prediction) {
  pairs <- outer(y, y, ">")
  diff <- outer(prediction, prediction, "-")
  credit <- pairs * ((diff > 0) + 0.5 * (diff == 0))
  count <- sum(pairs)
  total <- sum(credit)
  list(point = total / count, jack = (total - rowSums(credit) - colSums(credit)) /
         (count - rowSums(pairs) - colSums(pairs)))
}

compare_components <- function(target, maps) {
  y <- target$y
  folds <- make_folds_strat_general(y, CV_FOLDS, OOF_SEED)
  predictions <- data.frame(participant_id = target$ids, fold = folds)
  binary <- target$choice == "binomial"
  results <- list()
  for (arm in names(maps)) {
    dat <- as.data.frame(maps[[arm]][target$ids, , drop = FALSE])
    dat$y <- y
    estimates <- list()
    for (nd in 2:3) {
      form <- reformulate(sprintf("s(b%d,bs='ts',k=4,m=2)", seq_len(nd)), response = "y")
      fam <- switch(target$choice, binomial = binomial(), nb = mgcv::nb(), gauss_z = gaussian())
      pred <- rep(NA_real_, length(y))
      for (fold in seq_len(CV_FOLDS)) {
        test <- folds == fold
        fit <- fit_gam_safe(form, fam, dat[!test, , drop = FALSE])
        if (is.null(fit) || identical(fit$converged, FALSE))
          stop("GAM failed for ", target$outcome, ", ", arm, ", fold ", fold)
        pred[test] <- as.numeric(predict(fit, newdata = dat[test, , drop = FALSE], type = "response"))
      }
      stopifnot(all(is.finite(pred)))
      predictions[[paste0(arm, "_", nd)]] <- pred
      estimates[[nd - 1L]] <- pair_concordance(y, pred)
      if (nd == 2L)
        check <- if (binary) auc_point(y, pred) else cindex_point(y, pred, seed = OOF_SEED)
    }
    delta <- estimates[[2]]$point - estimates[[1]]$point
    v <- estimates[[2]]$jack - estimates[[1]]$jack
    half <- qnorm(.975) * sqrt((length(v) - 1) / length(v) * sum((v - mean(v))^2))
    results[[arm]] <- data.frame(
      outcome = target$outcome, arm = arm, n = length(y), cases = if (binary) sum(y == 1) else NA_integer_,
      metric = if (binary) "AUROC" else "C-index", b1b2 = estimates[[1]]$point,
      b1b2b3 = estimates[[2]]$point, delta = delta, delta_lo = delta - half,
      delta_hi = delta + half, plane_check = check)
  }
  list(summary = do.call(rbind, results), predictions = predictions)
}

write_component_table <- function(x, path) {
  data.table::fwrite(x, path, sep = ";", dec = ",", na = "NA")
}

read_component_outcome <- function(path, ids) {
  d <- data.table::fread(path, sep = ";", dec = ",",
                         na.strings = c("", "NA", "N/A", "NaN", "nan", "null", "NULL", ".", "-"))
  d <- data.table::as.data.table(lapply(d, char_to_num))
  d[, participant_id := as.character(participant_id)]
  if (anyDuplicated(d$participant_id) || !all(ids %in% d$participant_id))
    stop("Missing or duplicate participant IDs in ", path)
  d[match(ids, participant_id)]
}

component_targets <- function(cohort, data_dir, ids, output_dir) {
  dx <- read_component_outcome(file.path(data_dir, "wide_diagnoses.csv"), ids)
  coverage <- do.call(rbind, lapply(setdiff(names(dx), "participant_id"), function(nm) {
    y <- dx[[nm]]
    stopifnot(all(y %in% 0:1))
    data.frame(outcome = nm, cases = sum(y == 1), controls = sum(y == 0),
               eligible = min(sum(y == 1), sum(y == 0)) >= DX_CASES_MIN)
  }))
  write_component_table(coverage, file.path(output_dir, "diagnostic_coverage.csv"))
  targets <- list(wide_diagnoses = coverage$outcome[coverage$eligible])
  if (cohort == "LA5c") {
    targets <- c(targets, list(health = "la2khealth19", med_poly = "polypharmacy",
                               barratt = "bis_2npimp", hopkins = "hopkins_globalseverity",
                               bprs = c("bprs_depanx", "bprs_mania", "bprs_negative", "bprs_positive")))
  }
  targets
}

prepare_component_outcomes <- function(targets, data_dir, ids, folders) {
  outcomes <- list()
  for (dataset in names(targets)) {
    vars <- targets[[dataset]]
    d <- read_component_outcome(file.path(data_dir, paste0(dataset, ".csv")), ids)
    data.table::setorder(d, participant_id)
    if (!length(vars) || !all(vars %in% names(d))) stop("Missing outcome in ", dataset)
    choice <- switch(dataset, wide_diagnoses = "binomial", health = "binomial",
                     med_poly = "nb", "gauss_z")
    overrides <- data.frame(var = vars, choice = choice, trials = "", trials_var = "")
    for (folder in folders) {
      dir.create(file.path(folder, dataset), recursive = TRUE, showWarnings = FALSE)
      write_component_table(overrides, file.path(folder, dataset, "model_overrides.csv"))
    }
    for (nm in vars) {
      if (choice == "binomial" && !all(d[[nm]] %in% 0:1)) stop("Invalid binary response in ", nm)
      y <- family_from_choice(choice, d[[nm]])$y
      keep <- is.finite(y)
      outcomes[[nm]] <- list(outcome = nm, ids = d$participant_id[keep], y = y[keep], choice = choice)
    }
  }
  outcomes
}

save_component_map <- function(folder, scores, weights, item_weights, folds, arm) {
  items <- names(weights)
  write_component_table(data.frame(participant_id = rownames(scores), scores, row.names = NULL),
                        file.path(folder, "embedding_base_b1b2b3.csv"))
  write_component_table(data.frame(var = names(item_weights), weight = unname(item_weights),
                                   selected = names(item_weights) %in% items),
                        file.path(folder, "gower_weights_optimised.csv"))
  write_component_table(data.frame(mm_col = items, source_var = items, weight_share = unname(weights)),
                        file.path(folder, "encoding_map_and_weight_share.csv"))
  write_component_table(component_item_stats(X_pred, scores, weights),
                        file.path(folder, "component_items.csv"))
  base::saveRDS(list(cohort = cohort, method = BASE_DECOMP_METHOD, seed = SEED_GLOBAL,
                     ordinal = TRUE, weighting = arm, interaction = GAM_INTERACTION,
                     items = items, weights = weights, scores = scores, fold_id = folds),
                file.path(folder, "map.rds"))
}

check_component_planes <- function(dirs, reference) {
  for (plane in names(dirs)) {
    m <- data.table::fread(file.path(dirs[[plane]], "behaviour_map_metrics.csv"), sep = ";", dec = ",")
    if (anyDuplicated(m$var) || !setequal(m$var, reference$outcome) ||
        any(m$interaction_evaluated) || any(!is.finite(m$oof_point)))
      stop("Incomplete or unexpected results in ", dirs[[plane]])
    ref <- reference[match(m$var, reference$outcome), ]
    if (any(m$n != ref$n) || (plane == "b1b2" && any(abs(m$oof_point - ref$plane_check) > 1e-8)))
      stop("Inconsistent sample or out-of-fold predictions in ", dirs[[plane]])
  }
}

export_checkpoint <- function(path, from, to) {
  checkpoint <- base::readRDS(file.path(from, path))
  stopifnot(identical(checkpoint$signature, basename(dirname(path))),
            length(checkpoint$result) == 1L)
  result <- checkpoint$result[[1L]]
  stopifnot(inherits(result$fit, "gam"), nrow(result$job$points) > 0L)
  checkpoint$result[[1L]]$fit <- portable_gam(result$fit)
  target <- file.path(to, path)
  base::saveRDS(checkpoint, target)
  restored <- base::readRDS(target)
  raw <- serialize(restored, NULL)
  for (marker in c("OUTPUTS_DIR", "owner_session_uuid", "pass1_checkpoint_root", "participant_id")) {
    if (length(grepRaw(marker, raw, fixed = TRUE))) stop("Session data in ", path, ": ", marker)
  }
  saved <- restored$result[[1L]]
  predict_at_points <- function(fit)
    stats::predict(fit, newdata = result$job$points[, c("b1", "b2")], type = "response", se.fit = TRUE)
  if (!identical(coef(result$fit), coef(saved$fit)) ||
      !identical(predict_at_points(result$fit), predict_at_points(saved$fit)))
    stop("Predictions changed in ", path)
  result$job$key
}

export_component_run <- function(cohort, from, archive, script_dir) {
  if (!grepl("\\.zip$", archive) || file.exists(archive))
    stop("Supply a new ZIP filename.")
  from <- normalizePath(from, mustWork = TRUE)
  archive <- file.path(normalizePath(dirname(archive), mustWork = TRUE), basename(archive))
  work <- tempfile("components-")
  to <- file.path(work, cohort)
  dir.create(to, recursive = TRUE, mode = "0700")
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  SETUP_CFG <- list(prepare_components = TRUE, output_dir = to)
  setup <- if (cohort == "TCP") "0_setup_TCP.R" else "0_setup.R"
  source(file.path(script_dir, setup), local = TRUE)
  on.exit(future::plan(future::sequential), add = TRUE)
  source(file.path(script_dir, "3_dimension_contplot.R"), local = TRUE)
  files <- list.files(from, pattern = "\\.(csv|rds|png|pdf)$", recursive = TRUE)
  checkpoints <- grep("/pass1_checkpoints/[^/]+/[^/]+\\.rds$", files, value = TRUE)
  models <- files[basename(files) == "dx_gam_fits.rds"]
  comparisons <- data.table::fread(file.path(from, "component_discrimination.csv"), sep = ";", dec = ",")
  for (arm in c("uniform", "weighted")) {
    map <- base::readRDS(file.path(from, arm, "map.rds"))
    stopifnot(identical(map$cohort, cohort), identical(map$weighting, arm))
  }
  stopifnot(length(models) == 6L, length(checkpoints) == 3L * nrow(comparisons))
  for (folder in unique(dirname(files)))
    dir.create(file.path(to, folder), recursive = TRUE, showWarnings = FALSE)
  copy <- setdiff(files, c(checkpoints, models))
  stopifnot(all(file.copy(file.path(from, copy), file.path(to, copy))))
  keys <- future.apply::future_lapply(checkpoints, export_checkpoint, from = from, to = to,
                                     future.packages = "mgcv", future.seed = FALSE,
                                     future.globals = list(portable_gam = portable_gam))
  for (path in models) {
    dx <- base::readRDS(file.path(from, path))
    in_plane <- dirname(dirname(dirname(checkpoints))) == dirname(path)
    paths <- setNames(checkpoints[in_plane], unlist(keys[in_plane], use.names = FALSE))
    stopifnot(setequal(names(paths), names(dx$fits)), !anyDuplicated(names(paths)))
    for (key in names(dx$fits)) {
      fit <- base::readRDS(file.path(to, paths[[key]]))$result[[1L]]$fit
      stopifnot(identical(coef(dx$fits[[key]]), coef(fit)))
      dx$fits[[key]] <- fit
    }
    base::saveRDS(dx, file.path(to, path))
  }
  temp <- tempfile(tmpdir = dirname(archive), fileext = ".zip")
  on.exit(unlink(temp), add = TRUE)
  zip::zip(temp, files = file.path(cohort, files), root = work, include_directories = FALSE)
  stopifnot(identical(sort(zip::zip_list(temp)$filename), sort(file.path(cohort, files))),
            !file.exists(archive), file.rename(temp, archive))
  message(cohort, ": ", length(checkpoints), " checkpoints, ", length(files), " files")
}

if (sys.nframe() == 0L) {
  options(warn = 1L)
  args <- commandArgs(trailingOnly = TRUE)
  script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  script_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
  if (length(args) == 4L && args[1] == "--archive" && args[2] %in% c("LA5c", "TCP")) {
    export_component_run(args[2], args[3], args[4], script_dir)
    quit(save = "no")
  }
  complete_cases <- "--complete-cases" %in% args
  if (complete_cases) args <- args[args != "--complete-cases"]
  if (length(args) != 3L || !args[1] %in% c("LA5c", "TCP"))
    stop("Usage: component_planes.R LA5c|TCP data_dir output_dir [--complete-cases] or --archive LA5c|TCP run_dir archive.zip")
  cohort <- args[1]
  data_dir <- normalizePath(args[2], mustWork = TRUE)
  setup <- if (cohort == "TCP") "0_setup_TCP.R" else "0_setup.R"
  required <- c("item_response_schema", "psychometric_matrix", "wide_diagnoses")
  if (cohort == "LA5c") required <- c(required, "health", "med_poly", "barratt", "hopkins", "bprs")
  missing_files <- setdiff(paste0(required, ".csv"), list.files(data_dir))
  if (length(missing_files)) stop("Missing inputs: ", paste(missing_files, collapse = ", "))
  if (!dir.exists(args[3])) dir.create(args[3], recursive = TRUE)
  output_dir <- normalizePath(args[3], mustWork = TRUE)
  if (length(list.files(output_dir, all.files = TRUE, no.. = TRUE)))
    stop("Use an empty output directory.")
  setwd(output_dir)
  folders <- c(uniform = file.path(output_dir, "uniform"), weighted = file.path(output_dir, "weighted"))
  SETUP_CFG <- list(prepare_components = TRUE, output_dir = folders[["weighted"]])
  source(file.path(script_dir, setup))
  if (complete_cases) MAX_PARTICIPANT_MISSING_PROP <- 0
  tryCatch({
    stopifnot(!GAM_INTERACTION, !TREAT_ORDINALS_AS_NOMINAL, BASE_DECOMP_METHOD == "robust_pca",
              WEIGHTING_MODE == "id_guided", CV_FOLDS == 5L, OOF_SEED == 42L)
    PSY_CSV <- file.path(data_dir, "psychometric_matrix.csv")
    DIAG_CSV <- file.path(data_dir, "wide_diagnoses.csv")
    ITEM_RESPONSE_SCHEMA_CSV <- file.path(data_dir, "item_response_schema.csv")
    BASE_DIM <- M_STAR_FIXED <- 3L
    message(cohort, ": ordinal coding and TwoNN")
    source(file.path(script_dir, "1_dimension_psychometric.R"))
    if (complete_cases && anyNA(X_pred)) stop("Incomplete responses remain after complete-case selection.")
    gam_script <- file.path(script_dir, "3_dimension_contplot.R")
    source(gam_script)
    SETUP_CFG$prepare_components <- FALSE
    stopifnot(all(vapply(X_pred, is.ordered, logical(1))), !anyDuplicated(rownames(Z)))
    design <- design_with_map(X_pred, nominal_missing = PCA_NOMINAL_MISSING)
    uniform <- scale(design)
    uniform <- uniform[, apply(uniform, 2, function(x) all(is.finite(x))), drop = FALSE]
    stopifnot(identical(rownames(Z), rownames(uniform)),
              isTRUE(all.equal(Z, sweep(uniform[, colnames(Z), drop = FALSE], 2, sqrt(w_enc), "*"),
                               check.attributes = FALSE)))
    maps <- list(uniform = fit_map_components(uniform, BASE_DIM, BASE_DECOMP_METHOD, SEED_GLOBAL),
                 weighted = fit_map_components(Z, BASE_DIM, BASE_DECOMP_METHOD, SEED_GLOBAL))
    ids <- rownames(Z)
    folds <- setNames(withr::with_seed(SEED_GLOBAL, sample(rep(seq_len(CV_FOLDS), length.out = length(ids)))), ids)
    dir.create(folders[["uniform"]])
    save_component_map(folders[["uniform"]], maps$uniform, setNames(rep(1, ncol(uniform)), colnames(uniform)),
                       setNames(rep(1, ncol(X_pred)), names(X_pred)), folds, "uniform")
    save_component_map(folders[["weighted"]], maps$weighted, w_enc[colnames(Z)],
                       w_full[names(X_pred)], folds, "weighted")
    imputation <- attr(design, "imputation")
    if (NROW(imputation)) write_component_table(imputation, file.path(folders[["uniform"]], "encoding_imputation.csv"))
    write_component_table(data.frame(axis = colnames(maps$uniform), cor(maps$uniform, maps$weighted)),
                          file.path(output_dir, "component_correlations.csv"))

    targets <- component_targets(cohort, data_dir, ids, output_dir)
    outcomes <- prepare_component_outcomes(targets, data_dir, ids, folders)
    message(cohort, ": comparing two and three components for ", length(outcomes), " outcomes")
    paired <- FUTURE_LAPPLY(outcomes, compare_components, maps = maps, future.seed = TRUE, future.packages = "mgcv")
    comparison <- do.call(rbind, lapply(paired, "[[", "summary"))
    stopifnot(all(is.finite(comparison$delta)), nrow(comparison) == 2L * length(outcomes))
    write_component_table(comparison, file.path(output_dir, "component_discrimination.csv"))
    base::saveRDS(lapply(paired, "[[", "predictions"), file.path(output_dir, "component_predictions.rds"))

    for (arm in names(maps)) {
      OUTPUTS_DIR <- folders[[arm]]
      for (dataset in names(targets)) {
        message(cohort, ": ", arm, ", ", dataset)
        variables <- targets[[dataset]]
        dirs <- run_component_planes(maps[[arm]], file.path(data_dir, paste0(dataset, ".csv")),
                                     folds, targets = variables, script = gam_script, context = globalenv())
        ref <- comparison[comparison$arm == arm & comparison$outcome %in% variables, ]
        check_component_planes(dirs, ref)
      }
    }
  }, finally = future::plan(future::sequential))
}
