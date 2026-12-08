# Regression verification against historical jurisdiction-clustered reference run
# and real-data linkage validation for restaurant-clustered refits.
# Sourcing defines functions only; no analysis executes on source.
# Usage:
#   Rscript test_restaurant_regression.R --data PATH --linkage PATH --reference-run PATH --output-dir NEW_DIR

parse_regression_args <- function(args) {
  opts <- list(data = NULL, linkage = NULL, reference_run = NULL, output_dir = NULL)
  if (!length(args) || length(args) %% 2L != 0L)
    stop("Usage: Rscript test_restaurant_regression.R --data PATH --linkage PATH --reference-run PATH --output-dir NEW_DIR")
  for (i in seq(1L, length(args), by = 2L)) {
    key <- gsub("-", "_", sub("^--", "", args[i]), fixed = TRUE)
    if (!key %in% names(opts) || !startsWith(args[i], "--")) stop("Unknown argument: ", args[i])
    opts[[key]] <- args[i + 1L]
  }
  missing_args <- names(opts)[vapply(opts, function(x) is.null(x) || !nzchar(x), logical(1))]
  if (length(missing_args)) stop("Missing required arguments: ", paste(missing_args, collapse = ", "))
  opts
}

run_restaurant_regression <- function(script_dir, data_path, linkage_path, reference_run, output_dir) {
  script_dir <- normalizePath(script_dir, winslash = "/", mustWork = TRUE)
  if (file.exists(output_dir) || dir.exists(output_dir))
    stop("Use a new regression output directory; prior results are preserved.")
  if (!file.exists(data_path)) stop("Study data file not found: ", data_path)
  if (!file.exists(linkage_path)) stop("CDC linkage file not found: ", linkage_path)
  if (!dir.exists(reference_run)) stop("Reference run directory not found: ", reference_run)
  if (!dir.create(output_dir, recursive = TRUE)) stop("Could not create regression output directory.")

  source(file.path(script_dir, "data_prep.R"), local = TRUE)
  source(file.path(script_dir, "model_engine.R"), local = TRUE)
  source(file.path(script_dir, "run_analysis.R"), local = TRUE)

  results <- list()
  check <- function(name, pass, detail = "") {
    results[[length(results) + 1L]] <<- data.frame(test = name,
      passed = isTRUE(pass), detail = as.character(detail), stringsAsFactors = FALSE)
  }

  # Verify CLI safety guard rejects --cluster EstablishmentID without --linkage
  cli_err <- tryCatch({
    parse_analysis_args(c("--stage", "cc", "--cluster", "EstablishmentID"))
    NULL
  }, error = function(e) conditionMessage(e))
  check("cli_rejects_establishment_cluster_without_linkage",
    !is.null(cli_err) && grepl("linkage", cli_err, ignore.case = TRUE),
    if (is.null(cli_err)) "no error raised" else cli_err)

  study <- read_study_data(data_path)
  linked <- read_cdc_linkage(linkage_path, study)

  n_rows <- nrow(linked)
  n_est <- length(unique(linked$EstablishmentID))
  n_est_miss <- sum(is.na(linked$EstablishmentID))
  site_match <- all(substr(linked$EstablishmentID, 1L, 1L) == as.character(linked$Site))
  n_lt_hs <- sum(as.character(linked$Education_group) == "Less than high school", na.rm = TRUE)
  n_hs <- sum(as.character(linked$Education_group) == "High school diploma or GED", na.rm = TRUE)
  n_gt_hs <- sum(as.character(linked$Education_group) == "More than high school", na.rm = TRUE)
  n_edu_miss <- sum(is.na(linked$Education_group))

  check("linkage_row_and_establishment_counts",
    n_rows == 579L && n_est == 331L && n_est_miss == 0L && site_match,
    sprintf("rows=%d, unique_est=%d, missing_est=%d, site_digit_match=%s",
            n_rows, n_est, n_est_miss, site_match))
  check("linkage_education_group_counts",
    n_lt_hs == 73L && n_hs == 188L && n_gt_hs == 284L && n_edu_miss == 34L &&
      (n_lt_hs + n_hs + n_gt_hs + n_edu_miss) == 579L,
    sprintf("lt_hs=%d, hs=%d, gt_hs=%d, missing=%d", n_lt_hs, n_hs, n_gt_hs, n_edu_miss))

  ref_staffing_path <- file.path(reference_run, "main_staffing_estimates.csv")
  ref_joint_path <- file.path(reference_run, "main_joint_reference_tests.csv")
  if (!file.exists(ref_staffing_path)) stop("Missing reference staffing CSV: ", ref_staffing_path)
  if (!file.exists(ref_joint_path)) stop("Missing reference joint CSV: ", ref_joint_path)
  ref_staffing <- read.csv(ref_staffing_path, stringsAsFactors = FALSE)
  ref_joint <- read.csv(ref_joint_path, stringsAsFactors = FALSE)

  direct_cluster_V <- function(fit, cluster_col) {
    cl <- as.character(cluster_col)
    ids <- unique(cl)
    G <- length(ids)
    q <- ncol(fit$scores)
    meat <- matrix(0, q, q)
    for (g in ids) {
      sg <- colSums(fit$scores[cl == g, , drop = FALSE])
      meat <- meat + tcrossprod(sg)
    }
    Hinv <- solve(fit$H)
    V <- (G / (G - 1)) * Hinv %*% meat %*% Hinv
    (V + t(V)) / 2
  }

  diff_summary <- list()
  for (o in c(6L, 4L)) {
    prefix <- paste0("q", o)
    model_id <- paste0(prefix, "_main_full")
    ref_rds_path <- file.path(reference_run, "fits", paste0(model_id, ".rds"))
    if (!file.exists(ref_rds_path)) stop("Missing reference fit RDS: ", ref_rds_path)
    ref_fit <- readRDS(ref_rds_path)

    cc <- complete_case_rows(linked, o)
    d <- derive_scores(linked[cc, , drop = FALSE], o)

    # 1. Jurisdiction-clustered refit must reproduce historical reference fit and CSVs
    fit_site <- fit_ordinal(d, "Y", analysis_predictors, site = "Site",
                            model_id = model_id, cluster = "Site")
    check(paste0(prefix, "_site_fit_valid"),
      isTRUE(fit_site$valid) && isTRUE(fit_site$inference_valid) && fit_site$G == 8L,
      sprintf("n=%d, G=%d, status=%s", fit_site$n, fit_site$G, fit_site$status))

    coef_names_ok <- setequal(names(fit_site$coef), names(ref_fit$coef))
    max_coef_diff <- if (coef_names_ok) {
      max(abs(fit_site$coef - ref_fit$coef[names(fit_site$coef)]))
    } else Inf
    check(paste0(prefix, "_site_coef_reproduces_reference_rds"),
      coef_names_ok && is.finite(max_coef_diff) && max_coef_diff < 1e-11,
      sprintf("max_abs_diff=%.3e", max_coef_diff))

    v_names_ok <- setequal(rownames(fit_site$V), rownames(ref_fit$V)) &&
      setequal(colnames(fit_site$V), colnames(ref_fit$V))
    max_V_diff <- if (v_names_ok) {
      max(abs(fit_site$V - ref_fit$V[rownames(fit_site$V), colnames(fit_site$V), drop = FALSE]))
    } else Inf
    check(paste0(prefix, "_site_V_reproduces_reference_rds"),
      v_names_ok && is.finite(max_V_diff) && max_V_diff < 1e-11,
      sprintf("max_abs_diff=%.3e", max_V_diff))

    got_staff <- staffing_results(fit_site, o, sensitivity = FALSE)
    got_staff$p_reference[got_staff$term != "A_minus_B"] <- NA_real_
    ref_staff <- ref_staffing[ref_staffing$model_id == model_id, , drop = FALSE]
    ord_idx <- match(ref_staff$term, got_staff$term)
    got_staff <- got_staff[ord_idx, , drop = FALSE]
    num_cols <- c("estimate", "se", "lower", "upper", "exp_estimate",
                  "exp_lower", "exp_upper", "statistic", "df1", "df2", "p_reference")
    staff_diffs <- vapply(num_cols, function(col) {
      a <- got_staff[[col]]; b <- ref_staff[[col]]
      if (!identical(is.na(a), is.na(b))) return(Inf)
      keep <- !is.na(a)
      if (!any(keep)) return(0)
      max(abs(a[keep] - b[keep]))
    }, numeric(1))
    max_staff_diff <- max(staff_diffs)
    check(paste0(prefix, "_site_staffing_csv_reproduces_reference"),
      is.finite(max_staff_diff) && max_staff_diff < 1e-11 &&
        identical(got_staff$status, ref_staff$status),
      sprintf("max_abs_diff=%.3e", max_staff_diff))

    joint_label <- paste0("RQ", if (o == 6L) 1L else 3L)
    got_joint <- joint_summary(fit_site, c("B_c", "A_c"), label = joint_label)
    ref_j <- ref_joint[ref_joint$model_id == model_id, , drop = FALSE]
    joint_cols <- c("statistic", "df1", "df2", "p_reference")
    joint_diffs <- vapply(joint_cols, function(col) abs(got_joint[[col]] - ref_j[[col]]), numeric(1))
    max_joint_diff <- max(joint_diffs)
    check(paste0(prefix, "_site_joint_csv_reproduces_reference"),
      is.finite(max_joint_diff) && max_joint_diff < 1e-11 &&
        identical(got_joint$status, ref_j$status),
      sprintf("max_abs_diff=%.3e", max_joint_diff))

    # 2. Restaurant-clustered refit must preserve exact point estimates and valid cluster sandwich
    fit_est <- fit_ordinal(d, "Y", analysis_predictors, site = "Site",
                           model_id = model_id, cluster = "EstablishmentID")
    expected_G <- length(unique(d$EstablishmentID))
    check(paste0(prefix, "_establishment_fit_valid"),
      isTRUE(fit_est$valid) && isTRUE(fit_est$inference_valid) &&
        identical(fit_est$G, expected_G) &&
        identical(fit_est$cluster_var, "EstablishmentID") &&
        identical(fit_est$clustered_by_site, FALSE),
      sprintf("n=%d, G=%d, df2=%d, status=%s", fit_est$n, fit_est$G, fit_est$G - 1L, fit_est$status))

    max_est_ref_coef_diff <- max(abs(fit_est$coef - ref_fit$coef[names(fit_est$coef)]))
    check(paste0(prefix, "_establishment_coef_matches_reference_rds"),
      is.finite(max_est_ref_coef_diff) && max_est_ref_coef_diff < 1e-12,
      sprintf("max_abs_diff=%.3e", max_est_ref_coef_diff))

    V_est_direct <- direct_cluster_V(fit_est, d$EstablishmentID)
    max_est_V_diff <- max(abs(fit_est$V - V_est_direct))
    check(paste0(prefix, "_establishment_V_matches_direct_matrix"),
      is.finite(max_est_V_diff) && max_est_V_diff < 1e-10,
      sprintf("max_abs_diff=%.3e", max_est_V_diff))

    cs_est <- contrast_summary(fit_est, c(B_c = 1), "B_c")
    js_est <- joint_summary(fit_est, c("B_c", "A_c"), label = joint_label)
    check(paste0(prefix, "_establishment_reference_statuses_and_df2"),
      isTRUE(cs_est$valid) && cs_est$df2 == expected_G - 1 &&
        identical(cs_est$status, "cluster_t_reference") &&
        isTRUE(js_est$valid) && js_est$df2 == expected_G - 1 &&
        identical(js_est$status, "cluster_F_reference"),
      sprintf("df2=%d, scalar_status=%s, joint_status=%s",
              expected_G - 1L, cs_est$status, js_est$status))

    diff_summary[[prefix]] <- data.frame(
      outcome = o, n = fit_site$n, G_site = fit_site$G, G_establishment = fit_est$G,
      max_site_coef_diff = max_coef_diff, max_site_V_diff = max_V_diff,
      max_site_staffing_csv_diff = max_staff_diff, max_site_joint_csv_diff = max_joint_diff,
      max_est_vs_ref_coef_diff = max_est_ref_coef_diff, max_est_V_direct_diff = max_est_V_diff,
      stringsAsFactors = FALSE
    )
  }

  out <- do.call(rbind, results)
  diffs <- do.call(rbind, diff_summary)
  write.csv(out, file.path(output_dir, "restaurant_regression_checks.csv"), row.names = FALSE)
  write.csv(diffs, file.path(output_dir, "restaurant_regression_diffs.csv"), row.names = FALSE)
  saveRDS(list(checks = out, diffs = diffs, session = sessionInfo()),
          file.path(output_dir, "restaurant_regression_results.rds"))
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
  src <- c(data_path, linkage_path,
           file.path(script_dir, c("data_prep.R", "model_engine.R", "run_analysis.R", "test_restaurant_regression.R")))
  write_sha256_manifest(src, output_dir)

  print(out, row.names = FALSE)
  print(diffs, row.names = FALSE)
  if (any(!out$passed)) stop("Restaurant regression verification failed: ",
                             paste(out$test[!out$passed], collapse = ", "))
  message("All restaurant regression checks passed (", sum(out$passed), "/", nrow(out),
          "). Results: ", normalizePath(output_dir, winslash = "/"))
  invisible(list(checks = out, diffs = diffs))
}

if (sys.nframe() == 0L) {
  opts <- parse_regression_args(commandArgs(trailingOnly = TRUE))
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script_arg) != 1L) stop("Could not identify regression script path.")
  script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
  run_restaurant_regression(script_dir, opts$data, opts$linkage, opts$reference_run, opts$output_dir)
}
