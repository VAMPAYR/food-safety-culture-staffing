# Respondent-role sensitivity, specified 1 December 2026 after CDC supplied the study manual.
# The manual states that managers could also complete the worker survey. Public variable D6
# records 55 respondents whose primary work area is Management (Kramer et al., 2023, Table 1).
#
# Rule fixed before execution:
#   - Refit the main complete-case ordinal model for Q6 and Q4 after removing rows with
#     D6 == "Management". Rows with missing D6 stay in the analysis.
#   - Same predictors, jurisdiction indicators, and cluster-robust covariance as the main model.
#   - Report staffing estimates and intervals only. No reference p-values and no
#     addition to the secondary testing family. This is a post hoc sensitivity analysis.
#   - The main fit is refitted first and must reproduce the recorded point estimates.
#
# Usage:
#   Rscript run_role_sensitivity.R <run-name>
#   Rscript run_role_sensitivity.R --run-name NAME [--cluster Site|EstablishmentID] [--linkage PATH] [--data PATH]

parse_role_args <- function(args) {
  opts <- list(run_name = NULL, cluster = "Site", linkage = NULL, data = NULL)
  if (length(args) == 1L && !startsWith(args[1L], "--")) {
    opts$run_name <- args[1L]
  } else {
    if (!length(args) || length(args) %% 2L != 0L)
      stop("Usage: Rscript run_role_sensitivity.R <run-name> OR --run-name NAME [--cluster Site|EstablishmentID] [--linkage PATH] [--data PATH]")
    for (i in seq(1L, length(args), by = 2L)) {
      key <- gsub("-", "_", sub("^--", "", args[i]), fixed = TRUE)
      if (!key %in% names(opts) || !startsWith(args[i], "--")) stop("Unknown argument: ", args[i])
      opts[[key]] <- args[i + 1L]
    }
  }
  if (is.null(opts$run_name) || !grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", opts$run_name) ||
      opts$run_name %in% c(".", "..")) stop("Supply a valid run name.")
  if (!opts$cluster %in% c("Site", "EstablishmentID")) stop("--cluster must be Site or EstablishmentID.")
  if (identical(opts$cluster, "EstablishmentID") && (is.null(opts$linkage) || !nzchar(opts$linkage))) {
    stop("Restaurant clustering (--cluster EstablishmentID) requires the CDC-supplied linkage file via --linkage PATH.")
  }
  opts
}

run_role_sensitivity <- function(args = commandArgs(trailingOnly = TRUE), script_dir = NULL) {
  if (is.null(script_dir)) {
    script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(script) != 1L) stop("Supply script_dir when calling run_role_sensitivity interactively.")
    script_dir <- dirname(normalizePath(sub("^--file=", "", script)))
  }
  source(file.path(script_dir, "data_prep.R"), local = TRUE)
  source(file.path(script_dir, "model_engine.R"), local = TRUE)
  source(file.path(script_dir, "run_analysis.R"), local = TRUE)

  opts <- parse_role_args(args)
  package_dir <- dirname(script_dir)
  input <- if (is.null(opts$data)) file.path(package_dir, "input", "data.csv") else opts$data
  ref_path <- file.path(package_dir, "results", "complete_case", "main_staffing_estimates.csv")
  outdir <- file.path(package_dir, "outputs", opts$run_name)
  if (file.exists(outdir)) stop("Run directory already exists; historical runs are never overwritten.")
  dir.create(outdir, recursive = TRUE)
  registry <- new_fit_registry(outdir)

  data <- read_study_data(input)
  if (!is.null(opts$linkage)) data <- read_cdc_linkage(opts$linkage, data)
  role_levels <- c("Kitchen/Food prep", "Food service/Bar", "Management", "Other")
  bad <- setdiff(unique(data$D6[!is.na(data$D6)]), role_levels)
  if (length(bad)) stop("D6: undocumented labels: ", paste(bad, collapse = " | "))

  recorded <- if (file.exists(ref_path)) read.csv(ref_path, stringsAsFactors = FALSE) else NULL
  rows <- list(); counts <- list()
  for (o in c(6, 4)) {
    cc <- complete_case_rows(data, o)
    d <- derive_scores(data[cc, , drop = FALSE], o)
    prefix <- paste0("q", o)
    full <- register_fit(registry, d, "Y", analysis_predictors, paste0(prefix, "_main_full"), cluster = opts$cluster)
    base <- staffing_results(full, o)
    gap <- NA_real_
    if (!is.null(recorded)) {
      ref <- recorded[recorded$model_id == paste0(prefix, "_main_full"), , drop = FALSE]
      gap <- max(abs(base$estimate - ref$estimate[match(base$term, ref$term)]))
      if (!is.finite(gap) || gap > 1e-8) stop("Main fit does not reproduce the recorded estimates for Q", o, ": ", gap)
    }

    is_manager <- !is.na(d$D6) & d$D6 == "Management"
    dn <- d[!is_manager, , drop = FALSE]
    fit <- register_fit(registry, dn, "Y", analysis_predictors, paste0(prefix, "_exclude_management"), cluster = opts$cluster)
    res <- add_change_from(staffing_results(fit, o), base)
    rows[[prefix]] <- res
    counts[[prefix]] <- data.frame(outcome = o, complete_case_n = nrow(d), management_removed = sum(is_manager),
      role_missing_retained = sum(is.na(d$D6)), analysis_n = nrow(dn),
      jurisdictions = length(unique(dn$Site)), clusters = fit$G, cluster_var = opts$cluster,
      valid = isTRUE(fit$valid), inference_valid = isTRUE(fit$inference_valid),
      status = paste(fit$status, collapse = "; "), main_fit_reproduction_gap = gap,
      stringsAsFactors = FALSE)
  }
  save_registry(registry)
  write_table(rows, outdir, "role_sensitivity_staffing_estimates")
  write_table(counts, outdir, "role_sensitivity_counts")
  saveRDS(opts, file.path(outdir, "run_options.rds"))
  writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
  src <- c(input, if (!is.null(opts$linkage)) opts$linkage,
           file.path(script_dir, c("data_prep.R", "model_engine.R", "run_analysis.R", "run_role_sensitivity.R")))
  src <- src[file.exists(src)]
  write.csv(data.frame(file = normalizePath(src, winslash = "/"), md5 = unname(tools::md5sum(src))),
            file.path(outdir, "provenance_md5.csv"), row.names = FALSE)
  write_sha256_manifest(src, outdir)

  print(do.call(rbind, counts), row.names = FALSE)
  out <- do.call(rbind, rows)
  print(data.frame(model = out$model_id, term = out$term, n = out$n, clusters = out$clusters,
                   cluster_var = out$cluster_var,
                   OR = round(out$exp_estimate, 3), lower = round(out$exp_lower, 3), upper = round(out$exp_upper, 3),
                   main_OR = round(exp(out$reference_estimate), 3), valid = out$valid), row.names = FALSE)
  invisible(outdir)
}

if (sys.nframe() == 0L) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
  run_role_sensitivity(script_dir = script_dir)
}
