# Reviewer-requested sensitivity analyses and descriptive audits.
# Reuses data_prep.R and model_engine.R without modifying primary estimation logic.
# Sourcing defines functions only; no analysis executes when sourced.
#
# Usage:
#   Rscript run_reviewer_sensitivities.R [--data PATH] [--linkage PATH] [--outdir PATH]

reviewer_analysis_predictors <- c("L_c", "E_c", "R_c", "M_c", "B_c", "A_c")

parse_reviewer_sensitivity_args <- function(args) {
  opts <- list(data = NULL, linkage = NULL, outdir = NULL)
  if (length(args) %% 2L != 0L) {
    stop("Usage: Rscript run_reviewer_sensitivities.R [--data PATH] [--linkage PATH] [--outdir PATH]")
  }
  if (length(args)) {
    for (i in seq(1L, length(args), by = 2L)) {
      if (!startsWith(args[i], "--")) {
        stop("Unknown argument: ", args[i])
      }
      key <- gsub("-", "_", sub("^--", "", args[i]), fixed = TRUE)
      if (!key %in% names(opts)) {
        stop("Unknown argument: ", args[i])
      }
      opts[[key]] <- args[i + 1L]
    }
  }
  opts
}

compute_file_sha256 <- function(path) {
  path_norm <- normalizePath(path, winslash = "/", mustWork = TRUE)
  if (requireNamespace("digest", quietly = TRUE)) {
    hex <- toupper(digest::digest(file = path_norm, algo = "sha256", serialize = FALSE))
  } else if (requireNamespace("openssl", quietly = TRUE)) {
    con <- file(path_norm, open = "rb")
    on.exit(close(con), add = TRUE)
    hex <- toupper(as.character(openssl::sha256(con)))
  } else if (.Platform$OS.type == "windows") {
    shell <- Sys.which("powershell.exe")
    if (!nzchar(shell)) shell <- Sys.which("pwsh.exe")
    if (!nzchar(shell)) stop("SHA-256 requires digest, openssl, or PowerShell on Windows.")
    win_path <- normalizePath(path, winslash = "\\", mustWork = TRUE)
    escaped <- gsub("'", "''", win_path, fixed = TRUE)
    cmd <- paste0(
      "$s = [System.IO.File]::OpenRead('", escaped, "'); ",
      "$h = [System.Security.Cryptography.SHA256]::Create(); ",
      "try { [System.BitConverter]::ToString($h.ComputeHash($s)).Replace('-', '') } ",
      "finally { $s.Dispose(); $h.Dispose() }"
    )
    out <- system2(shell, c("-NoProfile", "-NonInteractive", "-Command", cmd), stdout = TRUE)
    hex <- toupper(trimws(paste(out, collapse = "")))
  } else {
    tool <- Sys.which("sha256sum")
    if (nzchar(tool)) {
      out <- system2(tool, shQuote(path_norm), stdout = TRUE)
      hex <- toupper(strsplit(trimws(out[1L]), "\\s+")[[1L]][1L])
    } else {
      tool <- Sys.which("shasum")
      if (!nzchar(tool)) stop("SHA-256 requires digest, openssl, sha256sum, or shasum.")
      out <- system2(tool, c("-a", "256", shQuote(path_norm)), stdout = TRUE)
      hex <- toupper(strsplit(trimws(out[1L]), "\\s+")[[1L]][1L])
    }
  }
  if (!is.character(hex) || length(hex) != 1L || !grepl("^[0-9A-F]{64}$", hex)) {
    stop("Failed to compute valid SHA-256 digest for: ", basename(path))
  }
  hex
}

compute_cronbach_alpha <- function(df) {
  if (!is.data.frame(df) || ncol(df) < 2L || nrow(df) < 2L) {
    stop("Cronbach's alpha requires a data frame with at least 2 rows and 2 columns.")
  }
  if (anyNA(df)) {
    stop("Cronbach's alpha input must contain complete rows only.")
  }
  k <- ncol(df)
  n <- nrow(df)
  item_vars <- apply(df, 2L, stats::var)
  total_var <- stats::var(rowSums(df))
  if (!is.finite(total_var) || total_var <= 0) {
    stop("Total score variance must be strictly positive.")
  }
  alpha <- (k / (k - 1)) * (1 - sum(item_vars) / total_var)
  R <- stats::cor(df, method = "pearson")
  mean_r <- mean(R[upper.tri(R)])
  list(
    k = as.integer(k),
    n = as.integer(n),
    cronbach_alpha = as.numeric(alpha),
    mean_interitem_r = as.numeric(mean_r),
    alpha_2dp = sprintf("%.2f", alpha)
  )
}

summarize_cluster_sizes <- function(sub, population) {
  ids <- as.character(sub$EstablishmentID)
  if (anyNA(ids) || any(!nzchar(ids))) {
    stop("EstablishmentID contains missing or empty values in population: ", population)
  }
  sz <- as.integer(table(ids))
  n_workers <- as.integer(nrow(sub))
  if (sum(sz) != n_workers) {
    stop("Cluster size sum does not match worker count in population: ", population)
  }
  n_restaurants <- as.integer(length(sz))
  n_singletons <- as.integer(sum(sz == 1L))
  pct_singletons <- 100 * n_singletons / n_restaurants
  data.frame(
    population = population,
    n_workers = n_workers,
    n_restaurants = n_restaurants,
    n_singletons = n_singletons,
    pct_singletons = pct_singletons,
    median_cluster_size = as.numeric(stats::median(sz)),
    mean_cluster_size = mean(sz),
    max_cluster_size = as.integer(max(sz)),
    stringsAsFactors = FALSE
  )
}

verify_primary_reproduction <- function(d6, d4, deps, ref_path = NULL) {
  fit6 <- deps$fit_ordinal(
    d6, outcome = "Y", predictors = reviewer_analysis_predictors,
    site = "Site", model_id = "q6_main_full", cluster = "EstablishmentID"
  )
  fit4 <- deps$fit_ordinal(
    d4, outcome = "Y", predictors = reviewer_analysis_predictors,
    site = "Site", model_id = "q4_main_full", cluster = "EstablishmentID"
  )
  stopifnot(
    isTRUE(fit6$valid), isTRUE(fit6$inference_valid),
    isTRUE(fit4$valid), isTRUE(fit4$inference_valid)
  )

  q6_terms <- rbind(
    deps$contrast_summary(fit6, c(B_c = 1), label = "B_c"),
    deps$contrast_summary(fit6, c(A_c = 1), label = "A_c"),
    deps$contrast_summary(fit6, c(A_c = 1, B_c = -1), label = "A_minus_B")
  )
  q4_terms <- rbind(
    deps$contrast_summary(fit4, c(B_c = 1), label = "B_c"),
    deps$contrast_summary(fit4, c(A_c = 1), label = "A_c")
  )
  repro <- rbind(q6_terms, q4_terms)

  max_diff <- NA_real_
  if (!is.null(ref_path) && file.exists(ref_path)) {
    ref <- utils::read.csv(ref_path, stringsAsFactors = FALSE)
    diffs <- numeric(nrow(repro))
    for (i in seq_len(nrow(repro))) {
      idx <- which(ref$model_id == repro$model_id[i] & ref$term == repro$term[i])
      if (length(idx) != 1L) {
        stop("Reference estimate missing for ", repro$model_id[i], " / ", repro$term[i])
      }
      diffs[i] <- abs(repro$estimate[i] - ref$estimate[idx])
    }
    max_diff <- max(diffs)
    if (!is.finite(max_diff) || max_diff >= 1e-10) {
      stop("Primary complete-case point estimates failed reproduction check; max diff = ", max_diff)
    }
  }
  list(fit6 = fit6, fit4 = fit4, max_diff = max_diff, ref_checked = !is.na(max_diff))
}

fit_q4_omit_ec <- function(d, population, model_id, deps) {
  preds <- c("B_c", "A_c", "L_c", "R_c", "M_c")
  fit <- deps$fit_ordinal(
    d, outcome = "Y", predictors = preds,
    site = "Site", model_id = model_id, cluster = "EstablishmentID"
  )
  stopifnot(
    isTRUE(fit$valid),
    isTRUE(fit$inference_valid),
    identical(as.integer(fit$n), as.integer(nrow(d)))
  )
  G <- as.integer(fit$G)
  expected_G <- as.integer(length(unique(as.character(d$EstablishmentID))))
  stopifnot(identical(G, expected_G))

  cs_b <- deps$contrast_summary(fit, c(B_c = 1), label = "B_c")
  cs_a <- deps$contrast_summary(fit, c(A_c = 1), label = "A_c")
  js <- deps$joint_summary(fit, c("B_c", "A_c"), label = "joint_B_c_A_c")
  stopifnot(
    isTRUE(cs_b$valid), isTRUE(cs_a$valid), isTRUE(js$valid),
    identical(as.integer(cs_b$df2), G - 1L),
    identical(as.integer(cs_a$df2), G - 1L),
    identical(as.integer(js$df1), 2L),
    identical(as.integer(js$df2), G - 1L)
  )

  cs <- rbind(cs_b, cs_a)
  data.frame(
    population = population,
    model_id = model_id,
    outcome = "Q4",
    predictors = paste(preds, collapse = ";"),
    n = as.integer(fit$n),
    G = G,
    term = cs$term,
    log_or = cs$estimate,
    se = cs$se,
    lower_log = cs$lower,
    upper_log = cs$upper,
    or = cs$exp_estimate,
    or_lower = cs$exp_lower,
    or_upper = cs$exp_upper,
    t_stat = cs$statistic,
    df = G - 1L,
    p_reference = cs$p_reference,
    F_stat = js$statistic,
    df1 = as.integer(js$df1),
    df2 = G - 1L,
    joint_p = js$p_reference,
    valid = isTRUE(fit$valid),
    inference_valid = isTRUE(fit$inference_valid),
    status = cs$status,
    stringsAsFactors = FALSE
  )
}

fit_clmm_sensitivity_one <- function(d, outcome_label, n_agq) {
  if (!requireNamespace("ordinal", quietly = TRUE)) {
    stop("Package 'ordinal' is required for hierarchical CLMM sensitivity analyses.")
  }
  d <- d
  d$Site <- droplevels(d$Site)
  contrasts(d$Site) <- stats::contr.treatment(levels(d$Site), base = 1L)
  stopifnot(nlevels(d$Site) == 8L)
  d$EstablishmentID <- factor(as.character(d$EstablishmentID))
  n_restaurants <- as.integer(nlevels(d$EstablishmentID))

  fit <- ordinal::clmm(
    Y ~ B_c + A_c + L_c + E_c + R_c + M_c + Site + (1 | EstablishmentID),
    data = d, link = "logit", Hess = TRUE, nAGQ = n_agq
  )
  fit0 <- ordinal::clmm(
    Y ~ L_c + E_c + R_c + M_c + Site + (1 | EstablishmentID),
    data = d, link = "logit", Hess = TRUE, nAGQ = n_agq
  )

  ll_full <- stats::logLik(fit)
  ll_null <- stats::logLik(fit0)
  full_df <- as.integer(attr(ll_full, "df"))
  null_df <- as.integer(attr(ll_null, "df"))

  stopifnot(
    fit$optRes$convergence == 0L,
    fit0$optRes$convergence == 0L,
    stats::nobs(fit) == nrow(d),
    stats::nobs(fit0) == nrow(d),
    (full_df - null_df) == 2L
  )

  vc_varcorr <- as.numeric(ordinal::VarCorr(fit)$EstablishmentID[1L, 1L])
  vc_st <- as.numeric(fit$ST[[1L]])^2
  stopifnot(
    is.finite(vc_varcorr),
    is.finite(vc_st),
    vc_varcorr >= 0,
    abs(vc_varcorr - vc_st) < 1e-8
  )
  re_sd <- sqrt(vc_varcorr)
  latent_icc <- vc_varcorr / (vc_varcorr + (pi^2 / 3))

  max_grad <- max(abs(fit$gradient))
  null_max_grad <- max(abs(fit0$gradient))

  H <- (fit$Hessian + t(fit$Hessian)) / 2
  ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  stopifnot(all(is.finite(ev)), all(ev > 0))
  cond_H <- max(ev) / min(ev)

  H0 <- (fit0$Hessian + t(fit0$Hessian)) / 2
  ev0 <- eigen(H0, symmetric = TRUE, only.values = TRUE)$values
  stopifnot(all(is.finite(ev0)), all(ev0 > 0))
  null_cond_H <- max(ev0) / min(ev0)

  lr_stat <- 2 * (as.numeric(ll_full) - as.numeric(ll_null))
  stopifnot(is.finite(lr_stat), lr_stat >= -1e-8)
  lr_stat <- max(lr_stat, 0)
  lr_p <- stats::pchisq(lr_stat, df = 2, lower.tail = FALSE)

  zcrit <- stats::qnorm(0.975)
  cf <- stats::coef(fit)
  V <- stats::vcov(fit)

  make_row <- function(term, est, se) {
    lo <- est - zcrit * se
    hi <- est + zcrit * se
    z <- est / se
    p <- 2 * stats::pnorm(-abs(z))
    data.frame(
      outcome = outcome_label,
      nAGQ = as.integer(n_agq),
      term = term,
      n = as.integer(nrow(d)),
      n_restaurants = n_restaurants,
      log_or = as.numeric(est),
      se = as.numeric(se),
      lower_log = as.numeric(lo),
      upper_log = as.numeric(hi),
      or = exp(as.numeric(est)),
      or_lower = exp(as.numeric(lo)),
      or_upper = exp(as.numeric(hi)),
      z_stat = as.numeric(z),
      wald_p = as.numeric(p),
      lr_stat = as.numeric(lr_stat),
      lr_df = 2L,
      lr_p = as.numeric(lr_p),
      full_logLik = as.numeric(ll_full),
      null_logLik = as.numeric(ll_null),
      full_df = full_df,
      null_df = null_df,
      re_var = as.numeric(vc_varcorr),
      re_sd = as.numeric(re_sd),
      latent_icc = as.numeric(latent_icc),
      convergence = as.integer(fit$optRes$convergence),
      null_convergence = as.integer(fit0$optRes$convergence),
      max_grad = as.numeric(max_grad),
      null_max_grad = as.numeric(null_max_grad),
      cond_H = as.numeric(cond_H),
      null_cond_H = as.numeric(null_cond_H),
      stringsAsFactors = FALSE
    )
  }

  rows <- list(
    make_row("B_c", unname(cf["B_c"]), sqrt(V["B_c", "B_c"])),
    make_row("A_c", unname(cf["A_c"]), sqrt(V["A_c", "A_c"]))
  )

  if (identical(outcome_label, "Q6")) {
    V_ba <- V[c("B_c", "A_c"), c("B_c", "A_c"), drop = FALSE]
    cvec <- c(-1, 1)
    diff_est <- unname(cf["A_c"] - cf["B_c"])
    diff_var <- as.numeric(t(cvec) %*% V_ba %*% cvec)
    stopifnot(is.finite(diff_var), diff_var > 0)
    rows[[3L]] <- make_row("A_minus_B", diff_est, sqrt(diff_var))
  }

  do.call(rbind, rows)
}

run_reviewer_sensitivities <- function(args = commandArgs(trailingOnly = TRUE), script_dir = NULL) {
  if (is.null(script_dir)) {
    script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(script_arg) != 1L) {
      stop("Supply script_dir when calling run_reviewer_sensitivities interactively.")
    }
    script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
  } else {
    script_dir <- normalizePath(script_dir, mustWork = TRUE)
  }

  opts <- parse_reviewer_sensitivity_args(args)
  package_dir <- dirname(script_dir)

  data_path <- if (is.null(opts$data)) file.path(package_dir, "input", "data.csv") else opts$data
  linkage_path <- if (is.null(opts$linkage)) file.path(package_dir, "input", "cdc_linkage.csv") else opts$linkage
  outdir <- if (is.null(opts$outdir)) file.path(package_dir, "outputs", "reviewer_sensitivities_20261224") else opts$outdir

  ref_candidates <- c(
    file.path(package_dir, "results", "complete_case", "main_staffing_estimates.csv"),
    file.path(package_dir, "public_release", "results", "complete_case", "main_staffing_estimates.csv")
  )
  ref_hits <- ref_candidates[file.exists(ref_candidates)]
  ref_path <- if (length(ref_hits)) ref_hits[1L] else NULL

  if (!file.exists(data_path)) stop("Study data file not found: ", data_path)
  if (!file.exists(linkage_path)) stop("CDC linkage file not found: ", linkage_path)
  if (!requireNamespace("ordinal", quietly = TRUE)) {
    stop("Package 'ordinal' is required for hierarchical CLMM sensitivity analyses.")
  }
  if (file.exists(outdir)) {
    stop("Output directory already exists; historical runs are never overwritten: ", basename(outdir))
  }
  if (!dir.create(outdir, recursive = TRUE)) {
    stop("Could not create output directory: ", basename(outdir))
  }

  deps <- new.env(parent = environment(run_reviewer_sensitivities))
  source(file.path(script_dir, "data_prep.R"), local = deps)
  source(file.path(script_dir, "model_engine.R"), local = deps)

  study <- deps$read_study_data(data_path)
  dat <- deps$read_cdc_linkage(linkage_path, study)

  cc6 <- deps$complete_case_rows(dat, 6)
  cc4 <- deps$complete_case_rows(dat, 4)
  d6 <- deps$derive_scores(dat[cc6, , drop = FALSE], outcome = 6)
  d4 <- deps$derive_scores(dat[cc4, , drop = FALSE], outcome = 4)

  q4_omit_ec_vars <- unique(c(
    "Site", "EstablishmentID", "Q4", "Q11", "Q12",
    deps$domain_items$L, deps$domain_items$R, deps$domain_items$M
  ))
  avail4_idx <- stats::complete.cases(dat[, q4_omit_ec_vars, drop = FALSE])
  d4_avail <- deps$derive_scores(dat[avail4_idx, , drop = FALSE], outcome = 4)

  # 0. Verify primary complete-case reproduction without altering primary logic
  repro <- verify_primary_reproduction(d6, d4, deps = deps, ref_path = ref_path)
  if (repro$ref_checked) {
    message(sprintf("Primary complete-case reproduction verified (max abs diff = %.3e).", repro$max_diff))
  } else {
    message("Primary complete-case fits verified (reference CSV not present at default relative path).")
  }

  # 1. Employee commitment internal consistency reliability
  rel_scales <- list(
    list(scale = "Q1-Q4", cols = deps$domain_items$E),
    list(scale = "Q1-Q3", cols = deps$domain_items$Eminus)
  )
  rel_pops <- list(
    full_available = dat,
    q6_complete_case = dat[cc6, , drop = FALSE],
    q4_complete_case = dat[cc4, , drop = FALSE]
  )
  rel_rows <- list()
  for (pop_name in names(rel_pops)) {
    pop_df <- rel_pops[[pop_name]]
    for (sc in rel_scales) {
      sub_items <- pop_df[, sc$cols, drop = FALSE]
      if (identical(pop_name, "full_available")) {
        sub_items <- sub_items[stats::complete.cases(sub_items), , drop = FALSE]
      } else {
        stopifnot(all(stats::complete.cases(sub_items)))
      }
      res <- compute_cronbach_alpha(sub_items)
      rel_rows[[length(rel_rows) + 1L]] <- data.frame(
        population = pop_name,
        scale = sc$scale,
        items = paste(sc$cols, collapse = ";"),
        k = res$k,
        n = res$n,
        cronbach_alpha = res$cronbach_alpha,
        mean_interitem_r = res$mean_interitem_r,
        alpha_2dp = res$alpha_2dp,
        stringsAsFactors = FALSE
      )
    }
  }
  rel_table <- do.call(rbind, rel_rows)
  utils::write.csv(rel_table, file.path(outdir, "employee_commitment_reliability.csv"), row.names = FALSE)

  # 2. Restaurant cluster size summaries
  cluster_table <- rbind(
    summarize_cluster_sizes(dat, "full_sample"),
    summarize_cluster_sizes(dat[cc6, , drop = FALSE], "q6_complete_case"),
    summarize_cluster_sizes(dat[cc4, , drop = FALSE], "q4_complete_case"),
    summarize_cluster_sizes(dat[avail4_idx, , drop = FALSE], "q4_omit_ec_available_case")
  )
  fs <- cluster_table[cluster_table$population == "full_sample", , drop = FALSE]
  stopifnot(
    fs$n_workers == 579L,
    fs$n_restaurants == 331L,
    fs$n_singletons == 187L,
    abs(fs$pct_singletons - (100 * 187 / 331)) < 1e-12,
    fs$median_cluster_size == 1,
    fs$max_cluster_size == 15L
  )
  utils::write.csv(cluster_table, file.path(outdir, "restaurant_cluster_sizes.csv"), row.names = FALSE)

  # 3. Q4 omitting employee commitment (same-sample and available-case)
  q4_omit_table <- rbind(
    fit_q4_omit_ec(d4, "same_sample", "q4_omit_ec_same_sample", deps = deps),
    fit_q4_omit_ec(d4_avail, "available_case", "q4_omit_ec_available_case", deps = deps)
  )
  utils::write.csv(q4_omit_table, file.path(outdir, "q4_omit_employee_commitment.csv"), row.names = FALSE)

  # 4. Hierarchical CLMM sensitivity across nAGQ = 5, 10, 20
  nagq_grid <- c(5L, 10L, 20L)
  clmm_rows <- list()
  for (q in nagq_grid) {
    clmm_rows[[length(clmm_rows) + 1L]] <- fit_clmm_sensitivity_one(d6, "Q6", q)
    clmm_rows[[length(clmm_rows) + 1L]] <- fit_clmm_sensitivity_one(d4, "Q4", q)
  }
  clmm_table <- do.call(rbind, clmm_rows)
  clmm_table <- clmm_table[order(
    match(clmm_table$outcome, c("Q6", "Q4")),
    clmm_table$nAGQ,
    match(clmm_table$term, c("B_c", "A_c", "A_minus_B"))
  ), , drop = FALSE]
  rownames(clmm_table) <- NULL

  # Quadrature stability check against nAGQ = 10
  stability_keys <- data.frame(
    outcome = c("Q6", "Q6", "Q6", "Q4", "Q4"),
    term = c("B_c", "A_c", "A_minus_B", "B_c", "A_c"),
    stringsAsFactors = FALSE
  )
  tol <- 0.005
  stab_rows <- list()
  clmm_table$abs_or_diff_vs_nagq10 <- NA_real_
  clmm_table$max_or_diff_vs_nagq10 <- NA_real_

  for (i in seq_len(nrow(stability_keys))) {
    oc <- stability_keys$outcome[i]
    tm <- stability_keys$term[i]
    idx <- which(clmm_table$outcome == oc & clmm_table$term == tm)
    sub_c <- clmm_table[idx, , drop = FALSE]
    or5 <- sub_c$or[sub_c$nAGQ == 5L]
    or10 <- sub_c$or[sub_c$nAGQ == 10L]
    or20 <- sub_c$or[sub_c$nAGQ == 20L]
    stopifnot(length(or5) == 1L, length(or10) == 1L, length(or20) == 1L)
    diff_vec <- abs(sub_c$or - or10)
    max_d <- max(diff_vec)
    pass_flag <- is.finite(max_d) && (max_d <= tol)
    clmm_table$abs_or_diff_vs_nagq10[idx] <- diff_vec
    clmm_table$max_or_diff_vs_nagq10[idx] <- max_d
    stab_rows[[i]] <- data.frame(
      outcome = oc,
      term = tm,
      or_nagq5 = or5,
      or_nagq10 = or10,
      or_nagq20 = or20,
      abs_diff_5_vs_10 = abs(or5 - or10),
      abs_diff_20_vs_10 = abs(or20 - or10),
      max_or_diff_vs_nagq10 = max_d,
      tolerance = tol,
      pass = pass_flag,
      stringsAsFactors = FALSE
    )
  }
  stability_table <- do.call(rbind, stab_rows)
  stopifnot(all(stability_table$pass))

  utils::write.csv(clmm_table, file.path(outdir, "hierarchical_clmm_sensitivity.csv"), row.names = FALSE)
  utils::write.csv(stability_table, file.path(outdir, "quadrature_stability_check.csv"), row.names = FALSE)

  # 5. Software versions and session info
  sw_table <- data.frame(
    package = c("R", "MASS", "ordinal", "parallel"),
    version = c(
      as.character(getRversion()),
      as.character(utils::packageVersion("MASS")),
      as.character(utils::packageVersion("ordinal")),
      as.character(utils::packageVersion("parallel"))
    ),
    stringsAsFactors = FALSE
  )
  utils::write.csv(sw_table, file.path(outdir, "software_versions.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(outdir, "sessionInfo.txt"))

  # 6. Input and script SHA-256 manifest (basenames only; no user paths)
  manifest_specs <- list(
    list(path = data_path, role = "input"),
    list(path = linkage_path, role = "input"),
    list(path = file.path(script_dir, "data_prep.R"), role = "script"),
    list(path = file.path(script_dir, "model_engine.R"), role = "script"),
    list(path = file.path(script_dir, "run_reviewer_sensitivities.R"), role = "script")
  )
  manifest_rows <- lapply(manifest_specs, function(item) {
    if (!file.exists(item$path)) stop("Manifest target does not exist: ", basename(item$path))
    info <- file.info(item$path)
    data.frame(
      file = basename(item$path),
      role = item$role,
      bytes = as.numeric(info$size),
      sha256 = compute_file_sha256(item$path),
      stringsAsFactors = FALSE
    )
  })
  manifest_table <- do.call(rbind, manifest_rows)
  utils::write.csv(manifest_table, file.path(outdir, "input_sha256_manifest.csv"), row.names = FALSE)

  message("Reviewer sensitivity outputs written to: ", basename(normalizePath(outdir, mustWork = TRUE)))
  invisible(list(
    reliability = rel_table,
    cluster_sizes = cluster_table,
    q4_omit_ec = q4_omit_table,
    hierarchical_clmm = clmm_table,
    quadrature_stability = stability_table,
    software_versions = sw_table,
    input_sha256_manifest = manifest_table
  ))
}

if (sys.nframe() == 0L) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script_arg) != 1L) stop("Could not identify script path from commandArgs.")
  script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
  run_reviewer_sensitivities(script_dir = script_dir)
}
