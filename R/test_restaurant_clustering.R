# Synthetic verification for restaurant-level clustering and CDC linkage decoding.
# Sourcing defines functions only; no tests execute on source.

run_restaurant_clustering_tests <- function(prep_path, engine_path, output_dir = NULL, seed = 20261208L) {
  source(prep_path, local = environment())
  source(engine_path, local = environment())
  set.seed(seed)
  results <- list()
  check <- function(name, pass, detail = "") {
    results[[length(results) + 1L]] <<- data.frame(test = name,
      passed = isTRUE(pass), detail = as.character(detail), stringsAsFactors = FALSE)
  }
  rejects <- function(expr, pattern) {
    problem <- tryCatch({ force(expr); NULL }, error = function(e) conditionMessage(e))
    !is.null(problem) && grepl(pattern, problem)
  }

  check("cluster_sandwich_exported_alias", identical(cluster_sandwich, site_sandwich))

  # Build synthetic nested data: 8 sites x 30 establishments (240 clusters),
  # varying cluster sizes including singletons (sizes 1 to 6).
  size_pattern <- c(1L, 1L, 1L, 2L, 2L, 2L, 3L, 3L, 4L, 5L,
                    1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 5L, 6L,
                    1L, 2L, 2L, 3L, 3L, 4L, 5L, 2L, 3L, 4L)
  site_vec <- integer(); est_vec <- character(); est_u <- numeric()
  for (s in 1:8) {
    for (j in seq_along(size_pattern)) {
      sz <- size_pattern[j]
      eid <- sprintf("%d%02d", s, j)
      u <- rnorm(1L, sd = 0.45)
      site_vec <- c(site_vec, rep(s, sz))
      est_vec <- c(est_vec, rep(eid, sz))
      est_u <- c(est_u, rep(u, sz))
    }
  }
  n <- length(site_vec)
  G_est <- length(unique(est_vec))
  d <- data.frame(
    Observation = as.character(100000L + seq_len(n)),
    Site = factor(as.character(site_vec), levels = as.character(1:8)),
    EstablishmentID = est_vec,
    stringsAsFactors = FALSE
  )
  predictors <- c("L_c", "E_c", "R_c", "M_c", "B_c", "A_c")
  for (v in predictors) d[[v]] <- rnorm(n, sd = 0.75)
  site_eff <- c(0, -0.2, 0.15, -0.1, 0.2, -0.15, 0.1, 0.05)
  eta <- site_eff[site_vec] + est_u + 0.25 * d$L_c + 0.15 * d$E_c +
    0.2 * d$R_c - 0.15 * d$M_c + 0.4 * d$B_c + 0.65 * d$A_c
  cut <- c(-1.3, -0.1, 1.2)
  Fmat <- vapply(cut, function(t) plogis(t - eta), numeric(n))
  y <- 1L + rowSums(runif(n) > Fmat)
  d$Y <- ordered(y, levels = 1:4)
  d$Z <- as.integer(y > 2L)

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

  # 1. Ordinal fits: EstablishmentID vs Site clustering
  fit_ord_site <- fit_ordinal(d, "Y", predictors, site = "Site", model_id = "syn_ord_site")
  fit_ord_est <- fit_ordinal(d, "Y", predictors, site = "Site", model_id = "syn_ord_est",
                             cluster = "EstablishmentID")
  check("ordinal_est_fit_accepted",
    fit_ord_est$valid && fit_ord_est$inference_valid &&
      fit_ord_est$G == G_est && identical(fit_ord_est$cluster_var, "EstablishmentID") &&
      identical(fit_ord_est$clustered_by_site, FALSE) &&
      identical(fit_ord_est$diagnostics$n_sites, 8L) &&
      identical(fit_ord_est$diagnostics$cluster_var, "EstablishmentID") &&
      identical(fit_ord_est$diagnostics$clustered_by_site, FALSE),
    paste0("G=", fit_ord_est$G, " status=", fit_ord_est$status))

  ord_coef_diff <- max(abs(fit_ord_est$coef - fit_ord_site$coef))
  check("ordinal_coef_identical_across_cluster_specs", ord_coef_diff < 1e-12, ord_coef_diff)

  ord_site_scores_diff <- max(abs(fit_ord_est$site_scores - fit_ord_site$site_scores))
  check("ordinal_preserves_site_scores_when_clustered_by_establishment",
    nrow(fit_ord_est$site_scores) == 8L && ord_site_scores_diff < 1e-12, ord_site_scores_diff)

  V_ord_direct <- direct_cluster_V(fit_ord_est, d$EstablishmentID)
  V_ord_diff <- max(abs(fit_ord_est$V - V_ord_direct))
  check("ordinal_cluster_sandwich_matches_direct_matrix", V_ord_diff < 1e-10, V_ord_diff)

  sw_alias_diff <- max(abs(cluster_sandwich(fit_ord_est$scores, fit_ord_est$H, d$EstablishmentID)$V - fit_ord_est$V))
  check("cluster_sandwich_alias_matches_fit_V", sw_alias_diff < 1e-14, sw_alias_diff)

  # Ordinal scalar contrasts: B_c, A_c, A_minus_B
  contrasts_spec <- list(B_c = c(B_c = 1), A_c = c(A_c = 1), A_minus_B = c(A_c = 1, B_c = -1))
  ord_scalar_ok <- TRUE; ord_scalar_max <- 0
  for (nm in names(contrasts_spec)) {
    w <- contrasts_spec[[nm]]
    cs <- contrast_summary(fit_ord_est, w, nm)
    C <- matrix(0, 1L, length(fit_ord_est$coef), dimnames = list(NULL, names(fit_ord_est$coef)))
    C[1L, names(w)] <- w
    est_ref <- drop(C %*% fit_ord_est$coef)
    se_ref <- sqrt(drop(C %*% V_ord_direct %*% t(C)))
    margin_ref <- qt(0.975, G_est - 1L) * se_ref
    p_ref <- 2 * pt(-abs(est_ref / se_ref), G_est - 1L)
    err <- max(abs(cs$estimate - est_ref), abs(cs$se - se_ref),
               abs((cs$upper - cs$estimate) - margin_ref),
               abs((cs$estimate - cs$lower) - margin_ref),
               abs(cs$p_reference - p_ref))
    ord_scalar_max <- max(ord_scalar_max, err)
    ord_scalar_ok <- ord_scalar_ok && isTRUE(cs$valid) &&
      identical(cs$df2, G_est - 1) && identical(cs$status, "cluster_t_reference") && err < 1e-12
  }
  check("ordinal_scalar_contrasts_use_G_minus_1_t_reference", ord_scalar_ok, ord_scalar_max)

  site_cs <- contrast_summary(fit_ord_site, c(A_c = 1, B_c = -1), "A_minus_B")
  check("ordinal_site_contrast_keeps_approximate_site_t_status",
    isTRUE(site_cs$valid) && site_cs$df2 == 7 && identical(site_cs$status, "approximate_site_t_reference"))

  # Ordinal joint contrast: (B_c, A_c)
  j_ord <- joint_summary(fit_ord_est, c("B_c", "A_c"), "RQ1")
  bv <- fit_ord_est$coef[c("B_c", "A_c")]
  vv <- V_ord_direct[c("B_c", "A_c"), c("B_c", "A_c")]
  W_ord <- as.numeric(t(bv) %*% solve(vv, bv))
  F_ord_err <- max(abs(j_ord$statistic - W_ord / 2),
                   abs(j_ord$p_reference - pf(W_ord / 2, 2, G_est - 1L, lower.tail = FALSE)))
  check("ordinal_joint_contrast_uses_F_2_G_minus_1",
    isTRUE(j_ord$valid) && j_ord$df1 == 2 && j_ord$df2 == G_est - 1 &&
      identical(j_ord$status, "cluster_F_reference") && F_ord_err < 1e-12, F_ord_err)

  j_site <- joint_summary(fit_ord_site, c("B_c", "A_c"), "RQ1")
  check("ordinal_site_joint_keeps_approximate_site_F_status",
    isTRUE(j_site$valid) && j_site$df2 == 7 && identical(j_site$status, "approximate_site_F_reference"))

  # 2. Binary fits: EstablishmentID vs Site clustering
  fit_bin_site <- fit_binary(d, "Z", predictors, site = "Site", model_id = "syn_bin_site")
  fit_bin_est <- fit_binary(d, "Z", predictors, site = "Site", model_id = "syn_bin_est",
                            cluster = "EstablishmentID")
  check("binary_est_fit_accepted",
    fit_bin_est$valid && fit_bin_est$inference_valid &&
      fit_bin_est$G == G_est && identical(fit_bin_est$cluster_var, "EstablishmentID") &&
      identical(fit_bin_est$clustered_by_site, FALSE),
    paste0("G=", fit_bin_est$G, " status=", fit_bin_est$status))

  bin_coef_diff <- max(abs(fit_bin_est$coef - fit_bin_site$coef))
  check("binary_coef_identical_across_cluster_specs", bin_coef_diff < 1e-12, bin_coef_diff)

  V_bin_direct <- direct_cluster_V(fit_bin_est, d$EstablishmentID)
  V_bin_diff <- max(abs(fit_bin_est$V - V_bin_direct))
  check("binary_cluster_sandwich_matches_direct_matrix", V_bin_diff < 1e-10, V_bin_diff)

  bin_cs <- contrast_summary(fit_bin_est, c(A_c = 1, B_c = -1), "A_minus_B")
  C_bin <- matrix(0, 1L, length(fit_bin_est$coef), dimnames = list(NULL, names(fit_bin_est$coef)))
  C_bin[1L, c("A_c", "B_c")] <- c(1, -1)
  bin_se <- sqrt(drop(C_bin %*% V_bin_direct %*% t(C_bin)))
  bin_est <- drop(C_bin %*% fit_bin_est$coef)
  bin_cs_err <- max(abs(bin_cs$se - bin_se),
                    abs((bin_cs$upper - bin_cs$estimate) - qt(0.975, G_est - 1L) * bin_se),
                    abs(bin_cs$p_reference - 2 * pt(-abs(bin_est / bin_se), G_est - 1L)))
  check("binary_scalar_contrast_uses_G_minus_1_t_reference",
    isTRUE(bin_cs$valid) && bin_cs$df2 == G_est - 1 &&
      identical(bin_cs$status, "cluster_t_reference") && bin_cs_err < 1e-12, bin_cs_err)

  j_bin <- joint_summary(fit_bin_est, c("B_c", "A_c"), "bin_joint")
  bv_b <- fit_bin_est$coef[c("B_c", "A_c")]
  vv_b <- V_bin_direct[c("B_c", "A_c"), c("B_c", "A_c")]
  W_bin <- as.numeric(t(bv_b) %*% solve(vv_b, bv_b))
  F_bin_err <- max(abs(j_bin$statistic - W_bin / 2),
                   abs(j_bin$p_reference - pf(W_bin / 2, 2, G_est - 1L, lower.tail = FALSE)))
  check("binary_joint_contrast_uses_F_2_G_minus_1",
    isTRUE(j_bin$valid) && j_bin$df1 == 2 && j_bin$df2 == G_est - 1 &&
      identical(j_bin$status, "cluster_F_reference") && F_bin_err < 1e-12, F_bin_err)

  # 3. Four-site subset: site-8 restriction applies only when cluster == site
  d4 <- d[as.character(d$Site) %in% as.character(1:4), , drop = FALSE]
  G4_est <- length(unique(d4$EstablishmentID))
  fit_ord_4_est <- fit_ordinal(d4, "Y", predictors, site = "Site", model_id = "syn_4site_est",
                               cluster = "EstablishmentID")
  fit_bin_4_est <- fit_binary(d4, "Z", predictors, site = "Site", model_id = "syn_4site_bin_est",
                              cluster = "EstablishmentID")
  fit_ord_4_site <- fit_ordinal(d4, "Y", predictors, site = "Site", model_id = "syn_4site_site",
                                cluster = "Site")
  cs_4_est <- contrast_summary(fit_ord_4_est, c(B_c = 1), "B_c")
  cs_4_site <- contrast_summary(fit_ord_4_site, c(B_c = 1), "B_c")
  check("four_sites_establishment_clustering_inference_valid",
    fit_ord_4_est$valid && fit_ord_4_est$inference_valid &&
      fit_bin_4_est$valid && fit_bin_4_est$inference_valid &&
      fit_ord_4_est$G == G4_est && fit_ord_4_est$diagnostics$n_sites == 4L &&
      isTRUE(cs_4_est$valid) && cs_4_est$df2 == G4_est - 1 &&
      identical(cs_4_est$status, "cluster_t_reference"))
  check("four_sites_site_clustering_inference_invalid",
    fit_ord_4_site$valid && !fit_ord_4_site$inference_valid &&
      identical(fit_ord_4_site$diagnostics$inference_status,
                "All eight sites are required for reference calculations.") &&
      !isTRUE(cs_4_site$valid) && is.na(cs_4_site$lower) && is.na(cs_4_site$p_reference))

  # 4. Invalid cluster arguments fail cleanly
  d_na_cl <- d; d_na_cl$EstablishmentID[1L] <- NA_character_
  d_one_cl <- d; d_one_cl$SingleCluster <- "101"
  check("missing_cluster_column_rejected",
    !fit_ordinal(d, "Y", predictors, cluster = "MissingCluster")$valid)
  check("na_in_cluster_column_rejected",
    !fit_ordinal(d_na_cl, "Y", predictors, cluster = "EstablishmentID")$valid)
  check("single_cluster_rejected",
    !fit_ordinal(d_one_cl, "Y", predictors, cluster = "SingleCluster")$valid)

  # 5. Synthetic read_cdc_linkage and write_input_descriptives tests
  fixture_dir <- if (is.null(output_dir)) {
    tempfile("linkage_fixtures_")
  } else {
    file.path(output_dir, "synthetic_linkage_fixtures")
  }
  dir.create(fixture_dir, recursive = TRUE, showWarnings = FALSE)

  ns <- 24L
  study <- data.frame(
    Observation = as.character(50000L + seq_len(ns)),
    Site = factor(as.character(rep(1:8, each = 3L)), levels = as.character(1:8)),
    Language = factor(rep(c("English", "Spanish"), length.out = ns), levels = c("English", "Spanish")),
    stringsAsFactors = FALSE
  )
  for (q in 1:28) study[[paste0("Q", q)]] <- ((seq_len(ns) + q - 2L) %% 5L) + 1L
  tenure <- c("Less than 1 year", "1-5 years", "6-10 years", "11-15 years", "Greater than 15 years")
  for (j in 1:9) study[[paste0("D", j)]] <- rep("unused", ns)
  study$D1 <- factor(rep(tenure, length.out = ns), levels = tenure)
  study$D5 <- factor(rep(rev(tenure), length.out = ns), levels = tenure)
  study$D2 <- factor(rep(c("false", "true"), length.out = ns), levels = c("false", "true"))
  raw_stub <- study
  for (q in paste0("Q", 1:28)) raw_stub[[q]] <- likert_labels[study[[q]]]
  attr(study, "raw_input") <- raw_stub

  # Build valid linkage with all codes 1..9 + blank and duplicate establishments (16 unique)
  est_suffix <- rep(c("01", "01", "02"), 8L)
  link_est <- paste0(as.character(study$Site), est_suffix)
  link_edu <- c("1", "2", "3", "4", "5", "6", "7", "8", "9", "",
                "1", "3", "4", "", "2", "3", "5", "6", "7", "8",
                "9", "3", "", "2")
  link_df <- data.frame(Observation = study$Observation, EstablishmentID = link_est,
                        Education = link_edu, stringsAsFactors = FALSE)
  perm <- sample.int(ns)
  link_shuffled <- link_df[perm, , drop = FALSE]
  valid_link_path <- file.path(fixture_dir, "valid_shuffled_linkage.csv")
  write.csv(link_shuffled, valid_link_path, row.names = FALSE, na = "")

  merged <- read_cdc_linkage(valid_link_path, study, expected_rows = ns,
                             expected_establishments = 16L, check_study_counts = TRUE)
  expected_edu_group <- c(
    "Less than high school", "Less than high school", "High school diploma or GED",
    "More than high school", "More than high school", "More than high school",
    "More than high school", "More than high school", "More than high school", NA_character_,
    "Less than high school", "High school diploma or GED", "More than high school", NA_character_,
    "Less than high school", "High school diploma or GED", "More than high school", "More than high school",
    "More than high school", "More than high school", "More than high school", "High school diploma or GED",
    NA_character_, "Less than high school"
  )
  check("linkage_preserves_row_order_and_raw_input_attribute",
    identical(merged$Observation, study$Observation) &&
      identical(merged$EstablishmentID, link_est) &&
      is.character(merged$EstablishmentID) &&
      is.character(merged$Education_code) &&
      identical(attr(merged, "raw_input"), raw_stub))
  check("linkage_maps_education_groups_and_blanks_accurately",
    is.factor(merged$Education_group) &&
      identical(levels(merged$Education_group),
                c("Less than high school", "High school diploma or GED", "More than high school")) &&
      identical(as.character(merged$Education_group), expected_edu_group) &&
      identical(which(is.na(merged$Education_code)), c(10L, 14L, 23L)))

  check("linkage_count_guard_rejects_wrong_row_or_est_count",
    rejects(read_cdc_linkage(valid_link_path, study, expected_rows = 579L,
                             expected_establishments = 16L, check_study_counts = TRUE), "row count") &&
      rejects(read_cdc_linkage(valid_link_path, study, expected_rows = ns,
                               expected_establishments = 331L, check_study_counts = TRUE), "EstablishmentID count"))

  write_bad_link <- function(df, fname) {
    p <- file.path(fixture_dir, fname)
    write.csv(df, p, row.names = FALSE, na = "")
    p
  }
  bad_header <- link_df; bad_header$Extra <- "x"
  check("linkage_rejects_wrong_header",
    rejects(read_cdc_linkage(write_bad_link(bad_header, "bad_header.csv"), study, check_study_counts = FALSE),
            "header"))
  missing_obs <- link_df[-1L, , drop = FALSE]
  check("linkage_rejects_missing_observation",
    rejects(read_cdc_linkage(write_bad_link(missing_obs, "missing_obs.csv"), study, check_study_counts = FALSE),
            "1-to-1"))
  swapped_obs <- link_df; swapped_obs$Observation[1L] <- "999999"
  check("linkage_rejects_unmatched_observation",
    rejects(read_cdc_linkage(write_bad_link(swapped_obs, "swapped_obs.csv"), study, check_study_counts = FALSE),
            "1-to-1"))
  dup_obs <- link_df; dup_obs$Observation[2L] <- dup_obs$Observation[1L]
  check("linkage_rejects_duplicate_observation",
    rejects(read_cdc_linkage(write_bad_link(dup_obs, "dup_obs.csv"), study, check_study_counts = FALSE),
            "unique"))
  miss_est <- link_df; miss_est$EstablishmentID[1L] <- ""
  check("linkage_rejects_missing_establishment_id",
    rejects(read_cdc_linkage(write_bad_link(miss_est, "miss_est.csv"), study, check_study_counts = FALSE),
            "EstablishmentID"))
  wrong_site_est <- link_df; wrong_site_est$EstablishmentID[1L] <- "201"
  check("linkage_rejects_establishment_site_mismatch",
    rejects(read_cdc_linkage(write_bad_link(wrong_site_est, "wrong_site_est.csv"), study, check_study_counts = FALSE),
            "first digit"))
  short_est <- link_df; short_est$EstablishmentID[1L] <- "11"
  long_est <- link_df; long_est$EstablishmentID[1L] <- "1001"
  alpha_est <- link_df; alpha_est$EstablishmentID[1L] <- "1A1"
  check("linkage_rejects_malformed_establishment_id",
    rejects(read_cdc_linkage(write_bad_link(short_est, "short_est.csv"), study, check_study_counts = FALSE), "three-digit") &&
      rejects(read_cdc_linkage(write_bad_link(long_est, "long_est.csv"), study, check_study_counts = FALSE), "three-digit") &&
      rejects(read_cdc_linkage(write_bad_link(alpha_est, "alpha_est.csv"), study, check_study_counts = FALSE), "three-digit"))
  edu_10 <- link_df; edu_10$Education[1L] <- "10"
  edu_abc <- link_df; edu_abc$Education[1L] <- "abc"
  edu_na <- link_df; edu_na$Education[1L] <- "NA"
  check("linkage_rejects_unknown_education_codes",
    rejects(read_cdc_linkage(write_bad_link(edu_10, "edu_10.csv"), study, check_study_counts = FALSE), "Education") &&
      rejects(read_cdc_linkage(write_bad_link(edu_abc, "edu_abc.csv"), study, check_study_counts = FALSE), "Education") &&
      rejects(read_cdc_linkage(write_bad_link(edu_na, "edu_na.csv"), study, check_study_counts = FALSE), "Education"))

  # Verify aggregate-only descriptives for linked and backward compatibility for unlinked data
  linked_desc_dir <- file.path(fixture_dir, "descriptives_linked")
  unlinked_desc_dir <- file.path(fixture_dir, "descriptives_unlinked")
  dir.create(linked_desc_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(unlinked_desc_dir, recursive = TRUE, showWarnings = FALSE)
  write_input_descriptives(merged, linked_desc_dir, valid_link_path)
  write_input_descriptives(study, unlinked_desc_dir, valid_link_path)

  manifest_linked <- read.csv(file.path(linked_desc_dir, "input_manifest.csv"), stringsAsFactors = FALSE)
  miss_linked <- read.csv(file.path(linked_desc_dir, "missingness_overall_by_site.csv"), stringsAsFactors = FALSE)
  flow_linked <- read.csv(file.path(linked_desc_dir, "participant_flow.csv"), stringsAsFactors = FALSE)
  flow_unlinked <- read.csv(file.path(unlinked_desc_dir, "participant_flow.csv"), stringsAsFactors = FALSE)
  cluster_text <- paste(readLines(file.path(linked_desc_dir, "cluster_summary.csv")), collapse = "\n")
  edu_text <- paste(readLines(file.path(linked_desc_dir, "education_summary.csv")), collapse = "\n")
  cluster_tbl <- read.csv(file.path(linked_desc_dir, "cluster_summary.csv"), stringsAsFactors = FALSE)
  edu_tbl <- read.csv(file.path(linked_desc_dir, "education_summary.csv"), stringsAsFactors = FALSE)

  no_ids_leaked <- !any(vapply(unique(merged$EstablishmentID), function(id) grepl(id, cluster_text, fixed = TRUE), logical(1))) &&
    !any(vapply(merged$Observation, function(id) grepl(id, cluster_text, fixed = TRUE), logical(1))) &&
    !any(vapply(merged$Observation, function(id) grepl(id, edu_text, fixed = TRUE), logical(1)))
  check("linked_descriptives_aggregate_only_and_include_education",
    identical(manifest_linked$management_direction,
              "as stored; matches Kramer et al. (2023, Table 2) reverse-coded summaries") &&
      "Education_group" %in% miss_linked$variable &&
      flow_linked$n[flow_linked$outcome == 6 & flow_linked$population == "worker_covariates_complete"] == ns - 3L &&
      flow_unlinked$n[flow_unlinked$outcome == 6 & flow_unlinked$population == "worker_covariates_complete"] == ns &&
      cluster_tbl$restaurants[cluster_tbl$section == "site_summary" & cluster_tbl$site == "all"] == 16L &&
      sum(edu_tbl$n[edu_tbl$population == "all"]) == ns &&
      no_ids_leaked)
  check("unlinked_descriptives_remain_backward_compatible",
    !file.exists(file.path(unlinked_desc_dir, "cluster_summary.csv")) &&
      !file.exists(file.path(unlinked_desc_dir, "education_summary.csv")))

  out <- do.call(rbind, results)
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    write.csv(out, file.path(output_dir, "restaurant_clustering_tests.csv"), row.names = FALSE)
  }
  if (any(!out$passed)) stop("Restaurant clustering verification failed: ",
                             paste(out$test[!out$passed], collapse = ", "))
  out
}
