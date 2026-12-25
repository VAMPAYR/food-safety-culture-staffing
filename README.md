# Staffing coverage and perceived coworker food safety practices

This repository contains R code, aggregate results, and figures for a secondary analysis of the EHS-Net food-worker survey described by Kramer et al. (2023). The analysis evaluates whether busy-period and absence coverage contribute information about perceived sick-worker exclusion and handwashing after adjustment for four culture scores and jurisdiction.

The publication manuscript and private research documents are maintained separately. Public survey records are obtained directly from CDC and are excluded from Git. Primary restaurant-clustered results and the three-level education grouping in worker-adjusted sensitivity models require an additional CDC-supplied linkage file containing de-identified restaurant identifiers (`EstablishmentID`) and unaggregated education codes; that linkage file is absent from this public release and must be requested directly from CDC. Jurisdiction-clustered sensitivity analyses execute from the public CDC file alone.

## Contents

- `R/`: input checks, score derivation, ordinal and binary models, clustered inference (restaurant and jurisdiction), missing-data sensitivity, diagnostics, respondent-role sensitivity (`R/run_role_sensitivity.R`), reviewer-requested sensitivity and reliability audits (`R/run_reviewer_sensitivities.R`), synthetic restaurant-clustering tests (`R/test_restaurant_clustering.R`), and real-data regression checks (`R/test_restaurant_regression.R`).
- `results/complete_case/`: primary restaurant-clustered complete-case aggregate outputs across 317 observed restaurants (`n = 539` for Q6 and `n = 541` for Q4; worker-adjusted models with three-level CDC education span 290 restaurants with `n = 469` for Q6 and `n = 470` for Q4), alongside the retained eight-jurisdiction CV3 jackknife table (`cluster_jackknife_staffing.csv`).
- `results/complete_case_jurisdiction/`: eight-jurisdiction sensitivity aggregate outputs generated from the public file alone (`main_staffing_estimates.csv`, `main_joint_reference_tests.csv`, `secondary_holm_reference.csv`, `sensitivity_staffing_estimates.csv`, `cluster_jackknife_staffing.csv`, `site_deletion_point_estimates.csv`, `site_deletion_ranges.csv`).
- `results/role_sensitivity/`: aggregate post hoc management-exclusion sensitivity counts and staffing estimates (`n = 487` for Q6 and `n = 489` for Q4), storing primary restaurant-clustered outputs (`role_sensitivity_*.csv`, 293 restaurants) and eight-jurisdiction sensitivity outputs (`jurisdiction_role_sensitivity_*.csv`).
- `results/reviewer_sensitivities/`: aggregate Employee Commitment internal consistency (`Q1-Q4` and `Q1-Q3`), restaurant cluster-size distribution (331 restaurants with 187 singletons overall, and 317 restaurants with 186 singletons in both complete-case samples), Q4 models omitting modified Employee Commitment (`n = 541` same-sample and `n = 543` available-case), hierarchical restaurant random-intercept cumulative-link mixed models (`ordinal::clmm`, `nAGQ = 10`, stability verified across `nAGQ = 5, 10, 20`), and software versions.
- `results/imputation/mi_estimates.csv`: point estimates from both 50-chain imputation runs.
- `results/extensions/`: aggregate summaries of eight-jurisdiction joint covariance, ordinal-model sensitivity, and enriched missing-data analyses.
- `figures/`: publication figures and the aggregate rows used to draw them (`figure1_staffing.png` plots the primary restaurant-clustered 95% confidence intervals).
- `METHODS.md`: coding, estimation, clustering, diagnostics, and reporting choices needed to understand the code.
- `EXTENSIONS.md`: commands, diagnostic review, and output definitions for the three post-results extensions.
- `scripts/fetch_data.py`: verified public-data download, with no changes to parsed cell values.
- `verification/`: package checks (144 synthetic checks across four suites in `synthetic_checks.csv` and `synthetic_suite_status.csv`) and source provenance.

## Input

### Public CDC survey file

Data title: *Development of an Empirically Derived Measure of Food Safety Culture in Restaurants*.

Provider: Centers for Disease Control and Prevention. Dataset identifier: `37nu-tuw8`.

Catalog: https://catalog.data.gov/dataset/development-of-an-empirically-derived-measure-of-food-safety-culture-in-restaurants

CSV: https://data.cdc.gov/api/views/37nu-tuw8/rows.csv?accessType=DOWNLOAD

The analyzed public file contains 579 records and 40 columns. Its SHA-256 is `2DFCE56408F4411C01426556C250DBD932790CFD24293B278E63F32A8323EDED`. The live CDC download was checked on November 11, 2026: all parsed cells and row order matched the analyzed file. CSV quoting differed. The downloader normalizes only serialization and requires the exact analyzed checksum. A later content change causes it to stop.

```powershell
python scripts/fetch_data.py
```

### CDC-supplied restaurant identifier and unaggregated education codes

Restaurant-clustered primary results require the CDC-supplied de-identified restaurant identifier (`EstablishmentID`), which is excluded from the public release. Researchers wishing to reproduce the restaurant-clustered runs directly must request the establishment identifier and unaggregated education codes from CDC and create a local CSV under `input/` (for example, `input/cdc_linkage.csv`, which is excluded by `.gitignore`). The linkage CSV must use the exact header `Observation,EstablishmentID,Education` across all 579 rows, matching `input/data.csv` one-to-one on `Observation`, with nonmissing three-digit `EstablishmentID` codes whose first digit matches `Site`, and unaggregated numeric `Education` codes 1 through 9 (empty strings for missing values).

The three-level education grouping in the worker-adjusted sensitivity models also requires the CDC-supplied education codes. Public `D8` labels merge high school graduates into "Less than high school graduate", so the three education categories (less than high school, high school diploma or GED, and more than high school) cannot be rebuilt from the public CSV alone.

Jurisdiction-clustered sensitivity analyses run from `input/data.csv` alone using the default `--cluster Site` option and require no linkage file.

## Software and execution

The analysis used Windows, R 4.5.1, MASS 7.3-65, and parallel 4.5.1. The ordinal-model extension and the hierarchical `clmm` sensitivity in `R/run_reviewer_sensitivities.R` also require `ordinal` 2025.12.29. Install `ordinal` before running those checks. Each run records its actual package versions. The data downloader uses Python 3's standard library. Appendix Figure A1 uses Python 3 and Matplotlib; the saved figure used Matplotlib 3.10.5. Provenance helpers use native Windows PowerShell, .NET, or `certutil` for SHA-256.

Run from the repository root. Put `Rscript` on PATH or replace it with the full path to your Rscript executable. All commands use fresh output directories and refuse to overwrite earlier runs.

### Public-only execution (jurisdiction-clustered sensitivity and imputation)

```powershell
$env:LC_ALL = 'C'
$env:LANG = 'C'
Rscript R/run_validation.R --output-dir verification/local_validation
Rscript R/test_input_integration.R --input input/data.csv --output-dir verification/local_input
Rscript R/run_analysis.R --stage cc --run-name local_cc_site
Rscript R/run_role_sensitivity.R --run-name local_role_site --cluster Site
Rscript R/run_analysis.R --stage mi --run-name local_mi
Rscript R/inspect_imputation.R --run-dir outputs/local_mi
```

The imputation stage stops after generating both seed runs. Inspect every chain's status, iterations, means and variances over iterations, distributions by jurisdiction, donor reuse, and correlations. Write the diagnostic findings and acceptance rationale in a local Markdown file. The acceptance script checks data preservation and structure; it does not decide whether the chains have mixed adequately.

After that diagnostic inspection, record acceptance and resume:

```powershell
Rscript R/record_mi_diagnostic_acceptance.R outputs/local_mi local_review.md "Reviewer name"
Rscript R/run_analysis.R --stage mi --resume-mi outputs/local_mi --mi-review outputs/local_mi/review_m50_iter50.rds --mi-m 50 --mi-iterations 50
```

Persistent drift requires extending all chains to 100 and then 200 iterations. Excessive Monte Carlo variation requires extending both seed runs to 100 and then 200 chains. See `METHODS.md` and the runner's header for extension decisions. Preserve checkpoints and supply both current counts explicitly. Do not pool a selected subset of successful fits. Generated files include source hashes, software versions, full model objects, diagnostics, and numerical failures.

### CDC-linked execution (restaurant-clustered primary analysis)

After obtaining the CDC identifier and education codes and saving `input/cdc_linkage.csv` locally, run the regression verification against `outputs/local_cc_site`, the restaurant-clustered complete-case analysis, the restaurant-clustered role sensitivity, the reviewer-requested sensitivities, and figure regeneration in order:

```powershell
$env:LC_ALL = 'C'
$env:LANG = 'C'
Rscript R/test_restaurant_regression.R --data input/data.csv --linkage input/cdc_linkage.csv --reference-run outputs/local_cc_site --output-dir verification/local_restaurant_regression
Rscript R/run_analysis.R --stage cc --data input/data.csv --linkage input/cdc_linkage.csv --cluster EstablishmentID --run-name local_cc_restaurant
Rscript R/run_role_sensitivity.R --run-name local_role_restaurant --data input/data.csv --linkage input/cdc_linkage.csv --cluster EstablishmentID
Rscript R/run_reviewer_sensitivities.R --data input/data.csv --linkage input/cdc_linkage.csv --outdir outputs/local_reviewer_sensitivities
Rscript R/make_publication_figures.R --input-dir outputs/local_cc_restaurant --output-dir outputs/local_figures
```

Generate the two figures directly from the published aggregate results in `results/complete_case/`:

```powershell
Rscript R/make_publication_figures.R
```

The figure script checks reported sample sizes, expected categories, exponentiated estimate consistency, and horizontal axis bounds before drawing PNG and PDF outputs.

## Post-results extensions

Three additions examine eight-jurisdiction joint staffing covariance, selected ordinal-model restrictions, and missing-predictor assumptions. They were developed after inspection of earlier results and preserve the original questions and analyses.

The joint-covariance extension reuses saved jurisdiction-clustered fits. Reproduce `outputs/local_cc_site` first, then run the extension checks and the combined covariance/ordinal runner:

```powershell
Rscript R/run_priority123_validation.R --output-dir verification/local_extensions
Rscript R/run_priority12.R --data input/data.csv --source-run outputs/local_cc_site --output-dir outputs/local_priority12
```

The enriched imputation has five scenarios and a separate diagnostic-review gate before outcome fitting. Follow [EXTENSIONS.md](EXTENSIONS.md) for generation, scenario-specific review, fitting, and continuation commands. Its coefficient summaries are point estimates. They have no pooled sampling intervals or hypothesis tests.

Generate Appendix Figure A1 from the published aggregate covariance summaries:

```powershell
python scripts/make_priority123_figures.py --input-dir results/extensions/joint --output-dir outputs/local_figure_A1
```

The script checks all 32 jurisdiction contributions before drawing the PNG and PDF. Its supplied directory arguments make the public command independent of the original analysis directory.

Saved fits, linkage files, and imputation checkpoints stay local and remain excluded from Git. The published package contains aggregate summaries and computational checks. It does not require unpublished research documents.

[Extension-package verification](verification/extension_package_checks.md) records the 216 extension/baseline checks, 39 numerical-retry checks, final fit counts, figure reproduction, and release-boundary audit.

## Interpretation

The outcomes concern workers' perceptions of coworker practices. Q12 covers any employee absence. Direct replication of Kramer et al. (2023, Table 2) from `input/data.csv` matches published values for all 28 questionnaire items, yielding a Management Commitment domain mean of 3.94 (Q13: 3.89, Q15: 3.67, Q17: 4.22). Stored values reflect reverse-coded management items, so higher values indicate stronger management commitment.

Primary inference clusters worker scores across observed restaurants (`G = 317` in main complete-case models) while keeping seven jurisdiction fixed effects. Eight-jurisdiction clustered intervals, cluster-jackknife intervals, and jurisdiction variance shares serve as a broader jurisdiction-level sensitivity check whose nominal coverage is approximate with eight clusters.

The two staffing associations are tested jointly, and the Q6 absence-minus-busy comparison directly uses their covariance. The Q4 outcome is excluded from its own employee predictor score. The missing-data analysis reports point estimates without pooled sampling intervals or tests. One Q4 binary diagnostic (`q4_threshold_1`) remains unavailable because of separation and ill-conditioned information. No favorable replacement was substituted.

The questions were developed after earlier exploratory exposure to staffing associations. They are not prospectively registered confirmatory hypotheses. No causal or out-of-sample prediction claim is made.

## Source

Kramer A, Hoover ER, Hedeen N, et al. Development of an empirically derived measure of food safety culture in restaurants. *Journal of Food Protection*. 2023;86:100043. https://doi.org/10.1016/j.jfp.2023.100043

The dataset is distributed by CDC under its own terms. This repository does not assign a new license to the CDC data or redistribute methodological books and articles. A software license has not yet been selected.
