# Interaction and Minimax Rates in Differentially Private Vertical Federated Linear Regression

**Arnab Auddy, T. Tony Cai, and Abhinav Chakraborty**

This repository contains the code for the simulation study (Section 6 and Appendix E) and the NHANES blood-pressure application (Section 7 and Appendix F). In both studies, Server 1 holds the response and covariates `(Y, X)`, and Server 2 holds covariates `Z` for the same individuals. The experiments examine how estimation accuracy depends on whether the servers can respond to each other's messages, which server speaks first, and the privacy budget at each server.

Figure 1 illustrates the protocols and Table 1 gives the analytical speaking-order rule. The guide below covers the numerical results. The scripts generate the data summaries and figures locally. [Repository revision 742bb7e](https://github.com/arnab-auddy/vfl-lin-reg/tree/742bb7e6ea7e1998c8bcee5a82b3924b8bd5adb3)

## Setup and a quick check

Start in the repository root, the directory containing [simulations/](simulations/) and [nhanes/](nhanes/). The simulations use R. The NHANES analysis uses Python to prepare the data and R to fit the private estimators. The cohort, OLS benchmarks, and short runs below were checked with Python 3.11 and R 4.5.0.

```sh
Rscript -e "install.packages(c('tidyverse', 'jsonlite'), repos='https://cloud.r-project.org')"
Rscript nhanes/06_test_dp_mvp.R
```

The test uses generated data and prints `All DP MVP algorithm tests passed.` It checks Gaussian noise calibration and the fitting routines, including the one-sided privacy settings. The one-step simulation estimator also uses the recommended R package `MASS` if a moment matrix is singular. The NHANES plots use R's Cairo PNG device.

For NHANES, the following packages work with **Python 3.11**. The pinned versions of NumPy and pandas produce numeric 0/1 indicator columns that the R scripts can read directly. The last three packages are used for exploratory plots and ordinary least squares (OLS).

```sh
python -m pip install "numpy==1.26.4" "pandas==1.5.3" matplotlib scikit-learn statsmodels
```

## Simulation study

Run simulation scripts with **`simulations/` as the working directory**. They load the estimator files by relative path. In Section 6, each Gaussian covariate block has identity covariance, corresponding coordinates across blocks have correlation 0.25, and the regression noise is standard normal. Each server uses $\delta=10^{-5}$. Scaled MSE is mean squared coefficient error divided by the squared norm of the true coefficient vector. Each block of coefficients has unit norm, so the divisor is 2 and the zero estimator has scaled error 1. Heatmap cells report the mean and Monte Carlo standard error over 50 replications.

| Manuscript result | Script | What to run or inspect |
| --- | --- | --- |
| Figure 2. Equal budgets and sample size | [all-methods-plotter.R](simulations/all-methods-plotter.R) | The default is panel (a), with `dX = dZ = 20`, two sample sizes (20,000 and 40,000), and five budgets (0.5, 1, 2, 4, 8). The script creates the plot object `p_est`. See below for panel (b). |
| Figure 3. Dimension dependence | [all-methods-vs-d.R](simulations/all-methods-vs-d.R) | Sweeps `d = 2, 4, 8, 16, 32` at both sample sizes. The default writes `mse_vs_d_eps2.pdf`, replicate-level errors and a summary CSV. For the second panel, set `eps <- 4` and give the plot and data files distinct names before rerunning. |
| Figure 4. Speaking order selected by Table 1 | [heatmaps-all.R](simulations/heatmaps-all.R), then [compare_speaking_order_rule.R](simulations/compare_speaking_order_rule.R) | Produces `speaking_order_comparison/heatmap_rule_selected_scaled_MSE.pdf`. The accompanying `rule_vs_best_summary.csv` gives the comparisons with the empirical minimum quoted in Section 6. |
| Figures S.1–S.4. Empirical minimum and individual speaking orders | [heatmaps-all.R](simulations/heatmaps-all.R) | In `heatmap_results/`, the four plots are `heatmap_best_method.pdf`, `heatmap_int-alt.pdf`, `heatmap_asym1.pdf`, and `heatmap_asym2.pdf`, respectively. The empirical minimum selects the method *after* averaging its 50 replications at each budget pair. |
| Figure S.5. Directional updates and the one-step moment estimator | [non-int-comp.R](simulations/non-int-comp.R) | Both panels have `dX = dZ = 12`. The default creates panel (b) in `p_est` at budgets 2 and 4. For panel (a), use sample sizes 20,000 and 40,000, budgets 0.5, 1, 2, 4, 8, and `plot_mse_vs_eps_multi_n(results_multi_n3)` with colours keyed to sample size. Export each plot with `ggplot2::ggsave()`. |
| Figure S.6. Iteration count and step size | [eta_T_heatmaps.R](simulations/eta_T_heatmaps.R) | Writes `eta_T_results/eta_T_all_methods.pdf` and `eta_T_mean_SE_scaled_MSE.csv` in the same directory. See the settings below before comparing with Appendix E.4. |

To generate the three-method simulation grid once and use it for both Figure 4 and Figures S.1–S.4, run the following from the repository root. If the replicate file already exists, only the last command is needed for Figure 4.

```sh
cd simulations
Rscript heatmaps-all.R
Rscript -e "results_file <- 'heatmap_results/all_replications.rds'; source('compare_speaking_order_rule.R')"
```

The three labels identify [alternating order, int-alt](simulations/interact-symm-split.R), [Server 1 first, asym1](simulations/interact-asymm-server1-first.R), and [Server 2 first, asym2](simulations/interact-asymm-server2-first.R). The non-interactive comparisons use [directional gradient updates](simulations/non-int-gd-split.R) and [one-step moment inversion](simulations/non-int-one-step.R).

### Exporting Figure 2

In an R session in `simulations/`, the default grid produces panel (a).

```r
set.seed(1)
source("all-methods-plotter.R")
ggplot2::ggsave("mse_vs_eps_1129.png", p_est, width = 7, height = 5, dpi = 300)
```

For panel (b), change the driver's two grid assignments to `n_grid_fixed <- as.integer(20000 * 2^seq(0, 2, by = 0.5))` and `eps_grid_fixed <- c(1, 4)`, then run the following. In both Figure 2 and Figure 3, setting a seed before sourcing fixes the initial coefficient draw for a new run. The original coefficient draws are absent from this revision.

```r
set.seed(1)
source("all-methods-plotter.R")
p_n <- plot_mse_vs_n_multi_eps(results_multi_n3) +
  ggplot2::scale_colour_manual(values = c("1" = "#7B2CBF", "4" = "#2A9D8F"))
ggplot2::ggsave("mse_vs_n_1129.png", p_n, width = 7, height = 5, dpi = 300)
```

### Settings that differ from the manuscript

- **Clipping in Figures 2 and 3.** The alternating fit uses `R0 = 1.5` in both drivers. Figure 3 also uses `R0 = R1 = 1.2` for the non-interactive fit. Appendix E.1 specifies 1.3. For the pooled curve in Figure 2, [cent-pvt-reg.R](simulations/cent-pvt-reg.R) reuses the full sample and clips the residual at 2 before multiplying by the covariates. Individual gradients can then be unbounded under the Gaussian design. Appendix E.1 calibrates noise for disjoint blocks with each participant's gradient clipped in Euclidean norm at 1.3.
- **Figure 4 and Figures S.1–S.4.** The grid uses 20,000 observations, dimension pairs `(30,30)`, `(58,2)`, and `(2,58)`, and budgets `0.25, 0.5, 1, 2, 4` at each server. The driver uses 8 alternating iterations except when `eps1 >= 2` and `eps2 >= 4`, where it uses 10. Section 6 specifies 10 throughout. The fixed-order fits use 5 and 3 iterations, respectively. In the Server 1 first fit, the responding $Z$-gradient clip `Rz_x_y` defaults to a budget-dependent value. Appendix E.1 specifies 1.3 for this clip.
- **Figure S.6.** Appendix E.4 specifies `dX = dZ = 20`, correlation 0.25 for each corresponding coordinate pair, and common datasets across tuning choices. The checked-in driver uses dimensions 30, correlates only the last corresponding pair, and draws new datasets for each tuning cell. Its clipping constants also differ from Appendix E.1. Its default output therefore represents a different sensitivity experiment.

## NHANES blood-pressure application

The outcome is each participant's mean of up to three systolic blood-pressure readings. The MEC server holds the outcome and eight examination and laboratory predictors. The Interview server holds 20 encoded predictors. In the R output, `epsilon_yx` is the MEC budget and `epsilon_z` is the Interview budget. The Python exploratory output labels the parties by collection order, with `server1_interview` and `server2_mec`. The source data are the public [CDC NHANES 2017–March 2020 pre-pandemic files](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?Cycle=2017-2020).

From the **repository root**, download the 11 component files, construct the cohort, and run the OLS benchmark.

```sh
python nhanes/01_download_data.py
python nhanes/02_build_dataset.py
python nhanes/03_eda.py
Rscript nhanes/05_run_dp_mvp.R --smoke
```

The downloader writes to `data/raw/`. The build script joins by participant ID (`SEQN`) and writes to `data/processed/`, where the following values can be checked before running the full grid.

| Check | Expected value |
| --- | --- |
| Analytic cohort and split (`dataset_summary.json`, seed 42) | 7,572 adults aged 20 or older with a valid reading, after excluding recorded pregnancies. Training 4,543, validation 1,514, test 1,515. |
| Nonprivate held-out OLS $R^2$ (`eda_results.json`) | 0.090685 using the MEC predictors and 0.234543 using both blocks. |

**Figure 5.** Run the following from the repository root. The first command writes `results/dp_mvp/configuration_medium_rdp_expanded.json`. The second fits the full budget grid. The third combines the diagonal of that grid with two separately tuned one-sided paths. The full search uses 50 final runs per budget setting.

```sh
Rscript nhanes/05_run_dp_mvp.R --medium --rdp --expanded
Rscript nhanes/09_run_asymmetric_paper_schedule.R
Rscript nhanes/09_run_asymmetric_paper_schedule.R --profiles
```

| Result | Output |
| --- | --- |
| Figure 5(a). Mean held-out $R^2$ | `figures/dp_mvp_asymmetric_r2_heatmap.png` and `results/dp_mvp/asymmetric_final_summary.csv` |
| Figure 5(b). Squared coefficient discrepancy relative to training OLS, divided by the squared norm of the OLS coefficients | `figures/dp_mvp_relative_beta_error_profiles.png` and `results/dp_mvp/coefficient_error_profiles.csv`. The error bars are the 10th and 90th percentiles. Run `Rscript nhanes/10_plot_coefficient_error_profiles.R` to redraw the plot from the CSV. |

The reported privacy budgets apply to fitting with preprocessing and tuning choices fixed. The public-data benchmark uses nonprivate preprocessing and validation to select those choices.

**Table 2 and the fixed-tuning comparison in Section 7.** Table 2 compares interactive, non-interactive, and MEC-only fits at five budget pairs. The final paragraph of Section 7 holds tuning fixed and removes noise at one server at a time. This revision omits the drivers for those two analyses. The `--profiles` command above produces the separately tuned comparison in Figure 5(b).

The fitting routines are in [04_dp_mvp_algorithms.R](nhanes/04_dp_mvp_algorithms.R). For the additional equal-budget diagnostics, run [07_tune_dp_clipping.R](nhanes/07_tune_dp_clipping.R) after the medium run, followed by [08_run_paper_schedule_dp.R](nhanes/08_run_paper_schedule_dp.R).
