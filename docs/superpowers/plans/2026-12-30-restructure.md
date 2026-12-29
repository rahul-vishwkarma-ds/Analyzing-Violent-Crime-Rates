# Restructure Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Turn the repository into the R package `crimebayes` with the structure of the sun sail project, with corrected and
newly fitted models as the main result and the original project in `archive/`.

**Architecture:** Raw files -> tables (`data.R`) -> settings to brms formula and priors (`models.R`) -> fit and records
(`fitting.R`, `experiments.R`) -> leave-one-out scores (`scores.R`). Thin scripts around it, two plans with one folder per
run. Fits run on the university cluster; git holds only the small records.

**Tech Stack:** R 4.3.3, brms 2.24.1, rstan, loo, posterior, mgcv, caret, yaml, jsonlite, ggplot2, maps, knitr, testthat,
pkgload, renv; pdflatex; SLURM.

**Spec:** `docs/superpowers/specs/2026-12-30-restructure-design.md`

## Global Constraints

- Only branch `restructure`; `main` stays as it is. Push only `restructure`, first time in Task 7.
- **Nothing of the owner's thesis is touched**: on the cluster only `~/nobackup/Analyzing-Violent-Crime-Rates` is written, no
  `rsync --delete`, no conda, no `~/venvs`, only this project's own job ids are cancelled.
- No user name, host or key path of the cluster in tracked files; they come from `.env` (ignored).
- Package versions: Posit Package Manager snapshot 2026-12-29, fixed in `renv.lock`.
- Exact settings, priors, run names and planned comparisons: the tables in the spec. Seed 42.
- Priors change only in Task 7, before the first fit to data, and only with a note in the plan file.
- Conventions of `../Surrogate-Modeling`: header comment with usage in every file, lines up to 110 characters, plain English.
- Every number in README and reports comes from a committed record. Default tests under a minute.

## Review Focus

- A processed table made with other data settings exists: stop, do not reuse it (Task 2; this was the bug of the cache).
- brms ignores a prior that the settings name: stop before sampling (Task 3).
- A cluster job is killed halfway: the folder counts as not finished and the step can be repeated (Task 4).
- A run did not converge or has many high Pareto k: every comparison with it carries the mark (Task 5).
- A fresh clone has no `fit.rds`: `evaluate.R` says that fits are not in git and names the command to make one (Task 6).

---

### Task 1: Archive, package, settings

**Files:** move to `archive/course_2025/` (the untracked scripts, `models/`, `ImagesForPresentation/`, `Report_31.pdf`,
`manuscript/`) and `archive/rerun_2026/` (`R/`, `scripts/`, `output/figures/`, `output/models/*.txt`, `data/processed_data/`);
`archive/README_original.md`, `archive/counties.txt`, `archive/dataset_description.md`. Create `DESCRIPTION`, `NAMESPACE`,
`.Rbuildignore`, `.gitignore`, `renv.lock`, `R/config.R`, `configs/{paths,data,model,sampling,evaluation}.yaml`,
`tests/testthat/test-config.R`. Raw files: `data/raw_data/` -> `data/raw/`.

**Produces:** `project_root()` (folder with `DESCRIPTION`, searched upwards); `read_settings(section, changes = list(), path = NULL)
-> crime_settings`; `write_settings(settings, path)`; `parse_changes(c("KEY=VALUE")) -> list`.

- [ ] `cmp` the five raw files in `data/` with `data/raw_data/`; delete the copies only if all are identical
- [ ] `git mv` and `git add` the archive; commit alone, so that git shows pure renames
- [ ] Tests: YAML round trip; unknown and missing keys stop and are named; `parse_changes("iter=500")$iter == 500`; a changed value
  does not change the file; assigning to a `crime_settings` object stops
- [ ] Settings, defaults = corrected US model:
  - `model`: `data` us/california, `predictors` five/ten/filtered, `coordinates` corrected/original, `response`
    beta/zero_one_inflated_beta, `precision` constant/by_predictors, `state_effects`, `location` none/splines/gaussian_process,
    `spline_knots` 10, `prior_intercept`, `prior_b`, `prior_phi`, `prior_b_dpar`, `prior_sd_state`, `prior_sds`, `prior_sdgp`,
    `prior_lscale`, `lscale_prior_level` parameter/class
  - `sampling`: `chains` 4, `iter` 4000, `warmup` 2000, `adapt_delta` 0.95, `max_treedepth` 10, `seed` 42
  - `evaluation`: `rhat_max` 1.01, `ess_min` 400, `pareto_k_max` 0.7, `max_refits` 20, `folds` 10, `interval` 0.95
- [ ] Library with `renv` (`renv::init(bare = TRUE)`, snapshot of the packages above); `testthat` passes; commit

### Task 2: Data and predictors

**Files:** `R/{data,predictors}.R`, `scripts/prepare_data.R`, `data/raw/{coordinate_corrections.csv,README.md}`,
`tests/testthat/{test-data,test-predictors}.R`, `tests/testthat/reference/census_points.csv`.

**Produces:** `prepare_data(settings) -> list(us, california, info)`; `load_data("us" | "california") -> data.frame` with `rate` (as
published), `state`, `community`, predictors, and for California `latitude`, `longitude`, `east`, `north` (100 km),
`latitude_original_scaled`, `longitude_original_scaled`; `clamp_rate(rate, eps = 1e-6)`; `rank_predictors(us)`;
`filter_correlated(us, cutoff = 0.7)`; `predictor_set(us, "five" | "ten" | "filtered") -> character`.

- [ ] `coordinate_corrections.csv`: `community, latitude, longitude, reason, source`; the six wrong ones from `INTPTLAT`/`INTPTLONG` of
  the Census file `2020_gaz_place_06.txt`, the six missing ones as in `archive/course_2025/spatial_prep.R`
- [ ] Positions: `east = (longitude + 119.5) * 111.32 * cos(37 deg) / 100`, `north = (latitude - 37) * 110.57 / 100`
- [ ] Tests, data: 1,994 rows, 46 states, 10 zeros, 44 ones; `clamp_rate(rate)` equals `ViolentCrimesPerPop` of the archived table;
  California has 278 rows, 9 ones, no missing value; every corrected position within 20 km of its Census point except
  SanFrancisco; the original positions fail this for exactly the six named communities; the scaled original axes equal the
  archived ones (1e-12)
- [ ] Tests, predictors: the ten names in the order of `features_list.rds`; the filtered set has no pair above 0.7; the target is not
  part of the correlation matrix
- [ ] Test, review focus: `load_data()` stops if `preparation_info.json` does not match `configs/data.yaml` or the raw files' MD5 sums
- [ ] Implement; run `prepare_data.R`; tests pass; commit

### Task 3: Models

**Files:** `R/models.R`, `scripts/extract_references.R` (used once, then in `archive/`), `tests/testthat/test-models.R`,
`tests/testthat/reference/<saved model>.{rds,txt}`.

**Produces:** `model_spec(settings) -> crime_model` with `formula`, `family`, `priors`, `data`; `stan_priors(spec) -> character` (the `lprior`
lines of the Stan code); `check_priors(spec)`.

- [ ] Extract from the six saved fits the `lprior` lines and `brms::standata()`, as reference files; check that they are readable
  without the `.rds` files of `output/models/`
- [ ] Tests, report's settings: same `lprior` lines and same Stan data (`Y`, `X`, `Xs`, `Zs_*`, `Xgp_1`, `J_1`, `Z_1_*`) as the reference,
  for all six; for the zero-one-inflated model `Y` is the published rate, everything else is equal
- [ ] Tests, corrected settings: each prior of the spec's table appears in the Stan code; the length scale has
  `inv_gamma(1.256, 0.258)`; `gp(east, north, scale = FALSE)`; `spline_knots = 10` gives 9 columns per direction; all three
  California models share the priors for intercept, coefficients and precision
- [ ] Test, review focus: `check_priors()` stops and names the prior if a class-level `exponential(2)` is given for the length scale
  with `lscale_prior_level = "parameter"`
- [ ] Implement; tests pass; commit

### Task 4: Fits, runs, plans

**Files:** `R/{fitting,experiments}.R`, `experiments/{01_us_models,02_california_location}/hypothesis.yaml`,
`tests/testthat/{test-experiments,test-fitting}.R`.

**Produces:** `fit_model(spec, sampling, prior_only = FALSE) -> brmsfit`; `diagnose(fit, evaluation) -> list(max_rhat, min_bulk_ess,
min_tail_ess, divergent, passed)`; `compact_draws(fit, n = 1000)`; `read_plan(folder) -> crime_plan` with `statement`, `runs`,
`report_runs`, `comparisons`; `open_run(folder) -> crime_run`; `is_fitted(run)`, `is_evaluated(run)`; `check_run(plan, label)`;
`git_describe()` (reads a `COMMIT` file if there is no `.git`).

- [ ] Run folder: `model.yaml`, `sampling.yaml`, `diagnostics.json`, `draws.rds`, `pointwise.csv`, `evaluation/metrics.json`,
  `evaluation/*.png`, `run_info.json` (time, seconds, git, R and package versions, machine type without its name), `fit.rds` (ignored)
- [ ] `comparisons` in the plans: `{better, than, question, interval}`; 95 %, but 97.5 % for the first two of plan 02
- [ ] Tests: both plans are valid and hold the 11 and 5 runs of the spec; the report's runs have the report's sampler settings
  (`adapt_delta` 0.8; zero-one: 8,000 iterations, `max_treedepth` 12); `check_run` stops and names the setting that differs
- [ ] Test, review focus: `run_info.json` is written last; a folder without it is not fitted, and fitting again replaces its files
- [ ] Slow tests: a pooled fit on 200 communities, 500 iterations; `diagnose` fails it if `ess_min` is 1e6; `draws.rds` under 2 MB
- [ ] Implement; tests pass; commit

### Task 5: Scores

**Files:** `R/scores.R`, `tests/testthat/{test-scores,test-scores-refit}.R`.

**Produces:** `interval_log_prob(rate, mu, phi, zoi = 0, coi = 0) -> matrix` (draws x communities); `score_run(fit, spec, evaluation)
-> data.frame(community, rate, score, elpd, pareto_k, refitted, predicted, lower, upper)`; `kfold_run(fit, spec, folds, seed)`;
`compare_runs(a, b, interval) -> list(difference, se, low, high, factor, shown, marked)`.

- [ ] Interval of rate `r`: `[r - 0.005, r + 0.005)`, `[0, 0.005)` for 0, `[0.995, 1]` for 1. With zero-one inflation:
  `(1 - zoi) * beta part`, plus `zoi * (1 - coi)` at 0 and `zoi * coi` at 1. Upper tail of `pbeta` for `r > 0.5`
- [ ] Score: importance weights from the likelihood of the fit (`loo::psis`), applied to the interval probability;
  `score = log(sum(w * p))`. Refits with `update(fit, newdata = data[-i, ], recompile = FALSE)`; a new state gets
  `allow_new_levels = TRUE, sample_new_levels = "gaussian"`
- [ ] `predicted`, `lower`, `upper`: leave-one-out mean and 95 % interval (`loo::E_loo`). `metrics.json`: sum of scores, ELPD, mean absolute
  error, share inside the interval, slope of the residuals on the rate, number of high k, `passed`
- [ ] `compare_runs`: sum of the pointwise differences, `se = sqrt(n) * sd`, normal interval, `factor = exp(difference / n)`;
  `shown = low > 0 | high < 0`, never `TRUE` if one of the runs is marked
- [ ] Tests: the 101 intervals add up to 1 (1e-10) for beta and zero-one-inflated beta; `mu = 0.5, phi = 2` (uniform) gives
  `log(0.01)` inside and `log(0.005)` at the ends; no `-Inf` for `phi = 200`, `mu = 0.99`, rate 0.01
- [ ] Test, review focus: a run with `passed = FALSE` or, among the report's runs, more than 20 high k gives `marked = TRUE`, `shown = FALSE`
- [ ] Slow test: on 60 communities, the scores from importance sampling agree with 60 real refits (sum within 1)
- [ ] Implement; tests pass; commit

### Task 6: Scripts and figures

**Files:** `scripts/{fit,evaluate,run_hypothesis}.R`, `R/plotting.R`, `tests/testthat/test-scripts.R`.

**Produces:** `run_hypothesis.R <plan> [--only LABEL] [--out FOLDER] [--dry-run] [--compare]`; `fit.R --name NAME [--set KEY=VALUE]`;
`evaluate.R <run folder>`; `experiments/<plan>/comparison.json`. Plots return ggplot objects: `plot_differences`, `plot_residuals`,
`plot_predictive` (observed and predicted share per 0.05), `plot_trace`, `plot_state_map`, `plot_california`, `plot_prior_predictive`.

- [ ] The 10-fold rule: `--compare` stops if a corrected run has more than 20 high k and no fold scores, and prints the command
  `run_hypothesis.R <plan> --kfold`, which does it for all corrected runs
- [ ] Tests: `--dry-run` lists fit and evaluation of every unfinished run, nothing for finished ones; `--only` with an unknown label
  stops and lists the labels
- [ ] Test, review focus: `evaluate.R` without `fit.rds` stops with "fits are not in git" and the `run_hypothesis.R --only` command
- [ ] Slow test: the whole chain on 60 communities and 200 iterations in a temporary folder
- [ ] Implement; tests pass; commit

### Task 7: Priors, timing, cluster

**Files:** `jobs/cluster/{cluster.sh,job.sh,README.md}`, `.env.example`; `experiments/*/prior_predictive.png`.

**Produces:** `cluster.sh setup | send | submit <plan> [LABEL ...] | status | fetch <plan>`.

- [ ] `cluster.sh`: reads `CLUSTER_HOST`, `CLUSTER_KEY`; target folder is a constant in the script; `send` stops if code or plans are not
  committed and pushed, copies `git archive HEAD` and writes `COMMIT`; `submit` starts one job per run (4 cores, 14 GB, `srun`
  with input from `/dev/null`) and notes the job ids; `fetch` leaves `fit.rds` out and never overwrites a finished run
- [ ] Tests: no `.env` or no connection gives a message that names the VPN; `grep -c -- --delete` is 0; target folder is the constant
- [ ] Prior predictive checks of the 7 + 3 corrected models on the laptop; look at every figure. Change a prior only if its
  predictions are clearly unreasonable, and note it in `hypothesis.yaml`; commit
- [ ] Commit and `git push -u origin restructure`
- [ ] `setup`: `renv::restore()` into the project's own library with `/opt/R/R-4.3.3`. If the combination does not load: record the
  versions that do, on both machines. If the cluster fails altogether: Kaggle, as in the spec
- [ ] All 16 models with 200 iterations on the cluster; estimate the full time from them; report it to the owner

### Task 8: Fits and comparisons

- [ ] Submit all 16 runs; fetch; look at diagnostics and trace plots of every run
- [ ] A corrected run that failed the check: once more with `adapt_delta` 0.99 and 8,000 iterations. Priors stay
- [ ] Refits for high k, or 10 folds, by the rule of the spec; then `--compare` for both plans; commit the records
- [ ] The report's runs against 1461.6, 1482.6, 1655.2, 1645.4, 123.0, 146.7; find the reason for every difference above 1
- [ ] `r01_pooled` and `r01_no_location` again with `--out`: scores within the Monte Carlo error

### Task 9: Reports, notebooks, README, removal

**Files:** `scripts/make_report.R`, `report/{01_us_models,02_california_location}/`, `report/figures/`, `notebooks/{01_data,02_results}.Rmd`
and `.md`, `README.md`, `archive/README.md`, `data/raw/README.md`.

- [ ] Two reports of two pages in the house style (`../Surrogate-Modeling/scripts/make_report.py`: same preamble, two setup tables,
  corrected models and report's settings as two blocks, findings with a bold first sentence, changes, limits)
- [ ] Notebooks with `knitr::knit` (no pandoc needed); README in the order of the spec; `archive/README.md` with the files and the errors
- [ ] Test: every number in README and reports that has a record agrees with it; look at every page and figure
- [ ] Remove the 42 `.rds` files of `output/models/`, `BayesianAnalysis.Rproj` and the `.gitkeep` files, and stop tracking `.Rhistory`
  (`git rm --cached`), in a commit of its own; tests still pass without them

### Task 10: Final checks

- [ ] Fresh clone and fresh library from `renv.lock`: all tests, also the slow ones; both notebooks
- [ ] Review of the whole branch by a fresh reviewer; fix what it finds
- [ ] Remove `docs/superpowers/`; commit; push; `git status` clean, `main` unchanged; tell the owner what the portfolio page still
  claims
