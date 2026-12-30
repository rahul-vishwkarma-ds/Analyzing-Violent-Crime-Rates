# Restructure of Analyzing Violent Crime Rates: design

Date: 2026-12-30. Branch: `restructure`. Status: approved by the owner on 2026-12-30, with the removal list and the push.

Items marked **(my call)** were decided by Claude while writing, not by the owner.

## Intent

The repository holds a finished group project (Applied Bayesian Data Analysis, TU Dortmund, March 2025): Bayesian
regression models in brms for the violent crime rates of 1,994 US communities, with state-level and spatial effects. The
code is six nearly identical scripts, the comparison is typed in by hand, and several saved results do not support the
report. The owner wants the structure of `Estimating-Cosmological-Parameters` and `Surrogate-Modeling`.

Assumed readers: people who arrive from the owner's portfolio page. They should see within a minute what was done and
what came out, and be able to run it.

## Goals

1. Same structure and conventions as `Surrogate-Modeling`: one package, YAML configs, thin scripts, experiment plans with
   run folders, unit and regression tests, a two-page report per experiment, `archive/`.
2. The corrected models are the main result. The report's settings are a second block in every table.
3. Every number in README and reports comes from a record that a script wrote.
4. One command repeats each experiment.

## Non-goals

- Other data, the unnormalized data set, causal statements, other kernels, spatial models outside California.
- A new long course report.
- Changes to `main`, rewriting the history, the portfolio page. The owner merges. Only the branch `restructure` is pushed.
- Any change to the owner's thesis, on the cluster or on the laptop.

## Anti-goals

- Hiding that a model did not converge, or that a conclusion of the report does not hold.
- Changing priors or models after their scores are known.
- More machinery than the sun sail project has.

## Decided by the owner (2026-12-30)

- Corrected models are the main result; the report's settings stay as a second block.
- The five predictors of the original code stay. The correlation filter of the report is one check run.
- Small records and a compact file of posterior draws in git. Full brms fits stay local.
- Two experiments: US and California. California also gets a model without location.
- The US models are compared by the leave-one-out probability of the rounded value. The report's ELPD stands next to it.
- Two extra US models: varying precision, and hierarchical with zero-one inflation.
- There are no course notes; the report is the source. Fitting may use Kaggle or the university cluster.
- Thesis files are not touched.

## What is wrong in the original analysis

Checked on 2026-12-30 with throwaway base R scripts on the files in the repository.

**In the saved results (September 2026)**

1. **The Gaussian process did not converge**: Rhat 1.60, bulk ESS 7. The four chains have mean length scales of 0.017,
   0.017, 0.008 and 0.002; in the same units the median distance to the nearest community is 0.005. So in one chain the
   process is noise per community, not a map. The report's table gives Rhat 1.00 and ESS 1887 for its own fit.
2. **The zero-one-inflated model saw no zeros and ones.** `get_us_data(keep_zeros = TRUE)` returns the cached file, where
   all 54 are already replaced by 1e-6 and 1 - 1e-6.
3. **Divergent transitions**: 171 (splines) and 114 (hierarchical).

**In the analysis itself**

4. **Six communities have wrong coordinates**: Los Altos (536 km off), Cypress (527), Seaside (442), Corcoran (304, has
   those of Concord), Thousand Oaks (76, those of Temple City), Moorpark (58).
5. **The spatial effect of the spline model is held small** by its prior, Exp(500): in the saved fit it has an SD of 0.12 on the
   logit scale, against 1.03 for the five predictors. (Corrected on 2026-12-30: an earlier version said "switched off", because
   the posterior SDs are 0.002. They belong to basis columns with values up to 200, so the effect is small, but not zero.) The knots
   at the quartiles are ignored, because their names do not match the variables; mgcv uses its default of 10 knots. With
   the right names it would stop, because three knots do not fit this default.
6. **The two spatial models have different priors** for the coefficients and the precision, so their comparison mixes
   priors with the spatial part. The length-scale prior of the report, Exp(2), was never used: brms sets its own default
   for this single parameter, inverse gamma (1.494, 0.057), and that one wins over a prior for the whole class.
7. **The intercept priors are too narrow**: N(-1.4, 0.1), posterior -0.99; California N(-1, 0.1), posterior -0.58.
8. **The ELPD values of the beta and the zero-one-inflated model are not comparable.** One has a density at 1e-6, which
   depends on that arbitrary number, the other a probability of exactly 0 or 1.
9. **Zero-one inflation is mixed with a second change**: that model also has a varying precision.
10. **Percentages of ELPD have no meaning**, because its zero point is arbitrary. Differences with standard errors do.

**In the text only**

11. The correlation filter (0.7) is described but never applied. 25 of the 45 pairs of the ten predictors exceed it;
    `PctKids2Par` and `PctFam2Par` correlate at 0.99, so their single coefficients cannot be interpreted.
12. "In-sample ELPD" is the mean log-likelihood, not the formula in the text.
13. In brms, `zoi` is the probability of 0 *or* 1 and `coi` that of 1 given one of them, not p0 and p1.
14. Rates more than 3 SD above the mean were set to 1 (`communities.names`), so the 44 ones are cut-off values.

`R/maps.R` also loads two files that do not exist.

What does agree: the saved pooled models give mean log-likelihoods of 1473.8 and 1501.4 (report: 1473.79 and 1501.446).

Only in-sample values and Pareto k values of the saved fits were looked at. The deciding score was not computed for any
model. k > 0.7 occurs for 109 of 278 communities in the Gaussian process, 13 of 1,994 in the hierarchical model (all with
rate 0 or 1), and none in the pooled model.

## Approaches

| | What | Trade-off |
|---|---|---|
| **A (chosen)** | R package with the structure of the sister projects, one experiment per data set | Matches the other repositories; more code than six scripts |
| B | `targets` pipeline in R | Handles caching well, but looks different from the other projects and is one more tool to learn |
| C | Port to Python (PyMC or Bambi) | Same language as the sister projects, but it is a new implementation, and brms is the point of the project |

The owner chose A by asking for the structure of the two other projects. Staying in R is **(my call)**.

## Structure

```
README.md  DESCRIPTION  NAMESPACE  renv.lock  .Rbuildignore  .gitignore  *.Rproj
R/                    the package crimebayes
  config.R              YAML files <-> checked, read-only settings; paths; KEY=VALUE changes
  data.R                raw files -> US and California tables; record of what was done
  predictors.R          ranking by t-statistic, correlation filter
  models.R              settings -> brms formula, family and priors
  fitting.R             fit, convergence check, compact draws
  scores.R              rounded-value score, ELPD, differences with standard errors
  experiments.R         plan, run, records
  plotting.R            all figures
configs/              paths, data, model, sampling, evaluation (one YAML file each)
scripts/              prepare_data.R, fit.R, evaluate.R, run_hypothesis.R (all three), make_report.R
experiments/
  01_us_models/           hypothesis.yaml, one folder per run
  02_california_location/ hypothesis.yaml, one folder per run
data/raw/             the original files, coordinate_corrections.csv, README (origin, flaws)
data/processed/       us.csv, california.csv, preparation_info.json
notebooks/            01_data.Rmd, 02_results.Rmd, each with its rendered .md
tests/testthat/       unit and regression tests
report/               one two-page report per experiment (md, tex, pdf), figures/
jobs/cluster/         submit, status and fetch (jobs/kaggle/ only if the cluster fails)
archive/              the original project, with a README
```

Settings, plans and runs are S3 classes; everything else is plain functions **(my call)**.

## Behaviour

**Data.** The tables keep the rates as published, with real zeros and ones. Moving them to 1e-6 and 1 - 1e-6 is a setting of
the beta models and happens in the model step, so no cache can mix the two versions. The twelve coordinates that are wrong
(6) or missing in the source (6) stand in `coordinate_corrections.csv`, each with its source; the six wrong ones come from
the US Census Gazetteer 2020. Corrected models use kilometres instead of two separately scaled axes.

**Runs of 01_us_models.** Statement: "Letting intercept and slopes vary by state predicts the crime rate of a left-out
community better than a pooled model."

| Run | Response | Precision | State effects |
|---|---|---|---|
| `r01_pooled` | beta | constant | no |
| `r02_pooled_ten` (ten predictors) | beta | constant | no |
| `r03_pooled_filtered` (five after the filter; check) | beta | constant | no |
| `r04_varying_precision` | beta | by predictors | no |
| `r05_zero_one_inflated` | zero-one-inflated beta | by predictors | no |
| `r06_hierarchical` | beta | constant | intercept, slopes |
| `r07_hierarchical_zero_one` | zero-one-inflated beta | by predictors | intercept, slopes |
| `r08` to `r11` | the report's pooled, pooled with ten, zero-one-inflated and hierarchical model | | |

Planned comparisons, fixed here: r06 - r01 (the statement), r02 - r01, r03 - r01, r04 - r01, r05 - r04 (zero-one inflation
alone), r07 - r05 (state effects with the other response), r07 - r06 (varying precision and zero-one inflation together).

**Runs of 02_california_location.** Statement: "Knowing where a Californian community lies improves the prediction of its
crime rate." All with the beta response of the report (9 of the 278 rates are 1, none is 0).

| Run | Location |
|---|---|
| `r01_no_location` | none |
| `r02_splines` | two cubic splines with 10 knots each, as the original fit really had; east-west and north-south |
| `r03_gaussian_process` | Gaussian process over both |
| `r04`, `r05` | the report's spline and Gaussian process, with its priors and its coordinates |

Planned comparisons: r02 - r01 and r03 - r01 (the statement), r03 - r02 (the report's question). The statement counts as
shown if at least one of the first two is shown. Because these are two chances, both get 97.5 % intervals **(my call)**.

**Priors of the corrected models (my call).** Everything not listed stays as in the report.

| Parameter | Report | Corrected |
|---|---|---|
| Intercept, US | N(-1.4, 0.1) | N(-1.4, 1) |
| Intercept, California | N(-1, 0.1) | N(-1, 1) |
| Coefficients, California | N(0, 1) splines, N(0, 2) process | N(0, 2) in all three |
| Precision, California | Gamma(4, 0.5), Gamma(2, 0.4) | Gamma(2, 0.1) in all three, as for the US |
| Coefficients of precision, `zoi`, `coi` | N(0, 4) | N(0, 2) |
| SD of the splines | Exp(500) | Exp(100), see below |
| SD of the process | Exp(8) | Exp(1) |
| Length scale | inverse gamma (1.494, 0.057), the brms default; Exp(2) in the text | inverse gamma (1.256, 0.258) in 100 km: 1 % below 5 km, 1 % above 900 km |

The prior for the SD of the splines was Exp(1) in the approved version and was changed on 2026-12-30, before any model was fitted. The
basis columns are large, so Exp(1) allows effects of a hundred logits: 91 % of the simulated community means were below 0.01 or above
0.99. Exp(100) gives the splines about the same prior size as the Gaussian process (SD of the linear predictor 1.7 and 1.8), so that the
comparison of the two does not mix priors with the spatial part.

5 km is the median distance to the nearest community, 900 km the extent of the state. The length-scale prior is set for the
single parameter, and `gp(..., scale = FALSE)` keeps the unit of 100 km. A test compares the priors in the Stan code with
the plan, so that no prior is ignored silently again. The report's runs use the same calls as the original scripts. Prior predictive checks are made for
all models before the first fit. If one is clearly unreasonable, the prior is changed then, with a note in the plan, and
not afterwards.

**Sampling.** 4 chains, 4,000 iterations (half warm-up), seed 42, `adapt_delta` 0.95; the report's runs keep the report's
sampler settings.

**Convergence check.** A run passes if all parameters have Rhat <= 1.01 and bulk and tail ESS >= 400, and there are no
divergent transitions. A corrected run that fails is repeated with `adapt_delta` 0.99 and more iterations; the priors stay.
If it still fails, it is marked in every table and supports no conclusion. The report's runs are not repaired, only
marked.

**Deciding score.** For every community, the logarithm of the probability that the model gives to the interval of 0.01
around the observed rate, with [0, 0.005) for 0 and (0.995, 1] for 1, when this community is left out. It is computed by
Pareto-smoothed importance sampling with the likelihood of the fit. In the corrected runs, communities with Pareto k > 0.7
are left out in a real refit; if one corrected run has more than 20, all corrected runs of the experiment get 10-fold
cross-validation instead. The report's runs get no refits and trigger nothing: their number of high k values stands next to
the score, and with more than 20 the score is marked as unreliable **(my call)**. A state whose only community is left out
gets its effects from the distribution of the states. A
difference is reported with its standard error and 95 % interval, and counts as shown if the interval does not contain 0.
README and reports also give it as a factor: how much more probability per community.

Next to it: the report's ELPD (within one kind of response only), the mean absolute error, the share of rates inside the
95 % prediction interval, and the residual pattern that the report describes.

**Records.** Every run folder holds its settings, diagnostics, pointwise scores, metrics, plots, compact draws (rounded,
without the effects of single communities), git commit and package versions. The brms fit (`fit.rds`) stays there too, but
is ignored by git. Notebooks and reports need only the records. `run_hypothesis.R` skips finished steps and stops if existing
results were made with other settings; `--dry-run` and `--out` as in the sister projects.

**Where the models are fitted (my call).** The university cluster, one SLURM job per run; the laptop for quick tests; Kaggle as
the fallback. Tested on 2026-12-30:

| | Cluster | Kaggle |
|---|---|---|
| R | 4.3.3, the version of the laptop | 4.6.1; R only from inside a Python notebook |
| brms 2.24.1, small model with 4 chains | works, with the cluster's own rstan 2.32.6 | works, with rstan 2.39.1 |
| Machine | 16 cores or more per node, jobs up to 3 days | 4 cores, 31 GB |
| Needs | the VPN, to submit and fetch | the owner's login, already set up |

On the cluster, a new rstan next to the old RcppParallel there did not load. The project therefore installs all packages of
`renv.lock` into a library of its own. This exact combination is not tested yet; it is the first step there.

Rules on the cluster: everything stays in `~/nobackup/Analyzing-Violent-Crime-Rates`. **Nothing of the owner's thesis is touched**:
not its folder, not its environments, not its jobs. The branch `restructure` is committed and pushed before the first job, as
in the thesis project, so that the recorded commit exists on GitHub **(approved)**.

Time: sampling the six saved models took 80 minutes on the laptop (slowest chain, added up). All 16 runs are estimated at
4 to 6 hours of sampling in total; the report needed 12 hours for the zero-one-inflated model alone. A small fit of every
model with 200 iterations comes first and corrects this estimate. Refits come on top: 13 for the hierarchical model would
be about 7.5 hours one after the other, or 2 hours with four at a time on one node.

## README

Same order as the sister projects: one paragraph, one figure, results table, what the results mean, "Changes since the
report", method table, setup, reproduce, repository tree, tests, credits. The limits are next to the results: normalized
and cut-off rates, collinear predictors, one data set from 1990 to 1995. One sentence says that the coefficients are
associations, that the predictors include ethnicity and family structure, and that recorded crime also depends on policing
and reporting **(my call)**.

Credits: Lennart Koppe, Rahul Vishwkarma, Samuel Trippler; data: UCI Communities and Crime.

## Archive

Moved with `git mv`, or added again from the 46 untracked files, which are all identical to versions in the history:

- the scripts of the course (`data_upload.R`, `models/`, `mc.R`, ...), `ImagesForPresentation/`, `Report_31.pdf`, `manuscript/`;
- the scripts and figures of September 2026 (`R/`, `scripts/`, `output/figures/`), the text summaries, the two processed files;
- the old `README.md` (as `README_original.md`), `counties.txt` (used nowhere), `dataset_description.md`.

`archive/README.md` lists the files and the errors above.

Removed from the current tree, in a commit of its own near the end **(approved)**: the 42 `.rds` files in `output/models/` (315 MB, they stay in
the history); the second copies of the raw data in `data/`; `BayesianAnalysis.Rproj`; empty `.gitkeep` folders. `.Rhistory`
stays on the laptop, but git no longer tracks it. Before that, the Stan code and data of the saved models are extracted as
small text files: they are the reference of the regression tests.

## Tests

- Regression, against `archive/`: the same ten predictors in the same order; the same rates and predictors, apart from the
  zeros and ones; the same California table with the original coordinates; for the report's runs the same Stan code and
  data as the original scripts.
- The records of the report's runs against the report's ELPD: 1461.6, 1482.6, 1655.2, 1645.4, 123.0, 146.7. A difference of
  more than 1 is not hidden or tuned away, but explained in the README.
- Unit: interval probabilities add up to 1 for both responses and match a calculation by hand; the score of a pooled model
  agrees with real refits on a small data set; all coordinates lie within 20 km of the Census point (San Francisco is an
  exception: its Census point lies in the sea); wrong settings stop; finished steps are skipped.
- Tests that need Stan are marked slow. The default run stays under a minute.

## Done when

- All tests pass, also the slow ones, in a fresh library from `renv.lock`.
- `run_hypothesis.R --out <new folder>` gives the committed scores of `r01_pooled` and `r01_no_location` again, within the
  Monte Carlo error.
- Both notebooks run from top to bottom.
- Every number in README and reports is in a committed record.
- `git status` is clean, `main` is unchanged, nothing but `restructure` is pushed.

## Left to the builder

Names inside the modules, file formats of the records, plot styling, order of the commits. This file and the plan are
working notes; the last commit removes them, as in the sun sail project.
