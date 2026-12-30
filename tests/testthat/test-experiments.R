# Tests of R/experiments.R: the two plans, run folders and their records. Nothing is compiled or sampled here:
# where a fit is needed, simulated draws take its place. test-fitting.R has the real ones.
#   Rscript -e 'pkgload::load_all(quiet = TRUE); testthat::test_file("tests/testthat/test-experiments.R")'

plan_folder <- function(name) file.path(read_settings("paths")$experiments_dir, name)
us <- read_plan(plan_folder("01_us_models"))
california <- read_plan(plan_folder("02_california_location"))

# the settings of a run that differ from configs/<section>.yaml
changes <- function(run, section) {
  default <- read_settings(section)
  keys <- names(default)[!mapply(function(a, b) isTRUE(all.equal(a, b)), default, run[[section]])]
  setNames(lapply(keys, function(key) run[[section]][[key]]), keys)
}

# a plan in a temporary folder, made from the text of a real one by `edit`
edited_plan <- function(name, edit) {
  folder <- withr::local_tempdir(.local_envir = parent.frame())
  lines <- readLines(file.path(plan_folder(name), "hypothesis.yaml"))
  writeLines(edit(lines), file.path(folder, "hypothesis.yaml"))
  folder
}

# 4 chains of 300 draws of two parameters, in place of a fit
simulated_fit <- function() {
  draws <- array(withr::with_seed(1, rnorm(300 * 4 * 2)), c(300, 4, 2))
  dimnames(draws) <- list(NULL, NULL, c("b_Intercept", "phi"))
  posterior::as_draws_array(draws)
}

# Replaces the steps that need Stan, for the test that calls it, and the preparation of the model, which only
# they need. `...` replaces more, or one of them.
without_stan <- function(..., .env = parent.frame()) {
  steps <- list(model_spec = function(settings) NULL,
                fit_model = function(spec, sampling, prior_only = FALSE) simulated_fit(),
                diagnose = function(fit, evaluation) list(max_rhat = 1.002, min_bulk_ess = NA, passed = TRUE),
                sampling_seconds = function(fit) 12.5)
  steps[...names()] <- list(...)
  do.call(testthat::local_mocked_bindings, c(steps, .package = "crimebayes", .env = .env))
}

test_that("the US plan has the runs of the design", {
  expect_s3_class(us, "crime_plan")
  expect_match(us$statement, "^Letting intercept and slopes vary by state predicts .* than a pooled model.$")
  varying <- list(precision = "by_predictors")
  zero_one <- c(response = "zero_one_inflated_beta", varying)
  expect_equal(lapply(us$runs, changes, "model"),
               list(r01_pooled = setNames(list(), character()),
                    r02_pooled_ten = list(predictors = "ten"),
                    r03_pooled_filtered = list(predictors = "filtered"),
                    r04_varying_precision = varying,
                    r05_zero_one_inflated = zero_one,
                    r06_hierarchical = list(state_effects = TRUE),
                    r07_hierarchical_zero_one = c(zero_one, state_effects = TRUE)))
})

test_that("the California plan has the runs of the design", {
  expect_match(california$statement, "^Knowing where a Californian community lies improves the prediction")
  shared <- list(prior_intercept = "normal(-1, 1)", prior_b = "normal(0, 2)")
  expect_equal(lapply(california$runs, changes, "model"),
               list(r01_no_location = c(data = "california", shared),
                    r02_splines = c(data = "california", location = "splines", shared),
                    r03_gaussian_process = c(data = "california", location = "gaussian_process", shared)))
})

test_that("the report's runs have the models of the saved fits", {
  saved <- c(r08_report_pooled = "pooled_model5", r09_report_pooled_ten = "pooled_model10",
             r10_report_zero_one_inflated = "zoi_model_5", r11_report_hierarchical = "hierarchical_model",
             r04_report_splines = "cs_model", r05_report_gaussian_process = "gp_model")
  runs <- c(us$report_runs, california$report_runs)
  expect_named(runs, names(saved))
  for (label in names(saved)) {
    expected <- read_settings("model", changes = report_settings[[saved[[label]]]])
    expect_equal(runs[[label]]$model, expected, info = label)
  }
})

test_that("corrected runs have the sampler settings of configs/, the report's runs those of the report", {
  for (run in c(us$runs, california$runs)) expect_length(changes(run, "sampling"), 0)
  report <- c(chains = 4, iter = 4000, warmup = 2000, adapt_delta = 0.8, max_treedepth = 10, seed = 42)
  zero_one <- replace(report, c("iter", "warmup", "max_treedepth"), c(8000, 4000, 12))
  for (label in names(c(us$report_runs, california$report_runs))) {
    run <- c(us$report_runs, california$report_runs)[[label]]
    expected <- if (label == "r10_report_zero_one_inflated") zero_one else report
    expect_equal(unlist(unclass(run$sampling))[names(report)], expected, info = label)
  }
})

test_that("every run has a line of text", {
  for (run in c(us$runs, us$report_runs, california$runs, california$report_runs)) {
    expect_match(run$what, "^[^\n]{10,}$")
  }
})

test_that("the planned comparisons are those of the design", {
  short <- function(plan) paste(substr(plan$comparisons$better, 1, 3), substr(plan$comparisons$than, 1, 3))
  expect_named(us$comparisons, c("better", "than", "question", "interval"))
  expect_equal(short(us), c("r06 r01", "r02 r01", "r03 r01", "r04 r01", "r05 r04", "r07 r05", "r07 r06"))
  expect_equal(us$comparisons$interval, rep(0.95, 7))
  expect_equal(short(california), c("r02 r01", "r03 r01", "r03 r02"))
  expect_equal(california$comparisons$interval, c(0.975, 0.975, 0.95))
  expect_match(c(us$comparisons$question, california$comparisons$question), "^[A-Z].*[?]$")
})

test_that("the common changes hold for the corrected runs only, and a run can change them", {
  common <- "common: {data: california, prior_b: \"normal(0, 3)\", prior_phi: \"gamma(1, 1)\"}"
  plan <- read_plan(edited_plan("01_us_models", function(lines) {
    c(common, sub("model: {predictors: ten}", "model: {predictors: ten, prior_b: \"normal(0, 1)\"}", lines,
                  fixed = TRUE))
  }))
  expect_equal(plan$runs$r01_pooled$model$prior_b, "normal(0, 3)")
  expect_equal(plan$runs$r02_pooled_ten$model$prior_b, "normal(0, 1)")
  expect_equal(plan$runs$r02_pooled_ten$model$prior_phi, "gamma(1, 1)")
  expect_equal(plan$report_runs$r10_report_zero_one_inflated$model$data, "us")
})

test_that("a plan with a mistake stops and the message says where", {
  replaced <- function(old, new) function(lines) sub(old, new, lines)
  broken <- function(edit) read_plan(edited_plan("01_us_models", edit))
  expect_error(broken(function(lines) c(lines, "notes: none")), "unknown.*notes")
  expect_error(broken(replaced("^statement:", "statment:")), "statment")
  expect_error(broken(replaced("r02_pooled_ten:", "pooled_ten:")), "pooled_ten")
  # the same label among the corrected runs and the report's
  expect_error(broken(replaced("r08_report_pooled:", "r01_pooled:")), "r01_pooled.*twice")
  expect_error(broken(replaced("predictors: ten", "predictor: ten")), "r02_pooled_ten.*predictor")
  expect_error(broken(replaced("model: (.state_effects)", "modle: \\1")), "r06_hierarchical.*modle")
  expect_error(broken(replaced("than: r04_varying_precision", "than: r04_varying")), "r04_varying")
  expect_error(broken(replaced("interval: 0.95", "interval: 95")), "interval")
  expect_error(read_plan(withr::local_tempdir()), "hypothesis.yaml")
})

test_that("a fit writes its records and marks the folder as fitted", {
  without_stan()
  out <- withr::local_tempdir()
  expect_false(is_fitted(open_run(file.path(out, "r04_varying_precision"))))
  run <- fit_run(us, "r04_varying_precision", out_dir = out)
  expect_s3_class(run, "crime_run")
  expect_true(is_fitted(run))
  expect_false(is_evaluated(run))
  expect_false(run$info$report)   # one of the corrected models
  expect_equal(run$folder, file.path(normalizePath(out), "r04_varying_precision"))
  expect_setequal(list.files(run$folder), c("model.yaml", "sampling.yaml", "fit.rds", "draws.rds",
                                            "diagnostics.json", "run_info.json"))
  # a folder is read back with the same values, and a missing number stays missing
  run <- open_run(run$folder)
  expect_equal(run$model, us$runs$r04_varying_precision$model)
  expect_equal(run$sampling, us$runs$r04_varying_precision$sampling)
  expect_identical(run$diagnostics, list(max_rhat = 1.002, min_bulk_ess = NA, passed = TRUE))
  expect_equal(readRDS(run$paths$draws), compact_draws(simulated_fit()))
  expect_equal(load_fit(run), simulated_fit())
})

test_that("without another folder a run goes into the folder of its plan", {
  without_stan()
  plan <- read_plan(edited_plan("01_us_models", identity))
  run <- fit_run(plan, "r08_report_pooled")
  expect_equal(run$folder, file.path(plan$folder, "r08_report_pooled"))
  expect_true(is_fitted(run))
  expect_no_error(check_run(plan, "r08_report_pooled"))
})

test_that("run_info.json says what ran, when, how long and on what, but not whose computer it was", {
  without_stan(fit_model = function(spec, sampling, prior_only = FALSE) {
    Sys.sleep(0.2)
    simulated_fit()
  })
  run <- fit_run(california, "r05_report_gaussian_process", out_dir = withr::local_tempdir())
  info <- run$info
  expect_named(info, c("plan", "run", "report", "date", "seconds_sampling", "seconds_total", "commit",
                       "versions", "machine"))
  expect_equal(info[c("plan", "run", "report")],
               list(plan = "02_california_location", run = "r05_report_gaussian_process", report = TRUE))
  expect_match(info$date, "^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9:]{8}Z$")
  expect_equal(info$seconds_sampling, 12.5)
  expect_gte(info$seconds_total, 0.2)
  expect_equal(info$commit, git_describe())
  expect_named(info$versions, c("R", "brms", "rstan", "StanHeaders", "loo", "posterior", "mgcv"))
  expect_equal(info$versions$brms, as.character(packageVersion("brms")))
  expect_named(info$machine, c("system", "cpu", "cores"))
  text <- paste(readLines(run$paths$info), collapse = "\n")
  for (private in c(Sys.info()[["nodename"]], path.expand("~"), project_root(), tempdir())) {
    expect_no_match(text, private, fixed = TRUE)
  }
})

test_that("a run that breaks off at any step is not fitted", {
  breaks <- function(...) stop("no more memory")
  for (step in c("fit_model", "compact_draws", "diagnose", "sampling_seconds")) {
    out <- withr::local_tempdir()
    local({
      do.call(without_stan, setNames(list(breaks), step))
      expect_error(fit_run(us, "r01_pooled", out_dir = out), "no more memory", info = step)
    })
    run <- open_run(file.path(out, "r01_pooled"))
    expect_false(is_fitted(run), info = step)
    expect_true(file.exists(run$paths$model), info = step)
  }
})

test_that("fitting again replaces the files of an unfinished run and stops at a finished one", {
  without_stan()
  out <- withr::local_tempdir()
  run <- fit_run(us, "r01_pooled", out_dir = out)
  expect_error(fit_run(us, "r01_pooled", out_dir = out), "r01_pooled is already fitted")
  # an evaluation of an earlier fit must not stay next to a new one
  dir.create(file.path(run$folder, "evaluation"))
  for (file in c("metrics.json", "residuals.png")) writeLines("{}", file.path(run$folder, "evaluation", file))
  writeLines("rate", run$paths$pointwise)
  expect_true(is_evaluated(open_run(run$folder)))
  writeLines("wrong", run$paths$diagnostics)
  file.remove(run$paths$info)
  expect_false(is_fitted(open_run(run$folder)))
  again <- fit_run(us, "r01_pooled", out_dir = out)
  expect_true(is_fitted(again))
  expect_setequal(list.files(again$folder), c("model.yaml", "sampling.yaml", "fit.rds", "draws.rds",
                                              "diagnostics.json", "run_info.json"))
  expect_equal(again$diagnostics$max_rhat, 1.002)
})

test_that("a wrong label stops, lists the labels and writes nothing", {
  out <- withr::local_tempdir()
  expect_error(fit_run(us, "r01_poold", out_dir = out), "r01_poold.*r01_pooled, .*r11_report_hierarchical")
  expect_length(list.files(out), 0)
})

test_that("check_run stops and names the setting that differs from the plan", {
  without_stan()
  out <- withr::local_tempdir()
  run <- fit_run(us, "r06_hierarchical", out_dir = out)
  expect_no_error(check_run(us, "r06_hierarchical", out_dir = out))
  expect_error(check_run(us, "r01_pooled", out_dir = out), "r01_pooled is not fitted")
  changed <- function(section, key, value) {
    write_settings(read_settings(section, path = run$paths[[section]], changes = setNames(list(value), key)),
                   run$paths[[section]])
  }
  changed("model", "prior_b", "normal(0, 2)")
  message <- conditionMessage(expect_error(check_run(us, "r06_hierarchical", out_dir = out)))
  expect_match(message, "prior_b is normal(0, 2), but the plan has normal(0, 4)", fixed = TRUE)
  expect_no_match(message, "adapt_delta")
  changed("sampling", "adapt_delta", 0.99)
  message <- conditionMessage(expect_error(check_run(us, "r06_hierarchical", out_dir = out)))
  expect_match(message, "prior_b is normal(0, 2)", fixed = TRUE)
  expect_match(message, "adapt_delta is 0.99, but the plan has 0.95", fixed = TRUE)
})

test_that("a run without its fit, as in a fresh clone, opens; only the fit itself is missing", {
  without_stan()
  run <- fit_run(us, "r01_pooled", out_dir = withr::local_tempdir())
  file.remove(run$paths$fit)
  run <- open_run(run$folder)
  expect_true(is_fitted(run))
  expect_true(run$diagnostics$passed)
  expect_error(load_fit(run), "fits are not in git")
})

test_that("the commit is marked as dirty if tracked files differ, but not for .Rhistory", {
  folder <- withr::local_tempdir()
  git <- function(...) {
    options <- c("-C", shQuote(folder), "-c", "user.name=a", "-c", "user.email=a@example.org",
                 "-c", "commit.gpgsign=false")
    system2("git", c(options, ...), stdout = TRUE)
  }
  for (file in c("code.R", ".Rhistory")) writeLines("1", file.path(folder, file))
  git("init", "--quiet")
  git("add", "code.R", ".Rhistory")
  git("commit", "--quiet", "-m", "first")
  commit <- git("rev-parse", "--short", "HEAD")
  expect_equal(git_describe(folder), commit)
  writeLines("2", file.path(folder, ".Rhistory"))
  writeLines("new", file.path(folder, "untracked.R"))
  expect_equal(git_describe(folder), commit)
  writeLines("2", file.path(folder, "code.R"))
  expect_equal(git_describe(folder), paste0(commit, "-dirty"))
})

test_that("without .git the commit comes from the file COMMIT", {
  folder <- withr::local_tempdir()
  expect_equal(git_describe(folder), "unknown")
  writeLines("1ebd188", file.path(folder, "COMMIT"))
  expect_equal(git_describe(folder), "1ebd188")
})
