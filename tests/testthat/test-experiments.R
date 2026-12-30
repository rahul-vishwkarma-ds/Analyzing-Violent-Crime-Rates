# Tests of R/experiments.R: the two plans, run folders and their records. Nothing is compiled or sampled here:
# where a fit is needed, simulated draws take its place. test-fitting.R has the real ones.
#   Rscript -e 'pkgload::load_all(quiet = TRUE); testthat::test_file("tests/testthat/test-experiments.R")'

keep_data_in_memory()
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
                git_describe = function(...) "1ebd188",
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

test_that("the run that was added later is r03 but for the positions, and says that it is a later check", {
  expect_named(california$later_runs, "r06_shuffled_positions")
  later <- california$later_runs$r06_shuffled_positions
  process <- california$runs$r03_gaussian_process
  expect_equal(later$model$coordinates, "shuffled")
  expect_equal(replace(unclass(later$model), "coordinates", "corrected"), unclass(process$model))
  expect_equal(later$sampling, process$sampling)
  expect_match(later$what, "^a check added after the comparisons: r03 with the positions exchanged at random")
  expect_length(us$later_runs, 0)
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

test_that("corrected runs have the sampler of configs/ or of the one second attempt, the report's its own", {
  second_attempt <- list(iter = 8000, warmup = 4000, adapt_delta = 0.99)
  for (run in c(corrected_runs(us), corrected_runs(california))) {
    made <- changes(run, "sampling")
    if (length(made) > 0) expect_equal(as.list(made)[names(second_attempt)], second_attempt)
    expect_true(all(names(made) %in% names(second_attempt)), info = run$what)
  }
  report <- c(chains = 4, iter = 4000, warmup = 2000, adapt_delta = 0.8, max_treedepth = 10, seed = 42)
  zero_one <- replace(report, c("iter", "warmup", "max_treedepth"), c(8000, 4000, 12))
  for (label in names(c(us$report_runs, california$report_runs))) {
    run <- c(us$report_runs, california$report_runs)[[label]]
    expected <- if (label == "r10_report_zero_one_inflated") zero_one else report
    expect_equal(unlist(unclass(run$sampling))[names(report)], expected, info = label)
  }
})

test_that("every run has a line of text", {
  for (run in c(all_runs(us), all_runs(california))) {
    expect_match(run$what, "^[^\n]{10,}$")
  }
})

test_that("the planned comparisons are those of the design", {
  short <- function(plan) paste(substr(plan$comparisons$better, 1, 3), substr(plan$comparisons$than, 1, 3))
  expect_named(us$comparisons, c("better", "than", "question", "interval", "decides", "planned"))
  expect_equal(short(us), c("r06 r01", "r02 r01", "r03 r01", "r04 r01", "r05 r04", "r07 r05", "r07 r06"))
  expect_equal(us$comparisons$interval, rep(0.95, 7))
  # the last two of California were added later
  expect_equal(short(california), c("r02 r01", "r03 r01", "r03 r02", "r03 r06", "r06 r01"))
  expect_equal(california$comparisons$interval, c(0.975, 0.975, 0.95, 0.95, 0.95))
  expect_equal(us$comparisons$planned, rep(TRUE, 7))
  expect_equal(california$comparisons$planned, c(TRUE, TRUE, TRUE, FALSE, FALSE))
  # those that decide about the statement; one of the two is enough for California
  expect_equal(us$comparisons$decides, rep(c(TRUE, FALSE), c(1, 6)))
  expect_equal(california$comparisons$decides, c(TRUE, TRUE, FALSE, FALSE, FALSE))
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
  # an empty value is a mistake, not the default
  expect_error(broken(replaced("model: (.)predictors: ten", "model: \\1predictors: ")),
               "r02_pooled_ten.*predictors must be")
  expect_error(broken(function(lines) c("common: {prior_b: }", lines)), "r01_pooled.*prior_b must be")
  expect_error(broken(function(lines) c("common: california", lines)), "r01_pooled.*name")
  expect_error(broken(replaced("than: r04_varying_precision", "than: r04_varying")), "r04_varying")
  expect_error(broken(replaced("interval: 0.95", "interval: 95")), "interval")
  expect_error(broken(replaced("decides: true", "decides: 1")), "comparison 1: decides must be true or false")
  expect_error(broken(replaced("decides: true", "decides: false")), "no comparison .* decides")
  expect_error(read_plan(withr::local_tempdir()), "hypothesis.yaml")
})

test_that("a later run gets the common changes; a later comparison decides nothing", {
  later <- function(...) read_plan(edited_plan("01_us_models", function(lines) {
    c("common: {prior_b: \"normal(0, 3)\"}", lines, ...)
  }))
  run <- "later_runs: {r12_check: {what: a later check, model: {predictors: ten}}}"
  comparison <- function(better, more = "") {
    paste0("later_comparisons: [{better: ", better, ", than: r01_pooled, question: Why?, interval: 0.9", more,
           "}]")
  }
  plan <- later(run, comparison("r12_check"))
  expect_equal(plan$later_runs$r12_check$model$prior_b, "normal(0, 3)")
  expect_equal(plan$later_runs$r12_check$model$predictors, "ten")
  expect_equal(plan$comparisons[1:7, ], us$comparisons)
  expect_equal(as.list(plan$comparisons[8, ]),
               list(better = "r12_check", than = "r01_pooled", question = "Why?", interval = 0.9,
                    decides = FALSE, planned = FALSE))
  expect_error(later(run, comparison("r12_check", ", decides: true")), "later comparison 1.*decides")
  expect_error(later(run, comparison("r13_check")), "later comparison 1.*r13_check")
  expect_error(later(sub("r12_check", "r08_report_pooled", run)), "r08_report_pooled is there twice")
  # what was planned cannot be about a run that was added later
  expect_error(read_plan(edited_plan("01_us_models", function(lines) {
    c(sub("than: r04_varying_precision", "than: r12_check", lines), run)
  })), "comparison 5: there is no planned run r12_check")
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
  expect_named(info, c("plan", "run", "report", "date", "seconds_sampling", "seconds_total", "cores_used",
                       "commit", "versions", "machine"))
  expect_equal(info[c("plan", "run", "report")],
               list(plan = "02_california_location", run = "r05_report_gaussian_process", report = TRUE))
  expect_match(info$date, "^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9:]{8}Z$")
  expect_equal(info$seconds_sampling, 12.5)
  expect_gte(info$seconds_total, 0.2)
  expect_equal(info$cores_used, 4)   # one per chain, however many the computer has
  expect_equal(info$commit, "1ebd188")
  expect_named(info$versions, c("R", "brms", "rstan", "StanHeaders", "loo", "posterior", "mgcv"))
  expect_equal(info$versions$brms, as.character(packageVersion("brms")))
  expect_named(info$machine, c("system", "cpu"))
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
  for (file in run$paths[c("pointwise", "pointwise_kfold")]) writeLines("rate", file)
  for (folder in run$paths[c("saved_refits", "saved_folds")]) {
    dir.create(folder)
    writeLines("a refit", file.path(folder, "without_1.rds"))
  }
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

test_that("a run that another job finished in the meantime is not overwritten", {
  out <- withr::local_tempdir()
  folder <- file.path(out, "r01_pooled")
  without_stan(fit_model = function(spec, sampling, prior_only = FALSE) {
    for (file in c("diagnostics.json", "run_info.json")) writeLines("other job", file.path(folder, file))
    simulated_fit()
  })
  expect_error(fit_run(us, "r01_pooled", out_dir = out), "r01_pooled is already fitted")
  expect_equal(readLines(file.path(folder, "diagnostics.json")), "other job")
  expect_equal(readLines(file.path(folder, "run_info.json")), "other job")
  expect_false(file.exists(file.path(folder, "draws.rds")))
})

test_that("whatever can fail without the fit fails before sampling", {
  sampled <- FALSE
  record <- function(spec, sampling, prior_only = FALSE) {
    sampled <<- TRUE
    simulated_fit()
  }
  for (commit in list("unknown", "", character())) {
    out <- withr::local_tempdir()
    without_stan(fit_model = record, git_describe = function(...) commit)
    expect_error(fit_run(us, "r01_pooled", out_dir = out), "COMMIT")
    expect_length(list.files(out), 0)
  }
  local({
    without_stan(fit_model = record, machine_info = function() stop("no machine"))
    expect_error(fit_run(us, "r01_pooled", out_dir = withr::local_tempdir()), "no machine")
  })
  expect_false(sampled)
})

# what fit_run() gives to brms::brm(), which is replaced by a recorder
arguments_for_brm <- function(plan, label) {
  known <- names(formals(brms::brm))
  recorded <- NULL
  # check_priors() has its own tests and takes most of the time
  without_stan(model_spec = model_spec, fit_model = fit_model, check_priors = function(spec) character())
  local_mocked_bindings(brm = function(formula, ...) {
    recorded <<- list(formula = formula, ...)
    posterior::as_draws_array(array(0, c(10, list(...)$chains, 1), list(NULL, NULL, "b_Intercept")))
  }, .package = "brms")
  fit_run(plan, label, out_dir = withr::local_tempdir())
  # brm() hands an argument that it does not know to Stan, which ignores it
  expect_length(setdiff(names(recorded), known), 0)
  recorded
}

test_that("brms::brm gets the model, the priors, the data and the sampler settings of the plan", {
  # so that no value is by accident the default of brms, such as half of the iterations as warm-up
  other <- list(chains = 3, iter = 3000, warmup = 1000, adapt_delta = 0.97, max_treedepth = 11, seed = 7)
  us$runs$r06_hierarchical$sampling <- read_settings("sampling", changes = other)
  five <- "PctKids2Par + PctIlleg + PctFam2Par + racePctWhite + PctYoungKids2Par"
  report <- list(chains = 4, iter = 4000, warmup = 2000, adapt_delta = 0.8, max_treedepth = 10, seed = 42)
  cases <- list(
    list(plan = us, label = "r06_hierarchical", rows = 1994, family = "beta", sampling = other,
         mean = paste0("rate ~ ", five, " + (1 + ", five, " | state)"), dpars = character(),
         priors = c("normal(-1.4, 1)", "normal(0, 4)", "gamma(2, 0.1)", "exponential(3)")),
    list(plan = us, label = "r10_report_zero_one_inflated", rows = 1994, family = "zero_one_inflated_beta",
         sampling = replace(report, c("iter", "warmup", "max_treedepth"), list(8000, 4000, 12)),
         mean = paste("rate ~", five), dpars = paste(c("phi", "zoi", "coi"), "~", five),
         priors = c("normal(-1.4, 0.1)", rep("normal(0, 4)", 4))),
    list(plan = california, label = "r03_gaussian_process", rows = 278, family = "beta",
         sampling = replace(report, "adapt_delta", 0.95),
         mean = paste("rate ~ gp(east, north, scale = FALSE) +", five), dpars = character(),
         priors = c("normal(-1, 1)", "normal(0, 2)", "gamma(2, 0.1)", "exponential(1)",
                    "inv_gamma(1.256, 0.258)")),
    list(plan = california, label = "r06_shuffled_positions", rows = 278, family = "beta",
         sampling = replace(report, "adapt_delta", 0.95),
         mean = paste("rate ~ gp(east, north, scale = FALSE) +", five), dpars = character(),
         priors = c("normal(-1, 1)", "normal(0, 2)", "gamma(2, 0.1)", "exponential(1)",
                    "inv_gamma(1.256, 0.258)")),
    list(plan = california, label = "r04_report_splines", rows = 278, family = "beta", sampling = report,
         mean = paste("rate ~ s(latitude_original_scaled, bs = \"cs\", k = 10) +",
                      "s(longitude_original_scaled, bs = \"cs\", k = 10) +", five), dpars = character(),
         priors = c("normal(-1, 0.1)", "normal(0, 1)", "gamma(4, 0.5)", "exponential(500)")))
  text <- function(formula) gsub("\\s+", " ", paste(deparse(formula), collapse = " "))
  for (case in cases) {
    given <- arguments_for_brm(case$plan, case$label)
    planned <- all_runs(case$plan)[[case$label]]
    expect_equal(text(given$formula$formula), case$mean, info = case$label)
    expect_equal(unname(vapply(given$formula$pforms, text, "")), case$dpars, info = case$label)
    expect_equal(given$family$family, case$family, info = case$label)
    expect_equal(given$prior$prior, case$priors, info = case$label)
    expect_equal(nrow(given$data), case$rows, info = case$label)
    expect_equal(given$data, model_spec(planned$model)$data, info = case$label)
    sampler <- c(given[c("chains", "iter", "warmup")], given$control, given["seed"])
    expect_equal(sampler, case$sampling, info = case$label)
    expect_equal(given$cores, given$chains, info = case$label)
    expect_equal(given$sample_prior, "no", info = case$label)
  }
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
  changed("sampling", "adapt_delta", 0.97)
  message <- conditionMessage(expect_error(check_run(us, "r06_hierarchical", out_dir = out)))
  expect_match(message, "prior_b is normal(0, 2)", fixed = TRUE)
  planned <- us$runs$r06_hierarchical$sampling$adapt_delta   # not a number: a second attempt changes it
  expect_match(message, paste("adapt_delta is 0.97, but the plan has", planned), fixed = TRUE)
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

# --- comparisons of a plan

# all runs of the California plan, evaluated; `better` are the runs whose scores are higher, and by how much.
# `...` are changes of the metrics of single runs, by label; `failed` did not pass the convergence check
evaluated_plan <- function(better = list(), ..., folds = list(), failed = character(),
                           out = withr::local_tempdir(.local_envir = parent.frame())) {
  metrics <- list(...)
  for (label in names(all_runs(california))) {
    more <- if (label %in% names(better)) better[[label]] else 0
    recorded_run(california, label, out, scores = scores_of(california, more), folds = folds[[label]],
                 metrics = as.list(metrics[[label]]), passed = !label %in% failed)
  }
  out
}

test_that("comparison.json has every comparison with its result, the planned ones first", {
  local_mocked_bindings(git_describe = function(...) "1ebd188", .package = "crimebayes")
  out <- evaluated_plan(better = list(r02_splines = 0.5), r03_gaussian_process = list(high_k = 3))
  # scores that do not differ by the same number everywhere, so that there is a standard error
  scores <- scores_of(california)
  scores$score <- scores$score + rep(c(1, 2), 15)
  recorded_run(california, "r03_gaussian_process", out, scores = scores, metrics = list(high_k = 3))
  record <- compare_plan(california, out)
  written <- read_record(file.path(out, "comparison.json"))
  expect_equal(written, record, tolerance = 1e-14)
  expect_equal(written[c("plan", "statement", "statement_shown", "commit")],
               list(plan = "02_california_location", statement = california$statement, statement_shown = TRUE,
                    commit = "1ebd188"))
  table <- written$comparisons
  expect_named(table, c("better", "than", "question", "interval", "decides", "planned", "difference", "se",
                        "low", "high", "factor", "shown", "marked", "scores", "high_k_better", "high_k_than",
                        "refits_not_converged_better", "refits_not_converged_than"))
  expect_equal(table[names(california$comparisons)], california$comparisons)
  expect_equal(table$planned, c(TRUE, TRUE, TRUE, FALSE, FALSE))
  expect_equal(table$difference, c(15, 45, 30, 45, 0))
  # 30 differences of 1 or 2; the interval of the second comparison has 97.5 %, that of the third 95 %
  se <- sqrt(30) * sd(rep(1:2, 15))
  expect_equal(table$se[2:3], c(se, se))
  expect_equal(table$low[2:3], c(45 - 2.241403 * se, 30 - 1.959964 * se), tolerance = 1e-6)
  expect_equal(table$factor, exp(c(0.5, 1.5, 1, 1.5, 0)))
  expect_equal(table$high_k_better, c(0, 3, 3, 3, 0))
  expect_equal(table$high_k_than, rep(0, 5))
  expect_equal(table$scores, rep("importance_sampling", 5))
})

test_that("the later comparisons change nothing about the planned ones and the statement", {
  local_mocked_bindings(git_describe = function(...) "1ebd188", .package = "crimebayes")
  as_planned <- california
  as_planned$later_runs <- list()
  as_planned$comparisons <- california$comparisons[california$comparisons$planned, ]
  # the later run is better than all others, or worse
  for (more in c(3, -3)) {
    out <- evaluated_plan(better = list(r06_shuffled_positions = more))
    record <- compare_plan(california, out)
    before <- compare_plan(as_planned, out)
    expect_identical(record$comparisons[1:3, ], before$comparisons)
    expect_false(record$statement_shown)
    expect_equal(record$comparisons$shown, c(FALSE, FALSE, FALSE, TRUE, TRUE))
  }
})

test_that("the statement is shown if one deciding comparison is shown to be better, not worse", {
  local_mocked_bindings(git_describe = function(...) "1ebd188", .package = "crimebayes")
  verdict <- function(...) {
    record <- compare_plan(california, evaluated_plan(...))
    c(record$statement_shown, record$comparisons$shown[record$comparisons$planned])
  }
  expect_equal(verdict(better = list(r03_gaussian_process = 1)), c(TRUE, FALSE, TRUE, TRUE))
  # both are shown to be worse than the model without a location; that the process is better than the splines
  # does not decide
  expect_equal(verdict(better = list(r01_no_location = 2, r03_gaussian_process = 1)),
               c(FALSE, TRUE, TRUE, TRUE))
  expect_equal(verdict(), c(FALSE, FALSE, FALSE, FALSE))
  # a run that did not converge shows nothing
  expect_equal(verdict(better = list(r03_gaussian_process = 1), failed = "r03_gaussian_process"),
               c(FALSE, FALSE, FALSE, FALSE))
  both <- list(r02_splines = 1, r03_gaussian_process = 1)
  expect_equal(verdict(better = both, failed = "r03_gaussian_process"), c(TRUE, TRUE, FALSE, FALSE))
})

test_that("as soon as one corrected run needs folds, all corrected runs do", {
  local_mocked_bindings(git_describe = function(...) "1ebd188", .package = "crimebayes")
  many <- list(high_k = 119, needs_kfold = TRUE)
  folds <- list(r03_gaussian_process = scores_of(california, 2), r02_splines = scores_of(california, 1),
                r06_shuffled_positions = scores_of(california), r01_no_location = scores_of(california))
  out <- evaluated_plan(r03_gaussian_process = many, folds = folds[1:3])
  # some of the comparisons would be possible
  expect_error(compare_plan(california, out), paste0("refits in r03_gaussian_process: .*missing for ",
                                                     "r01_no_location. Run: .*--out ", out, " --kfold"))
  expect_false(file.exists(file.path(out, "comparison.json")))
  record <- compare_plan(california, evaluated_plan(r03_gaussian_process = many, folds = folds))
  expect_equal(record$comparisons$scores, rep("kfold", 5))
  expect_equal(record$comparisons$difference, c(30, 60, 30, 60, 0))
  # one corrected run with folds is enough, even if none needs them: a plan has one kind of score
  out <- evaluated_plan(folds = folds[2])
  expect_error(compare_plan(california, out), paste0(
    "fold scores in r02_splines: .*missing for r01_no_location, r03_gaussian_process, ",
    "r06_shuffled_positions. Run: .*--out ", out, " --kfold"))
  expect_equal(compare_plan(california, evaluated_plan(folds = folds))$comparisons$scores, rep("kfold", 5))
  # a run that was added later is no exception, whether it lacks the folds or asks for them
  expect_error(compare_plan(california, evaluated_plan(folds = folds[-3])),
               "missing for r06_shuffled_positions")
  expect_error(compare_plan(california, evaluated_plan(r06_shuffled_positions = many)),
               "refits in r06_shuffled_positions: .*missing for r01_no_location, r02_splines")
  # the report's runs trigger nothing
  expect_no_error(compare_plan(california, evaluated_plan(r05_report_gaussian_process = many)))
})

test_that("a plan is compared only if all of its runs are there and fitted as planned", {
  out <- evaluated_plan()
  unlink(open_run(file.path(out, "r05_report_gaussian_process"))$paths$metrics)
  unlink(file.path(out, "r02_splines"), recursive = TRUE)
  expect_error(compare_plan(california, out), paste0(
    "r02_splines, r05_report_gaussian_process. Run: Rscript scripts/run_hypothesis.R ",
    "experiments/02_california_location --out ", out))
  out <- evaluated_plan()
  write_settings(read_settings("model"), open_run(file.path(out, "r04_report_splines"))$paths$model)
  expect_error(compare_plan(california, out), "r04_report_splines .* fitted with other settings")
  # also the run that was added later
  out <- evaluated_plan()
  unlink(file.path(out, "r06_shuffled_positions"), recursive = TRUE)
  expect_error(compare_plan(california, out), "not fitted and evaluated in .*: r06_shuffled_positions. Run: ")
})
