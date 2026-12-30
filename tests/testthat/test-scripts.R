# Tests of scripts/{fit,evaluate,run_hypothesis}.R and of their arguments. The functions of a script are
# called in this process, with made-up run folders. Only the slow test at the end starts the scripts as a user
# does: it fits, evaluates and compares two small models of 60 communities.
#   Rscript -e 'pkgload::load_all(quiet = TRUE); testthat::test_file("tests/testthat/test-scripts.R")'

us <- plan_of("01_us_models")
california <- plan_of("02_california_location")

# the functions of a script; its last lines, which call main(), run only in a process of its own
script <- function(name) {
  functions <- new.env()
  sys.source(file.path(project_root(), "scripts", name), functions)
  functions
}
# main(args) in the project root, where a user starts the scripts
started <- function(name) {
  main <- script(name)$main
  function(args) withr::with_dir(project_root(), main(args))
}
run_hypothesis <- started("run_hypothesis.R")
evaluate <- started("evaluate.R")
fit <- started("fit.R")

# the commands that run_hypothesis.R prints, without "$ " and the path of Rscript
listed <- function(...) {
  lines <- capture.output(run_hypothesis(c(..., "--dry-run")))
  sub("^\\$ \\S*Rscript (--no-init-file )?", "", lines)
}

test_that("--dry-run lists the fit and the evaluation of every unfinished run, nothing for finished ones", {
  out <- withr::local_tempdir()
  recorded_run(us, "r01_pooled", out, scores = scores_of(us))
  recorded_run(us, "r02_pooled_ten", out)
  others <- setdiff(names(all_runs(us)), c("r01_pooled", "r02_pooled_ten"))
  evaluation <- function(label) paste0("scripts/evaluate.R ", out, "/", label, " --cores 8")
  both <- function(label) {
    fit <- paste("scripts/fit.R --name", label, "--plan experiments/01_us_models --out", out)
    c(fit, evaluation(label))
  }
  before <- list.files(out, recursive = TRUE)
  expect_equal(listed(us$folder, "--out", out, "--cores", "8"),
               c(evaluation("r02_pooled_ten"), unlist(lapply(others, both))))
  expect_equal(list.files(out, recursive = TRUE), before)
  # one run only, corrected or of the report
  expect_equal(listed(us$folder, "--out", out, "--cores", "8", "--only", "r08_report_pooled"),
               both("r08_report_pooled"))
  expect_equal(listed(us$folder, "--out", out, "--only", "r01_pooled"),
               "nothing to do: every run is fitted and evaluated")
})

test_that("without --out the runs belong into the folder of the plan", {
  plan <- "experiments/02_california_location"
  expect_equal(listed(plan, "--out", california$folder), listed(plan))
  expect_no_match(listed(plan), "--out")
})

test_that("--only with an unknown label stops and lists the labels", {
  for (more in list(character(), "--kfold")) {
    expect_error(run_hypothesis(c(us$folder, "--only", "r01_poold", "--dry-run", more)),
                 "r01_poold.*r01_pooled, .*r11_report_hierarchical")
  }
})

test_that("results made with other settings than the plan has stop the script", {
  out <- withr::local_tempdir()
  run <- recorded_run(us, "r01_pooled", out, scores = scores_of(us))
  write_settings(read_settings("model", changes = list(prior_b = "normal(0, 1)")), run$paths$model)
  expect_error(run_hypothesis(c(us$folder, "--out", out, "--dry-run")), "prior_b is normal\\(0, 1\\)")
})

test_that("a run that was added later is fitted and evaluated like the others, after them", {
  out <- withr::local_tempdir()
  steps <- c(paste("scripts/fit.R --name r06_shuffled_positions --plan experiments/02_california_location",
                   "--out", out),
             paste0("scripts/evaluate.R ", out, "/r06_shuffled_positions --cores 4"))
  expect_equal(tail(listed(california$folder, "--out", out), 2), steps)
  expect_equal(listed(california$folder, "--out", out, "--only", "r06_shuffled_positions"), steps)
})

test_that("--kfold lists the corrected runs without fold scores", {
  out <- withr::local_tempdir()
  for (label in names(corrected_runs(california))) recorded_run(california, label, out)
  recorded_run(california, "r02_splines", out, folds = scores_of(california))
  command <- function(label) paste0("scripts/evaluate.R ", out, "/", label, " --cores 4 --kfold")
  expect_equal(listed(california$folder, "--out", out, "--kfold"),
               command(c("r01_no_location", "r03_gaussian_process", "r06_shuffled_positions")))
  expect_equal(listed(california$folder, "--out", out, "--kfold", "--only", "r03_gaussian_process"),
               command("r03_gaussian_process"))
  # the report's runs get no folds, and folds need a fit
  expect_error(run_hypothesis(c(california$folder, "--out", out, "--kfold", "--only", "r04_report_splines")),
               "r04_report_splines.*report.*r01_no_location, r02_splines, r03_gaussian_process, r06_shuffled")
  expect_error(run_hypothesis(c(us$folder, "--out", out, "--kfold")), "r01_pooled is not fitted")
})

test_that("every step is printed before it runs, and a failing one stops the script", {
  functions <- script("run_hypothesis.R")
  folder <- file.path(withr::local_tempdir(), "with a space")
  dir.create(folder)
  make <- function(name) {
    c(functions$rscript(), "-e", paste0("invisible(file.create('", file.path(folder, name), "'))"))
  }
  steps <- list(make("first"), c(functions$rscript(), "-e", "quit(status = 3)"), make("last"))
  printed <- capture.output(expect_error(functions$run_steps(steps), "failed: .*quit.status = 3"))
  expect_equal(list.files(folder), "first")
  expect_length(grep("^\\$ ", printed), 2)
  # a printed command works when it is copied
  again <- file.path(folder, "first")
  file.remove(again)
  system(sub("^\\$ ", "", grep("first", printed, value = TRUE)), ignore.stdout = TRUE)
  expect_true(file.exists(again))
})

test_that("--compare writes the record and the figure, and prints what decides", {
  out <- withr::local_tempdir()
  for (label in names(all_runs(california))) {
    recorded_run(california, label, out, scores = scores_of(california, better = label == "r02_splines"))
  }
  printed <- capture.output(run_hypothesis(c(california$folder, "--out", out, "--compare")))
  expect_true(read_record(file.path(out, "comparison.json"))$statement_shown)
  result <- function(pair) sub("^.*, ", "", grep(paste0("^", pair, ":"), printed, value = TRUE))
  expect_equal(result("r02_splines - r01_no_location"), "shown better")
  expect_equal(result("r03_gaussian_process - r02_splines"), "shown worse")
  expect_equal(result("r03_gaussian_process - r01_no_location"), "not shown")
  # the later ones say that they are
  expect_equal(result("r03_gaussian_process - r06_shuffled_positions .added later."), "not shown")
  expect_length(grep("added later", printed), 2)
  expect_match(printed, "Statement shown", all = FALSE)
  expect_gt(file.size(file.path(out, "differences.png")), 5000)
  # it is about the whole plan
  expect_error(run_hypothesis(c(california$folder, "--compare", "--only", "r02_splines")), "whole plan")
})

test_that("--compare stops without fold scores and prints the command for them", {
  out <- withr::local_tempdir()
  for (label in names(all_runs(california))) {
    many <- if (label == "r03_gaussian_process") list(high_k = 21, needs_kfold = TRUE) else list()
    recorded_run(california, label, out, scores = scores_of(california), metrics = many)
  }
  message <- conditionMessage(expect_error(run_hypothesis(c(california$folder, "--out", out, "--compare"))))
  command <- regmatches(message, regexpr("scripts/run_hypothesis.R .*--kfold", message))
  expect_equal(command, paste("scripts/run_hypothesis.R experiments/02_california_location --out", out,
                              "--kfold"))
  # the command does what is needed
  expect_length(do.call(listed, as.list(strsplit(command, " ")[[1]][-1])), 4)
  expect_false(file.exists(file.path(out, "comparison.json")))
})

test_that("evaluate.R without fit.rds says how to get one", {
  out <- withr::local_tempdir()
  run <- recorded_run(us, "r01_pooled", out, scores = scores_of(us))
  before <- tools::md5sum(list.files(out, recursive = TRUE, full.names = TRUE))
  for (more in list(character(), "--kfold")) {
    message <- conditionMessage(expect_error(evaluate(c(run$folder, more))))
    expect_match(message, "fits are not in git")
  }
  command <- "Rscript scripts/run_hypothesis.R experiments/01_us_models --only r01_pooled --out FOLDER"
  expect_match(message, command, fixed = TRUE)
  # the records stay as they are, and the command fits the run again
  expect_equal(tools::md5sum(list.files(out, recursive = TRUE, full.names = TRUE)), before)
  words <- strsplit(sub("FOLDER", file.path(out, "again"), command), " ")[[1]]
  expect_match(do.call(listed, as.list(words[-(1:2)])), "^scripts/(fit|evaluate).R")
  expect_error(evaluate(file.path(out, "r02_pooled_ten")), "r02_pooled_ten is not fitted")
})

# what fit.R gives to fit_into(), which would sample
fitted_with <- function(...) {
  given <- NULL
  local_mocked_bindings(fit_into = function(folder, model, sampling, about) {
    given <<- list(folder = folder, model = model, sampling = sampling, about = about)
    recorded_run(us, "r01_pooled", withr::local_tempdir(.local_envir = parent.frame(3)))
  }, .package = "crimebayes")
  capture.output(fit(c(...)))
  given
}

test_that("fit.R fits a single model outside the plans", {
  given <- fitted_with("--name", "test_1", "--set", "predictors=ten", "--set", "iter=500",
                       "--set", "warmup=250")
  expect_equal(given$folder, file.path(project_root(), "runs", "test_1"))
  expect_equal(given$model, read_settings("model", changes = list(predictors = "ten")))
  expect_equal(given$sampling, read_settings("sampling", changes = list(iter = 500, warmup = 250)))
  expect_equal(given$about, list(run = "test_1", report = FALSE))
  expect_error(fitted_with("--name", "a", "--set", "predictor=ten"), "predictor;.*predictors.*adapt_delta")
  expect_error(fitted_with("--name", "../a"), "name")
  expect_error(fitted_with("--set", "iter=500"), "--name")
})

test_that("fit.R fits a run of a plan as the plan says", {
  given <- fitted_with("--name", "r06_hierarchical", "--plan", us$folder, "--out", "elsewhere")
  expect_equal(given$folder, "elsewhere/r06_hierarchical")
  expect_equal(given[c("model", "sampling")], us$runs$r06_hierarchical[c("model", "sampling")])
  expect_equal(given$about, list(plan = "01_us_models", run = "r06_hierarchical", report = FALSE))
  expect_error(fitted_with("--name", "r01_pooled", "--plan", us$folder, "--set", "iter=500"), "--set")
  expect_error(fitted_with("--name", "test_1", "--out", "elsewhere"), "--plan")
})

test_that("wrong arguments stop with the reason and the usage of the script", {
  wrong <- function(reason, ...) {
    expect_error(run_hypothesis(c(...)), paste0(reason, ".*Usage: Rscript scripts/run_hypothesis.R"))
  }
  wrong("<plan> is missing", character())
  wrong("too many: b", "a", "b")
  wrong("no option --onyl", "a", "--onyl", "r01")
  wrong("--only needs a value", "a", "--only")
  wrong("--only needs a value", "a", "--only", "--dry-run")
  wrong("--only is there twice", "a", "--only", "r01", "--only", "r02")
  wrong("--cores must be a whole number", "a", "--cores", "many")
  wrong("--cores must be a whole number", "a", "--cores", "0")
  expect_error(fit("r01_pooled"), "too many: r01_pooled")
})

test_that("a printed command has quotes where the shell needs them", {
  expect_equal(shell_line(c("Rscript", "a b/run.R", "--set", "prior_b=normal(0, 1)", "--out", "/tmp/x_1.2")),
               "Rscript 'a b/run.R' --set 'prior_b=normal(0, 1)' --out /tmp/x_1.2")
})

# A copy of the project in a temporary folder: 60 communities of California, short chains, 2 folds, and a plan
# with two models. Nothing of it is written into the real project.
small_project <- function(.env = parent.frame()) {
  project <- file.path(withr::local_tempdir(.local_envir = .env), "small project")
  dir.create(project)
  needed <- c("DESCRIPTION", "NAMESPACE", "R", "scripts", "configs", "data")
  file.copy(file.path(project_root(), needed), project, recursive = TRUE)
  writeLines("1ebd188", file.path(project, "COMMIT"))
  write_table(load_data("california")[1:60, ], file.path(project, "data/processed/california.csv"))
  configure <- function(section, ...) {
    write_settings(read_settings(section, changes = list(...)),
                   file.path(project, "configs", paste0(section, ".yaml")))
  }
  configure("sampling", iter = 200, warmup = 100)
  # chains so short do not pass the real check, and a second attempt would take long
  configure("evaluation", rhat_max = 2, ess_min = 1, second_iter = 200, second_warmup = 100, folds = 2)
  dir.create(file.path(project, "experiments/01_small"), recursive = TRUE)
  writeLines(c(
    "statement: The location helps.",
    "common: {data: california, prior_intercept: \"normal(-1, 1)\", prior_b: \"normal(0, 2)\"}",
    "runs:",
    "  r01_no_location: {what: without a location}",
    "  r02_splines: {what: with splines, model: {location: splines}}",
    "report_runs: {}",
    "comparisons:",
    "  - {better: r02_splines, than: r01_no_location, question: \"?\", interval: 0.95, decides: true}"),
    file.path(project, "experiments/01_small/hypothesis.yaml"))
  project
}

test_that("the whole chain: small models are fitted, evaluated, cross-validated and compared", {
  skip_if_not_slow()
  project <- small_project()
  withr::local_envvar(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  withr::local_dir(project)
  log <- file.path(project, "steps.log")
  rscript <- function(...) {
    lines <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(c(...)), stdout = TRUE,
                                      stderr = log))
    if (!is.null(attr(lines, "status"))) stop(paste(c(lines, tail(readLines(log), 20)), collapse = "\n"))
    lines
  }
  plan <- c("scripts/run_hypothesis.R", "experiments/01_small")
  commands <- function(lines) grep("^\\$ ", lines, value = TRUE)
  planned <- commands(rscript(plan, "--dry-run"))
  expect_length(planned, 4)
  expect_false(dir.exists("experiments/01_small/r01_no_location"))
  # each command as announced
  expect_equal(commands(rscript(plan)), planned)
  expect_equal(rscript(plan), "nothing to do: every run is fitted and evaluated")
  runs <- lapply(file.path(project, "experiments/01_small", c("r01_no_location", "r02_splines")), open_run)
  pngs <- c("trace.png", "predictive.png", "residuals.png")
  for (run in runs) {
    expect_equal(run$info$commit, "1ebd188")
    expect_equal(run$metrics$communities, 60)
    expect_gt(min(file.size(file.path(run$folder, "evaluation", pngs))), 5000)
    shares <- read.csv(run$paths$predictive)
    expect_equal(c(sum(shares$observed), sum(shares$predicted)), c(1, 1))
  }
  # the effect of the location is the sum of the two splines of brms
  fit <- load_fit(runs[[2]])
  splines <- brms::posterior_smooths(fit, "s(east, bs = \"cs\", k = 10)") +
    brms::posterior_smooths(fit, "s(north, bs = \"cs\", k = 10)")
  effect <- read.csv(runs[[2]]$paths$location_effect)
  expect_equal(effect$community, load_data("california")$community)
  expect_equal(effect$mean, colMeans(splines), tolerance = 1e-10)
  expect_equal(effect$sd, apply(splines, 2, sd), tolerance = 1e-10)
  # and the residuals of the record are those of the posterior mean of brms
  published <- read.csv(runs[[2]]$paths$pointwise)$rate
  residual <- published - colMeans(brms::posterior_epred(fit))
  slopes <- read_record(runs[[2]]$paths$residual_slope)
  expect_equal(slopes$over_published, cov(residual, published) / var(published), tolerance = 1e-10)
  expect_gt(file.size(file.path(runs[[2]]$folder, "evaluation/california.png")), 5000)
  expect_false(file.exists(file.path(runs[[1]]$folder, "evaluation/california.png")))

  expect_length(commands(rscript(plan, "--kfold")), 2)
  expect_match(rscript(plan, "--compare"), "^Statement (not )?shown: The location helps.$", all = FALSE)
  record <- read_record("experiments/01_small/comparison.json")
  expect_equal(record$comparisons$scores, "kfold")
  folds <- lapply(runs, function(run) read.csv(run$paths$pointwise_kfold)$score)
  expect_equal(record$comparisons$difference, sum(folds[[2]] - folds[[1]]))
  expect_gt(file.size("experiments/01_small/differences.png"), 5000)

  # a single model outside the plans, and a wrong setting
  rscript("scripts/fit.R", "--name", "single", "--set", "data=california", "--set", "iter=120",
          "--set", "warmup=60")
  expect_equal(open_run("runs/single")$sampling$iter, 120)
  expect_error(rscript("scripts/fit.R", "--name", "other", "--set", "itr=120"), "no setting itr")
})
