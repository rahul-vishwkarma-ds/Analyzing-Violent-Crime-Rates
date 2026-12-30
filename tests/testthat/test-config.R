# Tests of R/config.R: YAML files <-> checked, read-only settings.
#   Rscript -e 'pkgload::load_all(quiet = TRUE); testthat::test_dir("tests/testthat")'

sections <- c("paths", "data", "model", "sampling", "evaluation")

# a copy of a YAML file of configs/, with the lines changed by `edit`
edited_config <- function(section, edit) {
  file <- withr::local_tempfile(fileext = ".yaml", .local_envir = parent.frame())
  writeLines(edit(readLines(file.path(project_root(), "configs", paste0(section, ".yaml")))), file)
  file
}

test_that("the project root is the folder with DESCRIPTION, searched upwards", {
  root <- project_root()
  expect_true(file.exists(file.path(root, "DESCRIPTION")))
  expect_equal(project_root(file.path(root, "tests", "testthat")), root)
  outside <- withr::local_tempdir()
  expect_error(project_root(outside), "DESCRIPTION")
})

test_that("the default model is the corrected pooled US model with five predictors", {
  model <- read_settings("model")
  expect_s3_class(model, "crime_settings")
  expect_equal(model$data, "us")
  expect_equal(model$predictors, "five")
  expect_equal(model$coordinates, "corrected")
  expect_equal(model$response, "beta")
  expect_equal(model$precision, "constant")
  expect_false(model$state_effects)
  expect_equal(model$location, "none")
  expect_equal(model$spline_knots, 10)
  expect_equal(model$prior_intercept, "normal(-1.4, 1)")
  expect_equal(model$prior_b, "normal(0, 4)")
  expect_equal(model$prior_phi, "gamma(2, 0.1)")
  expect_equal(model$prior_b_dpar, "normal(0, 2)")
  expect_equal(model$prior_sd_state, "exponential(3)")
  expect_equal(model$prior_sds, "exponential(100)")
  expect_equal(model$prior_sdgp, "exponential(1)")
  expect_equal(model$prior_lscale, "inv_gamma(1.256, 0.258)")
  expect_equal(model$lscale_prior_level, "parameter")
})

test_that("sampling, evaluation, data and paths have the values of the design", {
  sampling <- read_settings("sampling")
  keys <- c("chains", "iter", "warmup", "adapt_delta", "max_treedepth", "seed")
  expect_equal(unlist(sampling[keys]),
               c(chains = 4, iter = 4000, warmup = 2000, adapt_delta = 0.95, max_treedepth = 10, seed = 42))
  evaluation <- read_settings("evaluation")
  keys <- c("rhat_max", "ess_min", "pareto_k_max", "max_refits", "folds", "interval", "second_iter",
            "second_warmup", "second_adapt_delta")
  expect_equal(unlist(evaluation[keys]),
               c(rhat_max = 1.01, ess_min = 400, pareto_k_max = 0.7, max_refits = 20, folds = 10,
                 interval = 0.95, second_iter = 8000, second_warmup = 4000, second_adapt_delta = 0.99))
  data <- read_settings("data")
  keys <- c("clamp_epsilon", "correlation_cutoff", "california_code",
            "origin_longitude", "origin_latitude")
  expect_equal(unlist(data[keys]),
               c(clamp_epsilon = 1e-6, correlation_cutoff = 0.7, california_code = 6,
                 origin_longitude = -119.5, origin_latitude = 37))
  paths <- read_settings("paths")
  expect_equal(paths$raw_dir, file.path(project_root(), "data/raw"))
  expect_equal(paths$processed_dir, file.path(project_root(), "data/processed"))
  expect_equal(paths$experiments_dir, file.path(project_root(), "experiments"))
  expect_equal(paths$runs_dir, file.path(project_root(), "runs"))
  expect_equal(paths$report_dir, file.path(project_root(), "report"))
})

test_that("written settings are read back unchanged", {
  for (section in setdiff(sections, "paths")) {
    settings <- read_settings(section)
    file <- withr::local_tempfile(fileext = ".yaml")
    write_settings(settings, file)
    expect_identical(read_settings(section, path = file), settings, info = section)
  }
  file <- withr::local_tempfile(fileext = ".yaml")
  write_settings(read_settings("model", changes = list(state_effects = TRUE)), file)
  expect_true("state_effects: true" %in% readLines(file))
})

test_that("unknown and missing keys stop and are named", {
  extra <- edited_config("sampling", function(lines) c(lines, "chain: 2"))
  expect_error(read_settings("sampling", path = extra), "unknown.*chain")
  short <- edited_config("sampling", function(lines) grep("^seed:", lines, value = TRUE, invert = TRUE))
  expect_error(read_settings("sampling", path = short), "missing.*seed")
  expect_error(read_settings("model", changes = list(predictor = "ten")), "unknown.*predictor")
  expect_error(read_settings("modle"), "modle")
})

test_that("wrong values stop and name the key", {
  wrong <- list(
    list("model", list(data = "texas")), list("model", list(response = "normal")),
    list("model", list(state_effects = "maybe")), list("model", list(spline_knots = 2.5)),
    list("model", list(prior_b = 4)), list("sampling", list(chains = 0)),
    list("sampling", list(adapt_delta = 1)), list("evaluation", list(rhat_max = "low")),
    list("evaluation", list(folds = NULL)), list("data", list(correlation_cutoff = 1.5)))
  for (case in wrong) {
    expect_error(read_settings(case[[1]], changes = case[[2]]), names(case[[2]]), info = deparse(case[[2]]))
  }
  expect_error(read_settings("sampling", changes = list(iter = 1000)), "warmup")
  expect_error(read_settings("evaluation", changes = list(second_iter = 4000)), "second_warmup")
})

test_that("changes replace values in the object and leave the file as it is", {
  file <- file.path(project_root(), "configs", "model.yaml")
  before <- readLines(file)
  changed <- read_settings("model", changes = list(data = "california", prior_b = "normal(0, 2)"))
  expect_equal(changed$data, "california")
  expect_equal(changed$prior_b, "normal(0, 2)")
  expect_identical(readLines(file), before)
  expect_equal(read_settings("model")$data, "us")
})

test_that("KEY=VALUE changes are read as YAML values", {
  expect_equal(parse_changes("iter=500")$iter, 500)
  expect_equal(parse_changes(c("data=california", "state_effects=true", "clamp_epsilon=1e-6")),
               list(data = "california", state_effects = TRUE, clamp_epsilon = 1e-6))
  expect_equal(parse_changes("prior_lscale=inv_gamma(1.256, 0.258)"),
               list(prior_lscale = "inv_gamma(1.256, 0.258)"))
  expect_equal(parse_changes("location=none")$location, "none")
  expect_equal(parse_changes(character(0)), list())
  expect_error(parse_changes("iter"), "KEY=VALUE")
  expect_error(parse_changes("=5"), "KEY=VALUE")
  expect_equal(read_settings("sampling", changes = parse_changes("iter=8000"))$iter, 8000)
})

test_that("settings are read-only", {
  model <- read_settings("model")
  expect_error(model$data <- "california", "read-only")
  expect_error(model[["data"]] <- "california", "read-only")
  expect_error(model["data"] <- list("california"), "read-only")
  expect_equal(model$data, "us")
})

test_that("a change without a name stops instead of being dropped", {
  expect_error(read_settings("sampling", changes = list(1000)), "changes.*name")
  expect_error(read_settings("sampling", changes = list(seed = 1, 1000)), "changes.*name")
})

test_that("an error says that the values come from the file with changes", {
  # a value, the pair warmup/iter and an unknown key can each come from the change and not from the file
  expect_error(read_settings("sampling", changes = list(chains = 0)), "sampling.yaml, with changes: chains")
  expect_error(read_settings("sampling", changes = list(iter = 1000)), "sampling.yaml, with changes: warmup")
  expect_error(read_settings("sampling", changes = list(chain = 2)), "sampling.yaml, with changes: unknown")
  wrong <- edited_config("sampling", function(lines) sub("^chains:.*", "chains: 0", lines))
  message <- conditionMessage(expect_error(read_settings("sampling", path = wrong), "chains"))
  expect_no_match(message, "with changes")
})

test_that("the folders of this computer are never written to a file", {
  file <- withr::local_tempfile(fileext = ".yaml")
  expect_error(write_settings(read_settings("paths"), file), "paths")
  expect_false(file.exists(file))
})
