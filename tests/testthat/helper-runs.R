# Run folders as in a fresh clone: made-up records and no fit.rds. Nothing is compiled or sampled.
#   plan <- plan_of("01_us_models")
#   recorded_run(plan, "r01_pooled", out)                             # a fitted run
#   recorded_run(plan, "r01_pooled", out, scores = scores_of(plan))   # and evaluated

plan_of <- function(name) read_plan(file.path(read_settings("paths")$experiments_dir, name))

# The table "us" or "california". Each file is read once, when a test first asks for it: the tests need them
# many times.
data_read <- new.env()
data_once <- function(name) {
  if (is.null(data_read[[name]])) data_read[[name]] <- load_data(name)
  data_read[[name]]
}
data_of <- function(plan) data_once(plan$runs[[1]]$model$data)

# For the rest of a test file, load_data() gives the tables that were read once. Not for tests of the reading
# itself, or in another project.
keep_data_in_memory <- function(.env = parent.frame()) {
  for (name in c("us", "california")) data_once(name)
  local_mocked_bindings(load_data = function(data) data_read[[data]], .package = "crimebayes", .env = .env)
}

# For the rest of a test, configs/evaluation.yaml has another `interval`
with_interval <- function(interval, .env = parent.frame()) {
  settings <- read_settings
  local_mocked_bindings(read_settings = function(section, ...) {
    if (section != "evaluation") return(settings(section, ...))
    settings(section, changes = list(interval = interval))
  }, .package = "crimebayes", .env = .env)
}

# Made-up scores of the communities of a plan. `better` is added to every score, on average.
scores_of <- function(plan, better = 0, communities = 30) {
  table <- data_of(plan)[seq_len(communities), ]
  withr::with_seed(1, {
    predicted <- 0.2 + 0.4 * table$rate
    data.frame(community = table$community, rate = table$rate, score = rnorm(communities, -4) + better,
               elpd = rnorm(communities), pareto_k = 0.1, refitted = FALSE, predicted = predicted,
               lower = predicted / 2, upper = (1 + predicted) / 2)
  })
}

# The folder <out>/<label> with the settings of the plan. `draws` is the table of draws.rds. `scores` are the
# scores of importance sampling, `folds` those of the cross-validation; `metrics` changes the record.
recorded_run <- function(plan, label, out, draws = NULL, scores = NULL, folds = NULL, metrics = list(),
                         passed = TRUE) {
  planned <- find_run(plan, label)
  run <- open_run(file.path(out, label))
  dir.create(file.path(run$folder, "evaluation"), recursive = TRUE, showWarnings = FALSE)
  write_settings(planned$model, run$paths$model)
  write_settings(planned$sampling, run$paths$sampling)
  if (!is.null(draws)) saveRDS(draws, run$paths$draws)
  write_record(list(max_rhat = 1.002, worst_rhat = "phi", min_bulk_ess = 900, worst_bulk_ess = "phi",
                    min_tail_ess = 950, worst_tail_ess = "b_Intercept", divergent = 0, passed = passed),
               run$paths$diagnostics)
  write_record(list(plan = plan$name, run = label, report = label %in% names(plan$report_runs)),
               run$paths$info)
  if (!is.null(scores)) {
    write_table(scores, run$paths$pointwise)
    record <- c(summarise_scores(scores), list(passed = passed, high_k = 0, needs_kfold = FALSE,
                                               max_refits = 20, refits_not_converged = 0))
    write_record(utils::modifyList(record, metrics), run$paths$metrics)
  }
  if (!is.null(folds)) {
    write_table(folds, run$paths$pointwise_kfold)
    write_record(c(summarise_scores(folds), list(folds = 10, seed = 42, refits_not_converged = 0)),
                 run$paths$metrics_kfold)
  }
  open_run(run$folder)
}
