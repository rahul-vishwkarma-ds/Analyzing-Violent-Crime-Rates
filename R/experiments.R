# A plan says which models are compared, a run folder keeps everything about one fitted model.
#
#   plan <- read_plan("experiments/01_us_models")            # hypothesis.yaml, checked
#   plan$runs$r02_pooled_ten$model                           # the settings of a run: configs/ and its changes
#   run <- fit_run(plan, "r02_pooled_ten")                   # samples, writes the folder r02_pooled_ten/
#   fit_run(plan, "r02_pooled_ten", out_dir = "elsewhere")   # the same in elsewhere/r02_pooled_ten/
#
#   run <- open_run("experiments/01_us_models/r02_pooled_ten")
#   if (is_fitted(run)) run$diagnostics$passed               # also run$model, run$sampling, run$info
#   readRDS(run$paths$draws)
#   check_run(plan, "r02_pooled_ten")                        # stops if it was fitted with other settings
#
#   run <- evaluate_run(run, cores = 4)                      # leave-one-out scores; needs fit.rds
#   run$metrics$score                                        # also read.csv(run$paths$pointwise)
#   if (run$metrics$needs_kfold) evaluate_kfold(run, cores = 16)
#
#   compare_plan(plan)                                       # comparison.json, from the records of all runs
#
# Runs and comparisons that were added after the planned comparisons had been made stand in the plan under
# `later_runs` and `later_comparisons`. They are exploratory: none of them decides on the statement.

PLAN_KEYS <- c("statement", "common", "runs", "report_runs", "comparisons", "later_runs", "later_comparisons")
OPTIONAL_PLAN_KEYS <- c("common", "later_runs", "later_comparisons")
COMPARISON_KEYS <- c("better", "than", "question", "interval", "decides")

# What a run folder holds. run_info.json is written last and marks the fit as finished, metrics.json does the
# same for the evaluation, metrics_kfold.json for the cross-validation. The folders refits/ and refits_kfold/
# exist only until then: they keep the finished refits. Git ignores them and fit.rds.
RUN_FILES <- c(model = "model.yaml", sampling = "sampling.yaml", fit = "fit.rds", draws = "draws.rds",
               diagnostics = "diagnostics.json", info = "run_info.json", pointwise = "pointwise.csv",
               refits = "evaluation/refits.csv", metrics = "evaluation/metrics.json",
               pointwise_kfold = "pointwise_kfold.csv", refits_kfold = "evaluation/refits_kfold.csv",
               metrics_kfold = "evaluation/metrics_kfold.json",
               predictive = "evaluation/predictive.csv",             # these three: see describe_run()
               residual_slope = "evaluation/residual_slope.json",
               location_effect = "evaluation/location_effect.csv",
               saved_refits = "refits", saved_folds = "refits_kfold")

# The results of a plan, next to its run folders
COMPARISON_FILE <- "comparison.json"

# The packages whose versions are recorded
RECORDED_PACKAGES <- c("brms", "rstan", "StanHeaders", "loo", "posterior", "mgcv")

# Stops with the place in the plan if `given` has other keys than `allowed`, or lacks one of `needed`
check_keys <- function(given, allowed, where, needed = allowed) {
  unknown <- setdiff(names(given), allowed)
  missing <- setdiff(needed, names(given))
  if (length(unknown) > 0) stop(where, ": unknown keys: ", paste(unknown, collapse = ", "), call. = FALSE)
  if (length(missing) > 0) stop(where, ": missing keys: ", paste(missing, collapse = ", "), call. = FALSE)
}

# One entry of `runs`, `report_runs` or `later_runs`: its line of text and the full settings, with the changes
# of the plan
planned_run <- function(entry, common, where) {
  check_keys(entry, c("what", "model", "sampling"), where, needed = "what")
  # Of a key that is in both, the last value counts, that of the run. Not modifyList(): it drops an empty
  # value, and read_settings() could not complain about it
  changes <- c(as.list(common), as.list(entry$model))
  tryCatch(
    list(what = entry$what,
         model = read_settings("model", changes = changes),
         sampling = read_settings("sampling", changes = as.list(entry$sampling))),
    error = function(e) stop(where, ": ", conditionMessage(e), call. = FALSE))
}

# The entries of `comparisons` or, if not `planned`, of `later_comparisons`, as a data frame with the columns
# COMPARISON_KEYS and `planned`; `labels` are the runs that they may name. `decides`, whether a comparison
# decides on the statement, is FALSE if the file does not say it. A later one cannot say it.
listed_comparisons <- function(entries, labels, file, planned) {
  needed <- setdiff(COMPARISON_KEYS, "decides")
  rows <- lapply(seq_along(entries), function(i) {
    entry <- entries[[i]]
    where <- paste0(file, if (planned) ", comparison " else ", later comparison ", i)
    check_keys(entry, if (planned) COMPARISON_KEYS else needed, where, needed = needed)
    if (!"decides" %in% names(entry)) entry$decides <- FALSE
    unknown <- setdiff(c(entry$better, entry$than), labels)
    if (length(unknown) > 0) {
      stop(where, ": there is no ", if (planned) "planned ", "run ", paste(unknown, collapse = ", "),
           call. = FALSE)
    }
    if (!a_share$ok(entry$interval)) stop(where, ": interval must be ", a_share$expected, call. = FALSE)
    if (!a_flag$ok(entry$decides)) stop(where, ": decides must be ", a_flag$expected, call. = FALSE)
    data.frame(entry[COMPARISON_KEYS], planned = planned)
  })
  do.call(rbind, rows)
}

#' Read <folder>/hypothesis.yaml. Returns a list of class crime_plan: `name` and `folder` of the plan,
#' `statement`, `runs`, `report_runs` and `later_runs` (by label: `what`, `model`, `sampling`; settings are
#' complete, with the changes of the plan) and `comparisons`, a data frame: first the planned ones, then the
#' later ones, told apart by the column `planned`. A mistake in the file is an error.
read_plan <- function(folder) {
  file <- file.path(folder, "hypothesis.yaml")
  if (!file.exists(file)) stop("no plan: there is no file ", file)
  plan <- yaml::read_yaml(file)
  check_keys(plan, PLAN_KEYS, file, needed = setdiff(PLAN_KEYS, OPTIONAL_PLAN_KEYS))
  planned_labels <- c(names(plan$runs), names(plan$report_runs))
  labels <- c(planned_labels, names(plan$later_runs))
  wrong <- grep("^r[0-9]{2}_[a-z0-9_]+$", labels, value = TRUE, invert = TRUE)
  if (length(wrong) > 0) stop(file, ": a label must look like r01_pooled, not ", wrong[1])
  if (anyDuplicated(labels)) stop(file, ": ", labels[anyDuplicated(labels)], " is there twice")

  runs <- function(entries, common = list()) {
    Map(function(entry, label) planned_run(entry, common, paste0(file, ", ", label)), entries, names(entries))
  }
  # a planned comparison cannot be about a run that was added later
  comparisons <- listed_comparisons(plan$comparisons, planned_labels, file, planned = TRUE)
  if (!any(comparisons$decides)) stop(file, ": no comparison with decides: true decides on the statement")
  later <- listed_comparisons(plan$later_comparisons, labels, file, planned = FALSE)
  folder <- normalizePath(folder)
  structure(list(name = basename(folder), folder = folder, statement = plan$statement,
                 runs = runs(plan$runs, plan$common),        # `common` holds for the corrected models only
                 report_runs = runs(plan$report_runs),
                 later_runs = runs(plan$later_runs, plan$common),
                 comparisons = rbind(comparisons, later)),
            class = "crime_plan")
}

# All runs of a plan, and those with corrected models: a later run is treated like a planned one
all_runs <- function(plan) c(plan$runs, plan$report_runs, plan$later_runs)
corrected_runs <- function(plan) c(plan$runs, plan$later_runs)

# The run `label` of the plan; stops with the list of labels if there is none
find_run <- function(plan, label) {
  runs <- all_runs(plan)
  if (!label %in% names(runs)) {
    stop("no run '", label, "' in ", plan$name, "; there are: ", paste(names(runs), collapse = ", "))
  }
  runs[[label]]
}

#' A run folder as a list of class crime_run: `label`, `folder` and `paths` (of all files a run folder can
#' hold, by the names of RUN_FILES), and what the small records hold: `model`, `sampling`, `diagnostics` and
#' `info` if the run is fitted, `metrics` if it is evaluated, `metrics_kfold` if it has fold scores, NULL
#' otherwise. The folder need not exist.
open_run <- function(folder) {
  folder <- normalizePath(folder, mustWork = FALSE)
  paths <- as.list(setNames(file.path(folder, RUN_FILES), names(RUN_FILES)))
  run <- structure(list(label = basename(folder), folder = folder, paths = paths), class = "crime_run")
  if (is_fitted(run)) {
    run$model <- read_settings("model", path = paths$model)
    run$sampling <- read_settings("sampling", path = paths$sampling)
    run$diagnostics <- read_record(paths$diagnostics)
    run$info <- read_record(paths$info)
  }
  if (is_evaluated(run)) run$metrics <- read_record(paths$metrics)
  if (file.exists(paths$metrics_kfold)) run$metrics_kfold <- read_record(paths$metrics_kfold)
  run
}

# A JSON record as a list; null, which stands for a missing number, becomes NA again
read_record <- function(path) {
  lapply(jsonlite::read_json(path, simplifyVector = TRUE), function(value) if (is.null(value)) NA else value)
}

#' Is the fit finished? run_info.json, the last file of a fit, is there.
is_fitted <- function(run) file.exists(run$paths$info)

#' Is the evaluation finished? evaluation/metrics.json, its last file, is there.
is_evaluated <- function(run) file.exists(run$paths$metrics)

# How to call run_hypothesis.R for a plan, as a line for a message. `...` are its other arguments.
hypothesis_command <- function(plan_folder, ...) {
  shell_line(c("Rscript", "scripts/run_hypothesis.R", relative_to_project(plan_folder), ...))
}

#' The brmsfit of a run. Git ignores it, so it is only on the computer where the run was fitted.
load_fit <- function(run) {
  if (!file.exists(run$paths$fit)) {
    # Another folder: where the records of a finished run are, run_hypothesis.R has nothing to do
    again <- if (!is.null(run$info$plan)) {
      folder <- file.path(read_settings("paths")$experiments_dir, run$info$plan)
      paste0(". To fit it again, in another folder: ",
             hypothesis_command(folder, "--only", run$label, "--out", "FOLDER"))
    }
    stop(run$label, " has no fit.rds here: fits are not in git, only their records are", again)
  }
  readRDS(run$paths$fit)
}

#' Stop if the run `label` in `out_dir` was fitted with other settings than the plan and configs/ have now.
#' The message names every setting that differs.
check_run <- function(plan, label, out_dir = plan$folder) {
  planned <- find_run(plan, label)
  run <- open_run(file.path(out_dir, label))
  if (!is_fitted(run)) stop(label, " is not fitted in ", out_dir)
  differences <- unlist(lapply(c("model", "sampling"), function(section) {
    now <- planned[[section]]
    then <- run[[section]]
    differ <- names(now)[!mapply(function(a, b) isTRUE(all.equal(a, b)), now, then)]
    vapply(differ, function(key) {
      paste0(key, " is ", format(then[[key]]), ", but the plan has ", format(now[[key]]))
    }, "")
  }))
  if (length(differences) > 0) {
    stop(label, " in ", run$folder, " was fitted with other settings: ", paste(differences, collapse = "; "),
         ". Change the settings back, or use another folder")
  }
  invisible(run)
}

#' Fit the run `label` of a plan and write its folder <out_dir>/<label>/ with all records of the fit. Stops if
#' this folder already holds a finished run; the files of an unfinished one are replaced. Stops, too, if there
#' is no commit to record. Returns the crime_run.
fit_run <- function(plan, label, out_dir = plan$folder) {
  planned <- find_run(plan, label)
  fit_into(file.path(out_dir, label), planned$model, planned$sampling,
           about = list(plan = plan$name, run = label, report = label %in% names(plan$report_runs)))
}

stop_if_fitted <- function(run) {
  if (is_fitted(run)) {
    stop(run$label, " is already fitted in ", run$folder, "; delete this folder or use another one")
  }
}

# Fit the model of any settings into a run folder. `about` are the first entries of run_info.json.
fit_into <- function(folder, model, sampling, about = list()) {
  run <- open_run(folder)
  stop_if_fitted(run)
  started <- Sys.time()
  # Before the sampling comes all that does not need the fit: a mistake then costs seconds and not hours, and
  # the commit is that of the code that runs, even if the code changes in the meantime
  commit <- commit_to_record()
  evaluation <- read_settings("evaluation")
  versions <- vapply(RECORDED_PACKAGES, function(name) as.character(utils::packageVersion(name)), "")
  machine <- machine_info()
  spec <- model_spec(model)
  # nothing of an earlier fit may be taken for a result of this one
  unlink(c(unlist(run$paths), file.path(run$folder, "evaluation")), recursive = TRUE)
  dir.create(run$folder, recursive = TRUE, showWarnings = FALSE)
  write_settings(model, run$paths$model)
  write_settings(sampling, run$paths$sampling)

  fit <- fit_model(spec, sampling)
  stop_if_fitted(run)   # another job may have been faster
  saveRDS(fit, run$paths$fit)
  saveRDS(compact_draws(fit), run$paths$draws, compress = "xz")
  write_record(diagnose(fit, evaluation), run$paths$diagnostics)
  info <- list(date = date_to_record(),
               seconds_sampling = round(sampling_seconds(fit), 1),
               seconds_total = round(as.numeric(Sys.time() - started, units = "secs"), 1),
               cores_used = sampling$chains,   # one per chain
               commit = commit,
               versions = as.list(c(R = as.character(getRversion()), versions)),
               machine = machine)
  write_record(c(about, info), run$paths$info)
  open_run(run$folder)
}

#' Score a fitted run and write pointwise.csv, the data frame of score_run(), evaluation/refits.csv, its
#' record of the refits if there were any, and evaluation/metrics.json. Needs fit.rds. The report's runs get
#' no refits. With enough `cores` several refits run at the same time. They are sampled with
#' configs/sampling.yaml, also if the run has more iterations. An evaluation that broke off can be started
#' again: it uses the refits that were finished. A finished evaluation is replaced. Returns the crime_run.
evaluate_run <- function(run, cores = 1) {
  files <- run$paths[c("pointwise", "refits", "metrics", "saved_refits")]
  evaluate_into(run, cores, files, function(fit, spec, evaluation, sampling) {
    refit <- !isTRUE(run$info$report)
    scores <- score_run(fit, spec, evaluation, refit = refit, sampling = sampling, cores = cores,
                        save_in = run$paths$saved_refits)
    high <- length(high_k(scores, evaluation$pareto_k_max))
    refitted <- any(scores$refitted)
    list(scores = scores, about = list(
      passed = run$diagnostics$passed,
      in_sample_log_lik = attr(scores, "in_sample_log_lik"),
      high_k = high, refits = sum(scores$refitted),
      refits_iter = if (refitted) sampling$iter else NA,
      refits_adapt_delta = if (refitted) sampling$adapt_delta else NA,
      needs_kfold = refit && high > evaluation$max_refits,
      pareto_k_max = evaluation$pareto_k_max, max_refits = evaluation$max_refits))
  })
}

#' Score a fitted run by cross-validation, with the number of folds of section evaluation and the seed of the
#' run, and write pointwise_kfold.csv, evaluation/refits_kfold.csv and evaluation/metrics_kfold.json next to
#' the files of evaluate_run().
evaluate_kfold <- function(run, cores = 1) {
  files <- run$paths[c("pointwise_kfold", "refits_kfold", "metrics_kfold", "saved_folds")]
  evaluate_into(run, cores, files, function(fit, spec, evaluation, sampling) {
    folds <- evaluation$folds
    seed <- run$sampling$seed
    scores <- kfold_run(fit, spec, folds, seed, evaluation, sampling, cores = cores,
                        save_in = run$paths$saved_folds)
    list(scores = scores, about = list(
      # the check of the fit to all communities, which gave none of these scores
      fit_passed = run$diagnostics$passed,
      folds = folds, seed = seed, refits_iter = sampling$iter, refits_adapt_delta = sampling$adapt_delta))
  })
}

# Write the scores that `score` returns, the record of their refits, and what it says `about` them to `files`:
# the paths of the scores, of the record, of the metrics, and of the folder with the finished refits
evaluate_into <- function(run, cores, files, score) {
  if (!is_fitted(run)) stop(run$label, " is not fitted in ", run$folder)
  started <- Sys.time()
  commit <- commit_to_record()
  evaluation <- read_settings("evaluation")
  result <- score(load_fit(run), model_spec(run$model), evaluation, read_settings("sampling"))
  refits <- attr(result$scores, "refits")
  record <- c(summarise_scores(result$scores), result$about,
              list(refits_second_attempt = sum(refits$attempt == 2),
                   refits_not_converged = sum(refits$converged == FALSE),
                   interval = evaluation$interval, date = date_to_record(), cores_used = cores,
                   seconds_total = round(as.numeric(Sys.time() - started, units = "secs"), 1),
                   commit = commit))
  # the metrics mark the evaluation as finished: the old ones go first, the new ones come last
  unlink(unlist(files[2:3]))
  write_table(result$scores, files[[1]])
  dir.create(dirname(files[[3]]), showWarnings = FALSE)
  if (!is.null(refits)) write_table(refits, files[[2]])
  write_record(record, files[[3]])
  unlink(files[[4]], recursive = TRUE)
  open_run(run$folder)
}

# As soon as one corrected run has too many high Pareto k for refits, or has fold scores already, all of them
# need fold scores: the runs of one plan are compared with the same kind of score.
stop_if_folds_missing <- function(plan, runs, out_dir) {
  many <- Filter(function(run) run$metrics$needs_kfold, runs)
  missing <- Filter(function(run) is.null(run$metrics_kfold), runs)
  with_folds <- runs[setdiff(names(runs), names(missing))]
  if (length(missing) == 0 || length(many) + length(with_folds) == 0) return(invisible())
  reason <- if (length(many) > 0) {
    paste("too many high Pareto k for refits in", toString(names(many)))
  } else {
    paste("fold scores in", toString(names(with_folds)))
  }
  stop(reason, ": all corrected runs need the scores of a cross-validation; they are missing for ",
       toString(names(missing)), ". Run: ",
       hypothesis_command(plan$folder, out_option(plan, out_dir), "--kfold"))
}

# What each row of `comparisons` says, those of comparison.json, as a factor with the levels RESULTS. `shown`
# alone also holds for a first model that is shown to be worse.
RESULTS <- c("shown better", "shown worse", "not shown", "marked, not reliable")
comparison_result <- function(comparisons) {
  number <- ifelse(comparisons$marked, 4, ifelse(!comparisons$shown, 3, ifelse(comparisons$low > 0, 1, 2)))
  factor(RESULTS[number], levels = RESULTS)
}

# The arguments that name the folder of the runs, if it is not that of the plan
out_option <- function(plan, out_dir) {
  if (normalizePath(out_dir, mustWork = FALSE) != plan$folder) c("--out", relative_to_project(out_dir))
}

#' Make the comparisons of a plan from the records of the runs in `out_dir` and write
#' <out_dir>/comparison.json: `plan`, `statement`, `statement_shown`, `comparisons` (a data frame: the
#' columns of the plan and those of compare_runs(), `_better` and `_than` in place of `_a` and `_b`), `date`
#' and `commit`. The statement is shown if at least one of the comparisons that decide is shown and its
#' interval lies above 0; a comparison that was added later (`planned` is FALSE) never decides. Stops if a run
#' is missing, also a later one, or was fitted with other settings, or if folds are missing. Needs no fit.rds.
#' Returns the record.
compare_plan <- function(plan, out_dir = plan$folder) {
  labels <- names(all_runs(plan))
  runs <- lapply(setNames(labels, labels), function(label) open_run(file.path(out_dir, label)))
  finished <- vapply(runs, function(run) is_fitted(run) && is_evaluated(run), logical(1))
  if (!all(finished)) {
    stop("not fitted and evaluated in ", out_dir, ": ", paste(labels[!finished], collapse = ", "), ". Run: ",
         hypothesis_command(plan$folder, out_option(plan, out_dir)))
  }
  for (label in labels) check_run(plan, label, out_dir)
  stop_if_folds_missing(plan, runs[names(corrected_runs(plan))], out_dir)

  listed <- plan$comparisons
  results <- Map(function(better, than, interval) {
    as.data.frame(compare_runs(runs[[better]], runs[[than]], interval))
  }, listed$better, listed$than, listed$interval)
  results <- do.call(rbind, unname(results))
  names(results) <- sub("_a$", "_better", sub("_b$", "_than", names(results)))
  # `shown` alone also holds for a model that is shown to be worse
  record <- list(plan = plan$name, statement = plan$statement,
                 statement_shown = any(listed$decides & results$shown & results$low > 0),
                 comparisons = data.frame(listed, results),
                 date = date_to_record(), commit = commit_to_record())
  write_record(record, file.path(out_dir, COMPARISON_FILE))
  record
}

# The commit for a record; a record without it would be of no use
commit_to_record <- function() {
  commit <- git_describe()
  if (!a_text$ok(commit) || commit == "unknown") {
    stop("no commit to record: without .git, the file COMMIT in the project folder must hold its hash")
  }
  commit
}

date_to_record <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")

# Kind of computer: operating system and processor. Never its name, its user or a folder.
machine_info <- function() {
  cpu <- if (file.exists("/proc/cpuinfo")) grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)
  list(system = utils::osVersion,
       cpu = if (length(cpu) > 0) sub("^model name\\s*:\\s*", "", cpu[1]) else NA)
}

#' The commit of the code: its short hash, with "-dirty" if tracked files other than .Rhistory have changes
#' that are not committed. In a copy without .git, as on the cluster, the text of the file COMMIT, or
#' "unknown" if there is none.
git_describe <- function(folder = project_root()) {
  if (!file.exists(file.path(folder, ".git"))) {
    file <- file.path(folder, "COMMIT")
    return(if (file.exists(file)) trimws(readLines(file, n = 1, warn = FALSE)) else "unknown")
  }
  git <- function(...) system2("git", c("-C", shQuote(folder), ...), stdout = TRUE)
  commit <- git("rev-parse", "--short", "HEAD")
  if (length(commit) != 1) stop("git gives no commit for ", folder)
  changed <- git("status", "--porcelain", "--untracked-files=no", "--", ".", shQuote(":(exclude).Rhistory"))
  paste0(commit, if (length(changed) > 0) "-dirty")
}
