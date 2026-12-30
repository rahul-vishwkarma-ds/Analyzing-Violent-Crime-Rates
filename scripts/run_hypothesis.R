# Fits and evaluates every run of a plan (experiments/<plan>/hypothesis.yaml): the corrected ones, the
# report's, and those added after the planned comparisons, which are treated like the corrected ones.
# Finished steps are skipped, so a stopped plan continues where it was; runs made with other settings than the
# plan has stop it. Run from the project root:
#
#   Rscript scripts/run_hypothesis.R experiments/01_us_models --dry-run            # only print the commands
#   Rscript scripts/run_hypothesis.R experiments/01_us_models --out /tmp/repeat    # do everything again
#   Rscript scripts/run_hypothesis.R experiments/01_us_models --only r06_hierarchical --cores 16
#   Rscript scripts/run_hypothesis.R experiments/02_california_location --kfold    # folds, corrected runs
#   Rscript scripts/run_hypothesis.R experiments/02_california_location --compare  # comparison.json, figure
#
# Each step runs in an R process of its own, so a run does not depend on what ran before it. --compare is the
# last step and needs only the records. If a corrected run has more high Pareto k than refits are allowed, it
# stops and asks for --kfold.

USAGE <- c(paste("Rscript scripts/run_hypothesis.R <plan> [--only LABEL] [--out FOLDER] [--cores N]",
                 "[--kfold] [--dry-run]"),
           "Rscript scripts/run_hypothesis.R <plan> --compare [--out FOLDER]")

# This R, with the option that keeps R from reading .Rprofile if it was given: the cluster has its own library
rscript <- function() c(file.path(R.home("bin"), "Rscript"), intersect("--no-init-file", commandArgs()))

evaluate_command <- function(run, cores, ...) {
  c(rscript(), "scripts/evaluate.R", relative_to_project(run$folder), "--cores", cores, ...)
}

# The commands still to run for the runs `labels`, in order: fit and evaluation
commands <- function(plan, labels, out_dir, cores) {
  steps <- lapply(labels, function(label) {
    run <- open_run(file.path(out_dir, label))
    if (is_fitted(run)) check_run(plan, label, out_dir)
    fit <- c(rscript(), "scripts/fit.R", "--name", label, "--plan", relative_to_project(plan$folder),
             out_option(plan, out_dir))
    # a new fit needs a new evaluation
    list(if (!is_fitted(run)) fit,
         if (!is_fitted(run) || !is_evaluated(run)) evaluate_command(run, cores))
  })
  Filter(length, unlist(steps, recursive = FALSE))
}

# The commands still to run for the scores of the cross-validation; the runs have to be fitted
kfold_commands <- function(plan, labels, out_dir, cores) {
  report <- intersect(labels, names(plan$report_runs))
  if (length(report) > 0) {
    stop(report, " is a run of the report's settings, which get no folds; the corrected runs are: ",
         paste(names(corrected_runs(plan)), collapse = ", "))
  }
  steps <- lapply(labels, function(label) {
    run <- check_run(plan, label, out_dir)
    if (is.null(run$metrics_kfold)) evaluate_command(run, cores, "--kfold")
  })
  Filter(length, steps)
}

# Print each command and run it; the first one that fails stops the script
run_steps <- function(steps) {
  for (step in steps) {
    cat("$ ", shell_line(step), "\n", sep = "")
    flush(stdout())
    if (system2(step[1], shQuote(step[-1])) != 0) stop("this step failed: ", shell_line(step))
  }
}

compare <- function(plan, out_dir) {
  record <- compare_plan(plan, out_dir)
  save_figure(plot_differences(record$comparisons), file.path(out_dir, "differences.png"))
  results <- comparison_result(record$comparisons)
  for (i in seq_len(nrow(record$comparisons))) {
    row <- record$comparisons[i, ]
    cat(sprintf("%s - %s%s: %.1f (SE %.1f), %s %% interval %.1f to %.1f, factor %.3f, %s\n",
                row$better, row$than, if (row$planned) "" else " (added later)", row$difference, row$se,
                format(100 * row$interval), row$low, row$high, row$factor, results[i]))
  }
  cat("Statement ", if (!record$statement_shown) "not ", "shown: ", record$statement, "\n", sep = "")
}

main <- function(args) {
  given <- read_arguments(args, USAGE, places = "plan", options = c("only", "out", "cores"),
                          flags = c("kfold", "dry-run", "compare"))
  plan <- read_plan(given$plan)
  out_dir <- if (is.null(given$out)) plan$folder else given$out
  if (given$compare) {
    if (!is.null(given$only) || given$kfold || given$`dry-run`) {
      stop("--compare is about the whole plan and goes with --out only")
    }
    return(compare(plan, out_dir))
  }
  cores <- if (is.null(given$cores)) 4 else given$cores
  labels <- names(if (given$kfold) corrected_runs(plan) else all_runs(plan))
  if (!is.null(given$only)) {
    find_run(plan, given$only)   # stops if there is no such run
    labels <- given$only
  }
  steps <- (if (given$kfold) kfold_commands else commands)(plan, labels, out_dir, cores)
  if (length(steps) == 0) {
    cat("nothing to do: every run ", if (given$kfold) "has fold scores" else "is fitted and evaluated", "\n",
        sep = "")
  }
  if (given$`dry-run`) {
    cat(sprintf("$ %s\n", vapply(steps, shell_line, "")), sep = "")
  } else {
    run_steps(steps)
  }
}

if (sys.nframe() == 0) {
  pkgload::load_all(quiet = TRUE)
  main(commandArgs(trailingOnly = TRUE))
}
