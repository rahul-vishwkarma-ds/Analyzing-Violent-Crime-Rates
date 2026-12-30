# Scores a fitted run, writes the tables that its figures need, and draws the figures. Run from the project
# root:
#
#   Rscript scripts/evaluate.R experiments/01_us_models/r01_pooled --cores 4
#   Rscript scripts/evaluate.R experiments/02_california_location/r02_splines --cores 16 --kfold
#
# Needs fit.rds, which is not in git. Writes pointwise.csv and evaluation/ in the run folder; metrics.json
# there is the last file before the figures and marks the evaluation as finished. With --kfold only the scores
# of the cross-validation, next to the others. An existing evaluation is replaced. A refit takes as many cores
# as it has chains, so 16 cores do four refits at the same time; the default is 4.

USAGE <- "Rscript scripts/evaluate.R <run folder> [--cores N] [--kfold]"

main <- function(args) {
  given <- read_arguments(args, USAGE, places = "run", options = "cores", flags = "kfold")
  cores <- if (is.null(given$cores)) 4 else given$cores
  run <- open_run(given$run)
  if (given$kfold) {
    run <- evaluate_kfold(run, cores)
  } else {
    describe_run(run)
    run <- evaluate_run(run, cores)
  }
  metrics <- if (given$kfold) run$metrics_kfold else run$metrics
  cat(sprintf("%s: score %.1f (SE %.1f) for %d communities, mean absolute error %.3f\n", run$label,
              metrics$score, metrics$score_se, metrics$communities, metrics$mean_absolute_error))
  if (!given$kfold) {
    cat(sprintf("Pareto k above %s: %d communities, %d of them refitted\n", format(metrics$pareto_k_max),
                metrics$high_k, metrics$refits))
  }
  draw_figures(run)
}

if (sys.nframe() == 0) {
  pkgload::load_all(quiet = TRUE)
  main(commandArgs(trailingOnly = TRUE))
}
