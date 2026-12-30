# Fits one model and writes its run folder: settings, fit.rds, draws, diagnostics. Run from the project root:
#
#   Rscript scripts/fit.R --name test --set predictors=ten --set iter=500      # a model outside the plans
#   Rscript scripts/fit.R --name r01_pooled --plan experiments/01_us_models    # a run of a plan
#
# The first goes to runs/<name>/, which git ignores. A change is a KEY=VALUE of configs/model.yaml or
# configs/sampling.yaml; the files stay as they are. The second goes to the folder of the plan, or to
# <out>/<name>/; run_hypothesis.R calls it. A finished run is never replaced. Each chain takes one core.

USAGE <- c("Rscript scripts/fit.R --name NAME [--set KEY=VALUE ...]",
           "Rscript scripts/fit.R --name LABEL --plan experiments/<plan> [--out FOLDER]")

# The settings of a model outside the plans: each change belongs to the section that has its key
changed_settings <- function(changes) {
  sections <- c(model = "model", sampling = "sampling")
  keys <- lapply(sections, function(section) names(read_settings(section)))
  unknown <- setdiff(names(changes), unlist(keys))
  if (length(unknown) > 0) {
    stop("no setting ", paste(unknown, collapse = ", "), "; there are: ",
         paste(unlist(keys), collapse = ", "))
  }
  lapply(sections, function(section) {
    read_settings(section, changes = changes[names(changes) %in% keys[[section]]])
  })
}

main <- function(args) {
  given <- read_arguments(args, USAGE, options = c("name", "plan", "out"), repeatable = "set")
  if (is.null(given$name)) stop("--name is missing")
  if (is.null(given$plan)) {
    if (!is.null(given$out)) stop("--out needs --plan: other models go to runs/")
    if (!grepl("^[A-Za-z0-9_-]+$", given$name)) stop("a name has letters, digits, _ and -, not ", given$name)
    settings <- changed_settings(parse_changes(given$set))
    run <- fit_into(file.path(read_settings("paths")$runs_dir, given$name), settings$model, settings$sampling,
                    about = list(run = given$name, report = FALSE))
  } else {
    if (!is.null(given$set)) stop("--set does not go with --plan: the plan has the settings of its runs")
    plan <- read_plan(given$plan)
    run <- fit_run(plan, given$name, out_dir = if (is.null(given$out)) plan$folder else given$out)
  }
  check <- run$diagnostics
  cat(sprintf("%s: max Rhat %s, min ESS %s (bulk) and %s (tail), %s divergent transitions\n%s\n",
              relative_to_project(run$folder), format(check$max_rhat), format(check$min_bulk_ess),
              format(check$min_tail_ess), format(check$divergent),
              if (check$passed) "passed the convergence check" else "did NOT pass the convergence check"))
}

if (sys.nframe() == 0) {
  pkgload::load_all(quiet = TRUE)
  main(commandArgs(trailingOnly = TRUE))
}
