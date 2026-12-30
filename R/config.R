# Settings live in configs/*.yaml, one file per section (paths, data, model, sampling, evaluation). Each file
# is read into a checked, read-only object of class crime_settings.
#
#   model <- read_settings("model")                        # configs/model.yaml
#   model$data                                             # "us"
#   read_settings("model", changes = list(data = "california"))       # the file stays as it is
#   read_settings("sampling", changes = parse_changes("iter=500"))    # KEY=VALUE, as the scripts get them
#   write_settings(model, "run/model.yaml")                # read_settings("model", path = ...) reads it back
#   read_settings("paths")$raw_dir                         # absolute path of data/raw

#' The folder with DESCRIPTION, searched from `start` upwards.
project_root <- function(start = getwd()) {
  folder <- normalizePath(start, mustWork = TRUE)
  while (!file.exists(file.path(folder, "DESCRIPTION"))) {
    if (dirname(folder) == folder) stop("no DESCRIPTION file in ", start, " or in a folder above it")
    folder <- dirname(folder)
  }
  folder
}

# The path as seen from the project root, where the scripts are run, if it lies in the project. This keeps
# messages and printed commands short.
relative_to_project <- function(path) {
  path <- normalizePath(path, mustWork = FALSE)
  root <- paste0(project_root(), "/")
  if (startsWith(path, root)) substring(path, nchar(root) + 1) else path
}

# What a value may be: a test and, for the error message, what it expects
rule <- function(ok, expected) list(ok = ok, expected = expected)
is_number <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x)
one_of <- function(...) {
  choices <- c(...)
  rule(function(x) is.character(x) && length(x) == 1 && x %in% choices,
       paste("one of", paste(choices, collapse = ", ")))
}
a_text <- rule(function(x) is.character(x) && length(x) == 1 && nzchar(x), "a text")
a_flag <- rule(function(x) isTRUE(x) || isFALSE(x), "true or false")
a_number <- rule(is_number, "a number")
a_positive_number <- rule(function(x) is_number(x) && x > 0, "a positive number")
a_share <- rule(function(x) is_number(x) && x > 0 && x < 1, "a number between 0 and 1")
a_count <- rule(function(x) is_number(x) && x >= 1 && x == round(x), "a whole number, at least 1")
a_whole_number <- rule(function(x) is_number(x) && x >= 0 && x == round(x), "a whole number, at least 0")

# The keys of every section, in the order of the files
SETTINGS_RULES <- list(
  paths = list(raw_dir = a_text, processed_dir = a_text, experiments_dir = a_text, runs_dir = a_text,
               report_dir = a_text),
  data = list(clamp_epsilon = a_share, correlation_cutoff = a_share, california_code = a_count,
              origin_longitude = a_number, origin_latitude = a_number),
  model = list(data = one_of("us", "california"), predictors = one_of("five", "ten", "filtered"),
               coordinates = one_of("corrected", "original", "shuffled"),
               response = one_of("beta", "zero_one_inflated_beta"),
               precision = one_of("constant", "by_predictors"), state_effects = a_flag,
               location = one_of("none", "splines", "gaussian_process"), spline_knots = a_count,
               prior_intercept = a_text, prior_b = a_text, prior_phi = a_text, prior_b_dpar = a_text,
               prior_sd_state = a_text, prior_sds = a_text, prior_sdgp = a_text, prior_lscale = a_text,
               lscale_prior_level = one_of("parameter", "class")),
  sampling = list(chains = a_count, iter = a_count, warmup = a_count, adapt_delta = a_share,
                  max_treedepth = a_count, seed = a_whole_number),
  evaluation = list(rhat_max = a_positive_number, ess_min = a_positive_number,
                    pareto_k_max = a_positive_number, max_refits = a_whole_number, folds = a_count,
                    interval = a_share, second_iter = a_count, second_warmup = a_count,
                    second_adapt_delta = a_share)
)

#' Read one section of settings. `changes` (a named list) replaces values of the file; `path` reads another
#' file than configs/<section>.yaml. Unknown keys, missing keys and wrong values are errors, and so is a
#' change without a name.
read_settings <- function(section, changes = list(), path = NULL) {
  rules <- SETTINGS_RULES[[section]]
  if (is.null(rules)) {
    stop("no settings '", section, "'; there are: ", paste(names(SETTINGS_RULES), collapse = ", "))
  }
  # values[names(changes)] <- changes would drop a change without a name and say nothing
  if (length(changes) > 0 && (is.null(names(changes)) || !all(nzchar(names(changes))))) {
    stop("changes must be a named list: every entry needs a name")
  }
  if (is.null(path)) path <- file.path(project_root(), "configs", paste0(section, ".yaml"))
  values <- yaml::read_yaml(path)
  values[names(changes)] <- changes
  # for the messages: a wrong value may come from the changes and not from the file
  source <- if (length(changes) > 0) paste0(path, ", with changes") else path

  unknown <- setdiff(names(values), names(rules))
  missing <- setdiff(names(rules), names(values))
  if (length(unknown) > 0 || length(missing) > 0) {
    stop(source, ": ", paste(c(if (length(unknown)) paste("unknown keys:", paste(unknown, collapse = ", ")),
                             if (length(missing)) paste("missing keys:", paste(missing, collapse = ", "))),
                           collapse = "; "))
  }
  for (key in names(rules)) {
    if (!rules[[key]]$ok(values[[key]])) {
      stop(source, ": ", key, " must be ", rules[[key]]$expected, ", not ",
           paste(deparse(values[[key]]), collapse = ""))
    }
  }
  prefix <- switch(section, sampling = "", evaluation = "second_")
  if (!is.null(prefix)) {
    warmup <- paste0(prefix, "warmup")
    iter <- paste0(prefix, "iter")
    if (values[[warmup]] >= values[[iter]]) {
      stop(source, ": ", warmup, " (", values[[warmup]], ") must be smaller than ",
           iter, " (", values[[iter]], ")")
    }
  }
  if (section == "paths") {
    # relative paths are relative to the project root
    absolute <- function(p) if (grepl("^([/~]|[A-Za-z]:)", p)) p else file.path(project_root(), p)
    values <- lapply(values, absolute)
  }
  structure(values[names(rules)], section = section, class = "crime_settings")
}

#' Write the settings actually used, changes included, as a YAML file. Not the section paths: its folders are
#' absolute paths of this computer, which must never reach a run record.
write_settings <- function(settings, path) {
  stopifnot(inherits(settings, "crime_settings"))
  if (attr(settings, "section") == "paths") {
    stop("the settings 'paths' hold folders of this computer and are not written to a file")
  }
  yaml::write_yaml(unclass(settings), path, precision = 15,
                   handlers = list(logical = yaml::verbatim_logical))
}

#' c("iter=500", "data=california") -> list(iter = 500, data = "california"). Values are read as YAML.
parse_changes <- function(items) {
  changes <- list()
  for (item in items) {
    parts <- regmatches(item, regexec("^([^=]+)=(.*)$", item))[[1]]
    if (length(parts) == 0) stop("expected KEY=VALUE, got '", item, "'")
    value <- yaml::yaml.load(parts[3])
    # YAML reads a number without a dot, such as 1e-6, as text
    if (is.character(value) && length(value) == 1 && !is.na(suppressWarnings(as.numeric(value)))) {
      value <- as.numeric(value)
    }
    changes[parts[2]] <- list(value)   # not [[ ]]: a NULL value must stay, so that the check names it
  }
  changes
}

# Settings cannot be changed in place: a change that is not passed to read_settings() is never checked
refuse_change <- function(x, ..., value) {
  stop("settings are read-only; pass `changes = list(key = value)` to read_settings()", call. = FALSE)
}
`$<-.crime_settings` <- refuse_change
`[[<-.crime_settings` <- refuse_change
`[<-.crime_settings` <- refuse_change
