# Sampling a model with brms and Stan, the convergence check, and the few draws of a fit that go into git.
#
#   spec <- model_spec(read_settings("model"))
#   fit <- fit_model(spec, read_settings("sampling"))                # a brmsfit; compiles for about a minute
#   fit_model(spec, read_settings("sampling"), prior_only = TRUE)    # draws from the priors alone
#   diagnose(fit, read_settings("evaluation"))                       # Rhat, ESS, divergences, passed
#   compact_draws(fit)                                               # data frame, at most 1000 draws
#
# fit_run() in R/experiments.R does all of this for one run of a plan and writes the records.

#' Sample the model `spec` (from model_spec()) with the settings of section sampling, one core per chain.
#' Stops before the compilation if brms does not use a prior of the settings, and afterwards if a chain is
#' missing.
fit_model <- function(spec, sampling, prior_only = FALSE) {
  for (note in check_priors(spec)) message("Note: ", note)
  # Stan warns about divergences and small ESS. That is no error, diagnose() decides, but the log has to show
  # it: R would hold warnings back until the end, and only count them if there are more than ten.
  old <- options(warn = 1)
  on.exit(options(old))
  fit <- brms::brm(
    spec$formula, data = spec$data, family = spec$family, prior = spec$priors,
    sample_prior = if (prior_only) "only" else "no", save_pars = brms::save_pars(all = FALSE),
    backend = "rstan", chains = sampling$chains, cores = sampling$chains,
    iter = sampling$iter, warmup = sampling$warmup, seed = sampling$seed,
    control = list(adapt_delta = sampling$adapt_delta, max_treedepth = sampling$max_treedepth))
  stop_if_chains_missing(fit, sampling$chains)
  fit
}

# rstan only warns if a chain breaks off, and returns the others
stop_if_chains_missing <- function(fit, chains) {
  finished <- posterior::nchains(posterior::as_draws_array(fit))
  if (finished < chains) stop("only ", finished, " of ", chains, " chains finished")
}

# Seconds that the slowest chain sampled, warm-up included: the chains run at the same time
sampling_seconds <- function(fit) max(rowSums(rstan::get_elapsed_time(fit$fit)))

# L_1[i,j] is the Cholesky factor of a correlation matrix: 1 in the first entry and 0 above the diagonal, in
# every draw. fit_model() does not keep it, but the saved hierarchical fit of the report has it.
is_fixed_entry <- function(parameters) {
  entry <- regmatches(parameters, regexec("^L_\\d+\\[(\\d+),(\\d+)\\]$", parameters))
  vapply(entry, function(parts) {
    length(parts) == 3 && (as.integer(parts[2]) < as.integer(parts[3]) || all(parts[2:3] == "1"))
  }, logical(1))
}

# The convergence check, on a draws_array and the two counts of the sampler
check_convergence <- function(draws, divergent, max_treedepth_hits, evaluation) {
  parameters <- setdiff(posterior::variables(draws), c("lp__", "lprior"))
  parameters <- parameters[!is_fixed_entry(parameters)]
  values <- unclass(draws)
  # Six digits: the verdict below uses the numbers as they are recorded, so the two cannot contradict
  over_parameters <- function(measure) {
    signif(vapply(parameters, function(p) measure(values[, , p]), numeric(1)), 6)
  }
  # A parameter that never moves has no Rhat and no ESS. Then there is no worst value either: NA, never passed
  worst <- function(values, find) {
    at <- c(which(!is.finite(values)), find(values))[1]
    list(value = if (is.finite(values[[at]])) values[[at]] else NA_real_, parameter = parameters[at])
  }
  rhat <- worst(over_parameters(posterior::rhat), which.max)
  bulk <- worst(over_parameters(posterior::ess_bulk), which.min)
  tail <- worst(over_parameters(posterior::ess_tail), which.min)
  list(max_rhat = rhat$value, worst_rhat = rhat$parameter,
       min_bulk_ess = bulk$value, worst_bulk_ess = bulk$parameter,
       min_tail_ess = tail$value, worst_tail_ess = tail$parameter,
       divergent = divergent, max_treedepth_hits = max_treedepth_hits,
       rhat_max = evaluation$rhat_max, ess_min = evaluation$ess_min,
       passed = isTRUE(rhat$value <= evaluation$rhat_max && bulk$value >= evaluation$ess_min &&
                         tail$value >= evaluation$ess_min && divergent == 0))
}

#' The convergence check of a fit, with the limits of section evaluation: largest Rhat and smallest bulk and
#' tail ESS over all parameters, each with the name of the parameter (`worst_...`), the numbers of divergent
#' transitions and of those that reached the largest treedepth, the limits `rhat_max` and `ess_min`, and
#' `passed`. Not checked are lp__ and lprior, which are no parameters, and entries that are fixed by
#' construction. A value is NA, and the check not passed, if a parameter does not move at all.
diagnose <- function(fit, evaluation) {
  check_convergence(posterior::as_draws_array(fit), rstan::get_num_divergent(fit$fit),
                    rstan::get_num_max_treedepth(fit$fit), evaluation)
}

#' At most `n` draws as a data frame: `chain`, `iteration` (after warm-up) and one column per parameter, with
#' 4 significant digits (lp__: 2 decimals). Every k-th draw of each chain. Left out are lprior and the effects
#' of the single communities in a Gaussian process (zgp_...), which would be most of the file.
compact_draws <- function(fit, n = 1000) {
  draws <- unclass(posterior::as_draws_array(fit))
  parameters <- dimnames(draws)[[3]]
  parameters <- parameters[!startsWith(parameters, "zgp_") & parameters != "lprior"]
  chains <- dim(draws)[2]
  k <- max(1, ceiling(dim(draws)[1] * chains / n))
  kept <- seq(k, dim(draws)[1], by = k)
  exact <- matrix(draws[kept, , parameters], ncol = length(parameters), dimnames = list(NULL, parameters))
  values <- signif(exact, 4)
  # lp__ is a large number of which only the changes matter
  values[, parameters == "lp__"] <- round(exact[, parameters == "lp__"], 2)
  data.frame(chain = rep(seq_len(chains), each = length(kept)), iteration = rep(kept, chains), values,
             check.names = FALSE)
}
