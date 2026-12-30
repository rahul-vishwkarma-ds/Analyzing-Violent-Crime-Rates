# One section of settings (configs/model.yaml) -> formula, family, priors and data for brms.
#
#   spec <- model_spec(read_settings("model"))      # a crime_model; nothing is compiled or sampled
#   stan_priors(spec)                               # the priors as they stand in the Stan code
#   check_priors(spec)                              # stops if brms does not use a prior of the settings
#
# brms sets some priors itself and then ignores the one it was given: the report's prior for the length scale
# of the Gaussian process was never used. So check_priors() runs before every fit. It knows priors that are
# one density, name(numbers), but not constant() or horseshoe().
#
# The report's spline model also passed a list of `knots` to brms. Its names match no variable, so mgcv
# ignored it and placed its 10 default knots. It is left out here; `spline_knots: 10` gives the same splines.

# For `coordinates: shuffled`. Not the seed of the sampler: another one there must not move the communities.
SHUFFLE_SEED <- 42

# The rows from which `n` communities get their shuffled positions: always the same order, whatever random
# numbers the caller uses. It is not forced to move everyone: of the 278 of California, 2 stay where they are.
shuffled_rows <- function(n) {
  withr::with_seed(SHUFFLE_SEED, sample.int(n), .rng_kind = "Mersenne-Twister",
                   .rng_sample_kind = "Rejection")
}

# The two columns with the position of a community, in the order of the terms, or none
location_axes <- function(settings) {
  if (settings$location == "none") return(character())
  if (settings$data != "california") {
    stop("location: ", settings$location, " needs data: california; the US table has no positions")
  }
  # the report's order, latitude first, decides the order of the columns in the Stan data
  switch(settings$coordinates,
         corrected = , shuffled = c("east", "north"),
         original = c("latitude_original_scaled", "longitude_original_scaled"))
}

# The parameters of the response, apart from the mean, that depend on the predictors
modelled_dpars <- function(settings) {
  c(if (settings$precision == "by_predictors") "phi",
    if (settings$response == "zero_one_inflated_beta") c("zoi", "coi"))
}

# rate ~ location + predictors + state effects, and phi, zoi, coi ~ predictors. The state effects are part of
# the mean only.
model_formula <- function(settings, predictors) {
  axes <- location_axes(settings)
  # brms scales the already scaled axes of the report once more; kilometres stay kilometres
  scale <- settings$coordinates == "original"
  location <- switch(settings$location,
                     splines = sprintf("s(%s, bs = \"cs\", k = %d)", axes, settings$spline_knots),
                     gaussian_process = sprintf("gp(%s, %s, scale = %s)", axes[1], axes[2], scale))
  slopes <- paste(predictors, collapse = " + ")
  states <- if (settings$state_effects) paste0("(1 + ", slopes, " | state)")
  dpars <- modelled_dpars(settings)
  text <- c(paste("rate ~", paste(c(location, slopes, states), collapse = " + ")),
            if (length(dpars) > 0) paste(dpars, "~", slopes))
  # a formula keeps the environment where it was made, and every saved fit would carry the tables along
  do.call(brms::bf, lapply(text, as.formula, env = globalenv()))
}

# Where each prior of the settings belongs, for the terms that the model has: the arguments with which
# set_prior() addresses the parameters, and their names in the Stan code. Not listed, and so the defaults of
# brms, as in the report: the intercepts of phi, zoi and coi and the correlations of the state effects.
prior_places <- function(settings) {
  place <- function(setting, stan, ...) list(setting = setting, stan = stan, address = list(...))
  dpars <- modelled_dpars(settings)
  splines <- settings$location == "splines"
  process <- settings$location == "gaussian_process"
  # brms has a default for the length scale of the very term gp<axes>, and it wins over a prior for the class
  term <- paste(c("gp", location_axes(settings)), collapse = "")
  places <- list(
    place("prior_intercept", "Intercept", class = "Intercept"),
    place("prior_b", "b", class = "b"),
    if (settings$precision == "constant") place("prior_phi", "phi", class = "phi"),
    if (length(dpars) > 0) place("prior_b_dpar", paste0("b_", dpars), class = "b", dpar = dpars),
    if (settings$state_effects) place("prior_sd_state", "sd_1", class = "sd", group = "state"),
    if (splines) place("prior_sds", c("sds_1", "sds_2"), class = "sds"),
    if (process) place("prior_sdgp", "sdgp_1", class = "sdgp"),
    if (process) place("prior_lscale", "lscale_1[1][1]", class = "lscale",
                       coef = if (settings$lscale_prior_level == "parameter") term else ""))
  Filter(Negate(is.null), places)
}

#' The model that `settings` (the section model) describe: a list of class crime_model with `settings`, and
#' `formula`, `family`, `priors` and `data` as brms::brm() takes them. The data have the rows of the prepared
#' table. `rate` is the response: moved inside (0, 1) for the beta response, as published for the
#' zero-one-inflated one. `published_rate`, `community` and `state` are there for scores and plots.
model_spec <- function(settings) {
  us <- load_data("us")
  table <- if (settings$data == "us") us else load_data(settings$data)
  # the sets are defined on the US data, for the models of California too
  predictors <- predictor_set(us, settings$predictors)
  rate <- switch(settings$response,
                 beta = clamp_rate(table$rate, read_settings("data")$clamp_epsilon),
                 zero_one_inflated_beta = table$rate)
  axes <- location_axes(settings)
  # a community gets both axes of another one; its rate and predictors stay
  if (settings$coordinates == "shuffled") table[axes] <- table[shuffled_rows(nrow(table)), axes]
  priors <- lapply(prior_places(settings), function(place) {
    do.call(brms::set_prior, c(settings[[place$setting]], place$address))
  })
  structure(list(settings = settings,
                 formula = model_formula(settings, predictors),
                 family = brms::brmsfamily(settings$response),
                 priors = do.call(c, priors),
                 data = data.frame(table[c("community", "state")], published_rate = table$rate, rate = rate,
                                   table[c(predictors, axes)])),
            class = "crime_model")
}

#' The statements of the Stan code that add a prior to `lprior`, one text each. Needs no compiler.
stan_priors <- function(spec) {
  code <- brms::stancode(spec$formula, data = spec$data, family = spec$family, prior = spec$priors)
  statements <- regmatches(code, gregexpr("lprior \\+= [^;]*;", code))[[1]]
  gsub("\\s+", " ", statements)   # a truncated prior goes over two lines
}

# The one prior that may be ignored: the report gave its prior for the length scale to the whole class, where
# the default of brms for the parameter wins. The report's run has to repeat exactly this, and does so only
# as long as this row is among the priors.
is_class_lscale <- function(place, spec) {
  given <- spec$priors
  place$setting == "prior_lscale" && spec$settings$lscale_prior_level == "class" &&
    any(given$class == "lscale" & given$coef == "" & given$prior == spec$settings$prior_lscale)
}

#' Compare every prior that the settings name, for the terms the model has, with the Stan code. Stops and
#' names those that are not in it. Returns notes on accepted exceptions as a character vector, usually empty.
check_priors <- function(spec) {
  statements <- stan_priors(spec)
  in_code <- gsub(" ", "", statements)
  notes <- problems <- character()
  for (place in prior_places(spec$settings)) {
    prior <- spec$settings[[place$setting]]
    for (parameter in place$stan) {
      # "normal(0, 4)" for b is "lprior += normal_lpdf(b | 0, 4);" in Stan
      wanted <- sub("(", paste0("_lpdf(", parameter, "|"), gsub(" ", "", prior), fixed = TRUE)
      if (any(startsWith(in_code, paste0("lprior+=", wanted)))) next
      # b as a whole, or b[1], b[2], ... if one coefficient has a prior of its own
      has_parameter <- function(end) grepl(paste0("(", parameter, end), in_code, fixed = TRUE)
      found <- statements[has_parameter("|") | has_parameter("[")]
      text <- paste0(place$setting, " = ", prior, " is not used for ", parameter, "; the Stan code has ",
                     if (length(found) > 0) paste(found, collapse = " ") else "no prior for it")
      if (is_class_lscale(place, spec)) notes <- c(notes, text) else problems <- c(problems, text)
    }
  }
  if (length(problems) > 0) {
    stop("brms ignores priors of the settings:\n  ", paste(problems, collapse = "\n  "))
  }
  notes
}
