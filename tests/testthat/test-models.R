# Tests of R/models.R: settings -> formula, family, priors and data for brms. Nothing is compiled or sampled.
# reference/<saved fit>.{txt,rds} hold the priors in the Stan code and the Stan data of the six fits of
# September 2026; archive/rerun_2026/scripts/extract_references.R made them.
#   Rscript -e 'pkgload::load_all(quiet = TRUE); testthat::test_file("tests/testthat/test-models.R")'

keep_data_in_memory()

spec_with <- function(...) model_spec(read_settings("model", changes = list(...)))
report_specs <- lapply(report_settings, function(changes) do.call(spec_with, changes))

# the corrected models of California differ from the defaults by these priors
california_with <- function(...) {
  spec_with(data = "california", prior_intercept = "normal(-1, 1)", prior_b = "normal(0, 2)", ...)
}
no_location <- california_with()
splines <- california_with(location = "splines")
process <- california_with(location = "gaussian_process")
shuffled <- california_with(location = "gaussian_process", coordinates = "shuffled")
# together with the two above, it has every term that a prior of the settings can belong to
hierarchical_zero_one <- spec_with(response = "zero_one_inflated_beta", precision = "by_predictors",
                                   state_effects = TRUE)

reference <- function(model, type) {
  file.path(project_root(), "tests", "testthat", "reference", paste0(model, ".", type))
}

# data for Stan as in the reference files: plain numbers, vectors and matrices
plain <- function(data) {
  lapply(unclass(data), function(x) if (length(dim(x)) == 2) matrix(as.vector(x), nrow(x)) else as.vector(x))
}
stan_data <- function(spec) {
  plain(brms::standata(spec$formula, data = spec$data, family = spec$family, prior = spec$priors))
}

# the priors of a Stan code without spaces: "normal_lpdf(b|0,4)"
priors_in <- function(spec) gsub("^lprior[+]=|;$", "", gsub(" ", "", stan_priors(spec)))

for (model in names(report_settings)) {
  test_that(paste("the report's settings give the priors of the saved fit", model), {
    priors <- without_class_warning(stan_priors(report_specs[[model]]))
    expect_identical(priors, readLines(reference(model, "txt")))
  })
}

for (model in c("pooled_model5", "pooled_model10", "hierarchical_model", "gp_model")) {
  test_that(paste("the report's settings give the Stan data of the saved fit", model), {
    data <- without_class_warning(stan_data(report_specs[[model]]))
    expect_equal(data, readRDS(reference(model, "rds")), tolerance = 1e-10)
  })
}

test_that("the report's settings give the Stan data of the saved fit cs_model", {
  now <- stan_data(report_specs$cs_model)
  saved <- readRDS(reference("cs_model", "rds"))
  basis <- c("Zs_1_1", "Zs_2_1")
  expect_identical(names(now), names(saved))
  expect_equal(now[setdiff(names(now), basis)], saved[setdiff(names(saved), basis)], tolerance = 1e-10)

  # the original call on the original table, with the list of knots that mgcv does not use
  old <- read.csv(file.path(project_root(), "archive", "rerun_2026", "data", "processed_data",
                            "cleaned_california_spatial_data.csv"), encoding = "UTF-8")
  knots <- list(lon_knots = quantile(old$Longitude_scaled, c(0.25, 0.5, 0.75)),
                lat_knots = quantile(old$Latitude_scaled, c(0.25, 0.5, 0.75)))
  original <- plain(brms::standata(
    ViolentCrimesPerPop ~ s(Latitude_scaled, bs = "cs") + s(Longitude_scaled, bs = "cs") + PctKids2Par +
      PctIlleg + PctFam2Par + racePctWhite + PctYoungKids2Par,
    data = old, family = "beta", knots = knots))
  expect_equal(now[basis], original[basis], tolerance = 1e-10)

  # The splines "cs" of mgcv take the eigenvectors of a double eigenvalue as the linear algebra library gives
  # them. Another library may give others, to the same call: then the saved columns cannot be compared.
  skip_if_not(isTRUE(all.equal(original[basis], saved[basis], tolerance = 1e-10)),
              "the original call gives other spline columns on this computer than in the saved fit")
  expect_equal(now[basis], saved[basis], tolerance = 1e-10)
})

test_that("the zero-one-inflated model sees the published zeros and ones, which the saved fit did not", {
  now <- stan_data(report_specs$zoi_model_5)
  saved <- readRDS(reference("zoi_model_5", "rds"))
  expect_equal(c(sum(now$Y == 0), sum(now$Y == 1)), c(10, 44))
  expect_equal(c(sum(saved$Y == 0), sum(saved$Y == 1)), c(0, 0))
  expect_equal(clamp_rate(now$Y), saved$Y, tolerance = 1e-12)
  now$Y <- saved$Y <- NULL
  expect_equal(now, saved, tolerance = 1e-10)
})

test_that("the data of a model keep name, state and published rate next to the rate of the response", {
  published <- load_data("us")$rate
  beta <- spec_with()$data
  expect_identical(names(beta), c("community", "state", "published_rate", "rate",
                                  predictor_set(load_data("us"), "five")))
  expect_identical(beta$published_rate, published)
  expect_identical(beta$rate, clamp_rate(published, read_settings("data")$clamp_epsilon))
  expect_identical(report_specs$zoi_model_5$data$rate, published)
})

test_that("the corrected US models have the planned priors", {
  pooled <- c("normal_lpdf(b|0,4)", "normal_lpdf(Intercept|-1.4,1)", "gamma_lpdf(phi|2,0.1)")
  states <- c("exponential_lpdf(sd_1|3)", "lkj_corr_cholesky_lpdf(L_1|1)")
  # intercepts of precision, zoi and coi: the defaults of brms, as in the report
  varying <- c("normal_lpdf(b_phi|0,2)", "student_t_lpdf(Intercept_phi|3,0,2.5)")
  zero_one <- c("normal_lpdf(b_zoi|0,2)", "logistic_lpdf(Intercept_zoi|0,1)",
                "normal_lpdf(b_coi|0,2)", "logistic_lpdf(Intercept_coi|0,1)")
  expect_setequal(priors_in(spec_with()), pooled)
  expect_setequal(priors_in(spec_with(precision = "by_predictors")), c(pooled[1:2], varying))
  expect_setequal(priors_in(spec_with(state_effects = TRUE)), c(pooled, states))
  expect_setequal(priors_in(hierarchical_zero_one), c(pooled[1:2], varying, zero_one, states))
})

test_that("the corrected California models share the priors for intercept, coefficients and precision", {
  shared <- c("normal_lpdf(b|0,2)", "normal_lpdf(Intercept|-1,1)", "gamma_lpdf(phi|2,0.1)")
  expect_setequal(priors_in(no_location), shared)
  expect_setequal(priors_in(splines), c(shared, "exponential_lpdf(sds_1|100)", "exponential_lpdf(sds_2|100)"))
  expect_setequal(priors_in(process), c(shared, "exponential_lpdf(sdgp_1|1)",
                                        "inv_gamma_lpdf(lscale_1[1][1]|1.256,0.258)"))
})

test_that("the corrected process works on kilometres east and north, not on scaled axes", {
  california <- load_data("california")
  data <- stan_data(process)
  expect_equal(data$Xgp_1, unname(as.matrix(california[c("east", "north")])), tolerance = 1e-12)
  expect_null(data$dmax_1)   # brms divides by the largest distance if it scales
  expect_match(paste(deparse(process$formula$formula), collapse = " "), "gp(east, north, scale = FALSE)",
               fixed = TRUE)
})

test_that("shuffled positions are the corrected ones in other rows, and nothing else moves", {
  axes <- c("east", "north")
  others <- setdiff(names(process$data), axes)
  expect_identical(names(shuffled$data), names(process$data))
  expect_identical(shuffled$data[others], process$data[others])
  position <- function(spec) paste(spec$data$east, spec$data$north)
  from <- match(position(shuffled), position(process))
  expect_identical(sort(from), 1:278)   # each pair is there once, so east and north stay together
  # A random order may leave some in place: here 2 of the 278 communities. The first rows would notice an R
  # that draws another order.
  expect_equal(sum(from == 1:278), 2)
  expect_equal(from[1:4], c(49, 153, 74, 228))
  expect_equal(shuffled[c("formula", "family", "priors")], process[c("formula", "family", "priors")])
  # Stan gets them in this order, and all else as before
  data <- stan_data(shuffled)
  expect_equal(data$Xgp_1, unname(as.matrix(process$data[from, axes])), tolerance = 1e-12)
  others <- grep("^Xgp", names(data), invert = TRUE)   # brms gives the positions twice
  expect_equal(data[others], stan_data(process)[others])
})

test_that("the shuffled order is always the same and leaves the random numbers of the caller alone", {
  again <- function() california_with(location = "gaussian_process", coordinates = "shuffled")$data
  for (kind in c("Mersenne-Twister", "L'Ecuyer-CMRG")) {
    withr::with_seed(7, .rng_kind = kind, {
      state <- get(".Random.seed", globalenv())
      expect_identical(again(), shuffled$data, info = kind)
      expect_identical(get(".Random.seed", globalenv()), state, info = kind)
    })
  }
})

test_that("a fit with shuffled positions is not taken for one with the positions in place", {
  fit_of <- function(spec) list(data = spec$data[setdiff(names(spec$data), c("community", "state"))])
  expect_no_error(check_same_data(fit_of(shuffled), shuffled))
  expect_error(check_same_data(fit_of(shuffled), process), "other data")
  expect_error(check_same_data(fit_of(process), shuffled), "other data")
})

test_that("for the US data, which have no positions, shuffled is the same as original", {
  expect_identical(spec_with(coordinates = "shuffled")$data, spec_with(coordinates = "original")$data)
  expect_error(spec_with(coordinates = "shuffled", location = "gaussian_process"), "location.*california")
})

test_that("the corrected splines have a direction each, with one column less than knots", {
  data <- stan_data(splines)
  expect_equal(dim(data$Zs_1_1), c(278, 9))
  expect_equal(dim(data$Zs_2_1), c(278, 9))
  expect_equal(ncol(data$Xs), 0)   # "cs" also shrinks the straight line, so that nothing is left outside
  terms <- paste(deparse(splines$formula$formula), collapse = " ")
  expect_match(terms, "s(east, bs = \"cs\", k = 10) + s(north, bs = \"cs\", k = 10)", fixed = TRUE)
  expect_equal(ncol(stan_data(california_with(location = "splines", spline_knots = 6))$Zs_1_1), 5)
})

test_that("the California models have the predictors that were chosen on the US data", {
  chosen <- predictor_set(load_data("us"), "filtered")
  expect_equal(stan_data(california_with(predictors = "filtered"))$X,
               unname(cbind(1, as.matrix(load_data("california")[chosen]))))
})

test_that("location needs the positions of California", {
  expect_error(spec_with(location = "splines"), "location.*california")
})

test_that("a formula does not carry the tables along into every saved fit", {
  expect_lt(length(serialize(process$formula, NULL)), 1e5)
})

test_that("check_priors stops if brms ignores the prior of the length scale", {
  # what the report did: a prior for the class, where brms has a default for the single parameter
  wanted <- california_with(location = "gaussian_process", prior_lscale = "exponential(2)")
  expect_length(check_priors(wanted), 0)
  ignored <- wanted
  of_lscale <- ignored$priors$class == "lscale"
  ignored$priors <- ignored$priors[!of_lscale, ] + brms::set_prior("exponential(2)", class = "lscale")
  message <- conditionMessage(expect_error(without_class_warning(check_priors(ignored))))
  expect_match(message, "prior_lscale = exponential(2)", fixed = TRUE)
  expect_match(message, "inv_gamma", fixed = TRUE)   # and says what the code has instead
  expect_no_match(message, "prior_sdgp")
})

# The priors by class. Each is left out in only one of the models that have it: brms takes long for the code.
left_out <- list(hierarchical_zero_one = c("Intercept", "b", "sd"), splines = c("phi", "sds"),
                 process = c("sdgp", "lscale"))
for (model in names(left_out)) {
  test_that(paste("check_priors notices each prior that the model does not get:", model), {
    spec <- get(model)
    expect_length(check_priors(spec), 0)
    given <- spec$priors
    expect_in(left_out[[model]], given$class)
    settings <- c(Intercept = "prior_intercept", b = "prior_b", phi = "prior_phi", sd = "prior_sd_state",
                  sds = "prior_sds", sdgp = "prior_sdgp", lscale = "prior_lscale")
    setting_of <- ifelse(nzchar(given$dpar), "prior_b_dpar", settings[given$class])
    for (setting in unique(setting_of[given$class %in% left_out[[model]]])) {
      left <- setting_of == setting
      spec$priors <- given[!left, ]
      message <- conditionMessage(expect_error(check_priors(spec), setting))
      # once for each of the parameters phi, zoi and coi
      if (setting == "prior_b_dpar") {
        for (dpar in given$dpar[left]) expect_match(message, paste0("not used for b_", dpar))
      }
      # and blames no other setting
      named <- regmatches(message, gregexpr("prior_[a-z_]+(?= = )", message, perl = TRUE))[[1]]
      expect_setequal(named, setting)
    }
  })
}

test_that("check_priors shows what the code has if one coefficient has a prior of its own", {
  spec <- no_location
  spec$priors <- spec$priors + brms::set_prior("normal(0, 1)", class = "b", coef = "PctIlleg")
  message <- conditionMessage(expect_error(check_priors(spec), "prior_b = normal\\(0, 2\\)"))
  expect_match(message, "normal_lpdf(b[1] | 0, 2)", fixed = TRUE)
  expect_match(message, "normal_lpdf(b[2] | 0, 1)", fixed = TRUE)
  expect_no_match(message, "no prior")
})

test_that("check_priors names every prior that is missing or has another distribution", {
  spec <- splines
  spec$priors <- spec$priors[!spec$priors$class %in% c("sds", "phi"), ]
  message <- conditionMessage(expect_error(check_priors(spec)))
  expect_match(message, "prior_sds")
  expect_match(message, "prior_phi")
  expect_no_match(message, "prior_intercept")
  # "inv_gamma(2, 0.1)" contains "gamma(2, 0.1)"
  spec <- no_location
  spec$priors$prior[spec$priors$class == "phi"] <- "inv_gamma(2, 0.1)"
  expect_error(check_priors(spec), "prior_phi = gamma\\(2, 0.1\\)")
})

test_that("check_priors accepts the models of the report and notes its one prior that brms does not use", {
  # the first tests show that the Stan code of these models has the priors in the reference files, and to
  # generate it again takes seconds
  notes <- lapply(names(report_specs), function(model) {
    local_mocked_bindings(stan_priors = function(spec) readLines(reference(model, "txt")),
                          .package = "crimebayes")
    check_priors(report_specs[[model]])
  })
  names(notes) <- names(report_specs)
  expect_equal(unique(lengths(notes[names(notes) != "gp_model"])), 0)
  note <- notes$gp_model
  expect_length(note, 1)
  expect_match(note, "prior_lscale = exponential(2)", fixed = TRUE)
  expect_match(note, "1.494197, 0.056607", fixed = TRUE)
})

test_that("the unused prior of the report is accepted only as long as the model has it", {
  of_lscale <- report_specs$gp_model$priors$class == "lscale"
  without <- changed <- report_specs$gp_model
  without$priors <- without$priors[!of_lscale, ]
  expect_error(check_priors(without), "prior_lscale = exponential\\(2\\)")
  changed$priors$prior[of_lscale] <- "exponential(3)"
  expect_error(without_class_warning(check_priors(changed)), "prior_lscale = exponential\\(2\\)")
})
