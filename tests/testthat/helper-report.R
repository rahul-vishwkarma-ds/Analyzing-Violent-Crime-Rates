# The settings that reproduce the six models of the report, by the name of their saved fit. The values are
# those of the original scripts in archive/rerun_2026/R/models/, all written out, so that a new default in
# configs/model.yaml cannot change them.
#   model_spec(read_settings("model", changes = report_settings$pooled_model5))
#   without_class_warning(stan_priors(spec))     # for gp_model, see below

us_report <- list(data = "us", predictors = "five", response = "beta", precision = "constant",
                  state_effects = FALSE, location = "none", prior_intercept = "normal(-1.4, 0.1)",
                  prior_b = "normal(0, 4)", prior_phi = "gamma(2, 0.1)")
california_report <- list(data = "california", predictors = "five", coordinates = "original",
                          response = "beta", precision = "constant", state_effects = FALSE,
                          prior_intercept = "normal(-1, 0.1)")

report_settings <- list(
  pooled_model5 = us_report,
  pooled_model10 = modifyList(us_report, list(predictors = "ten")),
  zoi_model_5 = modifyList(us_report, list(response = "zero_one_inflated_beta", precision = "by_predictors",
                                           prior_b_dpar = "normal(0, 4)")),
  hierarchical_model = modifyList(us_report, list(state_effects = TRUE, prior_sd_state = "exponential(3)")),
  cs_model = c(california_report, location = "splines", spline_knots = 10, prior_b = "normal(0, 1)",
               prior_phi = "gamma(4, 0.5)", prior_sds = "exponential(500)"),
  gp_model = c(california_report, location = "gaussian_process", prior_b = "normal(0, 2)",
               prior_phi = "gamma(2, 0.4)", prior_sdgp = "exponential(8)", prior_lscale = "exponential(2)",
               lscale_prior_level = "class")
)

# For gp_model, brms warns at every call that the prior of the class lscale "will not be used". This is the
# known fault that the report's run repeats; check_priors() returns it as a note.
without_class_warning <- function(code) {
  withCallingHandlers(code, warning = function(w) {
    if (grepl("class 'lscale' will not be used", conditionMessage(w))) invokeRestart("muffleWarning")
  })
}
