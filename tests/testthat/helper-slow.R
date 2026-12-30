# Tests that compile or sample a model with Stan take minutes. They call this first and run only with
#   CRIMEBAYES_SLOW=true Rscript tests/testthat.R
skip_if_not_slow <- function() {
  testthat::skip_if_not(Sys.getenv("CRIMEBAYES_SLOW") == "true", "slow, runs only with CRIMEBAYES_SLOW=true")
}
