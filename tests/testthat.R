# Runs all tests of the package, from the project root:
#   Rscript tests/testthat.R
pkgload::load_all(quiet = TRUE)
testthat::test_dir("tests/testthat", stop_on_failure = TRUE, stop_on_warning = TRUE)
