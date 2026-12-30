# Takes from one saved brms fit of September 2026 what the regression tests of R/models.R compare with:
#   tests/testthat/reference/<model>.txt   the lines of the Stan code that add a prior to `lprior`
#   tests/testthat/reference/<model>.rds   the data for Stan: a list of plain numbers, vectors and matrices
# Used once, on 2026-12-30, with brms 2.24.1. It needs output/models/<model>.rds, which the restructure
# deletes later; the history of the repository keeps them. Run from the project root, one R process per model
# because of the memory:
#   Rscript archive/rerun_2026/scripts/extract_references.R pooled_model5
# and in the same way pooled_model10, zoi_model_5, hierarchical_model, cs_model and gp_model.
model <- commandArgs(trailingOnly = TRUE)
stopifnot(length(model) == 1)
fit <- readRDS(file.path("output", "models", paste0(model, ".rds")))

# the code with which the model was sampled, not code generated anew
code <- strsplit(as.character(fit$model), "\n")[[1]]
priors <- trimws(grep("lprior +=", code, fixed = TRUE, value = TRUE))
stopifnot(length(priors) > 0, endsWith(priors, ";"))   # a prior over several lines would be cut off

# made by brms from the data in the fit. Names of rows, columns and variables are dropped: the package uses
# other ones. `_old` marks copies that brms adds when the data come from a fit.
data <- unclass(brms::standata(fit))
data <- data[!endsWith(names(data), "_old")]
plain <- function(x) if (length(dim(x)) == 2) matrix(as.vector(x), nrow(x)) else as.vector(x)

reference <- file.path("tests", "testthat", "reference", model)
writeLines(priors, paste0(reference, ".txt"))
saveRDS(lapply(data, plain), paste0(reference, ".rds"), compress = "xz")
