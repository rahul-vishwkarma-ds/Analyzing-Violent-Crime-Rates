# What the scripts share: reading their arguments and printing a command that can be copied.
#
#   given <- read_arguments(c("experiments/01_us_models", "--only", "r01_pooled", "--dry-run"), usage,
#                           places = "plan", options = c("only", "out"), flags = "dry-run")
#   given$plan; given$only; given$out; given$`dry-run`      # out is NULL: it was not given
#   shell_line(c("Rscript", "a script.R"))                  # Rscript 'a script.R'

# Arguments of a script as a list: `places` are the names of the arguments without a name, all of them needed;
# `options` have a value, `repeatable` ones may have several; `flags` are TRUE or FALSE. A mistake is an error
# that ends with `usage`.
read_arguments <- function(args, usage, places = character(), options = character(),
                           repeatable = character(), flags = character()) {
  wrong <- function(...) stop(..., "\nUsage: ", paste(usage, collapse = "\n       "), call. = FALSE)
  given <- setNames(rep(list(FALSE), length(flags)), flags)
  free <- character()
  while (length(args) > 0) {
    arg <- args[1]
    args <- args[-1]
    name <- sub("^--", "", arg)
    if (!startsWith(arg, "--")) {
      free <- c(free, arg)
    } else if (name %in% flags) {
      given[[name]] <- TRUE
    } else if (!name %in% c(options, repeatable)) {
      wrong("there is no option ", arg)
    } else if (length(args) == 0 || startsWith(args[1], "--")) {
      wrong(arg, " needs a value")
    } else if (name %in% names(given) && !name %in% repeatable) {
      wrong(arg, " is there twice")
    } else {
      given[[name]] <- c(given[[name]], args[1])
      args <- args[-1]
    }
  }
  if (length(free) > length(places)) wrong("one argument too many: ", free[length(places) + 1])
  if (length(free) < length(places)) wrong("the argument <", places[length(free) + 1], "> is missing")
  given[places] <- free
  if (!is.null(given$cores)) {
    given$cores <- suppressWarnings(as.numeric(given$cores))
    if (!a_count$ok(given$cores)) wrong("--cores must be ", a_count$expected)
  }
  given
}

# The words of a command as one line for a shell, with quotes only where they are needed
shell_line <- function(words) {
  plain <- grepl("^[A-Za-z0-9_./:=@%+,-]+$", words)
  paste(ifelse(plain, words, shQuote(words, type = "sh")), collapse = " ")
}
