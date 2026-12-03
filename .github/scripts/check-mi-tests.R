# Run from the module root. The example setup restores the development overlay
# and prepares the native JASP resources before any testthat checks run.
source("inst/examples/mi-setup.R")
loadNamespace("mice")
loadNamespace("mitml")

results <- testthat::test_dir("tests/testthat", filter = "^mi-", reporter = "summary", stop_on_failure = TRUE)
summary <- as.data.frame(results)
if (!nrow(summary) || any(summary$skipped))
  stop("The MI test suite must run without skipped tests.", call. = FALSE)
cat(sum(summary$passed), "expectations passed across", nrow(summary), "MI test cases; zero skips.\n")
