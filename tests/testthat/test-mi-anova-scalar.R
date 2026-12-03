.miAnovaConsumer <- new.env(parent = globalenv())
sys.source(system.file("examples", "poolJaspResults.R", package = "jaspAnova", mustWork = TRUE), .miAnovaConsumer)

test_that("a single Tukey pair retains its t reference at small pooled df", {
  row <- list(estimate = 1, se = 2, t = 0.5, df = 0.5)
  row$p <- 2 * pt(-abs(row$t), row$df)
  adjustment <- list(method = "tukey", comparisons = 2L)
  job <- list(columns = c(pAdj = "p", low = "lower", high = "upper"),
              declaration = list(adjustments = list(pAdj = adjustment, low = adjustment, high = adjustment)))
  result <- .miAnovaConsumer$.jaspAnovaAdjust(data.frame(pAdj = NA_real_, low = NA_real_, high = NA_real_),
                                            list(row), job, 0.95)
  expect_equal(result$pAdj, row$p)
  expect_equal(c(result$low, result$high), row$estimate + c(-1, 1) * qt(0.975, row$df) * row$se)
})

test_that("a missing group SE preserves the defined pooled mean", {
  rule <- .miAnovaConsumer$.jaspPoolingRules$anovaVariance
  result <- rule$pool(list(list(estimate = 2, stdError = 1), list(estimate = 4, stdError = NA_real_)),
                      NULL, NULL, "mean")
  expect_equal(result$estimate, 3)
  expect_identical(result$se, NA_real_)
  expect_named(result$failedStatistics, "se")
})

test_that("D1 preserves F if the adjusted complete-data denominator lacks a second moment", {
  rows <- lapply(1:5, function(i) list(termIds = c("a", "b"), estimates = c(1 + i/5, 2 - i/5), covariance = diag(2)))
  test <- .miAnovaConsumer$.poolJaspJoint(rows, 5, NULL, "term", preserveStatistic = TRUE)
  expect_true(is.finite(test$F))
  expect_identical(test$df1, 2L)
  expect_true(is.na(test$df2) && is.na(test$p))
  expect_match(test$failedStatistics[["p"]], "second moment")
})
