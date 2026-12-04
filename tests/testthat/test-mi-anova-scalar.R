.miAnovaConsumer <- new.env(parent = globalenv())
sys.source(system.file("examples", "poolJaspResults.R", package = "jaspAnova", mustWork = TRUE), .miAnovaConsumer)

test_that("a single Tukey pair retains its t reference at small pooled df", {
  row <- list(estimate = 1, se = 2, t = 0.5, df = 0.5)
  row$p <- 2 * pt(-abs(row$t), row$df)
  adjustment <- list(method = "tukey", comparisons = TRUE)
  job <- list(columns = c(pAdj = "p", low = "lower", high = "upper"),
              adjustmentSizes = list(pAdj = 2L, low = 2L, high = 2L),
              declaration = list(adjustments = list(pAdj = adjustment, low = adjustment, high = adjustment)))
  result <- .miAnovaConsumer$.jaspAnovaAdjust(data.frame(pAdj = NA_real_, low = NA_real_, high = NA_real_),
                                            list(row), list(job, job), 0.95)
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

test_that("the descriptive CV uses the displayed pooled operands and handles a zero mean locally", {
  native <- function(means, sds) {
    cpp <- jaspBase:::create_cpp_jaspResults("Descriptives", NULL)
    root <- jaspBase:::jaspResultsR$new(cpp)
    options <- list(.miParent = jaspAnova:::miCapture(root, enabled = TRUE))
    tab <- jaspAnova:::.anovaMiTable(options, title = "Descriptives")
    role <- jaspAnova:::mi
    tab$addColumnInfo("Group", type = "string", mi = role("id"))
    tab$addColumnInfo("Mean", type = "number", mi = role("gen"))
    tab$addColumnInfo("SD", type = "number", mi = role("gen", pool = "rms"))
    tab$addColumnInfo("CV", type = "number", mi = role("derived", operation = "ratio", from = c("SD", "Mean")))
    tab$setData(data.frame(Group = c("positive", "negative", "zero"), Mean = means, SD = sds, CV = sds / means))
    root[["summary"]] <- tab
    cpp$complete()
    jsonlite::parse_json(cpp$getResults())
  }
  runs <- list(native(c(2, -2, -1), c(2, 2, 1)), native(c(4, -4, 1), c(8, 8, 1)))
  out <- .miAnovaConsumer$poolJaspResults(runs, runs[[1L]])$summary
  expect_equal(out$CV$CV, c(sqrt(34) / 3, -sqrt(34) / 3, NA_real_))
  expect_equal(out$CV$CV[1:2], (out$SD$SD / out$Mean$Mean)[1:2])
  expect_match(attr(out$CV, "poolingFailure")[3L], "nonzero denominator")
  report <- .miAnovaConsumer$poolJaspAnalysis(runs, runs[[1L]])$results$summary
  expect_identical(report$data[[3L]]$CV, "NA")
  expect_equal(report$data[[3L]]$SD, 1)
})

test_that("correction requirements are resolved by the capture adapter", {
  role <- jaspAnova:::mi
  columns <- list(id = role("id"), q = role("coef"), SE = role("se"), t = role("t"),
                  tukey = role("p", adjust = "tukey"), scheffe = role("p", adjust = "scheffe"),
                  lower = role("lower", adjust = "holm", level = .95))
  data <- data.frame(id = "A", q = 2, SE = 1, df = 20)
  capture <- jaspAnova:::.miCaptureTableInputs(columns, list(), list(), data, 1L, FALSE)
  expect_equal(capture$inputs$.miDf, 20)
  expect_identical(capture$annotations$tukey$comparisons, "unavailable")
  expect_identical(capture$annotations$scheffe$comparisons, "unavailable")
  expect_identical(capture$annotations$lower$adjust, "bonferroni")
  expect_identical(capture$annotations$t$stat, "t")
})

test_that("numbered contrasts use a definition signature without a second row ID", {
  capture <- function(weights, score) {
    cpp <- jaspBase:::create_cpp_jaspResults("Contrasts", NULL)
    root <- jaspBase:::jaspResultsR$new(cpp)
    options <- list(.miParent = jaspAnova:::miCapture(root, enabled = TRUE))
    role <- jaspAnova:::mi
    for (id in c("contrasts", "sibling")) {
      table <- jaspAnova:::.anovaMiTable(options, title = id)
      table$addColumnInfo("Comparison", type = "string", mi = role("id"))
      table$addColumnInfo("score", type = "number", mi = role("gen"))
      if (id == "contrasts") table$mi(definition = data.frame(level = c("A", "B"), weight = weights))
      table$setData(data.frame(Comparison = "1", score = score))
      root[[id]] <- table
    }
    cpp$complete()
    jsonlite::parse_json(cpp$getResults())
  }
  first <- capture(c(-1, 1), 3)
  same <- capture(c(-1, 1), 7)
  opposite <- capture(c(1, -1), 7)
  expect_false(".miWeights" %in% names(first$results$contrasts$data[[1L]]))
  declaration <- jsonlite::parse_json(first$results$contrasts$data[[1L]][[".miPooling"]])
  expect_equal(nchar(declaration$definition), 64L)
  expect_null(declaration$outputs[[1L]]$definition)
  expect_equal(.miAnovaConsumer$poolJaspResults(list(first, same), first)$contrasts$score$score, 5)
  result <- .miAnovaConsumer$poolJaspResults(list(first, opposite), first)
  expect_named(attr(result, "tableErrors"), "contrasts")
  expect_equal(result$sibling$score$score, 5)
})

test_that("one unknown or different contrast rank affects only its adjusted columns", {
  capture <- function(rank) {
    cpp <- jaspBase:::create_cpp_jaspResults("Comparisons", NULL)
    root <- jaspBase:::jaspResultsR$new(cpp)
    opts <- list(.miParent = jaspAnova:::miCapture(root, enabled = TRUE))
    table <- jaspAnova:::.anovaMiTable(opts, title = "Comparisons")
    role <- jaspAnova:::mi
    table$addColumnInfo("term", type = "string", mi = role("id"))
    table$addColumnInfo("estimate", type = "number", mi = role("coef"))
    table$addColumnInfo("SE", type = "number", mi = role("se"))
    table$addColumnInfo("df", type = "number", mi = role("df"))
    table$addColumnInfo("p", type = "pvalue", mi = role("p"))
    table$addColumnInfo("adjusted", type = "pvalue", mi = role("p", adjust = "scheffe", comparisons = rank))
    table$setData(data.frame(term = "A", estimate = 2, SE = 1, df = 20, p = .05, adjusted = .10))
    root[["comparisons"]] <- table
    cpp$complete()
    jsonlite::parse_json(cpp$getResults())
  }
  ref <- capture(2L)
  for (other in list(capture(NULL), capture(3L))) {
    runs <- list(ref, other)
    out <- .miAnovaConsumer$poolJaspResults(runs, ref)
    expect_null(attr(out, "tableErrors"))
    row <- out$comparisons$estimates
    expect_equal(row$estimate, 2)
    expect_true(is.finite(row$p))
    expect_true(is.na(row$adjusted))
    expect_match(attr(row, "poolingFailure")[1L, "adjusted"], "common positive rank")
    rendered <- .miAnovaConsumer$poolJaspAnalysis(runs, ref)$results$comparisons
    expect_equal(rendered$data[[1L]]$estimate, 2)
    expect_identical(rendered$data[[1L]]$adjusted, "NA")
  }
})

test_that("D1 preserves F if the adjusted complete-data denominator lacks a second moment", {
  rows <- lapply(1:5, function(i) list(termIds = c("a", "b"), estimates = c(1 + i/5, 2 - i/5), covariance = diag(2)))
  test <- .miAnovaConsumer$.poolJaspJoint(rows, 5, NULL, "term", preserveStatistic = TRUE)
  expect_true(is.finite(test$F))
  expect_identical(test$df1, 2L)
  expect_true(is.na(test$df2) && is.na(test$p))
  expect_match(test$failedStatistics[["p"]], "second moment")
})
