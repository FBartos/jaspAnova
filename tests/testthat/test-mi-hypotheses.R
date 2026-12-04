test_that("ordinary tables pool registered and native Wald tests through the same API", {
  consumer <- new.env(parent = globalenv())
  sys.source(system.file("examples", "poolJaspResults.R", package = "jaspAnova", mustWork = TRUE), consumer)
  role <- jaspAnova:::mi
  wald <- jaspAnova:::waldTest
  capture <- function(fit, append) {
    cpp <- jaspBase:::create_cpp_jaspResults("Joint tests", NULL)
    root <- jaspBase:::jaspResultsR$new(cpp)
    parent <- jaspAnova:::registerMiModel(root, "response", fit)
    native <- jaspBase::createJaspTable(title = "Joint tests")
    tab <- jaspAnova:::.miTable$new(jaspObject = native$.__enclos_env__$private$jaspObject,
                                    models = attr(parent, "miModels"), capture = TRUE)
    tab$addColumnInfo("term", type = "string", mi = role("id"))
    tab$addColumnInfo("F", type = "number", mi = role("F"))
    tab$addColumnInfo("p", type = "pvalue", mi = role("p"))
    beta <- stats::coef(fit)
    L <- matrix(c(0, 1, 2), nrow = 1L, dimnames = list("difference", names(beta)))
    q <- setNames(as.numeric(L %*% beta), "difference")
    U <- L %*% stats::vcov(fit) %*% t(L)
    tests <- list(groups = wald("response", L = L[, rev(colnames(L)), drop = FALSE], null = 1),
                  native = wald(estimate = q, covariance = U, df = df.residual(fit), null = 1),
                  coefficients = wald("response", coefficients = c("wt", "hp"), null = c(wt = 0, hp = 0)))
    effects <- beta[c("wt", "hp")]
    joint <- crossprod(effects, solve(stats::vcov(fit)[names(effects), names(effects)], effects)) / 2
    F <- c(rep(as.numeric((q - 1)^2 / U), 2), as.numeric(joint))
    df1 <- c(1, 1, 2)
    rows <- data.frame(term = names(tests), F = F, p = stats::pf(F, df1, df.residual(fit), lower.tail = FALSE))
    if (append) {
      for (i in seq_along(tests)) {
        tab$mi(tests = tests[i])
        tab$addRows(as.list(rows[i, ]))
      }
    } else {
      tab$mi(tests = tests)
      tab$setData(rows)
    }
    root[["comparisons"]] <- tab
    cpp$complete()
    list(result = jsonlite::parse_json(cpp$getResults()), q = q, U = as.numeric(U),
         effects = effects, V = stats::vcov(fit)[names(effects), names(effects)])
  }
  runs <- lapply(1:4, function(i) {
    data <- transform(mtcars, mpg = mpg + i * sin(hp))
    capture(lm(mpg ~ wt + hp, data), append = i %% 2L == 0L)
  })
  results <- lapply(runs, `[[`, "result")
  pooled <- consumer$poolJaspResults(results, results[[1L]])$comparisons$omnibus
  estimate <- vapply(runs, `[[`, 0, "q") - 1
  variance <- mean(vapply(runs, `[[`, 0, "U")) + (1 + 1 / length(runs)) * var(estimate)
  expect_equal(pooled$F[1:2], rep(mean(estimate)^2 / variance, 2))
  expect_equal(pooled$p[1L], pooled$p[2L])
  effects <- do.call(rbind, lapply(runs, `[[`, "effects"))
  within <- Reduce(`+`, lapply(runs, `[[`, "V")) / length(runs)
  riv <- (1 + 1 / length(runs)) * sum(diag(solve(within, stats::cov(effects)))) / 2
  meanEffect <- colMeans(effects)
  expectedF <- as.numeric(crossprod(meanEffect, solve(within, meanEffect))) / (2 * (1 + riv))
  expect_equal(pooled$F[3L], expectedF)
  expect_true(is.null(consumer$poolJaspAnalysis(results, results[[1L]])$results$comparisons$error))
})

test_that("native restrictions preserve coordinate order and validate their covariance", {
  q <- c(left = 1, right = 2)
  U <- diag(2L)
  dimnames(U) <- list(names(q), names(q))
  get <- function(...) jaspAnova:::.miWaldInputs(jaspAnova:::waldTest(...), list(), NULL, NULL)
  expect_error(get(estimate = q, covariance = U[2:1, 2:1], df = 20), "named order")
  bad <- get(estimate = q, covariance = -U, df = 20)
  expect_match(bad$reason, "positive definite")
  expect_equal(get(estimate = q, covariance = U, df = 20, null = 1:2)$estimate, c(0, 0))
})

test_that("an empty or undefined native test behaves the same in both row-writing forms", {
  role <- jaspAnova:::mi
  roles <- list(term = role("id"), F = role("F"), df2 = role("df2"), p = role("p"))
  U <- matrix(1, dimnames = list("slope", "slope"))
  spec <- jaspAnova:::waldTest(estimate = c(slope = 2), covariance = U, df = 20)
  tests <- list(groups = spec, residual = NULL)
  rows <- data.frame(term = names(tests), F = c(4, NA), df2 = c(20, NA), p = c(.06, NA))
  capture <- function(rows, batch)
    jaspAnova:::.miCaptureTests(tests, roles, rows, 2L, batch, list())
  columnWise <- capture(rows, FALSE)
  rowWise <- function(rows) lapply(seq_len(nrow(rows)), function(i) as.list(rows[i, , drop = FALSE]))
  expect_identical(columnWise, capture(rowWise(rows), TRUE))
  expect_equal(unname(columnWise$type), c("linear", "skip"))
  expect_equal(jsonlite::fromJSON(columnWise$operands[1L])$estimate, 2)
  rows$df2[1L] <- 5
  expect_match(capture(rows, FALSE)$operands[1L], "degrees of freedom")
  rows$F <- NULL
  expect_identical(capture(rows, FALSE), capture(rowWise(rows), TRUE))
  expect_match(capture(rows, FALSE)$operands[1L], "unavailable")
  rows$p[2L] <- .1
  expect_error(capture(rows, FALSE), "each populated test row")
})

test_that("scalar columns can explicitly use their registered model's residual df", {
  role <- jaspAnova:::mi
  annotations <- list(key = role("id"), estimate = role("coef"), se = role("se"), p = role("p"))
  data <- data.frame(key = "slope", estimate = 2, se = 1, p = .05)
  capture <- function(model) jaspAnova:::.miCaptureTableInputs(annotations, list(),
    list(df = jaspAnova:::miModel(model)), data, 1L, FALSE, list(fit = list(df = 27L)))
  expect_equal(capture("fit")$inputs$.miDf, 27)
  expect_error(capture("other"), "Unknown registered model")
})

test_that("standalone term-test notes retain the native sums-of-squares type", {
  fit <- lm(mpg ~ factor(cyl), data = mtcars)
  native <- stats::anova(fit)
  roles <- list(term = jaspAnova:::mi("id"), F = jaspAnova:::mi("F"), p = jaspAnova:::mi("p"))
  rows <- data.frame(term = "cyl", F = native[1L, "F value"], p = native[1L, "Pr(>F)"])
  tests <- jaspAnova:::termTests(list(fit), "factor(cyl)", "type3")
  cap <- jaspAnova:::.miCaptureTableInputs(roles, list(), list(tests = tests), rows, 1L, FALSE)
  recipes <- jaspAnova:::.miTestRecipes(cap$annotations, "term", list(term = "term"), list("term"))
  expect_match(recipes[[1L]]$display$note, "Type III sums of squares", fixed = TRUE)
})
