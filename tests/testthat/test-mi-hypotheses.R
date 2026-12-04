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
    tests <- list(matrix = wald("response", L = L[, rev(colnames(L)), drop = FALSE], null = 1),
                  native = wald(estimate = q, covariance = U, df = df.residual(fit), null = 1),
                  coefficients = wald("response", coefficients = c("wt", "hp")))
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
    list(result = jsonlite::parse_json(cpp$getResults()), q = q, U = as.numeric(U), df = df.residual(fit))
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
  expect_true(is.finite(pooled$F[3L]))
  expect_true(is.null(consumer$poolJaspAnalysis(results, results[[1L]])$results$comparisons$error))
})

test_that("native restrictions preserve coordinate order and validate their covariance", {
  q <- c(left = 1, right = 2)
  U <- diag(2L)
  dimnames(U) <- list(names(q), names(q))
  get <- function(...) jaspAnova:::.miWaldInputs(jaspAnova:::waldTest(...), list(), NULL, NULL)
  expect_error(get(estimate = q, covariance = U[2:1, 2:1], df = 20), "named order")
  bad <- get(estimate = q, covariance = -U, df = 20)
  expect_match(bad$reason, "estimable")
  expect_equal(get(estimate = q, covariance = U, df = 20, null = 1:2)$estimate, c(0, 0))
})
