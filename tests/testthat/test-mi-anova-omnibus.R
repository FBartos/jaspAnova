.miOmnibusFixture <- function() {
  set.seed(62)
  data <- expand.grid(a = factor(letters[1:3]), b = factor(LETTERS[1:2]), id = seq_len(8L))
  data <- data[-c(1, 2, 4, 10, 14, 25), ]
  data$x <- rnorm(nrow(data))
  data$y <- as.integer(data$a) + rnorm(nrow(data))
  data$w <- runif(nrow(data), 0.1, 2)
  data
}

.miNativeAnova <- function(fit, type) {
  switch(type, type1 = stats::anova(fit), type2 = car::Anova(fit, type = 2L),
         type3 = car::Anova(fit, type = 3L)[-1L, , drop = FALSE])
}

test_that("the ANOVA registry detects an aliased fitted coefficient", {
  data <- subset(.miOmnibusFixture(), !(a == "c" & b == "B"))
  fit <- aov(y ~ a * b, data)
  expect_true(anyNA(fit[["coefficients"]]))
  expect_error(jaspAnova:::registerMiModel(list(), "anova", fit), "finite estimate")
})

test_that("the public failure policy can drop a rank-deficient ANOVA run", {
  skip_if_not_installed("mice")
  skip_if_not_installed("mitml")
  data <- .miOmnibusFixture()
  options <- initClassicalAnovaOptions("Anova")
  options$dependent <- "y"
  options$fixedFactors <- c("a", "b")
  options$fixedFactors.types <- c("nominal", "nominal")
  options$modelTerms <- lapply(list("a", "b", c("a", "b")), function(x) list(components = x))
  options$contrasts <- lapply(c("a", "b"), function(x) list(contrast = "none", variable = x))
  options$miPooling <- TRUE
  options$sumOfSquares <- "type1"
  run <- function(d) {
    fit <- jaspTools::runAnalysis("Anova", d, options, view = FALSE, quiet = TRUE)
    list(name = "Anova", status = fit$status, results = fit$results)
  }
  good <- run(data)
  failed <- run(subset(data, !(a == "c" & b == "B")))
  expect_identical(good$status, "complete")
  expect_identical(failed$status, "validationError")
  consumer <- new.env(parent = globalenv())
  sys.source(system.file("examples", "poolJaspResults.R", package = "jaspAnova", mustWork = TRUE), consumer)
  mixed <- list(good, failed, run(transform(data, y = y + 0.1 * x)))
  expect_error(consumer$poolJaspResults(mixed, good), "Imputation 2: .*finite estimate")
  kept <- suppressMessages(consumer$poolJaspResults(mixed, good, on_failure = "drop"))
  expect_identical(attr(kept, "imputations")$retained, c(TRUE, FALSE, TRUE))
})

test_that("signed restrictions reproduce the native Type I, II and III omnibus tests", {
  fit <- aov(y ~ a * b * x, .miOmnibusFixture(), weights = w, contrasts = list(a = contr.sum, b = contr.sum))
  errorDf <- df.residual(fit)
  errorMS <- deviance(fit) / errorDf
  for (type in c("type1", "type2", "type3")) {
    native <- .miNativeAnova(fit, type)
    for (term in head(rownames(native), -1L)) {
      q <- native[term, "Df"]
      f <- native[term, "F value"]
      operands <- jaspAnova:::.miWaldInputs(jaspAnova:::termTests(fit, term, type)[[1L]], list(), f, q)
      expect_null(operands$reason, info = paste(type, term))
      expect_equal(drop(crossprod(operands$estimate, solve(operands$covariance, operands$estimate))), q * f)
    }
  }
})

test_that("simple effect covariance uses the full model error variance", {
  data <- .miOmnibusFixture()
  coding <- list(a = contr.sum, b = contr.sum)
  full <- aov(y ~ a * b * x, data, weights = w, contrasts = coding)
  simple <- aov(y ~ a * x, data, subset = b == "A", weights = w, contrasts = coding["a"])
  errorDf <- df.residual(full)
  errorMS <- deviance(full) / errorDf
  for (type in c("type1", "type2", "type3")) {
    native <- .miNativeAnova(simple, type)
    q <- native["a", "Df"]
    f <- native["a", "Sum Sq"] / (q * errorMS)
    operands <- jaspAnova:::.miWaldInputs(jaspAnova:::termTests(list(simple), "a", type, errorDf, errorMS)[[1L]], list(), f, q)
    expect_null(operands$reason, info = type)
    expect_equal(operands$completeDf, errorDf)
    expect_equal(drop(crossprod(operands$estimate, solve(operands$covariance, operands$estimate))), q * f)
  }
})

test_that("the native design-dependent restrictions change when the completed design changes", {
  data <- .miOmnibusFixture()
  changed <- transform(data, x = x + seq_len(nrow(data)) / 5)
  getRestriction <- function(data, type) {
    fit <- lm(y ~ a * b * x, data, contrasts = list(a = contr.sum, b = contr.sum))
    jaspAnova:::.miLmRestriction(fit, summary(fit)$cov.unscaled, "a", type)
  }
  for (type in c("type1", "type2"))
    expect_false(isTRUE(all.equal(getRestriction(data, type), getRestriction(changed, type))))
  expect_equal(getRestriction(data, "type3"), getRestriction(changed, "type3"))
})

test_that("Type I hypotheses reproduce the native F with uncentred interactions", {
  data <- transform(.miOmnibusFixture(), x = 2010 + 5 * x)
  fit <- lm(y ~ a * b * x, data, weights = w)
  native <- stats::anova(fit)
  for (term in head(rownames(native), -1L)) {
    request <- jaspAnova:::termTests(fit, term, "type1")[[1L]]
    input <- jaspAnova:::.miWaldInputs(request, list(), native[term, "F value"], native[term, "Df"])
    expect_null(input$reason, info = term)
  }
})
