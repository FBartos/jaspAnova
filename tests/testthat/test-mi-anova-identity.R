.miIdentityOptions <- function(factors) {
  options <- initClassicalAnovaOptions("Anova")
  options$dependent <- "score"
  options$fixedFactors <- factors
  options$fixedFactors.types <- rep("nominal", length(factors))
  options$modelTerms <- lapply(factors, function(factor) list(components = factor))
  options$contrasts <- lapply(factors, function(factor) list(contrast = "none", variable = factor))
  options$miPooling <- TRUE
  options$descriptives <- TRUE
  options
}

.miIdentityRun <- function(data, options) {
  result <- jaspTools::runAnalysis("Anova", data, options, view = FALSE, quiet = TRUE)
  expect_identical(result$status, "complete")
  result
}

.miIdentityPooling <- function() {
  pooling <- new.env()
  sys.source(system.file("examples", "poolJaspResults.R", package = "jaspAnova", mustWork = TRUE), pooling)
  pooling
}

test_that("weighted ANOVA uses the shared registry and its fitted test operands", {
  set.seed(92)
  data <- data.frame(a = factor(rep(LETTERS[1:3], each = 10L)), score = rnorm(30L),
                     weight = runif(30L, 1, 2))
  options <- .miIdentityOptions("a")
  options$wlsWeights <- "weight"
  options$wlsWeights.types <- "scale"
  full <- .miIdentityRun(data, options)
  second <- .miIdentityRun(transform(data, score = score + 2), options)
  pooling <- .miIdentityPooling()
  reference <- pooling$jaspPoolingReference(full)
  main <- "anovaContainer_anovaTable"
  registry <- reference$groups[[main]]$models
  expect_named(registry, "anova")
  expect_length(registry$anova, 3L)
  expect_false("fitIdentity" %in% names(reference))
  table <- full$results$anovaContainer$collection[[main]]
  expect_false(any(vapply(table$data, function(row) ".miFitIdentity" %in% names(row), FALSE)))
  ordinary <- stats::anova(stats::lm(score ~ a, data = data, weights = weight))
  # Adding a constant preserves the tested differences and their within-fit covariance.
  result <- pooling$poolJaspResults(list(full, second), reference)
  expect_equal(result[[main]]$omnibus[["F value"]], ordinary[["F value"]][1L], tolerance = 1e-7)

  loseLevel <- transform(data, a = factor(ifelse(a == "C", "B", as.character(a))))
  reduced <- .miIdentityRun(loseLevel, options)
  breakDeclaration <- function(run) {
    rows <- run$results$anovaContainer$collection[[main]]$data
    i <- which(vapply(rows, function(row) !is.null(row$.miPooling), FALSE))
    rows[[i]]$.miPooling <- '{"version":3,"error":"Test declaration failure."}'
    run$results$anovaContainer$collection[[main]]$data <- rows
    run
  }
  runs <- list(first = full, missing = breakDeclaration(reduced), last = second)
  for (pool in list(pooling$poolJaspResults, pooling$poolJaspAnalysis)) {
    expect_error(pool(runs, reference), "coefficient names", class = "jaspImputationFailure")
    retained <- suppressMessages(pool(runs, reference, on_failure = "drop"))
    audit <- attr(retained, "imputations")
    expect_identical(audit$retained, c(TRUE, FALSE, TRUE))
    expect_identical(audit$code[2L], "model")
  }
  expect_error(pooling$poolJaspResults(list(full, second), reduced), "reference is missing coefficients")
  healthy <- pooling$poolJaspResults(list(full, breakDeclaration(second)), reference, on_failure = "drop")
  expect_identical(attr(healthy, "imputations")$retained, c(TRUE, TRUE))
  expect_match(attr(healthy, "tableErrors")[[main]], "Test declaration failure")
})

test_that("an imputed factor can change Levene cells while the fitted ANOVA still pools", {
  set.seed(72)
  data <- expand.grid(a = factor(LETTERS[1:3]), b = factor(letters[1:2]), id = seq_len(8L))
  data$score <- as.integer(data$a) + rnorm(nrow(data))
  changed <- data
  changed$b[changed$a == "A"] <- "b"
  options <- .miIdentityOptions(c("a", "b"))
  options$descriptives <- FALSE
  options$homogeneityTests <- TRUE
  options$kruskalWallisFactors <- "b"
  options$simpleMainEffectFactor <- "a"
  options$simpleMainEffectModeratorFactorOne <- "b"
  runs <- list(.miIdentityRun(data, options), .miIdentityRun(changed, options))
  pooling <- .miIdentityPooling()
  reference <- pooling$jaspPoolingReference(runs[[1L]])
  result <- pooling$poolJaspResults(runs, reference)
  resultFor <- function(result, ending) result[[which(endsWith(names(result), ending))]]
  expect_true(all(is.finite(resultFor(result, "_anovaTable")$omnibus[["F value"]])))
  expect_true(is.na(resultFor(result, "_leveneTable")$leveneOmnibus$F))
  expect_match(attr(resultFor(result, "_leveneTable")$leveneOmnibus, "poolingFailure"), "Levene grouping")
  expect_true(is.finite(resultFor(result, "_kruskalTable")$rankOmnibus$statistic))
  expect_true(anyNA(resultFor(result, "_simpleEffectsTable")$omnibus[["F value"]]))
  report <- pooling$poolJaspAnalysis(runs, reference, on_failure = "drop")
  expect_identical(attr(report, "imputations")$retained, c(TRUE, TRUE))
  levene <- report$results$anovaContainer$collection$anovaContainer_assumptionsContainer$collection
  expect_match(vapply(levene[[1L]]$footnotes, `[[`, "", "text"), "Levene grouping")
})

test_that("a Kruskal-Wallis grouping change can leave its ANOVA fit intact", {
  set.seed(69)
  data <- expand.grid(a = factor(LETTERS[1:3]), b = factor(letters[1:3]), id = seq_len(6L))
  data$score <- as.integer(data$a) + rnorm(nrow(data))
  changed <- data
  changed$b[changed$b == "c"] <- "b"
  options <- .miIdentityOptions(c("a", "b"))
  options$modelTerms <- options$modelTerms[1L]
  options$descriptives <- FALSE
  options$kruskalWallisFactors <- "b"
  runs <- list(.miIdentityRun(data, options), .miIdentityRun(changed, options))
  pooling <- .miIdentityPooling()
  reference <- pooling$jaspPoolingReference(runs[[1L]])
  result <- suppressMessages(pooling$poolJaspResults(runs, reference, on_failure = "drop"))
  expect_identical(attr(result, "imputations")$retained, c(TRUE, TRUE))
  anova <- result[[which(endsWith(names(result), "_anovaTable"))]]$omnibus
  rank <- result[[which(endsWith(names(result), "_kruskalTable"))]]$rankOmnibus
  expect_true(is.finite(anova[["F value"]]))
  expect_true(is.na(rank$statistic))
  expect_match(attr(rank, "poolingFailure"), "Kruskal-Wallis grouping")
})

test_that("persistent case IDs identify reordered and replaced participants", {
  set.seed(51)
  data <- data.frame(a = factor(rep(LETTERS[1:3], each = 10L)), score = rnorm(30L),
                     caseId = sprintf("subject-%02i", 1:30))
  pooling <- .miIdentityPooling()
  options <- .miIdentityOptions("a")
  run <- function(data) .miIdentityRun(data, options)
  attach <- function(data) pooling$jaspPoolingCases(run(data), data$caseId)
  ordinary <- run(data)
  completed <- transform(data, score = 1.05 * score)
  good <- attach(completed)
  full <- pooling$jaspPoolingCases(ordinary, data$caseId)
  reversed <- data[rev(seq_len(nrow(data))), ]
  reordered <- run(reversed)
  badOrder <- pooling$jaspPoolingCases(reordered, reversed$caseId)
  replaced <- data
  replaced$caseId[1L] <- "new-subject"
  replaced$score[1L] <- 2
  badRoster <- attach(replaced)
  extra <- transform(data[c(1L, 11L, 21L), ], caseId = paste0(caseId, "-extra"))
  badCount <- attach(rbind(data, extra))
  small <- attach(data[-c(1L, 11L, 21L), ])
  structural <- pooling$jaspPoolingReference(small, fullRoster = FALSE)
  reference <- pooling$jaspPoolingReference(full)
  expect_identical(pooling$jaspPoolingCases(full, data$caseId), full)
  expect_error(pooling$jaspPoolingCases(full, rev(data$caseId)), "already has a different")
  expect_error(pooling$jaspPoolingCases(ordinary, rep("duplicate", nrow(data))), "unique")
  expect_error(pooling$jaspPoolingCases(ordinary, replace(data$caseId, 1L, NA)), "nonmissing")
  expect_error(pooling$jaspPoolingCases(ordinary, character()), "nonmissing")
  expect_identical(full$.miCaseRoster$n, nrow(data))
  expect_named(full$.miCaseRoster, c("n", "fingerprint"))
  envelope <- full[intersect(names(full), c("name", "status", "results", ".miCaseRoster"))]
  encoded <- jsonlite::toJSON(envelope, auto_unbox = TRUE, null = "null", digits = NA)
  expect_identical(pooling$jaspPoolingReference(encoded)$caseRoster, reference$caseRoster)

  positional <- pooling$jaspPoolingReference(ordinary)
  expect_null(attr(pooling$poolJaspResults(list(ordinary, reordered), positional), "tableErrors"))
  expect_null(attr(pooling$poolJaspResults(list(full, good), structural), "tableErrors"))
  expect_error(pooling$poolJaspResults(list(full, good), small), "case IDs or their order differ",
               class = "jaspImputationFailure")
  for (pool in list(pooling$poolJaspResults, pooling$poolJaspAnalysis)) {
    for (bad in list(badOrder, badRoster, badCount, reordered)) {
      runs <- list(first = full, "bad-cases" = bad, last = good)
      failed <- tryCatch(pool(runs, reference), jaspImputationFailure = identity)
      expect_s3_class(failed, "jaspImputationFailure")
      expect_identical(failed$code, "case_ids")
      expect_identical(failed$id, "bad-cases")
      dropped <- suppressMessages(pool(runs, reference, on_failure = "drop"))
      audit <- attr(dropped, "imputations")
      expect_identical(audit$retained, c(TRUE, FALSE, TRUE))
      expect_identical(audit$code[2L], "case_ids")
      expect_match(audit$reason[2L], "case IDs")
    }
    for (mode in c("error", "drop"))
      expect_error(pool(list(full, badOrder, good), structural, on_failure = mode), "Supply a full reference",
                   class = "jaspImputationFailure")
    mixed <- suppressMessages(pool(list(full, reordered, good), positional, on_failure = "drop"))
    expect_identical(attr(mixed, "imputations")$retained, c(TRUE, FALSE, TRUE))
  }
  failed <- list(name = "Anova", status = "fatalError", results = list(errorMessage = "Test analysis failure."))
  expect_identical(pooling$jaspPoolingCases(failed, data$caseId), failed)
  failed$status <- "complete"
  failed$results$error <- TRUE
  expect_identical(pooling$jaspPoolingCases(failed, data$caseId), failed)
})
