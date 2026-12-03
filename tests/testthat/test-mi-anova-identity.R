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

test_that("a full fit reference identifies incompatible weights and outcomes across tables", {
  set.seed(92)
  data <- data.frame(a = factor(rep(LETTERS[1:3], each = 10L)), score = rnorm(30L), other = rnorm(30L),
                     weight = runif(30L, 1, 2))
  options <- .miIdentityOptions("a")
  options$wlsWeights <- "weight"
  options$wlsWeights.types <- "scale"
  run <- function(data, outcome = "score") {
    settings <- options
    settings$dependent <- outcome
    .miIdentityRun(data, settings)
  }
  full <- run(data)
  nextFit <- run(transform(data, score = 1.05 * score))
  badWeights <- run(transform(data, weight = weight^2))
  badOutcome <- run(data, "other")
  small <- run(data[-c(1L, 11L, 21L), ])
  pooling <- .miIdentityPooling()

  main <- "anovaContainer_anovaTable"
  breakDeclaration <- function(run) {
    tables <- run$results$anovaContainer$collection
    rows <- tables[[main]]$data
    i <- which(vapply(rows, function(row) !is.null(row$.miPooling), FALSE))
    rows[[i]]$.miPooling <- '{"version":3,"error":"Test declaration failure."}'
    rows[[i]]$.miModels <- rows[[i]]$.miFitIdentity <- NULL
    tables[[main]]$data <- rows
    run$results$anovaContainer$collection <- tables
    run
  }
  checkExclusion <- function(pool, candidate, reference, pattern) {
    failed <- tryCatch(pool(candidate, reference), jaspImputationFailure = identity)
    expect_s3_class(failed, "jaspImputationFailure")
    expect_identical(failed$code, "fit_identity")
    expect_identical(failed$id, "bad-fit")
    expect_match(conditionMessage(failed), pattern)
    retained <- suppressMessages(pool(candidate, reference, on_failure = "drop"))
    audit <- attr(retained, "imputations")
    expect_identical(audit$retained, c(TRUE, FALSE, TRUE))
    expect_identical(audit$id[2L], "bad-fit")
    expect_identical(audit$code[2L], "fit_identity")
    expect_match(audit$reason[2L], pattern)
    retained
  }
  weighted <- list(first = full, "bad-fit" = badWeights, last = nextFit)
  differentSample <- list(first = full, "bad-fit" = small, last = nextFit)
  incompatible <- lapply(list(first = full, "bad-fit" = badOutcome, last = nextFit), breakDeclaration)
  fullReference <- pooling$jaspPoolingReference(full)
  partialReference <- pooling$jaspPoolingReference(small)
  incompatibleReference <- pooling$jaspPoolingReference(breakDeclaration(full))
  for (pool in list(pooling$poolJaspResults, pooling$poolJaspAnalysis)) {
    checkExclusion(pool, weighted, fullReference, "fixed analysis weights")
    checkExclusion(pool, differentSample, fullReference, "ordered analysis sample")
    checkExclusion(pool, incompatible, incompatibleReference, "response")
    for (mode in c("error", "drop"))
      expect_error(pool(weighted, partialReference, on_failure = mode), "Supply a full reference",
                   class = "jaspImputationFailure")
  }
  healthy <- suppressMessages(pooling$poolJaspResults(
    list(full, breakDeclaration(nextFit)), fullReference, on_failure = "drop"))
  expect_identical(attr(healthy, "imputations")$retained, c(TRUE, TRUE))
  expect_match(attr(healthy, "tableErrors")[[main]], "Test declaration failure")
  expect_true(any(endsWith(names(healthy), "_tableDescriptives")))
  expect_named(pooling$poolJaspResults(list(full, nextFit), partialReference), names(pooling$poolJaspResults(
    list(full, nextFit), fullReference)))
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
  expect_error(pooling$jaspPoolingCases(ordinary, data$caseId[-1L]), "every fitted observation")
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

test_that("ANOVA captures need a readable fit identity even with a broken main declaration", {
  set.seed(52)
  data <- data.frame(a = factor(rep(LETTERS[1:3], each = 10L)), score = rnorm(30L))
  options <- .miIdentityOptions("a")
  first <- .miIdentityRun(data, options)
  second <- .miIdentityRun(transform(data, score = 1.08 * score), options)
  pooling <- .miIdentityPooling()
  reference <- pooling$jaspPoolingReference(first)
  old <- first
  old$name <- NULL
  removeIdentity <- function(nodes) {
    lapply(nodes, function(node) {
      if (!is.list(node)) return(node)
      if (is.list(node$data)) node$data <- lapply(node$data, function(row) {
        row$.miFitIdentity <- NULL
        row
      })
      if (is.list(node$collection)) node$collection <- removeIdentity(node$collection)
      node
    })
  }
  old$results <- removeIdentity(old$results)
  main <- "anovaContainer_anovaTable"
  rows <- old$results$anovaContainer$collection[[main]]$data
  i <- which(vapply(rows, function(row) !is.null(row$.miPooling), FALSE))
  rows[[i]]$.miPooling <- '{"version":3,"error":"Test declaration failure."}'
  rows[[i]]$.miFitIdentity <- "unreadable"
  old$results$anovaContainer$collection[[main]]$data <- rows
  expect_error(pooling$jaspPoolingReference(old), "Recapture")
  oldReference <- reference
  oldReference$fitIdentity <- NULL
  expect_error(pooling$jaspPoolingReference(oldReference), "Recapture", class = "jaspImputationFailure")
  for (pool in list(pooling$poolJaspResults, pooling$poolJaspAnalysis)) {
    runs <- list(first, old, second)
    expect_error(pool(runs, reference), "Imputation 2: .*Recapture", class = "jaspImputationFailure")
    dropped <- suppressMessages(pool(runs, reference, on_failure = "drop"))
    audit <- attr(dropped, "imputations")
    expect_identical(audit$retained, c(TRUE, FALSE, TRUE))
    expect_identical(audit$code[2L], "fit_identity")
    expect_match(audit$reason[2L], "Recapture")
  }
})
