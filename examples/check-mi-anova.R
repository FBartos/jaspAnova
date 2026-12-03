# Run from the jaspAnova checkout in the same environment as mi-anova.R.
source("inst/examples/mi-anova.R", local = TRUE)

tablesIn <- function(nodes) {
  tables <- list()
  for (node in nodes) {
    if (!is.list(node)) next
    if (!is.null(node$schema)) tables[[node$name]] <- node
    if (!is.null(node$collection)) tables <- c(tables, tablesIn(node$collection))
  }
  tables
}

checkTables <- function(runs, reference, expected) {
  for (run in runs) {
    if (!identical(run$status, "complete") || isTRUE(run$results$error))
      stop("ANOVA source run failed. ", run$results$errorMessage)
  }
  source <- Filter(function(tab) length(tab$data) && is.null(tab$error), tablesIn(runs[[1L]]$results))
  for (suffix in expected) {
    if (!any(endsWith(names(source), suffix)))
      stop("Missing populated ANOVA table with suffix ", suffix)
  }
  declared <- vapply(source, function(tab) any(vapply(tab$data, function(row) !is.null(row$.miPooling), FALSE)), FALSE)
  if (!all(declared)) stop("Missing pooling declaration for ", paste(names(source)[!declared], collapse = ", "))
  stopifnot(isTRUE(validateJaspPoolingDeclarations(reference)))
  numeric <- poolJaspResults(runs, reference = reference)
  report <- tablesIn(poolJaspAnalysis(runs, reference = reference)$results)
  unavailable <- Filter(function(tab) !is.null(tab$error), report[names(source)])
  if (length(unavailable))
    stop(paste(vapply(unavailable, function(tab) paste(tab$name, tab$error$errorMessage), ""), collapse = "\n"))
  stopifnot(is.null(attr(numeric, "tableErrors")), setequal(names(numeric), names(source)),
            all(names(source) %in% names(report)),
            identical(lengths(lapply(report[names(source)], `[[`, "data")), lengths(lapply(source, `[[`, "data"))))
  list(numeric = numeric, report = report)
}

base <- checkTables(jaspResults, poolingReference,
                    c("_anovaTable", "_contrastTable", "_tableDescriptives", "_marginalMeansContainer_treatment"))

# The finite-df D1 reference uses q*(m-1) > 4. A smaller pool retains its
# joint statistic and numerator df, while the p-value explains the missing df.
for (m in 2:3) {
  small <- poolJaspResults(jaspResults[seq_len(m)], poolingReference)$anovaContainer_anovaTable$omnibus
  joint <- which(small$Df == 2L)
  stopifnot(length(joint) > 0L, all(is.finite(small[["F value"]][joint])),
            all(is.na(small[["Pr(>F)"]][joint])), all(is.na(small$.miOmnibusDf2[joint])),
            all(grepl("finite-df D1", attr(small, "poolingFailure")[joint, "Pr(>F)"])))
}

# Strip transport metadata before comparing ordinary cells and schema. Capture
# is opt-in and must leave the visible source results identical.
visible <- function(table) {
  semanticField <- function(field) !startsWith(field, ".mi")
  table$schema$fields <- Filter(function(field) semanticField(field$name), table$schema$fields)
  table$data <- lapply(table$data, function(row) row[semanticField(names(row))])
  table
}
ordinary <- analyse(completed[[1L]], capture = FALSE)
plain <- tablesIn(ordinary$results)
captured <- tablesIn(jaspResults[[1L]]$results)
stopifnot(identical(ordinary$status, "complete"), identical(names(plain), names(captured)),
          identical(plain, lapply(plain, visible)),
          identical(plain, lapply(captured, visible)))

expectFailure <- function(expr, pattern) {
  error <- tryCatch(force(expr), error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}
for (pool in list(poolJaspResults, poolJaspAnalysis))
  expectFailure(pool(jaspResults, reference = poolingReference, rules = list(model_comparison = "likelihood")),
                "likelihood")

# Changing a fit's outcome changes the estimates, never the intended structure.
alternate <- referenceData
alternate$score <- alternate$score + seq_len(nrow(alternate)) / 10
alternateRef <- jaspPoolingReference(analyse(alternate))
stopifnot(identical(base$numeric, poolJaspResults(jaspResults, reference = alternateRef)))

# A missing or malformed imputation is rejected or excluded as a whole,
# consistently in both interfaces.
incomplete <- analyse(study)
stopifnot(!identical(incomplete$status, "complete") || isTRUE(incomplete$results$error) ||
            !length(tablesIn(incomplete$results)))
malformed <- jaspResults[[2L]]
malformed$results$anovaContainer$collection$anovaContainer_anovaTable$data <- NULL
for (bad in list(incomplete, malformed)) {
  mixed <- list(jaspResults[[1L]], bad, jaspResults[[3L]])
  expectFailure(poolJaspResults(mixed, reference = poolingReference), "Imputation 2")
  expectFailure(poolJaspAnalysis(mixed, reference = poolingReference), "Imputation 2")
  dropped <- suppressMessages(poolJaspResults(mixed, reference = poolingReference, on_failure = "drop"))
  report <- poolJaspAnalysis(mixed, reference = poolingReference, on_failure = "drop")
  stopifnot(identical(attr(dropped, "imputations"), attr(report, "imputations")),
            identical(attr(dropped, "imputations")$retained, c(TRUE, FALSE, TRUE)))
  attr(dropped, "imputations") <- NULL
  stopifnot(identical(dropped, poolJaspResults(mixed[c(1L, 3L)], reference = poolingReference)))
}

# Enable each post-hoc method, both supported and unavailable corrections, the
# interaction-conditional tables, the rank tests, and the assumption checks.
comparisons <- function(dat, type = "type3", adjustment = "bonferroni", bootstrap = FALSE) {
  set.seed(9)
  result <- jaspTools::runAnalysisSyntax(
    jaspAnova::Anova(data = dat, dependent = ~ score, fixedFactors = ~ treatment + setting,
      modelTerms = ~ treatment * setting, sumOfSquares = type,
      homogeneityTests = TRUE, vovkSellke = TRUE,
      effectSizeEstimates = TRUE, effectSizePartialEtaSquared = TRUE, effectSizeCi = TRUE,
      simpleMainEffectFactor = ~ treatment, simpleMainEffectModeratorFactorOne = ~ setting,
      simpleEffectSizeEstimates = TRUE, simpleEffectSizeCi = TRUE,
      kruskalWallisFactors = ~ treatment, kruskalEffectSizeEstimates = TRUE,
      postHocTerms = if (bootstrap) ~ treatment else ~ treatment + treatment:setting,
      postHocConditionalTable = !bootstrap,
      postHocTypeDunn = TRUE, postHocTypeGames = TRUE, postHocTypeDunnet = TRUE,
      postHocTypeStandardEffectSize = TRUE, postHocCi = TRUE, postHocLetterTable = TRUE, postHocSignificanceFlag = TRUE,
      postHocTypeStandardBootstrap = bootstrap, postHocTypeStandardBootstrapSamples = 100L,
      postHocCorrectionBonferroni = TRUE, postHocCorrectionHolm = TRUE,
      postHocCorrectionSidak = TRUE, postHocCorrectionFdr = TRUE, postHocCorrectionScheffe = TRUE,
      marginalMeanTerms = ~ treatment, marginalMeanComparedToZero = TRUE,
      marginalMeanCiCorrection = adjustment, marginalMeanBootstrap = bootstrap,
      marginalMeanBootstrapSamples = 100L, miPooling = TRUE),
    view = FALSE, quiet = TRUE
  )
  list(name = "Anova", status = result$status, results = result$results)
}

checked <- function(run, inputs, expected, ...) {
  ref <- jaspPoolingReference(run(referenceData, ...))
  checkTables(lapply(inputs, run, ...), ref, expected)
}
comparisonTables <- checked(comparisons, completed[1:3],
  c("_simpleEffectsTable", "_kruskalTable", "_leveneTable", "_treatmentLetterTable",
    "_postHocStandardContainer_treatment1", "_postHocGamesContainer_treatment",
    "_postHocDunnettContainer_treatment", "_dunnContainer_treatment"))

standard <- comparisonTables$report[["anovaContainer_postHocContainer_postHocStandardContainer_treatment1"]]
for (row in standard$data) {
  for (column in c("bonferroni", "holm", "BH", "sidak", "tukey", "scheffe")) {
    markers <- unlist(row$.footnotes[[column]], use.names = FALSE)
    stars <- sum(row[[column]] < c(.05, .01, .001))
    expected <- if (stars) strrep("*", stars) else character()
    stopifnot(identical(grep("^\\*+$", markers, value = TRUE), expected))
  }
}
notes <- vapply(standard$footnotes, `[[`, "", "text")
stopifnot(any(grepl("Confidence intervals use tukey", notes, fixed = TRUE)),
          any(grepl("intervals use bonferroni", notes, fixed = TRUE)))
statistics <- readCells(standard, c("t.ratio", "df"))
t <- statistics[, 1L]
df <- statistics[, 2L]
p <- 2 * pt(-abs(t), df)
stopifnot(isTRUE(all.equal(readCells(standard, c("bonferroni", "holm", "BH", "sidak", "tukey", "scheffe")),
  unname(cbind(p.adjust(p, "bonferroni"), p.adjust(p, "holm"), p.adjust(p, "BH"),
               -expm1(length(p) * log1p(-p)), ptukey(sqrt(2) * abs(t), 3, df, lower.tail = FALSE),
               pf(t^2 / 2, 2, df, lower.tail = FALSE))),
  tolerance = 1e-10)))
meanDifferences <- readCells(standard, c("estimate", "SE"))
margin <- qtukey(0.95, 3, df) / sqrt(2) * meanDifferences[, 2L]
stopifnot(isTRUE(all.equal(readCells(standard, c("lower.CL", "upper.CL")),
  cbind(meanDifferences[, 1L] - margin, meanDifferences[, 1L] + margin), tolerance = 1e-10)))

assertUnavailable <- function(suffix, field) {
  tables <- comparisonTables$report[endsWith(names(comparisonTables$report), suffix)]
  stopifnot(length(tables) > 0L)
  for (tab in tables)
    stopifnot(length(tab$data) > 0L, all(vapply(tab$data, function(row) identical(row[[field]], "NA"), FALSE)))
}
assertUnavailable("_postHocGamesContainer_treatment", "pTukey")
assertUnavailable("_postHocDunnettContainer_treatment", "p")
assertUnavailable("_dunnContainer_treatment", "pval")

conditional <- Filter(function(tab) grepl("Conditional on", tab$title, fixed = TRUE), comparisonTables$report)
conditional <- conditional[!endsWith(names(conditional), "_diagnostics")]
stopifnot(length(conditional) == 2L)
for (tab in conditional) {
  moderator <- sub("^.*Conditional on ", "", tab$title)
  strata <- split(seq_along(tab$data), vapply(tab$data, `[[`, "", moderator))
  statistics <- readCells(tab, c("t.ratio", "df", "holm"))
  for (indices in strata) {
    p <- 2 * pt(-abs(statistics[indices, 1]), statistics[indices, 2])
    stopifnot(isTRUE(all.equal(statistics[indices, 3], p.adjust(p, "holm"), tolerance = 1e-10)))
  }
}

bootstrap <- checked(comparisons, completed[1:2],
  c("_marginalMeansContainer_treatment", "_postHocStandardContainer_treatment1"), bootstrap = TRUE)$report
stopifnot(all(vapply(bootstrap[[meanId]]$data, function(row) identical(row$lsmean, "NA") &&
  identical(row$lower.CL, "NA"), FALSE)),
  all(vapply(bootstrap[[standard$name]]$data, function(row) identical(row$estimate, "NA") &&
    is.numeric(row$holm), FALSE)))

# Apply the adjustment to pooled tests. The independent Rubin results from the
# example are for the same fit, and cover both comparisons to zero and CIs.
checkMarginalAdjustment <- function(adjustment = c("bonferroni", "sidak")) {
  adjustment <- match.arg(adjustment)
  runs <- lapply(completed, analyse, marginalMeanCiCorrection = adjustment)
  ref <- jaspPoolingReference(analyse(referenceData, marginalMeanCiCorrection = adjustment))
  meanTable <- tablesIn(poolJaspAnalysis(runs, reference = ref)$results)[[meanId]]
  m <- nrow(expectedMeans)
  pooledP <- expectedMeans[, "p.value"]
  expectedP <- if (adjustment == "bonferroni") p.adjust(pooledP, "bonferroni") else -expm1(m * log1p(-pooledP))
  alpha <- if (adjustment == "bonferroni") 0.05 / m else -expm1(log(0.95) / m)
  margin <- qt(1 - alpha / 2, expectedMeans[, "df"]) * expectedMeans[, "SE"]
  expected <- cbind(expectedP, expectedMeans[, "estimate"] - margin, expectedMeans[, "estimate"] + margin)
  stopifnot(isTRUE(all.equal(readCells(meanTable, c("p.value", "lower.CL", "upper.CL")), unname(expected),
                            tolerance = 1e-10)))
}
checkMarginalAdjustment("bonferroni")
checkMarginalAdjustment("sidak")

for (type in c("type1", "type2")) {
  values <- checked(analyse, completed[1:3], "_anovaTable", sumOfSquares = type)$numeric
  tests <- values$anovaContainer_anovaTable$omnibus
  stopifnot(nrow(tests) == 3L, all(is.finite(tests[["F value"]])))
}

oneWay <- function(dat) {
  result <- jaspTools::runAnalysisSyntax(
    jaspAnova::Anova(data = dat, dependent = ~ score, fixedFactors = ~ treatment,
      modelTerms = ~ treatment, homogeneityCorrectionWelch = TRUE, homogeneityCorrectionBrown = TRUE,
      miPooling = TRUE),
    view = FALSE, quiet = TRUE
  )
  list(name = "Anova", status = result$status, results = result$results)
}
corrected <- checked(oneWay, completed[1:3], "_anovaTable")
tests <- Filter(function(row) identical(row$cases, "treatment"), corrected$report$anovaContainer_anovaTable$data)
stopifnot(length(tests) == 3L, sum(vapply(tests, function(row) is.numeric(row[["F value"]]), FALSE)) == 2L)
welchF <- vapply(completed[1:3], function(dat) oneway.test(score ~ treatment, data = dat)$statistic, 0)
welchDf <- nlevels(study$treatment) - 1L
welchD2 <- getFromNamespace(".D2", "mitml")(d = welchDf * welchF, k = welchDf)
welch <- corrected$numeric$anovaContainer_anovaTable$welchOmnibus
stopifnot(isTRUE(all.equal(as.numeric(welch[c("F value", "Df", ".miOmnibusDf2", "Pr(>F)")]),
  c(welchD2$F, welchDf, welchD2$v, pf(welchD2$F, welchDf, welchD2$v, lower.tail = FALSE)),
  tolerance = 1e-10)))

custom <- function(dat) {
  levels <- levels(dat$treatment)
  weights <- c(-2, 1, 1)
  result <- jaspTools::runAnalysisSyntax(
    jaspAnova::Anova(data = dat, dependent = ~ score, fixedFactors = ~ treatment, modelTerms = ~ treatment,
      contrasts = list(list(contrast = "custom", variable = "treatment")),
      customContrasts = list(list(value = "treatment", values = list(
        list(isContrast = FALSE, levels = levels, name = "treatment", values = levels),
        list(isContrast = TRUE, levels = levels, name = "Contrast 1", values = weights)
      ))), contrastEffectSize = TRUE, contrastCi = TRUE, miPooling = TRUE),
    view = FALSE, quiet = TRUE
  )
  list(name = "Anova", status = result$status, results = result$results)
}
customTables <- checked(custom, completed[1:2], c("_contrastTable", "_customCoefTable"))$report
weights <- customTables$anovaContainer_contrastContainer_customContrast_treatment_customCoefTable
stopifnot(identical(as.numeric(readCells(weights, "Comparison 1")), c(-2, 1, 1)))

restricted <- function(dat) {
  set.seed(9)
  result <- jaspTools::runAnalysisSyntax(
    jaspAnova::Anova(data = dat, dependent = ~ score, fixedFactors = ~ treatment,
      modelTerms = ~ treatment, restrictedModelComparison = "unconstrained",
      restrictedModelComparisonCoefficients = TRUE, restrictedModelComparisonMatrix = TRUE,
      restrictedModelComparisonReference = "Ordered",
      restrictedMarginalMeanTerms = ~ treatment,
      restrictedModels = list(
        list(name = "Ordered", summary = TRUE, informedHypothesisTest = TRUE, marginalMean = TRUE,
             syntax = "treatmentControl < treatmentShort\ntreatmentShort < treatmentLong")
      ), miPooling = TRUE),
    view = FALSE, quiet = TRUE
  )
  list(name = "Anova", status = result$status, results = result$results)
}
restrictedTables <- checked(restricted, completed[1:2],
  c("_comparisonTable", "_comparisonMatrix", "_coefficientsTable", "_restrictionMatrix", "_ihtTable"))$report
comparison <- restrictedTables$anovaContainer_ordinalRestrictions_modelComparison_comparisonTable
stopifnot(all(vapply(comparison$data, function(row) is.numeric(row$loglik) && identical(row$ratio, "NA"),
  FALSE)))

# The shared helpers still serve the ordinary ANCOVA and repeated-measures
# entry points without capturing any between-subject ANOVA pooling metadata.
checkOrdinary <- function(run) {
  tabs <- tablesIn(run$results)
  stopifnot(identical(run$status, "complete"), any(vapply(tabs, function(tab) length(tab$data) > 0L, FALSE)),
            identical(tabs, lapply(tabs, visible)))
}
ancovaData <- transform(completed[[1L]], baseline = seq_len(nrow(study)) / nrow(study))
checkOrdinary(jaspTools::runAnalysisSyntax(
  jaspAnova::Ancova(data = ancovaData, dependent = ~ score, fixedFactors = ~ treatment,
    covariates = ~ baseline, modelTerms = ~ treatment + baseline,
    contrasts = list(list(contrast = "simple", variable = "treatment")),
    marginalMeanTerms = ~ treatment, postHocTerms = ~ treatment, descriptives = TRUE),
  view = FALSE, quiet = TRUE
))
repeatedData <- transform(ancovaData, repeatedScore = completed[[2L]]$score + cos(seq_len(nrow(study))))
checkOrdinary(jaspTools::runAnalysisSyntax(
  jaspAnova::AnovaRepeatedMeasures(data = repeatedData, repeatedMeasuresCells = c("score", "repeatedScore"),
    betweenSubjectFactors = ~ treatment, betweenModelTerms = ~ treatment, descriptives = TRUE),
  view = FALSE, quiet = TRUE
))

cat("The classical ANOVA pooling checks passed.\n")
