# Run from the jaspAnova checkout after restoring the module's R environment.
source("inst/examples/mi-setup.R", local = TRUE)
source("inst/examples/poolJaspResults.R", local = TRUE)

# Only score is missing. All six treatment-by-setting cells remain represented,
# with different sample sizes both between treatments and between settings.
set.seed(2026)
cells <- expand.grid(treatment = c("Control", "Short", "Long"),
                     setting = c("Clinic", "Home"), stringsAsFactors = FALSE)
study <- cells[rep(seq_len(nrow(cells)), c(12, 17, 15, 20, 13, 16)), ]
study$treatment <- factor(study$treatment, levels = unique(cells$treatment))
study$setting <- factor(study$setting, levels = unique(cells$setting))
study$score <- 14 + as.integer(study$treatment) + 2 * (study$setting == "Home") +
  2 * (study$treatment == "Long" & study$setting == "Home") + rnorm(nrow(study), sd = 4)
study$score[seq.int(2L, nrow(study), by = 4L)] <- NA_real_
study$caseId <- seq_len(nrow(study))
predictors <- mice::make.predictorMatrix(study)
predictors["caseId", ] <- 0L
predictors[, "caseId"] <- 0L
imp <- mice::mice(study, m = 5, maxit = 5, predictorMatrix = predictors, seed = 92, printFlag = FALSE)
completed <- mice::complete(imp, "all")

analyse <- function(dat, capture = TRUE, ...) {
  result <- jaspTools::runAnalysisSyntax(
    jaspAnova::Anova(data = dat, dependent = ~ score, fixedFactors = ~ treatment + setting,
      modelTerms = ~ treatment * setting,
      contrasts = list(list(contrast = "simple", variable = "treatment")),
      contrastCi = TRUE, marginalMeanTerms = ~ treatment, marginalMeanComparedToZero = TRUE,
      descriptives = TRUE, miPooling = capture, ...),
    view = FALSE, quiet = TRUE
  )
  run <- list(name = "Anova", status = result$status, results = result$results)
  if (capture) jaspPoolingCases(run, dat$caseId) else run
}

# Make the intended table structure once. The placeholders allow a fit with the
# full case roster and factor levels, and are discarded by jaspPoolingReference().
referenceData <- study
missing <- is.na(study$score)
referenceData$score[missing] <- mean(study$score, na.rm = TRUE)
poolingReference <- jaspPoolingReference(analyse(referenceData))
validateJaspPoolingDeclarations(poolingReference)
jaspResults <- lapply(completed, analyse)

# Use jaspTools::view(pooledReport) to view the pooled JASP report.
pooledReport <- poolJaspAnalysis(jaspResults, reference = poolingReference)
pooledNumbers <- poolJaspResults(jaspResults, reference = poolingReference)

# Independent check. Predict all six cell means from each ordinary lm fit and
# average the two settings equally. The planned contrasts subtract Control
# from each other treatment, retaining the covariance from that fit.
fits <- lapply(completed, function(dat) lm(score ~ treatment * setting, data = dat))
referenceGrid <- expand.grid(treatment = levels(study$treatment), setting = levels(study$setting))
meanFits <- lapply(fits, function(fit) {
  design <- model.matrix(delete.response(terms(fit)), referenceGrid, contrasts.arg = fit$contrasts)
  averaged <- (design[1:3, , drop = FALSE] + design[4:6, , drop = FALSE]) / 2
  estimands <- rbind(averaged, averaged[-1, , drop = FALSE] - averaged[c(1, 1), , drop = FALSE])
  list(estimate = drop(estimands %*% coef(fit)), variance = diag(estimands %*% vcov(fit) %*% t(estimands)))
})

asRubinRow <- function(i) {
  q <- vapply(meanFits, function(fit) fit$estimate[i], 0)
  u <- vapply(meanFits, function(fit) fit$variance[i], 0)
  fit <- fits[[1L]]
  pooled <- mice::pool.scalar(q, u, n = nobs(fit), k = length(coef(fit)))
  statistic <- pooled$qbar / sqrt(pooled$t)
  margin <- qt(0.975, pooled$df) * sqrt(pooled$t)
  c(estimate = pooled$qbar, SE = sqrt(pooled$t), df = pooled$df, t.ratio = statistic,
    p.value = 2 * pt(-abs(statistic), pooled$df),
    lower.CL = pooled$qbar - margin, upper.CL = pooled$qbar + margin)
}

meanId <- "anovaContainer_marginalMeansContainer_treatment"
contrastId <- "anovaContainer_contrastContainer_simpleContrast_treatment_contrastTable"
stopifnot(is.null(attr(pooledNumbers, "tableErrors")), all(c(meanId, contrastId) %in% names(pooledNumbers)))
native <- pooledReport$results$anovaContainer$collection
meanTable <- native$anovaContainer_marginalMeansContainer$collection[[meanId]]
contrastTable <- native$anovaContainer_contrastContainer$collection$
  anovaContainer_contrastContainer_simpleContrast_treatment$collection[[contrastId]]
readCells <- function(table, fields) {
  t(vapply(table$data, function(row) unlist(row[fields], use.names = FALSE), numeric(length(fields))))
}
expectedMeans <- t(vapply(1:3, asRubinRow, numeric(7)))
expectedContrasts <- t(vapply(4:5, asRubinRow, numeric(7)))
meanFields <- replace(colnames(expectedMeans), 1L, "lsmean")
pooledMeans <- readCells(meanTable, meanFields)
pooledContrasts <- readCells(contrastTable, colnames(expectedContrasts))
treatments <- levels(study$treatment)
contrastLabels <- paste(treatments[-1L], "-", treatments[1L])
stopifnot(identical(vapply(meanTable$data, `[[`, "", "treatment"), treatments),
          identical(vapply(contrastTable$data, `[[`, "", "Comparison"), contrastLabels),
          isTRUE(all.equal(pooledMeans, unname(expectedMeans), tolerance = 1e-10)),
          isTRUE(all.equal(pooledContrasts, unname(expectedContrasts), tolerance = 1e-10)))
colnames(pooledMeans) <- meanFields
colnames(pooledContrasts) <- colnames(expectedContrasts)
print(data.frame(treatment = treatments, pooledMeans), digits = 5, row.names = FALSE)
print(data.frame(contrast = contrastLabels, pooledContrasts), digits = 5, row.names = FALSE)
