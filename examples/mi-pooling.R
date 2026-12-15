# Pool an unbalanced factorial ANOVA over multiply imputed data sets, and compare the result with mice and emmeans.
library(mice)
library(jaspBase)

# Only the score has missing values. The case ID is not used for the imputation.
set.seed(2026)
cells <- expand.grid(treatment = factor(c("Control", "Short", "Long"), levels = c("Control", "Short", "Long")), setting = factor(c("Clinic", "Home")))
study <- cells[rep(1:6, c(12, 17, 15, 20, 13, 16)), ]
study$score  <- 14 + as.integer(study$treatment) + 2 * (study$setting == "Home") + rnorm(nrow(study), sd = 4)
study$score[seq(2, nrow(study), by = 4)] <- NA
study$caseId <- seq_len(nrow(study))

predictors           <- make.predictorMatrix(study)
predictors["caseId", ] <- 0
predictors[, "caseId"] <- 0
imp       <- mice(study, m = 5, predictorMatrix = predictors, seed = 92, printFlag = FALSE)
completed <- complete(imp, "all")

# One ordinary analysis per completed data set, always with the same options. The case IDs are optional.
analyse <- function(data) {
  result <- jaspAnova::Anova(
    data         = data,
    dependent    = ~ score,
    fixedFactors = ~ treatment + setting,
    modelTerms   = ~ treatment * setting,
    descriptives = TRUE,
    postHocTerms = ~ treatment,
    postHocCi    = TRUE,
    postHocCorrectionHolm = TRUE,
    miPooling    = TRUE
  )
  jaspPoolingCases(result, data$caseId)
}
runs <- lapply(completed, analyse)

# The pooled JASP report: jaspTools::view(report)
report <- poolJaspAnalysis(runs, reference = runs[[1]], diagnostics = TRUE)

# The pooled numbers, one data frame per table
pooled <- poolJaspResults(runs, reference = runs[[1]])

print(pooled$anovaContainer_anovaTable)
full     <- with(imp, lm(score ~ treatment * setting))
additive <- with(imp, lm(score ~ treatment + setting))
print(D1(full, additive)) # the interaction

print(pooled[[grep("postHocStandardContainer", names(pooled))]])
print(summary(emmeans::contrast(emmeans::emmeans(full, ~ treatment), "pairwise", adjust = "tukey"), infer = TRUE))
