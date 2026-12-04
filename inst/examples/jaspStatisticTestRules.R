.jaspStatisticD2Rule <- function(source) {
  numericInputs <- c("statistic", "nativeDf", if (source == "levene") "nativeErrorDf")
  required <- c(numericInputs, if (source != "welch") "grouping")
  testName <- switch(source, levene = "Levene", rank = "Kruskal-Wallis", welch = "Welch")
  list(requiredInputs = required, nullableInputs = numericInputs,
    statistics = list(F = 0, df1 = 0L, df2 = 0, p = 0, vs = 0),
    readInputs = function(values, id) {
      if (source != "welch" && !is.character(values$grouping))
        .jaspImputationFailure("operand", "Invalid grouping metadata for ", id, ".")
      values
    },
    pool = function(rows, df, level, label) {
      dfs <- vapply(rows, `[[`, 0, "nativeDf")
      if (anyNA(dfs) || any(dfs < 1L | dfs != trunc(dfs) | dfs > .Machine$integer.max))
        .jaspUndefined("D2 requires valid ", testName, " numerator degrees of freedom in every retained imputation.")
      if (source == "levene") {
        errorDf <- vapply(rows, `[[`, 0, "nativeErrorDf")
        if (anyNA(errorDf) || any(errorDf < 1L))
          .jaspUndefined("D2 requires valid Levene denominator degrees of freedom in every retained imputation.")
        dfs <- cbind(dfs, errorDf)
      }
      if (NROW(unique(dfs)) != 1L ||
          (source != "welch" && length(unique(vapply(rows, `[[`, "", "grouping"))) != 1L))
        .jaspUndefined("The ", testName, " grouping or complete-data degrees of freedom changed across retained imputations.")
      q <- as.integer(dfs[1L])
      d <- vapply(rows, `[[`, 0, "statistic")
      if (source != "rank") d <- q * d
      if (any(!is.finite(d)) || any(d < 0))
        .jaspUndefined("D2 requires a finite, nonnegative complete-data statistic in every retained imputation.")
      test <- utils::getFromNamespace(".D2", "mitml")(d = d, k = q)
      if (!is.finite(test$F) || !is.finite(test$r) || is.na(test$v) || test$v <= 0)
        .jaspUndefined("D2 could not produce a finite test statistic and a positive denominator df.")
      p <- stats::pf(test$F, q, test$v, lower.tail = FALSE)
      diagnostic <- switch(source, levene = list(d2WaldRiv = test$r),
        rank = list(d2RankRiv = test$r, d2RankDf = test$v),
        welch = list(d2WelchRiv = test$r, d2WelchDf = test$v))
      list(F = test$F, df1 = q, df2 = test$v, p = p, vs = jaspBase::VovkSellkeMPR(p),
           diagnostics = diagnostic)
    })
}

.jaspPoolingRules$anovaLeveneD2 <- .jaspStatisticD2Rule("levene")
.jaspPoolingRules$anovaRankD2 <- .jaspStatisticD2Rule("rank")
.jaspPoolingRules$anovaWelchD2 <- .jaspStatisticD2Rule("welch")
.jaspPoolingRules$anovaBrownUnavailable <- list(
  requiredInputs = character(),
  statistics = list(F = 0, df1 = 0L, df2 = 0, p = 0, vs = 0),
  readInputs = function(values, id) values,
  pool = function(rows, df, level, label)
    .jaspUndefined("Pooling is unavailable for the Brown-Forsythe test statistic and adjusted degrees of freedom.")
)
