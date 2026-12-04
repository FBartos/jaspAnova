.readJaspAnovaSigned <- function(values, id) {
  operands <- tryCatch(jsonlite::fromJSON(values$operands), error = function(e) NULL)
  if (!is.null(operands$reason) && is.character(operands$reason) && length(operands$reason) == 1L)
    return(list(reason = operands$reason))
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  q <- operands$testDf
  if (!scalar(q) || q < 1L || q != trunc(q) || !scalar(operands$completeDf) || operands$completeDf < 1L ||
      !is.numeric(operands$estimate) || length(operands$estimate) != q || any(!is.finite(operands$estimate)) ||
      !is.matrix(operands$covariance) || !is.numeric(operands$covariance) || !identical(dim(operands$covariance), rep(as.integer(q), 2L)) ||
      !is.matrix(operands$hypothesis) || !is.numeric(operands$hypothesis) || nrow(operands$hypothesis) != q ||
      (!is.null(operands$basis) && (!is.list(operands$basis) || !is.character(operands$basis$columns) ||
                                    ncol(operands$hypothesis) != length(operands$basis$columns))) ||
      any(!is.finite(operands$hypothesis)))
    .jaspImputationFailure("operand", "Invalid signed ANOVA test operands for ", id, ".")
  list(estimateVector = operands$estimate, covariance = operands$covariance,
       hypothesis = operands$hypothesis, basis = operands$basis, nativeErrorDf = operands$completeDf)
}

.jaspPoolingRules$anovaSigned <- list(
  requiredInputs = "operands",
  allowMissing = TRUE,
  statistics = c(.jaspPoolingRules$jointZero$statistics, list(vs = 0)),
  readInputs = .readJaspAnovaSigned,
  pool = function(rows, df, level, label) {
    reasons <- unique(unlist(lapply(rows, `[[`, "reason"), use.names = FALSE))
    if (length(reasons)) .jaspUndefined(paste(reasons, collapse = " "))
    reference <- rows[[1L]]
    for (row in rows) {
      if (!identical(row$basis, reference$basis) ||
          !isTRUE(all.equal(row$hypothesis, reference$hypothesis, tolerance = 1e-8)))
        .jaspUndefined("The coefficient restriction tested by the completed-data ANOVA changed across retained imputations.")
      if (!identical(row$nativeErrorDf, reference$nativeErrorDf))
        .jaspUndefined("The complete-data residual degrees of freedom changed across retained imputations.")
    }
    joint <- lapply(rows, function(row) {
      row$estimates <- row$estimateVector
      row$termIds <- as.character(seq_along(row$estimates))
      row
    })
    test <- .poolJaspJoint(joint, reference$nativeErrorDf, level, label, preserveStatistic = TRUE)
    test$vs <- if (is.na(test$p)) NA_real_ else jaspBase::VovkSellkeMPR(test$p)
    test
  }
)

.jaspAnovaD2Rule <- function(source) {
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

.jaspPoolingRules$anovaLeveneD2 <- .jaspAnovaD2Rule("levene")
.jaspPoolingRules$anovaRankD2 <- .jaspAnovaD2Rule("rank")
.jaspPoolingRules$anovaWelchD2 <- .jaspAnovaD2Rule("welch")
.jaspPoolingRules$anovaBrownUnavailable <- list(
  requiredInputs = character(),
  statistics = list(F = 0, df1 = 0L, df2 = 0, p = 0, vs = 0),
  readInputs = function(values, id) values,
  pool = function(rows, df, level, label)
    .jaspUndefined("Pooling is unavailable for the Brown-Forsythe test statistic and adjusted degrees of freedom.")
)
