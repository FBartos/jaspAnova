# The native Descriptives and some pairwise tables identify an estimate and
# its sampling SE even when a complete-data t reference is unavailable.
.jaspPoolingRules$anovaVariance <- list(
  requiredInputs = c("estimate", "stdError"), nullableInputs = c("estimate", "stdError"),
  statistics = list(estimate = 0, se = 0), allowMissing = TRUE, readInputs = function(values, id) values,
  pool = function(rows, df, level, label) {
    q <- vapply(rows, `[[`, 0, "estimate")
    u <- vapply(rows, `[[`, 0, "stdError")
    if (anyNA(q)) .jaspUndefined("A retained fit has an undefined estimate.")
    if (anyNA(u) || any(u < 0))
      return(list(estimate = mean(q), se = NA_real_, failedStatistics = c(se = "A retained fit has no usable sampling SE.")))
    centered <- .jaspCenteredEstimates(q)
    scale <- max(u, centered$scale)
    if (scale == 0) return(list(estimate = centered$estimate, se = 0))
    totalSD <- sqrt(mean((u / scale)^2) +
                      (1 + 1 / length(rows)) * stats::var(centered$deviations * (centered$scale / scale)))
    list(estimate = centered$estimate, se = .jaspReportedSpread(totalSD, scale))
  })

.jaspPoolingRules$anovaScalar <- list(
  requiredInputs = c("estimate", "stdError", "completeDf"), nullableInputs = c("estimate", "stdError", "completeDf"),
  statistics = .jaspPoolingRules$rubinScalar$statistics, allowMissing = TRUE,
  readInputs = function(values, id) {
    list(estimate = values$estimate, stdError = values$stdError, dfcom = values$completeDf)
  },
  pool = function(rows, df, level, label) {
    dfs <- unique(vapply(rows, `[[`, 0, "dfcom"))
    se <- vapply(rows, `[[`, 0, "stdError")
    if (length(dfs) != 1L || !is.finite(dfs) || dfs <= 0 || anyNA(se) || any(se <= 0)) {
      result <- .jaspPoolingRules$anovaVariance$pool(rows, NULL, NULL, label)
      inference <- c("df", "t", "p", "lower", "upper")
      result[inference] <- rep(list(NA_real_), length(inference))
      reason <- "Scalar inference requires a common positive complete-data df and positive sampling SEs."
      result$failedStatistics <- c(result$failedStatistics, setNames(rep(reason, length(inference)), inference))
      return(result)
    }
    .poolJaspScalar(vapply(rows, `[[`, 0, "estimate"), se, dfs, level)
  })
.jaspPoolingRules$unavailable <- list(
  requiredInputs = "source", statistics = list(value = 0), allowMissing = TRUE,
  readInputs = function(values, id) values, pool = function(rows, df, level, label) list(value = NA_real_))

# Each adjustment is applied to its original comparison family, after pooling
# the unadjusted tests. A conditional comparison can have one family per stratum.
.jaspAnovaAdjust <- function(output, rows, job, level) {
  for (field in names(job$declaration$adjustments)) {
    a <- job$declaration$adjustments[[field]]
    by <- unlist(a$by, use.names = FALSE)
    groups <- if (length(by)) vapply(seq_along(rows), function(i)
      .jaspPoolingKey(lapply(job$carry[by], `[[`, i)), "") else rep("all", length(rows))
    for (indices in split(seq_along(rows), groups)) {
      n <- if (is.null(a$comparisons)) length(indices) else a$comparisons
      statistic <- job$columns[[field]]
      if (statistic == "p" && !a$method %in% c("tukey", "scheffe")) {
        p <- output[[field]][indices]
        output[[field]][indices] <- if (a$method == "sidak") -expm1(n * log1p(-p)) else stats::p.adjust(p, a$method, n = n)
      } else {
        for (i in indices) {
          row <- rows[[i]]
          if (inherits(row, "jaspPoolingUndefined") || !is.finite(row$df)) next
          if (statistic == "p") {
            output[[field]][i] <- switch(a$method,
              tukey = if (n == 2L) row$p else if (row$df < 2) NA_real_
                      else stats::ptukey(abs(row$t) * sqrt(2), n, row$df, lower.tail = FALSE),
              scheffe = stats::pf(row$t^2 / n, n, row$df, lower.tail = FALSE))
          } else {
            critical <- switch(a$method,
              bonferroni = stats::qt((1 - level) / (2 * n), row$df, lower.tail = FALSE),
              sidak = stats::qt(-expm1(log(level) / n) / 2, row$df, lower.tail = FALSE),
              tukey = if (n == 2L) stats::qt((1 - level) / 2, row$df, lower.tail = FALSE)
                      else if (row$df < 2) NA_real_ else stats::qtukey(level, n, row$df) / sqrt(2),
              scheffe = sqrt(n * stats::qf(level, n, row$df)))
            margin <- critical * row$se
            output[[field]][i] <- if (statistic == "lower") row$estimate - margin else row$estimate + margin
          }
          if (!is.finite(output[[field]][i])) {
            failures <- attr(output, "poolingFailure")
            if (!is.matrix(failures)) {
              reasons <- if (is.null(failures)) rep(NA_character_, nrow(output)) else failures
              failures <- matrix(reasons, nrow = nrow(output), ncol = length(job$columns),
                                 dimnames = list(NULL, names(job$columns)))
            }
            failures[i, field] <- paste("The", a$method, "reference distribution is unavailable at the pooled df or numerical scale.")
            attr(output, "poolingFailure") <- failures
            output[[field]][i] <- NA_real_
          }
        }
      }
    }
  }
  output
}
