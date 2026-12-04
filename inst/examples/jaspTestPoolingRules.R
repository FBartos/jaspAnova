.readJaspWaldTest <- function(values, id) {
  operands <- tryCatch(jsonlite::fromJSON(values$operands), error = function(e) NULL)
  if (!is.null(operands$reason) && is.character(operands$reason) && length(operands$reason) == 1L)
    return(list(reason = operands$reason))
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  q <- operands$testDf
  if (!scalar(q) || q < 1L || q != trunc(q) || !scalar(operands$completeDf) || operands$completeDf <= 0 ||
      !is.numeric(operands$estimate) || length(operands$estimate) != q || any(!is.finite(operands$estimate)) ||
      !is.matrix(operands$covariance) || !is.numeric(operands$covariance) || !identical(dim(operands$covariance), rep(as.integer(q), 2L)) ||
      !is.numeric(operands$null) || length(operands$null) != q || any(!is.finite(operands$null)) ||
      !is.list(operands$basis))
    .jaspImputationFailure("operand", "Invalid Wald test operands for ", id, ".")
  L <- operands$hypothesis
  if (!is.null(L) && (!is.matrix(L) || !is.numeric(L) || nrow(L) != q || any(!is.finite(L)) ||
      (!is.null(operands$basis$columns) && ncol(L) != length(operands$basis$columns))))
    .jaspImputationFailure("operand", "Invalid Wald restriction for ", id, ".")
  list(estimateVector = operands$estimate, covariance = operands$covariance,
       hypothesis = operands$hypothesis, basis = operands$basis, null = operands$null, nativeErrorDf = operands$completeDf)
}

.jaspPoolingRules$waldTest <- list(
  requiredInputs = "operands",
  allowMissing = TRUE,
  statistics = c(.jaspPoolingRules$jointZero$statistics, list(vs = 0)),
  readInputs = .readJaspWaldTest,
  pool = function(rows, df, level, label) {
    reasons <- unique(unlist(lapply(rows, `[[`, "reason"), use.names = FALSE))
    if (length(reasons)) .jaspUndefined(paste(reasons, collapse = " "))
    reference <- rows[[1L]]
    for (row in rows) {
      if (!identical(row$basis, reference$basis) || !identical(row$null, reference$null) ||
          !isTRUE(all.equal(row$hypothesis, reference$hypothesis, tolerance = 1e-8)))
        .jaspUndefined("The coefficient restriction tested by the completed-data test changed across retained imputations.")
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
