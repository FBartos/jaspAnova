# Linear-model adapter for the proposed jaspBase test API.
# Express the native ANOVA test as C beta = 0. Normalize C to contain the
# identity at the tested term so the same signed coordinates can be pooled.
.miLmRestriction <- function(fit, v, term, type) {
  terms <- stats::terms(fit)
  termId <- match(term, attr(terms, "term.labels"))
  if (is.na(termId)) return(NULL)
  index <- which(fit$assign == termId)
  if (!length(index)) return(NULL)
  unit <- diag(length(stats::coef(fit)))
  hypothesis <- unit[index, , drop = FALSE]
  if (identical(type, "type1")) {
    pivot <- fit$qr$pivot
    hypothesis <- qr.R(fit$qr)[match(index, pivot), order(pivot), drop = FALSE]
    hypothesis <- solve(hypothesis[, index, drop = FALSE], hypothesis)
  }
  if (identical(type, "type2")) {
    factors <- attr(terms, "factors") > 0L
    contained <- factors[, termId]
    relatives <- setdiff(which(colSums(factors[contained, , drop = FALSE]) == sum(contained)), termId)
    adjust <- which(fit$assign %in% relatives)
    if (length(adjust))
      hypothesis[, adjust] <- -t(solve(v[adjust, adjust, drop = FALSE], v[adjust, index, drop = FALSE]))
  }
  hypothesis
}

.miModelWald <- function(test, models) {
  term <- inherits(test, "miTermTest")
  basis <- list()
  registered <- is.character(test$model) && length(test$model) == 1L
  if (registered && is.null(models[[test$model]])) .miDeclarationError("Unknown registered model: ", test$model)
  fit <- if (registered) models[[test$model]]$fit else test$model
  if (is.null(fit) && term) return(.miInestimableTest())
  if (!inherits(fit, "lm") || inherits(fit, "glm")) .miDeclarationError("This fit adapter requires an lm or aov model.")
  beta <- fit[["coefficients"]]
  if (any(!is.finite(beta))) return(.miInestimableTest())
  ids <- if (registered) models[[test$model]]$terms else names(beta)
  if (registered) basis$model <- test$model
  if (isTRUE(test$subset)) basis <- list(columns = names(beta), levels = fit$xlevels)
  df <- if (is.null(test$df)) stats::df.residual(fit) else test$df
  sm <- stats::summary.lm(fit)
  v <- sm$cov.unscaled[names(beta), names(beta), drop = FALSE]
  if (term) {
    L <- tryCatch(.miLmRestriction(fit, v, test$term, test$type), error = function(e) NULL)
    if (is.null(L)) return(.miInestimableTest())
  } else {
    if (!is.null(test$estimate) || !is.null(test$covariance) ||
        is.null(test$coefficients) == is.null(test$L))
      .miDeclarationError("Choose coefficient names or a named restriction matrix for a model-based test.")
    if (!is.null(test$coefficients)) {
      if (!.miCoordinateNames(test$coefficients) || !all(test$coefficients %in% ids))
        .miDeclarationError("The tested coefficients must be distinct registered coefficient names.")
      L <- diag(length(beta))[match(test$coefficients, ids), , drop = FALSE]
    } else {
      L <- test$L
      if (!is.matrix(L) || !is.numeric(L) || !.miCoordinateNames(colnames(L)) || !setequal(colnames(L), ids))
        .miDeclarationError("Name each column of L with its registered coefficient.")
      L <- L[, ids, drop = FALSE]
    }
  }
  if (!nrow(L) || any(!is.finite(L)) || qr(t(L))$rank != nrow(L)) return(.miInestimableTest())
  ms <- if (is.null(test$errorMS)) sm$sigma^2 else test$errorMS
  estimate <- drop(L %*% beta)
  U <- (L %*% v %*% t(L)) * ms
  list(estimate = estimate, covariance = U, df = df, L = L, basis = basis)
}
