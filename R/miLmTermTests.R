termTests <- function(model, terms, type, errorDf = NULL, errorMS = NULL) {
  if (!is.character(terms) || !type %in% c("type1", "type2", "type3"))
    .miDeclarationError("Supply fitted term names and a supported sums-of-squares type.")
  # A list supplies the separate subset fits used by simple effects. An empty
  # slot denotes a native non-estimable row and retains its original position.
  subset <- is.list(model) && !inherits(model, "lm")
  tests <- lapply(seq_along(terms), function(i) {
    fit <- if (subset && i > length(model)) NULL else if (subset) model[[i]] else model
    structure(list(model = fit, term = terms[i], type = type, df = errorDf, errorMS = errorMS,
                   subset = subset), class = "miTermTest")
  })
  structure(tests, note = .miSumsOfSquaresNote(type))
}

.miSumsOfSquaresNote <- function(type) switch(type, type1 = "Type I sums of squares.",
  type2 = "Type II sums of squares.", type3 = "Type III sums of squares.")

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
  if (!registered) basis <- list(columns = names(beta), levels = fit$xlevels)
  df <- if (is.null(test$df)) stats::df.residual(fit) else test$df
  sequential <- term && test$type == "type1"
  v <- NULL
  if (!sequential) {
    sm <- stats::summary.lm(fit)
    v <- sm$cov.unscaled[names(beta), names(beta), drop = FALSE]
  }
  if (term) {
    L <- tryCatch(.miLmRestriction(fit, v, test$term, test$type), error = function(e) NULL)
    if (is.null(L)) return(.miInestimableTest())
  } else {
    # Analysis code may use the raw model names or the registered display names.
    supplied <- if (is.null(test$L)) test$coefficients else colnames(test$L)
    if (all(supplied %in% names(beta))) ids <- names(beta)
    if (!is.null(test$estimate) || !is.null(test$covariance) ||
        is.null(test$coefficients) == is.null(test$L))
      .miDeclarationError("Choose coefficient names or a named restriction matrix for a model-based test.")
    if (!is.null(test$coefficients)) {
      if (!.miCoordinateNames(test$coefficients) || !all(test$coefficients %in% ids))
        .miDeclarationError("The tested coefficients must be distinct registered coefficient names.")
      L <- diag(length(beta))[match(test$coefficients, ids), , drop = FALSE]
      rownames(L) <- test$coefficients
    } else {
      L <- test$L
      if (!is.matrix(L) || !is.numeric(L) || !.miCoordinateNames(colnames(L)) || !setequal(colnames(L), ids))
        .miDeclarationError("Name each column of L with its registered coefficient.")
      L <- L[, ids, drop = FALSE]
    }
  }
  if (!nrow(L) || any(!is.finite(L)) || qr(t(L))$rank != nrow(L)) return(.miInestimableTest())
  ms <- if (!is.null(test$errorMS)) test$errorMS else stats::deviance(fit) / stats::df.residual(fit)
  if (sequential) {
    # Use the same orthogonal effects as anova.lm for the sequential test.
    # Multiplying L by an ill-conditioned full covariance can lose precision.
    termId <- match(test$term, attr(stats::terms(fit), "term.labels"))
    index <- match(which(fit$assign == termId), fit$qr$pivot)
    block <- qr.R(fit$qr)[index, index, drop = FALSE]
    estimate <- drop(backsolve(block, fit$effects[index]))
    U <- chol2inv(block) * ms
  } else {
    estimate <- drop(L %*% beta)
    U <- (L %*% v %*% t(L)) * ms
  }
  list(estimate = estimate, covariance = U, df = df, L = L, basis = basis)
}
