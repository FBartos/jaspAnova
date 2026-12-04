# Shared jaspBase prototype. Constructors describe a test for this write.
# Fit objects and result objects are resolved during capture, never serialized.
waldTest <- function(model = NULL, coefficients = NULL, L = NULL, null = 0,
                     estimate = NULL, covariance = NULL, df = NULL) {
  structure(list(model = model, coefficients = coefficients, L = L, null = null,
                 estimate = estimate, covariance = covariance, df = df), class = "miWaldTest")
}

termTests <- function(model, terms, type, errorDf = NULL, errorMS = NULL) {
  if (!is.character(terms) || !type %in% c("type1", "type2", "type3"))
    .miDeclarationError("Supply fitted term names and a supported sums-of-squares type.")
  # A list supplies the separate subset fits used by simple effects. An empty
  # slot denotes a native non-estimable row and retains its original position.
  subset <- is.list(model) && !inherits(model, "lm")
  lapply(seq_along(terms), function(i) {
    fit <- if (subset && i > length(model)) NULL else if (subset) model[[i]] else model
    structure(list(model = fit, term = terms[i], type = type, df = errorDf, errorMS = errorMS,
                   subset = subset), class = "miTermTest")
  })
}

.miTestJson <- function(x) as.character(jsonlite::toJSON(x, digits = I(17), null = "null"))

.miCaptureTests <- function(tests, annotations, data, n, batch, models) {
  if (is.null(tests)) return(NULL)
  roles <- vapply(annotations, `[[`, "", "stat")
  cells <- function(role) {
    field <- names(roles)[roles == role]
    if (!length(field)) return(rep(list(NULL), n))
    if (length(field) != 1L) .miDeclarationError("Expected one ", role, " column for this test.")
    if (batch) lapply(data, `[[`, field) else as.list(data[[field]])
  }
  if (identical(names(tests), "groups"))
    return(list(groups = vapply(tests$groups, .miTestJson, "")))

  layout <- inherits(tests, "miTestLayout")
  fields <- list()
  if (layout) {
    fields <- as.list(tests[c("type", "block", "term", "row")])
    attr(fields, "ssType") <- attr(tests, "ssType")
    tests <- tests$requests
  } else if (inherits(tests, "miWaldTest")) tests <- list(tests)
  if (!is.list(tests) || length(tests) != n) .miDeclarationError("Supply one hypothesis per table row.")
  # Named batches bind to a single visible ID. Composite IDs use the same
  # row order as the native setData/addRows call and its structural checks.
  if (!is.null(names(tests)) && !identical(names(tests), as.character(unlist(cells("id"), use.names = FALSE))))
    .miDeclarationError("The named tests must match the table row IDs in order.")
  nativeF <- cells("F")
  nativeDf <- cells("df1")
  fields$operands <- vapply(seq_len(n), function(i) {
    if (layout && fields$type[i] != "linear") return("")
    .miTestJson(.miWaldInputs(tests[[i]], models, nativeF[[i]], nativeDf[[i]]))
  }, "")
  fields
}

.miInestimableTest <- function() list(reason = "The native test is not fully estimable in at least one retained imputation.")

.miCoordinateNames <- function(x)
  is.character(x) && length(x) > 0L && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)

.miNativeWald <- function(test) {
  L <- NULL
  basis <- list()
  if (!is.null(test$coefficients))
    .miDeclarationError("A coefficient restriction requires a registered model.")
  estimate <- test$estimate
  U <- test$covariance
  ids <- names(estimate)
  if (!.miCoordinateNames(ids) || !is.numeric(estimate) || !is.matrix(U) || !is.numeric(U) ||
      !identical(rownames(U), ids) || !identical(colnames(U), ids))
    .miDeclarationError("Supply named estimates and a covariance matrix in the same named order.")
  if (!is.null(test$L)) {
    L <- test$L
    if (!is.matrix(L) || !is.numeric(L) || !identical(rownames(L), ids) || !.miCoordinateNames(colnames(L)))
      .miDeclarationError("Name the rows of the native L by contrast and its columns by coefficient.")
    if (any(!is.finite(L))) return(.miInestimableTest())
    basis$columns <- colnames(L)
  }
  basis$coordinates <- ids
  df <- test$df
  list(estimate = estimate, covariance = U, df = df, L = L, basis = basis)
}

.miWaldInputs <- function(test, models, nativeF, nativeDf) {
  if (!inherits(test, c("miWaldTest", "miTermTest"))) .miDeclarationError("Unknown hypothesis declaration.")
  term <- inherits(test, "miTermTest")
  source <- if (!term && is.null(test$model)) .miNativeWald(test) else .miModelWald(test, models)
  if (!is.null(source$reason)) return(source)
  estimate <- source$estimate
  U <- source$covariance
  df <- source$df
  L <- source$L
  q <- length(estimate)
  null <- if (term) 0 else test$null
  if (!is.numeric(null) || !length(null) || !length(null) %in% c(1L, q) || any(!is.finite(null)))
    .miDeclarationError("Supply a finite null value for each tested restriction, or one common value.")
  if (!is.null(names(null)) && !identical(names(null), names(estimate)))
    .miDeclarationError("Named null values must follow the tested estimate order.")
  null <- rep_len(as.numeric(null), q)
  if (!is.numeric(df) || length(df) != 1L || !is.finite(df) || df <= 0 ||
      any(!is.finite(estimate)) || any(!is.finite(U)) || !isSymmetric(unname(U), tol = 1e-10))
    return(.miInestimableTest())
  U <- (U + t(U)) / 2
  estimate <- unname(estimate) - null
  root <- tryCatch(chol(U), error = function(e) NULL)
  if (is.null(root)) return(.miInestimableTest())
  wald <- sum(forwardsolve(t(root), estimate)^2)
  if ((!is.null(nativeDf) && !isTRUE(nativeDf == q)) ||
      (!is.null(nativeF) && !isTRUE(all.equal(wald, q * nativeF, tolerance = 1e-7, check.attributes = FALSE))))
    return(list(reason = "The captured hypothesis did not reproduce the native F and degrees of freedom."))
  list(estimate = estimate, covariance = unname(U), hypothesis = if (!is.null(L)) unname(L),
       basis = source$basis, null = null, testDf = q, completeDf = df)
}
