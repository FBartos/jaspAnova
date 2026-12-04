# Shared jaspBase prototype. Constructors describe a test for this write.
# Fit objects and result objects are resolved during capture, never serialized.
waldTest <- function(model = NULL, coefficients = NULL, L = NULL, null = 0,
                     estimate = NULL, covariance = NULL, df = NULL) {
  structure(list(model = model, coefficients = coefficients, L = L, null = null,
                 estimate = estimate, covariance = covariance, df = df), class = "miWaldTest")
}

testGroups <- function(groups) structure(list(groups = groups), class = "miTestGroups")

.miTestJson <- function(x) as.character(jsonlite::toJSON(x, digits = I(17), null = "null"))

.miCaptureTests <- function(tests, annotations, data, n, batch, models) {
  if (is.null(tests)) return(NULL)
  roles <- vapply(annotations, `[[`, "", "stat")
  cells <- function(role) {
    field <- names(roles)[roles == role]
    if (!length(field)) return(rep(list(NULL), n))
    if (length(field) != 1L) .miDeclarationError("Expected one ", role, " column for this test.")
    if (batch) return(lapply(data, `[[`, field))
    if (is.null(data[[field]])) return(rep(list(NULL), n))
    as.list(data[[field]])
  }
  if (inherits(tests, "miTestGroups"))
    return(list(groups = vapply(tests$groups, .miTestJson, "")))

  fields <- attr(tests, "fields")
  if (is.null(fields)) fields <- list()
  attr(fields, "roles") <- attr(tests, "roles")
  attr(fields, "extraRecipes") <- attr(tests, "extraRecipes")
  attr(fields, "note") <- attr(tests, "note")
  if (inherits(tests, "miWaldTest")) tests <- list(tests)
  if (!is.list(tests) || length(tests) != n) .miDeclarationError("Supply one hypothesis per table row.")
  # Named batches bind to a single visible ID. Composite IDs use the same
  # row order as the native setData/addRows call and its structural checks.
  if (!is.null(names(tests)) && !identical(names(tests), as.character(unlist(cells("id"), use.names = FALSE))))
    .miDeclarationError("The named tests must match the table row IDs in order.")
  nativeF <- cells("F")
  if (is.null(fields$type)) {
    skip <- vapply(tests, is.null, FALSE)
    present <- function(cell) length(cell) == 1L && !is.na(cell)
    if (any(skip & (vapply(nativeF, present, FALSE) | vapply(cells("p"), present, FALSE))))
      .miDeclarationError("Supply a hypothesis for each populated test row.")
    fields$type <- ifelse(skip, "skip", "linear")
  }
  nativeDf <- cells("df1")
  nativeErrorDf <- cells("df2")
  fields$operands <- vapply(seq_len(n), function(i) {
    if (fields$type[i] != "linear") return("")
    if (is.null(nativeF[[i]]) || !is.numeric(nativeF[[i]]) || !is.finite(nativeF[[i]]))
      return(.miTestJson(list(reason = "The completed-data F statistic is unavailable.")))
    .miTestJson(.miWaldInputs(tests[[i]], models, nativeF[[i]], nativeDf[[i]], nativeErrorDf[[i]]))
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
  if (!is.numeric(df) || length(df) != 1L) .miDeclarationError("Supply one complete-data df for the native test.")
  list(estimate = estimate, covariance = U, df = df, L = L, basis = basis)
}

.miWaldInputs <- function(test, models, nativeF, nativeDf, nativeErrorDf = NULL) {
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
  if (!is.numeric(df) || length(df) != 1L || !is.finite(df) || df <= 0)
    return(list(reason = "This Wald pooling rule requires finite, positive complete-data degrees of freedom."))
  if (any(!is.finite(estimate)) || any(!is.finite(U)) || !isSymmetric(unname(U), tol = 1e-10))
    return(.miInestimableTest())
  U <- (U + t(U)) / 2
  estimate <- unname(estimate) - null
  root <- tryCatch(chol(U), error = function(e) NULL)
  if (is.null(root)) return(list(reason = "The native test covariance is not positive definite."))
  wald <- sum(forwardsolve(t(root), estimate)^2)
  if ((!is.null(nativeDf) && !isTRUE(nativeDf == q)) ||
      (!is.null(nativeErrorDf) && !isTRUE(all.equal(as.numeric(nativeErrorDf), as.numeric(df)))) ||
      (!is.null(nativeF) && !isTRUE(all.equal(wald, q * nativeF, tolerance = 1e-7, check.attributes = FALSE))))
    return(list(reason = "The captured hypothesis did not reproduce the native F and degrees of freedom."))
  list(estimate = estimate, covariance = unname(U), hypothesis = if (!is.null(L)) unname(L),
       basis = source$basis, null = null, testDf = q, completeDf = df)
}
