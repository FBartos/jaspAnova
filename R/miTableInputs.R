.miAnovaEffectIntervalReason <- "A pooled effect-size interval requires a within-imputation uncertainty measure on a common scale. This table supplies completed-data bounds."

# Turn table roles and the result objects supplied by the analysis into the
# minimum row inputs for the existing pooler. Only capture calls this adapter.
.miCaptureTableInputs <- function(annotations, settings, attachments, data, n, batch, models = NULL) {
  primary <- if (is.null(settings$family)) "estimates" else settings$family
  roles <- vapply(annotations, `[[`, "", "stat")
  families <- vapply(annotations, function(a) if (is.null(a$family)) primary else a$family, "")
  inputs <- list()
  bind <- function(field, value, annotation) {
    if (is.null(value)) value <- rep(NA_real_, n)
    if (field %in% names(annotations) || field %in% names(data))
      .miDeclarationError("The pooling input ", field, " conflicts with a table field.")
    if (length(value) != n) .miDeclarationError("Supply one ", field, " value per table row.")
    inputs[[field]] <<- value
    annotations[[field]] <<- annotation
  }

  omnibus <- .miCaptureTests(attachments$tests, annotations, data, n, batch, models)
  if (length(omnibus)) {
    fields <- c(groups = "omnibusGroups", operands = "omnibusOperands", type = "omnibusType",
                attr(omnibus, "roles"))
    for (key in names(omnibus)) {
      field <- paste0(".miOmnibus", toupper(substr(key, 1L, 1L)), substring(key, 2L))
      annotation <- mi(fields[[key]])
      if (key == "operands") {
        annotation$note <- attr(omnibus, "note")
        annotation$extraRecipes <- attr(omnibus, "extraRecipes")
      }
      bind(field, omnibus[[key]], annotation)
    }
  }
  comparisons <- attachments$comparisons
  if (!is.null(comparisons)) {
    context <- .miPairwiseContext(comparisons, annotations)
    bind(".miPair", context$keys, mi("id"))
  } else context <- list()

  boot <- any(roles == "bootstrap")
  for (field in names(roles)) {
    a <- annotations[[field]]
    role <- a$stat
    reason <- .miTestLimitation(settings$test, role)
    if (!is.null(reason)) {
      annotations[[field]] <- mi("unavailable", reason = reason)
      next
    }
    if (role == "effectSizeCI") {
      annotations[[field]] <- mi("unavailable", reason = .miAnovaEffectIntervalReason)
      next
    }
    if (role == "bootstrap" || (boot && role %in% c("coef", "se", "lower", "upper"))) {
      annotations[[field]] <- mi("unavailable", reason = gettext("Pooling the bootstrap median, SE, bias, and BCa limits requires a method that combines imputation and bootstrap draws."))
      next
    }
    if (!role %in% c("lower", "upper", "p")) next
    if (is.null(a$by) && !identical(a$comparisons, "allPairs")) a$by <- context$by
    method <- a$adjust
    if (is.null(method) || method == "none") next
    # emmeans uses Bonferroni intervals for p-only adjustments.
    if (role != "p" && method %in% c("holm", "BH", "hommel")) a$adjust <- "bonferroni"
    if (identical(a$comparisons, "allPairs"))
      a$comparisons <- if (is.null(context$allPairs)) "unavailable" else context$allPairs
    if (method %in% c("tukey", "scheffe") && is.null(a$comparisons)) {
      a$comparisons <- if (is.null(context[[method]])) "unavailable" else context[[method]]
    }
    annotations[[field]] <- a
  }

  for (id in unique(families[roles == "coef"])) {
    fields <- names(roles)[families == id]
    estimate <- fields[roles[fields] == "coef"]
    source <- attachments$sources[[id]]
    secondary <- id != primary
    outputRoles <- vapply(annotations[fields], `[[`, "", "stat")
    inference <- any(outputRoles %in% c("t", "p", "lower", "upper", "df"))
    if (boot && (secondary || !inference)) next
    if (is.data.frame(source) && nrow(source) != n)
      .miDeclarationError("The attached result for ", id, " does not have one row per table row.")
    if (!"se" %in% outputRoles && !id %in% names(attachments$sources))
      .miDeclarationError("Declare the sampling SE or attach the result that supplies it for ", id, ".")
    family <- if (secondary) id
    prefix <- if (secondary) paste0(".mi", toupper(substr(id, 1L, 1L)), substring(id, 2L)) else ".mi"
    if (boot && length(estimate) == 1L)
      bind(paste0(prefix, "Estimate"), source[[estimate]], mi("coef", family = family))
    if (!"se" %in% outputRoles)
      bind(paste0(prefix, "SE"), source[["SE"]], mi("se", family = family))
    if (!"df" %in% outputRoles && (inference || !is.null(source[["df"]]))) {
      df <- source[["df"]]
      if (!secondary && is.null(df)) {
        df <- attachments$df
        if (inherits(df, "miModelReference")) {
          model <- models[[as.character(df)]]
          if (is.null(model)) .miDeclarationError("Unknown registered model for complete-data df.")
          df <- model$df
        }
        if (is.null(df)) df <- if (batch) vapply(data, function(row) {
          if (is.null(row[["df"]])) NA_real_ else as.double(row[["df"]])
        }, 0) else data[["df"]]
      }
      if (length(df) == 1L) df <- rep(df, n)
      bind(paste0(prefix, "Df"), df, mi("df", family = family))
    }
  }
  list(annotations = annotations, inputs = inputs)
}

.miTestLimitation <- function(test, role) {
  if (identical(test, "gamesHowell")) {
    if (role %in% c("df", "t")) return(gettext("The Welch degrees of freedom can differ across imputations; this pooled variance has no Welch reference distribution."))
    if (role %in% c("lower", "upper", "p")) return(gettext("Games-Howell simultaneous inference requires a joint reference distribution for pooled unequal-variance comparisons."))
  }
  if (identical(test, "dunnett") && role %in% c("lower", "upper", "p"))
    return(gettext("Dunnett simultaneous inference requires the joint covariance and reference distribution for pooled control comparisons."))
  if (identical(test, "dunn") && role %in% c("z", "p"))
    return(gettext("Pooling Dunn's inference requires a reference distribution for the pooled signed rank contrasts and their tie corrections."))
  NULL
}

# Ordered endpoints distinguish pairs whose displayed labels contain the
# separator. The emmeans object also owns the family size and contrast space.
.miPairwiseContext <- function(comparisons, annotations) {
  pairKey <- function(first, second) {
    labels <- function(x) vapply(as.list(x), as.character, "", USE.NAMES = FALSE)
    as.character(jsonlite::toJSON(list(first = labels(first), second = labels(second))))
  }
  if (!inherits(comparisons, "emmGrid"))
    return(list(keys = utils::combn(comparisons, 2L, function(pair) pairKey(pair[1L], pair[2L]))))
  by <- comparisons@misc$by.vars
  weights <- stats::coef(comparisons)
  gridCols <- seq_len(ncol(weights) - nrow(comparisons@linfct))
  grid <- weights[gridCols]
  keys <- vapply(weights[-gridCols], function(w)
    pairKey(grid[which(w > 0), , drop = FALSE], grid[which(w < 0), , drop = FALSE]), "")
  size <- comparisons@misc$famSize
  result <- list(keys = unname(keys), allPairs = choose(nrow(grid), 2L), by = by)
  if (is.numeric(size) && length(size) == 1L && isTRUE(size >= 2L)) result$tukey <- size
  if (any(vapply(annotations, function(a) identical(a$adjust, "scheffe"), FALSE))) {
    rows <- seq_len(nrow(comparisons@linfct))
    groups <- if (length(by)) split(rows, lapply(comparisons@grid[by], function(x) match(x, unique(x))), drop = TRUE) else list(rows)
    ranks <- unique(vapply(groups, function(i) {
      L <- comparisons@linfct[i, , drop = FALSE]
      if (anyNA(L)) return(NA_integer_)
      qr(zapsmall(L))$rank
    }, 0L))
    if (length(ranks) == 1L && isTRUE(ranks > 0L)) result$scheffe <- ranks
  }
  result
}
