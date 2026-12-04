.miAnovaOmnibusRecipes <- function(annotations, keys, carry, labels) {
  roles <- vapply(annotations, `[[`, "", "stat")
  col <- function(role) names(roles)[roles == role]
  statistic <- c(F = "F", chisq = "F", df1 = "df1", df2 = "df2", p = "p", vs = "vs")
  fields <- names(roles)[roles %in% names(statistic)]
  outputs <- as.list(setNames(unname(statistic[roles[fields]]), fields))
  visibleLabels <- c(labels, as.list(col("omnibusLabel")))
  identity <- col("omnibusSignature")
  type <- col("omnibusType")
  operands <- col("omnibusOperands")
  if (!length(keys) || length(identity) != 1L || length(col("df1")) != 1L || length(col("p")) != 1L ||
      length(c(col("F"), col("chisq"))) != 1L)
    .miDeclarationError("ANOVA omnibus pooling requires row IDs, a design signature, statistic, numerator df and p roles.")

  recipe <- function(id, rule, inputs, columns, select = NULL, note = NULL, extra = list(), selector = type,
                     rowIdentity = identity) {
    display <- list(labels = visibleLabels, cells = as.list(setNames(names(columns), names(columns))))
    if (!is.null(note)) display$note <- note
    result <- list(id = id, rule = rule, keys = keys, carry = carry, identity = rowIdentity, inputs = inputs,
                   columns = c(columns, extra), display = display)
    if (!is.null(select)) result$where <- list(field = selector, value = select)
    result
  }
  if (length(operands)) {
    typeLabel <- switch(annotations[[col("F")]]$test, type1 = "Type I sums of squares.",
                        type2 = "Type II sums of squares.", type3 = "Type III sums of squares.")
    test <- recipe("omnibus", "anovaSigned", list(operands = operands), outputs,
      if (length(type)) "linear",
      paste(c(typeLabel, "The term tests use their pooled denominator degrees of freedom in the accompanying table.",
              if (length(type)) "The classical residual row reports the common completed-data residual degrees of freedom."),
            collapse = " "),
      list(.miOmnibusDf2 = "df2", .miOmnibusMethod = "method"))
    if (!length(type)) return(list(test))
    df1 <- col("df1")
    residual <- recipe("residualDf", "commonValue", list(estimate = df1), setNames(list("estimate"), df1), "residual")
    brown <- recipe("brownOmnibus", "anovaBrownUnavailable", list(), outputs, "brown")
    brownResidual <- recipe("brownResidualDf", "anovaBrownUnavailable", list(), outputs[df1], "brownResidual")
    welch <- recipe("welchOmnibus", "anovaWelchD2",
      list(statistic = col("F"), nativeDf = df1), outputs, "welch",
      paste("D2 combines the completed-data Welch statistics using a large-sample chi-square approximation to df times F.",
            "The Welch residual row has imputation-specific denominator degrees of freedom.",
            "See the accompanying table for the pooled denominator degrees of freedom."),
      list(.miOmnibusDf2 = "df2"))
    points <- lapply(col("omnibusEffect"), function(field)
      recipe(field, "meanPoint", list(estimate = field), setNames(list("estimate"), field), "effect",
        "Effect sizes are arithmetic means of the completed-data estimates, including any truncation in the native calculation.",
        selector = col("omnibusRow")))
    for (i in seq_along(points)) points[[i]]$missing <- "cell"
    return(c(list(test, residual, brown, brownResidual, welch), points))
  }

  if (length(col("chisq"))) {
    test <- recipe("rankOmnibus", "anovaRankD2",
      list(statistic = col("chisq"), nativeDf = col("df1"), grouping = identity), outputs,
      note = "Statistic is the pooled D2 F from the completed-data Kruskal-Wallis chi-square statistics. The df column gives its numerator degrees of freedom. See the accompanying table for denominator degrees of freedom.",
      extra = list(.miOmnibusDf2 = "df2"), rowIdentity = NULL)
  } else {
    test <- recipe("leveneOmnibus", "anovaLeveneD2",
      list(statistic = col("F"), nativeDf = col("df1"), nativeErrorDf = col("df2"), grouping = identity), outputs,
      note = "D2 combines the completed-data Levene statistics using a large-sample chi-square approximation to df1 times F. The pooled F uses the denominator degrees of freedom shown here.",
      rowIdentity = NULL)
  }
  list(test)
}

.miRegisterAnovaFit <- function(parent, fit, weightVariable) {
  identity <- list(n = nrow(fit$model),
    design = .miAnovaHash(list(model = .miAnovaFitIdentity(fit, sample = FALSE),
                              weightVariable = if (!is.null(fit$weights)) weightVariable)),
    sample = .miAnovaHash(row.names(fit$model)),
    weights = .miAnovaHash(as.double(fit$weights)))
  registerMiModel(parent, "anova", fit, fitIdentity = identity)
}

.miAnovaJson <- function(x) as.character(jsonlite::toJSON(x, digits = I(17)))

.miAnovaHash <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)

.miAnovaFitIdentity <- function(fit, sample = TRUE) {
  list(variables = all.vars(stats::formula(fit)), terms = attr(stats::terms(fit), "term.labels"),
       columns = names(stats::coef(fit)), levels = fit$xlevels, contrasts = fit$contrasts,
       weights = if (sample) fit$weights,
       sample = if (sample) row.names(fit[["model"]]))
}

.miAnovaFailedOperands <- function(message) .miAnovaJson(list(reason = message))

.miAnovaEffectIntervalReason <- "A pooled effect-size interval requires a within-imputation uncertainty measure on a common scale. This table supplies completed-data bounds."

# Express the native ANOVA test as C beta = 0. Normalize C to contain the
# identity at the tested term so the same signed coordinates can be pooled.
.miAnovaRestriction <- function(fit, v, term, type) {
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

.miAnovaSignedOperands <- function(fit, term, type, q, f, errorDf, errorMS) {
  invalid <- "The native ANOVA hypothesis is not fully estimable in at least one retained imputation."
  if (is.null(fit) || anyNA(stats::coef(fit)) || !isTRUE(is.finite(f)) || f < 0 ||
      !isTRUE(is.finite(q) && q > 0) || !isTRUE(is.finite(errorDf) && errorDf > 0) ||
      !isTRUE(is.finite(errorMS) && errorMS > 0))
    return(.miAnovaFailedOperands(invalid))
  tryCatch({
    class(fit) <- "lm"
    v <- summary(fit)$cov.unscaled
    hypothesis <- .miAnovaRestriction(fit, v, term, type)
    if (is.null(hypothesis) || nrow(hypothesis) != q)
      return(.miAnovaFailedOperands(invalid))
    estimate <- drop(hypothesis %*% stats::coef(fit))
    u <- (hypothesis %*% v %*% t(hypothesis)) * errorMS
    u <- (u + t(u)) / 2
    wald <- drop(crossprod(estimate, solve(u, estimate)))
    if (!isTRUE(all.equal(wald, q * f, tolerance = 1e-7)))
      return(.miAnovaFailedOperands("The captured hypothesis did not reproduce the native ANOVA F in at least one retained imputation."))
    .miAnovaJson(list(estimate = estimate, covariance = unname(u), hypothesis = unname(hypothesis),
                     basis = .miAnovaHash(.miAnovaFitIdentity(fit, sample = FALSE)),
                     testDf = q, completeDf = errorDf))
  }, error = function(e) .miAnovaFailedOperands(invalid))
}

.miAnovaTermTests <- function(results, fit, type) {
  signature <- .miAnovaHash(list(model = .miAnovaFitIdentity(fit), type = type))
  blocks <- Map(function(result, block) {
    term <- rownames(result)
    residual <- term == "Residuals"
    test <- switch(block, result = ifelse(residual, "residual", "linear"),
      brownResult = ifelse(residual, "brownResidual", "brown"), welchResult = ifelse(residual, "welchResidual", "welch"))
    operands <- rep("", length(term))
    if (identical(block, "result")) {
      operands[!residual] <- vapply(which(!residual), function(i)
        .miAnovaSignedOperands(fit, term[i], type, result[["Df"]][i], result[["F value"]][i],
                               result[["Df"]][residual], result[["Mean Sq"]][residual]), "")
    }
    data.frame(signature = signature, operands = operands, type = test, block = block, term = term,
               row = ifelse(residual, "residual", "effect"), stringsAsFactors = FALSE)
  }, results, names(results))
  do.call(rbind, unname(blocks))
}

.miLeveneGroups <- function(model, factors) {
  occupied <- unique(factors)
  orderCells <- do.call(order, c(unname(as.list(occupied)), list(method = "radix")))
  list(signature = .miAnovaHash(list(model = .miAnovaFitIdentity(model), groups = lapply(factors, levels),
                                     occupied = as.list(occupied[orderCells, , drop = FALSE]))))
}

.miRankGroups <- function(dataset, outcome, terms) {
  list(signature = vapply(terms, function(term) {
    pair <- dataset[c(outcome, term)]
    pair <- pair[stats::complete.cases(pair), , drop = FALSE]
    .miAnovaHash(list(outcome = outcome, factor = term, levels = levels(factor(pair[[term]])),
                      sample = row.names(pair)))
  }, ""))
}

.miSimpleEffectTests <- function(fits, fullFit, rows, term, moderators, options, errorDf, errorMS) {
  signature <- .miAnovaHash(list(model = .miAnovaFitIdentity(fullFit), type = options$sumOfSquares,
                                  effect = options$simpleMainEffectFactor, moderators = moderators))
  list(signature = rep(signature, nrow(rows)), operands = vapply(seq_len(nrow(rows)), function(i) {
    fit <- if (i <= length(fits)) fits[[i]]
    .miAnovaSignedOperands(fit, term, options$sumOfSquares, rows[["Df"]][i], rows[["F value"]][i], errorDf, errorMS)
  }, ""))
}
