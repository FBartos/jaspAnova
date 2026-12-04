# Classical ANOVA adapter for the proposed jaspBase table API. The parent is
# carried through shared helpers on the analysis options for this run only.
.anovaMiTable <- function(options, ..., note = NULL, unavailable = NULL, signature = NULL, stars = FALSE,
                          test = NULL, family = test, bootstrap = FALSE, by = NULL) {
  parent <- options[[".miParent"]]
  table <- .miTable$new(..., models = attr(parent, "miModels", exact = TRUE),
                        capture = isTRUE(attr(parent, "miCaptureEnabled", exact = TRUE)),
                        perFitFootnotes = TRUE, anova = list(family = family, test = test, bootstrap = bootstrap, by = by,
                                                             note = note, unavailable = unavailable, stars = isTRUE(stars),
                                                             signature = if (isTRUE(attr(parent, "miCaptureEnabled"))) signature))
  if (!is.null(parent)) table$dependOn("miPooling")
  table
}

.miAnovaPlan <- function(annotations, invisibleFields, family, rowOrder, settings) {
  fields <- names(annotations)
  if (anyDuplicated(fields) || any(!nzchar(fields))) .miDeclarationError("Pooling columns need distinct names.")
  roles <- vapply(annotations, `[[`, "", "stat")
  supported <- c("id", "gen", "derived", "mean", "n", "coef", "se", "df", "t", "p", "lower", "upper",
                 "F", "chisq", "df1", "df2", "vs", "omnibusLabel", "omnibusSignature",
                 "omnibusType", "omnibusOperands", "omnibusEffect", "omnibusRow", "unavailable")
  unknown <- which(!roles %in% supported)
  if (length(unknown)) .miDeclarationError("Unknown ANOVA pooling role on ", fields[unknown[1L]], ".")
  keys <- fields[roles == "id"]
  labels <- as.list(setdiff(keys, invisibleFields))
  if (rowOrder || !length(keys)) keys <- c(keys, ".miRowIndex")
  carry <- as.list(setNames(keys, keys))
  recipes <- list()
  if (any(roles %in% c("F", "chisq")))
    recipes <- .miAnovaOmnibusRecipes(annotations, keys, carry, labels)

  # A sample mean and a model-based estimate use the same total variance.
  # Group counts may vary when the imputed variable is a grouping factor.
  annotations[roles == "mean"] <- lapply(annotations[roles == "mean"], function(a) { a$stat <- "coef"; a })
  annotations[roles == "n"] <- lapply(annotations[roles == "n"], function(a) mi("gen", pool = "common"))
  recipes <- c(recipes, .miGenericRecipes(annotations, keys, carry, labels, missing = "cell"))
  if (!any(roles %in% c("F", "chisq"))) {
    scalar <- Filter(function(a) a$stat %in% c("coef","se","df","t","p","lower","upper"), annotations)
    primary <- if (!is.null(settings$family)) settings$family else if (!is.null(family$family)) family$family else "estimates"
    families <- vapply(scalar, function(a) if (is.null(a$family)) primary else a$family, "")
    for (id in unique(families))
      recipes[[length(recipes) + 1L]] <- .miAnovaScalarRecipe(id, scalar[families == id], keys, carry, labels, family)
  }
  for (field in fields[roles == "unavailable"]) {
    reason <- annotations[[field]]$reason
    if (!is.character(reason) || length(reason) != 1L || !nzchar(reason)) .miDeclarationError("Supply the reason for ", field, ".")
    recipes[[length(recipes) + 1L]] <- list(id = field, rule = "unavailable", keys = keys, carry = carry,
      inputs = list(source = field), columns = setNames(list("value"), field),
      display = list(labels = labels, cells = setNames(list(field), field), note = reason))
  }
  if (!length(recipes)) .miDeclarationError("No pooling rule is declared for this table.")
  for (field in fields[roles == "derived"]) {
    a <- annotations[[field]]
    if (!identical(a$operation, "ratio") || !is.character(a$from) || length(a$from) != 2L)
      .miDeclarationError("A derived ratio needs numerator and denominator columns in ", field, ".")
    operands <- lapply(a$from, function(column) {
      candidates <- Filter(function(r) r$rule != "derivedRatio" && column %in% names(r$display$cells), recipes)
      if (length(candidates) != 1L) .miDeclarationError("Missing or ambiguous pooled operand: ", column)
      r <- candidates[[1L]]
      list(output = r$id, column = r$display$cells[[column]])
    })
    recipes[[length(recipes) + 1L]] <- list(id = field, rule = "derivedRatio", keys = keys, carry = carry,
      inputs = list(), ratio = setNames(operands, c("numerator", "denominator")), columns = setNames(list("ratio"), field),
      display = list(labels = labels, cells = setNames(list(field), field)))
  }
  if ("vs" %in% roles)
    settings$note <- paste(c(settings$note, "VS-MPR is the Vovk-Sellke maximum p-ratio. It equals 1 / (-e p log(p)) for a pooled p below 1/e and 1 otherwise."), collapse = " ")
  # Place the table note on each output; the renderer displays it once.
  for (i in seq_along(recipes)) {
    if (isTRUE(settings$stars) && identical(recipes[[i]]$rule, "anovaScalar") &&
        any(unlist(recipes[[i]]$columns) == "p")) recipes[[i]]$display$stars <- TRUE
    if (!is.null(settings$note) && recipes[[i]]$rule != "unavailable")
      recipes[[i]]$display$note <- paste(c(settings$note, recipes[[i]]$display$note), collapse = " ")
  }
  ordered <- ".miRowIndex" %in% keys
  list(descriptor = .miSerializeRecipes(recipes, unique(c(invisibleFields, ".miRowIndex")), definition = settings$signature),
       rowOrder = ordered, hidden = if (ordered) ".miRowIndex")
}

.miAnovaScalarRecipe <- function(id, annotations, keys, carry, labels, family) {
  roles <- vapply(annotations, `[[`, "", "stat")
  stats <- c(coef = "estimate", se = "se", df = "df", t = "t", p = "p", lower = "lower", upper = "upper")
  col <- function(role) names(roles)[roles == role]
  if (length(col("coef")) != 1L || length(col("se")) != 1L || length(col("df")) > 1L)
    .miDeclarationError("Supply one estimate and its sampling SE in ", id, ".")
  inputs <- list(estimate = col("coef"), stdError = col("se"))
  rule <- "anovaVariance"
  if (length(col("df"))) {
    rule <- "anovaScalar"
    inputs$completeDf <- col("df")
  } else if (any(!roles %in% c("coef","se"))) .miDeclarationError("Inference in ", id, " requires complete-data df.")
  if (!is.null(family$null) && family$null != 0) .miDeclarationError("The ANOVA scalar test uses a zero null.")
  limits <- annotations[roles %in% c("lower","upper")]
  level <- if (length(limits)) .miConfidenceLevel(limits)
  adjustments <- list()
  for (field in names(roles)[roles %in% c("lower","upper","p")]) {
    a <- annotations[[field]]
    adjust <- a$adjust
    if (is.null(adjust) && a$stat == "p" && !is.null(family$adjust)) adjust <- family$adjust
    if (is.null(adjust) || identical(adjust, "none")) next
    if (!is.null(a$by) && !all(a$by %in% keys)) .miDeclarationError("Unknown adjustment family key in ", field, ".")
    adjustments[[field]] <- Filter(Negate(is.null), list(method = adjust, by = as.list(a$by), comparisons = a$comparisons))
  }
  columns <- as.list(setNames(unname(stats[roles]), names(roles)))
  recipe <- list(id = id, rule = rule, keys = keys, carry = carry, inputs = inputs, columns = columns,
                 missing = "cell",
                 display = list(labels = labels, cells = as.list(setNames(names(roles), names(roles)))))
  recipe$display$confLevel <- level
  interval <- adjustments[names(adjustments) %in% names(roles)[roles %in% c("lower", "upper")]]
  notes <- vapply(interval, function(a) {
    quantity <- if (identical(id, "cohenD")) "Cohen's d intervals" else "Confidence intervals"
    group <- if (length(a$by)) paste0(" within each level of ", paste(unlist(a$by), collapse = ", ")) else " within the comparison family"
    paste0(quantity, " use ", a$method, " adjustment", group, ".")
  }, "")
  if (any(vapply(adjustments, function(a) a$method %in% c("tukey", "scheffe"), FALSE)))
    notes <- c(notes, "Tukey and Scheffe adjustments use the pooled t statistic and denominator df for each comparison. Their simultaneous inference is approximate.")
  if (length(notes)) recipe$display$note <- paste(unique(notes), collapse = " ")
  if (length(adjustments)) recipe$adjustments <- adjustments
  recipe
}
