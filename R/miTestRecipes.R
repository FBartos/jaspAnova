# Shared jaspBase prototype: bind test results to annotated output columns.
.miTestRecipes <- function(annotations, keys, carry, labels) {
  roles <- vapply(annotations, `[[`, "", "stat")
  col <- function(role) names(roles)[roles == role]
  statistic <- c(F = "F", chisq = "F", df1 = "df1", df2 = "df2", p = "p", vs = "vs")
  fields <- names(roles)[roles %in% names(statistic)]
  outputs <- as.list(setNames(unname(statistic[roles[fields]]), fields))
  visibleLabels <- c(labels, as.list(col("omnibusLabel")))
  grouping <- col("omnibusGroups")
  type <- col("omnibusType")
  operands <- col("omnibusOperands")
  if (!length(keys) || length(col("p")) > 1L ||
      length(c(col("F"), col("chisq"))) != 1L)
    .miDeclarationError("Test pooling requires row IDs, one statistic and at most one p column.")

  recipe <- function(id, rule, inputs, columns, select = NULL, note = NULL, extra = list(), selector = type) {
    display <- list(labels = visibleLabels, cells = as.list(setNames(names(columns), names(columns))))
    if (!is.null(note)) display$note <- note
    result <- list(id = id, rule = rule, keys = keys, carry = carry, inputs = inputs,
                   columns = c(columns, extra), display = display)
    if (!is.null(select)) result$where <- list(field = selector, value = select)
    result
  }
  if (length(operands)) {
    if (length(col("F")) != 1L) .miDeclarationError("Declare a native Wald F column for the attached hypothesis.")
    note <- paste(c(annotations[[operands]]$note, "Pooled denominator degrees of freedom are reported for each test."), collapse = " ")
    test <- recipe("omnibus", "waldTest", list(operands = operands), outputs, "linear", note,
                   list(.miOmnibusDf2 = "df2", .miOmnibusMethod = "method"))
    extra <- annotations[[operands]]$extraRecipes
    return(c(list(test), if (!is.null(extra)) extra(recipe, col, outputs)))
  }

  method <- annotations[[c(col("F"), col("chisq"))]]$test
  .miStatisticTestRecipe(method, col, grouping, recipe, outputs)
}
