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
  if (!length(keys) || length(col("p")) != 1L ||
      length(c(col("F"), col("chisq"))) != 1L)
    .miDeclarationError("Test pooling requires row IDs, a statistic and a p column.")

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
    typeLabel <- if (length(type)) switch(annotations[[operands]]$test, type1 = "Type I sums of squares.",
                        type2 = "Type II sums of squares.", type3 = "Type III sums of squares.")
    test <- recipe("omnibus", "waldTest", list(operands = operands), outputs,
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

  method <- annotations[[c(col("F"), col("chisq"))]]$test
  if (length(col("df1")) != 1L) .miDeclarationError("Statistic pooling requires numerator df.")
  if (length(grouping) != 1L) .miDeclarationError("Supply the groups used by the omnibus test.")
  if (identical(method, "kruskal") && length(col("chisq"))) {
    test <- recipe("rankOmnibus", "anovaRankD2",
      list(statistic = col("chisq"), nativeDf = col("df1"), grouping = grouping), outputs,
      note = "Statistic is the pooled D2 F from the completed-data Kruskal-Wallis chi-square statistics. The df column gives its numerator degrees of freedom. See the accompanying table for denominator degrees of freedom.",
      extra = list(.miOmnibusDf2 = "df2"))
  } else if (identical(method, "levene") && length(col("F")) && length(col("df2")) == 1L) {
    test <- recipe("leveneOmnibus", "anovaLeveneD2",
      list(statistic = col("F"), nativeDf = col("df1"), nativeErrorDf = col("df2"), grouping = grouping), outputs,
      note = "D2 combines the completed-data Levene statistics using a large-sample chi-square approximation to df1 times F. The pooled F uses the denominator degrees of freedom shown here.")
  } else .miDeclarationError("Declare a supported statistic test and its df roles.")
  list(test)
}
