# Capture policies for the supported statistic-only methods.
.miStatisticTestRecipe <- function(method, col, grouping, recipe, outputs) {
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
