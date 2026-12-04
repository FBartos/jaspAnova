# Translate native ANOVA result blocks and groupings to the shared test API.
.anovaTableTests <- function(results, model, type) {
  blocks <- Map(function(result, block) {
    term <- rownames(result)
    residual <- term == "Residuals"
    test <- switch(block, result = ifelse(residual, "residual", "linear"),
      brownResult = ifelse(residual, "brownResidual", "brown"), welchResult = ifelse(residual, "welchResidual", "welch"))
    requests <- vector("list", length(term))
    if (identical(block, "result")) {
      requests[!residual] <- termTests(model, term[!residual], type)
    }
    data.frame(requests = I(requests), type = test, block = block, term = term,
               row = ifelse(residual, "residual", "effect"), stringsAsFactors = FALSE)
  }, results, names(results))
  layout <- do.call(rbind, unname(blocks))
  requests <- layout$requests
  attr(requests, "fields") <- as.list(layout[c("type", "block", "term", "row")])
  attr(requests, "roles") <- c(block = "id", term = "id", row = "omnibusRow")
  attr(requests, "extraRecipes") <- .anovaCorrectionRecipes
  attr(requests, "note") <- paste(.miSumsOfSquaresNote(type),
    "The classical residual row reports the common completed-data residual degrees of freedom.")
  requests
}

.miLeveneGroups <- function(factors) {
  occupied <- unique(factors)
  orderCells <- do.call(order, c(unname(as.list(occupied)), list(method = "radix")))
  testGroups(list(lapply(occupied[orderCells, , drop = FALSE], as.character)))
}

.miRankGroups <- function(dataset, outcome, terms) {
  testGroups(lapply(terms, function(term) {
    pair <- dataset[c(outcome, term)]
    pair <- pair[stats::complete.cases(pair), , drop = FALSE]
    levels(factor(pair[[term]]))
  }))
}

.anovaCorrectionRecipes <- function(recipe, col, outputs) {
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
  c(list(residual, brown, brownResidual, welch), points)
}
