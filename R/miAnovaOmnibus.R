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
  structure(do.call(rbind, unname(blocks)), class = c("miTestLayout", "data.frame"), ssType = type)
}

.miLeveneGroups <- function(factors) {
  occupied <- unique(factors)
  orderCells <- do.call(order, c(unname(as.list(occupied)), list(method = "radix")))
  list(groups = list(lapply(occupied[orderCells, , drop = FALSE], as.character)))
}

.miRankGroups <- function(dataset, outcome, terms) {
  list(groups = lapply(terms, function(term) {
    pair <- dataset[c(outcome, term)]
    pair <- pair[stats::complete.cases(pair), , drop = FALSE]
    levels(factor(pair[[term]]))
  }))
}
