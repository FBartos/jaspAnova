test_that("Classical order restrictions and descriptives pool in the native tables", {
  options <- initClassicalAnovaOptions("Anova")
  settings <- list(
    dependent = "Age", fixedFactors = "Group", fixedFactors.types = "nominal",
    modelTerms = list(list(components = "Group")),
    contrasts = list(list(contrast = "none", variable = "Group")),
    descriptives = TRUE, restrictedBootstrapSamples = 100,
    restrictedModelComparison = "unconstrained", restrictedModelComparisonCoefficients = TRUE,
    restrictedModelComparisonMatrix = TRUE, restrictedModelComparisonReference = "Model 1",
    restrictedModelComparisonWeights = TRUE,
    restrictedMarginalMeanTerms = list(list(variable = "Group")),
    restrictedModels = list(list(
      informedHypothesisTest = TRUE, marginalMean = TRUE, name = "Model 1", summary = TRUE,
      syntax = "GroupActive < GroupPassive\nGroupPassive < GroupNo"
    ))
  )
  options[names(settings)] <- settings
  dataset <- read.csv("ZelazoKolb1972.csv")
  dataset <- subset(dataset, Group != "Control" & !is.na(Age))
  second <- dataset
  second$Age[1L] <- second$Age[1L] + 0.2
  run <- function(data, capture, bootstrap) {
    settings <- options
    settings$miPooling <- capture
    settings$restrictedBootstrap <- bootstrap
    set.seed(1)
    analysis <- jaspTools::runAnalysis("Anova", data, settings, view = FALSE, quiet = TRUE)
    expect_identical(analysis$status, "complete")
    list(name = "Anova", status = analysis$status, results = analysis$results)
  }
  tables <- function(envelope) {
    walk <- function(node) {
      result <- list()
      for (tab in node) {
        if (is.list(tab) && !is.null(tab$schema) && grepl("ordinalRestrictions|descriptives", tab$name))
          result[[tab$name]] <- tab
        if (is.list(tab) && !is.null(tab$collection))
          result <- c(result, walk(tab$collection))
      }
      result
    }
    walk(envelope$results)
  }
  visible <- function(row) row[!startsWith(names(row), ".mi")]
  suffix <- c(
    descriptive = "_tableDescriptives", iht = "_ihtTable",
    marginal = "_marginalMeansContainer_Group", coef = "_modelSummaryContainer_coefficientsTable",
    restriction = "_modelSummaryContainer_restrictionMatrix",
    coefComparison = "_modelComparison_coefficientsTable", relative = "_comparisonMatrix",
    comparison = "_comparisonTable"
  )

  ordinary <- tables(run(dataset, capture = FALSE, bootstrap = FALSE))
  expect_length(ordinary, length(suffix))
  ids <- vapply(suffix, function(x) names(ordinary)[endsWith(names(ordinary), x)], "")
  pooling <- new.env()
  sys.source(system.file("examples", "poolJaspResults.R", package = "jaspAnova", mustWork = TRUE), pooling)

  for (bootstrap in c(FALSE, TRUE)) {
    runs <- list(run(dataset, capture = TRUE, bootstrap = bootstrap), run(second, capture = TRUE, bootstrap = bootstrap))
    captured <- lapply(runs, tables)
    if (!bootstrap) {
      for (id in ids)
        expect_equal(lapply(ordinary[[id]]$data, visible), lapply(captured[[1L]][[id]]$data, visible))
    }
    reference <- pooling$jaspPoolingReference(runs[[1L]])
    pooled <- pooling$poolJaspResults(runs, reference)
    report <- tables(pooling$poolJaspAnalysis(runs, reference))
    expect_true(all(ids %in% names(pooled)))
    for (id in ids) {
      expect_null(report[[id]]$error)
      expect_gt(length(report[[id]]$data), 0L)
      expect_true(all(vapply(report[[id]]$data, function(row) identical(row, visible(row)), FALSE)))
    }
    values <- function(table, field) {
      columns <- Filter(function(data) field %in% names(data), pooled[[ids[[table]]]])
      expect_length(columns, 1L)
      columns[[1L]][[field]]
    }
    raw <- function(table, field) {
      do.call(cbind, lapply(captured, function(data) vapply(data[[ids[[table]]]]$data, `[[`, 0, field)))
    }
    for (field in c("loglik", "penalty", "goric"))
      expect_equal(values("comparison", field), rowMeans(raw("comparison", field)))
    expect_equal(values("coef", "estimate"), rowMeans(raw("coef", "estimate")))
    expect_equal(values("coefComparison", "unconstrained"), rowMeans(raw("coefComparison", "unconstrained")))
    expect_equal(values("marginal", "lsmean"), rowMeans(raw("marginal", "lsmean")))
    expect_equal(values("restriction", "rhs"), raw("restriction", "rhs")[, 1L])
    means <- raw("descriptive", "Mean")
    expect_equal(values("descriptive", "Mean"), rowMeans(means))
    expect_equal(values("descriptive", "SE"),
                 sqrt(rowMeans(raw("descriptive", "SE")^2) + 1.5 * apply(means, 1L, var)))
    expect_equal(values("descriptive", "SD"), sqrt(rowMeans(raw("descriptive", "SD")^2)))
    expect_equal(values("descriptive", "coefOfVariation"), rowMeans(raw("descriptive", "coefOfVariation")))
    unavailable <- function(table, fields) {
      for (field in fields) {
        column <- pooled[[ids[[table]]]][[field]]
        expect_s3_class(column, "data.frame")
        expect_true(field %in% names(column))
        expect_true(all(is.na(column[[field]])))
        reasons <- attr(column, "poolingFailure")
        expect_length(reasons, nrow(column))
        expect_true(all(!is.na(reasons) & nzchar(reasons)))
      }
    }
    unavailable("comparison", c("goric.weights", "ratio"))
    unavailable("relative", names(pooled[[ids[["relative"]]]]))
    unavailable("iht", c("stat", "pvalue"))
    unavailable("coef", if (bootstrap) c("se", "lower", "upper") else c("se", "t", "p"))
    unavailable("marginal", if (bootstrap) c("SE", "lower.CL", "upper.CL") else "SE")
  }
})
