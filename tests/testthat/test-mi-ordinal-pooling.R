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
  run <- function(data, capture, bootstrap, restrictions = options$restrictedModels) {
    settings <- options
    settings$miPooling <- capture
    settings$restrictedBootstrap <- bootstrap
    settings$restrictedModels <- restrictions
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
    expect_equal(values("descriptive", "coefOfVariation"), values("descriptive", "SD") / values("descriptive", "Mean"))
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

  hiddenMatrix <- options$restrictedModels
  hiddenMatrix[[1L]]$summary <- FALSE
  # The form still says Active < Passive < No in both fits. Change the
  # completed outcomes so that the first inequality binds only in the second.
  centred <- dataset$Age - ave(dataset$Age, dataset$Group)
  ordered <- transform(dataset, Age = centred + c(Active = 10, Passive = 10.2, No = 12)[Group])
  crossed <- ordered
  active <- which(crossed$Group == "Active")
  crossed$Age[active[1L]] <- crossed$Age[active[1L]] + 0.4 * length(active)
  runs <- list(run(ordered, capture = TRUE, bootstrap = FALSE, restrictions = hiddenMatrix),
               run(crossed, capture = TRUE, bootstrap = FALSE, restrictions = hiddenMatrix))
  captured <- lapply(runs, tables)
  restrictedTables <- ids[c("comparison", "relative", "coefComparison", "marginal", "iht")]
  for (analysis in captured) {
    expect_false(ids[["restriction"]] %in% names(analysis))
    expect_true(all(restrictedTables %in% names(analysis)))
    expect_true(all(vapply(analysis[restrictedTables], function(tab) length(tab$data) > 0L, FALSE)))
  }
  modelLabels <- function(analysis)
    vapply(analysis[[ids[["comparison"]]]]$data, `[[`, "", "modelNames")
  expect_identical(modelLabels(captured[[1L]]), modelLabels(captured[[2L]]))
  marginal <- lapply(captured, function(analysis) {
    rows <- analysis[[ids[["marginal"]]]]$data
    setNames(vapply(rows, `[[`, 0, "lsmean"), vapply(rows, `[[`, "", "Group"))
  })
  expect_gt(marginal[[1L]][["Passive"]] - marginal[[1L]][["Active"]], 0.1)
  expect_equal(marginal[[2L]][["Passive"]], marginal[[2L]][["Active"]], tolerance = 1e-6)
  reference <- pooling$jaspPoolingReference(runs[[1L]])
  pooled <- pooling$poolJaspResults(runs, reference)
  report <- tables(pooling$poolJaspAnalysis(runs, reference))
  expect_true(all(restrictedTables %in% names(pooled)))
  expect_null(attr(pooled, "tableErrors"))
  for (id in restrictedTables) expect_null(report[[id]]$error)
  for (id in restrictedTables) {
    descriptor <- jsonlite::parse_json(captured[[1L]][[id]]$data[[1L]][[".miPooling"]])
    expect_null(descriptor$definition)
  }
  expect_equal(values("descriptive", "Mean"), rowMeans(raw("descriptive", "Mean")))
  expect_null(report[[ids[["descriptive"]]]]$error)
})
