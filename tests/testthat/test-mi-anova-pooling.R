.miPublicPool <- function() {
  pooling <- new.env(parent = globalenv())
  sys.source(system.file("examples", "poolJaspResults.R", package = "jaspAnova", mustWork = TRUE), pooling)
  pooling
}

.miPublicRuns <- function(data, factors, terms, ...) {
  options <- suppressWarnings(initClassicalAnovaOptions("Anova"), classes = "lifecycle_warning_deprecated")
  options$dependent <- "score"
  options$fixedFactors <- factors
  options$fixedFactors.types <- rep("nominal", length(factors))
  options$modelTerms <- lapply(terms, function(components) list(components = components))
  options$contrasts <- lapply(factors, function(variable) list(contrast = "none", variable = variable))
  options$miPooling <- TRUE
  overrides <- list(...)
  for (field in names(overrides)) options[[field]] <- overrides[[field]]
  lapply(data, function(dataset) {
    result <- suppressMessages(jaspTools::runAnalysis("Anova", dataset, options, view = FALSE, quiet = TRUE))
    expect_identical(result$status, "complete", info = result$results$errorMessage)
    list(name = "Anova", status = result$status, results = result$results)
  })
}

.miPublicTables <- function(nodes) {
  tables <- list()
  for (node in nodes) {
    if (!is.list(node)) next
    if (!is.null(node$schema)) tables[[node$name]] <- node
    if (!is.null(node$collection)) tables <- c(tables, .miPublicTables(node$collection))
  }
  tables
}

.miPublicTable <- function(tables, suffix) {
  ids <- names(tables)[endsWith(names(tables), suffix)]
  expect_length(ids, 1L)
  tables[[ids]]
}

.miPublicColumn <- function(table, field, type = 0) vapply(table$data, `[[`, type, field)

test_that("native one-way tables pool Rubin, D1 and D2 inputs and keep follow-up limitations", {
  skip_if_not_installed("mice")
  skip_if_not_installed("mitml")
  set.seed(92)
  group <- factor(rep(letters[1:3], c(10, 13, 16)))
  score <- as.integer(group) + rnorm(length(group), sd = as.integer(group))
  data <- replicate(4, data.frame(group, score = score + rnorm(length(group), sd = 0.6)), simplify = FALSE)
  runs <- .miPublicRuns(data, "group", list("group"), homogeneityTests = TRUE, vovkSellke = TRUE,
    homogeneityCorrectionBrown = TRUE, homogeneityCorrectionWelch = TRUE,
    contrasts = list(list(contrast = "simple", variable = "group")), contrastCi = TRUE,
    postHocTerms = "group", postHocTypeStandard = FALSE, postHocTypeGames = TRUE,
    postHocTypeDunnet = TRUE, postHocCi = TRUE, kruskalWallisFactors = "group", postHocTypeDunn = TRUE)
  pooling <- .miPublicPool()
  reference <- pooling$jaspPoolingReference(runs[[1L]])
  expect_true(pooling$validateJaspPoolingDeclarations(reference))
  values <- pooling$poolJaspResults(runs, reference)
  expect_null(attr(values, "tableErrors"))
  report <- .miPublicTables(pooling$poolJaspAnalysis(runs, reference)$results)

  fits <- lapply(data, function(dat) lm(score ~ group, dat, contrasts = list(group = "contr.treatment")))
  null <- lapply(data, function(dat) lm(score ~ 1, dat))
  d1 <- mice::D1(mice::as.mira(fits), mice::as.mira(null))$result
  main <- values$anovaContainer_anovaTable
  omnibus <- c("F value", "Df", ".miOmnibusDf2", "Pr(>F)")
  expect_equal(as.numeric(main$omnibus[omnibus]), as.numeric(d1[1L, 1:4]))
  expect_identical(main$omnibus$.miOmnibusMethod, "D1")
  for (m in 2:3) {
    small <- pooling$poolJaspResults(runs[seq_len(m)], reference)$anovaContainer_anovaTable$omnibus
    expect_true(is.finite(small[["F value"]]) && small$Df == 2L)
    expect_true(is.na(small$.miOmnibusDf2) && is.na(small[["Pr(>F)"]]) && is.na(small$vovkSellke))
  }
  rankFields <- .miPublicTable(report, "_kruskalTable")$schema$fields
  expect_equal(Filter(function(f) f$name == "statistic", rankFields)[[1L]]$title, "F (D2)")
  notes <- vapply(.miPublicTable(report, "_anovaTable")$footnotes, `[[`, "", "text")
  expect_true(any(grepl("Vovk-Sellke maximum p-ratio", notes, fixed = TRUE)))
  expect_true(all(is.na(main$brownOmnibus[["Pr(>F)"]])))

  # SS and MS already have squared outcome units. Both summarize completed fits.
  native <- lapply(fits, stats::anova)
  expect_equal(main[["Sum Sq"]][["Sum Sq"]][1L], mean(vapply(native, function(x) x[["Sum Sq"]][1L], 0)))
  expect_equal(main[["Mean Sq"]][["Mean Sq"]][1L], main[["Sum Sq"]][["Sum Sq"]][1L] / 2)

  b <- vapply(fits, function(fit) coef(fit)[["groupb"]], 0)
  u <- vapply(fits, function(fit) vcov(fit)["groupb", "groupb"], 0)
  rubin <- mice::pool.scalar(b, u, n = length(group), k = 3)
  planned <- .miPublicTable(report, "_contrastTable")
  sourceTable <- .miPublicTable(.miPublicTables(runs[[1L]]$results), "_contrastTable")
  declaration <- jsonlite::parse_json(sourceTable$data[[1L]][[".miPooling"]])
  expect_null(declaration$definition)
  expect_identical(unlist(declaration$outputs[[1L]]$keys, use.names = FALSE), "Comparison")
  expect_equal(.miPublicColumn(planned, "estimate")[1L], rubin$qbar)
  expect_equal(.miPublicColumn(planned, "SE")[1L], sqrt(rubin$t))
  expect_equal(.miPublicColumn(planned, "df")[1L], rubin$df)

  # JASP's Levene test uses absolute residuals from the ANOVA fit, which
  # corresponds to centering each group at its mean in this one-way design.
  welch <- vapply(data, function(dat) oneway.test(score ~ group, data = dat)$statistic, 0)
  levene <- vapply(fits, function(fit) car::leveneTest(model.response(model.frame(fit)),
    model.frame(fit)$group, center = mean)[["F value"]][1L], 0)
  ranks <- vapply(data, function(dat) kruskal.test(score ~ group, data = dat)$statistic, 0)
  checkD2 <- function(actual, fields, statistics) {
    q <- nlevels(group) - 1L
    ref <- getFromNamespace(".D2", "mitml")(d = statistics, k = q)
    expect_equal(as.numeric(actual[fields]), c(ref$F, q, ref$v, pf(ref$F, q, ref$v, lower.tail = FALSE)))
  }
  checkD2(main$welchOmnibus, omnibus, 2 * welch)
  checkD2(.miPublicTable(values, "_leveneTable")$leveneOmnibus, c("F", "df1", "df2", "p"), 2 * levene)
  checkD2(.miPublicTable(values, "_kruskalTable")$rankOmnibus, c("statistic", "df", ".miOmnibusDf2", "p"), ranks)

  source <- lapply(runs, function(run) .miPublicTables(run$results))
  raw <- function(table, field) sapply(source, function(tables) .miPublicColumn(tables[[table$name]], field))
  games <- .miPublicTable(report, "_postHocGamesContainer_group")
  differences <- raw(games, "meanDiff")
  expect_equal(.miPublicColumn(games, "meanDiff"), rowMeans(differences))
  expect_equal(.miPublicColumn(games, "SE"),
               sqrt(rowMeans(raw(games, "SE")^2) + 1.25 * apply(differences, 1L, var)))
  expect_true(all(.miPublicColumn(games, "pTukey", "") == "NA"))
  dunnett <- .miPublicTable(report, "_postHocDunnettContainer_group")
  expect_equal(.miPublicColumn(dunnett, "meanDiff")[1L], rubin$qbar)
  expect_equal(.miPublicColumn(dunnett, "t")[1L], rubin$qbar / sqrt(rubin$t))
  expect_true(all(.miPublicColumn(dunnett, "p", "") == "NA"))
  dunn <- .miPublicTable(report, "_dunnContainer_group")
  expect_equal(.miPublicColumn(dunn, "rbs"), rowMeans(raw(dunn, "rbs")))
  expect_true(all(.miPublicColumn(dunn, "pval", "") == "NA"))
})

test_that("pooled conditional post hoc uses original families and separate Cohen d uncertainty", {
  skip_if_not_installed("mice")
  set.seed(62)
  data <- expand.grid(group = factor(letters[1:3]), site = factor(c("A", "B")), replicate = seq_len(8))
  data <- data[-c(1, 4, 9), ]
  data$score <- as.integer(data$group) + rnorm(nrow(data))
  nextFit <- transform(data, score = score + rnorm(nrow(data), sd = 0.4))
  runs <- .miPublicRuns(list(data, nextFit), c("group", "site"), list("group", "site", c("group", "site")),
    postHocTerms = list(list(variable = c("group", "site"))), postHocConditionalTable = TRUE,
    postHocCorrectionTukey = TRUE, postHocCorrectionScheffe = TRUE, postHocCorrectionHolm = TRUE,
    postHocTypeStandardEffectSize = TRUE, postHocCi = TRUE, postHocSignificanceFlag = TRUE)
  pooling <- .miPublicPool()
  report <- pooling$poolJaspAnalysis(runs, pooling$jaspPoolingReference(runs[[1L]]))
  conditional <- .miPublicTable(.miPublicTables(report$results), "site2")
  notes <- vapply(conditional$footnotes, `[[`, "", "text")
  expect_true(any(grepl("Confidence intervals use tukey", notes, fixed = TRUE)))
  expect_true(any(grepl("intervals use bonferroni", notes, fixed = TRUE)))
  for (row in conditional$data) {
    n <- sum(row$holm < c(.05, .01, .001))
    flags <- grep("^\\*+$", unlist(row$.footnotes$holm, use.names = FALSE), value = TRUE)
    expect_identical(flags, if (n) strrep("*", n) else character())
  }
  col <- function(field, type = 0) .miPublicColumn(conditional, field, type)
  t <- col("t.ratio")
  df <- col("df")
  p <- 2 * pt(-abs(t), df)
  for (rows in split(seq_along(p), col("site", "")))
    expect_equal(col("holm")[rows], p.adjust(p[rows], "holm"))
  expect_equal(col("tukey"), ptukey(sqrt(2) * abs(t), 3, df, lower.tail = FALSE))
  expect_equal(col("scheffe"), pf(t^2 / 2, 2, df, lower.tail = FALSE))
  halfWidth <- qtukey(0.95, 3, df) * col("SE") / sqrt(2)
  expect_equal(col("lower.CL"), col("estimate") - halfWidth)
  expect_equal(col("upper.CL"), col("estimate") + halfWidth)

  details <- lapply(list(data, nextFit), function(dat) {
    fit <- lm(score ~ group * site, data = dat)
    grid <- emmeans::emmeans(fit, ~ group * site)
    as.data.frame(emmeans::eff_size(grid, sigma(fit), df.residual(fit), by = "site"))
  })
  expect_length(conditional$data, nrow(details[[1L]]))
  nChecks <- choose(nlevels(data$group) * nlevels(data$site), 2)
  expected <- t(vapply(seq_len(nrow(details[[1L]])), function(i) {
    d <- mice::pool.scalar(vapply(details, function(x) x$effect.size[i], 0),
      vapply(details, function(x) x$SE[i]^2, 0), n = details[[1L]]$df[i], k = 0)
    d$qbar + c(0, -1, 1) * qt(1 - 0.05 / (2 * nChecks), d$df) * sqrt(d$t)
  }, numeric(3)))
  expect_equal(cbind(col("cohenD"), col("cohenD_LowerCI"), col("cohenD_UpperCI")), expected)
})

test_that("native bootstrap tables withhold BCa limits but pool model-based tests", {
  set.seed(25)
  group <- factor(rep(letters[1:3], c(10, 12, 14)))
  data <- data.frame(group, score = as.integer(group) + rnorm(length(group)))
  nextFit <- transform(data, score = score + rnorm(length(group), sd = 0.4))
  runs <- .miPublicRuns(list(data, nextFit), "group", list("group"),
    postHocTerms = "group", postHocCi = TRUE, postHocCorrectionHolm = TRUE,
    postHocTypeStandardBootstrap = TRUE, postHocTypeStandardBootstrapSamples = 100L,
    marginalMeanTerms = "group", marginalMeanComparedToZero = TRUE,
    marginalMeanBootstrap = TRUE, marginalMeanBootstrapSamples = 100L)
  pooling <- .miPublicPool()
  report <- pooling$poolJaspAnalysis(runs, pooling$jaspPoolingReference(runs[[1L]]), diagnostics = TRUE)
  tables <- .miPublicTables(report$results)
  for (suffix in c("_marginalMeansContainer_group_diagnostics", "_postHocStandardContainer_group1_diagnostics")) {
    detail <- .miPublicTable(tables, suffix)
    expect_true("Model estimate used for the parametric test" %in% .miPublicColumn(detail, "quantity", ""))
  }
  marginal <- .miPublicTable(tables, "_marginalMeansContainer_group")
  postHoc <- .miPublicTable(tables, "_postHocStandardContainer_group1")
  for (table in list(marginal, postHoc)) {
    expect_true(all(.miPublicColumn(table, "lower.CL", "") == "NA"))
    expect_true(all(.miPublicColumn(table, "upper.CL", "") == "NA"))
    expect_true(all(is.finite(.miPublicColumn(table, "t.ratio"))))
  }
  expect_true(all(is.finite(.miPublicColumn(postHoc, "holm"))))
})

test_that("significance stars ignore missing p-values", {
  notes <- list()
  table <- list(addFootnote = function(...) notes[[length(notes) + 1L]] <<- list(...))
  jaspAnova:::.anovaAddSignificanceSigns(table, data.frame(p = c(NA_real_, 0.0001, 0.009, 0.04, 0.2)),
    c("missing", "three", "two", "one", "nonsignificant"))
  expect_identical(lapply(notes[1:3], `[[`, "rowNames"), as.list(c("three", "two", "one")))
  expect_identical(vapply(notes[1:3], `[[`, "", "symbol"), c("***", "**", "*"))
})
