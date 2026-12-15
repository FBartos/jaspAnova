context("Multiple-imputation pooling")

# jaspBase tests the pooling itself. These tests check what ANOVA supplies to it.

miRun <- function(data, ..., miPooling = TRUE) {
  jaspSyntax::clearDatasetState()
  set.seed(1) # bootstrap
  jaspAnova::Anova(data = data, dependent = ~ score, ..., miPooling = miPooling)
}
miJson <- function(result) {
  if (is.null(attr(result, "json"))) result else jsonlite::fromJSON(jaspBase::resultsJson(result), simplifyVector = FALSE)
}
# all tables of a run or a pooled report, by name
miTables <- function(result) {
  collect <- function(nodes) do.call(c, unname(lapply(Filter(is.list, nodes), function(node)
    if (!is.null(node$collection)) collect(node$collection) else if (!is.null(node$schema)) setNames(list(node), node$name))))
  collect(miJson(result)$results)
}
miTable <- function(tables, ending) {
  name <- grep(paste0(ending, "$"), names(tables), value = TRUE)
  expect_length(name, 1L)
  tables[[name]]
}
miText <- function(table, column) vapply(table$data, function(row) as.character(row[[column]]), "")
miNotes <- function(table) vapply(table$footnotes, `[[`, "", "text")
miPool <- function(runs) {
  pooled <- jaspBase::poolJaspResults(runs, runs[[1L]])
  expect_null(attr(pooled, "tableErrors"))
  pooled
}
miD2 <- function(statistics, k) {
  pooled <- getFromNamespace(".D2", "mitml")(statistics, k)
  c(pooled$F, k, pooled$v, pf(pooled$F, k, pooled$v, lower.tail = FALSE))
}
miRubin <- function(fits, estimate) { # estimate(fit) gives a data frame with estimate, SE and df
  rows <- lapply(fits, estimate)
  t(vapply(seq_len(nrow(rows[[1L]])), function(i) {
    pooled <- mice::pool.scalar(vapply(rows, function(x) x$estimate[i], 0), vapply(rows, function(x) x$SE[i]^2, 0), n = rows[[1L]]$df[i], k = 0)
    c(pooled$qbar, sqrt(pooled$t), pooled$df)
  }, numeric(3)))
}

set.seed(92)
miOneWay <- local({
  group <- factor(rep(c("a", "b", "c"), c(10, 13, 16)))
  score <- as.integer(group) + rnorm(39, sd = as.integer(group))
  lapply(1:4, function(i) data.frame(group, score = score + rnorm(39, sd = 0.6)))
})
miTwoWay <- local({
  data  <- expand.grid(group = factor(c("a", "b", "c")), site = factor(c("A", "B")), replicate = 1:8)[-c(1, 4, 9), 1:2]
  score <- as.integer(data$group) + (data$site == "B") + rnorm(nrow(data))
  lapply(1:4, function(i) transform(data, score = score + rnorm(nrow(data), sd = 0.4)))
})
miFits <- function(data, formula) lapply(data, function(x) lm(formula, x))

test_that("the tables of a one-way ANOVA are pooled", {
  skip_if_not_installed("mice")
  skip_if_not_installed("mitml")

  runs   <- lapply(miOneWay, miRun, fixedFactors = ~ group, modelTerms = ~ group, descriptives = TRUE, homogeneityTests = TRUE,
                   homogeneityCorrectionBrown = TRUE, homogeneityCorrectionWelch = TRUE, vovkSellke = TRUE,
                   contrasts = list(list(contrast = "simple", variable = "group")), contrastCi = TRUE,
                   postHocTerms = ~ group, postHocTypeStandard = FALSE, postHocTypeGames = TRUE, postHocTypeDunnet = TRUE, postHocTypeDunn = TRUE,
                   kruskalWallisFactors = ~ group)
  pooled <- miPool(runs)
  report <- miTables(jaspBase::poolJaspAnalysis(runs, runs[[1L]]))
  fits   <- miFits(miOneWay, score ~ group)

  anova  <- miTable(pooled, "_anovaTable")
  d1     <- as.numeric(mice::D1(mice::as.mira(fits), mice::as.mira(miFits(miOneWay, score ~ 1)))$result[1L, 1:4])
  row    <- function(correction, case) which(anova$correction == correction & anova$cases == case)
  ordinary <- row("None", "group")
  expect_equal(unlist(anova[ordinary, c("F value", "Df", "Pr(>F)")], use.names = FALSE), d1[c(1, 2, 4)])
  expect_equal(anova[ordinary, "Sum Sq"], mean(vapply(fits, function(fit) stats::anova(fit)[1L, "Sum Sq"], 0)))
  welch <- miD2(vapply(miOneWay, function(data) 2 * oneway.test(score ~ group, data)$statistic, 0), 2)
  expect_equal(unlist(anova[row("Welch", "group"), c("F value", "Df", "Pr(>F)")], use.names = FALSE), welch[c(1, 2, 4)])
  expect_true(is.na(anova[row("Brown-Forsythe", "group"), "Pr(>F)"]))

  levene <- miD2(vapply(fits, function(fit) stats::anova(lm(abs(residuals(fit)) ~ miOneWay[[1L]]$group))[1L, "F value"] * 2, 0), 2)
  expect_equal(unlist(miTable(pooled, "_leveneTable")[c("F", "df1", "df2", "p")], use.names = FALSE), levene)
  kruskal <- miD2(vapply(miOneWay, function(data) kruskal.test(score ~ group, data)$statistic, 0), 2)
  expect_equal(unlist(miTable(pooled, "_kruskalTable")[c("statistic", "df", "p")], use.names = FALSE), kruskal[c(1, 2, 4)])

  contrasts <- miRubin(fits, function(fit) data.frame(estimate = coef(fit)[-1L], SE = sqrt(diag(vcov(fit)))[-1L], df = df.residual(fit)))
  expect_equal(unname(as.matrix(miTable(pooled, "_contrastTable")[c("estimate", "SE", "df")])), contrasts)

  # only the differences and their SEs are pooled
  expect_equal(unname(as.matrix(miTable(pooled, "_postHocDunnettContainer_group")[c("meanDiff", "SE")])), contrasts[, 1:2])
  games  <- miTable(pooled, "_postHocGamesContainer_group")
  pairs  <- combn(levels(miOneWay[[1L]]$group), 2L)
  welch  <- lapply(miOneWay, function(data) apply(pairs, 2L, function(pair) {
    x <- split(data$score, data$group)[pair]
    c(mean(x[[2L]]) - mean(x[[1L]]), var(x[[1L]]) / length(x[[1L]]) + var(x[[2L]]) / length(x[[2L]]))
  }))
  between <- apply(sapply(welch, function(x) x[1L, ]), 1L, var)
  expect_equal(abs(games$meanDiff), abs(Reduce(`+`, welch)[1L, ] / 4))
  expect_equal(games$SE, sqrt(Reduce(`+`, welch)[2L, ] / 4 + (1 + 1 / 4) * between))
  expect_identical(unique(miText(miTable(report, "_postHocGamesContainer_group"), "pTukey")), "NA")
  expect_identical(unique(miText(miTable(report, "_postHocDunnettContainer_group"), "p")), "NA")
  expect_identical(unique(miText(miTable(report, "_dunnContainer_group"), "pval")), "NA")

  descriptives <- miTable(pooled, "_tableDescriptives")
  expect_equal(descriptives$SD, unname(sqrt(rowMeans(sapply(miOneWay, function(data) tapply(data$score, data$group, var))))))
  expect_equal(descriptives$coefOfVariation, descriptives$SD / descriptives$Mean)
})

test_that("all types of sums of squares and simple effects reproduce the ordinary tests", {
  skip_if_not_installed("mice")
  skip_if_not_installed("mitml")
  # D1 of the coefficients of one term. `error` is the fit that gives the residual variance.
  joint <- function(fits, term, errors = fits) {
    index    <- which(fits[[1L]]$assign == match(term, attr(terms(fits[[1L]]), "term.labels")))
    estimate <- matrix(vapply(fits, function(fit) unname(coef(fit)[index]), numeric(length(index))), length(index))
    variance <- Map(function(fit, error) summary(fit)$cov.unscaled[index, index] * sigma(error)^2, fits, errors)
    pooled   <- getFromNamespace(".D1", "mitml")(estimate, array(unlist(variance), c(length(index), length(index), length(fits))), df.residual(errors[[1L]]))
    c(drop(pooled$F), length(index), pooled$v)
  }
  contr <- list(group = "contr.sum", site = "contr.sum")
  full  <- lapply(miTwoWay, function(data) lm(score ~ group * site, data, contrasts = contr))
  for (type in c("type1", "type2", "type3")) {
    runs   <- lapply(miTwoWay, miRun, fixedFactors = ~ group + site, modelTerms = ~ group * site, sumOfSquares = type,
                     simpleMainEffectFactor = ~ group, simpleMainEffectModeratorFactorOne = ~ site)
    anova  <- miTable(miPool(runs), "_anovaTable")
    expect_true(all(is.finite(anova[["F value"]][1:3])), info = type)
    # the model in which the main effect has this sum of squares
    models <- switch(type, type1 = list(score ~ group, score ~ group + site), type2 = rep(list(score ~ group + site), 2), type3 = rep(list(score ~ group * site), 2))
    for (i in 1:2) {
      fits <- lapply(miTwoWay, function(data) lm(models[[i]], data, contrasts = contr[intersect(c("group", "site"), all.vars(models[[i]]))]))
      expect_equal(c(anova[i, "F value"], anova[i, "Df"]), joint(fits, c("group", "site")[i], full)[1:2], info = paste(type, i))
    }
    # the interaction is the same hypothesis in every type
    d1 <- as.numeric(mice::D1(mice::as.mira(miFits(miTwoWay, score ~ group * site)), mice::as.mira(miFits(miTwoWay, score ~ group + site)))$result[1L, 1:4])
    expect_equal(unlist(anova[3L, c("F value", "Df", "Pr(>F)")], use.names = FALSE), d1[c(1, 2, 4)], info = type)
    simple <- vapply(c("A", "B"), function(level)
      joint(lapply(miTwoWay, function(data) lm(score ~ group, data[data$site == level, ])), "group", full), numeric(3))
    pooled <- miTable(miPool(runs), "_simpleEffectsTable")
    expect_equal(unname(t(pooled[c("F value", "Df")])), unname(simple[1:2, ]), ignore_attr = TRUE, info = type)
    expect_equal(pooled[["Pr(>F)"]], unname(pf(simple[1L, ], 2, simple[3L, ], lower.tail = FALSE)), info = type)
  }
})

test_that("post hoc tests are adjusted after pooling, within their own family", {
  skip_if_not_installed("mice")
  runs    <- lapply(miTwoWay, miRun, fixedFactors = ~ group + site, modelTerms = ~ group * site, postHocTerms = ~ group:site, postHocConditionalTable = TRUE,
                    postHocCorrectionTukey = TRUE, postHocCorrectionScheffe = TRUE, postHocCorrectionHolm = TRUE, postHocCi = TRUE,
                    postHocTypeStandardEffectSize = TRUE, postHocSignificanceFlag = TRUE)
  pooled  <- miTable(miPool(runs), "site2") # groups within sites
  fits    <- miFits(miTwoWay, score ~ group * site)
  grid    <- function(fit) emmeans::emmeans(fit, ~ group | site)
  expected <- miRubin(fits, function(fit) as.data.frame(pairs(grid(fit))))
  expect_equal(unname(as.matrix(pooled[c("estimate", "SE", "df")])), expected)

  p <- 2 * pt(-abs(pooled$t.ratio), pooled$df)
  expect_equal(pooled$holm, ave(p, pooled$site, FUN = function(p) p.adjust(p, "holm")))
  expect_equal(pooled$tukey, ptukey(sqrt(2) * abs(pooled$t.ratio), 3, pooled$df, lower.tail = FALSE))
  expect_equal(pooled$scheffe, pf(pooled$t.ratio^2 / 2, 2, pooled$df, lower.tail = FALSE))
  expect_equal(pooled$upper.CL, pooled$estimate + qtukey(0.95, 3, pooled$df) * pooled$SE / sqrt(2))

  # Cohen's d has its own standard error. Its family is all pairs of the six means.
  d <- miRubin(fits, function(fit) {
    d <- as.data.frame(emmeans::eff_size(grid(fit), sigma(fit), df.residual(fit)))
    data.frame(estimate = d$effect.size, SE = d$SE, df = d$df)
  })
  expect_equal(pooled$cohenD, d[, 1L])
  expect_equal(pooled$cohenD_UpperCI, d[, 1L] + qt(1 - 0.05 / 30, d[, 3L]) * d[, 2L])

  report <- miTable(miTables(jaspBase::poolJaspAnalysis(runs, runs[[1L]])), "site2")
  stars  <- vapply(report$data, function(row) paste(grep("^\\*+$", unlist(row$.footnotes$holm), value = TRUE), collapse = ""), "")
  expect_identical(nchar(stars), as.integer((pooled$holm < 0.05) + (pooled$holm < 0.01) + (pooled$holm < 0.001)))
})

test_that("pooling data do not change the tables, and factor levels keep their labels", {
  dose    <- c("a", "a - b", "b", "b - c", "c")
  setting <- c("Lab+west", "Lab - north")
  data    <- expand.grid(dose = factor(dose, levels = dose), setting = factor(setting, levels = setting), replicate = 1:6)
  set.seed(5301)
  data$score <- as.integer(data$dose) + rnorm(nrow(data))
  run <- function(...) miRun(data, fixedFactors = ~ dose + setting, modelTerms = ~ dose * setting, postHocTerms = ~ dose + dose:setting, postHocConditionalTable = TRUE,
                             postHocCi = TRUE, postHocTypeGames = TRUE, postHocTypeDunnet = TRUE, postHocTypeDunn = TRUE, kruskalWallisFactors = ~ dose,
                             contrasts = list(list(contrast = "simple", variable = "dose")), contrastEffectSize = TRUE, descriptives = TRUE,
                             homogeneityTests = TRUE, marginalMeanTerms = ~ dose, marginalMeanComparedToZero = TRUE, ...)
  captured <- run()
  ordinary <- miTables(run(miPooling = FALSE))
  expect_identical(lapply(miTables(captured), function(table) { table$pooling <- NULL; table }), ordinary)

  miPool(list(captured, captured))
  report <- miTables(jaspBase::poolJaspAnalysis(list(captured, captured), captured))
  table  <- miTable(report, "_dose1")
  pairs  <- combn(dose, 2)
  expect_identical(list(miText(table, "contrast_A"), miText(table, "contrast_B")), list(pairs[1L, ], pairs[2L, ]))
  expect_true(any(grepl("Results are averaged over the levels of: setting", miNotes(table), fixed = TRUE)))
})

test_that("contrasts with the same label are told apart", {
  set.seed(7)
  data   <- data.frame(dose = gl(4, 6, labels = c("a", "b - c", "a - b", "c")), score = rnorm(24)) # a - (b - c) and (a - b) - c
  runs   <- lapply(1:2, function(i) miRun(transform(data, score = score + i * (as.integer(dose) == 1)), fixedFactors = ~ dose, modelTerms = ~ dose,
                                          contrasts = list(list(contrast = "repeated", variable = "dose"))))
  pooled <- miTable(miPool(runs), "_contrastTable")
  means  <- tapply(data$score, data$dose, mean) + c(1.5, 0, 0, 0)
  expect_equal(pooled$estimate, -as.numeric(diff(means))) # every level minus the next one
})

test_that("weights, custom contrasts, corrected marginal means and letter groupings are pooled or explained", {
  skip_if_not_installed("mice")
  data   <- lapply(miOneWay, function(data) transform(data, w = rep(1:3, 13)))
  custom <- list(list(value = "group", values = list(
    list(isContrast = FALSE, levels = c("a", "b", "c"), name = "group",      values = c("a", "b", "c")),
    list(isContrast = TRUE,  levels = c("a", "b", "c"), name = "Contrast 1", values = c(1, -0.5, -0.5)),
    list(isContrast = TRUE,  levels = c("a", "b", "c"), name = "Contrast 2", values = c(0, 1, -1)))))
  runs   <- lapply(data, miRun, fixedFactors = ~ group, modelTerms = ~ group, wlsWeights = ~ w, marginalMeanTerms = ~ group,
                   marginalMeanComparedToZero = TRUE, marginalMeanCiCorrection = "sidak")
  tables <- miPool(runs)
  fits   <- lapply(data, function(data) lm(score ~ group, data, weights = w))
  wald   <- mice::D1(mice::as.mira(fits), mice::as.mira(lapply(data, function(data) lm(score ~ 1, data, weights = w))))$result
  expect_equal(miTable(tables, "anovaTable")[1L, "F value"], wald[[1L, "F.value"]])

  means  <- miTable(tables, "group") # every interval has the level that three intervals need
  expected <- miRubin(fits, function(fit) { x <- as.data.frame(emmeans::emmeans(fit, "group")); data.frame(estimate = x$emmean, SE = x$SE, df = x$df) })
  expect_equal(means$lsmean, expected[, 1L])
  expect_equal(means$upper.CL, expected[, 1L] + qt((1 + 0.95^(1 / 3)) / 2, expected[, 3L]) * expected[, 2L])

  runs   <- lapply(miOneWay, miRun, fixedFactors = ~ group, modelTerms = ~ group, postHocTerms = ~ group, postHocLetterTable = TRUE,
                   contrasts = list(list(contrast = "custom", variable = "group")), customContrasts = custom)
  tables <- miPool(runs)
  fits   <- miFits(miOneWay, score ~ group)
  weights <- list(c(1, -0.5, -0.5), c(0, 1, -1))
  expected <- miRubin(fits, function(fit) as.data.frame(emmeans::contrast(emmeans::emmeans(fit, "group"), weights)))
  expect_equal(miTable(tables, "_contrastTable")$estimate, expected[, 1L])
  expect_equal(miTable(tables, "_contrastTable")$SE, expected[, 2L])

  letters <- miTable(miTables(jaspBase::poolJaspAnalysis(runs, runs[[1L]])), "LetterTable")
  expect_true(any(grepl("no pooled recipe", miNotes(letters))))
})

test_that("bootstrapped tables keep their t-tests", {
  settings <- list(fixedFactors = ~ group, modelTerms = ~ group, postHocTerms = ~ group, marginalMeanTerms = ~ group, marginalMeanComparedToZero = TRUE)
  run      <- function(...) miPool(lapply(miOneWay[1:2], function(data) do.call(miRun, c(list(data), settings, list(...)))))
  model    <- run()
  boot     <- run(postHocTypeStandardBootstrap = TRUE, postHocTypeStandardBootstrapSamples = 100, marginalMeanBootstrap = TRUE, marginalMeanBootstrapSamples = 100)
  for (id in c("_marginalMeansContainer_group", "_postHocStandardContainer_group1")) {
    expect_equal(miTable(boot, id)$t.ratio, miTable(model, id)$t.ratio)
    expect_true(all(is.na(miTable(boot, id)$lower.CL)))
  }
})

test_that("data that change a hypothesis affect only its own tests", {
  data    <- expand.grid(a = factor(c("A", "B", "C")), b = factor(c("a", "b", "c")), id = 1:6)
  set.seed(69)
  data$score <- as.integer(data$a) + rnorm(nrow(data))
  changed <- data
  changed$b[changed$b == "c"] <- "b"
  runs    <- lapply(list(data, changed), miRun, fixedFactors = ~ a + b, modelTerms = ~ a, kruskalWallisFactors = ~ b, homogeneityTests = TRUE)
  pooled  <- miPool(runs)
  expect_true(is.finite(miTable(pooled, "_anovaTable")[["F value"]][1L]))
  for (id in c("_kruskalTable", "_leveneTable")) {
    expect_true(is.na(miTable(pooled, id)$p))
    expect_match(attr(miTable(pooled, id), "cells")$reason, "changed across retained imputations", all = FALSE)
  }
})

test_that("a model that cannot be estimated is left out", {
  empty <- subset(miTwoWay[[2L]], !(group == "c" & site == "B"))
  run   <- function(data) miRun(data, fixedFactors = ~ group + site, modelTerms = ~ group * site, sumOfSquares = "type1")
  runs  <- lapply(c(miTwoWay[1L], list(empty), miTwoWay[3L]), run)
  expect_error(jaspBase::poolJaspResults(runs, runs[[1L]]), "Imputation 2")
  expect_message(pooled <- jaspBase::poolJaspResults(runs, runs[[1L]], onFailure = "drop"), "Pooled 2 of 3")
  expect_identical(attr(pooled, "imputations")$retained, c(TRUE, FALSE, TRUE))
  incomplete <- miTwoWay[[1L]]
  incomplete$score[1L] <- NA
  expect_identical(miJson(run(incomplete))$status, "validationError")
})

test_that("order-restricted models are summarized", {
  skip_if_not_installed("restriktor")
  runs   <- lapply(miOneWay[1:2], miRun, fixedFactors = ~ group, modelTerms = ~ group, restrictedModelComparison = "unconstrained",
                   restrictedModelComparisonCoefficients = TRUE, restrictedModelComparisonMatrix = TRUE, restrictedModelComparisonReference = "Ordered",
                   restrictedMarginalMeanTerms = ~ group, restrictedModels = list(list(name = "Ordered", summary = TRUE, informedHypothesisTest = TRUE,
                   marginalMean = TRUE, syntax = "groupa < groupb\ngroupb < groupc")))
  pooled <- miPool(runs)
  single <- lapply(runs, function(run) miTable(miTables(run), "_comparisonTable"))
  for (column in c("loglik", "penalty"))
    expect_equal(miTable(pooled, "_comparisonTable")[[column]], rowMeans(sapply(single, function(table) vapply(table$data, `[[`, 0, column))))
  report <- miTables(jaspBase::poolJaspAnalysis(runs, runs[[1L]]))
  expect_identical(unique(miText(miTable(report, "_comparisonTable"), "ratio")), "NA")
})

test_that("significance stars ignore missing p-values", {
  notes <- list()
  table <- list(addFootnote = function(...) notes[[length(notes) + 1L]] <<- list(...))
  jaspAnova:::.anovaAddSignificanceSigns(table, data.frame(p = c(NA, 0.0001, 0.009, 0.04, 0.2)), c("missing", "three", "two", "one", "none"))
  expect_identical(lapply(notes[1:3], `[[`, "rowNames"), list("three", "two", "one"))
  expect_identical(vapply(notes[1:3], `[[`, "", "symbol"), c("***", "**", "*"))
})
