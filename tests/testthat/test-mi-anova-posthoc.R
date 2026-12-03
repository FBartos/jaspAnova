test_that("Ordinary and pooled post hoc rows keep complete factor-level labels", {
  skip_if_not_installed("mice")
  consumer <- new.env(parent = globalenv())
  sys.source(system.file("examples", "poolJaspResults.R", package = "jaspAnova", mustWork = TRUE), consumer)

  dose <- c("a", "a - b", "b", "b - c", "c")
  setting <- c("Lab+west", "Lab - north")
  data <- expand.grid(dose = factor(dose, levels = dose), setting = factor(setting, levels = setting), replicate = 1:6)
  set.seed(5301)
  data$score <- as.integer(data$dose) + rnorm(nrow(data))
  options <- initClassicalAnovaOptions("Anova")
  options$dependent <- "score"
  options$fixedFactors <- c("dose", "setting")
  options$fixedFactors.types <- c("nominal", "nominal")
  options$modelTerms <- lapply(list("dose", "setting", c("dose", "setting")), function(x) list(components = x))
  options$contrasts <- list(list(contrast = "simple", variable = "dose"))
  options$contrastEffectSize <- TRUE
  options$postHocTerms <- list(list(variable = "dose"), list(variable = c("dose", "setting")))
  options$postHocConditionalTable <- TRUE
  options$postHocCi <- TRUE
  options$postHocTypeGames <- TRUE
  options$postHocTypeDunnet <- TRUE
  options$kruskalWallisFactors <- "dose"
  options$postHocTypeDunn <- TRUE
  for (correction in grep("^postHocCorrection", names(options), value = TRUE))
    options[[correction]] <- FALSE

  analyse <- function(data, capture) {
    options$miPooling <- capture
    result <- jaspTools::runAnalysis("Anova", data, options, view = FALSE, quiet = TRUE)
    expect_identical(result$status, "complete")
    list(name = "Anova", status = result$status, results = result$results)
  }
  postHoc <- function(run) {
    tables <- run$results$anovaContainer$collection$anovaContainer_postHocContainer$collection$
      anovaContainer_postHocContainer_postHocStandardContainer$collection
    tables[grepl("[12]$", names(tables))]
  }
  sides <- function(table) {
    lapply(c("contrast_A", "contrast_B"), function(field) vapply(table$data, `[[`, "", field))
  }
  ordinary <- postHoc(analyse(data, capture = FALSE))
  first <- analyse(data, capture = TRUE)
  data$score[1L] <- data$score[1L] + 0.25
  second <- analyse(data, capture = TRUE)
  captured <- postHoc(first)
  pooledRun <- consumer$poolJaspAnalysis(list(first, second), reference = consumer$jaspPoolingReference(first))
  pooled <- postHoc(pooledRun)

  expect_length(ordinary, 3L)
  expect_identical(names(ordinary), names(pooled))
  for (id in names(ordinary)) {
    expect_identical(sides(pooled[[id]]), sides(ordinary[[id]]))
    fields <- function(table) vapply(table$schema$fields, `[[`, "", "name")
    expect_identical(fields(pooled[[id]]), fields(ordinary[[id]]))
    expect_false(any(c("p.value", "none") %in% fields(ordinary[[id]])))
    keys <- vapply(captured[[id]]$data, `[[`, "", ".miPair")
    expect_length(unique(keys), length(keys))
    expect_false(".miPair" %in% names(pooled[[id]]$data[[1L]]))
  }

  pair <- combn(dose, 2)
  unconditionedId <- grep("_dose1$", names(ordinary))
  unconditioned <- ordinary[[unconditionedId]]
  expect_identical(sides(unconditioned), list(pair[1L, ], pair[2L, ]))
  runs <- list(captured[[unconditionedId]]$data[[1L]], postHoc(second)[[unconditionedId]]$data[[1L]])
  reference <- mice::pool.scalar(vapply(runs, `[[`, 0, "estimate"), vapply(runs, `[[`, 0, "SE")^2,
                                  n = runs[[1L]]$df, k = 0)
  pooledRow <- pooled[[unconditionedId]]$data[[1L]]
  expect_equal(pooledRow$estimate, reference$qbar)
  expect_equal(pooledRow$SE, sqrt(reference$t))
  expect_equal(pooledRow$t.ratio, reference$qbar / sqrt(reference$t))
  expect_equal(c(pooledRow$lower.CL, pooledRow$upper.CL),
               reference$qbar + c(-1, 1) * qt((1 + options$postHocCiLevel) / 2, reference$df) * sqrt(reference$t))

  bySetting <- grep("setting2$", names(ordinary))
  firstStratum <- which(vapply(ordinary[[bySetting]]$data, `[[`, "", "setting") == setting[1L])
  expect_identical(lapply(sides(ordinary[[bySetting]]), `[`, firstStratum), list(pair[1L, ], pair[2L, ]))
  key <- jsonlite::fromJSON(captured[[bySetting]]$data[[firstStratum[1L]]]$.miPair)
  expect_identical(key$first, c(dose[1L], setting[1L]))
  expect_identical(key$second, c(dose[2L], setting[1L]))

  byDose <- ordinary[[grep("setting1$", names(ordinary))]]
  expect_true(all(sides(byDose)[[1L]] == paste0("(", setting[1L], ")")))
  expect_true(all(sides(byDose)[[2L]] == setting[2L]))

  notes <- function(table) vapply(table$footnotes, `[[`, "", "text")
  expect_true(any(grepl("Results are averaged over the levels of: setting", notes(pooled[[unconditionedId]]), fixed = TRUE)))
  pooledCollection <- pooledRun$results$anovaContainer$collection
  planned <- pooledCollection$anovaContainer_contrastContainer$collection[[1L]]$collection[[1L]]
  expect_true(any(grepl("contrast weights rescaled so that the absolute weights sum to 2", notes(planned), fixed = TRUE)))

  followups <- pooledCollection$anovaContainer_postHocContainer$collection
  games <- followups$anovaContainer_postHocContainer_postHocGamesContainer$collection[[1L]]
  dunnett <- followups$anovaContainer_postHocContainer_postHocDunnettContainer$collection[[1L]]
  expect_true(any(grepl("Results based on uncorrected means.", notes(games), fixed = TRUE)))
  expect_true(any(grepl("Results based on uncorrected means.", notes(dunnett), fixed = TRUE)))
  dunn <- pooledCollection$anovaContainer_kruskalContainer$collection$anovaContainer_kruskalContainer_dunnContainer$collection[[1L]]
  expect_true(any(grepl("Rank-biserial correlation based on individual Mann-Whitney tests.", notes(dunn), fixed = TRUE)))
  expect_true(any(grepl("without accounting for the other factors", notes(dunn), fixed = TRUE)))
})
