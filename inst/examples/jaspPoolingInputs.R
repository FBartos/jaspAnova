# Attach the persistent case IDs in the exact order supplied to the analysis.
jaspPoolingCases <- function(result, caseIds) {
  run <- tryCatch(.openJaspImputation(result), jaspImputationFailure = function(e) {
    if (identical(e$code, "analysis")) e else stop(e)
  })
  if (inherits(run, "jaspImputationFailure")) return(result)
  if (is.null(run$fitIdentity)) stop("Capture a completed ANOVA fit before attaching case IDs.", call. = FALSE)
  if (is.factor(caseIds)) caseIds <- as.character(caseIds)
  if (!is.null(dim(caseIds)) ||
      !(is.character(caseIds) || is.numeric(caseIds)) || anyNA(caseIds) ||
      (is.character(caseIds) && any(!nzchar(trimws(caseIds)))) ||
      (is.numeric(caseIds) && any(!is.finite(caseIds))))
    stop("Supply unique, nonmissing persistent case IDs as character or numeric values.", call. = FALSE)
  ids <- if (is.character(caseIds)) enc2utf8(caseIds) else as.double(caseIds)
  if (anyDuplicated(ids))
    stop("Persistent case IDs must be unique.", call. = FALSE)
  if (length(ids) != run$fitIdentity$n)
    stop("Supply one persistent case ID for every fitted observation, in analysis order.", call. = FALSE)
  roster <- list(n = length(ids), fingerprint = digest::digest(unname(ids), algo = "sha256", serializeVersion = 2L))
  if (!is.null(run$caseRoster) && !identical(run$caseRoster, roster))
    stop("This completed result already has a different persistent case roster.", call. = FALSE)
  result <- run$analysis
  result[[".miCaseRoster"]] <- roster
  result
}

# Capture the intended analysis once. The reference carries no fitted results.
jaspPoolingReference <- function(result, fullRoster = TRUE) {
  if (missing(result) || is.null(result)) stop("Supply the intended full-structure reference.", call. = FALSE)
  if (!is.logical(fullRoster) || length(fullRoster) != 1L || is.na(fullRoster))
    stop("fullRoster must be TRUE or FALSE.", call. = FALSE)
  if (inherits(result, "jaspPoolingReference")) {
    .jaspRequireAnovaFitIdentity(result$name, names(result$groups), result$fitIdentity)
    if (!fullRoster) {
      result$caseRoster <- NULL
    } else if (!is.null(result$caseRoster)) {
      result$caseRoster <- .jaspReadCaseRoster(result$caseRoster, result$fitIdentity)
    }
    return(result)
  }
  run <- tryCatch(.readJaspRunRows(.openJaspImputation(result), structureOnly = TRUE),
                  error = function(e) stop("Invalid pooling reference: ", conditionMessage(e), call. = FALSE))
  structure(list(name = run$name, groups = run$groups, fitIdentity = run$fitIdentity,
                 caseRoster = if (fullRoster) run$caseRoster),
            class = "jaspPoolingReference")
}

# CI/development entry point. The runtime uses exactly the same declaration checks.
validateJaspPoolingDeclarations <- function(reference) {
  reference <- jaspPoolingReference(reference)
  issues <- .jaspDeclarationIssues(reference$groups)
  if (length(issues)) stop(paste(names(issues), issues, sep = ": ", collapse = "\n"), call. = FALSE)
  invisible(TRUE)
}

.jaspDeclarationIssues <- function(groups) {
  vapply(Filter(function(group) !is.null(group$error), groups), `[[`, "", "error")
}

.findJaspPoolingTables <- function(results, on_failure, reference, rules) {
  rules <- .jaspPoolingChoices(rules)
  target <- jaspPoolingReference(reference)
  if (identical(rules$model_comparison, "likelihood") &&
      (identical(target$name, "Anova") || any(vapply(target$groups, function(group)
        any(vapply(group$jobs, function(job) startsWith(job$rule, "anova"), FALSE)), FALSE))))
    stop("A regression likelihood comparison does not define the requested ANOVA term tests.", call. = FALSE)
  selection <- .selectJaspImputations(results, on_failure, target)
  runs <- selection$runs
  tables <- list()
  for (name in names(target$groups)) {
    groups <- lapply(runs, function(run) run$groups[[name]])
    issues <- unique(unlist(lapply(groups, `[[`, "error"), use.names = FALSE))
    outputs <- list()
    if (!length(issues)) {
      for (id in names(target$groups[[name]]$jobs)) {
        outputs[[id]] <- lapply(groups, function(group) group$jobs[[id]])
        if (outputs[[id]][[1L]]$rule == "modelComparison") {
          method <- switch(rules$model_comparison, coefficient = "jointZero", likelihood = "likelihoodD2")
          for (i in seq_along(outputs[[id]])) outputs[[id]][[i]]$rule <- method
        }
      }
    }
    tables[[name]] <- list(sources = lapply(runs, function(run) run$tables[[name]]), outputs = outputs,
                           error = if (length(issues)) paste(issues, collapse = " / "))
  }
  list(template = runs[[1L]]$analysis, tables = tables, audit = selection$audit)
}

.jaspPoolingChoices <- function(rules) {
  defaults <- list(model_comparison = "coefficient")
  if (!is.list(rules) || (length(rules) && is.null(names(rules))) ||
      anyDuplicated(names(rules)) || !all(names(rules) %in% names(defaults)))
    stop("rules must be a named list of available pooling choices (model_comparison).", call. = FALSE)
  if ("model_comparison" %in% names(rules)) {
    method <- rules[["model_comparison"]]
    if (!is.character(method) || length(method) != 1L || !method %in% c("coefficient", "likelihood"))
      stop("rules$model_comparison must be 'coefficient' or 'likelihood'.", call. = FALSE)
    defaults$model_comparison <- method
  }
  defaults
}

# Select whole imputations once, before applying any pooling rule.
.selectJaspImputations <- function(results, on_failure, target) {
  if (!is.list(results) || length(results) < 2L)
    stop("Supply at least two completed JASP analyses.", call. = FALSE)
  audit <- data.frame(imputation = seq_along(results), retained = FALSE,
                      code = NA_character_, reason = NA_character_)
  if (!is.null(names(results))) {
    ids <- names(results)
    if (anyDuplicated(ids[!is.na(ids) & nzchar(ids)]))
      stop("Duplicate imputation IDs in the input list.", call. = FALSE)
    audit$id <- ids
  }
  runLabel <- function(i) {
    id <- audit$id[i]
    paste0("Imputation ", i, if (length(id) && !is.na(id) && nzchar(id)) paste0(" (", id, ")"))
  }
  assess <- function(i, f) {
    result <- tryCatch(f(), error = identity)
    if (!inherits(result, "error")) return(result)
    if (!inherits(result, "jaspImputationFailure"))
      stop(runLabel(i), ": ", conditionMessage(result), call. = FALSE)
    if (on_failure == "error")
      stop(errorCondition(paste0(runLabel(i), ": ", conditionMessage(result)), code = result$code,
                          imputation = i, id = audit$id[i], class = "jaspImputationFailure", call = NULL))
    audit$code[i] <<- result$code
    audit$reason[i] <<- conditionMessage(result)
    NULL
  }

  # Discover the tables and validate all declarations before reading any
  # estimates. One malformed table cannot select the fits for healthy tables.
  candidates <- lapply(seq_along(results), function(i) assess(i, function() {
    run <- .openJaspImputation(results[[i]], target)
    problem <- .jaspCaseMismatch(target$caseRoster, run$caseRoster)
    if (!is.null(problem)) .jaspImputationFailure("case_ids", problem)
    problem <- .jaspFitMismatch(target$fitIdentity, run$fitIdentity, fullSample = FALSE)
    if (!is.null(problem)) .jaspImputationFailure("fit_identity", problem)
    .checkJaspRunStructure(target, run, structureOnly = TRUE)
    run
  }))
  kept <- which(!vapply(candidates, is.null, FALSE))
  tableIssues <- function(ids) {
    groups <- lapply(candidates[ids], `[[`, "groups")
    messagesByTable <- lapply(names(target$groups), function(id) {
      messages <- unique(unlist(lapply(groups, function(g) g[[id]]$error), use.names = FALSE))
      if (length(messages)) paste(sort(messages), collapse = " / ")
    })
    stats::setNames(messagesByTable, names(target$groups))
  }
  repeat {
    if (length(kept) < 2L) {
      excluded <- audit[!is.na(audit$reason), , drop = FALSE]
      stop("Retained ", length(kept), " of ", nrow(audit), " imputations; at least two are required. ",
           paste0("Imputation ", excluded$imputation, ": ", excluded$reason, collapse = " / "), call. = FALSE)
    }
    issues <- tableIssues(kept)
    runs <- lapply(kept, function(i) assess(i, function() {
      run <- .readJaspRunRows(candidates[[i]], issues = issues)
      run$groups <- .checkJaspMatchingRun(target, run, structureOnly = TRUE)
      run
    }))
    ok <- !vapply(runs, is.null, FALSE)
    certified <- vapply(runs, function(run) !is.null(run$caseRoster), FALSE)
    if (any(certified)) {
      missingCases <- which(ok & !certified)
      for (k in missingCases)
        runs[k] <- list(assess(kept[k], function()
          .jaspImputationFailure("case_ids", "Persistent case IDs are required for every retained run when supplied.")))
      ok[missingCases] <- FALSE
    }
    if (all(ok)) break
    kept <- kept[ok]
    runs <- runs[ok]
    # Restore a table if its only bad declaration belonged to an excluded run.
    if (length(kept) >= 2L && identical(issues, tableIssues(kept))) break
  }
  audit$retained[kept] <- TRUE
  # A smaller reference cannot choose between conflicting complete-data
  # sample, weight or case roster identities.
  checkCompleteIdentity <- function(field, mismatch, code, referenceHint) {
    known <- which(vapply(runs, function(run) !is.null(run[[field]]), FALSE))
    if (!length(known)) return()
    anchor <- known[1L]
    for (k in setdiff(seq_along(runs), anchor)) {
      problem <- mismatch(runs[[anchor]][[field]], runs[[k]][[field]])
      if (!is.null(problem)) {
        message <- paste0(runLabel(kept[k]), " compared with ", runLabel(kept[anchor]), ": ", problem, " ", referenceHint)
        stop(errorCondition(message, code = code, imputation = kept[k], id = audit$id[kept[k]],
                            class = "jaspImputationFailure", call = NULL))
      }
    }
  }
  checkCompleteIdentity("caseRoster", .jaspCaseMismatch, "case_ids",
                        "Supply a full reference with the intended persistent case IDs.")
  checkCompleteIdentity("fitIdentity", .jaspFitMismatch, "fit_identity",
                        "Supply a full reference identifying the intended complete-data fit.")
  # An invalid reference table may have no model registry. The signatures
  # that are available must still agree, regardless of which run came first.
  for (id in names(target$groups)) {
    reference <- target$groups[[id]]
    if (is.null(reference$error) || !is.null(reference$models)) next
    registries <- lapply(runs, function(run) run$groups[[id]]$models)
    known <- which(!vapply(registries, is.null, FALSE))
    if (length(known) < 2L) next
    anchor <- known[1L]
    for (k in known[-1L]) {
      if (!identical(registries[[anchor]], registries[[k]]))
        stop("Imputations ", kept[anchor], " and ", kept[k], " have different known model signatures for ", id,
             ". Supply a reference with the intended model registry.", call. = FALSE)
    }
  }
  # Complete-data identities apply across all retained runs, for healthy
  # tables only. Their availability cannot depend on the first retained run.
  badTables <- unique(unlist(lapply(runs, function(run) names(.jaspDeclarationIssues(run$groups))), use.names = FALSE))
  first <- runs[[1L]]
  for (id in badTables) first$groups[[id]]$error <- "Unavailable table"
  for (k in seq_along(runs)[-1L]) {
    tryCatch(.checkJaspMatchingRun(first, runs[[k]]), error = function(e)
      stop("Imputation ", kept[k], " compared with imputation ", kept[1L], ": ", conditionMessage(e), call. = FALSE))
  }
  list(runs = runs, audit = audit)
}

# Only declared run failures, unusable operands and identified structural
# mismatches may be excluded. Declaration errors belong to the source table.
.jaspImputationFailure <- function(code, ...) {
  stop(errorCondition(paste0(...), code = code, class = "jaspImputationFailure", call = NULL))
}

.jaspFitMismatch <- function(expected, observed, fullSample = TRUE) {
  if (is.null(expected)) return(NULL)
  if (is.null(observed)) return("The fit identity is missing.")
  if (!identical(expected$design, observed$design))
    return("The response, model terms, factor coding, or weighting variable differs.")
  if (!fullSample && expected$n < observed$n) return(NULL)
  if (!identical(expected$n, observed$n) || !identical(expected$sample, observed$sample))
    return("The ordered analysis sample differs.")
  if (!identical(expected$weights, observed$weights)) return("The fixed analysis weights differ.")
  NULL
}

.jaspCaseMismatch <- function(expected, observed) {
  if (is.null(expected)) return(NULL)
  if (is.null(observed)) return("Persistent case IDs are missing. Attach them with jaspPoolingCases().")
  if (!identical(expected, observed)) return("The persistent case IDs or their order differ.")
  NULL
}

.jaspReadCaseRoster <- function(value, fitIdentity) {
  if (is.null(value)) return(NULL)
  if (is.null(fitIdentity) || !is.list(value) || anyDuplicated(names(value)) ||
      !setequal(names(value), c("n", "fingerprint")) || !is.numeric(value$n) || length(value$n) != 1L ||
      !isTRUE(value$n == fitIdentity$n) || !.jaspIsSha256(value$fingerprint))
    .jaspImputationFailure("case_ids", "Invalid persistent case roster metadata. Attach the fitted case IDs with jaspPoolingCases().")
  list(n = as.integer(value$n), fingerprint = value$fingerprint)
}

.jaspIsSha256 <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && grepl("^[0-9a-f]{64}$", x)

.jaspRequireAnovaFitIdentity <- function(name, tableIds, fitIdentity) {
  if (is.null(fitIdentity) && (identical(name, "Anova") || any(startsWith(as.character(tableIds), "anovaContainer_"))))
    .jaspImputationFailure("fit_identity", "ANOVA fit identity is missing or unreadable. Recapture the results with the current ANOVA prototype.")
}

.jaspReadFitIdentity <- function(raw) {
  fit <- jsonlite::parse_json(.decodeJaspMetadataText(raw))
  hashes <- c("design", "sample", "weights")
  if (!is.list(fit) || anyDuplicated(names(fit)) || !setequal(names(fit), c("n", hashes)) ||
      !is.integer(fit$n) || length(fit$n) != 1L || is.na(fit$n) || fit$n < 1L ||
      !all(vapply(fit[hashes], .jaspIsSha256, FALSE)))
    stop("Invalid ANOVA fit identity.")
  fit[c("n", hashes)]
}

.checkJaspRunStructure <- function(expected, observed, structureOnly) {
  if (!identical(expected$name, observed$name)) stop("The results identify different analyses.")
  ids <- names(expected$groups)
  actual <- names(observed$groups)
  if (structureOnly && length(setdiff(actual, ids)))
    stop("The reference does not cover the observed table ", setdiff(actual, ids)[1L], ".")
  if (!setequal(ids, actual))
    .jaspImputationFailure("structure", "Different annotated tables: ", paste(actual, collapse = ", "), ".")
  for (id in ids) {
    want <- expected$groups[[id]]
    have <- observed$groups[[id]]
    # A declaration can fail before the producer has a registry. Its missing
    # registry says nothing about the fits supplying the other tables.
    if ((!is.null(want$error) && is.null(want$models)) ||
        (!is.null(have$error) && is.null(have$models))) next
    .checkJaspModelNames(want$models, have$models, id, structureOnly)
  }
}

.checkJaspMatchingRun <- function(expected, observed, structureOnly = FALSE) {
  .checkJaspRunStructure(expected, observed, structureOnly)
  groups <- observed$groups
  for (id in names(expected$groups)) {
    want <- expected$groups[[id]]
    have <- groups[[id]]
    if (!is.null(want$error) || !is.null(have$error)) {
      groups[[id]]$error <- if (!is.null(want$error)) want$error else have$error
      next
    }
    if (!setequal(names(want$jobs), names(have$jobs))) {
      groups[[id]]$error <- "The table declares different pooling output IDs across runs."
      next
    }
    for (output in names(want$jobs)) {
      problem <- .checkJaspMatchingOutput(want$jobs[[output]], have$jobs[[output]], output, structureOnly)
      if (!is.null(problem)) groups[[id]]$error <- problem
    }
    if (is.null(groups[[id]]$error) && !identical(want$layout, have$layout))
      .jaspImputationFailure("layout", "Different table columns or row order for ", id, ".")
  }
  groups
}

.checkJaspModelNames <- function(expected, observed, id, structureOnly) {
  if (!identical(observed, expected)) {
    if (structureOnly) {
      if (length(setdiff(names(observed), names(expected))))
        stop("The reference is missing an observed model for ", id, ".")
      for (model in intersect(names(expected), names(observed))) {
        intended <- expected[[model]]
        actual <- observed[[model]]
        if (length(actual) > length(intended) && all(intended %in% actual))
          stop("The reference is missing coefficients in model ", model, ".")
      }
    }
    if (!identical(names(expected), names(observed)))
      .jaspImputationFailure("model", "Different model IDs for ", id, ".")
    for (model in names(expected)) {
      intended <- expected[[model]]
      actual <- observed[[model]]
      if (!identical(intended, actual))
        .jaspImputationFailure("model", "Different ordered coefficient names for ", model,
                               ": expected [", paste(intended, collapse = ", "), "], found [",
                               paste(actual, collapse = ", "), "].")
    }
    .jaspImputationFailure("model", "Different model metadata for ", id, ".")
  }
}

.checkJaspMatchingOutput <- function(expected, observed, id, structureOnly) {
  fixed <- setdiff(union(names(expected$declaration), names(observed$declaration)), "expectedKeys")
  if (!identical(observed$declaration[fixed], expected$declaration[fixed]))
    return(paste("Different pooling declarations for", id))
  if (structureOnly && length(observed$keys) > length(expected$keys) &&
      all(expected$keys %in% observed$keys))
    stop("The reference is missing observed row keys for ", id, ".")
  if (!identical(observed$keys, expected$keys))
    .jaspImputationFailure("rows", "Different row keys for ", id, ".")
  if (!identical(observed$declaration$expectedKeys, expected$declaration$expectedKeys))
    .jaspImputationFailure("rows", "Different expected row keys for ", id, ".")
  if (!identical(observed$carry[names(expected$carry)], expected$carry))
    .jaspImputationFailure("labels", "Different carried values for ", id, ".")
  if (!identical(expected$declaration$missing, "cell") &&
      !identical(lapply(observed$rows, .jaspReferenceEstimand), lapply(expected$rows, .jaspReferenceEstimand)))
    .jaspImputationFailure("estimand", "Different defined estimates or tested terms for ", id, ".")
  if (!structureOnly && !identical(lapply(observed$rows, .jaspPoolingIdentity),
                                   lapply(expected$rows, .jaspPoolingIdentity)))
    stop("Different estimands or complete-data degrees of freedom for ", id, ".")
  NULL
}

.jaspReferenceEstimand <- function(row) {
  estimate <- row[["estimate"]]
  list(termIds = row$termIds, estimateDefined = if (!is.null(estimate)) is.finite(estimate))
}

.jaspPoolingIdentity <- function(row) {
  list(identity = row$identity, completeDf = row$completeDf, testDf = row$testDf)
}

.openJaspImputation <- function(result, target = NULL) {
  if (inherits(result, "error"))
    .jaspImputationFailure("analysis", conditionMessage(result))
  if (inherits(result, "try-error"))
    .jaspImputationFailure("analysis", as.character(result))
  if (is.character(result) && length(result) == 1L)
    result <- jsonlite::fromJSON(result, simplifyVector = FALSE)
  if (!is.list(result) || anyDuplicated(names(result)) || is.null(result[["status"]]))
    stop("Invalid JASP result envelope.")
  if (!identical(result[["status"]], "complete")) {
    if (!isTRUE(result[["status"]] %in% c("error", "validationError", "fatalError")))
      stop("Expected a completed analysis or a declared JASP error.")
    message <- if (is.list(result[["results"]])) result[["results"]][["errorMessage"]]
    if (is.character(message) && length(message) == 1L && !is.na(message)) {
      # The original run keeps the developer trace. The exclusion list needs
      # the validation or fitting reason in plain text.
      message <- gsub("<br\\s*/?>", "\n", message, ignore.case = TRUE)
      message <- sub("(?is)\\n\\s*(?:<[^>]+>\\s*)*Stack trace\\b.*$", "", message, perl = TRUE)
      message <- trimws(gsub("[[:space:]]+", " ", message))
    } else message <- ""
    .jaspImputationFailure("analysis", "The JASP analysis did not complete successfully.",
                           if (nzchar(message)) paste0(" Reason: ", message))
  }

  root <- result[["results"]]
  anova <- root[["anovaContainer"]]
  nodes <- .jaspPoolingNodes(root, "collection")
  tables <- Filter(function(node) {
    if (!is.null(node[["schema"]])) return(TRUE)
    rows <- node[["data"]]
    is.list(rows) && any(vapply(rows, function(row) is.list(row) && ".miPooling" %in% names(row), FALSE))
  }, nodes)
  tableIds <- vapply(tables, function(table) as.character(table[["name"]])[1L], "")
  groups <- list()
  name <- result[["name"]]
  if (is.null(name) || identical(name, ""))
    name <- if (is.list(anova)) "Anova" else root[["name"]]
  if (identical(name, "")) name <- NULL
  if (!is.null(name)) name <- .jaspPoolingString(name, "analysis name")

  for (i in order(tableIds, method = "radix")) {
    source <- tables[[i]]
    markedRows <- which(vapply(source[["data"]], function(row) {
      marker <- row[[".miPooling"]]
      !is.null(marker) && !identical(marker, "") && !identical(marker, ".")
    }, FALSE))
    required <- !is.null(target$groups[[tableIds[i]]])
    if (!length(markedRows) && !required) next
    if (!length(markedRows) && is.null(source$error) && identical(source$status, "complete")) next
    tableId <- .jaspPoolingString(source$name, "source table ID")
    if (sum(tableIds %in% tableId) != 1L || anyDuplicated(names(source)))
      stop("Expected one completed input table named ", tableId, ".")
    if (!identical(source$status, "complete") || !is.null(source$error)) {
      reason <- if (is.list(source$error)) source$error$errorMessage else source$error
      .jaspImputationFailure("analysis", "The input table ", tableId, " failed to complete. ", reason)
    }
    row <- source$data[[markedRows[1L]]]
    group <- list()
    parsed <- tryCatch({
      schema <- source[["schema"]]
      nativeFields <- if (is.list(schema)) schema[["fields"]]
      fields <- vapply(nativeFields, function(field) {
        name <- if (is.list(field)) field[["name"]]
        if (is.character(name) && length(name) == 1L) name else NA_character_
      }, "")
      # Preserve fit identity and the registry even if the table's pooling
      # declaration fails.
      fitIdentity <- if (!".miFitIdentity" %in% fields) row[[".miFitIdentity"]]
      if (!is.null(fitIdentity))
        group$fitIdentity <- .jaspReadFitIdentity(fitIdentity)
      models <- if (!".miModels" %in% fields) row[[".miModels"]]
      if (!is.null(models))
        group$models <- lapply(jsonlite::parse_json(.decodeJaspMetadataText(models)), .jaspPoolingNames, label = "model coefficient names")
      referenceError <- target$groups[[tableId]]$error
      if (!is.null(referenceError)) stop(referenceError, call. = FALSE)
      if (!length(fields) || anyNA(fields) || any(!nzchar(fields))) stop("Every native schema field needs a name.")
      if (length(markedRows) != 1L || ".miPooling" %in% fields)
        stop("Expected exactly one hidden pooling descriptor.")
      source$data <- lapply(source$data, function(row) {
        hidden <- .jaspMetadataFields(names(row), fields)
        row[hidden] <- lapply(row[hidden], function(value) {
          if (is.character(value)) .decodeJaspMetadataText(value) else value
        })
        row
      })
      tables[[i]] <- source
      .readJaspTableDeclarations(source, source$data[[markedRows[1L]]][[".miPooling"]], target$groups[[tableId]]$jobs)
    }, error = identity)
    if (inherits(parsed, "error")) group$error <- conditionMessage(parsed) else group$plans <- parsed
    groups[[tableId]] <- group
  }
  if (!length(groups)) {
    declaredError <- if (isTRUE(root[["error"]])) root[["errorMessage"]] else root[["error"]]
    if ((is.null(declaredError) || identical(declaredError, FALSE)) && is.list(anova))
      declaredError <- if (isTRUE(anova[["error"]])) anova[["errorMessage"]] else anova[["error"]]
    if (is.list(declaredError)) declaredError <- declaredError[["errorMessage"]]
    if (is.character(declaredError) && length(declaredError))
      .jaspImputationFailure("analysis", "The JASP analysis did not complete successfully. ", declaredError[1L])
    .jaspImputationFailure("missing_outputs", "No annotated tables with pooling metadata were found.")
  }
  fitIdentities <- Filter(Negate(is.null), lapply(groups, `[[`, "fitIdentity"))
  if (length(unique(fitIdentities)) > 1L)
    .jaspImputationFailure("fit_identity", "Tables in the same run identify different ANOVA fits.")
  # A failed collection invalidates its participating children. An unrelated
  # plot (or other omitted output) has no bearing on the retained fit.
  for (node in c(list(root), nodes)) {
    if (!is.list(node$error) || is.null(node$error$errorMessage)) next
    children <- if (identical(node, root)) tables else .jaspPoolingNodes(node$collection, "collection")
    ownsTable <- any(vapply(children, function(child) isTRUE(child$name %in% names(groups)), FALSE))
    if (ownsTable) .jaspImputationFailure("analysis", node$name, ": ", node$error$errorMessage[1L])
  }
  fitIdentity <- if (length(fitIdentities)) fitIdentities[[1L]]
  .jaspRequireAnovaFitIdentity(name, names(groups), fitIdentity)
  caseRoster <- .jaspReadCaseRoster(result[[".miCaseRoster"]], fitIdentity)
  list(name = name, analysis = result, tables = stats::setNames(tables, tableIds), groups = groups,
       fitIdentity = fitIdentity, caseRoster = caseRoster)
}

.readJaspRunRows <- function(run, issues = NULL, structureOnly = FALSE) {
  for (id in names(run$groups)) {
    group <- run$groups[[id]]
    if (!is.null(issues[[id]])) group$error <- issues[[id]]
    if (is.null(group$error)) {
      parsed <- tryCatch(.readJaspTableRows(run$tables[[id]], group$plans, structureOnly), error = identity)
      if (inherits(parsed, "error")) {
        if (inherits(parsed, "jaspImputationFailure") && !(structureOnly && identical(parsed$code, "columns")))
          stop(parsed)
        group$error <- conditionMessage(parsed)
      } else group <- c(group, parsed)
    }
    group$plans <- NULL
    run$groups[[id]] <- group
  }
  run
}

.jaspRecipeOptions <- list(
  derivedRatio = "ratio",
  anovaScalar = c("adjustments", "missing"), anovaVariance = "missing",
  rubinScalar = "contrast", previousDifference = "source", coefficientCovariance = "columnTerm",
  combinedDesign = "coordinates", correlationPoint = "missing", meanPoint = c("missing", "threshold")
)

.readJaspTableDeclarations <- function(source, raw, referenceJobs) {
  tableId <- source$name
  plans <- list()
  descriptor <- jsonlite::parse_json(.jaspPoolingString(raw, "pooling descriptor"))
  if (is.list(descriptor) && setequal(names(descriptor), c("version", "error")) &&
      identical(descriptor$version, 3L))
    stop(.jaspPoolingString(descriptor$error, "pooling declaration error"), call. = FALSE)
  if (!is.list(descriptor) || anyDuplicated(names(descriptor)) ||
      !setequal(setdiff(names(descriptor), "definition"), c("version", "outputs")) ||
      !is.numeric(descriptor[["version"]]) || !identical(descriptor[["version"]], 3L))
    stop("Unsupported pooling metadata version on table ", tableId, ".")
  if (!is.list(descriptor$outputs) || !length(descriptor$outputs) || !is.null(names(descriptor$outputs)))
    stop("Pooling metadata on table ", tableId, " must declare an array of outputs.")
  for (recipe in descriptor$outputs) {
    if (!is.list(recipe) || anyDuplicated(names(recipe)))
      stop("Invalid pooling output recipe on table ", tableId, ".")
    if (!is.null(descriptor[["definition"]])) {
      if (!is.null(recipe$definition)) stop("Duplicate pooling definition on ", tableId, ".")
      recipe$definition <- descriptor[["definition"]]
    }
    rule <- .jaspPoolingString(recipe$rule, "pooling rule")
    if (rule %in% c("jointZero", "likelihoodD2") || is.null(.jaspPoolingRules[[rule]]))
      stop("Unsupported pooling rule ", rule, " on table ", tableId, ".")
    common <- c("id", "rule", "keys", "identity", "carry", "inputs", "columns", "where", "expectedKeys", "display", "definition")
    unknown <- setdiff(names(recipe), c(common, .jaspRecipeOptions[[rule]]))
    if (length(unknown)) stop("Unknown field ", unknown[1L], " in the ", rule, " declaration on ", tableId, ".")
    id <- .jaspPoolingString(recipe$id, "output ID")
    if (id %in% names(plans)) stop("Duplicate pooling output ID ", id, ".")
    plan <- .jaspReadDeclaration(source, recipe, id)
    reference <- referenceJobs[[id]]$declaration
    if (!is.null(reference) && !identical(reference[setdiff(names(reference), "expectedKeys")], plan$declaration))
      stop("Different pooling declarations for ", id, ".")
    plan$expectedKeys <- recipe$expectedKeys
    plans[[id]] <- plan
  }
  if (!is.null(referenceJobs) && !setequal(names(referenceJobs), names(plans)))
    stop("The table declares different pooling output IDs across runs.")
  plans
}

.readJaspTableRows <- function(source, plans, structureOnly) {
  tableId <- source$name
  fields <- vapply(source$schema$fields, `[[`, "", "name")
  rows <- source$data
  if (is.null(rows) || !is.list(rows) || !is.null(names(rows)) || anyDuplicated(fields) ||
      !all(vapply(rows, function(row) is.list(row) && !anyDuplicated(names(row)), FALSE)))
    .jaspImputationFailure("rows", "Missing or ambiguous source data in ", tableId, ".")
  hidden <- .jaspMetadataFields(unique(unlist(lapply(rows, names))), fields)
  available <- c(fields, hidden)
  # Casewise diagnostics and matrix columns reuse the same selected rows and keys.
  selections <- new.env(parent = emptyenv())
  selectRows <- function(keys, where) {
    signature <- as.character(jsonlite::toJSON(list(keys, where), digits = NA))
    if (exists(signature, selections, inherits = FALSE)) return(selections[[signature]])
    selected <- rows
    if (!is.null(where))
      selected <- Filter(function(row) identical(.jaspPoolingValue(row[[where$field]], where$field), where$value), rows)
    keyIds <- vapply(selected, function(row) .jaspPoolingKey(.jaspRowValues(row, keys)), "", USE.NAMES = FALSE)
    if (anyDuplicated(keyIds)) .jaspImputationFailure("rows", "Duplicate row key for ", tableId, ".")
    selections[[signature]] <- list(rows = selected, keys = keyIds)
    selections[[signature]]
  }
  jobs <- lapply(names(plans), function(id)
    .readJaspPoolingRecipe(source, fields, available, selectRows, plans[[id]], id, structureOnly))
  names(jobs) <- names(plans)
  for (job in jobs) {
    for (operand in job$declaration$ratio) {
      input <- jobs[[operand$output]]
      if (is.null(input) || !is.null(.jaspPoolingRules[[input$rule]]$derive) ||
          !operand$column %in% names(input$columns) ||
          !is.numeric(.jaspPoolingRules[[input$rule]]$statistics[[input$columns[[operand$column]]]]) ||
          !identical(input$keys, job$keys) ||
          !identical(input$declaration$keys, job$declaration$keys))
        stop("A derived ratio needs two aligned pooled columns in the same table.")
    }
    dependency <- job$declaration$source
    if (is.null(dependency)) next
    input <- jobs[[dependency$output]]
    if (is.null(input) || !identical(input$rule, "fisherR2") ||
        !identical(unname(input$columns[dependency$column]), "R2") ||
        !identical(input$keys, job$keys) || !identical(input$declaration$keys, job$declaration$keys))
      stop("A derived difference needs aligned model rows and a pooled raw R2 column in the same table.")
  }
  if (structureOnly) .validateJaspDisplay(source, jobs)
  # Check physical order too: some rules select only a subset of the rows.
  rowFields <- unique(unlist(lapply(jobs, function(job) {
    d <- job$declaration
    c(d$keys, d$where$field, d$display$labels)
  }), use.names = FALSE))
  layout <- list(columns = lapply(source$schema$fields, function(f) f[c("name", "type", "title", "overTitle")]),
                 rows = lapply(rows, function(row) lapply(rowFields, function(field) {
                   value <- row[[field]]
                   if (is.numeric(value)) as.double(value) else value
                 })))
  list(jobs = jobs, layout = layout)
}

.jaspPoolingNodes <- function(nodes, children) {
  nodes <- Filter(is.list, nodes)
  c(nodes, unlist(lapply(nodes, function(node) .jaspPoolingNodes(node[[children]], children)), recursive = FALSE))
}

.jaspMetadataFields <- function(fields, visible) {
  setdiff(grep("^\\.mi", fields, value = TRUE), visible)
}

.decodeJaspMetadataText <- function(text) {
  # Native table serialization escapes cell text but leaves schema names
  # unchanged. Undo exactly one pass for metadata, keeping visible text intact.
  text <- gsub("&lt;", "<", text, fixed = TRUE)
  text <- gsub("&gt;", ">", text, fixed = TRUE)
  gsub("&amp;", "&", text, fixed = TRUE)
}

.jaspPoolingString <- function(value, label) {
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(trimws(value)))
    stop("Expected a nonempty string for ", label, ".")
  value
}

.jaspPoolingNames <- function(values, label, named = FALSE) {
  if (is.null(values) || !length(values)) return(character())
  if (!is.list(values) || (named && is.null(names(values))) || (!named && !is.null(names(values))))
    stop("Invalid pooling ", label, ".")
  result <- vapply(values, .jaspPoolingString, "", label)
  ids <- if (named) names(result) else result
  if (any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop("Duplicate or empty names in pooling ", label, ".")
  result
}

.jaspPoolingValue <- function(value, label) {
  if (length(value) != 1L || is.na(value) ||
      !(is.character(value) || is.logical(value) || (is.numeric(value) && is.finite(value))))
    .jaspImputationFailure("operand", "Expected a finite scalar value for ", label, ".")
  if (is.numeric(value)) as.double(value) else value
}

.jaspPoolingOptionalNumber <- function(value, label) {
  if (is.null(value) || (length(value) == 1L &&
      ((is.atomic(value) && is.na(value)) ||
       (is.numeric(value) && !is.finite(value)) ||
       (is.character(value) && value %in% c("", ".", "NA", "NaN", "null", "Inf", "-Inf", "\u221e", "-\u221e")))))
    return(NA_real_)
  value <- .jaspPoolingValue(value, label)
  if (!is.numeric(value))
    .jaspImputationFailure("operand", "Expected a numeric value or an unavailable cell for ", label, ".")
  value
}

.jaspPoolingKey <- function(values) {
  tokens <- vapply(values, function(x) {
    if (is.numeric(x)) paste0("n:", sprintf("%a", x + 0))
    else if (is.logical(x)) paste0("l:", x)
    else paste0("s:", enc2utf8(x))
  }, "")
  if (length(tokens) == 1L) return(unname(tokens[[1L]]))
  # Prefix each component with its byte length so embedded delimiters stay unambiguous.
  paste0(nchar(tokens, type = "bytes"), ":", tokens, collapse = "")
}

.jaspReadDeclaration <- function(table, recipe, id) {
  rule <- .jaspPoolingString(recipe$rule, "pooling rule")
  kind <- .jaspPoolingRules[[rule]]
  if (is.null(kind))
    stop("Unsupported pooling rule ", rule, " for ", id, ".")
  keys <- .jaspPoolingNames(recipe$keys, "keys")
  identity <- .jaspPoolingNames(recipe$identity, "identity columns")
  inputs <- .jaspPoolingNames(recipe$inputs, "input bindings", named = TRUE)
  carry <- .jaspPoolingNames(recipe$carry, "carry columns", named = TRUE)
  columns <- .jaspPoolingNames(recipe$columns, "output columns", named = TRUE)
  if (!setequal(names(inputs), kind$requiredInputs))
    stop("Rule ", rule, " for ", id, " requires inputs [", paste(kind$requiredInputs, collapse = ", "),
         "]; received [", paste(names(inputs), collapse = ", "), "].")
  if (!length(keys) || !length(columns) ||
      !all(columns %in% names(kind$statistics)) || length(intersect(names(carry), names(columns))))
    stop("Invalid keys, input bindings, or output columns for ", id, ".")

  where <- recipe$where
  if (!is.null(where)) {
    if (!is.list(where) || length(where) != 2L || !setequal(names(where), c("field", "value")))
      stop("Invalid pooling row selector for ", id, ".")
    where <- list(field = .jaspPoolingString(where$field, "selector field"),
                  value = .jaspPoolingValue(where$value, "selector value"))
  }
  bindingOrder <- function(x) if (length(x)) x[order(names(x), method = "radix")] else x
  declaration <- list(table = table$name, rule = rule, keys = keys, display = recipe[["display"]],
                      identity = identity, inputs = bindingOrder(inputs), carry = bindingOrder(carry),
                      columns = bindingOrder(columns), where = where)
  if (!is.null(recipe$definition))
    declaration$definition <- .jaspPoolingString(recipe$definition, "tested restriction definition")
  if (rule == "previousDifference") {
    dep <- recipe$source
    if (!is.list(dep) || !setequal(names(dep), c("output", "column", "first")) || anyDuplicated(names(dep)) ||
        !is.numeric(dep$first) || length(dep$first) != 1L || !is.finite(dep$first))
      stop("Invalid source or first baseline for ", id, ".")
    declaration$source <- list(output = .jaspPoolingString(dep$output, "source output"),
                               column = .jaspPoolingString(dep$column, "source column"), first = dep$first)
  }
  if (rule == "derivedRatio") {
    if (!identical(sort(names(recipe$ratio)), c("denominator", "numerator")))
      stop("A derived ratio needs a numerator and a denominator.")
    declaration$ratio <- lapply(recipe$ratio, function(x)
      list(output = .jaspPoolingString(x$output, "ratio source output"),
           column = .jaspPoolingString(x$column, "ratio source column")))
  }
  threshold <- NULL
  if (!is.null(recipe$threshold)) {
    bounds <- recipe$threshold
    if (!is.list(bounds) || !is.null(names(bounds)) || !length(bounds) %in% 1:2 ||
        !all(vapply(bounds, function(b) is.numeric(b) && length(b) == 1L && is.finite(b), FALSE)))
      stop("Invalid numeric threshold for ", id, ".")
    threshold <- unlist(bounds, use.names = FALSE)
    if (length(threshold) == 2L && threshold[1] > threshold[2]) stop("Invalid threshold interval for ", id, ".")
    # Match the comparison across runs. Each completed fit supplies its own cutoff.
    declaration$thresholdSize <- length(threshold)
  }
  if (!is.null(recipe$missing)) {
    if (!identical(recipe$missing, "cell")) stop("Unknown missing-value policy for ", id, ".")
    declaration$missing <- recipe$missing
  }
  if (rule == "coefficientCovariance")
    declaration$columnTerm <- .jaspPoolingString(recipe$columnTerm, "covariance column term")
  if (rule == "combinedDesign") {
    coords <- recipe$coordinates
    if (!is.list(coords) || anyDuplicated(names(coords)) ||
        !setequal(names(coords), names(columns)[columns == "varianceProportion"]) ||
        !all(vapply(coords, function(i) is.integer(i) && length(i) == 1L && i %in% seq_along(recipe$expectedKeys), FALSE)) ||
        anyDuplicated(unlist(coords, use.names = FALSE)))
      stop("Invalid coefficient coordinates for ", id, ".")
    declaration$coordinates <- coords
  }
  if (!is.null(recipe$contrast)) {
    a <- recipe$contrast
    if (!is.list(a) || !setequal(names(a), c("family", "adjust", "null")) ||
        !identical(a$family, id) || length(a$adjust) != 1L ||
        !a$adjust %in% c("none", "holm", "hommel", "bonferroni") ||
        !is.numeric(a$null) || length(a$null) != 1L || !is.finite(a$null))
      stop("Invalid scalar contrast declaration for ", id, ".")
    declaration$contrast <- a
  }
  # Compare sorted bindings, but keep the author's column order in the output.
  adjustmentSizes <- list()
  if (!is.null(recipe$adjustments)) {
    adjustments <- recipe$adjustments
    if (!is.list(adjustments) || is.null(names(adjustments)) || anyDuplicated(names(adjustments)) ||
        !all(names(adjustments) %in% names(columns)[columns %in% c("p", "lower", "upper")]))
      stop("Invalid adjusted columns for ", id, ".")
    for (field in names(adjustments)) {
      a <- adjustments[[field]]
      methods <- c("bonferroni", "sidak", "tukey", "scheffe")
      if (columns[[field]] == "p") methods <- c(methods, "holm", "hommel", "BH")
      if (!is.list(a) || !all(names(a) %in% c("method", "by", "comparisons")) || !isTRUE(a$method %in% methods) ||
          !all(.jaspPoolingNames(a$by, "adjustment group") %in% names(carry)) ||
          (!is.null(a$comparisons) && !identical(a$comparisons, "unavailable") &&
           (!is.numeric(a$comparisons) || length(a$comparisons) != 1L ||
            !is.finite(a$comparisons) || a$comparisons < 1 || a$comparisons != trunc(a$comparisons))))
        stop("Invalid adjustment for ", field, ".")
      if (a$method %in% c("tukey", "scheffe") && is.null(a$comparisons))
        stop("Supply the number of means for Tukey or the contrast rank for Scheffe.")
      if (!is.null(a$comparisons)) {
        size <- if (identical(a$comparisons, "unavailable")) NA_real_ else as.double(a$comparisons)
        if (a$method == "tukey" && isTRUE(size < 2L)) stop("Tukey requires at least two means.")
        adjustmentSizes[[field]] <- size
        # Only the requested adjustment is structural. Different fitted ranks
        # or family sizes affect this column when the retained runs are pooled.
        adjustments[[field]]$comparisons <- TRUE
      }
    }
    declaration$adjustments <- adjustments
  }
  list(declaration = declaration, threshold = threshold, carry = carry, columns = columns, adjustmentSizes = adjustmentSizes)
}

.readJaspPoolingRecipe <- function(table, fields, available, selectRows, parsed, id, structureOnly) {
  declaration <- parsed$declaration
  rule <- declaration$rule
  kind <- .jaspPoolingRules[[rule]]
  keys <- declaration$keys
  where <- declaration$where
  identity <- declaration$identity
  carry <- parsed$carry
  columns <- parsed$columns
  inputs <- declaration$inputs
  rowInputs <- if (is.null(kind$poolBlock)) inputs
  # The hypothesis and its estimates identify the requested comparison. An
  # unavailable covariance or likelihood belongs to the method that uses it.
  if (rule == "modelComparison")
    rowInputs <- inputs[!names(inputs) %in% c("covariance", "full", "reduced")]
  missing <- setdiff(c(keys, identity, rowInputs, carry, where$field), available)
  if (length(missing))
    .jaspImputationFailure("columns", "Input table ", table$name, " for ", id, " is missing declared columns: ", paste(missing, collapse = ", "), ".")
  selected <- selectRows(keys, where)
  rows <- selected$rows
  rowKeys <- .checkJaspPoolingRows(selected$keys, keys, parsed$expectedKeys, id)
  if (rule == "coefficientCovariance" && !structureOnly) {
    modelIds <- vapply(rows, `[[`, "", ".miModelId")
    termIds <- vapply(rows, `[[`, "", ".miTermId")
    columnRows <- which(termIds == declaration$columnTerm)
    columnBeta <- vapply(rows[columnRows], function(row)
      .jaspPoolingValue(row[[inputs[["rowBeta"]]]], "covariance coefficient estimate"), 0)
    columnBeta <- columnBeta[match(modelIds, modelIds[columnRows])]
  }

  # Read the inputs on their native scale and apply the selected rule's checks.
  operands <- lapply(seq_along(rows), function(i) {
    row <- rows[[i]]
    if (structureOnly) {
      shape <- list()
      if ("termIds" %in% names(inputs))
        shape$termIds <- .jaspPoolingNames(jsonlite::parse_json(row[[inputs[["termIds"]]]]), "tested term IDs")
      if ("estimate" %in% names(inputs))
        shape$estimate <- if ("estimate" %in% kind$nullableInputs &&
                              is.na(.jaspPoolingOptionalNumber(row[[inputs[["estimate"]]]], "estimate"))) NA_real_ else 0
      return(shape)
    }
    if (!is.null(kind$poolBlock)) return(list())
    if (rule == "unavailable") {
      cell <- row[[inputs[["source"]]]]
      return(list(present = !is.null(cell) && length(cell) == 1L && !is.na(cell) &&
                    !isTRUE(cell %in% c("", ".", "NA", "NaN"))))
    }
    values <- lapply(names(inputs), function(operand) {
      field <- inputs[[operand]]
      if (rule == "modelComparison" && operand == "covariance") return(row[[field]])
      if (rule == "modelComparison" && operand %in% c("full", "reduced"))
        return(tryCatch(.jaspPoolingOptionalNumber(row[[field]], field),
                        jaspImputationFailure = function(e) NA_real_))
      if (operand %in% kind$nullableInputs) .jaspPoolingOptionalNumber(row[[field]], field)
      else .jaspPoolingValue(row[[field]], field)
    })
    names(values) <- names(inputs)
    if (rule != "anovaScalar" && "completeDf" %in% kind$requiredInputs && (!is.numeric(values$completeDf) || values$completeDf <= 0))
      .jaspImputationFailure("df", "Complete-data degrees of freedom must be positive for ", id, ".")
    values <- kind$readInputs(values, id)
    if (!is.null(declaration$contrast)) values$null <- declaration$contrast$null
    if (rule == "coefficientCovariance") {
      values$columnBeta <- columnBeta[i]
      if (is.finite(values$estimate) && !is.finite(values$columnBeta))
        .jaspImputationFailure("model", "Missing coefficient for covariance column ", declaration$columnTerm, ".")
    }
    values$identity <- .jaspRowValues(row, identity)
    values
  })

  declaration["expectedKeys"] <- list(if (!is.null(parsed$expectedKeys)) rowKeys)
  block <- if (!is.null(kind$poolBlock) && !structureOnly && length(rows)) rows[[1L]][unname(inputs)]
  list(declaration = declaration, keys = rowKeys, rows = operands, block = block,
       threshold = if (!structureOnly) parsed$threshold, adjustmentSizes = if (!structureOnly) parsed$adjustmentSizes,
       rule = rule, columns = columns,
       carry = lapply(carry, function(field) {
         if (length(rows)) return(unlist(lapply(rows, function(row) .jaspRowValues(row, field)), use.names = FALSE))
         type <- if (field %in% fields) table$schema$fields[[match(field, fields)]]$type
         if (identical(type, "integer")) integer() else if (isTRUE(type %in% c("number", "pvalue"))) numeric() else character()
       }))
}

.jaspRowValues <- function(row, fields) {
  lapply(fields, function(field) .jaspPoolingValue(row[[field]], field))
}

.checkJaspPoolingRows <- function(keyIds, keys, expected, id) {
  if (!is.null(expected)) {
    if (!is.list(expected) || !is.null(names(expected)))
      stop("Invalid expected row keys for ", id, ".")
    expected <- vapply(expected, function(key) {
      if (!is.list(key) || !is.null(names(key)) || length(key) != length(keys))
        stop("Invalid expected row key for ", id, ".")
      .jaspPoolingKey(lapply(key, .jaspPoolingValue, label = "expected row key"))
    }, "")
    if (anyDuplicated(expected) || !setequal(keyIds, expected))
      .jaspImputationFailure("rows", "Missing or unexpected row keys for ", id, ".")
    if (!identical(keyIds, unname(expected)))
      .jaspImputationFailure("rows", "Unexpected row order for ", id, ".")
  }
  keyIds
}
