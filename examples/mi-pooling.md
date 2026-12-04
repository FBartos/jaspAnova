# Multiple-imputation pooling for classical ANOVA

This prototype runs the ordinary between-subjects **ANOVA** analysis once per completed dataset. Enable **Multiple-imputation pooling data** in the form, or set `miPooling = TRUE` in `Anova()`. The results contain the native tables plus hidden, unrounded pooling inputs. Reuse the same analysis form, factor coding, observation order, hypotheses and fixed weights for every imputation.

From the module root, run `Rscript inst/examples/mi-anova.R` for a worked example with an unbalanced factorial design and an imputed outcome. It checks the displayed marginal means and planned contrasts against independently fitted linear models and `mice::pool.scalar()`. The example restores the native `renv.lock` together with the [example-only dependency pins](../inst/examples/mi-dependencies.json) and installs the checkout in a temporary library. The native module keeps its upstream lockfile. A provisioned developer runtime can set `JASP_MI_USE_INSTALLED=true` to use its existing libraries.

```r
source("inst/examples/poolJaspResults.R")
reference <- jaspPoolingReference(fullStructureRun)
validateJaspPoolingDeclarations(reference)
report <- poolJaspAnalysis(completedRuns, reference, diagnostics = TRUE)
values <- poolJaspResults(completedRuns, reference)
```

Choose a reference run that contains the intended factor levels, model terms, contrast families and table rows. Its estimates do not contribute to the pool. The default stops on an incompatible imputation. `on_failure = "drop"` excludes the entire incompatible run, reports the reason, and uses the same retained imputations in every table. At least two must remain. Undefined statistics get a cell-specific explanation. A broken declaration affects its table. Save the reference and completed results to pool them again in a fresh session.

ANOVA applies the selected WLS weights when it fits each completed dataset. The runner supplies the same weight for each participant on every run. Register the fitted model once. The shared registry checks estimability during capture and saves the ordered coefficient names for comparison with the full-structure reference. The pooling rules consume the resulting estimates, covariance and degrees of freedom. The shared form also fixes the order-restriction syntax. Which constraints bind at the fitted solution can vary with the imputation.

Use `jaspPoolingCases(result, data$caseId)` on the reference run and every completed run to check participant identity and order. The caller supplies exactly one ID per fitted row in analysis order. The saved roster records the count and order supplied by that caller. Assign or obtain them before imputation and preserve them when reordering or subsetting a dataset. The worked example assigns each subject an integer ID before imputation and excludes that column from the imputation model. The saved result carries a fingerprint and case count. Without this attachment, the runner must guarantee that the same participants appear in the same order outside JASP.

A reference with attached IDs defines the required participants and their order. For a structural reference that deliberately omits participants, use `jaspPoolingReference(result, fullRoster = FALSE)`. Model and table structure are still checked. If any retained run supplies IDs, all retained runs must supply the same ordered roster. Conflicting rosters require a reference with the intended IDs.

## Classical ANOVA table coverage

Capture requires a full-rank fitted model with a finite estimate and positive SE for every requested coefficient. Ordinary Type I or II ANOVA can still report individual estimable terms in a rank-deficient design. Such a fit fails the MI registry and is handled by the selected run-failure policy. For full-rank joint tests, a finite D1 F can exist even when its finite-df reference is unavailable. The report retains F and numerator df. It withholds denominator df, p and VS-MPR when q × (m − 1) ≤ 4, when the denominator at the moment approximation's expansion point has at most four df, or when the reference df cannot be calculated. [Reiter's finite-sample derivation, equations 19–21](https://www2.stat.duke.edu/~jerry/Papers/Bmtka07.pdf)

| Native output | What the pooled report shows |
|---|---|
| ANOVA, Type I, II or III | Each ordinary term supplies its signed restrictions and their covariance, checked against its native F. One restriction gives a squared Rubin t. Multiple restrictions use finite-df D1. A term whose restriction changes across fits is marked unavailable. The report identifies the pooled denominator df per term. SS, MS and displayed effect sizes summarize the completed fits descriptively. Effect-size interval endpoints cannot supply the required within-imputation uncertainty. |
| One-way homogeneity corrections | Welch uses the large-sample D2 approximation to the completed-data Wald statistics. Brown–Forsythe inference is marked unavailable. Completed-data descriptive quantities retain their declared rules. |
| Levene and simple main effects | Levene uses D2 on numerator df times the completed-data F, a large-sample approximation. Simple effects use the tested subset and the full model's error term, checked against the native F. |
| Contrasts and contrast coefficients | Signed contrasts and, when supplied by emmeans, standardized effects use their respective estimates, sampling SEs and df. The weights table carries a weight only when it agrees across fits. |
| Marginal means | Rubin estimates, total SEs and pointwise or multiplicity-adjusted intervals. Tests against zero are recomputed from the pooled estimates. Results retain their reference-grid coordinates. |
| Standard and conditional post hoc | Pool each signed pair first. Apply Bonferroni, Holm, BH, Šidák, Tukey or Scheffé to the pooled tests within the original family. Tukey uses the number of means, and Scheffé uses the estimable contrast rank. Intervals follow the native interval correction. A standardized effect uses its own uncertainty. |
| Games–Howell and Dunnett | Games–Howell provides its signed difference and total SE. Its unequal-variance reference df can change across fits. Dunnett provides scalar inference where its underlying model supplies the inputs. The simultaneous Dunnett reference distribution and the Games–Howell familywise test are unavailable. |
| Bootstrap and letter-based grouping | Parametric test columns can use their original model estimates and SEs. Bootstrap medians, bias, bootstrap SEs and BCa limits have no combined bootstrap/MI rule here. The letter display requires a complete set of pooled grouping decisions. |
| Kruskal–Wallis and Dunn | Pool the Kruskal–Wallis chi-square statistics using D2 and report the resulting F and df. Rank effect-size points, Dunn mean ranks and rank-biserial correlations are descriptive summaries. Dunn z and p columns and rank effect-size intervals identify their missing pooling methods. |
| Descriptives | Pool the group mean and its sampling variance, use RMS for the within-group SD, and report a common N when it exists. The coefficient of variation is the unrounded pooled SD divided by the unrounded pooled mean. A zero denominator or unavailable operand gives a footnoted NA. A group with an estimate but undefined SE retains its mean. |
| Order-restricted model comparison and relative weights | Log-likelihoods, penalties and GORIC/GORICA scores are descriptive averages over fitted datasets. Model weights and ratios require a separately defined MI evidence criterion. |
| Order-restricted coefficient comparisons, coefficients, marginal means, restriction matrices and informative hypothesis tests | Summarize the fitted coefficient and mean estimates descriptively. Carry the common entries of the restriction matrix in the specified row order. Boundary-dependent SEs, p-values, bootstrap intervals and informative-hypothesis tests have explicit unavailability reasons. |

The ANOVA hypotheses determine the rule. The regression-specific choice between a coefficient test and a nested likelihood-ratio test does not define an ANOVA term test. Keep `rules = list()` for this analysis. The ordinary, repeated-measures, Bayesian and ANCOVA forms remain independent of the classical ANOVA capture option. Plots, export columns and empty error placeholders are outside the table pooler.

Imputed factor memberships or covariate values can change the restriction implicit in a Type I or II test. The report marks that term when its fitted restriction differs across imputations. A change in the groups available to Levene's test affects the Levene result. If an enabled table loses an entire required row, the shared run-selection policy applies to the structural mismatch.

## Maintainer implementation

Follow the [repository instructions](../AGENTS.md) when deciding whether additional pooling metadata is needed. Test the proposed failure with one unchanged form and genuinely different completed data.

SS and MS both use the arithmetic mean across the retained completed fits. For a term with fixed numerator df `q`, the average MS also equals the average SS divided by `q`. An SD uses RMS because squaring it recovers a variance. The pooled F and its denominator df come from the declared test independently of these descriptive columns.

D2 uses the untruncated statistic from mitml. With large variation between imputations the resulting F can be negative and its reported p-value is 1. Standard Tukey and Scheffé corrections use the reference formulas with pooled t statistics and row-specific df. These are approximations to simultaneous inference.

The source of the copied setup is [jaspRegression at 86c5cf7](https://github.com/FBartos/jaspRegression/tree/86c5cf76d636772ef6f5fbe6d0eb4fd2bc198765). The general capture mock is in [jaspBasePoolingMock.R](../R/jaspBasePoolingMock.R). It keeps the common regression rule implementations together for the future jaspBase port. The mock bridge extends only the annotated native tables. The [ANOVA layout adapter](../R/miAnovaOmnibus.R) identifies the rows of the native table. The [shared hypothesis interface](../R/miHypothesisTests.R), [linear-model restriction adapter](../R/miLmTermTests.R), [column mapping](../R/miTestRecipes.R) and [Wald pooling rule](../inst/examples/jaspTestPoolingRules.R) belong in the future jaspBase port. Statistic-only tests have separate [capture declarations](../R/miStatisticTestRecipes.R) and [D2 rules](../inst/examples/jaspStatisticTestRules.R).

Use the native `createJaspTable()` with its ordinary arguments. In this prototype, pipe the result through `.withMiMock(options)` before declaring columns. The pipe can be removed when jaspBase implements the MI API. Attach pooling settings, such as significance stars, with `table$mi()`. Put `mi("id")` on a stable row label. Most analysis changes are ordinary column declarations such as `mi("coef")`, `mi("se")`, `mi("df")` and `mi("p", adjust = correction)`. Use `mi("gen")` when the column should report the arithmetic mean of the completed-data values, as for sums of squares or descriptive restricted-model estimates. Use `pool = "rms"` for within-fit SD and `pool = "common"` for displayed fixed contrast weights. When the statistic is a ratio of two displayed pooled quantities, declare the relationship directly, e.g. `mi("derived", operation = "ratio", from = c("SD", "Mean"))`.

Pass additional information only at the point where the analysis has it. The [capture adapter](../R/miTableInputs.R) declares and writes its private fields.

| Analysis supplies | Pooling does |
|---|---|
| `mi("id")` on Comparison in a planned-contrast table | Matches the ordered comparison rows within that table. The common options form fixes the contrast specification, and the runner preserves the factor coding and level order. Use a reference containing all intended levels. Saved runs supplied directly in R must use the same contrast options, including custom weights. |
| `table$mi(source = effectSizeResult, family = "cohenD")` alongside visible Cohen's d columns | Uses the sampling SE and df of the standardized effect. Visible ordinary estimates and SEs already feed their own family. |
| `mi("bootstrap")` on the existing bootstrap bias column, and `table$mi(source = marginalResult)` before replacing model estimates with bootstrap summaries when the original test is displayed | Preserves the model inputs for those tests. The adapter explains why the bootstrap median, SE, bias and BCa interval cannot be combined with these rules. An ordinary unshown df already present in the result is captured automatically. |
| `table$mi(comparisons = pairwise)` and the method on each p or interval column | Matches the signed pairs, reads the conditioning variables, Tukey family size or Scheffé rank from the emmeans result, and applies the appropriate adjustment after pooling. Missing correction inputs affect the corresponding columns. |
| The fitted term or subset models and the native hypothesis via `table$mi(tests = ...)` | The ANOVA adapter constructs the signed restrictions and covariance for the native test and checks them against its F. General table parsing cannot recover that hypothesis from F and p alone. |

For order-defined matrix rows, `table$mi(rowOrder = TRUE)` supplies an ordered key. Mark an analysis-specific unsupported quantity with `mi("unavailable", reason = ...)`. Every populated table should appear in both a reference preflight and the rendered report.

### Functions used at the ANOVA call sites

| Function | What the analysis supplies |
|---|---|
| `registerMiModel(parent, "anova", fit)` | The ordinary fitted model, once per run, including for weighted ANOVA. |
| `.anovaTableTests(anovaRows, "anova", type)` | Maps the native result blocks to term tests, corrections and residual rows in table order. |
| `termTests(model, terms, type)` | For a registered model, supply its ID and the fitted term names. For simple effects supply the ordered subset fits and the full test's `errorDf` and `errorMS`. The adapter reproduces the native term restriction for Type I, II or III. |
| `.miLeveneGroups()` and `.miRankGroups()` | The groups used by Levene’s test and the observed factor levels used by each Kruskal–Wallis test. These helpers identify what was tested. The runner combines the statistics. |

Ordinary contrasts and marginal means use the shared scalar rules. For example, `mi("coef", family = "cohenD")`, `mi("se", family = "cohenD")` and `mi("df", family = "cohenD")` bind three visible columns to a single estimate. When the native table only displays d and its interval, pass `table$mi(source = effectSizeResult, family = "cohenD")` to supply its SE and df.

### A joint test in another analysis

Annotate the ordinary row ID and F column, and the p column when displayed. Annotate numerator and denominator df when displayed. Attach one hypothesis per row just before the corresponding `setData()` or `addRows()`. A named list of hypotheses must match the single ID column in order. For compound IDs, supply the hypotheses in the same order as the native rows. Use a `NULL` list entry only for a row the form never tests, such as a residual row. When an intended test fails in one imputation, keep its declaration and supply the native missing F. That allows the pooler to explain the failure on the affected row. An untested row needs its own declaration for any displayed df that should carry into the report, as in the classical ANOVA residual row.

```r
tab$mi(tests = waldTest("full", coefficients = c("treatmentB", "treatmentC")))
tab$addRows(row)
```

For a test of `L %*% beta = null`, use `waldTest("full", L = L, null = null)`. Name the columns of L with all registered coefficient names. The default null is zero. A result object that already supplies the signed estimates can use `waldTest(estimate = q, covariance = U, df = df)`. Name the coordinates of q and both dimensions of U in matching order. The supported Wald rule uses a finite positive complete-data df that agrees across retained imputations. The analysis certifies the contrast coordinates under the common form. Supply its named L as well when the native result defines a data-dependent linear restriction. The adapter validates the inputs against the native F, then serializes the quantities needed by the shared scalar or joint rule. The registered fit stays in memory during capture.

For scalar estimate and SE columns with no displayed df, `tab$mi(df = miModel("full"))` selects the registered residual df when that was the native test's reference. A row-specific df in the source takes precedence. For statistic-only tests the statistic column identifies the method, e.g. `mi("chisq", test = "kruskal")` or `mi("F", test = "levene")`, and `table$mi(tests = testGroups(groups))` attaches one set of observed groups per row.

Run `Rscript examples/check-mi-anova.R` to exercise the public interfaces. Reference methods are documented in [mice scalar pooling](https://amices.org/mice/reference/pool.scalar.html), [mice D1](https://amices.org/mice/reference/D1.html), and [emmeans model support](https://rvlenth.github.io/emmeans/articles/models.html).

The [review record](mi-review/README.md) links the independent Opus and Sol reports, their follow-ups, and the fixes and limitations associated with each finding.
