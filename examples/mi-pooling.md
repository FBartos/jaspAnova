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

The fitted response, coefficient coordinates and factor coding identify the analysis even when the main table is unavailable. A full reference also identifies the fit's row count, row indices and fixed WLS weights. Recapture older prototype outputs that lack a fit identity. Order-restricted tables also check their fitted constraints and right-hand sides. Two restriction models can have the same label and test opposite hypotheses.

Use `jaspPoolingCases(result, data$caseId)` on the reference run and every completed run to check participant identity and order. The IDs must come from the fitted rows, in the order supplied to JASP. Assign or obtain them before imputation and preserve them when reordering or subsetting a dataset. The worked example assigns each subject an integer ID before imputation and excludes that column from the imputation model. The saved result carries a fingerprint and case count. Without this attachment, the runner must guarantee that the same participants appear in the same order outside JASP.

A reference with attached IDs defines the required participants and their order. For a structural reference that deliberately omits participants, use `jaspPoolingReference(result, fullRoster = FALSE)`. This leaves the fitted-design checks in place. The completed fits must agree on their full sample and fixed weights, and on their case IDs when attached. Conflicting completed fits require a full reference. If any retained fit supplies persistent IDs, every retained fit must supply them.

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
| Descriptives | Pool the group mean and its sampling variance, use RMS for the within-group SD, and report a common N when it exists. Average the completed-data coefficients of variation. A group with an estimate but undefined SE retains its mean. |
| Order-restricted model comparison and relative weights | Log-likelihoods, penalties and GORIC/GORICA scores are descriptive averages over fitted datasets. Model weights and ratios require a separately defined MI evidence criterion. |
| Order-restricted coefficient comparisons, coefficients, marginal means, restriction matrices and informative hypothesis tests | Summarize the fitted coefficient and mean estimates descriptively. Carry the common entries of the restriction matrix in the specified row order. Boundary-dependent SEs, p-values, bootstrap intervals and informative-hypothesis tests have explicit unavailability reasons. |

The ANOVA hypotheses determine the rule. The regression-specific choice between a coefficient test and a nested likelihood-ratio test does not define an ANOVA term test. Keep `rules = list()` for this analysis. The ordinary, repeated-measures, Bayesian and ANCOVA forms remain independent of the classical ANOVA capture option. Plots, export columns and empty error placeholders are outside the table pooler.

When a factor is imputed, changing cell counts can change the restriction implicit in a Type I or II test. The report marks that term when its fitted restriction differs across imputations. A change in the groups available to Levene's test affects the Levene result. If an enabled table loses an entire required row, the shared run-selection policy applies to the structural mismatch.

## Maintainer implementation

D2 uses the untruncated statistic from mitml. With large variation between imputations the resulting F can be negative and its reported p-value is 1. Standard Tukey and Scheffé corrections use the reference formulas with pooled t statistics and row-specific df. These are approximations to simultaneous inference.

The source of the copied setup is [jaspRegression at 86c5cf7](https://github.com/FBartos/jaspRegression/tree/86c5cf76d636772ef6f5fbe6d0eb4fd2bc198765). The general capture mock is in [jaspBasePoolingMock.R](../R/jaspBasePoolingMock.R). It keeps the common regression rule implementations together for the future jaspBase port. Classical ANOVA calls its own table factory. The two ANOVA adapters translate [ordinary column roles](../R/miAnovaTables.R) and [term hypotheses](../R/miAnovaOmnibus.R) into saved declarations.

Start a table with `.anovaMiTable(options, ...)`. Put `mi("id")` on a stable row label, and declare the estimate, SE and df on the columns that supply them. For a second estimate in the same row, use a distinct `family` on its columns. Give each p or interval column its own `adjust` and the conditioning key in `by` when needed. Capture hidden columns only for inputs the ordinary calculation already has. For order-defined matrix rows, `table$mi(rowOrder = TRUE)` supplies a hidden row number. Explicitly mark an unsupported output with `mi("unavailable", reason = ...)`. Every populated output should appear in both a reference preflight and the rendered report, including when a particular procedure is unavailable.

Run `Rscript examples/check-mi-anova.R` to exercise the public interfaces. Reference methods are documented in [mice scalar pooling](https://amices.org/mice/reference/pool.scalar.html), [mice D1](https://amices.org/mice/reference/D1.html), and [emmeans model support](https://rvlenth.github.io/emmeans/articles/models.html).

The [review record](mi-review/README.md) links the independent Opus and Sol reports, their follow-ups, and the fixes and limitations associated with each finding.
