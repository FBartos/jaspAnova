# Opus review: classical ANOVA MI table pooling (a575c82 vs 6701a62f)

I found no P1 issues, three P2 and seven P3. None of the pooled numbers I checked was wrong: every independent check matched. With capture turned off, the output is identical to the baseline commit in every analysis I tested, with one exception that is an improvement (P3-1).

The report is also saved at `cache/mi-review/round1/probes-opus/report.md`. I made no tracked changes (`git status --short` is empty). I did not read `sol.md`.

**Scope.** I reviewed `git diff 6701a62f..a575c82`, following `Anova()` and `Anova.qml` through `AncovaInternal`, every shared table factory, the ANOVA adapters (`R/miAnovaTables.R`, `R/miAnovaOmnibus.R`), the mock (`R/jaspBasePoolingMock.R`) and the pooling runner in `inst/examples/`. The generic rules file `inst/examples/jaspPoolingRules.R` matches jaspRegression 86c5cf7 except for line endings (`diff --strip-trailing-cr` returned 0). So the parts that needed review are the ANOVA rules, the runner hooks and the adapters.

## P1
None.

## P2

### P2-1. Pooled tables lose every native footnote, including the ones that say which correction was applied
- **User impact:**
  - The pooled post hoc mean-difference CIs are still Tukey (or Scheffé, Bonferroni or Šidák) simultaneous intervals.
  - Cohen's d CIs are still Bonferroni-adjusted over choose(k,2), and marginal-mean CIs are still Bonferroni- or Šidák-adjusted.
  - The pooled tables no longer say so, and the overtitle still reads "95% CI for Mean Difference".
  - Also lost: "Results are averaged over the levels of: B", the Kruskal–Wallis and Dunn caveat ("Tests are conducted separately for each factor…"), the rank-biserial definition, and the VS-MPR definition (the column header keeps its `*`).
  - A reader can take adjusted intervals for pointwise ones.
- **Evidence:**
  - Every ANOVA table sets `perFitFootnotes = TRUE` (`R/miAnovaTables.R:7`), and the renderer then clears all of that table's footnotes (`inst/examples/renderPooledJasp.R:199-201`).
  - The notes that disappear are added at `R/ancova.R:576`, `R/ancova.R:986-995`, `R/commonAnovaFreq.R:295-300`, `R/ancova.R:1796-1797` and `R/ancova.R:1959-1961`.
  - Probe p2: the native run shows the "family of 3 estimates … Tukey … Bonferroni" note, "averaged over the levels of: B" and "Bonferroni CI adjustment". The pooled tables show only the Monte Carlo warning.
- **Smallest fix:** in `.jaspPoolingPlaceholders`, keep a table-level footnote (one not attached to a cell) when its text is identical in every retained run. Alternatively, have `.miAnovaScalarRecipe` add a note for each adjusted column.

### P2-2. A structural mismatch in one table stops pooling of every table, even with `on_failure = "drop"`
- **User impact:**
  - Additive model with an imputed factor, where one completed dataset leaves an A×B cell empty: with Levene's test on, nothing can be pooled. With Levene off, the same runs pool normally.
  - WLS weights that differ across imputations also abort everything, with the unhelpful message "Different estimands … for omnibus".
  - This contradicts `examples/mi-pooling.md:15`, which says incompatible runs are dropped and "A broken declaration affects its table".
- **Evidence:**
  - Every omnibus recipe compares a fixed signature across runs (`identity = .miOmnibusSignature`, `R/miAnovaOmnibus.R:18`).
  - The signatures include the occupied Levene cells (`R/ancova.R:1446-1451`) and the fit weights (`R/miAnovaOmnibus.R:82`). The Levene recipe also adds df1 and df2 (`R/miAnovaOmnibus.R:57`).
  - A mismatch is a plain `stop()` (`inst/examples/jaspPoolingInputs.R:241-243`), re-raised at `:143-146`, so it can be neither dropped nor confined to the table.
  - Probe p3, scenario B: Levene df1 is 4, 5, 5 across the runs, and both failure modes fail on `leveneOmnibus`.
  - Probe p16: the same runs with `homogeneityTests = FALSE` pool the ANOVA and marginal-means tables.
  - Probe p3, scenario C (different weights): both modes fail on `omnibus`.
- **Smallest fix:** pass the signature as a rule input and compare it inside `pool()`, as `anovaSigned` already does for `basis`. That gives a per-cell reason instead of a global stop. Also say explicitly in the error that WLS weights must be the same in every imputation.

### P2-3. The unit tests cover only operand construction and the order-restriction/descriptives tables
- **User impact:** a regression in any of these would still pass CI:
  - D1/Rubin term tests and the Welch, Levene and Kruskal–Wallis D2 tests.
  - Post hoc multiplicity, including the conditional families.
  - Marginal-mean adjustments, contrasts and Cohen's d.
  - The Games–Howell, Dunnett and Dunn tables, and the bootstrap tables.
  - Capture-off parity, and drop/failure behaviour.
- **Evidence:** `tests/testthat/test-mi-anova-omnibus.R` and `tests/testthat/test-mi-ordinal-pooling.R` are the only MI tests. The broad assertions are in `examples/check-mi-anova.R`, which `.Rbuildignore:6` (`^examples$`) excludes and the unit-test workflow never runs.
- **Smallest fix:** add `tests/testthat/test-mi-anova-pooling.R` with an m = 3 version of those assertions, guarded by `skip_if_not_installed(c("mice","mitml"))`. Include one independent mice/mitml reference per rule family, plus the P2-2 and P3-1 cases.

## P3

- **P3-1. Unrelated behaviour change in a shared helper.**
  - `.anovaAddSignificanceSigns` now skips NA p-values (`R/commonAnovaFreq.R:412-417`). This also changes RM ANOVA (`R/anovarepeatedmeasures.R:910`).
  - Probe p9: an empty-cell design with A:B post hoc tests and significance flags ended in `fatalError` at baseline and now completes.
  - The change is beneficial, but it is not in NEWS and has no test. Fix: add a NEWS "Fixed" entry and a regression test, or split it into its own PR.
- **P3-2. Lockfile scope.**
  - `renv.lock` bumps jaspBase from 0.20.5 to 0.20.6 (SHA b46b729 → 1484fa4).
  - It adds development- and example-only packages: jaspTools, jaspSyntax, mice, mitml, plus dependencies such as readr, vroom, haven, glmnet and ordinal.
  - The commit also adds `renv/activate.R` (1334 lines).
  - If the module bundle is built from `renv.lock`, these packages ship with JASP. I did not verify whether the bump is needed or how the bundle pipeline uses the lock.
- **P3-3. Tukey and Scheffé use each comparison's own pooled df.**
  - `inst/examples/jaspAnovaScalarRules.R:136-145` uses each row's Barnard–Rubin df, but these reference distributions assume one common df. That makes it an approximation, and `examples/mi-pooling.md:26` does not say so.
  - The mapping itself is right: on a completed dataset the declared number of means, Scheffé rank and Tukey CI reproduce native emmeans (largest difference 1.2e-9, probe p5).
- **P3-4. The Kruskal–Wallis "Statistic" column now holds the D2 F, not χ².**
  - `R/miAnovaOmnibus.R:4` maps `chisq` to `F`, and the "df" column shows only the numerator df.
  - A note explains this, but the column's meaning changes for anyone who skips the note. Fix: report df1·F on the χ² scale, or retitle the column.
- **P3-5. Type I/II tests with empty cells come out unavailable, though the native tests exist.**
  - Probe p7 (Type II, one empty cell): all three terms read "not fully estimable".
  - Cause: the hypothesis matrix is built over all coefficients, including the aliased one, while the covariance comes from `summary.lm()`, which drops it (`R/miAnovaOmnibus.R:93-101` and `:110-124`). `coef.aov` hides the NA, so the guard at `:110` never fires.
  - The failure is safe, and it is not documented. Fix: restrict to the non-aliased columns, or document the exclusion.
- **P3-6. Dead and over-broad mock code.**
  - `R/jaspBasePoolingMock.R:57-65` overrides `createJaspTable` for the whole package, although no caller ever passes `parent`.
  - The regression-only plans (`:308-374`, `:419-489`, `:573-786`) can never run, because `.anovaMiTable` always takes the ANOVA path (`:99-100`).
  - The mock relies on the internal `jaspBase:::jaspTableR` (`:69`).
- **P3-7. The significance-flag option is ignored in the pooled report.** Per-imputation stars are cleared, which is right, but they are not recomputed from the pooled adjusted p-values.

## What I verified
All commands ran from the repository root as `JASP_MI_USE_INSTALLED=true "$JASP_RSCRIPT" cache/mi-review/round1/probes-opus/<script> [arg]`. `setup.R` installs this checkout into `probes-opus/lib`.

| Claim | Script | Result |
|---|---|---|
| Capture-off parity with the baseline: ANOVA (full two-way options, Type I with WLS, Type II, one-way Welch/Brown with a custom contrast, bootstrap), RM ANOVA and Bayesian ANOVA | `p4-parity.R baseline/current/compare` | all identical |
| ANCOVA, order restrictions (analytic and bootstrap, restriktor 0.6-30) and MANOVA parity | `p11-…`, `p14-…`, `p15-… baseline/current/compare` | identical |
| Type III D1 and Rubin term tests, and the simple-effect tests, match `mitml::testConstraints(df.com = 87)` and `mice::pool.scalar` | `p7-df-emptycell.R` | exact (A: F 4.706992, df2 27.92596; B: F 7.434518, df 64.39246) |
| One-way D1 matches `mice::D1`; Welch D2 matches `mitml:::.D2` applied to df·F | `p1-oneway-corrections.R` | exact |
| Dunnett estimates and t, and contrast Cohen's d with its CI, match independent Rubin pooling. Native contrast p-values are unadjusted, so declaring the family with `adjust = "none"` is correct | `p6-contrasts-dunnett.R` | exact |
| Tukey, Scheffé and CI declarations match native emmeans for the main-effect table and both conditional tables | `p5-emptycell-adjust.R` | ≤ 1.2e-9 |
| Imputed factor: Type III pools; Type I/II main effects are unavailable with a reason; per-cell N is unavailable when it differs | `p3-imputed-factor.R` | as documented |
| Welch-only and Brown-only configurations pool; hidden `.mi*` fields stay out of the table schema | `p10-…`, `p8-…` | OK |
| Shipped MI tests | `p12-testthat.R`, `p12b-testthat.R` | omnibus 54/54 pass; ordinal 219/219 pass with restriktor 0.6-30 |
| Public check script | `examples/check-mi-anova.R`, with `R_LIBS` putting the restriction library first | exit 0, "The classical ANOVA pooling checks passed." |

By reading the code, I also confirmed these are correct:
- The Type I and Type II hypothesis construction.
- The way the native-F check makes per-imputation errors fail safely.
- Holm/BH falling back to Bonferroni for CIs.
- The Cohen's d family mirroring the native code.
- The bootstrap estimates being captured before they are overwritten.
- `miPooling` invalidating the whole ANOVA container, so no stale hidden data survive.

## Not verified
- JASP Desktop rendering.
- Independent numbers for the Levene and Kruskal–Wallis D2 tests (they use the same mitml kernel), Games–Howell, the Dunn descriptive columns and the bootstrap-table parametric columns.
- Type I/II pooled values against an independently built hypothesis; they rely on the native-F check.
- Whether the jaspBase bump is needed.
- The probes ran on emmeans 2.0.1 and restriktor 0.6-30, while the lock pins 2.0.3 and 0.6-50.

**Environment note for whoever reruns this.** With the library order in the brief (renv library first), restriktor 0.3.500 shadows 0.6-30. The order-restriction comparison then fails in both baseline and port ("object of type 'closure' is not subsettable"), and the ordinal test fails 14 expectations. Put the restriction library first.

## Suggestions (not defects)
- **Type I/II with an imputed factor:** offer a clearly labelled D2 on df1·F, or pool against the reference run's hypothesis.
- **Dunnett simultaneous inference:** use a multivariate t built from the pooled covariance of the control contrasts.
- **Dunn:** pool on the z scale with Rubin's rules (infinite complete-data df), then apply Bonferroni/Holm.
- **Games–Howell:** use the Welch df as each imputation's complete-data df.
- **Letter display:** derive it from the pooled Tukey decisions.
- **GORIC weights:** run GORICA on the pooled estimates and total covariance.
- **Bootstrap columns:** use impute-then-bootstrap (Schomaker & Heumann, 2018).
- **D2 caution:** in probe p1 the Welch F values were 1.38, 1.12, 2.40 and 0.26 across imputations, yet the pooled D2 F was 0.36. Consider showing the completed-data range next to D2 results.
