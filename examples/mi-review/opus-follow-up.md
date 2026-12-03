# Round-2 review: classical ANOVA MI fixes since a575c82

**Reviewed SHA:** `8617376f0a4e636182f2b6128e103275b36099b4` on `codex/mi-table-pooling`. I reviewed the diff `a575c82..8617376`, which covers commits `f3e8570` and `8617376`. A copy of this report is in `cache/mi-review/round2/probes-opus/report.md`.

**Verdict.** The fixes close every consequential round-1 finding except test coverage. The new routine tests pass locally, but the required CI jobs skip almost all of them (P2-A below). There are no P1 defects. I found four new P3 issues; the remaining scientific limitations are listed separately.

With capture off, all nine analyses I compared give output identical to the `6701a62` baseline. I made no tracked edits: `git status --short` is empty, and every probe is in the git-ignored `cache/mi-review/round2/probes-opus/`.

## Closure of the round-1 consequential findings

| Round-1 finding | Status | Evidence |
|---|---|---|
| Sol P1: finite-df D1 with few imputations | **Closed** | `inst/examples/jaspPoolingRules.R:171-180` keeps F and the numerator df. It marks the denominator df, p and VS-MPR unavailable, with a reason, when q(m−1) ≤ 4 or the denominator df is non-finite or ≤ 0. `anovaSigned` sets `allowMissing` (`inst/examples/jaspAnovaOmnibusRules.R:20`) so those NAs survive, and VS-MPR handles NA (`:40`). `examples/check-mi-anova.R:43-49` asserts this for m = 2 and 3, and it passed. P3-1 covers a remaining gap. |
| Brief item 1: rank-deficient fits and the drop/error policy | **Consistent** | The registry now reads `fit[["coefficients"]]`, which keeps the aliased NA entries (`R/jaspBasePoolingMock.R:37`), and stops the analysis at `:46-49`. Behaviour in a public run with an empty cell (`identity.log`):<br>• capture on: `validationError` saying "Each coefficient needs a finite estimate…";<br>• capture off: completes;<br>• `on_failure = "error"`: stops and names imputation 3;<br>• `"drop"`: keeps runs 1–2 and records `analysis` plus the reason for run 3;<br>• as a reference: rejected with "Invalid pooling reference…".<br>This matches `examples/mi-pooling.md:21`. |
| Opus P2-1 / Sol P3-2: dropped table notes and diagnostic labels | **Closed** | The notes are back: averaging (`R/ancova.R:1002-1004`), uncorrected means (`:1237-1238`, `:1342-1344`), Kruskal–Wallis and Dunn (`:1815-1817`, `:1898`), contrast rescaling (`R/commonAnovaFreq.R:217-219`), the VS-MPR definition (`R/miAnovaTables.R:50-51`) and CI adjustments (`R/miAnovaTables.R:94-105`). Tables with hidden estimates now label their diagnostic quantity (`inst/examples/renderPooledJasp.R:377-378`). |
| Opus P2-2 / Sol P2-3: global stop on structural, Levene or weight mismatches | **Closed** | The Levene and rank groupings are now rule inputs (`R/miAnovaOmnibus.R:53-61`), so a change makes only that cell undefined (`inst/examples/jaspAnovaOmnibusRules.R:55-68`). A sample or weight mismatch against a full reference is a droppable `fit_identity` failure (`inst/examples/jaspPoolingInputs.R:98-99`, `:180-190`). The tests are `tests/testthat/test-mi-anova-identity.R:25-140` and cover both failure modes, the smaller-reference stop, and a Levene or Kruskal–Wallis grouping change with the run kept. |
| Opus P2-3: test coverage | **Partly closed** | New test files `tests/testthat/test-mi-anova-{identity,pooling,posthoc,scalar}.R`. See P2-A and P3-3. |
| Sol P2-1: opposite restrictions under the same label | **Closed** | `.aorRestrictionSignature` hashes the coefficient names, levels, contrasts, constraint matrix, right-hand sides and equality count (`R/commonOrdinalRestrictions.R:138-145`). It is computed whenever capture is on (`:26-31`, `:444-449`), and the comparison, coefficient, marginal-means, informative-hypothesis and matrix tables carry it. A mismatch gives a table-local "Different pooling declarations" (`inst/examples/jaspPoolingInputs.R:272-275`). `tests/testthat/test-mi-ordinal-pooling.R:114-137` hides the restriction matrix, expects the affected tables to fail, and expects descriptives to pool. |
| Sol P2-2: a table-local declaration failure let different outcomes pool | **Closed** | Every ANOVA table now carries `.miFitIdentity` (`R/jaspBasePoolingMock.R:75-79`). The pooler reads it even when that table's declaration fails (`inst/examples/jaspPoolingInputs.R:366-370`) and checks that the tables of one run agree (`:394-396`). |
| Sol P2-4 / Opus P3-5: aliased coefficients | **Closed by narrowing (deliberate)** | Rank-deficient fits are rejected, as in the registry row above. Pooling in the estimable subspace is the recorded extension. |
| Sol P2-5: Tukey with two means at low df | **Closed** | With two means, the pooled t p-value and t interval are used (`inst/examples/jaspAnovaScalarRules.R:63`, `:70`). Test: `tests/testthat/test-mi-anova-scalar.R:4-14`. |
| Sol P2-6: delimiters inside level labels | **Closed** | Labels are now built from the emmeans contrast grid (`R/ancova.R:1010-1025`), and `tests/testthat/test-mi-anova-posthoc.R` tests them. P3-4 is a cosmetic leftover. |
| Opus P3-1, P3-4, P3-7; Sol P3-1, P3-3 | **Closed** | Significance flags skip NA p-values, with a NEWS entry and a test (`tests/testthat/test-mi-anova-pooling.R:174`). The rank statistic column is headed "F (D2)" (`inst/examples/renderPooledJasp.R:167-172`). Pooled p-values get stars (`:301-308`, `R/miAnovaTables.R:55-56`). `mi-setup.R` warns about restriktor 0.3-500. `examples/mi-pooling.md:44`, the legend and the table notes now say that the D2 statistic is untruncated and that Tukey and Scheffé inference is approximate. |
| Opus P3-2: lockfile scope | **Closed** | `git diff 6701a62..HEAD -- renv.lock` is empty. The example-only pins are in `inst/examples/mi-dependencies.json`. See P3-5. |

## New defects

### P1
None.

### P2-A. The required CI jobs skip almost all MI pooling tests without failing
- **Cause, introduced by `8617376`:**
  - `8617376` moved mice and mitml from `renv.lock` into the example overlay; `grep -c '"Package": "mitml"' renv.lock` returns 0.
  - The pooling runner needs mitml: it calls `getFromNamespace(".D1"/".D2", "mitml")` (`inst/examples/jaspPoolingRules.R:195`, `inst/examples/jaspAnovaOmnibusRules.R:74`).
  - The required jasp-actions v1 jobs use `packages: [lockfile]` on all three operating systems. They install with `setup-renv`, which runs `renv::restore()` and does not install Suggests.
  - Only the Ubuntu "latest" job installs Suggests, and it has `continue-on-error: true`.
  - The locked testthat 3.3.2 turns a missing-package error into a skip, so nothing fails.
- **Evidence:** `no-mitml.log` reran the five pooling test files with the provisioned library minus mice and mitml:
  - Skipped: all of identity (3/3), posthoc (1/1) and ordinal (1/1), plus 3 of 4 pooling tests. Only the scalar tests ran.
  - About 43 expectations were recorded, against 408 with mitml installed.
  - CI therefore stays green while the D1/D2, identity, restriction, label and family checks never run.
- **Smallest fix:** vendor the two short mitml kernels (`.D1` and `.D2`) into the runner, which also removes the dependence on mitml internals. Keep only the mice-based reference checks behind `skip_if_not_installed()`. The alternative is to have the required CI job install Suggests, at some cost to keeping the release lock clean.

### P3
- **P3-1. Finite-df D1 accepts a denominator df between 0 and 4 when t = q(m−1) > 4.**
  - `inst/examples/jaspPoolingRules.R:173` rejects only v ≤ 0.
  - In Reiter's formula v = 4 + 1/z, a value v ≤ 4 means z ≤ 0. The moment matching then has no solution, because an F distribution with v ≤ 4 has no finite variance.
  - `d1-domain.log`, with q = 2, m = 4, complete-data df 6 and r = 0.5: c2 = −2.33 and v = 2.87, which is accepted (p = .478). With complete-data df 10, 20 and 87, v is 4.08, 6.05 and 11.38.
  - mitml and mice give the same numbers. It needs a small complete-data df and large between-imputation variance.
  - Fix: treat v ≤ 4 as unusable through the existing path at `:173-180`, or document it.
- **P3-2. A full reference cannot drop a run that has extra cases.**
  - `inst/examples/jaspPoolingInputs.R:185` skips the sample check whenever the reference has fewer cases than the run.
  - `larger-run.log`, with a reference of n = 30 and one run of n = 33: both failure modes stop at `:134-146` with "…Supply a full reference…", although a full reference was supplied.
  - A run with fewer cases is dropped correctly.
  - This is narrow, since completed datasets normally have the same n.
- **P3-3. Several fixes have no routine test.**
  - Checked only in `examples/check-mi-anova.R`, which is build-ignored and never run in CI: the small-m D1 guard (`:43-49`), pooled stars and the CI adjustment notes (`:136-146`).
  - Not tested anywhere: the "F (D2)" heading, the diagnostic quantity label, the VS-MPR note, a public drop of a rank-deficient run, and the bootstrap jackknife fix.
  - I confirmed the jackknife fix directly: with fewer bootstrap samples than cases, passing arguments through `boot`'s `...` fails BCa with "argument "shift" is missing", while the closure gives an interval (`boot-callback.R`).
- **P3-4. Inconsistent parentheses in post hoc labels.**
  - `R/ancova.R:1018` wraps labels that match emmeans' `parens` pattern, except those that contain " - ".
  - One column can therefore show "(Lab+west)" next to "Lab - north". The test pins this (`tests/testthat/test-mi-anova-posthoc.R:84-85`).
  - This is cosmetic. Ordinary labels match the baseline exactly.
- **P3-5. `renv/activate.R` is tracked although `.gitignore:56` ignores `/renv`.**
  - Only the example setup uses it (`inst/examples/mi-setup.R:7`).
  - The example overlay also raises jaspBase from 0.20.5 to 0.20.6, and all verification ran on 0.20.6.
  - The jaspBase compare `b46b729…1484fa4` contains 7 commits: legend decoding, `runWrappedAnalysis`, translations and CI. None of them touches the table API.

## Remaining scientific limitations (documented, not defects)
- **Rank-deficient designs.** With capture on, an empty cell makes the whole run fail. If an imputed factor empties a cell in some imputations, those imputations are dropped. A cell that is empty by design blocks pooling entirely. Estimable-subspace pooling is deferred.
- **Few imputations for multi-df D1 terms.** A reference distribution needs q(m−1) > 4. That means m ≥ 4 for a 2-df term and m ≥ 3 for a 3- or 4-df term.
- **Approximations.**
  - Tukey and Scheffé use each row's own df.
  - D2 is a large-sample approximation and its F is untruncated.
  - With a smaller reference, conflicting samples or weights stop pooling instead of dropping runs.
- **Still unavailable:**
  - Dunnett and Games–Howell simultaneous inference.
  - Dunn z and p.
  - Bootstrap SE, bias and BCa intervals.
  - Letter grouping.
  - GORIC weights and informative hypothesis tests.
- **Dependency:** pooling uses the internal kernels `mitml:::.D1` and `.D2`.

## Commands and results
All commands ran from the module root; probe scripts are in `cache/mi-review/round2/probes-opus/`. The runtime was R 4.5.2 with jaspBase 0.20.6, restriktor 0.6-50, emmeans 2.0.3, mitml 0.4-5, mice 3.19.0 and jaspTools 0.21.0. `RT` below means `JASP_MI_USE_INSTALLED=true R_LIBS=<brief restore-library>`.

| Command | Result |
|---|---|
| `git diff --stat a575c82..HEAD`, per-path diffs, `git diff 6701a62..HEAD -- renv.lock DESCRIPTION`, `git status --short` | Static review; tree clean |
| `$RT "$JASP_RSCRIPT" …/units.R` | All MI tests pass, none skipped: identity 77, omnibus 56, pooling 53, posthoc 36, scalar 5, ordinal 237 expectations |
| `$RT "$JASP_RSCRIPT" examples/check-mi-anova.R` | exit 0, "The classical ANOVA pooling checks passed." |
| `R_LIBS=<restore> "$JASP_RSCRIPT" …/parity.R baseline\|current\|compare`, with the baseline taken from `git archive 6701a62` | full, type1w, type2, oneway, boot, restricted, ancova, rm, banova: all identical |
| `$RT "$JASP_RSCRIPT" …/identity.R` | Row names do not change the sample hash; a mice `long` split pools; rank-deficient handling as in the closure table |
| `"$JASP_RSCRIPT" …/d1-domain.R` | v = 2.87 accepted (P3-1) |
| `$RT "$JASP_RSCRIPT" …/larger-run.R` | Run with extra cases: both modes stop. Run with fewer cases: dropped (P3-2) |
| `R_LIBS` unset, `R_LIBS_USER` and `R_LIBS_SITE` pointing nowhere, `"$JASP_RSCRIPT" …/no-mitml.R` | Skips as in P2-A |
| `"$JASP_RSCRIPT" …/boot-callback.R` | Argument passing through `...` fails BCa; the closure works |
| `gh api` reads of jasp-actions `unittests.yml@v1` and `setup-r-test-env/action.yml@master`, and of the jaspBase compare | CI dependency setup and the jaspBase delta |

**Not verified:**
- Desktop rendering.
- The module running on jaspBase 0.20.5, the version `renv.lock` pins.
- A real GitHub CI run; I only emulated it locally.
- A fresh restore of the example overlay; I did not rerun the parent's log.
- Calibration of the approximations by simulation.
