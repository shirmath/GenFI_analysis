# Simulation 01 — Gaussian toy: can imputation recover Corr(Y, Z)?

Status: design memo, round 2 (draft by Claude, for Shirley's review). Theory demo done; trailblazing code not yet written.

## 1. What the figure has to show

**Setting.** `(X, Y, Z)` is jointly Gaussian. Three data sources are available:

| Source | Observed | Size | GenFI analogue |
|---|---|---|---|
| S1 | `(X, Y)` | `n1` | experiment co-imaging phase contrast with channel Y |
| S2 | `(X, Z)` | `n2` | experiment co-imaging phase contrast with channel Z |
| S3 | `X` only | `n3` | new phase-contrast images to be "generated" |

Linear models `Y ~ X` (fit on S1) and `Z ~ X` (fit on S2) are used to impute `Y` and `Z` in S3. The question is whether `Corr(Y, Z)` can then be recovered from the S3 data (`X` plus imputed `Y`, `Z`).

**Expected answer, derived below: no, except in the special case where `Y` and `Z` are conditionally independent given `X`.** The claim the study should support is a picture of *what imputation recovers* (the part of `Corr(Y, Z)` mediated by `X`), *what it cannot* (the conditional part), and *how large the unrecoverable part can be* (the identified interval). It is the Gaussian, closed-form version of the wiki's `cross-channel-dependence-identifiability` and `statistical-matching` pages, and the simplest place to see why a GenFI panel's inter-channel dependence is set by the generator rather than the biology.

**Analytic result (to be checked by the simulation, not assumed).** Standardize so each variable has mean 0, variance 1. Write `ρxy, ρxz, ρyz` for the correlations and

`δ = ρ_{yz·x} = (ρyz − ρxy·ρxz) / sqrt((1 − ρxy²)(1 − ρxz²))`

for the partial correlation of `Y` and `Z` given `X`. Then

- `Y | X ~ N(ρxy·X, 1 − ρxy²)` and `Z | X ~ N(ρxz·X, 1 − ρxz²)`: both regressions are identified from S1 and S2.
- `ρyz = ρxy·ρxz + δ·sqrt((1 − ρxy²)(1 − ρxz²))`. S1, S2, S3 identify `ρxy` and `ρxz` but contain no information about `δ`, because `Y` and `Z` are never observed together.
- **Identified set**: `δ ∈ [−1, 1]` is the only constraint (positive semi-definiteness of the 3×3 correlation matrix), so `ρyz ∈ [ρxy·ρxz − w, ρxy·ρxz + w]` with `w = sqrt((1 − ρxy²)(1 − ρxz²))`. The width `2w` shrinks only as `|ρxy|` or `|ρxz|` approaches 1.
- **Deterministic imputation** (`Ŷ = ρ̂xy·X`, `Ẑ = ρ̂xz·X`): in S3 the imputed values are exact linear functions of `X`, so the sample `Corr(Ŷ, Ẑ) = sign(ρ̂xy·ρ̂xz) = ±1` whatever the truth. It is inconsistent for every `ρyz` except ±1.
- **Stochastic imputation** (add independent residual draws): `Corr(Ỹ, Z̃) → ρxy·ρxz`, the conditional-independence value. This is the correct answer iff `δ = 0` and has bias `δ·w` otherwise.
- **Covariance route** (`ρ̂xy·ρ̂xz` computed directly) is the same quantity as stochastic imputation, without the imputation noise. Large-`n3` imputation therefore adds nothing over the product; the X-only source S3 carries no information about `ρyz`.
- **Sampling variability** of the product (delta method, S1 and S2 independent): `Var(ρ̂xy·ρ̂xz) ≈ ρxz²(1 − ρxy²)²/n1 + ρxy²(1 − ρxz²)²/n2`. This is the confidence-interval half; the identified interval is the non-shrinking half (cf. wiki `identification-vs-confidence-intervals`).

## 2. The generative model

1. Draw the true correlation matrix from three knobs `(ρxy, ρxz, δ)`, with `ρyz` derived from the formula above. All variances 1, means 0 (see Q3 on non-standardized scales).
2. Draw `(X, Y, Z) ~ N(0, Σ)` independently for each source: `n1` rows kept as `(X, Y)`, `n2` rows as `(X, Z)`, `n3` rows as `X`. Sources are independent samples.
3. Optional ceiling source S4, `(Y, Z)` observed jointly with `X`, `n4` rows. Used only for the oracle benchmark.

Knobs and defaults:

| Knob | Role | Default |
|---|---|---|
| `ρxy`, `ρxz` | how well X predicts each channel | 0.7, 0.7 |
| `δ` | partial correlation of Y, Z given X (the unidentified quantity) | swept |
| `n1 = n2` | S1, S2 size | 500 |
| `n3` | X-only size | 1000 |
| `n4` | oracle source size | 500 |

## 3. Axis sections

**Axis A: `δ`** (primary). Ladder `{−0.8, −0.4, 0, 0.4, 0.8}` at `ρxy = ρxz = 0.7`. Regimes: `δ = 0` is the one case where imputation is valid; `|δ|` large pushes `ρyz` towards the edges of the identified interval. Headline curve: bias of `ρ̂yz` against `δ`, with the identified interval drawn.

**Axis B: predictor strength** `ρxy = ρxz = ρ` (primary). Ladder `{0.3, 0.5, 0.7, 0.9, 0.99}` at fixed `δ ∈ {0, 0.5}`. Regime: as `ρ → 1` the interval collapses and imputation becomes nearly right even with `δ ≠ 0`. This is the "phase contrast predicts everything" regime, the situation the wiki calls the narrow Fréchet bound. Include unequal `(ρxy, ρxz)` at least once (`(0.9, 0.3)`).

**Axis C: sample sizes** `n1 = n2 ∈ {50, 200, 1000}`, `n3 ∈ {n1, 10·n1}`. Purpose: show that more X-only data and more rows in S1 and S2 shrink the confidence interval but not the identification bias, and that `n3` does nothing.

The estimand is the marginal population correlation `ρyz = Corr(Y, Z)`; `δ` is a design knob that explains the bias, not something estimated.

## 4. Calibration

None needed: `ρxy`, `ρxz`, `δ` set the covariance matrix exactly. A validity condition is `|ρxy|, |ρxz| < 1`; for `ρ = 0.99` use `0.99`, not 1.

## 5. Methods, matched fairly

All methods see S1, S2, S3 only, with identical `X`, identical splits, and no knowledge of `δ`.

| Tag | Estimator of `ρyz` |
|---|---|
| `det_impute` | fit OLS on S1, S2; deterministic imputation in S3; sample correlation of `(Ŷ, Ẑ)` |
| `stoch_impute` | as above plus residual draws using each regression's estimated residual sd, drawn independently for Y and Z; sample correlation |
| `product` | `ρ̂xy·ρ̂xz` with `ρ̂xy` from S1 and `ρ̂xz` from S2 (closed form, no imputation) |
| `multi_impute` | `m = 20` stochastic imputations with the regression fits held fixed; point estimate is the mean of the per-imputation correlations (no variance is computed, and the imputations are improper because the regression parameters are not redrawn) |
| `sens_δ` | `ρ̂xy·ρ̂xz + δ₀·ŵ` for a user-supplied `δ₀` (a sensitivity analysis, not an estimator); reported with `δ₀ ∈ {−1, 0, 1}` to give the identified interval |
| `oracle_S4` | sample correlation of `(Y, Z)` in S4 (the ceiling that co-imaging would give) |

Headline metric: **bias** of the marginal-correlation estimate `ρ̂yz` against the true `ρyz`, over replicates, reported separately for deterministic and stochastic imputation (`det_impute`, `stoch_impute`) with `product` as the closed-form reference. Secondary: RMSE; coverage of the true `ρyz` by (i) the nominal 95% interval for `product` and (ii) the `sens_δ` interval from `δ₀ = ±1`; and the width of the identified interval. Computed over replicates at each level. For correlations, estimates are on the correlation scale (no Fisher-z transform) so that bias reads directly; Fisher-z is used only for the interval of `product` (Q5).

Invariances: bias on the correlation scale is invariant to rescaling `X`, `Y`, `Z` but not to a sign flip of `Y`; the estimators are invariant to affine rescaling.

## 6. Sanity checks before trusting a curve

1. **Realized versus target**: the correlation matrix of a very large draw (`n = 10^6`) matches the target within 0.004 at every level (the sampling error of one such draw is about 0.001).
2. **δ = 0 null for bias**: at `δ = 0`, `stoch_impute`, `product` and `multi_impute` should be unbiased up to sampling error. Failure here means a code bug, not a finding.
3. **Oracle ceiling**: `oracle_S4` is unbiased at every level; it separates the missing-pair problem from any estimation problem.
4. **Theory match**: the simulated mean of `det_impute` is ±1; the simulated variance of `product` matches the delta-method formula.
5. **Metric audit (planted failures)**: (a) `det_impute` (a degenerate fit that fakes perfect correlation); (b) `stoch_impute` with the *same* noise draw used for Y and Z (a shared seed, the GenFI "shared random-number artifact"); (c) imputation of Y and Z using the regression fitted on the *wrong* source. The headline metrics (bias; the audit ranks by RMSE, which agrees at `δ = 0`) must rank `product` / `stoch_impute` above (a) and (b) at `δ = 0`, and `oracle_S4` above all of them at every `δ`.

## 7. Code plan, rounds, outputs

Language: R (`.Rmd` reports knitted to `.html`). Files (names provisional; code files drafted by Claude carry `_claude`):

- `generate_claude.R`: covariance construction and sampler.
- `methods_claude.R`: the six estimators above.
- `sweep_claude.R`: axis ladders, replicate loop, seed scheme derived from `(axis, level, replicate)`, progress file.
- `run_trailblaze_claude.R`: thin driver.
- `report_trailblaze_claude.Rmd` knitted to `.html`.

Rounds: trailblazing with 2 replicates per level (seconds), then the full run with 1000 replicates per level (estimated minutes on a laptop given the closed forms). Large outputs, if any appear, go under an external output root, not the repo (none expected: the whole study is tiny). Per-round suffixes `_r1`, `_r2`.

Vocabulary: **recovered part** = `ρxy·ρxz`; **conditional part** = `δ·w`; **identified interval** = recovered part ± `w`; **imputation bias** = estimator minus `ρyz`. Run tags are the method tags in section 5.

## 8. Settled and open

### Settled

1. **Estimand**: the marginal `Corr(Y, Z)`.
2. **Imputation type**: both deterministic and stochastic are run and reported side by side; the contrast is a result (deterministic gives ±1, stochastic gives the product).
3. **Language**: R.
4. **Theory** (evidence: `demo_theory_check_claude.R`, `demo_theory_check.csv`; 2000 replicates, `n1 = n2 = 500`, `n3 = 1000`, 9 `(ρ, δ)` combinations): mean `det_impute` is exactly 1 in every cell; mean `stoch_impute` and mean `product` equal `ρxy·ρxz` within 0.001, regardless of `δ`; the bias of `stoch_impute` against truth is `−δ·w` (for example +0.726 at `ρ = 0.3, δ = −0.8`); the simulated variance of `product` matches the delta-method formula to the printed precision.

### Open (with the trigger that would revisit)

1. **Standardized or general means and variances.** Plan: standardized for the sweep, one non-standardized run as a code check. Revisit if the code check disagrees.
2. **Covariate shift in S3.** Assumed none. Revisit once the three axes are read; a shifted S3 is the GenFI analogue of new conditions.
3. **Interval for `product`.** Plan: nonparametric bootstrap over S1 and S2, with the delta-method as the check. Revisit if coverage at small `n` is poor.
4. **Extensions** (more than two imputed channels, non-Gaussian or nonlinear `Y | X`, a hidden state shared by Y and Z, a learned generator, the pair-co-imaging design problem). Deferred until the three axes are read.
5. **Prior on `δ`** (shrinkage towards 0) versus the interval alone. Round 1 uses the interval only.
