# Simulation 01 — Gaussian toy: the naive correlation of imputed (Y, Z) is biased, and the bias grows with the partial correlation

Status: design memo, round 3 (draft by Claude, for Shirley's review). The focused study has run in two layouts (`run_bias_claude.R`, bias against δ; `run_bias_r2_claude.R`, boxplot grid indexed by true ρyz); the earlier multi-method sweep is background, not the headline.

## 1. What the figure has to show

**Setting.** `(X, Y, Z)` is jointly Gaussian. Three data sources:

| Source | Observed | Size | GenFI analogue |
|---|---|---|---|
| S1 | `(X, Y)` | `n1` | experiment co-imaging phase contrast with channel Y |
| S2 | `(X, Z)` | `n2` | experiment co-imaging phase contrast with channel Z |
| S3 | `X` only | `n3` | new phase-contrast images to be "generated" |

Linear models `Y ~ X` (fit on S1) and `Z ~ X` (fit on S2) are used to impute `Y` and `Z` in S3 with **stochastic imputation** (independent residual draws). The naive estimate of `Corr(Y, Z)` is the sample correlation of the imputed pair in S3.

**Claim the figure supports.** The naive estimate does not target `Corr(Y, Z)`. Over replicates it converges to `ρxy·ρxz` whatever the truth is, so its bias is `−δ·w`: zero only when `Y` and `Z` are conditionally independent given `X` (`δ = 0`), and growing linearly in `|δ|`. It is the Gaussian, closed-form version of the wiki's `cross-channel-dependence-identifiability` and `statistical-matching` pages.

**Analytic result.** Standardize each variable to mean 0, variance 1. With correlations `ρxy, ρxz, ρyz`, let

`δ = ρ_{yz·x} = (ρyz − ρxy·ρxz) / sqrt((1 − ρxy²)(1 − ρxz²))`

be the partial correlation of `Y` and `Z` given `X`, and `w = sqrt((1 − ρxy²)(1 − ρxz²))`. Then

- `Y | X ~ N(ρxy·X, 1 − ρxy²)` and `Z | X ~ N(ρxz·X, 1 − ρxz²)`: both regressions are identified.
- `ρyz = ρxy·ρxz + δ·w`. No source contains `Y` and `Z` together, so `δ` is unidentified; the identified set is `ρxy·ρxz ± w`.
- **Stochastic imputation:** `Corr(Ỹ, Z̃) → ρxy·ρxz`, so **bias = −δ·w**. With `ρxy = ρxz = ρ`, `w = 1 − ρ²`.
- Deterministic imputation gives `±1` (imputed values are exact functions of `X`); it is covered in the trailblaze report and is not part of this study.

## 2. The generative model

1. Draw the correlation matrix from `(ρxy, ρxz, δ)`, with `ρyz` derived. Means 0, variances 1.
2. Draw `(X, Y, Z) ~ N(0, Σ)` independently for each source: `n1` rows kept as `(X, Y)`, `n2` as `(X, Z)`, `n3` as `X`.

| Knob | Role | Value |
|---|---|---|
| `ρxy = ρxz = ρ` | how well X predicts each channel | 0.5, 0.7, 0.9 (headline 0.7) |
| `δ` | partial correlation of Y, Z given X | −0.8 to 0.8 by 0.2 |
| `n1 = n2` | S1, S2 size | 500 |
| `n3` | X-only size | 1000 |

27 settings, 1000 replicates each. Unequal `(ρxy, ρxz)` is covered in the trailblaze sweep only.

## 3. The estimator and the quantities drawn

One estimator: `stoch_impute` (`.method_stoch_impute` in `func_methods_claude.R`), fit by closed-form simple regression with the `n − 2` residual sd. Per setting the study reports:

- **mean estimate** and the central 95% of the replicate estimates (it should be flat in `δ`, near `ρ²`);
- **truth** `ρyz` (rising in `δ`);
- **mean bias** with its Monte Carlo interval, against the theory line `−δ(1 − ρ²)`;
- RMSE.

Bias is on the correlation scale. Estimates are invariant to affine rescaling of `X, Y, Z`.

## 4. Sanity checks

1. **Theory match (built into the script):** the simulated mean bias is within 4 Monte Carlo standard errors plus 0.003 of `−δ·w` at every setting; the script stops otherwise. A failure is a code bug, not a finding.
2. **`δ = 0`:** bias is zero up to Monte Carlo error (the plug-in `ρ̂` adds only sampling noise).
3. The generator's realized correlations were checked at `n = 10^6` in the trailblaze round (max error 0.0017), and `demo_theory_check_claude.R` confirmed the closed forms.

## 5. Results

**Round 2 (headline figure, `fig_boxplots_r2.png`).** One boxplot of the 1000 naive estimates per panel; columns are `(ρxy, ρxz) ∈ {(0.3,0.3), (0.5,0.5), (0.7,0.7), (0.9,0.9), (0.9,0.3)}`, rows are true `ρyz ∈ {0.2, 0.4, 0.6, 0.8}`, with `δ` derived from `ρyz`. A solid line marks the truth and a dotted line marks `ρxy·ρxz`. Cells whose `ρyz` lies outside the identified interval are infeasible and left blank (all `(0.9, 0.9)` cells below 0.62, and `(0.9, 0.3)` at 0.8), leaving 16 of 20 panels. A 3-column version without the `ρ = 0.9` pairs was tried and reverted; the 5-column grid is the kept one.

- The boxes sit on the dotted line in every column and do not move across rows; the truth line moves, so the gap is the bias `ρxy·ρxz − ρyz`.
- Bias is zero only where the truth line meets the dotted line (for example `(0.9, 0.9)` at `ρyz = 0.8`, bias +0.01) and is as large as −0.71 at `(0.3, 0.3)`, `ρyz = 0.8`.
- Max gap between simulated and theoretical bias: 0.0029 (about 2 Monte Carlo standard errors, at `(0.9, 0.3)`, `ρyz = 0.4`).
- Seeds are `10000·level + replicate`; outputs `bias_replicates_r2.csv`, `bias_summary_r2.csv`.
- **Round 3** (`run_methods_r3_claude.R`, same grid and seeds) adds deterministic imputation next to the single stochastic draw: deterministic is exactly 1 in every replicate (bias `1 − ρyz`). Multiple imputation with Rubin's rules was tried and dropped as redundant for this study (its pooled estimate matched the single draw). Outputs `methods_replicates_r3.csv`, `methods_summary_r3.csv`, `fig_methods_r3.png`; the stochastic column reproduces round 2 exactly.
- The investigation has its own writeup: `simulation/naive-imputation-bias/`.

**Round 1 (`fig_bias_vs_delta_r1.png`).** Bias against `δ` at equal `ρ`: `∓0.41` at `δ = ±0.8` for `ρ = 0.7`, `∓0.60` for `ρ = 0.5`, about `∓0.15` for `ρ = 0.9`; larger `ρ` shrinks the slope because `w` shrinks. Outputs `bias_replicates_r1.csv`, `bias_summary_r1.csv`, `fig_estimate_vs_truth_r1.png`.

## 6. Code and background

- `func_generate_claude.R`, `func_methods_claude.R`: generator and estimators (shared with the sweep).
- `run_bias_claude.R` (round 1, indexed by δ) and `run_bias_r2_claude.R` (round 2, indexed by true ρyz): the focused study, about 20 s each on a laptop.
- The multi-method sweep (`func_sweep_claude.R`, `run_trailblaze_claude.R`, `make_csvs_claude.R`, `report_trailblaze_claude.Rmd`) compares `det_impute`, `stoch_impute`, `product`, `multi_impute`, the identified interval, an oracle source and planted failures. It stays as background; its findings (deterministic imputation is `±1` even under the null; larger `n3` only reduces Monte Carlo noise) are in the report.

Vocabulary: **recovered part** = `ρxy·ρxz`; **conditional part** = `δ·w`; **identified interval** = recovered part ± `w`; **naive bias** = estimate minus `ρyz`.

## 7. Settled and open

### Settled

1. **Estimand:** the marginal `Corr(Y, Z)`.
2. **Message:** the figure is about stochastic imputation only; other methods are not compared here.
3. **Language:** R.
4. **Theory** (evidence: `bias_summary_r1.csv`): the simulated bias equals `−δ(1 − ρ²)` within 0.0015 across 27 settings.

### Open (with the trigger that would revisit)

1. **Add the identified interval to the bias figure** (the `±w` band around the flat estimate). Revisit when the figure goes in a writeup.
2. **Non-standardized means and variances.** Revisit if a reviewer asks; the estimators are affine-invariant, so no change is expected.
3. **Covariate shift between S3 and S1/S2.** Assumed none; the wiki's GenFI page makes population shift a small worry, concept shift under new conditions remains. Revisit as an axis if shift becomes the question.
4. **Extensions:** more than two imputed channels, non-Gaussian or nonlinear `Y | X`, a hidden state shared by Y and Z, a learned generator, a co-imaged oracle source for PPI-style combination. Revisit after the figure is read.
5. **Noise-scale and shared-noise knobs** (whether the real generator under-disperses or shares noise across channels). Revisit once the lab's sampler behavior is known (wiki M5/M6).
