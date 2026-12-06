# HISTORY_shirley.md — Shirley's Session Log

> **Append-only, ascending chronological order** (oldest at top, newest at the bottom). Add each session's dated entry to the END of this file. Never read at session startup — consulted only on demand for deep history. Current project state lives in `CLAUDE_shirley.md`.
>
> **Owned by Shirley.** Only Shirley's session appends to this file. Other collaborators may read it but must not edit or rewrite entries.

---

<!-- Append real entries below this line, newest at the bottom.
     Shape:
     ### YYYY-MM-DD (Session N — brief topic)
     - What was done
     - New decisions about methodology or approach
     - Questions raised; prefix "Resolved:" or "Open:"
     - Non-obvious rationale for code/LaTeX changes
-->

### 2026-12-03 (Session 1 — project initialization)
- Scaffolded master CLAUDE.md, .gitignore, large-file hook, additional_context/, per-person files.
- Wiki lives outside the repo, so it is the external location `WIKI_ROOT`, with the path recorded only in CLAUDE_shirley.md.

### 2026-12-03 (Session 1 — simulation 01 design)
- Drafted `simulation/01_gaussian_imputation/design_memo_claude.md`: Gaussian (X,Y,Z), sources (X,Y), (X,Z), X-only; question is whether linear imputation recovers Corr(Y,Z).
- Derived: rho_yz = rho_xy*rho_xz + delta*sqrt((1-rho_xy^2)(1-rho_xz^2)), delta = partial corr given X, unidentified; identified interval is the product +/- sqrt term. Deterministic imputation gives corr = +/-1; stochastic imputation gives the product (unbiased only at delta = 0).
- Open: eight numbered questions in the memo (estimand, deterministic vs stochastic, R vs Python, etc.), awaiting Shirley's answers.
- Removed the email from CLAUDE_shirley.md before the first push because the remote will be shared with a collaborator.

### 2026-12-03 (Session 1 — memo round 2)
- Resolved: estimand is marginal Corr(Y,Z); both deterministic and stochastic imputation are reported; language is R.
- Ran `demo_theory_check_claude.R`: closed forms confirmed (det = 1, stoch and product = rho_xy*rho_xz, bias = -delta*w, delta-method variance of the product matches).
- Memo rewritten self-contained as round 2 with a Settled / Open split.

### 2026-12-03 (Session 1 — simulation 01 trailblaze)
- Built generator, methods, sweep engine, driver, CSV aggregator and report in `simulation/01_gaussian_imputation/` (R). Trailblaze: 23 levels x 20 replicates plus a null at each level, 13 s, 0 failures; metric audit 57/57 passed.
- Fresh-context review found no number-changing bug; six small issues fixed (seed-range guard, multi_impute spec, realized tolerance 0.004, NA-safe coverage, null-row labels, RMSE vs bias wording in memo).
- Finding: det_impute is +/-1 even under the signal-free null; a larger n3 only reduces stoch_impute Monte Carlo noise, never the identification bias (memo's "n3 does nothing" was too strong).
- Deviation from protocol: 20 replicates instead of ~2 since the run costs seconds; seed stride widened to 1e4 before any draw to leave room for 1000 replicates.
- Open: Shirley's written review of the trailblazing report; pandoc for knitting comes from Quarto's bundled copy (RSTUDIO_PANDOC=/Applications/quarto/bin/tools/aarch64).

### 2026-12-03 (Session 1 — refocus on the stochastic-imputation bias figure)
- Decision: the study's message is narrower than the method comparison. Only stochastic imputation is run, replicated, with the naive sample correlation of imputed (Y, Z); the figure shows bias growing linearly in |delta|. Other methods stay in the code and trailblaze report but are no longer the headline.
- `run_bias_claude.R`: rho in {0.5, 0.7, 0.9} (equal rho_xy = rho_xz), delta -0.8..0.8 by 0.2, 1000 replicates, n1 = n2 = 500, n3 = 1000, 24 s. Mean bias matches -delta*(1 - rho^2) within 0.0015 at every level (script stops if any gap exceeds 4 MC SE + 0.003). Seeds are 1e4*level + rep, separate from the sweep scheme.
- Observed: the mean naive estimate is flat in delta (about rho^2); truth rises with delta, so the two cross only at delta = 0. At rho = 0.7, bias is +0.41 at delta = -0.8 and -0.41 at +0.8. Larger rho shrinks the slope (w = 1 - rho^2), so bias shrinks as X predicts Y and Z better.
- Pitfall: ggplot `label_parsed` garbles strip labels like "rho[xy] = rho[xz] = 0.5"; use plain text labels.

### 2026-12-03 (Session 1 — memo rewrite)
- Memo rewritten as round 3 around the focused stochastic-imputation bias study; multi-method sweep demoted to background. Open items now include adding the identified-interval band to the figure and the noise-scale/shared-noise knobs.

### 2026-12-03 (Session 1 — boxplot grid, round 2)
- New layout per Shirley: columns (rho_xy, rho_xz) pairs, rows fixed true rho_yz in {0.2,...,0.8}, one boxplot of the 1000 naive estimates per panel (`run_bias_r2_claude.R`, `fig_boxplots_r2.png`). The design is indexed by true rho_yz, with delta = (rho_yz - rho_xy*rho_xz)/w; cells outside the identified interval (|delta| >= 1) are infeasible and drawn blank, so the grid has 16 of 20 panels. Round 1 outputs kept beside it.
- Check: simulated mean bias vs rho_xy*rho_xz - rho_yz within 0.0015 in all 16 panels.

### 2026-12-03 (Session 1 — boxplot grid trimmed)
- Shirley dropped the rho = 0.9 columns (X nearly determines both channels, so the interval is narrow and the case is uninformative). Grid is now 3 pairs x 4 true rho_yz = 12 panels, all feasible; the r2 outputs were overwritten (levels renumbered, so seeds for the kept panels differ from the 5-column run). Max bias-vs-theory gap 0.0014.

### 2026-12-03 (Session 1 — 5-column grid restored, writeup started)
- Shirley reverted to the original 5-column grid (rho = 0.9 pairs back; 16 feasible panels) and asked for a separate writeup, `simulation/naive-imputation-bias/`. The r2 outputs were regenerated with the original seeds.
- Correction: the memo had said the bias-vs-theory gap was 0.0015 for this grid, but that number came from round 1 and I had not seen the r2 line; the real max is 0.0029 (about 2 MC SE, at (0.9, 0.3), rho_yz = 0.4).
- Writeup: `simulation/naive-imputation-bias/naive_imputation_bias_claude.Rmd` (+ knitted `.html`) reads the r1/r2 bias CSVs and figures from `01_gaussian_imputation/results/` instead of duplicating code; all prose numbers are inline from the CSVs. Chose this over moving the scripts so the existing relative paths and seeds stay intact.

### 2026-12-03 (Session 1 — figures folder)
- Created repo-root `figures/Writeup1_naive-imputation-bias/` following PRNODE_dev's `figures/Writeup{N}_{slug}/` convention (`_claude` suffix, png + pdf). Writeup number 1 is unpadded to match PRNODE_dev (Writeup10, Writeup11 sit beside Writeup1); no `csv/` mirror yet because the CSVs stay in `simulation/01_gaussian_imputation/results/`.
- The 3-column (rho = 0.3, 0.5, 0.7) grid is reproduced exactly (same seeds as the earlier run; max gap 0.00142 both times) by `GAUSSIMP_COLS=3`, which writes `_r2_3col` outputs and leaves the 5-column `_r2` files untouched.

### 2026-12-03 (Session 1 — deterministic and MI + Rubin added to the writeup)
- Added `.method_mi_rubin` (proper MI: posterior redraw of each regression, then noise; pooled on the Fisher-z scale; within variance is the naive 1/(n3 - 3)) and `run_methods_r3_claude.R` (same grid and seeds as r2; stoch column checked to equal r2 exactly).
- Findings: deterministic is exactly 1 in every replicate (bias 1 - rho_yz); MI's pooled estimate matches one stochastic draw (avg RMSE 0.26 both), and its 95% interval covers the true rho_yz in 23.2% of replicates averaged over panels (0.95-ish only where truth is near rho_xy*rho_xz, 0 in many panels) but covers rho_xy*rho_xz in 99.98%, avg width 0.18. Rubin's within variance measures uncertainty about the product, not about the truth.
- I left the existing `multi_impute` (fixed fits, no variance) untouched; `mi_rubin` is the proper version. Untested claim avoided in the writeup: how interval width scales with n3 or m.

### 2026-12-03 (Session 1 — MI + Rubin removed)
- Shirley judged multiple imputation with Rubin's rules redundant for this study; removed `.method_mi_rubin` (func_methods_claude.R restored to the committed version), its outputs, the figure and the writeup section. `run_methods_r3_claude.R` now compares deterministic and stochastic only (stoch column still equals r2 exactly). The MI finding is kept only here: its pooled estimate matched one stochastic draw (avg RMSE 0.26 both), and its naive-within-variance Rubin interval covered the true rho_yz in 23.2% of replicates but rho_xy*rho_xz in 99.98%; revive if the interval question comes back.

### 2026-12-06 (Session 1 — TRANSCRIPTS_ROOT external location)
- Declared `TRANSCRIPTS_ROOT` in the master `CLAUDE.md` (purpose + repo remote, no path) and recorded Shirley's laptop path in `CLAUDE_shirley.md`. Copy semantics set to "per-person copy" and read-only here, matching `WIKI_ROOT`; the repo is Kevin's (`linnykos/transcripts_shirley-mathur`), so Shirley's clone can lag his.

### 2026-12-06 (Session 1 — GenFI pipeline figure)
- Made `figures/Writeup2_genfi-pipeline/` (script `genfi_pipeline_claude.py`, png + pdf) for slide 2 of the Aim 3 exam talk: experiments-by-proteins table (phase contrast X ticked in every row, one protein per row), then one generator per protein X -> generated channel, then a network with a dashed never-co-imaged pair. Source was `whiteboards/2026-12-04_01.jpg` and the 12-04 notes, read from `origin/main` of `TRANSCRIPTS_ROOT` via `git fetch` (clone not fast-forwarded: it was behind by the 12-04 commit, so the whiteboard was not on disk).
- Illustrative choices, not from the board: 5 experiments, 4 proteins, which edges the network has, and which pair is dashed. Matplotlib is not installed system-wide; rendered from a scratch venv.

### 2026-12-06 (Session 1 — two pipeline figures from the iPad sketch)
- `figures/Writeup2_genfi-pipeline/genfi_pipelines_claude.py` makes `fig_pipeline1_training_claude` (table -> one model per protein, phase contrast -> generated image) and `fig_pipeline2_inference_claude` (phase-contrast movie -> 40 pre-trained models -> generated image strips -> time series). Cell images and time series are procedural placeholders, not real data or GenFI output; swap in real micrographs before the figure is used as evidence. Table in fig 1 is condensed (Exp. 1, 2, 40) from the earlier table figure.

### 2026-12-06 (Session 1 — real cell images in the pipeline figures)
- Replaced the procedural cell stand-ins with crops of panel b of `additional_context/taylor_paper_figure.jpg` (MBoC, doi:10.1091/mbc.E25-01-0009): phase row for the phase-contrast images, LiCHI row as Protein 1, Whi5-mScarlet-I row as Protein 2. Frame boundaries come from the time-label separators in the 1750-px image (4 of 20 were interpolated, so crops are approximate); fig 1 uses frame 3 (-10.0 h), fig 2 uses frames 1, 2, 3 and 20 (8.0 h).
- Only two fluorescent channels exist in panel b, so Protein 40 is drawn as empty dashed frames rather than fabricated. The time-series curves in fig 2 are still invented placeholders. Both figures carry a credit line citing the paper; check the journal's reuse terms before the exam slides/publication.

### 2026-12-06 (Session 1 — paper images dropped, schematic ovals instead)
- Shirley asked to ignore the MBoC images: the pipeline figures now use schematic shaded ovals (grey phase contrast with dark edge and white halo; green, orange and blue ovals on black for Proteins 1, 2, 40). The paper crops, credit lines and Pillow dependency were removed from `genfi_pipelines_claude.py`; the time-series curves remain invented placeholders. `taylor_paper_figure.jpg` is untracked and unused.

### 2026-12-06 (Session 1 — phase frames from Shirley's sketch, splotchy protein images)
- Phase-contrast frames are now the three squares cut from Shirley's screenshot (stored as `figures/Writeup2_genfi-pipeline/cell_culture_phase_input.png`: 2 cells, 4 cells, ~20 cells), zoomed to a shared 150-px window; fig 2 shows them as t1, t2, ..., tT, fig 1 uses the 4-cell frame. Protein images keep the same culture shape (outlines filled with `binary_fill_holes`) with random Gaussian splotches of varying intensity, one colour per protein, seeded per (protein, frame), so they are schematic and not tied to individual cells (overlapping cells in the late frame cannot be separated). Needs Pillow and SciPy besides matplotlib; time-series curves remain invented placeholders.

### 2026-12-06 (Session 1 — figure 2 layout)
- Fig 2 relabelled "Phase-contrast images" (was "movie"), got a time axis under the generated-image stack, and the time series moved to a 4th column stacked row-for-row with the image strips (arrow from each strip to its curve). Curves remain invented placeholders.
