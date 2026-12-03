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
