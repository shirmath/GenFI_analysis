# CLAUDE_shirley.md — Shirley's Context

> **Current state only.** Every narrative section below is updated *in place* each session — overwrite, don't append. The External Locations table is keyed by (location, machine): replace the matching row when a path changes, add a row only for a new pair, and delete rows that no longer exist. The append-only dated log lives in `HISTORY_shirley.md`.
>
> **Owned by Shirley.** Only Shirley's session writes this file and `HISTORY_shirley.md`. Other collaborators may read it for context but must not edit it.

## About Shirley
- Role in project: runs the preliminary identifiability simulations
- Background: UW (Kevin Lin's group context); see wiki for the project

## External Locations (per-machine paths)
Resolves the location names declared in the master `CLAUDE.md` → *External Locations* to real paths **on Shirley's machines**. One row per (location, machine) pair — the same location often has different paths on a laptop and on a server, and both are worth recording.

| Location name | Machine | Path | Notes |
|---|---|---|---|
| `WIKI_ROOT` | personal laptop (macOS) | `/Users/shirley/Documents/UW/Research/LiveCell_Imaging/wiki_nsf-biomath-yeast-grn` | read-only reference; own git repo |
| `TRANSCRIPTS_ROOT` | personal laptop (macOS) | `/Users/shirley/Documents/UW/Research/LiveCell_Imaging/transcripts_shirley-mathur` | read-only reference; own git repo |

Name the machine specifically enough that another collaborator can tell whether it is reachable to them: "personal laptop", "lab desktop", "shared server `<hostname>`", "cluster `<name>`". Cloud-synced folders vary by *account* as well as machine, so the path is not reusable even by someone on the same machine.

**A missing row means unknown; only an explicit *(not present)* row means known-absent.** Record the absent case when a location genuinely does not exist on a machine you work on — otherwise every future session there asks the same dead-end question.

Keep this table to (locations × machines) rows and one clause per note. When a path moves, overwrite the row — the superseded path and the reason go in `HISTORY_shirley.md`, not here. Paths in this table are Shirley's and are not portable to other collaborators, who record their own in their own `CLAUDE_shirley.md`.

## Project Status (as of 2026-12-06)
Simulation 01 (Gaussian toy: imputing Y and Z from X-only data) has a round-2 design memo, working R code and a trailblazing report (`report_trailblaze_claude.html`) in `simulation/01_gaussian_imputation/`. Trailblaze results confirm the closed forms. Headline deliverable is now the focused stochastic-imputation bias figure (`run_bias_claude.R`, 1000 replicates, results in `results/bias_*_r1.csv` and `fig_*_r1.png`); the multi-method trailblaze report is background. The focused study has its own writeup in `simulation/naive-imputation-bias/` (reads the CSVs and figures from `01_gaussian_imputation/results/`; the 3-column boxplot grid for it is in `figures/Writeup1_naive-imputation-bias/`, made by `GAUSSIMP_COLS=3 Rscript run_bias_r2_claude.R`; headline figure is the 5-column boxplot grid `fig_boxplots_r2.png`; round 3, `run_methods_r3_claude.R`, adds the deterministic route (MI + Rubin was tried and dropped), figure also in `figures/Writeup1_naive-imputation-bias/`). `figures/Writeup2_genfi-pipeline/` holds the pipeline cartoon (table, generators, network) for the Aim 3 exam slide 2.

## Key Methodological Details
- Estimand is marginal Corr(Y,Z); imputation recovers only rho_xy*rho_xz, and the partial correlation of Y,Z given X is unidentified.
- Both deterministic and stochastic imputation are reported; code is R.
- Seed scheme: base(axis) + 1e4*level + rep; null +5000; diagnostics +8000; replicates capped at 2999.
- To knit: `RSTUDIO_PANDOC=/Applications/quarto/bin/tools/aarch64 Rscript -e 'rmarkdown::render(...)'`.
- Keep the email out of per-person files: the repo remote is shared.

## Open Questions / Next Steps
1. Review the bias figures; decide whether the memo is rewritten around this focused design (it still describes the multi-method sweep) and whether a full multi-method run is still wanted.
2. Open memo items: non-standardized check, covariate shift, extensions.
