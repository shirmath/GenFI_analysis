# CLAUDE.md — GenFI Network Identifiability Simulations

## Workflow Instructions
1. **Always enter plan mode** before starting any non-trivial task.
2. **Use superpower skills** where relevant: `/code-review` for code changes.
3. **After every prompt**, run `/project-state`: refresh the current-state sections of the individual contributor's `CLAUDE_[name].md` in place, and append a dated entry to their `HISTORY_[name].md`. Write only non-obvious things; skip anything already in the code or git history.

## Project Context (High Level)
**Paper/Project**: Preliminary simulations investigating whether protein regulatory networks are identifiable from GenFI (Generative Fluorescent Image) data. GenFI translates one phase-contrast micrograph of a living yeast cell into many generated fluorescent channels; networks are then inferred from the spatial and temporal patterns across those channels. This repository supports the Aim 2 network-inference work of the yeast GRN NSF proposals (PI Orlando Argüello-Miranda, NC State; co-PI Kevin Lin, UW Biostatistics).
**Authors**: Shirley Mathur (simulations and analysis).
**Goal**: Under what conditions is a network recoverable from GenFI channels? Candidate failure modes to simulate: (1) the coupling between channels never co-imaged is not identified (statistical-matching / Fréchet bounds); (2) correlated generator error manufactures spurious edges; (3) trajectories that do not excite parameter directions independently make the ODE problem singular; (4) a one-frame temporal lead biases Granger-type causal estimates.

## Repository Layout
- `additional_context/` — reference papers and `summary.md` index.
- `.githooks/` — pre-commit hook blocking files of 50 MB or more.
- `simulation/` — one folder per simulation study (code, `results/` CSVs and working figures, design memo). `simulation/naive-imputation-bias/` holds the knitted writeup of the stochastic-imputation bias investigation.
- `figures/Writeup{N}_{slug}/` — paper- and writeup-facing figures, one directory per writeup, files carrying the `_claude` suffix (same layout as the PRNODE_dev repo). Currently `figures/Writeup1_naive-imputation-bias/`.

## External Locations
Folders this project depends on that live **outside** the project root — raw data, scratch space, a shared server drop, a wiki. A path is external unless it can be written relative to this file's directory without `..`.

**No per-machine filesystem path appears in this file**, because such a path is only meaningful on one person's one machine and a reader elsewhere cannot tell whose it is or where it should resolve. This file names each location and says what it is for; the path — and which machine it is on — is recorded per person in `CLAUDE_[name].md` under *External Locations (per-machine paths)*. Hostnames and URIs that are the same for everyone (`s3://`, `https://`, git remotes, a bare cluster hostname) are fine here.

| Location name | Purpose | Copy semantics |
|---|---|---|
| `WIKI_ROOT` | Project wiki for the yeast GRN NSF proposals (`wiki/`, `SCHEMA.md`): documents GenFI, the pipeline, the channel panel, and the identifiability and network-inference literature. Read-only here; it lives in its own repository. | per-person copy |
| `TRANSCRIPTS_ROOT` | Meeting and discussion transcripts for the live-cell imaging collaboration (`transcripts/`, `whiteboards/`, `OPEN_DIRECTIONS.md`, `additional_context/`). Read-only here; it lives in its own repository (`git@github.com:linnykos/transcripts_shirley-mathur.git`). | per-person copy |

Refer to these locations by name in prose, code comments, and session notes (e.g., "read the cohort file from `RAW_DATA`"). **Copy semantics matter before you write:** a write to shared storage lands in every collaborator's view immediately; a write to a per-person copy does not, and the copies drift.

To resolve a name to a real path, read the current user's `CLAUDE_[name].md`. If that person has no row for the location, ask them — do not guess, and do not reuse another collaborator's path. Even a location mounted at an identical path for everyone is still recorded per person, because it exists only for someone who has actually mounted it on that machine.

## Who Is Using This Session?
**Detect the current user** by running: `echo $USER`. This table maps each login to that person's **first-name** context file; it is the source of truth that `/brainstorm` and `/project-state` use to resolve `$USER` to the right filename (so a login like `jsmith` maps to the first name recorded here, never to the login itself).

| Username (login) | Current-state file (first name) | History archive |
|---|---|---|
| `shirley` | `CLAUDE_shirley.md` | `HISTORY_shirley.md` |

**File ownership.** Each row above names one person's files, and **only that person's session writes them.** Once `$USER` resolves to a first name, that is the only suffix you may create, edit, append to, rename, or delete — every other collaborator's `CLAUDE_[name].md`, `HISTORY_[name].md`, and `brainstorming_[name].md` is read-only. Read them for context when useful; never modify them, not even to fix a typo or add a cross-reference. This repository is shared, so an edit lands in the owner's working copy immediately and can overwrite state they wrote from their own machine. If a collaborator's file looks wrong or stale, say so instead of editing it. This master `CLAUDE.md` is the exception: it is shared and any collaborator may update it. The single override is the user, in the current turn, *directing you to write* that exact file ("add this to `CLAUDE_sarah.md`") — confirm once, then write it. Merely mentioning a collaborator, referring to their file, or being away does not qualify, and attribution does not launder the edit — a change stamped with your name and confined to two lines is still a write to a file you do not own. Record the decision here in the master `CLAUDE.md` and tell the user to contact the owner directly.

**Session startup — run this before any other work.** All four cases below are normal; none is an error to report back to the user.

1. Run `echo $USER` and look for a matching row.
2. **Row exists and the file exists** → read that person's `CLAUDE_[name].md` immediately. It holds the current project state and restores context in ~30 seconds. Do **not** read `HISTORY_[name].md` at startup; it is the append-only session log, consulted only on demand when deep history is needed.
3. **Row exists but `CLAUDE_[name].md` does not** → this is a collaborator's first session. Initialize `CLAUDE_[name].md` and `HISTORY_[name].md` from their templates via `/project-state`, then continue. Do not fall back to reading someone else's file, and do not treat the missing file as a reason to stop.
4. **No matching row** → ask the user their first name, add a row for them to the table above (this file is shared and any collaborator may update it), then initialize their files as in case 3. Never guess a first name from the login, and never write to a suffix you have not confirmed — `jsmith` could be Jordan or Jamie, and the wrong guess creates a duplicate set of files that silently splits one person's state in two.

Adding a row is a project-level change, so record it the same way as any other (`/project-state`).

## Wiki
A project wiki lives at the `WIKI_ROOT` location; resolve it through the current user's `CLAUDE_[name].md`. Available on: Shirley's laptop. Sessions elsewhere treat the wiki as unavailable. Start from `wiki/overview.md`; useful pages include `genfi-protein-panel`, `cross-channel-dependence-identifiability`, `ode-identifiability-conditions`, `ode-estimation-on-generated-traces`, `statistical-matching`, `partial-identification`, `cell-cycle-ode-models` (free ground-truth simulators), and `proposed-experiments`.

## Conventions
- New R or code files drafted by Claude carry a `_claude` suffix (`analysis_claude.R`) so a human reviews them before integrating.
- `additional_context/summary.md` is the index of reference papers; update it whenever a PDF is added (see `/context-synthesis`).

## Post-Prompt Update Instructions
After completing each user prompt, run `/project-state`. It will:
- **Refresh in place** the current-state sections of `CLAUDE_[name].md` (Project Status, Key Methodological Details, Open Questions / Next Steps).
- **Append a dated entry at the bottom** of `HISTORY_[name].md` recording new decisions, resolved/open questions, non-obvious code or LaTeX rationale, and empirical findings.

Do NOT record: things already in the LaTeX/code, git history, or reproducible from code.
