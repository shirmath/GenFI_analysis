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

Name the machine specifically enough that another collaborator can tell whether it is reachable to them: "personal laptop", "lab desktop", "shared server `<hostname>`", "cluster `<name>`". Cloud-synced folders vary by *account* as well as machine, so the path is not reusable even by someone on the same machine.

**A missing row means unknown; only an explicit *(not present)* row means known-absent.** Record the absent case when a location genuinely does not exist on a machine you work on — otherwise every future session there asks the same dead-end question.

Keep this table to (locations × machines) rows and one clause per note. When a path moves, overwrite the row — the superseded path and the reason go in `HISTORY_shirley.md`, not here. Paths in this table are Shirley's and are not portable to other collaborators, who record their own in their own `CLAUDE_shirley.md`.

## Project Status (as of 2026-12-03)
Project initialized; no simulations written yet.

## Key Methodological Details
None yet.

## Open Questions / Next Steps
1. Decide first simulation target (see wiki `proposed-experiments` and `cross-channel-dependence-identifiability`).
2. Choose language/tooling and add a code layout to the master `CLAUDE.md`.
