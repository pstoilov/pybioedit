# PyBioEdit — Feature Planning Index

> **Purpose:** Central index of pre-implementation feature specifications. You do **not** need to memorize the workflow or open decisions—open this file to see what is active, what is waiting on design decisions, and where to resume.

---

## Active & Planned Feature Specs

| Plan | Title | Status | Linked Issue | Recommended Order |
| :--- | :--- | :--- | :--- | :---: |
| [`003-cre-frt-recombination.md`](003-cre-frt-recombination.md) | Cre/FRT Site-Specific Recombination | `Draft` | _TBD_ | **1st** (produces WT/Floxed/KO alleles) |
| [`001-pcr-workflow.md`](001-pcr-workflow.md) | Virtual PCR Workflow & Gel Simulation | `Draft` | _TBD_ | **2nd** (shared amplicon/splicing/gel engine) |
| [`002-cloning-projects.md`](002-cloning-projects.md) | Cloning Project Planning, Simulation & Verification | `Draft` | _TBD_ | **3rd** (builds on PCR, digest, & trace tools) |

### Plan Status Definitions
* **`Draft`** — Initial biological requirements and open questions captured.
* **`Refining`** — Actively working through open design decisions (UI, data models, shared abstractions).
* **`Approved`** — Decisions settled and milestones scoped; ready to implement (GitHub issue labeled `status:ready`).
* **`Implemented`** — Shipped on `main`; behavioral invariants promoted to `docs/dev/BEHAVIOR_SPEC.md` and major architectural choices recorded in `docs/dev/DECISIONS.md`.

---

## Low-Overhead Planning Lifecycle (3 Steps)

1. **Explore & Record:** Open a GitHub Issue (`Feature Proposal / Epic` template) and create `docs/dev/plans/NNN-short-name.md` with biological use cases and numbered **Open Design Decisions**.
2. **Refine Before Coding:** Resolve open decisions in the plan doc (one session per feature is plenty). Keep core simulation logic pure Python in `src/pybioedit/models/` (per **ADR-001**) and design unit tests before building Qt dialogs.
3. **Ship & Archive:** Implement milestone by milestone, linking commits to the GitHub issue (`Refs #N` / `Fixes #N`). When complete, mark the plan `Implemented` and promote settled contracts into `docs/dev/BEHAVIOR_SPEC.md`.
