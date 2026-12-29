# PyBioEdit — Feature Planning Index

> **Purpose:** Central index of pre-implementation feature specifications. You do **not** need to memorize the workflow or open decisions—open this file to see what is active, what is waiting on design decisions, and where to resume.

---

## Active & Planned Feature Specs

| Plan | Title | Status | Linked Issue | Planned Order |
| :--- | :--- | :--- | :--- | :---: |
| [`001-pcr-workflow.md`](001-pcr-workflow.md) | Virtual PCR Workflow & Gel Simulation | `Implemented` | _TBD_ | **1st** (shipped on `main`; shared `models/pcr.py` + `models/splicing.py`) |
| [`003-cre-frt-recombination.md`](003-cre-frt-recombination.md) | Site-Specific Recombination (Cre / Flp / Dre / VCre) | `Implemented` | _TBD_ | **2nd** (shipped in `v1.3.0`; feeds WT/Floxed/KO alleles into PCR) |
| [`002-cloning-projects.md`](002-cloning-projects.md) | Cloning Project Planning, Simulation & Verification | `Draft` | _TBD_ | **3rd** (builds on PCR, digest, & trace tools) |

### Proposed / Pending Ideas (Not Yet Scoped)
* **Cross-Session Primer Library:** Persistent primer repository reusable across PCR and Cloning sessions. Needs dedicated planning for how the library is populated (e.g., from Primer3, annotations, CSV/FASTA import), stored, and shared across labs/machines.
* **Manual Cassette-Exon / Isoform Builder (Deferred):** Separate helper to synthesize annotated transcript isoforms (`join(...)`) or cDNA collections from flat standalone `exon` annotations—only initiate a GitHub issue if user feedback warrants it.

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
