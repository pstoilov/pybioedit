# Plan 003: Cre/FRT Site-Specific Recombination

* **Status:** `Draft`
* **Linked GitHub Issue:** _TBD (create Epic using Feature Proposal template)_
* **Target Release:** `v1.3.x` (tentative — recommended **1st** feature to refine & implement)
* **Synergizes With:** Plan `001` (recombined WT / floxed / KO alleles feed directly into Genotyping PCR) and Plan `002` (recombination as a cloning/engineering step)

---

## 1. Goal & Scope

Starting from a DNA sequence containing site-specific recombination sites (`loxP` / mutant lox variants, `FRT` / Flp variants), simulate Cre or Flp recombinase action and generate the resulting recombined sequence product(s) with accurately propagated annotations.

---

## 2. Recorded Biological Use Cases

* **Conditional Knockout (cKO) Animals:**
  * Flp-mediated excision of an `FRT`-flanked selection cassette (e.g., Neo) to produce the clean **floxed** allele.
  * Cre-mediated excision of a `loxP`-flanked ("floxed") critical exon to produce the **knockout (KO)** allele (including sequential Flp → Cre workflows).
* **STOP-Cassette Expression Systems (e.g., LSL — loxP-STOP-loxP):**
  * Cre-mediated excision of a transcriptional STOP cassette to activate downstream transgene/reporter expression.
  * **Inversion** when compatible sites are oriented head-to-head or tail-to-tail (e.g., FLEx / DIO conditional expression switches).

---

## 3. Open Design Decisions (To Be Refined Before Coding)

| # | Decision Topic | Questions to Resolve | Decision |
| :-: | :--- | :--- | :--- |
| **D1** | **Site Detection & Variants** | Auto-scan canonical 34 bp `loxP` and `FRT` motifs (plus common heterospecific/mutant variants like `lox2272`, `lox511`, `lox66`/`lox71`, `F3`, `F5`) vs. relying on existing `SequenceAnnotation` entries? Enforce heterospecific compatibility rules (e.g., `loxP × loxP` only). | _Open_ |
| **D2** | **Output Products & Topology** | For direct repeats (excision): emit both the main recombined allele and optionally the excised circular episome? For inverted repeats: emit the inverted product. How to handle >2 compatible sites in one sequence (enumerate pairwise / user-selected pair / all non-overlapping)? | _Open_ |
| **D3** | **Annotation Propagation** | How should annotations spanning or sitting inside excised/inverted regions be truncated, flipped, or dropped, and how should the retained single scar site (`loxP` / `FRT` / `lox71-66`) be annotated? | _Open_ |
| **D4** | **UI Entry Point** | Tool action under `Tools -> Recombination (Cre / Flp)...` (and Plasmid Map / Sequence Editor context) that previews detected sites, orientation arrows, and resulting products before opening them as new `SequenceRecord`(s). | _Open_ |

---

## 4. Candidate Architecture (Per ADR-001)

* **Pure-Python Engine (`src/pybioedit/models/recombination.py`):** Zero Qt imports. Built-in site motif library (orientation-aware), compatibility matrix, excision/inversion sequence & annotation transformer, and clean unit tests covering direct repeats, inverted repeats, circular vs. linear topologies, and sequential Flp → Cre alleles.
* **Qt Dialog (`src/pybioedit/ui_qt/recombination_dialog.py`):** Lightweight dialog listing detected sites, recombinase selector (Cre / Flp), product preview, and "Open Product(s) in PyBioEdit".

---

## 5. Tentative Milestones

- [ ] **M1 — Resolve Decisions D1–D4** in this plan.
- [ ] **M2 — Core Pure-Python Engine (`models/recombination.py`)** + unit tests for cKO excision, STOP-cassette excision, inversion, and heterospecific sites.
- [ ] **M3 — Qt Recombination Dialog** wired into `QtMainWindow` / `QtPlasmidMapWindow`.
- [ ] **M4 — Docs & Contract Promotion:** Update `BEHAVIOR_SPEC.md`, `USER_MANUAL.md`, `CHANGELOG.md`, and mark this plan `Implemented`.
