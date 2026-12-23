# Plan 001: Virtual PCR Workflow & Gel Simulation

* **Status:** `Draft`
* **Linked GitHub Issue:** _TBD (create Epic using Feature Proposal template)_
* **Target Release:** `v1.3.x` (tentative)
* **Depends On / Synergizes With:** `models/gel.py`, `ui_qt/gel_canvas.py`, `tools/primer3_tool.py`, and Plan `003` (Cre/FRT alleles as real genotyping fixtures)

---

## 1. Goal & Scope

Extend PyBioEdit beyond Primer3 primer design into an end-to-end **in-silico PCR simulator** that predicts amplicon sequences and renders expected **virtual agarose gel images** across common bench workflows.

---

## 2. Recorded Biological Use Cases

### 2.1 Simple PCR
* **Inputs:** 1 template sequence + 1 primer pair (forward & reverse).
* **Expected Output:** Predicted amplicon(s) with binding coordinates, strand, length, sequence, and a virtual gel lane alongside a selectable DNA ladder.

### 2.2 Nested PCR
* **Inputs:** 1 template sequence + outer primer set (Round 1) + inner primer set (Round 2).
* **Expected Output:** Two-stage simulation where Round 1 amplicon(s) serve as the template pool for Round 2; optional side-by-side virtual gel lanes comparing outer vs. inner products.

### 2.3 Genotyping PCR
* **Inputs:** Two or more template alleles (e.g., WT, floxed, KO) + a primer set containing two or more primers (e.g., 3-primer multiplex assay).
* **Expected Output:** Multi-lane virtual gel where each lane represents a defined **sample** containing a specific combination of templates (e.g., WT/WT, WT/Mut, Mut/Mut, no-template control), displaying diagnostic band patterns per genotype.

### 2.4 Overlap Extension (SOE) PCR
* **Inputs:** Two or more templates sharing partial terminal/internal sequence overlap + one flanking primer set.
* **Expected Output:** Detects homologous overlap between templates, assembles the fused intermediate, simulates amplification with the flanking primers, and outputs both the fused product sequence and expected gel band.

### 2.5 Discontinuous Exon / Spliced PCR on Annotated Genomic DNA
* **Inputs:** Genomic DNA template with annotated exon/transcript features + primers landing within exons.
* **Expected Output:**
  * **Genomic DNA (gDNA) template mode:** Amplifies across intervening introns, yielding the unspliced genomic fragment.
  * **RNA / cDNA template mode:** Amplifies spliced exon-joined product(s).
  * **Alternative splicing:** When alternatively spliced exon annotations exist, predicts **two or more alternatively spliced isoforms** and displays all expected spliced product bands on the virtual gel.

---

## 3. Open Design Decisions (To Be Refined Before Coding)

| # | Decision Topic | Questions to Resolve | Decision |
| :-: | :--- | :--- | :--- |
| **D1** | **Workflow Selection UI** | Single unified "Virtual PCR" window with mode selector/tabs vs. separate menu actions vs. a guided wizard? | _Open_ |
| **D2** | **Template & Primer Input** | How are templates and primers fed in? (Open alignment/sequence windows, existing `SequenceAnnotation` primer features, FASTA/clipboard paste, and/or a reusable primer list?) | _Open_ |
| **D3** | **Genotyping "Samples" UI** | How should users define sample lanes combining different templates? (e.g., Sample Matrix checkboxes: rows = allele templates, columns = sample lanes, plus WT/Het/Hom presets.) | _Open_ |
| **D4** | **Shared Abstractions** | Which primitives should be shared across all 5 modes (and with Plan `002` Cloning)? Candidate core: primer binding search (3'-anchor rules, mismatches, circular wrap-around), `PcrAmplicon` model, exon/isoform splicing helper, and multi-lane `GelLane` adapter for `QtGelCanvas`. | _Open_ |

---

## 4. Candidate Architecture (Per ADR-001)

* **Pure-Python Engine (`src/pybioedit/models/pcr.py`):** Zero Qt imports. Primer binding search, amplicon prediction, nested chaining, overlap assembly, exon splicing/isoform enumeration, and conversion to `GelLane` objects compatible with `models/gel.py`.
* **Qt UI (`src/pybioedit/ui_qt/pcr_window.py`):** Dedicated window reusing `QtGelCanvas` (`gel_canvas.py`) for virtual gel rendering and SVG/PNG export, with one-click export of predicted amplicons to a new `SequenceRecord`.

---

## 5. Tentative Milestones

- [ ] **M1 — Resolve Decisions D1–D4** and finalize data-model signatures in this plan.
- [ ] **M2 — Core Pure-Python PCR Engine (`models/pcr.py`)** + unit tests for Simple, Nested, Genotyping, Overlap, and Spliced/Alternative-Exon PCR.
- [ ] **M3 — Virtual PCR Window & Multi-Lane Gel Integration** reusing `QtGelCanvas`.
- [ ] **M4 — Docs & Contract Promotion:** Update `BEHAVIOR_SPEC.md`, `USER_MANUAL.md`, `CHANGELOG.md`, and mark this plan `Implemented`.
