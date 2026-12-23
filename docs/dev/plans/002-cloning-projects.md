# Plan 002: Cloning Project Planning, Simulation & Verification

* **Status:** `Draft`
* **Linked GitHub Issue:** _TBD (create Epic using Feature Proposal template)_
* **Target Release:** `v1.4.x` (tentative)
* **Depends On / Synergizes With:** `models/restriction.py`, `models/pcr.py` (Plan `001`), `models/recombination.py` (Plan `003`), `tools/contig_assembler.py`, `variant_caller.py`, and `ui_qt/trace_window.py`

---

## 1. Goal & Scope

Provide a structured workflow for **planning, simulating, tracking, and verifying molecular cloning projects** from initial parent constructs through final sequence-verified clones.

---

## 2. Supported Cloning Chemistries

1. **Restriction Enzyme Cloning** — Digest + ligation (sticky/blunt ends, directional vs. non-directional, end-filling/blunting, dephosphorylation).
2. **Gibson Assembly** — Homology-overlap multi-fragment assembly (circular and linear products) with overlap length / Tm checks.
3. **In-Fusion Cloning** — Homology-driven seamless cloning with In-Fusion primer tail / overlap conventions.
4. **Gateway Cloning** — Site-specific `att` recombination (`BP`: `attB × attP → attL + attR`; `LR`: `attL × attR → attB + attP`).
5. **Golden Gate Assembly** — Type IIS restriction enzymes (e.g., BsaI, BsmBI, BbsI), overhang compatibility/fidelity validation, scarless multi-part assembly, and internal-site conflict warnings.
6. **Recombineering** — Homologous recombination using homology arms into BACs, plasmids, or chromosomal loci (including selection cassette insertion/replacement).

---

## 3. Required Consistency & Verification Checks

### 3.1 Design-Time Reading-Frame Continuity Check
* Whenever coding sequences / reading frames are joined or modified during cloning design, automatically check **reading-frame continuity across junctions**.
* **Intron-aware validation:** Continuity checks must span **intervening introns** (respecting exon boundaries and splice phases 0, 1, 2) so frame shifts introduced before or after spliced exons are caught at design time—not only contiguous CDS fusions.

### 3.2 Post-Cloning Sequencing Verification
* Align post-cloning sequencing reads (Sanger `.ab1`/`.abi`/`.scf` chromatograms or FASTA/contig sequences) against the designed target construct.
* Highlight confirmation coverage across every cloning junction, flag SNPs, indels, frame shifts, and uncovered regions, and link directly to trace peak inspection (`QtChromatogramWindow`) when discrepancies appear.

---

## 4. Open Design Decisions (To Be Refined Before Coding)

| # | Decision Topic | Questions to Resolve | Decision |
| :-: | :--- | :--- | :--- |
| **D1** | **Workflow Entry Points** | How does a user start or resume a cloning project? (Menu action -> Cloning Project workspace, right-click from Plasmid Map / Sequence Editor, or both?) | _Open_ |
| **D2** | **Project Persistence Format** | Dedicated project bundle (e.g., `.pbeproj` JSON/ZIP storing parent sequences, steps, primers, expected construct, and verification traces) vs. folder-based manifest referencing GenBank/SnapGene files? | _Open_ |
| **D3** | **Shared Abstractions Across Methods** | Define a unified `Fragment` / `Junction` / `AssemblyStep` / `CloningProject` model so all 6 methods share junction preview, reading-frame checking, annotation propagation, and trace verification—varying only by their end-compatibility / assembly strategy. | _Open_ |
| **D4** | **Intron-Aware Frame Model** | How should exon/CDS phase annotations be represented and validated across GenBank/SnapGene `join(...)` features? | _Open_ |

---

## 5. Tentative Milestones

- [ ] **M1 — Resolve Decisions D1–D4** and finalize shared `CloningProject` & `AssemblyStrategy` interfaces.
- [ ] **M2 — Core Pure-Python Assembly Engine (`models/cloning.py`)** + intron-aware reading-frame checker + unit tests.
- [ ] **M3 — Strategy Implementations:** Phase A (Restriction, Gibson, In-Fusion), Phase B (Golden Gate, Gateway, Recombineering).
- [ ] **M4 — Post-Cloning Trace/Sequence Verification Engine** integrating `trace_io.py`, `contig_assembler.py`, and `variant_caller.py`.
- [ ] **M5 — Cloning Project UI** + Docs & Contract Promotion (`BEHAVIOR_SPEC.md`, `USER_MANUAL.md`, `CHANGELOG.md`).
