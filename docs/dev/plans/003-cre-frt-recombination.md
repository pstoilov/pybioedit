# Plan 003: Cre/FRT Site-Specific Recombination (Cre / Flp / Dre / VCre)

* **Status:** `Implemented`
* **Linked GitHub Issue:** _TBD (create Epic using Feature Proposal template)_
* **Target Release:** `v1.3.0` (shipped on `main`)
* **Synergizes With:** Plan `001` (recombined WT / Floxed / KO alleles feed directly into Virtual PCR Genotyping) and Plan `002` (recombination as a cloning/engineering step; two-molecule RMCE deferred)

---

## 1. Goal & Scope

Starting from a linear or circular DNA sequence containing tyrosine site-specific recombination sites (**Cre** `lox`, **Flp** `FRT`, **Dre** `rox`, **VCre** `Vlox`), detect and audit sites, simulate single-recombinase, ordered sequential, or multi-recombinase combination reactions (excision, inversion, FLEx/DIO cascades, and partial-recombination intermediates), and generate recombined `SequenceRecord` product(s) with biology-aware annotation propagation and retained scar annotations.

---

## 2. Recorded Biological Use Cases

* **Conditional Knockout (cKO) Alleles (Flp → Cre):**
  * Flp-mediated excision of an `FRT`-flanked selection cassette (e.g., Neo) to produce the clean **Floxed** allele.
  * Cre-mediated excision of a `loxP`-flanked critical exon (updating multi-segment `mRNA`/`CDS` exon annotations cleanly) to produce the **KO** allele, feeding WT / Floxed / KO directly into Virtual PCR Genotyping.
* **3-loxP Targeting Constructs:**
  * Support both complete terminal excision (all intervening sequence removed) and partial-recombination pairwise intermediates (e.g., ΔNeo vs. ΔExon).
* **STOP-Cassette & FLEx / DIO Conditional Switches:**
  * Cre/Flp/Dre/VCre excision of transcriptional STOP cassettes (`LSL`).
  * Simple 2-site inversions and multi-step **FLEx / DIO** switches (heterospecific pairs such as `loxP` + `lox2272`, `FRT` + `F3`, `roxP` + `rox12`, `VloxP` + `Vlox2272` where inversion creates a direct repeat that subsequently excises to lock the switch).
* **Irreversible Arm-Mutant Switches (`lox66 × lox71 → lox72`):**
  * Exact strand exchange at the 8-bp spacer produces the double-mutant `lox72` scar + `loxP`.
  * > **Biological Note (`lox72`):** PyBioEdit treats `lox72` double-mutant scars as effectively irreversible in automated multi-step cascades (preventing spurious back-recombination loops), but **high levels of Cre and prolonged Cre expression may still result in reversal** in vivo or in vitro. This caveat is surfaced in both documentation and product notes/warnings.
* **Intersectional / Mixed-Site Constructs (e.g., INTRSECT):**
  * Constructs mixing multiple recombinase families (`lox` + `FRT` + `rox` + `Vlox`) evaluated under individual recombinases (`+Cre`, `+Flp`), ordered sequences (`Flp → Cre` vs. `Cre → Flp`), or a **Compare Combinations** matrix that detects order-dependent outcomes when sites are interleaved.

---

## 3. Settled Design Decisions

| # | Decision Topic | Settled Decision |
| :-: | :--- | :--- |
| **D1** | **Recombinases, Motifs & Site Audit** | Support **Cre** (`loxP`, `lox2272`, `lox511`, `lox5171`, `lox66`, `lox71`, `lox72`), **Flp** (`FRT-48`, `FRT`, `F3`, `F5`), **Dre** (`roxP`/`rox`, `rox12`), and **VCre** (`VloxP`, `Vlox2272`). Auto-scan DNA motifs (exact by default, optional 1–2 bp arm mismatch tolerance with strict spacer matching; circular wrap-around supported; longer `FRT-48` takes precedence over embedded 34-bp `FRT`). **Annotation Audit:** compare existing `Recombination Site` / `misc_recomb` (or site-named) annotations against detected DNA motifs, alert the user to strand flips, coordinate offsets, variant mismatches, or mutated/unrecognized sequences, and provide one-click **Fix / Annotate Sites**. |
| **D2** | **Topologies, Multi-Site Cascades & Multi-Recombinase Modes** | Single-molecule intramolecular recombination (linear & circular excision, inversion, FLEx/DIO cascades, optional excised circular episome). Two-molecule intermolecular RMCE / integration is deferred to Plan `002` or a follow-up. Support: (1) **Single Recombinase** with automatic multi-step equilibrium/cascade (FLEx/DIO, complete 3-loxP excision; `lox72` stops further cascade steps with biological reversal caveat; reversible 2-site inversions emit the inverted state once), (2) **Pairwise / Partial Intermediates** (optional toggle or explicit site-pair selection), (3) **Ordered Sequence** (e.g., `Flp → Cre` emitting intermediate + final alleles), and (4) **Compare Combinations** (`+Cre`, `+Flp`, `+Cre+Flp` including both orders when interleaved sites make order matter). |
| **D3** | **Annotation Propagation & Scar Annotation** | Full biology-aware propagation: drop fully excised features from the main allele (preserving them with shifted coords on the optional excised circular episome); on multi-segment `mRNA`/`CDS` features, remove excised exon segments and shift remaining segments so `models/splicing.py` / Virtual PCR continue to work; clip boundary-spanning single-segment features with a truncation note; mirror coordinates and flip strand (`+` ↔ `-`) on inverted features; annotate the retained recombination scar as `category="Recombination Site"` (`#ef6c00`, GenBank `misc_recomb`) with sequence-verified variant name, strand, and provenance note. |
| **D4** | **UI & Virtual PCR Integration** | Dedicated non-modal window (`src/pybioedit/ui_qt/recombination_dialog.py`, per ADR-007) wired into `QtMainWindow` (**Tools -> Site-Specific Recombination...**, `tool.recombination`), `QtSequenceEditorWindow`, and `QtPlasmidMapWindow`. Includes Detected Sites & Audit panel (with one-click Fix/Annotate), Mode selector (`Single` / `Sequence` / `Compare Combinations` + optional Pairwise override), Products table (with optional episome & intermediates toggles), and actions to **Open in New Window**, **Append to Current Alignment**, or **Send Alleles to Virtual PCR...**. |

---

## 4. Built-In Canonical Site Library (5' → 3', `+` Strand)

| Recombinase | Variant | Length | Sequence (`Left Arm` · `Spacer` · `Right Arm`) | Compat Group | Notes |
| :--- | :--- | :---: | :--- | :--- | :--- |
| **Cre** | `loxP` | 34 | `ATAACTTCGTATA` · `GCATACAT` · `TATACGAAGTTAT` | `loxP` | Canonical WT |
| **Cre** | `lox2272` | 34 | `ATAACTTCGTATA` · `GGATACTT` · `TATACGAAGTTAT` | `lox2272` | Heterospecific spacer mutant |
| **Cre** | `lox511` | 34 | `ATAACTTCGTATA` · `GTATACAT` · `TATACGAAGTTAT` | `lox511` | Heterospecific spacer mutant |
| **Cre** | `lox5171` | 34 | `ATAACTTCGTATA` · `GTACACAT` · `TATACGAAGTTAT` | `lox5171` | Heterospecific spacer mutant |
| **Cre** | `lox71` | 34 | `TACCGTTCGTATA` · `GCATACAT` · `TATACGAAGTTAT` | `loxP` | Left-arm mutant (`lox71 × lox66 → lox72`) |
| **Cre** | `lox66` | 34 | `ATAACTTCGTATA` · `GCATACAT` · `TATACGAACGGTA` | `loxP` | Right-arm mutant (`lox71 × lox66 → lox72`) |
| **Cre** | `lox72` | 34 | `TACCGTTCGTATA` · `GCATACAT` · `TATACGAACGGTA` | `loxP` | Double-mutant low-activity scar* |
| **Flp** | `FRT-48` | 48 | `GAAGTTCCTATTCCGAAGTTCCTATTC` · `TCTAGAAA` · `GTATAGGAACTTC` | `FRT` | Full 48-bp FRT (checked before 34-bp `FRT`) |
| **Flp** | `FRT` | 34 | `GAAGTTCCTATTC` · `TCTAGAAA` · `GTATAGGAACTTC` | `FRT` | Minimal 34-bp FRT |
| **Flp** | `F3` | 34 | `GAAGTTCCTATTC` · `TTCAAATA` · `GTATAGGAACTTC` | `F3` | Heterospecific spacer mutant |
| **Flp** | `F5` | 34 | `GAAGTTCCTATTC` · `TTCAAAAG` · `GTATAGGAACTTC` | `F5` | Heterospecific spacer mutant |
| **Dre** | `roxP` | 32 | `TAACTTTAAATA` · `ATGCCAAT` · `TATTTAAAGTTA` | `roxP` | Canonical WT `rox` |
| **Dre** | `rox12` | 32 | `TAACTTTAAATA` · `AGGCCTGT` · `TATTTAAAGTTA` | `rox12` | Heterospecific spacer mutant (Chuang 2016) |
| **VCre** | `VloxP` | 34 | `TCAATTTCTGAGA` · `ACTGTCAT` · `TCTCGGAAATTGA` | `VloxP` | Canonical WT (Suzuki & Nakayama 2011) |
| **VCre** | `Vlox2272` | 34 | `TCAATTTCTGAGA` · `AGTGTCTT` · `TCTCGGAAATTGA` | `Vlox2272` | Heterospecific spacer mutant |

*\*`lox72` is treated as irreversible in automated cascades; high Cre levels or prolonged Cre expression may still cause reversal.*

---

## 5. Pure-Python API Contract (`src/pybioedit/models/recombination.py`)

* `SiteMotif` (frozen dataclass: `name`, `recombinase`, `left_arm`, `spacer`, `right_arm`, `compat_group`, `is_low_activity`)
* `DetectedSite` (frozen dataclass: `site_id`, `motif_name`, `recombinase`, `compat_group`, `strand`, `start`, `end`, `spacer_start`, `spacer_end`, `sequence`, `mismatches`, `is_low_activity`, `wraps_origin`)
* `SiteAuditIssue` (frozen dataclass: `severity`, `kind`, `message`, `annotation_index`, `detected_site`)
* `RecombinationProduct` (dataclass: `name`, `record`, `recombinase_path`, `event_type`, `steps`, `is_terminal`, `is_episome`, `delta_bp`, `warnings`)
* Key functions (zero Qt imports per ADR-001):
  * `find_recombination_sites(record, *, recombinases=None, max_arm_mismatches=0) -> list[DetectedSite]`
  * `audit_recombination_annotations(record, *, max_arm_mismatches=0) -> tuple[list[DetectedSite], list[SiteAuditIssue]]`
  * `build_corrected_site_annotations(record, *, max_arm_mismatches=0) -> list[SequenceAnnotation]`
  * `are_sites_compatible(site_a, site_b, *, allow_low_activity=False) -> bool`
  * `recombine_site_pair(record, site_a, site_b, *, include_episome=False) -> tuple[RecombinationProduct, RecombinationProduct | None]`
  * `simulate_recombination(record, recombinase, *, include_intermediates=False, include_episome=False, max_arm_mismatches=0) -> list[RecombinationProduct]`
  * `simulate_recombination_sequence(record, recombinases, *, include_intermediates=True, include_episome=False, max_arm_mismatches=0) -> list[RecombinationProduct]`
  * `simulate_recombination_combinations(record, recombinases=None, *, include_episome=False, max_arm_mismatches=0) -> list[RecombinationProduct]`

---

## 6. Implementation Milestones

- [x] **M1 — Resolve Decisions D1–D4** and finalize motif table & API contract in this plan.
- [x] **M2 — Core Pure-Python Engine (`src/pybioedit/models/recombination.py`)** + comprehensive unit tests (`tests/test_recombination_engine.py`) covering Cre/Flp/Dre/VCre detection, annotation audit & auto-fix, linear/circular excision & episomes, inversion, `lox66 × lox71 → lox72`, FLEx/DIO cascades, 3-loxP intermediates, sequential `Flp → Cre`, mixed-site combinations, and biology-aware annotation propagation.
- [x] **M3 — Qt Recombination Window (`src/pybioedit/ui_qt/recombination_dialog.py`)** wired into `QtMainWindow`, `QtSequenceEditorWindow`, and `QtPlasmidMapWindow`, with site audit/fix, mode controls, product preview, and **Send Alleles to Virtual PCR...** handoff + UI tests (`tests/test_recombination_ui.py`).
- [x] **M4 — UX Review & Docs Promotion:** Update `BEHAVIOR_SPEC.md`, `USER_MANUAL.md`, `CHANGELOG.md`, `PROJECT_STATE.md`, `SESSION_LOG.md`, `MODULE_INDEX.md`, and mark this plan `Implemented`.
