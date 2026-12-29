# Plan 001: Virtual PCR Workflow & Gel Simulation

* **Status:** `Implemented`
* **Linked GitHub Issue:** _TBD (create Epic using Feature Proposal template)_
* **Target Release:** `v1.3.0` (1st feature to implement; Plan `003` Cre/FRT will follow and feed alleles directly into this workflow)
* **Depends On / Synergizes With:** `models/gel.py`, `ui_qt/gel_canvas.py`, `tools/primer3_tool.py`, and Plan `003` (Cre/FRT alleles)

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
* **Inputs:** Three explicit lists:
  1. **Sample Templates** (allele sequences, e.g., `WT`, `Floxed`, `KO`).
  2. **Samples** (named lanes combining 0, 1, or more templates—e.g., `WT/WT`, `WT/Flox`, `Flox/Flox`, `NTC / H2O`).
  3. **Primer Sets** (1 or more named primer sets of ≥2 primers, e.g., `5' loxP Assay` and `3' loxP Assay` genotyping two independent loci on the same floxed allele).
* **Expected Output:** A separate virtual gel lane for every **`Sample × Primer Set`** combination (grouped via `GelLane.group_label`), with identical-sequence bands deduplicated within a lane and distinct **co-migrating bands** flagged with both an inline label next to the band and a detailed tooltip.

### 2.4 Overlap Extension (SOE) PCR
* **Inputs:** Two or more templates sharing partial terminal/internal sequence overlap + one flanking primer set.
* **Expected Output:** Detects homologous overlap between templates, assembles the fused intermediate, simulates amplification with the flanking primers, and outputs both the fused product sequence and expected gel band.

### 2.5 Discontinuous Exon / Spliced PCR (Annotated Genomic DNA or cDNA Collection)
* **Inputs (two supported entry points):**
  * **Case A — Annotated Genomic DNA:** A genomic DNA record containing multi-segment `mRNA` / `transcript` / `CDS` annotations (`join(...)` exons) + primers landing within exons.
  * **cDNA Collection:** A set of cDNA/transcript sequences (e.g., open in a PyBioEdit alignment/window), optionally alongside a genomic DNA template for gDNA vs. cDNA comparison.
* **Expected Output:**
  * **gDNA lane:** Amplifies across intervening introns, yielding the unspliced genomic fragment.
  * **mRNA / cDNA lane(s):** Amplifies spliced exon-joined isoforms; when multiple isoforms exist, predicts all isoform amplicons and displays them on the virtual gel.
* **Explicit Non-Goal (Deferred):** Manual cassette-exon toggling on flat standalone `exon` annotations (Case B) is out of scope for v1; users can construct annotated transcripts or cDNA sets manually, and a dedicated transcript-builder workflow will only be opened as a GitHub issue if user feedback warrants it.

---

## 3. Settled Design Decisions

| # | Decision Topic | Settled Decision |
| :-: | :--- | :--- |
| **D1** | **Workflow Selection UI** | Start with a **single unified `Virtual PCR...` window** (`src/pybioedit/ui_qt/pcr_window.py`) with a mode selector for the 5 workflows, live `QtGelCanvas` + Amplicons Table on the right, and mode-aware inputs on the left. **Watchpoint:** monitor window overload during testing—if the single window feels crowded or impractical, pivot to a step-wise wizard. |
| **D2** | **Template & Primer Input** | **Templates:** select from open PyBioEdit windows/records or load/paste FASTA. **Primers:** support (1) selecting primer sequences directly from open PyBioEdit windows (where each primer is a sequence record), (2) auto-importing `SequenceAnnotation.is_primer` features (preserving `tail_5prime`), and (3) an editable primer table with bulk FASTA/TSV paste. **Deferred:** a persistent cross-session primer library is recorded as a separate proposed feature in `docs/dev/plans/README.md` (requires its own design for population and sharing). |
| **D3** | **Genotyping Structure & Band Display** | Use a **three-list structure** (`Sample Templates`, `Samples`, `Primer Sets`) rather than a single-assay matrix so multiple independent primer sets (e.g., 5' loxP and 3' loxP assays) can genotype the same samples in one run, generating one gel lane per **`Sample × Primer Set`** combination. Provide a **one-click preset** (e.g., WT / Het / Hom + **NTC / H₂O** control). Deduplicate identical-sequence amplicons within a lane, and **flag co-migrating bands** (distinct amplicons whose sizes fall within gel resolution tolerance) with both a **label next to the band** and a **tooltip** listing all co-migrating products. |
| **D4** | **Shared Core Abstractions** | Build one pure-Python simulation engine (`src/pybioedit/models/pcr.py`, zero Qt imports per **ADR-001**) shared across all 5 workflows and reusable by Plan `002` (Cloning): 3'-anchored primer binding search with 5'-tail incorporation and circular wrap-around, `PcrAmplicon` assembly with annotation propagation, exon/isoform splicing from `SequenceAnnotation.segments`, and `amplicons_to_gel_lanes()` outputting standard `GelLane` / `GelBand` objects for `QtGelCanvas`. |

---

## 4. Pure-Python Data Model & API Contract (`src/pybioedit/models/pcr.py`)

```python
@dataclass(frozen=True)
class Primer:
    name: str
    sequence: str              # 5' -> 3', cleaned uppercase IUPAC DNA
    tail_5prime: str = ""      # Optional explicit 5' non-binding tail

@dataclass(frozen=True)
class PrimerSet:
    name: str
    primers: tuple[Primer, ...]

@dataclass(frozen=True)
class GenotypingSample:
    name: str                  # e.g., "WT/WT", "WT/Flox", "Flox/Flox", "NTC"
    template_names: tuple[str, ...]

@dataclass(frozen=True)
class PrimerBindingSite:
    primer_name: str
    template_name: str
    strand: Literal["+", "-"]
    bind_start: int            # 1-based inclusive on template
    bind_end: int              # 1-based inclusive on template
    matched_length: int
    mismatches: int
    tail_5prime: str           # Unbound 5' overhang prepended to amplicon
    wraps_origin: bool = False

@dataclass
class PcrAmplicon:
    name: str
    sequence: str              # Full 5' -> 3' amplicon including primer 5' tails
    length: int
    template_name: str
    primer_set_name: str
    fwd_site: PrimerBindingSite
    rev_site: PrimerBindingSite
    isoform_name: str = ""
    annotations: list[SequenceAnnotation] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
```

### Key Engine Functions
* `find_primer_binding_sites(template, primer, *, min_3prime_match=12, max_mismatches=2) -> list[PrimerBindingSite]`
* `simulate_pcr_reaction(templates, primer_set, *, max_amplicon_bp=15000, min_3prime_match=12, max_mismatches=2) -> list[PcrAmplicon]`
* `simulate_nested_pcr(template, outer_set, inner_set, **opts) -> tuple[list[PcrAmplicon], list[PcrAmplicon]]`
* `simulate_genotyping_pcr(templates_by_name, samples, primer_sets, **opts) -> list[tuple[str, str, list[PcrAmplicon]]]`
* `simulate_overlap_pcr(templates, flanking_set, *, min_overlap=15, **opts) -> tuple[list[SequenceRecord], list[PcrAmplicon]]`
* `extract_spliced_isoforms(genomic_record) -> list[SequenceRecord]` (from multi-segment `mRNA` / `transcript` / `CDS` annotations)
* `simulate_spliced_pcr(genomic_record=None, cdna_records=(), primer_set=..., **opts) -> dict[str, list[PcrAmplicon]]`
* `amplicons_to_gel_lanes(lane_amplicons, *, comigration_rel_tol=0.05) -> list[GelLane]`
  * Deduplicates identical amplicon sequences within each lane.
  * Clusters distinct amplicons within `comigration_rel_tol` (default 5% size difference) into a single visual band with a co-migration indicator label (e.g., `420 bp (2×)`) and a multi-line tooltip listing each distinct amplicon's name, size, template, and primer pair.

---

## 5. Implementation Milestones

- [x] **M1 — Resolve Decisions D1–D4** and finalize data-model contracts in this plan.
- [x] **M2 — Core Pure-Python PCR Engine (`src/pybioedit/models/pcr.py`)** + comprehensive unit tests (`tests/test_pcr_engine.py`) covering Simple, Nested, Genotyping (`Sample × Primer Set` + deduplication + co-migration flagging), Overlap/SOE, Spliced Exon (Case A + cDNA collection), 5' tails, and circular wrap-around.
- [x] **M3 — Virtual PCR Window (`src/pybioedit/ui_qt/pcr_window.py`)** reusing `QtGelCanvas`, wired into `QtMainWindow` (`Tools -> Virtual PCR...`) and Sequence/Plasmid views, with open-window template & primer pickers, genotyping presets (including NTC), and "Open Amplicon in PyBioEdit".
- [x] **M4 — UX Review & Docs Promotion:** Evaluated single-window ergonomics and decluttered the left pane into a 2-tab **Setup / Parameters** layout with a compact Primer Set bar and consolidated `Import` menu; extracted `extract_spliced_isoforms()` into shared `models/splicing.py`; updated `BEHAVIOR_SPEC.md`, `USER_MANUAL.md`, `CHANGELOG.md`, `PROJECT_STATE.md`, `SESSION_LOG.md`, and `MODULE_INDEX.md`; marked this plan `Implemented`.
