# PyBioEdit — Project State (Living Anchor)

> **Purpose:** Fast-load executive snapshot for developers and AI sessions. Read this file first before making architectural or feature changes.

---

## 1. Current Baseline

* **Active Branch:** `main` (release branches follow `release/v1.2.*`; releases are published on annotated `v*` tags).
* **Latest Tagged Release:** `v1.2.0` (preceded by `v1.1.0`, `v1.0.2`, `v1.0.0`).
* **Codebase Size:** 77 Python modules (~33k+ lines) in `src/pybioedit/`, 11 JS modules (~1.2k lines) in `browser-extension/`, 61+ test files (270+ unit tests).
* **Primary Stack:** Python 3.10+ (CI builds on 3.12), PySide6 (Qt6), `primer3-py`, `qtawesome`, optional `biopython`.
* **CI/CD Targets:** Ubuntu (`ubuntu-latest`), openSUSE Leap (`registry.opensuse.org/opensuse/leap:latest`), Windows (`windows-latest`), macOS arm64 (`macos-latest`), plus Chrome `.zip` & Firefox `.xpi` browser extension packages.

---

## 2. Subsystem Health Matrix

| Subsystem | Primary Modules | Status | Notes |
| :--- | :--- | :--- | :--- |
| **Core Models & Analysis** | `models/*.py`, `variant_caller.py` | Stable | Pure Python (zero Qt dependency). |
| **Controllers & Undo** | `controllers/*.py` | Stable | Decoupled from Qt widgets; supports multi-row selection, degap, shift-click ranges. |
| **Multi-Format I/O & Export** | `io/*.py` | Stable | FASTA, GenBank, SnapGene `.dna`, Clustal, PHYLIP, EMBL/FASTQ/Stockholm/NEXUS, AB1/SCF, SVG/PDF/PNG. |
| **Alignment & Editor UI** | `ui_qt/main_window.py`, `alignment_canvas.py`, `seq_editor_window.py` | Active | Shading modes: Color, Identity, Conservation (AMAS), Dots; Zappo/Taylor AA schemes; grouped `QTreeWidget` shortcuts. |
| **Molecular Biology UI** | `plasmid_map_window.py`, `digest_window.py`, `digest_compare_window.py`, `pcr_window.py`, `gel_canvas.py`, `trace_window.py` | Stable | Circular/linear maps, virtual digests, Virtual PCR (5 workflows + shared `models/splicing.py`), Southern blot overlays, Sanger trace peak editing with in-place drag-and-drop and unsaved-edit confirmation. |
| **Local CLI Tools** | `tools/aligners.py`, `local_blast.py`, `primer3_tool.py`, `plannotate_tool.py`, `vienna_rna.py` | Active | MUSCLE v5.3 bundled in CI; MAFFT, ClustalO, BLAST+, pLannotate, and ViennaRNA are user-installed. |
| **ViennaRNA Interface** | `tools/vienna_rna.py`, `ui_qt/rna_fold_dialog.py` | Active | Full 4-tab parameter selection (`RnaFoldOptions.build_cli_args()`), live CLI preview, `RNAfold`/`RNAalifold`/`RNAcofold`/`RNAplot` (`-t 0..4`, MFE/Centroid re-plot, `&` XML sanitization, arc fallback). |
| **Remote REST Tools** | `tools/remote/*.py` | Stable | NCBI QBLAST, NCBI Entrez (including Gene -> ELink/EFetch), UCSC API, Addgene, Ensembl (new & legacy UI), UniProtKB. |
| **Browser Connector** | `connector_server.py`, `connector_qt.py`, `connector_imports.py`, `browser-extension/` | Stable | Loopback `127.0.0.1:27182`; Windows Winsock 413 drain fix applied; Chrome `.zip` & Firefox `.xpi` built via `scripts/build_extension.py`. |

---

## 3. Known Drift & Active Maintenance Items

1. **Official Store Distribution (Live):** PyBioEdit is published on the [Microsoft Store](https://apps.microsoft.com/detail/9n4lbfb9qgvk?hl=en-US&gl=US), and **PyBioEdit Connector** is published on the [Chrome Web Store](https://chromewebstore.google.com/detail/pybioedit-connector/epfagpjdibpkjinldpejommoalpljlkj) and [Firefox Add-ons](https://addons.mozilla.org/en-US/firefox/addon/pybioedit-connector/).
2. **Large UI Modules:** `main_window.py` (~1,617 lines), `tool_dialogs.py` (~1,431 lines), and `seq_editor_window.py` (~1,388 lines) are the largest modules; prefer extracting new dialogs/features into dedicated modules (following the `rna_fold_dialog.py` pattern) rather than growing `main_window.py` or `tool_dialogs.py`.
3. **Unsigned Standalone Release Binaries:** Windows installs via the [Microsoft Store](https://apps.microsoft.com/detail/9n4lbfb9qgvk?hl=en-US&gl=US) are Store-signed (no SmartScreen prompts). Standalone GitHub Release binaries for Windows and macOS still trigger SmartScreen / Gatekeeper warnings unless code-signing secrets (`WIN_CERT_BASE64`, `APPLE_CERT_BASE64`, etc.) are configured in GitHub Actions.

---

## 4. Planned Feature Roadmap (`docs/dev/plans/`)

| Plan | Feature | Status | Notes |
| :--- | :--- | :--- | :--- |
| [`001-pcr-workflow.md`](plans/001-pcr-workflow.md) | Virtual PCR Workflow & Gel Simulation | `Implemented` | **1st (Shipped on `main`)**: Simple, Nested, Genotyping (`Sample × Primer Set`), Overlap, & Spliced-Exon/cDNA PCR + shared `models/splicing.py`. |
| [`003-cre-frt-recombination.md`](plans/003-cre-frt-recombination.md) | Cre/FRT Site-Specific Recombination | `Draft` | **Next**: generates WT/Floxed/KO alleles to feed directly into Virtual PCR & cloning. |
| [`002-cloning-projects.md`](plans/002-cloning-projects.md) | Cloning Project Planning & Verification | `Draft` | **3rd**: Restriction, Gibson, In-Fusion, Gateway, Golden Gate, Recombineering + intron-aware frame & trace checks. |

*Deferred maintenance and bug triage are tracked on GitHub Issues using `.github/ISSUE_TEMPLATE/` (`status:parked`, `status:needs-design`, `status:ready`).*

---

## 5. Session Handoff Checklist

At the end of each development session:
1. Run `python scripts/generate_module_index.py` if any module, class, or public function was added/renamed.
2. Append a concise entry to `docs/dev/SESSION_LOG.md` (changes, root causes of bugs fixed, test count).
3. Update `docs/dev/BEHAVIOR_SPEC.md` or `docs/dev/DECISIONS.md` if UI contracts or architectural rules changed.
4. Update this file (`docs/dev/PROJECT_STATE.md`) if release status or priorities changed.

For full instructions and a 1-page cheat sheet, see [`DOC_MAINTENANCE_GUIDE.md`](DOC_MAINTENANCE_GUIDE.md) and [`DOC_QUICK_REF.md`](DOC_QUICK_REF.md).
