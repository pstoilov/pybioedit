# PyBioEdit — Development Session Log

Reverse-chronological engineering log capturing major changes, bug root causes, and follow-ups across development sessions.

---

### Template for New Sessions
```markdown
## YYYY-MM-DD — <Short Title>
* **Goal:** ...
* **Changes / Patches:** ...
* **Bugs & Root Causes:** ...
* **Verification:** `<N> tests passed`
* **Open Follow-Ups:** ...
```

---
## 2026-12-29 — Plan 003 Completion, Transcript/Exon Extraction, UX Fixes, UI Refactor & v1.3.0 Release Prep
* **Goal:** Implement Plan 003 (Cre / Flp / Dre / VCre Site-Specific Recombination), resolve 4 UX issues (Sequence Editor Find, PCR nested product gel suppression, Recent Files menu, independent top-level tool windows), add standalone Transcript & Exon extraction, modularize large UI files, and prepare Release `v1.3.0`.
* **Changes / Patches:**
  * Implemented Plan 003 (`models/recombination.py`, `ui_qt/recombination_dialog.py`, `tests/test_recombination_engine.py`, `tests/test_recombination_ui.py`): 4 recombinase families (Cre/Flp/Dre/VCre), C-speed spacer-anchored motif scanning, Site Annotation Audit & one-click repair, 4 reaction modes, biology-aware annotation propagation, `lox72` reversal caveat, and Virtual PCR Genotyping handoff; marked Plan 003 `Implemented`.
  * Added standalone **Extract Spliced Transcripts** and **Extract Exons from Transcripts** (`models/splicing.py`: `SplicedTranscriptSpec`, `list_spliced_transcripts()`, `extract_transcript_exons()`, `ui_qt/transcript_extract_dialog.py`, `tests/test_splicing_extract.py`), orienting all transcripts and exons 5'→3' in sense orientation with exon boundary annotations and `transcript_id`/`exon_number` metadata.
  * Added PCR nested product suppression (`flag_nested_amplicons()` in `models/pcr.py`, `GelLane.meta` in `models/gel.py`) so only the shortest dominant product renders on the gel while larger outcompeted products remain listed and flagged (`[Nested]`) in the amplicons table.
  * Added persistent **File -> Open Recent** (`UserPreferences.recent_files`, synced across open windows) and converted all full tool/viewer windows to independent top-level windows (`parent=None` + `_track_child_window` + `owner_window`), plus fixed `QtSequenceEditorWindow._find_motif()` missing `self.seq_type` (`tests/test_ui_ux_fixes.py`).
  * Extracted `ui_qt/pcr_widgets.py`, `ui_qt/entropy_dialog.py`, and `ui_qt/annotation_dialog.py` from `pcr_window.py`, `main_window.py`, and `seq_editor_window.py` (with backward-compatible re-exports).
  * Updated `docs/USER_MANUAL.md`, `docs/dev/BEHAVIOR_SPEC.md`, `docs/dev/PROJECT_STATE.md`, `docs/dev/plans/003-cre-frt-recombination.md`, `docs/dev/plans/README.md`, `CHANGELOG.md` (`1.3.0`), aligned version `1.3.0` across `pyproject.toml`, `src/pybioedit/__init__.py`, and `browser-extension/manifest.json`, refreshed `docs/dev/MODULE_INDEX.md`, and built Chrome `.zip` & Firefox `.xpi` packages in `dist/`.
* **Bugs & Root Causes:**
  * **Sequence Editor Find dialog not opening:** `QtSequenceEditorWindow._find_motif()` passed `self.seq_type` to `QtFindDialog`, but `QtSequenceEditorWindow.__init__` never initialized `self.seq_type`, raising `AttributeError` inside `QtFindDialog._sync_dna_controls()`.
  * **Real-world recombination audit/strand mismatches & slow scan:** `lox2272`/`lox511`/`lox5171` initially had reverse-complement spacers relative to canonical `loxP` `GCATACAT`; genotyping primers containing `"LoxP"` triggered false audit errors; `Frt5` alias was missing; and per-character Python scanning took ~16s on 6.9 kb INTRSECT plasmids. Fixed all four (canonical `+` spacers, category/primer filtering, `Frt5`/`Frt3` aliases, C-level `str.find()` spacer-anchored scan → 0.37s).
  * **Stale detail text in `QtRecombinationWindow` on record switch:** `products_table.selectRow(0)` did not re-emit `itemSelectionChanged` when row 0 was already selected; fixed by clearing selection and explicitly calling `_on_product_selection_changed()`.
  * **Originating window locked behind tool windows:** Passing `parent=self` to tool `QMainWindow`/`QDialog` windows set OS `WM_TRANSIENT_FOR` ownership; switched all full tool windows to `parent=None` with explicit `owner_window` and `destroyed`-tracked `_child_windows`.
* **Verification:** Full `.venv` pytest suite passed (`291 passed, 1 skipped`); `scripts/generate_module_index.py --check` passed; Chrome & Firefox `1.3.0` packages built cleanly in `dist/`.
* **Open Follow-Ups:**
  * User final review, then commit, tag `v1.3.0`, push to `origin`, and submit packages to Microsoft Store, Chrome Web Store, and Firefox Add-ons.

## 2026-12-28 — Plan 001 M4 Completion (Virtual PCR UX, Shared Splicing, Selection & Primer3 Fixes)
* **Goal:** Complete Plan 001 Milestone M4 review fixes (Simple PCR multi-lane sets, multi-primer sets, RT-PCR intron splicing, decluttered UI), fix Main Window & Primer3 `Shift+Click` selection and `SEQUENCE_TARGET` flanking, and mark Plan 001 `Implemented`.
* **Changes / Patches:**
  * Extracted pure-Python `extract_spliced_isoforms()`, `is_transcript_annotation()`, and `resolve_spliced_segments()` into reusable `src/pybioedit/models/splicing.py` (re-exported from `models/__init__.py` and `models/pcr.py`), supporting multi-segment `mRNA`/`CDS`/`transcript`/`ORF`/`ncRNA`, UCSC/Ensembl multi-segment `Exon` blocks, and single-span `CDS`/`mRNA` with `Intron` subtraction or gapped `Exon` intersection.
  * Updated `src/pybioedit/io/alignment_io.py` (`mRNA`/`transcript` categories, preserved `qualifiers`, case-insensitive `complement(`) and `src/pybioedit/io/registry.py` (skip SnapGene `<Segment type="gap"/>` intron connectors).
  * Added `simulate_simple_pcr()` and `extract_primer_sets_from_annotations()` in `src/pybioedit/models/pcr.py` (separate lanes per Primer Set/pair, 2+ primers per set, automatic reverse-complement of downstream annotated primers when strand metadata is missing/all-`+`, and clean isoform naming).
  * Decluttered `src/pybioedit/ui_qt/pcr_window.py` (Option C): 2-tab **Setup / Parameters** left panel with live parameter summary and **Reset Defaults**, compact single-row Primer Set combo bar (`Set: [...] + Rename -`), consolidated `Import` menu + `RevComp` button, vertical `QSplitter`s on Overlap/Spliced pages, and RT-PCR controls (*Include gDNA lane*, *Separate lane per isoform*, *Open Spliced...*).
  * Fixed `Shift+Click` selection in `src/pybioedit/ui_qt/alignment_canvas.py`, `controllers/alignment_controller.py`, `ui_qt/main_window.py`, and `ui_qt/primer3_dialog.py`.
  * Fixed `SEQUENCE_TARGET` / `SEQUENCE_EXCLUDED_REGION` / `SEQUENCE_INCLUDED_REGION` coordinate convention in `ui_qt/primer3_dialog.py` and `primer3-py` interval list serialization in `tools/primer3_tool.py`, plus exact stacked-annotation scrollbar heights in `_QtReadOnlySequenceSelector._sync_scrollbars()`.
  * Updated `docs/dev/plans/001-pcr-workflow.md` (`Implemented`), `docs/dev/plans/README.md`, `docs/dev/BEHAVIOR_SPEC.md`, `docs/USER_MANUAL.md`, `CHANGELOG.md`, `docs/dev/PROJECT_STATE.md`, and `docs/dev/MODULE_INDEX.md`.
* **Bugs & Root Causes:**
  * **Main window `Shift+Click` selecting extra rows & shifting columns:** `alignment_canvas.py` assigned `block_selection = (anchor[0], anchor[1], row, col)` instead of `(r0, r1, c0, c1)`, swapping `c0` with `r1`. Fixed tuple order, restricted cell highlight/copy/connector export to rows with `c0 < len(rec.seq)` while preserving gaps.
  * **Primer3 designing primers inside `SEQUENCE_TARGET` & failing on multiple exclusions:** `QtPrimer3MainTab._add_span()` stored `(start, length)` while `Primer3Config` expected 1-based `(start, end)` (e.g., `377..708` became `(377, 332)` → clamped to 1-bp target `376,1`), and `primer3_tool.py` passed Boulder strings to `primer3-py` instead of integer interval lists.
  * **Primer3 last-row annotations clipped to 1 lane:** `_QtReadOnlySequenceSelector._sync_scrollbars()` assumed at most 1 annotation lane per line; replaced with exact `_line_height()` backward walk from the last wrapped line.
  * **RT-PCR skipping UCSC/Ensembl/SnapGene/intron-annotated isoforms:** `extract_spliced_isoforms()` previously only checked `{"mrna", "transcript", "cds"}`, missing UCSC/Ensembl multi-segment `Exon` tracks, single-span `CDS`/`mRNA` with `Intron` features, and SnapGene `type="gap"` segments.
* **Verification:** `270 passed, 1 skipped` in `.venv` pytest suite; `scripts/generate_module_index.py --check` passed.
* **Open Follow-Ups:**
  * Refine Decisions D1–D4 in Plan 003 (`docs/dev/plans/003-cre-frt-recombination.md`) and begin M2 (`models/recombination.py`).
  * Optionally open GitHub Epic tracking issues for Plans `003` and `002`.

## 2026-12-23 — Firefox AMO Fix, Connector Protein/BLAST Fix, PM Workflow & Plan 001 Approval
* **Goal:** Clear Firefox AMO manifest warnings, fix false nucleic-acid warnings on NCBI Protein BLAST, establish GitHub Issues + `docs/dev/plans/` workflow, and finalize Plan 001 (Virtual PCR).
* **Changes / Patches:**
  * `pybioedit-firefox-min-version-142.patch`: Bumped `GECKO_MIN_VERSION` to `"142.0"` (keeping `gecko_android` omitted) in `scripts/build_extension.py` and updated `tests/test_connector_ncbi_gene_and_firefox.py`; synced `release/v1.2.0` and froze `v1.2.0`.
  * `pybioedit-fix-connector-protein-molecule-and-blast.patch`: Added `_connector_record_molecule()` in `src/pybioedit/ui_qt/main_window.py` (honoring `is_toggled_protein`, `canvas.seq_type`, and `infer_sequence_type()`) and set `injectMolecule: "any"` in `browser-extension/translators/ncbi_blast.js`; updated `tests/test_connector_qt.py` and `docs/dev/MODULE_INDEX.md`.
  * `pybioedit-changelog-unreleased.patch`: Froze `## [1.2.0]` and logged the connector/BLAST fix under `## [Unreleased]` in `CHANGELOG.md` (for `v1.2.1` on `main` only).
  * `pybioedit-project-management-and-plans.patch`: Added `.github/ISSUE_TEMPLATE/` (`bug_report.yml`, `feature_proposal.yml`, `parked_task.yml`, `config.yml`), `docs/dev/plans/` (`README.md`, `001-pcr-workflow.md`, `002-cloning-projects.md`, `003-cre-frt-recombination.md`), and updated `DOC_MAINTENANCE_GUIDE.md`, `DOC_QUICK_REF.md` (added Section 0: 60-Second Reset), `PROJECT_STATE.md`, and `tests/test_dev_docs_and_index.py`.
  * `pybioedit-plan001-pcr-approved.patch`: Finalized Decisions D1–D4 for Plan 001 (Virtual PCR), marked it `Approved` (1st priority ahead of Plan 003 Cre/FRT), and recorded Cross-Session Primer Library + Manual Cassette-Exon Builder as deferred ideas in `docs/dev/plans/README.md`.
* **Bugs & Root Causes:**
  * `Firefox AMO data_collection_permissions warnings`: Omitting `gecko_android` caused `addons-linter` to validate `gecko.strict_min_version` (`109.0`) against both Desktop (140) and Android (142). Bumping to `142.0` without adding `gecko_android` clears both warnings cleanly.
  * `NCBI Protein BLAST false DNA warning`: `build_connector_selection_payload()` checked only `rec.is_toggled_protein`, reporting FASTA-loaded proteins as `"dna"`. Fixed via `_connector_record_molecule()` and skipping redundant BLAST molecule warnings.
  * `M2 PCR draft notes`: Confirmed `SequenceRecord.ungapped_sequence_str` and `SequenceRecord.is_circular` are properties (not methods), and `SequenceRecord.from_str(name, seq, ...)` takes `seq` positionally.
* **Verification:** Extension, connector, and doc/index tests passing on all exported patches (`test_connector_ncbi_gene_and_firefox.py`, `test_connector_qt.py`, `test_patch_c_1213.py`, `test_dev_docs_and_index.py`).
* **Open Follow-Ups:**
  * Implement Plan 001 Milestone M2 in two modular patches: **Patch 2A** (`src/pybioedit/models/pcr.py`, `models/__init__.py`, `MODULE_INDEX.md`) and **Patch 2B** (`tests/test_pcr_engine.py` with short abstract placeholder sequences).
  * Open GitHub tracking Epic issues for Plans `001`, `003`, and `002` and link their issue numbers in `docs/dev/plans/README.md`.

## 2026-12-15 — Release v1.2.0, Menu/Toolbar Icon Wiring & Trace Viewer Drag-and-Drop
* **Goal:** Wire missing custom SVG menu/toolbar icons, fix `.ab1`/`.scf` drag-and-drop, add in-place trace replacement with unsaved-edit confirmation in `QtChromatogramWindow`, and cut Release `v1.2.0`.
* **Changes / Patches:**
  * Extended `QtMainWindow._add_menu_action()` with `icon_key` + theme-refresh tracking (`_menu_icon_actions`), wiring `tool.digest`, `tool.viennarna`, `tool.blast`, `file.save`, `file.export`, `file.new`, and `seq.revcomp` across File/Sequence/Tools menus and the sequence row context menu.
  * Corrected toolbar icon keys in `plasmid_map_window.py` (`tool.digest`), `trace_window.py` (`seq.revcomp`), and `seq_editor_window.py` (`edit.find`).
  * Fixed `QtMainWindow._handle_dropped_paths()` to open dropped `.ab1`/`.abi`/`.scf` files via `_open_chrom_window(chrom)`.
  * Added Wayland-safe drag-and-drop (`setAcceptDrops(True)`, `load_trace_path()`, `_handle_dropped_paths()`), dirty `*` title tracking, and `_confirm_discard_changes()` confirmation prompts on trace replacement and `closeEvent` in `QtChromatogramWindow`.
  * Synchronized version `1.2.0` across `pyproject.toml`, `src/pybioedit/__init__.py`, and `browser-extension/manifest.json`, rebuilt extensions in `dist/`, refreshed `docs/dev/MODULE_INDEX.md`, updated `.github/workflows/build.yml` push branches, and tagged/pushed `v1.2.0`.
* **Bugs & Root Causes:**
  * **Missing Tools menu icons (`tool.viennarna`, `tool.digest`):** Menu entries created via `_add_menu_action()` bypassed `get_qicon()` and were not tracked by `refresh_icons()`.
  * **`AttributeError: 'QtMainWindow' object has no attribute '_append_from_trace'` on `.ab1` drop:** `_handle_dropped_paths()` instantiated `QtChromatogramWindow` directly with a nonexistent callback instead of reusing `_open_chrom_window()`.
* **Verification:** 229+ unit tests passing; GitHub Actions `main` and `v1.2.0` builds verified; Windows binary tested.
* **Open Follow-Ups:** Package `v1.2.0` (or `v1.2.x`) as an MSIX for Microsoft Store submission via Partner Center.

## 2026-12-15 — Main Window Drag-and-Drop Support
* **Goal:** Enable file drag-and-drop onto `QtMainWindow`.
* **Changes / Patches:**
  * Enabled `self.setAcceptDrops(True)` and added `dragEnterEvent()`, `dropEvent()`, and `_handle_dropped_paths()` to `QtMainWindow` (`src/pybioedit/ui_qt/main_window.py`) to append dropped sequence files into the target window and open dropped `.ab1`/`.abi`/`.scf` files in `QtChromatogramWindow`.
  * Added `tests/test_drag_and_drop.py` and updated `docs/dev/BEHAVIOR_SPEC.md`, `docs/dev/MODULE_INDEX.md`, and `CHANGELOG.md`.

## 2026-12-15 — Reuse-If-Empty Window Behavior
* **Goal:** Avoid leaving an orphaned blank startup window when opening files, browser-connector imports, or tool/aligner/contig results.
* **Changes / Patches:**
  * Added `_is_empty_window()` and `open_records_or_reuse()` to `QtMainWindow` (`src/pybioedit/ui_qt/main_window.py`) checking empty records, `current_file is None`, empty `undo_stack`, and clean dirty state.
  * Wired `open_records_or_reuse()` into `open_file`, `_launch_tool_runner` (Browser Connector imports), `run_tool_dialog`, `open_primer3_dialog`, `_run_aligner`, `open_contig_assembler`, and `open_sorted_six_frame`, leaving `new_alignment_window`, `import_sequences`, append callbacks, and trace windows unchanged.
  * Added `tests/test_reuse_empty_window.py` and updated `docs/dev/BEHAVIOR_SPEC.md`, `docs/dev/MODULE_INDEX.md`, and `CHANGELOG.md`.

## 2026-12-13 — Patch C: Browser Extension Replace/Append Injection & Selected BLAST Hits Import
* **Goal:** Support Replace vs. Append sequence injection on multi-FASTA web forms and import only checked alignments from NCBI BLAST result pages.
* **Changes / Patches:**
  * Added `applyTextareaValue(box, value, mode)` to `browser-extension/translators/common.js`, forwarded `mode` in `content.js`, added `supportsMultiple: true` to `ncbi_blast.js` and `ucsc.js`, and added **Replace** / **Append** buttons to `popup.html`/`popup.css`/`popup.js`.
  * Updated `ncbi_blast.js` to collect checked hit accessions into `payload.selected_accessions` (updating the import button label with the count), forwarded them in `connector_imports.py`, and added `filter_blast_xml_by_accessions()` in `ncbi_blast.py`.
  * Added `tests/test_patch_c_1213.py` and updated `docs/dev/BEHAVIOR_SPEC.md`, `docs/dev/MODULE_INDEX.md`, and `CHANGELOG.md`.

## 2026-12-13 — Patch B: Alignment Graphics Export Fixes (Conservation Shading, Font Controls, Dynamic Blocks, Selected Sequences)
* **Goal:** Fix uniform conservation shading in alignment graphics export, add `Size -`/`Size +` font controls, dynamically fit 10-residue blocks to page width, and export selected sequences only by default.
* **Changes / Patches:**
  * Updated `src/pybioedit/io/alignment_export.py` to blend active color-scheme residue colors by AMAS conservation score (`c_score / 11.0`, matching `alignment_canvas.py`) and default `blocks_per_line=None` to auto-fill page width.
  * Updated `src/pybioedit/ui_qt/alignment_print_window.py` with `Size -`/`Size +` font controls, dynamic blocks-per-line, and a *Selected sequences only* toggle (defaulting to selected rows passed from `main_window.py`).
  * Extended `tests/test_patch2_alignment_export.py` and updated `docs/dev/BEHAVIOR_SPEC.md`, `docs/dev/MODULE_INDEX.md`, and `CHANGELOG.md`.

## 2026-12-13 — Patch A: Unaltered RNAfold T/U, Auto Seq-Type, Toolbar Color Scheme & BLAST Subject Range Fetch
* **Goal:** Preserve DNA/RNA bases for `RNAfold`, auto-detect DNA vs. Protein on file open/import, add a toolbar Color Scheme selector, and fix BLAST subject retrieval hangs + add `Subj Len` column.
* **Changes / Patches:**
  * Updated `sanitize_rna_sequence()` in `vienna_rna.py` to preserve `T` and `U` unaltered.
  * Added `infer_sequence_type()` in `models/analysis.py` and wired auto-detection + a sequence-type-aware **Color Scheme** toolbar combo in `main_window.py`.
  * Parsed `<Hit_len>` into `BlastHspDetail.hit_len`, added `Subj Len` column to BLAST tables, and updated `fetch_ncbi_subject_record()` to fetch flanked `seq_start`..`seq_stop` regions for subjects >250 kb.
  * Added `tests/test_patch_a_1213.py` and updated `docs/dev/BEHAVIOR_SPEC.md`, `docs/dev/MODULE_INDEX.md`, and `CHANGELOG.md`.

## 2026-12-12 — Patch 3: Complete ViennaRNA Parameter Selection (4-Tab UI & CLI Builder)
* **Goal:** Expose full parameter selection for `RNAfold`, `RNAalifold`, and `RNAcofold` in a clean, grouped 4-tab interface with live command preview.
* **Changes / Patches:**
  * Expanded `RnaFoldOptions` in `src/pybioedit/tools/vienna_rna.py` with `from_params()`, `to_params()`, and `build_cli_args()` covering temperature, salt (`--salt`/`--saltDP`), dangle, `--noLP`, `--noGU`, `--noClosingGU`, `--noTetra`, `-g`, `--maxBPspan`, `-P`, `RNAalifold` covariance (`--cfactor`, `--nfactor`, `--ribosum_scoring`, `--old`), `-p`, `--MEA`/`--gamma`, `--betaScale`, `RNAcofold` (`-a`, `-c`), structure constraints (`-C`/`--enforceConstraint`), and custom extra CLI flags.
  * Refactored `QtViennaRnaDialog` left panel into 4 tabs (**General**, **Thermo**, **Algo / Plot**, **Advanced**) with mode-aware enabling, **Reset Defaults**, and live command preview.
  * Extended `tests/test_vienna_rna.py` and updated `docs/dev/BEHAVIOR_SPEC.md`, `docs/dev/PROJECT_STATE.md`, `docs/dev/MODULE_INDEX.md`, `docs/USER_MANUAL.md`, and `CHANGELOG.md`.

## 2026-12-12 — Patch 2: Multiple Alignment Graphics Export (SVG/PDF/PNG)
* **Goal:** Add publication-grade paginated multiple alignment graphics export with 10-residue blocks, alignment ruler, per-sequence ungapped start/end positions, and Color/Identity/Conservation/Dots shading.
* **Changes / Patches:**
  * Added pure-Python `src/pybioedit/io/alignment_export.py` (`AlignmentGraphicOptions`, `compute_line_ungapped_bounds`, `render_alignment_graphic_svg_pages`, `export_alignment_graphic_svg`).
  * Added `src/pybioedit/ui_qt/alignment_print_window.py` (`QtAlignmentPrintExportWindow`) with live paginated SVG preview and SVG/PDF/PNG export, wired to **File -> Export Alignment Graphic (SVG/PDF/PNG)...** and `file.export_alignment_graphic`.
  * Added `tests/test_patch2_alignment_export.py` and updated `docs/ARCHITECTURE.md`, `docs/USER_MANUAL.md`, `docs/dev/BEHAVIOR_SPEC.md`, `docs/dev/MODULE_INDEX.md`, and `CHANGELOG.md`.

## 2026-12-12 — Patch 1: Inline Rename, Unsaved Close Prompt, Reading-Frame Contrast Fix & Retire BLAST/UCSC UI
* **Goal:** Fix inline sequence renaming, unsaved-changes window close confirmation, and missing reading-frame amino acids; retire standalone Online BLAST and UCSC menu/toolbar interfaces (ADR-008).
* **Changes / Patches:**
  * Added inline `QLineEdit` renaming in `alignment_canvas.py` (slow click on selected name + **Rename Sequence...** menu/context action).
  * Added `is_dirty` / `mark_clean()` to `AlignmentController` and `SequenceEditorController`, `*` dirty title indicator, and Save/Ignore/Cancel `closeEvent` prompts on `QtMainWindow` and `QtSequenceEditorWindow`.
  * Added `_choose_contrast_aa_hex()` in `seq_editor_window.py` so reading-frame amino acids never render white-on-white in light themes.
  * Retired standalone NCBI Online BLAST and UCSC Genome Browser menu/toolbar/keybinding entries while preserving browser-connector import backends and viewers.
  * Updated `docs/dev/BEHAVIOR_SPEC.md`, `docs/dev/DECISIONS.md` (`ADR-008`), `docs/dev/MODULE_INDEX.md`, `docs/USER_MANUAL.md`, and `CHANGELOG.md`.
* **Bugs & Root Causes:**
  * **Missing reading-frame amino acids:** `aa_fg_pens` used raw `fg` colors from `aa_palette` without background boxes, causing residues whose ClustalX palette uses `#ffffff` text on a dark cell background to render white-on-white on the light canvas.

## 2026-12-11 — Dev Documentation Suite & Module Index Generator
* **Goal:** Establish a durable, low-drift maintenance documentation system (`docs/dev/` + `CHANGELOG.md` + AST module index generator) to keep architecture, behaviors, decisions, and session history cohesive over long timelines.
* **Changes / Patches:**
  * Added `scripts/generate_module_index.py` (stdlib AST + JS scanner with `--check` mode) and generated `docs/dev/MODULE_INDEX.md`.
  * Created `docs/dev/PROJECT_STATE.md`, `docs/dev/BEHAVIOR_SPEC.md`, `docs/dev/DECISIONS.md`, `docs/dev/SESSION_LOG.md`, `docs/dev/RELEASE_AND_CI.md`, and `CHANGELOG.md`.
  * Refreshed `docs/ARCHITECTURE.md` and `docs/DEVELOPER_GUIDE.md` with ViennaRNA, `RNAplot`, `QtSvg`, `ncbi_gene.js`, threading ownership, and test suite notes.
  * Added `tests/test_dev_docs_and_index.py`.

## 2026-12 — ViennaRNA Local Binary Integration, `RNAplot` Engine & CI Extension Packaging
* **Goal:** Integrate the ViennaRNA Package (`RNAfold`, `RNAalifold`, `RNAcofold`, `RNAplot`) as user-installed local binaries (ADR-004), and automate Chrome/Firefox extension packaging in CI (ADR-005).
* **Changes / Patches:**
  * Added `src/pybioedit/tools/vienna_rna.py`, `src/pybioedit/ui_qt/rna_fold_dialog.py`, `tests/test_vienna_rna.py`, and installation/configuration docs in `docs/USER_MANUAL.md` and `README.md`.
  * Added `viennarna` to `EXTERNAL_TOOL_KEYS`, `tool.viennarna` shortcut, and Tools/context menu entries.
  * Upgraded `RNAplot` integration to support all 5 layout algorithms (`-t 0..4`), MFE/Centroid re-plotting in `_RnaPlotWorker`, and format flag fallback (`--output-format=svg`, `-f svg`, `-o svg`).
  * Updated `.github/workflows/build.yml` to build & upload `PyBioEdit-Browser-Extensions` on branch builds and attach Chrome `.zip` + Firefox `.xpi` to `v*` GitHub Releases.
* **Bugs & Root Causes:**
  * **`tests/test_phase3.py` failure:** `test_default_registry_contains_all_local_and_remote_tools` asserts an exact set of local plugin IDs; updated to include `"viennarna"`.
  * **`RNAcofold` falling back to arc diagram:** `RNAplot` emitted raw unescaped `&` characters from `RNAcofold` dimer sequences into SVG XML, causing `QSvgRenderer.isValid()` to fail silently. Fixed via `sanitize_rnaplot_svg()` (XML escaping + `ElementTree` validation), `&`-stripped fallback, and explicit `QtSvg` error reporting.
* **Verification:** 196 unit tests passing.

## 2026-12 — Release v1.1.0, UI Patches A/B/C & Windows 413 Fix
* **Goal:** Ship `v1.1.0` with multi-window, selection/degap, identity/conservation shading, NCBI Gene connector support, and Firefox `.xpi` packaging.
* **Changes / Patches:**
  * **Patch A:** Open-in-new-window, `Shift+Click` range selection, Degap action, grouped `QTreeWidget` keyboard shortcuts.
  * **Patch B:** Identity shading (binned gradient), conservation shading (Livingstone & Barton AMAS), Zappo & Taylor AA schemes.
  * **Patch C:** `browser-extension/translators/ncbi_gene.js`, Entrez ELink/EFetch resolver, `scripts/build_extension.py` (Chrome `.zip` + Firefox `.xpi`).
  * Tagged and pushed `v1.1.0` to trigger cross-platform CI release builds.
* **Bugs & Root Causes:**
  * **`WinError 10053` (`ConnectionAbortedError`) in `test_rejects_oversized_import_payload_with_413`:** Returning `413` without reading incoming POST bytes caused Windows Winsock to send TCP `RST` instead of `FIN`. Fixed in `connector_server.py` by draining up to 64 KiB before replying with `Connection: close` and flushing `wfile`.
  * Fixed missing imports in `alignment_canvas.py` and conservation shading visibility.
