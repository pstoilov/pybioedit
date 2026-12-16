# PyBioEdit — Module & UI Behavior Specification

This document defines the **current and expected behaviors**, invariants, and edge cases of PyBioEdit's core modules and UI windows, anchored to their regression tests.

---

## 1. Alignment Canvas & Main Window (`ui_qt/main_window.py`, `ui_qt/alignment_canvas.py`, `controllers/alignment_controller.py`)

* **Expected Behavior:**
  * Supports **Edit** mode (type/insert residues & gaps) and **Slide** mode (drag sequences across gaps), with row locking preventing accidental edits on locked rows.
  * **Selection:** Click selects a row; `Ctrl+Click` toggles rows; `Shift+Click` selects a contiguous row range anchored to the last clicked row.
  * **Shading Modes:** `Color` (residue chemistry/ABI), `Identity` (binned gradient against reference/consensus), `Conservation` (Livingstone & Barton AMAS physicochemical conservation), and `Dots` (dots for matches to reference).
  * **Auto-Detect Sequence Type & Toolbar Color Scheme:** Opening or importing sequences automatically infers `DNA` vs `AA` via `infer_sequence_type()`, updates the toolbar type selector, and populates the toolbar **Color Scheme** pulldown with the matching nucleotide or amino acid schemes.
  * **AA Color Schemes:** Includes ClustalX/Chemical, Dark Mode ClustalX, Zappo, and Taylor.
  * **Degap Action:** Removes gap characters (`-`, `.`) from selected sequences as a single undoable operation; no-op if no gaps exist.
  * **Multi-Window & Reuse-If-Empty:** Opening files (**File -> Open**), Browser Connector imports, tool dialog *Open in New Window* results, local aligner outputs, and Contig Assembly results reuse the current `QtMainWindow` in place via `open_records_or_reuse()` when `_is_empty_window()` is `True` (no records, `current_file is None`, empty `undo_stack`, not `is_dirty`), and open a new window otherwise. **File -> New Empty Alignment**, **File -> Import Sequences**, tool *Append* actions, and Sanger trace windows are unaffected.
  * **Drag-and-Drop:** `QtMainWindow` enables `setAcceptDrops(True)` and implements `dragEnterEvent()` / `dropEvent()`; dropping sequence files appends them into the target window (with undo support and auto-type detection if empty), while dropping `.ab1`/`.abi`/`.scf` files opens them in the Sanger Trace Viewer.
  * **Inline Sequence Rename:** Slow double-click on a selected sequence name in the name gutter, or choosing **Rename Sequence...** from the context/Edit menu, opens an inline `QLineEdit` directly over the name cell (`Enter` commits with undo; `Esc` cancels; fast double-click still opens the Sequence Editor).
  * **Unsaved Changes Prompt:** Closing a `QtMainWindow` or `QtSequenceEditorWindow` with `controller.is_dirty == True` prompts **Save**, **Ignore**, or **Cancel**.
  * **Undo/Redo:** All destructive sequence or annotation edits must call `controller.push_undo()` before mutating records (which marks `is_dirty = True`).
* **Known Caveats:**
  * Very large alignments (>500 rows x >20k cols) rely on viewport culling in `alignment_canvas.py`; avoid per-cell Python allocations inside `paintEvent`.
  * **Alignment Graphics Export (`io/alignment_export.py`, `ui_qt/alignment_print_window.py`):** Exports paginated vector SVG, PDF, and PNG figures of selected (or all) alignment sequences with Color/Identity/Conservation (variable color-scheme alpha blending matching `alignment_canvas.py`) or Dot-masked shading, dynamic 10-residue blocks filling the page width, `Size -`/`Size +` font controls, top alignment position ruler, and per-sequence ungapped start/end coordinates on every line.
* **Regression Tests:** `tests/test_patch2_alignment_export.py`, `tests/test_ui_patch_a.py`, `tests/test_ui_patch_b.py`, `tests/test_phase6_alignment_controller.py`, `tests/test_phase6_qt_consensus_ref_v88.py`, `tests/test_phase6_qt_theme_and_cursor_v85.py`.

---

## 2. Sequence Editor, Plasmid Map, Digest/Gel & Trace Windows

* **Sequence Editor (`ui_qt/seq_editor_window.py`, `controllers/seq_editor_controller.py`):**
  * Non-modal single-sequence editor with live feature tracks, 3/6-frame translation rows (contrast-checked against `canvas_bg` via `_choose_contrast_aa_hex()` so no residues render white-on-white), restriction cut overlays, find/replace, and unsaved-changes close prompt.
* **Plasmid / Feature Map (`ui_qt/plasmid_map_window.py`, `models/map_layout.py`, `io/plasmid_export.py`):**
  * Automatically adapts between circular and linear layout based on `SequenceRecord.topology`; exports vector SVG/PDF/PNG.
* **Restriction Digest & Virtual Gel (`ui_qt/digest_window.py`, `digest_compare_window.py`, `gel_canvas.py`, `models/restriction.py`, `models/gel.py`):**
  * Supports circular wrap-around cuts, custom enzyme sets, cross-construct digest comparison, DNA ladders, and Southern blot probe overlays.
* **Sanger Trace Viewer (`ui_qt/trace_window.py`, `controllers/trace_controller.py`, `io/trace_io.py`, `variant_caller.py`):**
  * Parses binary ABIF (`.ab1`/`.abi`) and Staden SCF (v2/v3), renders 4-channel chromatograms with Phred quality bars, supports interactive IUPAC base-call editing, quality end-trimming, reverse-complement, variant calling, and SCF v3 export.
  * Supports Wayland-safe drag-and-drop (`load_trace_path()`) to replace the active chromatogram in place when a `.ab1`/`.abi`/`.scf` file is dropped onto the Trace Viewer, tracks unsaved base edits/trims with a `*` title indicator, and prompts via `_confirm_discard_changes()` before replacing the trace or closing (`closeEvent`) when dirty.
* **Regression Tests:** `tests/test_phase2.py`, `tests/test_phase7_plasmid_map_v90.py`, `tests/test_phase7_restriction_selector_v89.py`, `tests/test_phase8_gel_and_digest_v102.py`, `tests/test_phase8_digest_compare_v103.py`, `tests/test_phase6_qt_trace_parity_v77.py`, `tests/test_drag_and_drop.py`.

---

## 3. Local & Remote Bioinformatics Tools (`tools/`, `ui_qt/tool_dialogs.py`, `ui_qt/primer3_dialog.py`, `ui_qt/rna_fold_dialog.py`)

* **General Contract:**
  * All local CLI and remote REST plugins inherit `BaseToolPlugin` (or `BaseLocalTool`) and are registered in `create_default_tool_registry()` (`tools/__init__.py`).
  * Subprocesses run via `run_cancellable_subprocess()` with `shell=False`, concurrent stdout/stderr draining, `threading.Event` cancellation, and `CREATE_NO_WINDOW` on Windows.
  * Tool dialogs run jobs in background `QThread` workers so the Qt UI remains responsive and cancellable.
* **ViennaRNA (`tools/vienna_rna.py`, `ui_qt/rna_fold_dialog.py`):**
  * **Binary Discovery:** Checks `preferences.tool_paths["viennarna"]` (accepting either the ViennaRNA install/`bin` folder or any ViennaRNA executable and resolving sibling binaries automatically), then `pybioedit/bin`, `PATH`, and OS defaults (including `C:\Program Files (x86)\ViennaRNA Package` and `C:\Program Files\ViennaRNA Package` on Windows).
  * **Unaltered DNA/RNA Input:** `sanitize_rna_sequence()` preserves both `T` and `U` bases without converting `T -> U`, allowing users to fold either RNA or DNA (with DNA parameter files).
  * **Modes & Parameters:** `RNAfold`, `RNAalifold`, and `RNAcofold` configured via `RnaFoldOptions.build_cli_args()` and a 4-tab parameter panel (**General**, **Thermo**, **Algo / Plot**, **Advanced**) with mode-aware control enabling, **Reset Defaults**, and a live CLI command preview.
  * **2D Plotting (`RNAplot`):** Invokes `RNAplot` with layout `-t <0..4>` (`0` Simple Radial, `1` Naview, `2` Circular, `3` RNAturtle, `4` RNApuffer) and format flag fallback (`--output-format=svg` -> `-f svg` -> `-o svg`).
  * **SVG Sanitization & Fallback:** `sanitize_rnaplot_svg()` escapes bare `&` (common in `RNAcofold` SVGs) and validates XML via `ElementTree`. If `&`-containing input still fails, `run_rnaplot_svg()` retries with `&` stripped. If `RNAplot` or `QtSvg` is unavailable, `_StructurePreviewWidget` renders a native `QPainter` base-pair arc diagram with the exact diagnostic reason.
  * **Re-plot & Annotations:** Users can switch between `MFE` and `Centroid` structures and re-plot in a background `_RnaPlotWorker` without re-folding, export SVG/PNG, or add predicted stems as `SequenceAnnotation`s (5' `+` arm and 3' `-` arm).
* **Remote REST Clients (`tools/remote/`):**
  * Standalone **NCBI Online BLAST** and **UCSC Genome Browser** menu/toolbar dialogs are retired (ADR-008); both backends remain active for the **Browser Connector** extension.
  * Share `http_client.py` and `ssl_context.py` (with `verify_ssl=True` default and Windows cert-store fallback).
  * **NCBI BLAST Import:** Displays a `Subj Len` column (`<Hit_len>`) in the results table, and automatically fetches a flanked `seq_start`..`seq_stop` subregion (±5 kb) for subjects exceeding 250 kb so retrieval does not hang on chromosome-scale GenBank records.
  * NCBI Gene imports resolve Gene IDs via ELink/EFetch into RefSeq/GenBank nucleotide records.
  * UCSC imports filter continuous per-base tracks (`phastCons*`, `phyloP*`, `multiz*`, `.bigWig`, `.wig`, `bedGraph`) and support per-track score range filtering and UCSC/Uniform color modes.
* **Regression Tests:** `tests/test_phase3.py`, `tests/test_vienna_rna.py`, `tests/test_phase8_primer3_stats_v110.py`, `tests/test_phase8_milestone_a_aligners_v115.py`, `tests/test_ucsc_import_features.py`, `tests/test_connector_ensembl_uniprot.py`, `tests/test_connector_entrez_addgene.py`, `tests/test_connector_ncbi_gene_and_firefox.py`.

---

## 4. Browser Connector Protocol & Security (`connector_server.py`, `connector_qt.py`, `connector_imports.py`, `browser-extension/`)

* **Endpoints (bound strictly to `127.0.0.1:27182`):**
  * `GET /api/v1/health`: Returns app version, API version, and capability list.
  * `GET /api/v1/selection`: Returns active/selected sequence(s) and open document list for the popup picker.
  * `POST /api/v1/import`: Validates JSON envelope (`source`, `payload`), translates via `connector_imports.build_import_job_spec()`, and emits a Qt signal on `ConnectorBridge` to execute on the main thread.
  * **Replace / Append Injection:** Translators for multi-FASTA pages (`ncbi_blast`, `ucsc`) advertise `supportsMultiple: true`; the popup displays **Replace** and **Append** buttons using `PyBioEditTranslatorUtils.applyTextareaValue()`.
  * **Selected BLAST Hits Import:** `ncbi_blast.js` reads checked result checkboxes (`selected_accessions`) and `NcbiBlastOnlineTool` filters the returned BLAST XML via `filter_blast_xml_by_accessions()` when non-empty.
* **Security & Reliability Invariants:**
  * Rejects non-loopback `Host` headers (DNS rebinding protection), requires `X-PyBioEdit-Connector: 1` on non-`OPTIONS` requests, and restricts CORS `Origin` to `chrome-extension://` and `moz-extension://`.
  * **Oversized Payloads (`413`):** Requests exceeding `MAX_IMPORT_BODY_BYTES` (25 MiB) drain up to 64 KiB of unread request body and send `Connection: close` before closing, preventing Windows Winsock `WinError 10053` TCP `RST` aborts.
  * Extension `FETCH_REMOTE` restricts authenticated `credentials: "include"` fetches to `addgene.org` via `ALLOWED_FETCH_REMOTE_RE`; popup/content scripts never inject untrusted remote data via `innerHTML`.
* **Regression Tests:** `tests/test_connector_server.py`, `tests/test_connector_qt.py`, `tests/test_connector_imports.py`, `tests/test_security_and_http_client.py`.

---

## 5. Preferences, Themes & Keybindings (`config/`, `ui_qt/preferences_dialog.py`)

* **Expected Behavior:**
  * Persisted to `~/.pybioedit/preferences.json` (overridable via `PYBIOEDIT_CONFIG_DIR`).
  * `EXTERNAL_TOOL_KEYS` defines all configurable local tool paths (`clustalo`, `mafft`, `muscle`, `blastn`, `makeblastdb`, `primer3_core`, `plannotate`, `viennarna`).
  * Shortcuts tab uses a grouped `QTreeWidget` driven by `ACTION_GROUPS` and `ACTION_LABELS` in `config/keybindings.py`; every action in `ACTION_LABELS` must belong to a group in `ACTION_GROUPS`.
* **Regression Tests:** `tests/test_ui_patch_a.py`, `tests/test_phase6_decoupling_phase1.py`, `tests/test_phase4_hidpi_scaling.py`.
