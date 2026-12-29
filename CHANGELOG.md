# Changelog

All notable changes to PyBioEdit are documented in this file.
Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

## [1.3.0] - 2026-12-29

### Added
* **Site-Specific Recombination — Cre / Flp / Dre / VCre (Plan 003):** Added a pure-Python intramolecular recombination engine (`models/recombination.py`) and non-modal **Tools -> Site-Specific Recombination...** window (`ui_qt/recombination_dialog.py`, also wired into Sequence Editor and Plasmid Map) supporting **Cre** (`loxP`, `lox2272`, `lox511`, `lox5171`, `lox71`, `lox66`, `lox72`), **Flp** (`FRT-48`, `FRT`, `F3`, `F5`), **Dre** (`roxP`/`rox`, `rox12`), and **VCre** (`VloxP`, `Vlox2272`), circular wrap-around, arm mismatch tolerance, **Site Annotation Audit & One-Click Repair**, four reaction modes (**Single Recombinase** with FLEx/DIO & 3-loxP cascades, **Ordered Sequence** such as `Flp -> Cre`, **Compare Combinations** with order-dependence detection on interleaved sites, and **Explicit Site Pair**), optional circular episomes, biology-aware annotation propagation, `lox72` biological reversal caveat, and direct **Send Alleles to Virtual PCR...** handoff into Genotyping mode.
* **Virtual PCR Workflow & Gel Simulation (Plan 001):** Added a pure-Python PCR engine (`models/pcr.py`), shared genomic transcript splicing module (`models/splicing.py`), and unified **Tools -> Virtual PCR...** window (`ui_qt/pcr_window.py`, `ui_qt/pcr_widgets.py`, also wired into Sequence Editor and Plasmid Map) supporting **Simple PCR** (separate lanes per Primer Set / primer pair), **Nested PCR**, **Genotyping** (`Sample × Primer Set` with WT/Het/Hom + NTC presets and co-migration `(Nx)` flagging), **Overlap Extension (SOE) PCR**, and **Spliced / Exon & cDNA PCR (RT-PCR)** with multi-primer (2+) sets, Primer3 `[Set#N]` auto-grouping, **Open Spliced...** transcript export, **RevComp** primer button, and a compact 2-tab **Setup / Parameters** left panel.
* **Extract Spliced Transcripts & Extract Exons:** Added **Sequence -> Extract Spliced Transcripts...** and **Sequence -> Extract Exons from Transcripts...** (`models/splicing.py`, `ui_qt/transcript_extract_dialog.py`, also in the row context menu and Sequence Editor toolbar) to extract all or selected annotated transcripts (introns spliced out) or individual exons in **5'→3' sense orientation** (numbered 1..N along transcription with transcript ID and genomic coordinate annotations) into a new or current window, with an informative notice when no transcript annotations exist.
* **Open Recent Files (`File -> Open Recent`):** Added persistent recent-file history (`UserPreferences.recent_files`, up to 12 deduplicated paths synced across open windows) with missing-file pruning and **Clear Recent Files**.
* **Official Store Distribution:** Published PyBioEdit to the [Microsoft Store](https://apps.microsoft.com/detail/9n4lbfb9qgvk?hl=en-US&gl=US) and **PyBioEdit Connector** to the [Chrome Web Store](https://chromewebstore.google.com/detail/pybioedit-connector/epfagpjdibpkjinldpejommoalpljlkj) and [Firefox Add-ons](https://addons.mozilla.org/en-US/firefox/addon/pybioedit-connector/).
* **Cross-Platform File Associations & `.fsa` Support:** Expanded Windows MSIX file associations (25 extensions, including `.fsa`, `.fas`, `.genbank`, `.embl`, `.emb`, `.fq`, `.fastq`, `.sth`), added `.fsa` to the FASTA format registry and Open/Import dialogs, added a Linux XDG desktop/MIME installer (`scripts/install_linux_desktop.sh`), and added macOS `Info.plist` `CFBundleDocumentTypes` injection (`scripts/patch_macos_plist.py`) plus `QFileOpenEvent` handling.

### Changed
* **Independent Top-Level Tool Windows:** Full tool and viewer windows (Sequence Editor, Plasmid Map, Virtual PCR, Site-Specific Recombination, Restriction Digest, Digest Comparison, Trace Viewer, Primer3, ViennaRNA, Contig Assembly, Six-Frame, Entropy Plot, Print Export, Tool Job Runner) now open as independent top-level windows (`parent=None`) so the originating alignment/sequence window can be freely raised on top and used to launch additional tools concurrently.
* **Virtual PCR Nested Product Gel Suppression:** When a multi-primer set produces strictly nested amplicons on the same template/isoform within a lane, only the shortest dominant product is rendered on the gel while larger outcompeted products remain listed and clearly flagged (`[Nested]`) in the amplicons table.
* **UI Module Organization:** Extracted `ui_qt/pcr_widgets.py`, `ui_qt/entropy_dialog.py`, and `ui_qt/annotation_dialog.py` from `pcr_window.py`, `main_window.py`, and `seq_editor_window.py` to improve maintainability.

### Fixed
* **Sequence Editor Search Pop-Up (`Ctrl+F` / Find Motif):** Fixed missing `self.seq_type` initialization on `QtSequenceEditorWindow` that prevented `QtFindDialog` from opening in the Sequence Editor.
* **Main Window & Primer3 `Shift+Click` Selection:** Fixed swapped `(r0, c0, r1, c1)` tuple assignment in `QtAlignmentCanvas.mousePressEvent()` so `Shift+Click` selects the exact rectangular `(r0, r1, c0, c1)` region (including internal gaps, while omitting shorter sequences with no characters in the block), and added `Shift+Click` range selection to the Primer3 sequence selector (`_QtReadOnlySequenceSelector`).
* **Primer3 `SEQUENCE_TARGET` Flanking, Interval Lists & Last-Row Annotations:** Fixed `QtPrimer3MainTab` storing `(start, length)` instead of 1-based `(start, end)` for Targets/Excluded/Included regions, serialized interval lists cleanly for `primer3-py` (fixing `SEQUENCE_EXCLUDED_REGION` parsing errors), and updated `_QtReadOnlySequenceSelector._sync_scrollbars()` to account for stacked annotation lanes so the last sequence row's annotations are never clipped.
* **GenBank `mRNA`/`transcript` Qualifiers & SnapGene Intron Gaps:** Preserved `mRNA`/`transcript` categories and feature qualifiers in `parse_genbank()` (with case-insensitive `complement(` parsing) and skipped SnapGene `<Segment type="gap"/>` intron connectors in `parse_snapgene_bytes()`.
* **Direct Launch of Sanger Traces (`.ab1`/`.abi`/`.scf`):** Updated `launch_qt_app()` so opening or double-clicking `.ab1`, `.abi`, or `.scf` files from the OS file manager opens them directly in the Sanger Trace Viewer via `load_chromatogram_file()` instead of passing them to `read_sequence_file()`.
* **Browser Connector Protein Molecule Detection & NCBI BLAST:** Fixed protein sequences loaded from FASTA and alignment files being reported to the browser extension as `"dna"` (`_connector_record_molecule()`), skipped redundant molecule-mismatch warnings on NCBI BLAST (`injectMolecule: "any"`), and updated Firefox extension packaging metadata (`strict_min_version: 142.0`, `data_collection_permissions`).

## [1.2.0] - 2026-12-15

### Added
* **Microsoft Store MSIX Packaging & DPI Manifest:** Added `packaging/msix/AppxManifest.xml.template`, `scripts/build_msix.py`, `packaging/windows/PyBioEdit.exe.manifest` (`PerMonitorV2`), and automated Windows MSIX builds in `.github/workflows/build.yml`.
* **GPLv3 License & Privacy Policy:** Added GNU GPL v3 (`LICENSE`, `GPL-3.0-or-later` in `pyproject.toml`) and `docs/PRIVACY.md` covering both PyBioEdit and the PyBioEdit Connector browser extension.
* **Custom App & Theme-Aware Action Icons:** Bundled cross-platform application icons and custom 24×24 theme-aware SVG icons (`tool.digest`, `tool.viennarna`, `seq.revcomp`, etc.), wired across File/Sequence/Tools menus, the sequence row context menu, and child window toolbars with live light/dark theme refresh.
* **Trace Viewer In-Place Drag-and-Drop & Unsaved-Edit Protection:** Enabled Wayland-safe drag-and-drop on `QtChromatogramWindow` (`load_trace_path()`) so dropping `.ab1`/`.abi`/`.scf` files replaces the active chromatogram in place, with dirty `*` title tracking and confirmation dialogs before discarding unsaved base edits or trims on trace replacement or window close (`closeEvent`).
* **Browser Connector Replace / Append & Selected BLAST Hits:** Added **Replace** and **Append** buttons for multi-FASTA web forms (NCBI BLAST, UCSC BLAT) and support for importing only checked alignments from NCBI BLAST result pages.
* **Auto Sequence-Type Detection & Toolbar Color Scheme Selector:** Opening/importing files now infers DNA vs. AA automatically and filters the new toolbar Color Scheme pulldown accordingly.
* **BLAST Subject Size Column:** Added `Subj Len` to the BLAST results table.
* **Multiple Alignment Graphics Export:** Added **File -> Export Alignment Graphic (SVG/PDF/PNG)...** with live paginated preview, 10-residue blocks, alignment ruler, per-sequence ungapped start/end coordinates, and Color/Identity/Conservation/Dots shading.
* **Complete ViennaRNA Parameter Controls:** Reorganized `QtViennaRnaDialog` into 4 tabs (**General**, **Thermo**, **Algo / Plot**, **Advanced**) exposing all `RNAfold`/`RNAalifold`/`RNAcofold` options with mode-aware controls, **Reset Defaults**, and a live CLI command preview.
* **ViennaRNA Local Integration:** Added `ViennaRnaTool` (`RNAfold`, `RNAalifold`, `RNAcofold`, `RNAplot`) with auto-discovery, `Preferences -> External Tools & APIs -> viennarna`, interactive `QtViennaRnaDialog` (5 `RNAplot` layouts `-t 0..4`, MFE/Centroid re-plotting, SVG/PNG export, native arc-diagram fallback, one-click stem annotation), and user installation docs.
* **CI Extension Packaging:** Added automatic Chrome `.zip` and Firefox `.xpi` builds to `.github/workflows/build.yml` (uploaded as `PyBioEdit-Browser-Extensions` on branch builds and attached to `v*` GitHub Releases).
* **Developer Documentation Suite:** Added `docs/dev/` (`PROJECT_STATE.md`, `MODULE_INDEX.md`, `BEHAVIOR_SPEC.md`, `DECISIONS.md`, `SESSION_LOG.md`, `RELEASE_AND_CI.md`) and `scripts/generate_module_index.py`.

### Changed
* **Reuse-If-Empty Window:** Opening files, Browser Connector imports, tool results, aligner outputs, and contig assemblies now reuse an untouched empty window in place instead of spawning a second window.
* **Inline Sequence Renaming:** Slow double-clicking a selected sequence name or choosing **Rename Sequence...** now edits the name inline in the sequence pane.
* **Unsaved Changes Confirmation:** Closing a modified alignment or sequence editor window now prompts **Save**, **Ignore**, or **Cancel**.
* **Retired Standalone Online BLAST & UCSC UI:** Removed standalone menu/toolbar entries for Online BLAST and UCSC Genome Browser; both workflows remain supported via the PyBioEdit Browser Connector extension.

### Fixed
* **Main Window Drag-and-Drop:** Enabled `setAcceptDrops(True)` and implemented `dragEnterEvent` / `dropEvent` on `QtMainWindow` so dropping sequence files appends them to the target window and dropping `.ab1`/`.abi`/`.scf` files opens the Sanger Trace Viewer.
* **Alignment Graphics Export:** Fixed Conservation shading to use variable color-scheme shading matching the main window, added `Size -`/`Size +` font controls, made 10-residue blocks dynamically fill page width, and defaulted export to selected sequences only.
* **RNAfold DNA/RNA Preservation:** Stopped converting `T` to `U` in `sanitize_rna_sequence()` so users can fold unaltered DNA or RNA sequences.
* **BLAST Subject Retrieval Hang:** Automatically fetches a flanked `seq_start`..`seq_stop` subregion (±5 kb) for genomic subjects >250 kb instead of downloading multi-megabase chromosome GenBank files.
* Fixed reading-frame translation rows in the Sequence Editor hiding amino acids whose palette foreground color matched the light canvas background.
* Escaped bare `&` characters in `RNAplot` SVG XML output from `RNAcofold` dimers and added XML validation with fallback so `QtSvg` renders dimer plots reliably.
* **Trace Drag-and-Drop on Main Window:** Fixed `.ab1`/`.abi`/`.scf` drops onto `QtMainWindow` by delegating to `_open_chrom_window()` instead of the missing `_append_from_trace` attribute.
* **Toolbar Icon Consistency:** Fixed mismatched toolbar icon keys in Plasmid Map (`tool.digest`), Trace Viewer (`seq.revcomp`), and Sequence Editor (`edit.find`).
* **Release Version Alignment:** Synchronized version `1.2.0` across `pyproject.toml`, `src/pybioedit/__init__.py`, and `browser-extension/manifest.json`.
* Updated `tests/test_phase3.py` local plugin registry test for `viennarna`.

## [1.1.0]

### Added
* **UI Patch A:** Open-in-new-window, `Shift+Click` range selection, Degap action, and grouped `QTreeWidget` keyboard shortcuts editor.
* **UI Patch B:** Identity shading (binned gradient), conservation shading (Livingstone & Barton AMAS algorithm), and Zappo/Taylor amino acid color schemes.
* **Patch C:** NCBI Gene browser translator (`ncbi_gene.js`), Entrez ELink/EFetch resolver, and `scripts/build_extension.py` for Chrome `.zip` and Firefox `.xpi` packaging.

### Fixed
* Fixed `WinError 10053` (`ConnectionAbortedError`) on Windows when `ConnectorServer` returned `413 Payload Too Large` by draining buffered request bytes and sending `Connection: close`.
* Resolved missing imports in `alignment_canvas.py` and conservation shading visibility issues.

## [1.0.2]

### Fixed
* Cross-platform packaging, build stability, and connector refinements.

## [1.0.0]

### Added
* Initial PySide6 (Qt6) cross-platform release with alignment editor, Sanger trace viewer/editor, plasmid maps, restriction digest/virtual gel simulation, Primer3 design, local/remote BLAST, UCSC/Ensembl/UniProt/Addgene browser connector, and automated CI builds.
