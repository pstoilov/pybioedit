# Changelog

All notable changes to PyBioEdit are documented in this file.
Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added
* **Multiple Alignment Graphics Export:** Added **File -> Export Alignment Graphic (SVG/PDF/PNG)...** with live paginated preview, 10-residue blocks, alignment ruler, per-sequence ungapped start/end coordinates, and Color/Identity/Conservation/Dots shading.
* **Complete ViennaRNA Parameter Controls:** Reorganized `QtViennaRnaDialog` into 4 tabs (**General**, **Thermo**, **Algo / Plot**, **Advanced**) exposing all `RNAfold`/`RNAalifold`/`RNAcofold` options with mode-aware controls, **Reset Defaults**, and a live CLI command preview.
* **ViennaRNA Local Integration:** Added `ViennaRnaTool` (`RNAfold`, `RNAalifold`, `RNAcofold`, `RNAplot`) with auto-discovery, `Preferences -> External Tools & APIs -> viennarna`, interactive `QtViennaRnaDialog` (5 `RNAplot` layouts `-t 0..4`, MFE/Centroid re-plotting, SVG/PNG export, native arc-diagram fallback, one-click stem annotation), and user installation docs.
* **CI Extension Packaging:** Added automatic Chrome `.zip` and Firefox `.xpi` builds to `.github/workflows/build.yml` (uploaded as `PyBioEdit-Browser-Extensions` on branch builds and attached to `v*` GitHub Releases).
* **Developer Documentation Suite:** Added `docs/dev/` (`PROJECT_STATE.md`, `MODULE_INDEX.md`, `BEHAVIOR_SPEC.md`, `DECISIONS.md`, `SESSION_LOG.md`, `RELEASE_AND_CI.md`) and `scripts/generate_module_index.py`.

### Changed
* **Inline Sequence Renaming:** Slow double-clicking a selected sequence name or choosing **Rename Sequence...** now edits the name inline in the sequence pane.
* **Unsaved Changes Confirmation:** Closing a modified alignment or sequence editor window now prompts **Save**, **Ignore**, or **Cancel**.
* **Retired Standalone Online BLAST & UCSC UI:** Removed standalone menu/toolbar entries for Online BLAST and UCSC Genome Browser; both workflows remain supported via the PyBioEdit Browser Connector extension.

### Fixed
* Fixed reading-frame translation rows in the Sequence Editor hiding amino acids whose palette foreground color matched the light canvas background.
* Escaped bare `&` characters in `RNAplot` SVG XML output from `RNAcofold` dimers and added XML validation with fallback so `QtSvg` renders dimer plots reliably.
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
