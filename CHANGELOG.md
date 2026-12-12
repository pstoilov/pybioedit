# Changelog

All notable changes to PyBioEdit are documented in this file.
Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added
* **ViennaRNA Local Integration:** Added `ViennaRnaTool` (`RNAfold`, `RNAalifold`, `RNAcofold`, `RNAplot`) with auto-discovery, `Preferences -> External Tools & APIs -> viennarna`, interactive `QtViennaRnaDialog` (5 `RNAplot` layouts `-t 0..4`, MFE/Centroid re-plotting, SVG/PNG export, native arc-diagram fallback, one-click stem annotation), and user installation docs.
* **CI Extension Packaging:** Added automatic Chrome `.zip` and Firefox `.xpi` builds to `.github/workflows/build.yml` (uploaded as `PyBioEdit-Browser-Extensions` on branch builds and attached to `v*` GitHub Releases).
* **Developer Documentation Suite:** Added `docs/dev/` (`PROJECT_STATE.md`, `MODULE_INDEX.md`, `BEHAVIOR_SPEC.md`, `DECISIONS.md`, `SESSION_LOG.md`, `RELEASE_AND_CI.md`) and `scripts/generate_module_index.py`.

### Fixed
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
