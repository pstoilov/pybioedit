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
