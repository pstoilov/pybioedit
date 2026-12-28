# PyBioEdit — Agent & Development Guidelines

PyBioEdit is a cross-platform sequence alignment, molecular cloning, and Sanger chromatogram desktop application (Python 3.10+, PySide6/Qt6) paired with a Manifest V3 browser connector extension (`browser-extension/`).

---

## 1. Session Startup Protocol

Before making non-trivial architectural or feature changes, read:
1. `docs/dev/PROJECT_STATE.md` — current release baseline, subsystem health, and priorities.
2. `docs/dev/SESSION_LOG.md` (top 1–2 entries) — recent changes, bug root causes, and open follow-ups.
3. `docs/dev/DECISIONS.md` — settled Architecture Decision Records (do not reverse without explicit user approval).
4. `docs/dev/BEHAVIOR_SPEC.md` (relevant subsystem section) — behavioral contracts and regression test links.
5. `docs/dev/plans/README.md` (and the specific `docs/dev/plans/NNN-*.md` plan) when working on roadmap features.

Use `docs/dev/MODULE_INDEX.md` (auto-generated—never hand-edit) to locate modules and public symbols quickly.

---

## 2. Hard Architectural Invariants

* **Qt-Free Core (ADR-001):** Never import `PySide6` in `src/pybioedit/models/`, `src/pybioedit/io/`, `src/pybioedit/controllers/`, or `src/pybioedit/tools/`. Enforced by `tests/test_phase6_decoupling_phase1.py`.
* **Browser Connector Security (ADR-002):** `ConnectorServer` must bind strictly to `127.0.0.1`, validate `Host` (`127.0.0.1` / `localhost`), require `X-PyBioEdit-Connector: 1`, restrict CORS to `chrome-extension://` and `moz-extension://`, and preserve the 25 MiB body limit with the 64 KiB Windows Winsock drain before returning `413`.
* **External Tool Packaging (ADR-003, ADR-004):** Only MUSCLE v5.3 is bundled in CI. MAFFT, Clustal Omega, BLAST+, pLannotate, and ViennaRNA remain user-installed local CLI tools.
* **Single Extension Source (ADR-006):** Maintain one Chromium MV3 source tree in `browser-extension/`. Never duplicate Firefox files; `scripts/build_extension.py` handles the Firefox `.xpi` manifest transform.
* **Non-Modal Background Workers (ADR-007):** Run long-running bioinformatics tools in `QThread` workers with `threading.Event` cancellation inside non-modal windows/dialogs.
* **No Standalone Online BLAST / UCSC Forms (ADR-008):** Keep Online BLAST and UCSC workflows routed through the Browser Connector rather than re-adding standalone Qt web forms.
* **Keep Large UI Files Bounded:** Avoid growing `src/pybioedit/ui_qt/main_window.py`, `tool_dialogs.py`, or `seq_editor_window.py`. Extract new dialogs and features into dedicated modules (following `rna_fold_dialog.py`).
* **Registry & Keybinding Parity:**
  * Adding a tool plugin to `create_default_tool_registry()` (`src/pybioedit/tools/__init__.py`) requires updating `test_default_registry_contains_all_local_and_remote_tools` in `tests/test_phase3.py`.
  * Adding an action ID to `ACTION_LABELS` in `src/pybioedit/config/keybindings.py` requires placing it in `ACTION_GROUPS` (checked by `tests/test_ui_patch_a.py`).

---

## 3. Commands & Verification

Prefer the project virtual environment (`.venv`) when running Python commands:

* **Full test suite (Windows PowerShell):**
  ```powershell
  .\.venv\Scripts\python.exe -m pytest -v
  ```
* **Stdlib `unittest` runner (Windows PowerShell):**
  ```powershell
  $env:PYTHONPATH="src"; .\.venv\Scripts\python.exe -m unittest discover -s tests -v
  ```
* **Targeted doc & index check:**
  ```powershell
  .\.venv\Scripts\python.exe scripts/generate_module_index.py --check
  .\.venv\Scripts\python.exe -m pytest tests/test_dev_docs_and_index.py -v
  ```
* **Regenerate `docs/dev/MODULE_INDEX.md`** after adding, renaming, or refactoring any `.py` or `.js` module, class, or public function:
  ```powershell
  .\.venv\Scripts\python.exe scripts/generate_module_index.py
  ```
* **Package Chrome + Firefox extensions** (never commit `dist/` — ADR-005):
  ```powershell
  .\.venv\Scripts\python.exe scripts/build_extension.py --out-dir dist
  ```

---

## 4. Workspace Skills & Documentation Rituals

Project runbooks are installed as workspace skills under `.agents/skills/`:
* **`session-handoff`** — end-of-session index refresh, full test verification, and `docs/dev/` + `CHANGELOG.md` updates.
* **`release-prep`** — version alignment, extension packaging, changelog promotion, tagging, and store checklists.
* **`extend-pybioedit`** — step-by-step checklists for adding a new tool plugin or browser connector translator.

For full documentation ownership rules, see `docs/dev/DOC_QUICK_REF.md` and `docs/dev/DOC_MAINTENANCE_GUIDE.md`.
