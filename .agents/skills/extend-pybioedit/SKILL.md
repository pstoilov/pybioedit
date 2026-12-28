---
name: extend-pybioedit
description: >-
  Checklist for adding a new local/remote bioinformatics tool plugin or a new
  browser connector website translator in PyBioEdit. Use when implementing a
  new tool under src/pybioedit/tools/ or a new site translator under
  browser-extension/translators/.
---

# Extending PyBioEdit (Tool Plugins & Browser Translators)

Reference: `docs/DEVELOPER_GUIDE.md` and `docs/dev/DECISIONS.md`.

## A. Adding a Local or Remote Tool Plugin

1. **Create the tool module (Qt-free per ADR-001):**
   * Local CLI tool: `src/pybioedit/tools/<tool_name>.py` (subclass `BaseLocalTool` or `BaseToolPlugin`).
   * Remote REST tool: `src/pybioedit/tools/remote/<tool_name>.py` and reuse helpers from `pybioedit.tools.remote.http_client` (`make_json_requester`, `make_text_requester`, `make_bytes_requester`, `normalize_id_list`).
   * Honor `cancel_event` (`ToolCancelledError`) and `progress_cb` inside `run()`.

2. **Register the tool:**
   * Register it in `create_default_tool_registry()` inside `src/pybioedit/tools/__init__.py`.
   * Update the exact tool ID assertions in `tests/test_phase3.py` (`test_default_registry_contains_all_local_and_remote_tools`).

3. **Wire UI (if adding a dialog/action):**
   * Put new dialogs in a dedicated module under `src/pybioedit/ui_qt/` rather than expanding `main_window.py` or `tool_dialogs.py`.
   * Run long jobs in non-modal windows with `QThread` workers (ADR-007).
   * If adding a keybound action to `ACTION_LABELS` in `src/pybioedit/config/keybindings.py`, also add it to `ACTION_GROUPS` (verified by `tests/test_ui_patch_a.py`).

4. **Update docs & verify:**
   * Document the behavioral contract and test file in `docs/dev/BEHAVIOR_SPEC.md`.
   * If user-installed binaries are required (ADR-003), document installation and Preferences paths in `docs/USER_MANUAL.md`.
   * Regenerate `docs/dev/MODULE_INDEX.md` and run `pytest -v`.

---

## B. Adding a Browser Connector Website Translator

1. **Add `browser-extension/translators/<site>.js`:**
   * Push a translator object onto `globalThis.PyBioEditTranslators` with `id`, `label`, `badge`, `matches(url)`, `detect(doc, url)`, `inject(doc, selection)`, and `extract(doc, url)`.
   * Reuse `globalThis.PyBioEditTranslatorUtils` from `browser-extension/translators/common.js`.

2. **Register in `browser-extension/manifest.json`:**
   * Add URL match patterns to `content_scripts[0].matches`.
   * Add `"translators/<site>.js"` to `content_scripts[0].js` **after** `"translators/common.js"` and **before** `"content.js"`.
   * Keep Firefox compatibility automatic via `scripts/build_extension.py` (ADR-006).

3. **Map the import payload in Python:**
   * Handle `source == "<site>"` in `build_import_job_spec()` inside `src/pybioedit/connector_imports.py` and return `(tool_id, ToolJobSpec(...), label)`.

4. **Verify:**
   * Add/update connector tests (e.g., `tests/test_connector_qt.py`, `tests/test_connector_ncbi_gene_and_firefox.py`).
   * Run `.\.venv\Scripts\python.exe scripts/generate_module_index.py` and `.\.venv\Scripts\python.exe scripts/build_extension.py --out-dir dist` (do not commit `dist/`).
   * Remind the user to reload the unpacked extension in `chrome://extensions`.
