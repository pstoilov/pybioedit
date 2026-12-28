---
name: release-prep
description: >-
  Prepare and verify a PyBioEdit release. Use when bumping the version,
  aligning version strings across Python and browser extension manifests,
  building Chrome/Firefox extension packages, promoting CHANGELOG.md entries,
  or checking pre-tag and store submission requirements.
---

# PyBioEdit Release Preparation

Follow `docs/dev/RELEASE_AND_CI.md` before tagging a release (`vX.Y.Z`).

## Steps

1. **Align version strings across all three files:**
   * `pyproject.toml` -> `version = "X.Y.Z"`
   * `src/pybioedit/__init__.py` -> `__version__ = "X.Y.Z"`
   * `browser-extension/manifest.json` -> `"version": "X.Y.Z"`

2. **Promote release notes and update living docs:**
   * In `CHANGELOG.md`, move items from `## [Unreleased]` into `## [X.Y.Z] - YYYY-MM-DD`, leaving an empty `## [Unreleased]` section (checked by `tests/test_dev_docs_and_index.py`).
   * Update `docs/dev/PROJECT_STATE.md` (latest tagged release / baseline) and prepend a release entry to `docs/dev/SESSION_LOG.md`.
   * Refresh `docs/dev/MODULE_INDEX.md`:
     ```powershell
     .\.venv\Scripts\python.exe scripts/generate_module_index.py
     ```

3. **Run full local verification and extension packaging:**
   ```powershell
   .\.venv\Scripts\python.exe scripts/generate_module_index.py --check
   .\.venv\Scripts\python.exe -m pytest -v
   .\.venv\Scripts\python.exe scripts/build_extension.py --out-dir dist
   ```
   Verify `dist/` contains both:
   * `pybioedit-connector-X.Y.Z-chrome.zip`
   * `pybioedit-connector-X.Y.Z-firefox.xpi`
   *(Keep `dist/` excluded from Git per ADR-005.)*

4. **Check CI branch triggers (if cutting a maintenance branch):**
   * Inspect `.github/workflows/build.yml` (`on.push.branches`) to confirm any new `release/vX.Y.*` branch is covered.

5. **Tag and publish (only when explicitly requested by the user):**
   ```powershell
   git tag -a vX.Y.Z -m "Release vX.Y.Z"
   git push origin main
   git push origin vX.Y.Z
   ```

6. **Post-tag store submissions reminder (for the user):**
   * **Microsoft Store:** upload unsigned `PyBioEdit-Windows-MSIX-x64` artifact from GitHub Actions via Partner Center (see `docs/dev/MICROSOFT_STORE.md`).
   * **Chrome Web Store:** upload `pybioedit-connector-X.Y.Z-chrome.zip`.
   * **Firefox Add-ons (AMO):** upload `pybioedit-connector-X.Y.Z-firefox.xpi`.
