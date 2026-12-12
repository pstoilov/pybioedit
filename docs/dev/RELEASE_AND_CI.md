# PyBioEdit — Release, Packaging & CI Runbook

Operational reference for applying patches, running tests, building browser extensions, and cutting GitHub Releases.

---

## 1. Local Patch & Test Workflow

* **Apply a `.patch` or `.zip` update and run the full test suite:**
  * Windows (PowerShell):
    ```powershell
    .\scripts\apply_update.ps1 .\path\to\update.patch
    ```
  * Linux / macOS:
    ```bash
    ./scripts/apply_update.sh ./path/to/update.patch
    ```
* **Run tests directly:**
  ```powershell
  pytest -v
  # or stdlib unittest:
  $env:PYTHONPATH="src"; python -m unittest discover -s tests -v
  ```
* **Refresh module index before committing:**
  ```powershell
  python scripts/generate_module_index.py
  python scripts/generate_module_index.py --check
  ```

---

## 2. Browser Extension Packaging (`scripts/build_extension.py`)

Builds both Chrome/Edge (`.zip`) and Firefox 109+ (`.xpi`) packages from `browser-extension/` using Python stdlib only:

```powershell
python scripts/build_extension.py --out-dir dist
```

Outputs:
* `dist/pybioedit-connector-<manifest_version>-chrome.zip`
* `dist/pybioedit-connector-<manifest_version>-firefox.xpi` (automatically converts `background.service_worker` -> `background.scripts` and adds `browser_specific_settings.gecko`).

---

## 3. GitHub Actions Pipeline (`.github/workflows/build.yml`)

| Trigger | Jobs Run | Artifacts / Release Output |
| :--- | :--- | :--- |
| **Push to `main` or `release/v1.1.*` / PR / `workflow_dispatch`** | `test-and-bundle` (`ubuntu-latest`, `windows-latest`, `macos-latest`) + `test-and-bundle-opensuse` | Uploads 5 workflow artifacts: Ubuntu binary, Windows folder, macOS `.app`, openSUSE Leap binary, and `PyBioEdit-Browser-Extensions`. |
| **Push of a `v*` tag** (e.g., `v1.1.0`) | All build jobs + `publish-release` | Runs `scripts/build_extension.py --out-dir dist`, zips Windows/macOS bundles, generates `SHA256SUMS.txt`, and publishes a GitHub Release with `dist/*`. |

### PyInstaller Bundling Notes
* All platform builds bundle `qtawesome` data, `primer3` (`--collect-all primer3` + explicit hidden imports), and the cached MUSCLE v5.3 binary under `src/pybioedit/bin/`.
* Linux/openSUSE builds use `--onefile --windowed`; Windows and macOS use `--onedir --windowed` (zipped during `publish-release`).
* Optional code signing activates automatically when secrets (`WIN_CERT_BASE64`/`WIN_CERT_PASSWORD` on Windows; `APPLE_CERT_BASE64`, `APPLE_SIGNING_IDENTITY`, etc. on macOS) are set.

---

## 4. Release Checklist

1. **Align version strings** across all three files:
   * `pyproject.toml` (`version = "X.Y.Z"`)
   * `src/pybioedit/__init__.py` (`__version__ = "X.Y.Z"`)
   * `browser-extension/manifest.json` (`"version": "X.Y.Z"`)
2. **Update docs:**
   * Refresh `docs/dev/MODULE_INDEX.md` (`python scripts/generate_module_index.py`).
   * Move `[Unreleased]` entries in `CHANGELOG.md` into `[X.Y.Z] - YYYY-MM-DD`.
   * Update `docs/dev/PROJECT_STATE.md` and `docs/dev/SESSION_LOG.md`.
3. **Run full verification:** `pytest -v` and `python scripts/generate_module_index.py --check`.
4. **Commit, tag, and push:**
   ```powershell
   git add -A
   git commit -m "Release vX.Y.Z"
   git push origin main
   git tag -a vX.Y.Z -m "Release vX.Y.Z"
   git push origin vX.Y.Z
   ```
5. *(Optional)* Create a maintenance branch (`git checkout -b release/vX.Y.Z && git push -u origin release/vX.Y.Z`) and update `on.push.branches` in `.github/workflows/build.yml` if maintaining a release line.
