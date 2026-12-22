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
| **Push to `main` or `release/v1.2.*` / PR / `workflow_dispatch`** | `test-and-bundle` (`ubuntu-latest`, `windows-latest`, `macos-latest`) + `test-and-bundle-opensuse` | Uploads 5 workflow artifacts: Ubuntu binary, Windows folder, macOS `.app`, openSUSE Leap binary, and `PyBioEdit-Browser-Extensions`. |
| **Push of a `v*` tag** (e.g., `v1.2.0`) | All build jobs + `publish-release` | Runs `scripts/build_extension.py --out-dir dist`, zips Windows/macOS bundles, generates `SHA256SUMS.txt`, and publishes a GitHub Release with `dist/*`. |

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
6. **Submit updated packages to the official stores:**
   * **Microsoft Store** ([listing](https://apps.microsoft.com/detail/9n4lbfb9qgvk?hl=en-US&gl=US)): upload `PyBioEdit-Windows-MSIX-x64` (`.msix`) via Partner Center.
   * **Chrome Web Store** ([listing](https://chromewebstore.google.com/detail/pybioedit-connector/epfagpjdibpkjinldpejommoalpljlkj)): upload `pybioedit-connector-<version>-chrome.zip`.
   * **Firefox Add-ons** ([listing](https://addons.mozilla.org/en-US/firefox/addon/pybioedit-connector/)): upload `pybioedit-connector-<version>-firefox.xpi`.

---

## 5. Microsoft Store (MSIX) & Browser Store Submissions

### Windows MSIX Packaging (`scripts/build_msix.py`)
* `.github/workflows/build.yml` embeds `packaging/windows/PyBioEdit.exe.manifest` (`PerMonitorV2` DPI awareness) into `PyBioEdit.exe` and builds `dist/PyBioEdit-<version>-x64.msix` automatically on `windows-latest` whenever GitHub **Repository Variables** `MSIX_IDENTITY_NAME`, `MSIX_PUBLISHER`, and `MSIX_PUBLISHER_DISPLAY_NAME` are configured.
* Upload the **unsigned** `.msix` artifact (`PyBioEdit-Windows-MSIX-x64`) to **Microsoft Partner Center** (Microsoft signs MSIX packages during Store ingestion).
* For local pre-submission checks, sign a temporary copy with a self-signed certificate matching `MSIX_PUBLISHER` and run the **Windows App Certification Kit (WACK)** (`appcert.exe`). See `docs/dev/MICROSOFT_STORE.md` for full steps.
* Privacy Policy URL for Partner Center: `https://github.com/pstoilov/pybioedit/blob/main/docs/PRIVACY.md`.

### Browser Extension Store Submissions
* **Chrome Web Store / Microsoft Edge Add-ons:** Upload `dist/pybioedit-connector-<version>-chrome.zip` (generated by `scripts/build_extension.py`). Provide justifications for `activeTab`, `http://127.0.0.1/*` (local loopback connector), and `https://*.addgene.org/*` (user-initiated Addgene plasmid downloads), declare **No remote code**, and link `https://github.com/pstoilov/pybioedit/blob/main/docs/PRIVACY.md`.
* **Firefox Add-ons (AMO):** Upload `dist/pybioedit-connector-<version>-firefox.xpi` (uses `browser_specific_settings.gecko` and `background.scripts` automatically).
