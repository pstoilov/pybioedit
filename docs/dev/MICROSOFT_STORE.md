# PyBioEdit — Microsoft Store (MSIX) Packaging & Publishing Guide

Step-by-step runbook for packaging PyBioEdit's Windows PyInstaller `--onedir` build as a Store-signed **MSIX** (`runFullTrust`) and submitting it via **Microsoft Partner Center**.

---

## 1. One-Time Microsoft Partner Center Setup

1. Create an Individual or Company developer account in **Microsoft Partner Center** (`partner.microsoft.com`).
2. Reserve the app name **PyBioEdit** under **Apps and games -> New product**.
3. Open **Product management -> Product Identity** and copy these three exact values:
   * **Package/Identity/Name** -> e.g. `12345YourPublisher.PyBioEdit`
   * **Package/Identity/Publisher** -> e.g. `CN=XXXXXXXX-XXXX-XXXX-XXXX-XXXXXXXXXXXX`
   * **Package/Properties/PublisherDisplayName** -> your Partner Center publisher display name
4. Add those three values as **GitHub Repository Variables** (**Settings -> Secrets and variables -> Actions -> Variables**):
   * `MSIX_IDENTITY_NAME`
   * `MSIX_PUBLISHER`
   * `MSIX_PUBLISHER_DISPLAY_NAME`

> **No EV certificate required for Store distribution:** Microsoft Store signs your `.msix` automatically during ingestion, eliminating Windows SmartScreen warnings for Store installs.

---

## 2. Building the MSIX Locally (Windows)

After building the PyInstaller folder (`dist\PyBioEdit`):

```powershell
# Install Pillow if you want crisp resized Store tile PNGs
pip install pillow

# Stage & pack using your Partner Center identity
$env:MSIX_IDENTITY_NAME="12345YourPublisher.PyBioEdit"
$env:MSIX_PUBLISHER="CN=XXXXXXXX-XXXX-XXXX-XXXX-XXXXXXXXXXXX"
$env:MSIX_PUBLISHER_DISPLAY_NAME="Your Publisher Name"
python scripts/build_msix.py
```

For a dry-run without Partner Center credentials yet:
```powershell
python scripts/build_msix.py --allow-placeholder --stage-only
```

---

## 3. Adding MSIX Packaging to `.github/workflows/build.yml`

Add these steps right after **`Build standalone folder (Windows)`** in `.github/workflows/build.yml`:

```yaml
      - name: Build Microsoft Store MSIX (Windows)
        if: runner.os == 'Windows' && vars.MSIX_IDENTITY_NAME != '' && vars.MSIX_PUBLISHER != ''
        shell: pwsh
        env:
          MSIX_IDENTITY_NAME: ${{ vars.MSIX_IDENTITY_NAME }}
          MSIX_PUBLISHER: ${{ vars.MSIX_PUBLISHER }}
          MSIX_PUBLISHER_DISPLAY_NAME: ${{ vars.MSIX_PUBLISHER_DISPLAY_NAME }}
        run: |
          pip install pillow
          python scripts/build_msix.py

      - name: Upload artifact (Windows MSIX)
        if: runner.os == 'Windows' && vars.MSIX_IDENTITY_NAME != '' && vars.MSIX_PUBLISHER != ''
        uses: actions/upload-artifact@v6
        with:
          name: PyBioEdit-Windows-MSIX-x64
          path: dist/*.msix
```

---

## 4. Pre-Submission Checklist

* **Preferences & Read-Only Install Dir:** `get_preferences_path()` writes to `%USERPROFILE%\.pybioedit\preferences.json` (not the install folder), which is MSIX-compliant.
* **Run WACK (Windows App Certification Kit):** Install the Windows SDK locally and run WACK against `dist\PyBioEdit-<version>-x64.msix` before uploading.
* **Store Listing Metadata:**
  * Desktop screenshots (at least 1, `1920x1080` or `1366x768`).
  * `300x300` PNG Store logo.
  * **Privacy Policy URL** (required because PyBioEdit makes outbound HTTPS requests to NCBI, UCSC, Ensembl, UniProt, and Addgene).
  * Complete the **IARC** age rating questionnaire in Partner Center.
  * In **Submission options -> Notes for certification**, note that `runFullTrust` is required for executing the bundled MUSCLE v5.3 aligner and optional user-installed bioinformatics CLI tools (MAFFT, BLAST+, ViennaRNA).
