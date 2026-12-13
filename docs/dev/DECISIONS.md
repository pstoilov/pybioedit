# PyBioEdit — Architecture Decision Records (ADRs)

Append-only log of settled architectural and packaging trade-offs. Consult before proposing structural changes so settled decisions are not accidentally reversed.

---

### ADR-001: Keep Core Models, I/O, and Tools Free of Qt Dependencies
* **Status:** Accepted
* **Decision:** `src/pybioedit/models/`, `src/pybioedit/io/`, `src/pybioedit/controllers/`, and `src/pybioedit/tools/` must remain pure Python with zero `PySide6` imports.
* **Rationale:** Enables headless scripting, fast CI unit tests without a display server, and clean separation between bioinformatics logic and Qt presentation.
* **Enforced by:** `tests/test_phase6_decoupling_phase1.py`.

### ADR-002: Loopback-Only Browser Connector with Explicit Header & Origin Guards
* **Status:** Accepted
* **Decision:** `ConnectorServer` binds strictly to `127.0.0.1`, validates `Host` against `{"127.0.0.1", "localhost"}`, requires `X-PyBioEdit-Connector: 1`, restricts CORS to `chrome-extension://` and `moz-extension://`, and caps `POST /api/v1/import` at 25 MiB (draining up to 64 KiB before returning `413` + `Connection: close` for Windows Winsock compatibility).
* **Rationale:** Prevents DNS rebinding, CSRF from arbitrary websites, memory exhaustion, and Windows `WinError 10053` connection aborts.

### ADR-003: Bundle MUSCLE v5.3 in CI; Keep Heavy/Licensed Suites User-Installed
* **Status:** Accepted
* **Decision:** CI downloads and bundles MUSCLE v5.3 into `src/pybioedit/bin/` for out-of-the-box alignment. Larger or separately licensed suites (MAFFT, Clustal Omega, BLAST+, pLannotate, ViennaRNA) are user-installed and auto-discovered via **Preferences -> External Tools & APIs**, `pybioedit/bin/`, `PATH`, and OS default install directories.
* **Rationale:** Keeps PyInstaller artifacts small, avoids cross-OS C/C++ build complexity, and respects third-party redistribution terms.

### ADR-004: ViennaRNA Integration via Local CLI Binaries (Option A)
* **Status:** Accepted
* **Decision:** Wrap user-installed `RNAfold`, `RNAalifold`, `RNAcofold`, and `RNAplot` via `ViennaRnaTool` (`src/pybioedit/tools/vienna_rna.py`) rather than bundling ViennaRNA wheels or installers.
* **Rationale:** Zero installer bloat, full license compliance with ViennaRNA's `COPYING` terms, and automatic sibling binary resolution when the user points `viennarna` to either the installation folder or `RNAfold`.

### ADR-005: Exclude `dist/` from Git; Publish Binaries & Extensions via Releases and CI Artifacts
* **Status:** Accepted
* **Decision:** Keep `dist/` ignored in Git. Build Chrome `.zip` and Firefox `.xpi` via `scripts/build_extension.py` in GitHub Actions: upload them as workflow artifacts (`PyBioEdit-Browser-Extensions`) on branch/PR builds, and attach them (checksummed in `SHA256SUMS.txt`) to GitHub Releases on `v*` tag pushes.
* **Rationale:** Prevents binary bloat in Git history while ensuring every `main` build and tagged release produces downloadable extension packages.

### ADR-006: Single Shared Manifest V3 Source for Chrome and Firefox Extensions
* **Status:** Accepted
* **Decision:** Maintain one source tree in `browser-extension/` (Chromium MV3 `manifest.json`). `scripts/build_extension.py` generates the Firefox `.xpi` by transforming `background.service_worker` -> `background.scripts` and injecting `browser_specific_settings.gecko` (`connector@pybioedit.org`, min version `109.0`).
* **Rationale:** Eliminates duplicate JS maintenance while supporting both Chrome/Edge and Firefox 109+.

### ADR-007: Non-Modal Tool Dialogs with Cancellable Background Workers
* **Status:** Accepted
* **Decision:** Long-running bioinformatics tools (aligners, BLAST, Primer3, UCSC, ViennaRNA, `RNAplot`) run inside `QThread` workers backed by `threading.Event` cancellation and open in non-modal windows/dialogs.
* **Rationale:** Keeps the main alignment workspace interactive and allows users to inspect sequences while jobs run.

### ADR-008: Retire Standalone Online BLAST & UCSC Genome Browser UI in Favor of Browser Connector
* **Status:** Accepted
* **Decision:** Remove standalone **"NCBI Online BLAST..."** and **"UCSC Genome Browser..."** entry points from the Tools menu, toolbar, context menu, and `keybindings.py`, while retaining `tools/remote/ncbi_blast.py`, `tools/remote/ucsc_api.py`, `connector_imports.py`, and results viewers (`QtBlastAlignmentViewerDialog`, UCSC track tree) for the **PyBioEdit Connector** browser extension.
* **Rationale:** Eliminates duplicate web-form UI maintenance inside Qt now that the Chrome/Edge/Firefox browser extension provides direct two-way integration with the live NCBI BLAST and UCSC Genome Browser web interfaces.
