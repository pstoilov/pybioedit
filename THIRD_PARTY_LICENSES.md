# Third-Party Licenses & Corresponding Source Notices

PyBioEdit is licensed under the **GNU General Public License v3.0 or later (`GPL-3.0-or-later`)** (see [LICENSE](LICENSE)).

Prebuilt binary distributions of PyBioEdit (Windows ZIP, Windows Microsoft Store MSIX, Linux Ubuntu/openSUSE binaries, and macOS `.app` bundles) bundle the third-party open-source components listed below. All bundled components are compatible with GNU GPL v3.

---

## 1. Bundled Components in Binary Distributions

| Component | Version / Constraint | License | Upstream Source |
| :--- | :--- | :--- | :--- |
| **MUSCLE** (`muscle` / `muscle.exe`) | `v5.3` | GNU GPL v3.0 | https://github.com/rcedgar/muscle (tag `v5.3`) |
| **primer3-py** & **libprimer3** (`primer3_core`, `ntdpal`, `ntthal`, `oligotm`, `amplicon3_core`) | `primer3-py>=2.0` | GNU GPL v2.0 or later (`GPL-2.0-or-later`) | https://github.com/libnano/primer3-py <br> https://github.com/primer3-org/primer3 |
| **PySide6 / Shiboken6 / Qt 6** | `PySide6>=6.6` (Qt 6.x) | GNU LGPL v3.0 / GNU GPL v3.0 | https://code.qt.io/cgit/pyside/pyside-setup.git <br> https://download.qt.io/official_releases/qt/ |
| **QtAwesome** & bundled icon fonts | `qtawesome>=1.3` | MIT (code); SIL OFL 1.1 / Apache-2.0 / MIT / CC BY 4.0 (fonts) | https://github.com/spyder-ide/qtawesome |
| **Python Runtime & Standard Library** | Python `3.12` (CI builds) | Python Software Foundation License v2 (PSF-2.0) | https://www.python.org/downloads/source/ |
| **OpenSSL** (bundled with Python / Qt TLS backends) | OpenSSL `3.x` | Apache License 2.0 | https://github.com/openssl/openssl |
| **libffi** (bundled with Python `ctypes`) | `libffi 8` | MIT | https://github.com/libffi/libffi |
| **PyInstaller Bootloader** | Latest at build time | GNU GPL v2.0 or later (with Bootloader Exception) & Apache-2.0 | https://github.com/pyinstaller/pyinstaller |

### Notes on Bundled Icon Fonts (`qtawesome`)
PyBioEdit packages `qtawesome` data (`--collect-data qtawesome`), which preserves the upstream font license files inside the distribution for Font Awesome Free, Material Design Icons, Codicons, Elusive Icons, Phosphor Icons, and Remix Icon.

---

## 2. Optional / Unbundled Tools & Extras

The following tools and libraries are **not** bundled in PyBioEdit's prebuilt binary distributions:

* **External CLI Tools (User-Installed):** MAFFT, Clustal Omega, NCBI BLAST+, pLannotate, and ViennaRNA (`RNAfold`, `RNAalifold`, `RNAcofold`, `RNAplot`) are invoked only if separately installed and configured by the user. Each remains governed by its own upstream license.
* **Biopython (`biopython>=1.81`):** Optional Python extra (`pip install -e ".[bio]"`) for source installs; not bundled in CI release binaries (Biopython License / BSD-3-Clause, https://github.com/biopython/biopython).

---

## 3. Corresponding Source (GNU GPL v3, Section 6)

In accordance with Section 6 of the GNU General Public License v3:

* **PyBioEdit Source & Build Scripts:** The complete Corresponding Source for PyBioEdit—including all application code, browser extension source, PyInstaller workflow definitions (`.github/workflows/build.yml`), MSIX packaging scripts (`scripts/build_msix.py`), and extension build scripts (`scripts/build_extension.py`)—is publicly available at no charge at:
  https://github.com/pstoilov/pybioedit
* **Bundled GPL/LGPL Third-Party Components:** Unmodified binaries and libraries for MUSCLE v5.3, primer3-py / libprimer3, and PySide6 / Qt 6 are obtained directly from their official upstream releases linked in Section 1 above.
