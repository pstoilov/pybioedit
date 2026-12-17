# PyBioEdit

Cross-platform sequence alignment, molecular cloning, and Sanger chromatogram (`.ab1`/`.abi`/`.scf`) editor built with Python and PySide6 (Qt6). PyBioEdit is inspired by Tom Hall's BioEdit biological sequence alignment editor.

## Downloads & Install

Download prebuilt binaries and browser extension packages from [GitHub Releases](https://github.com/pstoilov/pybioedit/releases/latest):

| Platform / Component | Package | Notes |
| :--- | :--- | :--- |
| **Windows (x64)** | `PyBioEdit-Windows-x64.zip` / `PyBioEdit-<ver>-x64.msix` | Standalone ZIP or Microsoft Store MSIX *(Microsoft Store listing coming soon)* |
| **Linux (Ubuntu x86_64)** | `PyBioEdit-Linux-Ubuntu-x86_64` | Single-file executable (`chmod +x`) |
| **Linux (openSUSE Leap x86_64)** | `PyBioEdit-Linux-openSUSE-x86_64` | Single-file executable (`chmod +x`) |
| **macOS (Apple Silicon arm64)** | `PyBioEdit-macOS-arm64.zip` | Extract `PyBioEdit.app` |
| **Browser Extension (Chrome / Edge / Brave)** | `pybioedit-connector-<ver>-chrome.zip` | Packaged MV3 extension *(Chrome Web Store / Edge Add-ons links coming soon)* |
| **Browser Extension (Firefox 109+)** | `pybioedit-connector-<ver>-firefox.xpi` | Packaged Firefox add-on *(AMO link coming soon)* |

## Features
- **Multi-Format Alignment & Sequence I/O:** Reads and writes FASTA, GenBank (`.gb`/`.gbk`), SnapGene (`.dna`), Clustal (`.aln`), PHYLIP (`.phy`), EMBL, FASTQ, Stockholm, and NEXUS, with auto DNA/protein type detection and drag-and-drop support.
- **BioEdit Editing Workflow:** Dual **Edit** and **Slide** modes, row locking, multi-row degap, inline sequence renaming, reverse complement, 6-frame translation, Color/Identity/Conservation (AMAS)/Dots shading, ClustalX/Zappo/Taylor palettes, and Shannon entropy ($H(x)$) plots.
- **Sanger Trace Viewer & Peak Editor:** Native binary parser for ABIF (`.ab1`/`.abi`) and Staden SCF (v2/v3), Phred quality bars, interactive IUPAC base-call editing, quality end-trimming, variant calling, in-place drag-and-drop replacement with unsaved-edit prompts, and SCF v3 export.
- **Plasmid & Feature Maps:** Interactive circular and linear plasmid maps with feature filtering, restriction site overlays, and SVG/PDF/PNG export.
- **Restriction Digest & Virtual Gel:** Virtual restriction digests, agarose gel simulation with DNA ladders, cross-construct digest comparison, and Southern blot probe overlays.
- **PCR Primers, Aligners & Contig Assembly:** Built-in **Primer3** PCR primer designer, OLC contig assembler, and bundled **MUSCLE v5.3** aligner, plus local CLI integration for user-installed **MAFFT**, **Clustal Omega**, **Local BLAST+**, and **pLannotate**.
- **RNA Secondary Structure (ViennaRNA):** Full 4-tab parameter interface for user-installed **ViennaRNA** (`RNAfold`, `RNAalifold`, `RNAcofold`, `RNAplot`) with live CLI preview and SVG/PNG structure export.
- **Publication Alignment & Sequence Graphics Export:** Paginated SVG/PDF/PNG export with 10-residue blocks, alignment rulers, and ungapped sequence coordinates.
- **2-Way Browser Connector:** Local loopback (`127.0.0.1:27182`) integration with NCBI BLAST, NCBI Entrez/Gene, UCSC Genome Browser, Ensembl, UniProtKB, and Addgene.

## Quick Start (Binaries & Browser Extension)

### 1. Launch Standalone PyBioEdit
* **Windows:** Extract `PyBioEdit-Windows-x64.zip` and run `PyBioEdit.exe` (if SmartScreen appears on unsigned GitHub binaries, click **More info -> Run anyway**), or install the Microsoft Store MSIX.
* **Linux:**
  ```bash
  chmod +x ./PyBioEdit-Linux-Ubuntu-x86_64
  ./PyBioEdit-Linux-Ubuntu-x86_64
  ```
* **macOS:** Extract `PyBioEdit-macOS-arm64.zip`, right-click `PyBioEdit.app` -> **Open** (or run `xattr -dr com.apple.quarantine PyBioEdit.app` if Gatekeeper blocks the unsigned bundle).

### 2. Install the Browser Connector Extension (Optional)
* **Chrome / Edge / Brave:** Download `pybioedit-connector-<ver>-chrome.zip` from [GitHub Releases](https://github.com/pstoilov/pybioedit/releases/latest), unzip it, open `chrome://extensions` (or `edge://extensions`), enable **Developer mode**, click **Load unpacked**, and select the extracted folder.
* **Firefox 109+:** Download `pybioedit-connector-<ver>-firefox.xpi` and open it in Firefox (or load via `about:addons` -> gear icon -> **Install Add-on From File...**).

### 3. Install from Source (Python 3.10+)
```bash
git clone https://github.com/pstoilov/pybioedit.git
cd pybioedit
python3 -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\Activate.ps1
pip install -e ".[dev]"
pytest
pybioedit
```

## AI-Assisted Development Disclosure
PyBioEdit is an AI-assisted ("vibe-coded") open-source project. The application's bioinformatics workflows, feature design, architecture decisions, and verification were directed by a human developer, while the majority of the application code (UI, file I/O, visualization, and workflow orchestration) and documentation was generated iteratively with AI coding assistants.

* **Peer-Reviewed Scientific Engines:** Core computational analyses delegate directly to established, peer-reviewed open-source software rather than AI-invented algorithms:
  * **PCR Primer Design:** Powered by **Primer3** (`primer3-py` / `libprimer3`; Untergasser et al., *Nucleic Acids Research*, 2012).
  * **Multiple Sequence Alignment:** Bundled with **MUSCLE v5.3** (Edgar, *Nature Communications*, 2022), with local CLI support for user-installed **MAFFT** and **Clustal Omega**.
  * **RNA Secondary Structure:** Integrates with user-installed **ViennaRNA** (`RNAfold`, `RNAalifold`, `RNAcofold`, `RNAplot`; Lorenz et al., *Algorithms for Molecular Biology*, 2011).
* **No AI at Runtime:** PyBioEdit is completely deterministic—it does not embed, call, or send your sequences to any generative AI model.
* **Verification & Open Source:** While the codebase is backed by an automated test suite, AI-assisted interface and parsing code can still contain subtle edge-case bugs. The full source code is open under GPLv3 for inspection, and users should independently verify critical experimental designs (such as cloning strategies, restriction digests, or PCR primers) before bench work. Bug reports and pull requests are welcome on [GitHub Issues](https://github.com/pstoilov/pybioedit/issues).

## Documentation
* **[Quick Start Guide](docs/QUICKSTART.md)** — 5-minute setup for binaries and the Browser Connector
* **[User Manual](docs/USER_MANUAL.md)** — Complete workflow guide (alignment, traces, plasmid maps, digests, Primer3, ViennaRNA)
* **[Architecture Reference](docs/ARCHITECTURE.md)** — Module boundaries, threading, and signal ownership
* **[Developer Guide](docs/DEVELOPER_GUIDE.md)** — Contributing, testing, and documentation maintenance
* **[Privacy Policy](docs/PRIVACY.md)** — Local-first data handling and third-party database requests
* **[Changelog](CHANGELOG.md)** — Release history

## License
PyBioEdit is free and open-source software licensed under the **GNU General Public License v3.0 or later (`GPL-3.0-or-later`)**. See [LICENSE](LICENSE) for full terms.
