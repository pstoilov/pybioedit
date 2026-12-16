# PyBioEdit

Cross-platform sequence alignment, molecular cloning, and Sanger chromatogram (`.ab1`/`.abi`/`.scf`) editor built with Python and PySide6 (Qt6).

## Features
- **Multi-Format Alignment I/O:** Reads FASTA, Clustal (`.aln`), GenBank (`.gb`/`.gbk`), and PHYLIP (`.phy`); writes FASTA, Clustal, and publication-grade vector SVG.
- **BioEdit Editing Workflow:** Dual **Edit** (insert/type bases & gaps) and **Slide** (click-and-drag sequences across gaps) modes, row locking, reverse complement, frame 1/2/3 translation, and Shannon entropy ($H(x)$) plots.
- **Sanger Trace Viewer & Peak Editor:** Native binary parser for ABIF (`.ab1`/`.abi`) and Staden SCF (v2/v3), Phred quality bars, interactive base-call/IUPAC heterozygote peak editing, quality end-trimming, trace reverse-complement, and SCF v3 export.
- **External Aligners & RNA Folding:** Wraps locally installed `mafft`, `muscle`, `clustalo`, and **ViennaRNA** (`RNAfold`, `RNAalifold`, `RNAcofold`, `RNAplot`) binaries.

## Quickstart
```bash
python3 -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\Activate.ps1
pip install -e ".[dev]"
pytest
pybioedit
```

## Privacy
PyBioEdit runs locally and does not collect telemetry or personal data. See [PRIVACY.md](PRIVACY.md) for details on local storage and user-initiated queries to public scientific databases.
