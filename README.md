# PyBioEdit

Cross-platform sequence alignment and Sanger chromatogram (`.ab1`/`.abi`/`.scf`) editor built on Python's standard library (`tkinter` + `struct`).

## Features
- **Multi-Format Alignment I/O:** Reads FASTA, Clustal (`.aln`), GenBank (`.gb`/`.gbk`), and PHYLIP (`.phy`); writes FASTA, Clustal, and publication-grade vector SVG.
- **BioEdit Editing Workflow:** Dual **Edit** (insert/type bases & gaps) and **Slide** (click-and-drag sequences across gaps) modes, row locking, reverse complement, frame 1/2/3 translation, and Shannon entropy ($H(x)$) plots.
- **Sanger Trace Viewer & Peak Editor:** Native binary parser for ABIF (`.ab1`/`.abi`) and Staden SCF (v2/v3), Phred quality bars, interactive base-call/IUPAC heterozygote peak editing, quality end-trimming, trace reverse-complement, and SCF v3 export.
- **External Aligners:** Wraps locally installed `mafft`, `muscle`, or `clustalo` binaries.

## Quickstart
```bash
python3 -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\Activate.ps1
pip install -e ".[dev]"
pytest
pybioedit
```
