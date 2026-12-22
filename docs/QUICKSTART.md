# PyBioEdit Quick Start Guide

Get up and running with PyBioEdit and its browser connector in under 5 minutes.

---

## 1. Install & Launch PyBioEdit

### Option A: Microsoft Store (Windows — Recommended)

Install **PyBioEdit** directly from the [Microsoft Store](https://apps.microsoft.com/detail/9n4lbfb9qgvk?hl=en-US&gl=US). Store installs are signed by Microsoft, update automatically, and launch without Windows SmartScreen prompts.

### Option B: Standalone Prebuilt Binaries (Linux, macOS, Windows ZIP)

Download the prebuilt release package for your operating system from [GitHub Releases](https://github.com/pstoilov/pybioedit/releases/latest) (Windows `.zip`, Ubuntu/openSUSE single-file binary, or macOS `.app` `.zip`), extract it, and launch PyBioEdit.

> **Important Notice — Unsigned Standalone Binaries:**
> Standalone GitHub Release binaries are currently **unsigned**, which means Windows SmartScreen and macOS Gatekeeper will display a security warning on first launch. On Windows, install from the [Microsoft Store](https://apps.microsoft.com/detail/9n4lbfb9qgvk?hl=en-US&gl=US) to avoid SmartScreen prompts, or explicitly allow execution:
>
> * **Windows (SmartScreen):** When *"Windows protected your PC"* appears, click **More info** -> **Run anyway**. Alternatively, right-click `PyBioEdit.exe` -> **Properties** -> check **Unblock** -> **OK**.
> * **macOS (Gatekeeper):** Right-click (or Control-click) `PyBioEdit.app` -> **Open** -> **Open**. If macOS still blocks it, go to **System Settings -> Privacy & Security** and click **Open Anyway**, or run:
>   ```bash
>   xattr -dr com.apple.quarantine /path/to/PyBioEdit.app
>   ```
> * **Linux:** Make the binary executable if needed and run it:
>   ```bash
>   chmod +x ./PyBioEdit
>   ./PyBioEdit
>   ```

### Option C: Install from Source (Python 3.10+)

```bash
git clone https://github.com/pstoilov/pybioedit.git
cd pybioedit
python -m venv .venv

# Activate the virtual environment:
# Windows (PowerShell):
.\.venv\Scripts\Activate.ps1
# Linux / macOS:
source .venv/bin/activate

pip install -e .
pybioedit
```

---

## 2. Open Your First Sequence

* **Drag and drop** any FASTA (`.fa`, `.fasta`), GenBank (`.gb`, `.gbk`), EMBL (`.embl`), SnapGene (`.dna`), FASTQ (`.fastq`), Stockholm, or NEXUS file into the PyBioEdit window.
* Or use **File -> Open** (`Ctrl+O`) or **File -> New Sequence** to paste a raw DNA, RNA, or protein sequence.
* Click a sequence name to select it, or drag across residues to highlight a subselection.

---

## 3. Install the Browser Connector (Optional, 1 Minute)

The PyBioEdit Connector extension lets you send sequences directly to web tools (NCBI BLAST, UCSC BLAT, Ensembl BLAST, UniProt) and import annotated sequences back into PyBioEdit with one click.

### Chrome / Edge / Brave
1. Open [PyBioEdit Connector on the Chrome Web Store](https://chromewebstore.google.com/detail/pybioedit-connector/epfagpjdibpkjinldpejommoalpljlkj) and click **Add to Chrome** (or **Get** in Edge/Brave).
2. Pin **PyBioEdit Connector** to your browser toolbar.

### Firefox (109+)
1. Open [PyBioEdit Connector on Firefox Add-ons](https://addons.mozilla.org/en-US/firefox/addon/pybioedit-connector/) and click **Add to Firefox**.
2. Pin **PyBioEdit Connector** to your browser toolbar.

*(Developers testing local edits can still load `browser-extension/` unpacked via `chrome://extensions` or `about:debugging#/runtime/this-firefox`.)*

### Verify Connection
With PyBioEdit running, click the **PyBioEdit Connector** icon in your browser toolbar. You should see a green dot and **`Connected (v...)`**.

---

## 4. Your First 2-Way Browser Workflow

### Send Sequences from PyBioEdit to the Web
1. Select one or more sequences (or highlight a sub-region) in PyBioEdit.
2. Open **NCBI BLAST** (`https://blast.ncbi.nlm.nih.gov/Blast.cgi`) or **UCSC BLAT**.
3. Click the **PyBioEdit Connector** icon (it will show a teal site badge like `BLST` or `UCSC`).
4. Confirm the sequence preview (or choose any open document from the dropdown) and click **Pull Sequence(s) from PyBioEdit**.

### Import Annotated Sequences from the Web into PyBioEdit
1. Open any supported page:
   * **NCBI Nucleotide / Protein:** single record or checked search results.
   * **NCBI BLAST Results:** any completed job with a `RID`.
   * **UCSC Genome Browser:** any `hgTracks` genomic region.
   * **Addgene:** any plasmid page (log in to Addgene first if required).
   * **Ensembl:** any gene, transcript, protein, or genomic region view.
   * **UniProtKB:** any protein entry or checked search results.
2. Click the **PyBioEdit Connector** icon and click the **Import...** button.
3. PyBioEdit fetches the sequence and annotations in the background and opens the import dialog—click **Open Sequence(s) in New Window** or **Append to Current Alignment**.

---

## Next Steps
* Read the **[User Manual](USER_MANUAL.md)** to explore plasmid maps, restriction digests, Primer3 design, and UCSC score filtering.
* Developers looking to script PyBioEdit or add new tools/translators should see the **[Developer Guide](DEVELOPER_GUIDE.md)** and **[Architecture Reference](ARCHITECTURE.md)**.
