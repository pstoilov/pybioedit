# PyBioEdit User Manual

A progressive guide to PyBioEdit—from basic sequence viewing to molecular biology workflows, bioinformatics tools, and browser integration.

---

## Part 1: Getting Started

### Installation
PyBioEdit can be installed from the Microsoft Store (Windows), standalone prebuilt release binaries, or Python source.

* **Microsoft Store (Windows — Recommended):** Install from the [Microsoft Store](https://apps.microsoft.com/detail/9n4lbfb9qgvk?hl=en-US&gl=US) for a Store-signed build with automatic updates and no SmartScreen prompts.
* **Standalone Prebuilt Binaries (GitHub Releases):** Extract the archive for Windows, macOS, or Linux and run the `PyBioEdit` executable. Because standalone release binaries are currently **unsigned**, Windows SmartScreen and macOS Gatekeeper require explicit approval on first launch:
  * **Windows:** Click **More info** -> **Run anyway** (or right-click the `.exe` -> **Properties** -> check **Unblock**).
  * **macOS:** Right-click `PyBioEdit.app` -> **Open**, or allow it under **System Settings -> Privacy & Security -> Open Anyway** (or run `xattr -dr com.apple.quarantine /path/to/PyBioEdit.app`).
  * **Linux:** Run `chmod +x ./PyBioEdit && ./PyBioEdit`.
* **Source Install:** Requires Python 3.10+ and PySide6 (`pip install -e .`, then launch `pybioedit`).
* **Browser Connector Extension:** Install from the [Chrome Web Store](https://chromewebstore.google.com/detail/pybioedit-connector/epfagpjdibpkjinldpejommoalpljlkj) (Chrome/Edge/Brave) or [Firefox Add-ons](https://addons.mozilla.org/en-US/firefox/addon/pybioedit-connector/).

### Interface Overview
* **Main Window:** Displays your active sequence alignment or single-sequence workspace, sequence list on the left, ruler and residue canvas on the right, and a status bar showing cursor coordinates, selection length, and browser connector status. Use **File -> Open Recent** to reopen recently accessed files quickly.
* **Toolbar, Menus & Independent Tool Windows:** Provide quick access to File I/O, Edit operations, View/Translation toggles, Molecular Biology windows (Sequence Editor, Plasmid Map, Restriction Digest, Virtual PCR, Site-Specific Recombination), and Local/Remote Bioinformatics Tools. Full tool and viewer windows open as independent top-level windows so you can freely raise the originating alignment window on top and launch multiple tools side-by-side.

### Supported File Formats
| Format | Extensions | Read | Write | Notes |
| :--- | :--- | :---: | :---: | :--- |
| **FASTA** | `.fa`, `.fasta`, `.fna`, `.faa` | Yes | Yes | Single and multi-sequence alignments |
| **GenBank** | `.gb`, `.gbk`, `.genbank` | Yes | Yes | Preserves features, colors, strands, qualifiers, circular topology |
| **SnapGene** | `.dna` | Yes | — | Parses binary SnapGene sequence & feature chunks |
| **EMBL** | `.embl` | Yes | Yes | Supported via I/O registry / Biopython |
| **FASTQ** | `.fq`, `.fastq` | Yes | Yes | Preserves per-base quality scores |
| **Clustal / Stockholm / NEXUS** | `.aln`, `.sto`, `.nex` | Yes | Yes | Alignment formats |
| **Sanger Chromatograms** | `.ab1`, `.scf` | Yes | — | Opens in the Trace Viewer & Contig Assembler |

---

## Part 2: Editing & Viewing Sequences

* **Selection Modes:**
  * Click a sequence name to select the entire row.
  * Hold `Ctrl`/`Cmd` or `Shift` while clicking sequence names to select multiple sequences (useful for multi-FASTA browser pulls or batch alignment).
  * Click and drag across the sequence canvas to select a specific coordinate range (subselection).
* **Editing & History:** Insert/delete residues or gaps, reverse-complement nucleotide sequences, and step through full **Undo / Redo** history (`Ctrl+Z` / `Ctrl+Y`).
* **Translation & Consensus:**
  * Toggle nucleotide sequences between DNA/RNA and translated protein view (`is_toggled_protein`), or open the **Six-Frame Translation** window to inspect ORFs.
  * Display live **Consensus** and **Shannon Entropy** conservation tracks across alignments.

---

* **Multiple Alignment Graphics Export:** Open **File -> Export Alignment Graphic (SVG/PDF/PNG)...** to preview and export wrapped 10-residue-block alignment figures with an alignment position ruler, per-sequence ungapped start/end coordinates, and Color, Identity, Conservation, or Dot-masked shading.

## Part 3: Annotations, Plasmids & Molecular Biology

### Feature Annotations
* Create, edit, and delete feature annotations with custom **name**, **label**, **category** (CDS, Exon, Promoter, Primer site, etc.), **strand** (`+`, `-`, or unstranded), **color**, **notes**, and **multi-segment spans** (e.g., spliced exons).
* Annotations imported from GenBank, Addgene, UCSC, Ensembl, and UniProt automatically preserve their coordinates, categories, and colors.

### Circular Topology & Plasmid Maps
* Toggle any DNA record between **linear** and **circular** topology. Circular records support origin wrap-around features and restriction sites spanning the `end -> 1` junction.
* Open the **Plasmid Map** window to visualize circular or linear feature maps and export publication-ready vector/raster graphics.

### Restriction Digests, Virtual Gels & Southern Blots
* Scan sequences against PyBioEdit's built-in restriction enzyme library with optional **Dam/Dcm methylation blocking**.
* Run single or multi-enzyme **Virtual Digests**, compare digest patterns across constructs, and simulate **Agarose/PAGE Virtual Gels** with built-in or custom DNA ladders and **Southern Blot** probe hybridization overlays.

### Virtual PCR & Gel Simulation
* Open **Tools -> Virtual PCR...** (or launch from the Sequence Editor or Plasmid Map toolbar) to simulate in-silico PCR reactions and inspect live virtual agarose gels across five modes:
  1. **Simple PCR:** Test one or more named **Primer Sets** (each supporting **2 or more primers** for standard pairs or 3+/multiplex reactions) in separate gel lanes, with an optional *Separate lane per primer pair* toggle.
  2. **Nested PCR:** Simulate two-stage outer (Round 1) and inner (Round 2) primer sets with optional side-by-side lanes.
  3. **Genotyping (Multi-Sample):** Combine allele templates into named samples (with one-click WT / Het / Hom + **NTC / H₂O** presets) and run across one or more Primer Sets to render grouped `Sample × Primer Set` lanes with automatic co-migration `(Nx)` indicators.
  4. **Overlap Extension (SOE) PCR:** Stitch overlapping templates (including reverse-complement orientation), inspect or open the fused intermediate, and simulate flanking-primer amplification.
  5. **Spliced / Exon & cDNA PCR (RT-PCR):** Automatically splices introns per `mRNA`, `CDS`, `transcript`, and UCSC/Ensembl multi-exon annotation on a genomic template (and/or direct cDNA collections), comparing unspliced `gDNA` vs. spliced isoforms (combined or one lane per isoform) with **Open Spliced...** to inspect extracted transcripts.
* Import primers via the **Import** dropdown from template annotations (auto-grouping Primer3 `[Set#N]` sets), open PyBioEdit windows, or pasted FASTA/TSV/CSV text; flip any primer orientation with **RevComp**; tune binding specificity and co-migration tolerance in the **Parameters** tab; and export amplicons back into PyBioEdit, FASTA, CSV, or vector SVG/PNG gel figures.
* **Nested Product Gel Behavior:** When a multi-primer set produces nested amplicons on the same template/isoform within a single lane (a shorter product completely contained inside a larger product's span), only the shortest dominant product is rendered on the gel, while the larger outcompeted product remains listed and flagged (`[Nested]`) in the amplicons table for inspection or export.

### Site-Specific Recombination (Cre / Flp / Dre / VCre)
* Open **Tools -> Site-Specific Recombination (Cre / Flp / Dre / VCre)...** (or click **Recombination...** in the Sequence Editor or Plasmid Map toolbar) to simulate intramolecular site-specific recombination on linear or circular DNA constructs.
* **Supported Site Families:** **Cre** (`loxP`, `lox2272`, `lox511`, `lox5171`, `lox71`, `lox66`, `lox72`), **Flp** (`FRT-48`, `FRT`, `F3`, `F5`), **Dre** (`roxP`/`rox`, `rox12`), and **VCre** (`VloxP`, `Vlox2272`), with circular origin wrap-around support and optional 1–2 bp arm mismatch tolerance (spacers are always matched strictly).
* **Site Annotation Audit & One-Click Repair:** Automatically compares existing recombination-site annotations against verified DNA motifs, alerts you to strand flips, coordinate offsets, variant mismatches, or unannotated sites, and offers **Fix / Annotate Sites on Input**.
* **Four Simulation Modes:**
  1. **Single Recombinase:** Automatic excision, inversion, FLEx/DIO lock cascades, and 3-loxP terminal excision (with optional partial intermediates and excised circular episomes).
  2. **Ordered Sequence (e.g., `Flp -> Cre`):** Step through sequential crosses (such as cKO Neo removal followed by exon deletion) while emitting intermediate and terminal alleles.
  3. **Compare Combinations:** Evaluate single and multi-recombinase combinations (`+Cre`, `+Flp`, `+Cre+Flp`) on mixed-site/INTRSECT constructs, automatically flagging order-dependent outcomes on interleaved sites.
  4. **Explicit Site Pair:** Recombine any two compatible sites directly.
* **Biological Note (`lox72`):** PyBioEdit treats double-mutant `lox72` scars (`lox71 × lox66`) as effectively irreversible in automated multi-step cascades, **but high levels of Cre and prolonged Cre expression may still result in reversal**.
* **Genotyping Handoff:** Click **Send Alleles to Virtual PCR...** to launch Virtual PCR Genotyping pre-loaded with the input allele and selected recombined product(s).

### Extracting Spliced Transcripts & Individual Exons
* **Sequence -> Extract Spliced Transcripts...** (also in the row context menu and Sequence Editor toolbar) detects annotated `mRNA`, `CDS`, `transcript`, `ORF`, `ncRNA`, and multi-segment `Exon` features, splices out introns for all or selected transcripts, orients every transcript in **5'→3' sense direction** (reverse-complementing `-`-strand transcripts), annotates exon boundaries on each spliced transcript, and opens the results in a new window or appends them to the current window.
* **Sequence -> Extract Exons from Transcripts...** extracts individual exons from all or selected transcripts in **5'→3' sense orientation** (numbered 1..N along the direction of transcription, with `transcript_id`, `exon_number`, and original genomic coordinates stored in each exon's annotation).
* If the active sequence lacks suitable transcript/CDS/mRNA annotations, PyBioEdit displays an informative notice.

---

## Part 4: Bioinformatics Tools (Local & Remote)

All tools run asynchronously in background worker threads with live progress updates and a **Cancel** button.

* **Multiple Sequence Alignment:** Run **MAFFT**, **MUSCLE (v5)**, or **Clustal Omega** on selected sequences.
* **Contig Assembly:** Assemble overlapping Sanger traces (`.ab1`) or sequence reads into consensus contigs with variant calling.
* **Primer3 Design:** Design PCR primer pairs and internal probes (TaqMan/hybridization) with customizable naming, thermodynamic parameters, and a non-modal oligo/pair statistics panel.
* **Local BLAST+:** Run local `blastn`/`blastp`/`blastx`/`tblastn`, inspect HSP alignments, and annotate hits directly onto your query. *(Online NCBI BLAST and UCSC Genome Browser workflows are handled via the **PyBioEdit Browser Connector** extension.)*
* **pLannotate:** Automatically annotate engineered plasmids using local pLannotate if installed.
* **RNA Secondary Structure (ViennaRNA):** Predict single-sequence MFE/centroid/MEA folds (`RNAfold`), alignment consensus structures (`RNAalifold`), and 2-sequence dimers (`RNAcofold`) with a 4-tab parameter panel (**General**, **Thermo**, **Algo / Plot**, **Advanced**), live CLI preview, 2D SVG visualization (`RNAplot`), SVG/PNG export, and one-click stem annotation back onto your sequence.

---

## Part 5: Browser Connector Workflows

PyBioEdit runs a local loopback server on `http://127.0.0.1:27182` while open. When the **PyBioEdit Connector** extension is installed, supported sites display a teal toolbar badge (`BLST`, `UCSC`, `NCBI`, `ADDG`, `ENS`, `UNIP`).

### Pulling Sequences from PyBioEdit into Web Forms
1. Open a supported web form (NCBI BLAST, UCSC BLAT, Ensembl `/blast`, UniProt BLAST/Align).
2. Click the extension icon. The popup shows a preview of your current PyBioEdit selection (including subselection coordinates or multi-FASTA count) and a **document dropdown** to pick any open sequence without leaving the browser.
3. If your selected sequence's molecule type (`DNA` vs. `PROTEIN`) mismatches the target form, an inline warning appears before you inject.
4. Click **Pull Sequence(s) from PyBioEdit**.

### Importing from Supported Sites
* **NCBI BLAST:** On any completed BLAST results page, click **Import BLAST Hits (`RID`)** to fetch the XML hits into PyBioEdit's BLAST viewer.
* **NCBI Nucleotide & Protein (Entrez):** Import a single accession page (respecting `?from=&to=&strand=` sub-regions) or check multiple boxes on a search results page to batch-import full GenBank/GenPept records.
* **UCSC Genome Browser:** On any `hgTracks` view, click **Import UCSC (...)** to fetch the genomic DNA and visible annotation tracks:
  * **Tri-state Track & Feature Tree:** Expand tracks to check/uncheck individual features or whole tracks.
  * **Inline Per-Track Score Filters:** Scored tracks display `Min` / `Max` spinboxes in the **Score** column to filter features by score range before import, plus a **Reset Score Filters** button.
  * **Color Modes:** Switch live between **UCSC / Score-Shaded** (per-item `itemRgb` takes highest priority, followed by score-intensity shading and `trackDb` colors) and **Uniform Track Color**.
  * **Continuous Track Protection:** Per-base continuous and multi-alignment tracks (`phastCons*`, `phyloP*`, `multiz*`, `.wig`, `.bigWig`, `bedGraph`) are automatically skipped and reported in the summary so large genomic windows stay fast.
* **Addgene:** On any plasmid page, the extension uses your active browser session to locate and download the GenBank (`.gbk`), SnapGene (`.dna`), or FASTA sequence and send it to PyBioEdit.
* **Ensembl:** Supports both the **new Ensembl web interface** (`/entity-viewer/`, `/genome-browser/`, `/sequence-viewer/`, `/blast`) and legacy URLs (`?g=`, `?t=`, `?p=`, `?r=`, including `grch37.ensembl.org`). Automatically maps exons and overlapping genes.
* **UniProtKB:** Imports single protein entries (`/uniprotkb/{ACCESSION}`) or checked search results, mapping domains, active/binding sites, modified residues, and transmembrane regions into color-coded protein annotations.

---

## Part 6: Preferences, Shortcuts & Troubleshooting

### Preferences
Open **Edit -> Preferences** to configure:
* **NCBI Settings:** Email address and optional NCBI API key (recommended for higher Entrez/BLAST rate limits).
* **External Tool Paths:** Custom paths for `mafft`, `muscle`, `clustalo`, `blastn`/`blastp`, `primer3_core`, `plannotate`, and `viennarna`.
* **SSL Verification:** Enabled by default (`verify_ssl=True`); disable only on corporate networks with self-signed inspection proxies.
* **Themes & Keybindings:** Switch light/dark themes and customize keyboard shortcuts.

### Installing & Configuring ViennaRNA (Local Binaries)

PyBioEdit integrates with the locally installed **ViennaRNA Package** (`RNAfold`, `RNAalifold`, `RNAcofold`, and `RNAplot`) without bundling its binaries.

#### 1. Install the ViennaRNA Package
* **Windows:**
  1. Download the official Windows installer from the TBI University of Vienna website: `https://www.tbi.univie.ac.at/RNA/#download`
  2. Run the installer (default location: `C:\Program Files (x86)\ViennaRNA Package\`).
  3. *Note:* The Windows installer does not automatically add ViennaRNA to your system `PATH`. PyBioEdit automatically checks `C:\Program Files (x86)\ViennaRNA Package` and `C:\Program Files\ViennaRNA Package`, or you can set a custom path below.
* **macOS:**
  * Install the official `.dmg` package from `https://www.tbi.univie.ac.at/RNA/#download`, **or** install via Bioconda / Pixi:
    ```bash
    conda install -c bioconda viennarna
    ```
* **Linux:**
  * **Ubuntu / Debian:** Download the `.deb` package from the ViennaRNA download page (or install from Bioconda):
    ```bash
    sudo apt install ./viennarna_*.deb
    ```
  * **Fedora / openSUSE:** Download the matching `.rpm` package from the ViennaRNA download page and install with `dnf` or `zypper`.
  * **Bioconda / Pixi (any Linux/macOS):**
    ```bash
    conda install -c bioconda viennarna
    ```

#### 2. Configure the Path in PyBioEdit
If ViennaRNA is installed in a non-default location (such as a Conda environment or custom folder):
1. Open **Edit -> Preferences** and select the **External Tools & APIs** tab.
2. Locate the **`viennarna:`** field and click **Browse...** to select your `RNAfold` executable (e.g., `C:\Program Files (x86)\ViennaRNA Package\RNAfold.exe` or `/path/to/env/bin/RNAfold`), or paste the path to the ViennaRNA `bin` folder directly.
3. Click **Save**. PyBioEdit automatically resolves `RNAalifold`, `RNAcofold`, and `RNAplot` from the same directory.
4. Open **Tools -> RNA Secondary Structure (ViennaRNA)...** (or right-click a sequence name) to verify that the green **"ViennaRNA detected"** banner appears at the top of the dialog.

### Troubleshooting the Browser Connector
* **Extension shows *"PyBioEdit not running"*:**
  1. Confirm PyBioEdit is open and check the status bar for any port `27182` bind error.
  2. Test the loopback server in a terminal:
     ```bash
     curl -i -H "X-PyBioEdit-Connector: 1" http://127.0.0.1:27182/api/v1/health
     ```
  3. On Linux/corporate desktops with an HTTP proxy, add `127.0.0.1,localhost` to your proxy bypass list.
  4. Click **Retry** in the extension popup after launching PyBioEdit.
* **Addgene says no sequence found:** Make sure you are logged into `addgene.org` in the same browser profile, then reload the Addgene tab and retry.
* **Extension doesn't detect a newly updated site:** Open `chrome://extensions`, click **Reload** on **PyBioEdit Connector**, and refresh the target browser tab.
