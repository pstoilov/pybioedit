# Privacy Policy for PyBioEdit & PyBioEdit Connector

**Last updated:** December 16, 2026

PyBioEdit is an open-source desktop bioinformatics application for biological sequence alignment, Sanger chromatogram inspection, plasmid mapping, and molecular biology analysis, paired with the optional **PyBioEdit Connector** browser extension. Your privacy is straightforward: **neither PyBioEdit nor the PyBioEdit Connector browser extension collects, tracks, sells, or transmits your personal data to the developer or to any analytics or advertising service.**

## 1. Information We Collect
PyBioEdit and PyBioEdit Connector do **not** require an account, do **not** include telemetry or usage analytics, and do **not** communicate with any developer-hosted backend servers.

## 2. Local Data Storage
* **Sequence and Trace Files:** All biological sequence files, alignments, chromatograms, and exported graphics remain strictly on your local device unless you explicitly send a query to a third-party bioinformatics service.
* **Preferences:** Application settings (theme, color schemes, keyboard shortcuts, local external tool paths, and optional user-supplied NCBI Entrez email/API key) are stored locally on your machine in `%USERPROFILE%\.pybioedit\preferences.json` (or `~/.pybioedit/preferences.json` on Linux/macOS).
* **Local Browser Connector Server:** When enabled, PyBioEdit listens strictly on the local loopback interface (`127.0.0.1:27182`) to exchange sequences with the PyBioEdit Connector browser extension. This traffic never leaves your computer.

## 3. PyBioEdit Connector Browser Extension
The optional **PyBioEdit Connector** extension (Chrome, Edge, and Firefox) operates only on supported public bioinformatics websites (NCBI BLAST, NCBI Entrez/Gene, UCSC Genome Browser, Ensembl, UniProtKB, and Addgene) and only when you interact with it:

* **`activeTab` permission:** Used only when you click the extension toolbar icon on a supported page to detect the page's bioinformatics context, inject sequences pulled from PyBioEdit into the web form, or read selected record identifiers for import. The extension does not monitor browsing history or unrelated tabs.
* **Loopback host permission (`http://127.0.0.1/*`):** Used exclusively to communicate with the local PyBioEdit desktop application (`127.0.0.1:27182`).
* **Addgene host permission (`https://*.addgene.org/*`):** Used exclusively when you explicitly click **Import** on an Addgene plasmid page so the extension can download plasmid sequence attachments (GenBank `.gbk`, SnapGene `.dna`, or FASTA) using your active browser session and forward them directly to your local PyBioEdit app.

## 4. User-Initiated Third-Party Bioinformatics Requests
PyBioEdit only makes outbound HTTPS network requests when **you explicitly trigger** a lookup, import, or search against public scientific databases. Depending on the feature you use, your query parameters, accession IDs, or sequence data are sent directly from your device to the relevant third-party service and are governed by that provider's privacy policy:

* **NCBI (National Center for Biotechnology Information — Entrez E-utilities & BLAST):** Receives search terms, accession numbers, sequence queries, and—if you optionally configure them in Preferences—your NCBI email address and API key.
* **UCSC Genome Browser API:** Receives genome assembly, genomic coordinate, and track queries.
* **Ensembl REST API:** Receives gene, transcript, and sequence lookup requests.
* **UniProtKB REST API:** Receives protein accession and sequence lookup requests.
* **Addgene:** Receives plasmid identifier and sequence retrieval requests.

All requests to these services use encrypted HTTPS connections. PyBioEdit does not intercept, log, or relay these requests through any intermediary server.

## 5. Data Sharing and Security
Because PyBioEdit and PyBioEdit Connector operate locally and do not collect user data on developer servers, no personal information is stored by the developer or shared with third parties beyond the user-initiated scientific database requests listed above.

## 6. Your Controls and Data Deletion
* You have full control over whether to use any online lookup feature or install the PyBioEdit Connector browser extension.
* You can view, edit, or delete all locally stored preferences—including any optional NCBI email or API key—at any time via **Edit -> Preferences** or by deleting the `.pybioedit` folder in your user profile directory.

## 7. Children's Privacy
PyBioEdit is a general-purpose scientific tool and does not knowingly collect personal information from children.

## 8. Changes to This Policy
If future versions of PyBioEdit introduce new network integrations or data-handling changes, this Privacy Policy will be updated accordingly.

## 9. Contact
For privacy questions or support, please open an issue at: https://github.com/pstoilov/pybioedit/issues
