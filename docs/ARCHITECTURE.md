# PyBioEdit Architecture & Library Reference

This document describes PyBioEdit's modular architecture, data flow, external library calls, and security boundaries for contributors and code auditors.

---

## 1. High-Level Architecture

```text
+-------------------------------+      HTTP (127.0.0.1:27182)      +-------------------------------+
|  Browser Extension (MV3)      | <------------------------------> |  ConnectorServer (daemon)     |
|  - popup/ (UI + doc picker)   |   GET  /api/v1/health            |  src/pybioedit/               |
|  - background.js (SW + fetch) |   GET  /api/v1/selection         |    connector_server.py        |
|  - content.js + translators/  |   POST /api/v1/import            +---------------+---------------+
+-------------------------------+                                                  | Qt Signal
                                                                                   v
+----------------------------------------------------------------------------------+---------------+
|  Qt6 Desktop UI (src/pybioedit/ui_qt/)                          ConnectorBridge (connector_qt.py)|
|  - main_window.py, alignment_canvas.py, seq_editor_window.py                                     |
|  - tool_dialogs.py (QThread worker runner, UCSC tree/filters, BLAST viewer, Primer3 dialog)      |
|  - plasmid_map_window.py, digest_window.py, gel_canvas.py, trace_window.py, rna_fold_dialog.py   |
+-------------------+--------------------------------------+---------------------------------------+
                    |                                      |
                    v                                      v
+---------------------------------------+  +-------------------------------------------------------+
|  Controllers & Core Models            |  |  I/O Layer & Tool Plugin Registry                     |
|  - controllers/alignment_controller   |  |  - io/alignment_io.py, io/registry.py, io/trace_io.py |
|  - models/sequence.py                 |  |  - tools/registry.py & tools/base.py                  |
|  - models/analysis.py, restriction.py |  |  - Local CLI: aligners, local_blast, primer3,         |
|  - models/gel.py, map_layout.py       |  |    contig_assembler, plannotate_tool                  |
|  - models/chromatogram.py, contig.py  |  |  - Remote REST: ncbi_blast, ncbi_entrez, ucsc_api,    |
+---------------------------------------+  |    addgene, ensembl, uniprot (via http_client.py)     |
                                           +-------------------------------------------------------+
```

---

## 2. Package & Module Map

| Path | Responsibility |
| :--- | :--- |
| `src/pybioedit/__main__.py` | Application entry point; initializes Qt6 `QApplication` and `MainWindow`. |
| `src/pybioedit/models/` | Core domain dataclasses (`SequenceRecord`, `SequenceAnnotation`, `RestrictionSite`, `ChromatogramData`, `DigestResult`, `GelLane`, `AssembledContig`). Pure Python—no Qt dependencies. |
| `src/pybioedit/controllers/` | Stateful editing, undo/redo, selection, and trace operations decoupled from Qt widgets. |
| `src/pybioedit/io/` | Multi-format readers/writers (`alignment_io.py`, `alignment_export.py`, `registry.py`, `trace_io.py`, `sequence_export.py`, `plasmid_export.py`, `gel_export.py`). Includes shared `resolve_genbank_feature_metadata()`. |
| `src/pybioedit/tools/` | Plugin framework (`BaseToolPlugin`, `BaseLocalTool`, `ToolJobSpec`, `ToolJobResult`, `ToolRegistry`) and local CLI wrappers (`aligners.py`, `local_blast.py`, `primer3_tool.py`, `contig_assembler.py`, `plannotate_tool.py`, `vienna_rna.py`). |
| `src/pybioedit/tools/remote/` | Remote REST API clients (`ncbi_blast.py`, `ncbi_entrez.py`, `ucsc_api.py`, `addgene.py`, `ensembl.py`, `uniprot.py`) built on shared `http_client.py` and `ssl_context.py`. |
| `src/pybioedit/connector_server.py` | Threaded stdlib HTTP loopback server (`127.0.0.1:27182`) with `Host`, `Origin`, header, and payload-size enforcement. |
| `src/pybioedit/connector_qt.py` | `QObject` bridge marshaling HTTP callbacks from the daemon thread onto the Qt main thread via `Signal`s. |
| `src/pybioedit/connector_imports.py` | Translates incoming browser JSON envelopes into `(tool_id, ToolJobSpec, display_label)`. |
| `src/pybioedit/ui_qt/` | PySide6 windows, canvases, and dialogs. |
| `src/pybioedit/config/` | User preferences (`preferences.py`), themes (`themes.py`), HiDPI helpers (`hidpi.py`), and keybindings (`keybindings.py`). |
| `browser-extension/` | Manifest V3 Chrome/Edge/Firefox extension (`background.js`, `content.js`, `popup/`, `translators/` including `ncbi_gene.js`, `icons/`). |
| `scripts/` | Maintenance & packaging helpers (`apply_update.*`, `build_extension.py`, `generate_module_index.py`, `release_fix.*`). |
| `docs/dev/` | Living engineering docs (`PROJECT_STATE.md`, `MODULE_INDEX.md`, `BEHAVIOR_SPEC.md`, `DECISIONS.md`, `SESSION_LOG.md`, `RELEASE_AND_CI.md`). |

---

## 3. External Library Call Map

| Library | Modules | Key APIs / Calls |
| :--- | :--- | :--- |
| **PySide6** (`QtWidgets`, `QtGui`, `QtCore`, `QtSvg`) | `ui_qt/*.py`, `connector_qt.py` | `QMainWindow`, `QDialog`, `QTreeWidget` / `QTreeWidgetItem` (`setItemWidget` for inline `QDoubleSpinBox`), `QTableWidget`, `QThread`, `Signal`, `QPainter`, `QPixmap`/`QColor`/`QIcon`. |
| **Biopython** (`Bio.SeqIO`, `Bio.SeqRecord`, `Bio.SeqFeature`) *(optional)* | `io/registry.py` | `SeqIO.parse()`, `SeqIO.write()`, `biopython_to_pybioedit()`, `pybioedit_to_biopython()` for EMBL/FASTQ/Stockholm/NEXUS/GenBank interop. |
| **primer3-py** (`primer3`) *(optional)* | `tools/primer3_tool.py` | `primer3.bindings.design_primers()` with automatic CLI `primer3_core` fallback. |
| **stdlib `http.server` & `threading`** | `connector_server.py` | `ThreadingHTTPServer`, `BaseHTTPRequestHandler` (`do_GET`, `do_POST`, `do_OPTIONS`), daemon `threading.Thread`. |
| **stdlib `urllib.request` & `ssl`** | `tools/remote/http_client.py`, `ssl_context.py`, `ncbi_blast.py`, `ucsc_api.py` | `Request`, `urlopen()`, `ssl.create_default_context()` (with Windows certificate store fallback when needed). |
| **stdlib `subprocess`** | `tools/base.py`, `aligners.py`, `local_blast.py`, `plannotate_tool.py`, `vienna_rna.py` | `subprocess.Popen(cmd, shell=False)` with concurrent stdout/stderr reader threads and `threading.Event` cancellation. |
| **stdlib `xml.etree.ElementTree`** | `tools/local_blast.py`, `tools/vienna_rna.py` | `ET.fromstring()` parsing NCBI BLAST XML and validating sanitized `RNAplot` SVG XML. |
| **stdlib `json`, `csv`, `base64`, `struct`** | `connector_server.py`, `io/registry.py`, `tools/remote/*.py`, `ui_qt/tool_dialogs.py` | REST JSON parsing, CSV/TSV export, base64 `.dna` transport, binary SnapGene chunk decoding. |
| **WebExtensions MV3** | `browser-extension/` | `chrome.runtime.onMessage` / `sendMessage`, `chrome.tabs.query` / `sendMessage`, `chrome.action.setBadgeText` / `setBadgeBackgroundColor`, `fetch(..., { credentials: "include" })`, `DOMParser`. |

---

## 4. Security & Auditability Model

1. **Loopback-Only Connector (`connector_server.py`):**
   * Binds strictly to `127.0.0.1` (never `0.0.0.0`).
   * Validates `Host` header against `{"127.0.0.1", "localhost"}` to prevent DNS rebinding.
   * Requires `X-PyBioEdit-Connector: 1` on non-`OPTIONS` requests and restricts CORS `Origin` to `chrome-extension://` and `moz-extension://`.
   * Enforces `MAX_IMPORT_BODY_BYTES` (`25 MiB` default), returning `413 Payload Too Large` on oversized `POST /api/v1/import` bodies.
2. **Allowlisted Remote Fetch in Extension (`background.js`):**
   * `FETCH_REMOTE` (which uses `credentials: "include"` for authenticated Addgene downloads) checks every URL against `ALLOWED_FETCH_REMOTE_RE` (`^https://([a-z0-9-]+\.)?addgene\.org/`) before calling `fetch()`.
3. **No `innerHTML` with Remote Data:**
   * The extension popup and content scripts use `textContent`, `document.createElement`, and `DOMParser` exclusively.
4. **Safe Subprocess Execution (`tools/base.py`):**
   * All external CLI tools are invoked via argument lists with `shell=False`.
5. **SSL Verification (`ssl_context.py`):**
   * Enabled by default (`verify_ssl=True`); opt-out is explicit in user preferences.

---

## 5. Threading & Signal Ownership

* **Qt Main Thread:** Owns all `QWidget` / `QMainWindow` / `QDialog` instances and `AlignmentController` / `SeqEditorController` mutations. Never mutate widgets from background threads.
* **Tool Worker Threads (`QThread`):** Local CLI and remote REST jobs (e.g., `_ToolWorker`, `_AlignerWorker`, `_ViennaRnaWorker`, `_RnaPlotWorker`) run synchronously off the UI thread, emitting Qt `Signal`s for progress, completion, and errors, and honoring `threading.Event` cancellation.
* **Connector Daemon Thread (`ConnectorServer`):** Runs `ThreadingHTTPServer` on `127.0.0.1:27182`. `ConnectorBridge` (`connector_qt.py`) marshals incoming `/api/v1/import` payloads and `/api/v1/selection` snapshots across the thread boundary via Qt signals.
