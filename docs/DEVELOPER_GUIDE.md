# PyBioEdit Developer & Extension Guide

PyBioEdit is designed so its core models, I/O layer, tool plugins, and browser translators can be used programmatically or extended without touching the Qt6 UI.

---

## 1. Using PyBioEdit as a Headless Python Library

The `models/`, `io/`, and `tools/` packages have **no Qt6 runtime dependency** and can be imported directly from scripts or notebooks.

### Reading, Editing & Writing Sequences

```python
from pybioedit.io.alignment_io import parse_genbank, format_genbank, format_fasta
from pybioedit.models import SequenceAnnotation, SequenceRecord

# Create a record programmatically
rec = SequenceRecord.from_str(
    name="pDemo",
    seq_str="ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG",
    description="Example synthetic coding sequence",
    topology="circular",
    molecule_type="DNA",
)

# Attach an annotation (1-based inclusive coordinates)
rec.annotations.append(
    SequenceAnnotation(
        label="Demo_CDS",
        name="Demo_CDS",
        start=1,
        end=len(rec),
        category="CDS",
        strand="+",
        color="#1565c0",
        score=950.0,
        source_track="manual",
    )
)

# Scan for restriction sites (supports circular wrap-around)
sites = rec.find_restriction_sites()
print(f"Found {len(sites)} restriction site(s)")

# Export to GenBank or FASTA
gb_text = format_genbank([rec])
fa_text = format_fasta([rec])
```

### Running Built-In Local or Remote Tools Programmatically

```python
from pybioedit.tools import ToolJobSpec, create_default_tool_registry

registry = create_default_tool_registry()
print("Available tools:", [t.tool_id for t in registry.all_tools()])

# Example: Fetch an annotated UniProt protein entry
uniprot_tool = registry.get("uniprot")
spec = ToolJobSpec(
    tool_id="uniprot",
    records=[],
    params={"accessions": ["P04637"]},
)
result = uniprot_tool.run(spec)

if result.success:
    protein = result.new_records[0]
    print(protein.name, len(protein), "aa,", len(protein.annotations), "features")
```

### Shared Remote HTTP Helpers

When writing new remote API clients, reuse `pybioedit.tools.remote.http_client` so SSL settings and `User-Agent` headers stay consistent:

```python
from pybioedit.tools.remote.http_client import (
    make_bytes_requester,
    make_json_requester,
    make_text_requester,
    normalize_id_list,
)

fetch_json = make_json_requester(verify_ssl=True, user_agent="PyBioEdit/1.0 (MyClient)")
ids = normalize_id_list("P04637, Q9Y251; P04637")  # -> ["P04637", "Q9Y251"]
```

---

## 2. Writing a New Tool Plugin

1. Create a module under `src/pybioedit/tools/` (for local CLI tools) or `src/pybioedit/tools/remote/` (for web APIs).
2. Subclass `BaseToolPlugin` (or `BaseLocalTool`) and implement `run()`:

```python
from __future__ import annotations

import threading
from pybioedit.config.preferences import UserPreferences
from pybioedit.models import SequenceRecord
from pybioedit.tools.base import (
    BaseToolPlugin,
    ProgressCallback,
    ToolCancelledError,
    ToolJobResult,
    ToolJobSpec,
)


class MyCustomTool(BaseToolPlugin):
    tool_id = "my_custom_tool"
    display_name = "My Custom Analysis"
    is_remote = False

    def run(
        self,
        spec: ToolJobSpec,
        prefs: UserPreferences | None = None,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        if cancel_event is not None and cancel_event.is_set():
            raise ToolCancelledError("Cancelled.")
        if progress_cb is not None:
            progress_cb("Running custom analysis...")

        rows = [(r.name, len(r), r.molecule_type) for r in spec.records]
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=f"Analyzed {len(spec.records)} sequence(s).",
            columns=["Name", "Length", "Molecule"],
            tabular_rows=rows,
        )
```

3. Register the plugin in `create_default_tool_registry()` inside `src/pybioedit/tools/__init__.py`.

---

## 3. Writing a New Browser Extension Translator

Adding support for a new bioinformatics website requires three small steps:

### Step 1: Add `browser-extension/translators/mysite.js`
Register a translator object on `globalThis.PyBioEditTranslators`:

```javascript
globalThis.PyBioEditTranslators = globalThis.PyBioEditTranslators || [];

globalThis.PyBioEditTranslators.push({
  id: "mysite",
  label: "MyBioSite",
  badge: "MBS",
  matches: (url) => /^https:\/\/(?:www\.)?mybiosite\.org\//i.test(url),

  detect: (doc, url) => ({
    canInject: Boolean(doc.querySelector("textarea#seq-input")),
    injectMolecule: "any", // "dna", "protein", or "any"
    canExtract: /\/entry\/([A-Za-z0-9_]+)/i.test(url),
    extractLabel: "Import from MyBioSite"
  }),

  inject: (doc, selection) => {
    const box = doc.querySelector("textarea#seq-input");
    const val = selection.fasta || selection.active?.fasta || selection.sequence || "";
    return globalThis.PyBioEditTranslatorUtils.setTextareaValue(box, val);
  },

  extract: (_doc, url) => {
    const m = url.match(/\/entry\/([A-Za-z0-9_]+)/i);
    return {
      source: "mysite",
      page_url: url,
      action: "open_new",
      payload: { entry_id: m ? m[1] : "" }
    };
  }
});
```

### Step 2: Register in `browser-extension/manifest.json`
Add the site's URL pattern to `content_scripts[0].matches` and `"translators/mysite.js"` to `content_scripts[0].js` (after `"translators/common.js"` and before `"content.js"`).

### Step 3: Map the Import Payload in Python
In `src/pybioedit/connector_imports.py`, handle `source == "mysite"` inside `build_import_job_spec()` and return `(tool_id, ToolJobSpec(...), label)`.

---

## 4. Running the Test Suite

PyBioEdit uses Python's built-in `unittest` runner (no external test runner required):

```bash
# Linux / macOS
PYTHONPATH=src .venv/bin/python -m unittest discover -s tests -v

# Windows (PowerShell)
$env:PYTHONPATH="src"; .\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

* Tests that require a live Qt6 `QApplication` automatically skip when `PySide6` is not installed, while running in full inside `.venv` with `PySide6`.
* Always reload the unpacked extension in `chrome://extensions` after editing files under `browser-extension/`.
* When adding a new local or remote tool plugin to `create_default_tool_registry()`, update the exact plugin ID assertions in `tests/test_phase3.py` (`test_default_registry_contains_all_local_and_remote_tools`).

---

## 5. Maintaining Project Documentation (`docs/dev/`)

Long-term architecture, behavioral contracts, decisions, and session logs live under `docs/dev/`:

* `docs/dev/PROJECT_STATE.md` — current baseline, subsystem health, and next priorities.
* `docs/dev/MODULE_INDEX.md` — **auto-generated** AST/JS module inventory. Refresh it after adding or refactoring modules:
  ```bash
  python scripts/generate_module_index.py
  python scripts/generate_module_index.py --check
  ```
* `docs/dev/BEHAVIOR_SPEC.md` — current vs. expected module & UI behaviors mapped to regression tests.
* `docs/dev/DECISIONS.md` — append-only Architecture Decision Records (ADRs).
* `docs/dev/SESSION_LOG.md` — reverse-chronological engineering log.
* `docs/dev/RELEASE_AND_CI.md` — release checklist, packaging scripts, and GitHub Actions behavior.
* `docs/dev/DOC_MAINTENANCE_GUIDE.md` — detailed workflow for session initialization, handoff, automations, and release sync.
* `docs/dev/DOC_QUICK_REF.md` — 1-page quick-reference cheat sheet for daily documentation upkeep.

