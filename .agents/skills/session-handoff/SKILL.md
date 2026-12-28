---
name: session-handoff
description: >-
  Run PyBioEdit's end-of-session verification and documentation handoff ritual.
  Use when wrapping up a development session, completing a feature or non-trivial
  bug fix, or before committing changes to refresh docs/dev/MODULE_INDEX.md,
  verify the test suite, and update docs/dev/ and CHANGELOG.md.
---

# PyBioEdit Session Handoff

Follow this procedure before committing or closing out a working session. Reference: `docs/dev/DOC_QUICK_REF.md` and `docs/dev/DOC_MAINTENANCE_GUIDE.md`.

## Steps

1. **Refresh the auto-generated module index** if any `.py` or `.js` module, class, or public function was added, renamed, or refactored (never hand-edit `docs/dev/MODULE_INDEX.md`):
   ```powershell
   .\.venv\Scripts\python.exe scripts/generate_module_index.py
   ```

2. **Verify index freshness and run tests:**
   ```powershell
   .\.venv\Scripts\python.exe scripts/generate_module_index.py --check
   .\.venv\Scripts\python.exe -m pytest -v
   ```
   Confirm `tests/test_dev_docs_and_index.py` and all affected subsystem tests pass.

3. **Update curated living docs as needed:**
   * **`docs/dev/SESSION_LOG.md`** *(always for non-trivial sessions)* — prepend a concise entry using the top template (`Goal`, `Changes`, `Bugs & Root Causes` with exact errors/causes, `Verification` test count, `Open Follow-Ups`).
   * **`docs/dev/PROJECT_STATE.md`** *(only if release baseline, subsystem status, known drift, or priorities changed)*.
   * **`docs/dev/BEHAVIOR_SPEC.md`** *(only if UI workflows, shortcuts, edge cases, or tool contracts changed)* — anchor new behaviors to their regression test files.
   * **`docs/dev/DECISIONS.md`** *(only if a new architectural, security, or packaging trade-off was settled)* — append a numbered `ADR-NNN` entry; never delete prior ADRs.
   * **`CHANGELOG.md`** *(only for user-visible changes)* — add concise bullet(s) under `## [Unreleased]`.
   * **`docs/USER_MANUAL.md`** *(only if user-facing workflows or external tool setup steps changed)*.

4. **Re-verify after doc edits:**
   ```powershell
   .\.venv\Scripts\python.exe -m pytest tests/test_dev_docs_and_index.py -v
   git status -s
   ```
   Ensure no untracked temporary files or `dist/` artifacts are staged.
