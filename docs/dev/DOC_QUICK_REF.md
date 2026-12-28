# PyBioEdit Documentation — Quick-Reference Card

> **1-page cheat sheet** for keeping PyBioEdit's documentation cohesive across sessions and releases. For full rationale, templates, and automation details, see [`DOC_MAINTENANCE_GUIDE.md`](DOC_MAINTENANCE_GUIDE.md).

---

## 1. Which File Do I Update?

| When You... | Update This File | Mode |
| :--- | :--- | :--- |
| Add, rename, or refactor any `.py` or `.js` module/class/function | `docs/dev/MODULE_INDEX.md` (via script) | **Auto-generated** |
| Finish any working session or fix a non-trivial bug | `docs/dev/SESSION_LOG.md` | **Append-only** |
| Change UI workflow, shortcuts, edge cases, or tool contracts | `docs/dev/BEHAVIOR_SPEC.md` | **Curated** |
| Settle an architectural, security, or packaging trade-off | `docs/dev/DECISIONS.md` | **Append-only (ADR)** |
| Change release version, subsystem health, or next priorities | `docs/dev/PROJECT_STATE.md` | **Curated** |
| Add/remove a package, thread boundary, or external library | `docs/ARCHITECTURE.md` | **Curated** |
| Change CI triggers, PyInstaller flags, or release steps | `docs/dev/RELEASE_AND_CI.md` | **Curated** |
| Add a user-facing feature, tool, or installation step | `docs/USER_MANUAL.md`, `CHANGELOG.md` | **Curated** |
| Explore a new feature or record open design decisions | `docs/dev/plans/NNN-*.md`, `docs/dev/plans/README.md`, GitHub Issue | **Pre-impl** |
| Park a bug or task to revisit later | GitHub Issue (`status:parked`) | **Triage** |
| Change agent invariants or repeatable runbooks | `AGENTS.md`, `.agents/skills/*/SKILL.md` | **Agent config** |

---

## 0. Returning After Weeks Away? (60-Second Reset)

You only need to remember **this file** (`docs/dev/DOC_QUICK_REF.md`). To pick back up cleanly:
1. Open **`docs/dev/PROJECT_STATE.md`** + top entry of **`docs/dev/SESSION_LOG.md`** to see where the repo stands.
2. Open **`docs/dev/plans/README.md`** (for feature design) or **GitHub Issues** (`status:in-progress` / `status:ready` / `status:parked`) to pick your next task.
3. Run the 2-minute Session Initialization below.

---

## 2. Session Initialization (Start of Session — 2 min)

1. **Sync & verify clean tree:**
   ```powershell
   git status -s
   git log -3 --oneline
   ```
2. **Load context:**
   * **Antigravity (default):** Root `AGENTS.md` is auto-loaded and instructs the agent to read these files directly—no manual attachments or zip snapshots needed.
   * **Web chat / external AI (optional fallback):** Read or attach these 3 files when starting a new session:
     * `docs/dev/PROJECT_STATE.md` — current baseline, health, known drift.
     * `docs/dev/SESSION_LOG.md` (top 1–2 entries) — recent changes & open follow-ups.
     * `docs/dev/BEHAVIOR_SPEC.md` (relevant subsystem section) — invariants & tests.
3. **If sharing a snapshot with an external AI session (optional fallback):**
   ```powershell
   git archive --format=zip --output=pybioedit-snapshot.zip HEAD
   ```

---

## 3. Session Handoff (End of Session — 5 min)

> **Antigravity shortcut:** Ask the agent to run the **`session-handoff`** skill (`.agents/skills/session-handoff/SKILL.md`), or run the steps manually below.

Run in order before committing:

```powershell
# 1. Regenerate auto-maintained module index
python scripts/generate_module_index.py

# 2. Verify index freshness + full test suite
python scripts/generate_module_index.py --check
pytest -v
```

Then check the **3-file handoff ritual**:
- [ ] **`docs/dev/SESSION_LOG.md`** — prepend 5–10 bullets (Goal, Changes, Bugs & Root Causes, Test Count, Open Follow-Ups).
- [ ] **`docs/dev/PROJECT_STATE.md`** — update only if baseline, subsystem status, or priorities shifted.
- [ ] **`docs/dev/BEHAVIOR_SPEC.md` / `DECISIONS.md`** — update only if a UI/module contract or architectural rule changed.
- [ ] **`CHANGELOG.md`** — add user-visible items under `## [Unreleased]`.

---

## 4. Common Commands

| Task | Windows (PowerShell) | Linux / macOS |
| :--- | :--- | :--- |
| Refresh module index | `python scripts/generate_module_index.py` | `python3 scripts/generate_module_index.py` |
| Check index drift (CI-safe) | `python scripts/generate_module_index.py --check` | `python3 scripts/generate_module_index.py --check` |
| Apply patch + run tests | `.\scripts\apply_update.ps1 .\fix.patch` | `./scripts/apply_update.sh ./fix.patch` |
| Run doc & index tests only | `pytest tests/test_dev_docs_and_index.py -v` | `pytest tests/test_dev_docs_and_index.py -v` |
| Package Chrome + Firefox ext | `python scripts/build_extension.py --out-dir dist` | `python3 scripts/build_extension.py --out-dir dist` |

---

## 5. Pre-Release Alignment (Before `git tag -a vX.Y.Z`)

> **Antigravity shortcut:** Ask the agent to run the **`release-prep`** skill (`.agents/skills/release-prep/SKILL.md`), or follow the checklist below.

- [ ] Align versions in **`pyproject.toml`**, **`src/pybioedit/__init__.py`**, and **`browser-extension/manifest.json`**.
- [ ] Move `[Unreleased]` entries in `CHANGELOG.md` into `[X.Y.Z] - YYYY-MM-DD`.
- [ ] Run `python scripts/generate_module_index.py --check` and `pytest -v`.
- [ ] Push `main`, then push annotated tag: `git tag -a vX.Y.Z -m "Release vX.Y.Z" && git push origin vX.Y.Z`.
