"""Tests verifying the developer documentation suite and AST module index generator."""

from __future__ import annotations

import subprocess
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]


class TestDevDocsAndIndex(unittest.TestCase):
    def test_dev_doc_files_exist_with_expected_sections(self) -> None:
        required = {
            "CHANGELOG.md": "## [Unreleased]",
            "docs/ARCHITECTURE.md": "## 5. Threading & Signal Ownership",
            "docs/DEVELOPER_GUIDE.md": "## 5. Maintaining Project Documentation",
            "docs/dev/PROJECT_STATE.md": "## 1. Current Baseline",
            "docs/dev/MODULE_INDEX.md": "# PyBioEdit Module & API Index",
            "docs/dev/BEHAVIOR_SPEC.md": "## 1. Alignment Canvas & Main Window",
            "docs/dev/DECISIONS.md": "### ADR-004:",
            "docs/dev/SESSION_LOG.md": "# PyBioEdit — Development Session Log",
            "docs/dev/RELEASE_AND_CI.md": "## 4. Release Checklist",
            "docs/dev/DOC_MAINTENANCE_GUIDE.md": "## 2. Session Initialization Protocol",
            "docs/dev/DOC_QUICK_REF.md": "## 1. Which File Do I Update?",
            "docs/dev/plans/README.md": "# PyBioEdit — Feature Planning Index",
            "docs/dev/plans/001-pcr-workflow.md": "# Plan 001: Virtual PCR Workflow & Gel Simulation",
            "docs/dev/plans/002-cloning-projects.md": "# Plan 002: Cloning Project Planning, Simulation & Verification",
            "docs/dev/plans/003-cre-frt-recombination.md": "# Plan 003: Cre/FRT Site-Specific Recombination",
            ".github/ISSUE_TEMPLATE/config.yml": "blank_issues_enabled:",
            ".github/ISSUE_TEMPLATE/bug_report.yml": "name: Bug Report",
            ".github/ISSUE_TEMPLATE/feature_proposal.yml": "name: Feature Proposal / Epic",
            ".github/ISSUE_TEMPLATE/parked_task.yml": "name: Parked / Deferred Task",
        }
        for rel, marker in required.items():
            path = REPO_ROOT / rel
            self.assertTrue(path.is_file(), f"Missing documentation file: {rel}")
            text = path.read_text(encoding="utf-8")
            self.assertIn(marker, text, f"Expected marker '{marker}' in {rel}")

    def test_module_index_generator_check_passes(self) -> None:
        script = REPO_ROOT / "scripts" / "generate_module_index.py"
        self.assertTrue(script.is_file())
        proc = subprocess.run(
            [sys.executable, str(script), "--check"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, msg=f"stdout={proc.stdout}\nstderr={proc.stderr}")


if __name__ == "__main__":
    unittest.main()
