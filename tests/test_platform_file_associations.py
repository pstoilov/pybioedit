"""Headless tests for macOS Info.plist patching and Linux XDG desktop/MIME installer."""

from __future__ import annotations

import importlib.util
import os
import plistlib
import subprocess
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
MACOS_SCRIPT = REPO_ROOT / "scripts" / "patch_macos_plist.py"
LINUX_SCRIPT = REPO_ROOT / "scripts" / "install_linux_desktop.sh"


def _load_patch_macos_plist():
    spec = importlib.util.spec_from_file_location("patch_macos_plist", MACOS_SCRIPT)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class TestPlatformFileAssociations(unittest.TestCase):
    def test_patch_macos_plist_adds_document_types_idempotently(self) -> None:
        mod = _load_patch_macos_plist()
        with tempfile.TemporaryDirectory() as tmp:
            plist_path = Path(tmp) / "Info.plist"
            with plist_path.open("wb") as fh:
                plistlib.dump({"CFBundleIdentifier": "org.pybioedit.PyBioEdit"}, fh)

            mod.patch_info_plist(plist_path)
            mod.patch_info_plist(plist_path)  # idempotent

            with plist_path.open("rb") as fh:
                data = plistlib.load(fh)

            doc_types = data["CFBundleDocumentTypes"]
            self.assertEqual(len(doc_types), 2)
            all_exts = {ext for dt in doc_types for ext in dt["CFBundleTypeExtensions"]}
            for ext in ("fasta", "fa", "fsa", "gb", "dna", "fastq", "ab1", "abi", "scf"):
                self.assertIn(ext, all_exts)

    def test_linux_desktop_installer_creates_valid_mime_and_uninstalls(self) -> None:
        if os.name == "nt":
            self.skipTest("POSIX bash test")
        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            fake_bin = tpath / "PyBioEdit"
            fake_bin.write_text("#!/bin/sh\n", encoding="utf-8")
            fake_bin.chmod(0o755)
            xdg_home = tpath / "xdg_data"

            env = os.environ.copy()
            env["XDG_DATA_HOME"] = str(xdg_home)

            res = subprocess.run(
                ["bash", str(LINUX_SCRIPT), str(fake_bin)],
                env=env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(res.returncode, 0, res.stderr)

            desktop = xdg_home / "applications" / "pybioedit.desktop"
            mime = xdg_home / "mime" / "packages" / "pybioedit.xml"
            self.assertTrue(desktop.is_file())
            self.assertTrue(mime.is_file())
            self.assertIn("%F", desktop.read_text(encoding="utf-8"))

            root = ET.fromstring(mime.read_text(encoding="utf-8"))
            globs = [el.attrib.get("pattern") for el in root.iter() if el.tag.endswith("glob")]
            for pat in ("*.fasta", "*.fsa", "*.gb", "*.dna", "*.ab1", "*.scf"):
                self.assertIn(pat, globs)

            res_rm = subprocess.run(
                ["bash", str(LINUX_SCRIPT), "--uninstall"],
                env=env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(res_rm.returncode, 0, res_rm.stderr)
            self.assertFalse(desktop.exists())
            self.assertFalse(mime.exists())


if __name__ == "__main__":
    unittest.main()
