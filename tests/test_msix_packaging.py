"""Headless tests for Microsoft Store MSIX manifest rendering and staging."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = REPO_ROOT / "scripts" / "build_msix.py"
TEMPLATE_PATH = REPO_ROOT / "packaging" / "msix" / "AppxManifest.xml.template"


def _load_build_msix():
    spec = importlib.util.spec_from_file_location("build_msix", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class TestMsixPackaging(unittest.TestCase):
    def test_to_msix_version_normalizes_semver(self) -> None:
        mod = _load_build_msix()
        self.assertEqual(mod.to_msix_version("1.2.0"), "1.2.0.0")
        self.assertEqual(mod.to_msix_version("v1.2.3"), "1.2.3.0")
        self.assertEqual(mod.to_msix_version("1.2.0.4"), "1.2.0.4")
        with self.assertRaises(ValueError):
            mod.to_msix_version("1.2")

    def test_render_manifest_produces_valid_xml_with_full_trust(self) -> None:
        mod = _load_build_msix()
        xml_str = mod.render_manifest(
            TEMPLATE_PATH,
            identity_name="ExamplePub.PyBioEdit",
            publisher="CN=11111111-2222-3333-4444-555555555555",
            publisher_display_name="Example Publisher",
            version="1.2.0",
        )
        root = ET.fromstring(xml_str)
        self.assertIn("ExamplePub.PyBioEdit", xml_str)
        self.assertIn('Version="1.2.0.0"', xml_str)
        self.assertIn('Executable="PyBioEdit.exe"', xml_str)
        self.assertIn('Name="runFullTrust"', xml_str)
        for ext in (".fasta", ".fas", ".fsa", ".genbank", ".embl", ".emb", ".fq", ".fastq", ".sth", ".ab1"):
            self.assertIn(f">{ext}<", xml_str)
        self.assertTrue(root.tag.endswith("Package"))

    def test_stage_msix_layout_creates_manifest_and_assets(self) -> None:
        mod = _load_build_msix()
        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            bundle = tpath / "bundle"
            bundle.mkdir()
            (bundle / "PyBioEdit.exe").write_bytes(b"MZ")
            staging = tpath / "staging"

            mod.stage_msix_layout(
                bundle,
                staging,
                template_path=TEMPLATE_PATH,
                identity_name="ExamplePub.PyBioEdit",
                publisher="CN=11111111-2222-3333-4444-555555555555",
                publisher_display_name="Example Publisher",
                version="1.2.0",
            )
            self.assertTrue((staging / "PyBioEdit.exe").is_file())
            self.assertTrue((staging / "AppxManifest.xml").is_file())
            for asset_name, _w, _h in mod.STORE_ASSET_SPECS:
                self.assertTrue((staging / "Assets" / asset_name).is_file(), f"Missing {asset_name}")


    def test_fsa_extension_detected_as_fasta(self) -> None:
        from pybioedit.io.registry import detect_file_format

        self.assertEqual(detect_file_format("sample.fsa"), "fasta")
        self.assertEqual(detect_file_format("sample.FSA"), "fasta")

if __name__ == "__main__":
    unittest.main()
