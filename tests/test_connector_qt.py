"""Unit and Qt integration tests for ConnectorBridge wiring in QtMainWindow."""

from __future__ import annotations

import ast
import importlib.util
import json
import socket
import threading
import unittest
from pathlib import Path
from types import SimpleNamespace
from urllib.request import Request, urlopen

from pybioedit.controllers import AlignmentController
from pybioedit.models import SequenceRecord


def _get_free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("127.0.0.1", 0))
        return int(sock.getsockname()[1])


class TestConnectorQtWiring(unittest.TestCase):
    def test_main_window_source_wires_connector_bridge(self) -> None:
        mw_path = Path(__file__).resolve().parents[1] / "src" / "pybioedit" / "ui_qt" / "main_window.py"
        src = mw_path.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(mw_path))

        self.assertIn("from ..connector_qt import ConnectorBridge", src)
        self.assertIn("def get_selection_for_connector(", src)
        self.assertIn("def handle_browser_import(", src)
        self.assertIn("def _connector_record_molecule(", src)
        self.assertIn("def build_connector_selection_payload(", src)
        self.assertIn("def _start_app_connector(", src)
        self.assertIn("app.aboutToQuit.connect(bridge.stop)", src)
        self.assertIsNotNone(tree)

    def test_selection_payload_and_live_bridge_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")

        from PySide6.QtWidgets import QApplication
        from pybioedit.connector_qt import ConnectorBridge
        from pybioedit.ui_qt.main_window import QtMainWindow, build_connector_selection_payload

        app = QApplication.instance() or QApplication([])
        rec1 = SequenceRecord.from_str("TP53_CDS", "ATG-GAG-GAG-CCG")
        rec2 = SequenceRecord.from_str("BRCA1_CDS", "ATGGATTTATCTGCT")
        win = QtMainWindow(records=[rec1, rec2])

        # Full sequence selection (ungapped)
        payload = win.get_selection_for_connector()
        self.assertEqual(payload["active"]["id"], "0:0")
        self.assertEqual(payload["active"]["name"], "TP53_CDS")
        self.assertEqual(payload["active"]["sequence"], "ATGGAGGAGCCG")
        self.assertFalse(payload["active"]["is_subselection"])
        self.assertEqual(len(payload["open_documents"]), 2)

        # Specific doc_id lookup
        payload_doc1 = build_connector_selection_payload([win], active_window=win, doc_id="0:1")
        self.assertEqual(payload_doc1["active"]["name"], "BRCA1_CDS")
        self.assertEqual(payload_doc1["active"]["sequence"], "ATGGATTTATCTGCT")

        # Multiple selected sequences
        win.controller.selected_rows = {0, 1}
        payload_multi = win.get_selection_for_connector()
        self.assertEqual(payload_multi["count"], 2)
        self.assertEqual([s["name"] for s in payload_multi["selected"]], ["TP53_CDS", "BRCA1_CDS"])
        self.assertEqual(
            payload_multi["fasta"],
            ">TP53_CDS\nATGGAGGAGCCG\n>BRCA1_CDS\nATGGATTTATCTGCT",
        )
        win.controller.selected_rows = {0}

        # Multi-row rectangular block subselection
        win.controller.block_selection = (0, 1, 0, 6)
        payload_sub = win.get_selection_for_connector()
        self.assertEqual(payload_sub["count"], 2)
        self.assertTrue(payload_sub["active"]["is_subselection"])
        self.assertEqual(payload_sub["active"]["range"], {"start": 1, "end": 7})
        self.assertEqual(payload_sub["selected"][0]["sequence"], "ATGGAG")
        self.assertEqual(payload_sub["selected"][1]["sequence"], "ATGGATT")
        self.assertIn(">TP53_CDS:1-7\nATGGAG", payload_sub["fasta"])
        self.assertIn(">BRCA1_CDS:1-7\nATGGATT", payload_sub["fasta"])
        win.controller.block_selection = None

        # Live end-to-end HTTP -> ConnectorBridge -> QtMainWindow
        port = _get_free_port()
        bridge = ConnectorBridge(
            app_version="1.0.0-test",
            selection_provider=win.get_selection_for_connector,
            parent=win,
            port=port,
        )
        launched_jobs: list[tuple] = []
        win._launch_tool_runner = lambda plugin, spec, title_override=None: launched_jobs.append(
            (plugin.tool_id, spec, title_override)
        )
        bridge.import_requested.connect(win.handle_browser_import)
        self.assertTrue(bridge.start())

        result_box: dict = {}

        def _client_worker() -> None:
            try:
                req_sel = Request(
                    f"http://127.0.0.1:{port}/api/v1/selection",
                    headers={"X-PyBioEdit-Connector": "1"},
                    method="GET",
                )
                with urlopen(req_sel, timeout=5) as resp:
                    result_box["selection"] = json.loads(resp.read().decode("utf-8"))

                imp_body = json.dumps(
                    {
                        "source": "ncbi_blast",
                        "page_url": "https://blast.ncbi.nlm.nih.gov/Blast.cgi?RID=ABC123",
                        "action": "open_new",
                        "payload": {"rid": "ABC123", "program": "blastn"},
                    }
                ).encode("utf-8")
                req_imp = Request(
                    f"http://127.0.0.1:{port}/api/v1/import",
                    data=imp_body,
                    headers={"X-PyBioEdit-Connector": "1", "Content-Type": "application/json"},
                    method="POST",
                )
                with urlopen(req_imp, timeout=5) as resp:
                    result_box["import_status"] = resp.status
                    result_box["import"] = json.loads(resp.read().decode("utf-8"))
            except Exception as exc:
                result_box["error"] = exc

        t = threading.Thread(target=_client_worker, daemon=True)
        t.start()
        while t.is_alive():
            app.processEvents()
            t.join(timeout=0.02)
        app.processEvents()

        bridge.stop()
        win.close()

        self.assertNotIn("error", result_box, f"HTTP client failed: {result_box.get('error')}")
        self.assertTrue(result_box["selection"]["ok"])
        self.assertEqual(result_box["selection"]["active"]["name"], "TP53_CDS")
        self.assertEqual(result_box["import_status"], 202)
        self.assertTrue(result_box["import"]["ok"])
        self.assertEqual(win._last_connector_import[0]["payload"]["rid"], "ABC123")
        self.assertEqual(len(launched_jobs), 1)
        self.assertEqual(launched_jobs[0][0], "ncbi_blast")
        self.assertEqual(launched_jobs[0][1].params["rid"], "ABC123")


    def test_ncbi_blast_translator_skips_molecule_warning(self) -> None:
        nb_path = Path(__file__).resolve().parents[1] / "browser-extension" / "translators" / "ncbi_blast.js"
        nb_src = nb_path.read_text(encoding="utf-8")
        self.assertIn('injectMolecule: "any"', nb_src)

    def test_protein_fasta_selection_reports_protein_molecule_when_pyside6_installed(self) -> None:
        if importlib.util.find_spec("PySide6") is None:
            self.skipTest("PySide6 not installed in this environment")

        from PySide6.QtWidgets import QApplication
        from pybioedit.ui_qt.main_window import QtMainWindow, _connector_record_molecule

        _ = QApplication.instance() or QApplication([])
        # Protein record loaded from FASTA defaults to molecule_type="DNA", is_toggled_protein=False
        prot_rec = SequenceRecord.from_str("TP53_HUMAN", "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPS")
        self.assertFalse(prot_rec.is_toggled_protein)
        self.assertEqual(_connector_record_molecule(prot_rec), "protein")

        dna_rec = SequenceRecord.from_str("TP53_CDS", "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAG")
        self.assertEqual(_connector_record_molecule(dna_rec), "dna")

        win = QtMainWindow(records=[prot_rec])
        try:
            payload = win.get_selection_for_connector()
            self.assertEqual(payload["active"]["molecule"], "protein")
            self.assertEqual(payload["selected"][0]["molecule"], "protein")
            self.assertEqual(payload["open_documents"][0]["molecule"], "protein")
        finally:
            win.close()


if __name__ == "__main__":
    unittest.main()
