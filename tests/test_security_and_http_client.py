"""Unit tests for connector server security hardening, shared HTTP helpers, and extension allowlists."""

from __future__ import annotations

import json
import unittest
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from pybioedit.connector_server import ConnectorServer, MAX_IMPORT_BODY_BYTES
from pybioedit.tools.remote.http_client import normalize_id_list


class TestSecurityAndHttpClient(unittest.TestCase):
    def setUp(self) -> None:
        self.server = ConnectorServer(
            app_version="1.1.0-test",
            get_selection_cb=lambda _doc_id: {"active": None, "selected": [], "count": 0},
            on_import_cb=lambda _payload, job_id: f"Accepted {job_id}",
            port=0,
            max_body_bytes=512,
        )
        self.server.start()
        self.port = self.server._httpd.server_port

    def tearDown(self) -> None:
        self.server.stop()

    def test_default_max_body_bytes_is_25_mib(self) -> None:
        self.assertEqual(MAX_IMPORT_BODY_BYTES, 25 * 1024 * 1024)

    def test_rejects_non_loopback_host_header(self) -> None:
        req = Request(
            f"http://127.0.0.1:{self.port}/api/v1/health",
            headers={
                "Host": "evil.example.com:27182",
                "X-PyBioEdit-Connector": "1",
            },
        )
        with self.assertRaises(HTTPError) as ctx:
            urlopen(req, timeout=5)
        self.assertEqual(ctx.exception.code, 403)

    def test_accepts_localhost_host_header(self) -> None:
        req = Request(
            f"http://127.0.0.1:{self.port}/api/v1/health",
            headers={
                "Host": f"localhost:{self.port}",
                "X-PyBioEdit-Connector": "1",
            },
        )
        with urlopen(req, timeout=5) as resp:
            self.assertEqual(resp.status, 200)
            body = json.loads(resp.read().decode("utf-8"))
            self.assertTrue(body["ok"])

    def test_rejects_oversized_import_payload_with_413(self) -> None:
        oversized = json.dumps({"source": "addgene", "payload": {"genbank_text": "A" * 1024}}).encode("utf-8")
        req = Request(
            f"http://127.0.0.1:{self.port}/api/v1/import",
            data=oversized,
            method="POST",
            headers={
                "Content-Type": "application/json",
                "X-PyBioEdit-Connector": "1",
            },
        )
        with self.assertRaises(HTTPError) as ctx:
            urlopen(req, timeout=5)
        self.assertEqual(ctx.exception.code, 413)

    def test_accepts_import_within_size_limit(self) -> None:
        small = json.dumps({"source": "uniprot", "payload": {"accessions": ["P04637"]}}).encode("utf-8")
        req = Request(
            f"http://127.0.0.1:{self.port}/api/v1/import",
            data=small,
            method="POST",
            headers={
                "Content-Type": "application/json",
                "X-PyBioEdit-Connector": "1",
            },
        )
        with urlopen(req, timeout=5) as resp:
            self.assertEqual(resp.status, 202)
            body = json.loads(resp.read().decode("utf-8"))
            self.assertTrue(body["ok"])

    def test_normalize_id_list_deduplicates_and_splits(self) -> None:
        self.assertEqual(
            normalize_id_list("P04637, Q9Y251; P04637 , "),
            ["P04637", "Q9Y251"],
        )
        self.assertEqual(
            normalize_id_list(["NM_000546.6", " NM_000546.6 ", "", None, "NP_000537.3"]),
            ["NM_000546.6", "NP_000537.3"],
        )
        self.assertEqual(normalize_id_list(None), [])

    def test_extension_background_allowlist_and_common_helper_loaded_first(self) -> None:
        repo_root = Path(__file__).resolve().parents[1]
        bg_src = (repo_root / "browser-extension" / "background.js").read_text(encoding="utf-8")
        self.assertIn("ALLOWED_FETCH_REMOTE_RE", bg_src)
        self.assertIn("addgene", bg_src)

        manifest = json.loads(
            (repo_root / "browser-extension" / "manifest.json").read_text(encoding="utf-8")
        )
        js_files = manifest["content_scripts"][0]["js"]
        self.assertEqual(js_files[0], "translators/common.js")
        self.assertTrue((repo_root / "browser-extension" / "translators" / "common.js").is_file())


if __name__ == "__main__":
    unittest.main()
