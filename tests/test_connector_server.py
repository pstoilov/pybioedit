"""Unit tests for the PyBioEdit local browser connector server."""

from __future__ import annotations

import json
import socket
import unittest
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from pybioedit.connector_server import ConnectorServer


def _get_free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("127.0.0.1", 0))
        return int(sock.getsockname()[1])


class TestConnectorServer(unittest.TestCase):
    def setUp(self) -> None:
        self.port = _get_free_port()
        self.received_imports: list[tuple[dict, str]] = []

        def get_selection(doc_id: str | None) -> dict:
            return {
                "active": {
                    "id": doc_id or "doc_01",
                    "name": "TP53_demo",
                    "molecule": "dna",
                    "sequence": "ATGGAGGAGCCGCAGTCAGATCCT",
                    "fasta": ">TP53_demo\nATGGAGGAGCCGCAGTCAGATCCT",
                },
                "open_documents": [
                    {"id": "doc_01", "name": "TP53_demo", "length": 24, "molecule": "dna"}
                ],
            }

        def on_import(payload: dict, job_id: str) -> str:
            self.received_imports.append((payload, job_id))
            return f"Queued {payload['source']} ({job_id})"

        self.server = ConnectorServer(
            app_version="1.0.2-test",
            get_selection_cb=get_selection,
            on_import_cb=on_import,
            port=self.port,
        )
        self.server.start()
        self.base_url = f"http://127.0.0.1:{self.port}"

    def tearDown(self) -> None:
        self.server.stop()

    def _request(
        self,
        path: str,
        method: str = "GET",
        body: dict | None = None,
        headers: dict[str, str] | None = None,
    ) -> tuple[int, dict]:
        req_headers = {"X-PyBioEdit-Connector": "1"}
        if headers is not None:
            req_headers.update(headers)
        data = None
        if body is not None:
            data = json.dumps(body).encode("utf-8")
            req_headers["Content-Type"] = "application/json"
        req = Request(f"{self.base_url}{path}", data=data, headers=req_headers, method=method)
        with urlopen(req, timeout=5) as resp:
            return resp.status, json.loads(resp.read().decode("utf-8"))

    def test_health_endpoint(self) -> None:
        status, data = self._request("/api/v1/health")
        self.assertEqual(status, 200)
        self.assertTrue(data["ok"])
        self.assertEqual(data["version"], "1.0.2-test")

    def test_rejects_missing_connector_header(self) -> None:
        req = Request(f"{self.base_url}/api/v1/health", method="GET")
        with self.assertRaises(HTTPError) as ctx:
            urlopen(req, timeout=5)
        self.assertEqual(ctx.exception.code, 403)

    def test_rejects_untrusted_origin(self) -> None:
        req = Request(
            f"{self.base_url}/api/v1/health",
            headers={"X-PyBioEdit-Connector": "1", "Origin": "https://evil.example"},
            method="GET",
        )
        with self.assertRaises(HTTPError) as ctx:
            urlopen(req, timeout=5)
        self.assertEqual(ctx.exception.code, 403)

    def test_get_selection_endpoint(self) -> None:
        status, data = self._request("/api/v1/selection?doc_id=doc_99")
        self.assertEqual(status, 200)
        self.assertTrue(data["ok"])
        self.assertEqual(data["active"]["id"], "doc_99")
        self.assertEqual(data["active"]["name"], "TP53_demo")

    def test_post_import_endpoint(self) -> None:
        payload = {
            "source": "ncbi_blast",
            "page_url": "https://blast.ncbi.nlm.nih.gov/Blast.cgi?RID=TEST1234",
            "action": "open_new",
            "payload": {"rid": "TEST1234", "program": "blastn"},
        }
        status, data = self._request("/api/v1/import", method="POST", body=payload)
        self.assertEqual(status, 202)
        self.assertTrue(data["ok"])
        self.assertEqual(len(self.received_imports), 1)
        self.assertEqual(self.received_imports[0][0]["payload"]["rid"], "TEST1234")


if __name__ == "__main__":
    unittest.main()
