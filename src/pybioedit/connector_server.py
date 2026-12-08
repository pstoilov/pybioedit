"""Lightweight loopback HTTP bridge for the PyBioEdit browser extension."""

from __future__ import annotations

import json
import threading
import uuid
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from typing import Any, Callable
from urllib.parse import parse_qs, urlparse

DEFAULT_HOST = "127.0.0.1"
DEFAULT_PORT = 27182
MAX_IMPORT_BODY_BYTES = 25 * 1024 * 1024  # 25 MiB
ALLOWED_HOSTS = frozenset({"127.0.0.1", "localhost"})
ALLOWED_ORIGIN_PREFIXES = ("chrome-extension://", "moz-extension://")


class ConnectorServer:
    """Runs a daemon HTTP server on 127.0.0.1 for browser extension communication."""

    def __init__(
        self,
        app_version: str,
        get_selection_cb: Callable[[str | None], dict[str, Any]],
        on_import_cb: Callable[[dict[str, Any], str], str],
        host: str = DEFAULT_HOST,
        port: int = DEFAULT_PORT,
        max_body_bytes: int = MAX_IMPORT_BODY_BYTES,
    ) -> None:
        self.app_version = app_version
        self.get_selection_cb = get_selection_cb
        self.on_import_cb = on_import_cb
        self.host = host
        self.port = port
        self.max_body_bytes = max(1, int(max_body_bytes))
        self._httpd: ThreadingHTTPServer | None = None
        self._thread: threading.Thread | None = None

    def start(self) -> None:
        if self._httpd is not None:
            return

        server_ref = self

        class Handler(BaseHTTPRequestHandler):
            def log_message(self, format: str, *args: Any) -> None:
                # Silence default stderr logging; hook into PyBioEdit logger if needed.
                return

            def _is_valid_host(self) -> bool:
                host_hdr = (self.headers.get("Host") or "").strip().lower()
                if not host_hdr:
                    return True
                hostname = host_hdr.rsplit(":", 1)[0].strip("[]")
                return hostname in ALLOWED_HOSTS

            def _is_authorized(self) -> bool:
                if not self._is_valid_host():
                    return False
                origin = self.headers.get("Origin", "")
                if origin and not origin.startswith(ALLOWED_ORIGIN_PREFIXES):
                    return False
                if self.command != "OPTIONS" and self.headers.get("X-PyBioEdit-Connector") != "1":
                    return False
                return True

            def _send_cors_headers(self) -> None:
                origin = self.headers.get("Origin", "")
                if origin.startswith(ALLOWED_ORIGIN_PREFIXES):
                    self.send_header("Access-Control-Allow-Origin", origin)
                self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
                self.send_header("Access-Control-Allow-Headers", "Content-Type, X-PyBioEdit-Connector")
                self.send_header("Access-Control-Allow-Private-Network", "true")

            def _drain_request_body(self, length: int, max_drain: int = 65536) -> None:
                """Discard up to `max_drain` buffered request bytes so Windows Winsock sends FIN instead of RST."""
                remaining = min(max(0, length), max_drain)
                while remaining > 0:
                    chunk = self.rfile.read(min(remaining, 4096))
                    if not chunk:
                        break
                    remaining -= len(chunk)

            def _send_json(self, status: int, body: dict[str, Any], close: bool = False) -> None:
                raw = json.dumps(body).encode("utf-8")
                self.send_response(status)
                self._send_cors_headers()
                if close:
                    self.send_header("Connection", "close")
                self.send_header("Content-Type", "application/json; charset=utf-8")
                self.send_header("Content-Length", str(len(raw)))
                self.end_headers()
                self.wfile.write(raw)
                self.wfile.flush()

            def do_OPTIONS(self) -> None:
                if not self._is_authorized():
                    self._send_json(HTTPStatus.FORBIDDEN, {"ok": False, "error": "Forbidden origin"})
                    return
                self.send_response(HTTPStatus.NO_CONTENT)
                self._send_cors_headers()
                self.end_headers()

            def do_GET(self) -> None:
                if not self._is_authorized():
                    self._send_json(HTTPStatus.FORBIDDEN, {"ok": False, "error": "Unauthorized"})
                    return

                parsed = urlparse(self.path)
                if parsed.path == "/api/v1/health":
                    self._send_json(
                        HTTPStatus.OK,
                        {
                            "ok": True,
                            "app": "PyBioEdit",
                            "version": server_ref.app_version,
                            "api_version": "1",
                            "capabilities": ["selection", "import.ncbi_blast", "import.ucsc", "import.ncbi_nuccore", "import.ncbi_protein", "import.ncbi_gene", "import.addgene", "import.ensembl", "import.uniprot"],
                        },
                    )
                    return

                if parsed.path == "/api/v1/selection":
                    params = parse_qs(parsed.query)
                    doc_id = params.get("doc_id", [None])[0]
                    try:
                        data = server_ref.get_selection_cb(doc_id)
                        self._send_json(HTTPStatus.OK, {"ok": True, **data})
                    except Exception as exc:
                        self._send_json(HTTPStatus.INTERNAL_SERVER_ERROR, {"ok": False, "error": str(exc)})
                    return

                self._send_json(HTTPStatus.NOT_FOUND, {"ok": False, "error": "Not found"})

            def do_POST(self) -> None:
                if not self._is_authorized():
                    self._send_json(HTTPStatus.FORBIDDEN, {"ok": False, "error": "Unauthorized"})
                    return

                parsed = urlparse(self.path)
                if parsed.path != "/api/v1/import":
                    self._send_json(HTTPStatus.NOT_FOUND, {"ok": False, "error": "Not found"})
                    return

                try:
                    length = int(self.headers.get("Content-Length", "0"))
                except ValueError:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"ok": False, "error": "Invalid Content-Length"})
                    return

                if length < 0:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"ok": False, "error": "Invalid Content-Length"})
                    return
                if length > server_ref.max_body_bytes:
                    self._drain_request_body(length)
                    self.close_connection = True
                    self._send_json(
                        HTTPStatus.REQUEST_ENTITY_TOO_LARGE,
                        {
                            "ok": False,
                            "error": f"Payload exceeds {server_ref.max_body_bytes} byte limit",
                        },
                        close=True,
                    )
                    return

                try:
                    payload = json.loads(self.rfile.read(length).decode("utf-8"))
                except (ValueError, json.JSONDecodeError):
                    self._send_json(HTTPStatus.BAD_REQUEST, {"ok": False, "error": "Invalid JSON"})
                    return

                if "source" not in payload or "payload" not in payload:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"ok": False, "error": "Missing source or payload"})
                    return

                job_id = f"imp_{uuid.uuid4().hex[:8]}"
                try:
                    message = server_ref.on_import_cb(payload, job_id)
                    self._send_json(
                        HTTPStatus.ACCEPTED,
                        {"ok": True, "job_id": job_id, "message": message},
                    )
                except Exception as exc:
                    self._send_json(HTTPStatus.INTERNAL_SERVER_ERROR, {"ok": False, "error": str(exc)})

        self._httpd = ThreadingHTTPServer((self.host, self.port), Handler)
        self._thread = threading.Thread(target=self._httpd.serve_forever, daemon=True, name="PyBioEditConnector")
        self._thread.start()

    def stop(self) -> None:
        if self._httpd is not None:
            self._httpd.shutdown()
            self._httpd.server_close()
            self._httpd = None
            self._thread = None
