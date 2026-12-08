"""Qt main-thread adapter for the PyBioEdit local browser connector."""

from __future__ import annotations

import threading
from typing import Any, Callable

try:
    from PySide6.QtCore import QObject, Signal
except ImportError:
    try:
        from PyQt6.QtCore import QObject, pyqtSignal as Signal
    except ImportError:
        from PyQt5.QtCore import QObject, pyqtSignal as Signal

from .connector_server import ConnectorServer, DEFAULT_HOST, DEFAULT_PORT


class ConnectorBridge(QObject):
    """Bridges ConnectorServer (background HTTP thread) with the Qt GUI thread."""

    # Emitted on the GUI thread when the browser extension POSTs to /api/v1/import
    import_requested = Signal(dict, str)  # (payload_dict, job_id)
    # Emitted when server status changes (running: bool, message: str)
    status_changed = Signal(bool, str)

    # Internal signal to marshal GET /api/v1/selection onto the GUI thread
    _selection_requested = Signal(object, object)

    def __init__(
        self,
        app_version: str,
        selection_provider: Callable[[str | None], dict[str, Any]],
        parent: QObject | None = None,
        host: str = DEFAULT_HOST,
        port: int = DEFAULT_PORT,
    ) -> None:
        super().__init__(parent)
        self._selection_provider = selection_provider
        self._server = ConnectorServer(
            app_version=app_version,
            get_selection_cb=self._get_selection_threadsafe,
            on_import_cb=self._on_import_threadsafe,
            host=host,
            port=port,
        )
        # AutoConnection automatically queues calls coming from the HTTP thread
        self._selection_requested.connect(self._handle_selection_on_gui_thread)

    def start(self) -> bool:
        try:
            self._server.start()
        except OSError as exc:
            self.status_changed.emit(False, f"Browser connector unavailable: {exc}")
            return False
        self.status_changed.emit(
            True,
            f"Browser connector listening on {self._server.host}:{self._server.port}",
        )
        return True

    def stop(self) -> None:
        self._server.stop()
        self.status_changed.emit(False, "Browser connector stopped")

    def _get_selection_threadsafe(self, doc_id: str | None) -> dict[str, Any]:
        result_box: dict[str, Any] = {}
        done = threading.Event()
        self._selection_requested.emit(doc_id, (result_box, done))

        if not done.wait(timeout=5.0):
            raise TimeoutError("PyBioEdit UI did not respond in time")
        if "error" in result_box:
            raise result_box["error"]
        return result_box["data"]

    def _handle_selection_on_gui_thread(
        self, doc_id: str | None, state: tuple[dict[str, Any], threading.Event]
    ) -> None:
        result_box, done = state
        try:
            result_box["data"] = self._selection_provider(doc_id)
        except Exception as exc:
            result_box["error"] = exc
        finally:
            done.set()

    def _on_import_threadsafe(self, payload: dict[str, Any], job_id: str) -> str:
        source = payload.get("source", "unknown")
        self.import_requested.emit(payload, job_id)
        return f"Queued {source} import in PyBioEdit ({job_id})."
