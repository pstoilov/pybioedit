"""Declarative local CLI & remote API tool execution framework for PyBioEdit."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
import os
from pathlib import Path
import subprocess
import tempfile
import threading
import time
from typing import Any, Callable

from ..config.preferences import UserPreferences
from ..models import SequenceAnnotation, SequenceRecord

ProgressCallback = Callable[[str], None]


@dataclass
class ToolJobSpec:
    """Parameters and input records submitted to a local or remote bioinformatics tool."""

    tool_id: str
    records: list[SequenceRecord]
    params: dict[str, Any] = field(default_factory=dict)
    target_record_index: int = 0


@dataclass
class ToolJobResult:
    """Standardized output returned by any local CLI or remote API tool plugin."""

    tool_id: str
    success: bool
    summary: str = ""
    new_records: list[SequenceRecord] = field(default_factory=list)
    added_annotations: dict[str, list[SequenceAnnotation]] = field(default_factory=dict)
    columns: list[str] = field(default_factory=list)
    tabular_rows: list[tuple[Any, ...]] = field(default_factory=list)
    raw_stdout: str = ""
    raw_stderr: str = ""
    metadata: dict[str, Any] = field(default_factory=dict)


class ToolCancelledError(RuntimeError):
    """Raised when a running tool job is cancelled by the user."""


def _drain_stream(pipe, chunks: list[str]) -> None:
    if pipe is None:
        return
    try:
        data = pipe.read()
        if data:
            chunks.append(data)
    except Exception:
        pass
    finally:
        try:
            pipe.close()
        except Exception:
            pass


def run_cancellable_subprocess(
    cmd: list[str],
    cwd: str | None = None,
    stdin_text: str | None = None,
    cancel_event: threading.Event | None = None,
    timeout_sec: float = 600.0,
) -> tuple[int, str, str]:
    """Execute a subprocess with concurrent pipe draining, cancellation polling, and Windows window suppression."""
    kwargs: dict[str, Any] = {
        "stdin": subprocess.PIPE if stdin_text is not None else None,
        "stdout": subprocess.PIPE,
        "stderr": subprocess.PIPE,
        "text": True,
        "cwd": cwd,
    }
    if os.name == "nt":
        kwargs["creationflags"] = getattr(subprocess, "CREATE_NO_WINDOW", 0)

    proc = subprocess.Popen(cmd, **kwargs)

    out_chunks: list[str] = []
    err_chunks: list[str] = []
    out_thread = threading.Thread(target=_drain_stream, args=(proc.stdout, out_chunks), daemon=True)
    err_thread = threading.Thread(target=_drain_stream, args=(proc.stderr, err_chunks), daemon=True)
    out_thread.start()
    err_thread.start()

    if stdin_text is not None and proc.stdin is not None:
        try:
            proc.stdin.write(stdin_text)
            proc.stdin.close()
        except Exception:
            try:
                proc.stdin.close()
            except Exception:
                pass

    start_t = time.monotonic()
    while True:
        if cancel_event is not None and cancel_event.is_set():
            proc.terminate()
            try:
                proc.wait(timeout=2.0)
            except subprocess.TimeoutExpired:
                proc.kill()
            out_thread.join(timeout=1.0)
            err_thread.join(timeout=1.0)
            raise ToolCancelledError(f"Tool '{os.path.basename(cmd[0])}' was cancelled.")

        if (time.monotonic() - start_t) > timeout_sec:
            proc.terminate()
            try:
                proc.wait(timeout=2.0)
            except subprocess.TimeoutExpired:
                proc.kill()
            out_thread.join(timeout=1.0)
            err_thread.join(timeout=1.0)
            raise TimeoutError(
                f"Tool '{os.path.basename(cmd[0])}' exceeded timeout ({timeout_sec:.0f}s)."
            )

        rc = proc.poll()
        if rc is not None:
            out_thread.join(timeout=3.0)
            err_thread.join(timeout=3.0)
            return rc, "".join(out_chunks), "".join(err_chunks)
        time.sleep(0.05)


class BaseToolPlugin(ABC):
    """Abstract contract for all third-party local CLI and online web API tools."""

    tool_id: str = ""
    display_name: str = ""
    is_remote: bool = False
    binary_names: tuple[str, ...] = ()

    @abstractmethod
    def run(
        self,
        spec: ToolJobSpec,
        prefs: UserPreferences | None = None,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        """Execute the tool job synchronously (called from a worker thread)."""


class BaseLocalTool(BaseToolPlugin, ABC):
    """Base class for local CLI tools running inside an isolated temporary directory."""

    is_remote: bool = False

    def resolve_binary(self, prefs: UserPreferences | None = None) -> str | None:
        from .registry import find_tool_executable

        configured = prefs.get_tool_path(self.tool_id) if prefs is not None else ""
        return find_tool_executable(
            self.tool_id,
            configured_path=configured,
            aliases=self.binary_names or None,
        )

    @abstractmethod
    def execute_in_workdir(
        self,
        spec: ToolJobSpec,
        executable: str,
        workdir: Path,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        """Prepare temporary inputs, invoke executable, and parse outputs."""

    def run(
        self,
        spec: ToolJobSpec,
        prefs: UserPreferences | None = None,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        exe = str(spec.params.get("executable_override") or "").strip()
        if not exe:
            resolved = self.resolve_binary(prefs)
            if not resolved:
                raise FileNotFoundError(
                    f"Could not find executable for '{self.display_name or self.tool_id}'. "
                    "Configure its path in Edit -> Preferences -> External Tools or place it in pybioedit/bin."
                )
            exe = resolved

        if progress_cb is not None:
            progress_cb(f"Running {self.display_name or self.tool_id}...")

        with tempfile.TemporaryDirectory() as tmp:
            return self.execute_in_workdir(
                spec=spec,
                executable=exe,
                workdir=Path(tmp),
                cancel_event=cancel_event,
                progress_cb=progress_cb,
            )
