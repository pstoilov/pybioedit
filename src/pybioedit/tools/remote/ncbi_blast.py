"""NCBI QBLAST REST API client (PUT submission, RID status polling, XML HSP mapping)."""

from __future__ import annotations

import re
import threading
import time
from typing import Callable
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from ...config.preferences import UserPreferences
from ...models import SequenceRecord
from ..base import (
    BaseToolPlugin,
    ProgressCallback,
    ToolCancelledError,
    ToolJobResult,
    ToolJobSpec,
)
from ..local_blast import parse_blast_xml_hits
from .ssl_context import urlopen_with_ssl_fallback

NCBI_QBLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"

HttpRequester = Callable[[str, bytes | None, float], str]


def _make_http_requester(verify_ssl: bool = True) -> HttpRequester:
    def _req(url: str, data: bytes | None, timeout: float) -> str:
        req = Request(
            url,
            data=data,
            headers={"User-Agent": "PyBioEdit/0.2 (Sequence Analysis Desktop Client)"},
        )
        return urlopen_with_ssl_fallback(req, timeout=timeout, verify_ssl=verify_ssl).decode(
            "utf-8", errors="replace"
        )

    return _req


def parse_qblast_rid_info(html_or_text: str) -> tuple[str | None, int]:
    rid_m = re.search(r"RID\s*=\s*([A-Z0-9\-]+)", html_or_text, flags=re.I)
    rtoe_m = re.search(r"RTOE\s*=\s*(\d+)", html_or_text, flags=re.I)
    rid = rid_m.group(1).strip() if rid_m else None
    rtoe = int(rtoe_m.group(1)) if rtoe_m else 10
    return rid, max(1, rtoe)


def parse_qblast_status(status_text: str) -> str:
    m = re.search(r"Status\s*=\s*(WAITING|READY|FAILED|UNKNOWN)", status_text, flags=re.I)
    return m.group(1).upper() if m else "UNKNOWN"


class NcbiBlastOnlineTool(BaseToolPlugin):
    """Remote NCBI QBLAST REST client submitting queries and polling RID until XML hits return."""

    tool_id = "ncbi_blast"
    display_name = "NCBI Online BLAST"
    is_remote = True

    def __init__(self, requester: HttpRequester | None = None):
        self._custom_requester: HttpRequester | None = requester

    def run(
        self,
        spec: ToolJobSpec,
        prefs: UserPreferences | None = None,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        if not spec.records:
            raise ValueError("No sequence selected for NCBI Online BLAST.")

        idx = max(0, min(len(spec.records) - 1, spec.target_record_index))
        rec: SequenceRecord = spec.records[idx]
        clean_seq = rec.ungapped_sequence_str
        if not clean_seq:
            raise ValueError("Selected query sequence is empty.")

        program = str(spec.params.get("program") or "blastn").strip().lower()
        if program not in ("blastn", "blastp", "blastx", "tblastn", "tblastx"):
            program = "blastn"

        default_db = "nr" if program in ("blastp", "blastx") else "nt"
        database = str(spec.params.get("database") or default_db).strip()
        evalue = float(spec.params.get("evalue", 1e-3))
        min_id = float(spec.params.get("min_identity", 0.0))
        hitlist_size = int(spec.params.get("max_target_seqs", 20))
        poll_interval = float(spec.params.get("poll_interval_sec", 4.0))
        max_wait_sec = float(spec.params.get("max_wait_sec", 300.0))
        base_url = str(spec.params.get("endpoint_url") or NCBI_QBLAST_URL)

        query_fasta = f">{rec.name}\n{clean_seq}\n"
        put_fields: dict[str, str] = {
            "CMD": "Put",
            "PROGRAM": program,
            "DATABASE": database,
            "QUERY": query_fasta,
            "EXPECT": str(evalue),
            "HITLIST_SIZE": str(hitlist_size),
            "FORMAT_TYPE": "XML",
        }
        if prefs is not None:
            if prefs.ncbi_email:
                put_fields["EMAIL"] = prefs.ncbi_email
            if prefs.ncbi_api_key:
                put_fields["API_KEY"] = prefs.ncbi_api_key

        if progress_cb is not None:
            progress_cb(f"Submitting {rec.name} to NCBI QBLAST ({program} / {database})...")

        verify_ssl = bool(spec.params.get("verify_ssl", prefs.verify_ssl if prefs is not None else True))
        requester = self._custom_requester or _make_http_requester(verify_ssl=verify_ssl)
        put_body = urlencode(put_fields).encode("utf-8")
        put_resp = requester(base_url, put_body, 30.0)
        rid, rtoe = parse_qblast_rid_info(put_resp)
        if not rid:
            raise RuntimeError("NCBI QBLAST did not return a valid Request ID (RID).")

        if progress_cb is not None:
            progress_cb(f"NCBI QBLAST RID={rid} queued (estimated wait {rtoe}s)...")

        initial_wait = min(rtoe, poll_interval)
        waited = 0.0
        while waited < initial_wait:
            if cancel_event is not None and cancel_event.is_set():
                raise ToolCancelledError("NCBI Online BLAST cancelled.")
            step = min(0.2, initial_wait - waited)
            time.sleep(step)
            waited += step

        start_poll = time.monotonic()
        while True:
            if cancel_event is not None and cancel_event.is_set():
                raise ToolCancelledError("NCBI Online BLAST cancelled.")
            if (time.monotonic() - start_poll) > max_wait_sec:
                raise TimeoutError(f"NCBI QBLAST RID={rid} timed out after {max_wait_sec:.0f}s.")

            status_qs = urlencode({"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid})
            status_resp = requester(f"{base_url}?{status_qs}", None, 30.0)
            status = parse_qblast_status(status_resp)

            if status == "READY":
                break
            if status in ("FAILED", "UNKNOWN"):
                raise RuntimeError(f"NCBI QBLAST job RID={rid} reported status: {status}.")

            if progress_cb is not None:
                progress_cb(f"Polling NCBI QBLAST RID={rid} (Status={status})...")

            sleep_acc = 0.0
            while sleep_acc < poll_interval:
                if cancel_event is not None and cancel_event.is_set():
                    raise ToolCancelledError("NCBI Online BLAST cancelled.")
                dt = min(0.2, poll_interval - sleep_acc)
                time.sleep(dt)
                sleep_acc += dt

        if progress_cb is not None:
            progress_cb(f"Downloading XML alignments for RID={rid}...")

        xml_qs = urlencode({"CMD": "Get", "FORMAT_TYPE": "XML", "RID": rid})
        xml_resp = requester(f"{base_url}?{xml_qs}", None, 60.0)

        ann_map, rows = parse_blast_xml_hits(
            xml_resp, max_evalue=evalue, min_identity_pct=min_id
        )
        total_hits = sum(len(v) for v in ann_map.values())
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=f"NCBI BLAST (RID={rid}) returned {total_hits} HSP hit(s).",
            added_annotations=ann_map,
            columns=[
                "Query",
                "Subject",
                "Query Span",
                "Strand",
                "Identity",
                "Align Len",
                "E-value",
                "Bit Score",
                "Description",
            ],
            tabular_rows=rows,
            raw_stdout=xml_resp,
        )
