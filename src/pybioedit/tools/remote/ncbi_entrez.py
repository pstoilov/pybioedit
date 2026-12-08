"""NCBI Entrez EFetch client for Nucleotide (nuccore) and Protein records."""

from __future__ import annotations

import threading
from typing import Callable
from urllib.parse import urlencode
from urllib.request import Request

from ...config.preferences import UserPreferences
from ...io.alignment_io import parse_genbank, parse_sequences
from ...models import SequenceRecord
from ..base import (
    BaseToolPlugin,
    ProgressCallback,
    ToolCancelledError,
    ToolJobResult,
    ToolJobSpec,
)
from .ncbi_blast import NCBI_EFETCH_URL
from .ssl_context import urlopen_with_ssl_fallback

HttpTextRequester = Callable[[str, float], str]


def _make_text_requester(verify_ssl: bool = True) -> HttpTextRequester:
    def _req(url: str, timeout: float) -> str:
        req = Request(
            url,
            headers={"User-Agent": "PyBioEdit/1.0 (NCBI Entrez Client)"},
        )
        return urlopen_with_ssl_fallback(req, timeout=timeout, verify_ssl=verify_ssl).decode(
            "utf-8", errors="replace"
        )

    return _req


def normalize_entrez_ids(raw_ids: object) -> list[str]:
    """Normalize accession/UID input (str or sequence) into a deduplicated list."""
    candidates: list[str] = []
    if isinstance(raw_ids, str):
        candidates = [p.strip() for p in raw_ids.replace(";", ",").split(",")]
    elif isinstance(raw_ids, (list, tuple, set)):
        for item in raw_ids:
            if item is not None:
                candidates.append(str(item).strip())
    result: list[str] = []
    seen: set[str] = set()
    for cid in candidates:
        if cid and cid not in seen:
            seen.add(cid)
            result.append(cid)
    return result


class NcbiEntrezTool(BaseToolPlugin):
    """Fetches annotated GenBank (nuccore) or GenPept (protein) records from NCBI EFetch."""

    tool_id = "ncbi_entrez"
    display_name = "NCBI Nucleotide / Protein"
    is_remote = True

    def __init__(self, requester: HttpTextRequester | None = None):
        self._custom_requester: HttpTextRequester | None = requester

    def run(
        self,
        spec: ToolJobSpec,
        prefs: UserPreferences | None = None,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        db_raw = str(spec.params.get("db") or "nuccore").strip().lower()
        db = "protein" if db_raw in ("protein", "prot", "aa") else "nuccore"
        ids = normalize_entrez_ids(spec.params.get("ids") or spec.params.get("accession") or spec.params.get("id"))
        if not ids:
            raise ValueError("NCBI Nucleotide/Protein import requires at least one accession or UID.")

        if cancel_event is not None and cancel_event.is_set():
            raise ToolCancelledError("NCBI Entrez fetch cancelled.")

        rettype = "gp" if db == "protein" else "gbwithparts"
        params: dict[str, str] = {
            "db": db,
            "id": ",".join(ids),
            "rettype": rettype,
            "retmode": "text",
        }
        seq_start = spec.params.get("seq_start")
        seq_stop = spec.params.get("seq_stop")
        strand = spec.params.get("strand")
        if seq_start is not None and str(seq_start).strip():
            params["seq_start"] = str(int(seq_start))
        if seq_stop is not None and str(seq_stop).strip():
            params["seq_stop"] = str(int(seq_stop))
        if strand is not None and str(strand).strip() in ("1", "2"):
            params["strand"] = str(strand).strip()

        if prefs is not None:
            if prefs.ncbi_email:
                params["email"] = prefs.ncbi_email
            if prefs.ncbi_api_key:
                params["api_key"] = prefs.ncbi_api_key

        base_url = str(spec.params.get("endpoint_url") or NCBI_EFETCH_URL)
        verify_ssl = bool(spec.params.get("verify_ssl", prefs.verify_ssl if prefs is not None else True))
        requester = self._custom_requester or _make_text_requester(verify_ssl=verify_ssl)

        if progress_cb is not None:
            label_ids = ", ".join(ids[:3]) + ("..." if len(ids) > 3 else "")
            progress_cb(f"Fetching {len(ids)} NCBI {db} record(s) ({label_ids})...")

        raw_text = requester(f"{base_url}?{urlencode(params)}", 60.0)
        if cancel_event is not None and cancel_event.is_set():
            raise ToolCancelledError("NCBI Entrez fetch cancelled.")

        records = parse_genbank(raw_text)
        if not records:
            records = parse_sequences(raw_text)
        if not records:
            raise RuntimeError(
                f"NCBI EFetch returned no parseable {db} record(s) for: {', '.join(ids)}."
            )

        for rec in records:
            if db == "protein":
                rec.molecule_type = "AA"
                rec.is_toggled_protein = True
            elif not getattr(rec, "molecule_type", None):
                rec.molecule_type = "DNA"

        total_anns = sum(len(r.annotations) for r in records)
        rows = [
            (
                rec.name,
                "Protein" if (db == "protein" or rec.is_toggled_protein) else "Nucleotide",
                getattr(rec, "topology", "linear"),
                len(rec),
                len(rec.annotations),
                rec.description,
            )
            for rec in records
        ]
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=(
                f"Fetched {len(records)} NCBI {db} record(s) "
                f"({total_anns} annotation(s))."
            ),
            new_records=records,
            columns=["Accession / Name", "Molecule", "Topology", "Length", "Annotations", "Description"],
            tabular_rows=rows,
        )
