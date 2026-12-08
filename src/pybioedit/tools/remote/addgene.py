"""Addgene plasmid sequence fetcher (GenBank .gbk / SnapGene .dna)."""

from __future__ import annotations

import base64
import re
import threading
from typing import Callable
from urllib.parse import urljoin
from urllib.request import Request

from ...config.preferences import UserPreferences
from ...io.alignment_io import parse_genbank, parse_sequences
from ...io.registry import parse_snapgene_bytes
from ...models import SequenceRecord
from ..base import (
    BaseToolPlugin,
    ProgressCallback,
    ToolCancelledError,
    ToolJobResult,
    ToolJobSpec,
)
from .ssl_context import urlopen_with_ssl_fallback

ADDGENE_BASE_URL = "https://www.addgene.org"

HttpBytesRequester = Callable[[str, float], bytes]

_HREF_RE = re.compile(r"""href\s*=\s*["']([^"']+)["']""", flags=re.I)


def _make_bytes_requester(verify_ssl: bool = True) -> HttpBytesRequester:
    def _req(url: str, timeout: float) -> bytes:
        req = Request(
            url,
            headers={"User-Agent": "PyBioEdit/1.0 (Addgene Plasmid Client)"},
        )
        return urlopen_with_ssl_fallback(req, timeout=timeout, verify_ssl=verify_ssl)

    return _req


def extract_addgene_sequence_links(
    html: str,
    base_url: str = ADDGENE_BASE_URL,
) -> tuple[list[str], list[str]]:
    """Extract (genbank_urls, snapgene_urls) from an Addgene plasmid or sequences HTML page."""
    gbk_urls: list[str] = []
    dna_urls: list[str] = []
    seen_gbk: set[str] = set()
    seen_dna: set[str] = set()

    for match in _HREF_RE.finditer(html or ""):
        href = match.group(1).strip()
        if not href or href.startswith("#"):
            continue
        abs_url = urljoin(base_url, href)
        low = abs_url.split("?", 1)[0].lower()
        if low.endswith((".gbk", ".gb", ".genbank")):
            if abs_url not in seen_gbk:
                seen_gbk.add(abs_url)
                gbk_urls.append(abs_url)
        elif low.endswith(".dna"):
            if abs_url not in seen_dna:
                seen_dna.add(abs_url)
                dna_urls.append(abs_url)

    return gbk_urls, dna_urls


class AddgeneImportTool(BaseToolPlugin):
    """Fetches annotated plasmid sequences from Addgene via GenBank (.gbk) or SnapGene (.dna)."""

    tool_id = "addgene"
    display_name = "Addgene Plasmid Import"
    is_remote = True

    def __init__(self, requester: HttpBytesRequester | None = None):
        self._custom_requester: HttpBytesRequester | None = requester

    def run(
        self,
        spec: ToolJobSpec,
        prefs: UserPreferences | None = None,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        plasmid_id = str(spec.params.get("plasmid_id") or "").strip()
        plasmid_name = str(spec.params.get("name") or "").strip()
        genbank_text = str(spec.params.get("genbank_text") or "").strip()
        snapgene_b64 = str(spec.params.get("snapgene_b64") or "").strip()
        fasta_text = str(spec.params.get("fasta_text") or "").strip()
        genbank_url = str(spec.params.get("genbank_url") or "").strip()
        snapgene_url = str(spec.params.get("snapgene_url") or "").strip()
        sequences_page_url = str(
            spec.params.get("sequences_page_url")
            or (f"{ADDGENE_BASE_URL}/{plasmid_id}/sequences/" if plasmid_id else "")
        ).strip()

        if not (
            genbank_text
            or snapgene_b64
            or fasta_text
            or genbank_url
            or snapgene_url
            or plasmid_id
            or sequences_page_url
        ):
            raise ValueError("Addgene import requires a plasmid ID or sequence download URL.")

        if cancel_event is not None and cancel_event.is_set():
            raise ToolCancelledError("Addgene import cancelled.")

        verify_ssl = bool(spec.params.get("verify_ssl", prefs.verify_ssl if prefs is not None else True))
        requester = self._custom_requester or _make_bytes_requester(verify_ssl=verify_ssl)
        fallback = plasmid_name or (f"Addgene_{plasmid_id}" if plasmid_id else "Addgene_Plasmid")

        records: list[SequenceRecord] = []

        if genbank_text:
            records = parse_genbank(genbank_text) or parse_sequences(genbank_text)
        elif snapgene_b64:
            raw_dna = base64.b64decode(snapgene_b64)
            records = parse_snapgene_bytes(raw_dna, fallback_name=fallback)
        elif fasta_text:
            records = parse_sequences(fasta_text)
        else:
            if not genbank_url and not snapgene_url and sequences_page_url:
                if progress_cb is not None:
                    label = f"Addgene #{plasmid_id}" if plasmid_id else sequences_page_url
                    progress_cb(f"Checking sequence download links for {label}...")
                try:
                    html = requester(sequences_page_url, 30.0).decode("utf-8", errors="replace")
                except Exception:
                    html = ""
                if cancel_event is not None and cancel_event.is_set():
                    raise ToolCancelledError("Addgene import cancelled.")
                gbk_links, dna_links = extract_addgene_sequence_links(html, base_url=sequences_page_url)
                if gbk_links:
                    genbank_url = gbk_links[0]
                elif dna_links:
                    snapgene_url = dna_links[0]

            if genbank_url and not records:
                if progress_cb is not None:
                    progress_cb(f"Downloading GenBank sequence for Addgene #{plasmid_id or 'plasmid'}...")
                try:
                    raw = requester(genbank_url, 60.0)
                    if cancel_event is not None and cancel_event.is_set():
                        raise ToolCancelledError("Addgene import cancelled.")
                    text = raw.decode("utf-8", errors="replace")
                    records = parse_genbank(text) or parse_sequences(text)
                except ToolCancelledError:
                    raise
                except Exception:
                    records = []

            if snapgene_url and not records:
                if progress_cb is not None:
                    progress_cb(f"Downloading SnapGene (.dna) sequence for Addgene #{plasmid_id or 'plasmid'}...")
                try:
                    raw = requester(snapgene_url, 60.0)
                    if cancel_event is not None and cancel_event.is_set():
                        raise ToolCancelledError("Addgene import cancelled.")
                    records = parse_snapgene_bytes(raw, fallback_name=fallback)
                except ToolCancelledError:
                    raise
                except Exception:
                    records = []

        if not records:
            id_hint = f"Addgene #{plasmid_id}" if plasmid_id else "this Addgene plasmid"
            raise RuntimeError(
                f"No downloadable GenBank (.gbk) or SnapGene (.dna) sequence found for {id_hint}. "
                "If Addgene requires login, sign in on addgene.org in your browser, open the "
                "plasmid's Sequences tab, and click 'Send Page Data to PyBioEdit' again."
            )

        for rec in records:
            if plasmid_name and (not rec.name or rec.name.lower() in ("sequence", "export", "untitled")):
                rec.name = plasmid_name
            if not getattr(rec, "molecule_type", None):
                rec.molecule_type = "DNA"
            if plasmid_id and f"Addgene #{plasmid_id}" not in (rec.description or ""):
                prefix = f"Addgene #{plasmid_id}"
                rec.description = f"{prefix} — {rec.description}" if rec.description else prefix

        total_anns = sum(len(r.annotations) for r in records)
        rows = [
            (
                rec.name,
                f"#{plasmid_id}" if plasmid_id else "",
                getattr(rec, "topology", "circular"),
                len(rec),
                len(rec.annotations),
                rec.description,
            )
            for rec in records
        ]
        label = plasmid_name or (f"Addgene #{plasmid_id}" if plasmid_id else records[0].name)
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=f"Imported {label} ({len(records)} sequence(s), {total_anns} annotation(s)) from Addgene.",
            new_records=records,
            columns=["Plasmid Name", "Addgene ID", "Topology", "Length (bp)", "Annotations", "Description"],
            tabular_rows=rows,
        )
