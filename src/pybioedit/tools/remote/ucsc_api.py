"""UCSC Genome Browser REST API client (sequence & gene/annotation track fetcher)."""

from __future__ import annotations

import json
import threading
from typing import Callable
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from ...config.preferences import UserPreferences
from ...constants import ANNOTATION_COLOR_PALETTE
from ...models import SequenceAnnotation, SequenceRecord
from ..base import (
    BaseToolPlugin,
    ProgressCallback,
    ToolCancelledError,
    ToolJobResult,
    ToolJobSpec,
)
from .ssl_context import urlopen_with_ssl_fallback

UCSC_API_BASE = "https://api.genome.ucsc.edu"

HttpJsonFetcher = Callable[[str, float], dict]


def _make_json_fetcher(verify_ssl: bool = True) -> HttpJsonFetcher:
    def _fetch(url: str, timeout: float) -> dict:
        req = Request(
            url,
            headers={"User-Agent": "PyBioEdit/0.2 (UCSC Genome Browser Client)"},
        )
        raw = urlopen_with_ssl_fallback(req, timeout=timeout, verify_ssl=verify_ssl).decode(
            "utf-8", errors="replace"
        )
        return json.loads(raw)

    return _fetch


def parse_ucsc_track_items(
    track_payload: dict,
    track_name: str,
    region_start_1: int,
    region_end_1: int,
) -> list[SequenceAnnotation]:
    items = track_payload.get(track_name)
    if not isinstance(items, list):
        for val in track_payload.values():
            if isinstance(val, list) and val and isinstance(val[0], dict):
                items = val
                break
    if not isinstance(items, list):
        return []

    region_len = max(1, region_end_1 - region_start_1 + 1)
    annotations: list[SequenceAnnotation] = []

    for idx, item in enumerate(items):
        if not isinstance(item, dict):
            continue
        raw_s0 = item.get("txStart", item.get("chromStart"))
        raw_e0 = item.get("txEnd", item.get("chromEnd"))
        if raw_s0 is None or raw_e0 is None:
            continue
        try:
            g_s1 = int(raw_s0) + 1
            g_e1 = int(raw_e0)
        except (TypeError, ValueError):
            continue

        if g_e1 < region_start_1 or g_s1 > region_end_1:
            continue

        local_s = max(1, g_s1 - region_start_1 + 1)
        local_e = min(region_len, g_e1 - region_start_1 + 1)
        if local_e < local_s:
            continue

        strand_raw = str(item.get("strand") or "").strip()
        strand = strand_raw if strand_raw in ("+", "-") else None
        feat_name = str(
            item.get("name2") or item.get("geneName") or item.get("name") or f"{track_name}_{idx + 1}"
        ).strip()
        color = ANNOTATION_COLOR_PALETTE[idx % len(ANNOTATION_COLOR_PALETTE)]

        segments: list[tuple[int, int]] = []
        exon_starts = item.get("exonStarts")
        exon_ends = item.get("exonEnds")
        if isinstance(exon_starts, str) and isinstance(exon_ends, str):
            s_parts = [p for p in exon_starts.split(",") if p.strip().isdigit()]
            e_parts = [p for p in exon_ends.split(",") if p.strip().isdigit()]
            for es_str, ee_str in zip(s_parts, e_parts):
                es_1 = int(es_str) + 1
                ee_1 = int(ee_str)
                if ee_1 < region_start_1 or es_1 > region_end_1:
                    continue
                ls = max(1, es_1 - region_start_1 + 1)
                le = min(region_len, ee_1 - region_start_1 + 1)
                if ls <= le:
                    segments.append((ls, le))

        if not segments:
            segments = [(local_s, local_e)]

        category = (
            "Exon"
            if len(segments) > 1
            else ("CDS" if "refGene" in track_name or "knownGene" in track_name else track_name)
        )
        annotations.append(
            SequenceAnnotation(
                label=feat_name[:12],
                name=feat_name,
                start=segments[0][0],
                end=segments[-1][1],
                category=category,
                color=color,
                strand=strand,
                segments=segments,
                notes=f"UCSC {track_name} ({g_s1}..{g_e1})",
            )
        )

    return annotations


class UcscGenomeBrowserTool(BaseToolPlugin):
    """Fetches reference genomic sequence and optional annotation tracks from api.genome.ucsc.edu."""

    tool_id = "ucsc_api"
    display_name = "UCSC Genome Browser API"
    is_remote = True

    def __init__(self, fetcher: HttpJsonFetcher | None = None):
        self._custom_fetcher: HttpJsonFetcher | None = fetcher

    def run(
        self,
        spec: ToolJobSpec,
        prefs: UserPreferences | None = None,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        genome = str(spec.params.get("genome") or "hg38").strip()
        chrom = str(spec.params.get("chrom") or "chr11").strip()
        start_1 = int(spec.params.get("start", 5225464))
        end_1 = int(spec.params.get("end", 5227071))
        track = str(spec.params.get("track") or "ncbiRefSeq").strip()
        base_url = str(spec.params.get("endpoint_url") or UCSC_API_BASE).rstrip("/")

        if start_1 < 1 or end_1 < start_1:
            raise ValueError("UCSC coordinates must satisfy 1 <= Start <= End.")
        if (end_1 - start_1 + 1) > 2_000_000:
            raise ValueError("Requested UCSC region exceeds 2,000,000 bp limit.")

        if cancel_event is not None and cancel_event.is_set():
            raise ToolCancelledError("UCSC Genome Browser fetch cancelled.")

        if progress_cb is not None:
            progress_cb(f"Fetching {genome} {chrom}:{start_1}-{end_1} from UCSC...")

        seq_qs = urlencode(
            {
                "genome": genome,
                "chrom": chrom,
                "start": str(start_1 - 1),
                "end": str(end_1),
            }
        )
        verify_ssl = bool(spec.params.get("verify_ssl", prefs.verify_ssl if prefs is not None else True))
        fetcher = self._custom_fetcher or _make_json_fetcher(verify_ssl=verify_ssl)
        seq_payload = fetcher(f"{base_url}/getData/sequence?{seq_qs}", 30.0)
        dna_str = str(seq_payload.get("dna") or "").strip().upper()
        if not dna_str:
            err_msg = seq_payload.get("error") or "Empty sequence returned by UCSC API."
            raise RuntimeError(f"UCSC sequence fetch failed: {err_msg}")

        if cancel_event is not None and cancel_event.is_set():
            raise ToolCancelledError("UCSC Genome Browser fetch cancelled.")

        annotations = []
        if track and track.lower() != "none":
            if progress_cb is not None:
                progress_cb(f"Fetching UCSC track '{track}' for {chrom}:{start_1}-{end_1}...")
            trk_qs = urlencode(
                {
                    "genome": genome,
                    "track": track,
                    "chrom": chrom,
                    "start": str(start_1 - 1),
                    "end": str(end_1),
                }
            )
            try:
                trk_payload = fetcher(f"{base_url}/getData/track?{trk_qs}", 30.0)
                annotations = parse_ucsc_track_items(
                    trk_payload, track_name=track, region_start_1=start_1, region_end_1=end_1
                )
            except Exception:
                annotations = []

        rec_name = f"{genome}_{chrom}_{start_1}_{end_1}"
        desc = f"UCSC {genome} {chrom}:{start_1}..{end_1} ({len(dna_str)} bp)"
        rec = SequenceRecord.from_str(
            name=rec_name,
            seq_str=dna_str,
            description=desc,
            annotations=annotations,
            topology="linear",
            molecule_type="DNA",
        )

        rows = [
            (
                ann.name,
                ann.category,
                f"{ann.start}..{ann.end}",
                ann.strand or ".",
                len(ann.segments),
                ann.notes,
            )
            for ann in annotations
        ]

        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=f"Fetched {rec_name} ({len(dna_str)} bp, {len(annotations)} feature(s)) from UCSC.",
            new_records=[rec],
            added_annotations={rec_name: annotations} if annotations else {},
            columns=["Feature", "Category", "Local Span", "Strand", "Segments", "Source"],
            tabular_rows=rows,
        )
