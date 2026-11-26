"""UCSC Genome Browser REST API client (sequence & gene/annotation track fetcher)."""

from __future__ import annotations

from dataclasses import dataclass
import json
import re
import threading
from typing import Callable
from urllib.parse import urlencode
from urllib.request import Request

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

_UCSC_TRACK_CACHE: dict[tuple[str, str], list["UcscTrackInfo"]] = {}
_REGION_RE = re.compile(r"^\s*([^:\s]+)\s*:\s*([\d,]+)\s*-\s*([\d,]+)\s*$")


@dataclass(frozen=True)
class UcscTrackInfo:
    """Metadata for an available annotation track on a UCSC genome assembly."""

    track_id: str
    short_label: str
    long_label: str = ""
    group: str = ""


def parse_ucsc_region(
    region_str: str,
    is_zero_based: bool = False,
) -> tuple[str, int, int]:
    """Parse 'chromosome:start-end' into (chrom, start_1_based, end_1_based).

    Supports commas and optional whitespace (e.g. 'chr17:7,668,402-7,687,550').
    When `is_zero_based` is True, `start` is interpreted as 0-based half-open
    (BED/UCSC API native) and converted to 1-based inclusive (`start + 1`).
    """
    m = _REGION_RE.match(region_str or "")
    if not m:
        raise ValueError(
            "Invalid UCSC region format. Expected 'chromosome:start-end' (e.g. chr11:5225464-5227071)."
        )
    chrom = m.group(1).strip()
    raw_start = int(m.group(2).replace(",", ""))
    raw_end = int(m.group(3).replace(",", ""))

    if is_zero_based:
        if raw_start < 0 or raw_end <= raw_start:
            raise ValueError(
                "0-based UCSC coordinates must satisfy 0 <= Start < End."
            )
        start_1 = raw_start + 1
        end_1 = raw_end
    else:
        if raw_start < 1 or raw_end < raw_start:
            raise ValueError(
                "1-based UCSC coordinates must satisfy 1 <= Start <= End."
            )
        start_1 = raw_start
        end_1 = raw_end

    return chrom, start_1, end_1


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


def parse_ucsc_tracks_payload(
    payload: dict,
    genome: str = "",
) -> list[UcscTrackInfo]:
    """Flatten a UCSC `/list/tracks` JSON response into sorted UcscTrackInfo records."""
    if not isinstance(payload, dict):
        return []

    root_map = payload.get(genome) if genome and isinstance(payload.get(genome), dict) else None
    if root_map is None:
        # Fallback: locate the first nested dict that looks like a genome track map
        for key, val in payload.items():
            if isinstance(val, dict) and key not in ("downloadTime", "downloadTimeStamp"):
                root_map = val
                break
    if not isinstance(root_map, dict):
        return []

    seen: set[str] = set()
    tracks: list[UcscTrackInfo] = []

    def _walk(node: dict, inherited_group: str = "") -> None:
        for key, val in node.items():
            if not isinstance(val, dict):
                continue
            group = str(val.get("group") or inherited_group or "").strip()
            short_lbl = str(val.get("shortLabel") or "").strip()
            long_lbl = str(val.get("longLabel") or "").strip()
            is_container = bool(val.get("compositeTrack") or val.get("superTrack"))

            # Record concrete tracks (and also containers if they have a shortLabel and no nested subtracks)
            nested_dict_keys = [
                k for k, v in val.items()
                if isinstance(v, dict) and ("shortLabel" in v or "type" in v or "compositeTrack" in v)
            ]
            if not nested_dict_keys:
                if key not in seen and (short_lbl or "type" in val):
                    seen.add(key)
                    tracks.append(
                        UcscTrackInfo(
                            track_id=key,
                            short_label=short_lbl or key,
                            long_label=long_lbl,
                            group=group,
                        )
                    )
            else:
                if not is_container and key not in seen and short_lbl:
                    seen.add(key)
                    tracks.append(
                        UcscTrackInfo(
                            track_id=key,
                            short_label=short_lbl,
                            long_label=long_lbl,
                            group=group,
                        )
                    )
                _walk(val, inherited_group=group)

    _walk(root_map)
    tracks.sort(key=lambda t: (t.group.lower(), t.short_label.lower(), t.track_id.lower()))
    return tracks


def fetch_ucsc_genome_tracks(
    genome: str,
    prefs: UserPreferences | None = None,
    fetcher: HttpJsonFetcher | None = None,
    endpoint_url: str = UCSC_API_BASE,
    use_cache: bool = True,
) -> list[UcscTrackInfo]:
    """Retrieve available annotation tracks for a UCSC genome assembly via `/list/tracks`."""
    g = (genome or "").strip()
    if not g:
        raise ValueError("Genome assembly name is required (e.g. hg38, mm39).")

    base_url = (endpoint_url or UCSC_API_BASE).rstrip("/")
    cache_key = (base_url, g)
    if use_cache and fetcher is None and cache_key in _UCSC_TRACK_CACHE:
        return list(_UCSC_TRACK_CACHE[cache_key])

    verify_ssl = prefs.verify_ssl if prefs is not None else True
    req_fn = fetcher or _make_json_fetcher(verify_ssl=verify_ssl)
    qs = urlencode({"genome": g})
    payload = req_fn(f"{base_url}/list/tracks?{qs}", 30.0)
    tracks = parse_ucsc_tracks_payload(payload, genome=g)
    if use_cache and fetcher is None:
        _UCSC_TRACK_CACHE[cache_key] = list(tracks)
    return tracks


def parse_ucsc_track_items(
    track_payload: dict,
    track_name: str,
    region_start_1: int,
    region_end_1: int,
    color_offset: int = 0,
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
        color = ANNOTATION_COLOR_PALETTE[(color_offset + idx) % len(ANNOTATION_COLOR_PALETTE)]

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


def _normalize_track_list(params: dict) -> list[str]:
    """Resolve `tracks` (list or comma-separated str) or legacy `track` into a deduplicated list."""
    raw_tracks = params.get("tracks")
    candidates: list[str] = []
    if isinstance(raw_tracks, (list, tuple)):
        candidates = [str(t).strip() for t in raw_tracks]
    elif isinstance(raw_tracks, str) and raw_tracks.strip():
        candidates = [p.strip() for p in raw_tracks.split(",")]
    else:
        single = str(params.get("track") or "ncbiRefSeq").strip()
        if single:
            candidates = [p.strip() for p in single.split(",")]

    result: list[str] = []
    seen: set[str] = set()
    for trk in candidates:
        if not trk or trk.lower() == "none":
            continue
        if trk not in seen:
            seen.add(trk)
            result.append(trk)
    return result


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
        is_zero_based = bool(spec.params.get("is_zero_based", False))
        region_str = str(spec.params.get("region") or "").strip()

        if region_str:
            chrom, start_1, end_1 = parse_ucsc_region(region_str, is_zero_based=is_zero_based)
        else:
            chrom = str(spec.params.get("chrom") or "chr11").strip()
            raw_start = int(spec.params.get("start", 5225464))
            raw_end = int(spec.params.get("end", 5227071))
            if is_zero_based:
                if raw_start < 0 or raw_end <= raw_start:
                    raise ValueError("0-based UCSC coordinates must satisfy 0 <= Start < End.")
                start_1 = raw_start + 1
                end_1 = raw_end
            else:
                start_1 = raw_start
                end_1 = raw_end
                if start_1 < 1 or end_1 < start_1:
                    raise ValueError("UCSC coordinates must satisfy 1 <= Start <= End.")

        if (end_1 - start_1 + 1) > 2_000_000:
            raise ValueError("Requested UCSC region exceeds 2,000,000 bp limit.")

        tracks = _normalize_track_list(spec.params)
        base_url = str(spec.params.get("endpoint_url") or UCSC_API_BASE).rstrip("/")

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

        annotations: list[SequenceAnnotation] = []
        for trk_idx, track in enumerate(tracks):
            if cancel_event is not None and cancel_event.is_set():
                raise ToolCancelledError("UCSC Genome Browser fetch cancelled.")
            if progress_cb is not None:
                progress_cb(
                    f"Fetching UCSC track '{track}' ({trk_idx + 1}/{len(tracks)}) for {chrom}:{start_1}-{end_1}..."
                )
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
                trk_anns = parse_ucsc_track_items(
                    trk_payload,
                    track_name=track,
                    region_start_1=start_1,
                    region_end_1=end_1,
                    color_offset=len(annotations),
                )
                annotations.extend(trk_anns)
            except Exception:
                continue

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
            summary=f"Fetched {rec_name} ({len(dna_str)} bp, {len(annotations)} feature(s) from {len(tracks)} track(s)) from UCSC.",
            new_records=[rec],
            added_annotations={rec_name: annotations} if annotations else {},
            columns=["Feature", "Category", "Local Span", "Strand", "Segments", "Source"],
            tabular_rows=rows,
        )
