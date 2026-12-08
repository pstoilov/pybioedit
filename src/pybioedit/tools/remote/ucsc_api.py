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

EXCLUDED_UCSC_TRACK_TYPES: frozenset[str] = frozenset(
    {
        "wig",
        "bigwig",
        "bedgraph",
        "wigmaf",
        "bigmaf",
        "maf",
        "netalign",
        "chain",
        "halsnake",
    }
)
_EXCLUDED_TRACK_ID_RE = re.compile(
    r"^(?:phastCons|phyloP|multiz|cons\d+way|gc5Base|wig|bigWig)|(?:Wig|BigWig)$",
    flags=re.I,
)


@dataclass(frozen=True)
class UcscTrackInfo:
    """Metadata for an available annotation track on a UCSC genome assembly."""

    track_id: str
    short_label: str
    long_label: str = ""
    group: str = ""
    track_type: str = ""
    color: str = ""
    alt_color: str = ""
    item_rgb: bool = False
    use_score: bool = False


def is_excluded_ucsc_track(
    track_id: str,
    track_info: UcscTrackInfo | None = None,
) -> bool:
    """Return True if a track represents continuous signal or multi-alignment data excluded from import."""
    if track_info is not None and track_info.track_type:
        base_type = track_info.track_type.strip().split()[0].lower()
        if base_type in EXCLUDED_UCSC_TRACK_TYPES:
            return True
    if _EXCLUDED_TRACK_ID_RE.search((track_id or "").strip()):
        return True
    return False


def parse_ucsc_rgb_color(
    raw: object,
    ignore_black: bool = True,
) -> str | None:
    """Parse a UCSC RGB string ('R,G,B') or 3-tuple into '#rrggbb', or None if invalid/black."""
    if raw is None or isinstance(raw, bool):
        return None
    parts: list[int] = []
    if isinstance(raw, str):
        s = raw.strip()
        if not s:
            return None
        if re.match(r"^#[0-9a-fA-F]{6}$", s):
            low = s.lower()
            if ignore_black and low == "#000000":
                return None
            return low
        tokens = [t.strip() for t in s.split(",")]
        if len(tokens) != 3:
            return None
        try:
            parts = [int(t) for t in tokens]
        except ValueError:
            return None
    elif isinstance(raw, (list, tuple)) and len(raw) == 3:
        try:
            parts = [int(x) for x in raw]
        except (TypeError, ValueError):
            return None
    else:
        return None

    if any(c < 0 or c > 255 for c in parts):
        return None
    if ignore_black and parts == [0, 0, 0]:
        return None
    return f"#{parts[0]:02x}{parts[1]:02x}{parts[2]:02x}"


def shade_color_by_score(
    base_hex: str,
    score: float,
    min_score: float,
    max_score: float,
    min_intensity: float = 0.20,
) -> str:
    """Interpolate from white tint up to `base_hex` based on normalized score in [min_score, max_score]."""
    norm_hex = parse_ucsc_rgb_color(base_hex, ignore_black=False) or "#1565c0"
    r = int(norm_hex[1:3], 16)
    g = int(norm_hex[3:5], 16)
    b = int(norm_hex[5:7], 16)

    if max_score > min_score:
        frac = (score - min_score) / (max_score - min_score)
        frac = max(0.0, min(1.0, frac))
    else:
        frac = 1.0

    floor = max(0.0, min(1.0, min_intensity))
    t = floor + (1.0 - floor) * frac

    sr = int(round(255.0 * (1.0 - t) + r * t))
    sg = int(round(255.0 * (1.0 - t) + g * t))
    sb = int(round(255.0 * (1.0 - t) + b * t))
    return f"#{max(0, min(255, sr)):02x}{max(0, min(255, sg)):02x}{max(0, min(255, sb)):02x}"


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

    def _build_info(key: str, val: dict, group: str, short_lbl: str, long_lbl: str) -> UcscTrackInfo:
        track_type = str(val.get("type") or "").strip()
        color = parse_ucsc_rgb_color(val.get("color"), ignore_black=True) or ""
        alt_color = parse_ucsc_rgb_color(val.get("altColor"), ignore_black=True) or ""
        item_rgb = str(val.get("itemRgb") or "").strip().lower() in ("on", "true", "1", "yes")
        use_score = (
            str(val.get("spectrum") or "").strip().lower() in ("on", "true", "1", "yes")
            or str(val.get("useScore") or "").strip().lower() in ("on", "true", "1", "yes")
        )
        return UcscTrackInfo(
            track_id=key,
            short_label=short_lbl or key,
            long_label=long_lbl,
            group=group,
            track_type=track_type,
            color=color,
            alt_color=alt_color,
            item_rgb=item_rgb,
            use_score=use_score,
        )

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
                    tracks.append(_build_info(key, val, group, short_lbl, long_lbl))
            else:
                if not is_container and key not in seen and short_lbl:
                    seen.add(key)
                    tracks.append(_build_info(key, val, group, short_lbl, long_lbl))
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


def extract_ucsc_item_score_value(item: dict) -> tuple[str, float | None, str]:
    """Extract (display_str, numeric_value_or_None, source_key) from a UCSC track JSON item."""
    for key in ("score", "value", "signalValue", "pValue", "qValue"):
        raw = item.get(key)
        if raw is None or isinstance(raw, bool):
            continue
        if isinstance(raw, int):
            return str(raw), float(raw), key
        if isinstance(raw, float):
            disp = str(int(raw)) if raw.is_integer() else f"{raw:.4g}"
            return disp, float(raw), key
        s = str(raw).strip()
        if s and s not in (".", "NA", "nan", "NaN"):
            try:
                fval = float(s)
                disp = str(int(fval)) if fval.is_integer() else f"{fval:.4g}"
                return disp, fval, key
            except ValueError:
                return s, None, key
    return "", None, ""


def extract_ucsc_item_score(item: dict) -> str:
    """Extract a displayable score/signal value from a UCSC track JSON item, if present."""
    disp, _val, _key = extract_ucsc_item_score_value(item)
    return disp


def parse_ucsc_track_items_detailed(
    track_payload: dict,
    track_name: str,
    region_start_1: int,
    region_end_1: int,
    color_offset: int = 0,
    track_info: UcscTrackInfo | None = None,
) -> list[dict]:
    """Parse UCSC track JSON items with numeric scores, per-item RGB override, and score shading."""
    items = track_payload.get(track_name)
    if not isinstance(items, list):
        for val in track_payload.values():
            if isinstance(val, list) and val and isinstance(val[0], dict):
                items = val
                break
    if not isinstance(items, list):
        return []

    region_len = max(1, region_end_1 - region_start_1 + 1)
    uniform_color = ANNOTATION_COLOR_PALETTE[color_offset % len(ANNOTATION_COLOR_PALETTE)]
    track_base_color = (
        parse_ucsc_rgb_color(track_info.color, ignore_black=True)
        if track_info is not None and track_info.color
        else None
    ) or uniform_color

    staged: list[dict] = []
    numeric_scores: list[float] = []

    for idx, item in enumerate(items):
        if not isinstance(item, dict):
            continue
        raw_s0 = item.get("txStart", item.get("chromStart", item.get("start")))
        raw_e0 = item.get("txEnd", item.get("chromEnd", item.get("end")))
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
        score_str, score_val, score_key = extract_ucsc_item_score_value(item)
        if score_val is not None:
            numeric_scores.append(score_val)

        # Priority 1: Per-item RGB overrides score shading and track color
        item_rgb_hex = parse_ucsc_rgb_color(item.get("itemRgb"), ignore_black=True)
        if item_rgb_hex is None:
            item_rgb_hex = parse_ucsc_rgb_color(item.get("reserved"), ignore_black=True)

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
        notes = f"UCSC {track_name} ({g_s1}..{g_e1})"
        if score_str:
            notes = f"{notes} | Score: {score_str}"

        staged.append(
            {
                "feat_name": feat_name,
                "category": category,
                "strand": strand,
                "segments": segments,
                "notes": notes,
                "score_str": score_str,
                "score_val": score_val,
                "score_key": score_key,
                "item_rgb_hex": item_rgb_hex,
            }
        )

    obs_min = min(numeric_scores) if numeric_scores else 0.0
    obs_max = max(numeric_scores) if numeric_scores else 0.0

    results: list[dict] = []
    for entry in staged:
        item_rgb_hex = entry["item_rgb_hex"]
        score_val = entry["score_val"]
        score_key = entry["score_key"]

        if item_rgb_hex is not None:
            ucsc_color = item_rgb_hex
        elif score_val is not None:
            if score_key == "score" and 0.0 <= score_val <= 1000.0:
                norm_min, norm_max = 0.0, 1000.0
            else:
                norm_min, norm_max = obs_min, obs_max
            ucsc_color = shade_color_by_score(
                track_base_color,
                score_val,
                norm_min,
                norm_max,
                min_intensity=0.20,
            )
        else:
            ucsc_color = track_base_color

        segments = entry["segments"]
        ann = SequenceAnnotation(
            label=entry["feat_name"][:12],
            name=entry["feat_name"],
            start=segments[0][0],
            end=segments[-1][1],
            category=entry["category"],
            color=ucsc_color,
            strand=entry["strand"],
            segments=segments,
            notes=entry["notes"],
            score=score_val,
            source_track=track_name,
        )
        results.append(
            {
                "annotation": ann,
                "score": entry["score_str"],
                "score_value": score_val,
                "ucsc_color": ucsc_color,
                "uniform_color": uniform_color,
            }
        )

    return results


def parse_ucsc_track_items_with_scores(
    track_payload: dict,
    track_name: str,
    region_start_1: int,
    region_end_1: int,
    color_offset: int = 0,
    track_info: UcscTrackInfo | None = None,
) -> list[tuple[SequenceAnnotation, str]]:
    """Parse UCSC track JSON items into (SequenceAnnotation, score_str) pairs."""
    return [
        (entry["annotation"], entry["score"])
        for entry in parse_ucsc_track_items_detailed(
            track_payload,
            track_name=track_name,
            region_start_1=region_start_1,
            region_end_1=region_end_1,
            color_offset=color_offset,
            track_info=track_info,
        )
    ]


def parse_ucsc_track_items(
    track_payload: dict,
    track_name: str,
    region_start_1: int,
    region_end_1: int,
    color_offset: int = 0,
) -> list[SequenceAnnotation]:
    return [
        ann
        for ann, _score in parse_ucsc_track_items_with_scores(
            track_payload,
            track_name=track_name,
            region_start_1=region_start_1,
            region_end_1=region_end_1,
            color_offset=color_offset,
        )
    ]


def filter_ucsc_records_by_annotations(
    records: list[SequenceRecord],
    selected_indices: set[int],
    color_overrides: dict[int, str] | None = None,
) -> list[SequenceRecord]:
    """Return cloned UCSC SequenceRecord(s) containing only annotations at `selected_indices`."""
    filtered: list[SequenceRecord] = []
    for rec in records:
        cloned = rec.clone()
        kept: list[SequenceAnnotation] = []
        for idx, ann in enumerate(rec.annotations):
            if idx in selected_indices:
                ann_copy = ann.clone()
                if color_overrides and idx in color_overrides:
                    ann_copy.color = color_overrides[idx]
                kept.append(ann_copy)
        cloned.annotations = kept
        filtered.append(cloned)
    return filtered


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

        track_info_map: dict[str, UcscTrackInfo] = {}
        if tracks:
            try:
                all_tracks = fetch_ucsc_genome_tracks(
                    genome,
                    prefs=prefs,
                    fetcher=fetcher,
                    endpoint_url=base_url,
                    use_cache=self._custom_fetcher is None,
                )
                track_info_map = {t.track_id: t for t in all_tracks}
            except Exception:
                track_info_map = {}

        active_tracks: list[str] = []
        skipped_tracks: list[str] = []
        for track in tracks:
            if is_excluded_ucsc_track(track, track_info_map.get(track)):
                skipped_tracks.append(track)
            else:
                active_tracks.append(track)

        annotations: list[SequenceAnnotation] = []
        rows: list[tuple] = []
        track_groups: list[dict] = []

        for trk_idx, track in enumerate(active_tracks):
            if cancel_event is not None and cancel_event.is_set():
                raise ToolCancelledError("UCSC Genome Browser fetch cancelled.")
            if progress_cb is not None:
                progress_cb(
                    f"Fetching UCSC track '{track}' ({trk_idx + 1}/{len(active_tracks)}) for {chrom}:{start_1}-{end_1}..."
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
            t_info = track_info_map.get(track)
            uniform_color = ANNOTATION_COLOR_PALETTE[trk_idx % len(ANNOTATION_COLOR_PALETTE)]
            track_base_color = (
                parse_ucsc_rgb_color(t_info.color, ignore_black=True)
                if t_info is not None and t_info.color
                else None
            ) or uniform_color
            try:
                trk_payload = fetcher(f"{base_url}/getData/track?{trk_qs}", 30.0)
                trk_entries = parse_ucsc_track_items_detailed(
                    trk_payload,
                    track_name=track,
                    region_start_1=start_1,
                    region_end_1=end_1,
                    color_offset=trk_idx,
                    track_info=t_info,
                )
            except Exception:
                continue

            if not trk_entries:
                continue

            group_items: list[dict] = []
            group_scores: list[float] = []
            for entry in trk_entries:
                ann = entry["annotation"]
                score_str = entry["score"]
                score_val = entry["score_value"]
                if score_val is not None:
                    group_scores.append(score_val)
                ann_idx = len(annotations)
                annotations.append(ann)
                span_str = f"{ann.start}..{ann.end}"
                strand_str = ann.strand or "."
                rows.append(
                    (
                        track,
                        ann.name,
                        ann.category,
                        span_str,
                        strand_str,
                        len(ann.segments),
                        score_str,
                        ann.notes,
                    )
                )
                group_items.append(
                    {
                        "annotation_index": ann_idx,
                        "name": ann.name,
                        "category": ann.category,
                        "span": span_str,
                        "strand": strand_str,
                        "segments": len(ann.segments),
                        "score": score_str,
                        "score_value": score_val,
                        "ucsc_color": entry["ucsc_color"],
                        "uniform_color": entry["uniform_color"],
                        "source": ann.notes,
                    }
                )
            track_groups.append(
                {
                    "track": track,
                    "color": track_base_color,
                    "uniform_color": uniform_color,
                    "score_min": min(group_scores) if group_scores else None,
                    "score_max": max(group_scores) if group_scores else None,
                    "items": group_items,
                }
            )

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

        summary = (
            f"Fetched {rec_name} ({len(dna_str)} bp, {len(annotations)} feature(s) "
            f"from {len(active_tracks)} track(s)) from UCSC."
        )
        if skipped_tracks:
            summary += (
                f" Skipped {len(skipped_tracks)} continuous/alignment track(s): "
                f"{', '.join(skipped_tracks)}."
            )

        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=summary,
            new_records=[rec],
            added_annotations={rec_name: annotations} if annotations else {},
            columns=["Track", "Feature", "Category", "Local Span", "Strand", "Segments", "Score", "Source"],
            tabular_rows=rows,
            metadata={
                "ucsc_tracks": track_groups,
                "skipped_tracks": skipped_tracks,
            },
        )
