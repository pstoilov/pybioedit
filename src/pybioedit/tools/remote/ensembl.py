"""Ensembl REST API client for Gene, Transcript, Protein, and Genomic Region imports."""

from __future__ import annotations

import json
import re
import threading
from typing import Callable
from urllib.parse import quote, urlencode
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

ENSEMBL_REST_BASE = "https://rest.ensembl.org"
ENSEMBL_GRCH37_REST_BASE = "https://grch37.rest.ensembl.org"

HttpJsonRequester = Callable[[str, float], object]

_ENSEMBL_REGION_RE = re.compile(r"^\s*([^:\s]+)\s*:\s*([\d,]+)\s*(?:-|\.\.)\s*([\d,]+)\s*$")


def _make_json_requester(verify_ssl: bool = True) -> HttpJsonRequester:
    def _req(url: str, timeout: float) -> object:
        req = Request(
            url,
            headers={
                "Accept": "application/json",
                "User-Agent": "PyBioEdit/1.0 (Ensembl REST Client)",
            },
        )
        raw = urlopen_with_ssl_fallback(req, timeout=timeout, verify_ssl=verify_ssl).decode(
            "utf-8", errors="replace"
        )
        return json.loads(raw)

    return _req


def parse_ensembl_region(region_str: str) -> tuple[str, int, int]:
    """Parse an Ensembl region string 'chrom:start-end' into (chrom, start_1, end_1)."""
    m = _ENSEMBL_REGION_RE.match(region_str or "")
    if not m:
        raise ValueError(
            "Invalid Ensembl region format. Expected 'chrom:start-end' (e.g. 17:7668402-7687550)."
        )
    chrom = m.group(1).strip()
    start_1 = int(m.group(2).replace(",", ""))
    end_1 = int(m.group(3).replace(",", ""))
    if start_1 < 1 or end_1 < start_1:
        raise ValueError("Ensembl region coordinates must satisfy 1 <= start <= end.")
    return chrom, start_1, end_1


def _infer_ensembl_seq_type(ensembl_id: str, requested_type: str = "") -> str:
    req = (requested_type or "").strip().lower()
    if req in ("genomic", "cdna", "cds", "protein"):
        return req
    upper = (ensembl_id or "").strip().upper()
    if re.match(r"^ENS[A-Z]*P\d+", upper):
        return "protein"
    if re.match(r"^ENS[A-Z]*T\d+", upper):
        return "cdna"
    return "genomic"


def _strand_symbol(raw_strand: object) -> str | None:
    if raw_strand in (1, "1", "+"):
        return "+"
    if raw_strand in (-1, "-1", "-"):
        return "-"
    return None


def _build_annotations_from_lookup(
    lookup_data: dict,
    seq_len: int,
    seq_type: str,
) -> list[SequenceAnnotation]:
    """Build local 1-based SequenceAnnotations from Ensembl /lookup/id?expand=1 metadata."""
    if not isinstance(lookup_data, dict) or seq_len <= 0:
        return []

    annotations: list[SequenceAnnotation] = []
    obj_start = lookup_data.get("start")
    obj_end = lookup_data.get("end")
    strand = _strand_symbol(lookup_data.get("strand"))

    if seq_type == "genomic" and isinstance(obj_start, int) and isinstance(obj_end, int):
        # Collect exons from Transcript(s) or directly on a Transcript lookup
        transcripts: list[dict] = []
        if isinstance(lookup_data.get("Transcript"), list):
            transcripts = [t for t in lookup_data["Transcript"] if isinstance(t, dict)]
        elif isinstance(lookup_data.get("Exon"), list):
            transcripts = [lookup_data]

        for t_idx, tx in enumerate(transcripts[:10]):
            exons = [e for e in (tx.get("Exon") or []) if isinstance(e, dict)]
            segs: list[tuple[int, int]] = []
            for ex in exons:
                es = ex.get("start")
                ee = ex.get("end")
                if not isinstance(es, int) or not isinstance(ee, int):
                    continue
                if strand == "-":
                    ls = max(1, obj_end - ee + 1)
                    le = min(seq_len, obj_end - es + 1)
                else:
                    ls = max(1, es - obj_start + 1)
                    le = min(seq_len, ee - obj_start + 1)
                if ls <= le:
                    segs.append((ls, le))
            if not segs:
                continue
            segs.sort(key=lambda pair: pair[0])
            tx_name = str(tx.get("display_name") or tx.get("id") or f"Transcript_{t_idx + 1}").strip()
            biotype = str(tx.get("biotype") or "Transcript").strip()
            annotations.append(
                SequenceAnnotation(
                    label=tx_name[:12],
                    name=tx_name,
                    start=segs[0][0],
                    end=segs[-1][1],
                    category="Exon" if len(segs) > 1 else "CDS",
                    color=ANNOTATION_COLOR_PALETTE[t_idx % len(ANNOTATION_COLOR_PALETTE)],
                    strand="+",  # genomic sequence from Ensembl is already returned in feature strand orientation
                    segments=segs,
                    notes=f"Ensembl {tx.get('id', '')} ({biotype}, {len(segs)} exon(s))".strip(),
                )
            )
    elif seq_type == "cdna" and isinstance(lookup_data.get("Exon"), list):
        # Map exons sequentially onto the spliced cDNA coordinate space
        exons = [e for e in lookup_data["Exon"] if isinstance(e, dict)]
        cursor = 1
        for ex_idx, ex in enumerate(exons):
            es = ex.get("start")
            ee = ex.get("end")
            if not isinstance(es, int) or not isinstance(ee, int):
                continue
            ex_len = abs(ee - es) + 1
            if ex_len <= 0 or cursor > seq_len:
                continue
            end_pos = min(seq_len, cursor + ex_len - 1)
            ex_id = str(ex.get("id") or f"Exon_{ex_idx + 1}").strip()
            annotations.append(
                SequenceAnnotation(
                    label=f"Exon {ex_idx + 1}",
                    name=f"Exon {ex_idx + 1} ({ex_id})",
                    start=cursor,
                    end=end_pos,
                    category="Exon",
                    color=ANNOTATION_COLOR_PALETTE[ex_idx % len(ANNOTATION_COLOR_PALETTE)],
                    strand="+",
                    segments=[(cursor, end_pos)],
                    notes=f"Ensembl {ex_id} ({es}..{ee})",
                )
            )
            cursor = end_pos + 1

    return annotations


def _build_annotations_from_overlap(
    overlap_items: list,
    region_start_1: int,
    region_end_1: int,
) -> list[SequenceAnnotation]:
    """Map Ensembl /overlap/region items into local 1-based SequenceAnnotations."""
    if not isinstance(overlap_items, list):
        return []
    region_len = max(1, region_end_1 - region_start_1 + 1)
    annotations: list[SequenceAnnotation] = []
    seen_keys: set[tuple[str, int, int]] = set()

    for idx, item in enumerate(overlap_items):
        if not isinstance(item, dict):
            continue
        f_type = str(item.get("feature_type") or "").strip().lower()
        if f_type not in ("gene", "transcript", "exon"):
            continue
        gs = item.get("start")
        ge = item.get("end")
        if not isinstance(gs, int) or not isinstance(ge, int):
            continue
        ls = max(1, gs - region_start_1 + 1)
        le = min(region_len, ge - region_start_1 + 1)
        if le < ls:
            continue
        feat_name = str(
            item.get("external_name") or item.get("id") or f"{f_type}_{idx + 1}"
        ).strip()
        dedup_key = (feat_name, ls, le)
        if dedup_key in seen_keys:
            continue
        seen_keys.add(dedup_key)

        cat = "Gene" if f_type == "gene" else ("Exon" if f_type == "exon" else "mRNA")
        color_idx = 0 if f_type == "gene" else (1 if f_type == "transcript" else 2)
        biotype = str(item.get("biotype") or "").strip()
        note_parts = [f"Ensembl {item.get('id', feat_name)} ({gs}..{ge})"]
        if biotype:
            note_parts.append(biotype)
        annotations.append(
            SequenceAnnotation(
                label=feat_name[:12],
                name=feat_name,
                start=ls,
                end=le,
                category=cat,
                color=ANNOTATION_COLOR_PALETTE[color_idx % len(ANNOTATION_COLOR_PALETTE)],
                strand=_strand_symbol(item.get("strand")),
                segments=[(ls, le)],
                notes=" | ".join(note_parts),
            )
        )
    return annotations


class EnsemblImportTool(BaseToolPlugin):
    """Fetches annotated Gene, Transcript, Protein, or Genomic Region records via Ensembl REST API."""

    tool_id = "ensembl"
    display_name = "Ensembl REST Import"
    is_remote = True

    def __init__(self, requester: HttpJsonRequester | None = None):
        self._custom_requester: HttpJsonRequester | None = requester

    def run(
        self,
        spec: ToolJobSpec,
        prefs: UserPreferences | None = None,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        ensembl_id = str(spec.params.get("ensembl_id") or spec.params.get("id") or "").strip()
        species = str(spec.params.get("species") or "homo_sapiens").strip()
        region = str(spec.params.get("region") or "").strip()
        req_seq_type = str(spec.params.get("seq_type") or "").strip().lower()
        rest_base = str(
            spec.params.get("rest_base")
            or spec.params.get("endpoint_url")
            or ENSEMBL_REST_BASE
        ).rstrip("/")

        if not ensembl_id and not region:
            raise ValueError("Ensembl import requires an Ensembl ID (ENSG/ENST/ENSP) or a genomic region.")

        if cancel_event is not None and cancel_event.is_set():
            raise ToolCancelledError("Ensembl import cancelled.")

        verify_ssl = bool(spec.params.get("verify_ssl", prefs.verify_ssl if prefs is not None else True))
        requester = self._custom_requester or _make_json_requester(verify_ssl=verify_ssl)

        if ensembl_id:
            seq_type = _infer_ensembl_seq_type(ensembl_id, req_seq_type)
            lookup_data: dict = {}
            if progress_cb is not None:
                progress_cb(f"Looking up Ensembl metadata for {ensembl_id}...")
            try:
                raw_lookup = requester(
                    f"{rest_base}/lookup/id/{quote(ensembl_id)}?expand=1", 30.0
                )
                if isinstance(raw_lookup, dict):
                    lookup_data = raw_lookup
            except Exception:
                lookup_data = {}

            if cancel_event is not None and cancel_event.is_set():
                raise ToolCancelledError("Ensembl import cancelled.")

            if progress_cb is not None:
                progress_cb(f"Fetching Ensembl {seq_type} sequence for {ensembl_id}...")

            seq_qs = urlencode({"type": seq_type})
            seq_payload = requester(
                f"{rest_base}/sequence/id/{quote(ensembl_id)}?{seq_qs}", 60.0
            )
            if not isinstance(seq_payload, dict) or not str(seq_payload.get("seq") or "").strip():
                raise RuntimeError(f"Ensembl REST API returned no sequence for '{ensembl_id}'.")

            seq_str = str(seq_payload["seq"]).strip().upper()
            mol_raw = str(seq_payload.get("molecule") or "").strip().lower()
            is_protein = seq_type == "protein" or mol_raw in ("protein", "peptide")

            display_name = str(lookup_data.get("display_name") or "").strip()
            rec_name = f"{display_name}_{ensembl_id}" if (display_name and display_name != ensembl_id) else ensembl_id
            sp_name = str(lookup_data.get("species") or species or "").strip()
            desc = str(lookup_data.get("description") or seq_payload.get("desc") or "").strip()
            if not desc:
                desc = f"Ensembl {ensembl_id} ({seq_type})"

            annotations = _build_annotations_from_lookup(lookup_data, len(seq_str), seq_type)
            rec = SequenceRecord.from_str(
                name=rec_name,
                seq_str=seq_str,
                description=desc,
                annotations=annotations,
                topology="linear",
                molecule_type="AA" if is_protein else "DNA",
            )
            if is_protein:
                rec.is_toggled_protein = True

            rows = [
                (
                    rec.name,
                    "Protein" if is_protein else seq_type.upper(),
                    sp_name,
                    len(rec),
                    len(rec.annotations),
                    rec.description,
                )
            ]
            return ToolJobResult(
                tool_id=self.tool_id,
                success=True,
                summary=f"Fetched Ensembl {ensembl_id} ({len(rec)} {'aa' if is_protein else 'bp'}, {len(rec.annotations)} annotation(s)).",
                new_records=[rec],
                columns=["ID / Name", "Type", "Species", "Length", "Annotations", "Description"],
                tabular_rows=rows,
            )

        # Region-based import
        chrom, start_1, end_1 = parse_ensembl_region(region)
        if (end_1 - start_1 + 1) > 2_000_000:
            raise ValueError("Requested Ensembl region exceeds 2,000,000 bp limit.")

        region_spec = f"{chrom}:{start_1}..{end_1}:1"
        if progress_cb is not None:
            progress_cb(f"Fetching Ensembl region {species} {chrom}:{start_1}-{end_1}...")

        seq_payload = requester(
            f"{rest_base}/sequence/region/{quote(species)}/{quote(region_spec, safe=':.')}",
            60.0,
        )
        if not isinstance(seq_payload, dict) or not str(seq_payload.get("seq") or "").strip():
            raise RuntimeError(
                f"Ensembl REST API returned no sequence for {species} {chrom}:{start_1}-{end_1}."
            )
        dna_str = str(seq_payload["seq"]).strip().upper()

        if cancel_event is not None and cancel_event.is_set():
            raise ToolCancelledError("Ensembl import cancelled.")

        annotations = []
        if progress_cb is not None:
            progress_cb(f"Fetching Ensembl overlapping features for {chrom}:{start_1}-{end_1}...")
        try:
            overlap_url = (
                f"{rest_base}/overlap/region/{quote(species)}/"
                f"{quote(f'{chrom}:{start_1}-{end_1}', safe=':-')}"
                "?feature=gene;feature=transcript;feature=exon"
            )
            overlap_data = requester(overlap_url, 60.0)
            if isinstance(overlap_data, list):
                annotations = _build_annotations_from_overlap(overlap_data, start_1, end_1)
        except Exception:
            annotations = []

        rec_name = f"Ensembl_{species}_{chrom}_{start_1}_{end_1}"
        desc = f"Ensembl {species} {chrom}:{start_1}..{end_1} ({len(dna_str)} bp)"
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
                rec.name,
                "Region",
                species,
                len(rec),
                len(rec.annotations),
                rec.description,
            )
        ]
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=f"Fetched {rec_name} ({len(dna_str)} bp, {len(annotations)} feature(s)) from Ensembl.",
            new_records=[rec],
            columns=["ID / Name", "Type", "Species", "Length", "Annotations", "Description"],
            tabular_rows=rows,
        )
