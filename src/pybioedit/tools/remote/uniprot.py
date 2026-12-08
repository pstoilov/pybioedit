"""UniProtKB REST API client for annotated protein sequence imports."""

from __future__ import annotations

import json
import threading
from typing import Callable
from urllib.parse import quote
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

UNIPROT_REST_BASE = "https://rest.uniprot.org/uniprotkb"

HttpJsonRequester = Callable[[str, float], dict]

_UNIPROT_FEATURE_COLORS: dict[str, str] = {
    "domain": "#1565c0",
    "region": "#2e7d32",
    "active site": "#c62828",
    "binding site": "#d84315",
    "site": "#ad1457",
    "transmembrane": "#6a1b9a",
    "signal": "#00838f",
    "chain": "#455a64",
    "modified residue": "#ef6c00",
    "disulfide bond": "#f9a825",
    "motif": "#00695c",
    "zinc finger": "#283593",
    "dna binding": "#0277bd",
}


def _make_json_requester(verify_ssl: bool = True) -> HttpJsonRequester:
    def _req(url: str, timeout: float) -> dict:
        req = Request(
            url,
            headers={
                "Accept": "application/json",
                "User-Agent": "PyBioEdit/1.0 (UniProtKB Client)",
            },
        )
        raw = urlopen_with_ssl_fallback(req, timeout=timeout, verify_ssl=verify_ssl).decode(
            "utf-8", errors="replace"
        )
        return json.loads(raw)

    return _req


def normalize_uniprot_accessions(raw_ids: object) -> list[str]:
    """Normalize accession string or list into a deduplicated list."""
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


def parse_uniprot_entry_json(entry: dict) -> SequenceRecord:
    """Convert a UniProtKB REST JSON entry into an annotated protein SequenceRecord."""
    if not isinstance(entry, dict):
        raise ValueError("UniProt entry payload must be a JSON object.")

    accession = str(entry.get("primaryAccession") or "").strip()
    uni_id = str(entry.get("uniProtkbId") or "").strip()
    seq_obj = entry.get("sequence") if isinstance(entry.get("sequence"), dict) else {}
    seq_str = str(seq_obj.get("value") or "").strip().upper()
    if not seq_str:
        raise RuntimeError(f"UniProt entry '{accession or uni_id}' contains no amino acid sequence.")

    # Recommended protein name
    protein_name = ""
    pdesc = entry.get("proteinDescription")
    if isinstance(pdesc, dict):
        rec_name_obj = pdesc.get("recommendedName") or (
            (pdesc.get("submissionNames") or [None])[0]
        )
        if isinstance(rec_name_obj, dict):
            full_name = rec_name_obj.get("fullName")
            if isinstance(full_name, dict):
                protein_name = str(full_name.get("value") or "").strip()

    organism = ""
    org_obj = entry.get("organism")
    if isinstance(org_obj, dict):
        organism = str(org_obj.get("scientificName") or "").strip()

    desc_parts = [p for p in (protein_name, f"[{organism}]" if organism else "") if p]
    description = " ".join(desc_parts) or uni_id or accession

    seq_len = len(seq_str)
    annotations: list[SequenceAnnotation] = []
    for idx, feat in enumerate(entry.get("features") or []):
        if not isinstance(feat, dict):
            continue
        f_type = str(feat.get("type") or "Feature").strip()
        loc = feat.get("location")
        if not isinstance(loc, dict):
            continue
        start_obj = loc.get("start") if isinstance(loc.get("start"), dict) else {}
        end_obj = loc.get("end") if isinstance(loc.get("end"), dict) else {}
        s_val = start_obj.get("value")
        e_val = end_obj.get("value")
        if not isinstance(s_val, int) or not isinstance(e_val, int):
            continue
        s_1 = max(1, min(seq_len, s_val))
        e_1 = max(s_1, min(seq_len, e_val))

        f_desc = str(feat.get("description") or "").strip()
        feat_name = f_desc or f_type
        color = _UNIPROT_FEATURE_COLORS.get(
            f_type.lower(),
            ANNOTATION_COLOR_PALETTE[idx % len(ANNOTATION_COLOR_PALETTE)],
        )
        note_bits = [f"UniProt {f_type}"]
        if f_desc:
            note_bits.append(f_desc)
        annotations.append(
            SequenceAnnotation(
                label=feat_name[:12],
                name=feat_name,
                start=s_1,
                end=e_1,
                category=f_type,
                color=color,
                strand=None,
                segments=[(s_1, e_1)],
                notes=" | ".join(note_bits),
            )
        )

    rec = SequenceRecord.from_str(
        name=accession or uni_id or "UniProt_Protein",
        seq_str=seq_str,
        description=description,
        annotations=annotations,
        topology="linear",
        molecule_type="AA",
    )
    rec.is_toggled_protein = True
    return rec


class UniProtImportTool(BaseToolPlugin):
    """Fetches annotated protein entries from UniProtKB REST API."""

    tool_id = "uniprot"
    display_name = "UniProtKB Protein Import"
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
        accessions = normalize_uniprot_accessions(
            spec.params.get("accessions") or spec.params.get("accession") or spec.params.get("ids")
        )
        if not accessions:
            raise ValueError("UniProt import requires at least one accession (e.g. P04637).")

        base_url = str(spec.params.get("endpoint_url") or UNIPROT_REST_BASE).rstrip("/")
        verify_ssl = bool(spec.params.get("verify_ssl", prefs.verify_ssl if prefs is not None else True))
        requester = self._custom_requester or _make_json_requester(verify_ssl=verify_ssl)

        records: list[SequenceRecord] = []
        rows: list[tuple] = []

        for idx, acc in enumerate(accessions, start=1):
            if cancel_event is not None and cancel_event.is_set():
                raise ToolCancelledError("UniProt import cancelled.")
            if progress_cb is not None:
                progress_cb(f"Fetching UniProt entry {idx}/{len(accessions)}: {acc}...")

            entry = requester(f"{base_url}/{quote(acc)}.json", 30.0)
            rec = parse_uniprot_entry_json(entry)
            records.append(rec)

            uni_id = str(entry.get("uniProtkbId") or "")
            org_obj = entry.get("organism") if isinstance(entry.get("organism"), dict) else {}
            organism = str(org_obj.get("scientificName") or "")
            rows.append(
                (
                    rec.name,
                    uni_id,
                    organism,
                    len(rec),
                    len(rec.annotations),
                    rec.description,
                )
            )

        total_feats = sum(len(r.annotations) for r in records)
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=f"Fetched {len(records)} UniProt entry(ies) ({total_feats} feature(s)).",
            new_records=records,
            columns=["Accession", "Entry Name", "Organism", "Length (aa)", "Features", "Protein Name"],
            tabular_rows=rows,
        )
