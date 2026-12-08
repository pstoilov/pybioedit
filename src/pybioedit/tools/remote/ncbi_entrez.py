"""NCBI Entrez EFetch & ELink client for Nucleotide, Protein, and Gene records."""

from __future__ import annotations

import json
import threading
from urllib.parse import urlencode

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
from .http_client import HttpTextRequester, make_text_requester, normalize_id_list

NCBI_ELINK_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi"
DEFAULT_MAX_GENE_RECORDS = 25


def normalize_entrez_ids(raw_ids: object) -> list[str]:
    """Normalize accession/UID input (str or sequence) into a deduplicated list."""
    return normalize_id_list(raw_ids)


def resolve_gene_ids_to_nuccore(
    gene_ids: list[str],
    requester: HttpTextRequester,
    link_mode: str = "refseq_rna",
    elink_url: str = NCBI_ELINK_URL,
    email: str = "",
    api_key: str = "",
    max_records: int = DEFAULT_MAX_GENE_RECORDS,
) -> tuple[list[str], str]:
    """Resolve NCBI Gene UIDs to linked Nuccore UIDs via ELink JSON API.

    Tries RefSeq mRNA (`gene_nuccore_refseqrna`) first by default, then falls back
    to RefSeqGene (`gene_nuccore_refseqgene`) and general `gene_nuccore`.
    Returns `(nuccore_uids, used_linkname)`.
    """
    mode = (link_mode or "refseq_rna").strip().lower()
    if mode == "refseq_gene":
        linknames = ["gene_nuccore_refseqgene", "gene_nuccore_refseqrna", "gene_nuccore"]
    elif mode == "all":
        linknames = ["gene_nuccore_refseqrna", "gene_nuccore_refseqgene", "gene_nuccore"]
    else:
        linknames = ["gene_nuccore_refseqrna", "gene_nuccore_refseqgene", "gene_nuccore"]

    for linkname in linknames:
        q_params: dict[str, str] = {
            "dbfrom": "gene",
            "db": "nuccore",
            "id": ",".join(gene_ids),
            "linkname": linkname,
            "retmode": "json",
        }
        if email:
            q_params["email"] = email
        if api_key:
            q_params["api_key"] = api_key

        raw = requester(f"{elink_url}?{urlencode(q_params)}", 30.0)
        try:
            data = json.loads(raw)
        except json.JSONDecodeError:
            continue

        resolved: list[str] = []
        seen: set[str] = set()
        for linkset in data.get("linksets") or []:
            if not isinstance(linkset, dict):
                continue
            for db_entry in linkset.get("linksetdbs") or []:
                if not isinstance(db_entry, dict):
                    continue
                for uid in db_entry.get("links") or []:
                    s_uid = str(uid).strip()
                    if s_uid and s_uid not in seen:
                        seen.add(s_uid)
                        resolved.append(s_uid)
                        if max_records > 0 and len(resolved) >= max_records:
                            return resolved, linkname
        if resolved:
            return resolved, linkname

    return [], linknames[-1]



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
        gene_ids = normalize_entrez_ids(spec.params.get("gene_ids"))
        is_gene_import = db_raw == "gene" or bool(gene_ids)
        db = "protein" if db_raw in ("protein", "prot", "aa") else "nuccore"
        ids = normalize_entrez_ids(spec.params.get("ids") or spec.params.get("accession") or spec.params.get("id"))

        if is_gene_import and not gene_ids:
            gene_ids = ids
            ids = []

        if not is_gene_import and not ids:
            raise ValueError("NCBI Nucleotide/Protein import requires at least one accession or UID.")
        if is_gene_import and not gene_ids:
            raise ValueError("NCBI Gene import requires at least one Gene ID.")

        if cancel_event is not None and cancel_event.is_set():
            raise ToolCancelledError("NCBI Entrez fetch cancelled.")

        verify_ssl = bool(spec.params.get("verify_ssl", prefs.verify_ssl if prefs is not None else True))
        requester = self._custom_requester or make_text_requester(
            verify_ssl=verify_ssl, user_agent="PyBioEdit/1.0 (NCBI Entrez Client)"
        )
        email = prefs.ncbi_email if prefs is not None else ""
        api_key = prefs.ncbi_api_key if prefs is not None else ""

        if is_gene_import:
            link_mode = str(spec.params.get("link_mode") or "refseq_rna").strip().lower()
            elink_url = str(spec.params.get("elink_url") or NCBI_ELINK_URL)
            max_recs = int(spec.params.get("max_records") or DEFAULT_MAX_GENE_RECORDS)
            if progress_cb is not None:
                progress_cb(f"Resolving {len(gene_ids)} NCBI Gene ID(s) to RefSeq sequences...")
            ids, _used_link = resolve_gene_ids_to_nuccore(
                gene_ids=gene_ids,
                requester=requester,
                link_mode=link_mode,
                elink_url=elink_url,
                email=email,
                api_key=api_key,
                max_records=max_recs,
            )
            if not ids:
                raise RuntimeError(
                    f"NCBI ELink found no linked nucleotide sequences for Gene ID(s): {', '.join(gene_ids)}."
                )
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
