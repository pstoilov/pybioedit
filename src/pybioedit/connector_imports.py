"""Translates browser extension /api/v1/import payloads into PyBioEdit ToolJobSpecs."""

from __future__ import annotations

from typing import Any

from .models import SequenceRecord
from .tools.base import ToolJobSpec


def build_import_job_spec(
    data: dict[str, Any],
    records: list[SequenceRecord] | None = None,
) -> tuple[str, ToolJobSpec, str]:
    """Convert a browser connector import envelope into (tool_id, ToolJobSpec, display_title).

    Raises ValueError if the source is unsupported or required fields are missing.
    """
    source = str(data.get("source") or "").strip().lower()
    payload = data.get("payload")
    if not isinstance(payload, dict):
        raise ValueError("Browser import payload must be a JSON object.")

    if source == "ncbi_blast":
        rid = str(payload.get("rid") or "").strip()
        if not rid:
            raise ValueError("NCBI BLAST import is missing a Request ID (RID).")

        program = str(payload.get("program") or "blastn").strip().lower()
        if program not in ("blastn", "blastp", "blastx", "tblastn", "tblastx"):
            program = "blastn"

        params: dict[str, Any] = {
            "rid": rid,
            "program": program,
            "evalue": float(payload.get("evalue", 1000.0)),
            "min_identity": float(payload.get("min_identity", 0.0)),
            "max_target_seqs": int(payload.get("max_target_seqs", 50)),
        }
        if payload.get("database"):
            params["database"] = str(payload["database"]).strip()
        raw_sel_accs = payload.get("selected_accessions")
        if isinstance(raw_sel_accs, list):
            cleaned_accs = [str(a).strip() for a in raw_sel_accs if str(a).strip()]
            if cleaned_accs:
                params["selected_accessions"] = cleaned_accs

        spec = ToolJobSpec(
            tool_id="ncbi_blast",
            records=[r.clone() for r in (records or [])],
            params=params,
        )
        return "ncbi_blast", spec, f"NCBI BLAST Import (RID={rid})"

    if source == "ucsc":
        genome = str(payload.get("db") or payload.get("genome") or "").strip()
        if not genome:
            raise ValueError("UCSC import is missing a genome assembly (db).")

        region = str(payload.get("region") or "").strip()
        chrom = str(payload.get("chrom") or "").strip()
        start = payload.get("start")
        end = payload.get("end")

        raw_tracks = payload.get("visible_tracks") or payload.get("tracks") or []
        if isinstance(raw_tracks, str):
            tracks = [t.strip() for t in raw_tracks.split(",") if t.strip()]
        elif isinstance(raw_tracks, (list, tuple)):
            tracks = [str(t).strip() for t in raw_tracks if str(t).strip()]
        else:
            tracks = []
        if not tracks:
            tracks = ["ncbiRefSeq"]

        params = {
            "genome": genome,
            "tracks": tracks,
            "is_zero_based": bool(payload.get("is_zero_based", False)),
        }
        if region:
            params["region"] = region
            loc_label = region
        else:
            if not chrom or start is None or end is None:
                raise ValueError("UCSC import requires genomic coordinates (chrom, start, end).")
            start_int = int(start)
            end_int = int(end)
            params["chrom"] = chrom
            params["start"] = start_int
            params["end"] = end_int
            loc_label = f"{chrom}:{start_int}-{end_int}"

        spec = ToolJobSpec(
            tool_id="ucsc_api",
            records=[],
            params=params,
        )
        return "ucsc_api", spec, f"UCSC Import ({genome} {loc_label})"

    if source in ("ncbi_nuccore", "ncbi_protein", "ncbi_entrez"):
        db_default = "protein" if source == "ncbi_protein" else "nuccore"
        db = str(payload.get("db") or db_default).strip().lower()
        db = "protein" if db in ("protein", "prot", "aa") else "nuccore"

        raw_ids = payload.get("ids") or payload.get("accession") or payload.get("id")
        if isinstance(raw_ids, str):
            ids = [p.strip() for p in raw_ids.replace(";", ",").split(",") if p.strip()]
        elif isinstance(raw_ids, (list, tuple)):
            ids = [str(p).strip() for p in raw_ids if str(p).strip()]
        else:
            ids = []
        if not ids:
            raise ValueError(f"NCBI {db} import requires at least one accession or UID.")

        params = {"db": db, "ids": ids}
        if payload.get("seq_start") is not None:
            params["seq_start"] = int(payload["seq_start"])
        if payload.get("seq_stop") is not None:
            params["seq_stop"] = int(payload["seq_stop"])
        if payload.get("strand") is not None and str(payload["strand"]).strip() in ("1", "2"):
            params["strand"] = str(payload["strand"]).strip()

        spec = ToolJobSpec(
            tool_id="ncbi_entrez",
            records=[],
            params=params,
        )
        label_ids = ids[0] if len(ids) == 1 else f"{ids[0]} (+{len(ids) - 1})"
        kind = "Protein" if db == "protein" else "Nucleotide"
        return "ncbi_entrez", spec, f"NCBI {kind} Import ({label_ids})"

    if source == "ncbi_gene":
        raw_gids = payload.get("gene_ids") or payload.get("ids") or payload.get("id")
        if isinstance(raw_gids, str):
            gene_ids = [p.strip() for p in raw_gids.replace(";", ",").split(",") if p.strip()]
        elif isinstance(raw_gids, (list, tuple)):
            gene_ids = [str(p).strip() for p in raw_gids if str(p).strip()]
        else:
            gene_ids = []
        if not gene_ids:
            raise ValueError("NCBI Gene import requires at least one Gene ID.")

        link_mode = str(payload.get("link_mode") or "refseq_rna").strip().lower()
        spec = ToolJobSpec(
            tool_id="ncbi_entrez",
            records=[],
            params={"db": "gene", "gene_ids": gene_ids, "link_mode": link_mode},
        )
        label_ids = f"#{gene_ids[0]}" if len(gene_ids) == 1 else f"#{gene_ids[0]} (+{len(gene_ids) - 1})"
        return "ncbi_entrez", spec, f"NCBI Gene Import ({label_ids})"

    if source == "addgene":
        plasmid_id = str(payload.get("plasmid_id") or "").strip()
        name = str(payload.get("name") or "").strip()
        genbank_url = str(payload.get("genbank_url") or "").strip()
        snapgene_url = str(payload.get("snapgene_url") or "").strip()
        genbank_text = str(payload.get("genbank_text") or "").strip()
        snapgene_b64 = str(payload.get("snapgene_b64") or "").strip()
        fasta_text = str(payload.get("fasta_text") or "").strip()
        sequences_page_url = str(payload.get("sequences_page_url") or "").strip()

        if not (plasmid_id or genbank_url or snapgene_url or genbank_text or snapgene_b64 or fasta_text):
            raise ValueError("Addgene import requires a plasmid_id or sequence download URL.")

        params = {
            "plasmid_id": plasmid_id,
            "name": name,
            "genbank_url": genbank_url,
            "snapgene_url": snapgene_url,
            "genbank_text": genbank_text,
            "snapgene_b64": snapgene_b64,
            "fasta_text": fasta_text,
            "sequences_page_url": sequences_page_url,
        }
        spec = ToolJobSpec(
            tool_id="addgene",
            records=[],
            params=params,
        )
        label = name or (f"#{plasmid_id}" if plasmid_id else "Plasmid")
        return "addgene", spec, f"Addgene Import ({label})"

    if source == "ensembl":
        ensembl_id = str(payload.get("ensembl_id") or payload.get("id") or "").strip()
        species = str(payload.get("species") or "homo_sapiens").strip()
        region = str(payload.get("region") or "").strip()
        seq_type = str(payload.get("seq_type") or "").strip().lower()
        rest_base = str(payload.get("rest_base") or "").strip()

        if not ensembl_id and not region:
            raise ValueError("Ensembl import requires an Ensembl ID or genomic region.")

        params = {
            "ensembl_id": ensembl_id,
            "species": species,
            "region": region,
            "seq_type": seq_type,
        }
        if rest_base:
            params["rest_base"] = rest_base

        spec = ToolJobSpec(
            tool_id="ensembl",
            records=[],
            params=params,
        )
        label = ensembl_id or f"{species} {region}"
        return "ensembl", spec, f"Ensembl Import ({label})"

    if source == "uniprot":
        raw_accs = payload.get("accessions") or payload.get("accession") or payload.get("ids")
        if isinstance(raw_accs, str):
            accs = [p.strip() for p in raw_accs.replace(";", ",").split(",") if p.strip()]
        elif isinstance(raw_accs, (list, tuple)):
            accs = [str(p).strip() for p in raw_accs if str(p).strip()]
        else:
            accs = []
        if not accs:
            raise ValueError("UniProt import requires at least one accession.")

        spec = ToolJobSpec(
            tool_id="uniprot",
            records=[],
            params={"accessions": accs},
        )
        label = accs[0] if len(accs) == 1 else f"{accs[0]} (+{len(accs) - 1})"
        return "uniprot", spec, f"UniProt Import ({label})"

    raise ValueError(f"Unsupported browser import source: '{source or 'unknown'}'.")
