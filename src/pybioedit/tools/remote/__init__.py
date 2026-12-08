"""Remote web API tool clients (NCBI QBLAST, Entrez, UCSC, Addgene, Ensembl & UniProt)."""

from .ncbi_blast import (
    NCBI_EFETCH_URL,
    NCBI_QBLAST_URL,
    NcbiBlastOnlineTool,
    build_blast_hit_subject_annotation,
    fetch_ncbi_subject_record,
    fetch_ncbi_subject_records,
    parse_qblast_rid_info,
    parse_qblast_status,
)
from .addgene import ADDGENE_BASE_URL, AddgeneImportTool, extract_addgene_sequence_links
from .ensembl import ENSEMBL_GRCH37_REST_BASE, ENSEMBL_REST_BASE, EnsemblImportTool, parse_ensembl_region
from .http_client import (
    DEFAULT_USER_AGENT,
    make_bytes_requester,
    make_json_requester,
    make_text_requester,
    normalize_id_list,
)
from .ncbi_entrez import NcbiEntrezTool, normalize_entrez_ids
from .uniprot import UNIPROT_REST_BASE, UniProtImportTool, normalize_uniprot_accessions, parse_uniprot_entry_json
from .ssl_context import build_ssl_context, urlopen_with_ssl_fallback
from .ucsc_api import (
    UCSC_API_BASE,
    UcscGenomeBrowserTool,
    UcscTrackInfo,
    fetch_ucsc_genome_tracks,
    parse_ucsc_region,
    parse_ucsc_track_items,
    parse_ucsc_tracks_payload,
)

__all__ = [
    "ADDGENE_BASE_URL",
    "AddgeneImportTool",
    "extract_addgene_sequence_links",
    "DEFAULT_USER_AGENT",
    "ENSEMBL_GRCH37_REST_BASE",
    "make_bytes_requester",
    "make_json_requester",
    "make_text_requester",
    "normalize_id_list",
    "ENSEMBL_REST_BASE",
    "EnsemblImportTool",
    "parse_ensembl_region",
    "NCBI_EFETCH_URL",
    "UNIPROT_REST_BASE",
    "UniProtImportTool",
    "normalize_uniprot_accessions",
    "parse_uniprot_entry_json",
    "NcbiEntrezTool",
    "normalize_entrez_ids",
    "NCBI_QBLAST_URL",
    "build_blast_hit_subject_annotation",
    "fetch_ncbi_subject_record",
    "fetch_ncbi_subject_records",
    "NcbiBlastOnlineTool",
    "UCSC_API_BASE",
    "UcscGenomeBrowserTool",
    "UcscTrackInfo",
    "fetch_ucsc_genome_tracks",
    "parse_ucsc_region",
    "parse_ucsc_tracks_payload",
    "build_ssl_context",
    "parse_qblast_rid_info",
    "parse_qblast_status",
    "parse_ucsc_track_items",
    "urlopen_with_ssl_fallback",
]
