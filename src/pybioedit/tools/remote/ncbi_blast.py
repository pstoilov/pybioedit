"""NCBI QBLAST REST API client (PUT submission, RID status polling, XML HSP mapping)."""

from __future__ import annotations

import re
import threading
import time
import xml.etree.ElementTree as ET
from typing import Callable
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from ...config.preferences import UserPreferences
from ...constants import ANNOTATION_COLOR_PALETTE
from ...io.alignment_io import parse_genbank
from ...models import SequenceAnnotation, SequenceRecord
from ..base import (
    BaseToolPlugin,
    ProgressCallback,
    ToolCancelledError,
    ToolJobResult,
    ToolJobSpec,
)
from ..local_blast import BlastHspDetail, parse_blast_xml_hits
from .ssl_context import urlopen_with_ssl_fallback

NCBI_QBLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
NCBI_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

HttpRequester = Callable[[str, bytes | None, float], str]


def _make_http_requester(verify_ssl: bool = True) -> HttpRequester:
    def _req(url: str, data: bytes | None, timeout: float) -> str:
        req = Request(
            url,
            data=data,
            headers={"User-Agent": "PyBioEdit/0.2 (Sequence Analysis Desktop Client)"},
        )
        return urlopen_with_ssl_fallback(req, timeout=timeout, verify_ssl=verify_ssl).decode(
            "utf-8", errors="replace"
        )

    return _req


def parse_qblast_rid_info(html_or_text: str) -> tuple[str | None, int]:
    rid_m = re.search(r"RID\s*=\s*([A-Z0-9\-]+)", html_or_text, flags=re.I)
    rtoe_m = re.search(r"RTOE\s*=\s*(\d+)", html_or_text, flags=re.I)
    rid = rid_m.group(1).strip() if rid_m else None
    rtoe = int(rtoe_m.group(1)) if rtoe_m else 10
    return rid, max(1, rtoe)


def parse_qblast_status(status_text: str) -> str:
    m = re.search(r"Status\s*=\s*(WAITING|READY|FAILED|UNKNOWN)", status_text, flags=re.I)
    return m.group(1).upper() if m else "UNKNOWN"



def filter_blast_xml_by_accessions(
    xml_text: str,
    selected_accessions: list[str] | set[str] | None,
) -> str:
    """Filter a BLAST XML document to retain only `<Hit>` elements matching `selected_accessions`.

    Matches against `<Hit_accession>`, `<Hit_id>`, or version-stripped accessions (case-insensitive).
    Returns `xml_text` unchanged if `selected_accessions` is empty or None.
    """
    if not xml_text or not selected_accessions:
        return xml_text
    wanted_raw = {str(a).strip().upper() for a in selected_accessions if str(a).strip()}
    if not wanted_raw:
        return xml_text
    wanted_base = {a.split(".")[0] for a in wanted_raw}

    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return xml_text

    for iter_hits in root.findall(".//Iteration_hits"):
        for hit in list(iter_hits.findall("./Hit")):
            hit_acc = (hit.findtext("Hit_accession") or "").strip().upper()
            hit_id = (hit.findtext("Hit_id") or "").strip().upper()
            hit_base = hit_acc.split(".")[0] if hit_acc else ""
            tokens = {hit_acc, hit_base, hit_id}
            # Also check pipe-delimited tokens in Hit_id (e.g. gi|123|ref|NM_000546.6|)
            for part in hit_id.split("|"):
                p = part.strip()
                if p:
                    tokens.add(p)
                    tokens.add(p.split(".")[0])
            if not (tokens & wanted_raw or tokens & wanted_base):
                iter_hits.remove(hit)

    return ET.tostring(root, encoding="unicode")


class NcbiBlastOnlineTool(BaseToolPlugin):
    """Remote NCBI QBLAST REST client submitting queries and polling RID until XML hits return."""

    tool_id = "ncbi_blast"
    display_name = "NCBI Online BLAST"
    is_remote = True

    def __init__(self, requester: HttpRequester | None = None):
        self._custom_requester: HttpRequester | None = requester

    def run(
        self,
        spec: ToolJobSpec,
        prefs: UserPreferences | None = None,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        existing_rid = str(spec.params.get("rid") or "").strip()

        program = str(spec.params.get("program") or "blastn").strip().lower()
        if program not in ("blastn", "blastp", "blastx", "tblastn", "tblastx"):
            program = "blastn"

        default_db = "nr" if program in ("blastp", "blastx") else "nt"
        database = str(spec.params.get("database") or default_db).strip()
        default_evalue = 1000.0 if existing_rid else 1e-3
        evalue = float(spec.params.get("evalue", default_evalue))
        min_id = float(spec.params.get("min_identity", 0.0))
        hitlist_size = int(spec.params.get("max_target_seqs", 50 if existing_rid else 20))
        poll_interval = float(spec.params.get("poll_interval_sec", 4.0))
        max_wait_sec = float(spec.params.get("max_wait_sec", 300.0))
        base_url = str(spec.params.get("endpoint_url") or NCBI_QBLAST_URL)

        verify_ssl = bool(spec.params.get("verify_ssl", prefs.verify_ssl if prefs is not None else True))
        requester = self._custom_requester or _make_http_requester(verify_ssl=verify_ssl)

        if existing_rid:
            rid = existing_rid
            if progress_cb is not None:
                progress_cb(f"Fetching NCBI QBLAST results for RID={rid}...")
        else:
            if not spec.records:
                raise ValueError("No sequence selected for NCBI Online BLAST.")

            idx = max(0, min(len(spec.records) - 1, spec.target_record_index))
            rec: SequenceRecord = spec.records[idx]
            clean_seq = rec.ungapped_sequence_str
            if not clean_seq:
                raise ValueError("Selected query sequence is empty.")

            query_fasta = f">{rec.name}\n{clean_seq}\n"
            put_fields: dict[str, str] = {
                "CMD": "Put",
                "PROGRAM": program,
                "DATABASE": database,
                "QUERY": query_fasta,
                "EXPECT": str(evalue),
                "HITLIST_SIZE": str(hitlist_size),
                "FORMAT_TYPE": "XML",
            }
            if prefs is not None:
                if prefs.ncbi_email:
                    put_fields["EMAIL"] = prefs.ncbi_email
                if prefs.ncbi_api_key:
                    put_fields["API_KEY"] = prefs.ncbi_api_key

            if progress_cb is not None:
                progress_cb(f"Submitting {rec.name} to NCBI QBLAST ({program} / {database})...")

            put_body = urlencode(put_fields).encode("utf-8")
            put_resp = requester(base_url, put_body, 30.0)
            rid, rtoe = parse_qblast_rid_info(put_resp)
            if not rid:
                raise RuntimeError("NCBI QBLAST did not return a valid Request ID (RID).")

            if progress_cb is not None:
                progress_cb(f"NCBI QBLAST RID={rid} queued (estimated wait {rtoe}s)...")

            initial_wait = min(rtoe, poll_interval)
            waited = 0.0
            while waited < initial_wait:
                if cancel_event is not None and cancel_event.is_set():
                    raise ToolCancelledError("NCBI Online BLAST cancelled.")
                step = min(0.2, initial_wait - waited)
                time.sleep(step)
                waited += step

        start_poll = time.monotonic()
        while True:
            if cancel_event is not None and cancel_event.is_set():
                raise ToolCancelledError("NCBI Online BLAST cancelled.")
            if (time.monotonic() - start_poll) > max_wait_sec:
                raise TimeoutError(f"NCBI QBLAST RID={rid} timed out after {max_wait_sec:.0f}s.")

            status_qs = urlencode({"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid})
            status_resp = requester(f"{base_url}?{status_qs}", None, 30.0)
            status = parse_qblast_status(status_resp)

            if status == "READY":
                break
            if status in ("FAILED", "UNKNOWN"):
                raise RuntimeError(f"NCBI QBLAST job RID={rid} reported status: {status}.")

            if progress_cb is not None:
                progress_cb(f"Polling NCBI QBLAST RID={rid} (Status={status})...")

            sleep_acc = 0.0
            while sleep_acc < poll_interval:
                if cancel_event is not None and cancel_event.is_set():
                    raise ToolCancelledError("NCBI Online BLAST cancelled.")
                dt = min(0.2, poll_interval - sleep_acc)
                time.sleep(dt)
                sleep_acc += dt

        if progress_cb is not None:
            progress_cb(f"Downloading XML alignments for RID={rid}...")

        xml_qs = urlencode(
            {
                "CMD": "Get",
                "FORMAT_OBJECT": "Alignment",
                "FORMAT_TYPE": "XML",
                "ALIGNMENTS": str(hitlist_size),
                "DESCRIPTIONS": str(hitlist_size),
                "RID": rid,
            }
        )
        xml_resp = ""
        for _attempt in range(3):
            xml_resp = requester(f"{base_url}?{xml_qs}", None, 60.0)
            if "<BlastOutput" in xml_resp:
                break
            if cancel_event is not None and cancel_event.is_set():
                raise ToolCancelledError("NCBI Online BLAST cancelled.")
            time.sleep(min(2.0, poll_interval))

        if "<BlastOutput" not in xml_resp:
            if re.search(r"ThereAreHits\s*=\s*no", status_resp, flags=re.I):
                ann_map, rows = {}, []
            else:
                raise RuntimeError(
                    f"NCBI QBLAST RID={rid} did not return BLAST XML output. "
                    "Try again or switch database (e.g. core_nt / nt)."
                )
        else:
            sel_accs = spec.params.get("selected_accessions")
            if sel_accs:
                xml_resp = filter_blast_xml_by_accessions(xml_resp, sel_accs)
            ann_map, rows = parse_blast_xml_hits(
                xml_resp, max_evalue=evalue, min_identity_pct=min_id
            )
        total_hits = sum(len(v) for v in ann_map.values())
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=f"NCBI BLAST (RID={rid}) returned {total_hits} HSP hit(s).",
            added_annotations=ann_map,
            columns=[
                "Query",
                "Subject",
                "Subj Len",
                "Query Span",
                "Strand",
                "Identity",
                "Align Len",
                "E-value",
                "Bit Score",
                "Description",
            ],
            tabular_rows=rows,
            raw_stdout=xml_resp,
        )


def build_blast_hit_subject_annotation(
    hsp: BlastHspDetail,
    color_idx: int = 0,
) -> SequenceAnnotation:
    """Create a SequenceAnnotation marking the BLAST hit span on the retrieved subject sequence."""
    s_1 = max(1, hsp.subject_start)
    e_1 = max(s_1, hsp.subject_end)
    color = ANNOTATION_COLOR_PALETTE[color_idx % len(ANNOTATION_COLOR_PALETTE)]
    label_txt = f"BLAST:{hsp.query_name}"[:12]
    note_txt = (
        f"Query: {hsp.query_name} ({hsp.query_start}..{hsp.query_end}) | "
        f"Identity: {hsp.pct_identity:.1f}% ({hsp.identity}/{hsp.align_len}) | "
        f"E-value: {hsp.evalue:.2e} | Bit-score: {hsp.bit_score:.1f}"
    )
    return SequenceAnnotation(
        label=label_txt,
        name=f"BLAST Hit ({hsp.query_name})",
        start=s_1,
        end=e_1,
        category="BLAST Hit",
        color=color,
        notes=note_txt,
        strand=hsp.strand,
        segments=[(s_1, e_1)],
    )


def _efetch_db_and_rettype(program: str) -> tuple[str, str]:
    prog = (program or "blastn").strip().lower()
    if prog in ("blastp", "blastx"):
        return "protein", "gp"
    return "nuccore", "gbwithparts"


MAX_FULL_SUBJECT_FETCH_LEN = 250_000
DEFAULT_SUBJECT_FLANK_BP = 5_000


def fetch_ncbi_subject_record(
    hsp: BlastHspDetail,
    program: str = "blastn",
    prefs: UserPreferences | None = None,
    requester: HttpRequester | None = None,
    extra_hsps: list[BlastHspDetail] | None = None,
    max_full_len: int = MAX_FULL_SUBJECT_FETCH_LEN,
    flank_bp: int = DEFAULT_SUBJECT_FLANK_BP,
) -> SequenceRecord:
    """Retrieve an annotated subject sequence from NCBI EFetch and annotate BLAST hit span(s).

    For very large genomic subjects (`hit_len > max_full_len`), automatically fetches a
    flanked subregion (`seq_start`..`seq_stop`) around the HSP span(s) so PyBioEdit does
    not hang downloading multi-megabase chromosome GenBank files.
    """
    accession = (hsp.hit_accession or hsp.hit_id or "").strip()
    if not accession:
        raise ValueError("Selected BLAST hit does not have a valid subject accession.")

    all_hsps = [hsp] + list(extra_hsps or [])
    db, rettype = _efetch_db_and_rettype(program)
    params: dict[str, str] = {
        "db": db,
        "id": accession,
        "rettype": rettype,
        "retmode": "text",
    }

    region_offset = 0
    hit_len = max((int(getattr(item, "hit_len", 0) or 0) for item in all_hsps), default=0)
    if db == "nuccore" and hit_len > max_full_len:
        min_s = min(item.subject_start for item in all_hsps)
        max_e = max(item.subject_end for item in all_hsps)
        seq_start = max(1, min_s - max(0, int(flank_bp)))
        seq_stop = min(hit_len, max_e + max(0, int(flank_bp)))
        params["seq_start"] = str(seq_start)
        params["seq_stop"] = str(seq_stop)
        region_offset = seq_start - 1

    if prefs is not None:
        if prefs.ncbi_email:
            params["email"] = prefs.ncbi_email
        if prefs.ncbi_api_key:
            params["api_key"] = prefs.ncbi_api_key

    verify_ssl = prefs.verify_ssl if prefs is not None else True
    req_fn = requester or _make_http_requester(verify_ssl=verify_ssl)
    url = f"{NCBI_EFETCH_URL}?{urlencode(params)}"
    gb_text = req_fn(url, None, 30.0)

    records = parse_genbank(gb_text)
    if not records:
        raise RuntimeError(
            f"NCBI EFetch returned no parseable GenBank/GenPept record for accession '{accession}'."
        )

    rec = records[0]
    for idx, item in enumerate(all_hsps):
        ann = build_blast_hit_subject_annotation(item, color_idx=idx)
        if region_offset > 0:
            ann.start = max(1, ann.start - region_offset)
            ann.end = max(ann.start, ann.end - region_offset)
        rec.annotations.append(ann)
    return rec


def fetch_ncbi_subject_records(
    hsps: list[BlastHspDetail],
    program: str = "blastn",
    prefs: UserPreferences | None = None,
    requester: HttpRequester | None = None,
    progress_cb: ProgressCallback | None = None,
    cancel_event: threading.Event | None = None,
) -> list[SequenceRecord]:
    """Batch-retrieve annotated subject sequences for one or more selected BLAST hits.

    Multiple HSPs targeting the same accession are grouped so the subject record is fetched
    once and receives all corresponding BLAST hit position annotations.
    """
    if not hsps:
        return []

    grouped: dict[str, list[BlastHspDetail]] = {}
    order: list[str] = []
    for hsp in hsps:
        acc = (hsp.hit_accession or hsp.hit_id or "").strip()
        if not acc:
            continue
        if acc not in grouped:
            grouped[acc] = []
            order.append(acc)
        grouped[acc].append(hsp)

    fetched: list[SequenceRecord] = []
    total = len(order)
    for i, acc in enumerate(order, start=1):
        if cancel_event is not None and cancel_event.is_set():
            raise ToolCancelledError("NCBI subject retrieval cancelled.")
        if progress_cb is not None:
            progress_cb(f"Retrieving annotated subject {i}/{total}: {acc}...")
        group_hsps = grouped[acc]
        rec = fetch_ncbi_subject_record(
            group_hsps[0],
            program=program,
            prefs=prefs,
            requester=requester,
            extra_hsps=group_hsps[1:],
        )
        fetched.append(rec)
    return fetched
