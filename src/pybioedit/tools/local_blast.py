"""Local NCBI BLAST+ wrapper (makeblastdb + blastn/blastp/blastx) mapping hits to annotations."""

from __future__ import annotations

from dataclasses import dataclass

import os
from pathlib import Path
import threading
import xml.etree.ElementTree as ET

from ..constants import ANNOTATION_COLOR_PALETTE
from ..io.alignment_io import format_fasta
from ..models import SequenceAnnotation, SequenceRecord
from .base import (
    BaseLocalTool,
    ProgressCallback,
    ToolJobResult,
    ToolJobSpec,
    run_cancellable_subprocess,
)
from .registry import find_tool_executable



@dataclass
class BlastHspDetail:
    """Detailed pairwise HSP alignment and coordinate record parsed from BLAST XML."""

    query_name: str
    hit_id: str
    hit_accession: str
    hit_def: str
    q_from: int
    q_to: int
    h_from: int
    h_to: int
    strand: str
    identity: int
    align_len: int
    pct_identity: float
    evalue: float
    bit_score: float
    qseq: str = ""
    midline: str = ""
    hseq: str = ""
    hit_len: int = 0

    @property
    def subject_start(self) -> int:
        return min(self.h_from, self.h_to)

    @property
    def subject_end(self) -> int:
        return max(self.h_from, self.h_to)

    @property
    def query_start(self) -> int:
        return min(self.q_from, self.q_to)

    @property
    def query_end(self) -> int:
        return max(self.q_from, self.q_to)


def parse_blast_xml_hsp_details(
    xml_text: str,
    max_evalue: float = 1e-3,
    min_identity_pct: float = 0.0,
) -> list[BlastHspDetail]:
    """Parse BLAST XML output into ordered BlastHspDetail objects matching parse_blast_xml_hits rows."""
    details: list[BlastHspDetail] = []
    if not xml_text or not xml_text.strip():
        return details

    root = ET.fromstring(xml_text)
    for iteration in root.findall(".//Iteration"):
        query_def = (iteration.findtext("Iteration_query-def") or "Query").strip()
        query_name = query_def.split()[0] if query_def else "Query"

        for hit in iteration.findall("./Iteration_hits/Hit"):
            hit_id = (hit.findtext("Hit_id") or "").strip()
            hit_def = (hit.findtext("Hit_def") or hit_id or "Hit").strip()
            hit_acc = (hit.findtext("Hit_accession") or hit_id or "Hit").strip()
            try:
                hit_len = int(hit.findtext("Hit_len") or "0")
            except ValueError:
                hit_len = 0

            for hsp in hit.findall("./Hit_hsps/Hsp"):
                try:
                    evalue = float(hsp.findtext("Hsp_evalue") or "1.0")
                    bit_score = float(hsp.findtext("Hsp_bit-score") or "0.0")
                    q_from = int(hsp.findtext("Hsp_query-from") or "0")
                    q_to = int(hsp.findtext("Hsp_query-to") or "0")
                    h_from = int(hsp.findtext("Hsp_hit-from") or "0")
                    h_to = int(hsp.findtext("Hsp_hit-to") or "0")
                    identity = int(hsp.findtext("Hsp_identity") or "0")
                    align_len = max(1, int(hsp.findtext("Hsp_align-len") or "1"))
                    q_frame = int(hsp.findtext("Hsp_query-frame") or "1")
                    h_frame = int(hsp.findtext("Hsp_hit-frame") or "1")
                except ValueError:
                    continue

                pct_id = (identity / float(align_len)) * 100.0
                if evalue > max_evalue or pct_id < min_identity_pct:
                    continue

                s_1 = min(q_from, q_to)
                e_1 = max(q_from, q_to)
                if s_1 < 1 or e_1 < s_1:
                    continue

                strand = "-" if (q_from > q_to or q_frame < 0 or h_from > h_to or h_frame < 0) else "+"
                qseq = (hsp.findtext("Hsp_qseq") or "").strip()
                midline = hsp.findtext("Hsp_midline") or ""
                hseq = (hsp.findtext("Hsp_hseq") or "").strip()

                details.append(
                    BlastHspDetail(
                        query_name=query_name,
                        hit_id=hit_id,
                        hit_accession=hit_acc,
                        hit_def=hit_def,
                        q_from=q_from,
                        q_to=q_to,
                        h_from=h_from,
                        h_to=h_to,
                        strand=strand,
                        identity=identity,
                        align_len=align_len,
                        pct_identity=pct_id,
                        evalue=evalue,
                        bit_score=bit_score,
                        qseq=qseq,
                        midline=midline,
                        hseq=hseq,
                        hit_len=hit_len,
                    )
                )

    return details


def parse_blast_xml_hits(
    xml_text: str,
    max_evalue: float = 1e-3,
    min_identity_pct: float = 0.0,
) -> tuple[dict[str, list[SequenceAnnotation]], list[tuple]]:
    annotations_by_query: dict[str, list[SequenceAnnotation]] = {}
    rows: list[tuple] = []

    if not xml_text or not xml_text.strip():
        return annotations_by_query, rows

    root = ET.fromstring(xml_text)
    color_idx = 0

    for iteration in root.findall(".//Iteration"):
        query_def = (iteration.findtext("Iteration_query-def") or "Query").strip()
        query_name = query_def.split()[0] if query_def else "Query"
        ann_list = annotations_by_query.setdefault(query_name, [])

        for hit in iteration.findall("./Iteration_hits/Hit"):
            hit_id = (hit.findtext("Hit_id") or "").strip()
            hit_def = (hit.findtext("Hit_def") or hit_id or "Hit").strip()
            hit_acc = (hit.findtext("Hit_accession") or hit_id or "Hit").strip()
            try:
                hit_len = int(hit.findtext("Hit_len") or "0")
            except ValueError:
                hit_len = 0
            short_title = hit_def.split()[0] if hit_def else hit_acc

            for hsp in hit.findall("./Hit_hsps/Hsp"):
                try:
                    evalue = float(hsp.findtext("Hsp_evalue") or "1.0")
                    bit_score = float(hsp.findtext("Hsp_bit-score") or "0.0")
                    q_from = int(hsp.findtext("Hsp_query-from") or "0")
                    q_to = int(hsp.findtext("Hsp_query-to") or "0")
                    h_from = int(hsp.findtext("Hsp_hit-from") or "0")
                    h_to = int(hsp.findtext("Hsp_hit-to") or "0")
                    identity = int(hsp.findtext("Hsp_identity") or "0")
                    align_len = max(1, int(hsp.findtext("Hsp_align-len") or "1"))
                    q_frame = int(hsp.findtext("Hsp_query-frame") or "1")
                except ValueError:
                    continue

                pct_id = (identity / float(align_len)) * 100.0
                if evalue > max_evalue or pct_id < min_identity_pct:
                    continue

                s_1 = min(q_from, q_to)
                e_1 = max(q_from, q_to)
                if s_1 < 1 or e_1 < s_1:
                    continue

                strand = "-" if (q_from > q_to or q_frame < 0) else "+"
                color = ANNOTATION_COLOR_PALETTE[color_idx % len(ANNOTATION_COLOR_PALETTE)]
                color_idx += 1

                note_txt = (
                    f"Subject: {hit_def} ({h_from}..{h_to}) | "
                    f"Identity: {pct_id:.1f}% ({identity}/{align_len}) | "
                    f"E-value: {evalue:.2e} | Bit-score: {bit_score:.1f}"
                )
                ann_list.append(
                    SequenceAnnotation(
                        label=short_title[:12],
                        name=short_title,
                        start=s_1,
                        end=e_1,
                        category="BLAST Hit",
                        color=color,
                        notes=note_txt,
                        strand=strand,
                        segments=[(s_1, e_1)],
                    )
                )
                rows.append(
                    (
                        query_name,
                        short_title,
                        hit_len if hit_len > 0 else "-",
                        f"{s_1}..{e_1}",
                        strand,
                        f"{pct_id:.1f}%",
                        align_len,
                        f"{evalue:.2e}",
                        f"{bit_score:.1f}",
                        hit_def[:80],
                    )
                )

    return annotations_by_query, rows


class LocalBlastTool(BaseLocalTool):
    """Local BLAST+ plugin supporting both pre-built BLAST databases and peer-sequence queries."""

    tool_id = "blastn"
    display_name = "Local BLAST+"
    binary_names = ("blastn", "blastn.exe")

    def execute_in_workdir(
        self,
        spec: ToolJobSpec,
        executable: str,
        workdir: Path,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        if not spec.records:
            raise ValueError("At least one query sequence is required for BLAST.")

        program = str(spec.params.get("program") or "blastn").strip().lower()
        if program not in ("blastn", "blastp", "blastx", "tblastn", "tblastx"):
            program = "blastn"

        blast_exe = executable
        if program != "blastn" and not spec.params.get("executable_override"):
            alt = find_tool_executable(program)
            if alt:
                blast_exe = alt
            else:
                sibling = Path(executable).with_name(
                    f"{program}.exe" if os.name == "nt" else program
                )
                if sibling.is_file():
                    blast_exe = str(sibling)

        exe_dir = os.path.dirname(str(Path(blast_exe).resolve())) or None
        evalue = float(spec.params.get("evalue", 1e-3))
        min_id = float(spec.params.get("min_identity", 0.0))
        max_hits = int(spec.params.get("max_target_seqs", 25))
        db_path = str(spec.params.get("db_path") or "").strip()

        q_idx = max(0, min(len(spec.records) - 1, spec.target_record_index))
        query_recs = (
            [spec.records[q_idx]]
            if spec.params.get("query_selected_only", True)
            else list(spec.records)
        )
        ungapped_queries = [
            SequenceRecord.from_str(r.name, r.ungapped_sequence_str, r.description)
            for r in query_recs
            if r.ungapped_length > 0
        ]
        if not ungapped_queries:
            raise ValueError("Selected query sequence is empty.")

        query_fa = workdir / "query.fasta"
        query_fa.write_text(format_fasta(ungapped_queries), encoding="utf-8")
        out_xml = workdir / "blast_out.xml"

        if not db_path:
            subject_recs = [
                r for idx, r in enumerate(spec.records)
                if idx != q_idx and r.ungapped_length > 0
            ]
            if not subject_recs:
                subject_recs = [r for r in spec.records if r.ungapped_length > 0]
            if not subject_recs:
                raise ValueError("No subject sequences or external BLAST database provided.")

            subj_fa = workdir / "subject.fasta"
            subj_fa.write_text(
                format_fasta(
                    [
                        SequenceRecord.from_str(r.name, r.ungapped_sequence_str, r.description)
                        for r in subject_recs
                    ]
                ),
                encoding="utf-8",
            )
            db_prefix = workdir / "local_db"
            dbtype = "prot" if program in ("blastp", "blastx") else "nucl"

            mkdb_exe = str(spec.params.get("makeblastdb_override") or "").strip()
            if not mkdb_exe:
                mkdb_exe = find_tool_executable("makeblastdb") or ""
            if not mkdb_exe:
                sib_mkdb = Path(blast_exe).with_name(
                    "makeblastdb.exe" if os.name == "nt" else "makeblastdb"
                )
                if sib_mkdb.is_file():
                    mkdb_exe = str(sib_mkdb)
            if not mkdb_exe:
                raise FileNotFoundError(
                    "makeblastdb executable not found. Provide an existing BLAST database path "
                    "or configure makeblastdb in Preferences."
                )

            if progress_cb is not None:
                progress_cb("Building temporary BLAST database...")
            rc_db, out_db, err_db = run_cancellable_subprocess(
                [
                    mkdb_exe,
                    "-in",
                    str(subj_fa),
                    "-dbtype",
                    dbtype,
                    "-out",
                    str(db_prefix),
                ],
                cwd=exe_dir,
                cancel_event=cancel_event,
            )
            if rc_db != 0:
                detail = (err_db or out_db or "").strip()
                raise RuntimeError(f"makeblastdb failed (exit code {rc_db}).\n{detail}".strip())
            db_path = str(db_prefix)

        if progress_cb is not None:
            progress_cb(f"Running {program}...")

        cmd = [
            blast_exe,
            "-query",
            str(query_fa),
            "-db",
            db_path,
            "-out",
            str(out_xml),
            "-outfmt",
            "5",
            "-evalue",
            str(evalue),
            "-max_target_seqs",
            str(max_hits),
        ]
        rc, out, err = run_cancellable_subprocess(cmd, cwd=exe_dir, cancel_event=cancel_event)
        if rc != 0:
            detail = (err or out or "").strip()
            raise RuntimeError(f"{program} failed (exit code {rc}).\n{detail}".strip())

        xml_text = out_xml.read_text(encoding="utf-8", errors="replace") if out_xml.is_file() else out
        ann_map, rows = parse_blast_xml_hits(
            xml_text, max_evalue=evalue, min_identity_pct=min_id
        )
        total_hits = sum(len(v) for v in ann_map.values())
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=f"{program} completed: {total_hits} HSP hit(s) mapped.",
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
            raw_stdout=out,
            raw_stderr=err,
        )


def format_blast_hsp_alignment(hsp: BlastHspDetail, width: int = 60) -> str:
    """Format a BLAST HSP pairwise alignment into wrapped Query/Midline/Subject blocks."""
    qseq = hsp.qseq or ""
    hseq = hsp.hseq or ""
    mid = hsp.midline or ""
    total_len = max(len(qseq), len(hseq), len(mid))
    if total_len == 0:
        return "(No pairwise alignment sequence data available in BLAST XML.)"

    qseq = qseq.ljust(total_len)
    hseq = hseq.ljust(total_len)
    mid = mid.ljust(total_len)

    q_step = -1 if hsp.q_from > hsp.q_to else 1
    h_step = -1 if hsp.h_from > hsp.h_to else 1
    q_cur = hsp.q_from
    h_cur = hsp.h_from

    block_w = max(20, int(width))
    lines: list[str] = []
    for offset in range(0, total_len, block_w):
        q_chunk = qseq[offset : offset + block_w]
        m_chunk = mid[offset : offset + block_w]
        h_chunk = hseq[offset : offset + block_w]

        q_non_gap = sum(1 for ch in q_chunk if ch not in ("-", " "))
        h_non_gap = sum(1 for ch in h_chunk if ch not in ("-", " "))

        q_start = q_cur
        q_end = q_cur + q_step * max(0, q_non_gap - 1) if q_non_gap > 0 else q_cur
        h_start = h_cur
        h_end = h_cur + h_step * max(0, h_non_gap - 1) if h_non_gap > 0 else h_cur

        lines.append(f"Query  {q_start:>7d}  {q_chunk}  {q_end}")
        lines.append(f"       {'':>7s}  {m_chunk}")
        lines.append(f"Sbjct  {h_start:>7d}  {h_chunk}  {h_end}")
        lines.append("")

        if q_non_gap > 0:
            q_cur = q_end + q_step
        if h_non_gap > 0:
            h_cur = h_end + h_step

    return "\n".join(lines).rstrip() + "\n"
