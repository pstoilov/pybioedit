"""Data models for Overlap-Layout-Consensus (OLC) contig assembly."""

from __future__ import annotations

from dataclasses import dataclass, field

from .sequence import SequenceRecord


@dataclass
class ContigAssemblyConfig:
    """Parameters governing overlap detection, layout, and consensus generation."""

    min_overlap: int = 20
    min_identity: float = 0.85
    allow_reverse_complement: bool = True
    consensus_threshold: float = 0.60
    max_shift_slack: int = 4
    include_consensus_in_alignment: bool = True


@dataclass
class OverlapEdge:
    """Directed pairwise overlap between read `source_idx` and read `target_idx`."""

    source_idx: int
    target_idx: int
    target_start_offset: int
    overlap_len: int
    matches: int
    identity: float
    target_revcomp: bool = False

    @property
    def score(self) -> float:
        return self.overlap_len * self.identity


@dataclass
class AssembledContig:
    """A contig represented both as an alignment of overlapping reads and a consensus sequence."""

    contig_id: str
    read_records: list[SequenceRecord] = field(default_factory=list)
    consensus_record: SequenceRecord | None = None
    read_offsets: dict[str, int] = field(default_factory=dict)
    revcomp_reads: set[str] = field(default_factory=set)
    overlap_edges: list[OverlapEdge] = field(default_factory=list)

    @property
    def num_reads(self) -> int:
        return len(self.read_records)

    @property
    def length(self) -> int:
        if self.consensus_record is not None:
            return len(self.consensus_record.sequence_str)
        return max((len(r.sequence_str) for r in self.read_records), default=0)

    def to_alignment_records(
        self, include_consensus: bool = True
    ) -> list[SequenceRecord]:
        """Return aligned read SequenceRecords (with leading/trailing '-') plus optional consensus."""
        out: list[SequenceRecord] = list(self.read_records)
        if include_consensus and self.consensus_record is not None:
            out.append(self.consensus_record)
        return out


@dataclass
class ContigAssemblyResult:
    """Output of assembling a collection of input sequences into contigs and singletons."""

    contigs: list[AssembledContig] = field(default_factory=list)
    singleton_records: list[SequenceRecord] = field(default_factory=list)
    edges: list[OverlapEdge] = field(default_factory=list)
