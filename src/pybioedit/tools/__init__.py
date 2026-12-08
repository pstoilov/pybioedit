"""Unified third-party local CLI and remote web API tool plugins."""

from .aligners import (
    MafftOptions,
    MultipleAlignerTool,
    MuscleOptions,
    find_aligner_executable,
    get_external_bin_dir,
    run_cli_aligner,
)
from .contig_assembler import (
    assemble_contigs,
    build_consensus_from_aligned_records,
    compute_pairwise_overlaps,
    find_best_overlap,
)
from .base import (
    BaseLocalTool,
    BaseToolPlugin,
    ProgressCallback,
    ToolCancelledError,
    ToolJobResult,
    ToolJobSpec,
    run_cancellable_subprocess,
)
from .local_blast import BlastHspDetail, LocalBlastTool, format_blast_hsp_alignment, parse_blast_xml_hits, parse_blast_xml_hsp_details
from .plannotate_tool import PlannotateTool
from .primer3_config import Primer3Config, build_boulder_io
from .primer3_tool import HAS_PRIMER3_PY, Primer3Tool, extract_primers_from_primer3_dict
from .registry import ToolRegistry, find_tool_executable
from .vienna_rna import (
    RNAPLOT_LAYOUTS,
    RnaBasePair,
    RnaFoldOptions,
    RnaFoldOutput,
    RnaStem,
    ViennaRnaTool,
    detect_viennarna_installation,
    extract_stems_from_pairs,
    find_viennarna_executable,
    get_viennarna_version,
    parse_dot_bracket_pairs,
    parse_rnafold_stdout,
    plot_rna_structure,
    run_rnaplot_svg,
    stems_to_annotations,
)
from .remote import (
    AddgeneImportTool,
    EnsemblImportTool,
    UniProtImportTool,
    NcbiBlastOnlineTool,
    NcbiEntrezTool,
    UcscGenomeBrowserTool,
    UcscTrackInfo,
    fetch_ucsc_genome_tracks,
    parse_ucsc_region,
    parse_ucsc_tracks_payload,
    build_blast_hit_subject_annotation,
    fetch_ncbi_subject_record,
    fetch_ncbi_subject_records,
    parse_qblast_rid_info,
    parse_qblast_status,
    parse_ucsc_track_items,
)


def create_default_tool_registry() -> ToolRegistry:
    """Instantiate a ToolRegistry populated with built-in local CLI and remote API plugins."""
    reg = ToolRegistry()
    reg.register(MultipleAlignerTool("mafft", "MAFFT", ("mafft", "mafft.bat", "mafft.exe")))
    reg.register(MultipleAlignerTool("muscle", "MUSCLE", ("muscle", "muscle.exe")))
    reg.register(
        MultipleAlignerTool(
            "clustalo",
            "Clustal Omega",
            ("clustalo", "clustalo.exe", "clustal-omega", "clustal-omega.exe"),
        )
    )
    reg.register(LocalBlastTool())
    reg.register(Primer3Tool())
    reg.register(PlannotateTool())
    reg.register(ViennaRnaTool())
    reg.register(NcbiBlastOnlineTool())
    reg.register(UcscGenomeBrowserTool())
    reg.register(NcbiEntrezTool())
    reg.register(AddgeneImportTool())
    reg.register(EnsemblImportTool())
    reg.register(UniProtImportTool())
    return reg


__all__ = [
    "BaseLocalTool",
    "assemble_contigs",
    "build_consensus_from_aligned_records",
    "compute_pairwise_overlaps",
    "find_best_overlap",
    "BaseToolPlugin",
    "HAS_PRIMER3_PY",
    "BlastHspDetail",
    "format_blast_hsp_alignment",
    "LocalBlastTool",
    "build_blast_hit_subject_annotation",
    "fetch_ncbi_subject_record",
    "fetch_ncbi_subject_records",
    "parse_blast_xml_hsp_details",
    "MafftOptions",
    "MultipleAlignerTool",
    "MuscleOptions",
    "AddgeneImportTool",
    "EnsemblImportTool",
    "UniProtImportTool",
    "NcbiBlastOnlineTool",
    "NcbiEntrezTool",
    "PlannotateTool",
    "RNAPLOT_LAYOUTS",
    "RnaBasePair",
    "RnaFoldOptions",
    "RnaFoldOutput",
    "RnaStem",
    "ViennaRnaTool",
    "detect_viennarna_installation",
    "extract_stems_from_pairs",
    "find_viennarna_executable",
    "get_viennarna_version",
    "parse_dot_bracket_pairs",
    "parse_rnafold_stdout",
    "plot_rna_structure",
    "run_rnaplot_svg",
    "stems_to_annotations",
    "Primer3Config",
    "Primer3DesignStats",
    "PrimerOligoStats",
    "PrimerSetStats",
    "default_primer_name",
    "extract_primer3_stats",
    "Primer3Tool",
    "ProgressCallback",
    "ToolCancelledError",
    "ToolJobResult",
    "ToolJobSpec",
    "ToolRegistry",
    "UcscGenomeBrowserTool",
    "UcscTrackInfo",
    "fetch_ucsc_genome_tracks",
    "parse_ucsc_region",
    "parse_ucsc_tracks_payload",
    "build_boulder_io",
    "create_default_tool_registry",
    "extract_primers_from_primer3_dict",
    "find_aligner_executable",
    "find_tool_executable",
    "get_external_bin_dir",
    "parse_blast_xml_hits",
    "parse_qblast_rid_info",
    "parse_qblast_status",
    "parse_ucsc_track_items",
    "run_cancellable_subprocess",
    "run_cli_aligner",
]
