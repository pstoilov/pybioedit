"""Command-line entry point for launching PyBioEdit with optional files."""

import argparse
import os
import sys

from .io.registry import read_sequence_file
from .io.trace_io import load_chromatogram_file
from .ui.main_window import PyBioEditSession
from .ui.trace_window import ChromatogramWindow


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="pybioedit",
        description="Cross-Platform Sequence Alignment & Sanger Chromatogram Editor",
    )
    parser.add_argument(
        "files",
        nargs="*",
        help="Optional FASTA/Clustal/GenBank/EMBL/SnapGene/FASTQ/Stockholm/NEXUS/PHYLIP or .ab1/.scf files",
    )
    args = parser.parse_args(argv)

    session = PyBioEditSession()
    opened_any_alignment = False

    for path in args.files:
        if not os.path.isfile(path):
            continue
        ext = os.path.splitext(path)[1].lower()
        if ext in (".ab1", ".abi", ".scf"):
            if not session.windows:
                session.new_window(load_demo=True)
                opened_any_alignment = True
            chrom = load_chromatogram_file(path)
            ChromatogramWindow(session.windows[-1], chrom)
        else:
            recs = read_sequence_file(path)
            if recs:
                session.new_window(records=recs, current_file=path, load_demo=False)
                opened_any_alignment = True

    if not opened_any_alignment:
        session.new_window(load_demo=True)

    session.mainloop()
    return 0


if __name__ == "__main__":
    sys.exit(main())
