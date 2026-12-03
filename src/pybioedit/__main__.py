"""Command-line entry point for launching PyBioEdit with optional files and UI backend."""

from __future__ import annotations

import argparse
import os
import sys


def _launch_tk(files: list[str]) -> int:
    from pybioedit.io.registry import read_sequence_file
    from pybioedit.io.trace_io import load_chromatogram_file
    from pybioedit.ui.main_window import PyBioEditSession
    from pybioedit.ui.trace_window import ChromatogramWindow

    session = PyBioEditSession()
    opened_any_alignment = False

    for path in files:
        if not os.path.isfile(path):
            continue
        ext = os.path.splitext(path)[1].lower()
        if ext in (".ab1", ".abi", ".scf"):
            if not session.windows:
                session.new_window(load_demo=False)
                opened_any_alignment = True
            chrom = load_chromatogram_file(path)
            ChromatogramWindow(session.windows[-1], chrom)
        else:
            recs = read_sequence_file(path)
            if recs:
                session.new_window(records=recs, current_file=path, load_demo=False)
                opened_any_alignment = True

    if not opened_any_alignment:
        session.new_window(load_demo=False)

    session.mainloop()
    return 0


def _launch_qt(files: list[str]) -> int:
    try:
        from pybioedit.ui_qt.main_window import launch_qt_app
    except ImportError as exc:
        print(
            "PySide6 backend requires PySide6 (and optionally qtawesome). "
            'Install with: pip install -e ".[qt]"\n'
            f"Import error: {exc}",
            file=sys.stderr,
        )
        return 1
    return launch_qt_app(files)


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pybioedit",
        description="Cross-Platform Sequence Alignment & Sanger Chromatogram Editor",
    )
    parser.add_argument(
        "--backend",
        choices=("tk", "qt"),
        default=os.environ.get("PYBIOEDIT_BACKEND", "qt").strip().lower() or "qt",
        help="UI toolkit backend to launch (default: qt; use 'tk' for legacy Tkinter).",
    )
    parser.add_argument(
        "files",
        nargs="*",
        help="Optional FASTA/Clustal/GenBank/EMBL/SnapGene/FASTQ/Stockholm/NEXUS/PHYLIP or .ab1/.scf files",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    if args.backend == "qt":
        return _launch_qt(args.files)
    return _launch_tk(args.files)


if __name__ == "__main__":
    sys.exit(main())
