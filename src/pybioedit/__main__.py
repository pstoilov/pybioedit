"""Command-line entry point for launching PyBioEdit with optional files."""

from __future__ import annotations

import argparse
import sys


def _launch_qt(files: list[str]) -> int:
    try:
        from pybioedit.ui_qt.main_window import launch_qt_app
    except ImportError as exc:
        print(
            "PyBioEdit requires PySide6 (and optionally qtawesome). "
            "Install with: pip install -e .\n"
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
        "files",
        nargs="*",
        help="Optional FASTA/Clustal/GenBank/EMBL/SnapGene/FASTQ/Stockholm/NEXUS/PHYLIP or .ab1/.scf files",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    return _launch_qt(args.files)


if __name__ == "__main__":
    sys.exit(main())
