#!/usr/bin/env python3
"""Inject PyBioEdit file-type associations (CFBundleDocumentTypes) into a macOS Info.plist."""

from __future__ import annotations

import argparse
import plistlib
from pathlib import Path

SEQUENCE_EXTENSIONS: list[str] = [
    "fasta", "fa", "fas", "fsa", "fna", "faa",
    "gb", "gbk", "genbank",
    "embl", "emb",
    "dna",
    "fq", "fastq",
    "aln", "clustal",
    "phy", "phylip",
    "sto", "sth",
    "nex", "nexus",
]

TRACE_EXTENSIONS: list[str] = [
    "ab1", "abi", "scf",
]

DOCUMENT_TYPES: list[dict[str, object]] = [
    {
        "CFBundleTypeName": "Bioinformatics Sequence / Alignment File",
        "CFBundleTypeRole": "Editor",
        "LSHandlerRank": "Alternate",
        "CFBundleTypeExtensions": SEQUENCE_EXTENSIONS,
    },
    {
        "CFBundleTypeName": "Sanger Chromatogram Trace File",
        "CFBundleTypeRole": "Editor",
        "LSHandlerRank": "Alternate",
        "CFBundleTypeExtensions": TRACE_EXTENSIONS,
    },
]


def patch_info_plist(plist_path: Path) -> None:
    """Update `Info.plist` in place with PyBioEdit's `CFBundleDocumentTypes`."""
    with plist_path.open("rb") as fh:
        data = plistlib.load(fh)

    existing = [
        entry
        for entry in data.get("CFBundleDocumentTypes", [])
        if entry.get("CFBundleTypeName")
        not in {
            "Bioinformatics Sequence / Alignment File",
            "Sanger Chromatogram Trace File",
        }
    ]
    data["CFBundleDocumentTypes"] = existing + DOCUMENT_TYPES

    with plist_path.open("wb") as fh:
        plistlib.dump(data, fh, sort_keys=False)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Patch macOS Info.plist with PyBioEdit file associations."
    )
    parser.add_argument(
        "plist",
        nargs="?",
        default="dist/PyBioEdit.app/Contents/Info.plist",
        help="Path to Info.plist (default: dist/PyBioEdit.app/Contents/Info.plist)",
    )
    args = parser.parse_args(argv)
    plist_path = Path(args.plist)
    if not plist_path.is_file():
        raise SystemExit(f"Info.plist not found: {plist_path}")
    patch_info_plist(plist_path)
    print(f"Updated CFBundleDocumentTypes in {plist_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
