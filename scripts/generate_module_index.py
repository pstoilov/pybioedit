#!/usr/bin/env python3
"""Generate docs/dev/MODULE_INDEX.md from Python AST and browser-extension JS files.

Usage:
    python scripts/generate_module_index.py          # write docs/dev/MODULE_INDEX.md
    python scripts/generate_module_index.py --check  # exit 1 if out of date
"""

from __future__ import annotations

import argparse
import ast
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = REPO_ROOT / "docs" / "dev" / "MODULE_INDEX.md"

_JS_FUNC_RE = re.compile(
    r"^(?:export\s+)?(?:async\s+)?function\s+([A-Za-z_$][A-Za-z0-9_$]*)\s*\(([^)]*)\)",
    re.MULTILINE,
)
_JS_CONST_FN_RE = re.compile(
    r"^(?:export\s+)?const\s+([A-Za-z_$][A-Za-z0-9_$]*)\s*=\s*(?:async\s+)?\(([^)]*)\)\s*=>",
    re.MULTILINE,
)
_JS_TRANSLATOR_ID_RE = re.compile(r'\bid\s*:\s*["\']([^"\']+)["\']')


def _first_doc_line(doc: str | None) -> str:
    if not doc:
        return ""
    for ln in doc.splitlines():
        s = ln.strip()
        if s:
            return s.replace("|", "\\|")
    return ""


def _format_args(args: ast.arguments) -> str:
    names = [a.arg for a in args.posonlyargs]
    if args.posonlyargs:
        names.append("/")
    names.extend(a.arg for a in args.args)
    if args.vararg:
        names.append(f"*{args.vararg.arg}")
    elif args.kwonlyargs:
        names.append("*")
    names.extend(a.arg for a in args.kwonlyargs)
    if args.kwarg:
        names.append(f"**{args.kwarg.arg}")
    return ", ".join(names)


def _summarize_python_file(path: Path, rel_str: str) -> dict:
    src = path.read_text(encoding="utf-8", errors="replace")
    n_lines = len(src.splitlines())
    tree = ast.parse(src, filename=rel_str)
    mod_doc = _first_doc_line(ast.get_docstring(tree))

    classes: list[tuple[str, list[str]]] = []
    functions: list[str] = []

    for node in tree.body:
        if isinstance(node, ast.ClassDef):
            if node.name.startswith("_"):
                continue
            methods = [
                f"{m.name}()"
                for m in node.body
                if isinstance(m, (ast.FunctionDef, ast.AsyncFunctionDef))
                and not m.name.startswith("_")
            ]
            classes.append((node.name, methods))
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            if node.name.startswith("_"):
                continue
            sig = f"{node.name}({_format_args(node.args)})"
            functions.append(sig)

    return {
        "rel": rel_str,
        "lines": n_lines,
        "doc": mod_doc,
        "classes": classes,
        "functions": functions,
    }


def _summarize_js_file(path: Path, rel_str: str) -> dict:
    src = path.read_text(encoding="utf-8", errors="replace")
    n_lines = len(src.splitlines())
    funcs: list[str] = []
    for m in _JS_FUNC_RE.finditer(src):
        funcs.append(f"{m.group(1)}({m.group(2).strip()})")
    for m in _JS_CONST_FN_RE.finditer(src):
        funcs.append(f"{m.group(1)}({m.group(2).strip()})")
    tid_m = _JS_TRANSLATOR_ID_RE.search(src)
    note = f"Translator `{tid_m.group(1)}`" if tid_m and "/translators/" in f"/{rel_str}" else ""
    return {
        "rel": rel_str,
        "lines": n_lines,
        "note": note,
        "functions": funcs,
    }


def build_module_index_markdown(repo_root: Path = REPO_ROOT) -> str:
    py_root = repo_root / "src" / "pybioedit"
    ext_root = repo_root / "browser-extension"

    groups: dict[str, list[dict]] = {}
    total_py_files = 0
    total_py_lines = 0

    for py_file in sorted(py_root.rglob("*.py")):
        rel = py_file.relative_to(repo_root).as_posix()
        parts = py_file.relative_to(py_root).parts
        group = parts[0] if len(parts) > 1 else "(root)"
        info = _summarize_python_file(py_file, rel)
        groups.setdefault(group, []).append(info)
        total_py_files += 1
        total_py_lines += info["lines"]

    js_entries: list[dict] = []
    total_js_lines = 0
    if ext_root.is_dir():
        for js_file in sorted(ext_root.rglob("*.js")):
            rel = js_file.relative_to(repo_root).as_posix()
            info = _summarize_js_file(js_file, rel)
            js_entries.append(info)
            total_js_lines += info["lines"]

    out: list[str] = [
        "# PyBioEdit Module & API Index",
        "",
        "> **Auto-generated** by `scripts/generate_module_index.py`. Do not hand-edit; re-run the script after adding or refactoring modules.",
        "",
        f"**Snapshot totals:** `{total_py_files}` Python modules (`{total_py_lines:,}` lines) in `src/pybioedit/`, `{len(js_entries)}` JavaScript modules (`{total_js_lines:,}` lines) in `browser-extension/`.",
        "",
        "---",
        "",
    ]

    group_order = [
        "(root)",
        "config",
        "models",
        "controllers",
        "io",
        "tools",
        "ui_qt",
    ]
    ordered_groups = [g for g in group_order if g in groups] + [
        g for g in sorted(groups) if g not in group_order
    ]

    for grp in ordered_groups:
        items = groups[grp]
        grp_lines = sum(x["lines"] for x in items)
        heading = "src/pybioedit/ (root)" if grp == "(root)" else f"src/pybioedit/{grp}/"
        out.append(f"## `{heading}` ({len(items)} files, {grp_lines:,} lines)")
        out.append("")
        out.append("| Module | Lines | Summary | Public Classes & Functions |")
        out.append("| :--- | ---: | :--- | :--- |")
        for item in items:
            symbols: list[str] = []
            for cname, methods in item["classes"]:
                if methods:
                    preview = ", ".join(methods[:6])
                    if len(methods) > 6:
                        preview += f", +{len(methods) - 6} more"
                    symbols.append(f"**{cname}** ({preview})")
                else:
                    symbols.append(f"**{cname}**")
            for fn in item["functions"][:8]:
                symbols.append(f"`{fn}`")
            if len(item["functions"]) > 8:
                symbols.append(f"*+{len(item['functions']) - 8} more funcs*")
            sym_cell = "; ".join(symbols) if symbols else "—"
            doc_cell = item["doc"] or "—"
            out.append(f"| `{item['rel']}` | {item['lines']} | {doc_cell} | {sym_cell} |")
        out.append("")

    if js_entries:
        out.append(f"## `browser-extension/` ({len(js_entries)} JS files, {total_js_lines:,} lines)")
        out.append("")
        out.append("| File | Lines | Notes | Top-Level Functions |")
        out.append("| :--- | ---: | :--- | :--- |")
        for item in js_entries:
            fn_cell = ", ".join(f"`{f}`" for f in item["functions"][:8]) or "—"
            if len(item["functions"]) > 8:
                fn_cell += f", *+{len(item['functions']) - 8} more*"
            out.append(
                f"| `{item['rel']}` | {item['lines']} | {item['note'] or '—'} | {fn_cell} |"
            )
        out.append("")

    return "\n".join(out)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate docs/dev/MODULE_INDEX.md")
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
        help="Output markdown path (default: docs/dev/MODULE_INDEX.md)",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify that the existing file matches freshly generated output without modifying it.",
    )
    args = parser.parse_args(argv)

    rendered = build_module_index_markdown(REPO_ROOT)
    if args.check:
        if not args.output.is_file():
            print(f"MISSING: {args.output}", file=sys.stderr)
            return 1
        current = args.output.read_text(encoding="utf-8")
        if current != rendered:
            print(
                f"OUT OF DATE: {args.output}. Run `python scripts/generate_module_index.py` to refresh.",
                file=sys.stderr,
            )
            return 1
        print(f"OK: {args.output} is up to date.")
        return 0

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8", newline="\n")
    print(f"Wrote {args.output} ({len(rendered):,} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
