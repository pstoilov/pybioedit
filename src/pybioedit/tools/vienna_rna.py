"""Local ViennaRNA Package CLI wrapper (RNAfold, RNAalifold, RNAcofold, RNAplot)."""

from __future__ import annotations

from dataclasses import dataclass, field
import os
from pathlib import Path
import re
import shlex
import shutil
import sys
import tempfile
import threading
import xml.etree.ElementTree as ET

from ..config.preferences import UserPreferences
from ..models import SequenceAnnotation, SequenceRecord
from .base import (
    BaseLocalTool,
    ProgressCallback,
    ToolJobResult,
    ToolJobSpec,
    run_cancellable_subprocess,
)
from .registry import _is_runnable_binary, find_tool_executable

VIENNARNA_BINARIES: dict[str, tuple[str, ...]] = {
    "RNAfold": ("RNAfold", "RNAfold.exe", "rnafold", "rnafold.exe"),
    "RNAalifold": ("RNAalifold", "RNAalifold.exe", "rnaalifold", "rnaalifold.exe"),
    "RNAcofold": ("RNAcofold", "RNAcofold.exe", "rnacofold", "rnacofold.exe"),
    "RNAplot": ("RNAplot", "RNAplot.exe", "rnaplot", "rnaplot.exe"),
}

RNAPLOT_LAYOUTS: tuple[tuple[int, str], ...] = (
    (1, "Naview (default)"),
    (0, "Simple Radial"),
    (2, "Circular"),
    (3, "RNAturtle"),
    (4, "RNApuffer"),
)


@dataclass
class RnaFoldOptions:
    """User-configurable parameters for ViennaRNA folding runs (RNAfold, RNAalifold, RNAcofold)."""

    # General & Input
    mode: str = "fold"  # "fold" | "alifold" | "cofold"
    temperature: float = 37.0
    circular: bool = False
    salt: float = 1.021  # Na+ molar concentration (--salt)
    salt_dp: float | None = None  # optional --saltDP

    # Thermodynamics & Model
    dangle: int = 2
    no_lonely_pairs: bool = False
    no_gu: bool = False
    no_closing_gu: bool = False
    no_tetra: bool = False
    gquad: bool = False
    max_bp_span: int = -1  # -1 = unlimited (--maxBPspan)
    param_file: str = ""  # -P <file>
    alifold_cfactor: float = 1.0  # --cfactor
    alifold_nfactor: float = 1.0  # --nfactor
    alifold_ribosum: bool = False  # --ribosum_scoring
    alifold_old: bool = False  # --old

    # Algorithms & Output
    partition_function: bool = False
    mea: bool = False  # --MEA (implies -p)
    mea_gamma: float = 1.0  # --gamma
    beta_scale: float = 1.0  # --betaScale
    cofold_all_pf: bool = False  # -a (RNAcofold)
    cofold_concentrations: bool = False  # -c (RNAcofold)
    generate_svg: bool = True
    layout_type: int = 1

    # Constraints & Advanced
    constraint: str = ""  # dot-bracket constraint string (-C)
    enforce_constraint: bool = False  # --enforceConstraint
    extra_args: str = ""  # user-supplied additional CLI flags

    @classmethod
    def from_params(cls, params: dict) -> "RnaFoldOptions":
        """Construct an `RnaFoldOptions` instance from a `ToolJobSpec.params` mapping."""
        salt_dp_raw = params.get("salt_dp")
        salt_dp_val = float(salt_dp_raw) if salt_dp_raw not in (None, "", 0, 0.0) else None
        return cls(
            mode=str(params.get("mode") or "fold").strip().lower(),
            temperature=float(params.get("temperature", 37.0)),
            circular=bool(params.get("circular", False)),
            salt=float(params.get("salt", 1.021)),
            salt_dp=salt_dp_val,
            dangle=int(params.get("dangle", 2)),
            no_lonely_pairs=bool(params.get("no_lonely_pairs", False)),
            no_gu=bool(params.get("no_gu", False)),
            no_closing_gu=bool(params.get("no_closing_gu", False)),
            no_tetra=bool(params.get("no_tetra", False)),
            gquad=bool(params.get("gquad", False)),
            max_bp_span=int(params.get("max_bp_span", -1)),
            param_file=str(params.get("param_file") or "").strip(),
            alifold_cfactor=float(params.get("alifold_cfactor", 1.0)),
            alifold_nfactor=float(params.get("alifold_nfactor", 1.0)),
            alifold_ribosum=bool(params.get("alifold_ribosum", False)),
            alifold_old=bool(params.get("alifold_old", False)),
            partition_function=bool(params.get("partition_function", False)),
            mea=bool(params.get("mea", False)),
            mea_gamma=float(params.get("mea_gamma", 1.0)),
            beta_scale=float(params.get("beta_scale", 1.0)),
            cofold_all_pf=bool(params.get("cofold_all_pf", False)),
            cofold_concentrations=bool(params.get("cofold_concentrations", False)),
            generate_svg=bool(params.get("generate_svg", True)),
            layout_type=max(0, min(4, int(params.get("layout_type", 1)))),
            constraint=str(params.get("constraint") or "").strip(),
            enforce_constraint=bool(params.get("enforce_constraint", False)),
            extra_args=str(params.get("extra_args") or "").strip(),
        )

    def to_params(self) -> dict:
        """Serialize options into a `ToolJobSpec.params` dictionary."""
        return {
            "mode": self.mode,
            "temperature": self.temperature,
            "circular": self.circular,
            "salt": self.salt,
            "salt_dp": self.salt_dp,
            "dangle": self.dangle,
            "no_lonely_pairs": self.no_lonely_pairs,
            "no_gu": self.no_gu,
            "no_closing_gu": self.no_closing_gu,
            "no_tetra": self.no_tetra,
            "gquad": self.gquad,
            "max_bp_span": self.max_bp_span,
            "param_file": self.param_file,
            "alifold_cfactor": self.alifold_cfactor,
            "alifold_nfactor": self.alifold_nfactor,
            "alifold_ribosum": self.alifold_ribosum,
            "alifold_old": self.alifold_old,
            "partition_function": self.partition_function,
            "mea": self.mea,
            "mea_gamma": self.mea_gamma,
            "beta_scale": self.beta_scale,
            "cofold_all_pf": self.cofold_all_pf,
            "cofold_concentrations": self.cofold_concentrations,
            "generate_svg": self.generate_svg,
            "layout_type": self.layout_type,
            "constraint": self.constraint,
            "enforce_constraint": self.enforce_constraint,
            "extra_args": self.extra_args,
        }

    def build_cli_args(self, executable: str | None = None) -> list[str]:
        """Build the ViennaRNA CLI argument vector for the selected `mode`."""
        m = (self.mode or "fold").strip().lower()
        bin_name = executable or {"fold": "RNAfold", "alifold": "RNAalifold", "cofold": "RNAcofold"}.get(m, "RNAfold")
        cmd: list[str] = [bin_name, "--noPS", "-T", f"{self.temperature:.2f}", "-d", str(int(self.dangle))]

        if abs(self.salt - 1.021) > 1e-4:
            cmd.extend(["--salt", f"{self.salt:.4g}"])
        if self.salt_dp is not None and self.salt_dp > 0:
            cmd.extend(["--saltDP", f"{self.salt_dp:.4g}"])

        if self.circular and m in ("fold", "alifold"):
            cmd.append("--circ")
        if self.no_lonely_pairs:
            cmd.append("--noLP")
        if self.no_gu:
            cmd.append("--noGU")
        if self.no_closing_gu:
            cmd.append("--noClosingGU")
        if self.no_tetra:
            cmd.append("--noTetra")
        if self.gquad and m == "fold":
            cmd.append("-g")
        if self.max_bp_span > 0 and m in ("fold", "alifold"):
            cmd.extend(["--maxBPspan", str(int(self.max_bp_span))])
        if self.param_file:
            cmd.extend(["-P", self.param_file])

        # RNAalifold-specific covariance/scoring flags
        if m == "alifold":
            if abs(self.alifold_cfactor - 1.0) > 1e-4:
                cmd.extend(["--cfactor", f"{self.alifold_cfactor:.4g}"])
            if abs(self.alifold_nfactor - 1.0) > 1e-4:
                cmd.extend(["--nfactor", f"{self.alifold_nfactor:.4g}"])
            if self.alifold_ribosum:
                cmd.append("--ribosum_scoring")
            if self.alifold_old:
                cmd.append("--old")

        # Partition function / MEA / betaScale
        want_pf = self.partition_function or self.mea or (m == "cofold" and (self.cofold_all_pf or self.cofold_concentrations))
        if want_pf:
            cmd.append("-p")
        if self.mea and m in ("fold", "alifold"):
            cmd.append(f"--MEA={self.mea_gamma:.4g}" if abs(self.mea_gamma - 1.0) > 1e-4 else "--MEA")
        if want_pf and abs(self.beta_scale - 1.0) > 1e-4:
            cmd.extend(["--betaScale", f"{self.beta_scale:.4g}"])

        # RNAcofold-specific partition/concentration flags
        if m == "cofold":
            if self.cofold_all_pf:
                cmd.append("-a")
            if self.cofold_concentrations:
                cmd.append("-c")

        # Structure constraints
        if self.constraint and m in ("fold", "cofold"):
            cmd.append("-C")
            if self.enforce_constraint:
                cmd.append("--enforceConstraint")

        # User-supplied extra CLI flags
        if self.extra_args:
            try:
                cmd.extend(shlex.split(self.extra_args))
            except ValueError:
                cmd.extend(self.extra_args.split())

        return cmd


@dataclass
class RnaBasePair:
    """Single 1-based base pair extracted from a dot-bracket secondary structure."""

    i: int
    j: int
    base_i: str
    base_j: str
    pair_type: str  # "WC" | "GU" | "other"


@dataclass
class RnaStem:
    """Contiguous stacked helix (stem) grouped from consecutive base pairs."""

    start_5p: int
    end_5p: int
    start_3p: int
    end_3p: int
    length: int


@dataclass
class RnaFoldOutput:
    """Parsed secondary structure prediction output from ViennaRNA."""

    mode: str
    sequence: str
    mfe_structure: str
    mfe_kcal_mol: float | None = None
    ensemble_structure: str = ""
    ensemble_kcal_mol: float | None = None
    centroid_structure: str = ""
    centroid_kcal_mol: float | None = None
    centroid_distance: float | None = None
    mfe_frequency: float | None = None
    ensemble_diversity: float | None = None
    base_pairs: list[RnaBasePair] = field(default_factory=list)
    stems: list[RnaStem] = field(default_factory=list)
    svg_content: str = ""
    plot_layout: int = 1
    plot_structure_kind: str = "mfe"
    rnaplot_path: str = ""
    rnaplot_error: str = ""
    executable_path: str = ""
    version_text: str = ""
    raw_stdout: str = ""
    raw_stderr: str = ""


def _platform_default_viennarna_dirs() -> list[Path]:
    """Return common OS-specific installation directories for the ViennaRNA Package."""
    dirs: list[Path] = []
    if os.name == "nt":
        for env_key in ("ProgramFiles(x86)", "ProgramFiles", "LOCALAPPDATA"):
            base = os.environ.get(env_key, "").strip()
            if base:
                dirs.append(Path(base) / "ViennaRNA Package")
                dirs.append(Path(base) / "ViennaRNA Package" / "bin")
        dirs.extend(
            [
                Path(r"C:\Program Files (x86)\ViennaRNA Package"),
                Path(r"C:\Program Files\ViennaRNA Package"),
            ]
        )
    elif sys.platform == "darwin":
        dirs.extend(
            [
                Path("/opt/homebrew/bin"),
                Path("/usr/local/bin"),
                Path("/Applications/ViennaRNA/bin"),
            ]
        )
    else:
        dirs.extend(
            [
                Path("/usr/local/bin"),
                Path("/usr/bin"),
            ]
        )
    return dirs


def _find_binary_in_dir(directory: Path, aliases: tuple[str, ...]) -> str | None:
    for d in (directory, directory / "bin"):
        if not d.is_dir():
            continue
        for alias in aliases:
            cand = d / alias
            if _is_runnable_binary(cand):
                return str(cand.resolve())
    return None


def find_viennarna_executable(
    binary_name: str = "RNAfold",
    configured_path: str = "",
) -> str | None:
    """Locate a ViennaRNA binary (`RNAfold`, `RNAalifold`, `RNAcofold`, `RNAplot`).

    Accepts `configured_path` pointing either to the ViennaRNA installation/bin directory
    or directly to any ViennaRNA executable (e.g. `RNAfold.exe`), resolving sibling tools
    in the same directory automatically.
    """
    canon = next(
        (k for k in VIENNARNA_BINARIES if k.lower() == binary_name.strip().lower()),
        binary_name.strip() or "RNAfold",
    )
    aliases = VIENNARNA_BINARIES.get(
        canon, (canon, f"{canon}.exe", canon.lower(), f"{canon.lower()}.exe")
    )

    if configured_path and configured_path.strip():
        raw_cfg = configured_path.strip()
        cand = Path(raw_cfg).expanduser()
        if cand.is_dir():
            hit = _find_binary_in_dir(cand, aliases)
            if hit:
                return hit
        elif cand.is_file():
            if cand.name.lower() in {a.lower() for a in aliases}:
                return str(cand.resolve())
            hit = _find_binary_in_dir(cand.parent, aliases)
            if hit:
                return hit
        else:
            from_path = shutil.which(raw_cfg)
            if from_path:
                fp = Path(from_path)
                if fp.name.lower() in {a.lower() for a in aliases}:
                    return str(fp.resolve())
                hit = _find_binary_in_dir(fp.parent, aliases)
                if hit:
                    return hit

    # Standard PyBioEdit bin/ + PATH lookup
    found = find_tool_executable(canon.lower(), configured_path="", aliases=aliases)
    if found:
        return found

    # Platform default install folders (notably Windows where installer does not modify PATH)
    for directory in _platform_default_viennarna_dirs():
        hit = _find_binary_in_dir(directory, aliases)
        if hit:
            return hit

    return None


def detect_viennarna_installation(configured_path: str = "") -> dict[str, str | None]:
    """Return a dict mapping each supported ViennaRNA binary name to its resolved path (or None)."""
    return {
        name: find_viennarna_executable(name, configured_path=configured_path)
        for name in ("RNAfold", "RNAalifold", "RNAcofold", "RNAplot")
    }


def get_viennarna_version(executable: str) -> str:
    """Query `<executable> --version` and return the first non-empty output line."""
    try:
        rc, stdout, stderr = run_cancellable_subprocess([executable, "--version"], timeout_sec=5.0)
        text = (stdout or stderr or "").strip()
        if rc == 0 and text:
            return text.splitlines()[0].strip()
    except Exception:
        pass
    return ""


def sanitize_rna_sequence(raw: str, keep_gaps: bool = False) -> str:
    """Normalize a nucleotide sequence for ViennaRNA without altering T/U bases.

    Preserves both DNA (`T`) and RNA (`U`) bases so users can fold with either RNA or
    DNA parameter sets (`-P dna_mathews2004.par`, etc.).
    """
    chars: list[str] = []
    for ch in raw.upper():
        if ch in ("A", "C", "G", "T", "U", "N"):
            chars.append(ch)
        elif keep_gaps and ch in ("-", "."):
            chars.append("-")
    return "".join(chars)


def parse_dot_bracket_pairs(sequence: str, structure: str) -> list[RnaBasePair]:
    """Parse 1-based base pairs from a dot-bracket secondary structure string."""
    stack: list[int] = []
    pairs: list[RnaBasePair] = []
    seq_clean = sequence.replace("&", "")
    struct_clean = structure.replace("&", "")

    for idx, ch in enumerate(struct_clean):
        if ch == "(":
            stack.append(idx)
        elif ch == ")" and stack:
            i_idx = stack.pop()
            b_i = seq_clean[i_idx].upper() if i_idx < len(seq_clean) else "N"
            b_j = seq_clean[idx].upper() if idx < len(seq_clean) else "N"
            pair_str = b_i + b_j
            if pair_str in ("AU", "UA", "AT", "TA", "GC", "CG"):
                ptype = "WC"
            elif pair_str in ("GU", "UG", "GT", "TG"):
                ptype = "GU"
            else:
                ptype = "other"
            pairs.append(
                RnaBasePair(
                    i=i_idx + 1,
                    j=idx + 1,
                    base_i=b_i,
                    base_j=b_j,
                    pair_type=ptype,
                )
            )
    pairs.sort(key=lambda p: p.i)
    return pairs


def extract_stems_from_pairs(pairs: list[RnaBasePair], min_length: int = 2) -> list[RnaStem]:
    """Group contiguous stacked base pairs `(i, j), (i+1, j-1), ...` into helices/stems."""
    if not pairs:
        return []
    ordered = sorted(pairs, key=lambda p: p.i)
    stems: list[RnaStem] = []
    cur = [ordered[0]]
    for p in ordered[1:]:
        prev = cur[-1]
        if p.i == prev.i + 1 and p.j == prev.j - 1:
            cur.append(p)
        else:
            if len(cur) >= min_length:
                stems.append(
                    RnaStem(
                        start_5p=cur[0].i,
                        end_5p=cur[-1].i,
                        start_3p=cur[-1].j,
                        end_3p=cur[0].j,
                        length=len(cur),
                    )
                )
            cur = [p]
    if len(cur) >= min_length:
        stems.append(
            RnaStem(
                start_5p=cur[0].i,
                end_5p=cur[-1].i,
                start_3p=cur[-1].j,
                end_3p=cur[0].j,
                length=len(cur),
            )
        )
    return stems


_MFE_LINE_RE = re.compile(r"^([.()&+]+)\s+\(\s*([-+]?\d+(?:\.\d+)?)")
_ENS_LINE_RE = re.compile(r"^([.,()|{}&+]+)\s+\[\s*([-+]?\d+(?:\.\d+)?)\s*\]")
_CENTROID_LINE_RE = re.compile(
    r"^([.()&+]+)\s+\{\s*([-+]?\d+(?:\.\d+)?)\s+d=([-+]?\d+(?:\.\d+)?)\s*\}"
)
_FREQ_DIV_RE = re.compile(
    r"frequency of mfe structure in ensemble\s+([-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?);\s*"
    r"ensemble diversity\s+([-+]?\d+(?:\.\d+)?)",
    re.IGNORECASE,
)


def parse_rnafold_stdout(stdout: str, mode: str = "fold") -> RnaFoldOutput:
    """Parse stdout from `RNAfold`, `RNAalifold`, or `RNAcofold` into an `RnaFoldOutput`."""
    lines = [ln.strip() for ln in stdout.splitlines() if ln.strip() and not ln.strip().startswith(">")]
    if not lines:
        raise ValueError("ViennaRNA returned empty output.")

    sequence = ""
    mfe_struct = ""
    mfe_energy: float | None = None
    ens_struct = ""
    ens_energy: float | None = None
    cent_struct = ""
    cent_energy: float | None = None
    cent_dist: float | None = None
    mfe_freq: float | None = None
    ens_div: float | None = None

    for ln in lines:
        m_freq = _FREQ_DIV_RE.search(ln)
        if m_freq:
            mfe_freq = float(m_freq.group(1))
            ens_div = float(m_freq.group(2))
            continue

        if not mfe_struct:
            m_mfe = _MFE_LINE_RE.match(ln)
            if m_mfe:
                mfe_struct = m_mfe.group(1)
                mfe_energy = float(m_mfe.group(2))
                continue

        if not ens_struct:
            m_ens = _ENS_LINE_RE.match(ln)
            if m_ens:
                ens_struct = m_ens.group(1)
                ens_energy = float(m_ens.group(2))
                continue

        if not cent_struct:
            m_cent = _CENTROID_LINE_RE.match(ln)
            if m_cent:
                cent_struct = m_cent.group(1)
                cent_energy = float(m_cent.group(2))
                cent_dist = float(m_cent.group(3))
                continue

        if not sequence and re.fullmatch(r"[A-Za-z_&\-.]+", ln):
            sequence = ln

    if not mfe_struct:
        raise ValueError(f"Could not parse dot-bracket structure from ViennaRNA output:\n{stdout[:400]}")

    pairs = parse_dot_bracket_pairs(sequence, mfe_struct)
    stems = extract_stems_from_pairs(pairs, min_length=2)

    return RnaFoldOutput(
        mode=mode,
        sequence=sequence,
        mfe_structure=mfe_struct,
        mfe_kcal_mol=mfe_energy,
        ensemble_structure=ens_struct,
        ensemble_kcal_mol=ens_energy,
        centroid_structure=cent_struct,
        centroid_kcal_mol=cent_energy,
        centroid_distance=cent_dist,
        mfe_frequency=mfe_freq,
        ensemble_diversity=ens_div,
        base_pairs=pairs,
        stems=stems,
        raw_stdout=stdout,
    )


def _format_clustal_for_alifold(records: list[SequenceRecord]) -> str:
    """Format aligned SequenceRecords as minimal ClustalW input for `RNAalifold`."""
    max_len = max(len(r.seq) for r in records)
    lines = ["CLUSTAL W (1.83) multiple sequence alignment", ""]
    for idx, rec in enumerate(records):
        safe_name = re.sub(r"\s+", "_", (rec.name or f"Seq{idx + 1}").strip())[:24] or f"Seq{idx + 1}"
        seq_raw = "".join(rec.seq).ljust(max_len, "-")
        seq_rna = sanitize_rna_sequence(seq_raw, keep_gaps=True)
        lines.append(f"{safe_name:<26} {seq_rna}")
    lines.append("")
    return "\n".join(lines)


_BARE_AMP_RE = re.compile(r"&(?!(?:amp|lt|gt|quot|apos|#\d+|#x[0-9a-fA-F]+);)")
_XML_CTRL_RE = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")


def sanitize_rnaplot_svg(svg_text: str) -> tuple[str, str]:
    """Sanitize and validate `RNAplot` SVG XML (e.g., escaping bare `&` from `RNAcofold`).

    Returns `(clean_svg, error_message)`. If XML parsing still fails, `clean_svg` is `""`.
    """
    cleaned = _XML_CTRL_RE.sub("", svg_text or "").strip()
    if not cleaned:
        return "", "RNAplot produced an empty SVG file."
    cleaned = _BARE_AMP_RE.sub("&amp;", cleaned)
    try:
        root = ET.fromstring(cleaned)
    except ET.ParseError as exc:
        return "", f"RNAplot produced invalid SVG XML: {exc}"
    if not root.tag.lower().endswith("svg"):
        return "", f"RNAplot output root element is not <svg> (got {root.tag})."
    return cleaned, ""


def _prepare_rnaplot_inputs(sequence: str, structure: str) -> list[tuple[str, str]]:
    """Build candidate `(sequence, structure)` pairs for `RNAplot` across fold/alifold/cofold.

    Handles `RNAcofold` `&` strand separators and `RNAalifold` `_` consensus gaps by
    providing a sanitized fallback if a given ViennaRNA build rejects special characters.
    """
    seq = sequence.strip()
    struct = structure.strip()
    candidates: list[tuple[str, str]] = [(seq, struct)]

    # Fallback for RNAcofold '&' or RNAalifold '_' consensus placeholders
    if "&" in seq or "&" in struct:
        s_no_amp = seq.replace("&", "")
        st_no_amp = struct.replace("&", "")
        if len(s_no_amp) == len(st_no_amp) and (s_no_amp, st_no_amp) not in candidates:
            candidates.append((s_no_amp, st_no_amp))
    if "_" in seq:
        s_no_us = seq.replace("_", "N")
        if len(s_no_us) == len(struct) and (s_no_us, struct) not in candidates:
            candidates.append((s_no_us, struct))
    if "-" in seq:
        s_no_dash = seq.replace("-", "N")
        if len(s_no_dash) == len(struct) and (s_no_dash, struct) not in candidates:
            candidates.append((s_no_dash, struct))

    return candidates


def run_rnaplot_svg(
    rnaplot_exe: str,
    sequence: str,
    structure: str,
    workdir: Path,
    layout_type: int = 1,
    cancel_event: threading.Event | None = None,
) -> tuple[str, str]:
    """Invoke ViennaRNA `RNAplot` to render an SVG 2D secondary-structure layout.

    Supports ViennaRNA 2.x–2.8+ CLI flags (`--output-format=svg`, `-f svg`, `-o svg`)
    and layout algorithms (`-t 0..4`). Returns `(svg_content, error_message)`.
    """
    layout_int = max(0, min(4, int(layout_type)))
    flag_variants: list[list[str]] = [
        ["--output-format=svg", "-t", str(layout_int)],
        ["-f", "svg", "-t", str(layout_int)],
        ["-o", "svg", "-t", str(layout_int)],
        ["--output-format=svg"],
        ["-o", "svg"],
    ]

    last_err = ""
    for cand_seq, cand_struct in _prepare_rnaplot_inputs(sequence, structure):
        stdin_payload = f">pybioedit_rna\n{cand_seq}\n{cand_struct}\n"
        for flag_args in flag_variants:
            for stale in workdir.glob("*.svg"):
                try:
                    stale.unlink()
                except OSError:
                    pass
            rc, _out, err = run_cancellable_subprocess(
                [rnaplot_exe, *flag_args],
                cwd=str(workdir),
                stdin_text=stdin_payload,
                cancel_event=cancel_event,
                timeout_sec=60.0,
            )
            if rc == 0:
                svgs = sorted(workdir.glob("*.svg"))
                if svgs:
                    raw_svg = svgs[0].read_text(encoding="utf-8", errors="replace")
                    clean_svg, xml_err = sanitize_rnaplot_svg(raw_svg)
                    if clean_svg:
                        return clean_svg, ""
                    if xml_err:
                        last_err = xml_err
            if err and err.strip():
                last_err = err.strip().splitlines()[0]
            elif rc != 0:
                last_err = f"RNAplot exited with code {rc}"

    return "", last_err or "RNAplot did not produce an SVG output file."


def _run_rnaplot_svg(
    rnaplot_exe: str,
    sequence: str,
    structure: str,
    workdir: Path,
    layout_type: int = 1,
    cancel_event: threading.Event | None = None,
) -> str:
    """Backward-compatible wrapper returning only the SVG string."""
    svg, _err = run_rnaplot_svg(
        rnaplot_exe=rnaplot_exe,
        sequence=sequence,
        structure=structure,
        workdir=workdir,
        layout_type=layout_type,
        cancel_event=cancel_event,
    )
    return svg


def plot_rna_structure(
    sequence: str,
    structure: str,
    prefs: UserPreferences | None = None,
    layout_type: int = 1,
    rnaplot_override: str = "",
    cancel_event: threading.Event | None = None,
) -> tuple[str, str, str]:
    """Render an arbitrary `(sequence, dot_bracket)` pair to SVG via local `RNAplot`.

    Returns `(svg_content, rnaplot_executable, error_message)`.
    """
    rnaplot_exe = rnaplot_override.strip()
    if not rnaplot_exe:
        cfg = prefs.get_tool_path("viennarna") if prefs is not None else ""
        rnaplot_exe = find_viennarna_executable("RNAplot", configured_path=cfg) or ""
    if not rnaplot_exe:
        return (
            "",
            "",
            "RNAplot executable not found. Configure ViennaRNA in Edit -> Preferences -> External Tools & APIs.",
        )

    with tempfile.TemporaryDirectory() as tmp:
        svg, err = run_rnaplot_svg(
            rnaplot_exe=rnaplot_exe,
            sequence=sequence,
            structure=structure,
            workdir=Path(tmp),
            layout_type=layout_type,
            cancel_event=cancel_event,
        )
    return svg, rnaplot_exe, err


def stems_to_annotations(stems: list[RnaStem]) -> list[SequenceAnnotation]:
    """Convert predicted RNA stems into PyBioEdit `SequenceAnnotation` items."""
    anns: list[SequenceAnnotation] = []
    for idx, st in enumerate(stems, start=1):
        anns.append(
            SequenceAnnotation(
                name=f"RNA_Stem_{idx}_5p",
                label=f"Stem {idx} (5')",
                category="Other",
                start=st.start_5p,
                end=st.end_5p,
                strand="+",
                color="#00838f",
                notes=f"ViennaRNA stem {idx} 5' arm ({st.length} bp, paired with {st.start_3p}..{st.end_3p})",
            )
        )
        anns.append(
            SequenceAnnotation(
                name=f"RNA_Stem_{idx}_3p",
                label=f"Stem {idx} (3')",
                category="Other",
                start=st.start_3p,
                end=st.end_3p,
                strand="-",
                color="#00838f",
                notes=f"ViennaRNA stem {idx} 3' arm ({st.length} bp, paired with {st.start_5p}..{st.end_5p})",
            )
        )
    return anns


class ViennaRnaTool(BaseLocalTool):
    """Local CLI plugin wrapping ViennaRNA (`RNAfold`, `RNAalifold`, `RNAcofold`, `RNAplot`)."""

    tool_id = "viennarna"
    display_name = "ViennaRNA Secondary Structure"
    binary_names = VIENNARNA_BINARIES["RNAfold"]

    def resolve_binary(self, prefs: UserPreferences | None = None, binary_name: str = "RNAfold") -> str | None:
        configured = prefs.get_tool_path("viennarna") if prefs is not None else ""
        return find_viennarna_executable(binary_name=binary_name, configured_path=configured)

    def run(
        self,
        spec: ToolJobSpec,
        prefs: UserPreferences | None = None,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        mode = str(spec.params.get("mode") or "fold").strip().lower()
        bin_map = {"fold": "RNAfold", "alifold": "RNAalifold", "cofold": "RNAcofold"}
        target_bin = bin_map.get(mode, "RNAfold")

        exe = str(spec.params.get("executable_override") or "").strip()
        if not exe:
            resolved = self.resolve_binary(prefs, binary_name=target_bin)
            if not resolved:
                raise FileNotFoundError(
                    f"Could not find ViennaRNA executable '{target_bin}'. "
                    "Install the ViennaRNA Package and set its folder or executable path in "
                    "Edit -> Preferences -> External Tools & APIs -> viennarna."
                )
            exe = resolved

        spec_with_plot = ToolJobSpec(
            tool_id=spec.tool_id,
            records=spec.records,
            params={
                **spec.params,
                "_rnaplot_exe": str(spec.params.get("rnaplot_override") or "").strip()
                or (self.resolve_binary(prefs, binary_name="RNAplot") or ""),
            },
            target_record_index=spec.target_record_index,
        )

        if progress_cb is not None:
            progress_cb(f"Running {target_bin}...")

        with tempfile.TemporaryDirectory() as tmp:
            return self.execute_in_workdir(
                spec=spec_with_plot,
                executable=exe,
                workdir=Path(tmp),
                cancel_event=cancel_event,
                progress_cb=progress_cb,
            )

    def execute_in_workdir(
        self,
        spec: ToolJobSpec,
        executable: str,
        workdir: Path,
        cancel_event: threading.Event | None = None,
        progress_cb: ProgressCallback | None = None,
    ) -> ToolJobResult:
        opts = RnaFoldOptions.from_params(spec.params)
        mode = opts.mode
        generate_svg = opts.generate_svg
        layout_type = opts.layout_type
        cmd = opts.build_cli_args(executable=executable)

        stdin_text: str | None = None
        expected_input_seq = ""
        if mode == "alifold":
            if len(spec.records) < 2:
                raise ValueError("RNAalifold requires at least 2 aligned nucleotide sequences.")
            aln_file = workdir / "input.aln"
            aln_file.write_text(_format_clustal_for_alifold(spec.records), encoding="utf-8")
            cmd.append(str(aln_file))
        elif mode == "cofold":
            if len(spec.records) < 2:
                raise ValueError("RNAcofold requires 2 nucleotide sequences.")
            s1 = sanitize_rna_sequence(spec.records[0].sequence_str)
            s2 = sanitize_rna_sequence(spec.records[1].sequence_str)
            if not s1 or not s2:
                raise ValueError("Both sequences for RNAcofold must contain valid nucleotide bases.")
            expected_input_seq = f"{s1}&{s2}"
            constraint_line = f"{opts.constraint}\n" if opts.constraint else ""
            stdin_text = f">{spec.records[0].name}&{spec.records[1].name}\n{expected_input_seq}\n{constraint_line}"
        else:
            if not spec.records:
                raise ValueError("RNAfold requires a nucleotide sequence.")
            idx = max(0, min(spec.target_record_index, len(spec.records) - 1))
            rec = spec.records[idx]
            seq_rna = sanitize_rna_sequence(rec.sequence_str)
            if not seq_rna:
                raise ValueError(f"Sequence '{rec.name}' has no valid nucleotide bases (A/C/G/T/U).")
            expected_input_seq = seq_rna
            constraint_line = f"{opts.constraint}\n" if opts.constraint else ""
            stdin_text = f">{rec.name}\n{seq_rna}\n{constraint_line}"

        rc, stdout, stderr = run_cancellable_subprocess(
            cmd,
            cwd=str(workdir),
            stdin_text=stdin_text,
            cancel_event=cancel_event,
            timeout_sec=300.0,
        )
        if rc != 0:
            detail = (stderr or stdout or "").strip()[:500]
            raise RuntimeError(f"ViennaRNA ({os.path.basename(executable)}) exited with code {rc}: {detail}")

        parsed = parse_rnafold_stdout(stdout, mode=mode)
        if not parsed.sequence and expected_input_seq:
            parsed.sequence = expected_input_seq
            parsed.base_pairs = parse_dot_bracket_pairs(parsed.sequence, parsed.mfe_structure)
            parsed.stems = extract_stems_from_pairs(parsed.base_pairs, min_length=2)
        parsed.executable_path = executable
        parsed.raw_stderr = stderr

        rnaplot_exe = str(spec.params.get("_rnaplot_exe") or "").strip()
        parsed.plot_layout = layout_type
        parsed.plot_structure_kind = "mfe"
        parsed.rnaplot_path = rnaplot_exe
        if generate_svg:
            if not parsed.sequence or not parsed.mfe_structure:
                parsed.rnaplot_error = "Cannot invoke RNAplot: missing parsed sequence or dot-bracket structure."
            elif rnaplot_exe:
                if progress_cb is not None:
                    progress_cb("Rendering 2D structure layout with RNAplot...")
                svg_text, plot_err = run_rnaplot_svg(
                    rnaplot_exe=rnaplot_exe,
                    sequence=parsed.sequence,
                    structure=parsed.mfe_structure,
                    workdir=workdir,
                    layout_type=layout_type,
                    cancel_event=cancel_event,
                )
                parsed.svg_content = svg_text
                parsed.rnaplot_error = plot_err
            else:
                parsed.rnaplot_error = "RNAplot binary not found in the ViennaRNA directory or PATH."

        rows = [
            (p.i, p.base_i, p.j, p.base_j, p.pair_type)
            for p in parsed.base_pairs
        ]
        mfe_str = f"{parsed.mfe_kcal_mol:.2f} kcal/mol" if parsed.mfe_kcal_mol is not None else "n/a"
        summary = (
            f"{os.path.basename(executable)} complete — MFE: {mfe_str}, "
            f"{len(parsed.base_pairs)} base pair(s), {len(parsed.stems)} stem(s)."
        )
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary=summary,
            columns=["5' Pos", "5' Base", "3' Pos", "3' Base", "Pair Type"],
            tabular_rows=rows,
            raw_stdout=stdout,
            raw_stderr=stderr,
            metadata={"rna_output": parsed},
        )
