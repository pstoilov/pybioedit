"""Binary parsers and writers for ABIF (.ab1/.abi) and Staden SCF (v2/v3) traces."""

from __future__ import annotations

import math
import os
import struct

from ..models import ChromatogramData


def parse_abif(raw: bytes, fallback_name: str) -> ChromatogramData:
    if len(raw) < 34 or raw[:4] != b"ABIF":
        raise ValueError("Invalid ABIF (.ab1/.abi) file header.")

    _, _, _, _, num_entries, _, dir_offset, _ = struct.unpack(">4sihhiiii", raw[6:34])

    tags: dict[tuple[str, int], tuple[int, int, int, bytes]] = {}
    for i in range(num_entries):
        entry_off = dir_offset + i * 28
        if entry_off + 28 > len(raw):
            break
        tag_raw, tag_num, elem_type, elem_size, num_elems, data_size, data_off, _ = (
            struct.unpack(">4sihhiiii", raw[entry_off : entry_off + 28])
        )
        tag_name = tag_raw.decode("ascii", errors="replace")
        if data_size <= 4:
            payload = raw[entry_off + 20 : entry_off + 20 + data_size]
        else:
            payload = raw[data_off : data_off + data_size]
        tags[(tag_name, tag_num)] = (elem_type, elem_size, num_elems, payload)

    fwo = "GATC"
    if ("FWO_", 1) in tags:
        fwo_bytes = tags[("FWO_", 1)][3]
        if len(fwo_bytes) >= 4:
            fwo = fwo_bytes[:4].decode("ascii", errors="replace").upper()

    traces: dict[str, list[int]] = {"A": [], "C": [], "G": [], "T": []}
    for idx, ch_base in enumerate(fwo):
        tag_key = ("DATA", 9 + idx)
        if tag_key in tags and ch_base in traces:
            _, _, n_el, payload = tags[tag_key]
            count = min(n_el, len(payload) // 2)
            vals = list(struct.unpack(f">{count}h", payload[: count * 2]))
            traces[ch_base] = [max(0, v) for v in vals]

    pbas_key = ("PBAS", 1) if ("PBAS", 1) in tags else ("PBAS", 2)
    if pbas_key not in tags:
        raise ValueError("ABIF file does not contain base calls (PBAS).")
    bases = list(tags[pbas_key][3].decode("ascii", errors="replace").upper())

    ploc_key = ("PLOC", 1) if ("PLOC", 1) in tags else ("PLOC", 2)
    if ploc_key in tags:
        _, _, n_el, payload = tags[ploc_key]
        count = min(n_el, len(payload) // 2)
        peak_locs = list(struct.unpack(f">{count}h", payload[: count * 2]))
    else:
        step = max(1, len(traces["A"]) // max(1, len(bases)))
        peak_locs = [i * step for i in range(len(bases))]

    pcon_key = ("PCON", 1) if ("PCON", 1) in tags else ("PCON", 2)
    if pcon_key in tags:
        qualities = list(tags[pcon_key][3])
    else:
        qualities = [30] * len(bases)

    seq_name = fallback_name
    if ("SMPL", 1) in tags:
        p = tags[("SMPL", 1)][3]
        if len(p) > 1:
            slen = p[0]
            decoded = p[1 : 1 + slen].decode("ascii", errors="replace").strip()
            if decoded:
                seq_name = decoded

    n = min(len(bases), len(peak_locs))
    bases = bases[:n]
    peak_locs = peak_locs[:n]
    qualities = (qualities + [20] * n)[:n]
    return ChromatogramData(seq_name, traces, bases, peak_locs, qualities)


def _scf_delta_decode(vals: list[int], bit_mask: int) -> list[int]:
    out = list(vals)
    for _ in range(2):
        acc = 0
        for i, v in enumerate(out):
            acc = (acc + v) & bit_mask
            out[i] = acc
    return out


def parse_scf(raw: bytes, fallback_name: str) -> ChromatogramData:
    if len(raw) < 128 or raw[:4] != b".scf":
        raise ValueError("Invalid SCF (.scf) file header.")

    (
        _,
        samples,
        samples_off,
        bases_cnt,
        _,
        _,
        bases_off,
        _,
        _,
        ver_bytes,
        sample_size,
        _,
    ) = struct.unpack(">4sIIIIIIII4sII", raw[:48])

    version = float(ver_bytes.decode("ascii", errors="replace").strip("\x00") or "3.0")
    fmt_char = "H" if sample_size == 2 else "B"
    mask = 0xFFFF if sample_size == 2 else 0xFF
    traces: dict[str, list[int]] = {"A": [], "C": [], "G": [], "T": []}

    if version >= 3.0:
        ch_bytes = samples * sample_size
        for idx, base in enumerate(("A", "C", "G", "T")):
            start = samples_off + idx * ch_bytes
            chunk = raw[start : start + ch_bytes]
            cnt = len(chunk) // sample_size
            vals = list(struct.unpack(f">{cnt}{fmt_char}", chunk[: cnt * sample_size]))
            traces[base] = _scf_delta_decode(vals, mask)

        p_off = bases_off
        peak_locs = list(struct.unpack(f">{bases_cnt}I", raw[p_off : p_off + bases_cnt * 4]))
        p_off += bases_cnt * 4
        prob_a = list(raw[p_off : p_off + bases_cnt])
        p_off += bases_cnt
        prob_c = list(raw[p_off : p_off + bases_cnt])
        p_off += bases_cnt
        prob_g = list(raw[p_off : p_off + bases_cnt])
        p_off += bases_cnt
        prob_t = list(raw[p_off : p_off + bases_cnt])
        p_off += bases_cnt
        bases = list(raw[p_off : p_off + bases_cnt].decode("ascii", errors="replace").upper())
        qualities = [
            max(prob_a[i], prob_c[i], prob_g[i], prob_t[i]) for i in range(len(bases))
        ]
    else:
        stride = 4 * sample_size
        for i in range(samples):
            off = samples_off + i * stride
            if off + stride > len(raw):
                break
            a, c, g, t = struct.unpack(f">4{fmt_char}", raw[off : off + stride])
            traces["A"].append(a)
            traces["C"].append(c)
            traces["G"].append(g)
            traces["T"].append(t)

        peak_locs, bases, qualities = [], [], []
        for i in range(bases_cnt):
            off = bases_off + i * 12
            if off + 12 > len(raw):
                break
            pk, pa, pc, pg, pt, b_ch = struct.unpack(">IBBBBc", raw[off : off + 9])
            peak_locs.append(pk)
            bases.append(b_ch.decode("ascii", errors="replace").upper())
            qualities.append(max(pa, pc, pg, pt))

    return ChromatogramData(fallback_name, traces, bases, peak_locs, qualities)


def encode_scf_v3(chrom: ChromatogramData) -> bytes:
    n_samples = chrom.num_samples
    n_bases = len(chrom.bases)
    header_size = 128
    samples_offset = header_size
    sample_size = 2
    bases_offset = samples_offset + 4 * n_samples * sample_size

    encoded_channels = bytearray()
    for ch in ("A", "C", "G", "T"):
        arr = (chrom.traces.get(ch, []) + [0] * n_samples)[:n_samples]
        d1 = [0] * n_samples
        prev = 0
        for i, v in enumerate(arr):
            v16 = max(0, min(65535, int(v)))
            d1[i] = (v16 - prev) & 0xFFFF
            prev = v16
        d2 = [0] * n_samples
        prev = 0
        for i, v in enumerate(d1):
            d2[i] = (v - prev) & 0xFFFF
            prev = v
        encoded_channels.extend(struct.pack(f">{n_samples}H", *d2))

    peaks_bin = struct.pack(f">{n_bases}I", *[max(0, p) for p in chrom.peak_locs])
    pa, pc, pg, pt = bytearray(), bytearray(), bytearray(), bytearray()
    for i, b in enumerate(chrom.bases):
        q = max(0, min(255, chrom.qualities[i] if i < len(chrom.qualities) else 30))
        pa.append(q if b == "A" else 0)
        pc.append(q if b == "C" else 0)
        pg.append(q if b == "G" else 0)
        pt.append(q if b == "T" else 0)
    bases_bin = "".join(chrom.bases).encode("ascii", errors="replace")
    spare_bin = b"\x00" * (n_bases * 3)

    trim_r = chrom.trim_right if chrom.trim_right is not None else n_bases
    comments = b"PROG=PyBioEdit\n"
    comments_offset = (
        bases_offset + len(peaks_bin) + 4 * n_bases + len(bases_bin) + len(spare_bin)
    )

    header = struct.pack(
        ">4sIIIIIIII4sII",
        b".scf",
        n_samples,
        samples_offset,
        n_bases,
        chrom.trim_left,
        n_bases - trim_r,
        bases_offset,
        len(comments),
        comments_offset,
        b"3.00",
        sample_size,
        0,
    ).ljust(128, b"\x00")
    return header + encoded_channels + peaks_bin + pa + pc + pg + pt + bases_bin + spare_bin + comments


def load_chromatogram_file(path: str) -> ChromatogramData:
    with open(path, "rb") as fh:
        raw = fh.read()
    base_name = os.path.splitext(os.path.basename(path))[0]
    if raw[:4] == b"ABIF":
        return parse_abif(raw, base_name)
    if raw[:4] == b".scf":
        return parse_scf(raw, base_name)
    raise ValueError("Unsupported trace format (expected ABIF .ab1/.abi or Staden .scf).")


def build_demo_chromatogram() -> ChromatogramData:
    seq = "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAG"
    step = 12
    n_samples = (len(seq) + 2) * step
    traces = {
        "A": [12] * n_samples,
        "C": [10] * n_samples,
        "G": [14] * n_samples,
        "T": [11] * n_samples,
    }
    peak_locs: list[int] = []
    qualities: list[int] = []

    for idx, base in enumerate(seq):
        center = (idx + 1) * step
        peak_locs.append(center)
        amp = 950 if idx not in (19, 20) else 540
        qualities.append(42 if idx != 20 else 16)
        for dx in range(-6, 7):
            s_idx = center + dx
            if 0 <= s_idx < n_samples:
                gauss = int(amp * math.exp(-(dx * dx) / 7.5))
                traces[base][s_idx] += gauss
                if idx == 20:
                    traces["A"][s_idx] += int(510 * math.exp(-(dx * dx) / 7.5))

    return ChromatogramData("HBB_Exon1_Forward.ab1", traces, list(seq), peak_locs, qualities)
