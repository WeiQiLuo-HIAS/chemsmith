"""Chemical rich-text parser producing multi-span <s> runs with Symbol-font Greek."""

from __future__ import annotations

import math
import re
from typing import Any, Dict, List, Optional, Tuple


_UNICODE_GREEK_TO_SYMBOL = {
    "α": "a",
    "β": "b",
    "γ": "g",
    "δ": "d",
    "ε": "e",
    "ζ": "z",
    "η": "h",
    "θ": "q",
    "κ": "k",
    "λ": "l",
    "μ": "m",
    "ν": "n",
    "ξ": "x",
    "π": "p",
    "ρ": "r",
    "σ": "s",
    "τ": "t",
    "φ": "f",
    "χ": "c",
    "ψ": "y",
    "ω": "w",
    "Α": "A",
    "Β": "B",
    "Γ": "G",
    "Δ": "D",
    "Θ": "Q",
    "Λ": "L",
    "Ξ": "X",
    "Π": "P",
    "Σ": "S",
    "Φ": "F",
    "Ψ": "Y",
    "Ω": "W",
}

_CHEM_DIGIT_SPLIT_RE = re.compile(r"([A-Za-z0-9\)\'\-\+]+)")


def _resolve_color_idx(color_spec: Any, style: Optional[Dict[str, Any]], default: int = 3) -> int:
    if isinstance(color_spec, int):
        return color_spec
    if isinstance(color_spec, str) and style:
        cidx = style.get("color_indices", {}).get(color_spec)
        if cidx is not None:
            return int(cidx)
    return default


_UNICODE_SUBSCRIPT_MAP = {
    "\u2080": "0", "\u2081": "1", "\u2082": "2", "\u2083": "3", "\u2084": "4",
    "\u2085": "5", "\u2086": "6", "\u2087": "7", "\u2088": "8", "\u2089": "9",
    "\u208a": "+", "\u208b": "-", "\u208c": "=", "\u208d": "(", "\u208e": ")",
    "\u2090": "a", "\u2091": "e", "\u2092": "o", "\u2093": "x", "\u2095": "h",
    "\u2096": "k", "\u2097": "l", "\u2098": "m", "\u2099": "n", "\u209a": "p",
    "\u209b": "s", "\u209c": "t", "\u1d62": "i", "\u1d63": "r", "\u1d64": "u",
    "\u1d65": "v", "\u2c7c": "j",
}

_UNICODE_SUPERSCRIPT_MAP = {
    "\u2070": "0", "\u00b9": "1", "\u00b2": "2", "\u00b3": "3", "\u2074": "4",
    "\u2075": "5", "\u2076": "6", "\u2077": "7", "\u2078": "8", "\u2079": "9",
    "\u207a": "+", "\u207b": "-", "\u207c": "=", "\u207d": "(", "\u207e": ")",
    "\u1d43": "a", "\u1d47": "b", "\u1d9c": "c", "\u1d48": "d", "\u1d49": "e",
    "\u1da0": "f", "\u1d4d": "g", "\u02b0": "h", "\u2071": "i", "\u02b2": "j",
    "\u1d4f": "k", "\u02e1": "l", "\u1d50": "m", "\u207f": "n", "\u1d52": "o",
    "\u1d56": "p", "\u02b3": "r", "\u02e2": "s", "\u1d57": "t", "\u1d58": "u",
    "\u1d5b": "v", "\u02b7": "w", "\u02e3": "x", "\u02b8": "y", "\u1dbb": "z",
}


def _split_greek(text: str, font_id: int, size: float, face: int, color_idx: int, symbol_font_id: int) -> List[Dict[str, Any]]:
    """Split Unicode Greek into Symbol-font runs and Unicode sub/superscripts into ChemDraw face=32/64 runs."""
    out: List[Dict[str, Any]] = []
    buf: List[str] = []
    cur_key: Optional[Tuple[bool, int]] = None  # (is_sym, eff_face)
    has_script_face = bool(face & (32 | 64))

    def flush():
        if buf and cur_key is not None:
            is_sym, eff_face = cur_key
            out.append({
                "text": "".join(buf),
                "font": symbol_font_id if is_sym else font_id,
                "size": size,
                "face": eff_face,
                "color_idx": color_idx,
            })
            buf.clear()

    for ch in text:
        mapped = _UNICODE_GREEK_TO_SYMBOL.get(ch)
        if mapped is not None:
            key = (True, face)
            ch_out = mapped
        elif (not has_script_face) and ch in _UNICODE_SUBSCRIPT_MAP:
            key = (False, face | 32)
            ch_out = _UNICODE_SUBSCRIPT_MAP[ch]
        elif (not has_script_face) and ch in _UNICODE_SUPERSCRIPT_MAP:
            key = (False, face | 64)
            ch_out = _UNICODE_SUPERSCRIPT_MAP[ch]
        else:
            key = (False, face)
            ch_out = ch
        if cur_key is not None and key != cur_key:
            flush()
        cur_key = key
        buf.append(ch_out)
    flush()
    return out


_SKIP_CHEM_TOKENS = re.compile(
    r"^(?:sp[123]|SN[12]|E[12](?:cb)?|pH\d+|pKa\d*|Cat\d+|No\d+|Entry\d*|Fig\d*|Scheme\d*|GM\d+|Neu5Ac|[CON]\d+\*?)$"
)

_CHEM_TOKEN_RE = re.compile(r"[A-Za-z0-9()=\u00b7*\-]+")
_NMR_ISOTOPE_RE = re.compile(
    r"(?<![A-Za-z0-9])(19(?=F\s+NMR\b)|13(?=C\s+NMR\b)|[12](?=H\s+NMR\b)|31(?=P\s+NMR\b)|15(?=N\s+NMR\b))"
)


def _auto_chem_subscripts(
    text: str,
    font_id: int,
    size: float,
    face: int,
    color_idx: int,
    symbol_font_id: int,
) -> List[Dict[str, Any]]:
    """Detect stoichiometric formula subscripts and NMR isotope superscripts without mangling locants."""
    if not text:
        return []
    out: List[Dict[str, Any]] = []
    script_ranges: List[Tuple[int, int, int]] = []  # (start, end, face_flag: 32=sub, 64=super)

    for nm in _NMR_ISOTOPE_RE.finditer(text):
        script_ranges.append((nm.start(1), nm.end(1), 64))

    from .label_truth import is_catalog_or_id_token

    for tm in _CHEM_TOKEN_RE.finditer(text):
        tok_raw = tm.group(0)
        if is_catalog_or_id_token(tok_raw):
            continue
        base_off = tm.start()
        # Process hyphen-separated segments (e.g. "O5-lone-pair", "CH2Cl2-solv") or "=" subparts ("CH=N2")
        for sm in re.finditer(r"[^=\-]+", tok_raw):
            seg = sm.group(0)
            seg_off = base_off + sm.start()
            tail_after_seg = text[seg_off + len(seg):]
            has_digit = any(ch.isdigit() for ch in seg)
            has_rf = "Rf" in seg
            if not seg or seg[0].isdigit() or (not has_digit and not has_rf):
                continue
            if has_rf:
                for rm in re.finditer(r"R(f)(?![a-z])", seg):
                    script_ranges.append((seg_off + rm.start(1), seg_off + rm.end(1), 32))
            if not has_digit:
                continue
            if _SKIP_CHEM_TOKENS.match(seg):
                # Exception: N3 (azide) or N2 after '=' (CH=N2), or O2/N2 standalone gas (not O2-Ac / O2-lone-pair)
                is_eq_diazo = seg_off > 0 and text[seg_off - 1] == "=" and seg in ("N2", "CH2", "O2")
                is_azide = seg == "N3"
                is_diatomic_gas = seg in ("O2", "N2") and not tail_after_seg.startswith("-")
                if not (is_eq_diazo or is_azide or is_diatomic_gas):
                    continue
            # Also skip single-capital-letter + digit (like F1, S1, P1, H1) unless it is a valid halogen/gas (H2, F2, I2, N2, N3, O2)
            if re.match(r"^[A-Z]\d+$", seg) and seg not in ("H2", "F2", "I2", "N2", "N3", "O2"):
                continue
            # Inside formula token (e.g. K2CO3, B2pin2, I2, Br2, Cl2, C12H22O11, CH2Cl2, (CHOAc)2CH2OAc):
            for dm in re.finditer(
                r"(?:(?<=\))|(?<=[A-Z][a-z])|(?<=[A-Z])|(?<=pin)|(?<=Ar)|(?<=Alk))(\d+)",
                seg,
            ):
                d_s, d_e = dm.span(1)
                if d_s == 0:
                    continue
                after_d = seg[d_e:]
                full_tail = text[seg_off + d_e:]
                if re.match(r"^(?:h\b|M\b|eq|equiv|%|Å|°)", full_tail):
                    continue
                # Avoid subscripting if preceded by lowercase non-element suffix other than formula substituents (pin, Me, Et, Pr, Bu, Cy, Ph, Bn, Ar, Ac, Bz, Ts, Ms)
                if d_s >= 2 and seg[d_s - 1].islower():
                    pre2 = seg[max(0, d_s - 2):d_s]
                    if not (
                        pre2 in ("Cl", "Br", "Si", "Al", "Pd", "Pt", "Rh", "Ru", "Ir", "Ni", "Cu", "Zn", "Li", "Na", "Cs", "Fe", "Co", "Mn", "Mg", "Ca", "Sn", "Se", "Te", "Ge", "As", "Au", "Ag", "Hg", "Me", "Et", "Pr", "Bu", "Cy", "Ph", "Bn", "Ar", "Ac", "Bz", "Ts", "Ms", "Ns", "Tf", "CF", "BF")
                        or seg[:d_s].endswith("pin")
                    ):
                        continue
                # Must be followed by end, upper, ')', 'pin', '*', or branched isomer prefix like tBu/iPr/nBu/sBu
                if after_d and not (
                    after_d[0].isupper()
                    or after_d[0] in (")", "*", "·", "\u00b7")
                    or (after_d[0] == "(" and seg[d_s - 1] == ")")
                    or after_d.startswith("pin")
                    or (len(after_d) >= 2 and after_d[0] in ("t", "i", "n", "s") and after_d[1].isupper())
                ):
                    continue
                script_ranges.append((seg_off + d_s, seg_off + d_e, 32))

    script_ranges.sort()
    pos = 0
    for s0, s1, sflag in script_ranges:
        if s0 < pos:
            continue
        if s0 > pos:
            out.extend(_split_greek(text[pos:s0], font_id, size, face, color_idx, symbol_font_id))
        out.append({
            "text": text[s0:s1],
            "font": font_id,
            "size": size,
            "face": face | sflag,
            "color_idx": color_idx,
        })
        pos = s1
    if pos < len(text):
        out.extend(_split_greek(text[pos:], font_id, size, face, color_idx, symbol_font_id))
    return out


def _find_matching_brace(s: str, open_idx: int) -> int:
    depth = 0
    for i in range(open_idx, len(s)):
        if s[i] == "{":
            depth += 1
        elif s[i] == "}":
            depth -= 1
            if depth == 0:
                return i
    return -1


def parse_rich_text(
    spec: Any,
    *,
    default_color_idx: int = 3,
    default_size: float = 14.0,
    default_face: int = 0,
    label_font_id: int = 3,
    symbol_font_id: int = 7,
    style: Optional[Dict[str, Any]] = None,
    auto_chem: bool = True,
) -> List[Dict[str, Any]]:
    """Parse markdown/chem inline markup or explicit span dicts into ChemDraw <s> runs.

    Inline markup supported:
      **bold**, *italic*, _{sub}, ^{sup}, %^a / %^b, {sym:a}, {color:name|text}.
    Any Unicode Greek character (alpha, beta, ...) is mapped automatically to Symbol font ASCII.
    """
    if isinstance(spec, list):
        out: List[Dict[str, Any]] = []
        for item in spec:
            if not isinstance(item, dict):
                continue
            txt = str(item.get("text", ""))
            if not txt:
                continue
            font_id = int(item.get("font", label_font_id))
            sz = float(item.get("size", default_size))
            fc = int(item.get("face", default_face))
            cidx = _resolve_color_idx(item.get("color_idx", item.get("color")), style, default_color_idx)
            if font_id == symbol_font_id:
                out.append({"text": txt, "font": symbol_font_id, "size": sz, "face": fc, "color_idx": cidx})
            else:
                out.extend(_split_greek(txt, font_id, sz, fc, cidx, symbol_font_id))
        return out

    raw = str(spec or "")
    if not raw:
        return []

    spans: List[Dict[str, Any]] = []

    def emit_plain(chunk: str, cur_face: int, cur_col: int) -> None:
        if not chunk:
            return
        if auto_chem:
            spans.extend(_auto_chem_subscripts(chunk, label_font_id, default_size, cur_face, cur_col, symbol_font_id))
        else:
            spans.extend(_split_greek(chunk, label_font_id, default_size, cur_face, cur_col, symbol_font_id))

    def walk(s: str, cur_face: int, cur_col: int) -> None:
        i = 0
        plain: List[str] = []
        n = len(s)
        while i < n:
            if s.startswith("**", i):
                end = s.find("**", i + 2)
                if end != -1:
                    emit_plain("".join(plain), cur_face, cur_col)
                    plain.clear()
                    walk(s[i + 2:end], cur_face | 1, cur_col)
                    i = end + 2
                    continue
            if s[i] == "*" and (i == 0 or not s[i - 1].isalnum()):
                end = s.find("*", i + 1)
                if end != -1 and end > i + 1 and s[i + 1] != " " and s[end - 1] != " ":
                    emit_plain("".join(plain), cur_face, cur_col)
                    plain.clear()
                    walk(s[i + 1:end], cur_face | 2, cur_col)
                    i = end + 1
                    continue
            if s.startswith("_{", i):
                end = _find_matching_brace(s, i + 1)
                if end != -1:
                    emit_plain("".join(plain), cur_face, cur_col)
                    plain.clear()
                    walk(s[i + 2:end], cur_face | 32, cur_col)
                    i = end + 1
                    continue
            if s.startswith("^{", i):
                end = _find_matching_brace(s, i + 1)
                if end != -1:
                    emit_plain("".join(plain), cur_face, cur_col)
                    plain.clear()
                    walk(s[i + 2:end], cur_face | 64, cur_col)
                    i = end + 1
                    continue
            if s.startswith("{sym:", i):
                end = _find_matching_brace(s, i)
                if end != -1:
                    emit_plain("".join(plain), cur_face, cur_col)
                    plain.clear()
                    sym_raw = s[i + 5:end]
                    _sym_macros = {"->": "\xae", "<-": "\xac", "<->": "\xab"}
                    sym_txt = _sym_macros.get(
                        sym_raw.strip(),
                        "".join(_UNICODE_GREEK_TO_SYMBOL.get(ch, ch) for ch in sym_raw),
                    )
                    spans.append({
                        "text": sym_txt,
                        "font": symbol_font_id,
                        "size": default_size,
                        "face": cur_face,
                        "color_idx": cur_col,
                    })
                    i = end + 1
                    continue
            if s.startswith("{color:", i):
                end = _find_matching_brace(s, i)
                if end != -1:
                    inner = s[i + 7:end]
                    if "|" in inner:
                        cname, body = inner.split("|", 1)
                        emit_plain("".join(plain), cur_face, cur_col)
                        plain.clear()
                        new_col = _resolve_color_idx(cname.strip(), style, cur_col)
                        walk(body, cur_face, new_col)
                        i = end + 1
                        continue
            if s[i] == "^" and i > 0 and s[i - 1] in ("%", ")", "d", "h", "r") and i + 1 < n and s[i + 1].isalpha():
                emit_plain("".join(plain), cur_face, cur_col)
                plain.clear()
                spans.append({
                    "text": s[i + 1],
                    "font": label_font_id,
                    "size": default_size,
                    "face": cur_face | 64,
                    "color_idx": cur_col,
                })
                i += 2
                continue
            plain.append(s[i])
            i += 1
        emit_plain("".join(plain), cur_face, cur_col)

    walk(raw, default_face, default_color_idx)

    # Merge adjacent spans with identical style
    merged: List[Dict[str, Any]] = []
    for sp in spans:
        if (
            merged
            and merged[-1]["font"] == sp["font"]
            and merged[-1]["size"] == sp["size"]
            and merged[-1]["face"] == sp["face"]
            and merged[-1]["color_idx"] == sp["color_idx"]
        ):
            merged[-1]["text"] += sp["text"]
        else:
            merged.append(sp)
    return merged


def estimate_spans_width_height(spans: List[Dict[str, Any]], default_size: float = 14.0) -> Tuple[float, float]:
    """Estimate multi-line bounding width and height (pt) for parsed spans."""
    if not spans:
        return (0.0, 0.0)
    lines_w: List[float] = [0.0]
    max_sz = max((float(sp.get("size", default_size)) for sp in spans), default=default_size)
    for sp in spans:
        sz = float(sp.get("size", default_size))
        fc = int(sp.get("face", 0))
        scale = 0.68 if ((fc & 96) in (32, 64)) else 1.0
        parts = str(sp.get("text", "")).split("\n")
        for idx_p, part in enumerate(parts):
            if idx_p > 0:
                lines_w.append(0.0)
            lines_w[-1] += len(part) * 0.56 * sz * scale
    w = max(max(lines_w), 0.55 * max_sz)
    n_lines = max(1, len(lines_w))
    h = 0.86 * max_sz + (n_lines - 1) * 1.18 * max_sz
    return w, h


def estimate_spans_bbox(
    spans: List[Dict[str, Any]],
    x: float,
    y: float,
    justification: str = "Center",
    default_size: float = 14.0,
) -> Tuple[float, float, float, float]:
    """Estimate (x0, y0, x1, y1) page-space bbox for a rich-text <t> caption anchored at (x, y)."""
    w, h = estimate_spans_width_height(spans, default_size=default_size)
    max_sz = max((float(sp.get("size", default_size)) for sp in spans), default=default_size)
    top = y - 0.72 * max_sz
    bottom = top + h
    j = (justification or "Left").lower()
    if j == "right":
        return (x - w, top, x, bottom)
    if j == "center":
        return (x - 0.5 * w, top, x + 0.5 * w, bottom)
    return (x, top, x + w, bottom)


_LEFT_CHEM_LABEL_FLIPS: Dict[str, str] = {
    # Halogens / fluoroalkyl / substituted methylenes
    "CF3": "F3C",
    "CCl3": "Cl3C",
    "CBr3": "Br3C",
    "CI3": "I3C",
    "CHF2": "F2HC",
    "CF2H": "F2HC",
    "CH2F": "FH2C",
    "CH2CF3": "F3CCH2",
    "CH2Cl": "ClH2C",
    "CH2Br": "BrH2C",
    "CH2I": "IH2C",
    "CH2OH": "HOH2C",
    "CH2OBn": "BnOH2C",
    "CH2OAc": "AcOH2C",
    "CH2OBz": "BzOH2C",
    "CH2OMe": "MeOH2C",
    "CH2OTBS": "TBSOH2C",
    "CH2OTBDPS": "TBDPSOH2C",
    "CF2CF3": "F3CF2C",
    "C2F5": "F5C2",
    # Gold / organometallic / phosphine / silicon / tin / boron
    "AuPPh3": "Ph3PAu",
    "AuCl": "ClAu",
    "AuBr": "BrAu",
    "AuNTf2": "Tf2NAu",
    "AuOTf": "TfOAu",
    "PPh3": "Ph3P",
    "PCy3": "Cy3P",
    "PMe3": "Me3P",
    "PEt3": "Et3P",
    "PBu3": "Bu3P",
    "PtBu3": "tBu3P",
    "P(O)(OEt)2": "(EtO)2(O)P",
    "P(O)(OMe)2": "(MeO)2(O)P",
    "P(O)Ph2": "Ph2(O)P",
    "PO(OEt)2": "(EtO)2OP",
    "PO(OMe)2": "(MeO)2OP",
    "PH2": "H2P",
    "SiMe3": "Me3Si",
    "SiEt3": "Et3Si",
    "SiPh3": "Ph3Si",
    "SiiPr3": "iPr3Si",
    "SiMe2tBu": "tBuMe2Si",
    "SnBu3": "Bu3Sn",
    "SnMe3": "Me3Sn",
    "SnPh3": "Ph3Sn",
    "B(OH)2": "(HO)2B",
    "BF3K": "F3BK",
    "BF3-": "F3B-",
    # Oxygen / alkoxy / ester / silyl ether / sulfonate
    "OH": "HO",
    "OMe": "MeO",
    "OEt": "EtO",
    "OPr": "PrO",
    "OnPr": "nPrO",
    "OiPr": "iPrO",
    "OBu": "BuO",
    "OtBu": "tBuO",
    "OBn": "BnO",
    "OAc": "AcO",
    "OBz": "BzO",
    "OPiv": "PivO",
    "OLev": "LevO",
    "OTf": "TfO",
    "OTs": "TsO",
    "OMs": "MsO",
    "ONs": "NsO",
    "OTMS": "TMSO",
    "OTES": "TESO",
    "OTBS": "TBSO",
    "OTBDMS": "TBDMSO",
    "OTBDPS": "TBDPSO",
    "OTIPS": "TIPSO",
    "OPMB": "PMBO",
    "OMOM": "MOMO",
    "ONap": "NapO",
    "OMp": "MpO",
    "OAllyl": "AllylO",
    "OAll": "AllO",
    "OABz": "ABzO",
    "OPh": "PhO",
    "OAr": "ArO",
    "OR": "RO",
    "OR'": "R'O",
    "OPG": "PGO",
    "OPg": "PgO",
    "OCF3": "F3CO",
    "OCCl3": "Cl3CO",
    # Sulfur / sulfonyl
    "SH": "HS",
    "SMe": "MeS",
    "SEt": "EtS",
    "SPr": "PrS",
    "SiPr": "iPrS",
    "StBu": "tBuS",
    "SPh": "PhS",
    "STol": "TolS",
    "SBn": "BnS",
    "SAr": "ArS",
    "SR": "RS",
    "SCF3": "F3CS",
    "SF5": "F5S",
    "SO2Ph": "PhO2S",
    "SO2Me": "MeO2S",
    "SO2Tol": "TolO2S",
    "SO2CF3": "F3CO2S",
    "SO2Ar": "ArO2S",
    "SO2R": "RO2S",
    "SO3H": "HO3S",
    "SO3Na": "NaO3S",
    # Nitrogen / nitro / cyano / amide / carbamate
    "NO2": "O2N",
    "NO": "ON",
    "CN": "NC",
    "NH2": "H2N",
    "NMe2": "Me2N",
    "NEt2": "Et2N",
    "NiPr2": "iPr2N",
    "NBn2": "Bn2N",
    "NPh2": "Ph2N",
    "N(Me)2": "(Me)2N",
    "N(Et)2": "(Et)2N",
    "NHMe": "MeHN",
    "NHEt": "EtHN",
    "NHPh": "PhHN",
    "NHBn": "BnHN",
    "NHAc": "AcHN",
    "NHBoc": "BocHN",
    "NHCbz": "CbzHN",
    "NHFmoc": "FmocHN",
    "NHTs": "TsHN",
    "NHNs": "NsHN",
    "NHMs": "MsHN",
    "NHTroc": "TrocHN",
    "NHBz": "BzHN",
    "NHTFA": "TFAHN",
    "NHAlloc": "AllocHN",
    "NPhth": "PhthN",
    "NHR": "RHN",
    "NHPG": "PGHN",
    # Carbonyl / carboxyl / hydrocarbon stubs
    "CO2H": "HO2C",
    "COOH": "HOOC",
    "CO2Me": "MeO2C",
    "CO2Et": "EtO2C",
    "CO2Bn": "BnO2C",
    "CO2tBu": "tBuO2C",
    "CO2Ph": "PhO2C",
    "CO2R": "RO2C",
    "CO2-": "-O2C",
    "CO2Na": "NaO2C",
    "CO2K": "KO2C",
    "CHO": "OHC",
    "COMe": "MeOC",
    "COEt": "EtOC",
    "COPh": "PhOC",
    "COR": "ROC",
    "CONH2": "H2NOC",
    "CONMe2": "Me2NOC",
    "CONHR": "RHNOC",
    "CH3": "H3C",
    "CH2": "H2C",
    "CH": "HC",
    "CD3": "D3C",
    "CD2": "D2C",
    "NAc2": "Ac2N",
    "NBoc2": "Boc2N",
    "NBn2": "Bn2N",
    "NMe2": "Me2N",
    "NEt2": "Et2N",
    "SO2Ph": "PhO2S",
    "OSO2Ph": "PhO2SO",
    "NHSO2Ph": "PhO2SHN",
}

_PRESERVE_LTR_CHEM_LABELS = {
    "UDP", "GDP", "CMP", "ATP", "ADP", "AMP", "NAD", "NADH", "CoA",
    "Dipp", "Mes", "All", "Allyl", "Bpin", "N3", "N2", "NC",
    "Me", "Et", "Pr", "iPr", "nPr", "Bu", "tBu", "sBu", "iBu",
    "Ph", "Bn", "Ar", "Cy", "Tol", "Ts", "Ms", "Ns", "Tf",
    "Ac", "Bz", "Piv", "Lev", "Boc", "Cbz", "Fmoc", "Troc", "Alloc",
    "PMB", "MOM", "Nap", "Mp", "TMS", "TES", "TBS", "TBDMS", "TBDPS", "TIPS",
    "Phth", "PG", "LG", "Nu", "R", "X", "M", "L", "Z", "E", "G", "D", "T",
    "Man", "Glc", "Gal", "Fuc", "Rha", "Xyl", "Rib", "Ara", "Sia", "Neu5Ac", "Kdo",
    "GlcNAc", "GalNAc", "ManNAc",
}

_TWO_LETTER_ELEMENTS = {
    "He", "Li", "Be", "Ne", "Na", "Mg", "Al", "Si", "Cl", "Ar",
    "Ca", "Sc", "Ti", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Zr", "Nb",
    "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb",
    "Te", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm",
    "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf",
    "Ta", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi",
    "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "Np", "Pu",
    "Og",
}

_PHOSPHINE_SUB_RE = re.compile(
    r"^P(\([^()]+\)\d*|(?:Me|Et|Pr|iPr|nPr|Bu|tBu|Cy|Ph|Ar|Tol|Bn|R)\d+)$"
)


def _looks_like_sub_tail(rest: str) -> bool:
    if not rest or rest[0].isdigit():
        return False
    if rest[0].isupper() or rest[0] == "(":
        return True
    return len(rest) >= 2 and rest[0] in ("t", "i", "n", "s", "o", "m", "p") and rest[1].isupper()


_ALREADY_REVERSED_CHEM_LABELS = frozenset(_LEFT_CHEM_LABEL_FLIPS.values()) | frozenset({
    "PGO", "PgO", "THPO", "FmocO", "BocO", "CbzO", "AllocO", "TrocO", "nBuO",
    "OHC", "ON", "O2N", "NC", "HO", "HS", "H2N", "H3C", "F3C", "Cl3C", "BnO",
    "Ph3P", "Ph3PAu", "PhthN", "ArO", "RO", "R'O", "TolS", "PhS", "MeS", "EtS", "ArS", "RS",
})


def flip_left_chem_label(label: str) -> str:
    """Flip chemical substituent / organometallic formula for left-attached display (idempotent: CF3->F3C, OPG->PGO, OBn->BnO)."""
    s = str(label or "").strip()
    if not s or len(s) < 2:
        return label
    if s in _PRESERVE_LTR_CHEM_LABELS or s in _TWO_LETTER_ELEMENTS or s in _ALREADY_REVERSED_CHEM_LABELS:
        return s
    if s in _LEFT_CHEM_LABEL_FLIPS:
        return _LEFT_CHEM_LABEL_FLIPS[s]
    # Generic placeholder tokens like R1, R', X2 stay untouched
    if re.match(r"^[RXLZMYEDG](?:\d+|['\u2032]+)$", s):
        return s

    # Au + ligand (e.g. AuPPh3 -> Ph3PAu, AuP(tBu)3 -> (tBu)3PAu, AuL -> LAu)
    if s.startswith("Au") and len(s) >= 3 and not s.endswith("Au"):
        lig = s[2:]
        if _looks_like_sub_tail(lig):
            flipped_lig = flip_left_chem_label(lig)
            return flipped_lig + "Au"

    # Phosphine P + ligands (e.g. P(tBu)3 -> (tBu)3P, PAr3 -> Ar3P, PR3 -> R3P)
    m_p = _PHOSPHINE_SUB_RE.match(s)
    if m_p:
        return m_p.group(1) + "P"

    # SO2 + substituent (e.g. SO2Ar -> ArO2S)
    if s.startswith("SO2") and len(s) >= 4 and not s.endswith("S"):
        rest = s[3:]
        if _looks_like_sub_tail(rest):
            return _LEFT_CHEM_LABEL_FLIPS.get(rest, rest) + "O2S"

    # OSO2 + substituent (e.g. OSO2Ar -> ArO2SO)
    if s.startswith("OSO2") and len(s) >= 5 and not s.endswith("O"):
        rest = s[4:]
        if _looks_like_sub_tail(rest):
            return _LEFT_CHEM_LABEL_FLIPS.get(rest, rest) + "O2SO"

    # N + di-substituted protecting/alkyl group ending in 2 (e.g. NAc2 -> Ac2N, NPG2 -> PG2N)
    if s.startswith("N") and len(s) >= 4 and s.endswith("2") and not s.startswith("NH") and not s.endswith("N"):
        rest = s[1:-1]
        if _looks_like_sub_tail(rest):
            return _LEFT_CHEM_LABEL_FLIPS.get(rest, rest) + "2N"

    # CO2 + substituent (e.g. CO2iPr -> iPrO2C)
    if s.startswith("CO2") and len(s) >= 4 and not s.endswith("C"):
        rest = s[3:]
        if _looks_like_sub_tail(rest):
            return _LEFT_CHEM_LABEL_FLIPS.get(rest, rest) + "O2C"

    # Si / Sn + substituents (e.g. SiR3 -> R3Si, SnR3 -> R3Sn)
    for m_pre in ("Si", "Sn"):
        if s.startswith(m_pre) and len(s) >= 3 and not s.endswith(m_pre):
            rest = s[2:]
            if _looks_like_sub_tail(rest):
                return rest + m_pre

    # NH + substituent (e.g. NHR -> RHN, NHPG -> PGHN, NHCO2Me -> ...)
    if s.startswith("NH") and len(s) >= 3 and not s.endswith(("N", "HN")):
        rest = s[2:]
        if _looks_like_sub_tail(rest):
            return _LEFT_CHEM_LABEL_FLIPS.get(rest, rest) + "HN"

    # O + substituent (e.g. OR -> RO, OAr -> ArO, OPG -> PGO, OCF3 -> F3CO, OR1 -> R1O)
    if s[0] == "O" and not s.startswith(("Os", "Og")) and not s.endswith("O"):
        rest = s[1:]
        if _looks_like_sub_tail(rest):
            return _LEFT_CHEM_LABEL_FLIPS.get(rest, rest) + "O"

    # S + substituent (e.g. SR -> RS, SAr -> ArS, SCF3 -> F3CS)
    if s[0] == "S" and not s.startswith(("Sc", "Se", "Si", "Sm", "Sn", "Sr", "Sb", "Sg")) and not s.endswith("S"):
        rest = s[1:]
        if _looks_like_sub_tail(rest):
            return _LEFT_CHEM_LABEL_FLIPS.get(rest, rest) + "S"

    # CH2 + substituent (e.g. CH2OTIPS -> TIPSOH2C)
    if s.startswith("CH2") and len(s) >= 4 and not s.endswith(("C", "CH2")):
        rest = s[3:]
        if _looks_like_sub_tail(rest):
            return flip_left_chem_label(rest) + "H2C"

    return s


def flip_prefix_oxygen_label(label: str) -> str:
    """Flip oxygen-first substituent labels for left-side display (OPG->PGO, OR->RO, OR'->R'O)."""
    if not label or len(label) < 2:
        return label
    if label[0] == "O" and not label[1].isdigit() and not label.startswith(("Os", "Og")) and not label.endswith("O"):
        return label[1:] + "O"
    return label


_GENERIC_ATOM_SUB_RE = re.compile(r"(?<=[RXLZMYEDG])(\d+)|(?<=\))([nmxk])(?![a-z])")


def parse_atom_label(
    text: str,
    *,
    default_color_idx: int = 3,
    default_size: float = 14.0,
    label_font_id: int = 3,
    symbol_font_id: int = 7,
    style: Optional[Dict[str, Any]] = None,
) -> List[Dict[str, Any]]:
    """Parse GenericNickname/atom label text with chemical subscripts (CH2R, CF2R, R1, R1O)."""
    spans = parse_rich_text(
        text,
        default_color_idx=default_color_idx,
        default_size=default_size,
        default_face=0,
        label_font_id=label_font_id,
        symbol_font_id=symbol_font_id,
        style=style,
        auto_chem=True,
    )
    out: List[Dict[str, Any]] = []
    for sp in spans:
        fc = int(sp.get("face", 0))
        txt = str(sp.get("text", ""))
        if (fc & 96) or int(sp.get("font", label_font_id)) == symbol_font_id:
            out.append(sp)
            continue
        pos = 0
        for m in _GENERIC_ATOM_SUB_RE.finditer(txt):
            g_idx = 1 if m.group(1) is not None else 2
            st, en = m.span(g_idx)
            if st > pos:
                out.append({**sp, "text": txt[pos:st]})
            out.append({**sp, "text": m.group(g_idx), "face": fc | 32})
            pos = en
        if pos < len(txt):
            out.append({**sp, "text": txt[pos:]})
    return out


def resolve_atom_label_layout(
    node: Dict[str, Any],
    nbr_xs: List[float],
    bond_len: float = 25.2,
    label_size: float = 14.0,
) -> Tuple[str, str, float, float]:
    """Compute (display_text, justification, tx, ty) for an atom/GenericNickname label."""
    shown_lbl = str(node.get("custom_text") or node.get("explicit_label") or ("H" if int(node.get("element", 6)) == 1 else ""))
    x = float(node["x"])
    y = float(node["y"])
    dx_bond = (x - (sum(nbr_xs) / len(nbr_xs))) if nbr_xs else 0.0
    if dx_bond < -0.35:
        return (
            flip_left_chem_label(shown_lbl),
            "Right",
            x + 0.36 * label_size,
            y + 0.39 * label_size,
        )
    return (
        shown_lbl,
        "Left",
        x - 0.36 * label_size,
        y + 0.39 * label_size,
    )


SYMBOL_ASCII_TO_UNICODE: Dict[str, str] = {v: k for k, v in _UNICODE_GREEK_TO_SYMBOL.items()}
SYMBOL_ASCII_TO_UNICODE.update({
    "\xae": "→",
    "\xac": "←",
    "\xab": "↔",
    "\xb0": "°",
    "\xb1": "±",
    "\xa3": "≤",
    "\xb3": "≥",
    "\xb9": "≠",
    "\xbb": "≈",
    "\xb4": "×",
    "\xd7": "·",
    "\xae": "→",
    "\xac": "←",
    "\xab": "↔",
    "\xba": "≡",
})


def symbol_ascii_to_unicode(text: str) -> str:
    """Convert Symbol-font ASCII glyphs into Unicode for clean-room SVG/PNG display (never for CDXML)."""
    if not text:
        return text
    return "".join(SYMBOL_ASCII_TO_UNICODE.get(ch, ch) for ch in text)


def _heteroatom_h_on_left(
    x: float,
    y: float,
    nbr_xs: List[float],
    nbr_pts: Optional[List[Tuple[float, float]]] = None,
) -> bool:
    """Choose whether implicit H sits on the left ('HO'/'HP') or right ('OH'/'PH') using angular clearance."""
    if nbr_pts:
        nbr_angs = [math.atan2(ny - y, nx - x) for nx, ny in nbr_pts]
        min_right = min(abs((a + math.pi) % (2.0 * math.pi) - math.pi) for a in nbr_angs)
        min_left = min(abs(((a - math.pi) + math.pi) % (2.0 * math.pi) - math.pi) for a in nbr_angs)
        if abs(min_left - min_right) > 0.08:
            return min_left > min_right
    mean_dx = (x - (sum(nbr_xs) / len(nbr_xs))) if nbr_xs else 0.0
    return mean_dx < -0.5
