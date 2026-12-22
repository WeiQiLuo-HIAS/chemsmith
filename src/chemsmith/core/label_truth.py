"""Single Canvas Truth for chemical label layout, formula runs, and molecule visual frames.

Zero-circular-import pure core module shared by CDXML emission, clean-room VectorDoc
rendering, scene layout, visual bounding boxes, and Gate 2 geometry verification.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import re
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from .rich_text import (
    _UNICODE_GREEK_TO_SYMBOL,
    _heteroatom_h_on_left,
    _split_greek,
    estimate_spans_bbox,
    estimate_spans_width_height,
    flip_left_chem_label,
    parse_rich_text,
    symbol_ascii_to_unicode,
)


@dataclass(frozen=True)
class LabelRun:
    """Single formatted glyph run inside a resolved chemical label."""

    text: str
    script: str = "normal"  # "normal" | "sub" | "super"
    bold: bool = False
    italic: bool = False
    is_symbol: bool = False


@dataclass(frozen=True)
class ResolvedLabel:
    """Canonical resolved chemical label: display text, runs, alignment, and relative ink bbox."""

    raw_text: str
    display_text: str
    display_runs: List[LabelRun]
    justification: str  # "Left" | "Right" | "Center"
    ink_bbox: Tuple[float, float, float, float]  # (dx0, dy0, dx1, dy1) around node anchor (0, 0)
    anchor_offset: Tuple[float, float] = (0.0, 0.0)  # (tx - nx, ty - ny)


@dataclass(frozen=True)
class VisualFrame:
    """Invariant structural core frame + exact rendered ink bounds of an assembled molecule."""

    core_anchor: Tuple[float, float]
    core_bbox: Tuple[float, float, float, float]
    ink_bbox: Tuple[float, float, float, float]
    ink_extents: Tuple[float, float, float, float]  # (left, right, top, bottom) >= 0 from core_anchor


_FORMULA_SKIP_WORDS = re.compile(
    r"^(?:sp[123]|SN[12]|E[12](?:cb)?|pH\d+|pKa\d*|Cat\d+|No\d+|Entry\d*|Fig\d*|Scheme\d*|Neu5Ac)$"
)

_FORMULA_METAL_CATIONS: Set[str] = {
    "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi", "Y", "Zr", "Nb",
    "Mo", "Ru", "Rh", "Pd", "Ag", "Cd", "La", "Ce", "Pr", "Nd",
    "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
}

_FORMULA_CHARGE_END_DELIMS = set(" \t\r\n,;/)]}")

_LEADING_ANION_PREFIXES = frozenset({"-O2C", "-O3S", "-O2S", "-OTf", "\u2212O2C", "\u2212O3S"})

_RICH_MARKUP_RE = re.compile(r"(\*\*|(?<![A-Za-z0-9])\*[^\s*].*?\*|[_^]\{|\{sym:|\{color:)")

_HETERO_PT_SYMS: Dict[int, str] = {
    1: "H", 5: "B", 7: "N", 8: "O", 9: "F",
    14: "Si", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I",
}

_HETERO_VAL_SHELLS: Dict[int, Tuple[int, ...]] = {
    1: (1,), 5: (3,), 6: (4,), 7: (3,), 8: (2,), 9: (1,),
    13: (3,), 14: (4,), 15: (3, 5), 16: (2, 4, 6), 17: (1,),
    31: (3,), 33: (3, 5), 34: (2, 4, 6), 35: (1,), 53: (1,),
}


_CATALOG_ID_TOKEN_RE = re.compile(
    r"^(?:"
    r"[A-Za-z0-9]{1,8}-\d{2,}(?:-[A-Za-z0-9]+)*"  # C7B-0017, B2A-0046, A1-02, EXP-2025-01, S12-003
    r"|\d{2,7}-\d{2}-\d"                          # CAS numbers like 68-12-2, 210537-32-9
    r"|(?:CAS|LOT|CAT|SKU|EXP|BATCH|SAMPLE|ID|NO)[A-Za-z]*\d{2,}(?:-[A-Za-z0-9]+)*"
    r")$",
    re.IGNORECASE,
)


def is_catalog_or_id_token(token: str) -> bool:
    """Return True if token looks like a lab inventory code, catalog/lot number, sample ID, or CAS number."""
    t = str(token or "").strip("()[]{},.;:'\"#")
    if not t:
        return False
    # Strip optional leading CJK inventory prefix such as 柜C7B-0017 / 货号A1-02
    t_ascii = re.sub(r"^[\u4e00-\u9fff]+", "", t)
    if not t_ascii:
        return False
    return bool(_CATALOG_ID_TOKEN_RE.match(t_ascii))


def split_formula_segments(text: str) -> List[Tuple[str, str]]:
    """Split a chemical formula / CDXML Formula (face=96) string into (chunk, script) tuples.

    Handles:
      - Stoichiometric digits after letters or closing brackets (`)`, `]`, `}`) -> `"sub"`
      - Markush repeat variables (`n`, `m`, `x`, `k`) immediately after `)` / `]` -> `"sub"`
      - Perfluoroalkyl `f` in `Rf` -> `"sub"`
      - Trailing ionic charges (`BF4-`, `NH3+`, `H+`, `OH-`, `O2-`) -> `"super"`
      - Bracket & metal multivalent charges (`Cu2+`, `Fe3+`, `[PdCl4]2-`) -> `"super"`
      - Leading left-flipped anion charge (`-O2C`, `-O3S`) -> `"super"`
      - Preserves lab catalog/inventory/sample/CAS IDs (e.g. `C7B-0017`, `EXP-2025-01`) verbatim.
    """
    if not text:
        return []
    n = len(text)
    raw_parts: List[Tuple[str, str]] = []
    i = 0

    def _tok_word_at(idx: int) -> str:
        s0 = idx
        while s0 > 0 and text[s0 - 1].isalnum():
            s0 -= 1
        e0 = idx
        while e0 < n and text[e0].isalnum():
            e0 += 1
        return text[s0:e0]

    def _hyphen_tok_at(idx: int) -> str:
        s0 = idx
        while s0 > 0 and (text[s0 - 1].isalnum() or text[s0 - 1] == "-"):
            s0 -= 1
        e0 = idx
        while e0 < n and (text[e0].isalnum() or text[e0] == "-"):
            e0 += 1
        return text[s0:e0]

    def _is_charge_end(pos_after: int) -> bool:
        return pos_after >= n or text[pos_after] in _FORMULA_CHARGE_END_DELIMS

    if text in _LEADING_ANION_PREFIXES:
        raw_parts.append((text[0], "super"))
        i = 1

    while i < n:
        ch = text[i]
        # 1. Digit sequence: check bracket/metal multivalent charge first, else formula subscript
        if ch.isdigit():
            j = i
            while j < n and text[j].isdigit():
                j += 1
            prev_ch = text[i - 1] if i > 0 else ""
            # 1a. Bracket multivalent charge like [PdCl4]2- or [Fe(CN)6]3-
            if (
                prev_ch in ")]}"
                and j < n
                and text[j] in "+-\u2212"
                and _is_charge_end(j + 1)
            ):
                raw_parts.append((text[i:j + 1], "super"))
                i = j + 1
                continue
            # 1b. Single metal cation multivalent charge like Cu2+, Fe3+, Mg2+, Pd2+
            if (
                prev_ch.isalpha()
                and j < n
                and text[j] in "+-\u2212"
                and _is_charge_end(j + 1)
            ):
                w_start = i
                while w_start > 0 and text[w_start - 1].isalpha():
                    w_start -= 1
                prefix_word = text[w_start:i]
                if (
                    prefix_word in _FORMULA_METAL_CATIONS
                    and (w_start == 0 or text[w_start - 1] in " \t\r\n,;/(+-\u2212\u00b7\u2022[")
                ):
                    raw_parts.append((text[i:j + 1], "super"))
                    i = j + 1
                    continue
            # 1c. Formula subscript digit(s) after letter or closing delimiter
            if prev_ch and (prev_ch.isalpha() or prev_ch in ")]}"):
                tok_w = _tok_word_at(i)
                full_htok = _hyphen_tok_at(i)
                if not _FORMULA_SKIP_WORDS.match(tok_w) and not is_catalog_or_id_token(full_htok):
                    raw_parts.append((text[i:j], "sub"))
                    i = j
                    continue
            raw_parts.append((text[i:j], "normal"))
            i = j
            continue

        # 2. Markush repeat variable after closing paren/bracket: (OR)n, (OPG)n, (CH2)m
        if (
            ch in "nmxk"
            and i > 0
            and text[i - 1] in ")]"
            and (i + 1 >= n or not text[i + 1].isalpha())
        ):
            raw_parts.append((ch, "sub"))
            i += 1
            continue

        # 3. Perfluoroalkyl Rf -> R + sub f
        if (
            ch == "f"
            and i > 0
            and text[i - 1] == "R"
            and (i < 2 or not text[i - 2].isalpha())
            and (i + 1 >= n or not text[i + 1].islower())
        ):
            raw_parts.append((ch, "sub"))
            i += 1
            continue

        # 4. Trailing ionic charge '+' / '-' / '−' (e.g. NH3+, BF4-, H+, OH-, O2-)
        if ch in "+-\u2212" and i > 0 and (text[i - 1].isalnum() or text[i - 1] in ")]}"):
            j = i
            while j < n and text[j] == ch:
                j += 1
            if _is_charge_end(j):
                raw_parts.append((text[i:j], "super"))
                i = j
                continue

        raw_parts.append((ch, "normal"))
        i += 1

    merged: List[Tuple[str, str]] = []
    for chunk, scr in raw_parts:
        if merged and merged[-1][1] == scr:
            merged[-1] = (merged[-1][0] + chunk, scr)
        else:
            merged.append((chunk, scr))
    return merged


def estimate_char_width(ch: str, eff_size: float) -> float:
    """Single canonical sans-serif character advance width matching vector_doc glyph metrics."""
    if ch == "W":
        return 0.94 * eff_size
    if ch == "M":
        return 0.86 * eff_size
    if ch in "OQGD":
        return 0.80 * eff_size
    if ch in "NHCBKRUAX":
        return 0.72 * eff_size
    if ch in "SPEFTVYZ":
        return 0.66 * eff_size
    if ch in "()[]{}":
        return 0.44 * eff_size
    if ch in "Ilij1'.,|:; ":
        return 0.32 * eff_size
    if ord(ch) >= 0x2E80:
        return 1.00 * eff_size
    if ch.isupper():
        return 0.68 * eff_size
    return 0.54 * eff_size


def right_aligned_left_ink_buffer(
    line_runs: Sequence[Any],
    max_sz: float,
) -> float:
    """Compute left-edge safety buffer (pt) for right-aligned wide/parenthesized labels like '(OPG)n'."""
    if not line_runs or max_sz <= 0.1:
        return 0.0
    plain = "".join(str(getattr(r, "text", "") or "") for r in line_runs).lstrip()
    if not plain:
        return 0.0
    wide_cnt = sum(1 for ch in plain if ch in "()[]{}OQGDMW")
    lead_wide = plain[0] in "([{OQGDMW"
    if wide_cnt == 0 and not lead_wide:
        return 0.0
    multi_span = len(line_runs) >= 2
    has_bold = any(bool(getattr(r, "bold", False)) for r in line_runs)
    frac = (
        0.04 * wide_cnt
        + (0.12 if lead_wide else 0.0)
        + (0.05 if multi_span else 0.0)
        + (0.04 if has_bold else 0.0)
    )
    return min(0.38 * max_sz, frac * max_sz)


def measure_label_runs_box(
    lines: Sequence[Sequence[Any]],
    align: str,
    tx: float,
    ty: float,
    default_size: float = 14.0,
) -> Optional[Tuple[float, float, float, float]]:
    """Compute tight glyph ink bbox (gx0, gy0, gx1, gy1) for LabelRun or VTextRun lines at (tx, ty)."""
    if not lines or not any(lines):
        return None
    w_tot = 0.0
    right_left_ext = 0.0
    max_sz = 0.0
    for ln in lines:
        w_ln = 0.0
        ln_max_sz = 0.0
        for r in ln:
            sz = float(getattr(r, "size", None) or default_size)
            max_sz = max(max_sz, sz)
            ln_max_sz = max(ln_max_sz, sz)
            scr = str(getattr(r, "script", "normal") or "normal")
            eff_sz = sz * (0.72 if scr in ("sub", "super") else 1.0)
            bold_mul = 1.06 if bool(getattr(r, "bold", False)) else 1.0
            for ch in str(getattr(r, "text", "") or ""):
                w_ln += estimate_char_width(ch, eff_sz) * bold_mul
        if w_ln > w_tot:
            w_tot = w_ln
        if w_ln > 0.0:
            buf_ln = right_aligned_left_ink_buffer(ln, ln_max_sz or float(default_size))
            if (w_ln + buf_ln) > right_left_ext:
                right_left_ext = w_ln + buf_ln
    if w_tot <= 0.1:
        return None
    if max_sz <= 0.1:
        max_sz = float(default_size)
    al = str(align or "left").strip().lower()
    if al == "right":
        gx0, gx1 = tx - max(w_tot, right_left_ext), tx
    elif al == "center":
        gx0, gx1 = tx - 0.5 * w_tot, tx + 0.5 * w_tot
    else:
        gx0, gx1 = tx, tx + w_tot

    first_ln = next((ln for ln in lines if ln), ())
    last_ln = next((ln for ln in reversed(lines) if ln), ())
    has_asc = any(
        str(getattr(r, "script", "normal") or "normal") == "super"
        or any(ch in "()[]{}" for ch in str(getattr(r, "text", "") or ""))
        for r in first_ln
    )
    has_desc = any(
        str(getattr(r, "script", "normal") or "normal") == "sub"
        or any(ch in "()[]{}gjpqy," for ch in str(getattr(r, "text", "") or ""))
        for r in last_ln
    )
    gy0 = ty - (0.78 if has_asc else 0.73) * max_sz
    last_base = ty + max(0, len(lines) - 1) * 1.24 * max_sz
    gy1 = last_base + (0.20 if has_desc else 0.04) * max_sz
    return (gx0, gy0, gx1, gy1)


def _normalize_align(val: Optional[str]) -> Optional[str]:
    s = str(val or "").strip().lower()
    if s == "left":
        return "Left"
    if s == "right":
        return "Right"
    if s == "center":
        return "Center"
    return None


_ITALIC_SUBSCRIPT_VARS = frozenset({"n", "m", "x", "k"})


def _build_label_runs(text: str, *, face: int = 0, font_size: float = 14.0) -> List[LabelRun]:
    """Compile plain or rich chemical label text into canonical LabelRun entries (handling face=96 Formula mode)."""
    if not text:
        return []
    fc_int = int(face or 0)
    base_bold = bool(fc_int & 1)
    base_italic = bool(fc_int & 2)
    is_formula_face = (fc_int & 96) == 96
    explicit_script: Optional[str] = None
    if not is_formula_face:
        if fc_int & 64:
            explicit_script = "super"
        elif fc_int & 32:
            explicit_script = "sub"

    raw_runs: List[LabelRun] = []

    def _append_formula_chunk(chunk: str, bold: bool, italic: bool, scr_override: Optional[str]) -> None:
        if not chunk:
            return
        for sp in _split_greek(chunk, 3, font_size, 0, 3, 7):
            is_sym = int(sp["font"]) == 7
            stxt = str(sp["text"])
            if not stxt:
                continue
            if is_sym or scr_override is not None:
                scr_val = scr_override or "normal"
                var_it = (not is_sym) and scr_val == "sub" and stxt.strip() in _ITALIC_SUBSCRIPT_VARS
                raw_runs.append(
                    LabelRun(
                        text=stxt,
                        script=scr_val,
                        bold=bold,
                        italic=italic or var_it,
                        is_symbol=is_sym,
                    )
                )
            else:
                for sub_chunk, sub_scr in split_formula_segments(stxt):
                    var_it = sub_scr == "sub" and sub_chunk.strip() in _ITALIC_SUBSCRIPT_VARS
                    raw_runs.append(
                        LabelRun(
                            text=sub_chunk,
                            script=sub_scr,
                            bold=bold,
                            italic=italic or var_it,
                            is_symbol=False,
                        )
                    )

    if _RICH_MARKUP_RE.search(text):
        clean_base_face = fc_int & ~96
        spans = parse_rich_text(
            text,
            default_size=font_size,
            default_face=clean_base_face,
            auto_chem=False,
        )
        for sp in spans:
            stxt = str(sp.get("text", ""))
            if not stxt:
                continue
            sp_fc = int(sp.get("face", 0))
            sp_bold = bool(sp_fc & 1)
            sp_italic = bool(sp_fc & 2)
            sp_is_sym = int(sp.get("font", 3)) == 7
            sp_is_formula = (sp_fc & 96) == 96
            sp_scr: Optional[str] = None
            if not sp_is_formula:
                if sp_fc & 64:
                    sp_scr = "super"
                elif sp_fc & 32:
                    sp_scr = "sub"
            if sp_is_sym:
                raw_runs.append(
                    LabelRun(
                        text=stxt,
                        script=sp_scr or "normal",
                        bold=sp_bold,
                        italic=sp_italic,
                        is_symbol=True,
                    )
                )
            elif sp_scr is not None:
                _append_formula_chunk(stxt, sp_bold, sp_italic, sp_scr)
            else:
                _append_formula_chunk(stxt, sp_bold, sp_italic, explicit_script)
    else:
        _append_formula_chunk(text, base_bold, base_italic, explicit_script)

    merged: List[LabelRun] = []
    for r in raw_runs:
        if (
            merged
            and merged[-1].script == r.script
            and merged[-1].bold == r.bold
            and merged[-1].italic == r.italic
            and merged[-1].is_symbol == r.is_symbol
        ):
            merged[-1] = LabelRun(
                text=merged[-1].text + r.text,
                script=r.script,
                bold=r.bold,
                italic=r.italic,
                is_symbol=r.is_symbol,
            )
        else:
            merged.append(r)
    return merged


def label_runs_to_spans(
    runs: Sequence[LabelRun],
    *,
    color_idx: int = 3,
    font_size: float = 14.0,
    label_font_id: int = 3,
    symbol_font_id: int = 7,
) -> List[Dict[str, Any]]:
    """Convert canonical LabelRuns into CDXML <s> span dicts."""
    out: List[Dict[str, Any]] = []
    for r in runs:
        if not r.text:
            continue
        fc = (1 if r.bold else 0) | (2 if r.italic else 0)
        if r.script == "sub":
            fc |= 32
        elif r.script == "super":
            fc |= 64
        out.append({
            "text": r.text,
            "font": symbol_font_id if r.is_symbol else label_font_id,
            "size": float(font_size),
            "face": fc,
            "color_idx": int(color_idx),
        })
    return out


def resolve_chem_label(
    raw_text: str,
    *,
    bond_dx: float = 0.0,
    bond_dy: float = 0.0,
    font_size: float = 14.0,
    explicit_align: Optional[str] = None,
    face: int = 0,
    auto_flip_left: bool = True,
) -> ResolvedLabel:
    """Resolve any chemical atom/superatom/Markush label to canonical display text, runs, alignment, and ink bbox.

    Parameters
    ----------
    raw_text:
        Canonical chemical label text (e.g. ``"OPG"``, ``"(OPG)n"``, ``"CF3"``, ``"BF4-"``, ``"Cu2+"``).
    bond_dx, bond_dy:
        Vector pointing FROM the attached core/neighbor atom TO this labeled node (either unit-scaled
        or in page points; vectors with length > 1 are automatically unit-normalized).
    font_size:
        Rendered font size in points (default 14.0).
    explicit_align:
        Optional explicit ``"Left" | "Right" | "Center"`` override.
    face:
        Optional CDXML face bitmask (bold=1, italic=2, sub=32, super=64, formula=96).
    auto_flip_left:
        When True and the label sits on the left side (``ux < -0.35``), apply idempotent
        left-attachment reversal (``OPG->PGO``, ``OBn->BnO``, ``CF3->F3C``, ``AuPPh3->Ph3PAu``).
    """
    raw = str(raw_text or "")
    s_stripped = raw.strip()

    vlen = math.hypot(float(bond_dx), float(bond_dy))
    if vlen > 1.0001:
        ux = float(bond_dx) / vlen
        uy = float(bond_dy) / vlen
    else:
        ux = float(bond_dx)
        uy = float(bond_dy)

    is_left = ux < -0.35
    is_right = ux > 0.35
    is_vertical = (not is_left) and (not is_right) and (abs(uy) > 0.35)

    norm_exp = _normalize_align(explicit_align)
    if norm_exp is not None:
        justification = norm_exp
    elif is_left:
        justification = "Right"
    elif is_right:
        justification = "Left"
    elif is_vertical:
        justification = "Center"
    else:
        is_single_or_paren = len(s_stripped) <= 1 or (s_stripped.startswith("(") and s_stripped.endswith(")"))
        justification = "Center" if is_single_or_paren else "Left"

    work_text = s_stripped
    if auto_flip_left and is_left and work_text and not _RICH_MARKUP_RE.search(work_text):
        work_text = flip_left_chem_label(work_text)

    runs = _build_label_runs(work_text, face=face, font_size=font_size)
    display_text = "".join(
        symbol_ascii_to_unicode(r.text) if r.is_symbol else r.text
        for r in runs
    )

    if justification == "Right":
        ox = 0.36 * float(font_size)
        oy = 0.39 * float(font_size)
    elif justification == "Left":
        ox = -0.36 * float(font_size)
        oy = 0.39 * float(font_size)
    else:
        ox = 0.0
        oy = 0.35 * float(font_size)

    gbox = measure_label_runs_box((runs,), justification, ox, oy, default_size=font_size)
    ink_bbox = gbox if gbox is not None else (0.0, 0.0, 0.0, 0.0)
    return ResolvedLabel(
        raw_text=raw,
        display_text=display_text,
        display_runs=runs,
        justification=justification,
        ink_bbox=ink_bbox,
        anchor_offset=(ox, oy),
    )


def _charge_suffix(chg: int) -> str:
    if chg == 0:
        return ""
    if chg == 1:
        return "+"
    if chg == -1:
        return "−"
    if chg > 1:
        return f"{chg}+"
    return f"{abs(chg)}−"


def resolve_node_label(
    nd: Dict[str, Any],
    nbr_pts: Sequence[Tuple[float, float]],
    *,
    font_size: float = 14.0,
    bond_len: float = 25.2,
    include_inline_charge: bool = False,
) -> Optional[ResolvedLabel]:
    """Resolve an AssembledMolecule node (Fragment, GenericNickname, explicit_label, or explicit H) cleanly."""
    if nd.get("suppress_label"):
        return None
    nx = float(nd.get("x", 0.0))
    ny = float(nd.get("y", 0.0))

    fd = nd.get("fragment_data")
    if nd.get("node_type") == "Fragment" and fd:
        tl = fd["text_layout"]
        just_f = _normalize_align(tl.get("justification")) or "Left"
        tx_f = float(tl["x"])
        ty_f = float(tl["y"])
        left_geom_f = False
        right_geom_f = False
        if len(nbr_pts) == 1:
            dx_f = nx - float(nbr_pts[0][0])
            dy_f = ny - float(nbr_pts[0][1])
            len_f = math.hypot(dx_f, dy_f)
            if len_f > 1e-4:
                left_geom_f = dx_f < -0.35 * len_f
                right_geom_f = dx_f > 0.35 * len_f
        is_rev_f = (not tl.get("preserve_ltr")) and (
            left_geom_f or (bool(tl.get("reversed_visual")) and not right_geom_f)
        )
        if is_rev_f and just_f != "Right":
            just_f = "Right"
            tx_f = nx + 0.39 * float(font_size)
        res = resolve_chem_label(
            str(fd["label"]),
            bond_dx=-1.0 if is_rev_f else 1.0,
            bond_dy=0.0,
            font_size=font_size,
            explicit_align=just_f,
            auto_flip_left=is_rev_f,
        )
        ox_f = tx_f - nx
        oy_f = ty_f - ny
        gbox_f = measure_label_runs_box((res.display_runs,), res.justification, ox_f, oy_f, default_size=font_size)
        return ResolvedLabel(
            raw_text=res.raw_text,
            display_text=res.display_text,
            display_runs=res.display_runs,
            justification=res.justification,
            ink_bbox=gbox_f if gbox_f is not None else res.ink_bbox,
            anchor_offset=(ox_f, oy_f),
        )

    el = int(nd.get("element", 6) or 0)
    extra_custom = nd.get("custom_text")
    exp_lbl = nd.get("explicit_label")
    shown_lbl = extra_custom or exp_lbl or ("H" if el == 1 else None)
    if not shown_lbl:
        return None
    shown_str = str(shown_lbl)

    explicit_just = _normalize_align(nd.get("label_justification"))
    if explicit_just is not None:
        res = resolve_chem_label(
            shown_str,
            bond_dx=0.0,
            bond_dy=0.0,
            font_size=font_size,
            explicit_align=explicit_just,
            auto_flip_left=False,
        )
    else:
        if len(nbr_pts) == 1:
            dx_g = nx - float(nbr_pts[0][0])
            dy_g = ny - float(nbr_pts[0][1])
            len_g = math.hypot(dx_g, dy_g)
            ux_g = (dx_g / len_g) if len_g > 1e-4 else 0.0
            uy_g = (dy_g / len_g) if len_g > 1e-4 else 0.0
        elif nbr_pts:
            mean_x = sum(float(p[0]) for p in nbr_pts) / float(len(nbr_pts))
            mean_y = sum(float(p[1]) for p in nbr_pts) / float(len(nbr_pts))
            dx_g = nx - mean_x
            dy_g = ny - mean_y
            len_g = math.hypot(dx_g, dy_g)
            ux_g = (dx_g / len_g) if len_g > 1e-4 else 0.0
            uy_g = (dy_g / len_g) if len_g > 1e-4 else 0.0
        else:
            ux_g, uy_g = 0.0, 0.0

        # Preserve single-char / parenthesized vertical centering while keeping non-parenthesized
        # multi-char vertical atom labels anchored on their first bonded atom (Left).
        is_vert = (-0.35 <= ux_g <= 0.35) and (abs(uy_g) > 0.35)
        stripped_s = shown_str.strip()
        is_single_or_paren = len(stripped_s) <= 1 or (stripped_s.startswith("(") and stripped_s.endswith(")"))
        exp_override = "Left" if (is_vert and not is_single_or_paren) else None
        res = resolve_chem_label(
            shown_str,
            bond_dx=ux_g,
            bond_dy=uy_g,
            font_size=font_size,
            explicit_align=exp_override,
            auto_flip_left=True,
        )

    if include_inline_charge:
        chg = int(nd.get("charge", 0) or 0)
        if chg and not nd.get("suppress_inline_charge"):
            runs_c = list(res.display_runs) + [LabelRun(_charge_suffix(chg), script="super")]
            ox_c, oy_c = res.anchor_offset
            gbox_c = measure_label_runs_box((runs_c,), res.justification, ox_c, oy_c, default_size=font_size)
            return ResolvedLabel(
                raw_text=res.raw_text,
                display_text=res.display_text + _charge_suffix(chg),
                display_runs=runs_c,
                justification=res.justification,
                ink_bbox=gbox_c if gbox_c is not None else res.ink_bbox,
                anchor_offset=(ox_c, oy_c),
            )
    return res


def _extract_sugar_rings_pure(mol: Any) -> List[List[str]]:
    """Extract drawn pyranose/furanose/generic_haworth ring atom ID lists without top-level scaffold imports."""
    nodes = getattr(mol, "nodes", None) or {}
    ir = getattr(mol, "ir", None)
    if not nodes or ir is None:
        return []

    prov = getattr(ir, "provenance", None)
    if isinstance(prov, dict) and prov.get("source") == "generic_haworth":
        gh_ring = [
            nid for nid in nodes
            if nid.endswith(("_top_l", "_o5", "_c1", "_bot_r", "_bot_l"))
        ]
        if len(gh_ring) >= 4:
            return [gh_ring]

    found: List[List[str]] = []
    seen: Set[frozenset] = set()

    def _roles_for(kind_s: str) -> Tuple[str, ...]:
        return ("O5", "C1", "C2", "C3", "C4", "C5") if kind_s == "pyranose" else ("O4", "C1", "C2", "C3", "C4")

    for mt in getattr(ir, "motifs", ()) or ():
        mk = str(getattr(mt, "plugin", None) or getattr(mt, "kind", None) or "").lower()
        if mk not in ("pyranose", "furanose"):
            continue
        roles = _roles_for(mk)
        amap = getattr(mt, "atom_map", {}) or {}
        rids = [amap[r] for r in roles if r in amap and amap[r] in nodes]
        if len(rids) == len(roles):
            key = frozenset(rids)
            if key not in seen:
                seen.add(key)
                found.append(rids)

    for sm in getattr(mol, "scaffold_matches", ()) or ():
        pk = str(getattr(sm, "plugin_name", "") or "").lower()
        if pk not in ("pyranose", "furanose"):
            continue
        roles = _roles_for(pk)
        amap = getattr(sm, "atom_map", {}) or {}
        rids = [amap[r] for r in roles if r in amap and amap[r] in nodes]
        if len(rids) < len(roles):
            rids = [aid for aid in getattr(sm, "core_atom_ids", ()) if aid in nodes]
        if len(rids) >= 5:
            key = frozenset(rids)
            if key not in seen:
                seen.add(key)
                found.append(rids)

    if not found:
        try:
            from ..scaffolds import default_scaffold_registry
            for _, sm in default_scaffold_registry().match_all(ir):
                pk = str(getattr(sm, "plugin_name", "") or "").lower()
                if pk not in ("pyranose", "furanose"):
                    continue
                roles = _roles_for(pk)
                amap = getattr(sm, "atom_map", {}) or {}
                rids = [amap[r] for r in roles if r in amap and amap[r] in nodes]
                if len(rids) < len(roles):
                    rids = [aid for aid in getattr(sm, "core_atom_ids", ()) if aid in nodes]
                if len(rids) >= 5:
                    key = frozenset(rids)
                    if key not in seen:
                        seen.add(key)
                        found.append(rids)
        except Exception:
            pass
    return found


def _collect_mol_ink_bounds(
    mol: Any,
    label_size: float,
    bond_len: float,
    *,
    include_implicit_h: bool = True,
) -> Optional[Tuple[float, float, float, float]]:
    """Compute exact rendered ink bbox (ix0, iy0, ix1, iy1) of an AssembledMolecule and its affiliated assemblies."""
    xs: List[float] = []
    ys: List[float] = []
    nodes = getattr(mol, "nodes", None) or {}
    nbrs_x: Dict[Any, List[float]] = {}
    nbrs_pts: Dict[Any, List[Tuple[float, float]]] = {}
    nbrs_ang: Dict[Any, List[float]] = {}
    bo_sum: Dict[Any, float] = {}
    deg_map: Dict[Any, int] = {}

    for bd in getattr(mol, "bonds", ()):
        u, v = bd["b"], bd["e"]
        if u in nodes and v in nodes:
            nu, nv = nodes[u], nodes[v]
            ux, uy = float(nu["x"]), float(nu["y"])
            vx, vy = float(nv["x"]), float(nv["y"])
            nbrs_x.setdefault(u, []).append(vx)
            nbrs_x.setdefault(v, []).append(ux)
            nbrs_pts.setdefault(u, []).append((vx, vy))
            nbrs_pts.setdefault(v, []).append((ux, uy))
            nbrs_ang.setdefault(u, []).append(math.atan2(vy - uy, vx - ux))
            nbrs_ang.setdefault(v, []).append(math.atan2(uy - vy, ux - vx))
            deg_map[u] = deg_map.get(u, 0) + 1
            deg_map[v] = deg_map.get(v, 0) + 1
            bk = str(bd.get("kind", "") or "").lower()
            bdsp = str(bd.get("display", "") or "").lower()
            if bk not in ("hbond", "dative", "ionic") and bdsp != "dative":
                ord_v = float(bd.get("order", 1.0) or 1.0)
                bo_sum[u] = bo_sum.get(u, 0.0) + ord_v
                bo_sum[v] = bo_sum.get(v, 0.0) + ord_v

    for nid, nd in nodes.items():
        x, y = float(nd["x"]), float(nd["y"])
        xs.append(x)
        ys.append(y)

        for dx_c, dy_c, rad_pt in nd.get("_circled_charges", ()):
            rc = float(rad_pt)
            xs.extend([x + float(dx_c) - rc, x + float(dx_c) + rc])
            ys.extend([y + float(dy_c) - rc, y + float(dy_c) + rc])

        rad_v = int(nd.get("radical", 0) or 0)
        if rad_v >= 1 and nd.get("node_type") != "Fragment":
            n_angs = nbrs_ang.get(nid, [])
            if not n_angs:
                open_ang = -math.pi * 0.25
            elif len(n_angs) == 1:
                open_ang = n_angs[0] + math.pi
            else:
                s_angs = sorted(n_angs)
                best_gap = -1.0
                open_ang = 0.0
                for idx_a in range(len(s_angs)):
                    a_curr = s_angs[idx_a]
                    a_next = s_angs[(idx_a + 1) % len(s_angs)] + (2.0 * math.pi if idx_a + 1 == len(s_angs) else 0.0)
                    if (a_next - a_curr) > best_gap:
                        best_gap = a_next - a_curr
                        open_ang = a_curr + 0.5 * best_gap
            has_lbl_r = bool(nd.get("custom_text") or nd.get("explicit_label") or int(nd.get("element", 6)) != 6)
            dot_dist = (0.52 if has_lbl_r else 0.34) * bond_len
            rx_d = x + dot_dist * math.cos(open_ang)
            ry_d = y + dot_dist * math.sin(open_ang)
            rad_pad = 0.35 * label_size + (2.1 if rad_v >= 2 else 0.0)
            xs.extend([rx_d - rad_pad, rx_d + rad_pad])
            ys.extend([ry_d - rad_pad, ry_d + rad_pad, y - 0.35 * label_size, y + 0.35 * label_size])

        if nd.get("suppress_label"):
            continue

        resolved = resolve_node_label(
            nd,
            nbrs_pts.get(nid, ()),
            font_size=label_size,
            bond_len=bond_len,
            include_inline_charge=True,
        )
        if resolved is not None:
            dx0, dy0, dx1, dy1 = resolved.ink_bbox
            xs.extend([x + dx0, x + dx1])
            ys.extend([y + dy0, y + dy1])
            continue

        el = int(nd.get("element", 6) or 0)
        if el not in (0, 6) and include_implicit_h:
            sym = _HETERO_PT_SYMS.get(el)
            chg = int(nd.get("charge", 0) or 0)
            rad = int(nd.get("radical", 0) or 0)
            if nd.get("num_h") is not None:
                imp_h = max(0, int(nd["num_h"]))
            else:
                sh = _HETERO_VAL_SHELLS.get(el)
                bo = bo_sum.get(nid, 0.0)
                if el == 1 and chg > 0:
                    imp_h = 0
                elif sh:
                    if chg > 0 and el in (7, 8, 15, 16, 17, 35, 53):
                        tgt = sh[0] + chg
                    elif chg < 0:
                        tgt = max(0, sh[0] + chg)
                    else:
                        tgt = sh[0]
                        for cand in sh:
                            tgt = cand
                            if cand >= bo - 1e-6:
                                break
                    imp_h = max(0, int(round(tgt - bo - rad)))
                else:
                    imp_h = 0
            if imp_h >= 1 and sym:
                h_left = _heteroatom_h_on_left(x, y, nbrs_x.get(nid, []), nbr_pts=nbrs_pts.get(nid, []))
                if el in (8, 16) and deg_map.get(nid, 0) == 1 and bo_sum.get(nid, 1.0) <= 1.1 and chg == 0:
                    if h_left:
                        xs.extend([x - 1.15 * label_size, x + 0.42 * label_size])
                    else:
                        xs.extend([x - 0.42 * label_size, x + 1.15 * label_size])
                    ys.extend([y - 0.37 * label_size, y + 0.49 * label_size])
                else:
                    h_txt = "H" if imp_h == 1 else f"H{imp_h}"
                    lbl_h = f"{h_txt}{sym}" if h_left else f"{sym}{h_txt}"
                    if chg and not nd.get("suppress_inline_charge"):
                        lbl_h += _charge_suffix(chg)
                    res_h = resolve_chem_label(
                        lbl_h,
                        bond_dx=0.0,
                        bond_dy=0.0,
                        font_size=label_size,
                        explicit_align="Right" if h_left else "Left",
                        auto_flip_left=False,
                    )
                    xs.extend([x + res_h.ink_bbox[0], x + res_h.ink_bbox[2]])
                    ys.extend([y + res_h.ink_bbox[1], y + res_h.ink_bbox[3]])
            else:
                lbl_s = (sym or "X") + (_charge_suffix(chg) if (chg and not nd.get("suppress_inline_charge")) else "")
                res_s = resolve_chem_label(
                    lbl_s,
                    bond_dx=0.0,
                    bond_dy=0.0,
                    font_size=label_size,
                    explicit_align="Center",
                    auto_flip_left=False,
                )
                half_w = max(0.38 * label_size, 0.5 * (res_s.ink_bbox[2] - res_s.ink_bbox[0]))
                xs.extend([x - half_w, x + half_w])
                ys.extend([y + res_s.ink_bbox[1], y + res_s.ink_bbox[3]])

    for sp in getattr(mol, "spheres", ()):
        xs.extend([sp.cx - sp.radius, sp.cx + sp.radius])
        ys.extend([sp.cy - sp.radius, sp.cy + sp.radius])
        if sp.label:
            sp_sz = float(sp.label_size) if sp.label_size is not None else label_size
            sp_w, sp_h = estimate_spans_width_height(
                parse_rich_text(sp.label, default_size=sp_sz, default_face=1),
                default_size=sp_sz,
            )
            xs.extend([sp.cx - 0.5 * sp_w, sp.cx + 0.5 * sp_w])
            ys.extend([sp.cy - 0.5 * sp_h, sp.cy + 0.5 * sp_h])
    for bx in getattr(mol, "boxes", ()):
        xs.extend([bx.x0, bx.x1])
        ys.extend([bx.y0, bx.y1])
    for hl in getattr(mol, "halos", ()):
        xs.extend([hl.cx - hl.radius, hl.cx + hl.radius])
        ys.extend([hl.cy - hl.radius, hl.cy + hl.radius])
    for ln in getattr(mol, "extra_lines", ()):
        xs.extend([ln["p1"][0], ln["p2"][0]])
        ys.extend([ln["p1"][1], ln["p2"][1]])
    for gr in getattr(mol, "graphics", ()):
        if "center" in gr:
            r_g = float(gr.get("radius", 0.0) or 0.0)
            rx_g = float(gr.get("rx", r_g) or r_g)
            ry_g = float(gr.get("ry", r_g) or r_g)
            xs.extend([gr["center"][0] - rx_g, gr["center"][0] + rx_g])
            ys.extend([gr["center"][1] - ry_g, gr["center"][1] + ry_g])
        if "points" in gr:
            for pt_g in gr.get("points") or ():
                if isinstance(pt_g, (list, tuple)) and len(pt_g) >= 2:
                    xs.append(float(pt_g[0]))
                    ys.append(float(pt_g[1]))
        if "tip" in gr:
            xs.append(gr["tip"][0])
            ys.append(gr["tip"][1])
        if "p1" in gr and "p2" in gr:
            p1_g, p2_g = gr["p1"], gr["p2"]
            xs.extend([p1_g[0], p2_g[0]])
            ys.extend([p1_g[1], p2_g[1]])
            if gr.get("kind") == "bracket":
                lip_pt = max(4.5, min(10.0, float(gr.get("lip_size", 60.0)) / 9.0))
                dx_b, dy_b = p2_g[0] - p1_g[0], p2_g[1] - p1_g[1]
                L_b = math.hypot(dx_b, dy_b)
                if L_b > 1e-4:
                    nx_b, ny_b = -dy_b / L_b, dx_b / L_b
                    xs.extend([p1_g[0] + nx_b * lip_pt, p2_g[0] + nx_b * lip_pt])
                    ys.extend([p1_g[1] + ny_b * lip_pt, p2_g[1] + ny_b * lip_pt])
    for cap in getattr(mol, "captions", ()):
        sz_c = float(cap.get("size", label_size))
        fc_c = int(cap.get("face", 0))
        cidx_c = int(cap.get("color_idx", 3))
        sp_c = parse_rich_text(cap["text"], default_color_idx=cidx_c, default_size=sz_c, default_face=fc_c)
        cb = estimate_spans_bbox(sp_c, float(cap["x"]), float(cap["y"]), cap.get("justification", "Center"), sz_c)
        has_sup_c = any((int(sp.get("face", 0)) & 96) == 64 for sp in sp_c)
        has_sub_c = any((int(sp.get("face", 0)) & 96) == 32 for sp in sp_c)
        cy0 = cb[1] - (0.14 * sz_c if has_sup_c else 0.0)
        cy1 = cb[3] + (0.14 * sz_c if has_sub_c else 0.0)
        xs.extend([cb[0], cb[2]])
        ys.extend([cy0, cy1])

    for child in getattr(mol, "affiliated_assemblies", ()):
        cb_ch = _collect_mol_ink_bounds(child, label_size, bond_len, include_implicit_h=include_implicit_h)
        if cb_ch is not None:
            xs.extend([cb_ch[0], cb_ch[2]])
            ys.extend([cb_ch[1], cb_ch[3]])

    if not xs or not ys:
        return None
    return (min(xs), min(ys), max(xs), max(ys))


def compute_visual_frame(
    mol: Any,
    style: Optional[Dict[str, Any]] = None,
    *,
    include_implicit_h: bool = True,
) -> VisualFrame:
    """Compute invariant structural core_anchor/core_bbox plus exact rendered ink_bbox & ink_extents."""
    st = style or {}
    label_size = float(st.get("label_size", 14.0))
    bond_len = float(st.get("bond_length", 25.2))
    nodes = getattr(mol, "nodes", None) or {}

    if nodes:
        nxs = [float(n["x"]) for n in nodes.values()]
        nys = [float(n["y"]) for n in nodes.values()]
        core_bbox = (min(nxs), min(nys), max(nxs), max(nys))
    else:
        core_bbox = mol.bbox(pad=0.0)

    sugar_rings = _extract_sugar_rings_pure(mol)
    if sugar_rings:
        if len(sugar_rings) == 1:
            rids = sugar_rings[0]
            n_r = float(len(rids))
            core_anchor = (
                sum(float(nodes[a]["x"]) for a in rids) / n_r,
                sum(float(nodes[a]["y"]) for a in rids) / n_r,
            )
        else:
            cxs = [sum(float(nodes[a]["x"]) for a in rids) / float(len(rids)) for rids in sugar_rings]
            cys = [sum(float(nodes[a]["y"]) for a in rids) / float(len(rids)) for rids in sugar_rings]
            n_rings = float(len(sugar_rings))
            core_anchor = (sum(cxs) / n_rings, sum(cys) / n_rings)
    else:
        core_anchor = (0.5 * (core_bbox[0] + core_bbox[2]), 0.5 * (core_bbox[1] + core_bbox[3]))

    ink_opt = _collect_mol_ink_bounds(mol, label_size, bond_len, include_implicit_h=include_implicit_h)
    ink_bbox = ink_opt if ink_opt is not None else core_bbox
    ax, ay = core_anchor
    ink_extents = (
        max(0.0, ax - ink_bbox[0]),
        max(0.0, ink_bbox[2] - ax),
        max(0.0, ay - ink_bbox[1]),
        max(0.0, ink_bbox[3] - ay),
    )
    return VisualFrame(
        core_anchor=core_anchor,
        core_bbox=core_bbox,
        ink_bbox=ink_bbox,
        ink_extents=ink_extents,
    )
