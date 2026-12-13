"""Unified clean-room intermediate vector representation (VectorDoc).

All geometric resolution (OPG -> PGO left-side flips, stoichiometric/Markush subscripts,
Symbol-font Greek runs, heteroatom implicit H orientation, bond order/wedge/wavy/dash styles,
crossing-bond gap halos, curved arrows, orbitals, brackets, and shaded spheres) happens here ONCE,
allowing SVG and PNG renderers to stay clean, consistent, and 100% independent.
"""

from __future__ import annotations

import math
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple, Union

from rdkit import Chem

from ..core.rich_text import (
    _heteroatom_h_on_left,
    flip_prefix_oxygen_label,
    parse_atom_label,
    parse_rich_text,
    resolve_atom_label_layout,
)
try:
    from ..core.rich_text import flip_left_chem_label as _flip_left_chem_label
except ImportError:  # pragma: no cover - fallback when rich_text lacks flip_left_chem_label
    _flip_left_chem_label = None
from ..layout.models import (
    AssembledMolecule,
    AssembledScene,
    ensure_builtin_colors,
    is_sshaded_sphere,
    resolve_ring_double_position,
    resolve_scene_color_table,
)
from ..layout.scene_primitives import (
    ensure_failed_arrow_label_clearance,
    make_no_go_slashes,
    scene_bbox,
    scene_heteroatom_label_bounds,
)


@dataclass(frozen=True)
class VRect:
    x1: float
    y1: float
    x2: float
    y2: float
    fill: Optional[str] = None
    stroke: Optional[str] = None
    stroke_width: float = 1.0
    dash: Optional[Tuple[float, float]] = None
    rx: float = 0.0
    ry: float = 0.0
    shadow: bool = False
    z: float = 0.0


@dataclass(frozen=True)
class VOval:
    cx: float
    cy: float
    rx: float
    ry: float
    fill: Optional[str] = None
    stroke: Optional[str] = None
    stroke_width: float = 1.0
    dash: Optional[Tuple[float, float]] = None
    gradient_sphere: bool = False
    z: float = 0.0


@dataclass(frozen=True)
class VLine:
    x1: float
    y1: float
    x2: float
    y2: float
    stroke: str = "#000000"
    width: float = 1.5
    dash: Optional[Tuple[float, float]] = None
    cap: str = "round"
    z: float = 0.0


@dataclass(frozen=True)
class VPolygon:
    points: Tuple[Tuple[float, float], ...]
    fill: Optional[str] = "#000000"
    stroke: Optional[str] = None
    stroke_width: float = 0.0
    closed: bool = True
    z: float = 0.0


@dataclass(frozen=True)
class VWavy:
    x1: float
    y1: float
    x2: float
    y2: float
    stroke: str = "#000000"
    width: float = 1.4
    amplitude: float = 2.2
    half_waves: int = 5
    z: float = 0.0


@dataclass(frozen=True)
class VArrow:
    x1: float
    y1: float
    x2: float
    y2: float
    stroke: str = "#000000"
    width: float = 1.5
    head_style: str = "Full"  # Full | HalfLeft | HalfRight | ""
    tail_style: str = ""  # "" | Full | HalfLeft | HalfRight
    arrow_style: str = "Solid"  # Solid | Angle | Hollow
    head_size: float = 7.5
    head_width: float = 4.5
    dash: Optional[Tuple[float, float]] = None
    shaft_spacing: float = 0.0
    z: float = 0.0


@dataclass(frozen=True)
class VArc:
    points: Tuple[Tuple[float, float], ...]
    stroke: str = "#000000"
    width: float = 1.3
    dash: Optional[Tuple[float, float]] = None
    head_style: str = "Full"  # Full | HalfLeft | HalfRight | ""
    head_size: float = 6.5
    head_width: float = 3.8
    z: float = 0.0
    cx: Optional[float] = None
    cy: Optional[float] = None
    radius: Optional[float] = None
    rx: Optional[float] = None
    ry: Optional[float] = None
    angular_size: Optional[float] = None
    tail_xy: Optional[Tuple[float, float]] = None
    head_xy: Optional[Tuple[float, float]] = None


@dataclass(frozen=True)
class VBracket:
    x1: float
    y1: float
    x2: float
    y2: float
    lip: float = 6.0
    stroke: str = "#000000"
    width: float = 1.5
    style: str = "Square"
    z: float = 0.0


@dataclass(frozen=True)
class VOrbital:
    cx: float
    cy: float
    tip_x: float
    tip_y: float
    lobe_width: float = 0.38
    fill: Optional[str] = None
    stroke: str = "#000000"
    stroke_width: float = 1.2
    dash: Optional[Tuple[float, float]] = None
    z: float = 0.0


@dataclass(frozen=True)
class VTextRun:
    text: str
    font_family: str = "Arial"
    size: float = 14.0
    color: str = "#000000"
    bold: bool = False
    italic: bool = False
    script: str = "normal"  # normal | sub | super
    is_symbol: bool = False


@dataclass(frozen=True)
class VText:
    x: float
    y: float
    lines: Tuple[Tuple[VTextRun, ...], ...]
    align: str = "left"  # left | center | right
    baseline: str = "alphabetic"
    line_height: float = 1.24
    halo_fill: Optional[str] = None
    halo_pad: float = 1.6
    z: float = 0.0


@dataclass(frozen=True)
class VDot:
    cx: float
    cy: float
    r: float = 1.8
    fill: str = "#000000"
    z: float = 0.0


VItem = Union[VRect, VOval, VLine, VPolygon, VWavy, VArrow, VArc, VBracket, VOrbital, VText, VDot]


@dataclass(frozen=True)
class VectorDoc:
    """Platform-neutral intermediate canvas ready for SVG and PNG rendering."""

    width: float
    height: float
    bg: str = "#FFFFFF"
    items: Tuple[VItem, ...] = field(default_factory=tuple)

    def sorted_items(self) -> List[VItem]:
        indexed = list(enumerate(self.items))
        indexed.sort(key=lambda pair: (float(getattr(pair[1], "z", 0.0)), pair[0]))
        return [it for _, it in indexed]


_PT = Chem.GetPeriodicTable()

_VALENCE_SHELLS: Dict[int, Tuple[int, ...]] = {
    1: (1,),
    5: (3,),
    6: (4,),
    7: (3,),
    8: (2,),
    9: (1,),
    13: (3,),
    14: (4,),
    15: (3, 5),
    16: (2, 4, 6),
    17: (1,),
    31: (3,),
    33: (3, 5),
    34: (2, 4, 6),
    35: (1,),
    53: (1,),
}


def _element_symbol(el: int) -> str:
    if 1 <= el <= 118:
        try:
            return _PT.GetElementSymbol(int(el))
        except Exception:
            pass
    return ""


def _parse_order_val(raw_ord: Any) -> Tuple[float, bool]:
    """Parse CDXML/IR bond Order into (numeric_order, is_non_covalent)."""
    if raw_ord is None:
        return 1.0, False
    s = str(raw_ord).strip().lower()
    if not s:
        return 1.0, False
    if s in ("dative", "hydrogen", "ionic", "half"):
        return 1.0, s in ("dative", "hydrogen", "ionic")
    try:
        return float(s), False
    except ValueError:
        return 1.0, False


def _parse_radical_val(raw: Optional[str]) -> int:
    s = str(raw or "").strip().lower()
    if s == "doublet":
        return 1
    if s in ("triplet", "singlet", "diradical"):
        return 2
    return 0


def _is_non_covalent_bond(b: Dict[str, Any]) -> bool:
    if b.get("non_covalent"):
        return True
    kind = str(b.get("kind", "") or "").lower()
    if kind in ("hbond", "dative", "ionic"):
        return True
    if str(b.get("display", "") or "").lower() == "dative":
        return True
    return False


def _emit_symbol_items(
    items: List[VItem],
    cx: float,
    cy: float,
    symbol_type: str,
    radius: float,
    color_hex: str,
    z: float = 42.0,
) -> None:
    st = str(symbol_type or "Electron").strip().lower()
    if "circleplus" in st or "circleminus" in st:
        r_sym = max(4.2, min(7.0, 0.42 * float(radius or 10.0)))
        arm = 0.56 * r_sym
        items.append(
            VOval(
                cx=cx,
                cy=cy,
                rx=r_sym,
                ry=r_sym,
                fill=None,
                stroke=color_hex,
                stroke_width=1.05,
                z=z,
            )
        )
        items.append(VLine(cx - arm, cy, cx + arm, cy, stroke=color_hex, width=1.05, z=z + 0.5))
        if "circleplus" in st:
            items.append(VLine(cx, cy - arm, cx, cy + arm, stroke=color_hex, width=1.05, z=z + 0.5))
        return
    items.append(VDot(cx=cx, cy=cy, r=2.0, fill=color_hex, z=z))


def _color_table_from_style(style: Dict[str, Any]) -> Dict[int, str]:
    colors_dict, cidx_map = ensure_builtin_colors(style)
    out: Dict[int, str] = {2: colors_dict.get("bg", "#FFFFFF"), 3: colors_dict.get("fg", "#000000")}
    for name, cidx in cidx_map.items():
        if name in colors_dict:
            out[int(cidx)] = str(colors_dict[name])
    return out


def _resolve_color_hex(cidx: int, ctable: Dict[int, str], default: str = "#000000") -> str:
    return ctable.get(int(cidx), default)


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


def _split_formula_segments(text: str) -> List[Tuple[str, str]]:
    """Split a ChemDraw Formula (face=96) string into (chunk, script) tuples.

    Implements ChemDraw CDXML DTD Formula mode (`(face & 96) == 96`):
      - Digits immediately following letters or closing brackets (`)`, `]`, `}`) -> `"sub"`
      - Markush repeat variable (`n`, `m`, `x`, `k`) right after `)`/`]` -> `"sub"`
      - `f` in `Rf` -> `"sub"`
      - Trailing `+`/`-` charge tokens (and metal/bracket multivalent charges like `Cu2+`, `[PdCl4]2-`) -> `"super"`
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

    def _is_charge_end(pos_after: int) -> bool:
        return pos_after >= n or text[pos_after] in _FORMULA_CHARGE_END_DELIMS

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
                    and (w_start == 0 or text[w_start - 1] in " \t\r\n,;/(+-\u2212·\u2022[")
                ):
                    raw_parts.append((text[i:j + 1], "super"))
                    i = j + 1
                    continue
            # 1c. Formula subscript digit(s) after letter or closing delimiter
            if prev_ch and (prev_ch.isalpha() or prev_ch in ")]}"):
                tok_w = _tok_word_at(i)
                if not _FORMULA_SKIP_WORDS.match(tok_w):
                    raw_parts.append((text[i:j], "sub"))
                    i = j
                    continue
            raw_parts.append((text[i:j], "normal"))
            i = j
            continue

        # 2. Markush repeat variable after closing paren/bracket: (OR)n, (CH2)m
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

    # Coalesce adjacent segments with identical script
    merged: List[Tuple[str, str]] = []
    for chunk, scr in raw_parts:
        if merged and merged[-1][1] == scr:
            merged[-1] = (merged[-1][0] + chunk, scr)
        else:
            merged.append((chunk, scr))
    return merged


def _expand_formula_run(r: VTextRun) -> List[VTextRun]:
    """Expand a ChemDraw Formula (face=96) VTextRun into clean sub/super/normal runs.

    Preserves font_family, size, color, bold (face & 1), italic (face & 2) while
    ensuring the formula flag is never treated as both sub and super.
    """
    if r.is_symbol or r.script != "normal" or not r.text:
        return [r]
    segs = _split_formula_segments(r.text)
    if not segs or (len(segs) == 1 and segs[0][1] == "normal"):
        return [r]
    return [
        VTextRun(
            text=chunk,
            font_family=r.font_family,
            size=r.size,
            color=r.color,
            bold=r.bold,
            italic=r.italic,
            script=scr,
            is_symbol=r.is_symbol,
        )
        for chunk, scr in segs
    ]


def _runs_from_spans(
    spans: List[Dict[str, Any]],
    ctable: Dict[int, str],
    label_font_name: str,
    symbol_font_id: int,
    symbol_font_name: str,
) -> Tuple[Tuple[VTextRun, ...], ...]:
    """Split rich-text spans (supporting multi-line '\\n' inside spans) into line tuples of VTextRun."""
    lines: List[List[VTextRun]] = [[]]
    for sp in spans:
        fc = int(sp.get("face", 0))
        fid = int(sp.get("font", 3))
        is_sym = fid == symbol_font_id
        ffam = symbol_font_name if is_sym else label_font_name
        sz = float(sp.get("size", 14.0))
        col = _resolve_color_hex(int(sp.get("color_idx", 3)), ctable)
        bold = bool(fc & 1)
        italic = bool(fc & 2)
        is_formula = (fc & 96) == 96
        if is_formula:
            script = "normal"
        elif fc & 64:
            script = "super"
        elif fc & 32:
            script = "sub"
        else:
            script = "normal"

        raw_txt = str(sp.get("text", ""))
        parts = raw_txt.split("\n")
        for idx_p, part in enumerate(parts):
            if idx_p > 0:
                lines.append([])
            if part:
                run_obj = VTextRun(
                    text=part,
                    font_family=ffam,
                    size=sz,
                    color=col,
                    bold=bold,
                    italic=italic,
                    script=script,
                    is_symbol=is_sym,
                )
                if is_formula and not is_sym:
                    lines[-1].extend(_expand_formula_run(run_obj))
                else:
                    lines[-1].append(run_obj)
    return tuple(tuple(ln) for ln in lines)


def _seg_intersect_param(
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    p3: Tuple[float, float],
    p4: Tuple[float, float],
    margin: float = 0.08,
) -> Optional[Tuple[float, float]]:
    x1, y1 = p1
    x2, y2 = p2
    x3, y3 = p3
    x4, y4 = p4
    den = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
    if abs(den) < 1e-8:
        return None
    t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / den
    u = -((x1 - x2) * (y1 - y3) - (y1 - y2) * (x1 - x3)) / den
    hi = 1.0 - margin
    if margin < t < hi and margin < u < hi:
        return (t, u)
    return None


_PRESERVE_LTR_FRAGMENTS = {
    "UDP", "GDP", "CMP", "Dipp", "Mes", "All", "Bpin", "Me", "Et", "Ph", "Bn", "tBu", "Ts", "N3", "N2",
    "Boc", "Cbz", "Ns", "Ms",
}

_LEFT_FORMULA_FLIPS = {
    "NHAc": "AcHN",
    "NHBoc": "BocHN",
    "NHFmoc": "FmocHN",
    "NHTroc": "TrocHN",
    "NHTs": "TsHN",
    "NHNs": "NsHN",
    "NHMs": "MsHN",
    "NHCbz": "CbzHN",
    "NPhth": "PhthN",
    "NMe2": "Me2N",
    "NEt2": "Et2N",
    "CO2Me": "MeO2C",
    "CO2Et": "EtO2C",
    "CO2Bn": "BnO2C",
    "CO2tBu": "tBuO2C",
    "CO2H": "HO2C",
    "CH2CF3": "F3CCH2",
    "CF3": "F3C",
    "CCl3": "Cl3C",
    "CBr3": "Br3C",
    "CI3": "I3C",
    "OCF3": "F3CO",
    "SCF3": "F3CS",
    "SF5": "F5S",
    "PPh3": "Ph3P",
    "AuPPh3": "Ph3PAu",
    "OTs": "TsO",
    "OMs": "MsO",
    "CN": "NC",
    "NO2": "O2N",
    "CHO": "OHC",
    "SO2Me": "MeO2S",
    "SO2Ph": "PhO2S",
    "SO2CF3": "F3CO2S",
    "CH2OH": "HOH2C",
}

_ALREADY_REVERSED_LEFT_LABELS: Set[str] = set(_LEFT_FORMULA_FLIPS.values()) | {
    "OHC", "O2N", "NC", "HO", "HS", "H2N", "H3C",
    "BnO", "BzO", "AcO", "MeO", "EtO", "PhO", "TsO", "MsO", "TfO", "PivO",
    "PMBO", "MOMO", "THPO", "AllO", "NapO", "LevO", "TMSO", "TESO", "TBSO", "TIPSO", "TBDPSO",
    "FmocO", "BocO", "CbzO", "AllocO", "TrocO", "iPrO", "tBuO", "nBuO", "ArO", "RO", "PGO",
    "TolS", "PhS", "MeS", "EtS", "ArS", "RS", "Ph3P", "Ph3PAu", "PhthN",
}


def _flip_superatom_for_left(label: str, *, skip_if_reversed: bool = False) -> str:
    """Flip Fragment/GenericNickname substituent labels for left-side display (CF3->F3C, AuPPh3->Ph3PAu, OBn->BnO)."""
    s = str(label or "").strip()
    if not s or s in _PRESERVE_LTR_FRAGMENTS:
        return s
    if skip_if_reversed and s in _ALREADY_REVERSED_LEFT_LABELS:
        return s
    if _flip_left_chem_label is not None:
        return _flip_left_chem_label(s)
    if s in _LEFT_FORMULA_FLIPS:
        return _LEFT_FORMULA_FLIPS[s]
    if s.startswith("Au") and len(s) >= 3 and not s.endswith("Au"):
        return _flip_superatom_for_left(s[2:]) + "Au"
    if s.startswith("O") and len(s) >= 2:
        return flip_prefix_oxygen_label(s)
    if s.startswith("S") and len(s) >= 2 and not s.startswith(("Si", "Se", "Sn", "Sb")) and not s.endswith("S"):
        return s[1:] + "S"
    if s.startswith("NH") and len(s) >= 3:
        return s[2:] + "HN"
    return s


def _charge_str(chg: int) -> str:
    if chg == 0:
        return ""
    if chg == 1:
        return "+"
    if chg == -1:
        return "-"
    if chg > 1:
        return f"{chg}+"
    return f"{abs(chg)}-"


def _heteroatom_display(
    nd: Dict[str, Any],
    inc_bonds: List[Dict[str, Any]],
    nbr_xs: List[float],
    ctable: Dict[int, str],
    label_font_name: str,
    label_size: float,
    nbr_pts: Optional[List[Tuple[float, float]]] = None,
) -> Optional[Tuple[Tuple[Tuple[VTextRun, ...], ...], str, float, float]]:
    """Build clean element + implicit H + charge runs and placement for non-carbon/explicit atoms."""
    el = int(nd.get("element", 6))
    sym = _element_symbol(el)
    chg = int(nd.get("charge", 0) or 0)
    rad = int(nd.get("radical", 0) or 0)
    iso = int(nd.get("isotope", 0) or 0)
    num_h_spec = nd.get("num_h")
    explicit_lbl = nd.get("explicit_label")
    suppress_chg = bool(nd.get("suppress_inline_charge"))

    if el == 6 and not chg and not iso and not explicit_lbl and (not rad or len(inc_bonds) > 0):
        return None
    if el == 0 and not explicit_lbl:
        return None

    if not sym:
        sym = str(explicit_lbl or "X")

    bo_sum = sum(float(b.get("order", 1.0) or 1.0) for b in inc_bonds if not _is_non_covalent_bond(b))
    if num_h_spec is not None:
        num_h = max(0, int(num_h_spec))
    else:
        shells = _VALENCE_SHELLS.get(el)
        if el == 1 and chg > 0:
            num_h = 0
        elif el == 6:
            num_h = max(0, int(round(4 - abs(chg) - rad - bo_sum))) if (chg or rad or iso) else 0
        elif el in (5, 13, 31) and chg < 0:
            num_h = max(0, int(round(shells[0] - chg - bo_sum - rad)))
        elif shells:
            if chg > 0 and el in (7, 8, 15, 16, 17, 35, 53):
                target = shells[0] + chg
            elif chg < 0:
                target = max(0, shells[0] + chg)
            else:
                target = shells[0]
                for sh in shells:
                    target = sh
                    if sh >= bo_sum - 1e-6:
                        break
            num_h = max(0, int(round(target - bo_sum - rad)))
        else:
            num_h = 0

    col = _resolve_color_hex(int(nd.get("color_idx", 3)), ctable)
    x = float(nd["x"])
    y = float(nd["y"])
    ty = y + 0.35 * label_size

    h_on_left = _heteroatom_h_on_left(x, y, nbr_xs, nbr_pts=nbr_pts)

    runs: List[VTextRun] = []

    def _add_h_runs():
        if num_h == 1:
            runs.append(VTextRun("H", font_family=label_font_name, size=label_size, color=col))
        elif num_h > 1:
            runs.append(VTextRun("H", font_family=label_font_name, size=label_size, color=col))
            runs.append(VTextRun(str(num_h), font_family=label_font_name, size=label_size, color=col, script="sub"))

    def _add_sym():
        if iso > 0 and el > 0:
            runs.append(VTextRun(str(iso), font_family=label_font_name, size=label_size, color=col, script="super"))
        runs.append(VTextRun(sym, font_family=label_font_name, size=label_size, color=col))

    if explicit_lbl and len(str(explicit_lbl)) >= 1 and num_h == 0 and el in (1, 6, 0) and not iso:
        runs.append(VTextRun(str(explicit_lbl), font_family=label_font_name, size=label_size, color=col))
        if chg and not suppress_chg:
            runs.append(VTextRun(_charge_str(chg), font_family=label_font_name, size=label_size, color=col, script="super"))
        return ((tuple(runs),), "center", x, ty)

    if h_on_left and num_h > 0:
        _add_h_runs()
        _add_sym()
        if chg and not suppress_chg:
            runs.append(VTextRun(_charge_str(chg), font_family=label_font_name, size=label_size, color=col, script="super"))
        return ((tuple(runs),), "right", x + 0.36 * label_size, ty)

    _add_sym()
    if num_h > 0:
        _add_h_runs()
    if chg and not suppress_chg:
        runs.append(VTextRun(_charge_str(chg), font_family=label_font_name, size=label_size, color=col, script="super"))
    if num_h > 0:
        return ((tuple(runs),), "left", x - 0.36 * label_size, ty)
    return ((tuple(runs),), "center", x, ty)


def _compute_wavy_half_waves(length: float, target_hw: float = 4.2) -> int:
    """Choose exact integer half-waves fitting length cleanly (period within ~[0.85x, 1.15x] of target_hw)."""
    if length <= 1e-4:
        return 2
    n_lo = max(2, int(math.floor(length / target_hw)))
    n_hi = max(2, int(math.ceil(length / target_hw)))
    if n_lo == n_hi:
        return n_lo
    err_lo = abs((length / (n_lo * target_hw)) - 1.0)
    err_hi = abs((length / (n_hi * target_hw)) - 1.0)
    return n_lo if err_lo <= err_hi else n_hi


def _estimate_vtext_glyph_box(
    lines: Tuple[Tuple[VTextRun, ...], ...],
    align: str,
    tx: float,
    ty: float,
    label_size: float,
) -> Optional[Tuple[float, float, float, float]]:
    """Estimate tight screen-space glyph ink bbox (gx0, gy0, gx1, gy1) of an atom/superatom label."""
    if not lines or not any(lines):
        return None
    w_tot = 0.0
    max_sz = 0.0
    for ln in lines:
        w_ln = 0.0
        for r in ln:
            sz = float(r.size or label_size)
            max_sz = max(max_sz, sz)
            eff_sz = sz * (0.72 if r.script in ("sub", "super") else 1.0)
            for ch in str(r.text or ""):
                if ch in "OQGDMW":
                    w_ln += 0.78 * eff_sz
                elif ch in "NHCBKRUAX":
                    w_ln += 0.72 * eff_sz
                elif ch in "SPEFTVYZ":
                    w_ln += 0.66 * eff_sz
                elif ch in "()[]{}":
                    w_ln += 0.42 * eff_sz
                elif ch in "Ilij1'.,|:; ":
                    w_ln += 0.32 * eff_sz
                elif ch.isupper():
                    w_ln += 0.68 * eff_sz
                else:
                    w_ln += 0.54 * eff_sz
        if w_ln > w_tot:
            w_tot = w_ln
    if w_tot <= 0.1:
        return None
    if max_sz <= 0.1:
        max_sz = label_size
    al = str(align or "left").strip().lower()
    if al == "right":
        gx0, gx1 = tx - w_tot, tx
    elif al == "center":
        gx0, gx1 = tx - 0.5 * w_tot, tx + 0.5 * w_tot
    else:
        gx0, gx1 = tx, tx + w_tot
    first_ln = next((ln for ln in lines if ln), ())
    last_ln = next((ln for ln in reversed(lines) if ln), ())
    has_asc = any(
        r.script == "super" or any(ch in "()[]{}" for ch in str(r.text or ""))
        for r in first_ln
    )
    has_desc = any(
        r.script == "sub" or any(ch in "()[]{}gjpqy," for ch in str(r.text or ""))
        for r in last_ln
    )
    gy0 = ty - (0.78 if has_asc else 0.73) * max_sz
    last_base = ty + max(0, len(lines) - 1) * 1.24 * max_sz
    gy1 = last_base + (0.20 if has_desc else 0.04) * max_sz
    return (gx0, gy0, gx1, gy1)


def _trim_seg(
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    trim_start: bool,
    trim_end: bool,
    label_size: float,
    start_h_dir: int = 0,
    end_h_dir: int = 0,
    *,
    is_wavy: bool = False,
    start_box: Optional[Tuple[float, float, float, float]] = None,
    end_box: Optional[Tuple[float, float, float, float]] = None,
    line_width: float = 1.59,
) -> Tuple[Tuple[float, float], Tuple[float, float]]:
    """Trim bond endpoints directionally away from labeled atom glyph boxes so bonds never pierce letters."""
    if not trim_start and not trim_end:
        return p1, p2
    x1, y1 = p1
    x2, y2 = p2
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy)
    if L < 1e-4:
        return p1, p2
    ux, uy = dx / L, dy / L
    # Target crisp ~2.0 pt visual ink-to-ink clearance from glyph bbox edge to stroke cap
    pad = max(2.1, 1.85 + 0.5 * float(line_width)) if is_wavy else max(2.0, 2.0 + 0.5 * float(line_width))
    max_trim = 0.45 * L

    def _ray_exit_box(
        ax: float,
        ay: float,
        rx: float,
        ry: float,
        box: Optional[Tuple[float, float, float, float]],
        h_dir: int,
    ) -> float:
        if box is not None:
            bx0, by0, bx1, by1 = box[0] - pad, box[1] - pad, box[2] + pad, box[3] + pad
            if abs(rx) > 1e-6:
                tx1 = (bx0 - ax) / rx
                tx2 = (bx1 - ax) / rx
                tx_min, tx_max = (tx1, tx2) if tx1 <= tx2 else (tx2, tx1)
            else:
                tx_min, tx_max = (-1e9, 1e9) if bx0 <= ax <= bx1 else (1e9, -1e9)
            if abs(ry) > 1e-6:
                ty1 = (by0 - ay) / ry
                ty2 = (by1 - ay) / ry
                ty_min, ty_max = (ty1, ty2) if ty1 <= ty2 else (ty2, ty1)
            else:
                ty_min, ty_max = (-1e9, 1e9) if by0 <= ay <= by1 else (1e9, -1e9)
            t_enter = max(tx_min, ty_min)
            t_exit = min(tx_max, ty_max)
            if t_exit > 0.0 and t_enter <= t_exit and t_enter < max_trim:
                return min(t_exit, max_trim)
            return 0.0
        hx = 1.05 * label_size if (h_dir != 0 and rx * h_dir > 0.15) else (0.40 * label_size + pad)
        hy_b = 0.39 * label_size + pad
        return min(hx / max(abs(rx), 1e-4), hy_b / max(abs(ry), 1e-4), max_trim)

    ds = _ray_exit_box(x1, y1, ux, uy, start_box, start_h_dir) if trim_start else 0.0
    de = _ray_exit_box(x2, y2, -ux, -uy, end_box, end_h_dir) if trim_end else 0.0
    if ds + de > 0.86 * L and (ds + de) > 1e-6:
        scale_t = (0.86 * L) / (ds + de)
        ds *= scale_t
        de *= scale_t
    if ds > 0.0:
        x1 += ux * ds
        y1 += uy * ds
    if de > 0.0:
        x2 -= ux * de
        y2 -= uy * de
    return (x1, y1), (x2, y2)


def _bg_fill_at(x: float, y: float, items: List[VItem], default_bg: str) -> str:
    """Return background card fill enclosing (x, y) so crossing-bond gaps blend into tinted cards."""
    for it in reversed(items):
        if isinstance(it, VRect) and it.fill and it.z < 10.0:
            if it.x1 <= x <= it.x2 and it.y1 <= y <= it.y2:
                return it.fill
    return default_bg


def _sample_curved_arrow_points(arr: Dict[str, Any], n_pts: int = 72) -> Tuple[Tuple[float, float], ...]:
    """Sample parametric ellipse/arc points from CDXML curved arrow geometry."""
    tx, ty = arr["tail"]
    hx, hy = arr["head"]
    if arr.get("center") is not None and arr.get("angular_size") is not None:
        cx, cy = arr["center"]
        r_arc = math.hypot(tx - cx, ty - cy)
        mx, my = arr["major_end"] if arr.get("major_end") is not None else (cx + r_arc, cy)
        nx_a, ny_a = arr["minor_end"] if arr.get("minor_end") is not None else (cx, cy + r_arc)
        ax, ay = mx - cx, my - cy
        bx, by = nx_a - cx, ny_a - cy
        det = ax * by - ay * bx
        if abs(det) > 1e-6:
            t0 = math.atan2((-(tx - cx) * ay + (ty - cy) * ax) / det, ((tx - cx) * by - (ty - cy) * bx) / det)
            t1 = math.atan2((-(hx - cx) * ay + (hy - cy) * ax) / det, ((hx - cx) * by - (hy - cy) * bx) / det)
            ang_val = float(arr["angular_size"])
            # ChemDraw negative AngularSize sweeps CW on screen (positive t when det > 0)
            want_signed = math.radians(-ang_val if det > 0 else ang_val)
            d_pos = (t1 - t0) % (2.0 * math.pi)
            d_neg = d_pos - 2.0 * math.pi
            dt = d_pos if abs(d_pos - want_signed) <= abs(d_neg - want_signed) else d_neg
            pts: List[Tuple[float, float]] = []
            for k in range(n_pts + 1):
                t_s = t0 + dt * (k / float(n_pts))
                pts.append((cx + ax * math.cos(t_s) + bx * math.sin(t_s), cy + ay * math.cos(t_s) + by * math.sin(t_s)))
            return tuple(pts)
    return ((tx, ty), (hx, hy))


def compute_circular_arc_draw(item: VArc) -> Optional[Dict[str, Any]]:
    """Compute exact SVG circular/elliptical arc parameters, trimmed endpoint, 72-pt polyline, and analytical tangent."""
    if (
        item.cx is None
        or item.cy is None
        or (item.radius is None and (item.rx is None or item.ry is None))
        or item.angular_size is None
        or item.tail_xy is None
        or item.head_xy is None
    ):
        return None
    rx = float(item.rx) if item.rx is not None else float(item.radius or 0.0)
    ry = float(item.ry) if item.ry is not None else float(item.radius or 0.0)
    if rx <= 1e-4 or ry <= 1e-4:
        return None
    r_avg = 0.5 * (rx + ry)
    cx, cy = float(item.cx), float(item.cy)
    tx, ty = float(item.tail_xy[0]), float(item.tail_xy[1])
    hx, hy = float(item.head_xy[0]), float(item.head_xy[1])
    ang_deg = float(item.angular_size)
    if abs(ang_deg) < 1e-4:
        return None

    is_cw = ang_deg < 0.0
    sweep_rad_ref = math.radians(abs(ang_deg))
    theta0 = math.atan2((ty - cy) / ry, (tx - cx) / rx)
    theta1 = math.atan2((hy - cy) / ry, (hx - cx) / rx)

    # Exact ellipse/circle tangent at Head3D in screen y-down coordinates
    if is_cw:
        tdx, tdy = -rx * math.sin(theta1), ry * math.cos(theta1)
        exact_sweep = (theta1 - theta0) % (2.0 * math.pi)
    else:
        tdx, tdy = rx * math.sin(theta1), -ry * math.cos(theta1)
        exact_sweep = (theta0 - theta1) % (2.0 * math.pi)
    t_norm = math.hypot(tdx, tdy) or 1.0
    utx, uty = tdx / t_norm, tdy / t_norm
    if exact_sweep < 1e-6 and sweep_rad_ref > 1.0:
        exact_sweep = 2.0 * math.pi

    trim_len = (0.65 * float(item.head_size)) if item.head_style else 0.0
    d_alpha = (trim_len / t_norm) if (trim_len > 0.0 and r_avg * exact_sweep > trim_len + 1.0) else 0.0
    eff_sweep = max(1e-4, exact_sweep - d_alpha)
    signed_eff = eff_sweep if is_cw else -eff_sweep
    theta_trim = theta0 + signed_eff
    x_trim = cx + rx * math.cos(theta_trim)
    y_trim = cy + ry * math.sin(theta_trim)

    n_poly = 72
    poly_pts = tuple(
        (
            cx + rx * math.cos(theta0 + signed_eff * (k / float(n_poly))),
            cy + ry * math.sin(theta0 + signed_eff * (k / float(n_poly))),
        )
        for k in range(n_poly + 1)
    )
    return {
        "tx": tx,
        "ty": ty,
        "r": r_avg,
        "rx": rx,
        "ry": ry,
        "large_arc": 1 if eff_sweep > math.pi else 0,
        "sweep_flag": 1 if is_cw else 0,
        "x_trim": x_trim,
        "y_trim": y_trim,
        "tan_prev": (hx - utx * 10.0, hy - uty * 10.0),
        "head_pt": (hx, hy),
        "poly_pts": poly_pts,
    }


def _build_varc_from_spec(
    arr_spec: Dict[str, Any],
    sx,
    sy,
    *,
    stroke: str,
    width: float,
    dash: Optional[Tuple[float, float]],
    head_style: str,
    head_size: float,
    head_width: float,
    z: float,
) -> VArc:
    pts_raw = _sample_curved_arrow_points(arr_spec, n_pts=72)
    pts_s = tuple((sx(px), sy(py)) for px, py in pts_raw)
    tx, ty = arr_spec["tail"]
    hx, hy = arr_spec["head"]
    cx_w, cy_w = arr_spec["center"]
    r_tail = math.hypot(tx - cx_w, ty - cy_w)
    r_head = math.hypot(hx - cx_w, hy - cy_w)
    mx, my = arr_spec["major_end"] if arr_spec.get("major_end") is not None else (cx_w + r_tail, cy_w)
    nx_a, ny_a = arr_spec["minor_end"] if arr_spec.get("minor_end") is not None else (cx_w, cy_w + r_tail)
    ax_w, ay_w = mx - cx_w, my - cy_w
    bx_w, by_w = nx_a - cx_w, ny_a - cy_w
    r_maj = math.hypot(ax_w, ay_w)
    r_min = math.hypot(bx_w, by_w)
    is_circle = (
        r_tail > 1e-4
        and abs(r_maj - r_min) <= 1.5
        and abs(r_tail - r_head) <= max(2.0, 0.03 * r_tail)
    )
    if is_circle:
        r_c = 0.5 * (r_tail + r_head)
        return VArc(
            points=pts_s,
            stroke=stroke,
            width=width,
            dash=dash,
            head_style=head_style,
            head_size=head_size,
            head_width=head_width,
            z=z,
            cx=sx(cx_w),
            cy=sy(cy_w),
            radius=r_c,
            rx=r_c,
            ry=r_c,
            angular_size=float(arr_spec["angular_size"]),
            tail_xy=(sx(tx), sy(ty)),
            head_xy=(sx(hx), sy(hy)),
        )
    # Also support crisp axis-aligned elliptical arcs (e.g. compact catalytic cycle ellipses)
    is_axis_ellipse = (
        r_maj > 1e-4
        and r_min > 1e-4
        and abs(ay_w) <= 1e-2
        and abs(bx_w) <= 1e-2
        and ax_w > 0.0
        and by_w > 0.0
    )
    if is_axis_ellipse:
        e_tail = ((tx - cx_w) / ax_w) ** 2 + ((ty - cy_w) / by_w) ** 2
        e_head = ((hx - cx_w) / ax_w) ** 2 + ((hy - cy_w) / by_w) ** 2
        if abs(e_tail - 1.0) <= 0.08 and abs(e_head - 1.0) <= 0.08:
            return VArc(
                points=pts_s,
                stroke=stroke,
                width=width,
                dash=dash,
                head_style=head_style,
                head_size=head_size,
                head_width=head_width,
                z=z,
                cx=sx(cx_w),
                cy=sy(cy_w),
                radius=0.5 * (ax_w + by_w),
                rx=ax_w,
                ry=by_w,
                angular_size=float(arr_spec["angular_size"]),
                tail_xy=(sx(tx), sy(ty)),
                head_xy=(sx(hx), sy(hy)),
            )
    return VArc(
        points=pts_s,
        stroke=stroke,
        width=width,
        dash=dash,
        head_style=head_style,
        head_size=head_size,
        head_width=head_width,
        z=z,
    )


def _compute_double_side_hint(
    ord_v: float,
    dpos: str,
    b_id: str,
    e_id: str,
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    adj_map: Dict[str, List[str]],
    get_sxy: Any,
    bond_orders: Optional[Dict[Tuple[str, str], float]] = None,
    elements: Optional[Dict[str, int]] = None,
) -> float:
    """Resolve inner/offset side (+1/-1 along n=(-uy, ux)) or centered (0) for a double or aromatic bond.

    Verified against desktop ChemDraw CDXML/CDX in y-down screen coordinates for B(p1) -> E(p2):
      - DoublePosition='Left'   -> +1.0 (offset along (-uy, +ux), cross = dx*ry - dy*rx > 0)
      - DoublePosition='Right'  -> -1.0 (offset along (+uy, -ux), cross = dx*ry - dy*rx < 0)
      - DoublePosition='Center' ->  0.0
    """
    if abs(ord_v - 2.0) >= 0.2 and abs(ord_v - 1.5) >= 0.2:
        return 0.0
    dp_l = str(dpos or "").strip().lower()
    if dp_l == "center":
        return 0.0
    if dp_l == "left":
        return 1.0
    if dp_l == "right":
        return -1.0

    # Ring double bonds MUST always place their parallel stroke strictly on the interior of their containing ring
    # (immune to heavy/long exocyclic substituents flipping the stroke outside!).
    ring_dp = resolve_ring_double_position(b_id, e_id, p1, p2, adj_map, get_sxy, bond_orders=bond_orders)
    if ring_dp == "Left":
        return 1.0
    if ring_dp == "Right":
        return -1.0

    other_pts: List[Tuple[float, float]] = []
    for xid in adj_map.get(b_id, []):
        if xid != e_id:
            other_pts.append(get_sxy(xid))
    for xid in adj_map.get(e_id, []):
        if xid != b_id:
            other_pts.append(get_sxy(xid))

    deg_b = len(adj_map.get(b_id, []))
    deg_e = len(adj_map.get(e_id, []))
    dx_l, dy_l = p2[0] - p1[0], p2[1] - p1[1]
    ll = math.hypot(dx_l, dy_l) or 1.0
    nx_l, ny_l = -dy_l / ll, dx_l / ll
    mx_l, my_l = 0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1])

    # Open sp2 vertex (e.g. CH=N2, CH=CH2, CH=O): one end deg==2, other end deg<=1 -> offset cleanly!
    is_open_sp2 = (len(other_pts) == 1) and ((deg_b == 2 and deg_e <= 1) or (deg_e == 2 and deg_b <= 1))
    is_term_cc_branched = (
        elements is not None
        and elements.get(b_id) == 6
        and elements.get(e_id) == 6
        and ((deg_b == 3 and deg_e == 1) or (deg_e == 3 and deg_b == 1))
    )

    if is_open_sp2 or is_term_cc_branched:
        # Folded pseudo-ring terminal C=C (e.g., n-pentenyl forming a 5-7 atom pseudo-ring):
        # inspect local 2-4 hop neighbor centroid to bias the parallel double-bond stroke toward
        # the concave interior of the chain bend when 2-4 hop atoms clearly lie on one side.
        if deg_b > deg_e:
            int_id, term_id, p_int, p_term = b_id, e_id, p1, p2
        else:
            int_id, term_id, p_int, p_term = e_id, b_id, p2, p1
        u_it = ((p_term[0] - p_int[0]) / ll, (p_term[1] - p_int[1]) / ll)
        dists_hop: Dict[str, int] = {int_id: 0}
        q_hop: List[str] = [int_id]
        while q_hop:
            cur_h = q_hop.pop(0)
            cd_h = dists_hop[cur_h]
            if cd_h >= 4:
                continue
            for nb_h in adj_map.get(cur_h, []):
                if nb_h == term_id or nb_h in dists_hop:
                    continue
                dists_hop[nb_h] = cd_h + 1
                q_hop.append(nb_h)
        hop24_pts = [get_sxy(nid_h) for nid_h, d_h in dists_hop.items() if 2 <= d_h <= 4]
        if len(hop24_pts) >= 2:
            d24 = [(pt[0] - mx_l) * nx_l + (pt[1] - my_l) * ny_l for pt in hop24_pts]
            mean_d24 = sum(d24) / len(d24)
            same_side_cnt = sum(1 for v in d24 if (v > 0.12 * ll if mean_d24 > 0.0 else v < -0.12 * ll))
            same_side_frac = same_side_cnt / len(d24)
            if is_open_sp2:
                if abs(mean_d24) >= 0.45 * ll and same_side_frac >= 0.75:
                    return 1.0 if mean_d24 >= 0.0 else -1.0
            else:
                has_fwd_fold = any(
                    (pt[0] - p_int[0]) * u_it[0] + (pt[1] - p_int[1]) * u_it[1] > 0.25 * ll
                    for pt in hop24_pts
                )
                if abs(mean_d24) >= 0.60 * ll and same_side_frac >= 0.75 and has_fwd_fold:
                    return 1.0 if mean_d24 >= 0.0 else -1.0
                return 0.0

    if not is_open_sp2 and (deg_b <= 1 or deg_e <= 1):
        return 0.0
    if not other_pts:
        return 0.0
    score_side = sum((op[0] - mx_l) * nx_l + (op[1] - my_l) * ny_l for op in other_pts)
    return 1.0 if score_side >= 0.0 else -1.0


def _emit_bond_items(
    items: List[VItem],
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    order: float,
    display: str,
    color: str,
    line_width: float,
    bold_width: float,
    bond_spacing: float,
    hash_spacing: float,
    double_side_hint: float,
    z_base: float,
    wide_end_meets_bold: bool = False,
) -> None:
    """Emit VLine / VPolygon / VWavy primitives for a chemical bond."""
    x1, y1 = p1
    x2, y2 = p2
    dx, dy = x2 - x1, y2 - y1
    length = math.hypot(dx, dy)
    if length < 1e-5:
        return
    ux, uy = dx / length, dy / length
    # Unit normal: (-uy, ux) aligns with ChemDraw DoublePosition="Left" (+1); (uy, -ux) aligns with "Right" (-1)
    nx, ny = -uy, ux

    disp_l = (display or "").lower()

    if abs(order - 2.0) < 0.2:
        # Parallel double bond
        sep = max(2.2, (bond_spacing / 100.0) * 25.2 if bond_spacing > 5 else 3.8)
        if abs(double_side_hint) < 1e-4:
            # Symmetric centered double bond (e.g. C=O or exocyclic C=C)
            half = 0.5 * sep
            items.append(VLine(x1 + nx * half, y1 + ny * half, x2 + nx * half, y2 + ny * half, stroke=color, width=line_width, z=z_base))
            items.append(VLine(x1 - nx * half, y1 - ny * half, x2 - nx * half, y2 - ny * half, stroke=color, width=line_width, z=z_base))
        else:
            side = 1.0 if double_side_hint >= 0 else -1.0
            items.append(VLine(x1, y1, x2, y2, stroke=color, width=line_width, z=z_base))
            trim = min(0.14 * length, 3.6)
            ix1, iy1 = x1 + ux * trim + nx * side * sep, y1 + uy * trim + ny * side * sep
            ix2, iy2 = x2 - ux * trim + nx * side * sep, y2 - uy * trim + ny * side * sep
            items.append(VLine(ix1, iy1, ix2, iy2, stroke=color, width=line_width, z=z_base))
        return

    if abs(order - 3.0) < 0.2:
        sep = max(2.4, 3.8)
        items.append(VLine(x1, y1, x2, y2, stroke=color, width=line_width, z=z_base))
        trim = min(0.10 * length, 2.8)
        for s in (-1.0, 1.0):
            items.append(
                VLine(
                    x1 + ux * trim + nx * s * sep,
                    y1 + uy * trim + ny * s * sep,
                    x2 - ux * trim + nx * s * sep,
                    y2 - uy * trim + ny * s * sep,
                    stroke=color,
                    width=line_width,
                    z=z_base,
                )
            )
        return

    if abs(order - 1.5) < 0.2:
        sep = 3.2
        side = 1.0 if double_side_hint >= 0 else -1.0
        items.append(VLine(x1, y1, x2, y2, stroke=color, width=line_width, z=z_base))
        trim = min(0.14 * length, 3.4)
        items.append(
            VLine(
                x1 + ux * trim + nx * side * sep,
                y1 + uy * trim + ny * side * sep,
                x2 - ux * trim + nx * side * sep,
                y2 - uy * trim + ny * side * sep,
                stroke=color,
                width=line_width,
                dash=(3.2, 2.6),
                z=z_base,
            )
        )
        return

    if disp_l == "bold":
        items.append(VLine(x1, y1, x2, y2, stroke=color, width=bold_width, cap="round", z=z_base))
        return

    if disp_l in ("wedgebegin", "wedgeend", "hollowwedgebegin"):
        if disp_l == "wedgeend":
            bx, by, ex, ey = x2, y2, x1, y1
        else:
            bx, by, ex, ey = x1, y1, x2, y2
        dnx, dny = -(ey - by) / length, (ex - bx) / length
        w_tip = 0.42 * line_width
        if wide_end_meets_bold and disp_l != "hollowwedgebegin":
            # Flush miter against an incident Bold bond (round cap radius = 0.5 * bold_width, zero jutting step!)
            w_end = 0.5 * bold_width
        else:
            w_end = max(bold_width * 0.68, 2.35)
        pts = (
            (bx + dnx * w_tip, by + dny * w_tip),
            (ex + dnx * w_end, ey + dny * w_end),
            (ex - dnx * w_end, ey - dny * w_end),
            (bx - dnx * w_tip, by - dny * w_tip),
        )
        if disp_l == "hollowwedgebegin":
            items.append(VPolygon(pts, fill="#FFFFFF", stroke=color, stroke_width=line_width, z=z_base))
        elif wide_end_meets_bold:
            items.append(VPolygon(pts, fill=color, stroke=None, stroke_width=0.0, z=z_base))
        else:
            items.append(VPolygon(pts, fill=color, stroke=color, stroke_width=0.5, z=z_base))
        return

    if disp_l in ("wedgedhashbegin", "wedgedhashend"):
        if disp_l == "wedgedhashend":
            bx, by, ex, ey = x2, y2, x1, y1
        else:
            bx, by, ex, ey = x1, y1, x2, y2
        dnx, dny = -(ey - by) / length, (ex - bx) / length
        step = max(3.0, hash_spacing * 0.72)
        n_bars = max(4, min(11, int(round(length / step))))
        w_end = max(bold_width * 0.66, 2.25)
        for k in range(1, n_bars + 1):
            t = k / float(n_bars + 0.3)
            px = bx + (ex - bx) * t
            py = by + (ey - by) * t
            hw = 0.45 * line_width + (w_end - 0.45 * line_width) * t
            items.append(
                VLine(
                    px - dnx * hw,
                    py - dny * hw,
                    px + dnx * hw,
                    py + dny * hw,
                    stroke=color,
                    width=max(1.0, line_width * 0.88),
                    cap="butt",
                    z=z_base,
                )
            )
        return

    if disp_l in ("dash", "hash"):
        items.append(VLine(x1, y1, x2, y2, stroke=color, width=line_width, dash=(3.8, 3.0), z=z_base))
        return

    if disp_l == "wavy":
        n_hw = _compute_wavy_half_waves(length, target_hw=4.2)
        amp_w = min(2.2, 0.55 * (length / float(n_hw)))
        items.append(VWavy(x1, y1, x2, y2, stroke=color, width=line_width, amplitude=amp_w, half_waves=n_hw, z=z_base))
        return

    items.append(VLine(x1, y1, x2, y2, stroke=color, width=line_width, cap="round", z=z_base))


def scene_to_vector_doc(scene: AssembledScene, pad: float = 18.0) -> VectorDoc:
    """Resolve an AssembledScene once into platform-neutral VectorDoc primitives."""
    style = scene.style or {}
    bond_len = float(style.get("bond_length", 25.2))
    label_size = float(style.get("label_size", 14.0))
    line_width = float(style.get("line_width", 1.59))
    bold_width = float(style.get("bold_width", 3.66))
    bond_spacing = float(style.get("bond_spacing", 16.0))
    hash_spacing = float(style.get("hash_spacing", 5.05))
    label_font_name = str(style.get("label_font_name", "Arial"))
    symbol_font_id = int(style.get("symbol_font_id", 7))
    symbol_font_name = str(style.get("symbol_font_name", "Symbol"))

    resolve_scene_color_table(scene)
    ctable = _color_table_from_style(style)
    bg_hex = ctable.get(2, "#FFFFFF")

    ensure_failed_arrow_label_clearance(scene, style)

    scene_meta = getattr(scene, "meta", {}) or {}
    has_slide_frame = bool(scene_meta.get("has_slide_frame"))
    tight_canvas = bool(scene_meta.get("tight_canvas", style.get("tight_canvas", False))) and not has_slide_frame
    if tight_canvas:
        pad_pt = float(scene_meta.get("canvas_pad_pt", style.get("canvas_pad_pt", 14.0)))
        eff_pad = max(6.0, pad_pt - 6.0)
    else:
        eff_pad = pad

    min_x, min_y, max_x, max_y = scene_bbox(scene, style, pad=eff_pad)
    hb = scene_heteroatom_label_bounds(scene, style)
    if hb is not None:
        lbl_margin = min(eff_pad, 4.0)
        min_x = min(min_x, hb[0] - lbl_margin)
        min_y = min(min_y, hb[1] - lbl_margin)
        max_x = max(max_x, hb[2] + lbl_margin)
        max_y = max(max_y, hb[3] + lbl_margin)
    ox, oy = min_x, min_y
    doc_w = max(80.0, max_x - min_x)
    doc_h = max(60.0, max_y - min_y)

    def sx(x: float) -> float:
        return x - ox

    def sy(y: float) -> float:
        return y - oy

    items: List[VItem] = []

    # 1. Frames (z bands mapped below molecules/captions)
    for fr in sorted(scene.frames, key=lambda f: int(f.get("z_layer", 1 if f.get("fill_solid") else 0))):
        if fr.get("layout_only"):
            continue
        z_l = int(fr.get("z_layer", 1 if fr.get("fill_solid") else 0))
        z_val = 2.0 if z_l <= -5 else (4.0 if z_l <= 0 else (6.0 if z_l == 1 else 62.0))
        col_f = _resolve_color_hex(int(fr.get("color_idx", 3)), ctable)
        rtype = str(fr.get("rect_type", "")).lower()
        fill_solid = bool(fr.get("fill_solid")) or ("filled" in rtype)
        has_shadow = ("shadow" in rtype) or bool(fr.get("shadow_size"))
        lw_f = float(fr.get("line_width", 1.2))
        crad_raw = float(fr.get("corner_radius", 0.0))
        w_f = abs(float(fr["x1"]) - float(fr["x0"]))
        h_f = abs(float(fr["y1"]) - float(fr["y0"]))
        if "roundedge" in rtype and crad_raw <= 0:
            crad_raw = 600.0
        r_pt = min(0.48 * min(w_f, h_f), crad_raw / 75.0) if crad_raw > 0 else 0.0
        dash_f = (4.5, 3.2) if "dashed" in rtype else None
        items.append(
            VRect(
                x1=sx(min(fr["x0"], fr["x1"])),
                y1=sy(min(fr["y0"], fr["y1"])),
                x2=sx(max(fr["x0"], fr["x1"])),
                y2=sy(max(fr["y0"], fr["y1"])),
                fill=col_f if fill_solid else (bg_hex if has_shadow else None),
                stroke=col_f if (lw_f > 0 and not fill_solid) else None,
                stroke_width=lw_f,
                dash=dash_f,
                rx=r_pt,
                ry=r_pt,
                shadow=has_shadow,
                z=z_val,
            )
        )

    # 2. Dividers
    for dv in scene.dividers:
        p1, p2 = dv["p1"], dv["p2"]
        lt = str(dv.get("line_type", "")).lower()
        if "wavy" in lt:
            dw_len = math.hypot(p2[0] - p1[0], p2[1] - p1[1])
            dw_hw = _compute_wavy_half_waves(dw_len, target_hw=4.2)
            items.append(
                VWavy(
                    sx(p1[0]), sy(p1[1]), sx(p2[0]), sy(p2[1]),
                    stroke=_resolve_color_hex(int(dv.get("color_idx", 3)), ctable),
                    width=float(dv.get("line_width", 1.4)),
                    amplitude=min(2.2, 0.55 * (dw_len / float(dw_hw))) if dw_len > 1e-4 else 2.2,
                    half_waves=dw_hw,
                    z=10.0,
                )
            )
        else:
            items.append(
                VLine(
                    sx(p1[0]), sy(p1[1]), sx(p2[0]), sy(p2[1]),
                    stroke=_resolve_color_hex(int(dv.get("color_idx", 3)), ctable),
                    width=float(dv.get("line_width", 1.4)),
                    dash=(4.5, 3.2) if "dashed" in lt else None,
                    z=10.0,
                )
            )

    # 3. Scene-level graphics (orbitals, sShaded spheres, brackets, arcs, symbols)
    for gr in getattr(scene, "graphics", []):
        gkind = gr.get("kind", "")
        gcol = _resolve_color_hex(int(gr.get("color_idx", 3)), ctable)
        glw = float(gr.get("line_width", 1.2))
        if gkind in ("orbital_sphere", "sphere"):
            cx, cy = gr["center"]
            r_o = float(gr.get("radius", 0.60 * bond_len))
            otype = str(gr.get("orbital_type", "sShaded") or "sShaded").lower()
            is_sh = ("shaded" in otype) or (otype in ("s", "sshaded", "sfilled"))
            is_fl = ("filled" in otype) or is_sh
            s_stroke_raw = gr.get("stroke_hex")
            if not s_stroke_raw and gr.get("stroke_color_idx") is not None:
                s_stroke_raw = _resolve_color_hex(int(gr["stroke_color_idx"]), ctable)
            s_stroke = str(s_stroke_raw) if s_stroke_raw else (None if is_fl else gcol)
            items.append(
                VOval(
                    cx=sx(cx),
                    cy=sy(cy),
                    rx=r_o,
                    ry=r_o,
                    fill=gcol if is_fl else None,
                    stroke=s_stroke,
                    stroke_width=float(gr.get("stroke_width", 1.0)) if s_stroke else 0.0,
                    gradient_sphere=is_sh,
                    z=40.0,
                )
            )
        elif gkind == "orbital_lobe":
            cx, cy = gr["center"]
            tx_o, ty_o = gr["tip"]
            otype = str(gr.get("orbital_type", "pFilled")).lower()
            is_filled = "filled" in otype or "shaded" in otype
            items.append(
                VOrbital(
                    cx=sx(cx),
                    cy=sy(cy),
                    tip_x=sx(tx_o),
                    tip_y=sy(ty_o),
                    lobe_width=0.38,
                    fill=gcol if is_filled else None,
                    stroke=gcol,
                    stroke_width=glw,
                    z=18.0,
                )
            )
        elif gkind == "bracket":
            p1, p2 = gr["p1"], gr["p2"]
            btype = str(gr.get("bracket_type", "Square"))
            lip_pt = max(4.5, min(10.0, float(gr.get("lip_size", 60.0)) / 9.0))
            items.append(
                VBracket(
                    x1=sx(p1[0]), y1=sy(p1[1]), x2=sx(p2[0]), y2=sy(p2[1]),
                    lip=lip_pt, stroke=gcol, width=max(1.2, glw), style=btype, z=48.0,
                )
            )
        elif gkind == "arc":
            p1, p2 = gr["p1"], gr["p2"]
            ang = float(gr.get("angular_size", 180.0))
            cx_a = 0.5 * (p1[0] + p2[0])
            cy_a = 0.5 * (p1[1] + p2[1])
            rx_a = abs(p2[0] - p1[0]) * 0.5 or 14.0
            ry_a = abs(p2[1] - p1[1]) * 0.5 or rx_a
            pts_arc: List[Tuple[float, float]] = []
            steps = max(16, int(abs(ang) / 6.0))
            for k in range(steps + 1):
                th = math.radians(-90.0 + (ang * k / float(steps)))
                pts_arc.append((sx(cx_a + rx_a * math.cos(th)), sy(cy_a + ry_a * math.sin(th))))
            items.append(VArc(points=tuple(pts_arc), stroke=gcol, width=glw, head_style="", z=46.0))
        elif gkind == "symbol":
            cx_s, cy_s = gr["center"]
            _emit_symbol_items(
                items,
                sx(cx_s),
                sy(cy_s),
                str(gr.get("symbol_type", "Electron")),
                float(gr.get("radius", 10.0)),
                gcol,
                z=42.0,
            )

    # Precompute global bond segments across all molecules so cross-fragment crosses_keys (markush_pg) emit gaps!
    global_mol_bonds: Dict[Tuple[str, str], Tuple[Tuple[float, float], Tuple[float, float], int]] = {}
    for mol_g in scene.molecules:
        for bd_g in mol_g.bonds:
            b_g, e_g = bd_g["b"], bd_g["e"]
            if b_g in mol_g.nodes and e_g in mol_g.nodes:
                global_mol_bonds[tuple(sorted((b_g, e_g)))] = (
                    (float(mol_g.nodes[b_g]["x"]), float(mol_g.nodes[b_g]["y"])),
                    (float(mol_g.nodes[e_g]["x"]), float(mol_g.nodes[e_g]["y"])),
                    int(bd_g.get("z_boost", 0)),
                )

    # 4. Molecules
    for mol in scene.molecules:
        # 4a. Highlight halos underneath molecules
        for hl in mol.halos:
            items.append(
                VOval(
                    cx=sx(hl.cx),
                    cy=sy(hl.cy),
                    rx=hl.radius,
                    ry=hl.radius,
                    fill=_resolve_color_hex(hl.color_idx, ctable, "#FFCCB2"),
                    stroke=None,
                    z=12.0,
                )
            )

        # 4b. Legend rounded boxes
        for bx in mol.boxes:
            bcol = _resolve_color_hex(bx.color_idx, ctable)
            items.append(
                VRect(
                    x1=sx(bx.x0), y1=sy(bx.y0), x2=sx(bx.x1), y2=sy(bx.y1),
                    fill=None, stroke=bcol, stroke_width=1.2, rx=7.0, ry=7.0, z=14.0,
                )
            )
            if bx.caption:
                items.append(
                    VText(
                        x=sx(bx.caption_xy[0]),
                        y=sy(bx.caption_xy[1]),
                        lines=((VTextRun(bx.caption, font_family=label_font_name, size=label_size, color=bcol, bold=True),),),
                        align="center",
                        z=54.0,
                    )
                )

        # 4c. Pre-compute adjacency & labeled nodes so bonds and sphere link stubs trim cleanly
        adj: Dict[str, List[str]] = {nid: [] for nid in mol.nodes}
        inc_bonds_map: Dict[str, List[Dict[str, Any]]] = {nid: [] for nid in mol.nodes}
        bond_orders_m: Dict[Tuple[str, str], float] = {}
        bold_atoms_m: Set[str] = set()
        for bd in mol.bonds:
            b_id, e_id = bd["b"], bd["e"]
            if b_id in mol.nodes and e_id in mol.nodes:
                adj[b_id].append(e_id)
                adj[e_id].append(b_id)
                inc_bonds_map[b_id].append(bd)
                inc_bonds_map[e_id].append(bd)
                ov_m = float(bd.get("order", 1.0) or 1.0)
                bond_orders_m[(b_id, e_id)] = ov_m
                bond_orders_m[(e_id, b_id)] = ov_m
                if str(bd.get("display") or "").strip().lower() == "bold":
                    bold_atoms_m.add(b_id)
                    bold_atoms_m.add(e_id)

        labeled_nodes: Set[str] = set()
        h_dir_map: Dict[str, int] = {}
        label_boxes: Dict[str, Tuple[float, float, float, float]] = {}
        resolved_label_vtexts: Dict[str, VText] = {}
        for aid, nd in mol.nodes.items():
            nbr_xs_chk = [float(mol.nodes[x]["x"]) for x in adj.get(aid, []) if x in mol.nodes]
            if nd.get("node_type") == "Fragment" and nd.get("fragment_data"):
                labeled_nodes.add(aid)
                fd = nd["fragment_data"]
                tl = fd["text_layout"]
                just_f = str(tl.get("justification", "Left"))
                tx_f = float(tl["x"])
                ty_f = float(tl["y"])
                nb_ids_f = [x for x in adj.get(aid, []) if x in mol.nodes]
                left_geom_f = False
                right_geom_f = False
                if len(nb_ids_f) == 1:
                    nb_f = mol.nodes[nb_ids_f[0]]
                    dx_f = float(nd["x"]) - float(nb_f["x"])
                    dy_f = float(nd["y"]) - float(nb_f["y"])
                    len_f = math.hypot(dx_f, dy_f)
                    if len_f > 1e-4:
                        left_geom_f = dx_f < -0.35 * len_f
                        right_geom_f = dx_f > 0.35 * len_f
                is_rev_f = (not tl.get("preserve_ltr")) and (
                    left_geom_f or (bool(tl.get("reversed_visual")) and not right_geom_f)
                )
                if is_rev_f and just_f != "Right":
                    just_f = "Right"
                    tx_f = float(nd["x"]) + 0.39 * label_size
                frag_disp = _flip_superatom_for_left(fd["label"]) if is_rev_f else fd["label"]
                spans = parse_atom_label(
                    frag_disp,
                    default_color_idx=int(nd.get("color_idx", 3)),
                    default_size=label_size,
                    label_font_id=int(style.get("label_font_id", 3)),
                    symbol_font_id=symbol_font_id,
                    style=style,
                )
                runs_l = _runs_from_spans(spans, ctable, label_font_name, symbol_font_id, symbol_font_name)
                if runs_l:
                    vt_f = VText(x=sx(tx_f), y=sy(ty_f), lines=runs_l, align=just_f.lower(), halo_fill=None, z=36.0)
                    resolved_label_vtexts[aid] = vt_f
                    gbox = _estimate_vtext_glyph_box(runs_l, vt_f.align, vt_f.x, vt_f.y, label_size)
                    if gbox is not None:
                        label_boxes[aid] = gbox
            elif (nd.get("custom_text") or nd.get("explicit_label")) and not nd.get("suppress_label"):
                labeled_nodes.add(aid)
                shown_raw = str(nd.get("custom_text") or nd.get("explicit_label") or "")
                explicit_just = str(nd.get("label_justification") or "").strip()
                if explicit_just.lower() == "center":
                    disp_lbl = shown_raw
                    just = "Center"
                    tx = float(nd["x"])
                    ty = float(nd["y"]) + 0.35 * label_size
                elif explicit_just.lower() in ("left", "right"):
                    disp_lbl = shown_raw
                    just = "Right" if explicit_just.lower() == "right" else "Left"
                    tx = float(nd["x"]) + (0.36 * label_size if just == "Right" else -0.36 * label_size)
                    ty = float(nd["y"]) + 0.39 * label_size
                else:
                    disp_lbl, just, tx, ty = resolve_atom_label_layout(nd, nbr_xs_chk, bond_len=bond_len, label_size=label_size)
                    nb_ids_g = [x for x in adj.get(aid, []) if x in mol.nodes]
                    if len(nb_ids_g) == 1:
                        nb_g = mol.nodes[nb_ids_g[0]]
                        dx_g = float(nd["x"]) - float(nb_g["x"])
                        dy_g = float(nd["y"]) - float(nb_g["y"])
                        len_g = math.hypot(dx_g, dy_g)
                        if len_g > 1e-4 and dx_g < -0.35 * len_g:
                            just = "Right"
                            tx = float(nd["x"]) + 0.36 * label_size
                            if disp_lbl == shown_raw:
                                disp_lbl = _flip_superatom_for_left(shown_raw)
                        elif (
                            len_g > 1e-4
                            and abs(dx_g) <= 0.25 * len_g
                            and shown_raw.strip().startswith("(")
                            and shown_raw.strip().endswith(")")
                        ):
                            disp_lbl = shown_raw.strip()
                            just = "Center"
                            tx = float(nd["x"])
                            ty = float(nd["y"]) + 0.35 * label_size
                spans = parse_atom_label(
                    disp_lbl,
                    default_color_idx=int(nd.get("color_idx", 3)),
                    default_size=label_size,
                    label_font_id=int(style.get("label_font_id", 3)),
                    symbol_font_id=symbol_font_id,
                    style=style,
                )
                chg = int(nd.get("charge", 0) or 0)
                if chg and not nd.get("suppress_inline_charge"):
                    spans.append({
                        "text": _charge_str(chg),
                        "font": int(style.get("label_font_id", 3)),
                        "size": label_size,
                        "face": 64,
                        "color_idx": int(nd.get("color_idx", 3)),
                    })
                runs_l = _runs_from_spans(spans, ctable, label_font_name, symbol_font_id, symbol_font_name)
                if runs_l:
                    vt_g = VText(x=sx(tx), y=sy(ty), lines=runs_l, align=just.lower(), halo_fill=None, z=36.0)
                    resolved_label_vtexts[aid] = vt_g
                    gbox = _estimate_vtext_glyph_box(runs_l, vt_g.align, vt_g.x, vt_g.y, label_size)
                    if gbox is not None:
                        label_boxes[aid] = gbox
            elif not nd.get("suppress_label"):
                nbr_pts_chk = [(float(mol.nodes[x]["x"]), float(mol.nodes[x]["y"])) for x in adj.get(aid, []) if x in mol.nodes]
                res_chk = _heteroatom_display(
                    nd, inc_bonds_map.get(aid, []), nbr_xs_chk, ctable, label_font_name, label_size, nbr_pts=nbr_pts_chk
                )
                if res_chk is not None:
                    labeled_nodes.add(aid)
                    runs_h, align_h, htx, hty = res_chk
                    vt_h = VText(x=sx(htx), y=sy(hty), lines=runs_h, align=align_h, halo_fill=None, z=36.0)
                    resolved_label_vtexts[aid] = vt_h
                    gbox = _estimate_vtext_glyph_box(runs_h, align_h, vt_h.x, vt_h.y, label_size)
                    if gbox is not None:
                        label_boxes[aid] = gbox
                    if len(runs_h[0]) >= 2:
                        if align_h == "left":
                            h_dir_map[aid] = 1
                        elif align_h == "right":
                            h_dir_map[aid] = -1

        # Sphere link stubs
        for sp in mol.spheres:
            if sp.attach_atom_id and sp.attach_atom_id in mol.nodes:
                an = mol.nodes[sp.attach_atom_id]
                p_start = (sx(an["x"]), sy(an["y"]))
                if is_sshaded_sphere(sp):
                    p_end_sp = (sx(sp.cx), sy(sp.cy))
                else:
                    dx_sp = sp.cx - an["x"]
                    dy_sp = sp.cy - an["y"]
                    dist_sp = math.hypot(dx_sp, dy_sp) or 1.0
                    ux_sp, uy_sp = dx_sp / dist_sp, dy_sp / dist_sp
                    p_end_sp = (sx(sp.cx - ux_sp * sp.radius), sy(sp.cy - uy_sp * sp.radius))
                p_start, p_end_sp = _trim_seg(
                    p_start,
                    p_end_sp,
                    sp.attach_atom_id in labeled_nodes,
                    False,
                    label_size,
                    start_box=label_boxes.get(sp.attach_atom_id),
                    line_width=line_width,
                )
                lcol = _resolve_color_hex(sp.link_color_idx if sp.link_color_idx is not None else 3, ctable)
                lw_sp = bold_width if sp.display_link == "Bold" else line_width
                items.append(VLine(p_start[0], p_start[1], p_end_sp[0], p_end_sp[1], stroke=lcol, width=lw_sp, z=24.0))

        # Crossing-bond white gap detection + ordered bond Z (supports both intra-mol and cross-fragment!)
        sorted_bonds = sorted(mol.bonds, key=lambda b: int(b.get("z_boost", 0)))
        cross_under_keys: Set[Tuple[str, str]] = set()
        for i in range(len(sorted_bonds)):
            b1 = sorted_bonds[i]
            if b1["b"] not in mol.nodes or b1["e"] not in mol.nodes:
                continue
            p1 = (mol.nodes[b1["b"]]["x"], mol.nodes[b1["b"]]["y"])
            p2 = (mol.nodes[b1["e"]]["x"], mol.nodes[b1["e"]]["y"])
            k1 = tuple(sorted((b1["b"], b1["e"])))
            for ck in b1.get("crosses_keys", []):
                ck_s = tuple(sorted(ck))
                if ck_s in global_mol_bonds:
                    q1, q2, oz = global_mol_bonds[ck_s]
                    if int(b1.get("z_boost", 0)) > oz and _seg_intersect_param(p1, p2, q1, q2) is not None:
                        cross_under_keys.add(k1)
            for j in range(i + 1, len(sorted_bonds)):
                b2 = sorted_bonds[j]
                if {b1["b"], b1["e"]} & {b2["b"], b2["e"]}:
                    continue
                if b2["b"] not in mol.nodes or b2["e"] not in mol.nodes:
                    continue
                p3 = (mol.nodes[b2["b"]]["x"], mol.nodes[b2["b"]]["y"])
                p4 = (mol.nodes[b2["e"]]["x"], mol.nodes[b2["e"]]["y"])
                if _seg_intersect_param(p1, p2, p3, p4) is not None:
                    cross_under_keys.add(tuple(sorted((b2["b"], b2["e"]))))

        for rank_b, bd in enumerate(sorted_bonds):
            b_id, e_id = bd["b"], bd["e"]
            if b_id not in mol.nodes or e_id not in mol.nodes:
                continue
            nb_pt = mol.nodes[b_id]
            ne_pt = mol.nodes[e_id]
            p1 = (sx(nb_pt["x"]), sy(nb_pt["y"]))
            p2 = (sx(ne_pt["x"]), sy(ne_pt["y"]))
            ord_v = float(bd.get("order", 1.0) or 1.0)
            disp = str(bd.get("display") or "")
            if not disp and str(bd.get("kind", "") or "").lower() == "hbond":
                disp = "Dash"
            bcol = _resolve_color_hex(int(bd.get("color_idx", 3)), ctable)
            ksort = tuple(sorted((b_id, e_id)))
            z_b = 20.0 + float(bd.get("z_boost", 0)) * 2.5 + rank_b * 0.01

            # Determine double-bond inner side (explicit DoublePosition, ring interior, or open sp2 vertex)
            mol_elems = {k_e: int(v_e.get("element", 6)) for k_e, v_e in mol.nodes.items()}
            dbl_hint = _compute_double_side_hint(
                ord_v,
                str(bd.get("double_position") or ""),
                b_id,
                e_id,
                p1,
                p2,
                adj,
                lambda xid: (sx(mol.nodes[xid]["x"]), sy(mol.nodes[xid]["y"])),
                bond_orders=bond_orders_m,
                elements=mol_elems,
            )

            disp_low = disp.strip().lower()
            tp1, tp2 = _trim_seg(
                p1,
                p2,
                b_id in labeled_nodes,
                e_id in labeled_nodes,
                label_size,
                start_h_dir=h_dir_map.get(b_id, 0),
                end_h_dir=h_dir_map.get(e_id, 0),
                is_wavy=(disp_low == "wavy"),
                start_box=label_boxes.get(b_id),
                end_box=label_boxes.get(e_id),
                line_width=line_width,
            )
            if ksort in cross_under_keys:
                gap_bg = _bg_fill_at(0.5 * (tp1[0] + tp2[0]), 0.5 * (tp1[1] + tp2[1]), items, bg_hex)
                gdx, gdy = tp2[0] - tp1[0], tp2[1] - tp1[1]
                glen = math.hypot(gdx, gdy)
                if glen > 1e-4:
                    gtrim = min(0.16 * glen, max(bold_width * 1.25, 4.5))
                    gux, guy = gdx / glen, gdy / glen
                    items.append(
                        VLine(
                            tp1[0] + gux * gtrim,
                            tp1[1] + guy * gtrim,
                            tp2[0] - gux * gtrim,
                            tp2[1] - guy * gtrim,
                            stroke=gap_bg,
                            width=max(line_width * 3.6, bold_width * 1.45),
                            cap="butt",
                            z=z_b - 0.1,
                        )
                    )

            wide_end_bold = (
                (disp_low == "wedgebegin" and e_id in bold_atoms_m)
                or (disp_low == "wedgeend" and b_id in bold_atoms_m)
            )
            _emit_bond_items(
                items,
                tp1,
                tp2,
                order=ord_v,
                display=disp,
                color=bcol,
                line_width=line_width,
                bold_width=bold_width,
                bond_spacing=bond_spacing,
                hash_spacing=hash_spacing,
                double_side_hint=dbl_hint,
                z_base=z_b,
                wide_end_meets_bold=wide_end_bold,
            )

        # 4e. Extra per-molecule wavy scission lines
        for eln in getattr(mol, "extra_lines", []):
            p1, p2 = eln["p1"], eln["p2"]
            lt_e = str(eln.get("line_type", "")).lower()
            ecol = _resolve_color_hex(int(eln.get("color_idx", 3)), ctable)
            elw = float(eln.get("line_width", 1.5))
            if "wavy" in lt_e:
                ew_len = math.hypot(p2[0] - p1[0], p2[1] - p1[1])
                ew_hw = _compute_wavy_half_waves(ew_len, target_hw=4.0)
                items.append(
                    VWavy(
                        sx(p1[0]), sy(p1[1]), sx(p2[0]), sy(p2[1]),
                        stroke=ecol, width=elw,
                        amplitude=min(2.2, 0.55 * (ew_len / float(ew_hw))) if ew_len > 1e-4 else 2.2,
                        half_waves=ew_hw,
                        z=30.0,
                    )
                )
            else:
                items.append(VLine(sx(p1[0]), sy(p1[1]), sx(p2[0]), sy(p2[1]), stroke=ecol, width=elw, z=30.0))

        # 4f. Atom labels (Fragments, GenericNicknames, heteroatoms) & radical dots
        for aid, nd in mol.nodes.items():
            vt_lbl = resolved_label_vtexts.get(aid)
            if vt_lbl is not None:
                items.append(vt_lbl)

            # Radical electron dot
            if int(nd.get("radical", 0) or 0) >= 1 and nd.get("node_type") != "Fragment":
                nbr_angs = [
                    math.atan2(mol.nodes[x]["y"] - nd["y"], mol.nodes[x]["x"] - nd["x"])
                    for x in adj.get(aid, [])
                    if x in mol.nodes
                ]
                if not nbr_angs:
                    open_ang = -math.pi * 0.25
                elif len(nbr_angs) == 1:
                    open_ang = nbr_angs[0] + math.pi
                else:
                    s_angs = sorted(nbr_angs)
                    best_gap = -1.0
                    open_ang = 0.0
                    for idx_a in range(len(s_angs)):
                        a_curr = s_angs[idx_a]
                        a_next = s_angs[(idx_a + 1) % len(s_angs)] + (2.0 * math.pi if idx_a + 1 == len(s_angs) else 0.0)
                        if (a_next - a_curr) > best_gap:
                            best_gap = a_next - a_curr
                            open_ang = a_curr + 0.5 * best_gap
                has_lbl = bool(
                    nd.get("custom_text")
                    or nd.get("explicit_label")
                    or int(nd.get("element", 6)) != 6
                    or int(nd.get("charge") or 0) != 0
                    or int(nd.get("isotope") or 0) != 0
                    or len(nbr_angs) == 0
                )
                dot_dist = (0.52 * bond_len) if has_lbl else max(5.5, min(6.5, 0.24 * bond_len))
                rx_d = nd["x"] + dot_dist * math.cos(open_ang)
                ry_d = nd["y"] + dot_dist * math.sin(open_ang)
                rcol = _resolve_color_hex(int(nd.get("color_idx", 3)), ctable)
                rad_cnt = int(nd.get("radical", 0) or 0)
                if rad_cnt >= 2:
                    tx_p = -math.sin(open_ang) * 2.1
                    ty_p = math.cos(open_ang) * 2.1
                    for sign_d in (-1.0, 1.0):
                        items.append(VDot(cx=sx(rx_d + sign_d * tx_p), cy=sy(ry_d + sign_d * ty_p), r=2.0, fill=rcol, z=38.0))
                else:
                    items.append(VDot(cx=sx(rx_d), cy=sy(ry_d), r=2.0, fill=rcol, z=38.0))

        # 4g. Shaded sugar/legend spheres + labels
        for sp in mol.spheres:
            scol = str(sp.fill_hex) if getattr(sp, "fill_hex", None) else _resolve_color_hex(sp.color_idx, ctable, "#F5E3E3")
            tcol = str(sp.text_color_hex) if getattr(sp, "text_color_hex", None) else _resolve_color_hex(sp.text_color_idx, ctable, "#000000")
            s_stroke: Optional[str] = None
            if getattr(sp, "stroke_hex", None):
                s_stroke = str(sp.stroke_hex)
            elif getattr(sp, "stroke_color_idx", None) is not None:
                s_stroke = _resolve_color_hex(int(sp.stroke_color_idx), ctable)
            items.append(
                VOval(
                    cx=sx(sp.cx),
                    cy=sy(sp.cy),
                    rx=sp.radius,
                    ry=sp.radius,
                    fill=scol,
                    stroke=s_stroke,
                    stroke_width=1.0 if s_stroke else 0.0,
                    gradient_sphere=True,
                    z=40.0,
                )
            )
            if str(sp.label or "").strip():
                sp_sz = (
                    float(sp.label_size)
                    if getattr(sp, "label_size", None) is not None
                    else (round(0.554 * bond_len, 1) if is_sshaded_sphere(sp) else label_size * 0.85)
                )
                items.append(
                    VText(
                        x=sx(sp.cx),
                        y=sy(sp.cy + 0.34 * sp_sz),
                        lines=((VTextRun(sp.label, font_family=label_font_name, size=sp_sz, color=tcol, bold=True),),),
                        align="center",
                        z=41.0,
                    )
                )

        # 4h. Per-molecule graphics (e.g. symmetric anhydride parentheses) & captions (e.g. subscript "2")
        for gr in getattr(mol, "graphics", []):
            gkind = gr.get("kind", "")
            gcol = _resolve_color_hex(int(gr.get("color_idx", 3)), ctable)
            glw = float(gr.get("line_width", 1.2))
            if gkind in ("orbital_sphere", "sphere"):
                cx_m, cy_m = gr["center"]
                r_m = float(gr.get("radius", 0.60 * bond_len))
                otype = str(gr.get("orbital_type", "sShaded") or "sShaded").lower()
                is_sh = ("shaded" in otype) or (otype in ("s", "sshaded", "sfilled"))
                is_fl = ("filled" in otype) or is_sh
                s_stroke_m = gr.get("stroke_hex")
                if not s_stroke_m and gr.get("stroke_color_idx") is not None:
                    s_stroke_m = _resolve_color_hex(int(gr["stroke_color_idx"]), ctable)
                s_stroke_m = str(s_stroke_m) if s_stroke_m else (None if is_fl else gcol)
                items.append(
                    VOval(
                        cx=sx(cx_m),
                        cy=sy(cy_m),
                        rx=r_m,
                        ry=r_m,
                        fill=gcol if is_fl else None,
                        stroke=s_stroke_m,
                        stroke_width=float(gr.get("stroke_width", 1.0)) if s_stroke_m else 0.0,
                        gradient_sphere=is_sh,
                        z=40.0,
                    )
                )
            elif gkind == "orbital_lobe":
                cx_m, cy_m = gr["center"]
                tx_om, ty_om = gr["tip"]
                otype = str(gr.get("orbital_type", "pFilled")).lower()
                is_filled = "filled" in otype or "shaded" in otype
                items.append(
                    VOrbital(
                        cx=sx(cx_m), cy=sy(cy_m), tip_x=sx(tx_om), tip_y=sy(ty_om),
                        lobe_width=0.38, fill=gcol if is_filled else None,
                        stroke=gcol, stroke_width=glw, z=18.0,
                    )
                )
            elif gkind == "bracket":
                p1_m, p2_m = gr["p1"], gr["p2"]
                btype = str(gr.get("bracket_type", "Square"))
                lip_pt = max(4.5, min(10.0, float(gr.get("lip_size", 60.0)) / 9.0))
                items.append(
                    VBracket(
                        x1=sx(p1_m[0]), y1=sy(p1_m[1]), x2=sx(p2_m[0]), y2=sy(p2_m[1]),
                        lip=lip_pt, stroke=gcol, width=max(1.2, glw), style=btype, z=48.0,
                    )
                )
            elif gkind == "arc":
                p1_m, p2_m = gr["p1"], gr["p2"]
                ang_m = float(gr.get("angular_size", 180.0))
                cx_am, cy_am = 0.5 * (p1_m[0] + p2_m[0]), 0.5 * (p1_m[1] + p2_m[1])
                rx_am = abs(p2_m[0] - p1_m[0]) * 0.5 or 14.0
                ry_am = abs(p2_m[1] - p1_m[1]) * 0.5 or rx_am
                steps_m = max(16, int(abs(ang_m) / 6.0))
                pts_am = tuple(
                    (
                        sx(cx_am + rx_am * math.cos(math.radians(-90.0 + ang_m * k / float(steps_m)))),
                        sy(cy_am + ry_am * math.sin(math.radians(-90.0 + ang_m * k / float(steps_m)))),
                    )
                    for k in range(steps_m + 1)
                )
                items.append(VArc(points=pts_am, stroke=gcol, width=glw, head_style="", z=46.0))
            elif gkind == "symbol":
                cx_sm, cy_sm = gr["center"]
                _emit_symbol_items(
                    items, sx(cx_sm), sy(cy_sm),
                    str(gr.get("symbol_type", "Electron")),
                    float(gr.get("radius", 10.0)), gcol, z=42.0,
                )
        for cap in getattr(mol, "captions", []):
            csz_mc = float(cap.get("size", label_size))
            spans_mc = parse_rich_text(
                cap["text"],
                default_color_idx=int(cap.get("color_idx", 3)),
                default_size=csz_mc,
                default_face=int(cap.get("face", 0)),
                label_font_id=int(cap.get("font_id", style.get("label_font_id", 3))),
                symbol_font_id=symbol_font_id,
                style=style,
            )
            runs_mc = _runs_from_spans(spans_mc, ctable, label_font_name, symbol_font_id, symbol_font_name)
            if runs_mc:
                items.append(
                    VText(
                        x=sx(float(cap["x"])),
                        y=sy(float(cap["y"])),
                        lines=runs_mc,
                        align=str(cap.get("justification", "Center")).lower(),
                        z=54.0,
                    )
                )

    # 5. Scene arrows (straight, equilibrium HalfLeft, retro/hollow, no_go slashes, and curved arcs!)
    for arr in scene.arrows:
        acol = _resolve_color_hex(int(arr.get("color_idx", 3)), ctable)
        lw_a = float(arr.get("line_width", 1.5))
        lt_a = str(arr.get("line_type", "")).lower()
        dash_a = (4.5, 3.2) if "dashed" in lt_a else None
        ht_raw_a = str(arr.get("head_type", "Full") or "").strip()
        tt_raw_a = str(arr.get("tail_type", "") or "").strip()
        astyle_raw_a = str(arr.get("arrow_style", "Solid") or "Solid").strip()
        if astyle_raw_a.lower() == "none":
            ht_a = ""
            tt_a = ""
            astyle_a = "Solid"
        else:
            ht_a = "" if ht_raw_a.lower() in ("", "none", "unspecified") else ht_raw_a
            tt_a = "" if tt_raw_a.lower() in ("", "none", "unspecified") else tt_raw_a
            astyle_a = "Solid" if (not ht_a and not tt_a and astyle_raw_a.lower() in ("hollow", "angle")) else astyle_raw_a
        hscale = max(0.75, float(arr.get("head_size", 1000)) / 1000.0)
        h_size = 7.5 * hscale
        h_wid = 4.2 * hscale

        if arr.get("angular_size") is not None and arr.get("center") is not None:
            items.append(
                _build_varc_from_spec(
                    arr,
                    sx,
                    sy,
                    stroke=acol,
                    width=lw_a,
                    dash=dash_a,
                    head_style=ht_a,
                    head_size=h_size * 0.88,
                    head_width=h_wid * 0.88,
                    z=50.0,
                )
            )
        else:
            tx, ty = arr["tail"]
            hx, hy = arr["head"]
            items.append(
                VArrow(
                    x1=sx(tx), y1=sy(ty), x2=sx(hx), y2=sy(hy),
                    stroke=acol,
                    width=lw_a,
                    head_style=ht_a,
                    tail_style=tt_a,
                    arrow_style=astyle_a,
                    head_size=h_size,
                    head_width=h_wid,
                    dash=dash_a,
                    shaft_spacing=float(arr.get("shaft_spacing", 0.0)),
                    z=50.0,
                )
            )

        for sp1, sp2 in arr.get("slash_lines", []):
            items.append(VLine(sx(sp1[0]), sy(sp1[1]), sx(sp2[0]), sy(sp2[1]), stroke=acol, width=1.8, z=51.0))

    # 6. Scene captions (highest normal z=55, or header band z=64)
    label_font_id = int(style.get("label_font_id", 3))
    for cap in scene.captions:
        just = str(cap.get("justification", "Center")).lower()
        ccol_idx = int(cap.get("color_idx", 3))
        csz = float(cap.get("size", label_size))
        cface = int(cap.get("face", 0))
        cfont = int(cap.get("font_id", label_font_id))
        spans = parse_rich_text(
            cap["text"],
            default_color_idx=ccol_idx,
            default_size=csz,
            default_face=cface,
            label_font_id=cfont,
            symbol_font_id=symbol_font_id,
            style=style,
        )
        runs_c = _runs_from_spans(spans, ctable, label_font_name, symbol_font_id, symbol_font_name)
        if runs_c:
            z_cap = 68.0 if csz >= label_size + 2.0 else 65.0
            items.append(
                VText(
                    x=sx(cap["x"]),
                    y=sy(cap["y"]),
                    lines=runs_c,
                    align=just,
                    z=z_cap,
                )
            )

    return VectorDoc(width=doc_w, height=doc_h, bg=bg_hex, items=tuple(items))


def _rgb01_to_hex(elem: ET.Element) -> str:
    try:
        r = max(0, min(255, int(round(float(elem.attrib.get("r", "0")) * 255.0))))
        g = max(0, min(255, int(round(float(elem.attrib.get("g", "0")) * 255.0))))
        b = max(0, min(255, int(round(float(elem.attrib.get("b", "0")) * 255.0))))
        return f"#{r:02X}{g:02X}{b:02X}"
    except Exception:
        return "#000000"


def _parse_xy_str(s: Optional[str]) -> Tuple[float, float]:
    if not s:
        return (0.0, 0.0)
    parts = s.strip().split()
    return (float(parts[0]), float(parts[1]))


def _parse_bbox_str(s: Optional[str]) -> Tuple[float, float, float, float]:
    if not s:
        return (0.0, 0.0, 0.0, 0.0)
    parts = [float(x) for x in s.strip().split()[:4]]
    while len(parts) < 4:
        parts.append(0.0)
    return (parts[0], parts[1], parts[2], parts[3])


def cdxml_to_vector_doc(cdxml_path: Union[str, Path], pad: float = 18.0) -> VectorDoc:
    """Clean-room XML parser converting a public-DTD CDXML file into VectorDoc."""
    root = ET.parse(str(cdxml_path)).getroot()
    bond_len = float(root.attrib.get("BondLength", "25.2"))
    label_size = float(root.attrib.get("LabelSize", "14.0"))
    line_width = float(root.attrib.get("LineWidth", "1.59"))
    bold_width = float(root.attrib.get("BoldWidth", "3.66"))
    bond_spacing = float(root.attrib.get("BondSpacing", "16"))
    hash_spacing = float(root.attrib.get("HashSpacing", "5.05"))

    # Per public CDXML spec: color="0"=black, "1"=white, "2"=bg (colortable[0]), "3"=fg (colortable[1]), ...
    ctable: Dict[int, str] = {0: "#000000", 1: "#FFFFFF", 2: "#FFFFFF", 3: "#000000"}
    ct_el = root.find("colortable")
    if ct_el is not None:
        for idx, c_el in enumerate(ct_el.findall("color")):
            ctable[idx + 2] = _rgb01_to_hex(c_el)
    bg_hex = ctable.get(int(root.attrib.get("bgcolor", "2")), "#FFFFFF")

    fonts: Dict[int, Tuple[str, bool]] = {3: ("Arial", False), 7: ("Symbol", True)}
    ft_el = root.find("fonttable")
    if ft_el is not None:
        for f_el in ft_el.findall("font"):
            fid = int(f_el.attrib.get("id", "3"))
            fname = f_el.attrib.get("name", "Arial")
            fonts[fid] = (fname, fname.lower() == "symbol")

    pages = root.findall("page") or [root]
    items: List[VItem] = []
    doc_w = 80.0
    y_cursor = 0.0
    for page_idx, page in enumerate(pages):
        pw, ph = _render_cdxml_page_into(
            page=page,
            items=items,
            y_offset=y_cursor,
            pad=pad,
            bond_len=bond_len,
            label_size=label_size,
            line_width=line_width,
            bold_width=bold_width,
            bond_spacing=bond_spacing,
            hash_spacing=hash_spacing,
            ctable=ctable,
            bg_hex=bg_hex,
            fonts=fonts,
        )
        doc_w = max(doc_w, pw)
        y_cursor += ph + (36.0 if page_idx + 1 < len(pages) else 0.0)
    doc_h = max(60.0, y_cursor)
    return VectorDoc(width=doc_w, height=doc_h, bg=bg_hex, items=tuple(items))


def _render_cdxml_page_into(
    page: ET.Element,
    items: List[VItem],
    y_offset: float,
    pad: float,
    bond_len: float,
    label_size: float,
    line_width: float,
    bold_width: float,
    bond_spacing: float,
    hash_spacing: float,
    ctable: Dict[int, str],
    bg_hex: str,
    fonts: Dict[int, Tuple[str, bool]],
) -> Tuple[float, float]:
    # First collect coordinates to normalize bounding box (skipping hidden inner atoms of folded Fragment nodes)
    raw_xs: List[float] = []
    raw_ys: List[float] = []

    def _iter_visible_bbox_elems(parent: ET.Element, parent_tag: str = ""):
        for ch in parent:
            yield ch, parent_tag
            if ch.tag == "n" and ch.attrib.get("NodeType") == "Fragment":
                # Folded superatoms display only their <t> label, not their hidden inner <fragment> atoms
                for sub_ch in ch:
                    if sub_ch.tag != "fragment":
                        yield sub_ch, "n"
                        yield from _iter_visible_bbox_elems(sub_ch, sub_ch.tag)
            else:
                yield from _iter_visible_bbox_elems(ch, ch.tag)

    for elem, p_tag in _iter_visible_bbox_elems(page):
        if "p" in elem.attrib:
            px, py = _parse_xy_str(elem.attrib["p"])
            raw_xs.append(px)
            raw_ys.append(py)
            if elem.tag == "t":
                raw_tj = (
                    elem.attrib.get("Justification")
                    or elem.attrib.get("LabelJustification")
                    or elem.attrib.get("LabelAlignment")
                    or ""
                ).strip().lower()
                t_just = raw_tj if raw_tj in ("left", "right", "center") else ""
                line_ws: List[float] = [0.0]
                max_sz_t = 0.0
                for s_el in elem.findall(".//s"):
                    stxt = s_el.text or ""
                    ssz = float(s_el.attrib.get("size", label_size))
                    sfc = int(s_el.attrib.get("face", "0"))
                    max_sz_t = max(max_sz_t, ssz)
                    eff_sz = ssz * (0.72 if ((sfc & 96) in (32, 64)) else 1.0)
                    parts_t = stxt.split("\n")
                    for idx_pt, part_t in enumerate(parts_t):
                        if idx_pt > 0:
                            line_ws.append(0.0)
                        line_ws[-1] += len(part_t) * 0.58 * eff_sz
                tw_t = max(line_ws) if line_ws else 0.0
                if tw_t > 0.5:
                    if t_just == "right":
                        raw_xs.append(px - tw_t)
                    elif t_just == "center":
                        raw_xs.extend([px - 0.5 * tw_t, px + 0.5 * tw_t])
                    elif not t_just and p_tag == "n":
                        # Node <t> without explicit justification may infer Right or Left from incident bond
                        raw_xs.extend([px - tw_t, px + tw_t])
                    else:
                        raw_xs.append(px + tw_t)
                if max_sz_t > 0.0:
                    raw_ys.append(py - 0.80 * max_sz_t)
                    if p_tag == "n":
                        raw_ys.append(py + 0.50 * max_sz_t)
                    if len(line_ws) > 1:
                        raw_ys.append(py + (len(line_ws) - 1) * 1.24 * max_sz_t + 0.25 * max_sz_t)
        if "BoundingBox" in elem.attrib:
            bx0, by0, bx1, by1 = _parse_bbox_str(elem.attrib["BoundingBox"])
            raw_xs.extend([bx0, bx1])
            raw_ys.extend([by0, by1])
        for k in ("Tail3D", "Head3D", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D"):
            if k in elem.attrib:
                px, py = _parse_xy_str(elem.attrib[k])
                raw_xs.append(px)
                raw_ys.append(py)
        # Include full circular bounds (cx +- rx, cy +- ry) for Oval and s-type Orbital spheres
        if "Center3D" in elem.attrib and "MajorAxisEnd3D" in elem.attrib:
            is_sphere_elem = False
            if elem.tag == "graphic":
                gt_bb = elem.attrib.get("GraphicType", "")
                ot_bb = elem.attrib.get("OrbitalType", "").lower()
                is_sphere_elem = gt_bb == "Oval" or (gt_bb == "Orbital" and ot_bb in ("s", "sshaded", "sfilled"))
            elif elem.tag == "orbital":
                ot_bb = elem.attrib.get("OrbitalType", "").lower()
                is_sphere_elem = ot_bb in ("s", "sshaded", "sfilled")
            if is_sphere_elem:
                cx_bb, cy_bb = _parse_xy_str(elem.attrib["Center3D"])
                mx_bb, my_bb = _parse_xy_str(elem.attrib["MajorAxisEnd3D"])
                rx_bb = math.hypot(mx_bb - cx_bb, my_bb - cy_bb)
                if "MinorAxisEnd3D" in elem.attrib:
                    nx_bb, ny_bb = _parse_xy_str(elem.attrib["MinorAxisEnd3D"])
                    ry_bb = math.hypot(nx_bb - cx_bb, ny_bb - cy_bb) or rx_bb
                else:
                    ry_bb = rx_bb
                raw_xs.extend([cx_bb - rx_bb, cx_bb + rx_bb])
                raw_ys.extend([cy_bb - ry_bb, cy_bb + ry_bb])

    if raw_xs and raw_ys:
        min_x, max_x = min(raw_xs) - pad, max(raw_xs) + pad
        min_y, max_y = min(raw_ys) - pad, max(raw_ys) + pad
    else:
        bb = _parse_bbox_str(page.attrib.get("BoundingBox", "0 0 540 720"))
        min_x, min_y, max_x, max_y = bb

    ox, oy = min_x, min_y - y_offset
    doc_w = max(80.0, max_x - min_x)
    doc_h = max(60.0, max_y - min_y)

    def sx(x: float) -> float:
        return x - ox

    def sy(y: float) -> float:
        return y - oy

    def _expand_chem_run(r: VTextRun) -> List[VTextRun]:
        if r.is_symbol or r.script != "normal":
            return [r]
        if not any(ch.isdigit() for ch in r.text) and "Rf" not in r.text:
            return [r]
        base_face = (1 if r.bold else 0) | (2 if r.italic else 0)
        spans_sub = parse_atom_label(
            r.text,
            default_color_idx=3,
            default_size=r.size,
            style={"label_font_id": 3, "symbol_font_id": 7, "color_indices": {}},
        )
        if not spans_sub:
            return [r]
        out_r: List[VTextRun] = []
        for sp in spans_sub:
            fc_s = int(sp.get("face", 0)) | base_face
            is_sym_s = int(sp.get("font", 3)) == 7
            scr_s = "super" if (fc_s & 64) else ("sub" if (fc_s & 32) else "normal")
            out_r.append(
                VTextRun(
                    text=str(sp.get("text", "")),
                    font_family="Symbol" if is_sym_s else r.font_family,
                    size=r.size,
                    color=r.color,
                    bold=bool(fc_s & 1),
                    italic=bool(fc_s & 2),
                    script=scr_s,
                    is_symbol=is_sym_s,
                )
            )
        return out_r or [r]

    def _norm_just(val: Optional[str]) -> str:
        s = str(val or "").strip().lower()
        return s if s in ("left", "right", "center") else ""

    def _parse_t(
        t_el: ET.Element,
        fallback_col: int = 3,
        *,
        expand_formula_flag: bool = True,
        fallback_xy: Optional[Tuple[float, float]] = None,
        fallback_just: Optional[str] = None,
    ) -> Tuple[Tuple[Tuple[VTextRun, ...], ...], str, float, float]:
        lines: List[List[VTextRun]] = [[]]
        for s_el in t_el.findall(".//s"):
            txt = s_el.text or ""
            fid = int(s_el.attrib.get("font", "3"))
            ffam, is_sym = fonts.get(fid, ("Arial", fid == 7))
            sz = float(s_el.attrib.get("size", label_size))
            col = _resolve_color_hex(int(s_el.attrib.get("color", fallback_col)), ctable)
            fc = int(s_el.attrib.get("face", "0"))
            is_formula = (fc & 96) == 96
            script = "normal" if is_formula else ("super" if (fc & 64) else ("sub" if (fc & 32) else "normal"))
            parts = txt.split("\n")
            for idx_p, part in enumerate(parts):
                if idx_p > 0:
                    lines.append([])
                if part:
                    run_obj = VTextRun(
                        text=part, font_family=ffam, size=sz, color=col,
                        bold=bool(fc & 1), italic=bool(fc & 2), script=script, is_symbol=is_sym,
                    )
                    if expand_formula_flag and is_formula and not is_sym:
                        lines[-1].extend(_expand_formula_run(run_obj))
                    else:
                        lines[-1].append(run_obj)
        non_empty_lines = tuple(tuple(ln) for ln in lines if ln)
        plain_txt = "".join(r.text for ln in non_empty_lines for r in ln).strip()
        eff_sz = max((r.size for ln in non_empty_lines for r in ln), default=label_size)
        explicit_just = (
            _norm_just(t_el.attrib.get("Justification"))
            or _norm_just(t_el.attrib.get("LabelJustification"))
            or _norm_just(t_el.attrib.get("LabelAlignment"))
            or _norm_just(fallback_just)
        )
        has_p = bool((t_el.attrib.get("p") or "").strip())
        if has_p:
            tx, ty = _parse_xy_str(t_el.attrib.get("p"))
            if explicit_just:
                just = explicit_just
            elif (
                fallback_xy is not None
                and abs(tx - fallback_xy[0]) < 0.15 * eff_sz
                and (len(plain_txt) == 1 or (plain_txt.startswith("(") and plain_txt.endswith(")")))
            ):
                just = "center"
            else:
                just = "left"
        elif fallback_xy is not None:
            is_short_or_paren = (len(plain_txt) <= 2) or (plain_txt.startswith("(") and plain_txt.endswith(")"))
            just = explicit_just or ("center" if is_short_or_paren else "left")
            ty = fallback_xy[1] + 0.35 * eff_sz
            if just == "center":
                tx = fallback_xy[0]
            elif just == "right":
                tx = fallback_xy[0] + 0.36 * eff_sz
            else:
                tx = fallback_xy[0] - 0.36 * eff_sz
        else:
            tx, ty = (0.0, 0.0)
            just = explicit_just or "left"
        return non_empty_lines, just, sx(tx), sy(ty)

    def _iter_page_children(container: ET.Element):
        for ch in container:
            if ch.tag == "group":
                yield from _iter_page_children(ch)
            else:
                yield ch

    page_children = list(_iter_page_children(page))
    # Pre-collect all fragment bonds on the page so intra- and cross-fragment CrossingBonds resolve
    # with guaranteed z(under) < z(halo) < z(over) even when Z attributes are missing or identical!
    global_bond_info: Dict[str, Dict[str, Any]] = {}
    bond_seq_counter = 0
    for pc in page_children:
        if pc.tag == "fragment":
            pc_nxy: Dict[str, Tuple[float, float]] = {}
            for fc_n in pc.findall("n"):
                nid_p = fc_n.attrib.get("id")
                if nid_p and "p" in fc_n.attrib:
                    nx_g, ny_g = _parse_xy_str(fc_n.attrib.get("p"))
                    pc_nxy[nid_p] = (sx(nx_g), sy(ny_g))
            for b_el in pc.findall("b"):
                bid = b_el.attrib.get("id", "")
                b_nid = b_el.attrib.get("B", "")
                e_nid = b_el.attrib.get("E", "")
                if bid and b_nid in pc_nxy and e_nid in pc_nxy:
                    b_ord_g, _ = _parse_order_val(b_el.attrib.get("Order"))
                    global_bond_info[bid] = {
                        "id": bid,
                        "p1": pc_nxy[b_nid],
                        "p2": pc_nxy[e_nid],
                        "z": float(b_el.attrib.get("Z", "1")),
                        "cb": set((b_el.attrib.get("CrossingBonds") or "").split()),
                        "order": b_ord_g,
                        "display": str(b_el.attrib.get("Display", "") or "").strip().lower(),
                        "seq": bond_seq_counter,
                    }
                    bond_seq_counter += 1

    resolved_crossings: List[Tuple[str, str, float, float]] = []
    seen_cross_pairs: Set[Tuple[str, str]] = set()
    for id_a, info_a in global_bond_info.items():
        for id_b in info_a["cb"]:
            if id_b not in global_bond_info or id_b == id_a:
                continue
            pair_key = (id_a, id_b) if id_a < id_b else (id_b, id_a)
            if pair_key in seen_cross_pairs:
                continue
            seen_cross_pairs.add(pair_key)
            info_b = global_bond_info[id_b]
            hit = _seg_intersect_param(info_a["p1"], info_a["p2"], info_b["p1"], info_b["p2"], margin=0.02)
            if hit is None:
                continue
            t_hit, _ = hit
            px_hit = info_a["p1"][0] + t_hit * (info_a["p2"][0] - info_a["p1"][0])
            py_hit = info_a["p1"][1] + t_hit * (info_a["p2"][1] - info_a["p1"][1])
            a_lists_b = id_b in info_a["cb"]
            b_lists_a = id_a in info_b["cb"]
            if info_a["z"] != info_b["z"]:
                over_id, under_id = (id_a, id_b) if info_a["z"] > info_b["z"] else (id_b, id_a)
            elif a_lists_b and not b_lists_a:
                over_id, under_id = id_a, id_b
            elif b_lists_a and not a_lists_b:
                over_id, under_id = id_b, id_a
            else:
                heavy_disp = ("bold", "wedgebegin", "wedgeend", "hollowwedgebegin")
                a_heavy = info_a["display"] in heavy_disp
                b_heavy = info_b["display"] in heavy_disp
                if a_heavy != b_heavy:
                    over_id, under_id = (id_a, id_b) if a_heavy else (id_b, id_a)
                else:
                    over_id, under_id = (id_a, id_b) if info_a["seq"] > info_b["seq"] else (id_b, id_a)
            resolved_crossings.append((over_id, under_id, px_hit, py_hit))

    cross_layer: Dict[str, int] = {}
    if resolved_crossings:
        for _ in range(min(16, len(resolved_crossings) + 1)):
            changed_cl = False
            for over_id, under_id, _, _ in resolved_crossings:
                if cross_layer.get(over_id, 0) <= cross_layer.get(under_id, 0):
                    cross_layer[over_id] = cross_layer.get(under_id, 0) + 1
                    changed_cl = True
            if not changed_cl:
                break

    sorted_global_bids = sorted(
        global_bond_info.keys(),
        key=lambda bid_k: (global_bond_info[bid_k]["z"], global_bond_info[bid_k]["seq"]),
    )
    n_global_bids = max(1, len(sorted_global_bids))
    bond_eff_z: Dict[str, float] = {
        bid_k: 20.0 + min(8, cross_layer.get(bid_k, 0)) * 1.0 + 0.40 * (rank_k / float(n_global_bids))
        for rank_k, bid_k in enumerate(sorted_global_bids)
    }
    bond_trimmed_seg: Dict[str, Tuple[Tuple[float, float], Tuple[float, float]]] = {}
    bond_dbl_hint: Dict[str, float] = {}

    explicit_electron_pts: List[Tuple[float, float]] = []
    explicit_circle_charge_pts: List[Tuple[float, float]] = []
    for pc in page_children:
        if pc.tag == "graphic" and pc.attrib.get("GraphicType") == "Symbol":
            st_pc = pc.attrib.get("SymbolType", "Electron").lower()
            ex0, ey0, _, _ = _parse_bbox_str(pc.attrib.get("BoundingBox"))
            if "electron" in st_pc:
                explicit_electron_pts.append((sx(ex0), sy(ey0)))
            elif "circleplus" in st_pc or "circleminus" in st_pc:
                explicit_circle_charge_pts.append((sx(ex0), sy(ey0)))
    # Collect fragments for label-bond-halo support (including grouped elements!)
    for child in page_children:
        z_el = float(child.attrib.get("Z", "1"))
        col_c = _resolve_color_hex(int(child.attrib.get("color", "3")), ctable)
        if child.tag == "graphic":
            gtype = child.attrib.get("GraphicType", "")
            lw_g = float(child.attrib.get("LineWidth", line_width))
            lt_g = child.attrib.get("LineType", "").lower()
            dash_g = (4.5, 3.2) if "dashed" in lt_g else None
            if gtype == "Rectangle":
                x0, y0, x1, y1 = _parse_bbox_str(child.attrib.get("BoundingBox"))
                rt = child.attrib.get("RectangleType", "").lower()
                ft = child.attrib.get("FillType", "").lower()
                fill_s = ("solid" in ft) or ("filled" in rt)
                shad_s = ("shadow" in rt) or ("ShadowSize" in child.attrib)
                crad = float(child.attrib.get("CornerRadius", "0"))
                if "roundedge" in rt and crad <= 0:
                    crad = 600.0
                r_pt = min(0.48 * min(abs(x1 - x0), abs(y1 - y0)), crad / 75.0) if crad > 0 else 0.0
                z_rect = (62.0 if (fill_s and "roundedge" in rt) else 2.0) + z_el * 1e-4
                items.append(
                    VRect(
                        sx(min(x0, x1)), sy(min(y0, y1)), sx(max(x0, x1)), sy(max(y0, y1)),
                        fill=col_c if fill_s else (bg_hex if shad_s else None),
                        stroke=col_c if (lw_g > 0 and not fill_s) else None,
                        stroke_width=lw_g, dash=dash_g, rx=r_pt, ry=r_pt, shadow=shad_s, z=z_rect,
                    )
                )
            elif gtype == "Line":
                x0, y0, x1, y1 = _parse_bbox_str(child.attrib.get("BoundingBox"))
                if "wavy" in lt_g:
                    lw_len = math.hypot(x1 - x0, y1 - y0)
                    lw_hw = _compute_wavy_half_waves(lw_len, target_hw=4.0)
                    items.append(
                        VWavy(
                            sx(x0), sy(y0), sx(x1), sy(y1),
                            stroke=col_c, width=lw_g,
                            amplitude=min(2.2, 0.55 * (lw_len / float(lw_hw))) if lw_len > 1e-4 else 2.2,
                            half_waves=lw_hw,
                            z=20.0 + z_el * 1e-4,
                        )
                    )
                else:
                    items.append(VLine(sx(x0), sy(y0), sx(x1), sy(y1), stroke=col_c, width=lw_g, dash=dash_g, z=20.0 + z_el * 1e-4))
            elif gtype == "Oval":
                cx, cy = _parse_xy_str(child.attrib.get("Center3D"))
                mx, my = _parse_xy_str(child.attrib.get("MajorAxisEnd3D"))
                nx_o, ny_o = _parse_xy_str(child.attrib.get("MinorAxisEnd3D"))
                rx_o = math.hypot(mx - cx, my - cy)
                ry_o = math.hypot(nx_o - cx, ny_o - cy) or rx_o
                ot = child.attrib.get("OvalType", "").lower()
                ft = child.attrib.get("FillType", "").lower()
                is_sh = ("shaded" in ot) or ("shaded" in ft)
                is_fl = ("filled" in ot) or is_sh
                items.append(
                    VOval(
                        sx(cx), sy(cy), rx_o, ry_o,
                        fill=col_c if is_fl else None,
                        stroke=None if is_fl else col_c,
                        stroke_width=0.0 if is_fl else lw_g,
                        gradient_sphere=is_sh,
                        z=(32.0 + min(3.5, z_el * 1e-4)) if is_sh else (12.0 if is_fl else 22.0),
                    )
                )
            elif gtype == "Orbital":
                cx, cy = _parse_xy_str(child.attrib.get("Center3D"))
                tx_o, ty_o = _parse_xy_str(child.attrib.get("MajorAxisEnd3D"))
                ot = child.attrib.get("OrbitalType", "").lower()
                if ot in ("s", "sshaded", "sfilled"):
                    nx_o, ny_o = _parse_xy_str(child.attrib.get("MinorAxisEnd3D"))
                    rx_o = math.hypot(tx_o - cx, ty_o - cy)
                    ry_o = math.hypot(nx_o - cx, ny_o - cy) or rx_o
                    items.append(
                        VOval(
                            sx(cx), sy(cy), rx_o, ry_o,
                            fill=col_c,
                            stroke=None,
                            stroke_width=0.0,
                            gradient_sphere=True,
                            z=32.0 + min(3.5, z_el * 1e-4),
                        )
                    )
                else:
                    items.append(
                        VOrbital(
                            sx(cx), sy(cy), sx(tx_o), sy(ty_o),
                            fill=col_c if ("filled" in ot or "shaded" in ot) else None,
                            stroke=col_c, stroke_width=lw_g, z=18.0,
                        )
                    )
            elif gtype == "Bracket":
                x0, y0, x1, y1 = _parse_bbox_str(child.attrib.get("BoundingBox"))
                lip_pt = max(4.5, min(10.0, float(child.attrib.get("LipSize", "60")) / 9.0))
                bstyle_c = child.attrib.get("BracketType", "Square")
                items.append(VBracket(sx(x0), sy(y0), sx(x1), sy(y1), lip=lip_pt, stroke=col_c, width=lw_g, style=bstyle_c, z=48.0))
            elif gtype == "Arc":
                x0, y0, x1, y1 = _parse_bbox_str(child.attrib.get("BoundingBox"))
                ang = float(child.attrib.get("AngularSize", "180"))
                cx_a, cy_a = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
                rx_a, ry_a = abs(x1 - x0) * 0.5 or 14.0, abs(y1 - y0) * 0.5 or 14.0
                steps = max(16, int(abs(ang) / 6.0))
                pts = tuple(
                    (sx(cx_a + rx_a * math.cos(math.radians(-90.0 + ang * k / steps))), sy(cy_a + ry_a * math.sin(math.radians(-90.0 + ang * k / steps))))
                    for k in range(steps + 1)
                )
                items.append(VArc(points=pts, stroke=col_c, width=lw_g, head_style="", z=46.0))
            elif gtype == "Symbol":
                x0, y0, x1, _ = _parse_bbox_str(child.attrib.get("BoundingBox"))
                stype_c = child.attrib.get("SymbolType", "Electron")
                if "electron" in stype_c.lower():
                    explicit_electron_pts.append((sx(x0), sy(y0)))
                _emit_symbol_items(items, sx(x0), sy(y0), stype_c, abs(x1 - x0) or 10.0, col_c, z=42.0)

        elif child.tag == "orbital":
            cx, cy = _parse_xy_str(child.attrib.get("Center3D"))
            tx_o, ty_o = _parse_xy_str(child.attrib.get("MajorAxisEnd3D"))
            ot = child.attrib.get("OrbitalType", "").lower()
            lw_o = float(child.attrib.get("LineWidth", line_width))
            if ot in ("s", "sshaded", "sfilled"):
                nx_o, ny_o = _parse_xy_str(child.attrib.get("MinorAxisEnd3D"))
                rx_o = math.hypot(tx_o - cx, ty_o - cy)
                ry_o = math.hypot(nx_o - cx, ny_o - cy) or rx_o
                items.append(
                    VOval(
                        sx(cx), sy(cy), rx_o, ry_o,
                        fill=col_c,
                        stroke=None,
                        stroke_width=0.0,
                        gradient_sphere=True,
                        z=32.0 + min(3.5, z_el * 1e-4),
                    )
                )
            else:
                items.append(
                    VOrbital(
                        sx(cx), sy(cy), sx(tx_o), sy(ty_o),
                        fill=col_c if ("filled" in ot or "shaded" in ot) else None,
                        stroke=col_c, stroke_width=lw_o, z=18.0,
                    )
                )

        elif child.tag == "arrow":
            tail_pt = _parse_xy_str(child.attrib.get("Tail3D"))
            head_pt = _parse_xy_str(child.attrib.get("Head3D"))
            astyle_raw = child.attrib.get("ArrowheadType", "Solid").strip()
            astyle_low = astyle_raw.lower()
            tt_raw = child.attrib.get("ArrowheadTail", "").strip()
            tt = "" if tt_raw.lower() in ("", "none", "unspecified") else tt_raw
            if astyle_low == "none":
                ht = ""
                tt = ""
                astyle = "Solid"
            else:
                if "ArrowheadHead" in child.attrib:
                    ht_raw = child.attrib["ArrowheadHead"].strip()
                    ht = "" if ht_raw.lower() in ("", "none", "unspecified") else ht_raw
                elif tt or "ArrowheadType" not in child.attrib:
                    ht = ""
                else:
                    ht = "Full"
                astyle = "Solid" if (not ht and not tt and astyle_low in ("hollow", "angle")) else (astyle_raw or "Solid")
            lw_a = float(child.attrib.get("LineWidth", "1.5"))
            lt_a = child.attrib.get("LineType", "").lower()
            dash_a = (4.5, 3.2) if "dashed" in lt_a else None
            hscale = max(0.75, float(child.attrib.get("HeadSize", "1000")) / 1000.0)
            if "AngularSize" in child.attrib and "Center3D" in child.attrib:
                c_pt = _parse_xy_str(child.attrib.get("Center3D"))
                r_arc = math.hypot(tail_pt[0] - c_pt[0], tail_pt[1] - c_pt[1])
                arr_spec = {
                    "tail": tail_pt,
                    "head": head_pt,
                    "center": c_pt,
                    "major_end": _parse_xy_str(child.attrib["MajorAxisEnd3D"]) if "MajorAxisEnd3D" in child.attrib else (c_pt[0] + r_arc, c_pt[1]),
                    "minor_end": _parse_xy_str(child.attrib["MinorAxisEnd3D"]) if "MinorAxisEnd3D" in child.attrib else (c_pt[0], c_pt[1] + r_arc),
                    "angular_size": float(child.attrib["AngularSize"]),
                }
                items.append(
                    _build_varc_from_spec(
                        arr_spec,
                        sx,
                        sy,
                        stroke=col_c,
                        width=lw_a,
                        dash=dash_a,
                        head_style=ht,
                        head_size=7.5 * 0.88 * hscale,
                        head_width=4.2 * 0.88 * hscale,
                        z=50.0,
                    )
                )
            else:
                items.append(
                    VArrow(
                        sx(tail_pt[0]), sy(tail_pt[1]), sx(head_pt[0]), sy(head_pt[1]),
                        stroke=col_c, width=lw_a, head_style=ht, tail_style=tt, arrow_style=astyle,
                        head_size=7.5 * hscale, head_width=4.2 * hscale, dash=dash_a,
                        shaft_spacing=float(child.attrib.get("ArrowShaftSpacing", "0")), z=50.0,
                    )
                )
            if child.attrib.get("NoGo", "").strip().lower() == "cross":
                for sp1, sp2 in make_no_go_slashes(tail_pt, head_pt):
                    items.append(
                        VLine(sx(sp1[0]), sy(sp1[1]), sx(sp2[0]), sy(sp2[1]), stroke=col_c, width=max(1.8, lw_a), z=51.0)
                    )

        elif child.tag == "t":
            lines_t, just_t, tx, ty = _parse_t(child)
            if lines_t:
                items.append(VText(x=tx, y=ty, lines=lines_t, align=just_t, z=66.0 + z_el * 1e-4))

        elif child.tag == "fragment":
            fnodes: Dict[str, Dict[str, Any]] = {}
            fbonds: List[Dict[str, Any]] = []
            bond_id_to_pair: Dict[str, Tuple[str, str]] = {}
            for fc in child:
                if fc.tag == "n":
                    nid = fc.attrib["id"]
                    nx_p, ny_p = _parse_xy_str(fc.attrib.get("p"))
                    nt = fc.attrib.get("NodeType", "Element")
                    fnodes[nid] = {
                        "id": nid,
                        "x": nx_p,
                        "y": ny_p,
                        "element": int(fc.attrib.get("Element", "6")),
                        "charge": int(fc.attrib.get("Charge", "0")),
                        "isotope": int(fc.attrib["Isotope"]) if "Isotope" in fc.attrib else 0,
                        "num_h": int(fc.attrib["NumHydrogens"]) if "NumHydrogens" in fc.attrib else None,
                        "radical": _parse_radical_val(fc.attrib.get("Radical")),
                        "color_idx": int(fc.attrib.get("color", "3")),
                        "node_type": nt,
                        "label_just": fc.attrib.get("LabelJustification") or fc.attrib.get("LabelAlignment") or "",
                        "t_elem": fc.find("t"),
                    }
                elif fc.tag == "b":
                    bid = fc.attrib.get("id", "")
                    b_id = fc.attrib["B"]
                    e_id = fc.attrib["E"]
                    raw_ord_str = str(fc.attrib.get("Order", "")).strip().lower()
                    b_ord, b_nc = _parse_order_val(fc.attrib.get("Order"))
                    disp_str = fc.attrib.get("Display", "")
                    if raw_ord_str == "hydrogen" and not disp_str:
                        disp_str = "Dash"
                    bd_d = {
                        "id": bid,
                        "b": b_id,
                        "e": e_id,
                        "order": b_ord,
                        "non_covalent": b_nc,
                        "display": disp_str,
                        "double_position": fc.attrib.get("DoublePosition", ""),
                        "color_idx": int(fc.attrib.get("color", "3")),
                        "z": float(fc.attrib.get("Z", "1")),
                        "cb": set((fc.attrib.get("CrossingBonds") or "").split()),
                    }
                    fbonds.append(bd_d)
                    if bid:
                        bond_id_to_pair[bid] = tuple(sorted((b_id, e_id)))

            adj_f: Dict[str, List[str]] = {k: [] for k in fnodes}
            inc_f: Dict[str, List[Dict[str, Any]]] = {k: [] for k in fnodes}
            bond_orders_f: Dict[Tuple[str, str], float] = {}
            bold_atoms_f: Set[str] = set()
            for bd in fbonds:
                if bd["b"] in adj_f and bd["e"] in adj_f:
                    adj_f[bd["b"]].append(bd["e"])
                    adj_f[bd["e"]].append(bd["b"])
                    inc_f[bd["b"]].append(bd)
                    inc_f[bd["e"]].append(bd)
                    ov_f = float(bd.get("order", 1.0) or 1.0)
                    bond_orders_f[(bd["b"], bd["e"])] = ov_f
                    bond_orders_f[(bd["e"], bd["b"])] = ov_f
                    if str(bd.get("display") or "").strip().lower() == "bold":
                        bold_atoms_f.add(bd["b"])
                        bold_atoms_f.add(bd["e"])

            # Pre-compute labeled nodes & glyph boxes inside fragment so bonds trim cleanly without white halo patches
            labeled_f: Set[str] = set()
            h_dir_f: Dict[str, int] = {}
            label_boxes_f: Dict[str, Tuple[float, float, float, float]] = {}
            resolved_f_vtexts: Dict[str, VText] = {}
            for nid, nd in fnodes.items():
                if explicit_circle_charge_pts and int(nd.get("charge", 0) or 0) != 0:
                    nx_sc, ny_sc = sx(nd["x"]), sy(nd["y"])
                    if any(math.hypot(cx_c - nx_sc, cy_c - ny_sc) < 0.85 * bond_len for cx_c, cy_c in explicit_circle_charge_pts):
                        nd["suppress_inline_charge"] = True
                handled_explicit_t = False
                if nd["t_elem"] is not None:
                    t_el_n = nd["t_elem"]
                    s_elems_n = t_el_n.findall(".//s")
                    has_explicit_script_n = any(
                        (int(se.attrib.get("face", "0")) & 96) in (32, 64)
                        for se in s_elems_n
                    )
                    has_formula_n = any(
                        (int(se.attrib.get("face", "0")) & 96) == 96
                        for se in s_elems_n
                    )
                    has_explicit_just_n = bool(
                        _norm_just(t_el_n.attrib.get("Justification"))
                        or _norm_just(t_el_n.attrib.get("LabelJustification"))
                        or _norm_just(t_el_n.attrib.get("LabelAlignment"))
                        or _norm_just(nd.get("label_just"))
                    )
                    nb_ids_n = [x for x in adj_f.get(nid, []) if x in fnodes]
                    left_geom_n = False
                    inferred_just_n: Optional[str] = None
                    if len(nb_ids_n) == 1:
                        nb_n = fnodes[nb_ids_n[0]]
                        dx_n = float(nd["x"]) - float(nb_n["x"])
                        dy_n = float(nd["y"]) - float(nb_n["y"])
                        len_n = math.hypot(dx_n, dy_n)
                        if len_n > 1e-4:
                            dx_in = dx_n / len_n
                            if dx_in < -0.35:
                                left_geom_n = True
                                inferred_just_n = "right"
                            elif dx_in > 0.35:
                                inferred_just_n = "left"
                            else:
                                inferred_just_n = "center"
                    lines_n, just_n, ntx, nty = _parse_t(
                        t_el_n,
                        fallback_col=nd["color_idx"],
                        expand_formula_flag=has_explicit_script_n,
                        fallback_xy=(float(nd["x"]), float(nd["y"])),
                        fallback_just=str(nd.get("label_just") or inferred_just_n or ""),
                    )
                    nx_w, ny_w = float(nd["x"]), float(nd["y"])
                    plain_txt_n = "".join(r.text for ln in lines_n for r in ln).strip()
                    eff_sz_n = max((r.size for ln in lines_n for r in ln), default=label_size)
                    has_p_n = bool((t_el_n.attrib.get("p") or "").strip())
                    if has_p_n:
                        raw_tx_n, raw_ty_n = _parse_xy_str(t_el_n.attrib.get("p"))
                        is_near_node_n = (
                            abs(raw_tx_n - nx_w) < 1.2 * eff_sz_n
                            and abs(raw_ty_n - ny_w) < 1.2 * eff_sz_n
                        )
                    else:
                        raw_tx_n, raw_ty_n = nx_w, ny_w
                        is_near_node_n = True

                    # Unified alignment & baseline centering for GenericNickname / Nickname / atom labels
                    if lines_n and is_near_node_n:
                        is_single_or_paren_n = (
                            len(plain_txt_n) == 1
                            or (plain_txt_n.startswith("(") and plain_txt_n.endswith(")"))
                        )
                        if not has_explicit_just_n:
                            if is_single_or_paren_n:
                                just_n = "center"
                                ntx = sx(nx_w)
                                nty = sy(ny_w + 0.35 * eff_sz_n)
                            elif inferred_just_n is not None:
                                just_n = inferred_just_n
                                nty = sy(ny_w + 0.35 * eff_sz_n)
                                if just_n == "right":
                                    ntx = sx(nx_w + 0.36 * eff_sz_n)
                                elif just_n == "left":
                                    ntx = sx(nx_w - 0.36 * eff_sz_n)
                                else:
                                    ntx = sx(nx_w)
                            elif len(lines_n) == 1:
                                nty = sy(ny_w + 0.35 * eff_sz_n)
                        elif len(lines_n) == 1:
                            # Normalize vertical midline when explicit <t p> omits ChemDraw baseline offset
                            if abs(raw_ty_n - (ny_w + 0.35 * eff_sz_n)) > 0.15 * eff_sz_n:
                                nty = sy(ny_w + 0.35 * eff_sz_n)
                            if abs(raw_tx_n - nx_w) < 0.05 * eff_sz_n and not is_single_or_paren_n:
                                if just_n == "right":
                                    ntx = sx(nx_w + 0.36 * eff_sz_n)
                                elif just_n == "left":
                                    ntx = sx(nx_w - 0.36 * eff_sz_n)

                    is_left_node = (_norm_just(nd.get("label_just")) or just_n) == "right" or left_geom_n
                    did_flip_n = False
                    if (
                        nd["node_type"] in ("Fragment", "GenericNickname", "Nickname")
                        and is_left_node
                        and len(lines_n) == 1
                        and len(lines_n[0]) == 1
                    ):
                        r0 = lines_n[0][0]
                        flipped_txt = _flip_superatom_for_left(r0.text, skip_if_reversed=True)
                        if flipped_txt != r0.text:
                            flipped_run = VTextRun(
                                text=flipped_txt,
                                font_family=r0.font_family,
                                size=r0.size,
                                color=r0.color,
                                bold=r0.bold,
                                italic=r0.italic,
                                script=r0.script,
                                is_symbol=r0.is_symbol,
                            )
                            expand_fn_n = _expand_formula_run if has_formula_n else _expand_chem_run
                            lines_n = (tuple(expand_fn_n(flipped_run)),)
                            did_flip_n = True
                            if left_geom_n and just_n != "right":
                                just_n = "right"
                                ntx = sx(nx_w + 0.36 * r0.size)
                    if not did_flip_n and not has_explicit_script_n and lines_n:
                        expand_fn_n = _expand_formula_run if has_formula_n else _expand_chem_run
                        lines_n = tuple(
                            tuple(er for r_i in ln_i for er in expand_fn_n(r_i))
                            for ln_i in lines_n
                        )
                    if lines_n:
                        handled_explicit_t = True
                        labeled_f.add(nid)
                        vt_n = VText(x=ntx, y=nty, lines=lines_n, align=just_n, halo_fill=None, z=36.0)
                        resolved_f_vtexts[nid] = vt_n
                        gbox_f = _estimate_vtext_glyph_box(lines_n, just_n, ntx, nty, label_size)
                        if gbox_f is not None:
                            label_boxes_f[nid] = gbox_f
                if not handled_explicit_t:
                    nbr_xs_f = [fnodes[x]["x"] for x in adj_f.get(nid, []) if x in fnodes]
                    nbr_pts_f = [(fnodes[x]["x"], fnodes[x]["y"]) for x in adj_f.get(nid, []) if x in fnodes]
                    res_chk_f = _heteroatom_display(
                        nd, inc_f.get(nid, []), nbr_xs_f, ctable, "Arial", label_size, nbr_pts=nbr_pts_f
                    )
                    if res_chk_f is not None:
                        labeled_f.add(nid)
                        runs_hf, align_hf, htx_f, hty_f = res_chk_f
                        vt_hf = VText(x=sx(htx_f), y=sy(hty_f), lines=runs_hf, align=align_hf, halo_fill=None, z=36.0)
                        resolved_f_vtexts[nid] = vt_hf
                        gbox_f = _estimate_vtext_glyph_box(runs_hf, align_hf, vt_hf.x, vt_hf.y, label_size)
                        if gbox_f is not None:
                            label_boxes_f[nid] = gbox_f
                        if len(runs_hf[0]) >= 2:
                            if align_hf == "left":
                                h_dir_f[nid] = 1
                            elif align_hf == "right":
                                h_dir_f[nid] = -1

            # Emit bonds with guaranteed CrossingBonds Z separation (localized knockout halos emitted after page loop)
            sorted_fb = sorted(fbonds, key=lambda d: bond_eff_z.get(d["id"], 20.0 + min(0.4, d["z"] * 1e-4)))
            fnodes_elems = {k_e: int(v_e.get("element", 6)) for k_e, v_e in fnodes.items()}
            for bd in sorted_fb:
                if bd["b"] not in fnodes or bd["e"] not in fnodes:
                    continue
                p1 = (sx(fnodes[bd["b"]]["x"]), sy(fnodes[bd["b"]]["y"]))
                p2 = (sx(fnodes[bd["e"]]["x"]), sy(fnodes[bd["e"]]["y"]))
                z_b = bond_eff_z.get(bd["id"], 20.0 + min(0.4, bd["z"] * 1e-4))
                dbl_h = _compute_double_side_hint(
                    bd["order"],
                    bd.get("double_position", ""),
                    bd["b"],
                    bd["e"],
                    p1,
                    p2,
                    adj_f,
                    lambda xid: (sx(fnodes[xid]["x"]), sy(fnodes[xid]["y"])),
                    bond_orders=bond_orders_f,
                    elements=fnodes_elems,
                )

                disp_f_low = str(bd["display"] or "").strip().lower()
                tp1, tp2 = _trim_seg(
                    p1,
                    p2,
                    bd["b"] in labeled_f,
                    bd["e"] in labeled_f,
                    label_size,
                    start_h_dir=h_dir_f.get(bd["b"], 0),
                    end_h_dir=h_dir_f.get(bd["e"], 0),
                    is_wavy=(disp_f_low == "wavy"),
                    start_box=label_boxes_f.get(bd["b"]),
                    end_box=label_boxes_f.get(bd["e"]),
                    line_width=line_width,
                )
                if bd["id"]:
                    bond_trimmed_seg[bd["id"]] = (tp1, tp2)
                    bond_dbl_hint[bd["id"]] = dbl_h

                wide_end_bold_f = (
                    (disp_f_low == "wedgebegin" and bd["e"] in bold_atoms_f)
                    or (disp_f_low == "wedgeend" and bd["b"] in bold_atoms_f)
                )
                _emit_bond_items(
                    items, tp1, tp2,
                    order=bd["order"], display=bd["display"],
                    color=_resolve_color_hex(bd["color_idx"], ctable),
                    line_width=line_width, bold_width=bold_width,
                    bond_spacing=bond_spacing, hash_spacing=hash_spacing,
                    double_side_hint=dbl_h, z_base=z_b,
                    wide_end_meets_bold=wide_end_bold_f,
                )

            for nid, nd in fnodes.items():
                vt_fn = resolved_f_vtexts.get(nid)
                if vt_fn is not None:
                    items.append(vt_fn)
                rad_n = int(nd.get("radical", 0) or 0)
                if rad_n >= 1 and nd["node_type"] != "Fragment":
                    nx_s, ny_s = sx(nd["x"]), sy(nd["y"])
                    has_nearby_dot = any(math.hypot(ex - nx_s, ey - ny_s) < 0.85 * bond_len for ex, ey in explicit_electron_pts)
                    if not has_nearby_dot:
                        nbr_angs_f = [
                            math.atan2(fnodes[x]["y"] - nd["y"], fnodes[x]["x"] - nd["x"])
                            for x in adj_f.get(nid, [])
                            if x in fnodes
                        ]
                        if not nbr_angs_f:
                            open_a = -math.pi * 0.25
                        elif len(nbr_angs_f) == 1:
                            open_a = nbr_angs_f[0] + math.pi
                        else:
                            s_af = sorted(nbr_angs_f)
                            best_g = -1.0
                            open_a = 0.0
                            for ia in range(len(s_af)):
                                ac = s_af[ia]
                                an = s_af[(ia + 1) % len(s_af)] + (2.0 * math.pi if ia + 1 == len(s_af) else 0.0)
                                if an - ac > best_g:
                                    best_g = an - ac
                                    open_a = ac + 0.5 * best_g
                        has_lbl_f = (
                            (nd["t_elem"] is not None)
                            or int(nd.get("element", 6)) != 6
                            or int(nd.get("charge") or 0) != 0
                            or int(nd.get("isotope") or 0) != 0
                            or len(nbr_angs_f) == 0
                        )
                        ddist = (0.52 * bond_len) if has_lbl_f else max(5.5, min(6.5, 0.24 * bond_len))
                        rx_f = nx_s + ddist * math.cos(open_a)
                        ry_f = ny_s + ddist * math.sin(open_a)
                        rcol_f = _resolve_color_hex(nd["color_idx"], ctable)
                        if rad_n >= 2:
                            tx_pf = -math.sin(open_a) * 2.1
                            ty_pf = math.cos(open_a) * 2.1
                            for sd in (-1.0, 1.0):
                                items.append(VDot(cx=rx_f + sd * tx_pf, cy=ry_f + sd * ty_pf, r=2.0, fill=rcol_f, z=42.0))
                        else:
                            items.append(VDot(cx=rx_f, cy=ry_f, r=2.0, fill=rcol_f, z=42.0))

    # Emit localized CrossingBonds white knockout halos strictly layered z(under) < z(halo) < z(over)
    heavy_disp_set = ("bold", "wedgebegin", "wedgeend", "hollowwedgebegin")
    for over_id, under_id, px_hit, py_hit in resolved_crossings:
        info_o = global_bond_info[over_id]
        info_u = global_bond_info[under_id]
        u1, u2 = bond_trimmed_seg.get(under_id, (info_u["p1"], info_u["p2"]))
        o1, o2 = bond_trimmed_seg.get(over_id, (info_o["p1"], info_o["p2"]))
        udx, udy = u2[0] - u1[0], u2[1] - u1[1]
        ulen = math.hypot(udx, udy)
        odx, ody = o2[0] - o1[0], o2[1] - o1[1]
        olen = math.hypot(odx, ody)
        if ulen < 1e-4 or olen < 1e-4:
            continue
        uux, uuy = udx / ulen, udy / ulen
        oux, ouy = odx / olen, ody / olen
        sin_ang = abs(oux * uuy - ouy * uux)
        w_over = bold_width if info_o["display"] in heavy_disp_set else line_width
        w_under = bold_width if info_u["display"] in heavy_disp_set else line_width
        gap_len = max(5.6, w_over / max(sin_ang, 0.45) + 3.8)
        if w_over <= line_width + 0.2:
            gap_len = min(gap_len, 6.0 if sin_ang >= 0.70 else 7.2)
        half_gap = 0.5 * gap_len
        s_p = (px_hit - u1[0]) * uux + (py_hit - u1[1]) * uuy
        h1 = min(half_gap, max(0.0, s_p - 0.8))
        h2 = min(half_gap, max(0.0, (ulen - s_p) - 0.8))
        if h1 + h2 < 0.5:
            continue
        z_u = bond_eff_z.get(under_id, 20.0)
        z_o = bond_eff_z.get(over_id, 21.0)
        z_halo = z_u + min(0.05, 0.5 * max(0.002, z_o - z_u))
        gap_bg = _bg_fill_at(px_hit, py_hit, items, bg_hex)
        cx_h, cy_h = px_hit, py_hit
        if abs(info_u["order"] - 2.0) < 0.2 or abs(info_u["order"] - 1.5) < 0.2:
            sep_u = 3.2 if abs(info_u["order"] - 1.5) < 0.2 else max(2.2, (bond_spacing / 100.0) * 25.2 if bond_spacing > 5 else 3.8)
            dh_u = bond_dbl_hint.get(under_id, 0.0)
            if abs(dh_u) >= 1e-4:
                side_u = 1.0 if dh_u >= 0.0 else -1.0
                cx_h += (-uuy) * side_u * 0.5 * sep_u
                cy_h += uux * side_u * 0.5 * sep_u
            halo_w = sep_u + line_width + 2.2
        elif abs(info_u["order"] - 3.0) < 0.2:
            halo_w = 2.0 * 3.8 + line_width + 2.2
        else:
            halo_w = w_under + 2.2
        items.append(
            VLine(
                cx_h - uux * h1,
                cy_h - uuy * h1,
                cx_h + uux * h2,
                cy_h + uuy * h2,
                stroke=gap_bg,
                width=halo_w,
                cap="butt",
                z=z_halo,
            )
        )

    return doc_w, doc_h
