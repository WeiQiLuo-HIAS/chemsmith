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
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from rdkit import Chem

from ..core.label_truth import (
    estimate_char_width,
    label_runs_to_spans,
    measure_label_runs_box,
    resolve_node_label,
    right_aligned_left_ink_buffer,
    split_formula_segments,
)
from ..core.rich_text import (
    _heteroatom_h_on_left,
    flip_left_chem_label,
    parse_rich_text,
    symbol_ascii_to_unicode,
)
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
    dash: Optional[Tuple[float, ...]] = None
    rx: float = 0.0
    ry: float = 0.0
    shadow: bool = False
    z: float = 0.0
    fill_opacity: float = 1.0
    stroke_opacity: float = 1.0
    fill_gradient: Optional[Tuple[str, ...]] = None
    gradient_orient: str = "v"  # "v" | "h"


@dataclass(frozen=True)
class VOval:
    cx: float
    cy: float
    rx: float
    ry: float
    fill: Optional[str] = None
    stroke: Optional[str] = None
    stroke_width: float = 1.0
    dash: Optional[Tuple[float, ...]] = None
    gradient_sphere: bool = False
    z: float = 0.0
    fill_opacity: float = 1.0
    stroke_opacity: float = 1.0


@dataclass(frozen=True)
class VLine:
    x1: float
    y1: float
    x2: float
    y2: float
    stroke: str = "#000000"
    width: float = 1.5
    dash: Optional[Tuple[float, ...]] = None
    cap: str = "round"
    z: float = 0.0
    stroke_opacity: float = 1.0


@dataclass(frozen=True)
class VPolygon:
    points: Tuple[Tuple[float, float], ...]
    fill: Optional[str] = "#000000"
    stroke: Optional[str] = None
    stroke_width: float = 0.0
    closed: bool = True
    z: float = 0.0
    fill_opacity: float = 1.0
    stroke_opacity: float = 1.0
    dash: Optional[Tuple[float, ...]] = None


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
    head_center_ratio: float = 0.72
    dash: Optional[Tuple[float, ...]] = None
    shaft_spacing: float = 0.0
    z: float = 0.0
    stroke_opacity: float = 1.0


@dataclass(frozen=True)
class VArc:
    points: Tuple[Tuple[float, float], ...]
    stroke: str = "#000000"
    width: float = 1.3
    dash: Optional[Tuple[float, ...]] = None
    head_style: str = "Full"  # Full | HalfLeft | HalfRight | ""
    head_size: float = 6.5
    head_width: float = 3.8
    head_center_ratio: float = 0.72
    z: float = 0.0
    stroke_opacity: float = 1.0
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
    shaded: bool = False
    fill_opacity: float = 0.28
    double_lobe: bool = False


def _make_orbital_vitem(
    cx: float,
    cy: float,
    tip_x: float,
    tip_y: float,
    orbital_type: str,
    color_hex: str,
    stroke_width: float,
    *,
    lobe_width: float = 0.38,
    z: float = 12.0,
) -> VOrbital:
    """Build a ChemDraw-authentic VOrbital (empty, shaded gradient cloud, filled, single-lobe or double-lobe p)."""
    ot = str(orbital_type or "lobe").strip().lower().replace("-", "").replace("_", "")
    is_double = ot in ("p", "pshaded", "pfilled", "d", "dshaded", "dfilled")
    is_shaded = "shaded" in ot
    is_filled = "filled" in ot
    has_fill = is_shaded or is_filled
    return VOrbital(
        cx=cx,
        cy=cy,
        tip_x=tip_x,
        tip_y=tip_y,
        lobe_width=lobe_width,
        fill=color_hex if has_fill else None,
        stroke=color_hex,
        stroke_width=stroke_width,
        z=z,
        shaded=is_shaded,
        fill_opacity=0.34 if is_shaded else (0.30 if is_filled else 0.0),
        double_lobe=is_double,
    )


@dataclass(frozen=True)
class VTextRun:
    text: str
    font_family: str = "Arial"
    size: float = 14.0
    color: str = "#000000"
    bold: bool = False
    italic: bool = False
    underline: bool = False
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
    halo_stroke: Optional[str] = None
    halo_pad: float = 1.6
    rotation: float = 0.0
    opacity: float = 1.0
    z: float = 0.0


@dataclass(frozen=True)
class VDot:
    cx: float
    cy: float
    r: float = 1.8
    fill: str = "#000000"
    z: float = 0.0


@dataclass(frozen=True)
class VImage:
    x1: float
    y1: float
    x2: float
    y2: float
    path: str
    clip: str = "none"  # none | rounded | circle
    rx: float = 0.0
    border: Optional[str] = None
    border_width: float = 0.0
    opacity: float = 1.0
    z: float = 0.0


VItem = Union[VRect, VOval, VLine, VPolygon, VWavy, VArrow, VArc, VBracket, VOrbital, VText, VDot, VImage]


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


_SOFT_HIGHLIGHT_COLORS: Dict[str, str] = {
    "amber": "#FDE68A",
    "yellow": "#FDE68A",
    "gold": "#FDE68A",
    "sky": "#BAE6FD",
    "blue": "#BAE6FD",
    "cyan": "#BAE6FD",
    "rose": "#FECDD3",
    "pink": "#FECDD3",
    "red": "#FECDD3",
    "mint": "#BBF7D0",
    "green": "#BBF7D0",
    "lavender": "#DDD6FE",
    "purple": "#DDD6FE",
    "peach": "#FED7AA",
    "orange": "#FED7AA",
}

_LONE_PAIR_SIDE_RADIAL_DEG: Dict[str, float] = {
    "right": 0.0,
    "east": 0.0,
    "left": 180.0,
    "west": 180.0,
    "top": -90.0,
    "up": -90.0,
    "north": -90.0,
    "bottom": 90.0,
    "down": 90.0,
    "south": 90.0,
    "top_right": -45.0,
    "up_right": -45.0,
    "top_left": -135.0,
    "up_left": -135.0,
    "bottom_right": 45.0,
    "down_right": 45.0,
    "bottom_left": 135.0,
    "down_left": 135.0,
}


def resolve_highlight_fill_and_opacity(
    gr: Dict[str, Any],
    ctable: Dict[int, str],
) -> Tuple[str, float]:
    """Resolve soft highlight hex fill and opacity (default soft amber #FDE68A, 0.30)."""
    fill_hex: Optional[str] = None
    for key in ("fill", "color_hex", "color"):
        raw = gr.get(key)
        if isinstance(raw, str) and raw.strip():
            s = raw.strip()
            s_low = s.lower()
            if s_low in _SOFT_HIGHLIGHT_COLORS:
                fill_hex = _SOFT_HIGHLIGHT_COLORS[s_low]
                break
            if s.startswith("#") and len(s) in (4, 7):
                fill_hex = s.upper()
                break
    if fill_hex is None:
        cidx = gr.get("color_idx")
        if isinstance(cidx, int) and cidx != 3:
            fill_hex = _resolve_color_hex(cidx, ctable, "#FDE68A")
        else:
            fill_hex = "#FDE68A"
    raw_op = gr.get("fill_opacity", gr.get("opacity", 0.30))
    try:
        op = max(0.05, min(1.0, float(raw_op)))
    except (TypeError, ValueError):
        op = 0.30
    return fill_hex, op


def resolve_lone_pair_geometry(
    gr: Dict[str, Any],
    bond_len: float = 25.2,
) -> Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float], float, float]:
    """Resolve lone-pair midpoint, dot endpoints, tangent unit vector, spacing, and dot radius.

    Returns (center_xy, dot1_xy, dot2_xy, spacing_pt, dot_radius_pt).
    """
    side_str = str(gr.get("side") or "").strip().lower().replace("-", "_")
    if gr.get("angle_deg") is not None:
        rad_deg = float(gr["angle_deg"])
    elif gr.get("angle_rad") is not None:
        rad_deg = math.degrees(float(gr["angle_rad"]))
    elif side_str in _LONE_PAIR_SIDE_RADIAL_DEG:
        rad_deg = _LONE_PAIR_SIDE_RADIAL_DEG[side_str]
    else:
        rad_deg = 0.0

    rad_ang = math.radians(rad_deg)
    if gr.get("tangent_deg") is not None:
        tan_ang = math.radians(float(gr["tangent_deg"]))
        utx, uty = math.cos(tan_ang), math.sin(tan_ang)
    else:
        # Tangent to the atom at radial direction rad_ang
        utx, uty = -math.sin(rad_ang), math.cos(rad_ang)

    if gr.get("center") is not None:
        cx, cy = float(gr["center"][0]), float(gr["center"][1])
    elif gr.get("atom_xy") is not None:
        ax, ay = float(gr["atom_xy"][0]), float(gr["atom_xy"][1])
        off = float(gr.get("offset_pt", 0.38 * bond_len))
        cx = ax + off * math.cos(rad_ang)
        cy = ay + off * math.sin(rad_ang)
    else:
        cx, cy = 0.0, 0.0

    spacing = float(gr.get("spacing", 3.2))
    raw_r = gr.get("dot_radius")
    if raw_r is None and gr.get("radius") is not None:
        r_cand = float(gr["radius"])
        raw_r = r_cand if r_cand <= 3.0 else 1.1
    dot_r = float(raw_r if raw_r is not None else 1.1)
    half_s = 0.5 * spacing
    p1 = (cx - half_s * utx, cy - half_s * uty)
    p2 = (cx + half_s * utx, cy + half_s * uty)
    return (cx, cy), p1, p2, spacing, dot_r


def expand_scene_arrow_specs(arr: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Expand high-level arrow styles (unequal_equilibrium / equilibrium_right / equilibrium_left / fishhook)."""
    a_style_raw = str(arr.get("arrow_style") or arr.get("style") or arr.get("kind") or "").strip().lower().replace("-", "_")
    ht_raw = str(arr.get("head_type") or "").strip().lower().replace("-", "_")

    if (
        a_style_raw in ("equilibrium", "unequal_equilibrium", "equilibrium_right", "equilibrium_left")
        and arr.get("angular_size") is None
        and "tail" in arr
        and "head" in arr
    ):
        tx, ty = float(arr["tail"][0]), float(arr["tail"][1])
        hx, hy = float(arr["head"][0]), float(arr["head"][1])
        dx, dy = hx - tx, hy - ty
        L = math.hypot(dx, dy)
        if L > 1e-4:
            ux, uy = dx / L, dy / L
            # Screen-left normal (points UP on a rightward arrow)
            nx, ny = uy, -ux
            sep = 0.5 * float(arr.get("equilibrium_gap_pt", 3.2))
            short_frac = max(0.25, min(0.95, float(arr.get("short_ratio", arr.get("ratio", 0.55)))))
            trim = 0.5 * (1.0 - short_frac) * L
            base = {
                k: v for k, v in arr.items()
                if k not in ("tail", "head", "arrow_style", "style", "kind", "head_type", "tail_type", "slash_lines", "no_go")
            }
            if a_style_raw == "equilibrium":
                top_tail, top_head = (tx + nx * sep, ty + ny * sep), (hx + nx * sep, hy + ny * sep)
                bot_tail, bot_head = (hx - nx * sep, hy - ny * sep), (tx - nx * sep, ty - ny * sep)
            elif a_style_raw == "equilibrium_left":
                top_tail = (tx + ux * trim + nx * sep, ty + uy * trim + ny * sep)
                top_head = (hx - ux * trim + nx * sep, hy - uy * trim + ny * sep)
                bot_tail = (hx - nx * sep, hy - ny * sep)
                bot_head = (tx - nx * sep, ty - ny * sep)
            else:
                # unequal_equilibrium / equilibrium_right: 100% forward top, 55% centered reverse bottom
                top_tail = (tx + nx * sep, ty + ny * sep)
                top_head = (hx + nx * sep, hy + ny * sep)
                bot_tail = (hx - ux * trim - nx * sep, hy - uy * trim - ny * sep)
                bot_head = (tx + ux * trim - nx * sep, ty + uy * trim - ny * sep)
            top_d = {
                **base,
                "tail": top_tail,
                "head": top_head,
                "head_type": "HalfLeft",
                "tail_type": "",
                "arrow_style": "Solid",
            }
            bot_d = {
                **base,
                "tail": bot_tail,
                "head": bot_head,
                "head_type": "HalfLeft",
                "tail_type": "",
                "arrow_style": "Solid",
            }
            if arr.get("slash_lines"):
                top_d["slash_lines"] = arr["slash_lines"]
            if arr.get("no_go"):
                top_d["no_go"] = arr["no_go"]
            return [top_d, bot_d]

    out = dict(arr)
    if ht_raw in ("fishhook", "fishhook_left", "half_left", "halfleft"):
        if ht_raw == "fishhook" and arr.get("angular_size") is not None and float(arr["angular_size"]) > 0.0:
            out["head_type"] = "HalfRight"
        else:
            out["head_type"] = "HalfLeft"
        if a_style_raw in ("fishhook", "fishhook_left", "fishhook_right"):
            out["arrow_style"] = "Solid"
    elif ht_raw in ("fishhook_right", "half_right", "halfright"):
        out["head_type"] = "HalfRight"
        if a_style_raw in ("fishhook", "fishhook_left", "fishhook_right"):
            out["arrow_style"] = "Solid"
    elif a_style_raw in ("fishhook", "fishhook_left", "fishhook_right"):
        if a_style_raw == "fishhook_right":
            out["head_type"] = "HalfRight"
        elif a_style_raw == "fishhook_left":
            out["head_type"] = "HalfLeft"
        elif str(out.get("head_type") or "").strip().lower() not in ("halfleft", "halfright"):
            if arr.get("angular_size") is not None and float(arr["angular_size"]) > 0.0:
                out["head_type"] = "HalfRight"
            else:
                out["head_type"] = "HalfLeft"
        out["arrow_style"] = "Solid"
    return [out]


def _emit_symbol_items(
    items: List[VItem],
    cx: float,
    cy: float,
    symbol_type: str,
    radius: float,
    color_hex: str,
    z: float = 42.0,
    tangent: Optional[Tuple[float, float]] = None,
    spacing: float = 3.2,
    dot_radius: float = 1.1,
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
    if "lonepair" in st or "lone_pair" in st:
        utx, uty = tangent if tangent is not None else (0.0, 1.0)
        ln_t = math.hypot(utx, uty)
        if ln_t > 1e-6:
            utx, uty = utx / ln_t, uty / ln_t
        else:
            utx, uty = 0.0, 1.0
        half_s = 0.5 * float(spacing or 3.2)
        dr = max(0.8, min(3.2, float(dot_radius or 1.4)))
        items.append(VDot(cx=cx - half_s * utx, cy=cy - half_s * uty, r=dr, fill=color_hex, z=z))
        items.append(VDot(cx=cx + half_s * utx, cy=cy + half_s * uty, r=dr, fill=color_hex, z=z))
        return
    er = max(1.1, min(3.2, float(dot_radius or 2.0)))
    items.append(VDot(cx=cx, cy=cy, r=er, fill=color_hex, z=z))


def _color_table_from_style(style: Dict[str, Any]) -> Dict[int, str]:
    colors_dict, cidx_map = ensure_builtin_colors(style)
    out: Dict[int, str] = {2: colors_dict.get("bg", "#FFFFFF"), 3: colors_dict.get("fg", "#000000")}
    for name, cidx in cidx_map.items():
        if name in colors_dict:
            out[int(cidx)] = str(colors_dict[name])
    return out


def _resolve_color_hex(cidx: int, ctable: Dict[int, str], default: str = "#000000") -> str:
    return ctable.get(int(cidx), default)


def _split_formula_segments(text: str) -> List[Tuple[str, str]]:
    """Delegate CDXML Formula (face=96) and chemical formula segmentation to Single Canvas Truth."""
    return split_formula_segments(text)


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
            italic=r.italic or (scr == "sub" and chunk.strip() in ("n", "m", "x", "k")),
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


def _flip_superatom_for_left(label: str, *, skip_if_reversed: bool = False) -> str:
    """Delegate idempotent left-attachment label reversal to Single Canvas Truth."""
    s = str(label or "").strip()
    if not s:
        return s
    return flip_left_chem_label(s)


def _charge_str(chg: int) -> str:
    if chg == 0:
        return ""
    if chg == 1:
        return "+"
    if chg == -1:
        return "−"
    if chg > 1:
        return f"{chg}+"
    return f"{abs(chg)}−"


def resolve_vtext_run_style(run: VTextRun) -> Tuple[str, float, bool, bool]:
    """Return (display_text, size_scale, effective_bold, is_ionic_charge) for a VTextRun.

    ChemDraw renders ionic formal charge superscripts (`+`, `−`, `2+`, `2−`) with a full-width
    mathematical minus (U+2212) at ~0.88x font size and crisp stroke weight matching bonds, rather
    than shrinking ASCII hyphen '-' to a tiny 0.72x sliver.
    """
    txt = symbol_ascii_to_unicode(run.text) if run.is_symbol else run.text
    scr = str(getattr(run, "script", "normal") or "normal")
    if scr == "super":
        sc = txt.strip()
        # Radical dot (• / ·) and radical-ion superscripts (•+, •−):
        # render crisp full-sized radical dot (1.25x) and stack cleanly over preceding subscript (e.g. N3•)
        if sc in ("\u2022", "\u00b7", "\u2219", "\u25cf"):
            return ("\u2022", 1.25, False, True)
        if sc and all(ch in "\u2022\u00b7\u2219+-\u2212\u20130123456789" for ch in sc) and any(ch in "\u2022\u00b7\u2219" for ch in sc):
            norm_r = txt.replace("\u00b7", "\u2022").replace("\u2219", "\u2022").replace("-", "\u2212").replace("\u2013", "\u2212")
            return (norm_r, 0.90, bool(run.bold), True)
        if sc and all(ch in "+-\u2212\u20130123456789" for ch in sc) and any(ch in "+-\u2212\u2013" for ch in sc):
            has_digits = any(ch.isdigit() for ch in sc)
            # Accept 2+, 2-, +, -, +2, -2, ++, --
            norm = txt.replace("-", "\u2212").replace("\u2013", "\u2212")
            scale = 0.80 if has_digits else 0.88
            eff_bold = True if (not has_digits) else bool(run.bold)
            return (norm, scale, eff_bold, True)
        return (txt, 0.72, bool(run.bold), False)
    if scr == "sub":
        return (txt, 0.72, bool(run.bold), False)
    return (txt, 1.0, bool(run.bold), False)


def layout_vtext_line_positions(
    runs: Sequence[VTextRun],
    widths: Sequence[float],
) -> Tuple[float, List[float], List[bool]]:
    """Compute horizontal X offsets and stacked-charge flags for one VText line.

    Implements standard ChemDraw stacked subscript + ionic charge superscript layout
    (e.g. `2BF4-`, `SO4^2-`, `NH4+`, `PF6-`) where the charge aligns vertically over the subscript.
    """
    n = len(runs)
    xs = [0.0] * n
    stacked = [False] * n
    cur_x = 0.0
    i = 0
    while i < n:
        r = runs[i]
        w_i = float(widths[i]) if i < len(widths) else 0.0
        if i + 1 < n and str(getattr(r, "script", "normal") or "normal") == "sub":
            _, _, _, next_is_chg = resolve_vtext_run_style(runs[i + 1])
            if next_is_chg:
                w_next = float(widths[i + 1]) if (i + 1) < len(widths) else 0.0
                slot_w = max(w_i, w_next)
                xs[i] = cur_x
                # Center narrow stacked superscripts (e.g. radical dot '•' over subscript '3' in N3•)
                xs[i + 1] = cur_x + 0.5 * max(0.0, slot_w - w_next)
                stacked[i + 1] = True
                cur_x += slot_w
                i += 2
                continue
        xs[i] = cur_x
        cur_x += w_i
        i += 1
    return cur_x, xs, stacked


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

    explicit_lj = str(nd.get("label_just") or "").strip().lower()
    if explicit_lj == "right":
        h_on_left = True
    elif explicit_lj == "left":
        h_on_left = False
    else:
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
    """Delegate screen-space glyph ink bbox calculation to Single Canvas Truth."""
    return measure_label_runs_box(lines, align, tx, ty, default_size=label_size)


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
    dash: Optional[Tuple[float, ...]],
    head_style: str,
    head_size: float,
    head_width: float,
    z: float,
    head_center_ratio: float = 0.72,
    stroke_opacity: float = 1.0,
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
            head_center_ratio=head_center_ratio,
            z=z,
            stroke_opacity=stroke_opacity,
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
                head_center_ratio=head_center_ratio,
                z=z,
                stroke_opacity=stroke_opacity,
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
        head_center_ratio=head_center_ratio,
        z=z,
        stroke_opacity=stroke_opacity,
    )


def _polish_cramped_curved_arrows(
    items: List[VItem],
    label_boxes: Sequence[Tuple[float, float, float, float]],
    *,
    start_idx: int = 0,
    bond_len: float = 25.2,
) -> None:
    """Stand cramped curved mechanism/fishhook VArc endpoints off labeled atom glyphs ONLY when truly colliding."""
    if not label_boxes:
        return
    bl_r = max(0.50, min(1.0, float(bond_len or 25.2) / 25.2))
    pad_hit = 1.8 * bl_r
    pad_out = 2.6 * bl_r
    min_chord_pt = 9.0 * bl_r

    def _hit_box(pt: Tuple[float, float], pad: float = 5.4) -> Optional[Tuple[float, float, float, float]]:
        best_b: Optional[Tuple[float, float, float, float]] = None
        best_d = 1e9
        for bx0, by0, bx1, by1 in label_boxes:
            if (bx0 - pad) <= pt[0] <= (bx1 + pad) and (by0 - pad) <= pt[1] <= (by1 + pad):
                bcx, bcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
                d = math.hypot(pt[0] - bcx, pt[1] - bcy)
                if d < best_d:
                    best_d = d
                    best_b = (bx0, by0, bx1, by1)
        return best_b

    def _standoff_from_box(
        box: Tuple[float, float, float, float],
        other_pt: Tuple[float, float],
        n_out: Tuple[float, float],
        pad: float = 5.8,
    ) -> Tuple[float, float]:
        bx0, by0, bx1, by1 = box
        bcx, bcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
        rx_b = max(4.0, 0.5 * (bx1 - bx0)) + pad
        ry_b = max(4.0, 0.5 * (by1 - by0)) + pad
        ox, oy = other_pt[0] - bcx, other_pt[1] - bcy
        oln = math.hypot(ox, oy)
        if oln > 1e-4:
            ux_o, uy_o = ox / oln, oy / oln
        else:
            ux_o, uy_o = n_out
        dx = 0.42 * ux_o + 0.88 * n_out[0]
        dy = 0.42 * uy_o + 0.88 * n_out[1]
        dln = math.hypot(dx, dy)
        if dln < 1e-4:
            dx, dy = n_out
        else:
            dx, dy = dx / dln, dy / dln
        t_el = 1.0 / max(1e-4, math.hypot(dx / rx_b, dy / ry_b))
        return (bcx + dx * t_el, bcy + dy * t_el)

    for idx_i in range(start_idx, len(items)):
        it = items[idx_i]
        if not isinstance(it, VArc) or not it.head_style:
            continue
        if (
            it.tail_xy is None
            or it.head_xy is None
            or it.cx is None
            or it.cy is None
            or it.angular_size is None
        ):
            continue
        tx, ty = float(it.tail_xy[0]), float(it.tail_xy[1])
        hx, hy = float(it.head_xy[0]), float(it.head_xy[1])
        chord_len = math.hypot(hx - tx, hy - ty)
        if chord_len > 65.0 or chord_len < 1e-3:
            continue
        hit_t = _hit_box((tx, ty), pad=pad_hit)
        hit_h = _hit_box((hx, hy), pad=pad_hit)
        if hit_t is None and hit_h is None:
            continue
        arc_g = compute_circular_arc_draw(it)
        if arc_g is None:
            continue
        poly = arc_g["poly_pts"]
        if len(poly) < 3:
            continue
        mid_pt = poly[len(poly) // 2]
        cm_x, cm_y = 0.5 * (tx + hx), 0.5 * (ty + hy)
        nx, ny = mid_pt[0] - cm_x, mid_pt[1] - cm_y
        nln = math.hypot(nx, ny)
        if nln < 1e-4:
            continue
        n_out = (nx / nln, ny / nln)

        if hit_t is not None:
            new_tail = _standoff_from_box(hit_t, (hx, hy), n_out, pad=pad_out)
        else:
            new_tail = (tx + n_out[0] * (2.2 * bl_r), ty + n_out[1] * (2.2 * bl_r))

        if hit_h is not None:
            new_head = _standoff_from_box(hit_h, new_tail, n_out, pad=pad_out)
        else:
            new_head = (hx + n_out[0] * (2.2 * bl_r), hy + n_out[1] * (2.2 * bl_r))

        dx_n = new_head[0] - new_tail[0]
        dy_n = new_head[1] - new_tail[1]
        d_new = math.hypot(dx_n, dy_n)
        if d_new < min_chord_pt:
            bu_x = (tx - hx) / chord_len
            bu_y = (ty - hy) / chord_len
            extra = (min_chord_pt - d_new)
            if hit_t is None:
                cand_tail = (new_tail[0] + bu_x * extra, new_tail[1] + bu_y * extra)
                if _hit_box(cand_tail, pad=pad_out) is None:
                    new_tail = cand_tail
            elif hit_h is None:
                cand_head = (new_head[0] - bu_x * extra, new_head[1] - bu_y * extra)
                if _hit_box(cand_head, pad=pad_out) is None:
                    new_head = cand_head
            dx_n = new_head[0] - new_tail[0]
            dy_n = new_head[1] - new_tail[1]
            d_new = math.hypot(dx_n, dy_n)
        if d_new < 4.0:
            continue

        cu_x, cu_y = dx_n / d_new, dy_n / d_new
        p_ccw = (-cu_y, cu_x)
        bn = p_ccw if (p_ccw[0] * n_out[0] + p_ccw[1] * n_out[1]) >= 0.0 else (-p_ccw[0], -p_ccw[1])
        h_sag = max(2.2 * bl_r, min(0.36 * d_new, 10.5 * bl_r))
        r_new = (d_new * d_new) / (8.0 * h_sag) + 0.5 * h_sag
        dist_c = r_new - h_sag
        cm_nx = 0.5 * (new_tail[0] + new_head[0])
        cm_ny = 0.5 * (new_tail[1] + new_head[1])
        cx_new = cm_nx - bn[0] * dist_c
        cy_new = cm_ny - bn[1] * dist_c
        apex_x = cm_nx + bn[0] * h_sag
        apex_y = cm_ny + bn[1] * h_sag

        # Determine exact sweep sign (screen y-down: cross > 0 => increasing atan2 => CW => negative angular_size)
        v_t0 = (new_tail[0] - cx_new, new_tail[1] - cy_new)
        v_ap = (apex_x - cx_new, apex_y - cy_new)
        is_cw = (v_t0[0] * v_ap[1] - v_t0[1] * v_ap[0]) > 0.0
        sweep_rad = 4.0 * math.atan2(2.0 * h_sag, d_new)
        sweep_deg = math.degrees(sweep_rad)
        ang_new = -sweep_deg if is_cw else sweep_deg

        th0 = math.atan2(new_tail[1] - cy_new, new_tail[0] - cx_new)
        signed_sw = sweep_rad if is_cw else -sweep_rad
        pts_new = tuple(
            (
                cx_new + r_new * math.cos(th0 + signed_sw * (k / 72.0)),
                cy_new + r_new * math.sin(th0 + signed_sw * (k / 72.0)),
            )
            for k in range(73)
        )
        items[idx_i] = replace(
            it,
            points=pts_new,
            cx=cx_new,
            cy=cy_new,
            radius=r_new,
            rx=r_new,
            ry=r_new,
            angular_size=ang_new,
            tail_xy=new_tail,
            head_xy=new_head,
        )


def _shift_vitem(it: VItem, dx: float, dy: float) -> VItem:
    if isinstance(it, VLine):
        return replace(it, x1=it.x1 + dx, y1=it.y1 + dy, x2=it.x2 + dx, y2=it.y2 + dy)
    if isinstance(it, VRect):
        return replace(it, x1=it.x1 + dx, y1=it.y1 + dy, x2=it.x2 + dx, y2=it.y2 + dy)
    if isinstance(it, VOval):
        return replace(it, cx=it.cx + dx, cy=it.cy + dy)
    if isinstance(it, VDot):
        return replace(it, cx=it.cx + dx, cy=it.cy + dy)
    if isinstance(it, VPolygon):
        return replace(it, points=tuple((px + dx, py + dy) for px, py in it.points))
    if isinstance(it, VWavy):
        return replace(it, x1=it.x1 + dx, y1=it.y1 + dy, x2=it.x2 + dx, y2=it.y2 + dy)
    if isinstance(it, VArrow):
        return replace(it, x1=it.x1 + dx, y1=it.y1 + dy, x2=it.x2 + dx, y2=it.y2 + dy)
    if isinstance(it, VArc):
        return replace(
            it,
            points=tuple((px + dx, py + dy) for px, py in it.points),
            cx=(it.cx + dx) if it.cx is not None else None,
            cy=(it.cy + dy) if it.cy is not None else None,
            tail_xy=(it.tail_xy[0] + dx, it.tail_xy[1] + dy) if it.tail_xy is not None else None,
            head_xy=(it.head_xy[0] + dx, it.head_xy[1] + dy) if it.head_xy is not None else None,
        )
    if isinstance(it, VBracket):
        return replace(it, x1=it.x1 + dx, y1=it.y1 + dy, x2=it.x2 + dx, y2=it.y2 + dy)
    if isinstance(it, VOrbital):
        return replace(it, cx=it.cx + dx, cy=it.cy + dy, tip_x=it.tip_x + dx, tip_y=it.tip_y + dy)
    if isinstance(it, VText):
        return replace(it, x=it.x + dx, y=it.y + dy)
    return it


def _ensure_items_within_viewbox(
    items: List[VItem],
    doc_w: float,
    doc_h: float,
    *,
    start_idx: int = 0,
    y_offset: float = 0.0,
    pad: float = 8.0,
    default_label_size: float = 14.0,
) -> Tuple[float, float]:
    """Final safety viewBox guard guaranteeing NO VText (incl. right-justified '(OPG)n') or arc ever clips."""
    min_x = float("inf")
    min_y = float("inf")
    max_x = float("-inf")
    max_y = float("-inf")

    for it in items[start_idx:]:
        if isinstance(it, VText):
            gbox = _estimate_vtext_glyph_box(it.lines, it.align, it.x, it.y, default_label_size)
            if gbox is not None:
                gx0, gy0, gx1, gy1 = gbox
                # Extra real-font width safety factor (12% + right-aligned ink buffer) to guarantee zero clipping
                w_g = gx1 - gx0
                max_sz_t = max((r.size for ln in it.lines for r in ln), default=default_label_size)
                align_l = it.align.lower()
                if align_l == "right":
                    buf_l = max(
                        (right_aligned_left_ink_buffer(ln, max_sz_t) for ln in it.lines),
                        default=0.0,
                    )
                    gx0 -= max(2.5, 0.12 * w_g + buf_l)
                elif align_l == "center":
                    gx0 -= 0.06 * w_g
                    gx1 += 0.06 * w_g
                else:
                    gx1 += max(2.0, 0.12 * w_g)
                min_x = min(min_x, gx0)
                min_y = min(min_y, gy0 - 1.5)
                max_x = max(max_x, gx1)
                max_y = max(max_y, gy1 + 1.5)
        elif isinstance(it, VArc):
            m_arc = max(2.0, it.width + (it.head_size if it.head_style else 0.0) * 0.5)
            for px_a, py_a in it.points:
                min_x = min(min_x, px_a - m_arc)
                min_y = min(min_y, py_a - m_arc)
                max_x = max(max_x, px_a + m_arc)
                max_y = max(max_y, py_a + m_arc)
        elif isinstance(it, VLine):
            hw = 0.5 * it.width + 1.0
            min_x = min(min_x, it.x1 - hw, it.x2 - hw)
            min_y = min(min_y, it.y1 - hw, it.y2 - hw)
            max_x = max(max_x, it.x1 + hw, it.x2 + hw)
            max_y = max(max_y, it.y1 + hw, it.y2 + hw)
        elif isinstance(it, VArrow):
            m_ar = max(4.0, it.head_width + 1.0)
            min_x = min(min_x, it.x1 - m_ar, it.x2 - m_ar)
            min_y = min(min_y, it.y1 - m_ar, it.y2 - m_ar)
            max_x = max(max_x, it.x1 + m_ar, it.x2 + m_ar)
            max_y = max(max_y, it.y1 + m_ar, it.y2 + m_ar)
        elif isinstance(it, VRect):
            min_x = min(min_x, it.x1, it.x2)
            min_y = min(min_y, it.y1, it.y2)
            max_x = max(max_x, it.x1, it.x2)
            max_y = max(max_y, it.y1, it.y2)
        elif isinstance(it, VOval):
            min_x = min(min_x, it.cx - it.rx)
            min_y = min(min_y, it.cy - it.ry)
            max_x = max(max_x, it.cx + it.rx)
            max_y = max(max_y, it.cy + it.ry)
        elif isinstance(it, VDot):
            min_x = min(min_x, it.cx - it.r)
            min_y = min(min_y, it.cy - it.r)
            max_x = max(max_x, it.cx + it.r)
            max_y = max(max_y, it.cy + it.r)
        elif isinstance(it, VPolygon):
            for px_p, py_p in it.points:
                min_x = min(min_x, px_p)
                min_y = min(min_y, py_p)
                max_x = max(max_x, px_p)
                max_y = max(max_y, py_p)
        elif isinstance(it, VWavy):
            m_w = it.amplitude + it.width
            min_x = min(min_x, it.x1 - m_w, it.x2 - m_w)
            min_y = min(min_y, it.y1 - m_w, it.y2 - m_w)
            max_x = max(max_x, it.x1 + m_w, it.x2 + m_w)
            max_y = max(max_y, it.y1 + m_w, it.y2 + m_w)
        elif isinstance(it, VBracket):
            m_b = abs(it.lip) + it.width + 1.0
            min_x = min(min_x, it.x1 - m_b, it.x2 - m_b)
            min_y = min(min_y, it.y1 - m_b, it.y2 - m_b)
            max_x = max(max_x, it.x1 + m_b, it.x2 + m_b)
            max_y = max(max_y, it.y1 + m_b, it.y2 + m_b)
        elif isinstance(it, VOrbital):
            l_orb = math.hypot(it.tip_x - it.cx, it.tip_y - it.cy)
            bw_o = l_orb * it.lobe_width + it.stroke_width
            xs_o = [it.cx, it.tip_x]
            ys_o = [it.cy, it.tip_y]
            if it.double_lobe:
                xs_o.append(2.0 * it.cx - it.tip_x)
                ys_o.append(2.0 * it.cy - it.tip_y)
            min_x = min(min_x, min(xs_o) - bw_o)
            min_y = min(min_y, min(ys_o) - bw_o)
            max_x = max(max_x, max(xs_o) + bw_o)
            max_y = max(max_y, max(ys_o) + bw_o)

    if min_x == float("inf"):
        return doc_w, doc_h

    dx = max(0.0, pad - min_x)
    dy = max(0.0, (y_offset + pad) - min_y)
    if dx > 0.05 or dy > 0.05:
        for i_s in range(start_idx, len(items)):
            items[i_s] = _shift_vitem(items[i_s], dx, dy)
    new_w = max(doc_w + dx, max_x + dx + pad)
    new_h = max(doc_h + dy, (max_y - y_offset) + dy + pad)
    return new_w, new_h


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
    bond_len: float = 25.2,
    dash_pattern: Optional[Tuple[float, ...]] = None,
    stroke_opacity: float = 1.0,
    start_labeled: bool = False,
    end_labeled: bool = False,
    start_deg: int = 2,
    end_deg: int = 2,
    end_color: Optional[str] = None,
) -> None:
    """Emit VLine / VPolygon / VWavy primitives for a chemical bond.

    When ``end_color`` is given and differs from ``color``, split-colored bonds (ChemDraw
    half-bond atom-color inheritance) render cleanly from the exact segment midpoint with zero seam.
    """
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
    eff_bl = max(8.0, float(bond_len or 25.2))
    split_col = bool(end_color and str(end_color).strip().upper() != str(color).strip().upper())

    def _emit_seg(ax: float, ay: float, bx: float, by: float, width: float, cap: str = "round", dash=None) -> None:
        if split_col:
            mx_s, my_s = 0.5 * (ax + bx), 0.5 * (ay + by)
            items.append(VLine(ax, ay, mx_s, my_s, stroke=color, width=width, cap="butt", dash=dash, z=z_base, stroke_opacity=stroke_opacity))
            items.append(VLine(mx_s, my_s, bx, by, stroke=str(end_color), width=width, cap="butt", dash=dash, z=z_base, stroke_opacity=stroke_opacity))
            # Tiny round end caps at outer tips so junctions stay smooth without bleeding at midpoint
            if cap == "round" and not dash:
                items.append(VDot(cx=ax, cy=ay, r=0.5 * width, fill=color, z=z_base))
                items.append(VDot(cx=bx, cy=by, r=0.5 * width, fill=str(end_color), z=z_base))
        else:
            items.append(VLine(ax, ay, bx, by, stroke=color, width=width, cap=cap, dash=dash, z=z_base, stroke_opacity=stroke_opacity))

    if abs(order - 2.0) < 0.2:
        # Parallel double bond strictly proportional to active document bond_length (ACS standard 18%)
        sep = max(1.65, (bond_spacing / 100.0) * eff_bl if bond_spacing > 5 else eff_bl * 0.18)
        if abs(double_side_hint) < 1e-4:
            # Symmetric centered double bond (e.g. C=O or exocyclic C=C)
            half = 0.5 * sep
            _emit_seg(x1 + nx * half, y1 + ny * half, x2 + nx * half, y2 + ny * half, width=line_width)
            _emit_seg(x1 - nx * half, y1 - ny * half, x2 - nx * half, y2 - ny * half, width=line_width)
        else:
            side = 1.0 if double_side_hint >= 0 else -1.0
            outer_w = (bold_width * 0.82) if disp_l == "bold" else line_width
            _emit_seg(x1, y1, x2, y2, width=outer_w)
            # ChemDraw bevel rule: only bevel the inner secondary stroke at interior unlabeled vertices (degree >= 2);
            # terminal degree-1 free carbons (e.g. R-CH=CH2) and labeled atoms terminate 100% flush with the primary stroke!
            base_trim = min(0.125 * length, sep * 0.65)
            trim_s = 0.0 if (start_labeled or start_deg <= 1) else base_trim
            trim_e = 0.0 if (end_labeled or end_deg <= 1) else base_trim
            ix1, iy1 = x1 + ux * trim_s + nx * side * sep, y1 + uy * trim_s + ny * side * sep
            ix2, iy2 = x2 - ux * trim_e + nx * side * sep, y2 - uy * trim_e + ny * side * sep
            _emit_seg(ix1, iy1, ix2, iy2, width=line_width)
        return

    if abs(order - 3.0) < 0.2:
        sep = max(1.8, eff_bl * 0.15)
        _emit_seg(x1, y1, x2, y2, width=line_width)
        trim = min(0.10 * length, eff_bl * 0.11)
        for s in (-1.0, 1.0):
            _emit_seg(
                x1 + ux * trim + nx * s * sep,
                y1 + uy * trim + ny * s * sep,
                x2 - ux * trim + nx * s * sep,
                y2 - uy * trim + ny * s * sep,
                width=line_width,
            )
        return

    if abs(order - 1.5) < 0.2:
        sep = max(1.65, (bond_spacing / 100.0) * eff_bl if bond_spacing > 5 else eff_bl * 0.18)
        side = 1.0 if double_side_hint >= 0 else -1.0
        items.append(VLine(x1, y1, x2, y2, stroke=color, width=line_width, z=z_base))
        base_trim = min(0.125 * length, sep * 0.65)
        trim_s = 0.0 if (start_labeled or start_deg <= 1) else base_trim
        trim_e = 0.0 if (end_labeled or end_deg <= 1) else base_trim
        d_on = max(1.8, eff_bl * 0.105)
        d_off = max(1.5, eff_bl * 0.085)
        items.append(
            VLine(
                x1 + ux * trim_s + nx * side * sep,
                y1 + uy * trim_s + ny * side * sep,
                x2 - ux * trim_e + nx * side * sep,
                y2 - uy * trim_e + ny * side * sep,
                stroke=color,
                width=line_width * 0.92,
                dash=(d_on, d_off),
                z=z_base,
            )
        )
        return

    if disp_l == "bold":
        _emit_seg(x1, y1, x2, y2, width=bold_width, cap="round")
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
        # ChemDraw-authentic crisp hashed wedge: mathematically guarantee >= 1.15x bar_w white gap
        # between adjacent bars at ANY trimmed bond length so short H-bonds/coord bonds never bleed.
        t0, t1 = (0.06, 0.94) if length < 12.0 else (0.10, 0.92)
        span_len = max(1.0, length * (t1 - t0))
        bar_w = max(0.65, min(line_width * 0.92, length / 7.2))
        min_pitch = max(2.20 * bar_w, 2.35)
        max_clean_bars = max(3, int(math.floor(span_len / min_pitch)) + 1)
        step = max(min_pitch, hash_spacing * 0.86)
        target_bars = int(round(span_len / step)) + 1
        n_bars = max(3, min(10, target_bars, max_clean_bars))
        # Final mathematical safety clamp: shrink bar_w if a very short trimmed bond has tight pitch
        actual_pitch = span_len / float(max(1, n_bars - 1))
        bar_w = min(bar_w, max(0.45, actual_pitch / 2.20))
        w_start = max(0.55 * line_width, 0.85)
        w_end = max(bold_width * 0.72, 2.45)
        for k in range(n_bars):
            frac = k / float(max(1, n_bars - 1))
            t = t0 + (t1 - t0) * frac
            px = bx + (ex - bx) * t
            py = by + (ey - by) * t
            hw = w_start + (w_end - w_start) * frac
            items.append(
                VLine(
                    px - dnx * hw,
                    py - dny * hw,
                    px + dnx * hw,
                    py + dny * hw,
                    stroke=color,
                    width=bar_w,
                    cap="butt",
                    z=z_base,
                )
            )
        return

    if disp_l in ("dative", "dativebegin", "dativeend"):
        if disp_l == "dativeend":
            bx, by, ex, ey = x2, y2, x1, y1
        else:
            bx, by, ex, ey = x1, y1, x2, y2
        items.append(
            VArrow(
                bx,
                by,
                ex,
                ey,
                stroke=color,
                width=line_width,
                head_style="Full",
                tail_style="",
                arrow_style="Solid",
                head_size=min(eff_bl * 0.37, max(5.6, 0.42 * length)),
                head_width=min(eff_bl * 0.165, max(2.6, 0.20 * length)),
                head_center_ratio=0.78,
                z=z_base,
            )
        )
        return

    if disp_l in ("dot", "dotted"):
        # Fine publication dotted bond (Angew/JACS generic-ring-size dotted arc)
        d_dot = max(0.65, line_width * 1.05)
        d_gap = max(1.4, eff_bl * 0.115)
        items.append(VLine(x1, y1, x2, y2, stroke=color, width=line_width, dash=dash_pattern or (d_dot, d_gap), cap="round", z=z_base, stroke_opacity=stroke_opacity))
        return

    if disp_l in ("dash", "hash"):
        d_on = max(1.6, eff_bl * 0.145)
        d_off = max(1.3, eff_bl * 0.115)
        items.append(VLine(x1, y1, x2, y2, stroke=color, width=line_width, dash=dash_pattern or (d_on, d_off), z=z_base, stroke_opacity=stroke_opacity))
        return

    if disp_l == "wavy":
        n_hw = _compute_wavy_half_waves(length, target_hw=4.2)
        amp_w = min(2.2, 0.55 * (length / float(n_hw)))
        items.append(VWavy(x1, y1, x2, y2, stroke=color, width=line_width, amplitude=amp_w, half_waves=n_hw, z=z_base))
        return

    _emit_seg(x1, y1, x2, y2, width=line_width, cap="round", dash=dash_pattern)


def scene_to_vector_doc(scene: AssembledScene, pad: float = 18.0) -> VectorDoc:
    """Resolve an AssembledScene once into platform-neutral VectorDoc primitives."""
    style = scene.style or {}
    bond_len = float(style.get("bond_length", 25.2))
    label_size = float(style.get("label_size", 14.0))
    line_width = float(style.get("line_width", 1.59))
    bold_width = float(style.get("bold_width", 3.66))
    bond_spacing = float(style.get("bond_spacing", 18.0))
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

    # Extra left-edge safety guard for leftmost right-aligned wide/parenthesized labels (e.g. '(OPG)n')
    # and graphic primitives (highlight_poly / highlight_circle / lone_pair) on tight viewBoxes.
    right_lbl_margin = max(4.0, min(eff_pad, 6.0))

    def _scan_mol_right_labels_and_graphics(m_scan: Any) -> None:
        nonlocal min_x, min_y, max_x, max_y
        m_nodes = getattr(m_scan, "nodes", None) or {}
        m_nbrs: Dict[str, List[Tuple[float, float]]] = {}
        for bd_s in getattr(m_scan, "bonds", ()):
            u_s, v_s = bd_s["b"], bd_s["e"]
            if u_s in m_nodes and v_s in m_nodes:
                m_nbrs.setdefault(u_s, []).append((float(m_nodes[v_s]["x"]), float(m_nodes[v_s]["y"])))
                m_nbrs.setdefault(v_s, []).append((float(m_nodes[u_s]["x"]), float(m_nodes[u_s]["y"])))
        for nid_s, nd_s in m_nodes.items():
            if nd_s.get("suppress_label"):
                continue
            res_s = resolve_node_label(
                nd_s,
                m_nbrs.get(nid_s, ()),
                font_size=label_size,
                bond_len=bond_len,
                include_inline_charge=not (nd_s.get("node_type") == "Fragment" and bool(nd_s.get("fragment_data"))),
            )
            if res_s is not None and res_s.justification == "Right":
                nx_s, ny_s = float(nd_s["x"]), float(nd_s["y"])
                min_x = min(min_x, nx_s + res_s.ink_bbox[0] - right_lbl_margin)
                min_y = min(min_y, ny_s + res_s.ink_bbox[1] - 2.0)
                max_y = max(max_y, ny_s + res_s.ink_bbox[3] + 2.0)
        for gr_s in getattr(m_scan, "graphics", ()):
            for pt_s in gr_s.get("points") or ():
                if isinstance(pt_s, (list, tuple)) and len(pt_s) >= 2:
                    min_x = min(min_x, float(pt_s[0]) - 2.0)
                    max_x = max(max_x, float(pt_s[0]) + 2.0)
                    min_y = min(min_y, float(pt_s[1]) - 2.0)
                    max_y = max(max_y, float(pt_s[1]) + 2.0)
        for ch_s in getattr(m_scan, "affiliated_assemblies", ()):
            _scan_mol_right_labels_and_graphics(ch_s)

    for m_top in scene.molecules:
        _scan_mol_right_labels_and_graphics(m_top)
    for gr_top in getattr(scene, "graphics", ()):
        for pt_t in gr_top.get("points") or ():
            if isinstance(pt_t, (list, tuple)) and len(pt_t) >= 2:
                min_x = min(min_x, float(pt_t[0]) - 2.0)
                max_x = max(max_x, float(pt_t[0]) + 2.0)
                min_y = min(min_y, float(pt_t[1]) - 2.0)
                max_y = max(max_y, float(pt_t[1]) + 2.0)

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
            otype = str(gr.get("orbital_type", "lobeShaded"))
            items.append(_make_orbital_vitem(sx(cx), sy(cy), sx(tx_o), sy(ty_o), otype, gcol, glw, z=12.0))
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
            stype_s = str(gr.get("symbol_type", "Electron"))
            if "lonepair" in stype_s.lower() or "lone_pair" in stype_s.lower():
                _, lp1, lp2, _, lp_r = resolve_lone_pair_geometry(gr, bond_len=bond_len)
                items.append(VDot(cx=sx(lp1[0]), cy=sy(lp1[1]), r=lp_r, fill=gcol, z=42.0))
                items.append(VDot(cx=sx(lp2[0]), cy=sy(lp2[1]), r=lp_r, fill=gcol, z=42.0))
            else:
                _emit_symbol_items(
                    items,
                    sx(cx_s),
                    sy(cy_s),
                    stype_s,
                    float(gr.get("radius", 10.0)),
                    gcol,
                    z=42.0,
                )
        elif gkind == "lone_pair":
            _, lp1, lp2, _, lp_r = resolve_lone_pair_geometry(gr, bond_len=bond_len)
            items.append(VDot(cx=sx(lp1[0]), cy=sy(lp1[1]), r=lp_r, fill=gcol, z=42.0))
            items.append(VDot(cx=sx(lp2[0]), cy=sy(lp2[1]), r=lp_r, fill=gcol, z=42.0))
        elif gkind in ("highlight_circle", "highlight_oval", "soft_highlight"):
            cx_h, cy_h = gr["center"]
            r_h = float(gr.get("radius", 0.48 * bond_len))
            rx_h = float(gr.get("rx", r_h))
            ry_h = float(gr.get("ry", r_h))
            h_fill, h_op = resolve_highlight_fill_and_opacity(gr, ctable)
            h_stroke = gr.get("stroke_hex") or gr.get("stroke")
            items.append(
                VOval(
                    cx=sx(cx_h),
                    cy=sy(cy_h),
                    rx=rx_h,
                    ry=ry_h,
                    fill=h_fill,
                    stroke=str(h_stroke) if h_stroke else None,
                    stroke_width=float(gr.get("stroke_width", 0.0)) if h_stroke else 0.0,
                    z=float(gr.get("z", 5.0)),
                    fill_opacity=h_op,
                )
            )
        elif gkind in ("highlight_poly", "highlight_polygon", "highlight_ring"):
            pts_raw = gr.get("points") or ()
            pts_h = tuple((sx(float(p[0])), sy(float(p[1]))) for p in pts_raw if len(p) >= 2)
            if len(pts_h) >= 3:
                h_fill, h_op = resolve_highlight_fill_and_opacity(gr, ctable)
                h_stroke = gr.get("stroke_hex") or gr.get("stroke")
                items.append(
                    VPolygon(
                        points=pts_h,
                        fill=h_fill,
                        stroke=str(h_stroke) if h_stroke else None,
                        stroke_width=float(gr.get("stroke_width", 0.0)) if h_stroke else 0.0,
                        closed=True,
                        z=float(gr.get("z", 5.0)),
                        fill_opacity=h_op,
                    )
                )
        elif gkind == "highlight_rect":
            h_fill, h_op = resolve_highlight_fill_and_opacity(gr, ctable)
            rx_r = float(gr.get("rx", gr.get("corner_radius", 6.0)))
            items.append(
                VRect(
                    x1=sx(min(float(gr["x0"]), float(gr["x1"]))),
                    y1=sy(min(float(gr["y0"]), float(gr["y1"]))),
                    x2=sx(max(float(gr["x0"]), float(gr["x1"]))),
                    y2=sy(max(float(gr["y0"]), float(gr["y1"]))),
                    fill=h_fill,
                    stroke=None,
                    stroke_width=0.0,
                    rx=rx_r,
                    ry=rx_r,
                    z=float(gr.get("z", 5.0)),
                    fill_opacity=h_op,
                )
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
    all_scene_label_boxes: List[Tuple[float, float, float, float]] = []
    for mol in scene.molecules:
        # 4a. Highlight halos underneath molecules (strictly below bonds z=20 & text z=40)
        for hl in mol.halos:
            hl_hex = getattr(hl, "color_hex", None) or _resolve_color_hex(hl.color_idx, ctable, "#FFCCB2")
            items.append(
                VOval(
                    cx=sx(hl.cx),
                    cy=sy(hl.cy),
                    rx=hl.radius,
                    ry=hl.radius,
                    fill=hl_hex,
                    stroke=None,
                    z=5.0,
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
            nbr_pts_chk = [(float(mol.nodes[x]["x"]), float(mol.nodes[x]["y"])) for x in adj.get(aid, []) if x in mol.nodes]
            is_frag_node = nd.get("node_type") == "Fragment" and bool(nd.get("fragment_data"))
            has_explicit_node_lbl = (nd.get("custom_text") or nd.get("explicit_label")) and not nd.get("suppress_label")
            if is_frag_node or has_explicit_node_lbl:
                res_nd = resolve_node_label(
                    nd,
                    nbr_pts_chk,
                    font_size=label_size,
                    bond_len=bond_len,
                    include_inline_charge=not is_frag_node,
                )
                if res_nd is not None:
                    labeled_nodes.add(aid)
                    tx_n = float(nd["x"]) + res_nd.anchor_offset[0]
                    ty_n = float(nd["y"]) + res_nd.anchor_offset[1]
                    spans = label_runs_to_spans(
                        res_nd.display_runs,
                        color_idx=int(nd.get("color_idx", 3)),
                        font_size=label_size,
                        label_font_id=int(style.get("label_font_id", 3)),
                        symbol_font_id=symbol_font_id,
                    )
                    runs_l = _runs_from_spans(spans, ctable, label_font_name, symbol_font_id, symbol_font_name)
                    if runs_l:
                        vt_n = VText(
                            x=sx(tx_n),
                            y=sy(ty_n),
                            lines=runs_l,
                            align=res_nd.justification.lower(),
                            halo_fill=None,
                            z=36.0,
                        )
                        resolved_label_vtexts[aid] = vt_n
                        gbox = _estimate_vtext_glyph_box(runs_l, vt_n.align, vt_n.x, vt_n.y, label_size)
                        if gbox is not None:
                            label_boxes[aid] = gbox
            elif not nd.get("suppress_label"):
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
        all_scene_label_boxes.extend(label_boxes.values())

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
                bond_len=bond_len,
                start_labeled=(b_id in labeled_nodes),
                end_labeled=(e_id in labeled_nodes),
                start_deg=len(adj.get(b_id, ())),
                end_deg=len(adj.get(e_id, ())),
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
                otype = str(gr.get("orbital_type", "lobeShaded"))
                items.append(_make_orbital_vitem(sx(cx_m), sy(cy_m), sx(tx_om), sy(ty_om), otype, gcol, glw, z=12.0))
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
                stype_sm = str(gr.get("symbol_type", "Electron"))
                if "lonepair" in stype_sm.lower() or "lone_pair" in stype_sm.lower():
                    _, lp1, lp2, _, lp_r = resolve_lone_pair_geometry(gr, bond_len=bond_len)
                    items.append(VDot(cx=sx(lp1[0]), cy=sy(lp1[1]), r=lp_r, fill=gcol, z=42.0))
                    items.append(VDot(cx=sx(lp2[0]), cy=sy(lp2[1]), r=lp_r, fill=gcol, z=42.0))
                else:
                    _emit_symbol_items(
                        items, sx(cx_sm), sy(cy_sm),
                        stype_sm,
                        float(gr.get("radius", 10.0)), gcol, z=42.0,
                    )
            elif gkind == "lone_pair":
                _, lp1, lp2, _, lp_r = resolve_lone_pair_geometry(gr, bond_len=bond_len)
                items.append(VDot(cx=sx(lp1[0]), cy=sy(lp1[1]), r=lp_r, fill=gcol, z=42.0))
                items.append(VDot(cx=sx(lp2[0]), cy=sy(lp2[1]), r=lp_r, fill=gcol, z=42.0))
            elif gkind in ("highlight_circle", "highlight_oval", "soft_highlight"):
                cx_hm, cy_hm = gr["center"]
                r_hm = float(gr.get("radius", 0.48 * bond_len))
                rx_hm = float(gr.get("rx", r_hm))
                ry_hm = float(gr.get("ry", r_hm))
                h_fill, h_op = resolve_highlight_fill_and_opacity(gr, ctable)
                h_stroke = gr.get("stroke_hex") or gr.get("stroke")
                items.append(
                    VOval(
                        cx=sx(cx_hm),
                        cy=sy(cy_hm),
                        rx=rx_hm,
                        ry=ry_hm,
                        fill=h_fill,
                        stroke=str(h_stroke) if h_stroke else None,
                        stroke_width=float(gr.get("stroke_width", 0.0)) if h_stroke else 0.0,
                        z=float(gr.get("z", 5.0)),
                        fill_opacity=h_op,
                    )
                )
            elif gkind in ("highlight_poly", "highlight_polygon", "highlight_ring"):
                pts_raw_m = gr.get("points") or ()
                pts_hm = tuple((sx(float(p[0])), sy(float(p[1]))) for p in pts_raw_m if len(p) >= 2)
                if len(pts_hm) >= 3:
                    h_fill, h_op = resolve_highlight_fill_and_opacity(gr, ctable)
                    h_stroke = gr.get("stroke_hex") or gr.get("stroke")
                    items.append(
                        VPolygon(
                            points=pts_hm,
                            fill=h_fill,
                            stroke=str(h_stroke) if h_stroke else None,
                            stroke_width=float(gr.get("stroke_width", 0.0)) if h_stroke else 0.0,
                            closed=True,
                            z=float(gr.get("z", 5.0)),
                            fill_opacity=h_op,
                        )
                    )
            elif gkind == "highlight_rect":
                h_fill, h_op = resolve_highlight_fill_and_opacity(gr, ctable)
                rx_rm = float(gr.get("rx", gr.get("corner_radius", 6.0)))
                items.append(
                    VRect(
                        x1=sx(min(float(gr["x0"]), float(gr["x1"]))),
                        y1=sy(min(float(gr["y0"]), float(gr["y1"]))),
                        x2=sx(max(float(gr["x0"]), float(gr["x1"]))),
                        y2=sy(max(float(gr["y0"]), float(gr["y1"]))),
                        fill=h_fill,
                        stroke=None,
                        stroke_width=0.0,
                        rx=rx_rm,
                        ry=rx_rm,
                        z=float(gr.get("z", 5.0)),
                        fill_opacity=h_op,
                    )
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

    # 5. Scene arrows (straight, equilibrium / unequal equilibrium HalfLeft, fishhook, retro/hollow, no_go slashes, and curved arcs!)
    for raw_arr in scene.arrows:
      for arr in expand_scene_arrow_specs(raw_arr):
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
        hscale = max(0.15, float(arr.get("head_size", 1000)) / 1000.0)
        wscale = max(0.20, float(arr.get("head_width", 300)) / 300.0)
        h_size = 7.5 * hscale
        h_wid = 2.65 * hscale * wscale

        if arr.get("angular_size") is not None and arr.get("center") is not None:
            is_fishhook_arc = ht_a.lower() in ("halfleft", "halfright")
            items.append(
                _build_varc_from_spec(
                    arr,
                    sx,
                    sy,
                    stroke=acol,
                    width=lw_a,
                    dash=dash_a,
                    head_style=ht_a,
                    head_size=h_size * (0.96 if is_fishhook_arc else 0.88),
                    head_width=h_wid * (1.12 if is_fishhook_arc else 0.88),
                    z=50.0,
                )
            )
        else:
            tx, ty = arr["tail"]
            hx, hy = arr["head"]
            raw_sp_a = float(arr.get("shaft_spacing", 0.0))
            eff_sp_a = (min(12.0, (raw_sp_a / 100.0) * max(1.0, lw_a) * 1.6)) if raw_sp_a > 30.0 else raw_sp_a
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
                    shaft_spacing=eff_sp_a,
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

    _polish_cramped_curved_arrows(items, all_scene_label_boxes, start_idx=0, bond_len=bond_len)
    if not has_slide_frame:
        doc_w, doc_h = _ensure_items_within_viewbox(
            items,
            doc_w,
            doc_h,
            start_idx=0,
            y_offset=0.0,
            pad=max(6.0, min(eff_pad, 10.0)),
            default_label_size=label_size,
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
    return _cdxml_root_to_vector_doc(root, pad=pad)


def cdxml_text_to_vector_doc(xml_text: str, pad: float = 18.0) -> VectorDoc:
    """Zero-disk in-memory parser converting a CDXML string directly into VectorDoc."""
    root = ET.fromstring(xml_text)
    return _cdxml_root_to_vector_doc(root, pad=pad)


def _cdxml_root_to_vector_doc(root: ET.Element, pad: float = 18.0) -> VectorDoc:
    bond_len = float(root.attrib.get("BondLength", "25.2"))
    label_size = float(root.attrib.get("LabelSize", "14.0"))
    line_width = float(root.attrib.get("LineWidth", "1.59"))
    bold_width = float(root.attrib.get("BoldWidth", "3.66"))
    bond_spacing = float(root.attrib.get("BondSpacing", "18"))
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

    def _iter_visible_bbox_elems(parent: ET.Element, parent_tag: str = "", parent_elem: Optional[ET.Element] = None):
        for ch in parent:
            yield ch, parent_tag, parent_elem
            if ch.tag == "n" and ch.attrib.get("NodeType") == "Fragment":
                # Folded superatoms display only their <t> label, not their hidden inner <fragment> atoms
                for sub_ch in ch:
                    if sub_ch.tag != "fragment":
                        yield sub_ch, "n", ch
                        yield from _iter_visible_bbox_elems(sub_ch, sub_ch.tag, sub_ch)
            else:
                yield from _iter_visible_bbox_elems(ch, ch.tag, ch)

    page_item_start = len(items)
    for elem, p_tag, p_elem in _iter_visible_bbox_elems(page):
        p_attr_raw = elem.attrib.get("p")
        if (not p_attr_raw) and elem.tag == "t" and p_elem is not None and "p" in p_elem.attrib:
            p_attr_raw = p_elem.attrib.get("p")
        if p_attr_raw:
            px, py = _parse_xy_str(p_attr_raw)
            raw_xs.append(px)
            raw_ys.append(py)
            if elem.tag == "t":
                raw_tj = (
                    elem.attrib.get("Justification")
                    or elem.attrib.get("LabelJustification")
                    or elem.attrib.get("LabelAlignment")
                    or (p_elem.attrib.get("LabelJustification") if p_elem is not None else None)
                    or (p_elem.attrib.get("LabelAlignment") if p_elem is not None else None)
                    or ""
                ).strip().lower()
                t_just = raw_tj if raw_tj in ("left", "right", "center") else ""
                line_ws: List[float] = [0.0]
                line_runs_bb: List[List[VTextRun]] = [[]]
                max_sz_t = 0.0
                for s_el in elem.findall(".//s"):
                    stxt = s_el.text or ""
                    ssz = float(s_el.attrib.get("size", label_size))
                    sfc = int(s_el.attrib.get("face", "0"))
                    max_sz_t = max(max_sz_t, ssz)
                    scr_bb = "normal" if ((sfc & 96) == 96) else ("super" if (sfc & 64) else ("sub" if (sfc & 32) else "normal"))
                    eff_sz = ssz * (0.72 if scr_bb in ("sub", "super") else 1.0)
                    bold_bb = bool(sfc & 1)
                    bold_mul = 1.06 if bold_bb else 1.0
                    parts_t = stxt.split("\n")
                    for idx_pt, part_t in enumerate(parts_t):
                        if idx_pt > 0:
                            line_ws.append(0.0)
                            line_runs_bb.append([])
                        if part_t:
                            line_ws[-1] += sum(estimate_char_width(ch, eff_sz) * bold_mul for ch in part_t)
                            line_runs_bb[-1].append(VTextRun(text=part_t, size=ssz, bold=bold_bb, script=scr_bb))
                tw_t = max(line_ws) if line_ws else 0.0
                right_ext_t = max(
                    (
                        w_ln + right_aligned_left_ink_buffer(lr_ln, max_sz_t or label_size)
                        for w_ln, lr_ln in zip(line_ws, line_runs_bb)
                    ),
                    default=tw_t,
                )
                if tw_t > 0.5:
                    if t_just == "right":
                        raw_xs.append(px - max(tw_t, right_ext_t) - 2.0)
                    elif t_just == "center":
                        raw_xs.extend([px - 0.5 * tw_t, px + 0.5 * tw_t])
                    elif not t_just and p_tag == "n":
                        # Node <t> without explicit justification may infer Right or Left from incident bond
                        raw_xs.extend([px - max(tw_t, right_ext_t) - 2.0, px + tw_t])
                    else:
                        raw_xs.append(px + tw_t)
                if max_sz_t > 0.0:
                    raw_ys.append(py - 0.80 * max_sz_t)
                    if p_tag == "n":
                        raw_ys.append(py + 0.50 * max_sz_t)
                    if len(line_ws) > 1:
                        raw_ys.append(py + (len(line_ws) - 1) * 1.24 * max_sz_t + 0.25 * max_sz_t)
        if "CurvePoints" in elem.attrib:
            c_vals = [float(v) for v in elem.attrib["CurvePoints"].strip().split()]
            for ci in range(0, len(c_vals) - 1, 2):
                raw_xs.append(c_vals[ci])
                raw_ys.append(c_vals[ci + 1])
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
        if r.is_symbol or r.script != "normal" or not r.text:
            return [r]
        return _expand_formula_run(r)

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
                        bold=bool(fc & 1), italic=bool(fc & 2), underline=bool(fc & 4),
                        script=script, is_symbol=is_sym,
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
    all_page_label_boxes: List[Tuple[float, float, float, float]] = []
    for pc in page_children:
        if pc.tag == "graphic" and pc.attrib.get("GraphicType") == "Symbol":
            st_pc = pc.attrib.get("SymbolType", "Electron").lower()
            ex0, ey0, _, _ = _parse_bbox_str(pc.attrib.get("BoundingBox"))
            if "electron" in st_pc:
                explicit_electron_pts.append((sx(ex0), sy(ey0)))
            elif "circleplus" in st_pc or "circleminus" in st_pc:
                explicit_circle_charge_pts.append((sx(ex0), sy(ey0)))
    # Pre-scan arrow & fragment Z values so rectangles explicitly placed above arrows/molecules
    # (e.g. layer="mask"/"foreground") render above them while background cards (layer="background",
    # even with fill="#FFFFFF") always stay behind borders, molecules, and arrows.
    arrow_zs: List[float] = []
    fg_content_zs: List[float] = []
    for ch_a in page_children:
        if ch_a.tag == "arrow":
            za = float(ch_a.attrib.get("Z", "1"))
            arrow_zs.append(za)
            fg_content_zs.append(za)
        elif ch_a.tag == "fragment":
            if "Z" in ch_a.attrib:
                fg_content_zs.append(float(ch_a.attrib["Z"]))
            for sub_f in ch_a:
                if "Z" in sub_f.attrib:
                    fg_content_zs.append(float(sub_f.attrib["Z"]))
    max_arrow_z: Optional[float] = max(arrow_zs) if arrow_zs else None
    min_content_z: Optional[float] = min(fg_content_zs) if fg_content_zs else None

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
                img_path_attr = child.attrib.get("ChemSmithImagePath", "").strip()
                if img_path_attr:
                    img_clip = str(child.attrib.get("ChemSmithImageClip", "none") or "none").strip().lower()
                    img_rx = float(child.attrib.get("ChemSmithImageRx", "0") or "0")
                    img_op = float(child.attrib.get("ChemSmithImageOpacity", "1.0") or "1.0")
                    img_bw = float(child.attrib.get("ChemSmithImageBorderWidth", str(lw_g if lw_g > 0 else 0.0)) or "0")
                    img_bc = child.attrib.get("ChemSmithImageBorder", "") or (col_c if img_bw > 0 else "")
                    img_layer = str(child.attrib.get("ChemSmithImageLayer", "foreground") or "foreground").strip().lower()
                    z_img = (4.0 if img_layer == "background" else 35.0) + z_el * 1e-4
                    items.append(
                        VImage(
                            x1=sx(min(x0, x1)),
                            y1=sy(min(y0, y1)),
                            x2=sx(max(x0, x1)),
                            y2=sy(max(y0, y1)),
                            path=img_path_attr,
                            clip=img_clip,
                            rx=img_rx,
                            border=img_bc or None,
                            border_width=img_bw,
                            opacity=img_op,
                            z=z_img,
                        )
                    )
                    continue
                rt = child.attrib.get("RectangleType", "").lower()
                ft = child.attrib.get("FillType", "").lower()
                fill_s = ("solid" in ft) or ("filled" in rt)
                shad_s = ("shadow" in rt) or ("ShadowSize" in child.attrib)
                crad = float(child.attrib.get("CornerRadius", "0"))
                if "roundedge" in rt and crad <= 0:
                    crad = 600.0
                r_pt = min(0.48 * min(abs(x1 - x0), abs(y1 - y0)), crad / 75.0) if crad > 0 else 0.0
                is_below_content = (min_content_z is None) or (z_el < min_content_z)
                is_white_pill = (
                    fill_s
                    and ("roundedge" in rt)
                    and col_c.strip().upper() in ("#FFFFFF", "#FFF")
                    and not is_below_content
                )
                is_above_arrows = (max_arrow_z is not None) and (z_el > max_arrow_z)
                layer_hint = str(child.attrib.get("ChemSmithLayer", "") or "").strip().lower()
                if layer_hint in ("canvas_bg",):
                    z_rect = 0.5 + z_el * 1e-4
                elif layer_hint in ("bg", "card", "card_fill", "background"):
                    z_rect = 2.0 + z_el * 1e-4
                elif layer_hint in ("halo", "highlight", "highlight_halo"):
                    z_rect = 5.0 + z_el * 1e-4
                elif layer_hint in ("mid", "structure", "structure_and_diagram", "diagram"):
                    z_rect = 21.0 + z_el * 1e-4
                elif layer_hint in ("foreground", "fg"):
                    z_rect = 33.0 + z_el * 1e-4
                elif layer_hint in ("arrow", "arrows", "arrows_and_curves"):
                    z_rect = 45.0 + z_el * 1e-4
                elif layer_hint in ("badge", "label", "labels", "labels_and_badges"):
                    z_rect = 60.0 + z_el * 1e-4
                elif layer_hint in ("mask", "mask_pill"):
                    z_rect = 62.0 + z_el * 1e-4
                else:
                    z_rect = (62.0 if (is_white_pill or is_above_arrows) else 2.0) + z_el * 1e-4
                grad_raw = str(child.attrib.get("ChemSmithGradient", "") or "").strip()
                grad_stops = tuple(g.strip() for g in grad_raw.split(",") if g.strip()) if grad_raw else None
                grad_ori = str(child.attrib.get("ChemSmithGradientOrient", "v") or "v").strip().lower()
                rect_op = float(child.attrib.get("FillOpacity", "1.0") or "1.0")
                items.append(
                    VRect(
                        sx(min(x0, x1)), sy(min(y0, y1)), sx(max(x0, x1)), sy(max(y0, y1)),
                        fill=col_c if fill_s else (bg_hex if shad_s else None),
                        stroke=col_c if (lw_g > 0 and not fill_s) else None,
                        stroke_width=lw_g, dash=dash_g, rx=r_pt, ry=r_pt, shadow=shad_s, z=z_rect,
                        fill_opacity=rect_op,
                        fill_gradient=grad_stops,
                        gradient_orient=grad_ori,
                    )
                )
            elif gtype == "Line":
                x0, y0, x1, y1 = _parse_bbox_str(child.attrib.get("BoundingBox"))
                ln_layer = str(child.attrib.get("ChemSmithLayer", "") or "").strip().lower()
                z_ln = (34.5 if ln_layer == "foreground" else (4.0 if ln_layer == "bg" else 20.0)) + z_el * 1e-4
                if "wavy" in lt_g:
                    lw_len = math.hypot(x1 - x0, y1 - y0)
                    lw_hw = _compute_wavy_half_waves(lw_len, target_hw=4.0)
                    items.append(
                        VWavy(
                            sx(x0), sy(y0), sx(x1), sy(y1),
                            stroke=col_c, width=lw_g,
                            amplitude=min(2.2, 0.55 * (lw_len / float(lw_hw))) if lw_len > 1e-4 else 2.2,
                            half_waves=lw_hw,
                            z=z_ln,
                        )
                    )
                else:
                    dp_l = dash_g
                    raw_dpl = (child.attrib.get("DashPattern") or "").strip()
                    if raw_dpl:
                        try:
                            dp_l = tuple(max(0.4, float(x)) for x in raw_dpl.replace(",", " ").split() if x.strip())
                            if len(dp_l) < 2:
                                dp_l = (dp_l[0], dp_l[0]) if dp_l else dash_g
                        except Exception:
                            dp_l = dash_g
                    sop_l = max(0.0, min(1.0, float(child.attrib.get("StrokeOpacity", "1.0"))))
                    cap_l = str(child.attrib.get("LineCap", "round") or "round").strip().lower()
                    items.append(VLine(sx(x0), sy(y0), sx(x1), sy(y1), stroke=col_c, width=lw_g, dash=dp_l, cap=cap_l, z=z_ln, stroke_opacity=sop_l))
            elif gtype == "Oval":
                if "Center3D" in child.attrib and "MajorAxisEnd3D" in child.attrib:
                    cx, cy = _parse_xy_str(child.attrib.get("Center3D"))
                    mx, my = _parse_xy_str(child.attrib.get("MajorAxisEnd3D"))
                    rx_o = math.hypot(mx - cx, my - cy)
                    if "MinorAxisEnd3D" in child.attrib:
                        nx_o, ny_o = _parse_xy_str(child.attrib.get("MinorAxisEnd3D"))
                        ry_o = math.hypot(nx_o - cx, ny_o - cy) or rx_o
                    else:
                        ry_o = rx_o
                else:
                    bx0, by0, bx1, by1 = _parse_bbox_str(child.attrib.get("BoundingBox"))
                    cx, cy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
                    rx_o = 0.5 * abs(bx1 - bx0)
                    ry_o = 0.5 * abs(by1 - by0) or rx_o
                ot = child.attrib.get("OvalType", "").lower()
                ft = child.attrib.get("FillType", "").lower()
                is_sh = ("shaded" in ot) or ("shaded" in ft)
                is_fl = ("filled" in ot) or ("solid" in ft) or is_sh
                is_soft_hl = is_fl and (not is_sh) and ("solid" in ft) and (col_c.upper() in ("#FDE68A", "#BAE6FD", "#FECDD3", "#BBF7D0", "#DDD6FE", "#FED7AA") or "fillopacity" in {k.lower() for k in child.attrib})
                hl_op = float(child.attrib.get("FillOpacity", "0.30")) if is_soft_hl else 1.0
                oval_layer = str(child.attrib.get("ChemSmithLayer", "") or "").strip().lower()
                if oval_layer in ("badge", "label", "labels", "labels_and_badges"):
                    z_ov = 60.0 + z_el * 1e-4
                elif oval_layer in ("arrow", "arrows", "arrows_and_curves"):
                    z_ov = 45.0 + z_el * 1e-4
                elif oval_layer in ("foreground", "fg"):
                    z_ov = 32.5 + z_el * 1e-4
                elif oval_layer in ("mid", "structure", "structure_and_diagram", "diagram"):
                    z_ov = 22.0 + z_el * 1e-4
                elif oval_layer in ("halo", "highlight", "highlight_halo"):
                    z_ov = 5.0 + z_el * 1e-4
                elif oval_layer in ("bg", "card", "card_fill", "background", "canvas_bg"):
                    z_ov = 3.0 + z_el * 1e-4
                else:
                    z_ov = (
                        (32.0 + min(3.5, z_el * 1e-4))
                        if is_sh
                        else (
                            5.0
                            if (is_soft_hl and hl_op < 0.92)
                            else (
                                (32.5 + z_el * 1e-4)
                                if ((not is_fl or hl_op >= 0.95) and (min_content_z is not None and z_el > min_content_z))
                                else (12.0 if is_fl else 22.0)
                            )
                        )
                    )
                items.append(
                    VOval(
                        sx(cx), sy(cy), rx_o, ry_o,
                        fill=col_c if is_fl else None,
                        stroke=None if is_fl else col_c,
                        stroke_width=0.0 if is_fl else lw_g,
                        dash=dash_g,
                        gradient_sphere=is_sh,
                        z=z_ov,
                        fill_opacity=hl_op,
                    )
                )
            elif gtype == "Polygon":
                pts_poly: List[Tuple[float, float]] = []
                if "CurvePoints" in child.attrib:
                    cv = [float(v) for v in child.attrib["CurvePoints"].strip().split()]
                    for ci in range(0, len(cv) - 1, 2):
                        pts_poly.append((sx(cv[ci]), sy(cv[ci + 1])))
                elif "BoundingBox" in child.attrib:
                    px0, py0, px1, py1 = _parse_bbox_str(child.attrib.get("BoundingBox"))
                    pts_poly = [(sx(px0), sy(py0)), (sx(px1), sy(py0)), (sx(px1), sy(py1)), (sx(px0), sy(py1))]
                if len(pts_poly) >= 3:
                    ft_p = child.attrib.get("FillType", "").lower()
                    is_fl_p = ("solid" in ft_p) or ("filled" in ft_p) or not ft_p
                    op_p = float(child.attrib.get("FillOpacity", "0.30")) if is_fl_p else 1.0
                    poly_layer = str(child.attrib.get("ChemSmithLayer", "") or "").strip().lower()
                    if poly_layer == "foreground":
                        z_poly = 32.5 + z_el * 1e-4
                    elif poly_layer == "badge":
                        z_poly = 60.0 + z_el * 1e-4
                    elif is_fl_p and op_p >= 0.95 and (min_content_z is not None and z_el > min_content_z):
                        z_poly = 32.5 + z_el * 1e-4
                    else:
                        z_poly = 5.0 if is_fl_p else 33.0
                    items.append(
                        VPolygon(
                            points=tuple(pts_poly),
                            fill=col_c if is_fl_p else None,
                            stroke=None if is_fl_p else col_c,
                            stroke_width=0.0 if is_fl_p else lw_g,
                            closed=True,
                            z=z_poly,
                            fill_opacity=op_p,
                        )
                    )
            elif gtype == "Orbital":
                cx, cy = _parse_xy_str(child.attrib.get("Center3D"))
                tx_o, ty_o = _parse_xy_str(child.attrib.get("MajorAxisEnd3D"))
                ot = child.attrib.get("OrbitalType", "").lower()
                if ot in ("s", "sshaded", "sfilled"):
                    rx_o = math.hypot(tx_o - cx, ty_o - cy)
                    if "MinorAxisEnd3D" in child.attrib:
                        nx_o, ny_o = _parse_xy_str(child.attrib.get("MinorAxisEnd3D"))
                        ry_o = math.hypot(nx_o - cx, ny_o - cy) or rx_o
                    else:
                        ry_o = rx_o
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
                    items.append(_make_orbital_vitem(sx(cx), sy(cy), sx(tx_o), sy(ty_o), ot, col_c, lw_g, z=12.0))
            elif gtype == "Bracket":
                x0, y0, x1, y1 = _parse_bbox_str(child.attrib.get("BoundingBox"))
                bstyle_c = child.attrib.get("BracketType", "Square")
                is_round_b = bstyle_c.strip().lower() in ("round", "roundpair", "curved", "parenthesis")
                b_span = math.hypot(x1 - x0, y1 - y0)
                raw_lip = float(child.attrib.get("LipSize", "60")) / 9.0
                if is_round_b:
                    lip_pt = max(6.0, min(13.5, max(raw_lip, 0.105 * b_span)))
                else:
                    lip_pt = max(4.5, min(10.0, raw_lip))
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
                x0, y0, x1, y1 = _parse_bbox_str(child.attrib.get("BoundingBox"))
                stype_c = child.attrib.get("SymbolType", "Electron")
                sym_dot_r = max(1.25, min(2.8, max(0.082 * bond_len, 1.28 * line_width)))
                if "electron" in stype_c.lower():
                    explicit_electron_pts.append((sx(x0), sy(y0)))
                if "lonepair" in stype_c.lower() or "lone_pair" in stype_c.lower():
                    tdx_lp, tdy_lp = x1 - x0, y1 - y0
                    tlen_lp = math.hypot(tdx_lp, tdy_lp)
                    tan_lp = (tdx_lp / tlen_lp, tdy_lp / tlen_lp) if tlen_lp > 1e-4 else (0.0, 1.0)
                    lp_r = max(1.15, min(2.6, sym_dot_r * 0.94))
                    min_sp = 2.15 * lp_r
                    max_sp = max(8.0, 0.55 * bond_len)
                    def_sp = max(3.2 * lp_r, 0.25 * bond_len)
                    sp_lp = tlen_lp if (min_sp <= tlen_lp <= max_sp) else def_sp
                    _emit_symbol_items(items, sx(x0), sy(y0), stype_c, 10.0, col_c, z=42.0, tangent=tan_lp, spacing=sp_lp, dot_radius=lp_r)
                elif "electron" in stype_c.lower():
                    _emit_symbol_items(items, sx(x0), sy(y0), stype_c, abs(x1 - x0) or 10.0, col_c, z=42.0, dot_radius=sym_dot_r)
                else:
                    _emit_symbol_items(items, sx(x0), sy(y0), stype_c, abs(x1 - x0) or 10.0, col_c, z=42.0)

        elif child.tag == "curve":
            if "CurvePoints" in child.attrib:
                cv = [float(v) for v in child.attrib["CurvePoints"].strip().split()]
                pts_cv = tuple((sx(cv[ci]), sy(cv[ci + 1])) for ci in range(0, len(cv) - 1, 2))
                if len(pts_cv) >= 3:
                    ft_c = child.attrib.get("FillType", "").strip().lower()
                    ct_raw = child.attrib.get("CurveType", "").strip()
                    ct_c = ct_raw.lower()
                    ct_bits = int(ct_raw) if ct_raw.isdigit() else 0
                    lt_c = child.attrib.get("LineType", "").strip().lower()
                    closed_attr = child.attrib.get("Closed", "").strip().lower() in ("yes", "true", "1")
                    is_fl_c = ("solid" in ft_c) or ("filled" in ft_c) or ("shaded" in ft_c) or ("filled" in ct_c) or bool(ct_bits & 0x0180)
                    is_closed_c = closed_attr or ("closed" in ct_c) or bool(ct_bits & 0x0001) or is_fl_c
                    is_dashed_c = ("dash" in ct_c) or ("dash" in lt_c) or bool(ct_bits & 0x0002)
                    lw_c = float(child.attrib.get("LineWidth", line_width))
                    has_explicit_fill_bit = ("filled" in ct_c) or bool(ct_bits & 0x0180) or ("fillopacity" in {k.lower() for k in child.attrib})
                    op_c = float(child.attrib.get("FillOpacity", "1.0" if has_explicit_fill_bit else "0.30")) if is_fl_c else 1.0
                    c_layer = str(child.attrib.get("ChemSmithLayer", "") or "").strip().lower()
                    if c_layer in ("badge", "label", "labels", "labels_and_badges"):
                        z_cv = 60.0 + z_el * 1e-4
                    elif c_layer in ("arrow", "arrows", "arrows_and_curves", "curve"):
                        z_cv = 45.0 + z_el * 1e-4
                    elif c_layer in ("foreground", "fg"):
                        z_cv = 33.5 + z_el * 1e-4
                    elif c_layer in ("mid", "structure", "structure_and_diagram", "diagram"):
                        z_cv = 22.5 + z_el * 1e-4
                    elif c_layer in ("bg", "halo", "highlight_halo", "card_fill"):
                        z_cv = 5.0 + z_el * 1e-4
                    else:
                        z_cv = (33.0 if (is_fl_c and op_c >= 0.95) else (5.0 if is_fl_c else 44.0)) + z_el * 1e-4

                    # Evaluate cubic segments: native ChemDraw 3*N node-triplet format (in, anchor, out) OR legacy 3*k+1 format
                    segs_cubic: List[Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float], Tuple[float, float]]] = []
                    if len(pts_cv) >= 6 and (len(pts_cv) % 3 == 0):
                        n_nodes = len(pts_cv) // 3
                        n_segs_t = n_nodes if is_closed_c else (n_nodes - 1)
                        for si in range(n_segs_t):
                            ni = (si + 1) % n_nodes
                            segs_cubic.append((pts_cv[3 * si + 1], pts_cv[3 * si + 2], pts_cv[3 * ni + 0], pts_cv[3 * ni + 1]))
                    elif len(pts_cv) >= 4 and ((len(pts_cv) - 1) % 3 == 0):
                        n_segs_s = (len(pts_cv) - 1) // 3
                        for si in range(n_segs_s):
                            segs_cubic.append((pts_cv[3 * si], pts_cv[3 * si + 1], pts_cv[3 * si + 2], pts_cv[3 * si + 3]))

                    if segs_cubic:
                        sampled: List[Tuple[float, float]] = []
                        for si, (p0, c1, c2, p3) in enumerate(segs_cubic):
                            is_linear_seg = (
                                math.hypot(c1[0] - p0[0], c1[1] - p0[1]) < 1e-3
                                and math.hypot(c2[0] - p3[0], c2[1] - p3[1]) < 1e-3
                            )
                            if is_linear_seg:
                                if si == 0:
                                    sampled.append(p0)
                                sampled.append(p3)
                            else:
                                steps_per_seg = 12 if is_closed_c else 24
                                k_start = 0 if si == 0 else 1
                                for k in range(k_start, steps_per_seg + 1):
                                    t = k / float(steps_per_seg)
                                    mt = 1.0 - t
                                    bx = (mt ** 3) * p0[0] + 3.0 * (mt ** 2) * t * c1[0] + 3.0 * mt * (t ** 2) * c2[0] + (t ** 3) * p3[0]
                                    by = (mt ** 3) * p0[1] + 3.0 * (mt ** 2) * t * c1[1] + 3.0 * mt * (t ** 2) * c2[1] + (t ** 3) * p3[1]
                                    sampled.append((bx, by))
                        if is_fl_c:
                            items.append(
                                VPolygon(
                                    points=tuple(sampled),
                                    fill=col_c,
                                    stroke=None,
                                    stroke_width=0.0,
                                    closed=True,
                                    z=z_cv,
                                    fill_opacity=op_c,
                                )
                            )
                        elif is_dashed_c:
                            raw_dp_c = (child.attrib.get("DashPattern") or "").strip()
                            dash_c: Tuple[float, ...] = (4.5, 3.0)
                            if raw_dp_c:
                                try:
                                    parsed_dp = tuple(max(0.4, float(x)) for x in raw_dp_c.replace(",", " ").split() if x.strip())
                                    if len(parsed_dp) >= 2:
                                        dash_c = parsed_dp
                                except Exception:
                                    pass
                            st_op_c = max(0.0, min(1.0, float(child.attrib.get("StrokeOpacity", "1.0"))))
                            ht_cv_d = str(child.attrib.get("ArrowheadHead", "") or "").strip()
                            tt_cv_d = str(child.attrib.get("ArrowheadTail", "") or "").strip()
                            has_cv_d_head = bool(ht_cv_d and ht_cv_d.lower() not in ("none", "unspecified")) or bool(tt_cv_d and tt_cv_d.lower() not in ("none", "unspecified"))
                            if has_cv_d_head and not is_closed_c and len(sampled) >= 2:
                                hs_cv_raw = float(child.attrib.get("HeadSize", "800") or "800")
                                hsc_cv = max(0.15, hs_cv_raw / 1000.0)
                                wsc_cv = max(0.20, float(child.attrib.get("HeadWidth", "300") or "300") / 300.0)
                                hcr_cv = max(0.20, min(1.05, float(child.attrib.get("HeadCenterSize", str(0.72 * hs_cv_raw))) / max(1.0, hs_cv_raw)))
                                items.append(
                                    VArc(
                                        points=tuple(sampled),
                                        stroke=col_c,
                                        width=lw_c,
                                        head_style="" if ht_cv_d.lower() in ("none", "unspecified") else ht_cv_d,
                                        head_size=7.5 * 0.88 * hsc_cv,
                                        head_width=2.65 * 0.88 * hsc_cv * wsc_cv,
                                        head_center_ratio=hcr_cv,
                                        dash=dash_c,
                                        z=max(z_cv, 45.0),
                                        stroke_opacity=st_op_c,
                                    )
                                )
                                continue
                            # True vector dashed stroke along every edge (works cleanly for both long polygon edges AND smooth curves!)
                            pts_edge = list(sampled)
                            if is_closed_c and len(pts_edge) >= 3 and math.hypot(pts_edge[0][0] - pts_edge[-1][0], pts_edge[0][1] - pts_edge[-1][1]) > 1e-3:
                                pts_edge.append(pts_edge[0])
                            for pi in range(len(pts_edge) - 1):
                                a_pt, b_pt = pts_edge[pi], pts_edge[pi + 1]
                                if math.hypot(b_pt[0] - a_pt[0], b_pt[1] - a_pt[1]) < 1e-5:
                                    continue
                                items.append(
                                    VLine(
                                        a_pt[0], a_pt[1], b_pt[0], b_pt[1],
                                        stroke=col_c, width=lw_c, dash=dash_c, cap="butt", z=z_cv,
                                        stroke_opacity=st_op_c,
                                    )
                                )
                        else:
                            ht_cv = str(child.attrib.get("ArrowheadHead", "") or "").strip()
                            tt_cv = str(child.attrib.get("ArrowheadTail", "") or "").strip()
                            has_cv_head = bool(ht_cv and ht_cv.lower() not in ("none", "unspecified")) or bool(tt_cv and tt_cv.lower() not in ("none", "unspecified"))
                            if has_cv_head and not is_closed_c and len(sampled) >= 2:
                                hs_cv_raw = float(child.attrib.get("HeadSize", "800") or "800")
                                hsc_cv = max(0.15, hs_cv_raw / 1000.0)
                                wsc_cv = max(0.20, float(child.attrib.get("HeadWidth", "300") or "300") / 300.0)
                                hcr_cv = max(0.20, min(1.05, float(child.attrib.get("HeadCenterSize", str(0.72 * hs_cv_raw))) / max(1.0, hs_cv_raw)))
                                st_op_cv = max(0.0, min(1.0, float(child.attrib.get("StrokeOpacity", "1.0"))))
                                items.append(
                                    VArc(
                                        points=tuple(sampled),
                                        stroke=col_c,
                                        width=lw_c,
                                        head_style="" if ht_cv.lower() in ("none", "unspecified") else ht_cv,
                                        head_size=7.5 * 0.88 * hsc_cv,
                                        head_width=2.65 * 0.88 * hsc_cv * wsc_cv,
                                        head_center_ratio=hcr_cv,
                                        dash=None,
                                        z=max(z_cv, 45.0),
                                        stroke_opacity=st_op_cv,
                                    )
                                )
                            else:
                                items.append(
                                    VPolygon(
                                        points=tuple(sampled),
                                        fill=None,
                                        stroke=col_c,
                                        stroke_width=lw_c,
                                        closed=is_closed_c,
                                        z=z_cv,
                                        fill_opacity=1.0,
                                    )
                                )
                    else:
                        items.append(
                            VPolygon(
                                points=pts_cv,
                                fill=col_c if is_fl_c else None,
                                stroke=None if is_fl_c else col_c,
                                stroke_width=0.0 if is_fl_c else lw_c,
                                closed=is_closed_c,
                                z=z_cv,
                                fill_opacity=op_c,
                            )
                        )

        elif child.tag == "orbital":
            cx, cy = _parse_xy_str(child.attrib.get("Center3D"))
            tx_o, ty_o = _parse_xy_str(child.attrib.get("MajorAxisEnd3D"))
            ot = child.attrib.get("OrbitalType", "").lower()
            lw_o = float(child.attrib.get("LineWidth", line_width))
            if ot in ("s", "sshaded", "sfilled"):
                rx_o = math.hypot(tx_o - cx, ty_o - cy)
                if "MinorAxisEnd3D" in child.attrib:
                    nx_o, ny_o = _parse_xy_str(child.attrib.get("MinorAxisEnd3D"))
                    ry_o = math.hypot(nx_o - cx, ny_o - cy) or rx_o
                else:
                    ry_o = rx_o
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
                items.append(_make_orbital_vitem(sx(cx), sy(cy), sx(tx_o), sy(ty_o), ot, col_c, lw_o, z=12.0))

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
            raw_dp_a = (child.attrib.get("DashPattern") or "").strip()
            if raw_dp_a:
                try:
                    dash_a = tuple(max(0.4, float(x)) for x in raw_dp_a.replace(",", " ").split() if x.strip())
                    if len(dash_a) < 2:
                        dash_a = (dash_a[0], dash_a[0]) if dash_a else None
                except Exception:
                    dash_a = (4.5, 3.2) if "dashed" in lt_a else None
            elif "dotted" in lt_a or "dot" in lt_a:
                dash_a = (1.2, 2.4)
            else:
                dash_a = (4.5, 3.2) if "dashed" in lt_a else None
            hs_raw = max(1.0, float(child.attrib.get("HeadSize", "1000")))
            hscale = max(0.15, hs_raw / 1000.0)
            wscale = max(0.20, float(child.attrib.get("HeadWidth", "300")) / 300.0)
            hc_default = 0.72 * hs_raw
            hc_ratio = max(0.20, min(1.05, float(child.attrib.get("HeadCenterSize", str(hc_default))) / hs_raw))
            st_op_a = max(0.0, min(1.0, float(child.attrib.get("StrokeOpacity", "1.0"))))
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
                is_fishhook_c = ht.lower() in ("halfleft", "halfright")
                items.append(
                    _build_varc_from_spec(
                        arr_spec,
                        sx,
                        sy,
                        stroke=col_c,
                        width=lw_a,
                        dash=dash_a,
                        head_style=ht,
                        head_size=7.5 * (0.96 if is_fishhook_c else 0.88) * hscale,
                        head_width=2.65 * (1.12 if is_fishhook_c else 0.88) * hscale * wscale,
                        z=50.0,
                        head_center_ratio=hc_ratio,
                        stroke_opacity=st_op_a,
                    )
                )
            else:
                raw_sp_c = float(child.attrib.get("ArrowShaftSpacing", "0") or "0")
                eff_sp_c = (min(12.0, (raw_sp_c / 100.0) * max(1.0, lw_a) * 1.6)) if raw_sp_c > 30.0 else raw_sp_c
                items.append(
                    VArrow(
                        sx(tail_pt[0]), sy(tail_pt[1]), sx(head_pt[0]), sy(head_pt[1]),
                        stroke=col_c, width=lw_a, head_style=ht, tail_style=tt, arrow_style=astyle,
                        head_size=7.5 * hscale, head_width=2.65 * hscale * wscale, head_center_ratio=hc_ratio,
                        dash=dash_a, shaft_spacing=eff_sp_c,
                        z=50.0, stroke_opacity=st_op_a,
                    )
                )
            if child.attrib.get("NoGo", "").strip().lower() == "cross":
                for sp1, sp2 in make_no_go_slashes(tail_pt, head_pt):
                    items.append(
                        VLine(sx(sp1[0]), sy(sp1[1]), sx(sp2[0]), sy(sp2[1]), stroke=col_c, width=max(1.8, lw_a), z=51.0, stroke_opacity=st_op_a)
                    )

        elif child.tag == "t":
            lines_t, just_t, tx, ty = _parse_t(child, fallback_col=int(child.attrib.get("color", "3")))
            if lines_t:
                rot_t = float(child.attrib.get("RotationAngle", "0.0") or "0.0")
                raw_lh = str(child.attrib.get("LineHeight", "") or "").strip().lower()
                lh_t = 1.24
                if raw_lh and raw_lh != "auto":
                    try:
                        lh_v = float(raw_lh)
                        if lh_v > 3.5:
                            ref_sz = max((r.size for ln in lines_t for r in ln), default=11.0)
                            lh_t = max(0.8, min(3.5, lh_v / max(4.0, ref_sz)))
                        elif lh_v >= 0.7:
                            lh_t = lh_v
                    except Exception:
                        lh_t = 1.24
                op_t = max(0.0, min(1.0, float(child.attrib.get("Opacity", "1.0") or "1.0")))
                bg_t = (child.attrib.get("BgColor") or "").strip() or None
                bgb_t = (child.attrib.get("BgBorder") or "").strip() or None
                items.append(
                    VText(
                        x=tx, y=ty, lines=lines_t, align=just_t,
                        line_height=lh_t, halo_fill=bg_t, halo_stroke=bgb_t,
                        rotation=rot_t, opacity=op_t, z=66.0 + z_el * 1e-4,
                    )
                )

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
                    raw_dp_b = (fc.attrib.get("DashPattern") or "").strip()
                    dp_b = None
                    if raw_dp_b:
                        try:
                            dp_b = tuple(max(0.4, float(x)) for x in raw_dp_b.replace(",", " ").split() if x.strip())
                            if len(dp_b) < 2:
                                dp_b = (dp_b[0], dp_b[0]) if dp_b else None
                        except Exception:
                            dp_b = None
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
                        "line_width": float(fc.attrib["LineWidth"]) if "LineWidth" in fc.attrib else None,
                        "bold_width": float(fc.attrib["BoldWidth"]) if "BoldWidth" in fc.attrib else None,
                        "bond_spacing": float(fc.attrib["BondSpacing"]) if "BondSpacing" in fc.attrib else None,
                        "hash_spacing": float(fc.attrib["HashSpacing"]) if "HashSpacing" in fc.attrib else None,
                        "dash_pattern": dp_b,
                        "stroke_opacity": float(fc.attrib["StrokeOpacity"]) if "StrokeOpacity" in fc.attrib else 1.0,
                        "end_color_idx": int(fc.attrib["EndColor"]) if "EndColor" in fc.attrib else None,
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
                        fallback_col=int(t_el_n.attrib.get("color", nd["color_idx"])),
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
                            # Normalize vertical midline ONLY when explicit <t p> omits ChemDraw baseline offset (raw_ty_n ~= ny_w),
                            # preserving intentional vertical offsets placed via free label nudging.
                            if abs(raw_ty_n - ny_w) < 0.08 * eff_sz_n:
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
                        lh_attr = t_el_n.attrib.get("LineHeight")
                        lh_val = 1.24
                        if lh_attr:
                            try:
                                lh_f = float(lh_attr)
                                if 0.5 <= lh_f <= 3.0:
                                    lh_val = lh_f
                                elif lh_f > 3.0 and eff_sz_n > 1.0:
                                    lh_val = max(0.75, min(2.5, lh_f / eff_sz_n))
                            except (TypeError, ValueError):
                                pass
                        vt_n = VText(x=ntx, y=nty, lines=lines_n, align=just_n, line_height=lh_val, halo_fill=None, z=36.0)
                        resolved_f_vtexts[nid] = vt_n
                        if len(lines_n) == 2 and just_n == "center":
                            # Stacked vertical atom label (H2 over C or C over H2): trim bonds tight around the heavy-atom glyph centered at vertex
                            hw_c = 0.38 * eff_sz_n
                            hh_c = 0.42 * eff_sz_n
                            gbox_f = (sx(nx_w) - hw_c, sy(ny_w) - hh_c, sx(nx_w) + hw_c, sy(ny_w) + hh_c)
                        else:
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
                end_col_hex = _resolve_color_hex(bd["end_color_idx"], ctable) if bd.get("end_color_idx") is not None else None
                _emit_bond_items(
                    items, tp1, tp2,
                    order=bd["order"], display=bd["display"],
                    color=_resolve_color_hex(bd["color_idx"], ctable),
                    line_width=float(bd["line_width"]) if bd.get("line_width") is not None else line_width,
                    bold_width=float(bd["bold_width"]) if bd.get("bold_width") is not None else bold_width,
                    bond_spacing=float(bd["bond_spacing"]) if bd.get("bond_spacing") is not None else bond_spacing,
                    hash_spacing=float(bd["hash_spacing"]) if bd.get("hash_spacing") is not None else hash_spacing,
                    double_side_hint=dbl_h, z_base=z_b,
                    wide_end_meets_bold=wide_end_bold_f,
                    bond_len=bond_len,
                    dash_pattern=bd.get("dash_pattern"),
                    stroke_opacity=float(bd.get("stroke_opacity", 1.0)),
                    start_labeled=(bd["b"] in labeled_f),
                    end_labeled=(bd["e"] in labeled_f),
                    start_deg=len(adj_f.get(bd["b"], ())),
                    end_deg=len(adj_f.get(bd["e"], ())),
                    end_color=end_col_hex,
                )

            all_page_label_boxes.extend(label_boxes_f.values())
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
        rem_left = s_p - half_gap
        rem_right = (ulen - s_p) - half_gap
        min_visible_stub = max(2.4, 1.5 * line_width)
        # Avoid leaving an isolated 1px dot sliver between a crossing halo and a trimmed atom label
        h1 = min(half_gap, max(0.0, s_p - 0.8))
        h2 = min(half_gap, max(0.0, (ulen - s_p) - 0.8))
        if 0.0 < rem_left < min_visible_stub:
            h1 = max(0.5 * w_over + 0.9, s_p - min_visible_stub) if s_p > (0.5 * w_over + min_visible_stub + 0.9) else s_p + 0.65 * w_under + 0.5
        if 0.0 < rem_right < min_visible_stub:
            h2 = max(0.5 * w_over + 0.9, (ulen - s_p) - min_visible_stub) if (ulen - s_p) > (0.5 * w_over + min_visible_stub + 0.9) else (ulen - s_p) + 0.65 * w_under + 0.5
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

    _polish_cramped_curved_arrows(items, all_page_label_boxes, start_idx=page_item_start, bond_len=bond_len)
    doc_w, doc_h = _ensure_items_within_viewbox(
        items,
        doc_w,
        doc_h,
        start_idx=page_item_start,
        y_offset=y_offset,
        pad=max(6.0, min(pad, 10.0)),
        default_label_size=label_size,
    )
    return doc_w, doc_h
