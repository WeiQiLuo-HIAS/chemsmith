"""Composable pure-vector diagram builders for ChemSmith Workbench.

All builders emit plain geometry dictionaries (rects, ovals, polygons, curves,
lines, arrows, texts, mols) consumed by Canvas._VectorDrawingItem so every
primitive exports cleanly to strict CDXML, binary CDX, PNG, SVG, and .csmith.json.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .mol import Mol
from .rich import (
    measure_rich_spans,
    normalize_font_name,
    normalize_hex_color,
    parse_workbench_text,
)

# ---------------------------------------------------------------------------
# 1. Non-Covalent Interactions & ChemDraw-Safe Cubic-Bezier NOESY/HMBC Arcs
# ---------------------------------------------------------------------------


def _make_text_spec(
    content: str,
    x: float,
    y: float,
    *,
    just: str = "Center",
    size: float = 9.5,
    color: str = "#000000",
    bold: bool = False,
    italic: bool = False,
    font_family: Optional[str] = None,
    auto_chem: bool = True,
) -> Dict[str, Any]:
    return {
        "content": str(content),
        "x": float(x),
        "y": float(y),
        "just": str(just or "Center").capitalize(),
        "size": float(size),
        "color": normalize_hex_color(color),
        "bold": bool(bold),
        "italic": bool(italic),
        "font_family": normalize_font_name(font_family),
        "auto_chem": bool(auto_chem),
    }


def _quadratic_to_cubic(
    p0: Tuple[float, float],
    pc: Tuple[float, float],
    p2: Tuple[float, float],
) -> Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float], Tuple[float, float]]:
    """Exact degree elevation of quadratic Bezier (p0, pc, p2) to cubic (p0, c1, c2, p2)."""
    c1 = (p0[0] + (2.0 / 3.0) * (pc[0] - p0[0]), p0[1] + (2.0 / 3.0) * (pc[1] - p0[1]))
    c2 = (p2[0] + (2.0 / 3.0) * (pc[0] - p2[0]), p2[1] + (2.0 / 3.0) * (pc[1] - p2[1]))
    return (p0, c1, c2, p2)


def _eval_quad(
    p0: Tuple[float, float],
    pc: Tuple[float, float],
    p2: Tuple[float, float],
    t: float,
) -> Tuple[float, float]:
    mt = 1.0 - t
    return (
        mt * mt * p0[0] + 2.0 * mt * t * pc[0] + t * t * p2[0],
        mt * mt * p0[1] + 2.0 * mt * t * pc[1] + t * t * p2[1],
    )


def _eval_quad_tangent(
    p0: Tuple[float, float],
    pc: Tuple[float, float],
    p2: Tuple[float, float],
    t: float,
) -> Tuple[float, float]:
    tx = 2.0 * (1.0 - t) * (pc[0] - p0[0]) + 2.0 * t * (p2[0] - pc[0])
    ty = 2.0 * (1.0 - t) * (pc[1] - p0[1]) + 2.0 * t * (p2[1] - pc[1])
    ln = math.hypot(tx, ty) or 1.0
    return (tx / ln, ty / ln)


def _quad_arc_length(
    p0: Tuple[float, float],
    pc: Tuple[float, float],
    p2: Tuple[float, float],
    n_samples: int = 32,
) -> Tuple[float, List[Tuple[float, float]]]:
    """Compute arc length and cumulative (t, s) lookup table along a quadratic Bezier."""
    table: List[Tuple[float, float]] = [(0.0, 0.0)]
    prev = p0
    acc = 0.0
    for k in range(1, n_samples + 1):
        t = k / float(n_samples)
        cur = _eval_quad(p0, pc, p2, t)
        acc += math.hypot(cur[0] - prev[0], cur[1] - prev[1])
        table.append((t, acc))
        prev = cur
    return acc, table


def _param_at_arc_dist(table: Sequence[Tuple[float, float]], target_s: float) -> float:
    """Invert cumulative (t, s) table to find exact parameter t at arc length `target_s`."""
    if target_s <= 0.0:
        return 0.0
    if target_s >= table[-1][1]:
        return 1.0
    for i in range(len(table) - 1):
        t0, s0 = table[i]
        t1, s1 = table[i + 1]
        if s0 <= target_s <= s1 and s1 > s0:
            frac = (target_s - s0) / (s1 - s0)
            return t0 + frac * (t1 - t0)
    return 1.0


def _make_swallowtail_arrowhead(
    tip: Tuple[float, float],
    dir_xy: Tuple[float, float],
    head_len: float,
    half_w: float,
    notch_frac: float = 0.72,
) -> Tuple[List[Tuple[float, float]], Tuple[float, float]]:
    """Build a crisp ChemDraw-authentic 4-point solid swallowtail arrowhead polygon pointing along `dir_xy`."""
    dx, dy = float(dir_xy[0]), float(dir_xy[1])
    ln = math.hypot(dx, dy) or 1.0
    ux, uy = dx / ln, dy / ln
    nx, ny = -uy, ux
    tx, ty = float(tip[0]), float(tip[1])
    base_x, base_y = tx - ux * head_len, ty - uy * head_len
    wing_l = (base_x + nx * half_w, base_y + ny * half_w)
    wing_r = (base_x - nx * half_w, base_y - ny * half_w)
    notch = (tx - ux * (head_len * notch_frac), ty - uy * (head_len * notch_frac))
    return [tip, wing_l, notch, wing_r], notch


def build_noncovalent_spec(
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    *,
    kind: str = "hbond",
    color: Optional[str] = None,
    line_width: Optional[float] = None,
    bend: Optional[float] = None,
    dashed: Optional[bool] = None,
    double_headed: Optional[bool] = None,
    head_size: int = 620,
    trim: float = 4.0,
    label: Optional[str] = None,
    label_offset: float = 9.0,
    label_size: float = 9.0,
    label_color: Optional[str] = None,
    font_family: Optional[str] = None,
) -> Dict[str, Any]:
    """Build non-covalent / TS / steric clash / ChemDraw-safe 2D NOESY-HMBC arc geometry.

    For curved NOE/HMBC arrows, emits an exact cubic-elevated CDXML <curve> body trimmed flush
    into secant-aligned solid swallowtail arrowhead polygons (<curve CurveType="Closed Filled">).
    Zero straight-shaft overhang, zero ChemDraw 19/22 ArrowheadTail omission, and zero short-arc
    major-arc inversion down to 14 pt chords.
    """
    k = str(kind or "hbond").strip().lower().replace("-", "_")
    x1, y1 = float(p1[0]), float(p1[1])
    x2, y2 = float(p2[0]), float(p2[1])
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy)
    if L < 1e-4:
        raise ValueError("Canvas.noncovalent endpoints must be distinct.")
    ux, uy = dx / L, dy / L
    # Screen-left unit normal (points UP on a rightward chord)
    nx, ny = dy / L, -dx / L

    eff_trim = min(float(trim), 2.5, 0.16 * L) if L <= 22.0 else min(float(trim), 0.18 * L)
    q1 = (x1 + ux * eff_trim, y1 + uy * eff_trim)
    q2 = (x2 - ux * eff_trim, y2 - uy * eff_trim)

    lines: List[Dict[str, Any]] = []
    curves: List[Dict[str, Any]] = []
    arrows: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    texts: List[Dict[str, Any]] = []

    default_colors = {
        "hbond": "#2563EB",
        "halogen": "#0D9488",
        "chalcogen": "#0D9488",
        "noncovalent": "#2563EB",
        "ts": "#DC2626",
        "forming": "#DC2626",
        "breaking": "#DC2626",
        "steric": "#DC2626",
        "clash": "#DC2626",
        "repulsion": "#DC2626",
        "noe": "#2563EB",
        "noesy": "#2563EB",
        "roesy": "#7C3AED",
        "hmbc": "#DC2626",
        "cosy": "#16A34A",
    }
    col_hex = normalize_hex_color(color if color is not None else default_colors.get(k, "#2563EB"))
    default_noe_lw = 1.42 if L <= 22.0 else 1.32
    lw = float(line_width if line_width is not None else (default_noe_lw if k in ("noe", "noesy", "roesy", "hmbc", "cosy", "curved_double") else 1.35))

    label_anchor = (0.5 * (q1[0] + q2[0]) + nx * float(label_offset), 0.5 * (q1[1] + q2[1]) + ny * float(label_offset))

    if k in ("noe", "noesy", "roesy", "hmbc", "cosy", "curved_double"):
        is_dbl = bool(double_headed) if double_headed is not None else (k in ("noe", "noesy", "roesy", "curved_double"))
        is_dash = bool(dashed) if dashed is not None else (k in ("noe", "noesy", "roesy"))
        if bend is not None:
            bow = float(bend)
        elif L <= 22.0:
            # Tight 14-22 pt NOESY chords need a full ~88-92 deg bow so the shaft breathes cleanly between both tips
            bow = max(6.4, 0.44 * L)
        else:
            bow = max(9.0, min(30.0, 0.36 * L))
        mx, my = 0.5 * (q1[0] + q2[0]), 0.5 * (q1[1] + q2[1])
        # Control point at 2*bow so curve peak (at t=0.5) has exact sagitta = bow
        pc = (mx + 2.0 * bow * nx, my + 2.0 * bow * ny)

        arc_len, s_tbl = _quad_arc_length(q1, pc, q2, n_samples=36)
        h_scale = max(0.70, min(1.35, float(head_size) / 700.0))
        head_len = min(6.4 * h_scale, max(3.5, 0.195 * arc_len))
        half_w = 0.42 * head_len
        notch_frac = 0.78
        # Seat the shaft 0.35 pt inside the swallowtail notch (zero antialias seam, zero wing bleed)
        notch_dist = max(0.8, notch_frac * head_len - 0.35)

        t_a = _param_at_arc_dist(s_tbl, notch_dist) if is_dbl else 0.0
        t_b = _param_at_arc_dist(s_tbl, max(notch_dist + 1.0, arc_len - notch_dist))
        if t_b <= t_a + 0.06:
            t_a, t_b = (0.18, 0.82) if is_dbl else (0.0, 0.82)

        pa = _eval_quad(q1, pc, q2, t_a)
        pb = _eval_quad(q1, pc, q2, t_b)
        p_mid_sub = _eval_quad(q1, pc, q2, 0.5 * (t_a + t_b))
        pc_sub = (
            2.0 * p_mid_sub[0] - 0.5 * (pa[0] + pb[0]),
            2.0 * p_mid_sub[1] - 0.5 * (pa[1] + pb[1]),
        )
        c0, c1, c2, c3 = _quadratic_to_cubic(pa, pc_sub, pb)
        curves.append(
            {
                "points": [c0, c1, c2, c3],
                "color": col_hex,
                "line_width": lw,
                "dashed": is_dash,
            }
        )

        # Secant-aligned solid swallowtail arrowhead at q2 (points along curve secant p_hb -> q2: zero kink!)
        t_head_base = _param_at_arc_dist(s_tbl, max(0.0, arc_len - head_len))
        p_hb = _eval_quad(q1, pc, q2, t_head_base)
        dir_end = (q2[0] - p_hb[0], q2[1] - p_hb[1])
        poly_end, _ = _make_swallowtail_arrowhead(q2, dir_end, head_len, half_w, notch_frac=notch_frac)
        polygons.append(
            {
                "points": poly_end,
                "fill": col_hex,
                "fill_opacity": 1.0,
                "stroke": None,
                "line_width": 0.0,
                "closed": True,
                "layer": "arrow",
            }
        )
        if is_dbl:
            t_tail_base = _param_at_arc_dist(s_tbl, min(arc_len, head_len))
            p_tb = _eval_quad(q1, pc, q2, t_tail_base)
            dir_start = (q1[0] - p_tb[0], q1[1] - p_tb[1])
            poly_start, _ = _make_swallowtail_arrowhead(q1, dir_start, head_len, half_w, notch_frac=notch_frac)
            polygons.append(
                {
                    "points": poly_start,
                    "fill": col_hex,
                    "fill_opacity": 1.0,
                    "stroke": None,
                    "line_width": 0.0,
                    "closed": True,
                    "layer": "arrow",
                }
            )
        peak = _eval_quad(q1, pc, q2, 0.5)
        sgn_b = 1.0 if bow >= 0.0 else -1.0
        label_anchor = (peak[0] + sgn_b * nx * float(label_offset), peak[1] + sgn_b * ny * float(label_offset))

    elif k in ("steric", "clash", "repulsion"):
        # Classic red steric-repulsion zigzag lightning arc between colliding groups
        q_len = math.hypot(q2[0] - q1[0], q2[1] - q1[1])
        n_zig = max(5, min(11, int(round(q_len / 5.5)) | 1))
        amp = float(bend) if bend is not None else min(4.2, max(2.4, 0.14 * q_len))
        z_pts: List[Tuple[float, float]] = [q1]
        for zi in range(1, n_zig):
            f = zi / float(n_zig)
            sgn_z = 1.0 if (zi % 2 == 1) else -1.0
            z_pts.append((q1[0] + (q2[0] - q1[0]) * f + nx * sgn_z * amp, q1[1] + (q2[1] - q1[1]) * f + ny * sgn_z * amp))
        z_pts.append(q2)
        polygons.append(
            {
                "points": z_pts,
                "fill": None,
                "stroke": col_hex,
                "line_width": max(1.3, lw),
                "closed": False,
            }
        )
        label_anchor = (0.5 * (q1[0] + q2[0]) + nx * (amp + float(label_offset)), 0.5 * (q1[1] + q2[1]) + ny * (amp + float(label_offset)))

    else:
        # hbond / halogen / ts / forming / breaking: crisp dashed interaction line (optional gentle bend)
        if bend is not None and abs(float(bend)) > 1.5:
            bow = float(bend)
            mx, my = 0.5 * (q1[0] + q2[0]), 0.5 * (q1[1] + q2[1])
            pc = (mx + 2.0 * bow * nx, my + 2.0 * bow * ny)
            c0, c1, c2, c3 = _quadratic_to_cubic(q1, pc, q2)
            curves.append(
                {
                    "points": [c0, c1, c2, c3],
                    "color": col_hex,
                    "line_width": lw,
                    "dashed": True if dashed is None else bool(dashed),
                }
            )
            peak = _eval_quad(q1, pc, q2, 0.5)
            sgn_b = 1.0 if bow >= 0.0 else -1.0
            label_anchor = (peak[0] + sgn_b * nx * float(label_offset), peak[1] + sgn_b * ny * float(label_offset))
        else:
            lines.append(
                {
                    "x0": q1[0],
                    "y0": q1[1],
                    "x1": q2[0],
                    "y1": q2[1],
                    "color": col_hex,
                    "line_width": lw,
                    "dashed": True if dashed is None else bool(dashed),
                }
            )

    if label and str(label).strip():
        lcol = normalize_hex_color(label_color) if label_color else col_hex
        texts.append(
            _make_text_spec(
                str(label).strip(),
                label_anchor[0],
                label_anchor[1] + 0.34 * float(label_size),
                just="Center",
                size=float(label_size),
                color=lcol,
                bold=False,
                font_family=font_family,
            )
        )

    return {
        "rects": [],
        "ovals": [],
        "polygons": polygons,
        "curves": curves,
        "lines": lines,
        "arrows": arrows,
        "texts": texts,
        "mols": [],
    }


# ---------------------------------------------------------------------------
# 2. Pure-Vector Scientific Mini-Icon Library (15 Publication Icons)
# ---------------------------------------------------------------------------

SCIENTIFIC_ICONS: Tuple[str, ...] = (
    "led",
    "sun",
    "electrodes",
    "battery",
    "lightning",
    "flow_coil",
    "flask",
    "balloon",
    "flame",
    "ice",
    "plate_96",
    "resin_bead",
    "check",
    "cross",
    "prohibit",
    "photo_lamp",
    "screw_bulb",
    "screw_bulb_only",
    "wave_bundle",
)

_ICON_ALIASES: Dict[str, str] = {
    "blue_led": "led",
    "lamp": "photo_lamp",
    "photocatalysis": "photo_lamp",
    "light_bulb": "screw_bulb",
    "blue_bulb": "screw_bulb",
    "bulb_led": "screw_bulb",
    "bulb_waves": "screw_bulb",
    "bulb_only": "screw_bulb_only",
    "bulb_halo": "screw_bulb_only",
    "photo": "photo_lamp",
    "light_waves": "wave_bundle",
    "photon_waves": "wave_bundle",
    "wavy_rays": "wave_bundle",
    "hv": "sun",
    "light": "sun",
    "echem": "electrodes",
    "cell": "electrodes",
    "power": "battery",
    "bolt": "lightning",
    "spark": "lightning",
    "flow": "flow_coil",
    "microreactor": "flow_coil",
    "rbf": "flask",
    "round_bottom": "flask",
    "gas": "balloon",
    "h2": "balloon",
    "n2": "balloon",
    "heat": "flame",
    "fire": "flame",
    "cold": "ice",
    "snowflake": "ice",
    "htp": "plate_96",
    "hte": "plate_96",
    "wellplate": "plate_96",
    "resin": "resin_bead",
    "bead": "resin_bead",
    "ok": "check",
    "pass": "check",
    "tick": "check",
    "fail": "cross",
    "x": "cross",
    "no": "prohibit",
    "ban": "prohibit",
}


def build_icon_spec(
    name: str,
    *,
    cx: float = 0.0,
    cy: float = 0.0,
    size: float = 28.0,
    color: Optional[str] = None,
    accent: Optional[str] = None,
    label: Optional[str] = None,
    label_size: float = 9.0,
    label_color: Optional[str] = None,
    font_family: Optional[str] = None,
) -> Dict[str, Any]:
    """Build a crisp, pure-vector CDXML-exportable scientific mini-icon centered at (cx, cy)."""
    raw_k = str(name or "").strip().lower().replace("-", "_").replace(" ", "_")
    k = _ICON_ALIASES.get(raw_k, raw_k)
    if k not in SCIENTIFIC_ICONS:
        raise ValueError(f"Unknown icon {name!r}; supported icons: {', '.join(SCIENTIFIC_ICONS)}.")

    r = 0.5 * max(12.0, float(size))
    rects: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    curves: List[Dict[str, Any]] = []
    lines: List[Dict[str, Any]] = []
    arrows: List[Dict[str, Any]] = []
    texts: List[Dict[str, Any]] = []

    def pt(ux: float, uy: float) -> Tuple[float, float]:
        return (cx + ux * r, cy + uy * r)

    if k == "led":
        c_main = normalize_hex_color(color or "#2563EB")
        c_glow = normalize_hex_color(accent or "#60A5FA")
        ovals.append({"cx": cx, "cy": cy - 0.14 * r, "rx": 0.62 * r, "ry": 0.62 * r, "fill": c_glow, "fill_opacity": 0.24, "layer": "mid"})
        ovals.append({"cx": cx, "cy": cy - 0.14 * r, "rx": 0.42 * r, "ry": 0.44 * r, "fill": c_main, "fill_opacity": 0.88, "stroke": c_main, "line_width": 1.1, "layer": "mid"})
        rects.append({"x0": cx - 0.34 * r, "y0": cy + 0.18 * r, "x1": cx + 0.34 * r, "y1": cy + 0.42 * r, "fill": "#475569", "rounded": False, "layer": "foreground"})
        for lx in (-0.16, 0.16):
            lines.append({"x0": cx + lx * r, "y0": cy + 0.42 * r, "x1": cx + lx * r, "y1": cy + 0.88 * r, "color": "#475569", "line_width": 1.35, "layer": "foreground"})
        for ang_d in (-150, -115, -65, -30):
            rad_a = math.radians(ang_d)
            lines.append({
                "x0": cx + 0.60 * r * math.cos(rad_a),
                "y0": (cy - 0.14 * r) + 0.60 * r * math.sin(rad_a),
                "x1": cx + 0.92 * r * math.cos(rad_a),
                "y1": (cy - 0.14 * r) + 0.92 * r * math.sin(rad_a),
                "color": c_main,
                "line_width": 1.3,
                "layer": "foreground",
            })

    elif k == "sun":
        c_main = normalize_hex_color(color or "#F59E0B")
        c_fill = normalize_hex_color(accent or "#FDE68A")
        ovals.append({"cx": cx, "cy": cy, "rx": 0.42 * r, "ry": 0.42 * r, "fill": c_fill, "stroke": c_main, "line_width": 1.4, "layer": "mid"})
        for ki in range(8):
            ang_a = math.radians(ki * 45.0)
            lines.append({
                "x0": cx + 0.56 * r * math.cos(ang_a),
                "y0": cy + 0.56 * r * math.sin(ang_a),
                "x1": cx + 0.92 * r * math.cos(ang_a),
                "y1": cy + 0.92 * r * math.sin(ang_a),
                "color": c_main,
                "line_width": 1.45,
                "layer": "foreground",
            })

    elif k == "electrodes":
        c_main = normalize_hex_color(color or "#0F172A")
        c_acc = normalize_hex_color(accent or "#38BDF8")
        rects.append({"x0": cx - 0.68 * r, "y0": cy - 0.05 * r, "x1": cx + 0.68 * r, "y1": cy + 0.78 * r, "fill": c_acc, "fill_opacity": 0.25, "rounded": True, "corner_radius": 250, "layer": "mid"})
        polygons.append({"points": [pt(-0.70, -0.45), pt(-0.70, 0.80), pt(0.70, 0.80), pt(0.70, -0.45)], "fill": None, "stroke": c_main, "line_width": 1.4, "closed": False, "layer": "foreground"})
        rects.append({"x0": cx - 0.42 * r, "y0": cy - 0.74 * r, "x1": cx - 0.22 * r, "y1": cy + 0.52 * r, "fill": "#DC2626", "rounded": False, "layer": "foreground"})
        rects.append({"x0": cx + 0.22 * r, "y0": cy - 0.74 * r, "x1": cx + 0.42 * r, "y1": cy + 0.52 * r, "fill": "#2563EB", "rounded": False, "layer": "foreground"})
        texts.append(_make_text_spec("+", cx - 0.32 * r, cy - 0.82 * r, size=max(7.5, 0.48 * r), color="#DC2626", bold=True))
        texts.append(_make_text_spec("−", cx + 0.32 * r, cy - 0.82 * r, size=max(7.5, 0.48 * r), color="#2563EB", bold=True))

    elif k == "battery":
        c_main = normalize_hex_color(color or "#0F172A")
        c_acc = normalize_hex_color(accent or "#22C55E")
        rects.append({"x0": cx - 0.78 * r, "y0": cy - 0.44 * r, "x1": cx + 0.66 * r, "y1": cy + 0.44 * r, "fill": "#FFFFFF", "stroke": c_main, "line_width": 1.4, "rounded": True, "corner_radius": 220, "layer": "mid"})
        rects.append({"x0": cx + 0.66 * r, "y0": cy - 0.20 * r, "x1": cx + 0.84 * r, "y1": cy + 0.20 * r, "fill": c_main, "rounded": False, "layer": "foreground"})
        rects.append({"x0": cx - 0.64 * r, "y0": cy - 0.30 * r, "x1": cx + 0.24 * r, "y1": cy + 0.30 * r, "fill": c_acc, "fill_opacity": 0.82, "rounded": False, "layer": "foreground"})
        texts.append(_make_text_spec("+", cx + 0.45 * r, cy + 0.16 * r, size=max(7.5, 0.50 * r), color=c_main, bold=True))

    elif k == "lightning":
        c_main = normalize_hex_color(color or "#EAB308")
        c_stroke = normalize_hex_color(accent or "#B45309")
        polygons.append({
            "points": [pt(0.15, -0.92), pt(-0.46, 0.08), pt(-0.02, 0.08), pt(-0.22, 0.92), pt(0.50, -0.14), pt(0.06, -0.14)],
            "fill": c_main,
            "stroke": c_stroke,
            "line_width": 1.1,
            "closed": True,
            "layer": "foreground",
        })

    elif k == "flow_coil":
        c_main = normalize_hex_color(color or "#0284C7")
        pts_c = [
            pt(-0.92, -0.58), pt(0.55, -0.58), pt(0.55, -0.20),
            pt(-0.55, -0.20), pt(-0.55, 0.18), pt(0.55, 0.18),
            pt(0.55, 0.56), pt(0.92, 0.56),
        ]
        polygons.append({"points": pts_c, "fill": None, "stroke": c_main, "line_width": 1.8, "closed": False, "layer": "foreground"})
        arrows.append({"tail": pt(0.68, 0.56), "head": pt(1.02, 0.56), "color": c_main, "line_width": 1.6, "head_size": 580, "head_type": "Full"})

    elif k == "flask":
        c_main = normalize_hex_color(color or "#0F172A")
        c_liq = normalize_hex_color(accent or "#38BDF8")
        ovals.append({"cx": cx, "cy": cy + 0.24 * r, "rx": 0.58 * r, "ry": 0.56 * r, "fill": c_liq, "fill_opacity": 0.28, "stroke": c_main, "line_width": 1.4, "layer": "mid"})
        rects.append({"x0": cx - 0.18 * r, "y0": cy - 0.82 * r, "x1": cx + 0.18 * r, "y1": cy - 0.22 * r, "fill": "#FFFFFF", "stroke": c_main, "line_width": 1.35, "rounded": False, "layer": "foreground"})
        lines.append({"x0": cx - 0.28 * r, "y0": cy - 0.82 * r, "x1": cx + 0.28 * r, "y1": cy - 0.82 * r, "color": c_main, "line_width": 1.6, "layer": "foreground"})

    elif k == "balloon":
        c_main = normalize_hex_color(color or "#0EA5E9")
        ovals.append({"cx": cx, "cy": cy - 0.20 * r, "rx": 0.56 * r, "ry": 0.66 * r, "fill": c_main, "gradient_sphere": True, "stroke": "#0369A1", "line_width": 0.9, "layer": "mid"})
        lines.append({"x0": cx, "y0": cy + 0.46 * r, "x1": cx, "y1": cy + 0.96 * r, "color": "#475569", "line_width": 1.25, "layer": "foreground"})

    elif k == "flame":
        c_main = normalize_hex_color(color or "#EA580C")
        c_in = normalize_hex_color(accent or "#FACC15")
        polygons.append({
            "points": [pt(0.0, -0.92), pt(0.46, -0.18), pt(0.56, 0.34), pt(0.30, 0.80), pt(0.0, 0.90), pt(-0.34, 0.80), pt(-0.56, 0.34), pt(-0.44, -0.18)],
            "fill": c_main,
            "stroke": "#9A3412",
            "line_width": 1.0,
            "closed": True,
            "layer": "mid",
        })
        polygons.append({
            "points": [pt(0.0, -0.32), pt(0.24, 0.22), pt(0.18, 0.68), pt(0.0, 0.78), pt(-0.18, 0.68), pt(-0.24, 0.22)],
            "fill": c_in,
            "stroke": None,
            "line_width": 0.0,
            "closed": True,
            "layer": "foreground",
        })

    elif k == "ice":
        c_main = normalize_hex_color(color or "#0284C7")
        for ki in range(3):
            ang_a = math.radians(ki * 60.0)
            dx_i, dy_i = 0.86 * r * math.cos(ang_a), 0.86 * r * math.sin(ang_a)
            lines.append({"x0": cx - dx_i, "y0": cy - dy_i, "x1": cx + dx_i, "y1": cy + dy_i, "color": c_main, "line_width": 1.4, "layer": "foreground"})
            for sgn_i in (-1.0, 1.0):
                bx, by = cx + sgn_i * 0.56 * r * math.cos(ang_a), cy + sgn_i * 0.56 * r * math.sin(ang_a)
                for da_i in (-42.0, 42.0):
                    ra = ang_a + math.radians(da_i)
                    lines.append({"x0": bx, "y0": by, "x1": bx + sgn_i * 0.28 * r * math.cos(ra), "y1": by + sgn_i * 0.28 * r * math.sin(ra), "color": c_main, "line_width": 1.1, "layer": "foreground"})

    elif k == "plate_96":
        c_main = normalize_hex_color(color or "#334155")
        c_well = normalize_hex_color(accent or "#3B82F6")
        rects.append({"x0": cx - 0.92 * r, "y0": cy - 0.64 * r, "x1": cx + 0.92 * r, "y1": cy + 0.64 * r, "fill": "#F8FAFC", "stroke": c_main, "line_width": 1.3, "rounded": True, "corner_radius": 240, "layer": "mid"})
        for ri in range(4):
            for ci in range(6):
                wx = cx - 0.66 * r + ci * (1.32 * r / 5.0)
                wy = cy - 0.40 * r + ri * (0.80 * r / 3.0)
                wcol = c_well if (ri + ci) % 3 == 0 else "#CBD5E1"
                ovals.append({"cx": wx, "cy": wy, "rx": 0.08 * r, "ry": 0.08 * r, "fill": wcol, "layer": "foreground"})

    elif k == "resin_bead":
        c_main = normalize_hex_color(color or "#94A3B8")
        c_bdr = normalize_hex_color(accent or "#334155")
        ovals.append({"cx": cx, "cy": cy, "rx": 0.78 * r, "ry": 0.78 * r, "fill": c_main, "gradient_sphere": True, "stroke": c_bdr, "line_width": 1.15, "layer": "mid"})

    elif k == "check":
        c_main = normalize_hex_color(color or "#16A34A")
        ovals.append({"cx": cx, "cy": cy, "rx": 0.78 * r, "ry": 0.78 * r, "fill": "#DCFCE7", "stroke": c_main, "line_width": 1.4, "layer": "mid"})
        polygons.append({"points": [pt(-0.36, 0.04), pt(-0.08, 0.34), pt(0.42, -0.30)], "fill": None, "stroke": c_main, "line_width": 2.2, "closed": False, "layer": "foreground"})

    elif k == "cross":
        c_main = normalize_hex_color(color or "#DC2626")
        ovals.append({"cx": cx, "cy": cy, "rx": 0.78 * r, "ry": 0.78 * r, "fill": "#FEE2E2", "stroke": c_main, "line_width": 1.4, "layer": "mid"})
        lines.append({"x0": cx - 0.34 * r, "y0": cy - 0.34 * r, "x1": cx + 0.34 * r, "y1": cy + 0.34 * r, "color": c_main, "line_width": 2.1, "layer": "foreground"})
        lines.append({"x0": cx - 0.34 * r, "y0": cy + 0.34 * r, "x1": cx + 0.34 * r, "y1": cy - 0.34 * r, "color": c_main, "line_width": 2.1, "layer": "foreground"})

    elif k == "prohibit":
        c_main = normalize_hex_color(color or "#DC2626")
        ovals.append({"cx": cx, "cy": cy, "rx": 0.78 * r, "ry": 0.78 * r, "fill": "#FFFFFF", "stroke": c_main, "line_width": 2.0, "layer": "mid"})
        lines.append({"x0": cx - 0.54 * r, "y0": cy - 0.54 * r, "x1": cx + 0.54 * r, "y1": cy + 0.54 * r, "color": c_main, "line_width": 2.0, "layer": "foreground"})

    elif k == "photo_lamp":
        # Modern top-journal photocatalysis bulb: luminous frosted glass sphere + petite horizontal base +
        # fine sweeping orbital arc arrow + 5 delicate sinusoidal photon waves on the right.
        c_main = normalize_hex_color(color or "#4A6D91")
        c_bulb = normalize_hex_color(accent or "#AECAE2")
        bx_c = cx - 0.62 * r
        by_c = cy
        bulb_r = 0.54 * r
        arc_r = 0.88 * r
        # Soft luminous frosted glass globe
        ovals.append({
            "cx": bx_c,
            "cy": by_c,
            "rx": bulb_r,
            "ry": bulb_r,
            "fill": c_bulb,
            "gradient_sphere": True,
            "stroke": None,
            "line_width": 0.0,
            "layer": "mid",
        })
        # Petite horizontal socket cap tucked cleanly into left side of globe
        rects.append({
            "x0": bx_c - 0.58 * r,
            "y0": by_c - 0.11 * r,
            "x1": bx_c - 0.33 * r,
            "y1": by_c + 0.11 * r,
            "fill": c_main,
            "rounded": True,
            "corner_radius": 180,
            "layer": "foreground",
        })
        # Delicate circular sweeping halo arc (opening cleanly at upper-left 9:30-11:00) with sleek arrowhead at lower-left
        arc_pts: List[Tuple[float, float]] = []
        a_start_deg = -108.0
        a_end_deg = 152.0
        n_arc = 64
        for ai in range(n_arc + 1):
            ang = math.radians(a_start_deg + (a_end_deg - a_start_deg) * (ai / float(n_arc)))
            arc_pts.append((bx_c + arc_r * math.cos(ang), by_c + arc_r * math.sin(ang)))
        polygons.append({
            "points": arc_pts,
            "fill": None,
            "stroke": c_main,
            "line_width": max(0.95, 0.044 * r),
            "closed": False,
            "layer": "foreground",
        })
        end_rad = math.radians(a_end_deg)
        tip_x = bx_c + arc_r * math.cos(end_rad)
        tip_y = by_c + arc_r * math.sin(end_rad)
        tx, ty = -math.sin(end_rad), math.cos(end_rad)
        nx_a, ny_a = -ty, tx
        hl = max(3.4, 0.22 * r)
        hw = max(1.5, 0.095 * r)
        polygons.append({
            "points": [
                (tip_x + tx * 0.25 * hl, tip_y + ty * 0.25 * hl),
                (tip_x - tx * hl + nx_a * hw, tip_y - ty * hl + ny_a * hw),
                (tip_x - tx * 0.72 * hl, tip_y - ty * 0.72 * hl),
                (tip_x - tx * hl - nx_a * hw, tip_y - ty * hl - ny_a * hw),
            ],
            "fill": c_main,
            "stroke": None,
            "line_width": 0.0,
            "closed": True,
            "layer": "foreground",
        })
        # 5 delicate, smooth sinusoidal photon waves radiating to the right
        wx0 = bx_c + arc_r + 0.14 * r
        wx1 = wx0 + 1.66 * r
        n_wpts = 64
        w_amp = 0.058 * r
        w_cycles = 3.25
        for wy_frac in (-0.72, -0.36, 0.0, 0.36, 0.72):
            wy0 = by_c + wy_frac * r
            wpts: List[Tuple[float, float]] = []
            for wi in range(n_wpts + 1):
                t_w = wi / float(n_wpts)
                px_w = wx0 + (wx1 - wx0) * t_w
                py_w = wy0 + w_amp * math.sin(2.0 * math.pi * w_cycles * t_w)
                wpts.append((px_w, py_w))
            polygons.append({
                "points": wpts,
                "fill": None,
                "stroke": c_main,
                "line_width": max(0.75, 0.036 * r),
                "closed": False,
                "layer": "foreground",
            })

    elif k in ("screw_bulb", "screw_bulb_only"):
        # Classic journal horizontal blue screw-base lightbulb + thick 275 deg glowing halo ring
        # (+ optional compact 6 crisp blue waves when k == 'screw_bulb'; use 'screw_bulb_only' + add_wave_bundle for full wave freedom)
        c_main = normalize_hex_color(color or "#0281FF")
        c_body = normalize_hex_color(accent or "#58ADFF")
        c_base = "#0F4D8A"
        with_waves = (k == "screw_bulb")
        bx_c = (cx - 0.56 * r) if with_waves else (cx + 0.08 * r)
        by_c = cy
        # Screw-thread metallic socket on left (tapered contact tip + fine metallic ribs)
        polygons.append({
            "points": [
                (bx_c - 0.90 * r, by_c),
                (bx_c - 0.77 * r, by_c - 0.13 * r),
                (bx_c - 0.77 * r, by_c + 0.13 * r),
            ],
            "fill": c_main,
            "stroke": None,
            "line_width": 0.0,
            "closed": True,
            "layer": "foreground",
        })
        rects.append({
            "x0": bx_c - 0.78 * r,
            "y0": by_c - 0.21 * r,
            "x1": bx_c - 0.45 * r,
            "y1": by_c + 0.21 * r,
            "fill": c_base,
            "stroke": "#0A335C",
            "line_width": max(0.55, 0.024 * r),
            "rounded": True,
            "corner_radius": 110,
            "layer": "foreground",
        })
        for ti in range(4):
            tx_t = bx_c - (0.72 - ti * 0.075) * r
            lines.append({
                "x0": tx_t,
                "y0": by_c - 0.19 * r,
                "x1": tx_t + 0.025 * r,
                "y1": by_c + 0.19 * r,
                "color": "#7CC0FF",
                "line_width": max(0.65, 0.030 * r),
                "layer": "foreground",
            })
        # Seamless soft-filled blue glass neck + dome (no harsh dark border cutting across neck/dome join)
        polygons.append({
            "points": [
                (bx_c - 0.46 * r, by_c - 0.19 * r),
                (bx_c - 0.14 * r, by_c - 0.36 * r),
                (bx_c - 0.14 * r, by_c + 0.36 * r),
                (bx_c - 0.46 * r, by_c + 0.19 * r),
            ],
            "fill": c_body,
            "stroke": None,
            "line_width": 0.0,
            "closed": True,
            "layer": "mid",
        })
        ovals.append({
            "cx": bx_c + 0.04 * r,
            "cy": by_c,
            "rx": 0.43 * r,
            "ry": 0.43 * r,
            "fill": c_body,
            "stroke": "#7EC1FF",
            "line_width": max(0.6, 0.028 * r),
            "layer": "mid",
        })
        # Inner bold blue filament/refraction arc inside glass dome (classic journal icon look)
        hi_pts: List[Tuple[float, float]] = []
        for hi in range(22):
            ah = math.radians(-105.0 + 170.0 * (hi / 21.0))
            hi_pts.append((bx_c + 0.04 * r + 0.30 * r * math.cos(ah), by_c + 0.30 * r * math.sin(ah)))
        polygons.append({
            "points": hi_pts,
            "fill": None,
            "stroke": "#2992FF",
            "line_width": max(1.1, 0.068 * r),
            "closed": False,
            "layer": "foreground",
        })
        # Thick clean circular glowing halo arc around bulb (opening on left, hugging dome cleanly)
        arc_r = 0.68 * r
        arc_pts = [
            (bx_c + 0.02 * r + arc_r * math.cos(math.radians(-136.0 + 272.0 * (ai / 56.0))),
             by_c + arc_r * math.sin(math.radians(-136.0 + 272.0 * (ai / 56.0))))
            for ai in range(57)
        ]
        polygons.append({
            "points": arc_pts,
            "fill": None,
            "stroke": c_main,
            "line_width": max(1.8, 0.120 * r),
            "closed": False,
            "layer": "foreground",
        })
        if with_waves:
            # 6 compact crisp sinusoidal blue photon waves on the right (aspect w/h ~ 0.72)
            wx0 = bx_c + 0.02 * r + arc_r + 0.18 * r
            wx1 = wx0 + 0.96 * r
            n_wpts = 64
            w_amp = 0.044 * r
            w_cycles = 5.0
            for wy_frac in (-0.68, -0.408, -0.136, 0.136, 0.408, 0.68):
                wy0 = by_c + wy_frac * r
                wpts = [
                    (wx0 + (wx1 - wx0) * (wi / float(n_wpts)), wy0 + w_amp * math.sin(2.0 * math.pi * w_cycles * (wi / float(n_wpts))))
                    for wi in range(n_wpts + 1)
                ]
                polygons.append({
                    "points": wpts,
                    "fill": None,
                    "stroke": c_main,
                    "line_width": max(1.2, 0.070 * r),
                    "closed": False,
                    "layer": "foreground",
                })

    elif k == "wave_bundle":
        # Standalone bundle of 5 delicate sinusoidal photon / irradiation waves
        c_main = normalize_hex_color(color or "#4A6D91")
        wx0 = cx - 0.90 * r
        wx1 = cx + 0.90 * r
        n_wpts = 56
        w_amp = 0.056 * r
        w_cycles = 3.5
        for wy_frac in (-0.64, -0.32, 0.0, 0.32, 0.64):
            wy0 = cy + wy_frac * r
            wpts = [
                (wx0 + (wx1 - wx0) * (wi / float(n_wpts)), wy0 + w_amp * math.sin(2.0 * math.pi * w_cycles * (wi / float(n_wpts))))
                for wi in range(n_wpts + 1)
            ]
            polygons.append({
                "points": wpts,
                "fill": None,
                "stroke": c_main,
                "line_width": max(0.75, 0.036 * r),
                "closed": False,
                "layer": "foreground",
            })

    if label and str(label).strip():
        lcol = normalize_hex_color(label_color or color or "#0F172A")
        texts.append(
            _make_text_spec(
                str(label).strip(),
                cx,
                cy + r + 5.0 + 0.74 * float(label_size),
                just="Center",
                size=float(label_size),
                color=lcol,
                bold=False,
                font_family=font_family,
            )
        )

    return {
        "rects": rects,
        "ovals": ovals,
        "polygons": polygons,
        "curves": curves,
        "lines": lines,
        "arrows": arrows,
        "texts": texts,
        "mols": [],
    }


# ---------------------------------------------------------------------------
# 3. DFT Free-Energy Step Profile (Potential Energy Surface, PES)
# ---------------------------------------------------------------------------


def build_energy_profile_spec(
    paths: Sequence[Any],
    *,
    width: float = 420.0,
    height: float = 210.0,
    y_label: str = "Δ*G* (kcal/mol)",
    x_label: str = "Reaction Coordinate",
    title: Optional[str] = None,
    y_min: Optional[float] = None,
    y_max: Optional[float] = None,
    show_values: bool = True,
    value_fmt: str = "{:.1f}",
    show_zero_line: bool = True,
    step_width: Optional[float] = None,
    style: str = "step",
    callouts: Optional[Sequence[Dict[str, Any]]] = None,
    font_size: float = 9.5,
    font_family: Optional[str] = None,
) -> Dict[str, Any]:
    """Build a publication-grade DFT free-energy step diagram anchoring Mol structures directly on steps."""
    # Normalize paths: allow passing either a single list of state dicts OR a list of path dicts
    norm_paths: List[Dict[str, Any]] = []
    default_palette = ["#1D4ED8", "#DC2626", "#0F766E", "#7C3AED", "#D97706"]
    if paths and isinstance(paths[0], dict) and ("energy" in paths[0] or "E" in paths[0] or "y" in paths[0]):
        norm_paths.append({"name": "", "color": default_palette[0], "dashed": False, "states": list(paths)})
    else:
        for pi, p in enumerate(paths):
            if isinstance(p, dict):
                norm_paths.append(
                    {
                        "name": str(p.get("name") or p.get("label") or ""),
                        "color": normalize_hex_color(str(p.get("color") or default_palette[pi % len(default_palette)])),
                        "dashed": bool(p.get("dashed", False)),
                        "states": list(p.get("states") or p.get("steps") or []),
                    }
                )
            elif isinstance(p, (list, tuple)):
                norm_paths.append(
                    {
                        "name": "",
                        "color": default_palette[pi % len(default_palette)],
                        "dashed": False,
                        "states": list(p),
                    }
                )

    all_energies: List[float] = []
    all_xs: List[float] = []
    for p in norm_paths:
        for si, st in enumerate(p["states"]):
            e_val = float(st.get("energy", st.get("E", st.get("y", 0.0))))
            x_val = float(st.get("x", si))
            all_energies.append(e_val)
            all_xs.append(x_val)

    if not all_energies:
        raise ValueError("Canvas.energy_profile requires at least one state with an energy value.")

    emin = float(y_min) if y_min is not None else min(all_energies)
    emax = float(y_max) if y_max is not None else max(all_energies)
    if abs(emax - emin) < 1e-4:
        emin -= 5.0
        emax += 5.0
    erange = emax - emin
    # Generous headroom/footroom for step labels and values
    e_lo = emin - 0.16 * erange
    e_hi = emax + 0.18 * erange

    x_lo = min(all_xs)
    x_hi = max(all_xs)
    x_span = max(1.0, x_hi - x_lo)
    n_max_steps = max((len(p["states"]) for p in norm_paths), default=2)

    plot_x0 = 46.0
    plot_y0 = 26.0 if title else 10.0
    plot_x1 = plot_x0 + float(width)
    plot_y1 = plot_y0 + float(height)

    bar_w = float(step_width) if step_width is not None else max(22.0, min(42.0, (float(width) / max(2, n_max_steps)) * 0.44))
    inner_x0 = plot_x0 + 0.5 * bar_w + 14.0
    inner_x1 = plot_x1 - 0.5 * bar_w - 14.0

    def map_x(xv: float) -> float:
        if x_hi <= x_lo + 1e-6:
            return 0.5 * (inner_x0 + inner_x1)
        return inner_x0 + ((xv - x_lo) / x_span) * (inner_x1 - inner_x0)

    def map_y(ev: float) -> float:
        return plot_y1 - ((ev - e_lo) / max(1e-6, e_hi - e_lo)) * (plot_y1 - plot_y0)

    rects: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    curves: List[Dict[str, Any]] = []
    lines: List[Dict[str, Any]] = []
    arrows: List[Dict[str, Any]] = []
    texts: List[Dict[str, Any]] = []
    mols: List[Mol] = []

    if title and str(title).strip():
        texts.append(
            _make_text_spec(
                str(title).strip(),
                0.5 * (plot_x0 + plot_x1),
                plot_y0 - 20.0,
                just="Center",
                size=float(font_size) + 1.5,
                color="#0F172A",
                bold=True,
                font_family=font_family,
                auto_chem=False,
            )
        )

    is_smooth = str(style or "step").strip().lower() in ("smooth", "curve", "parabola", "bell")
    if is_smooth:
        # Clean minimalist journal energy arrow on upper-left (like Adv. Sci. / JACS smooth PES)
        ay_bot = plot_y0 + 0.45 * (plot_y1 - plot_y0)
        arrows.append({"tail": (plot_x0, ay_bot), "head": (plot_x0, plot_y0), "color": "#475569", "line_width": 0.95, "head_size": 520, "head_type": "Full"})
        if y_label:
            texts.append(
                _make_text_spec(
                    str(y_label),
                    plot_x0 + 8.0,
                    plot_y0 + 12.0,
                    just="Left",
                    size=float(font_size) - 0.8,
                    color="#334155",
                    bold=False,
                    font_family=font_family,
                    auto_chem=True,
                )
            )
    else:
        # Axes (L-frame with clean arrowheads)
        arrows.append({"tail": (plot_x0, plot_y1), "head": (plot_x0, plot_y0 - 6.0), "color": "#0F172A", "line_width": 1.35, "head_size": 650, "head_type": "Full"})
        arrows.append({"tail": (plot_x0, plot_y1), "head": (plot_x1 + 8.0, plot_y1), "color": "#0F172A", "line_width": 1.35, "head_size": 650, "head_type": "Full"})

        # Y ticks (4-5 clean ticks)
        tick_step = max(5.0, round(erange / 4.0 / 5.0) * 5.0) if erange >= 12.0 else max(1.0, round(erange / 4.0))
        t_start = math.ceil(e_lo / tick_step) * tick_step
        t_cur = t_start
        while t_cur <= e_hi + 1e-6:
            ty = map_y(t_cur)
            if plot_y0 + 4.0 <= ty <= plot_y1 - 2.0:
                lines.append({"x0": plot_x0 - 4.0, "y0": ty, "x1": plot_x0, "y1": ty, "color": "#0F172A", "line_width": 1.0})
                texts.append(
                    _make_text_spec(
                        f"{t_cur:g}",
                        plot_x0 - 7.0,
                        ty + 0.34 * (float(font_size) - 0.5),
                        just="Right",
                        size=float(font_size) - 0.5,
                        color="#334155",
                        font_family=font_family,
                        auto_chem=False,
                    )
                )
            t_cur += tick_step

        if show_zero_line and e_lo < 0.0 < e_hi:
            zy = map_y(0.0)
            lines.append({"x0": plot_x0 + 2.0, "y0": zy, "x1": plot_x1, "y1": zy, "color": "#CBD5E1", "line_width": 0.85, "dashed": True})

        if y_label:
            texts.append(
                _make_text_spec(
                    str(y_label),
                    plot_x0 + 6.0,
                    plot_y0 - 4.0,
                    just="Left",
                    size=float(font_size) - 0.5,
                    color="#0F172A",
                    bold=True,
                    font_family=font_family,
                    auto_chem=True,
                )
            )
        if x_label:
            texts.append(
                _make_text_spec(
                    str(x_label),
                    0.5 * (plot_x0 + plot_x1),
                    plot_y1 + 16.0,
                    just="Center",
                    size=float(font_size),
                    color="#0F172A",
                    bold=True,
                    font_family=font_family,
                    auto_chem=False,
                )
            )

    # Pre-group all states by x coordinate so competing paths auto-separate labels (higher above, lower below)
    x_buckets: Dict[float, List[Tuple[int, float]]] = {}
    for pi, p in enumerate(norm_paths):
        for si, st in enumerate(p["states"]):
            xv = round(float(st.get("x", si)), 3)
            ev = float(st.get("energy", st.get("E", 0.0)))
            x_buckets.setdefault(xv, []).append((pi, ev))

    state_coords: Dict[str, Tuple[float, float, float]] = {}  # label -> (cx, cy, energy)
    drawn_shared_xy: set[Tuple[float, float]] = set()

    for pi, p in enumerate(norm_paths):
        pcol = p["color"]
        pdash = p["dashed"]
        prev_right: Optional[Tuple[float, float]] = None
        prev_pt: Optional[Tuple[float, float]] = None
        for si, st in enumerate(p["states"]):
            e_val = float(st.get("energy", st.get("E", st.get("y", 0.0))))
            x_val = float(st.get("x", si))
            sx = map_x(x_val)
            sy = map_y(e_val)
            scol = normalize_hex_color(str(st["color"])) if st.get("color") else pcol
            if is_smooth:
                if prev_pt is not None:
                    # Smooth horizontal-tangent cubic Bezier bell/sigmoid connecting minima & transition states!
                    px0, py0 = prev_pt
                    dx_s = sx - px0
                    c1 = (px0 + 0.48 * dx_s, py0)
                    c2 = (sx - 0.48 * dx_s, sy)
                    curves.append(
                        {
                            "points": [(px0, py0), c1, c2, (sx, sy)],
                            "color": scol,
                            "line_width": 1.35,
                            "dashed": bool(pdash),
                        }
                    )
                ovals.append({"cx": sx, "cy": sy, "rx": 3.2, "ry": 3.2, "fill": scol, "stroke": "#FFFFFF", "line_width": 0.7, "layer": "foreground"})
                prev_pt = (sx, sy)
            else:
                lx0, lx1 = sx - 0.5 * bar_w, sx + 0.5 * bar_w
                lines.append({"x0": lx0, "y0": sy, "x1": lx1, "y1": sy, "color": scol, "line_width": 3.0})
                if prev_right is not None:
                    lines.append(
                        {
                            "x0": prev_right[0],
                            "y0": prev_right[1],
                            "x1": lx0,
                            "y1": sy,
                            "color": scol,
                            "line_width": 1.15,
                            "dashed": True if (pdash or st.get("dashed", True)) else False,
                            "layer": "mid",
                        }
                    )
                prev_right = (lx1, sy)

            st_lbl = str(st.get("label") or "").strip()
            if st_lbl:
                state_coords[st_lbl] = (sx, sy, e_val)

            xy_key = (round(x_val, 3), round(e_val, 2))
            if xy_key in drawn_shared_xy and not st_lbl:
                continue
            drawn_shared_xy.add(xy_key)

            # Determine collision-free text placement when multiple paths occupy the same x column
            peers = x_buckets.get(round(x_val, 3), [])
            distinct_es = sorted({round(ev_p, 2) for _, ev_p in peers})
            has_higher_peer = any(ev_p > e_val + 0.3 for _, ev_p in peers)
            has_lower_peer = any(ev_p < e_val - 0.3 for _, ev_p in peers)
            explicit_vp = st.get("val_pos")
            if explicit_vp:
                val_side = str(explicit_vp).strip().lower()
            elif has_higher_peer and not has_lower_peer:
                val_side = "below"
            else:
                val_side = "above"

            v_txt = str(st.get("energy_text") or value_fmt.format(e_val)) if show_values else ""
            compact_both = len(distinct_es) >= 2 and (has_higher_peer or has_lower_peer)
            if compact_both and st_lbl and v_txt:
                # Single crisp line on the open side with subtle white knockout so sloped dashed ties never strike text
                comb = f"{st_lbl} ({v_txt})"
                lbl_sz = float(font_size) - 0.8
                ty_c = (sy - 8.5) if val_side == "above" else (sy + 13.5)
                tw_c, th_c = measure_rich_spans(
                    parse_workbench_text(comb, default_bold=True, default_size=lbl_sz),
                    default_size=lbl_sz,
                )
                rects.append(
                    {
                        "x0": sx - 0.5 * tw_c - 2.5,
                        "y0": ty_c - 0.85 * th_c - 1.0,
                        "x1": sx + 0.5 * tw_c + 2.5,
                        "y1": ty_c + 0.25 * th_c + 1.0,
                        "fill": "#FFFFFF",
                        "fill_opacity": 0.92,
                        "stroke": None,
                        "line_width": 0.0,
                        "rounded": True,
                        "corner_radius": 180,
                        "layer": "foreground",
                    }
                )
                texts.append(
                    _make_text_spec(
                        comb,
                        sx,
                        ty_c,
                        just="Center",
                        size=lbl_sz,
                        color=scol,
                        bold=True,
                        font_family=font_family,
                        auto_chem=False,
                    )
                )
            else:
                if v_txt:
                    vy = (sy - 6.0) if val_side == "above" else (sy + 11.5)
                    texts.append(
                        _make_text_spec(
                            v_txt,
                            sx,
                            vy,
                            just="Center",
                            size=float(font_size) - 0.5,
                            color=scol,
                            bold=True,
                            font_family=font_family,
                            auto_chem=False,
                        )
                    )
                if st_lbl:
                    ly = (sy + 12.5) if val_side == "above" else (sy - 6.5)
                    texts.append(
                        _make_text_spec(
                            st_lbl,
                            sx,
                            ly,
                            just="Center",
                            size=float(font_size) - 0.5,
                            color="#0F172A",
                            bold=bool(st.get("is_ts", False)),
                            font_family=font_family,
                        )
                    )

            if isinstance(st.get("mol"), Mol):
                m_c: Mol = st["mol"].clone()
                mb = m_c.visual_bbox()
                mpos = str(st.get("mol_pos", "below" if has_higher_peer else "above")).strip().lower()
                mx_off = float(st.get("mol_dx", 0.0))
                my_gap = float(st.get("mol_gap", 20.0))
                if mpos == "below":
                    m_c._translate(sx + mx_off - 0.5 * (mb[0] + mb[2]), sy + my_gap - mb[1])
                else:
                    m_c._translate(sx + mx_off - 0.5 * (mb[0] + mb[2]), sy - my_gap - mb[3])
                mols.append(m_c)

    # Path legend (top-right inside plot when >=2 named paths)
    named_paths = [p for p in norm_paths if p["name"]]
    if named_paths:
        leg_x = plot_x1 - 8.0
        leg_y = plot_y0 + 10.0
        for li, lp in enumerate(named_paths):
            ly_i = leg_y + li * 14.0
            texts.append(
                _make_text_spec(
                    lp["name"],
                    leg_x,
                    ly_i + 0.32 * (float(font_size) - 0.5),
                    just="Right",
                    size=float(font_size) - 0.5,
                    color=lp["color"],
                    bold=True,
                    font_family=font_family,
                )
            )
            lw_t, _ = measure_rich_spans(parse_workbench_text(lp["name"], default_bold=True, default_size=float(font_size) - 0.5), default_size=float(font_size) - 0.5)
            lines.append({"x0": leg_x - lw_t - 20.0, "y0": ly_i, "x1": leg_x - lw_t - 5.0, "y1": ly_i, "color": lp["color"], "line_width": 2.4, "dashed": lp["dashed"]})

    # Optional vertical energy difference callouts (e.g. ΔG‡ / ΔΔG‡)
    for co in callouts or ():
        if not isinstance(co, dict):
            continue
        f_ref = co.get("from")
        t_ref = co.get("to")
        if f_ref in state_coords and t_ref in state_coords:
            fx, fy, fe = state_coords[str(f_ref)]
            tx, ty, te = state_coords[str(t_ref)]
            ax_c = float(co["x"]) if co.get("x") is not None else (0.5 * (fx + tx) + float(co.get("dx", 0.0)))
            c_col = normalize_hex_color(str(co.get("color", "#DC2626")))
            # Horizontal dashed extension guides from source/target levels to vertical arrow
            lines.append({"x0": min(fx, ax_c), "y0": fy, "x1": max(fx, ax_c), "y1": fy, "color": c_col, "line_width": 0.85, "dashed": True})
            lines.append({"x0": min(tx, ax_c), "y0": ty, "x1": max(tx, ax_c), "y1": ty, "color": c_col, "line_width": 0.85, "dashed": True})
            arrows.append({"tail": (ax_c, fy), "head": (ax_c, ty), "color": c_col, "line_width": 1.25, "head_size": 580, "head_type": "Full", "tail_type": "Full"})
            co_lbl = str(co.get("label") or f"ΔG‡ = {abs(te - fe):.1f}")
            texts.append(
                _make_text_spec(
                    co_lbl,
                    ax_c + 6.0,
                    0.5 * (fy + ty) + 0.34 * (float(font_size) - 0.5),
                    just="Left",
                    size=float(font_size) - 0.5,
                    color=c_col,
                    bold=True,
                    font_family=font_family,
                )
            )

    return {
        "rects": rects,
        "ovals": ovals,
        "polygons": polygons,
        "curves": curves,
        "lines": lines,
        "arrows": arrows,
        "texts": texts,
        "mols": mols,
    }


# ---------------------------------------------------------------------------
# 4. 1D Graduated / Gradient Scale Axis (Redox, BDE, pKa, RRV, Timeline)
# ---------------------------------------------------------------------------


def build_scale_axis_spec(
    entries: Sequence[Dict[str, Any]],
    *,
    orient: str = "h",
    length: float = 480.0,
    vmin: Optional[float] = None,
    vmax: Optional[float] = None,
    ticks: Optional[Sequence[float]] = None,
    unit: str = "",
    title: Optional[str] = None,
    gradient: Optional[Sequence[str]] = None,
    bar_thickness: float = 9.0,
    axis_color: str = "#1E293B",
    arrow_ends: str = "end",
    stem_len: float = 20.0,
    font_size: float = 9.5,
    font_family: Optional[str] = None,
) -> Dict[str, Any]:
    """Build a 1D graduated/gradient axis anchoring Mol structures & labels at exact numeric values.

    Unifies Redox Potential, BDE, pKa, Mayr N, Glycosyl RRV scales, and historical Timelines.
    """
    if not entries:
        raise ValueError("Canvas.scale_axis requires at least one entry dict with 'value'.")

    norm_entries: List[Dict[str, Any]] = []
    for ent_raw in entries:
        e_c = dict(ent_raw)
        if "value" not in e_c:
            e_c["value"] = e_c.get("pos", e_c.get("x", 0.0))
        norm_entries.append(e_c)
    entries = norm_entries
    vals = [float(e["value"]) for e in entries]
    lo = float(vmin) if vmin is not None else min(vals)
    hi = float(vmax) if vmax is not None else max(vals)
    if abs(hi - lo) < 1e-6:
        lo -= 1.0
        hi += 1.0
    if vmin is None:
        lo -= 0.08 * (hi - lo)
    if vmax is None:
        hi += 0.08 * (hi - lo)

    is_h = str(orient or "h").strip().lower().startswith("h")
    ax_col = normalize_hex_color(axis_color)

    rects: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    curves: List[Dict[str, Any]] = []
    lines: List[Dict[str, Any]] = []
    arrows: List[Dict[str, Any]] = []
    texts: List[Dict[str, Any]] = []
    mols: List[Mol] = []

    L = float(length)
    bt = float(bar_thickness)

    def map_pos(v: float) -> float:
        t = (v - lo) / max(1e-6, hi - lo)
        return t * L

    if is_h:
        if gradient and len(gradient) >= 2:
            rects.append(
                {
                    "x0": 0.0,
                    "y0": -0.5 * bt,
                    "x1": L,
                    "y1": 0.5 * bt,
                    "fill": normalize_hex_color(str(gradient[0])),
                    "fill_gradient": [normalize_hex_color(str(c)) for c in gradient],
                    "gradient_orient": "h",
                    "stroke": ax_col,
                    "line_width": 0.85,
                    "rounded": True,
                    "corner_radius": 350,
                    "layer": "mid",
                }
            )
        else:
            ae = str(arrow_ends or "end").strip().lower()
            if ae == "none":
                lines.append({"x0": 0.0, "y0": 0.0, "x1": L, "y1": 0.0, "color": ax_col, "line_width": 1.8})
            else:
                arrows.append(
                    {
                        "tail": (0.0, 0.0),
                        "head": (L, 0.0),
                        "color": ax_col,
                        "line_width": 1.8,
                        "head_size": 720,
                        "head_type": "Full",
                        "tail_type": "Full" if ae == "both" else "",
                    }
                )

        # Clean Heckbert 1-2-5 nice ticks (never ugly decimals like 9.84 / 45.65)
        if ticks is not None:
            tick_vals = [float(t) for t in ticks]
        else:
            raw_span = max(1e-6, hi - lo)
            raw_step = raw_span / 4.0
            mag = 10.0 ** math.floor(math.log10(raw_step))
            norm_s = raw_step / mag
            if norm_s <= 1.25:
                nice_step = 1.0 * mag
            elif norm_s <= 2.25:
                nice_step = 2.0 * mag
            elif norm_s <= 3.5:
                nice_step = 2.5 * mag
            elif norm_s <= 7.0:
                nice_step = 5.0 * mag
            else:
                nice_step = 10.0 * mag
            t0 = math.ceil((lo - 1e-9) / nice_step) * nice_step
            tick_vals = []
            tv_cur = t0
            while tv_cur <= hi + 1e-9 and len(tick_vals) < 12:
                tick_vals.append(round(tv_cur, 8))
                tv_cur += nice_step
            if len(tick_vals) < 2:
                tick_vals = [lo + k * (hi - lo) / 4.0 for k in range(5)]
        for tv in tick_vals:
            tx = map_pos(float(tv))
            if -1.0 <= tx <= L + 1.0:
                lines.append({"x0": tx, "y0": 0.5 * bt, "x1": tx, "y1": 0.5 * bt + 4.5, "color": ax_col, "line_width": 1.0})
                t_str = f"{tv:g}" if abs(tv - round(tv)) < 1e-4 else f"{tv:.2f}".rstrip("0").rstrip(".")
                texts.append(
                    _make_text_spec(
                        t_str,
                        tx,
                        0.5 * bt + 13.5,
                        just="Center",
                        size=float(font_size) - 1.0,
                        color="#475569",
                        font_family=font_family,
                        auto_chem=False,
                    )
                )

        if unit and str(unit).strip():
            texts.append(
                _make_text_spec(
                    str(unit).strip(),
                    L + 10.0,
                    0.34 * float(font_size),
                    just="Left",
                    size=float(font_size),
                    color=ax_col,
                    bold=True,
                    font_family=font_family,
                )
            )

        sorted_e = sorted(entries, key=lambda d: float(d["value"]))
        top_min_y = -0.5 * bt - float(stem_len) - 12.0
        for ei, ent in enumerate(sorted_e):
            v = float(ent["value"])
            px = map_pos(v)
            ecol = normalize_hex_color(str(ent.get("color", ax_col)))
            side_raw = str(ent.get("side", "auto") or "auto").strip().lower()
            is_above = (ei % 2 == 0) if side_raw == "auto" else (side_raw in ("above", "top", "up"))
            sgn = -1.0 if is_above else 1.0
            y_bar_edge = sgn * (0.5 * bt)
            eff_stem = float(ent.get("stem", stem_len)) + (20.0 if not is_above else 0.0)
            y_tip = y_bar_edge + sgn * eff_stem

            ovals.append({"cx": px, "cy": 0.0, "rx": 3.4, "ry": 3.4, "fill": ecol, "stroke": "#FFFFFF", "line_width": 0.9, "layer": "foreground"})
            lines.append({"x0": px, "y0": y_bar_edge, "x1": px, "y1": y_tip, "color": ecol, "line_width": 1.15, "dashed": bool(ent.get("dashed", False)), "layer": "foreground"})

            lbl = str(ent.get("label") or "").strip()
            sub = str(ent.get("sublabel") or "").strip()
            disp_txt = f"{lbl}\n{sub}" if (lbl and sub) else (lbl or sub)
            m_obj = ent.get("mol")
            if isinstance(m_obj, Mol):
                mc = m_obj.clone()
                mb = mc.visual_bbox()
                mw, mh = mb[2] - mb[0], mb[3] - mb[1]
                if is_above:
                    mc._translate(px - 0.5 * (mb[0] + mb[2]), y_tip - 5.0 - mb[3])
                    top_min_y = min(top_min_y, y_tip - 5.0 - mh)
                    if disp_txt:
                        n_ln = len(disp_txt.splitlines())
                        ty_lbl = y_tip - 5.0 - mh - 6.0 - (n_ln - 1) * float(font_size) * 1.2
                        texts.append(_make_text_spec(disp_txt, px, ty_lbl, just="Center", size=float(font_size) - 0.5, color=ecol, bold=True, font_family=font_family))
                        top_min_y = min(top_min_y, ty_lbl - float(font_size))
                else:
                    mc._translate(px - 0.5 * (mb[0] + mb[2]), y_tip + 5.0 - mb[1])
                    if disp_txt:
                        texts.append(_make_text_spec(disp_txt, px, y_tip + 5.0 + mh + 12.0, just="Center", size=float(font_size) - 0.5, color=ecol, bold=True, font_family=font_family))
                mols.append(mc)
            elif disp_txt:
                n_ln = len(disp_txt.splitlines())
                ty_t = (y_tip - 5.0 - (n_ln - 1) * float(font_size) * 1.25) if is_above else (y_tip + 11.5)
                if is_above:
                    top_min_y = min(top_min_y, ty_t - float(font_size))
                texts.append(_make_text_spec(disp_txt, px, ty_t, just="Center", size=float(font_size), color=ecol, bold=bool(ent.get("bold", True)), font_family=font_family))

        if title and str(title).strip():
            texts.append(
                _make_text_spec(
                    str(title).strip(),
                    0.5 * L,
                    top_min_y - 12.0,
                    just="Center",
                    size=float(font_size) + 1.5,
                    color="#0F172A",
                    bold=True,
                    font_family=font_family,
                    auto_chem=False,
                )
            )
    else:
        # Vertical scale axis (bottom=lo, top=hi)
        if gradient and len(gradient) >= 2:
            rects.append(
                {
                    "x0": -0.5 * bt,
                    "y0": 0.0,
                    "x1": 0.5 * bt,
                    "y1": L,
                    "fill": normalize_hex_color(str(gradient[0])),
                    "fill_gradient": [normalize_hex_color(str(c)) for c in gradient],
                    "gradient_orient": "v",
                    "stroke": ax_col,
                    "line_width": 0.85,
                    "rounded": True,
                    "corner_radius": 350,
                }
            )
        else:
            arrows.append({"tail": (0.0, L), "head": (0.0, 0.0), "color": ax_col, "line_width": 1.8, "head_size": 720, "head_type": "Full"})

        if unit and str(unit).strip():
            texts.append(_make_text_spec(str(unit).strip(), 0.0, -10.0, just="Center", size=float(font_size), color=ax_col, bold=True, font_family=font_family))

        sorted_e = sorted(entries, key=lambda d: float(d["value"]))
        for ei, ent in enumerate(sorted_e):
            v = float(ent["value"])
            py = L - map_pos(v)
            ecol = normalize_hex_color(str(ent.get("color", ax_col)))
            side_raw = str(ent.get("side", "auto") or "auto").strip().lower()
            is_right = (ei % 2 == 0) if side_raw == "auto" else (side_raw in ("right", "east"))
            sgn = 1.0 if is_right else -1.0
            x_edge = sgn * (0.5 * bt)
            x_tip = x_edge + sgn * float(ent.get("stem", stem_len))
            ovals.append({"cx": 0.0, "cy": py, "rx": 3.4, "ry": 3.4, "fill": ecol, "stroke": "#FFFFFF", "line_width": 0.9, "layer": "foreground"})
            lines.append({"x0": x_edge, "y0": py, "x1": x_tip, "y1": py, "color": ecol, "line_width": 1.15})
            lbl = str(ent.get("label") or "").strip()
            sub = str(ent.get("sublabel") or "").strip()
            disp_txt = f"{lbl} ({sub})" if (lbl and sub) else (lbl or sub)
            if isinstance(ent.get("mol"), Mol):
                mc = ent["mol"].clone()
                mb = mc.visual_bbox()
                if is_right:
                    mc._translate(x_tip + 6.0 - mb[0], py - 0.5 * (mb[1] + mb[3]))
                else:
                    mc._translate(x_tip - 6.0 - mb[2], py - 0.5 * (mb[1] + mb[3]))
                mols.append(mc)
            elif disp_txt:
                texts.append(_make_text_spec(disp_txt, x_tip + sgn * 5.0, py + 0.34 * float(font_size), just="Left" if is_right else "Right", size=float(font_size), color=ecol, bold=True, font_family=font_family))

    return {
        "rects": rects,
        "ovals": ovals,
        "polygons": polygons,
        "curves": curves,
        "lines": lines,
        "arrows": arrows,
        "texts": texts,
        "mols": mols,
    }


__all__ = [
    "SCIENTIFIC_ICONS",
    "build_noncovalent_spec",
    "build_icon_spec",
    "build_energy_profile_spec",
    "build_scale_axis_spec",
]
