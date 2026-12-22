"""ChemSmith Pro v0.8.8 Core 4: Electrochemistry CV/GCD Vector Curves & Thermodynamic Square Cycles.

Agent-First Design (zero manual plotting math, pure publication-grade vector geometry):
1. `add_cv_curve`: Publication-ready Cyclic Voltammetry (CV) redox duck curve with realistic
   asymmetric diffusion tailing, anodic peak (`E_pa`), cathodic peak (`E_pc` when reversible),
   dashed `E_1/2` reference line, scan direction arrowheads, and crisp axes.
2. `add_gcd_curve`: Publication-ready battery Galvanostatic Charge-Discharge (GCD) voltage-capacity
   plateau curve (red charge plateau + blue discharge plateau, voltage limits, optional Coulombic
   efficiency readout, and crisp axes/legend).
3. `add_thermo_cycle`: One-line Thermodynamic Square Scheme (PCET / Born–Haber / Hess cycle) placing
   4 corner species (formula text OR real SMILES structures), 4 aligned edge arrows (horizontal +
   vertical), clean `pKa`/`E°`/`ΔG` edge annotations, and optional diagonal `BDE`/`ΔG_net` vector.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .labware_and_tlc import _resolve_center
from .reaction_workflow import _unique_name
from .top_journal_primitives import filled_arrowhead_polygon, make_vector_text, register_canvas_item, style_metrics
from .workbench.canvas import Canvas, _VectorDrawingItem
from .workbench.mol import Mol, _DEFAULT_BL
from .workbench.rich import normalize_hex_color

__all__ = [
    "add_cv_curve",
    "add_gcd_curve",
    "add_thermo_cycle",
]


def _arrow_head_lines(
    ex: float,
    ey: float,
    ux: float,
    uy: float,
    *,
    color: str,
    line_width: float = 1.35,
    hl: float = 5.6,
    hw: float = 2.7,
) -> List[Dict[str, Any]]:
    px, py = -uy, ux
    return [
        {"x0": ex, "y0": ey, "x1": ex - ux * hl + px * hw, "y1": ey - uy * hl + py * hw, "color": color, "line_width": line_width},
        {"x0": ex, "y0": ey, "x1": ex - ux * hl - px * hw, "y1": ey - uy * hl - py * hw, "color": color, "line_width": line_width},
    ]


def _polyline_segments(
    pts: Sequence[Tuple[float, float]],
    *,
    color: str,
    line_width: float = 1.6,
    dashed: bool = False,
) -> List[Dict[str, Any]]:
    segs: List[Dict[str, Any]] = []
    for i in range(len(pts) - 1):
        d: Dict[str, Any] = {
            "x0": pts[i][0],
            "y0": pts[i][1],
            "x1": pts[i + 1][0],
            "y1": pts[i + 1][1],
            "color": color,
            "line_width": line_width,
        }
        if dashed:
            d["dashed"] = True
        segs.append(d)
    return segs


# ---------------------------------------------------------------------------
# 1. Pure-Vector Cyclic Voltammetry (CV) Duck Curve
# ---------------------------------------------------------------------------

def _cv_peak_profile(u: float, u_peak: float, sigma: float) -> float:
    """Smooth asymmetric Randles-Sevcik-like diffusion peak (sharp Gaussian rise + gentle 1/sqrt tail)."""
    dt = (u - u_peak) / max(1e-4, sigma)
    if dt <= 0.0:
        return math.exp(-0.5 * dt * dt)
    # Diffusion-limited decay tail after peak potential
    return 0.62 * math.exp(-0.28 * dt) + 0.38 / math.sqrt(1.0 + 0.85 * dt)


def add_cv_curve(
    wb: Canvas,
    *,
    e_ox: float = 0.45,
    e_red: float = 0.35,
    reversible: bool = True,
    scan_dir: str = "anodic",
    e_min: float = -0.2,
    e_max: float = 1.0,
    x_label: str = "*E* (V vs Fc⁺/Fc)",
    y_label: str = "Current (μA)",
    title: Optional[str] = None,
    color: str = "#1D4ED8",
    target: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    width_bl: float = 6.8,
    height_bl: float = 4.8,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Generate a publication-grade pure-vector Cyclic Voltammetry (CV) redox curve."""
    e_lo = float(min(e_min, e_max))
    e_hi = float(max(e_min, e_max))
    if e_hi - e_lo < 1e-3:
        e_hi = e_lo + 1.0

    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    w_pt = max(4.8, float(width_bl)) * bl
    h_pt = max(3.6, float(height_bl)) * bl
    cx, cy = _resolve_center(wb, target=target, at_bl=at_bl, side=side, w_pt=w_pt, h_pt=h_pt, bl=bl)
    x0, y0, x1, y1 = cx - 0.5 * w_pt, cy - 0.5 * h_pt, cx + 0.5 * w_pt, cy + 0.5 * h_pt

    col_hex = normalize_hex_color(color, default="#1D4ED8")
    axis_col = "#334155"
    lsz = max(5.6, min(sm["label_size"] * 0.74, bl * 0.42))

    def _seg_fg(d: Dict[str, Any]) -> Dict[str, Any]:
        d["layer"] = "foreground"
        return d

    # Plot frame margins (generous top header so title & y_label NEVER touch!)
    px0 = x0 + 0.45 * bl
    px1 = x1 - 0.28 * bl
    py0 = y0 + (1.32 * bl if title else 0.58 * bl)
    py1 = y1 - 0.92 * bl
    pw = max(20.0, px1 - px0)
    ph = max(20.0, py1 - py0)
    zero_y = py0 + 0.52 * ph

    def map_e(e_val: float) -> float:
        t = (e_val - e_lo) / (e_hi - e_lo)
        return px0 + max(0.0, min(1.0, t)) * pw

    def map_i(i_norm: float) -> float:
        # i_norm in [-1, 1]; +i goes upward (smaller screen Y), keeping clean top/bottom headroom
        return zero_y - i_norm * (0.34 * ph)

    # Clamp peak potentials safely inside plot range
    e_pa = max(e_lo + 0.14 * (e_hi - e_lo), min(e_hi - 0.14 * (e_hi - e_lo), float(e_ox)))
    e_pc = max(e_lo + 0.14 * (e_hi - e_lo), min(e_hi - 0.14 * (e_hi - e_lo), float(e_red)))
    e_half = 0.5 * (e_pa + e_pc)
    sigma = 0.085 * (e_hi - e_lo)

    # Forward anodic sweep (e_lo -> e_hi): capacitive charging + anodic oxidation peak
    n_pts = 44
    fwd_pts: List[Tuple[float, float]] = []
    for k in range(n_pts + 1):
        u = k / float(n_pts)
        ev = e_lo + u * (e_hi - e_lo)
        cap = 0.06 * (1.0 - math.exp(-10.0 * u))
        peak = 0.86 * _cv_peak_profile(ev, e_pa, sigma)
        i_val = cap + peak
        fwd_pts.append((map_e(ev), map_i(i_val)))

    # Reverse cathodic sweep (e_hi -> e_lo): turn around smoothly + cathodic peak (if reversible)
    end_i = (zero_y - fwd_pts[-1][1]) / (0.34 * ph)
    rev_pts: List[Tuple[float, float]] = []
    for k in range(n_pts + 1):
        u = k / float(n_pts)
        ev = e_hi - u * (e_hi - e_lo)
        base = end_i * math.exp(-8.5 * u) - 0.06 * (1.0 - math.exp(-8.5 * u))
        red_peak = -0.82 * _cv_peak_profile(-ev, -e_pc, sigma) if reversible else 0.0
        i_val = base + red_peak
        if u > 0.88:
            blend = (u - 0.88) / 0.12
            i_val = i_val * (1.0 - blend)
        rev_pts.append((map_e(ev), map_i(i_val)))

    rects: List[Dict[str, Any]] = [
        {"x0": px0, "y0": py0, "x1": px1, "y1": py1, "fill": "#FFFFFF", "stroke": axis_col, "line_width": lw * 0.95, "rx": 1.2, "layer": "bg"}
    ]
    lines: List[Dict[str, Any]] = [
        {"x0": px0, "y0": zero_y, "x1": px1, "y1": zero_y, "color": "#CBD5E1", "line_width": lw * 0.75, "dashed": True, "layer": "foreground"},
    ]
    polygons: List[Dict[str, Any]] = []
    texts: List[Any] = []

    lines.extend(_seg_fg(s) for s in _polyline_segments(fwd_pts, color=col_hex, line_width=max(1.0, lw * 1.45)))
    lines.extend(_seg_fg(s) for s in _polyline_segments(rev_pts, color=col_hex, line_width=max(1.0, lw * 1.45)))

    f_idx = max(2, int(0.18 * n_pts))
    fx0, fy0 = fwd_pts[f_idx - 1]
    fx1, fy1 = fwd_pts[f_idx]
    fl = max(1e-4, math.hypot(fx1 - fx0, fy1 - fy0))
    polygons.append(filled_arrowhead_polygon(fx1, fy1, (fx1 - fx0) / fl, (fy1 - fy0) / fl, color=col_hex, length=sm["arrow_hl"] * 0.8, half_width=sm["arrow_hw"] * 0.8))

    r_idx = max(2, int(0.22 * n_pts))
    rx0, ry0 = rev_pts[r_idx - 1]
    rx1, ry1 = rev_pts[r_idx]
    rl = max(1e-4, math.hypot(rx1 - rx0, ry1 - ry0))
    polygons.append(filled_arrowhead_polygon(rx1, ry1, (rx1 - rx0) / rl, (ry1 - ry0) / rl, color=col_hex, length=sm["arrow_hl"] * 0.8, half_width=sm["arrow_hw"] * 0.8))

    # Staggered, zero-overlap annotations following IUPAC Green Book (italic physical quantity E, roman subscripts & units)
    if reversible:
        xh = map_e(e_half)
        lines.append({"x0": xh, "y0": py0 + 4.0, "x1": xh, "y1": py1 - 4.0, "color": "#DC2626", "line_width": 1.0, "dashed": True, "layer": "foreground"})
        texts.append(make_vector_text(f"*E*_{{1/2}} = {e_half:.2f} V", px1 - 0.14 * bl, py0 + max(7.5, 0.50 * bl), size=lsz * 0.84, color="#DC2626", bold=True, just="right"))
        texts.append(make_vector_text(f"*E*_{{pc}} = {e_pc:.2f} V", px1 - 0.14 * bl, py1 - max(6.2, 0.40 * bl), size=lsz * 0.80, color="#475569", just="right"))

    texts.append(make_vector_text(f"*E*_{{pa}} = {e_pa:.2f} V", px0 + 0.14 * bl, py0 + max(7.5, 0.52 * bl), size=lsz * 0.84, color=col_hex, bold=True, just="left"))

    for tv in (e_lo, 0.5 * (e_lo + e_hi), e_hi):
        tx = map_e(tv)
        lines.append({"x0": tx, "y0": py1, "x1": tx, "y1": py1 + 3.5, "color": axis_col, "line_width": 1.0, "layer": "foreground"})
        texts.append(make_vector_text(f"{tv:.1f}", tx, py1 + max(8.5, 0.54 * bl), size=lsz * 0.82, color="#475569"))

    xl_fmt = str(x_label)
    if xl_fmt.startswith("E ") or xl_fmt.startswith("E("):
        xl_fmt = "*E*" + xl_fmt[1:]
    texts.append(make_vector_text(xl_fmt, 0.5 * (px0 + px1), py1 + max(16.5, 1.05 * bl), size=lsz * 0.92, color="#0F172A", bold=True))
    # Modern Nature/JACS style: place Y-axis unit cleanly above top-left corner so it never collides with left border!
    texts.append(make_vector_text(str(y_label), px0, py0 - max(6.5, 0.40 * bl), size=lsz * 0.80, color="#475569", bold=True, just="left"))
    if title:
        texts.append(make_vector_text(str(title), 0.5 * (px0 + px1), y0 + 0.22 * bl, size=lsz * 1.04, color="#0F172A", bold=True))

    cname = _unique_name(wb, str(name or "cv_curve"))
    vi = _VectorDrawingItem(
        name=cname,
        semantic_role="cv_curve",
        rects=rects,
        polygons=polygons,
        lines=lines,
        texts=texts,
    )
    register_canvas_item(wb, vi)

    return {
        "ok": True,
        "name": cname,
        "e_ox": round(e_pa, 4),
        "e_red": round(e_pc, 4) if reversible else None,
        "e_half": round(e_half, 4) if reversible else None,
        "delta_ep_mV": round(abs(e_pa - e_pc) * 1000.0, 1) if reversible else None,
        "reversible": bool(reversible),
        "scan_dir": str(scan_dir),
        "bbox": list(vi.bbox()),
    }


# ---------------------------------------------------------------------------
# 2. Pure-Vector Battery Galvanostatic Charge-Discharge (GCD) Plateau Curve
# ---------------------------------------------------------------------------

def add_gcd_curve(
    wb: Canvas,
    *,
    charge_plateau: float = 3.80,
    discharge_plateau: float = 3.60,
    capacity_max: float = 180.0,
    v_min: float = 2.5,
    v_max: float = 4.3,
    coulombic_eff: Optional[float] = 98.5,
    x_label: str = "Specific Capacity (mAh/g)",
    y_label: str = "Voltage (V vs Li/Li⁺)",
    title: Optional[str] = None,
    charge_color: str = "#DC2626",
    discharge_color: str = "#2563EB",
    target: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    width_bl: float = 6.8,
    height_bl: float = 4.8,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Generate a publication-grade battery Galvanostatic Charge-Discharge (GCD) plateau curve."""
    v_lo = float(min(v_min, v_max))
    v_hi = float(max(v_min, v_max))
    if v_hi - v_lo < 0.2:
        v_hi = v_lo + 1.5
    q_max = max(10.0, float(capacity_max))
    ce = max(50.0, min(100.0, float(coulombic_eff))) if coulombic_eff is not None else 98.0
    q_dis_max = q_max * (ce / 100.0)

    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    w_pt = max(4.8, float(width_bl)) * bl
    h_pt = max(3.6, float(height_bl)) * bl
    cx, cy = _resolve_center(wb, target=target, at_bl=at_bl, side=side, w_pt=w_pt, h_pt=h_pt, bl=bl)
    x0, y0, x1, y1 = cx - 0.5 * w_pt, cy - 0.5 * h_pt, cx + 0.5 * w_pt, cy + 0.5 * h_pt

    c_col = normalize_hex_color(charge_color, default="#DC2626")
    d_col = normalize_hex_color(discharge_color, default="#2563EB")
    axis_col = "#334155"
    lsz = max(5.6, min(sm["label_size"] * 0.74, bl * 0.42))

    px0 = x0 + 0.72 * bl
    px1 = x1 - 0.28 * bl
    py0 = y0 + (1.32 * bl if title else 0.58 * bl)
    py1 = y1 - 0.92 * bl
    pw = max(20.0, px1 - px0)
    ph = max(20.0, py1 - py0)

    def map_q(q: float) -> float:
        return px0 + max(0.0, min(1.0, q / (q_max * 1.06))) * pw

    def map_v(v: float) -> float:
        t = (v - v_lo) / (v_hi - v_lo)
        return py1 - max(0.0, min(1.0, t)) * ph

    vc_p = max(v_lo + 0.15 * (v_hi - v_lo), min(v_hi - 0.12 * (v_hi - v_lo), float(charge_plateau)))
    vd_p = max(v_lo + 0.12 * (v_hi - v_lo), min(v_hi - 0.15 * (v_hi - v_lo), float(discharge_plateau)))

    n_pts = 44
    chg_pts: List[Tuple[float, float]] = []
    dis_pts: List[Tuple[float, float]] = []
    for k in range(n_pts + 1):
        u = k / float(n_pts)
        vc = vc_p - (vc_p - v_lo) * math.exp(-16.0 * u) + 0.08 * (u - 0.5) * (v_hi - v_lo) + (v_hi - vc_p) * (u ** 9)
        vc = max(v_lo, min(v_hi, vc))
        chg_pts.append((map_q(u * q_max), map_v(vc)))

        vd = vd_p + (v_hi - vd_p) * math.exp(-16.0 * u) - 0.08 * (u - 0.5) * (v_hi - v_lo) - (vd_p - v_lo) * (u ** 9)
        vd = max(v_lo, min(v_hi, vd))
        dis_pts.append((map_q(u * q_dis_max), map_v(vd)))

    rects: List[Dict[str, Any]] = [
        {"x0": px0, "y0": py0, "x1": px1, "y1": py1, "fill": "#FFFFFF", "stroke": axis_col, "line_width": lw * 0.95, "rx": 1.2, "layer": "bg"}
    ]
    lines: List[Dict[str, Any]] = []
    texts: List[Any] = []

    lines.append({"x0": px0 + 0.15 * pw, "y0": map_v(vc_p), "x1": px0 + 0.82 * pw, "y1": map_v(vc_p), "color": c_col, "line_width": lw * 0.75, "dashed": True, "layer": "foreground"})
    lines.append({"x0": px0 + 0.15 * pw, "y0": map_v(vd_p), "x1": px0 + 0.82 * pw, "y1": map_v(vd_p), "color": d_col, "line_width": lw * 0.75, "dashed": True, "layer": "foreground"})

    for s in _polyline_segments(chg_pts, color=c_col, line_width=max(1.0, lw * 1.45)):
        s["layer"] = "foreground"
        lines.append(s)
    for s in _polyline_segments(dis_pts, color=d_col, line_width=max(1.0, lw * 1.45)):
        s["layer"] = "foreground"
        lines.append(s)

    # Place Charge label cleanly above the red plateau and Discharge label well below the blue plateau (zero curve clash!)
    texts.append(make_vector_text(f"Charge {vc_p:.2f} V", px0 + 0.46 * pw, max(py0 + 0.34 * bl, map_v(vc_p) - 0.50 * bl), size=lsz * 0.84, color=c_col, bold=True))
    texts.append(make_vector_text(f"Discharge {vd_p:.2f} V", px0 + 0.46 * pw, min(py1 - 0.56 * bl, map_v(vd_p) + 0.62 * bl), size=lsz * 0.84, color=d_col, bold=True))
    if coulombic_eff is not None:
        # Place CE badge cleanly above top-right plot border (mirroring Voltage Y-label on top-left — NEVER pierced by discharge curve!)
        texts.append(make_vector_text(f"CE = {ce:.1f}%", px1, py0 - max(6.5, 0.40 * bl), size=lsz * 0.80, color="#334155", bold=True, just="right"))

    for qv in (0.0, 0.5 * q_max, q_max):
        qx = map_q(qv)
        lines.append({"x0": qx, "y0": py1, "x1": qx, "y1": py1 + 3.5, "color": axis_col, "line_width": 1.0, "layer": "foreground"})
        texts.append(make_vector_text(f"{int(round(qv))}", qx, py1 + max(8.5, 0.54 * bl), size=lsz * 0.82, color="#475569"))

    for vv in (v_lo, 0.5 * (v_lo + v_hi), v_hi):
        vy = map_v(vv)
        lines.append({"x0": px0 - 3.5, "y0": vy, "x1": px0, "y1": vy, "color": axis_col, "line_width": 1.0, "layer": "foreground"})
        v_str = f"{vv:.2f}".rstrip("0").rstrip(".")
        if "." not in v_str:
            v_str += ".0"
        texts.append(make_vector_text(v_str, px0 - 0.18 * bl, vy + 0.25 * lsz, size=lsz * 0.80, color="#475569", just="right"))

    texts.append(make_vector_text(str(x_label), 0.5 * (px0 + px1), py1 + max(16.5, 1.05 * bl), size=lsz * 0.92, color="#0F172A", bold=True))
    texts.append(make_vector_text(str(y_label), px0, py0 - max(6.5, 0.40 * bl), size=lsz * 0.80, color="#475569", bold=True, just="left"))
    if title:
        texts.append(make_vector_text(str(title), 0.5 * (px0 + px1), y0 + 0.22 * bl, size=lsz * 1.04, color="#0F172A", bold=True, auto_chem=True))

    gname = _unique_name(wb, str(name or "gcd_curve"))
    vi = _VectorDrawingItem(
        name=gname,
        semantic_role="gcd_curve",
        rects=rects,
        lines=lines,
        texts=texts,
    )
    register_canvas_item(wb, vi)

    return {
        "ok": True,
        "name": gname,
        "charge_plateau_V": round(vc_p, 3),
        "discharge_plateau_V": round(vd_p, 3),
        "overpotential_mV": round(abs(vc_p - vd_p) * 1000.0, 1),
        "capacity_max_mAh_g": round(q_max, 2),
        "coulombic_eff_pct": round(ce, 2) if coulombic_eff is not None else None,
        "bbox": list(vi.bbox()),
    }


# ---------------------------------------------------------------------------
# 3. Thermodynamic Square Cycle (PCET / Born–Haber / Hess Scheme)
# ---------------------------------------------------------------------------

def add_thermo_cycle(
    wb: Canvas,
    top_left: Union[str, Dict[str, Any]],
    top_right: Union[str, Dict[str, Any]],
    bottom_left: Union[str, Dict[str, Any]],
    bottom_right: Union[str, Dict[str, Any]],
    *,
    top_label: str = "",
    right_label: str = "",
    bottom_label: str = "",
    left_label: str = "",
    diag_label: Optional[str] = None,
    title: Optional[str] = None,
    at_bl: Sequence[float] = (0.0, 0.0),
    width_bl: float = 8.4,
    height_bl: float = 5.4,
    color: str = "#0F172A",
    accent_color: str = "#1D4ED8",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Build a crisp, aligned 4-corner Thermodynamic Square Cycle (PCET / Born–Haber / Hess scheme)."""
    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    w_pt = max(5.6, float(width_bl)) * bl
    h_pt = max(3.8, float(height_bl)) * bl
    cx, cy = float(at_bl[0]) * bl, float(at_bl[1]) * bl
    col_hex = normalize_hex_color(color, default="#0F172A")
    acc_hex = normalize_hex_color(accent_color, default="#1D4ED8")
    lsz = max(8.0, sm["label_size"])

    base = _unique_name(wb, str(name or "thermo_cycle"))
    corners = [
        ("tl", top_left, cx - 0.5 * w_pt, cy - 0.5 * h_pt),
        ("tr", top_right, cx + 0.5 * w_pt, cy - 0.5 * h_pt),
        ("bl", bottom_left, cx - 0.5 * w_pt, cy + 0.5 * h_pt),
        ("br", bottom_right, cx + 0.5 * w_pt, cy + 0.5 * h_pt),
    ]

    bboxes: Dict[str, Tuple[float, float, float, float]] = {}
    placed_corners: Dict[str, str] = {}

    for key, spec, kx, ky in corners:
        if isinstance(spec, dict):
            lbl = str(spec.get("label") or spec.get("text") or "").strip()
            smi = spec.get("smiles") or spec.get("structure")
            c_col = normalize_hex_color(spec.get("color", col_hex))
            cname = _unique_name(wb, str(spec.get("name") or f"{base}_{key}"))
        else:
            lbl = str(spec or "").strip()
            smi = None
            c_col = col_hex
            cname = _unique_name(wb, f"{base}_{key}")

        if smi:
            m = Mol.stamp(str(smi), bond_length=bl * 0.85, label_size=lsz * 0.92)
            h = wb.place(m, align_cx=kx, align_y=ky, name=cname)
            bb = tuple(float(v) for v in h.bbox)
            if lbl:
                lt = make_vector_text(lbl, kx, bb[3] + 0.32 * bl, size=lsz * 0.86, color=c_col, bold=True)
                lt.name = _unique_name(wb, f"{cname}_lbl")
                register_canvas_item(wb, lt)
                bb = (bb[0], bb[1], bb[2], bb[3] + 0.55 * bl)
        else:
            lbl_chem = (lbl or key.upper()).replace("•+", "•⁺").replace("•-", "•⁻")
            ti = make_vector_text(lbl_chem, kx, ky, size=lsz * 1.04, color=c_col, bold=True, auto_chem=True)
            ti.name = cname
            ti.semantic_role = "thermo_corner"
            register_canvas_item(wb, ti)
            bb = ti.bbox()

        bboxes[key] = bb
        placed_corners[key] = cname

    lines: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    texts: List[Any] = []
    pad = 0.42 * bl

    def _add_straight_arrow(ax0: float, ay0: float, ax1: float, ay1: float, *, col: str, dashed: bool = False) -> None:
        dx, dy = ax1 - ax0, ay1 - ay0
        L = max(1e-4, math.hypot(dx, dy))
        ux, uy = dx / L, dy / L
        hl_t = sm["arrow_hl"]
        hw_t = sm["arrow_hw"]
        seg: Dict[str, Any] = {"x0": ax0, "y0": ay0, "x1": ax1 - ux * (0.55 * hl_t), "y1": ay1 - uy * (0.55 * hl_t), "color": col, "line_width": lw * 1.05}
        if dashed:
            seg["dashed"] = True
        lines.append(seg)
        polygons.append(filled_arrowhead_polygon(ax1, ay1, ux, uy, color=col, length=hl_t, half_width=hw_t))

    tl, tr, bl_b, br = bboxes["tl"], bboxes["tr"], bboxes["bl"], bboxes["br"]
    top_y = cy - 0.5 * h_pt
    bot_y = cy + 0.5 * h_pt
    left_x = cx - 0.5 * w_pt
    right_x = cx + 0.5 * w_pt

    def _fmt_iupac_thermo(raw_lbl: str) -> str:
        """Apply IUPAC Green Book typography (true minus sign, italic E / K, subscripts for pKa1/E1)."""
        import re as _re
        s = str(raw_lbl or "").strip()
        if s.startswith("-"):
            s = "−" + s[1:]
        s = _re.sub(r"\bpKa(\d+)", r"p*K*_{a\1}", s)
        s = _re.sub(r"\bpKa\b", r"p*K*_{a}", s)
        s = _re.sub(r"(?<!\w)E(\d+)\b", r"*E*_{\1}", s)
        return s

    # Top edge (TL -> TR)
    t_ax0, t_ax1 = tl[2] + pad, tr[0] - pad
    if t_ax1 > t_ax0 + 8.0:
        _add_straight_arrow(t_ax0, top_y, t_ax1, top_y, col=col_hex)
        if top_label:
            texts.append(make_vector_text(_fmt_iupac_thermo(top_label), 0.5 * (t_ax0 + t_ax1), top_y - 0.44 * bl, size=lsz * 0.88, color=acc_hex, bold=False, auto_chem=True))

    # Bottom edge (BL -> BR)
    b_ax0, b_ax1 = bl_b[2] + pad, br[0] - pad
    if b_ax1 > b_ax0 + 8.0:
        _add_straight_arrow(b_ax0, bot_y, b_ax1, bot_y, col=col_hex)
        if bottom_label:
            texts.append(make_vector_text(_fmt_iupac_thermo(bottom_label), 0.5 * (b_ax0 + b_ax1), bot_y + 0.48 * bl, size=lsz * 0.88, color=acc_hex, bold=False, auto_chem=True))

    # Left edge (TL -> BL)
    l_ay0, l_ay1 = tl[3] + pad, bl_b[1] - pad
    if l_ay1 > l_ay0 + 8.0:
        _add_straight_arrow(left_x, l_ay0, left_x, l_ay1, col=col_hex)
        if left_label:
            texts.append(make_vector_text(_fmt_iupac_thermo(left_label), left_x - 0.36 * bl, 0.5 * (l_ay0 + l_ay1), size=lsz * 0.88, color=acc_hex, bold=False, just="right", auto_chem=True))

    # Right edge (TR -> BR)
    r_ay0, r_ay1 = tr[3] + pad, br[1] - pad
    if r_ay1 > r_ay0 + 8.0:
        _add_straight_arrow(right_x, r_ay0, right_x, r_ay1, col=col_hex)
        if right_label:
            texts.append(make_vector_text(_fmt_iupac_thermo(right_label), right_x + 0.36 * bl, 0.5 * (r_ay0 + r_ay1), size=lsz * 0.88, color=acc_hex, bold=False, just="left", auto_chem=True))

    # Optional diagonal BDE / PCET net vector (TL -> BR)
    if diag_label:
        dx0, dy0 = tl[2] + 0.25 * bl, tl[3] + 0.25 * bl
        dx1, dy1 = br[0] - 0.25 * bl, br[1] - 0.25 * bl
        if math.hypot(dx1 - dx0, dy1 - dy0) > 16.0:
            _add_straight_arrow(dx0, dy0, dx1, dy1, col="#DC2626", dashed=True)
            dln = math.hypot(dx1 - dx0, dy1 - dy0)
            # Upper-right normal perpendicular to TL->BR diagonal; Left-justify so text expands strictly away from dashed line!
            dnx, dny = (dy1 - dy0) / dln, -(dx1 - dx0) / dln
            texts.append(
                make_vector_text(
                    str(diag_label),
                    0.5 * (dx0 + dx1) + dnx * 0.42 * bl,
                    0.5 * (dy0 + dy1) + dny * 0.42 * bl,
                    size=lsz * 0.88,
                    color="#DC2626",
                    bold=True,
                    just="left",
                    auto_chem=True,
                )
            )

    if title:
        top_edge = min(tl[1], tr[1])
        texts.append(make_vector_text(str(title), cx, top_edge - 0.78 * bl, size=lsz * 1.10, color=col_hex, bold=True))

    arrows_name = _unique_name(wb, f"{base}_frame")
    vi = _VectorDrawingItem(
        name=arrows_name,
        semantic_role="thermo_cycle_frame",
        polygons=polygons,
        lines=lines,
        texts=texts,
    )
    register_canvas_item(wb, vi)

    return {
        "ok": True,
        "name": base,
        "frame_name": arrows_name,
        "corners": placed_corners,
        "has_diagonal": bool(diag_label),
    }
