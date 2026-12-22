"""ChemSmith Pro v0.8.7 Core 3: ChemDraw TLC Plate Tool & 12-Piece Vector Lab Glassware / Apparatus Suite.

Agent-First Design (zero pixel math, every glassware piece exposes translation-tracking magnetic anchors!):
1. `add_tlc_plate`: Publication-grade Thin-Layer Chromatography (TLC) plate generator.
   Specify lanes as simple dicts or lists of Rf values (0.0..1.0), e.g.:
   `[{"label": "SM", "spots": [0.72]}, {"label": "Co", "spots": [0.72, 0.34]}, {"label": "Rxn", "spots": [{"rf": 0.34, "color": "#2563EB", "tail": True}]}]`
   Automatically lays out origin line, solvent front, lane ticks, proportional elliptical/tailed spots,
   optional Rf readouts, and eluent caption.
2. `add_labware`: 12 pure-vector chemistry apparatus motifs (`rbf`, `three_neck_flask`, `condenser`,
   `sep_funnel`, `column`, `buchner`, `schlenk`, `autoclave`, `syringe`, `glovebox`, `hotplate`,
   `rotavap`), each exposing semantic magnetic anchors (`neck_top`, `bottom`, `surface_top`, `outlet`,
   `tip`, etc.) so Agents can snap `condenser:bottom` onto `rbf:neck_top` in one line!
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .reaction_workflow import _unique_name
from .snap_align import _item_bbox, _unwrap_item
from .top_journal_primitives import make_vector_text, register_canvas_item, style_metrics
from .workbench.canvas import Canvas, _VectorDrawingItem
from .workbench.mol import _DEFAULT_BL
from .workbench.rich import measure_rich_spans, normalize_hex_color, parse_workbench_text

__all__ = [
    "LABWARE_CATALOG",
    "LABWARE_KINDS",
    "add_tlc_plate",
    "add_labware",
]

LABWARE_CATALOG: Dict[str, Dict[str, Any]] = {
    "rbf": {"zh": "单口圆底烧瓶", "anchors": ["neck_top", "liquid", "bottom", "left", "right"]},
    "three_neck_flask": {"zh": "三口圆底烧瓶", "anchors": ["neck_center", "neck_left", "neck_right", "liquid", "bottom"]},
    "condenser": {"zh": "回流冷凝管", "anchors": ["top", "bottom", "water_in", "water_out"]},
    "sep_funnel": {"zh": "分液漏斗", "anchors": ["top", "upper_phase", "lower_phase", "stopcock", "outlet"]},
    "column": {"zh": "硅胶层析柱", "anchors": ["top", "silica", "band", "outlet"]},
    "buchner": {"zh": "布氏漏斗抽滤瓶", "anchors": ["funnel_top", "filter", "vacuum_port", "bottom"]},
    "schlenk": {"zh": "Schlenk 反应管/瓶", "anchors": ["top", "side_arm", "liquid", "bottom"]},
    "autoclave": {"zh": "高压反应釜", "anchors": ["gauge_top", "chamber", "bottom"]},
    "syringe": {"zh": "注射器", "anchors": ["plunger", "barrel", "needle_tip"]},
    "glovebox": {"zh": "惰性气体手套箱", "anchors": ["antechamber", "window", "top", "bottom"]},
    "hotplate": {"zh": "磁力搅拌加热台", "anchors": ["surface_top", "left", "right", "bottom"]},
    "rotavap": {"zh": "旋转蒸发仪简图", "anchors": ["evap_flask", "condenser_top", "receiving_flask"]},
}

LABWARE_KINDS: Tuple[str, ...] = tuple(LABWARE_CATALOG.keys())


def _resolve_center(
    wb: Canvas,
    *,
    target: Optional[str],
    at_bl: Optional[Sequence[float]],
    side: str,
    w_pt: float,
    h_pt: float,
    bl: float,
) -> Tuple[float, float]:
    if at_bl is not None and len(at_bl) >= 2:
        return (float(at_bl[0]) * bl, float(at_bl[1]) * bl)
    if target:
        it = _unwrap_item(wb.get(target))
        x0, y0, x1, y1 = _item_bbox(it)
        cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        pad = 1.15 * bl
        sd = str(side or "right").strip().lower()
        if sd == "left":
            return (x0 - pad - 0.5 * w_pt, cy)
        if sd == "top":
            return (cx, y0 - pad - 0.5 * h_pt)
        if sd == "bottom":
            return (cx, y1 + pad + 0.5 * h_pt)
        return (x1 + pad + 0.5 * w_pt, cy)
    return (0.0, 0.0)


# ---------------------------------------------------------------------------
# 1. ChemDraw TLC Plate Tool (`add_tlc_plate`)
# ---------------------------------------------------------------------------

def add_tlc_plate(
    wb: Canvas,
    lanes: Sequence[Union[Dict[str, Any], Sequence[float]]],
    *,
    title: Optional[str] = None,
    eluent: Optional[str] = None,
    show_rf: bool = True,
    target: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    width_bl: Optional[float] = None,
    height_bl: float = 4.4,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Generate a proportional ChemDraw-style TLC plate with baseline, solvent front, lanes, and exact Rf spots."""
    if not lanes:
        raise ValueError("add_tlc_plate requires at least one lane.")

    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    n_lanes = len(lanes)
    lsz = max(7.0, sm["label_size"] * 0.82)

    # Content-driven lane spacing: measure real lane labels so 'SM', 'Co', 'Prod' never collide
    parsed_lanes: List[Tuple[str, Sequence[Any]]] = []
    max_lbl_w = 0.0
    for idx, lane in enumerate(lanes):
        if isinstance(lane, dict):
            lbl = str(lane.get("label") or f"L{idx + 1}")
            spots = lane.get("spots") or []
        else:
            lbl = f"L{idx + 1}"
            spots = list(lane)
        parsed_lanes.append((lbl, spots))
        lw_t, _ = measure_rich_spans(parse_workbench_text(lbl, default_size=lsz, default_bold=True), default_size=lsz)
        max_lbl_w = max(max_lbl_w, lw_t)

    lane_pitch = max(1.15 * bl, max_lbl_w + 0.55 * bl)
    auto_w = max(3.2 * bl, lane_pitch * n_lanes + 0.85 * bl)
    w_pt = float(width_bl) * bl if width_bl is not None else auto_w
    h_pt = max(2.8, float(height_bl)) * bl
    cx, cy = _resolve_center(wb, target=target, at_bl=at_bl, side=side, w_pt=w_pt, h_pt=h_pt, bl=bl)
    x0, y0, x1, y1 = cx - 0.5 * w_pt, cy - 0.5 * h_pt, cx + 0.5 * w_pt, cy + 0.5 * h_pt

    front_y = y0 + 0.14 * h_pt
    origin_y = y1 - 0.16 * h_pt
    run_h = max(10.0, origin_y - front_y)

    rects: List[Dict[str, Any]] = [
        {"x0": x0, "y0": y0, "x1": x1, "y1": y1, "fill": "#FFFFFF", "stroke": "#334155", "line_width": lw * 1.15, "rx": 0.15 * bl}
    ]
    lines: List[Dict[str, Any]] = [
        # Solvent front (dashed) & origin baseline (solid thin)
        {"x0": x0 + 0.18 * bl, "y0": front_y, "x1": x1 - 0.18 * bl, "y1": front_y, "color": "#64748B", "line_width": lw * 0.85, "dashed": True},
        {"x0": x0 + 0.18 * bl, "y0": origin_y, "x1": x1 - 0.18 * bl, "y1": origin_y, "color": "#475569", "line_width": lw * 0.85},
    ]
    ovals: List[Dict[str, Any]] = []
    texts: List[Any] = []

    rf_recorded: List[float] = []
    for idx, (lbl, spots) in enumerate(parsed_lanes):
        lx = x0 + ((idx + 1.0) / float(n_lanes + 1.0)) * w_pt
        # Tiny origin tick mark
        lines.append({"x0": lx, "y0": origin_y - 0.12 * bl, "x1": lx, "y1": origin_y + 0.12 * bl, "color": "#475569", "line_width": lw * 0.85})
        texts.append(make_vector_text(lbl, lx, y1 + 0.44 * bl, size=lsz, color="#0F172A", bold=True))

        for sp in spots:
            if isinstance(sp, dict):
                rf = max(0.0, min(1.0, float(sp.get("rf", 0.5))))
                scol = normalize_hex_color(sp.get("color", "#1E293B"))
                sfill = normalize_hex_color(sp.get("fill", scol))
                scale_s = max(0.5, float(sp.get("size", 1.0)))
                tail = bool(sp.get("tail", sp.get("tailing", False)))
                hollow = bool(sp.get("hollow", False))
            else:
                rf = max(0.0, min(1.0, float(sp)))
                scol = "#1E293B"
                sfill = "#CBD5E1"
                scale_s = 1.0
                tail = False
                hollow = False

            rf_recorded.append(round(rf, 2))
            sy = origin_y - rf * run_h
            rx_s = 0.22 * bl * scale_s
            ry_s = (0.34 if tail else 0.16) * bl * scale_s
            ovals.append({
                "cx": lx,
                "cy": sy + (0.14 * bl * scale_s if tail else 0.0),
                "rx": rx_s,
                "ry": ry_s,
                "fill": "#FFFFFF" if hollow else sfill,
                "stroke": scol,
                "line_width": lw * 1.0,
            })

    if show_rf:
        # Show unique distinct Rf callouts cleanly on right edge of the TLC plate (IUPAC Green Book: italic R, subscript f)
        for rf_val in sorted(set(rf_recorded)):
            ry_p = origin_y - rf_val * run_h
            lines.append({"x0": x1, "y0": ry_p, "x1": x1 + 0.22 * bl, "y1": ry_p, "color": "#64748B", "line_width": lw * 0.8})
            texts.append(make_vector_text(f"*R*_{{f}} = {rf_val:.2f}", x1 + 0.34 * bl, ry_p, size=max(6.8, lsz * 0.92), color="#475569", just="Left"))

    if title and str(title).strip():
        texts.append(make_vector_text(str(title).strip(), cx, y0 - 0.42 * bl, size=lsz * 1.06, color="#0F172A", bold=True))
    if eluent and str(eluent).strip():
        texts.append(make_vector_text(str(eluent).strip(), cx, y1 + 1.02 * bl, size=max(6.8, lsz * 0.94), color="#475569"))

    item_name = _unique_name(wb, str(name or "tlc_plate"))
    item = _VectorDrawingItem(
        rects=rects,
        ovals=ovals,
        lines=lines,
        texts=texts,
        name=item_name,
        semantic_role="tlc_plate",
        meta={"tlc_plate": {"lanes": n_lanes, "rfs": sorted(set(rf_recorded)), "eluent": eluent}},
    )
    register_canvas_item(wb, item)
    return {
        "ok": True,
        "name": item_name,
        "lanes": n_lanes,
        "rfs": sorted(set(rf_recorded)),
        "eluent": eluent,
    }


# ---------------------------------------------------------------------------
# 2. 12-Piece Pure-Vector Lab Glassware & Apparatus Suite (`add_labware`)
# ---------------------------------------------------------------------------

def add_labware(
    wb: Canvas,
    kind: str,
    *,
    target: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    size_bl: float = 3.2,
    color: Optional[str] = None,
    liquid_color: Optional[str] = None,
    label: Optional[str] = None,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Insert a pure-vector chemistry glassware/apparatus piece with translation-tracking magnetic anchors."""
    k = str(kind or "rbf").strip().lower().replace("-", "_").replace(" ", "_")
    alias = {
        "flask": "rbf",
        "round_bottom_flask": "rbf",
        "3neck": "three_neck_flask",
        "reflux": "condenser",
        "separatory_funnel": "sep_funnel",
        "flash_column": "column",
        "chromatography": "column",
        "filter": "buchner",
        "filtration": "buchner",
        "stirrer": "hotplate",
        "rotary_evaporator": "rotavap",
    }
    k = alias.get(k, k)
    if k not in LABWARE_CATALOG:
        raise ValueError(f"Unknown labware kind '{kind}'. Available: {', '.join(LABWARE_KINDS)}")

    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    sz = max(1.2, float(size_bl))
    aspect = {
        "rbf": (0.85, 1.15),
        "three_neck_flask": (1.05, 1.15),
        "condenser": (0.48, 1.55),
        "sep_funnel": (0.68, 1.55),
        "column": (0.42, 1.75),
        "buchner": (0.88, 1.45),
        "schlenk": (0.72, 1.35),
        "autoclave": (0.85, 1.25),
        "syringe": (1.65, 0.42),
        "glovebox": (1.65, 0.95),
        "hotplate": (1.25, 0.52),
        "rotavap": (1.55, 1.15),
    }
    ax, ay = aspect.get(k, (1.0, 1.0))
    w_pt, h_pt = sz * ax * bl, sz * ay * bl
    cx, cy = _resolve_center(wb, target=target, at_bl=at_bl, side=side, w_pt=w_pt, h_pt=h_pt, bl=bl)
    x0, y0, x1, y1 = cx - 0.5 * w_pt, cy - 0.5 * h_pt, cx + 0.5 * w_pt, cy + 0.5 * h_pt

    stroke = normalize_hex_color(color or "#334155")
    liq = normalize_hex_color(liquid_color or "#BAE6FD")
    rects: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    lines: List[Dict[str, Any]] = []
    texts: List[Any] = []
    anchors_pt: Dict[str, Tuple[float, float]] = {}

    if k in ("rbf", "three_neck_flask"):
        sm_l = style_metrics(wb)
        lw_g = sm_l["lw"] * 1.35
        bulb_r = 0.44 * w_pt if k == "rbf" else 0.40 * w_pt
        bulb_cy = y1 - bulb_r
        hn = 0.12 * w_pt  # half neck width
        # True analytical single closed glass contour (neck + circular bulb arc — ZERO white masking rectangle!)
        alpha = math.asin(min(0.85, hn / max(1.0, bulb_r)))
        # Screen y-down: top of bulb is angle -pi/2; left neck junction is -pi/2 - alpha, right junction is -pi/2 + alpha
        # Sweep CCW in screen coords (increasing angle from -pi/2 - alpha -> down through +pi/2 -> right junction +3*pi/2 - (-alpha) = 3*pi/2 + alpha)
        ang_l = -math.pi * 0.5 - alpha
        ang_r = math.pi * 1.5 + alpha
        # Actually wait: at -pi/2 - alpha, cos = -sin(alpha) = -hn/R (LEFT), sin = -cos(alpha) (TOP).
        # Going DOWN the left side means angle DECREASES from -pi/2 - alpha to -3*pi/2 + alpha!
        # Let's verify: at -pi, cos=-1 (left), sin=0 (mid); at -3*pi/2 (+pi/2), cos=0, sin=+1 (BOTTOM); at -2*pi + (-pi/2+alpha), cos=+hn/R (RIGHT), sin=-cos(alpha) (TOP).
        n_arc = 44
        ang_start = -math.pi * 0.5 - alpha
        ang_end = -math.pi * 2.5 + alpha
        glass_pts: List[Tuple[float, float]] = [(cx - hn, y0)]
        for i_a in range(n_arc + 1):
            t_a = ang_start + (ang_end - ang_start) * (i_a / float(n_arc))
            glass_pts.append((cx + bulb_r * math.cos(t_a), bulb_cy + bulb_r * math.sin(t_a)))
        glass_pts.append((cx + hn, y0))
        polygons.append({
            "points": glass_pts,
            "closed": True,
            "fill": "#F8FAFC",
            "fill_opacity": 0.96,
            "stroke": stroke,
            "line_width": lw_g,
            "layer": "bg",
        })
        # True spherical-cap liquid polygon cleanly inset inside the lower bulb (survives arbitrary rotation/stretch!)
        r_liq = bulb_r * 0.90
        liq_ang = math.radians(12.0)  # liquid surface slightly below equator
        n_liq = 28
        la0 = math.pi - liq_ang   # left meniscus
        la1 = liq_ang             # right meniscus (going down through +pi/2)
        liq_pts = [(cx + r_liq * math.cos(la0 + (la1 - la0) * (i_l / float(n_liq))), bulb_cy + r_liq * math.sin(la0 + (la1 - la0) * (i_l / float(n_liq)))) for i_l in range(n_liq + 1)]
        polygons.append({
            "points": liq_pts,
            "closed": True,
            "fill": liq,
            "fill_opacity": 0.72,
            "stroke": None,
            "line_width": 0.0,
            "layer": "mid",
        })
        # Meniscus surface highlight line
        lines.append({
            "x0": liq_pts[0][0], "y0": liq_pts[0][1],
            "x1": liq_pts[-1][0], "y1": liq_pts[-1][1],
            "color": "#38BDF8", "line_width": lw_g * 0.65,
        })
        # Ground-glass joint lip rim at neck top
        lines.append({"x0": cx - 1.32 * hn, "y0": y0, "x1": cx + 1.32 * hn, "y1": y0, "color": stroke, "line_width": lw_g * 1.45})
        # Proportional pill-shaped PTFE stir bar polygon resting at bottom of bulb (zero hardcoded pixel offsets!)
        sb_hw = 0.24 * bulb_r
        sb_hh = 0.095 * bulb_r
        sb_cy = bulb_cy + 0.78 * bulb_r
        sb_pts: List[Tuple[float, float]] = []
        for i_s in range(9):
            a_s = math.radians(-90.0 + 180.0 * (i_s / 8.0))
            sb_pts.append((cx + sb_hw + sb_hh * math.cos(a_s), sb_cy + sb_hh * math.sin(a_s)))
        for i_s in range(9):
            a_s = math.radians(90.0 + 180.0 * (i_s / 8.0))
            sb_pts.append((cx - sb_hw + sb_hh * math.cos(a_s), sb_cy + sb_hh * math.sin(a_s)))
        polygons.append({
            "points": sb_pts,
            "closed": True,
            "fill": "#FFFFFF",
            "stroke": "#475569",
            "line_width": lw_g * 0.72,
            "layer": "foreground",
        })
        if k == "three_neck_flask":
            # Left & right angled side necks as clean closed glass tubes meeting bulb tangent
            for sgn, key_n in ((-1.0, "neck_left"), (1.0, "neck_right")):
                ang_sn = math.radians(-90.0 + sgn * 48.0)
                ux_n, uy_n = math.cos(ang_sn), math.sin(ang_sn)
                px_n, py_n = -uy_n, ux_n
                sn_hw = 0.72 * hn
                b_in = (cx + ux_n * bulb_r * 0.96, bulb_cy + uy_n * bulb_r * 0.96)
                t_out = (cx + ux_n * (bulb_r + 0.32 * h_pt), bulb_cy + uy_n * (bulb_r + 0.32 * h_pt))
                lines.append({"x0": b_in[0] + px_n * sn_hw, "y0": b_in[1] + py_n * sn_hw, "x1": t_out[0] + px_n * sn_hw, "y1": t_out[1] + py_n * sn_hw, "color": stroke, "line_width": lw_g})
                lines.append({"x0": b_in[0] - px_n * sn_hw, "y0": b_in[1] - py_n * sn_hw, "x1": t_out[0] - px_n * sn_hw, "y1": t_out[1] - py_n * sn_hw, "color": stroke, "line_width": lw_g})
                lines.append({"x0": t_out[0] - px_n * sn_hw * 1.25, "y0": t_out[1] - py_n * sn_hw * 1.25, "x1": t_out[0] + px_n * sn_hw * 1.25, "y1": t_out[1] + py_n * sn_hw * 1.25, "color": stroke, "line_width": lw_g * 1.35})
                anchors_pt[key_n] = t_out
            anchors_pt["neck_center"] = (cx, y0)
        else:
            anchors_pt["neck_top"] = (cx, y0)
        anchors_pt["liquid"] = (cx, bulb_cy + 0.20 * bulb_r)
        anchors_pt["bottom"] = (cx, y1)

    elif k == "condenser":
        jw = 0.64 * w_pt
        iw = 0.24 * w_pt
        rects.append({"x0": cx - 0.5 * jw, "y0": y0 + 0.12 * h_pt, "x1": cx + 0.5 * jw, "y1": y1 - 0.12 * h_pt, "fill": "#EFF6FF", "stroke": stroke, "line_width": 1.3, "rx": 4.0})
        rects.append({"x0": cx - 0.5 * iw, "y0": y0, "x1": cx + 0.5 * iw, "y1": y1, "fill": "#FFFFFF", "stroke": stroke, "line_width": 1.25})
        # Cooling water ports
        win_y, wout_y = y1 - 0.22 * h_pt, y0 + 0.22 * h_pt
        lines.append({"x0": cx + 0.5 * jw, "y0": win_y, "x1": x1, "y1": win_y, "color": "#0284C7", "line_width": 1.3})
        lines.append({"x0": cx - 0.5 * jw, "y0": wout_y, "x1": x0, "y1": wout_y, "color": "#0284C7", "line_width": 1.3})
        anchors_pt = {"top": (cx, y0), "bottom": (cx, y1), "water_in": (x1, win_y), "water_out": (x0, wout_y)}

    elif k == "sep_funnel":
        mid_y = y0 + 0.42 * h_pt
        stem_y = y1 - 0.22 * h_pt
        # Pear-shaped funnel body
        polygons.append({"points": [(cx - 0.16 * w_pt, y0 + 6.0), (cx + 0.16 * w_pt, y0 + 6.0), (x1 - 2.0, mid_y), (cx + 3.0, stem_y), (cx - 3.0, stem_y), (x0 + 2.0, mid_y)], "fill": "#F8FAFC", "stroke": stroke, "line_width": 1.35})
        # Lower organic/aqueous phase layer
        polygons.append({"points": [(x0 + 6.0, mid_y + 4.0), (x1 - 6.0, mid_y + 4.0), (cx + 3.0, stem_y), (cx - 3.0, stem_y)], "fill": liq, "stroke": "none", "line_width": 0.0})
        # Stopper & stopcock
        rects.append({"x0": cx - 0.18 * w_pt, "y0": y0, "x1": cx + 0.18 * w_pt, "y1": y0 + 7.0, "fill": "#CBD5E1", "stroke": stroke, "line_width": 1.1, "rx": 2.0})
        lines.append({"x0": cx - 9.0, "y0": stem_y + 4.0, "x1": cx + 9.0, "y1": stem_y + 4.0, "color": "#DC2626", "line_width": 2.2})
        lines.append({"x0": cx, "y0": stem_y, "x1": cx, "y1": y1, "color": stroke, "line_width": 1.4})
        anchors_pt = {"top": (cx, y0), "upper_phase": (cx, mid_y - 4.0), "lower_phase": (cx, 0.5 * (mid_y + stem_y)), "stopcock": (cx, stem_y + 4.0), "outlet": (cx, y1)}

    elif k == "column":
        cw = 0.66 * w_pt
        body_y1 = y1 - 0.14 * h_pt
        rects.append({"x0": cx - 0.5 * cw, "y0": y0, "x1": cx + 0.5 * cw, "y1": body_y1, "fill": "#F8FAFC", "stroke": stroke, "line_width": 1.35, "rx": 2.0})
        # Silica gel bed + colorful product band
        rects.append({"x0": cx - 0.5 * cw + 1.5, "y0": y0 + 0.25 * h_pt, "x1": cx + 0.5 * cw - 1.5, "y1": body_y1 - 4.0, "fill": "#F1F5F9", "stroke": "none", "line_width": 0.0})
        band_y = y0 + 0.52 * h_pt
        rects.append({"x0": cx - 0.5 * cw + 1.5, "y0": band_y - 5.0, "x1": cx + 0.5 * cw - 1.5, "y1": band_y + 5.0, "fill": "#FDE68A", "stroke": "#D97706", "line_width": 0.8})
        lines.append({"x0": cx, "y0": body_y1, "x1": cx, "y1": y1, "color": stroke, "line_width": 1.4})
        lines.append({"x0": cx - 7.0, "y0": body_y1 + 5.0, "x1": cx + 7.0, "y1": body_y1 + 5.0, "color": "#DC2626", "line_width": 2.0})
        anchors_pt = {"top": (cx, y0), "silica": (cx, y0 + 0.38 * h_pt), "band": (cx, band_y), "outlet": (cx, y1)}

    elif k == "buchner":
        fun_y = y0 + 0.28 * h_pt
        # Buchner porcelain cup
        rects.append({"x0": cx - 0.34 * w_pt, "y0": y0, "x1": cx + 0.34 * w_pt, "y1": fun_y, "fill": "#FFFFFF", "stroke": stroke, "line_width": 1.35})
        lines.append({"x0": cx - 0.30 * w_pt, "y0": fun_y - 4.0, "x1": cx + 0.30 * w_pt, "y1": fun_y - 4.0, "color": "#94A3B8", "line_width": 1.2, "dashed": True})
        # Conical filter flask
        polygons.append({"points": [(cx - 0.14 * w_pt, fun_y), (cx + 0.14 * w_pt, fun_y), (x1, y1), (x0, y1)], "fill": "#F8FAFC", "stroke": stroke, "line_width": 1.4})
        # Side vacuum arm
        vac_y = fun_y + 0.14 * h_pt
        lines.append({"x0": cx + 0.16 * w_pt, "y0": vac_y, "x1": x1, "y1": vac_y, "color": stroke, "line_width": 1.5})
        anchors_pt = {"funnel_top": (cx, y0), "filter": (cx, fun_y - 4.0), "vacuum_port": (x1, vac_y), "bottom": (cx, y1)}

    elif k == "schlenk":
        tw = 0.56 * w_pt
        rects.append({"x0": cx - 0.5 * tw, "y0": y0, "x1": cx + 0.5 * tw, "y1": y1, "fill": "#FFFFFF", "stroke": stroke, "line_width": 1.4, "rx": 12.0})
        rects.append({"x0": cx - 0.5 * tw + 2.0, "y0": cy + 0.12 * h_pt, "x1": cx + 0.5 * tw - 2.0, "y1": y1 - 2.0, "fill": liq, "stroke": "none", "line_width": 0.0, "rx": 10.0})
        sa_y = y0 + 0.20 * h_pt
        lines.append({"x0": cx + 0.5 * tw, "y0": sa_y, "x1": x1, "y1": sa_y, "color": stroke, "line_width": 1.45})
        lines.append({"x0": cx + 0.5 * tw + 6.0, "y0": sa_y - 5.0, "x1": cx + 0.5 * tw + 6.0, "y1": sa_y + 5.0, "color": "#2563EB", "line_width": 2.0})
        anchors_pt = {"top": (cx, y0), "side_arm": (x1, sa_y), "liquid": (cx, cy + 0.25 * h_pt), "bottom": (cx, y1)}

    elif k == "autoclave":
        rects.append({"x0": x0 + 4.0, "y0": y0 + 0.24 * h_pt, "x1": x1 - 4.0, "y1": y1, "fill": "#CBD5E1", "stroke": "#1E293B", "line_width": 1.6, "rx": 4.0})
        rects.append({"x0": x0, "y0": y0 + 0.20 * h_pt, "x1": x1, "y1": y0 + 0.30 * h_pt, "fill": "#94A3B8", "stroke": "#1E293B", "line_width": 1.4, "rx": 2.0})
        # Pressure gauge on top
        lines.append({"x0": cx, "y0": y0 + 0.20 * h_pt, "x1": cx, "y1": y0 + 14.0, "color": "#1E293B", "line_width": 1.6})
        ovals.append({"cx": cx, "cy": y0 + 8.0, "rx": 8.0, "ry": 8.0, "fill": "#FFFFFF", "stroke": "#1E293B", "line_width": 1.3})
        lines.append({"x0": cx, "y0": y0 + 8.0, "x1": cx + 4.5, "y1": y0 + 4.5, "color": "#DC2626", "line_width": 1.2})
        anchors_pt = {"gauge_top": (cx, y0), "chamber": (cx, cy + 0.14 * h_pt), "bottom": (cx, y1)}

    elif k == "syringe":
        bar_x0, bar_x1 = x0 + 0.22 * w_pt, x1 - 0.28 * w_pt
        rects.append({"x0": bar_x0, "y0": y0 + 2.0, "x1": bar_x1, "y1": y1 - 2.0, "fill": "#F8FAFC", "stroke": stroke, "line_width": 1.35, "rx": 2.0})
        rects.append({"x0": bar_x0 + 0.30 * (bar_x1 - bar_x0), "y0": y0 + 4.0, "x1": bar_x1 - 2.0, "y1": y1 - 4.0, "fill": liq, "stroke": "none", "line_width": 0.0})
        # Plunger & needle
        lines.append({"x0": x0, "y0": cy, "x1": bar_x0 + 0.30 * (bar_x1 - bar_x0), "y1": cy, "color": stroke, "line_width": 1.8})
        lines.append({"x0": x0, "y0": y0, "x1": x0, "y1": y1, "color": stroke, "line_width": 2.0})
        lines.append({"x0": bar_x1, "y0": cy, "x1": x1, "y1": cy, "color": "#475569", "line_width": 1.3})
        anchors_pt = {"plunger": (x0, cy), "barrel": (0.5 * (bar_x0 + bar_x1), cy), "needle_tip": (x1, cy)}

    elif k == "glovebox":
        main_x1 = x1 - 0.22 * w_pt
        rects.append({"x0": x0, "y0": y0, "x1": main_x1, "y1": y1, "fill": "#F8FAFC", "stroke": stroke, "line_width": 1.5, "rx": 4.0})
        rects.append({"x0": x0 + 8.0, "y0": y0 + 8.0, "x1": main_x1 - 8.0, "y1": y1 - 0.28 * h_pt, "fill": "#E0F2FE", "stroke": "#0284C7", "line_width": 1.1, "rx": 3.0})
        # Two glove ports
        for gx in (x0 + 0.30 * (main_x1 - x0), x0 + 0.70 * (main_x1 - x0)):
            ovals.append({"cx": gx, "cy": cy + 0.08 * h_pt, "rx": 7.0, "ry": 7.0, "fill": "#FFFFFF", "stroke": "#334155", "line_width": 1.3})
        # Side antechamber
        rects.append({"x0": main_x1, "y0": cy - 0.22 * h_pt, "x1": x1, "y1": cy + 0.22 * h_pt, "fill": "#E2E8F0", "stroke": stroke, "line_width": 1.35, "rx": 2.0})
        texts.append(make_vector_text("N₂ / Ar", 0.5 * (x0 + main_x1), y0 + 0.24 * h_pt, size=8.0, color="#0369A1", bold=True))
        anchors_pt = {"antechamber": (x1, cy), "window": (0.5 * (x0 + main_x1), cy), "top": (cx, y0), "bottom": (cx, y1)}

    elif k == "hotplate":
        # Ceramic heating top plate + angled control body
        rects.append({"x0": x0 + 6.0, "y0": y0, "x1": x1 - 6.0, "y1": y0 + 0.28 * h_pt, "fill": "#F1F5F9", "stroke": stroke, "line_width": 1.35, "rx": 2.0})
        rects.append({"x0": x0, "y0": y0 + 0.28 * h_pt, "x1": x1, "y1": y1, "fill": "#E2E8F0", "stroke": stroke, "line_width": 1.4, "rx": 4.0})
        # Temp & RPM knobs
        ovals.append({"cx": x0 + 0.28 * w_pt, "cy": y0 + 0.64 * h_pt, "rx": 5.5, "ry": 5.5, "fill": "#DC2626", "stroke": "#FFFFFF", "line_width": 0.9})
        ovals.append({"cx": x1 - 0.28 * w_pt, "cy": y0 + 0.64 * h_pt, "rx": 5.5, "ry": 5.5, "fill": "#2563EB", "stroke": "#FFFFFF", "line_width": 0.9})
        anchors_pt = {"surface_top": (cx, y0), "bottom": (cx, y1)}

    elif k == "rotavap":
        # Tilted condenser + rotating evaporation flask (right) + receiving flask (left)
        ev_c = (x1 - 0.20 * w_pt, y1 - 0.24 * h_pt)
        rc_c = (x0 + 0.20 * w_pt, y1 - 0.22 * h_pt)
        top_c = (cx - 0.05 * w_pt, y0 + 0.16 * h_pt)
        ovals.append({"cx": ev_c[0], "cy": ev_c[1], "rx": 0.16 * w_pt, "ry": 0.16 * w_pt, "fill": liq, "stroke": stroke, "line_width": 1.35})
        ovals.append({"cx": rc_c[0], "cy": rc_c[1], "rx": 0.15 * w_pt, "ry": 0.15 * w_pt, "fill": "#F1F5F9", "stroke": stroke, "line_width": 1.35})
        # Diagonal glass bridge & coil condenser
        lines.append({"x0": ev_c[0] - 8.0, "y0": ev_c[1] - 8.0, "x1": top_c[0] + 10.0, "y1": top_c[1] + 10.0, "color": stroke, "line_width": 1.6})
        rects.append({"x0": top_c[0] - 10.0, "y0": top_c[1] - 6.0, "x1": top_c[0] + 12.0, "y1": rc_c[1] - 12.0, "fill": "#EFF6FF", "stroke": stroke, "line_width": 1.3, "rx": 5.0})
        anchors_pt = {"evap_flask": ev_c, "condenser_top": top_c, "receiving_flask": rc_c}

    if label and str(label).strip():
        texts.append(
            make_vector_text(
                str(label).strip(),
                cx,
                y1 + 0.48 * bl,
                size=max(8.2, float(wb.label_size or 10.5) * 0.85),
                color="#0F172A",
                bold=True,
            )
        )

    item_name = _unique_name(wb, str(name or k))
    item = _VectorDrawingItem(
        rects=rects,
        ovals=ovals,
        polygons=polygons,
        lines=lines,
        texts=texts,
        name=item_name,
        semantic_role="labware",
        meta={},
    )
    ix0, iy0, ix1, iy1 = item.bbox()
    iw, ih = max(1.0, ix1 - ix0), max(1.0, iy1 - iy0)
    item.meta = {
        "labware": {
            "kind": k,
            "anchors": {ak: [round(pt[0], 2), round(pt[1], 2)] for ak, pt in anchors_pt.items()},
            "anchors_rel": {ak: [round((pt[0] - ix0) / iw, 5), round((pt[1] - iy0) / ih, 5)] for ak, pt in anchors_pt.items()},
        }
    }
    register_canvas_item(wb, item)
    return {
        "ok": True,
        "name": item_name,
        "kind": k,
        "anchors": sorted(anchors_pt.keys()),
    }
