"""ChemSmith Pro v0.8.5: Battery/Electrochemistry, Inorganic/Lattice & Polymer Vector Motifs + Open Custom Motif Registry.

Fills ChemDraw's biggest non-organic blind spots with native, editable, anchor-snappable vector motifs:
1. Battery & Electrochemistry:
   - `battery_cell`: Full anode | electrolyte/separator | cathode battery cross-section with external circuit & ion flux.
   - `electrode_slab`: Electrode bulk + SEI/CEI passivation interphase bilayer slab.
   - `electrochem_cell`: Three-electrode / H-cell glass electrochemical reactor.
2. Inorganic, Catalysis & Crystal Materials:
   - `octahedron`: 3D coordination octahedron (perovskite / transition-metal complex) with apical & equatorial anchors.
   - `tetrahedron`: 3D coordination tetrahedron (zeolite / silicate / Td center).
   - `nanoparticle`: 3D core-shell metal nanoparticle / quantum dot sphere.
   - `layered_sheet`: 2D layered nanosheet stack (graphene / MXene / layered oxide) with interlayer anchor.
   - `porous_cage`: MOF / zeolite porous framework cage with central cavity & pore anchors.
3. Polymer & Soft Materials:
   - `polymer_chain`: Flexible sinusoidal homopolymer backbone with head/mid/tail covalent attachment anchors.
   - `block_copolymer`: Multi-colored A-B-A / A-B block copolymer vector chain.
   - `crosslink_network`: 3D crosslinked hydrogel / thermoset polymer network with junction beads.
   - `micelle`: Amphiphilic core-shell polymeric micelle / self-assembled nanosphere.
4. Open Custom Vector Motif Registry (`~/.chemsmith/custom_motifs.json`):
   - Users and their own Agents can register brand-new reusable vector components with named magnetic
     anchors (`register_custom_motif`), immediately discoverable, placeable, and snappable anywhere!
"""

from __future__ import annotations

import json
import math
import os
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .top_journal_primitives import make_vector_text, register_canvas_item, style_metrics
from .workbench.canvas import Canvas, _VectorDrawingItem
from .workbench.rich import measure_rich_spans, normalize_hex_color, parse_workbench_text

__all__ = [
    "MATERIALS_MOTIF_KINDS",
    "MATERIALS_MOTIF_CATALOG",
    "get_custom_motifs_path",
    "register_custom_motif",
    "list_custom_motifs",
    "delete_custom_motif",
    "add_materials_motif",
]

MATERIALS_MOTIF_CATALOG: Dict[str, Dict[str, Any]] = {
    # Battery & Electrochemistry
    "battery_cell": {
        "domain": "battery",
        "zh": "电池剖面示意图",
        "anchors": ["anode", "separator", "electrolyte", "cathode", "top", "bottom"],
        "summary": "正极/隔膜/电解液/负极剖面电池（带外电路与离子迁移通道）",
    },
    "electrode_slab": {
        "domain": "battery",
        "zh": "电极与 SEI/CEI 界面层",
        "anchors": ["surface_top", "sei_top", "bulk", "left", "right"],
        "summary": "电极体相 + SEI/CEI 界面钝化双层基底",
    },
    "electrochem_cell": {
        "domain": "battery",
        "zh": "三电极/电解池",
        "anchors": ["working", "counter", "reference", "solution", "top"],
        "summary": "标准玻璃电解池与工作/对/参比电极插槽",
    },
    # Inorganic & Materials
    "octahedron": {
        "domain": "inorganic",
        "zh": "八面体配位多面体",
        "anchors": ["center", "apical_top", "apical_bottom", "eq_left", "eq_right"],
        "summary": "过渡金属/钙钛矿 3D 八面体多面体（含顶/赤道磁吸顶点）",
    },
    "tetrahedron": {
        "domain": "inorganic",
        "zh": "四面体配位多面体",
        "anchors": ["center", "apex", "base_left", "base_right"],
        "summary": "硅氧/分子筛/Td 配位 3D 四面体",
    },
    "nanoparticle": {
        "domain": "inorganic",
        "zh": "核壳金属纳米颗粒",
        "anchors": ["center", "shell_top", "shell_right", "shell_left", "shell_bottom"],
        "summary": "3D 金属纳米粒子 / 核壳量子点球（带表面配体挂接点）",
    },
    "layered_sheet": {
        "domain": "inorganic",
        "zh": "二维层状片层/石墨烯",
        "anchors": ["top_sheet", "interlayer", "bottom_sheet", "left", "right"],
        "summary": "二维石墨烯/MXene/层状氧化物堆叠片层与层间通道",
    },
    "porous_cage": {
        "domain": "inorganic",
        "zh": "MOF/分子筛多孔笼",
        "anchors": ["cavity", "pore_top", "pore_right", "pore_left", "pore_bottom"],
        "summary": "MOF/COF/分子筛多孔笼框架与中心客体空腔",
    },
    # Polymer & Soft Materials
    "polymer_chain": {
        "domain": "polymer",
        "zh": "高分子柔顺主链",
        "anchors": ["head", "mid", "tail", "top", "bottom"],
        "summary": "可对接化学端基的波浪形高分子主链",
    },
    "block_copolymer": {
        "domain": "polymer",
        "zh": "嵌段共聚物彩链",
        "anchors": ["head", "block_a", "block_b", "tail"],
        "summary": "A-B / A-B-A 多色分段嵌段共聚物主链",
    },
    "crosslink_network": {
        "domain": "polymer",
        "zh": "交联水凝胶/树脂网络",
        "anchors": ["center", "node_top", "node_right", "node_left", "node_bottom"],
        "summary": "三维交联高分子网络与交联节点微球",
    },
    "micelle": {
        "domain": "polymer",
        "zh": "高分子自组装胶束",
        "anchors": ["core", "corona_top", "corona_right", "corona_left", "corona_bottom"],
        "summary": "亲水外壳 + 疏水内核两亲性高分子胶束",
    },
}

MATERIALS_MOTIF_KINDS: Tuple[str, ...] = tuple(MATERIALS_MOTIF_CATALOG.keys())


# ---------------------------------------------------------------------------
# Open Custom Vector Motif Registry (~/.chemsmith/custom_motifs.json)
# ---------------------------------------------------------------------------

def get_custom_motifs_path(home: Optional[Union[str, Path]] = None) -> Path:
    if home is not None:
        base = Path(home).expanduser().resolve()
    else:
        env_home = os.environ.get("CHEMSMITH_HOME", "").strip()
        base = Path(env_home).expanduser().resolve() if env_home else (Path.home() / ".chemsmith")
    return base / "custom_motifs.json"


def _load_custom_motifs(home: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    p = get_custom_motifs_path(home)
    if not p.is_file():
        return {"version": 1, "motifs": {}}
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
        if isinstance(data, dict) and isinstance(data.get("motifs"), dict):
            return data
    except Exception:
        pass
    return {"version": 1, "motifs": {}}


def _save_custom_motifs(data: Dict[str, Any], home: Optional[Union[str, Path]] = None) -> Path:
    p = get_custom_motifs_path(home)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    tmp.replace(p)
    return p


def register_custom_motif(
    kind: str,
    spec: Dict[str, Any],
    *,
    domain: str = "custom",
    summary: str = "",
    anchors: Optional[Dict[str, Sequence[float]]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Register a reusable user/Agent custom vector motif in normalized `[-0.5, 0.5]` local coordinates.

    `spec` supports normalized primitives scaled cleanly to `(width_bl, height_bl)` on placement:
    - `rects`: `[{"x0": -0.5, "y0": -0.5, "x1": 0.5, "y1": 0.5, "fill": "#DBEAFE", "stroke": "#1D4ED8", "lw": 1.2, "rx": 0.08}]`
    - `ovals`: `[{"cx": 0, "cy": 0, "rx": 0.4, "ry": 0.4, "fill": ..., "stroke": ...}]`
    - `lines`: `[{"x0": -0.5, "y0": 0, "x1": 0.5, "y1": 0, "color": "#0F172A", "lw": 1.3, "dashed": false}]`
    - `polygons`: `[{"points": [[-0.5, 0.4], [0, -0.5], [0.5, 0.4]], "fill": ..., "stroke": ...}]`
    - `texts`: `[{"text": "SEI", "x": 0, "y": 0, "color": "#1E293B", "bold": true}]`
    - `anchors`: `{"top_port": [0.0, -0.5], "right_port": [0.5, 0.0]}` (normalized `[-0.5, 0.5]`)
    """
    key = str(kind or "").strip().lower().replace(" ", "_")
    if not key:
        raise ValueError("Custom motif kind name cannot be empty.")
    if not isinstance(spec, dict):
        raise ValueError("Custom motif spec must be a dict of vector primitives (rects/ovals/lines/polygons/texts).")

    has_geom = any(bool(spec.get(k)) for k in ("rects", "ovals", "lines", "polygons", "texts"))
    if not has_geom:
        raise ValueError("Custom motif spec must include at least one primitive in rects/ovals/lines/polygons/texts.")

    norm_anchors: Dict[str, List[float]] = {}
    raw_anc = anchors if isinstance(anchors, dict) else (spec.get("anchors") if isinstance(spec.get("anchors"), dict) else {})
    for ak, av in raw_anc.items():
        if isinstance(av, (list, tuple)) and len(av) >= 2:
            norm_anchors[str(ak)] = [float(av[0]), float(av[1])]

    db = _load_custom_motifs(home)
    db.setdefault("motifs", {})[key] = {
        "kind": key,
        "domain": str(domain or "custom").strip() or "custom",
        "summary": str(summary or f"Custom vector motif '{key}'").strip(),
        "spec": {
            "rects": list(spec.get("rects") or []),
            "ovals": list(spec.get("ovals") or []),
            "lines": list(spec.get("lines") or []),
            "polygons": list(spec.get("polygons") or []),
            "texts": list(spec.get("texts") or []),
        },
        "anchors": norm_anchors,
        "updated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    path = _save_custom_motifs(db, home)
    return {
        "ok": True,
        "kind": key,
        "domain": db["motifs"][key]["domain"],
        "anchors": sorted(norm_anchors.keys()),
        "path": str(path),
        "total_custom_motifs": len(db["motifs"]),
    }


def list_custom_motifs(
    *,
    domain: str = "",
    query: str = "",
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    db = _load_custom_motifs(home)
    dom = str(domain or "").strip().lower()
    q = str(query or "").strip().lower()
    out: List[Dict[str, Any]] = []
    for _, m in sorted((db.get("motifs") or {}).items(), key=lambda kv: kv[0]):
        if dom and str(m.get("domain", "")).lower() != dom:
            continue
        if q and q not in f"{m.get('kind', '')} {m.get('domain', '')} {m.get('summary', '')}".lower():
            continue
        out.append(
            {
                "kind": m["kind"],
                "domain": m.get("domain", "custom"),
                "summary": m.get("summary", ""),
                "anchors": sorted((m.get("anchors") or {}).keys()),
                "updated_at": m.get("updated_at", ""),
            }
        )
    return {"ok": True, "count": len(out), "path": str(get_custom_motifs_path(home)), "motifs": out}


def delete_custom_motif(kind: str, *, home: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    key = str(kind or "").strip().lower().replace(" ", "_")
    db = _load_custom_motifs(home)
    motifs = db.get("motifs") or {}
    if key not in motifs:
        return {"ok": False, "error": f"Custom motif '{kind}' not found."}
    motifs.pop(key, None)
    _save_custom_motifs(db, home)
    return {"ok": True, "deleted": key, "remaining": len(motifs)}


# ---------------------------------------------------------------------------
# Placement & Pure-Vector Geometry Builders
# ---------------------------------------------------------------------------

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
        h = wb.get(target)
        x0, y0, x1, y1 = h.bbox
        tcx, tcy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        pad = 1.15 * bl
        sd = str(side or "right").strip().lower()
        if sd == "left":
            return (x0 - pad - 0.5 * w_pt, tcy)
        if sd == "top":
            return (tcx, y0 - pad - 0.5 * h_pt)
        if sd == "bottom":
            return (tcx, y1 + pad + 0.5 * h_pt)
        if sd == "center":
            return (tcx, tcy)
        return (x1 + pad + 0.5 * w_pt, tcy)
    return (0.0, 0.0)


def _unique_motif_name(wb: Canvas, base: str) -> str:
    existing = {str(it.name) for it in wb._items if getattr(it, "name", None)}
    if base not in existing:
        return base
    return f"{base}_{uuid.uuid4().hex[:4]}"


def add_materials_motif(
    wb: Canvas,
    kind: str,
    *,
    target: Optional[str] = None,
    at_bl: Optional[Sequence[float]] = None,
    side: str = "right",
    size_bl: float = 3.6,
    width_bl: Optional[float] = None,
    height_bl: Optional[float] = None,
    color: Optional[str] = None,
    accent: Optional[str] = None,
    label: Optional[str] = None,
    layer: Optional[str] = None,
    name: Optional[str] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Insert a battery/electrochemistry, inorganic/crystal, polymer, or registered custom vector motif."""
    k = str(kind or "battery_cell").strip().lower().replace("-", "_").replace(" ", "_")
    bl = max(1.0, float(wb.bond_length or 25.2))
    sz = max(1.2, float(size_bl))

    # Default sensible aspect ratios per motif
    aspect_map = {
        "battery_cell": (1.55, 1.0),
        "electrode_slab": (1.80, 0.62),
        "electrochem_cell": (1.35, 1.15),
        "octahedron": (1.0, 1.12),
        "tetrahedron": (1.05, 0.96),
        "nanoparticle": (1.0, 1.0),
        "layered_sheet": (1.65, 0.95),
        "porous_cage": (1.15, 1.15),
        "polymer_chain": (1.85, 0.55),
        "block_copolymer": (2.05, 0.55),
        "crosslink_network": (1.35, 1.05),
        "micelle": (1.1, 1.1),
    }
    ax, ay = aspect_map.get(k, (1.2, 1.0))
    w_pt = float(width_bl) * bl if width_bl is not None else sz * ax * bl
    h_pt = float(height_bl) * bl if height_bl is not None else sz * ay * bl
    cx, cy = _resolve_center(wb, target=target, at_bl=at_bl, side=side, w_pt=w_pt, h_pt=h_pt, bl=bl)
    x0, y0, x1, y1 = cx - 0.5 * w_pt, cy - 0.5 * h_pt, cx + 0.5 * w_pt, cy + 0.5 * h_pt

    c1 = normalize_hex_color(color or "#2563EB")
    c2 = normalize_hex_color(accent or "#0D9488")
    rects: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    lines: List[Dict[str, Any]] = []
    texts: List[Any] = []
    anchors_pt: Dict[str, Tuple[float, float]] = {}

    if k == "battery_cell":
        # Content-driven electrode sizing: measure 'Anode' & 'Cathode' so text NEVER overflows its slab!
        sm_m = style_metrics(wb)
        lw_m = sm_m["lw"] * 1.15
        el_sz = max(6.2, min(sm_m["label_size"] * 0.72, 0.22 * h_pt))
        w_an, _ = measure_rich_spans(parse_workbench_text("Anode", default_size=el_sz, default_bold=True), default_size=el_sz)
        w_ca, _ = measure_rich_spans(parse_workbench_text("Cathode", default_size=el_sz, default_bold=True), default_size=el_sz)
        pad_slab = max(5.0, 0.35 * bl)
        anode_w = max(0.28 * w_pt, w_an + 2.0 * pad_slab)
        cath_w = max(0.28 * w_pt, w_ca + 2.0 * pad_slab)
        min_cell_w = anode_w + cath_w + max(18.0, 1.45 * bl)
        if width_bl is None and w_pt < min_cell_w:
            w_pt = min_cell_w
            x0, x1 = cx - 0.5 * w_pt, cx + 0.5 * w_pt
        elif width_bl is not None and (anode_w + cath_w) > 0.72 * w_pt:
            # Explicit narrow width override: fit electrode slabs proportionally & scale inner text cleanly
            anode_w = 0.34 * w_pt
            cath_w = 0.34 * w_pt
            max_txt = max(1.0, max(w_an, w_ca))
            el_sz = max(5.0, el_sz * min(1.0, (anode_w - 4.0) / max_txt))

        body_y0 = y0 + 0.24 * h_pt
        body_y1 = y1
        body_h = body_y1 - body_y0
        # Outer electrolyte chamber
        rects.append({"x0": x0, "y0": body_y0, "x1": x1, "y1": body_y1, "fill": "#F8FAFC", "stroke": "#334155", "line_width": lw_m, "rx": 0.16 * bl, "layer": "bg"})
        # Anode slab
        rects.append({"x0": x0 + 2.0, "y0": body_y0 + 2.0, "x1": x0 + anode_w, "y1": body_y1 - 2.0, "fill": "#DBEAFE", "stroke": c1, "line_width": lw_m * 0.95, "rx": 0.10 * bl, "layer": "mid"})
        # Cathode slab
        rects.append({"x0": x1 - cath_w, "y0": body_y0 + 2.0, "x1": x1 - 2.0, "y1": body_y1 - 2.0, "fill": "#CCFBF1", "stroke": c2, "line_width": lw_m * 0.95, "rx": 0.10 * bl, "layer": "mid"})
        # Porous dashed separator at vertical centerline
        lines.append({"x0": cx, "y0": body_y0 + 3.0, "x1": cx, "y1": body_y1 - 3.0, "color": "#64748B", "line_width": lw_m * 0.95, "dashed": True, "layer": "foreground"})
        # External wire loop on top
        ax_m = x0 + 1.0 + 0.5 * (anode_w - 1.0)
        cx_m = x1 - 1.0 - 0.5 * (cath_w - 1.0)
        wire_y = y0 + 0.04 * h_pt
        r_e = max(6.2, 0.44 * bl)
        lines.append({"x0": ax_m, "y0": body_y0, "x1": ax_m, "y1": wire_y, "color": "#0F172A", "line_width": lw_m * 0.9})
        lines.append({"x0": ax_m, "y0": wire_y, "x1": cx_m, "y1": wire_y, "color": "#0F172A", "line_width": lw_m * 0.9})
        lines.append({"x0": cx_m, "y0": wire_y, "x1": cx_m, "y1": body_y0, "color": "#0F172A", "line_width": lw_m * 0.9})
        ovals.append({"cx": cx, "cy": wire_y, "rx": r_e, "ry": r_e, "fill": "#FFFFFF", "stroke": "#0F172A", "line_width": lw_m * 0.9})
        texts.append(make_vector_text("e-", cx, wire_y + 0.14 * el_sz, size=max(6.2, el_sz * 0.92), color="#0F172A", bold=True, auto_chem=True))
        texts.append(make_vector_text("Anode", ax_m, body_y0 + 0.5 * body_h, size=el_sz, color=c1, bold=True))
        texts.append(make_vector_text("Cathode", cx_m, body_y0 + 0.5 * body_h, size=el_sz, color=c2, bold=True))
        anchors_pt = {
            "anode": (ax_m, body_y0 + 0.5 * body_h),
            "cathode": (cx_m, body_y0 + 0.5 * body_h),
            "separator": (cx, body_y0 + 0.5 * body_h),
            "electrolyte": (0.5 * (x0 + anode_w + cx), body_y0 + 0.5 * body_h),
        }

    elif k == "electrode_slab":
        sei_h = 0.28 * h_pt
        rects.append({"x0": x0, "y0": y0, "x1": x1, "y1": y0 + sei_h, "fill": "#FEF3C7", "stroke": "#D97706", "line_width": 1.2, "rx": 3.0})
        rects.append({"x0": x0, "y0": y0 + sei_h, "x1": x1, "y1": y1, "fill": "#E2E8F0", "stroke": "#334155", "line_width": 1.3, "rx": 3.0})
        # Subtle diagonal hatch ticks on bulk electrode
        n_hatch = max(5, int(w_pt / 16.0))
        for i in range(1, n_hatch):
            hx = x0 + (i / float(n_hatch)) * w_pt
            lines.append({"x0": hx, "y0": y1, "x1": min(x1 - 2.0, hx + 8.0), "y1": y0 + sei_h + 4.0, "color": "#94A3B8", "line_width": 0.75})
        texts.append(make_vector_text("SEI / Interphase", cx, y0 + 0.5 * sei_h, size=8.0, color="#B45309", bold=True))
        texts.append(make_vector_text("Electrode", cx, y0 + sei_h + 0.5 * (h_pt - sei_h), size=8.5, color="#1E293B", bold=True))
        anchors_pt = {
            "sei_top": (cx, y0),
            "surface_top": (cx, y0 + sei_h),
            "bulk": (cx, y0 + sei_h + 0.5 * (h_pt - sei_h)),
        }

    elif k == "electrochem_cell":
        top_y = y0 + 0.18 * h_pt
        liq_y = y0 + 0.42 * h_pt
        # Electrolyte fill
        rects.append({"x0": x0 + 3.0, "y0": liq_y, "x1": x1 - 3.0, "y1": y1 - 3.0, "fill": "#E0F2FE", "stroke": "none", "line_width": 0.0, "rx": 5.0})
        # Glass vessel U-walls
        lines.append({"x0": x0, "y0": top_y, "x1": x0, "y1": y1, "color": "#334155", "line_width": 1.6})
        lines.append({"x0": x0, "y0": y1, "x1": x1, "y1": y1, "color": "#334155", "line_width": 1.6})
        lines.append({"x0": x1, "y0": y1, "x1": x1, "y1": top_y, "color": "#334155", "line_width": 1.6})
        lines.append({"x0": x0 + 2.0, "y0": liq_y, "x1": x1 - 2.0, "y1": liq_y, "color": "#0284C7", "line_width": 1.0, "dashed": True})
        # Working (left), Reference (mid), Counter (right) electrodes
        wx, rx_p, cxx = x0 + 0.25 * w_pt, cx, x1 - 0.25 * w_pt
        rects.append({"x0": wx - 4.0, "y0": y0, "x1": wx + 4.0, "y1": y1 - 12.0, "fill": c1, "stroke": "#0F172A", "line_width": 1.0})
        rects.append({"x0": rx_p - 2.5, "y0": y0 + 4.0, "x1": rx_p + 2.5, "y1": y1 - 16.0, "fill": "#94A3B8", "stroke": "#334155", "line_width": 0.9})
        rects.append({"x0": cxx - 4.0, "y0": y0, "x1": cxx + 4.0, "y1": y1 - 12.0, "fill": c2, "stroke": "#0F172A", "line_width": 1.0})
        anchors_pt = {
            "working": (wx, y0),
            "reference": (rx_p, y0 + 4.0),
            "counter": (cxx, y0),
            "solution": (cx, 0.5 * (liq_y + y1)),
        }

    elif k == "octahedron":
        # Classic 3D coordination octahedron: apical top/bottom + 4 equatorial vertices (perspective parallelogram)
        top_v = (cx, y0)
        bot_v = (cx, y1)
        eq_l = (x0, cy + 0.08 * h_pt)
        eq_r = (x1, cy - 0.08 * h_pt)
        eq_f = (cx - 0.14 * w_pt, cy + 0.20 * h_pt)
        eq_b = (cx + 0.14 * w_pt, cy - 0.20 * h_pt)
        # Shaded front faces
        polygons.append({"points": [top_v, eq_l, eq_f], "fill": "#DBEAFE", "stroke": c1, "line_width": 1.25})
        polygons.append({"points": [top_v, eq_f, eq_r], "fill": "#BFDBFE", "stroke": c1, "line_width": 1.25})
        polygons.append({"points": [bot_v, eq_l, eq_f], "fill": "#EFF6FF", "stroke": c1, "line_width": 1.25})
        polygons.append({"points": [bot_v, eq_f, eq_r], "fill": "#93C5FD", "stroke": c1, "line_width": 1.25})
        # Back dashed edges
        for p_end in (top_v, bot_v, eq_l, eq_r):
            lines.append({"x0": eq_b[0], "y0": eq_b[1], "x1": p_end[0], "y1": p_end[1], "color": "#64748B", "line_width": 0.9, "dashed": True})
        # Metal center dot
        ovals.append({"cx": cx, "cy": cy, "rx": 4.2, "ry": 4.2, "fill": c1, "stroke": "#FFFFFF", "line_width": 0.8})
        anchors_pt = {
            "center": (cx, cy),
            "apical_top": top_v,
            "apical_bottom": bot_v,
            "eq_left": eq_l,
            "eq_right": eq_r,
        }

    elif k == "tetrahedron":
        apex = (cx, y0)
        bl_v = (x0, y1 - 0.08 * h_pt)
        br_v = (x1, y1 - 0.14 * h_pt)
        bf_v = (cx - 0.06 * w_pt, y1)
        polygons.append({"points": [apex, bl_v, bf_v], "fill": "#CCFBF1", "stroke": c2, "line_width": 1.25})
        polygons.append({"points": [apex, bf_v, br_v], "fill": "#99F6E4", "stroke": c2, "line_width": 1.25})
        lines.append({"x0": bl_v[0], "y0": bl_v[1], "x1": br_v[0], "y1": br_v[1], "color": "#64748B", "line_width": 0.9, "dashed": True})
        ovals.append({"cx": cx, "cy": cy + 0.12 * h_pt, "rx": 3.8, "ry": 3.8, "fill": c2, "stroke": "#FFFFFF", "line_width": 0.8})
        anchors_pt = {
            "center": (cx, cy + 0.12 * h_pt),
            "apex": apex,
            "base_left": bl_v,
            "base_right": br_v,
        }

    elif k == "nanoparticle":
        r_out = 0.48 * min(w_pt, h_pt)
        r_in = 0.64 * r_out
        ovals.append({"cx": cx, "cy": cy, "rx": r_out, "ry": r_out, "fill": "#E0E7FF", "stroke": c1, "line_width": 1.4})
        ovals.append({"cx": cx, "cy": cy, "rx": r_in, "ry": r_in, "fill": c1, "stroke": "#1E3A8A", "line_width": 1.1})
        # Specular highlight dot for 3D depth
        ovals.append({"cx": cx - 0.25 * r_in, "cy": cy - 0.25 * r_in, "rx": 0.22 * r_in, "ry": 0.16 * r_in, "fill": "#FFFFFF", "stroke": "none", "line_width": 0.0})
        anchors_pt = {
            "center": (cx, cy),
            "shell_top": (cx, cy - r_out),
            "shell_bottom": (cx, cy + r_out),
            "shell_left": (cx - r_out, cy),
            "shell_right": (cx + r_out, cy),
        }

    elif k == "layered_sheet":
        # 3 stacked isometric 2D sheets (graphene / MXene / layered oxide)
        skew = 0.18 * w_pt
        layer_ys = [y0 + 0.16 * h_pt, cy, y1 - 0.16 * h_pt]
        fills = ["#DBEAFE", "#E0F2FE", "#F1F5F9"]
        for ly, fl in zip(layer_ys, fills):
            sh_h = 0.16 * h_pt
            pts = [
                (x0 + skew, ly - 0.5 * sh_h),
                (x1, ly - 0.5 * sh_h),
                (x1 - skew, ly + 0.5 * sh_h),
                (x0, ly + 0.5 * sh_h),
            ]
            polygons.append({"points": pts, "fill": fl, "stroke": c1, "line_width": 1.25})
        anchors_pt = {
            "top_sheet": (cx, layer_ys[0]),
            "interlayer": (cx, 0.5 * (layer_ys[0] + layer_ys[1])),
            "bottom_sheet": (cx, layer_ys[2]),
        }

    elif k == "porous_cage":
        # Hexagonal/octagonal MOF cage wireframe with metal-cluster corner nodes
        r_cage = 0.44 * min(w_pt, h_pt)
        verts = [
            (cx + r_cage * math.cos(math.radians(60 * i - 30)), cy + r_cage * math.sin(math.radians(60 * i - 30)))
            for i in range(6)
        ]
        polygons.append({"points": verts, "fill": "#F0FDFA", "stroke": c2, "line_width": 1.5})
        # Inner cavity dashed ring
        ovals.append({"cx": cx, "cy": cy, "rx": 0.55 * r_cage, "ry": 0.55 * r_cage, "fill": "none", "stroke": "#0F766E", "line_width": 1.0, "dashed": True})
        for vx, vy in verts:
            ovals.append({"cx": vx, "cy": vy, "rx": 4.2, "ry": 4.2, "fill": c1, "stroke": "#FFFFFF", "line_width": 0.8})
        anchors_pt = {
            "cavity": (cx, cy),
            "pore_top": (cx, cy - r_cage),
            "pore_bottom": (cx, cy + r_cage),
            "pore_left": (cx - r_cage, cy),
            "pore_right": (cx + r_cage, cy),
        }

    elif k in ("polymer_chain", "block_copolymer"):
        n_seg = 64
        amp = 0.34 * h_pt
        pts = [
            (x0 + (i / float(n_seg)) * w_pt, cy + amp * math.sin(2.0 * math.pi * 2.5 * i / float(n_seg)))
            for i in range(n_seg + 1)
        ]
        for i in range(n_seg):
            seg_col = c1
            if k == "block_copolymer":
                frac = i / float(n_seg)
                if 0.33 <= frac < 0.67:
                    seg_col = c2
                elif frac >= 0.67:
                    seg_col = normalize_hex_color("#EA580C")
            lines.append({
                "x0": pts[i][0],
                "y0": pts[i][1],
                "x1": pts[i + 1][0],
                "y1": pts[i + 1][1],
                "color": seg_col,
                "line_width": 2.4,
            })
        anchors_pt = {
            "head": pts[0],
            "mid": pts[n_seg // 2],
            "tail": pts[-1],
            "block_a": pts[n_seg // 6],
            "block_b": pts[n_seg // 2],
        }

    elif k == "crosslink_network":
        # 3x2 wavy-ish crosslinked network with colored junction spheres
        xs = [x0 + 0.14 * w_pt, cx, x1 - 0.14 * w_pt]
        ys = [y0 + 0.22 * h_pt, y1 - 0.22 * h_pt]
        grid_pts = [(gx, gy) for gy in ys for gx in xs]
        # Horizontal & vertical + diagonal strands
        edges = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5), (0, 4), (1, 5), (1, 3)]
        for i, j in edges:
            lines.append({"x0": grid_pts[i][0], "y0": grid_pts[i][1], "x1": grid_pts[j][0], "y1": grid_pts[j][1], "color": c1, "line_width": 1.6})
        for gx, gy in grid_pts:
            ovals.append({"cx": gx, "cy": gy, "rx": 4.8, "ry": 4.8, "fill": c2, "stroke": "#FFFFFF", "line_width": 0.9})
        anchors_pt = {
            "center": (cx, cy),
            "node_top": (cx, ys[0]),
            "node_bottom": (cx, ys[1]),
            "node_left": (xs[0], cy),
            "node_right": (xs[2], cy),
        }

    elif k == "micelle":
        r_out = 0.48 * min(w_pt, h_pt)
        r_core = 0.56 * r_out
        ovals.append({"cx": cx, "cy": cy, "rx": r_out, "ry": r_out, "fill": "#EFF6FF", "stroke": c1, "line_width": 1.2, "dashed": True})
        ovals.append({"cx": cx, "cy": cy, "rx": r_core, "ry": r_core, "fill": "#FDE68A", "stroke": "#D97706", "line_width": 1.3})
        # Radial amphiphilic chains around corona
        for deg in range(0, 360, 30):
            rad = math.radians(deg)
            ix, iy = cx + r_core * math.cos(rad), cy + r_core * math.sin(rad)
            ox, oy = cx + r_out * math.cos(rad), cy + r_out * math.sin(rad)
            lines.append({"x0": ix, "y0": iy, "x1": ox, "y1": oy, "color": c1, "line_width": 1.25})
            ovals.append({"cx": ox, "cy": oy, "rx": 3.0, "ry": 3.0, "fill": c2, "stroke": "#FFFFFF", "line_width": 0.5})
        anchors_pt = {
            "core": (cx, cy),
            "corona_top": (cx, cy - r_out),
            "corona_bottom": (cx, cy + r_out),
            "corona_left": (cx - r_out, cy),
            "corona_right": (cx + r_out, cy),
        }

    else:
        # Check open user/Agent custom vector motif registry!
        db = _load_custom_motifs(home)
        custom = (db.get("motifs") or {}).get(k)
        if not custom:
            raise ValueError(
                f"Unknown materials motif '{kind}'. Built-in kinds: {', '.join(MATERIALS_MOTIF_KINDS)}. "
                f"Or register your own via register_custom_motif(kind, spec, anchors=...)."
            )
        sp = custom.get("spec") or {}
        for rc in sp.get("rects") or ():
            rects.append({
                "x0": cx + float(rc.get("x0", -0.5)) * w_pt,
                "y0": cy + float(rc.get("y0", -0.5)) * h_pt,
                "x1": cx + float(rc.get("x1", 0.5)) * w_pt,
                "y1": cy + float(rc.get("y1", 0.5)) * h_pt,
                "fill": normalize_hex_color(rc.get("fill", "#E0F2FE")),
                "stroke": normalize_hex_color(rc.get("stroke", c1)),
                "line_width": float(rc.get("lw", 1.2)),
                "rx": float(rc.get("rx", 0.0)) * min(w_pt, h_pt),
            })
        for ov in sp.get("ovals") or ():
            ovals.append({
                "cx": cx + float(ov.get("cx", 0.0)) * w_pt,
                "cy": cy + float(ov.get("cy", 0.0)) * h_pt,
                "rx": abs(float(ov.get("rx", 0.3))) * w_pt,
                "ry": abs(float(ov.get("ry", 0.3))) * h_pt,
                "fill": normalize_hex_color(ov.get("fill", "#DBEAFE")),
                "stroke": normalize_hex_color(ov.get("stroke", c1)),
                "line_width": float(ov.get("lw", 1.2)),
                "dashed": bool(ov.get("dashed", False)),
            })
        for ln in sp.get("lines") or ():
            lines.append({
                "x0": cx + float(ln.get("x0", -0.5)) * w_pt,
                "y0": cy + float(ln.get("y0", 0.0)) * h_pt,
                "x1": cx + float(ln.get("x1", 0.5)) * w_pt,
                "y1": cy + float(ln.get("y1", 0.0)) * h_pt,
                "color": normalize_hex_color(ln.get("color", c1)),
                "line_width": float(ln.get("lw", 1.4)),
                "dashed": bool(ln.get("dashed", False)),
            })
        for pg in sp.get("polygons") or ():
            pts_abs = [(cx + float(p[0]) * w_pt, cy + float(p[1]) * h_pt) for p in (pg.get("points") or ())]
            if len(pts_abs) >= 3:
                polygons.append({
                    "points": pts_abs,
                    "fill": normalize_hex_color(pg.get("fill", "#E0E7FF")),
                    "stroke": normalize_hex_color(pg.get("stroke", c1)),
                    "line_width": float(pg.get("lw", 1.2)),
                })
        for tx in sp.get("texts") or ():
            texts.append(
                make_vector_text(
                    str(tx.get("text", "")),
                    cx + float(tx.get("x", 0.0)) * w_pt,
                    cy + float(tx.get("y", 0.0)) * h_pt,
                    size=float(tx.get("size", 8.5)),
                    color=normalize_hex_color(tx.get("color", "#0F172A")),
                    bold=bool(tx.get("bold", False)),
                )
            )
        for ak, av in (custom.get("anchors") or {}).items():
            anchors_pt[str(ak)] = (cx + float(av[0]) * w_pt, cy + float(av[1]) * h_pt)

    if label and str(label).strip():
        texts.append(
            make_vector_text(
                str(label).strip(),
                cx,
                y1 + 0.52 * bl,
                size=max(8.0, float(wb.label_size or 10.0) * 0.90),
                color="#0F172A",
                bold=True,
                just="Center",
                auto_chem=True,
            )
        )

    item_name = _unique_motif_name(wb, str(name or k))
    to_back = str(layer or ("bg" if k in ("electrode_slab", "layered_sheet") else "fg")).strip().lower() == "bg"
    item = _VectorDrawingItem(
        rects=rects,
        ovals=ovals,
        polygons=polygons,
        lines=lines,
        texts=texts,
        name=item_name,
        semantic_role="materials_motif",
        meta={},
    )
    # Record both absolute and bbox-normalized anchor ratios so magnetic anchors follow item translation seamlessly
    ix0, iy0, ix1, iy1 = item.bbox()
    iw = max(1.0, ix1 - ix0)
    ih = max(1.0, iy1 - iy0)
    item.meta = {
        "materials_motif": {
            "kind": k,
            "anchors": {ak: [round(pt[0], 2), round(pt[1], 2)] for ak, pt in anchors_pt.items()},
            "anchors_rel": {
                ak: [round((pt[0] - ix0) / iw, 5), round((pt[1] - iy0) / ih, 5)]
                for ak, pt in anchors_pt.items()
            },
        }
    }
    register_canvas_item(wb, item, to_back=to_back)
    return {
        "ok": True,
        "name": item_name,
        "kind": k,
        "anchors": sorted(anchors_pt.keys()),
        "layer": "bg" if to_back else "fg",
    }
