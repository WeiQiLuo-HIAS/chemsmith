"""Universal Magnetic Vertex Snapping & ChemDraw-Grade Alignment/Distribution Engine (v0.8.4).

Delivers the two structural pillars that make ChemDraw indispensable—upgraded for BOTH
human dragging and Agent one-line semantic composition:
1. Universal Magnetic Vertex / Anchor Discovery (`get_object_anchors` & `snap_attach`):
   - Works on EVERY canvas item type: molecules (all atoms + ring centroids + 9 bbox anchors),
     biomed motifs (antibody Fab/Fc/hinge, receptor pocket, pill ends, membrane top/bottom),
     spatial shapes (pocket/surface/cone), boxes/spheres/texts, AND custom user/Agent Vault
     images (computing tight non-transparent alpha contour edge vertices rather than loose
     rectangular whitespace!).
   - Supports snapping one object's anchor flush onto another's anchor (`mode="move_to_anchor"`),
     or drawing a magnetic connecting bond / linker / arrow straight between any two anchors
     (`mode="connect_bond"` / `"connect_arrow"`).
2. Full ChemDraw-Class Alignment & Distribution Suite (`align_items`, `distribute_items`, `align_grid`):
   - 10 alignment modes: `left`, `right`, `center_x`, `top`, `bottom`, `center_y`,
     `ring_center_y`, `ring_center_x`, `arrow_baseline`, `text_baseline`.
   - 4 distribution modes: `horiz_centers`, `vert_centers`, `horiz_gaps` (equal clear whitespace
     regardless of differing molecule widths!), `vert_gaps` (equal vertical breathing room).
   - `align_grid`: Snap any scattered selection into a publication-grade matrix (columns centered,
     rows locked to ring_center_y, uniform clear gaps).
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .advanced_chem import get_item_group
from .surgical import _check_not_locked, _find_small_rings, _resolve_atom_ref
from .top_journal_primitives import make_vector_text, register_canvas_item
from .workbench.canvas import Canvas, _ArrowItem, _ImageItem, _MolItem, _TextItem, _VectorDrawingItem
from .workbench.rich import normalize_hex_color

__all__ = [
    "ALIGN_MODES",
    "DISTRIBUTE_MODES",
    "get_object_anchors",
    "snap_attach",
    "align_items",
    "distribute_items",
    "align_grid",
]

ALIGN_MODES = (
    "left",
    "right",
    "center_x",
    "top",
    "bottom",
    "center_y",
    "ring_center_y",
    "ring_center_x",
    "arrow_baseline",
    "text_baseline",
)

DISTRIBUTE_MODES = (
    "horiz_centers",
    "vert_centers",
    "horiz_gaps",
    "vert_gaps",
)


def _unwrap_item(it: Any) -> Any:
    return getattr(it, "_item", it)


def _item_bbox(it: Any) -> Tuple[float, float, float, float]:
    raw = _unwrap_item(it)
    bb = raw.bbox() if callable(getattr(raw, "bbox", None)) else raw.bbox
    return (float(bb[0]), float(bb[1]), float(bb[2]), float(bb[3]))


def _mol_primary_ring_center(it: Any) -> Tuple[float, float]:
    """Return the centroid of the primary ring (if any), falling back to bbox center."""
    raw = _unwrap_item(it)
    x0, y0, x1, y1 = _item_bbox(raw)
    if getattr(raw, "kind", "") == "mol":
        rings = _find_small_rings(raw.mol)
        if rings:
            best = max(rings, key=lambda r: (len(r) in (5, 6), len(r)))
            cx = sum(float(raw.mol._nodes[nid]["x"]) for nid in best) / float(len(best))
            cy = sum(float(raw.mol._nodes[nid]["y"]) for nid in best) / float(len(best))
            return (cx, cy)
    return (0.5 * (x0 + x1), 0.5 * (y0 + y1))


def _image_contour_edge_anchors(it: _ImageItem) -> Dict[str, Tuple[float, float]]:
    """For a transparent PNG/cutout image, find true tight non-transparent edge contact points."""
    x0, y0, x1, y1 = _item_bbox(it)
    w_pt, h_pt = max(1.0, x1 - x0), max(1.0, y1 - y0)
    cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
    out: Dict[str, Tuple[float, float]] = {}
    img_p = Path(str(getattr(it, "path", "") or ""))
    if not img_p.is_file():
        return out
    try:
        from PIL import Image

        with Image.open(img_p) as im:
            rgba = im.convert("RGBA")
            iw, ih = rgba.size
            if iw < 2 or ih < 2:
                return out
            alpha = rgba.getchannel("A")
            # Sample horizontal centerline for tight left/right non-transparent contact
            mid_y = ih // 2
            row_px = [alpha.getpixel((x, mid_y)) for x in range(iw)]
            nz_x = [x for x, a in enumerate(row_px) if a > 20]
            if nz_x:
                out["contour_left"] = (x0 + (nz_x[0] / float(iw - 1)) * w_pt, cy)
                out["contour_right"] = (x0 + (nz_x[-1] / float(iw - 1)) * w_pt, cy)
            # Sample vertical centerline for tight top/bottom non-transparent contact
            mid_x = iw // 2
            col_px = [alpha.getpixel((mid_x, y)) for y in range(ih)]
            nz_y = [y for y, a in enumerate(col_px) if a > 20]
            if nz_y:
                out["contour_top"] = (cx, y0 + (nz_y[0] / float(ih - 1)) * h_pt)
                out["contour_bottom"] = (cx, y0 + (nz_y[-1] / float(ih - 1)) * h_pt)
    except Exception:
        pass
    return out


def get_object_anchors(wb: Canvas, item_name: str) -> Dict[str, Any]:
    """Return every magnetic vertex/anchor of ANY canvas object in both pt and BL."""
    it = _unwrap_item(wb.get(item_name))
    bl = max(1.0, float(wb.bond_length or 25.2))
    x0, y0, x1, y1 = _item_bbox(it)
    cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)

    anchors_pt: Dict[str, Tuple[float, float]] = {
        "center": (cx, cy),
        "top": (cx, y0),
        "bottom": (cx, y1),
        "left": (x0, cy),
        "right": (x1, cy),
        "top_left": (x0, y0),
        "top_right": (x1, y0),
        "bottom_left": (x0, y1),
        "bottom_right": (x1, y1),
    }

    if isinstance(it, _MolItem) or getattr(it, "kind", "") == "mol":
        rings = _find_small_rings(it.mol)
        for idx_r, r_nodes in enumerate(rings, 1):
            rcx = sum(float(it.mol._nodes[nid]["x"]) for nid in r_nodes) / float(len(r_nodes))
            rcy = sum(float(it.mol._nodes[nid]["y"]) for nid in r_nodes) / float(len(r_nodes))
            anchors_pt[f"R{idx_r}_center"] = (rcx, rcy)
        if rings:
            anchors_pt["ring_center"] = anchors_pt["R1_center"]
        # Expose atom vertices keyed by atom id and semantic extreme handles
        for nid, nd in it.mol._nodes.items():
            anchors_pt[str(nid)] = (float(nd["x"]), float(nd["y"]))
        if it.mol._nodes:
            left_n = min(it.mol._nodes.values(), key=lambda nd: float(nd["x"]))
            right_n = max(it.mol._nodes.values(), key=lambda nd: float(nd["x"]))
            top_n = min(it.mol._nodes.values(), key=lambda nd: float(nd["y"]))
            bot_n = max(it.mol._nodes.values(), key=lambda nd: float(nd["y"]))
            anchors_pt["atom_left"] = (float(left_n["x"]), float(left_n["y"]))
            anchors_pt["atom_right"] = (float(right_n["x"]), float(right_n["y"]))
            anchors_pt["atom_top"] = (float(top_n["x"]), float(top_n["y"]))
            anchors_pt["atom_bottom"] = (float(bot_n["x"]), float(bot_n["y"]))

    elif isinstance(it, _ImageItem) or getattr(it, "kind", "") == "image":
        c_pts = _image_contour_edge_anchors(it)
        anchors_pt.update(c_pts)
        # Prefer tight non-transparent contour contact for left/right/top/bottom when available
        for side_k in ("left", "right", "top", "bottom"):
            if f"contour_{side_k}" in c_pts:
                anchors_pt[side_k] = c_pts[f"contour_{side_k}"]

    elif isinstance(it, _VectorDrawingItem):
        # Expose biomed/spatial named anchors if present in geometry
        bm = it.meta.get("biomed_motif") if isinstance(it.meta, dict) else None
        if isinstance(bm, dict):
            bk = bm.get("kind")
            if bk == "receptor":
                anchors_pt["pocket"] = (cx + 0.22 * (x1 - x0), cy)
            elif bk == "antibody":
                anchors_pt["fab_left"] = (x0, y0)
                anchors_pt["fab_right"] = (x1, y0)
                anchors_pt["fc_bottom"] = (cx, y1)
                anchors_pt["hinge_right"] = (cx + 0.20 * (x1 - x0), cy + 0.08 * (y1 - y0))
        sp = it.meta.get("spatial_shape") if isinstance(it.meta, dict) else None
        if isinstance(sp, dict) and sp.get("kind") == "surface":
            anchors_pt["surface_top"] = (cx, y0)
        for meta_key in ("materials_motif", "labware"):
            mm = it.meta.get(meta_key) if isinstance(it.meta, dict) else None
            if isinstance(mm, dict):
                rel_map = mm.get("anchors_rel")
                if isinstance(rel_map, dict) and rel_map:
                    bw = max(1.0, x1 - x0)
                    bh = max(1.0, y1 - y0)
                    for ak, uv in rel_map.items():
                        if isinstance(uv, (list, tuple)) and len(uv) >= 2:
                            anchors_pt[str(ak)] = (x0 + float(uv[0]) * bw, y0 + float(uv[1]) * bh)
                elif isinstance(mm.get("anchors"), dict):
                    for ak, xy in mm["anchors"].items():
                        if isinstance(xy, (list, tuple)) and len(xy) >= 2:
                            anchors_pt[str(ak)] = (float(xy[0]), float(xy[1]))

    return {
        "ok": True,
        "name": it.name,
        "kind": getattr(it, "kind", ""),
        "anchors_pt": {k: [round(v[0], 2), round(v[1], 2)] for k, v in anchors_pt.items()},
        "anchors_bl": {k: [round(v[0] / bl, 3), round(v[1] / bl, 3)] for k, v in anchors_pt.items()},
    }


def _resolve_anchor_spec(wb: Canvas, spec: Union[str, Dict[str, Any]]) -> Tuple[Any, str, Tuple[float, float]]:
    """Resolve 'item_name:anchor' or {'item': ..., 'anchor': ...} to (item, anchor_name, (x_pt, y_pt))."""
    if isinstance(spec, dict):
        item_nm = str(spec.get("item") or spec.get("name") or spec.get("mol") or "")
        anc_nm = str(spec.get("anchor") or spec.get("site") or "center")
    else:
        s = str(spec or "").strip()
        if ":" in s:
            item_nm, anc_nm = s.split(":", 1)
        else:
            item_nm, anc_nm = s, "center"
    item_nm = item_nm.strip()
    anc_nm = anc_nm.strip() or "center"

    it = _unwrap_item(wb.get(item_nm))
    info = get_object_anchors(wb, item_nm)
    ap = info["anchors_pt"]
    if anc_nm in ap:
        return it, anc_nm, (float(ap[anc_nm][0]), float(ap[anc_nm][1]))
    # Try molecule semantic atom resolver (e.g. 'para', '1', 'C1', 'O')
    if getattr(it, "kind", "") == "mol":
        nid = _resolve_atom_ref(wb, it, it.mol, anc_nm)
        nd = it.mol._nodes[nid]
        return it, nid, (float(nd["x"]), float(nd["y"]))
    raise KeyError(f"Anchor '{anc_nm}' not found on item '{item_nm}'. Available: {sorted(ap.keys())[:16]}")


def _translate_item_or_group(wb: Canvas, item_name: str, dx: float, dy: float, *, respect_groups: bool = True) -> List[str]:
    if respect_groups:
        grp = get_item_group(wb, item_name)
        if grp is not None:
            _, members = grp
            moved: List[str] = []
            for m in members:
                it_m = _unwrap_item(wb.get(m))
                _check_not_locked(it_m)
                it_m.translate(dx, dy)
                moved.append(m)
            return moved
    it = _unwrap_item(wb.get(item_name))
    _check_not_locked(it)
    it.translate(dx, dy)
    return [item_name]


def snap_attach(
    wb: Canvas,
    source: Union[str, Dict[str, Any]],
    target: Union[str, Dict[str, Any]],
    *,
    mode: str = "move_to_anchor",
    gap_bl: float = 0.0,
    offset_bl: Tuple[float, float] = (0.0, 0.0),
    bond_style: str = "solid",
    color: str = "#000000",
    label: Optional[str] = None,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Magnetically snap `source` vertex onto `target` vertex, OR connect them with a crisp bond/linker/arrow.

    Examples:
      - `snap_attach(wb, "drug:left", "prot:pocket", mode="move_to_anchor")`
      - `snap_attach(wb, "m1:bottom", "au_surf:surface_top", mode="move_to_anchor", gap_bl=0.15)`
      - `snap_attach(wb, "mab:fab_right", "payload:atom_left", mode="connect_bond", label="Linker")`
    """
    src_it, src_anc, (sx, sy) = _resolve_anchor_spec(wb, source)
    dst_it, dst_anc, (tx, ty) = _resolve_anchor_spec(wb, target)
    bl = max(1.0, float(wb.bond_length or 25.2))
    m_low = str(mode or "move_to_anchor").strip().lower()

    if m_low in ("move", "move_to_anchor", "snap", "dock"):
        dx = (tx - sx) + float(offset_bl[0]) * bl
        dy = (ty - sy) + float(offset_bl[1]) * bl
        if abs(gap_bl) > 1e-6:
            # Push cleanly along semantic anchor normal when gap_bl is given
            g_pt = float(gap_bl) * bl
            if src_anc in ("left", "atom_left", "contour_left"):
                dx += g_pt
            elif src_anc in ("right", "atom_right", "contour_right"):
                dx -= g_pt
            elif src_anc in ("top", "atom_top", "contour_top"):
                dy += g_pt
            elif src_anc in ("bottom", "atom_bottom", "contour_bottom"):
                dy -= g_pt
        moved = _translate_item_or_group(wb, src_it.name, dx, dy, respect_groups=True)
        return {
            "ok": True,
            "mode": "move_to_anchor",
            "moved": moved,
            "source_anchor": f"{src_it.name}:{src_anc}",
            "target_anchor": f"{dst_it.name}:{dst_anc}",
            "delta_bl": [round(dx / bl, 3), round(dy / bl, 3)],
        }

    if m_low in ("connect_bond", "bond", "linker", "dashed", "connect_arrow", "arrow"):
        col_hex = normalize_hex_color(color)
        is_dashed = (m_low == "dashed") or (str(bond_style or "").lower() in ("dash", "dashed", "dotted", "hbond"))
        lines: List[Dict[str, Any]] = []
        arrows: List[Dict[str, Any]] = []
        texts: List[_TextItem] = []

        if m_low in ("connect_arrow", "arrow"):
            arrows.append(
                {
                    "tail": (sx, sy),
                    "head": (tx, ty),
                    "color": col_hex,
                    "line_width": max(1.2, float(wb.line_width or 1.4)),
                    "dashed": is_dashed,
                }
            )
        else:
            lines.append(
                {
                    "x0": sx,
                    "y0": sy,
                    "x1": tx,
                    "y1": ty,
                    "color": col_hex,
                    "line_width": max(1.3, float(wb.line_width or 1.45)),
                    "dashed": is_dashed,
                }
            )

        if label:
            mx, my = 0.5 * (sx + tx), 0.5 * (sy + ty) - 0.34 * bl
            texts.append(
                make_vector_text(
                    str(label),
                    x=mx,
                    y=my,
                    size=max(8.5, float(wb.caption_size or 10.0) * 0.92),
                    color=col_hex,
                    bold=False,
                )
            )

        conn_name = name or f"snap_{src_it.name}_{dst_it.name}"
        v_item = _VectorDrawingItem(
            lines=lines,
            arrows=arrows,
            texts=texts,
            meta={
                "snap_connector": {
                    "source": f"{src_it.name}:{src_anc}",
                    "target": f"{dst_it.name}:{dst_anc}",
                    "mode": m_low,
                }
            },
            name=conn_name,
            semantic_role="snap_connector",
        )
        register_canvas_item(wb, v_item)
        return {
            "ok": True,
            "mode": m_low,
            "name": v_item.name,
            "source_anchor": f"{src_it.name}:{src_anc}",
            "target_anchor": f"{dst_it.name}:{dst_anc}",
        }

    raise ValueError(f"Unknown snap_attach mode {mode!r}. Use 'move_to_anchor', 'connect_bond', 'dashed', or 'connect_arrow'.")


def align_items(
    wb: Canvas,
    names: Sequence[str],
    *,
    mode: str = "center_y",
    reference: str = "first",
) -> Dict[str, Any]:
    """ChemDraw-grade multi-object alignment across 10 geometric & chemical baselines."""
    m_low = str(mode or "center_y").strip().lower().replace("-", "_")
    aliases = {
        "cx": "center_x",
        "cy": "center_y",
        "ring_y": "ring_center_y",
        "ring_x": "ring_center_x",
        "arrow_y": "arrow_baseline",
        "baseline": "text_baseline",
    }
    m_low = aliases.get(m_low, m_low)
    if m_low not in ALIGN_MODES:
        raise ValueError(f"Unknown align mode {mode!r}. Choices: {', '.join(ALIGN_MODES)}")

    items = [_unwrap_item(wb.get(str(n))) for n in names]
    if len(items) < 2:
        raise ValueError("align_items requires at least 2 items.")

    bbs = [_item_bbox(it) for it in items]
    ring_cs = [_mol_primary_ring_center(it) for it in items]

    def _ref_val(vals: List[float], prefer: str = "avg") -> float:
        if reference == "first":
            return vals[0]
        if reference == "last":
            return vals[-1]
        if prefer == "min":
            return min(vals)
        if prefer == "max":
            return max(vals)
        return sum(vals) / float(len(vals))

    # Determine target line coordinate
    moved_log: Dict[str, List[float]] = {}
    bl = max(1.0, float(wb.bond_length or 25.2))

    if m_low == "left":
        target = min(b[0] for b in bbs) if reference == "bounds" else _ref_val([b[0] for b in bbs], "min")
        for it, b in zip(items, bbs):
            dx = target - b[0]
            if abs(dx) > 1e-4:
                _check_not_locked(it)
                it.translate(dx, 0.0)
                moved_log[it.name] = [round(dx / bl, 3), 0.0]
    elif m_low == "right":
        target = max(b[2] for b in bbs) if reference == "bounds" else _ref_val([b[2] for b in bbs], "max")
        for it, b in zip(items, bbs):
            dx = target - b[2]
            if abs(dx) > 1e-4:
                _check_not_locked(it)
                it.translate(dx, 0.0)
                moved_log[it.name] = [round(dx / bl, 3), 0.0]
    elif m_low == "center_x":
        cxs = [0.5 * (b[0] + b[2]) for b in bbs]
        target = _ref_val(cxs)
        for it, cx in zip(items, cxs):
            dx = target - cx
            if abs(dx) > 1e-4:
                _check_not_locked(it)
                it.translate(dx, 0.0)
                moved_log[it.name] = [round(dx / bl, 3), 0.0]
    elif m_low == "top":
        target = min(b[1] for b in bbs) if reference == "bounds" else _ref_val([b[1] for b in bbs], "min")
        for it, b in zip(items, bbs):
            dy = target - b[1]
            if abs(dy) > 1e-4:
                _check_not_locked(it)
                it.translate(0.0, dy)
                moved_log[it.name] = [0.0, round(dy / bl, 3)]
    elif m_low in ("bottom", "text_baseline"):
        target = max(b[3] for b in bbs) if reference == "bounds" else _ref_val([b[3] for b in bbs], "max")
        for it, b in zip(items, bbs):
            dy = target - b[3]
            if abs(dy) > 1e-4:
                _check_not_locked(it)
                it.translate(0.0, dy)
                moved_log[it.name] = [0.0, round(dy / bl, 3)]
    elif m_low == "center_y":
        cys = [0.5 * (b[1] + b[3]) for b in bbs]
        target = _ref_val(cys)
        for it, cy in zip(items, cys):
            dy = target - cy
            if abs(dy) > 1e-4:
                _check_not_locked(it)
                it.translate(0.0, dy)
                moved_log[it.name] = [0.0, round(dy / bl, 3)]
    elif m_low == "ring_center_y":
        rcys = [rc[1] for rc in ring_cs]
        target = _ref_val(rcys)
        for it, rcy in zip(items, rcys):
            dy = target - rcy
            if abs(dy) > 1e-4:
                _check_not_locked(it)
                it.translate(0.0, dy)
                moved_log[it.name] = [0.0, round(dy / bl, 3)]
    elif m_low == "ring_center_x":
        rcxs = [rc[0] for rc in ring_cs]
        target = _ref_val(rcxs)
        for it, rcx in zip(items, rcxs):
            dx = target - rcx
            if abs(dx) > 1e-4:
                _check_not_locked(it)
                it.translate(dx, 0.0)
                moved_log[it.name] = [round(dx / bl, 3), 0.0]
    elif m_low == "arrow_baseline":
        # Prefer any arrow's shaft y as baseline; fallback to first molecule's ring_center_y
        arr_ys = [0.5 * (float(it.start[1]) + float(it.end[1])) for it in items if isinstance(it, _ArrowItem)]
        if arr_ys:
            target = arr_ys[0]
        else:
            target = ring_cs[0][1]
        for it, rc in zip(items, ring_cs):
            cur_y = 0.5 * (float(it.start[1]) + float(it.end[1])) if isinstance(it, _ArrowItem) else rc[1]
            dy = target - cur_y
            if abs(dy) > 1e-4:
                _check_not_locked(it)
                it.translate(0.0, dy)
                moved_log[it.name] = [0.0, round(dy / bl, 3)]

    return {"ok": True, "mode": m_low, "aligned_count": len(items), "moved": moved_log}


def distribute_items(
    wb: Canvas,
    names: Sequence[str],
    *,
    mode: str = "horiz_gaps",
    gap_bl: Optional[float] = None,
) -> Dict[str, Any]:
    """ChemDraw-grade horizontal/vertical distribution by centers OR uniform clear whitespace gaps."""
    m_low = str(mode or "horiz_gaps").strip().lower().replace("-", "_")
    if m_low not in DISTRIBUTE_MODES:
        raise ValueError(f"Unknown distribute mode {mode!r}. Choices: {', '.join(DISTRIBUTE_MODES)}")

    items = [_unwrap_item(wb.get(str(n))) for n in names]
    if len(items) < 2:
        raise ValueError("distribute_items requires at least 2 items.")

    bl = max(1.0, float(wb.bond_length or 25.2))
    is_horiz = m_low.startswith("horiz")
    # Sort naturally along distribution axis
    pairs = sorted([(it, _item_bbox(it)) for it in items], key=lambda p: (0.5 * (p[1][0] + p[1][2])) if is_horiz else (0.5 * (p[1][1] + p[1][3])))

    moved_log: Dict[str, List[float]] = {}

    if m_low == "horiz_centers":
        if len(pairs) < 3 and gap_bl is None:
            return {"ok": True, "mode": m_low, "moved": {}}
        c0 = 0.5 * (pairs[0][1][0] + pairs[0][1][2])
        c_last = 0.5 * (pairs[-1][1][0] + pairs[-1][1][2])
        step = float(gap_bl) * bl if gap_bl is not None else (c_last - c0) / float(len(pairs) - 1)
        for idx, (it, bb) in enumerate(pairs):
            if idx == 0:
                continue
            cur_c = 0.5 * (bb[0] + bb[2])
            dx = (c0 + idx * step) - cur_c
            if abs(dx) > 1e-4:
                _check_not_locked(it)
                it.translate(dx, 0.0)
                moved_log[it.name] = [round(dx / bl, 3), 0.0]
    elif m_low == "vert_centers":
        if len(pairs) < 3 and gap_bl is None:
            return {"ok": True, "mode": m_low, "moved": {}}
        c0 = 0.5 * (pairs[0][1][1] + pairs[0][1][3])
        c_last = 0.5 * (pairs[-1][1][1] + pairs[-1][1][3])
        step = float(gap_bl) * bl if gap_bl is not None else (c_last - c0) / float(len(pairs) - 1)
        for idx, (it, bb) in enumerate(pairs):
            if idx == 0:
                continue
            cur_c = 0.5 * (bb[1] + bb[3])
            dy = (c0 + idx * step) - cur_c
            if abs(dy) > 1e-4:
                _check_not_locked(it)
                it.translate(0.0, dy)
                moved_log[it.name] = [0.0, round(dy / bl, 3)]
    elif m_low == "horiz_gaps":
        total_w = sum(bb[2] - bb[0] for _, bb in pairs)
        span = pairs[-1][1][2] - pairs[0][1][0]
        eff_gap = float(gap_bl) * bl if gap_bl is not None else (span - total_w) / float(len(pairs) - 1)
        cursor_x = pairs[0][1][2] + eff_gap
        for idx in range(1, len(pairs)):
            it, bb = pairs[idx]
            dx = cursor_x - bb[0]
            if abs(dx) > 1e-4:
                _check_not_locked(it)
                it.translate(dx, 0.0)
                moved_log[it.name] = [round(dx / bl, 3), 0.0]
            cursor_x += (bb[2] - bb[0]) + eff_gap
    elif m_low == "vert_gaps":
        total_h = sum(bb[3] - bb[1] for _, bb in pairs)
        span = pairs[-1][1][3] - pairs[0][1][1]
        eff_gap = float(gap_bl) * bl if gap_bl is not None else (span - total_h) / float(len(pairs) - 1)
        cursor_y = pairs[0][1][3] + eff_gap
        for idx in range(1, len(pairs)):
            it, bb = pairs[idx]
            dy = cursor_y - bb[1]
            if abs(dy) > 1e-4:
                _check_not_locked(it)
                it.translate(0.0, dy)
                moved_log[it.name] = [0.0, round(dy / bl, 3)]
            cursor_y += (bb[3] - bb[1]) + eff_gap

    return {"ok": True, "mode": m_low, "count": len(pairs), "moved": moved_log}


def align_grid(
    wb: Canvas,
    names: Sequence[str],
    *,
    cols: int = 3,
    col_gap_bl: float = 1.8,
    row_gap_bl: float = 1.6,
    row_align: str = "ring_center_y",
) -> Dict[str, Any]:
    """Arrange any scattered items into a crisp ChemDraw publication grid (centered cols, ring-aligned rows)."""
    items = [_unwrap_item(wb.get(str(n))) for n in names]
    if len(items) < 2:
        raise ValueError("align_grid requires at least 2 items.")

    bl = max(1.0, float(wb.bond_length or 25.2))
    eff_cols = max(1, int(cols))
    bbs = [_item_bbox(it) for it in items]
    origin_x = min(b[0] for b in bbs)
    origin_y = min(b[1] for b in bbs)

    n_rows = (len(items) + eff_cols - 1) // eff_cols
    col_widths = [0.0] * eff_cols
    row_heights = [0.0] * n_rows
    for idx, b in enumerate(bbs):
        r, c = divmod(idx, eff_cols)
        col_widths[c] = max(col_widths[c], b[2] - b[0])
        row_heights[r] = max(row_heights[r], b[3] - b[1])

    col_lefts = [origin_x]
    for c in range(1, eff_cols):
        col_lefts.append(col_lefts[-1] + col_widths[c - 1] + float(col_gap_bl) * bl)
    row_tops = [origin_y]
    for r in range(1, n_rows):
        row_tops.append(row_tops[-1] + row_heights[r - 1] + float(row_gap_bl) * bl)

    for idx, (it, b) in enumerate(zip(items, bbs)):
        r, c = divmod(idx, eff_cols)
        _check_not_locked(it)
        target_cx = col_lefts[c] + 0.5 * col_widths[c]
        target_cy = row_tops[r] + 0.5 * row_heights[r]
        cur_cx = 0.5 * (b[0] + b[2])
        cur_cy = _mol_primary_ring_center(it)[1] if row_align == "ring_center_y" else 0.5 * (b[1] + b[3])
        it.translate(target_cx - cur_cx, target_cy - cur_cy)

    return {
        "ok": True,
        "count": len(items),
        "cols": eff_cols,
        "rows": n_rows,
        "row_align": row_align,
    }
