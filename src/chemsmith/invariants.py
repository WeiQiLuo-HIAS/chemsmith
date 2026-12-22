"""Hard Physical & Chemical Invariants Guard + Physical Facts Lens for ChemSmith Pro.

Design principles:
- Deterministic code enforces objective chemical & geometric physics (verticality, bond-length
  consistency, valence/hydrogen conservation, ring-outside charge placement, frame containment).
- Code never acts as a rigid aesthetic judge; instead it surfaces exact physical measurements
  (real printed font pt at A4/16:9, relative molecule scale vs book baseline, void emptiness,
  out-of-palette colors respecting explicit overrides) plus zoomed-in HD crops of flagged
  molecules so AI models and humans see truth clearly rather than squinting at thumbnails.
"""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

__all__ = [
    "enforce_vertical_bonds",
    "audit_molecule_invariants",
    "audit_canvas_invariants",
    "measure_physical_facts",
    "generate_molecule_zoom_crops",
]

# Standard physical target display widths (pt): A4 printable body ~15.0 cm, 16:9 slide ~25.4 cm
_TARGET_WIDTH_PT = {
    "paper": 425.2,
    "thesis": 425.2,
    "thesis_a4": 425.2,
    "acs": 240.0,
    "acs_1996": 240.0,
    "nature": 252.0,
    "slide": 720.0,
    "slide_16_9": 720.0,
}

_MIN_READABLE_PT = {
    "paper": 6.0,
    "thesis": 6.0,
    "thesis_a4": 6.0,
    "acs": 5.5,
    "acs_1996": 5.5,
    "nature": 5.5,
    "slide": 11.0,
    "slide_16_9": 11.0,
}

_SIMPLE_HYDRIDE_RE = re.compile(r"^(H?)([CNOS])(H?)(\d*)$")
_NORMAL_VALENCE = {"C": 4, "N": 3, "O": 2, "S": 2}
_SUBSCRIPT_MAP = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def _bond_order_num(bd: Dict[str, Any]) -> float:
    raw = bd.get("order", 1)
    if isinstance(raw, (int, float)):
        return float(raw)
    s = str(raw or "1").strip().lower()
    if s in ("1", "single"):
        return 1.0
    if s in ("2", "double"):
        return 2.0
    if s in ("3", "triple"):
        return 3.0
    if s in ("1.5", "aromatic", "delocalized"):
        return 1.5
    try:
        return float(s)
    except Exception:
        return 1.0


def _build_adj(wb_mol: Any) -> Dict[str, List[Tuple[str, Dict[str, Any]]]]:
    adj: Dict[str, List[Tuple[str, Dict[str, Any]]]] = {nid: [] for nid in (wb_mol._nodes or {})}
    for bd in (wb_mol._bonds or []):
        u = bd.get("b") or bd.get("u")
        v = bd.get("e") or bd.get("v")
        if u in adj and v in adj:
            adj[u].append((v, bd))
            adj[v].append((u, bd))
    return adj


def _point_in_poly(px: float, py: float, poly: Sequence[Tuple[float, float]]) -> bool:
    n = len(poly)
    if n < 3:
        return False
    inside = False
    j = n - 1
    for i in range(n):
        xi, yi = poly[i]
        xj, yj = poly[j]
        if ((yi > py) != (yj > py)) and (px < (xj - xi) * (py - yi) / ((yj - yi) or 1e-12) + xi):
            inside = not inside
        j = i
    return inside


def _find_small_rings(adj: Dict[str, List[Tuple[str, Dict[str, Any]]]]) -> List[List[str]]:
    """Find fundamental 3..8-membered rings cleanly without RDKit dependency."""
    rings: List[List[str]] = []
    seen_sets: set[frozenset[str]] = set()
    nodes = list(adj.keys())
    for start in nodes:
        if len(adj[start]) < 2:
            continue
        stack: List[Tuple[str, List[str]]] = [(start, [start])]
        while stack:
            cur, path = stack.pop()
            if len(path) > 7:
                continue
            for nxt, _ in adj[cur]:
                if nxt == start and len(path) >= 3:
                    key = frozenset(path)
                    if key not in seen_sets:
                        seen_sets.add(key)
                        rings.append(list(path))
                elif nxt not in path and nxt > start:
                    stack.append((nxt, path + [nxt]))
    return rings


def enforce_vertical_bonds(wb_mol: Any, *, tol_deg: float = 8.0) -> int:
    """Snap near-vertical terminal bonds (e.g. axial sugar substituents) to exact 90.0 deg.

    Preserves exact bond length and never distorts ring atoms.
    """
    nodes = wb_mol._nodes or {}
    adj = _build_adj(wb_mol)
    fixed = 0
    for nid, nbrs in adj.items():
        if len(nbrs) != 1:
            continue
        parent_id, _ = nbrs[0]
        if len(adj.get(parent_id, ())) < 2:
            continue
        pu, pv = nodes.get(parent_id), nodes.get(nid)
        if not pu or not pv:
            continue
        dx = float(pv["x"]) - float(pu["x"])
        dy = float(pv["y"]) - float(pu["y"])
        dist = math.hypot(dx, dy)
        if dist < 1e-3:
            continue
        # Deviation from pure vertical (dx == 0)
        dev_deg = math.degrees(math.atan2(abs(dx), abs(dy)))
        if 0.08 < dev_deg <= float(tol_deg):
            sign_y = 1.0 if dy >= 0.0 else -1.0
            pv["x"] = round(float(pu["x"]), 4)
            pv["y"] = round(float(pu["y"]) + sign_y * dist, 4)
            fixed += 1
    return fixed


def _parse_explicit_hydride(label: str) -> Optional[Tuple[str, int]]:
    """Parse simple neutral C/N/O/S hydride labels such as CH, CH2, CH3, H2C, NH, OH."""
    s = str(label or "").strip().translate(_SUBSCRIPT_MAP)
    if not s or any(ch in s for ch in ("+", "-", "•", "·", "*", "(", ")", "[", "]", " ", "/")):
        return None
    m = _SIMPLE_HYDRIDE_RE.match(s)
    if not m:
        return None
    pre_h, elem, post_h, num_s = m.groups()
    if pre_h and post_h:
        return None
    if pre_h:
        h_cnt = int(num_s) if num_s else 1
        return (elem, h_cnt)
    if post_h:
        h_cnt = int(num_s) if num_s else 1
        return (elem, h_cnt)
    return None


def audit_molecule_invariants(wb_mol: Any, mol_name: str = "mol") -> List[Dict[str, Any]]:
    """Run objective chemical & geometric invariant checks on a single workbench Mol."""
    issues: List[Dict[str, Any]] = []
    nodes = wb_mol._nodes or {}
    bonds = wb_mol._bonds or []
    bl = max(1.0, float(getattr(wb_mol, "bond_length", 14.4) or 14.4))
    adj = _build_adj(wb_mol)

    # 1. Existing RDKit/topology valence violations
    try:
        for ve in wb_mol.check_valences():
            issues.append(
                {
                    "kind": "valence_error",
                    "severity": "error",
                    "mol": mol_name,
                    "node_id": ve.get("node_id"),
                    "message": ve.get("message") or f"{mol_name} 存在化合价异常",
                }
            )
    except Exception:
        pass

    # 2. Explicit CH/CH2/CH3/NH/OH hydrogen conservation check (catches CH vs CH2 typos)
    for nid, nd in nodes.items():
        if nd.get("charge") or nd.get("radical"):
            continue
        lbl = str(nd.get("label") or "").strip()
        parsed = _parse_explicit_hydride(lbl)
        if not parsed:
            continue
        elem, h_cnt = parsed
        # Skip contracted multi-carbon abbreviations like CH2Ph (already filtered by regex)
        expected_v = _NORMAL_VALENCE.get(elem)
        if expected_v is None:
            continue
        bond_sum = sum(_bond_order_num(bd) for _, bd in adj.get(nid, ()))
        if bond_sum <= 0:
            continue
        total_v = bond_sum + h_cnt
        if abs(total_v - expected_v) > 0.25:
            want_h = max(0, int(round(expected_v - bond_sum)))
            want_lbl = f"{elem}H{want_h}" if want_h > 1 else (f"{elem}H" if want_h == 1 else elem)
            issues.append(
                {
                    "kind": "hydrogen_mismatch",
                    "severity": "error",
                    "mol": mol_name,
                    "node_id": nid,
                    "label": lbl,
                    "expected_label": want_lbl,
                    "message": f"{mol_name} 原子 {lbl} 氢数与成键数不守恒（按连接键应为 {want_lbl}）",
                }
            )

    # 3. Single-bond & C-H length consistency + tilted near-vertical terminal bonds
    for idx, bd in enumerate(bonds):
        u = bd.get("b") or bd.get("u")
        v = bd.get("e") or bd.get("v")
        nu, nv = nodes.get(u), nodes.get(v)
        if not nu or not nv:
            continue
        dist = math.hypot(float(nv["x"]) - float(nu["x"]), float(nv["y"]) - float(nu["y"]))
        ratio = dist / bl
        order_n = _bond_order_num(bd)
        if order_n <= 1.5 and (ratio < 0.72 or ratio > 1.38):
            # Ignore long bridging/coordination bonds between ring atoms of polycycles
            is_terminal = len(adj.get(u, ())) == 1 or len(adj.get(v, ())) == 1
            if is_terminal or ratio < 0.62:
                issues.append(
                    {
                        "kind": "bond_length_anomaly",
                        "severity": "warning",
                        "mol": mol_name,
                        "bond_idx": idx,
                        "ratio": round(ratio, 2),
                        "message": f"{mol_name} 存在异常键长（{ratio:.2f}× 基准键长，正常应接近 1.00×）",
                    }
                )
        # Tilted near-vertical terminal bond check (1.5..7.5 deg off strict 90 deg)
        if len(adj.get(u, ())) == 1 or len(adj.get(v, ())) == 1:
            dx = abs(float(nv["x"]) - float(nu["x"]))
            dy = abs(float(nv["y"]) - float(nu["y"]))
            if dist > 1e-3:
                dev_deg = math.degrees(math.atan2(dx, dy))
                if 1.5 <= dev_deg <= 7.5:
                    issues.append(
                        {
                            "kind": "tilted_vertical_bond",
                            "severity": "warning",
                            "mol": mol_name,
                            "bond_idx": idx,
                            "tilt_deg": round(dev_deg, 1),
                            "message": f"{mol_name} 有直立键偏斜 {dev_deg:.1f}°（应严格 90° 垂直）",
                        }
                    )

    # 4. Charge / radical inside ring polygon check
    rings = _find_small_rings(adj)
    if rings:
        ring_polys = [
            [(float(nodes[r]["x"]), float(nodes[r]["y"])) for r in ring if r in nodes]
            for ring in rings
        ]
        for nid, nd in nodes.items():
            if not (nd.get("charge") or nd.get("radical")):
                continue
            off = nd.get("charge_offset") or nd.get("radical_offset")
            if isinstance(off, (list, tuple)) and len(off) == 2:
                cx = float(nd["x"]) + float(off[0])
                cy = float(nd["y"]) + float(off[1])
                for poly in ring_polys:
                    if _point_in_poly(cx, cy, poly):
                        issues.append(
                            {
                                "kind": "charge_inside_ring",
                                "severity": "warning",
                                "mol": mol_name,
                                "node_id": nid,
                                "message": f"{mol_name} 电荷或自由基符号落入环内部",
                            }
                        )
                        break

    return issues


def audit_canvas_invariants(wb: Any) -> List[Dict[str, Any]]:
    """Audit objective invariants across all molecules, spheres, and frame limits on a Workbench Canvas."""
    issues: List[Dict[str, Any]] = []
    mol_items = [it for it in (wb._items or []) if getattr(it, "kind", "") == "mol"]
    sphere_items = [it for it in (wb._items or []) if getattr(it, "kind", "") == "sphere"]

    for it in mol_items:
        iname = it.name or it.item_id or "mol"
        issues.extend(audit_molecule_invariants(it.mol, iname))

    # Frame containment check when an explicit locking frame is active
    fw = getattr(wb, "frame_width_pt", None)
    fh = getattr(wb, "frame_height_pt", None)
    if (fw or fh) and (wb._items or []):
        all_boxes = [it.bbox() for it in wb._items]
        min_x = min(b[0] for b in all_boxes)
        min_y = min(b[1] for b in all_boxes)
        max_x = max(b[2] for b in all_boxes)
        max_y = max(b[3] for b in all_boxes)
        if fw and (max_x - min_x) > float(fw) + 1.5:
            issues.append(
                {
                    "kind": "frame_overflow_x",
                    "severity": "error",
                    "message": f"画面内容总宽 {max_x - min_x:.1f} pt 超出限位框宽度 {float(fw):.1f} pt",
                }
            )
        if fh and (max_y - min_y) > float(fh) + 1.5:
            issues.append(
                {
                    "kind": "frame_overflow_y",
                    "severity": "error",
                    "message": f"画面内容总高 {max_y - min_y:.1f} pt 超出限位框高度 {float(fh):.1f} pt",
                }
            )

    # 3D sphere overlapping adjacent non-owner molecule bonds
    for sp in sphere_items:
        sx0, sy0, sx1, sy1 = sp.bbox()
        sp_name = sp.name or sp.item_id or "sphere"
        for mit in mol_items:
            mx0, my0, mx1, my1 = mit.bbox()
            if sx1 <= mx0 or sx0 >= mx1 or sy1 <= my0 or sy0 >= my1:
                continue
            # Check actual bond segment intersection with sphere core box (shrunk 15%)
            pad_x = 0.15 * (sx1 - sx0)
            pad_y = 0.15 * (sy1 - sy0)
            cx0, cy0, cx1, cy1 = sx0 + pad_x, sy0 + pad_y, sx1 - pad_x, sy1 - pad_y
            nodes = mit.mol._nodes or {}
            hit = False
            for bd in (mit.mol._bonds or []):
                nu = nodes.get(bd.get("b") or bd.get("u"))
                nv = nodes.get(bd.get("e") or bd.get("v"))
                if not nu or not nv:
                    continue
                mx = 0.5 * (float(nu["x"]) + float(nv["x"]))
                my = 0.5 * (float(nu["y"]) + float(nv["y"]))
                if cx0 <= mx <= cx1 and cy0 <= my <= cy1:
                    hit = True
                    break
            if hit:
                issues.append(
                    {
                        "kind": "sphere_bond_overlap",
                        "severity": "warning",
                        "mol": mit.name or mit.item_id,
                        "message": f"立体球图元 {sp_name} 压到分子 {mit.name or mit.item_id} 的化学键",
                    }
                )

    return issues


def _collect_canvas_colors(wb: Any) -> List[Tuple[str, str]]:
    """Collect (item_name, hex_color) pairs from non-override items on canvas."""
    out: List[Tuple[str, str]] = []
    for it in (wb._items or []):
        # Respect Figma-style explicit per-item style overrides
        if getattr(it, "style_override", None):
            continue
        iname = str(it.name or it.item_id or it.kind)
        for attr in ("color", "fill", "border", "stroke"):
            val = getattr(it, attr, None)
            if isinstance(val, str) and val.startswith("#") and len(val) in (4, 7):
                out.append((iname, val.upper()))
        if getattr(it, "kind", "") == "mol":
            for nd in (it.mol._nodes or {}).values():
                c = nd.get("color")
                if isinstance(c, str) and c.startswith("#"):
                    out.append((iname, c.upper()))
            for bd in (it.mol._bonds or []):
                c = bd.get("color")
                if isinstance(c, str) and c.startswith("#"):
                    out.append((iname, c.upper()))
    return out


def generate_molecule_zoom_crops(
    wb: Any,
    mol_names: Sequence[str],
    out_dir: Path,
    *,
    scale_px_per_pt: float = 4.0,
) -> List[Dict[str, Any]]:
    """Render high-resolution zoomed PNG crops of specific molecules for clear inspection."""
    from .canvas.vector_doc import cdxml_text_to_vector_doc
    from .render.png_renderer import render_png

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    target_set = set(mol_names)
    crops: List[Dict[str, Any]] = []
    if not target_set:
        return crops

    all_boxes = [it.bbox() for it in (wb._items or [])]
    if not all_boxes:
        return crops
    bl = max(1.0, float(getattr(wb, "bond_length", 14.4) or 14.4))
    wb_min_x = min(b[0] for b in all_boxes)
    wb_min_y = min(b[1] for b in all_boxes)
    margin_pt = 16.0
    fw = max(180.0, (max(b[2] for b in all_boxes) - wb_min_x) + 2.0 * margin_pt)
    fh = max(120.0, (max(b[3] for b in all_boxes) - wb_min_y) + 2.0 * margin_pt)
    xml_txt, _, _, _ = wb._build_cdxml(
        margin_pt=margin_pt,
        frame_width_pt=fw,
        frame_height_pt=fh,
        white_frame=True,
        center_in_frame=False,
    )
    vdoc = cdxml_text_to_vector_doc(xml_txt, pad=4.0)
    full_w_pt = max(60.0, float(vdoc.width))
    full_w_px = int(min(3600, max(1200, round(full_w_pt * scale_px_per_pt))))
    full_tmp = out_dir / "_full_inspect_tmp.png"
    try:
        render_png(vdoc, full_tmp, width_px=full_w_px, transparent=False)
        from PIL import Image

        with Image.open(full_tmp) as im:
            im_w, im_h = im.size
            px_per_pt = im_w / max(1.0, float(vdoc.width))
            off_x = margin_pt - wb_min_x
            off_y = margin_pt - wb_min_y
            for it in (wb._items or []):
                if getattr(it, "kind", "") != "mol":
                    continue
                iname = str(it.name or it.item_id or "")
                if iname not in target_set:
                    continue
                bx0, by0, bx1, by1 = it.bbox()
                pad = 0.85 * bl
                px0 = max(0, int(round((bx0 + off_x - pad) * px_per_pt)))
                py0 = max(0, int(round((by0 + off_y - pad) * px_per_pt)))
                px1 = min(im_w, int(round((bx1 + off_x + pad) * px_per_pt)))
                py1 = min(im_h, int(round((by1 + off_y + pad) * px_per_pt)))
                if px1 - px0 < 16 or py1 - py0 < 16:
                    continue
                safe = re.sub(r"[^A-Za-z0-9_-]+", "_", iname).strip("_") or "mol"
                crop_path = out_dir / f"zoom_{safe}.png"
                im.crop((px0, py0, px1, py1)).save(crop_path)
                crops.append({"mol": iname, "crop_png": str(crop_path.resolve())})
    finally:
        full_tmp.unlink(missing_ok=True)
    return crops


def measure_physical_facts(
    wb: Any,
    *,
    book_style: Optional[Dict[str, Any]] = None,
    out_crops_dir: Optional[Path] = None,
    generate_crops: bool = False,
) -> Dict[str, Any]:
    """Compute objective physical metrics + invariant alerts + optional zoomed molecule crops."""
    preset = str(getattr(wb, "preset", "paper") or "paper").strip().lower()
    bl = max(1.0, float(getattr(wb, "bond_length", 14.4) or 14.4))
    label_pt = float(getattr(wb, "label_size", 10.0) or 10.0)
    caption_pt = float(getattr(wb, "caption_size", 10.0) or 10.0)
    fw = getattr(wb, "frame_width_pt", None)

    items = list(wb._items or [])
    if items:
        boxes = [it.bbox() for it in items]
        min_x = min(b[0] for b in boxes)
        min_y = min(b[1] for b in boxes)
        max_x = max(b[2] for b in boxes)
        max_y = max(b[3] for b in boxes)
        content_w = max(1.0, max_x - min_x)
        content_h = max(1.0, max_y - min_y)
    else:
        min_x = min_y = 0.0
        content_w = content_h = 0.0

    # Real printed / projected width calculation
    effective_w = max(content_w, float(fw)) if fw else content_w
    target_w = _TARGET_WIDTH_PT.get(preset, 425.2)
    scale_to_target = min(1.0, target_w / effective_w) if effective_w > 1.0 else 1.0

    # Minimum font size actually present on canvas
    font_sizes: List[float] = [label_pt, caption_pt]
    for it in items:
        sz = getattr(it, "size", None)
        if isinstance(sz, (int, float)) and sz > 0:
            font_sizes.append(float(sz))
    min_raw_font_pt = min(font_sizes) if font_sizes else label_pt
    min_print_font_pt = round(min_raw_font_pt * scale_to_target, 2)
    min_readable = _MIN_READABLE_PT.get(preset, 6.0)

    # Hard invariant audit
    issues = audit_canvas_invariants(wb)
    if items and min_print_font_pt < min_readable:
        issues.append(
            {
                "kind": "small_print_font",
                "severity": "warning",
                "min_print_font_pt": min_print_font_pt,
                "recommended_min_pt": min_readable,
                "message": f"按目标幅宽缩放后最小字号仅 {min_print_font_pt:.1f} pt（建议不低于 {min_readable:.1f} pt）",
            }
        )

    # Book style relative scale & palette check (respecting doc-level & item-level overrides)
    scale_ratio_vs_book: Optional[float] = None
    out_of_palette: List[Dict[str, str]] = []
    doc_overrides = set((getattr(wb, "metadata", None) or {}).get("style_override_fields") or [])
    if isinstance(book_style, dict) and book_style:
        base_bl = float(book_style.get("bond_length") or 0.0)
        base_fw = float(book_style.get("frame_width_pt") or 0.0)
        if base_bl > 0:
            cur_eff_scale = (bl / max(effective_w, 1.0)) if (base_fw > 0 and effective_w > 0) else bl
            base_eff_scale = (base_bl / base_fw) if (base_fw > 0 and effective_w > 0) else base_bl
            if base_eff_scale > 0:
                scale_ratio_vs_book = round(cur_eff_scale / base_eff_scale, 2)
                if "scale" not in doc_overrides and (scale_ratio_vs_book < 0.92 or scale_ratio_vs_book > 1.08):
                    issues.append(
                        {
                            "kind": "book_scale_drift",
                            "severity": "warning",
                            "scale_ratio": scale_ratio_vs_book,
                            "message": f"分子相对画册基准尺码为 {scale_ratio_vs_book:.2f}×（偏离基准超过 8%）",
                        }
                    )
        allowed_pal = {str(c).upper() for c in (book_style.get("allowed_palette") or []) if c}
        allowed_pal.update({"#000000", "#FFFFFF", "#FFF", "#000"})
        if allowed_pal and "palette" not in doc_overrides:
            seen_bad: set[str] = set()
            for iname, col in _collect_canvas_colors(wb):
                if col not in allowed_pal and col not in seen_bad:
                    seen_bad.add(col)
                    out_of_palette.append({"item": iname, "color": col})
            if out_of_palette:
                issues.append(
                    {
                        "kind": "out_of_palette_color",
                        "severity": "warning",
                        "colors": out_of_palette,
                        "message": f"出现画册克制色板之外的颜色：{', '.join(x['color'] for x in out_of_palette[:4])}",
                    }
                )

    # Empty void check: compare largest horizontal/vertical blank margin against median molecule footprint
    mol_boxes = [it.bbox() for it in items if getattr(it, "kind", "") == "mol"]
    void_can_fit_mol = False
    if len(mol_boxes) >= 2 and content_w > 1.0 and content_h > 1.0:
        med_mw = sorted(b[2] - b[0] for b in mol_boxes)[len(mol_boxes) // 2]
        med_mh = sorted(b[3] - b[1] for b in mol_boxes)[len(mol_boxes) // 2]
        occupied_area = sum(max(0.0, (b[2] - b[0]) * (b[3] - b[1])) for b in [it.bbox() for it in items])
        total_area = content_w * content_h
        free_area = max(0.0, total_area - occupied_area)
        if med_mw * med_mh > 1.0 and free_area > 3.2 * (med_mw * med_mh) and (free_area / total_area) > 0.68:
            void_can_fit_mol = True

    zoom_crops: List[Dict[str, Any]] = []
    if generate_crops and out_crops_dir is not None:
        flagged_mols = sorted({str(iss["mol"]) for iss in issues if iss.get("mol")})
        if flagged_mols:
            zoom_crops = generate_molecule_zoom_crops(wb, flagged_mols, out_crops_dir)

    return {
        "preset": preset,
        "content_w_pt": round(content_w, 1),
        "content_h_pt": round(content_h, 1),
        "target_width_pt": round(target_w, 1),
        "scale_to_target": round(scale_to_target, 3),
        "min_print_font_pt": min_print_font_pt,
        "recommended_min_font_pt": min_readable,
        "scale_ratio_vs_book": scale_ratio_vs_book,
        "void_can_fit_mol": void_can_fit_mol,
        "out_of_palette": out_of_palette,
        "issue_count": len(issues),
        "issues": issues,
        "zoom_crops": zoom_crops,
    }
