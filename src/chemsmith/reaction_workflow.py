"""ChemSmith Pro v0.8.5: Reaction Workflow, One-Click Reaction Cleanup & Substructure Alignment.

Dual-native core (Agent 1-line semantic invocation with zero coordinate math + Human shortcuts):
1. `derive_reaction_step`: Pose-locked progressive reaction derivation (ChemDraw `Ctrl+->` upgraded).
   Deep-clones a source molecule preserving 100% of its exact 2D pose / sugar chair / 3D cage
   orientation, applies in-place substitutions / substituent growths / stereocenter inversions /
   hero-bond highlighting, auto-sizes the reaction arrow to fit above/below condition text, and
   aligns source -> arrow -> product onto a single `ring_center_y` horizontal axis.
2. `cleanup_reaction`: Semantic one-click reaction row cleanup (ChemDraw `Clean Up Reaction`
   / `Ctrl+Shift+X` upgraded). Auto-detects reactants, `+` signs, horizontal arrows with
   above/below conditions, and products (plus their attached beneath captions), dynamically
   stretches arrow shafts so condition text never overhangs or collides, locks all components to
   one `ring_center_y` axis, and packs clean uniform whitespace gaps left-to-right.
3. `align_substructure`: Cross-molecule sub-selection / MCS core alignment (restoring and
   transcending ChemDraw's beloved Sub-Selection Align). Aligns multiple molecules along Y, X,
   or both by explicit per-molecule anchors (`R1`, atom ID, substituent label) or automatic
   RDKit Maximum Common Substructure (MCS) centroid.
"""

from __future__ import annotations

import copy
import math
import uuid
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from rdkit import Chem
from rdkit.Chem import rdFMCS

from .chem_intel import _build_rdkit_from_mol
from .chemdraw_tools import invert_stereocenter
from .snap_align import _item_bbox, _mol_primary_ring_center, _unwrap_item
from .surgical import (
    _check_not_locked,
    _find_small_rings,
    _get_mol_item,
    _resolve_atom_ref,
    grow_substituent,
)
from .top_journal_primitives import (
    _FLIPPED_ABBR_EQUIV,
    make_vector_text,
    register_canvas_item,
)
from .workbench.canvas import Canvas, _ArrowItem, _MolItem, _TextItem
from .workbench.rich import measure_rich_bbox, normalize_hex_color, parse_workbench_text

__all__ = [
    "derive_reaction_step",
    "cleanup_reaction",
    "align_substructure",
]


def _unique_name(wb: Canvas, base: str) -> str:
    existing = {str(it.name) for it in wb._items if getattr(it, "name", None)}
    if base not in existing:
        return base
    for idx in range(2, 999):
        cand = f"{base}_{idx}"
        if cand not in existing:
            return cand
    return f"{base}_{uuid.uuid4().hex[:4]}"


def _estimate_condition_width_pt(text: Optional[str], label_size: float) -> float:
    """Measure the maximum visual width (in pt) of a possibly multi-line arrow condition text."""
    raw = str(text or "").strip()
    if not raw:
        return 0.0
    max_w = 0.0
    for line in raw.splitlines():
        ln = line.strip()
        if not ln:
            continue
        spans = parse_workbench_text(ln, default_size=float(label_size))
        x0, _, x1, _ = measure_rich_bbox(spans, 0.0, 0.0, just="Center", default_size=float(label_size))
        max_w = max(max_w, float(x1 - x0))
    return max_w


def _attached_below_captions(
    wb: Canvas,
    mol_items: Sequence[_MolItem],
    excluded_ids: Set[str],
    bl: float,
) -> Dict[str, List[_TextItem]]:
    """Find text captions sitting directly beneath each molecule so they follow their parent molecule."""
    mapping: Dict[str, List[_TextItem]] = {str(m.name): [] for m in mol_items}
    mol_boxes = [(m, _item_bbox(m)) for m in mol_items]
    for it in wb._items:
        if not isinstance(it, _TextItem):
            continue
        if str(it.item_id) in excluded_ids or str(it.name) in excluded_ids:
            continue
        if getattr(it, "locked", False):
            continue
        txt = it.plain_text().strip()
        if txt in ("+", "＋"):
            continue
        tx0, ty0, tx1, ty1 = _item_bbox(it)
        tcx = 0.5 * (tx0 + tx1)
        best_mol: Optional[_MolItem] = None
        best_dist = 1e9
        for m, (mx0, my0, mx1, my1) in mol_boxes:
            # Caption top should lie just below molecule bottom (within 2.1 BL) and horizontally centered near it
            dy = ty0 - my1
            if -0.25 * bl <= dy <= 2.1 * bl and (mx0 - 0.8 * bl) <= tcx <= (mx1 + 0.8 * bl):
                mcx = 0.5 * (mx0 + mx1)
                dist = abs(tcx - mcx) + max(0.0, dy) * 0.5
                if dist < best_dist:
                    best_dist = dist
                    best_mol = m
        if best_mol is not None:
            mapping[str(best_mol.name)].append(it)
    return mapping


def _node_display_label(nd: Dict[str, Any]) -> str:
    lbl = str(nd.get("label_display") or nd.get("label") or "").strip()
    if lbl:
        return lbl
    raw_el = nd.get("element")
    if isinstance(raw_el, int) or (isinstance(raw_el, str) and raw_el.isdigit()):
        z = int(raw_el)
        if z > 0:
            sym = Chem.GetPeriodicTable().GetElementSymbol(z)
            nh = int(nd.get("num_h", 0) or 0)
            if sym in ("O", "S") and nh == 1:
                return f"{sym}H"
            if sym == "N" and nh >= 1:
                return "NH" if nh == 1 else f"NH{nh}"
            return sym
        return "C"
    return str(raw_el or "C").strip()


def _expand_label_aliases(key: str) -> Set[str]:
    low = str(key or "").strip().lower()
    out: Set[str] = {low}
    if low in _FLIPPED_ABBR_EQUIV:
        out.update(_FLIPPED_ABBR_EQUIV[low])
    return out


def _match_replace_targets(mol: Any, old_spec: str) -> List[str]:
    """Resolve an old substituent/atom key (exact node id, element/group label, or flipped alias) to node IDs."""
    key = str(old_spec or "").strip()
    if not key:
        return []
    if key in mol._nodes:
        return [key]
    aliases = _expand_label_aliases(key)
    hits: List[str] = []
    pt = Chem.GetPeriodicTable()
    for nid, nd in mol._nodes.items():
        disp = _node_display_label(nd)
        if disp.lower() in aliases:
            hits.append(nid)
            continue
        raw_el = nd.get("element")
        if isinstance(raw_el, int) or (isinstance(raw_el, str) and raw_el.isdigit()):
            z = int(raw_el)
            if z > 0 and pt.GetElementSymbol(z).lower() in aliases:
                hits.append(nid)
    return hits


def _normalize_replace_pairs(
    replace: Optional[Union[Dict[str, str], Sequence[Dict[str, Any]]]]
) -> List[Tuple[str, str, Optional[str]]]:
    pairs: List[Tuple[str, str, Optional[str]]] = []
    if not replace:
        return pairs
    if isinstance(replace, dict):
        for k, v in replace.items():
            pairs.append((str(k), str(v), None))
    elif isinstance(replace, (list, tuple)):
        for entry in replace:
            if isinstance(entry, dict):
                old_k = entry.get("old") or entry.get("from") or entry.get("atom") or entry.get("target")
                new_v = entry.get("new") or entry.get("to") or entry.get("group") or entry.get("label")
                if old_k is not None and new_v is not None:
                    pairs.append((str(old_k), str(new_v), entry.get("color")))
    return pairs


def derive_reaction_step(
    wb: Canvas,
    source_mol: str,
    *,
    product_name: Optional[str] = None,
    above: Optional[str] = None,
    below: Optional[str] = None,
    arrow_kind: str = "solid",
    gap_bl: float = 0.75,
    min_arrow_bl: float = 2.8,
    replace: Optional[Union[Dict[str, str], Sequence[Dict[str, Any]]]] = None,
    grow: Optional[Sequence[Dict[str, Any]]] = None,
    invert_sites: Optional[Sequence[Union[int, str]]] = None,
    highlight_color: Optional[str] = None,
    bold_new: bool = False,
    product_label: Optional[str] = None,
    yield_note: Optional[str] = None,
    arrow_color: str = "#000000",
) -> Dict[str, Any]:
    """Clone `source_mol` with locked 2D pose, mutate in place, and insert a fitted reaction arrow.

    Zero manual coordinates required:
    - Preserves exact ring/chair orientation of `source_mol`.
    - Dynamically sizes the reaction arrow shaft to fit `above`/`below` condition labels.
    - Locks source, arrow, and product onto one `ring_center_y` horizontal axis.
    """
    src_item, src_mol = _get_mol_item(wb, source_mol)
    bl = max(1.0, float(wb.bond_length or 25.2))
    label_size = float(wb._default_text_size())
    src_x0, src_y0, src_x1, src_y1 = _item_bbox(src_item)
    _, src_rcy = _mol_primary_ring_center(src_item)

    # 1. Deep-clone molecule preserving exact pose, coordinates, stereo bonds, and styling
    prod_mol = copy.deepcopy(src_mol)
    p_name = _unique_name(wb, str(product_name or f"{src_item.name}_prod"))

    # Compute required arrow shaft length from condition text width
    cond_w = max(
        _estimate_condition_width_pt(above, label_size),
        _estimate_condition_width_pt(below, label_size),
    )
    arrow_pad_pt = 0.8 * bl
    shaft_len_pt = max(float(min_arrow_bl) * bl, cond_w + 2.0 * arrow_pad_pt)
    gap_pt = max(8.0, float(gap_bl) * bl)

    # Place cloned product temporarily at target horizontal slot aligned to src_rcy
    target_left_x = src_x1 + gap_pt + shaft_len_pt + gap_pt
    prod_h = wb.place(prod_mol, x=target_left_x, align_ring_y=src_rcy, name=p_name)
    prod_item = _unwrap_item(prod_h)
    prod_mol = prod_item.mol  # Rebind to the live placed clone inside canvas!

    changed_nodes: List[str] = []
    changed_bonds: List[str] = []
    hl_hex = normalize_hex_color(highlight_color) if highlight_color else None

    # 2. Apply in-place replacements on cloned product
    for old_k, new_v, entry_col in _normalize_replace_pairs(replace):
        matched_nids = _match_replace_targets(prod_mol, old_k)
        if not matched_nids:
            try:
                matched_nids = [_resolve_atom_ref(wb, prod_item, prod_mol, old_k)]
            except Exception:
                matched_nids = []
        col_use = normalize_hex_color(entry_col) if entry_col else hl_hex
        for nid in matched_nids:
            prod_mol.set_label(nid, new_v, color=col_use or prod_mol._nodes[nid].get("color", "#000000"))
            changed_nodes.append(nid)
            # Style incident bonds if highlight_color or bold_new requested
            for b in prod_mol._bonds:
                if str(b.get("b")) == nid or str(b.get("e")) == nid:
                    if col_use:
                        b["color"] = col_use
                    if bold_new:
                        b["display"] = "Bold"
                    changed_bonds.append(str(b.get("id", "")))

    # 3. Apply in-place substituent growths on cloned product
    for g_spec in grow or ():
        if not isinstance(g_spec, dict):
            continue
        atom_ref = g_spec.get("atom") or g_spec.get("atom_ref") or g_spec.get("site")
        grp_lbl = str(g_spec.get("group") or g_spec.get("label") or "").strip()
        if atom_ref is None or not grp_lbl:
            continue
        col_use = normalize_hex_color(g_spec.get("color")) if g_spec.get("color") else hl_hex
        res_g = grow_substituent(
            wb,
            p_name,
            atom_ref,
            grp_lbl,
            bond_type=str(g_spec.get("bond_type", "single")),
            angle_deg=g_spec.get("angle_deg"),
            color=col_use,
            expand=bool(g_spec.get("expand", False)),
        )
        new_nid = str(res_g.get("new_node_id", ""))
        parent_nid = str(res_g.get("parent_node_id", ""))
        if new_nid:
            changed_nodes.append(new_nid)
            for b in prod_mol._bonds:
                if {str(b.get("b")), str(b.get("e"))} == {new_nid, parent_nid}:
                    if col_use:
                        b["color"] = col_use
                    if bold_new:
                        b["display"] = "Bold"
                    changed_bonds.append(str(b.get("id", "")))

    # 4. Apply optional stereocenter inversions on cloned product
    inverted: List[str] = []
    for st_ref in invert_sites or ():
        try:
            invert_stereocenter(wb, p_name, st_ref)
            inverted.append(str(st_ref))
        except Exception:
            pass

    # 5. Re-adjust product position after mutations so exact left gap & ring_center_y remain spotless
    p_x0, p_y0, p_x1, p_y1 = _item_bbox(prod_item)
    _, p_rcy = _mol_primary_ring_center(prod_item)
    fix_dx = target_left_x - p_x0
    fix_dy = src_rcy - p_rcy
    if abs(fix_dx) > 0.05 or abs(fix_dy) > 0.05:
        prod_item.translate(fix_dx, fix_dy)
        p_x0, p_y0, p_x1, p_y1 = _item_bbox(prod_item)

    # 6. Insert fitted reaction arrow strictly along src_rcy
    arr_name = _unique_name(wb, f"arrow_{src_item.name}_to_{p_name}")
    arr_x1 = src_x1 + gap_pt
    arr_x2 = p_x0 - gap_pt
    arr_h = wb.arrow(
        (arr_x1, src_rcy),
        (arr_x2, src_rcy),
        above=above,
        below=below,
        style=str(arrow_kind or "solid"),
        color=arrow_color,
        gap=0.0,
        name=arr_name,
    )
    arr_item = _unwrap_item(arr_h)
    arr_item.src_id = src_item.item_id
    arr_item.dst_id = prod_item.item_id

    # 7. Optional product caption / yield underneath product
    caption_name: Optional[str] = None
    cap_lines: List[str] = []
    if product_label and str(product_label).strip():
        cap_lines.append(f"**{str(product_label).strip()}**")
    if yield_note and str(yield_note).strip():
        cap_lines.append(str(yield_note).strip())
    if cap_lines:
        caption_name = _unique_name(wb, f"label_{p_name}")
        cap_text = "\n".join(cap_lines)
        t_item = make_vector_text(
            cap_text,
            x=0.5 * (p_x0 + p_x1),
            y=p_y1 + 0.55 * bl,
            size=max(9.5, label_size * 0.95),
            color="#000000",
            bold=False,
            just="Center",
        )
        t_item.name = caption_name
        t_item.semantic_role = "compound_label"
        register_canvas_item(wb, t_item)

    return {
        "ok": True,
        "source": src_item.name,
        "product": p_name,
        "arrow": arr_h.name,
        "caption": caption_name,
        "arrow_length_bl": round((arr_x2 - arr_x1) / bl, 2),
        "changed_nodes": changed_nodes,
        "changed_bonds": [b for b in changed_bonds if b],
        "inverted_sites": inverted,
        "axis_y_bl": round(src_rcy / bl, 2),
    }


def _resize_and_align_arrow(
    arr: _ArrowItem,
    new_x1: float,
    new_x2: float,
    axis_y: float,
) -> Tuple[float, float]:
    """Stretch/reposition a horizontal _ArrowItem to [new_x1, new_x2] centered vertically at axis_y.

    Preserves multi-shaft parallel offsets, cross lines, badges, and above/below labels cleanly.
    Returns (old_len, new_len).
    """
    if not arr.shafts:
        return (0.0, 0.0)
    old_x1 = min(min(sh["tail"][0], sh["head"][0]) for sh in arr.shafts)
    old_x2 = max(max(sh["tail"][0], sh["head"][0]) for sh in arr.shafts)
    old_ys = [0.5 * (sh["tail"][1] + sh["head"][1]) for sh in arr.shafts]
    old_my = sum(old_ys) / float(len(old_ys))
    old_mx = 0.5 * (old_x1 + old_x2)

    new_mx = 0.5 * (new_x1 + new_x2)
    dx_mid = new_mx - old_mx
    dy_mid = axis_y - old_my

    for sh in arr.shafts:
        tx, ty = float(sh["tail"][0]), float(sh["tail"][1])
        hx, hy = float(sh["head"][0]), float(sh["head"][1])
        y_off = 0.5 * (ty + hy) - old_my
        if hx >= tx:
            sh["tail"] = (new_x1, axis_y + y_off)
            sh["head"] = (new_x2, axis_y + y_off)
        else:
            sh["tail"] = (new_x2, axis_y + y_off)
            sh["head"] = (new_x1, axis_y + y_off)

    arr.cross_lines = [
        (x1 + dx_mid, y1 + dy_mid, x2 + dx_mid, y2 + dy_mid, col, lw)
        for x1, y1, x2, y2, col, lw in arr.cross_lines
    ]
    for bd in arr.badges:
        bd["x"] = float(bd["x"]) + dx_mid
        bd["y"] = float(bd["y"]) + dy_mid
    for lb in arr.labels:
        lb.translate(dx_mid, dy_mid)

    return (abs(old_x2 - old_x1), abs(new_x2 - new_x1))


def _is_horizontal_arrow(arr: _ArrowItem) -> bool:
    if not arr.shafts:
        return False
    x1, y1 = arr.shafts[0]["tail"]
    x2, y2 = arr.shafts[0]["head"]
    return abs(x2 - x1) >= abs(y2 - y1) * 1.5


def cleanup_reaction(
    wb: Canvas,
    item_names: Optional[Sequence[str]] = None,
    *,
    gap_bl: float = 0.75,
    plus_gap_bl: float = 0.45,
    min_arrow_bl: float = 2.6,
    arrow_pad_bl: float = 0.8,
    align_mode: str = "ring_center_y",
) -> Dict[str, Any]:
    """One-click semantic reaction row cleanup (ChemDraw `Clean Up Reaction` / `Ctrl+Shift+X`).

    1. Collects molecules, `+` signs, and horizontal straight reaction arrows in the selection
       (or entire canvas if `item_names` is omitted).
    2. Measures above/below condition widths on every arrow and dynamically stretches shafts so
       text never overhangs or touches adjacent structures.
    3. Locks all molecules to one `ring_center_y` (or `center_y`) baseline, locks arrows and `+`
       signs to the exact same Y, and packs clean uniform horizontal gaps left-to-right.
    4. Keeps beneath-molecule labels/yields attached to their parent molecule.
    """
    bl = max(1.0, float(wb.bond_length or 25.2))
    if item_names:
        pool = [_unwrap_item(wb.get(n)) for n in item_names]
    else:
        pool = list(wb._items)

    row_items: List[Any] = []
    mol_items: List[_MolItem] = []
    for it in pool:
        if getattr(it, "locked", False):
            continue
        if isinstance(it, _MolItem) or getattr(it, "kind", "") == "mol":
            row_items.append(it)
            mol_items.append(it)
        elif isinstance(it, _ArrowItem) and _is_horizontal_arrow(it):
            row_items.append(it)
        elif isinstance(it, _TextItem) and it.plain_text().strip() in ("+", "＋"):
            row_items.append(it)

    if len(row_items) < 2:
        return {
            "ok": True,
            "aligned_count": len(row_items),
            "arrows_resized": 0,
            "total_width_bl": 0.0,
            "collisions": 0,
            "note": "Need at least 2 reaction components (molecules / '+' / arrows) to clean up.",
        }

    # Sort flow left-to-right by visual center X
    def _center_x(obj: Any) -> float:
        x0, _, x1, _ = _item_bbox(obj)
        return 0.5 * (x0 + x1)

    row_items.sort(key=_center_x)

    # Identify captions attached beneath each molecule (excluding primary row items)
    row_id_set = {str(getattr(it, "item_id", "")) for it in row_items} | {
        str(getattr(it, "name", "")) for it in row_items
    }
    captions_by_mol = _attached_below_captions(wb, mol_items, row_id_set, bl)

    # Determine target horizontal baseline Y from leftmost molecule (or leftmost item)
    ref_mol = next((it for it in row_items if isinstance(it, _MolItem)), row_items[0])
    if str(align_mode).lower() == "center_y":
        rx0, ry0, rx1, ry1 = _item_bbox(ref_mol)
        axis_y = 0.5 * (ry0 + ry1)
    else:
        _, axis_y = _mol_primary_ring_center(ref_mol)

    # Start packing from the leftmost visual X of the first item
    first_x0, _, _, _ = _item_bbox(row_items[0])
    cursor_x = float(first_x0)
    gap_pt = max(6.0, float(gap_bl) * bl)
    plus_gap_pt = max(4.0, float(plus_gap_bl) * bl)
    min_arr_pt = max(1.8 * bl, float(min_arrow_bl) * bl)
    pad_pt = max(0.4 * bl, float(arrow_pad_bl) * bl)

    arrows_resized = 0
    moved_captions = 0
    prev_kind = ""

    for idx, it in enumerate(row_items):
        cur_kind = (
            "plus"
            if isinstance(it, _TextItem)
            else ("arrow" if isinstance(it, _ArrowItem) else "mol")
        )
        if idx > 0:
            step_gap = plus_gap_pt if (cur_kind == "plus" or prev_kind == "plus") else gap_pt
            cursor_x += step_gap

        if isinstance(it, _MolItem):
            x0, y0, x1, y1 = _item_bbox(it)
            if str(align_mode).lower() == "center_y":
                cur_y = 0.5 * (y0 + y1)
            else:
                _, cur_y = _mol_primary_ring_center(it)
            dx = cursor_x - x0
            dy = axis_y - cur_y
            if abs(dx) > 1e-4 or abs(dy) > 1e-4:
                it.translate(dx, dy)
                for cap in captions_by_mol.get(str(it.name), ()):
                    cap.translate(dx, dy)
                    moved_captions += 1
            nx0, _, nx1, _ = _item_bbox(it)
            cursor_x = nx1

        elif isinstance(it, _TextItem):
            x0, y0, x1, y1 = _item_bbox(it)
            dx = cursor_x - x0
            dy = axis_y - 0.5 * (y0 + y1)
            if abs(dx) > 1e-4 or abs(dy) > 1e-4:
                it.translate(dx, dy)
            nx0, _, nx1, _ = _item_bbox(it)
            cursor_x = nx1

        elif isinstance(it, _ArrowItem):
            # Measure actual rendered condition label widths
            max_lbl_w = 0.0
            for lb in it.labels:
                lx0, _, lx1, _ = _item_bbox(lb)
                max_lbl_w = max(max_lbl_w, float(lx1 - lx0))
            if max_lbl_w <= 1.0:
                max_lbl_w = max(
                    _estimate_condition_width_pt(it.above_text, it.label_size),
                    _estimate_condition_width_pt(it.below_text, it.label_size),
                )
            req_len = max(min_arr_pt, max_lbl_w + 2.0 * pad_pt)
            old_len, new_len = _resize_and_align_arrow(it, cursor_x, cursor_x + req_len, axis_y)
            if abs(new_len - old_len) > 0.5:
                arrows_resized += 1
            cursor_x = cursor_x + req_len

        prev_kind = cur_kind

    # Residual collision verification among adjacent row components
    collisions = 0
    boxes = [_item_bbox(it) for it in row_items]
    for i in range(len(boxes) - 1):
        if boxes[i][2] > boxes[i + 1][0] + 0.5:
            collisions += 1

    total_w = max(0.0, boxes[-1][2] - boxes[0][0]) if boxes else 0.0
    return {
        "ok": True,
        "aligned_count": len(row_items),
        "arrows_resized": arrows_resized,
        "captions_followed": moved_captions,
        "axis_y_bl": round(axis_y / bl, 2),
        "total_width_bl": round(total_w / bl, 2),
        "collisions": collisions,
        "items": [str(it.name) for it in row_items],
    }


def _resolve_substructure_point(
    wb: Canvas,
    item: _MolItem,
    anchor: str,
) -> Tuple[float, float]:
    """Resolve a single molecule's local alignment anchor (`R1`, `ring_center`, atom ref, or substituent)."""
    mol = item.mol
    spec = str(anchor or "ring_center").strip()
    low = spec.lower()

    if low in ("ring_center", "ring", "core"):
        return _mol_primary_ring_center(item)

    # Specific ring selector: R1, R2, ...
    if len(low) >= 2 and low[0] == "r" and low[1:].isdigit():
        r_idx = int(low[1:]) - 1
        rings = _find_small_rings(mol)
        if 0 <= r_idx < len(rings):
            r_nodes = rings[r_idx]
            cx = sum(float(mol._nodes[nid]["x"]) for nid in r_nodes) / float(len(r_nodes))
            cy = sum(float(mol._nodes[nid]["y"]) for nid in r_nodes) / float(len(r_nodes))
            return (cx, cy)
        return _mol_primary_ring_center(item)

    # Exact node ID or surgical atom ref
    if spec in mol._nodes:
        nd = mol._nodes[spec]
        return (float(nd["x"]), float(nd["y"]))

    # Try substituent / element label match (supports flipped aliases like F3C <-> CF3)
    matched = _match_replace_targets(mol, spec)
    if matched:
        cx = sum(float(mol._nodes[nid]["x"]) for nid in matched) / float(len(matched))
        cy = sum(float(mol._nodes[nid]["y"]) for nid in matched) / float(len(matched))
        return (cx, cy)

    # Fallback to surgical atom resolver (C1, rightmost, O, etc.)
    try:
        nid = _resolve_atom_ref(wb, item, mol, spec)
        nd = mol._nodes[nid]
        return (float(nd["x"]), float(nd["y"]))
    except Exception:
        return _mol_primary_ring_center(item)


def align_substructure(
    wb: Canvas,
    targets: Sequence[Union[str, Dict[str, Any]]],
    *,
    anchor: str = "mcs",
    axis: str = "y",
    reference: str = "first",
    follow_captions: bool = True,
) -> Dict[str, Any]:
    """Cross-molecule sub-selection / MCS core alignment (ChemDraw Sub-Selection Align upgraded).

    `targets` accepts:
    - Molecule names: `["m1", "m2", "m3"]` (uses `anchor="mcs"` by default, or `"R1"`, `"ring_center"`, etc.)
    - Colon notation: `["m1:R1", "m2:R2"]` or `["m1:n_2", "m2:n_4"]`
    - Dict specs: `[{"mol": "m1", "anchor": "R1"}, {"mol": "m2", "anchor": "R1"}]`

    `axis`: `"y"` (align onto horizontal line), `"x"` (align onto vertical column), `"both"` (stack centers).
    """
    if len(targets) < 2:
        raise ValueError("align_substructure requires at least 2 target molecules.")

    parsed: List[Tuple[_MolItem, Optional[str]]] = []
    for entry in targets:
        if isinstance(entry, dict):
            m_name = str(entry.get("mol") or entry.get("name") or entry.get("item") or "").strip()
            anc = entry.get("anchor") or entry.get("site") or entry.get("atom")
            it, _ = _get_mol_item(wb, m_name)
            parsed.append((it, str(anc).strip() if anc else None))
        else:
            s = str(entry).strip()
            if ":" in s:
                m_name, anc = s.split(":", 1)
                it, _ = _get_mol_item(wb, m_name.strip())
                parsed.append((it, anc.strip() or None))
            else:
                it, _ = _get_mol_item(wb, s)
                parsed.append((it, None))

    bl = max(1.0, float(wb.bond_length or 25.2))
    mol_items = [p[0] for p in parsed]
    has_explicit_anchors = any(p[1] is not None for p in parsed)
    eff_mode = str(anchor or "mcs").strip().lower()

    points: List[Tuple[float, float]] = []
    mcs_atom_count = 0

    if not has_explicit_anchors and eff_mode == "mcs":
        # Compute automatic RDKit Maximum Common Substructure across all target molecules
        rd_entries: List[Tuple[Any, Dict[int, str]]] = []
        for it in mol_items:
            rm, _, i2n = _build_rdkit_from_mol(it.mol)
            if rm is not None and rm.GetNumAtoms() >= 2:
                rd_entries.append((rm, i2n))

        mcs_ok = False
        if len(rd_entries) == len(mol_items):
            try:
                mcs = rdFMCS.FindMCS(
                    [r[0] for r in rd_entries],
                    ringMatchesRingOnly=True,
                    completeRingsOnly=False,
                    atomCompare=rdFMCS.AtomCompare.CompareElements,
                    bondCompare=rdFMCS.BondCompare.CompareAny,
                    timeout=3,
                )
                if mcs and mcs.smartsString and mcs.numAtoms >= 2:
                    qmol = Chem.MolFromSmarts(mcs.smartsString)
                    if qmol is not None:
                        tmp_pts: List[Tuple[float, float]] = []
                        all_matched = True
                        for it, (rm, i2n) in zip(mol_items, rd_entries):
                            match = rm.GetSubstructMatch(qmol)
                            nids = [i2n[idx] for idx in match if idx in i2n and i2n[idx] in it.mol._nodes]
                            if not nids:
                                all_matched = False
                                break
                            cx = sum(float(it.mol._nodes[nid]["x"]) for nid in nids) / float(len(nids))
                            cy = sum(float(it.mol._nodes[nid]["y"]) for nid in nids) / float(len(nids))
                            tmp_pts.append((cx, cy))
                        if all_matched and len(tmp_pts) == len(mol_items):
                            points = tmp_pts
                            mcs_atom_count = int(mcs.numAtoms)
                            mcs_ok = True
            except Exception:
                mcs_ok = False

        if not mcs_ok:
            # Graceful fallback to primary ring centroid when molecules share no >=2-atom MCS
            eff_mode = "ring_center"
            points = [_mol_primary_ring_center(it) for it in mol_items]
    else:
        eff_mode = "explicit" if has_explicit_anchors else eff_mode
        for it, anc in parsed:
            points.append(_resolve_substructure_point(wb, it, anc or anchor))

    # Choose reference target coordinate
    ref_key = str(reference or "first").strip().lower()
    if ref_key == "mean":
        ref_x = sum(p[0] for p in points) / float(len(points))
        ref_y = sum(p[1] for p in points) / float(len(points))
    elif ref_key == "last":
        ref_x, ref_y = points[-1]
    else:
        ref_x, ref_y = points[0]

    # Collect beneath captions if follow_captions is active
    mol_id_set = {str(it.item_id) for it in mol_items} | {str(it.name) for it in mol_items}
    captions_by_mol = _attached_below_captions(wb, mol_items, mol_id_set, bl) if follow_captions else {}

    ax_key = str(axis or "y").strip().lower()
    moved: Dict[str, Dict[str, float]] = {}

    for it, (px, py) in zip(mol_items, points):
        if getattr(it, "locked", False):
            continue
        dx = (ref_x - px) if ax_key in ("x", "both", "xy") else 0.0
        dy = (ref_y - py) if ax_key in ("y", "both", "xy") else 0.0
        if abs(dx) > 1e-4 or abs(dy) > 1e-4:
            it.translate(dx, dy)
            for cap in captions_by_mol.get(str(it.name), ()):
                cap.translate(dx, dy)
        moved[str(it.name)] = {"dx_bl": round(dx / bl, 3), "dy_bl": round(dy / bl, 3)}

    return {
        "ok": True,
        "axis": ax_key,
        "mode": eff_mode,
        "mcs_atoms": mcs_atom_count,
        "reference_coord_bl": {"x": round(ref_x / bl, 2), "y": round(ref_y / bl, 2)},
        "moved": moved,
    }
