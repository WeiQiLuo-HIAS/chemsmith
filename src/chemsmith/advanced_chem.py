"""Advanced Chemistry & ChemDraw-Parity Structural Operations for ChemSmith Pro (v0.8.4).

Pure-core dual-use (Agent-first + Human-handy) operations:
1. `enumerate_r_groups`: Take any placed template molecule containing R/R1/R2/X placeholders,
   clone its exact 2D pose (including sugar chairs & 3D scaffolds), substitute variants in place,
   optionally style/glow the newly substituted groups, and arrange a publication-ready scope grid
   with bold compound labels & yields.
2. `add_variable_attachment`: ChemDraw Variable Attachment (bond passing through ring centroid
   pointing outward to a generic substituent like R/Cl/OMe).
3. `add_eta_coordination`: Organometallic hapticity (eta2/eta3/eta5/eta6) centroid coordination
   with automatic ring circle/arc and metal center placement.
4. `invert_enantiomer`: Chemically rigorous enantiomer generation in two modes:
   - 'invert' (default): keeps 2D backbone pose identical while inverting all wedge/hash bonds (z -> -z)
   - 'mirror': horizontal mirror reflection (x -> -x) keeping wedge/hash z-facing intact (true mirror image)
   Both strictly flip (R) <-> (S) with determinant -1.
5. `toggle_atom_numbers`: Show/hide clean indexed atom numbers (1, 2, 3... or C1, C2...) on any molecule.
6. `group_items` / `ungroup_items` / `get_item_group`: Persistent logical grouping in Canvas metadata.
7. `reorder_z`: Bring to Front / Send to Back / Bring Forward / Send Backward in Canvas z-order.
"""

from __future__ import annotations

import copy
import math
import re
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from .chemdraw_tools import add_delocalized_ring
from .surgical import (
    _check_not_locked,
    _find_small_rings,
    _get_mol_item,
    _node_symbol,
)
from .top_journal_primitives import make_vector_text, register_canvas_item, style_substructure
from .workbench.canvas import Canvas, _MolItem, _TextItem, _VectorDrawingItem
from .workbench.rich import normalize_hex_color

__all__ = [
    "enumerate_r_groups",
    "add_variable_attachment",
    "add_eta_coordination",
    "invert_enantiomer",
    "toggle_atom_numbers",
    "group_items",
    "ungroup_items",
    "get_item_group",
    "reorder_z",
]


def _normalize_placeholder_token(sym: str) -> str:
    s = str(sym or "").strip()
    s = s.replace("¹", "1").replace("²", "2").replace("³", "3").replace("⁴", "4")
    s = re.sub(r"[\^_{}\s]", "", s)
    return s


def _find_placeholder_nodes(mol: Any, key: str) -> List[str]:
    target_norm = _normalize_placeholder_token(key).lower()
    hits: List[str] = []
    for nid, nd in mol._nodes.items():
        sym = _node_symbol(nd)
        if _normalize_placeholder_token(sym).lower() == target_norm:
            hits.append(nid)
    return hits


def enumerate_r_groups(
    wb: Canvas,
    template_mol: str,
    variants: Sequence[Dict[str, Any]],
    *,
    cols: int = 3,
    col_gap_bl: float = 2.4,
    row_gap_bl: float = 2.4,
    origin_bl: Optional[Sequence[float]] = None,
    highlight_color: Optional[str] = None,
    glow_color: Optional[str] = None,
    group_title: Optional[str] = None,
    remove_template: bool = False,
) -> Dict[str, Any]:
    """Expand a placed Markush / R-group template molecule into a pose-locked substrate scope grid.

    Each variant dict contains placeholder mappings plus optional metadata:
      e.g. {"R": "OMe", "label": "3b", "yield": "94%"}
           {"subs": {"R1": "CF3", "R2": "Cl"}, "label": "3c", "yield": "88%", "dim": False}
    """
    if not variants:
        raise ValueError("enumerate_r_groups requires at least one variant dict.")

    tpl_item, tpl_mol = _get_mol_item(wb, template_mol)
    bl = max(1.0, float(wb.bond_length or 25.2))
    tbb = tpl_item.bbox() if callable(getattr(tpl_item, "bbox", None)) else tpl_item.bbox

    if origin_bl is not None and len(origin_bl) >= 2:
        start_x = float(origin_bl[0]) * bl
        start_y = float(origin_bl[1]) * bl
    elif remove_template:
        start_x, start_y = float(tbb[0]), float(tbb[1])
    else:
        start_x, start_y = float(tbb[0]), float(tbb[3]) + 2.2 * bl

    eff_cols = max(1, int(cols))
    meta_keys = {"label", "name", "yield", "yield_note", "note", "subs", "replace", "dim", "color", "highlight_color", "glow_color"}

    # Build all substituted molecule clones first to compute uniform grid cell spacing
    built_mols: List[Tuple[Any, Dict[str, Any], List[str]]] = []
    max_w = max(1.0, float(tbb[2] - tbb[0]))
    max_h = max(1.0, float(tbb[3] - tbb[1]))

    for idx, var in enumerate(variants):
        if not isinstance(var, dict):
            continue
        m_clone = copy.deepcopy(tpl_mol)
        subs_map: Dict[str, str] = {}
        for map_key in ("subs", "replace"):
            if isinstance(var.get(map_key), dict):
                for k, v in var[map_key].items():
                    subs_map[str(k)] = str(v)
        for k, v in var.items():
            if k not in meta_keys and v is not None:
                subs_map[str(k)] = str(v)

        changed_nids: List[str] = []
        for ph_key, repl_val in subs_map.items():
            nids = _find_placeholder_nodes(m_clone, ph_key)
            for nid in nids:
                rv = str(repl_val).strip()
                if rv == "":
                    continue
                if rv == "H" and len(m_clone._nodes) > 2:
                    m_clone.set_label(nid, "H")
                else:
                    m_clone.set_label(nid, rv)
                changed_nids.append(nid)
        if changed_nids:
            m_clone._stamp_recipe = None

        m_bb = m_clone.visual_bbox()
        max_w = max(max_w, float(m_bb[2] - m_bb[0]))
        max_h = max(max_h, float(m_bb[3] - m_bb[1]))
        built_mols.append((m_clone, dict(var), changed_nids))

    if not built_mols:
        raise ValueError("No valid variant dicts supplied to enumerate_r_groups.")

    cell_w = max_w + float(col_gap_bl) * bl
    cell_h = max_h + float(row_gap_bl) * bl

    placed_names: List[str] = []
    created_items: List[str] = []

    for idx, (m_clone, var, changed_nids) in enumerate(built_mols):
        row_i = idx // eff_cols
        col_i = idx % eff_cols
        cx = start_x + col_i * cell_w + 0.5 * max_w
        cy = start_y + row_i * cell_h + 0.5 * max_h

        item_nm = str(var.get("name") or f"{template_mol}_{idx + 1}")
        h = wb.place(m_clone, align_cx=cx, align_y=cy, name=item_nm)
        placed_names.append(h.name)
        created_items.append(h.name)

        # Style substituted sites if requested
        eff_hl = var.get("highlight_color") or var.get("color") or highlight_color
        eff_glow = var.get("glow_color") or glow_color
        if changed_nids and (eff_hl or eff_glow):
            try:
                style_substructure(
                    wb,
                    h.name,
                    atoms=changed_nids,
                    color=eff_hl,
                    glow_color=eff_glow,
                    include_connecting_bond=True,
                )
            except Exception:
                pass

        if var.get("dim"):
            try:
                wb.get(h.name).mol.tint_skeleton("#94A3B8")
            except Exception:
                pass

        lbl_s = str(var.get("label") or "").strip()
        yld_s = str(var.get("yield") or var.get("yield_note") or "").strip()
        note_s = str(var.get("note") or "").strip()
        cap_parts: List[str] = []
        if lbl_s:
            cap_parts.append(lbl_s if "**" in lbl_s else f"**{lbl_s}**")
        if yld_s:
            cap_parts.append(yld_s)
        if note_s:
            cap_parts.append(note_s)
        if cap_parts:
            t_cap = wb.text(
                ", ".join(cap_parts),
                below=h,
                gap=0.35 * bl,
                size=max(9.0, float(wb.caption_size or 10.0)),
                name=f"{h.name}_lbl",
            )
            created_items.append(t_cap.name)

    if remove_template:
        wb._items = [it for it in wb._items if it.name != tpl_item.name]

    frame_name: Optional[str] = None
    if group_title and created_items:
        bx = wb.box(
            [wb.get(n) for n in created_items],
            label=str(group_title),
            shape="broken_frame",
            name=f"{template_mol}_scope_frame",
        )
        frame_name = bx.name

    return {
        "ok": True,
        "template": template_mol,
        "count": len(placed_names),
        "molecules": placed_names,
        "created_items": created_items,
        "frame": frame_name,
    }


def add_variable_attachment(
    wb: Canvas,
    mol_name: str,
    group: str = "R",
    *,
    ring_id: str = "R1",
    angle_deg: float = 0.0,
    length_bl: float = 1.55,
    color: str = "#000000",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Draw a ChemDraw Variable Attachment bond passing from ring interior outward to substituent `group`."""
    item, mol = _get_mol_item(wb, mol_name)
    rings = _find_small_rings(mol)
    if not rings:
        raise ValueError(f"Molecule '{mol_name}' has no ring for variable attachment.")
    m_num = re.search(r"(\d+)", str(ring_id or "R1"))
    ridx = max(0, int(m_num.group(1)) - 1) if m_num else 0
    if ridx >= len(rings):
        ridx = 0
    ring_nodes = rings[ridx]

    cx = sum(float(mol._nodes[nid]["x"]) for nid in ring_nodes) / float(len(ring_nodes))
    cy = sum(float(mol._nodes[nid]["y"]) for nid in ring_nodes) / float(len(ring_nodes))
    from .top_journal_primitives import style_metrics
    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    lsz = sm["lsz"]
    rad = math.radians(float(angle_deg))
    length_pt = max(0.9, float(length_bl)) * bl
    ca, sa = math.cos(rad), math.sin(rad)
    ex = cx + length_pt * ca
    ey = cy + length_pt * sa
    col_hex = normalize_hex_color(color)

    grp_str = str(group or "R")
    # Note: make_vector_text's y is baseline/center-adjusted only for Center; align multi-char Left/Right labels vertically onto the bond centerline!
    if len(grp_str) > 1 and ca > 0.35:
        lx = ex + 0.16 * bl
        ly = ey + 0.34 * lsz * (1.0 - abs(sa)) + 0.28 * bl * sa
        g_just = "Left"
    elif len(grp_str) > 1 and ca < -0.35:
        lx = ex - 0.16 * bl
        ly = ey + 0.34 * lsz * (1.0 - abs(sa)) + 0.28 * bl * sa
        g_just = "Right"
    else:
        lx = cx + (length_pt + 0.42 * bl) * ca
        ly = cy + (length_pt + 0.42 * bl) * sa
        g_just = "Center"

    v_item = _VectorDrawingItem(
        lines=[
            {
                "x0": cx,
                "y0": cy,
                "x1": ex,
                "y1": ey,
                "color": col_hex,
                "line_width": lw,
            }
        ],
        texts=[
            make_vector_text(
                grp_str,
                x=lx,
                y=ly,
                size=lsz,
                color=col_hex,
                bold=False,
                just=g_just,
                auto_chem=True,
            )
        ],
        meta={
            "variable_attachment": {
                "mol": item.name,
                "ring_id": f"R{ridx + 1}",
                "group": str(group or "R"),
                "angle_deg": float(angle_deg),
            }
        },
        name=name or f"var_att_{item.name}_{ridx + 1}",
        semantic_role="variable_attachment",
    )
    register_canvas_item(wb, v_item)
    return {
        "ok": True,
        "name": v_item.name,
        "mol": item.name,
        "ring": f"R{ridx + 1}",
        "group": str(group or "R"),
        "centroid_bl": [round(cx / bl, 3), round(cy / bl, 3)],
    }


def add_eta_coordination(
    wb: Canvas,
    mol_name: str,
    metal: str = "Pd",
    *,
    ring_id: str = "R1",
    angle_deg: float = 90.0,
    distance_bl: float = 1.65,
    dashed: bool = False,
    color: str = "#000000",
    add_ring_circle: bool = True,
    hapticity: Optional[str] = None,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Attach an organometallic multi-center eta-coordination bond from ring centroid to a metal center."""
    item, mol = _get_mol_item(wb, mol_name)
    rings = _find_small_rings(mol)
    if not rings:
        raise ValueError(f"Molecule '{mol_name}' has no ring for eta-coordination.")
    m_num = re.search(r"(\d+)", str(ring_id or "R1"))
    ridx = max(0, int(m_num.group(1)) - 1) if m_num else 0
    if ridx >= len(rings):
        ridx = 0
    ring_nodes = rings[ridx]

    if add_ring_circle:
        try:
            # Organometallic chemistry law: a delocalized aromatic circle REPLACES localized Kekule double bonds (never double-count pi electrons!)
            add_delocalized_ring(wb, mol_name, ring_id=f"R{ridx + 1}", style="circle", strip_kekule=True, color=color)
        except Exception:
            pass

    cx = sum(float(mol._nodes[nid]["x"]) for nid in ring_nodes) / float(len(ring_nodes))
    cy = sum(float(mol._nodes[nid]["y"]) for nid in ring_nodes) / float(len(ring_nodes))
    from .top_journal_primitives import style_metrics
    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    lsz = sm["lsz"]
    rad = math.radians(float(angle_deg))
    dist_pt = max(1.15, float(distance_bl)) * bl
    mx = cx + dist_pt * math.cos(rad)
    my = cy + dist_pt * math.sin(rad)
    # Trim line cleanly before metal atom symbol so text stays crisp and unpierced
    trim_pt = max(0.56 * bl, 0.82 * lsz)
    end_x = cx + max(0.45 * bl, dist_pt - trim_pt) * math.cos(rad)
    end_y = cy + max(0.45 * bl, dist_pt - trim_pt) * math.sin(rad)
    col_hex = normalize_hex_color(color)

    eta_lbl = hapticity or f"η^{len(ring_nodes)}"
    metal_str = str(metal or "M").strip() or "M"
    # Rivet coordination line onto the leading metal element symbol (e.g. 'Cr' in 'Cr(CO)3'),
    # instead of pointing at the middle of a multi-ligand string!
    is_multi_ligand = len(metal_str) > 2 or not metal_str.isalpha()
    if is_multi_ligand and math.cos(rad) >= -0.5:
        m_lead = re.match(r"^[A-Z][a-z]?", metal_str)
        lead_len = len(m_lead.group(0)) if m_lead else 1
        metal_x = mx - (0.34 * lead_len) * lsz
        metal_just = "Left"
    elif is_multi_ligand and math.cos(rad) < -0.5:
        metal_x = mx + 0.34 * lsz
        metal_just = "Right"
    else:
        metal_x = mx
        metal_just = "Center"

    texts: List[_TextItem] = [
        make_vector_text(
            metal_str,
            x=metal_x,
            y=my,
            size=lsz,
            color=col_hex,
            bold=False,
            just=metal_just,
            auto_chem=True,
        )
    ]

    v_item = _VectorDrawingItem(
        lines=[
            {
                "x0": cx,
                "y0": cy,
                "x1": end_x,
                "y1": end_y,
                "color": col_hex,
                "line_width": lw,
                "dashed": bool(dashed),
            }
        ],
        texts=texts,
        meta={
            "eta_coordination": {
                "mol": item.name,
                "ring_id": f"R{ridx + 1}",
                "hapticity": eta_lbl,
                "metal": str(metal or "M"),
                "angle_deg": float(angle_deg),
            }
        },
        name=name or f"eta_{item.name}_{ridx + 1}",
        semantic_role="eta_coordination",
    )
    register_canvas_item(wb, v_item)
    return {
        "ok": True,
        "name": v_item.name,
        "mol": item.name,
        "ring": f"R{ridx + 1}",
        "hapticity": eta_lbl,
        "metal": str(metal or "M"),
        "metal_pos_bl": [round(mx / bl, 3), round(my / bl, 3)],
    }


def _swap_wedge_hash(disp: str) -> str:
    d = str(disp or "").strip()
    low = d.lower()
    if low == "wedgebegin":
        return "WedgedHashBegin"
    if low == "wedgeend":
        return "WedgedHashEnd"
    if low == "wedgedhashbegin":
        return "WedgeBegin"
    if low == "wedgedhashend":
        return "WedgeEnd"
    return d


def invert_enantiomer(
    wb: Canvas,
    mol_name: str,
    *,
    mode: str = "invert",
    clone_name: Optional[str] = None,
    gap_bl: float = 2.2,
    label: Optional[str] = None,
) -> Dict[str, Any]:
    """Generate the chemically strict enantiomer of `mol_name` (in-place or cloned beside it).

    Modes:
      - 'invert' (default): keeps 2D skeleton pose identical while inverting all wedge <-> hash bonds
        (reflection across molecular plane z -> -z, determinant = -1 -> strict (R) <-> (S)).
      - 'mirror': horizontal mirror reflection (x -> -x, determinant = -1) preserving wedge/hash
        z-orientation (true mirror image -> strict (R) <-> (S)).
    """
    src_item, src_mol = _get_mol_item(wb, mol_name)
    m_low = str(mode or "invert").strip().lower()
    if m_low not in ("invert", "mirror"):
        raise ValueError(f"Unknown enantiomer mode {mode!r}. Use 'invert' or 'mirror'.")

    bl = max(1.0, float(wb.bond_length or 25.2))
    if clone_name:
        target_mol = copy.deepcopy(src_mol)
        src_bb = src_item.bbox() if callable(getattr(src_item, "bbox", None)) else src_item.bbox
        src_cy = 0.5 * (float(src_bb[1]) + float(src_bb[3]))
        place_x = float(src_bb[2]) + float(gap_bl) * bl
        h = wb.place(target_mol, x=place_x, align_y=src_cy, name=clone_name)
        target_item = wb.get(h.name)
        mol = target_item.mol
    else:
        _check_not_locked(src_item)
        target_item = src_item
        mol = src_mol

    flipped_bonds = 0
    if m_low == "invert":
        for b in mol._bonds:
            old_d = str(b.get("display") or "")
            new_d = _swap_wedge_hash(old_d)
            if new_d != old_d:
                b["display"] = new_d
                flipped_bonds += 1
    else:
        # True horizontal mirror across vertical centerline (x -> 2*cx - x); wedge/hash z-direction stays unchanged!
        # Use Mol.flip_h(preserve_stereo=False) so DoublePosition (Left <-> Right), label justifications,
        # and inner fragments stay chemically/geometrically sound across mirror reflection.
        xs = [float(nd["x"]) for nd in mol._nodes.values()]
        cx_before = float(getattr(mol, "ring_cx", 0.5 * (min(xs) + max(xs)) if xs else 0.0))
        mol.flip_h(preserve_stereo=False)
        for dec in getattr(mol, "_decorations", []) or []:
            if "x" in dec:
                dec["x"] = 2.0 * cx_before - float(dec["x"])
            if "angle_deg" in dec:
                dec["angle_deg"] = (180.0 - float(dec["angle_deg"])) % 360.0
        for hl in getattr(mol, "_highlights", []) or []:
            if "cx" in hl:
                hl["cx"] = 2.0 * cx_before - float(hl["cx"])
            if "points" in hl and isinstance(hl["points"], list):
                hl["points"] = [(2.0 * cx_before - float(px), float(py)) for px, py in hl["points"]]
        # Refresh label flipping for terminal heteroatoms (e.g. OH <-> HO)
        try:
            mol._auto_flip_labels()
        except Exception:
            pass

    lbl_item_name: Optional[str] = None
    if label:
        t_h = wb.text(
            str(label),
            below=target_item,
            gap=0.35 * bl,
            size=max(9.5, float(wb.caption_size or 10.0)),
            name=f"{target_item.name}_ent_lbl",
        )
        lbl_item_name = t_h.name

    return {
        "ok": True,
        "mol": target_item.name,
        "mode": m_low,
        "cloned": bool(clone_name),
        "flipped_stereo_bonds": flipped_bonds,
        "label_item": lbl_item_name,
    }


def toggle_atom_numbers(
    wb: Canvas,
    mol_name: str,
    *,
    show: bool = True,
    prefix: str = "",
    start: int = 1,
    color: str = "#2563EB",
    carbons_only: bool = False,
) -> Dict[str, Any]:
    """Show or hide crisp indexed atom numbers (e.g. 1, 2, 3... or C1, C2...) alongside atoms."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)

    # Remove existing atom_number annotations first so toggling is idempotent
    tag_key = f"atom_nums_{item.name}"
    wb._items = [
        it
        for it in wb._items
        if not (isinstance(it, _VectorDrawingItem) and it.meta.get("atom_numbers_for") == item.name)
    ]
    if not show:
        return {"ok": True, "mol": item.name, "shown": False, "count": 0}

    bl = max(1.0, float(wb.bond_length or 25.2))
    col_hex = normalize_hex_color(color)
    adj: Dict[str, List[Tuple[float, float]]] = {nid: [] for nid in mol._nodes}
    for b in mol._bonds:
        u, v = str(b["b"]), str(b["e"])
        if u in mol._nodes and v in mol._nodes:
            adj[u].append((float(mol._nodes[v]["x"]), float(mol._nodes[v]["y"])))
            adj[v].append((float(mol._nodes[u]["x"]), float(mol._nodes[u]["y"])))

    # Order atoms left-to-right, top-to-bottom deterministically
    ordered_nids = sorted(
        mol._nodes.keys(),
        key=lambda k: (round(float(mol._nodes[k]["x"]) / 3.0), round(float(mol._nodes[k]["y"]) / 3.0)),
    )

    texts: List[_TextItem] = []
    num = int(start)
    for nid in ordered_nids:
        nd = mol._nodes[nid]
        sym = _node_symbol(nd)
        if carbons_only and sym not in ("C", "CH", "CH2", "CH3", ""):
            continue
        ax, ay = float(nd["x"]), float(nd["y"])
        # Push number outward away from average neighbor vector
        nbs = adj.get(nid) or []
        if nbs:
            vx = sum(ax - nx for nx, _ in nbs)
            vy = sum(ay - ny for _, ny in nbs)
            vl = math.hypot(vx, vy)
            if vl < 1e-3:
                dx_u, dy_u = 0.0, -1.0
            else:
                dx_u, dy_u = vx / vl, vy / vl
        else:
            dx_u, dy_u = 0.7, -0.7
        has_long_lbl = bool(nd.get("label_display") or (sym and sym not in ("C", "")))
        if has_long_lbl and len(str(nd.get("label_display") or sym)) >= 2:
            # Place above multi-character terminal labels (e.g. CO2Me, OBn) so number never collides with group text
            tx_n, ty_n = ax, ay - 0.58 * bl
        else:
            off = 0.38 * bl
            tx_n, ty_n = ax + off * dx_u, ay + off * dy_u
        texts.append(
            make_vector_text(
                f"{prefix}{num}",
                x=tx_n,
                y=ty_n,
                size=max(7.5, float(wb.label_size or 10.5) * 0.74),
                color=col_hex,
                bold=True,
            )
        )
        num += 1

    v_item = _VectorDrawingItem(
        texts=texts,
        meta={"atom_numbers_for": item.name, "prefix": prefix, "start": int(start)},
        name=tag_key,
        semantic_role="atom_numbers",
    )
    register_canvas_item(wb, v_item)
    return {
        "ok": True,
        "mol": item.name,
        "shown": True,
        "count": len(texts),
        "layer_item": v_item.name,
    }


def group_items(
    wb: Canvas,
    names: Sequence[str],
    *,
    group_name: Optional[str] = None,
) -> Dict[str, Any]:
    """Create a persistent logical group of canvas items (moves/selects together)."""
    valid_names = {it.name for it in wb._items}
    members = [str(n) for n in names if str(n) in valid_names]
    # Deduplicate preserving order
    members = list(dict.fromkeys(members))
    if len(members) < 2:
        raise ValueError("group_items requires at least 2 existing canvas item names.")

    groups = dict(wb.metadata.get("groups") or {})
    # Remove members from any prior group so group membership stays clean and non-overlapping
    for gk in list(groups.keys()):
        rem = [m for m in groups[gk] if m not in members]
        if len(rem) < 2:
            groups.pop(gk, None)
        else:
            groups[gk] = rem

    gname = str(group_name or "").strip()
    if not gname:
        idx = 1
        while f"group_{idx}" in groups:
            idx += 1
        gname = f"group_{idx}"
    groups[gname] = members
    wb.metadata["groups"] = groups
    return {"ok": True, "group": gname, "members": members}


def ungroup_items(wb: Canvas, group_or_member: str) -> Dict[str, Any]:
    """Dissolve a logical group by group name or by any member item name."""
    groups = dict(wb.metadata.get("groups") or {})
    key = str(group_or_member or "").strip()
    removed_group: Optional[str] = None
    removed_members: List[str] = []

    if key in groups:
        removed_group = key
        removed_members = list(groups.pop(key))
    else:
        for gk, mems in list(groups.items()):
            if key in mems:
                removed_group = gk
                removed_members = list(groups.pop(gk))
                break

    wb.metadata["groups"] = groups
    return {
        "ok": True,
        "ungrouped": removed_group is not None,
        "group": removed_group,
        "members": removed_members,
    }


def get_item_group(wb: Canvas, item_name: str) -> Optional[Tuple[str, List[str]]]:
    """Return (group_name, members) if `item_name` belongs to an active logical group."""
    groups = wb.metadata.get("groups") or {}
    valid = {it.name for it in wb._items}
    for gk, mems in groups.items():
        if item_name in mems:
            live_mems = [m for m in mems if m in valid]
            if len(live_mems) >= 2:
                return str(gk), live_mems
    return None


def reorder_z(
    wb: Canvas,
    target_names: Union[str, Sequence[str]],
    *,
    action: str = "front",
) -> Dict[str, Any]:
    """Adjust item z-order on the Canvas: 'front' | 'back' | 'forward' | 'backward'."""
    t_list = [target_names] if isinstance(target_names, str) else list(target_names)
    t_set = {str(n) for n in t_list}
    act = str(action or "front").strip().lower()
    if act not in ("front", "back", "forward", "backward"):
        raise ValueError(f"Unknown z-order action {action!r}. Use 'front', 'back', 'forward', or 'backward'.")

    items = list(wb._items)
    if not any(it.name in t_set for it in items):
        raise KeyError(f"No matching items found for z-order reorder: {sorted(t_set)}")

    if act == "front":
        rest = [it for it in items if it.name not in t_set]
        moved = [it for it in items if it.name in t_set]
        wb._items = rest + moved
    elif act == "back":
        rest = [it for it in items if it.name not in t_set]
        moved = [it for it in items if it.name in t_set]
        wb._items = moved + rest
    elif act == "forward":
        for i in range(len(items) - 2, -1, -1):
            if items[i].name in t_set and items[i + 1].name not in t_set:
                items[i], items[i + 1] = items[i + 1], items[i]
        wb._items = items
    elif act == "backward":
        for i in range(1, len(items)):
            if items[i].name in t_set and items[i - 1].name not in t_set:
                items[i], items[i - 1] = items[i - 1], items[i]
        wb._items = items

    return {
        "ok": True,
        "action": act,
        "targets": [it.name for it in wb._items if it.name in t_set],
        "order": [it.name for it in wb._items],
    }
