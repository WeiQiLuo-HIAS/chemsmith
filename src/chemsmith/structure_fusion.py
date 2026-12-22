"""ChemSmith Pro v0.8.6 Core 1: In-Place Ring Fusion, Spiro Growth, Fragment Join & Canvas-Wide Chemical Batch Replace.

Dual-native core (Agent 1-line semantic invocation with zero coordinate math + Human right-click/menu):
1. `fuse_ring`: Zero-distortion ring fusion onto any existing bond (`benzene`, `cyclohexane`,
   `cyclopentane`, `cyclobutane`, `cyclopropane`, `cycloheptane`, `pyridine`, `furan`,
   `thiophene`, `pyrrole`, `tetrahydrofuran`, `piperidine`) with automatic open-side selection
   and valence-safe aromatic Kekule double-bond balancing.
2. `spiro_ring`: Grow a spiro ring directly onto any atom vertex along its most open angular sector.
3. `join_molecules`: Translate, orient, and fuse two separate canvas molecules into one single
   editable molecule (with optional `replace_leaving=True` cross-coupling condensation that drops
   terminal leaving groups like `Br` + `B(OH)2` and stitches their parent carbons directly).
4. `batch_replace_on_canvas`: Chemistry-aware Find & Replace across ALL unlocked molecules, arrow
   conditions, and labels on a canvas — automatically preserving left-flipped substituent syntax
   (e.g., replacing `OBn` -> `OBz` turns `OBn` into `OBz` AND left-facing `BnO` into `BzO`).
"""

from __future__ import annotations

import copy
import math
import re
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from .snap_align import _unwrap_item
from .surgical import (
    _check_not_locked,
    _get_mol_item,
    _mol_adjacency,
    _node_symbol,
    _pick_best_growth_angle_deg,
    _resolve_atom_ref,
)
from .top_journal_primitives import _FLIPPED_ABBR_EQUIV, _find_bond_by_ref
from .workbench.canvas import Canvas, _ArrowItem, _MolItem, _TextItem
from .workbench.mol import Mol, _DEFAULT_BL
from .workbench.rich import normalize_hex_color, parse_workbench_text

__all__ = [
    "FUSE_RING_SPECS",
    "fuse_ring",
    "spiro_ring",
    "join_molecules",
    "batch_replace_on_canvas",
]

# Ring template specs:
# size: number of vertices in ring
# aromatic: whether to alternate double bonds smoothly with shared bond order
# heteroatoms: mapping of new-vertex index (0..size-3 in fusion, or 0..size-2 in spiro) -> element/label
FUSE_RING_SPECS: Dict[str, Dict[str, Any]] = {
    "benzene": {"size": 6, "aromatic": True, "heteroatoms": {}, "zh": "苯环"},
    "cyclohexane": {"size": 6, "aromatic": False, "heteroatoms": {}, "zh": "环己烷"},
    "cyclopentane": {"size": 5, "aromatic": False, "heteroatoms": {}, "zh": "环戊烷"},
    "cyclobutane": {"size": 4, "aromatic": False, "heteroatoms": {}, "zh": "环丁烷"},
    "cyclopropane": {"size": 3, "aromatic": False, "heteroatoms": {}, "zh": "环丙烷"},
    "cycloheptane": {"size": 7, "aromatic": False, "heteroatoms": {}, "zh": "环庚烷"},
    "pyridine": {"size": 6, "aromatic": True, "heteroatoms": {1: "N"}, "zh": "吡啶环"},
    "pyrimidine": {"size": 6, "aromatic": True, "heteroatoms": {1: "N", 3: "N"}, "zh": "嘧啶环"},
    "furan": {"size": 5, "aromatic": False, "heteroatoms": {1: "O"}, "double_edges": (0, 2), "zh": "呋喃环"},
    "thiophene": {"size": 5, "aromatic": False, "heteroatoms": {1: "S"}, "double_edges": (0, 2), "zh": "噻吩环"},
    "pyrrole": {"size": 5, "aromatic": False, "heteroatoms": {1: "NH"}, "double_edges": (0, 2), "zh": "吡咯环"},
    "tetrahydrofuran": {"size": 5, "aromatic": False, "heteroatoms": {1: "O"}, "zh": "四氢呋喃 (THF)"},
    "thf": {"size": 5, "aromatic": False, "heteroatoms": {1: "O"}, "zh": "四氢呋喃 (THF)"},
    "piperidine": {"size": 6, "aromatic": False, "heteroatoms": {1: "NH"}, "zh": "哌啶环"},
    "oxetane": {"size": 4, "aromatic": False, "heteroatoms": {1: "O"}, "zh": "氧杂环丁烷"},
}

_ELEMENT_Z: Dict[str, Tuple[int, int]] = {
    "N": (7, 0),
    "NH": (7, 1),
    "O": (8, 0),
    "S": (16, 0),
    "P": (15, 0),
    "B": (5, 0),
}


def _apply_hetero_to_node(mol: Mol, nid: str, sym: str, color: str) -> None:
    s = str(sym or "").strip()
    if not s or s == "C":
        return
    if s in _ELEMENT_Z:
        z, nh = _ELEMENT_Z[s]
        nd = mol._nodes[nid]
        nd["element"] = z
        nd["num_h"] = nh
        nd["color"] = color
        nd["label_display"] = ""
        nd["label_spans"] = None
    else:
        mol.set_label(nid, s, color=color)


def _add_bond_raw(
    mol: Mol,
    u: str,
    v: str,
    *,
    order: str = "1",
    display: str = "",
    double_position: str = "",
    color: str = "#000000",
) -> str:
    bid = mol._alloc_id()
    mol._bonds.append(
        {
            "id": bid,
            "b": u,
            "e": v,
            "order": str(order),
            "display": str(display),
            "double_position": str(double_position) if str(order) == "2" else "",
            "color": color,
            "z": 1,
            "crossing_bonds": [],
            "is_markush": False,
        }
    )
    return bid


def _min_clearance_to_existing(pts: Sequence[Tuple[float, float]], mol: Mol, exclude: Set[str]) -> float:
    other = [(float(nd["x"]), float(nd["y"])) for nid, nd in mol._nodes.items() if nid not in exclude]
    if not other:
        return 1e6
    best = 1e9
    for px, py in pts:
        for ox, oy in other:
            d = math.hypot(px - ox, py - oy)
            if d < best:
                best = d
    return best


def fuse_ring(
    wb: Canvas,
    mol_name: str,
    bond_ref: Union[str, Sequence[Any]],
    *,
    ring_kind: str = "benzene",
    side: str = "auto",
    color: Optional[str] = None,
) -> Dict[str, Any]:
    """Fuse a new regular chemical ring directly onto an existing bond of `mol_name` with zero core distortion."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)

    rk = str(ring_kind or "benzene").strip().lower().replace("-", "_").replace(" ", "_")
    spec = FUSE_RING_SPECS.get(rk)
    if spec is None:
        raise ValueError(f"Unknown ring_kind '{ring_kind}'. Supported: {', '.join(FUSE_RING_SPECS.keys())}")

    bond = _find_bond_by_ref(mol, bond_ref, wb, item)
    if bond is None:
        raise KeyError(f"Could not find bond '{bond_ref}' on molecule '{mol_name}'.")

    u_id, v_id = str(bond["b"]), str(bond["e"])
    nu, nv = mol._nodes[u_id], mol._nodes[v_id]
    ux, uy = float(nu["x"]), float(nu["y"])
    vx, vy = float(nv["x"]), float(nv["y"])
    dx, dy = vx - ux, vy - uy
    L = math.hypot(dx, dy)
    if L < 1e-3:
        raise ValueError("Selected bond has zero length; cannot fuse ring.")

    n_sides = int(spec["size"])
    mx, my = 0.5 * (ux + vx), 0.5 * (uy + vy)
    # Two perpendicular unit normals to bond u -> v
    nx1, ny1 = -dy / L, dx / L
    nx2, ny2 = dy / L, -dx / L
    apothem = L / (2.0 * math.tan(math.pi / float(n_sides)))
    radius = L / (2.0 * math.sin(math.pi / float(n_sides)))

    def _build_side_pts(nx: float, ny: float) -> Tuple[Tuple[float, float], List[Tuple[float, float]]]:
        cx, cy = mx + nx * apothem, my + ny * apothem
        # Traverse around polygon center starting from v, moving away from u back around to u
        ang_u = math.atan2(uy - cy, ux - cx)
        ang_v = math.atan2(vy - cy, vx - cx)
        step = (ang_v - ang_u + math.pi) % (2.0 * math.pi) - math.pi
        # Continue in the same angular direction from v around the far side back to u
        pts_new: List[Tuple[float, float]] = []
        for k in range(1, n_sides - 1):
            a = ang_v + step * float(k)
            pts_new.append((cx + radius * math.cos(a), cy + radius * math.sin(a)))
        return (cx, cy), pts_new

    c1, pts1 = _build_side_pts(nx1, ny1)
    c2, pts2 = _build_side_pts(nx2, ny2)
    sd = str(side or "auto").strip().lower()
    if sd in ("left", "pos", "+"):
        center, new_pts = c1, pts1
    elif sd in ("right", "neg", "-", "flip"):
        center, new_pts = c2, pts2
    else:
        clr1 = _min_clearance_to_existing(pts1, mol, {u_id, v_id})
        clr2 = _min_clearance_to_existing(pts2, mol, {u_id, v_id})
        center, new_pts = (c1, pts1) if clr1 >= clr2 else (c2, pts2)

    col_hex = normalize_hex_color(color) if color else str(bond.get("color", "#000000"))
    het_map: Dict[int, str] = dict(spec.get("heteroatoms") or {})

    new_nids: List[str] = []
    for idx_v, (px, py) in enumerate(new_pts):
        nd = mol._make_carbon_node(px, py, color=col_hex)
        nid = nd["id"]
        mol._nodes[nid] = nd
        if idx_v in het_map:
            _apply_hetero_to_node(mol, nid, het_map[idx_v], col_hex)
        new_nids.append(nid)

    # Ring boundary edges going from v -> new_nids[0] -> ... -> new_nids[-1] -> u
    chain_ids = [v_id] + new_nids + [u_id]
    shared_is_double = str(bond.get("order", "1")) in ("2", "2.0", "1.5")

    def _current_bond_order_sum(target_nid: str) -> float:
        tot = 0.0
        for bb in mol._bonds:
            if str(bb.get("b")) == target_nid or str(bb.get("e")) == target_nid:
                raw_o = str(bb.get("order", "1") or "1")
                tot += 2.0 if raw_o in ("2", "2.0") else (3.0 if raw_o in ("3", "3.0") else (1.5 if raw_o == "1.5" else 1.0))
        return tot

    used_u = _current_bond_order_sum(u_id)
    used_v = _current_bond_order_sum(v_id)

    double_edge_indices: Set[int] = set()
    if spec.get("aromatic") and n_sides == 6:
        # Valence-safe Kekule balancing:
        # - If either bridgehead carbon already has bond-order sum >= 3 (e.g. benzene + benzene -> naphthalene,
        #   regardless of whether the clicked bond is single or double!), edges 0 (at v) & 4 (at u) MUST stay
        #   single so bridgeheads stay strictly 4-valent; put 2 double bonds on edges 1 & 3!
        # - If both bridgeheads are saturated (bond-order sum <= 2, e.g. cyclohexane + benzene -> tetralin),
        #   upgrade the shared bond to double (if single) and place double bonds on edges 1 & 3 -> 3 double bonds total!
        if shared_is_double or used_u >= 2.5 or used_v >= 2.5:
            double_edge_indices = {1, 3}
        else:
            bond["order"] = "2"
            bond["double_position"] = "Center"
            double_edge_indices = {1, 3}
    elif spec.get("double_edges"):
        for ei in spec["double_edges"]:
            e_idx = int(ei)
            if e_idx == 0 and (shared_is_double or used_v >= 2.5):
                continue
            if e_idx == len(chain_ids) - 2 and (shared_is_double or used_u >= 2.5):
                continue
            double_edge_indices.add(e_idx)

    new_bids: List[str] = []
    for idx_e in range(len(chain_ids) - 1):
        a_id, b_id = chain_ids[idx_e], chain_ids[idx_e + 1]
        ord_s = "2" if idx_e in double_edge_indices else "1"
        dp_s = ""
        if ord_s == "2":
            ax, ay = float(mol._nodes[a_id]["x"]), float(mol._nodes[a_id]["y"])
            bx, by = float(mol._nodes[b_id]["x"]), float(mol._nodes[b_id]["y"])
            # Cross product of edge (a->b) with vector to ring center puts double stroke strictly INSIDE the ring!
            cross_in = (bx - ax) * (center[1] - ay) - (by - ay) * (center[0] - ax)
            dp_s = "Left" if cross_in >= 0.0 else "Right"
        new_bids.append(_add_bond_raw(mol, a_id, b_id, order=ord_s, double_position=dp_s, color=col_hex))

    mol._stamp_recipe = None
    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    return {
        "ok": True,
        "mol_name": mol_name,
        "ring_kind": rk,
        "shared_bond": [u_id, v_id],
        "added_nodes": new_nids,
        "added_bonds": new_bids,
        "ring_center_bl": [round(center[0] / bl, 2), round(center[1] / bl, 2)],
    }


def spiro_ring(
    wb: Canvas,
    mol_name: str,
    atom_ref: Union[int, str, Tuple[float, float], Dict[str, Any]],
    *,
    ring_kind: str = "cyclopentane",
    angle_deg: Optional[float] = None,
    color: Optional[str] = None,
) -> Dict[str, Any]:
    """Grow a regular spiro ring directly onto an existing atom vertex along its most open direction."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)

    rk = str(ring_kind or "cyclopentane").strip().lower().replace("-", "_").replace(" ", "_")
    spec = FUSE_RING_SPECS.get(rk)
    if spec is None:
        raise ValueError(f"Unknown ring_kind '{ring_kind}'. Supported: {', '.join(FUSE_RING_SPECS.keys())}")

    nid = _resolve_atom_ref(wb, item, mol, atom_ref)
    nd0 = mol._nodes[nid]
    ax, ay = float(nd0["x"]), float(nd0["y"])
    bl = max(1.0, float(mol.bond_length or wb.bond_length or _DEFAULT_BL))
    n_sides = int(spec["size"])
    radius = bl / (2.0 * math.sin(math.pi / float(n_sides)))

    dir_deg = float(angle_deg) if angle_deg is not None else _pick_best_growth_angle_deg(mol, nid)
    dir_rad = math.radians(dir_deg)
    cx = ax + radius * math.cos(dir_rad)
    cy = ay + radius * math.sin(dir_rad)
    base_ang = math.atan2(ay - cy, ax - cx)
    step = 2.0 * math.pi / float(n_sides)

    col_hex = normalize_hex_color(color) if color else str(nd0.get("color", "#000000"))
    het_map: Dict[int, str] = dict(spec.get("heteroatoms") or {})

    new_nids: List[str] = []
    for k in range(1, n_sides):
        ang = base_ang + step * float(k)
        px = cx + radius * math.cos(ang)
        py = cy + radius * math.sin(ang)
        nd = mol._make_carbon_node(px, py, color=col_hex)
        mol._nodes[nd["id"]] = nd
        if (k - 1) in het_map:
            _apply_hetero_to_node(mol, nd["id"], het_map[k - 1], col_hex)
        new_nids.append(nd["id"])

    ring_ids = [nid] + new_nids + [nid]
    new_bids: List[str] = []
    for i in range(n_sides):
        new_bids.append(_add_bond_raw(mol, ring_ids[i], ring_ids[i + 1], order="1", color=col_hex))

    mol._stamp_recipe = None
    return {
        "ok": True,
        "mol_name": mol_name,
        "spiro_atom": nid,
        "ring_kind": rk,
        "added_nodes": new_nids,
        "added_bonds": new_bids,
        "angle_deg": round(dir_deg, 1),
    }


def _drop_terminal_leaving_atom(mol: Mol, nid: str) -> str:
    """If `nid` is a degree-1 terminal leaving atom/group, remove it and return its parent atom ID."""
    adj = _mol_adjacency(mol)
    nbs = adj.get(nid, ())
    if len(nbs) != 1:
        return nid
    parent_id, _ = nbs[0]
    mol._nodes.pop(nid, None)
    mol._bonds = [b for b in mol._bonds if str(b.get("b")) != nid and str(b.get("e")) != nid]
    return parent_id


def join_molecules(
    wb: Canvas,
    mol_a: str,
    atom_a: Union[int, str],
    mol_b: str,
    atom_b: Union[int, str],
    *,
    bond_type: str = "single",
    replace_leaving: bool = False,
    new_name: Optional[str] = None,
    color: Optional[str] = None,
) -> Dict[str, Any]:
    """Translate, orient, and merge two separate canvas molecules into one single editable molecule."""
    if mol_a == mol_b:
        raise ValueError("join_molecules requires two distinct molecules on the canvas.")
    item_a, ma = _get_mol_item(wb, mol_a)
    item_b, mb_live = _get_mol_item(wb, mol_b)
    _check_not_locked(item_a)
    _check_not_locked(item_b)

    nid_a = _resolve_atom_ref(wb, item_a, ma, atom_a)
    nid_b = _resolve_atom_ref(wb, item_b, mb_live, atom_b)

    mb = copy.deepcopy(mb_live)
    bl = max(1.0, float(ma.bond_length or wb.bond_length or _DEFAULT_BL))

    # Optional cross-coupling condensation: drop terminal leaving groups before stitching parents
    if replace_leaving:
        nid_a = _drop_terminal_leaving_atom(ma, nid_a)
        nid_b = _drop_terminal_leaving_atom(mb, nid_b)

    # Pick open growth direction on mol_a and align mol_b's open direction opposite to it
    ang_a = math.radians(_pick_best_growth_angle_deg(ma, nid_a))
    ang_b = math.radians(_pick_best_growth_angle_deg(mb, nid_b))
    # Rotate mol_b around atom_b so ang_b points toward atom_a (i.e., ang_a + pi)
    rot_rad = (ang_a + math.pi) - ang_b

    bx0, by0 = float(mb._nodes[nid_b]["x"]), float(mb._nodes[nid_b]["y"])
    cos_r, sin_r = math.cos(rot_rad), math.sin(rot_rad)
    target_bx = float(ma._nodes[nid_a]["x"]) + bl * math.cos(ang_a)
    target_by = float(ma._nodes[nid_a]["y"]) + bl * math.sin(ang_a)

    # Remap all node IDs from mol_b into mol_a cleanly without collisions
    id_map: Dict[str, str] = {}
    for old_nid, nd in mb._nodes.items():
        new_nid = ma._alloc_id()
        id_map[old_nid] = new_nid
        rx, ry = float(nd["x"]) - bx0, float(nd["y"]) - by0
        nx = target_bx + rx * cos_r - ry * sin_r
        ny = target_by + rx * sin_r + ry * cos_r
        nd_copy = copy.deepcopy(nd)
        nd_copy["id"] = new_nid
        nd_copy["x"] = round(nx, 2)
        nd_copy["y"] = round(ny, 2)
        ma._nodes[new_nid] = nd_copy

    for b in mb._bonds:
        u_old, v_old = str(b.get("b", "")), str(b.get("e", ""))
        if u_old in id_map and v_old in id_map:
            b_copy = copy.deepcopy(b)
            b_copy["id"] = ma._alloc_id()
            b_copy["b"] = id_map[u_old]
            b_copy["e"] = id_map[v_old]
            ma._bonds.append(b_copy)

    # Add connecting bond between nid_a and mapped nid_b
    st_key = str(bond_type or "single").strip().lower().replace("-", "_")
    order_s = {"single": "1", "double": "2", "triple": "3"}.get(st_key, "1")
    disp_s = {"wedge": "WedgeBegin", "hash": "WedgedHashBegin", "wavy": "Wavy", "bold": "Bold", "dashed": "Dash"}.get(st_key, "")
    col_hex = normalize_hex_color(color) if color else "#000000"
    conn_bid = _add_bond_raw(ma, nid_a, id_map[nid_b], order=order_s, display=disp_s, color=col_hex)
    ma._stamp_recipe = None

    # Remove consumed mol_b from canvas cleanly
    if item_b in wb._items:
        wb._items.remove(item_b)
    if getattr(item_b, "name", None):
        wb._named.pop(item_b.name, None)
    if getattr(item_b, "item_id", None):
        wb._by_id.pop(item_b.item_id, None)

    final_name = item_a.name
    if new_name and str(new_name).strip() and str(new_name).strip() != item_a.name:
        old_nm = item_a.name
        new_nm = str(new_name).strip()
        wb._named.pop(old_nm, None)
        item_a.name = new_nm
        wb._named[new_nm] = wb._by_id.get(item_a.item_id) or item_a
        final_name = new_nm

    return {
        "ok": True,
        "merged_mol": final_name,
        "removed_mol": mol_b,
        "junction_atoms": [nid_a, id_map[nid_b]],
        "junction_bond": conn_bid,
        "total_atoms": len(ma._nodes),
        "replace_leaving": bool(replace_leaving),
    }


# ---------------------------------------------------------------------------
# 4. Canvas-Wide Chemical Structure & Condition Batch Replace
# ---------------------------------------------------------------------------

# Preferred left-facing reversal for common protecting/functional groups
_RIGHT_TO_LEFT_LABEL: Dict[str, str] = {
    "OH": "HO",
    "OMe": "MeO",
    "OEt": "EtO",
    "OBn": "BnO",
    "OBz": "BzO",
    "OAc": "AcO",
    "OPiv": "PivO",
    "OTs": "TsO",
    "OMs": "MsO",
    "OTf": "TfO",
    "OTBS": "TBSO",
    "OTMS": "TMSO",
    "OTIPS": "TIPSO",
    "OPMB": "PMBO",
    "CF3": "F3C",
    "OCF3": "F3CO",
    "NO2": "O2N",
    "CN": "NC",
    "NH2": "H2N",
    "NHAc": "AcNH",
    "NHBoc": "BocHN",
    "CO2H": "HO2C",
    "CO2Me": "MeO2C",
    "CO2Et": "EtO2C",
    "STol": "TolS",
    "SPh": "PhS",
    "SMe": "MeS",
    "OABz": "ABzO",
}


def _left_flipped_form(label: str) -> str:
    s = str(label or "").strip()
    if s in _RIGHT_TO_LEFT_LABEL:
        return _RIGHT_TO_LEFT_LABEL[s]
    # Generic O<X> -> <X>O / S<X> -> <X>S for custom nicknames like OABz -> ABzO
    if len(s) >= 3 and s[0] in ("O", "S") and s[1].isupper():
        return f"{s[1:]}{s[0]}"
    return s


def _match_set_for_group(token: str) -> Set[str]:
    low = str(token or "").strip().lower()
    out: Set[str] = {low}
    if low in _FLIPPED_ABBR_EQUIV:
        out.update(_FLIPPED_ABBR_EQUIV[low])
    lf = _left_flipped_form(token).lower()
    out.add(lf)
    # Also map reverse O<X> <-> <X>O
    if len(low) >= 3 and low[-1] in ("o", "s"):
        out.add(low[-1] + low[:-1])
    return out


def batch_replace_on_canvas(
    wb: Canvas,
    old_text: str,
    new_text: str,
    *,
    scope: str = "all",
    targets: Optional[Sequence[str]] = None,
    recolor: Optional[str] = None,
    bold: bool = False,
) -> Dict[str, Any]:
    """Chemistry-aware Find & Replace across all unlocked molecules, arrow conditions, and text items on canvas.

    - Preserves left/right facing substituent orientation (e.g., `OBn`->`OBz` turns `BnO` into `BzO` automatically).
    - Updates arrow `above_text` / `below_text` and rendered `_TextItem` spans cleanly.
    """
    src_s = str(old_text or "").strip()
    dst_s = str(new_text or "").strip()
    if not src_s:
        raise ValueError("old_text cannot be empty.")

    sc = str(scope or "all").strip().lower()
    target_set = set(targets) if targets else None
    match_lows = _match_set_for_group(src_s)
    col_hex = normalize_hex_color(recolor) if recolor else None

    mol_hits: List[Dict[str, Any]] = []
    cond_hits: List[str] = []

    for raw_it in wb._items:
        it = _unwrap_item(raw_it)
        if getattr(it, "locked", False):
            continue
        if target_set is not None and it.name not in target_set:
            continue

        if isinstance(it, _MolItem) and sc in ("all", "molecules", "mol"):
            mol = it.mol
            adj = _mol_adjacency(mol)
            replaced_nids: List[str] = []
            for nid, nd in list(mol._nodes.items()):
                disp = _node_symbol(nd)
                if disp.lower() in match_lows:
                    # Determine whether this substituent sits to the left of its parent atom
                    is_left = str(nd.get("label_just", "")).lower() == "right"
                    nbs = adj.get(nid, ())
                    if len(nbs) == 1:
                        pnd = mol._nodes[nbs[0][0]]
                        is_left = float(nd["x"]) < float(pnd["x"]) - 1.0
                    new_disp = _left_flipped_form(dst_s) if is_left else dst_s
                    mol.set_label(nid, new_disp, color=col_hex or nd.get("color", "#000000"))
                    mol._nodes[nid]["label_just"] = "Right" if is_left else "Left"
                    if col_hex or bold:
                        for b in mol._bonds:
                            if str(b.get("b")) == nid or str(b.get("e")) == nid:
                                if col_hex:
                                    b["color"] = col_hex
                                if bold:
                                    b["display"] = "Bold"
                    replaced_nids.append(nid)
            if replaced_nids:
                mol_hits.append({"mol": it.name, "count": len(replaced_nids), "nodes": replaced_nids})

        elif isinstance(it, _ArrowItem) and sc in ("all", "conditions", "arrows", "text"):
            changed_arrow = False
            if it.above_text and src_s in it.above_text:
                it.above_text = it.above_text.replace(src_s, dst_s)
                changed_arrow = True
            if it.below_text and src_s in it.below_text:
                it.below_text = it.below_text.replace(src_s, dst_s)
                changed_arrow = True
            for lb in it.labels:
                pt = lb.plain_text()
                if src_s in pt:
                    new_pt = pt.replace(src_s, dst_s)
                    lb.raw_content = new_pt
                    lb.spans = parse_workbench_text(
                        new_pt,
                        default_color=col_hex or lb.dominant_color(),
                        default_bold=bool(lb.default_bold or bold),
                        default_italic=lb.default_italic,
                        default_size=lb.size,
                        default_font=lb.font_family,
                    )
                    changed_arrow = True
            if changed_arrow:
                cond_hits.append(str(it.name))

        elif isinstance(it, _TextItem) and sc in ("all", "conditions", "text"):
            pt = it.plain_text()
            if src_s in pt:
                new_pt = pt.replace(src_s, dst_s)
                it.raw_content = new_pt
                it.spans = parse_workbench_text(
                    new_pt,
                    default_color=col_hex or it.dominant_color(),
                    default_bold=bool(it.default_bold or bold),
                    default_italic=it.default_italic,
                    default_size=it.size,
                    default_font=it.font_family,
                )
                cond_hits.append(str(it.name))

    total_mol_sites = sum(h["count"] for h in mol_hits)
    return {
        "ok": True,
        "old_text": src_s,
        "new_text": dst_s,
        "scope": sc,
        "molecule_sites_replaced": total_mol_sites,
        "molecules_modified": mol_hits,
        "conditions_modified": cond_hits,
        "total_changes": total_mol_sites + len(cond_hits),
    }
