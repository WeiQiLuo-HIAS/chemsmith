"""ChemSmith Pro v0.8.2: ChemDraw-Parity Vector, Stereo, Crossing, Orbital, Delocalized Ring & Polymer Core.

Pure dual-use core (1-second human tool + zero-glue Agent API, discipline-neutral):
1. `grow_acyclic_chain`: Acyclic zig-zag carbon/heteroatom chain tool (from blank canvas or attached to any atom).
2. `invert_stereocenter`: One-click wedge <-> hash stereocenter inversion with deterministic CIP re-verification.
3. `flip_double_bond`: Exact reflection of one side of a C=C/C=N double bond to flip (E) <-> (Z) with zero distortion.
4. `resolve_bond_crossings`: Automatic 2D intersection detection + ChemDraw `CrossingBonds` white knockout breaks
   with Z-order separation and one-click over/under swapping for 3D cages, bridged rings, and macrocycles.
5. `add_orbital`: Full chemical orbital family (`s`, `p`, `sp`, `sp2`, `sp3`, `lobe`, `dz2`, `dxy`) with phase shading.
6. `add_delocalized_ring`: Inscribed aromatic circle (e.g. Cp-, benzene) and delocalized pi dashed arc (allyl, carboxylate).
7. `add_bezier_curve`: Smooth freeform curve / closed shaded contour (membranes, catalyst surfaces, enzyme pockets).
8. `add_polymer_repeat`: Polymer/copolymer repeat brackets (`[ ]n`, `[A]m-[B]n`) with deterministic average MW calculation.
"""

from __future__ import annotations

import math
import uuid
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from .surgical import (
    _alloc_mol_bond_id,
    _alloc_mol_node_id,
    _check_not_locked,
    _find_small_rings,
    _get_mol_item,
    _mol_adjacency,
    _pick_best_growth_angle_deg,
    _resolve_atom_ref,
    compute_and_annotate_cip,
    extract_mol_anchors,
)
from .workbench.canvas import Canvas
from .workbench.mol import Mol, _DEFAULT_BL
from .workbench.rich import normalize_hex_color

__all__ = [
    "grow_acyclic_chain",
    "invert_stereocenter",
    "flip_double_bond",
    "resolve_bond_crossings",
    "add_orbital",
    "add_delocalized_ring",
    "add_bezier_curve",
    "add_polymer_repeat",
]


# ---------------------------------------------------------------------------
# 1. Acyclic Zig-Zag Chain Tool (`grow_acyclic_chain`)
# ---------------------------------------------------------------------------

def grow_acyclic_chain(
    wb: Canvas,
    length: int = 6,
    *,
    mol_name: Optional[str] = None,
    atom_ref: Optional[Union[int, str]] = None,
    origin_bl: Tuple[float, float] = (0.0, 0.0),
    direction_deg: Optional[float] = None,
    terminal_group: Optional[str] = None,
    color: str = "#000000",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Draw a standard 120° zig-zag carbon chain on blank canvas OR grow it in-place from an existing atom."""
    n_carbons = max(2, min(60, int(length)))
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    col_hex = normalize_hex_color(color or "#000000")

    if mol_name is not None and atom_ref is not None:
        item, mol = _get_mol_item(wb, mol_name)
        _check_not_locked(item)
        cur_nid = _resolve_atom_ref(wb, item, mol, atom_ref)
        base_deg = float(direction_deg) if direction_deg is not None else _pick_best_growth_angle_deg(mol, cur_nid)
        added_ids: List[str] = []
        # Alternate +30° / -30° around `base_deg` for crisp ChemDraw 120° zig-zag geometry
        for step in range(n_carbons):
            ang = base_deg + (30.0 if (step % 2 == 0) else -30.0)
            new_nid = mol.grow_bond(cur_nid, style="single", angle_deg=ang, color=col_hex)
            added_ids.append(new_nid)
            cur_nid = new_nid
        if terminal_group and str(terminal_group).strip() and str(terminal_group).strip().upper() != "C":
            mol.set_label(cur_nid, str(terminal_group).strip(), color=col_hex)
        return {
            "ok": True,
            "mode": "attached",
            "mol_name": mol_name,
            "chain_length": n_carbons,
            "added_node_ids": added_ids,
            "tip_node_id": cur_nid,
        }

    # Standalone new zig-zag chain molecule placed at origin_bl
    smi = "C" * n_carbons
    m = Mol.stamp(smi, bond_length=bl, label_size=wb.label_size)
    # Re-layout coordinates cleanly along exact 120° zig-zag along `direction_deg` (default 0° = right)
    base_rad = math.radians(float(direction_deg or 0.0))
    # Traverse chain order starting from a degree-1 endpoint
    adj = _mol_adjacency(m)
    endpoints = [nid for nid, nbs in adj.items() if len(nbs) <= 1]
    start_id = sorted(endpoints)[0] if endpoints else next(iter(m._nodes.keys()))
    order_ids: List[str] = [start_id]
    seen: Set[str] = {start_id}
    cur = start_id
    while len(order_ids) < len(m._nodes):
        nxt_list = [nb for nb, _ in adj.get(cur, ()) if nb not in seen]
        if not nxt_list:
            break
        cur = nxt_list[0]
        seen.add(cur)
        order_ids.append(cur)

    cx, cy = 0.0, 0.0
    m._nodes[order_ids[0]]["x"] = 0.0
    m._nodes[order_ids[0]]["y"] = 0.0
    for idx in range(1, len(order_ids)):
        ang = base_rad + math.radians(-30.0 if (idx % 2 == 1) else 30.0)
        cx += bl * math.cos(ang)
        cy += bl * math.sin(ang)
        m._nodes[order_ids[idx]]["x"] = round(cx, 2)
        m._nodes[order_ids[idx]]["y"] = round(cy, 2)
        m._nodes[order_ids[idx]]["color"] = col_hex
    for b in m._bonds:
        b["color"] = col_hex
    if terminal_group and str(terminal_group).strip() and str(terminal_group).strip().upper() != "C":
        m.set_label(order_ids[-1], str(terminal_group).strip(), color=col_hex)

    mname = name or f"chain_C{n_carbons}_{uuid.uuid4().hex[:4]}"
    wb.place(m, at=(float(origin_bl[0]) * bl, float(origin_bl[1]) * bl), name=mname)
    return {
        "ok": True,
        "mode": "new",
        "mol_name": mname,
        "chain_length": n_carbons,
        "tip_node_id": order_ids[-1],
    }


# ---------------------------------------------------------------------------
# 2. Invert Stereocenter (`invert_stereocenter`) & Flip Double Bond E/Z
# ---------------------------------------------------------------------------

_WEDGE_TO_HASH = {
    "WedgeBegin": "WedgedHashBegin",
    "WedgeEnd": "WedgedHashEnd",
    "WedgedHashBegin": "WedgeBegin",
    "WedgedHashEnd": "WedgeEnd",
    "Hash": "WedgeBegin",
    "Wedge": "WedgedHashBegin",
}


def invert_stereocenter(
    wb: Canvas,
    mol_name: str,
    atom_ref: Union[int, str],
) -> Dict[str, Any]:
    """Invert wedge <-> hash stereo bonds attached to a chiral center and report updated CIP (R)/(S)."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    nid = _resolve_atom_ref(wb, item, mol, atom_ref)

    flipped: List[Dict[str, str]] = []
    incident_bonds = [b for b in mol._bonds if str(b.get("b", "")) == nid or str(b.get("e", "")) == nid]
    for b in incident_bonds:
        disp = str(b.get("display", "") or "").strip()
        if disp in _WEDGE_TO_HASH:
            new_disp = _WEDGE_TO_HASH[disp]
            b["display"] = new_disp
            flipped.append({"bond_id": str(b.get("id", "")), "from": disp, "to": new_disp})

    if not flipped and incident_bonds:
        # No stereo bond yet -> promote an exocyclic single bond to WedgeBegin so stereocenter becomes defined
        rings = _find_small_rings(mol, max_len=8)
        ring_atoms = {n for r in rings for n in r}
        cand = next(
            (b for b in incident_bonds if str(b.get("order", "1")) == "1" and (str(b.get("b")) not in ring_atoms or str(b.get("e")) not in ring_atoms)),
            incident_bonds[0],
        )
        # Ensure `b` is the chiral center so WedgeBegin widens away from it
        if str(cand.get("e")) == nid:
            cand["b"], cand["e"] = cand["e"], cand["b"]
        cand["display"] = "WedgeBegin"
        flipped.append({"bond_id": str(cand.get("id", "")), "from": "", "to": "WedgeBegin"})

    cip_info = compute_and_annotate_cip(wb, mol_name, annotate=False)
    center_cip = next((c["cip"] for c in (cip_info.get("chiral_centers") or []) if c["node_id"] == nid), None)
    return {
        "ok": True,
        "mol_name": mol_name,
        "node_id": nid,
        "flipped_bonds": flipped,
        "cip": center_cip,
    }


def flip_double_bond(
    wb: Canvas,
    mol_name: str,
    bond_ref: Optional[Union[str, Tuple[Union[int, str], Union[int, str]]]] = None,
) -> Dict[str, Any]:
    """Reflect one side of a non-ring double bond across the bond axis to flip (E) <-> (Z) cleanly."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)

    target_bond = None
    if bond_ref is None or (isinstance(bond_ref, str) and not bond_ref.strip()):
        # Auto-pick the first acyclic double bond so callers can simply request flip_ez(mol)
        ring_pairs: Set[frozenset] = set()
        for r in _find_small_rings(mol):
            for idx_r in range(len(r)):
                ring_pairs.add(frozenset((r[idx_r], r[(idx_r + 1) % len(r)])))
        for b in mol._bonds:
            if str(b.get("order", "1")) in ("2", "2.0"):
                u_c, v_c = str(b.get("b")), str(b.get("e"))
                if frozenset((u_c, v_c)) not in ring_pairs:
                    target_bond = b
                    break
        if target_bond is None:
            target_bond = next((b for b in mol._bonds if str(b.get("order", "1")) in ("2", "2.0")), None)
    elif isinstance(bond_ref, (tuple, list)) and len(bond_ref) == 2:
        u = _resolve_atom_ref(wb, item, mol, bond_ref[0])
        v = _resolve_atom_ref(wb, item, mol, bond_ref[1])
        target_bond = next((b for b in mol._bonds if {str(b.get("b")), str(b.get("e"))} == {u, v}), None)
    else:
        s = str(bond_ref).strip()
        anchors = extract_mol_anchors(wb, mol_name)["bonds"]
        for ba in anchors:
            if ba["som"].lower() == s.lower() or ba["bond_id"] == s:
                target_bond = next((b for b in mol._bonds if {str(b.get("b")), str(b.get("e"))} == {ba["u"], ba["v"]}), None)
                break
        if target_bond is None and "-" in s:
            ur, vr = [tok.strip() for tok in s.split("-", 1)]
            u = _resolve_atom_ref(wb, item, mol, int(ur) if ur.isdigit() else ur)
            v = _resolve_atom_ref(wb, item, mol, int(vr) if vr.isdigit() else vr)
            target_bond = next((b for b in mol._bonds if {str(b.get("b")), str(b.get("e"))} == {u, v}), None)

    if target_bond is None:
        dbl_hints = [
            f"{ba['som']} ({ba['u']}-{ba['v']})"
            for ba in extract_mol_anchors(wb, mol_name)["bonds"]
            if str(ba.get("order", "1")) in ("2", "2.0")
        ]
        raise KeyError(f"Double bond '{bond_ref}' not found on '{mol_name}'. Available double bonds: {dbl_hints}.")
    if str(target_bond.get("order", "1")) not in ("2", "2.0"):
        raise ValueError(f"Bond '{bond_ref}' is not a double bond (order={target_bond.get('order')}).")

    u, v = str(target_bond["b"]), str(target_bond["e"])
    adj = _mol_adjacency(mol)

    # BFS from v without crossing (u, v) to verify acyclic double bond and pick smaller side to reflect
    def _side(root: str, blocked: str) -> Set[str]:
        vis: Set[str] = {root}
        q = [root]
        while q:
            cur = q.pop()
            for nb, _ in adj.get(cur, ()):
                if cur == root and nb == blocked:
                    continue
                if nb not in vis:
                    vis.add(nb)
                    q.append(nb)
        return vis

    side_v = _side(v, u)
    if u in side_v:
        raise ValueError("Cannot flip E/Z on an endocyclic (ring) double bond.")
    side_u = _side(u, v)
    moving = side_v if len(side_v) <= len(side_u) else side_u
    pivot = v if moving is side_v else u

    # Reflect every node in `moving` (except pivot) across the line passing through u -- v
    x1, y1 = float(mol._nodes[u]["x"]), float(mol._nodes[u]["y"])
    x2, y2 = float(mol._nodes[v]["x"]), float(mol._nodes[v]["y"])
    dx, dy = x2 - x1, y2 - y1
    ln2 = dx * dx + dy * dy
    if ln2 < 1e-6:
        raise ValueError("Zero-length double bond cannot be flipped.")
    ux, uy = dx / math.sqrt(ln2), dy / math.sqrt(ln2)

    reflected_ids: List[str] = []
    for nid in moving:
        if nid == pivot:
            continue
        nd = mol._nodes[nid]
        px, py = float(nd["x"]) - x1, float(nd["y"]) - y1
        proj = px * ux + py * uy
        rx = x1 + 2.0 * proj * ux - px
        ry = y1 + 2.0 * proj * uy - py
        nd["x"] = round(rx, 2)
        nd["y"] = round(ry, 2)
        reflected_ids.append(nid)

    cip_info = compute_and_annotate_cip(wb, mol_name, annotate=False)
    ez_tag = next(
        (d["cip"] for d in (cip_info.get("double_bonds") or []) if {d["u"], d["v"]} == {u, v}),
        None,
    )
    return {
        "ok": True,
        "mol_name": mol_name,
        "bond": [u, v],
        "reflected_nodes": reflected_ids,
        "ez": ez_tag,
    }


# ---------------------------------------------------------------------------
# 3. Automatic 3D Bond Crossing Knockout Breaks (`resolve_bond_crossings`)
# ---------------------------------------------------------------------------

def _segments_strictly_intersect(
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    p3: Tuple[float, float],
    p4: Tuple[float, float],
) -> Optional[Tuple[float, float]]:
    """Return intersection point (x, y) if open segments (p1,p2) and (p3,p4) strictly cross away from endpoints."""
    x1, y1 = p1
    x2, y2 = p2
    x3, y3 = p3
    x4, y4 = p4
    denom = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
    if abs(denom) < 1e-6:
        return None
    t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / denom
    u = -((x1 - x2) * (y1 - y3) - (y1 - y2) * (x1 - x3)) / denom
    if 0.08 < t < 0.92 and 0.08 < u < 0.92:
        return (round(x1 + t * (x2 - x1), 2), round(y1 + t * (y2 - y1), 2))
    return None


def resolve_bond_crossings(
    wb: Canvas,
    mol_name: str,
    *,
    flip_pair: Optional[Tuple[str, str]] = None,
) -> Dict[str, Any]:
    """Detect all 2D bond intersections in a molecule and populate native ChemDraw `crossing_bonds` & Z-layers."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)

    bonds = mol._bonds
    # Build existing crossing orientation memory so re-running preserves deliberate flips
    existing_over: Set[Tuple[str, str]] = set()
    for b in bonds:
        bid = str(b.get("id", ""))
        for under_id in b.get("crossing_bonds") or []:
            existing_over.add((bid, str(under_id)))

    if flip_pair is not None:
        a_id, b_id = str(flip_pair[0]), str(flip_pair[1])
        if (a_id, b_id) in existing_over:
            existing_over.discard((a_id, b_id))
            existing_over.add((b_id, a_id))
        else:
            existing_over.discard((b_id, a_id))
            existing_over.add((a_id, b_id))

    # Clear crossing lists before recomputing clean pairs
    for b in bonds:
        b["crossing_bonds"] = []

    crossings: List[Dict[str, Any]] = []
    base_z = 10
    for idx, b in enumerate(bonds):
        b["z"] = base_z + idx * 2

    for i in range(len(bonds)):
        b1 = bonds[i]
        u1, v1 = str(b1.get("b", "")), str(b1.get("e", ""))
        if u1 not in mol._nodes or v1 not in mol._nodes:
            continue
        p1 = (float(mol._nodes[u1]["x"]), float(mol._nodes[u1]["y"]))
        p2 = (float(mol._nodes[v1]["x"]), float(mol._nodes[v1]["y"]))
        for j in range(i + 1, len(bonds)):
            b2 = bonds[j]
            u2, v2 = str(b2.get("b", "")), str(b2.get("e", ""))
            if u2 not in mol._nodes or v2 not in mol._nodes:
                continue
            if {u1, v1} & {u2, v2}:
                continue
            p3 = (float(mol._nodes[u2]["x"]), float(mol._nodes[u2]["y"]))
            p4 = (float(mol._nodes[v2]["x"]), float(mol._nodes[v2]["y"]))
            ix = _segments_strictly_intersect(p1, p2, p3, p4)
            if ix is None:
                continue

            id1, id2 = str(b1.get("id", "")), str(b2.get("id", ""))
            # Choose which bond sits on top: respect flip/prior choice, else foreground (larger Y / bold/wedge) over background
            if (id1, id2) in existing_over:
                over_b, under_b = b1, b2
            elif (id2, id1) in existing_over:
                over_b, under_b = b2, b1
            else:
                def _front_score(bd: Dict[str, Any], pa: Tuple[float, float], pb: Tuple[float, float]) -> Tuple[int, float]:
                    disp = str(bd.get("display", "") or "").lower()
                    w = 2 if ("wedge" in disp or "bold" in disp) else (0 if "hash" in disp else 1)
                    return (w, 0.5 * (pa[1] + pb[1]))
                if _front_score(b1, p1, p2) >= _front_score(b2, p3, p4):
                    over_b, under_b = b1, b2
                else:
                    over_b, under_b = b2, b1

            oid, uid = str(over_b["id"]), str(under_b["id"])
            if uid not in over_b["crossing_bonds"]:
                over_b["crossing_bonds"].append(uid)
            if int(over_b.get("z", 10)) <= int(under_b.get("z", 10)):
                over_b["z"] = int(under_b.get("z", 10)) + 4
            crossings.append({"over_bond": oid, "under_bond": uid, "point_pt": list(ix)})

    return {
        "ok": True,
        "mol_name": mol_name,
        "crossing_count": len(crossings),
        "crossings": crossings,
    }


# ---------------------------------------------------------------------------
# 4. Full Chemical Orbital Family (`add_orbital`)
# ---------------------------------------------------------------------------

def add_orbital(
    wb: Canvas,
    mol_name: str,
    atom_ref: Union[int, str],
    kind: str = "p",
    *,
    angle_deg: Optional[float] = None,
    shaded: bool = True,
    color: str = "#1D4ED8",
    phase2_color: str = "#DC2626",
    length_bl: float = 0.88,
) -> Dict[str, Any]:
    """Attach native CDXML chemical orbitals (s, p, sp, sp2, sp3, lobe, dz2, dxy) to an atom."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    nid = _resolve_atom_ref(wb, item, mol, atom_ref)
    ang = float(angle_deg) if angle_deg is not None else _pick_best_growth_angle_deg(mol, nid)
    k = str(kind or "p").strip().lower()

    if k == "s":
        mol.decorate(nid, "orbital", pos=ang, color=color, length_bl=length_bl * 0.65, orbital_type="sShaded" if shaded else "s")
        return {"ok": True, "mol_name": mol_name, "node_id": nid, "kind": "s", "angle_deg": round(ang, 1)}

    if k in ("lobe", "sp", "sp2", "sp3", "hybrid"):
        ot = "lobeShaded" if shaded else "lobe"
        mol.decorate(nid, "lobe_shaded" if shaded else "orbital", pos=ang, color=color, length_bl=length_bl, orbital_type=ot)
        if k in ("sp", "sp2", "sp3", "hybrid"):
            # Minor back lobe on opposite side
            mol.decorate(nid, "orbital", pos=ang + 180.0, color=phase2_color, length_bl=length_bl * 0.36, orbital_type="lobe")
        return {"ok": True, "mol_name": mol_name, "node_id": nid, "kind": k, "angle_deg": round(ang, 1)}

    if k == "p":
        mol.decorate(nid, "lobe_shaded" if shaded else "orbital", pos=ang, color=color, length_bl=length_bl, orbital_type="lobeShaded" if shaded else "lobe")
        mol.decorate(nid, "orbital", pos=ang + 180.0, color=phase2_color, length_bl=length_bl, orbital_type="lobe")
        return {"ok": True, "mol_name": mol_name, "node_id": nid, "kind": "p", "angle_deg": round(ang, 1)}

    if k == "dz2":
        mol.decorate(nid, "lobe_shaded", pos=ang, color=color, length_bl=length_bl * 1.05, orbital_type="lobeShaded")
        mol.decorate(nid, "lobe_shaded", pos=ang + 180.0, color=color, length_bl=length_bl * 1.05, orbital_type="lobeShaded")
        # Equatorial torus ring
        nd = mol._nodes[nid]
        bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
        rx, ry = bl * 0.42, bl * 0.16
        wb.box(
            bounds=(float(nd["x"]) - rx, float(nd["y"]) - ry, float(nd["x"]) + rx, float(nd["y"]) + ry),
            shape="oval",
            border=phase2_color,
            fill=None,
            line_width=1.2,
            name=f"{mol_name}_{nid}_dz2_ring",
        )
        return {"ok": True, "mol_name": mol_name, "node_id": nid, "kind": "dz2", "angle_deg": round(ang, 1)}

    if k == "dxy":
        for idx_l, delta in enumerate((45.0, 225.0, 135.0, 315.0)):
            is_pos = idx_l < 2
            mol.decorate(
                nid,
                "lobe_shaded" if is_pos else "orbital",
                pos=ang + delta,
                color=color if is_pos else phase2_color,
                length_bl=length_bl * 0.92,
                orbital_type="lobeShaded" if is_pos else "lobe",
            )
        return {"ok": True, "mol_name": mol_name, "node_id": nid, "kind": "dxy", "angle_deg": round(ang, 1)}

    raise ValueError(f"Unsupported orbital kind '{kind}'. Use s, p, sp, sp2, sp3, lobe, dz2, or dxy.")


# ---------------------------------------------------------------------------
# 5. Aromatic Inscribed Circle & Delocalized Pi Arc (`add_delocalized_ring`)
# ---------------------------------------------------------------------------

def add_delocalized_ring(
    wb: Canvas,
    mol_name: str,
    *,
    ring_id: str = "R1",
    style: str = "circle",
    atom_refs: Optional[Sequence[Union[int, str]]] = None,
    strip_kekule: bool = False,
    color: str = "#000000",
) -> Dict[str, Any]:
    """Add an inscribed aromatic circle (Cp-, benzene) OR a delocalized pi dashed arc over a sequence of atoms."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    st = str(style or "circle").strip().lower()

    if st in ("dashed_arc", "arc", "allyl", "delocalized_arc"):
        if not atom_refs or len(atom_refs) < 3:
            raise ValueError("style='dashed_arc' requires atom_refs with >= 3 atoms (e.g. [1, 2, 3]).")
        nids = [_resolve_atom_ref(wb, item, mol, r) for r in atom_refs]
        pts = [(float(mol._nodes[n]["x"]), float(mol._nodes[n]["y"])) for n in nids]
        # Offset the delocalized dashed curve slightly inward toward the centroid of the chain
        cx = sum(p[0] for p in pts) / len(pts)
        cy = sum(p[1] for p in pts) / len(pts)
        inward_pts: List[Tuple[float, float]] = []
        for px, py in pts:
            vx, vy = cx - px, cy - py
            ln = max(math.hypot(vx, vy), 1e-4)
            inward_pts.append((round(px + vx / ln * (bl * 0.22), 2), round(py + vy / ln * (bl * 0.22), 2)))
        cname = f"{mol_name}_deloc_arc_{uuid.uuid4().hex[:4]}"
        # Emit smooth dashed sketch curve
        wb.sketch_curve(waypoints_pt=inward_pts, kind="curve", color=color, dashed=True, line_width=1.25, name=cname)
        return {"ok": True, "mol_name": mol_name, "style": "dashed_arc", "item_name": cname, "atoms": nids}

    # Inscribed aromatic circle
    anchors = extract_mol_anchors(wb, mol_name)
    ring_info = next((r for r in anchors["rings"] if r["ring_id"].upper() == str(ring_id).upper()), None)
    if ring_info is None:
        if not anchors["rings"]:
            raise ValueError(f"Molecule '{mol_name}' contains no rings.")
        ring_info = anchors["rings"][0]
    rnids = list(ring_info["node_ids"])
    cx = sum(float(mol._nodes[n]["x"]) for n in rnids) / len(rnids)
    cy = sum(float(mol._nodes[n]["y"]) for n in rnids) / len(rnids)
    avg_r = sum(math.hypot(float(mol._nodes[n]["x"]) - cx, float(mol._nodes[n]["y"]) - cy) for n in rnids) / len(rnids)
    # True inscribed aromatic circle proportion (5-ring Cp has smaller inradius cos(36°)=0.809 vs 6-ring cos(30°)=0.866)
    r_frac = 0.54 if len(rnids) <= 5 else 0.58
    rad = max(3.6, avg_r * r_frac)

    if strip_kekule:
        rset = set(rnids)
        for b in mol._bonds:
            if str(b.get("b")) in rset and str(b.get("e")) in rset:
                b["order"] = "1"
                b["double_position"] = ""

    cname = f"{mol_name}_{ring_info['ring_id']}_arom_circle"
    wb._items = [x for x in wb._items if x.name != cname]
    wb.box(
        bounds=(cx - rad, cy - rad, cx + rad, cy + rad),
        shape="oval",
        border=color,
        fill=None,
        dashed=(st == "dashed_circle"),
        line_width=max(0.55, float(wb.line_width or 0.90) * 0.92),
        name=cname,
        semantic_role="aromatic_circle",
    )
    return {
        "ok": True,
        "mol_name": mol_name,
        "ring_id": ring_info["ring_id"],
        "style": st,
        "item_name": cname,
        "radius_pt": round(rad, 2),
    }


# ---------------------------------------------------------------------------
# 6. Freeform Smooth Bezier Curve / Contour (`add_bezier_curve`)
# ---------------------------------------------------------------------------

def add_bezier_curve(
    wb: Canvas,
    points_bl: Sequence[Tuple[float, float]],
    *,
    closed: bool = False,
    color: str = "#334155",
    fill: Optional[str] = None,
    dashed: bool = False,
    arrow_head: bool = False,
    line_width: float = 1.4,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Add a smooth freeform curve or closed contour (cell membrane, porous surface, binding pocket) in BL units."""
    if len(points_bl) < 2:
        raise ValueError("add_bezier_curve requires at least 2 control points.")
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    pts_pt = [(float(p[0]) * bl, float(p[1]) * bl) for p in points_bl]
    if closed and (abs(pts_pt[0][0] - pts_pt[-1][0]) > 0.5 or abs(pts_pt[0][1] - pts_pt[-1][1]) > 0.5):
        pts_pt.append(pts_pt[0])
    cname = name or f"curve_{uuid.uuid4().hex[:6]}"
    wb.sketch_curve(
        waypoints_pt=pts_pt,
        kind=("curly" if arrow_head else "curve"),
        color=color,
        dashed=dashed,
        line_width=float(line_width),
        name=cname,
    )
    if fill and closed:
        # Also record translucent shaded envelope metadata for downstream renderers/editors
        curves_meta = wb.metadata.setdefault("shaded_contours", {})
        curves_meta[cname] = {"points_bl": [[round(p[0], 3), round(p[1], 3)] for p in points_bl], "fill": normalize_hex_color(fill)}
    return {
        "ok": True,
        "name": cname,
        "point_count": len(pts_pt),
        "closed": closed,
        "dashed": dashed,
    }


# ---------------------------------------------------------------------------
# 7. Polymer / Copolymer Repeat Brackets + Average MW (`add_polymer_repeat`)
# ---------------------------------------------------------------------------

def add_polymer_repeat(
    wb: Canvas,
    mol_name: str,
    *,
    repeat_label: str = "n",
    n_value: Optional[int] = None,
    end_group_mw: float = 2.016,
    color: str = "#000000",
) -> Dict[str, Any]:
    """Wrap a repeat unit in polymer brackets `[ ]n` and optionally calculate deterministic average Mn."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    bname = f"{mol_name}_poly_{repeat_label}"
    wb._items = [x for x in wb._items if x.name != bname]
    wb.bracket(wb.get(mol_name), charge=str(repeat_label), color=color, name=bname)

    mn_val: Optional[float] = None
    unit_mw: Optional[float] = None
    try:
        from .publishing import compute_elemental_analysis

        ea = compute_elemental_analysis(mol_name, wb=wb)
        unit_mw = float(ea["molecular_weight"])
        if n_value is not None and int(n_value) > 0:
            # Subtract 2 terminal H replaced by backbone bonds per repeat unit, then add end groups
            eff_unit = max(1.0, unit_mw - 2.016)
            mn_val = round(eff_unit * int(n_value) + float(end_group_mw), 2)
    except Exception:
        pass

    return {
        "ok": True,
        "mol_name": mol_name,
        "bracket_name": bname,
        "repeat_label": str(repeat_label),
        "unit_mw": unit_mw,
        "n_value": n_value,
        "estimated_mn": mn_val,
    }
