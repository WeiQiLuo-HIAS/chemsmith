"""ChemSmith Pro v0.8.7 Core 4: Single-Bond Conformational Fragment Flip, Radical Homolysis Fishhook Pair & Geometry Measurement.

Agent-First Design (zero manual trigonometry or subtree enumeration):
1. `flip_fragment_around_bond`: Reflects one side of any acyclic single bond 180 deg across the
   bond axis (`side="smaller"` automatically picks the lighter substituent/branch!) to relieve
   steric clashes or toggle s-cis <-> s-trans conformations without touching the rest of the molecule.
2. `add_homolysis_arrows`: Draws a crisp pair of back-to-back single-barbed radical fishhook
   arrows starting at a bond midpoint and curving toward both bond atoms (1e- homolytic cleavage).
3. `measure_geometry`: Computes exact distance (BL & estimated Angstroms) between 2 atoms or
   exact angle (degrees) across 3 atoms on a canvas molecule, optionally placing a dashed vector
   callout directly onto the canvas.
"""

from __future__ import annotations

import math
from collections import deque
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from .reaction_workflow import _unique_name
from .surgical import _check_not_locked, _get_mol_item, _mol_adjacency, _resolve_atom_ref
from .top_journal_primitives import _find_bond_by_ref, make_vector_text, register_canvas_item
from .workbench.canvas import Canvas, _VectorDrawingItem
from .workbench.mol import _DEFAULT_BL
from .workbench.rich import normalize_hex_color

__all__ = [
    "flip_fragment_around_bond",
    "add_homolysis_arrows",
    "measure_geometry",
]


def _bfs_component(adj: Dict[str, List[Tuple[str, Any]]], start: str, blocked: str) -> Set[str]:
    visited: Set[str] = {start}
    q: deque = deque([start])
    while q:
        cur = q.popleft()
        for nb, _ in adj.get(cur, ()):
            if nb == blocked or nb in visited:
                continue
            visited.add(nb)
            q.append(nb)
    return visited


def flip_fragment_around_bond(
    wb: Canvas,
    mol_name: str,
    bond_ref: Union[str, Sequence[Any]],
    *,
    side: str = "smaller",
) -> Dict[str, Any]:
    """Reflect one side of an acyclic single bond 180 deg across the bond axis (s-cis <-> s-trans conformational flip)."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    bond = _find_bond_by_ref(mol, bond_ref, wb, item)
    if bond is None:
        raise KeyError(f"Bond '{bond_ref}' not found on molecule '{mol_name}'.")

    u_id, v_id = str(bond["b"]), str(bond["e"])
    adj = _mol_adjacency(mol)
    comp_u = _bfs_component(adj, u_id, v_id)
    if v_id in comp_u:
        raise ValueError("Selected bond is inside a ring; conformational single-bond flip requires an acyclic bond.")
    comp_v = _bfs_component(adj, v_id, u_id)

    sd = str(side or "smaller").strip().lower()
    if sd == "larger":
        flip_nodes = comp_u if len(comp_u) >= len(comp_v) else comp_v
    elif sd in (u_id.lower(), "u", "left"):
        flip_nodes = comp_u
    elif sd in (v_id.lower(), "v", "right"):
        flip_nodes = comp_v
    else:
        # Default Agent-friendly mode: pick the smaller multi-atom side (never pick a 1-atom terminal stub if the other side has >=2 atoms!)
        if len(comp_u) <= 1 and len(comp_v) > 1:
            flip_nodes = comp_v
        elif len(comp_v) <= 1 and len(comp_u) > 1:
            flip_nodes = comp_u
        else:
            flip_nodes = comp_u if len(comp_u) <= len(comp_v) else comp_v

    # Reflect every node in flip_nodes across the line defined by (u -> v)
    ux, uy = float(mol._nodes[u_id]["x"]), float(mol._nodes[u_id]["y"])
    vx, vy = float(mol._nodes[v_id]["x"]), float(mol._nodes[v_id]["y"])
    dx, dy = vx - ux, vy - uy
    L2 = dx * dx + dy * dy
    if L2 < 1e-6:
        raise ValueError("Zero-length bond cannot define a flip axis.")

    moved_ids: List[str] = []
    for nid in flip_nodes:
        if nid in (u_id, v_id):
            continue
        px, py = float(mol._nodes[nid]["x"]), float(mol._nodes[nid]["y"])
        t = ((px - ux) * dx + (py - uy) * dy) / L2
        fx, fy = ux + t * dx, uy + t * dy
        mol._nodes[nid]["x"] = round(2.0 * fx - px, 2)
        mol._nodes[nid]["y"] = round(2.0 * fy - py, 2)
        moved_ids.append(nid)

    # Note: reflecting a 2D subtree flips Z-handedness, so swap Wedge <-> Hash inside the flipped subtree
    # to preserve true 3D stereochemistry under 180-deg rigid rotation about the bond axis!
    for b in mol._bonds:
        bu, bv = str(b.get("b")), str(b.get("e"))
        if bu in flip_nodes and bv in flip_nodes:
            disp = str(b.get("display", "") or "")
            if disp == "WedgeBegin":
                b["display"] = "WedgedHashBegin"
            elif disp == "WedgedHashBegin":
                b["display"] = "WedgeBegin"

    mol._stamp_recipe = None
    return {
        "ok": True,
        "mol_name": mol_name,
        "bond": [u_id, v_id],
        "flipped_atom_count": len(moved_ids),
        "flipped_atoms": sorted(moved_ids),
    }


def add_homolysis_arrows(
    wb: Canvas,
    mol_name: str,
    bond_ref: Union[str, Sequence[Any]],
    *,
    color: str = "#DC2626",
    side: str = "auto",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Draw a classic pair of opposing single-barbed radical fishhook arrows (1e- homolysis) from bond midpoint."""
    item, mol = _get_mol_item(wb, mol_name)
    bond = _find_bond_by_ref(mol, bond_ref, wb, item)
    if bond is None:
        raise KeyError(f"Bond '{bond_ref}' not found on molecule '{mol_name}'.")

    u_id, v_id = str(bond["b"]), str(bond["e"])
    ux, uy = float(mol._nodes[u_id]["x"]), float(mol._nodes[u_id]["y"])
    vx, vy = float(mol._nodes[v_id]["x"]), float(mol._nodes[v_id]["y"])
    dx, dy = vx - ux, vy - uy
    L = max(1.0, math.hypot(dx, dy))
    tx, ty = dx / L, dy / L
    from .top_journal_primitives import filled_arrowhead_polygon, style_metrics
    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    hl = sm["head_len"] * 0.92
    hw = sm["head_hw"] * 0.90
    col_hex = normalize_hex_color(color, default="#B83227")

    # Choose sterically open perpendicular side using real clearance to neighboring atoms/bonds (NOT just global centroid!)
    nx1, ny1 = -ty, tx
    nx2, ny2 = ty, -tx
    mx, my = 0.5 * (ux + vx), 0.5 * (uy + vy)

    if str(side).lower() in ("pos", "top", "left"):
        nx, ny = nx1, ny1
    elif str(side).lower() in ("neg", "bottom", "right"):
        nx, ny = nx2, ny2
    else:
        other_pts = [
            (float(nd["x"]), float(nd["y"]))
            for nid, nd in mol._nodes.items()
            if nid not in (u_id, v_id)
        ]
        if other_pts:
            def _side_clearance(snx: float, sny: float) -> float:
                # Sample the swept arch zone at 3 points along the homolysis dome
                probes = [
                    (mx + snx * 0.72 * bl, my + sny * 0.72 * bl),
                    (0.5 * (mx + ux) + snx * 0.68 * bl, 0.5 * (my + uy) + sny * 0.68 * bl),
                    (0.5 * (mx + vx) + snx * 0.68 * bl, 0.5 * (my + vy) + sny * 0.68 * bl),
                ]
                return min(math.hypot(px - ox, py - oy) for (px, py) in probes for (ox, oy) in other_pts)
            c1 = _side_clearance(nx1, ny1)
            c2 = _side_clearance(nx2, ny2)
            # Small tie-breaker favoring upper half of page (ny < 0) as in organic textbooks
            if abs(c1 - c2) < 0.15 * bl:
                nx, ny = (nx1, ny1) if ny1 <= ny2 else (nx2, ny2)
            else:
                nx, ny = (nx1, ny1) if c1 >= c2 else (nx2, ny2)
        else:
            nx, ny = (nx1, ny1) if ny1 <= ny2 else (nx2, ny2)

    def _quadratic_arc_fishhook(
        p0: Tuple[float, float],
        pc: Tuple[float, float],
        p1: Tuple[float, float],
    ) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
        segs: List[Dict[str, Any]] = []
        n_s = 20
        pts = [
            (
                (1 - t) ** 2 * p0[0] + 2 * (1 - t) * t * pc[0] + t ** 2 * p1[0],
                (1 - t) ** 2 * p0[1] + 2 * (1 - t) * t * pc[1] + t ** 2 * p1[1],
            )
            for t in (i / float(n_s) for i in range(n_s + 1))
        ]
        ex, ey = pts[-1]
        tan_x, tan_y = ex - pts[-2][0], ey - pts[-2][1]
        tl = max(1e-4, math.hypot(tan_x, tan_y))
        utx, uty = tan_x / tl, tan_y / tl
        # Single-barbed 1e- fishhook wing strictly on the exterior convex dome side (mirror-symmetric across bond bisector!)
        left_px, left_py = -uty, utx
        barb_side = "left" if (left_px * nx + left_py * ny) >= 0.0 else "right"
        lw_fh = max(0.75, lw * 0.88)
        hl_fh = hl * 0.86
        hw_fh = hw * 0.96
        poly = filled_arrowhead_polygon(ex, ey, utx, uty, color=col_hex, length=hl_fh, half_width=hw_fh, side=barb_side)
        shaft_end = (ex - utx * (hl_fh * 0.58), ey - uty * (hl_fh * 0.58))
        for i in range(n_s):
            pb = shaft_end if i == n_s - 1 else pts[i + 1]
            segs.append({"x0": pts[i][0], "y0": pts[i][1], "x1": pb[0], "y1": pb[1], "color": col_hex, "line_width": lw_fh})
        return segs, poly

    # Strictly mirror-symmetric 1e- homolysis double-fishhook in exact local (t, n) bond coordinates!
    # Both arcs depart symmetrically from just above the bond midpoint, arch smoothly outward, and curve
    # cleanly down onto each atom's orbital shell with identical curvature and exterior single-barbed tips!
    u_vis = int(mol._nodes[u_id].get("element", 6) or 6) != 6 or bool(mol._nodes[u_id].get("label_spans"))
    v_vis = int(mol._nodes[v_id].get("element", 6) or 6) != 6 or bool(mol._nodes[v_id].get("label_spans"))
    u_shell = (0.42 if u_vis else 0.20) * bl
    v_shell = (0.42 if v_vis else 0.20) * bl
    # Graceful ~1:1 aspect ratio quarter-circle arch (never pinched into a sharp hairpin!)
    arch_h = max(u_shell, v_shell) + 0.28 * bl

    def _local_pt(s_along: float, s_norm: float) -> Tuple[float, float]:
        return (mx + tx * s_along + nx * s_norm, my + ty * s_along + ny * s_norm)

    # Left fishhook (toward u, s = -1) & Right fishhook (toward v, s = +1): exact mirror symmetry in local (t, n) frame!
    start_u = _local_pt(-0.08 * L, 0.14 * bl)
    ctrl_u = _local_pt(-0.34 * L, arch_h)
    end_u = _local_pt(-0.62 * L, u_shell + 0.02 * bl)

    start_v = _local_pt(+0.08 * L, 0.14 * bl)
    ctrl_v = _local_pt(+0.34 * L, arch_h)
    end_v = _local_pt(+0.62 * L, v_shell + 0.02 * bl)

    lns_u, poly_u = _quadratic_arc_fishhook(start_u, ctrl_u, end_u)
    lns_v, poly_v = _quadratic_arc_fishhook(start_v, ctrl_v, end_v)
    item_name = _unique_name(wb, str(name or f"homolysis_{mol_name}"))
    v_item = _VectorDrawingItem(
        polygons=[poly_u, poly_v],
        lines=lns_u + lns_v,
        name=item_name,
        semantic_role="homolysis_arrows",
        meta={"homolysis": {"mol": mol_name, "bond": [u_id, v_id]}},
    )
    register_canvas_item(wb, v_item)
    return {
        "ok": True,
        "name": item_name,
        "mol_name": mol_name,
        "bond": [u_id, v_id],
        "electrons_per_arrow": 1,
    }


def measure_geometry(
    wb: Canvas,
    mol_name: str,
    atoms: Sequence[Union[int, str]],
    *,
    annotate: bool = True,
    color: str = "#0284C7",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Measure distance (2 atoms: BL & est. Angstroms) or bond angle (3 atoms: degrees), optionally annotating canvas."""
    if len(atoms) not in (2, 3):
        raise ValueError("measure_geometry expects 2 atoms (distance) or 3 atoms (angle).")
    item, mol = _get_mol_item(wb, mol_name)
    nids = [_resolve_atom_ref(wb, item, mol, a) for a in atoms]
    pts = [(float(mol._nodes[nid]["x"]), float(mol._nodes[nid]["y"])) for nid in nids]
    bl = max(1.0, float(mol.bond_length or wb.bond_length or _DEFAULT_BL))
    col_hex = normalize_hex_color(color, default="#0284C7")

    if len(pts) == 2:
        (x1, y1), (x2, y2) = pts
        dist_pt = math.hypot(x2 - x1, y2 - y1)
        dist_bl = dist_pt / bl
        est_angstrom = dist_bl * 1.54  # canonical C-C 1.0 BL ≈ 1.54 A
        ann_name: Optional[str] = None
        if annotate:
            mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
            ann_name = _unique_name(wb, str(name or f"meas_dist_{mol_name}"))
            vi = _VectorDrawingItem(
                lines=[{"x0": x1, "y0": y1, "x1": x2, "y1": y2, "color": col_hex, "line_width": 1.1, "dashed": True}],
                texts=[make_vector_text(f"{dist_bl:.2f} BL (~{est_angstrom:.2f} Å)", mx, my - 9.0, size=8.0, color=col_hex, bold=True)],
                name=ann_name,
                semantic_role="measurement",
            )
            register_canvas_item(wb, vi)
        return {
            "ok": True,
            "kind": "distance",
            "mol_name": mol_name,
            "atoms": nids,
            "distance_pt": round(dist_pt, 2),
            "distance_bl": round(dist_bl, 3),
            "estimated_angstrom": round(est_angstrom, 2),
            "annotation": ann_name,
        }

    # 3 atoms -> angle at vertex pts[1]
    (x1, y1), (x2, y2), (x3, y3) = pts
    v1x, v1y = x1 - x2, y1 - y2
    v2x, v2y = x3 - x2, y3 - y2
    l1, l2 = math.hypot(v1x, v1y), math.hypot(v2x, v2y)
    if l1 < 1e-4 or l2 < 1e-4:
        raise ValueError("Coincident atoms cannot define an angle.")
    cos_a = max(-1.0, min(1.0, (v1x * v2x + v1y * v2y) / (l1 * l2)))
    ang_deg = math.degrees(math.acos(cos_a))
    ann_name = None
    if annotate:
        # Place clean degree callout along bisector of the two rays
        bx = v1x / l1 + v2x / l2
        by = v1y / l1 + v2y / l2
        blen = math.hypot(bx, by)
        ux, uy = (bx / blen, by / blen) if blen > 1e-3 else (0.0, -1.0)
        ann_name = _unique_name(wb, str(name or f"meas_ang_{mol_name}"))
        vi = _VectorDrawingItem(
            lines=[
                {"x0": x2, "y0": y2, "x1": x2 + 0.45 * v1x, "y1": y2 + 0.45 * v1y, "color": col_hex, "line_width": 1.0, "dashed": True},
                {"x0": x2, "y0": y2, "x1": x2 + 0.45 * v2x, "y1": y2 + 0.45 * v2y, "color": col_hex, "line_width": 1.0, "dashed": True},
            ],
            texts=[make_vector_text(f"{ang_deg:.1f}°", x2 + ux * 0.62 * bl, y2 + uy * 0.62 * bl, size=8.0, color=col_hex, bold=True)],
            name=ann_name,
            semantic_role="measurement",
        )
        register_canvas_item(wb, vi)
    return {
        "ok": True,
        "kind": "angle",
        "mol_name": mol_name,
        "atoms": nids,
        "angle_deg": round(ang_deg, 2),
        "annotation": ann_name,
    }
