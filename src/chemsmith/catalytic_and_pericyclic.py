"""ChemSmith Pro v0.8.8 Core 1: Restrained Single-Center Catalytic Cycle Builder & Pericyclic Concerted Arrows.

Agent-First Design (zero trigonometry, single-center disciplined publication aesthetics):
1. `build_catalytic_cycle`: Lay out a crisp, single-center, uncluttered catalytic cycle with
   2-to-8 intermediates (either concise text/formula labels OR real chemical structures via
   SMILES/name), smooth concentric arc arrows around the ring, and optional tangential entry/exit
   reagent/product branches — zero decorative clutter, zero coordinate guessing.
2. `add_pericyclic_arrows`: Draw a synchronized closed ring of 2e- curved arrows around a
   pericyclic ring (Diels–Alder, Claisen, Cope, electrocyclization) in one line by passing
   `ring_id="R1"` or an ordered list of atom references.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .reaction_workflow import _unique_name
from .snap_align import _item_bbox, _unwrap_item
from .surgical import _find_small_rings, _get_mol_item, _resolve_atom_ref
from .top_journal_primitives import (
    filled_arrowhead_polygon,
    make_vector_text,
    register_canvas_item,
    style_metrics,
)
from .workbench.canvas import Canvas, _VectorDrawingItem
from .workbench.mol import Mol, _DEFAULT_BL
from .workbench.rich import normalize_hex_color

__all__ = [
    "build_catalytic_cycle",
    "add_pericyclic_arrows",
]


def _arc_poly_lines(
    cx: float,
    cy: float,
    r: float,
    a0: float,
    a1: float,
    *,
    color: str,
    line_width: float = 0.85,
    head: bool = True,
    head_len: float = 4.6,
    head_hw: float = 1.7,
    n_seg: int = 24,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Sample a circular arc from angle a0 to a1 into crisp vector segments + solid ChemDraw arrowhead polygon."""
    pts = [
        (cx + r * math.cos(a0 + (a1 - a0) * (i / float(n_seg))), cy + r * math.sin(a0 + (a1 - a0) * (i / float(n_seg))))
        for i in range(n_seg + 1)
    ]
    lines: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    # Trim final segment back slightly into arrowhead notch so flat stroke end never pokes past crisp tip
    n_draw = n_seg
    end_pt = pts[-1]
    if head and len(pts) >= 2:
        ex, ey = pts[-1]
        dx, dy = ex - pts[-2][0], ey - pts[-2][1]
        dl = max(1e-4, math.hypot(dx, dy))
        ux, uy = dx / dl, dy / dl
        polygons.append(
            filled_arrowhead_polygon(
                ex, ey, ux, uy,
                color=color,
                length=head_len,
                half_width=head_hw,
                side="both",
                layer="foreground",
            )
        )
        end_pt = (ex - ux * (head_len * 0.68), ey - uy * (head_len * 0.68))

    for i in range(n_draw):
        p_b = end_pt if (i == n_draw - 1 and head) else pts[i + 1]
        lines.append({
            "x0": pts[i][0],
            "y0": pts[i][1],
            "x1": p_b[0],
            "y1": p_b[1],
            "color": color,
            "line_width": line_width,
        })
    return lines, polygons


def build_catalytic_cycle(
    wb: Canvas,
    intermediates: Sequence[Union[str, Dict[str, Any]]],
    *,
    steps: Optional[Sequence[Optional[Union[str, Dict[str, Any]]]]] = None,
    step_labels: Optional[Sequence[Optional[Union[str, Dict[str, Any]]]]] = None,
    radius_bl: float = 4.2,
    clockwise: bool = True,
    start_angle_deg: float = -90.0,
    title: Optional[str] = None,
    center_label: Optional[str] = None,
    at_bl: Sequence[float] = (0.0, 0.0),
    color: str = "#0F172A",
    branch_color: str = "#17497B",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Lay out a clean, restrained, single-center catalytic cycle with optional tangential entry/exit branches.

    `intermediates`: list of 2..8 nodes, each either a label string (e.g. `"Pd(0)L_n"`) or a dict:
      `{"label": "Int-A", "smiles": "c1ccccc1", "color": "#0F172A"}`.
    `steps` (or `step_labels`): optional list aligned with arc i (node i -> node (i+1)%N), each a label string or dict:
      `{"label": "OA", "in": "Ar-Br", "out": "Ar-Ar'", "badge": "1"}`.
    """
    n_nodes = len(intermediates)
    if n_nodes < 2 or n_nodes > 10:
        raise ValueError("build_catalytic_cycle requires between 2 and 10 intermediates.")

    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["med_lw"]
    lsz = sm["lsz"]
    cap_sz = sm["cap_sz"]
    hl = sm["head_len"] * 1.08
    hw = sm["head_hw"] * 1.05

    r_pt = max(3.2 * bl, float(radius_bl) * bl)
    # Expand cycle radius smoothly when multiple long step labels sit inside the cycle
    _st_preview = list(steps if steps is not None else (step_labels or []))
    _max_inner_len = 0
    for _sr in _st_preview:
        _sc = {"label": _sr} if isinstance(_sr, str) else (dict(_sr) if isinstance(_sr, dict) else {})
        _sl = str(_sc.get("label") or "").strip()
        if _sl and (_sc.get("in") or _sc.get("in_reagent") or _sc.get("out") or _sc.get("out_product")):
            _max_inner_len = max(_max_inner_len, len(_sl))
    if _max_inner_len >= 12 and float(radius_bl) <= 4.5:
        r_pt = max(r_pt, (4.2 + min(1.4, (_max_inner_len - 10) * 0.10)) * bl)
    cx, cy = float(at_bl[0]) * bl, float(at_bl[1]) * bl
    col_hex = normalize_hex_color(color, default="#0F172A")
    br_hex = normalize_hex_color(branch_color, default="#17497B")

    base_name = _unique_name(wb, str(name or "cat_cycle"))
    dir_sign = 1.0 if clockwise else -1.0  # In screen Y-down, +angle goes clockwise!
    step_rad = dir_sign * (2.0 * math.pi / float(n_nodes))
    a_start = math.radians(float(start_angle_deg))

    placed_node_names: List[str] = []
    node_angles: List[float] = []
    node_clear_rad: List[float] = []

    # 1. Place each catalytic intermediate cleanly around the single circle (auto_chem subscripts, clean regular weight)
    for i, spec in enumerate(intermediates):
        ang = a_start + i * step_rad
        nx = cx + r_pt * math.cos(ang)
        ny = cy + r_pt * math.sin(ang)
        node_angles.append(ang)

        if isinstance(spec, dict):
            n_lbl = str(spec.get("label") or spec.get("text") or "").strip()
            n_smi = spec.get("smiles") or spec.get("structure")
            n_col = normalize_hex_color(spec.get("color", col_hex))
            n_name = _unique_name(wb, str(spec.get("name") or f"{base_name}_n{i + 1}"))
        else:
            n_lbl = str(spec or "").strip()
            n_smi = None
            n_col = col_hex
            n_name = _unique_name(wb, f"{base_name}_n{i + 1}")

        if n_smi:
            m = Mol.stamp(str(n_smi), bond_length=bl * 0.88, label_size=lsz * 0.92)
            h = wb.place(m, align_cx=nx, align_y=ny, name=n_name)
            bx0, by0, bx1, by1 = h.bbox
            if n_lbl:
                lbl_t = make_vector_text(n_lbl, nx, by1 + 0.36 * bl, size=cap_sz, color=n_col, bold=False, auto_chem=True)
                lbl_t.name = _unique_name(wb, f"{n_name}_lbl")
                register_canvas_item(wb, lbl_t)
            half_span = 0.52 * max(bx1 - bx0, by1 - by0) + 0.30 * bl
        else:
            ti = make_vector_text(n_lbl or f"Int-{i + 1}", nx, ny, size=lsz * 0.95, color=n_col, bold=False, auto_chem=True)
            ti.name = n_name
            ti.semantic_role = "cycle_node"
            register_canvas_item(wb, ti)
            bx0, by0, bx1, by1 = ti.bbox()
            # Project box half-extent onto the circle tangent at `ang` so horizontal text labels don't over-shorten arcs!
            tx_u, ty_u = -math.sin(ang), math.cos(ang)
            proj_half = 0.5 * (abs(tx_u) * (bx1 - bx0) + abs(ty_u) * (by1 - by0))
            half_span = proj_half + 0.32 * bl

        placed_node_names.append(n_name)
        node_clear_rad.append(min(0.36 * abs(step_rad), half_span / max(12.0, r_pt)))

    # 2. Draw smooth concentric circular arc arrows + tangential entry/exit reagent branches
    lines: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    texts: List[Any] = []
    st_list = list(steps if steps is not None else (step_labels or []))

    for i in range(n_nodes):
        j = (i + 1) % n_nodes
        a0 = node_angles[i] + dir_sign * node_clear_rad[i]
        a1 = node_angles[i] + step_rad - dir_sign * node_clear_rad[j]
        # Ensure arc moves monotonically from a0 to a1
        if dir_sign > 0 and a1 <= a0 + 0.14:
            mid = node_angles[i] + 0.5 * step_rad
            a0, a1 = mid - 0.16, mid + 0.16
        elif dir_sign < 0 and a1 >= a0 - 0.14:
            mid = node_angles[i] + 0.5 * step_rad
            a0, a1 = mid + 0.16, mid - 0.16

        arc_lns, arc_polys = _arc_poly_lines(
            cx, cy, r_pt, a0, a1,
            color=col_hex,
            line_width=lw,
            head=True,
            head_len=hl,
            head_hw=hw,
        )
        lines.extend(arc_lns)
        polygons.extend(arc_polys)

        # Step metadata along midpoint of arc i
        st_raw = st_list[i] if i < len(st_list) else None
        if st_raw is None:
            continue
        if isinstance(st_raw, str):
            st_cfg: Dict[str, Any] = {"label": st_raw}
        else:
            st_cfg = dict(st_raw)

        am = 0.5 * (a0 + a1)
        mx, my = cx + r_pt * math.cos(am), cy + r_pt * math.sin(am)
        out_x, out_y = math.cos(am), math.sin(am)
        tan_x, tan_y = -dir_sign * math.sin(am), dir_sign * math.cos(am)

        st_lbl = str(st_cfg.get("label") or "").strip()
        in_txt = str(st_cfg.get("in") or st_cfg.get("in_reagent") or st_cfg.get("in_label") or st_cfg.get("enter") or "").strip()
        out_txt = str(st_cfg.get("out") or st_cfg.get("out_product") or st_cfg.get("out_label") or st_cfg.get("leave") or "").strip()
        badge_txt = str(st_cfg.get("badge") or "").strip()

        if badge_txt:
            b_rad = max(4.8, 0.34 * bl)
            ovals.append({"cx": mx, "cy": my, "rx": b_rad, "ry": b_rad, "fill": "#0F172A", "stroke": "#FFFFFF", "line_width": sm["thin_lw"]})
            texts.append(make_vector_text(badge_txt, mx, my, size=max(6.2, cap_sz * 0.86), color="#FFFFFF", bold=True))

        if st_lbl:
            is_inner = bool(in_txt or out_txt)
            # Wrap long multi-word inner labels (e.g. "Reductive Elimination") onto 2 compact lines
            disp_lbl = st_lbl
            if is_inner and "\n" not in disp_lbl and len(disp_lbl) > 12 and " " in disp_lbl:
                words = disp_lbl.split()
                if len(words) >= 2:
                    mid_i = len(words) // 2
                    disp_lbl = " ".join(words[:mid_i]) + "\n" + " ".join(words[mid_i:])
            lbl_off = (-0.52 * bl) if is_inner else (0.76 * bl)
            # Anchor inner labels outward toward their own arc so left/right arc labels never collide near cycle center
            if is_inner:
                just_l = "Right" if out_x > 0.25 else ("Left" if out_x < -0.25 else "Center")
            else:
                just_l = "Left" if out_x > 0.25 else ("Right" if out_x < -0.25 else "Center")
            texts.append(
                make_vector_text(
                    disp_lbl,
                    mx + out_x * lbl_off,
                    my + out_y * lbl_off,
                    size=max(6.8, cap_sz * 0.90),
                    color="#475569",
                    italic=True,
                    auto_chem=True,
                    just=just_l,
                )
            )

        def _branch_quad_curve(
            p0: Tuple[float, float],
            pc: Tuple[float, float],
            p1: Tuple[float, float],
            *,
            with_head: bool,
        ) -> None:
            n_b = 14
            bpts = [
                (
                    (1 - t) ** 2 * p0[0] + 2 * (1 - t) * t * pc[0] + t ** 2 * p1[0],
                    (1 - t) ** 2 * p0[1] + 2 * (1 - t) * t * pc[1] + t ** 2 * p1[1],
                )
                for t in (k / float(n_b) for k in range(n_b + 1))
            ]
            end_seg = bpts[-1]
            if with_head:
                dx_e, dy_e = bpts[-1][0] - bpts[-2][0], bpts[-1][1] - bpts[-2][1]
                dl_e = max(1e-4, math.hypot(dx_e, dy_e))
                ux_e, uy_e = dx_e / dl_e, dy_e / dl_e
                end_seg = (bpts[-1][0] - ux_e * (hl * 0.62), bpts[-1][1] - uy_e * (hl * 0.62))
                polygons.append(
                    filled_arrowhead_polygon(
                        bpts[-1][0], bpts[-1][1], ux_e, uy_e,
                        color=br_hex, length=hl * 0.90, half_width=hw * 0.88,
                    )
                )
            for k in range(n_b):
                pb = end_seg if (k == n_b - 1 and with_head) else bpts[k + 1]
                lines.append({"x0": bpts[k][0], "y0": bpts[k][1], "x1": pb[0], "y1": pb[1], "color": br_hex, "line_width": sm["lw"]})

        # Smooth tangential entry curved branch (reagent curves gracefully INTO the main catalytic arc)
        if in_txt:
            p_start = (mx + out_x * 1.18 * bl - tan_x * 1.18 * bl, my + out_y * 1.18 * bl - tan_y * 1.18 * bl)
            p_join = (mx + out_x * 0.04 * bl - tan_x * 0.04 * bl, my + out_y * 0.04 * bl - tan_y * 0.04 * bl)
            p_ctrl = (mx + out_x * 0.22 * bl - tan_x * 0.92 * bl, my + out_y * 0.22 * bl - tan_y * 0.92 * bl)
            _branch_quad_curve(p_start, p_ctrl, p_join, with_head=False)
            tx_in = p_start[0] + out_x * 0.34 * bl - tan_x * 0.16 * bl
            ty_in = p_start[1] + out_y * 0.34 * bl - tan_y * 0.16 * bl
            j_in = "Left" if out_x > 0.25 else ("Right" if out_x < -0.25 else "Center")
            texts.append(make_vector_text(in_txt, tx_in, ty_in, size=cap_sz, color=br_hex, just=j_in, auto_chem=True))

        # Smooth tangential exit curved branch (product/byproduct curves gracefully OUT of the arc with solid arrowhead)
        if out_txt:
            p_from = (mx + out_x * 0.04 * bl + tan_x * 0.04 * bl, my + out_y * 0.04 * bl + tan_y * 0.04 * bl)
            p_end = (mx + out_x * 1.18 * bl + tan_x * 1.18 * bl, my + out_y * 1.18 * bl + tan_y * 1.18 * bl)
            p_ctrl = (mx + out_x * 0.22 * bl + tan_x * 0.92 * bl, my + out_y * 0.22 * bl + tan_y * 0.92 * bl)
            _branch_quad_curve(p_from, p_ctrl, p_end, with_head=True)
            tx_out = p_end[0] + out_x * 0.36 * bl + tan_x * 0.18 * bl
            ty_out = p_end[1] + out_y * 0.36 * bl + tan_y * 0.18 * bl
            j_out = "Left" if out_x > 0.25 else ("Right" if out_x < -0.25 else "Center")
            texts.append(make_vector_text(out_txt, tx_out, ty_out, size=cap_sz, color=br_hex, just=j_out, auto_chem=True))

    if center_label and str(center_label).strip():
        texts.append(make_vector_text(str(center_label).strip(), cx, cy, size=cap_sz * 1.05, color="#475569", auto_chem=True))
    if title and str(title).strip():
        texts.append(make_vector_text(str(title).strip(), cx, cy - r_pt - 1.25 * bl, size=lsz * 1.02, color="#0F172A", bold=True, auto_chem=True))

    arc_item_name = _unique_name(wb, f"{base_name}_arcs")
    arc_item = _VectorDrawingItem(
        ovals=ovals,
        polygons=polygons,
        lines=lines,
        texts=texts,
        name=arc_item_name,
        semantic_role="catalytic_cycle",
        meta={"catalytic_cycle": {"node_count": n_nodes, "nodes": placed_node_names, "clockwise": bool(clockwise)}},
    )
    register_canvas_item(wb, arc_item, to_back=True)

    return {
        "ok": True,
        "name": base_name,
        "arcs_item": arc_item_name,
        "nodes": placed_node_names,
        "node_count": n_nodes,
        "radius_bl": round(r_pt / bl, 2),
    }


# ---------------------------------------------------------------------------
# 2. Pericyclic Concerted Closed-Loop Curved Arrows (`add_pericyclic_arrows`)
# ---------------------------------------------------------------------------

def add_pericyclic_arrows(
    wb: Canvas,
    mol_name: str,
    *,
    ring_id: str = "R1",
    atoms: Optional[Sequence[Union[int, str]]] = None,
    direction: str = "cw",
    clockwise: Optional[bool] = None,
    side: str = "outside",
    color: str = "#B83227",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Draw a synchronized closed loop of concerted 2e- curved arrows around a pericyclic ring."""
    item, mol = _get_mol_item(wb, mol_name)
    if atoms and len(atoms) >= 3:
        ring_nids = [_resolve_atom_ref(wb, item, mol, a) for a in atoms]
    else:
        rings = _find_small_rings(mol)
        if not rings:
            raise ValueError(f"Molecule '{mol_name}' has no ring; pass explicit ordered `atoms=[...]` for pericyclic arrows.")
        r_idx = 0
        rs = str(ring_id or "R1").strip().upper()
        if rs.startswith("R") and rs[1:].isdigit():
            idx_try = int(rs[1:]) - 1
            if 0 <= idx_try < len(rings):
                r_idx = idx_try
        ring_nids = list(rings[r_idx])

    pts = [(float(mol._nodes[nid]["x"]), float(mol._nodes[nid]["y"])) for nid in ring_nids]
    n = len(pts)
    rcx = sum(p[0] for p in pts) / float(n)
    rcy = sum(p[1] for p in pts) / float(n)

    eff_dir = ("cw" if clockwise else "ccw") if clockwise is not None else str(direction or "cw").strip().lower()
    ordered = sorted(range(n), key=lambda i: math.atan2(pts[i][1] - rcy, pts[i][0] - rcx))
    if eff_dir in ("ccw", "counterclockwise", "left"):
        ordered.reverse()

    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = max(0.72, sm["lw"] * 0.80)
    hl = sm["head_len"] * 0.80
    hw = sm["head_hw"] * 0.78

    step = 2 if n >= 4 else 1
    col_hex = normalize_hex_color(color, default="#B83227")
    is_inside = str(side or "outside").strip().lower() == "inside"
    bulge_sign = -0.32 if is_inside else 0.44
    stand_sign = -0.16 if is_inside else 0.16
    lines: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    arrow_count = 0

    for k in range(0, n, step):
        i0 = ordered[k % n]
        i1 = ordered[(k + 1) % n]
        i2 = ordered[(k + 2) % n]
        m1 = (0.5 * (pts[i0][0] + pts[i1][0]), 0.5 * (pts[i0][1] + pts[i1][1]))
        m2 = (0.5 * (pts[i1][0] + pts[i2][0]), 0.5 * (pts[i1][1] + pts[i2][1]))
        vx, vy = pts[i1]
        out_vx, out_vy = vx - rcx, vy - rcy
        ol = max(1e-4, math.hypot(out_vx, out_vy))
        ctrl = (vx + (out_vx / ol) * bulge_sign * bl, vy + (out_vy / ol) * bulge_sign * bl)

        # Start strictly off the EXACT midpoint of the source pi-bond along its outward normal,
        # and point directly onto the midpoint of the target bond (Grossmann / IUPAC curved-arrow rule)!
        om1x, om1y = m1[0] - rcx, m1[1] - rcy
        om1l = max(1e-4, math.hypot(om1x, om1y))
        om2x, om2y = m2[0] - rcx, m2[1] - rcy
        om2l = max(1e-4, math.hypot(om2x, om2y))
        p_s = (m1[0] + (om1x / om1l) * stand_sign * bl, m1[1] + (om1y / om1l) * stand_sign * bl)
        p_e = (m2[0] + (om2x / om2l) * stand_sign * bl, m2[1] + (om2y / om2l) * stand_sign * bl)
        n_s = 16
        qpts = [
            (
                (1 - t) ** 2 * p_s[0] + 2 * (1 - t) * t * ctrl[0] + t ** 2 * p_e[0],
                (1 - t) ** 2 * p_s[1] + 2 * (1 - t) * t * ctrl[1] + t ** 2 * p_e[1],
            )
            for t in (s / float(n_s) for s in range(n_s + 1))
        ]
        ex, ey = qpts[-1]
        tx, ty = ex - qpts[-2][0], ey - qpts[-2][1]
        tl = max(1e-4, math.hypot(tx, ty))
        ux, uy = tx / tl, ty / tl
        # Crisp solid ChemDraw notched arrowhead + smooth fine shaft ending inside notch
        polygons.append(filled_arrowhead_polygon(ex, ey, ux, uy, color=col_hex, length=hl, half_width=hw, side="both"))
        shaft_end = (ex - ux * (hl * 0.65), ey - uy * (hl * 0.65))
        for s in range(n_s):
            p_next = shaft_end if s == n_s - 1 else qpts[s + 1]
            lines.append({"x0": qpts[s][0], "y0": qpts[s][1], "x1": p_next[0], "y1": p_next[1], "color": col_hex, "line_width": lw})
        arrow_count += 1

    item_name = _unique_name(wb, str(name or f"pericyclic_{mol_name}"))
    v_item = _VectorDrawingItem(
        polygons=polygons,
        lines=lines,
        name=item_name,
        semantic_role="pericyclic_arrows",
        meta={"pericyclic": {"mol": mol_name, "arrow_count": arrow_count, "direction": eff_dir}},
    )
    register_canvas_item(wb, v_item)
    return {
        "ok": True,
        "name": item_name,
        "mol_name": mol_name,
        "arrow_count": arrow_count,
        "direction": eff_dir,
    }
