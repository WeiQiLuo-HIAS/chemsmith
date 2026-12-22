"""ChemSmith v0.9.0 Core 2: Live Physics Layout, Structured Grids/Routes, Chemically Attached Push Arrows & Ghost Proposals.

Pure engine core (zero harness glue, discipline-neutral):
1. `auto_reflow_overlaps`: Resolves text-bond / molecule-molecule / arrow-label collisions automatically
   while strictly respecting physically locked objects (`locked=True`).
2. `ripple_shift`: Elastic ripple reflow when an edited molecule or reaction arrow widens — stretches
   connected arrows and shifts downstream reaction items smoothly with safe clearance.
3. `build_scope_grid`: First-class substrate scope / screening matrix generator (shared core + per-entry
   in-place surgical modifications or SMILES + centered bold IDs, yields, dr/ee, notes, optional frame).
4. `build_route_flow`: Multi-step synthesis route auto-wrapper (`snake` serpentine or `wrap` rows) fitted
   to A4 / 16:9 / custom page width so agents never manually guess page overflow.
5. `attach_curved_arrow` / `sync_attached_arrows` / `add_ts_partial_bond`:
   Real chemically attached electron-pushing curved arrows anchored to bond midpoints, lone pairs, atoms,
   or forming-bond midpoints (2e full arrow or 1e fishhook half-arrow) with auto obstacle detour and
   automatic tracking when parent molecules move; plus transition-state partial dashed bonds & dagger.
6. Ghost Overlay Proposal Protocol (`propose_overlay`, `list_proposals`, `accept_proposal`, `reject_proposal`):
   Allows any AI or plugin to project translucent candidate previews / A-B highlights onto the canvas and
   commit only after human click/confirmation.
"""

from __future__ import annotations

import copy
import math
import uuid
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from .surgical import (
    _get_mol_item,
    _pick_best_growth_angle_deg,
    _resolve_atom_ref,
    batch_modify_sites,
    extract_mol_anchors,
    grow_substituent,
    set_special_bond,
)
from .workbench.canvas import Canvas, _ArrowItem, _CanvasItem, _CurvedArrowItem, _MolItem, _TextItem
from .workbench.mol import Mol, _DEFAULT_BL
from .workbench.rich import normalize_hex_color

__all__ = [
    "auto_reflow_overlaps",
    "ripple_shift",
    "build_scope_grid",
    "build_route_flow",
    "attach_curved_arrow",
    "sync_attached_arrows",
    "add_ts_partial_bond",
    "propose_overlay",
    "list_proposals",
    "accept_proposal",
    "reject_proposal",
]


# ---------------------------------------------------------------------------
# Internal Helpers
# ---------------------------------------------------------------------------

def _is_locked(item: _CanvasItem) -> bool:
    return bool(getattr(item, "locked", False))


def _is_background_container(item: _CanvasItem) -> bool:
    return item.kind in ("box", "bracket") or str(getattr(item, "semantic_role", "") or "") in (
        "frame",
        "panel",
        "tint",
        "divider",
    )


def _bbox_overlap_area(a: Tuple[float, float, float, float], b: Tuple[float, float, float, float], pad: float = 0.0) -> Tuple[float, float]:
    """Return (overlap_x, overlap_y) with optional safety margin `pad`; both > 0 means collision."""
    ox = min(a[2] + pad, b[2] + pad) - max(a[0] - pad, b[0] - pad)
    oy = min(a[3] + pad, b[3] + pad) - max(a[1] - pad, b[1] - pad)
    return ox, oy


def _rebuild_connected_arrows(wb: Canvas, moved_names: Set[str]) -> int:
    """Stretch or re-anchor straight arrows whose src_id/dst_id moved without disturbing locked arrows."""
    updated = 0
    by_name = {it.name: it for it in wb._items}
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    gap = min(16.0, bl * 0.65)
    for it in wb._items:
        if it.kind != "arrow" or _is_locked(it):
            continue
        arr: _ArrowItem = it  # type: ignore[assignment]
        s_name = getattr(arr, "src_id", None)
        d_name = getattr(arr, "dst_id", None)
        if not (s_name in moved_names or d_name in moved_names):
            continue
        src_it = by_name.get(s_name) if s_name else None
        dst_it = by_name.get(d_name) if d_name else None
        if src_it is None or dst_it is None or not arr.shafts:
            continue
        sb = src_it.bbox()
        db = dst_it.bbox()
        scx, scy = 0.5 * (sb[0] + sb[2]), 0.5 * (sb[1] + sb[3])
        dcx, dcy = 0.5 * (db[0] + db[2]), 0.5 * (db[1] + db[3])
        if abs(dcx - scx) >= abs(dcy - scy):
            # Horizontal arrow
            y_mid = 0.5 * (scy + dcy)
            if dcx >= scx:
                tx, hx = sb[2] + gap, db[0] - gap
            else:
                tx, hx = sb[0] - gap, db[2] + gap
            if abs(hx - tx) < bl * 0.6:
                continue
            old_mx = 0.5 * (arr.shafts[0]["tail"][0] + arr.shafts[0]["head"][0])
            old_my = 0.5 * (arr.shafts[0]["tail"][1] + arr.shafts[0]["head"][1])
            for sh in arr.shafts:
                dy_off = sh["tail"][1] - old_my
                sh["tail"] = (round(tx, 2), round(y_mid + dy_off, 2))
                sh["head"] = (round(hx, 2), round(y_mid + dy_off, 2))
            new_mx = 0.5 * (tx + hx)
            dlx, dly = new_mx - old_mx, y_mid - old_my
            for lb in arr.labels:
                lb.translate(dlx, dly)
            updated += 1
        else:
            # Vertical arrow
            x_mid = 0.5 * (scx + dcx)
            if dcy >= scy:
                ty, hy = sb[3] + gap, db[1] - gap
            else:
                ty, hy = sb[1] - gap, db[3] + gap
            if abs(hy - ty) < bl * 0.6:
                continue
            old_mx = 0.5 * (arr.shafts[0]["tail"][0] + arr.shafts[0]["head"][0])
            old_my = 0.5 * (arr.shafts[0]["tail"][1] + arr.shafts[0]["head"][1])
            for sh in arr.shafts:
                dx_off = sh["tail"][0] - old_mx
                sh["tail"] = (round(x_mid + dx_off, 2), round(ty, 2))
                sh["head"] = (round(x_mid + dx_off, 2), round(hy, 2))
            new_my = 0.5 * (ty + hy)
            dlx, dly = x_mid - old_mx, new_my - old_my
            for lb in arr.labels:
                lb.translate(dlx, dly)
            updated += 1
    return updated


# ---------------------------------------------------------------------------
# 1. Auto-Reflow Overlaps & Elastic Ripple Shift
# ---------------------------------------------------------------------------

def auto_reflow_overlaps(
    wb: Canvas,
    *,
    respect_locked: bool = True,
    min_gap_bl: float = 0.35,
    max_passes: int = 8,
    target_names: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Automatically resolve overlapping items on the canvas with minimal displacement, respecting locked objects."""
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    pad_pt = max(2.0, float(min_gap_bl) * bl * 0.5)
    restrict_set = set(target_names) if target_names else None

    movable_kinds = {"mol", "text", "table", "image"}
    displacements: Dict[str, List[float]] = {}
    moved_names: Set[str] = set()
    passes_used = 0

    for p in range(max(1, int(max_passes))):
        passes_used = p + 1
        any_moved = False
        active_items = [
            it for it in wb._items
            if it.kind in movable_kinds and not _is_background_container(it)
        ]
        for i in range(len(active_items)):
            for j in range(i + 1, len(active_items)):
                a, b = active_items[i], active_items[j]
                if restrict_set is not None and (a.name not in restrict_set and b.name not in restrict_set):
                    continue
                # Skip tiny CIP / partial-charge annotations intentionally tucked beside their own parent molecule
                if a.kind == "text" and b.kind == "mol" and a.name.startswith(f"{b.name}_"):
                    continue
                if b.kind == "text" and a.kind == "mol" and b.name.startswith(f"{a.name}_"):
                    continue
                ba, bb = a.bbox(), b.bbox()
                ox, oy = _bbox_overlap_area(ba, bb, pad=pad_pt)
                if ox <= 0.5 or oy <= 0.5:
                    continue

                lock_a = respect_locked and _is_locked(a)
                lock_b = respect_locked and _is_locked(b)
                if lock_a and lock_b:
                    continue

                # Prefer moving lightweight text labels away from molecules rather than shifting molecules
                if a.kind == "text" and b.kind != "text" and not lock_a:
                    mover, fixed = a, b
                    bm, bf = ba, bb
                elif b.kind == "text" and a.kind != "text" and not lock_b:
                    mover, fixed = b, a
                    bm, bf = bb, ba
                elif lock_a and not lock_b:
                    mover, fixed = b, a
                    bm, bf = bb, ba
                elif lock_b and not lock_a:
                    mover, fixed = a, b
                    bm, bf = ba, bb
                else:
                    # Both same kind & unlocked: shift the one further right / lower (preserving flow origin)
                    acx, acy = 0.5 * (ba[0] + ba[2]), 0.5 * (ba[1] + ba[3])
                    bcx, bcy = 0.5 * (bb[0] + bb[2]), 0.5 * (bb[1] + bb[3])
                    if (bcx, bcy) >= (acx, acy):
                        mover, fixed, bm, bf = b, a, bb, ba
                    else:
                        mover, fixed, bm, bf = a, b, ba, bb

                mcx, mcy = 0.5 * (bm[0] + bm[2]), 0.5 * (bm[1] + bm[3])
                fcx, fcy = 0.5 * (bf[0] + bf[2]), 0.5 * (bf[1] + bf[3])

                # For text colliding with a molecule, prefer vertical clearance first; otherwise minimal penetration axis
                if mover.kind == "text" and fixed.kind == "mol" and oy <= ox * 1.65:
                    dy = (oy + 2.0) * (1.0 if mcy >= fcy else -1.0)
                    dx = 0.0
                elif ox <= oy:
                    dx = (ox + 2.0) * (1.0 if mcx >= fcx else -1.0)
                    dy = 0.0
                else:
                    dx = 0.0
                    dy = (oy + 2.0) * (1.0 if mcy >= fcy else -1.0)

                mover.translate(dx, dy)
                moved_names.add(mover.name)
                prev = displacements.get(mover.name, [0.0, 0.0])
                displacements[mover.name] = [round(prev[0] + dx / bl, 3), round(prev[1] + dy / bl, 3)]
                any_moved = True
        if not any_moved:
            break

    arrows_updated = _rebuild_connected_arrows(wb, moved_names) if moved_names else 0
    sync_attached_arrows(wb)

    return {
        "ok": True,
        "passes": passes_used,
        "moved_count": len(moved_names),
        "displacements_bl": displacements,
        "arrows_updated": arrows_updated,
        "remaining_conflicts": len(wb.conflicts() or []),
    }


def ripple_shift(
    wb: Canvas,
    anchor_name: str,
    *,
    dx_bl: Optional[float] = None,
    min_gap_bl: float = 0.65,
    stretch_arrows: bool = True,
    respect_locked: bool = True,
    direction: str = "right",
) -> Dict[str, Any]:
    """Elastically push downstream items to maintain clearance when an anchor item or arrow widens."""
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    anchor = next((it for it in wb._items if it.name == anchor_name or it.item_id == anchor_name), None)
    if anchor is None:
        raise KeyError(f"Anchor item '{anchor_name}' not found on canvas.")

    ab = anchor.bbox()
    ay0, ay1 = ab[1], ab[3]
    acy = 0.5 * (ay0 + ay1)
    band_half = max((ay1 - ay0) * 0.85, bl * 2.4)
    min_gap_pt = max(4.0, float(min_gap_bl) * bl)

    # Identify downstream items in the same horizontal band
    dir_l = str(direction or "right").strip().lower()
    sign = -1.0 if dir_l == "left" else 1.0

    downstream: List[_CanvasItem] = []
    for it in wb._items:
        if it is anchor or _is_background_container(it):
            continue
        ib = it.bbox()
        icy = 0.5 * (ib[1] + ib[3])
        if abs(icy - acy) > band_half:
            continue
        if sign > 0 and ib[0] >= ab[0] + 1.0:
            downstream.append(it)
        elif sign < 0 and ib[2] <= ab[2] - 1.0:
            downstream.append(it)

    downstream.sort(key=lambda x: x.bbox()[0] if sign > 0 else -x.bbox()[2])
    if not downstream:
        return {"ok": True, "anchor": anchor_name, "shifted_items": [], "shift_bl": 0.0}

    # Compute required shift if dx_bl not explicitly given: enough to clear the nearest downstream item
    if dx_bl is not None:
        shift_pt = float(dx_bl) * bl * sign
    else:
        first_b = downstream[0].bbox()
        # If anchor is an arrow, ensure shaft width covers its condition labels too!
        effective_edge = ab[2] if sign > 0 else ab[0]
        if anchor.kind == "arrow" and getattr(anchor, "labels", None):
            lbl_edge = max(lb.bbox()[2] for lb in anchor.labels) if sign > 0 else min(lb.bbox()[0] for lb in anchor.labels)
            if sign > 0:
                effective_edge = max(effective_edge, lbl_edge + 6.0)
            else:
                effective_edge = min(effective_edge, lbl_edge - 6.0)
        cur_gap = (first_b[0] - effective_edge) if sign > 0 else (effective_edge - first_b[2])
        if cur_gap >= min_gap_pt:
            return {"ok": True, "anchor": anchor_name, "shifted_items": [], "shift_bl": 0.0}
        shift_pt = (min_gap_pt - cur_gap) * sign

    shifted: List[str] = []
    stopped_by_lock: Optional[str] = None
    for it in downstream:
        if respect_locked and _is_locked(it):
            stopped_by_lock = it.name
            break
        # If anchor is an arrow and we're stretching it, skip shifting anchor itself; shift downstream items
        if stretch_arrows and it.kind == "arrow" and getattr(it, "src_id", None) == anchor_name:
            # Stretch this arrow's head while keeping tail anchored to `anchor_name`
            arr: _ArrowItem = it  # type: ignore[assignment]
            for sh in arr.shafts:
                hx, hy = sh["head"]
                sh["head"] = (round(hx + shift_pt, 2), hy)
            for lb in arr.labels:
                lb.translate(shift_pt * 0.5, 0.0)
            shifted.append(it.name)
            continue
        it.translate(shift_pt, 0.0)
        shifted.append(it.name)

    if stretch_arrows and anchor.kind == "arrow" and not (respect_locked and _is_locked(anchor)):
        arr_a: _ArrowItem = anchor  # type: ignore[assignment]
        for sh in arr_a.shafts:
            hx, hy = sh["head"]
            sh["head"] = (round(hx + shift_pt, 2), hy)
        for lb in arr_a.labels:
            lb.translate(shift_pt * 0.5, 0.0)

    sync_attached_arrows(wb)
    return {
        "ok": True,
        "anchor": anchor_name,
        "shift_bl": round(shift_pt / bl, 3),
        "shifted_items": shifted,
        "stopped_by_lock": stopped_by_lock,
    }


# ---------------------------------------------------------------------------
# 2. First-Class Substrate Scope Grid (`build_scope_grid`)
# ---------------------------------------------------------------------------

def build_scope_grid(
    wb: Canvas,
    entries: Sequence[Dict[str, Any]],
    *,
    core_smiles: Optional[str] = None,
    cols: int = 4,
    col_gap_bl: float = 1.8,
    row_gap_bl: float = 2.0,
    origin_bl: Tuple[float, float] = (0.0, 0.0),
    grid_name: str = "scope",
    group_title: Optional[str] = None,
    label_size: Optional[float] = None,
) -> Dict[str, Any]:
    """Generate a publication-grade aligned substrate scope grid in one call (shared core + per-entry variants/data)."""
    if not entries:
        raise ValueError("build_scope_grid requires at least one entry.")
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    ncols = max(1, int(cols))
    ox_pt, oy_pt = float(origin_bl[0]) * bl, float(origin_bl[1]) * bl
    cap_sz = float(label_size or wb.caption_size or 10.5)

    # First build all entry Mol instances so we can align every entry to core_smiles & measure uniform cell dimensions
    built_mols: List[Tuple[str, Mol, Dict[str, Any]]] = []
    temp_wb = Canvas(preset=wb.preset, bond_length=wb.bond_length, label_size=wb.label_size, white_frame=False, use_local_prefs=False)
    ref_core_mol = Mol.stamp(str(core_smiles).strip(), bond_length=wb.bond_length, label_size=wb.label_size) if core_smiles else None

    def _align_mol_orientation_to_core(mol_ent: Mol, core_smi: str, core_mol: Mol) -> None:
        """Align `mol_ent` rigidly (2D Procrustes rotation) so its shared `core_smi` substructure matches `core_mol` orientation."""
        try:
            from rdkit import Chem
            from .chem_intel import _build_rdkit_from_mol

            rm_core, _, map_core = _build_rdkit_from_mol(core_mol)
            rm_ent, _, map_ent = _build_rdkit_from_mol(mol_ent)
            if rm_core is None or rm_ent is None:
                return
            patt = Chem.MolFromSmiles(core_smi)
            if patt is None:
                return
            mc = rm_core.GetSubstructMatch(patt)
            me_list = rm_ent.GetSubstructMatches(patt, uniquify=False)
            if not mc or not me_list or len(mc) < 3:
                return

            allow_mirror = len(Chem.FindMolChiralCenters(rm_ent, includeUnassigned=False)) == 0
            best_theta: Optional[float] = None
            best_mirror = False
            best_rmsd = float("inf")
            best_ec = (0.0, 0.0)
            for do_mir in ((False, True) if allow_mirror else (False,)):
                for me in me_list:
                    if len(me) != len(mc):
                        continue
                    pts_c: List[Tuple[float, float]] = []
                    pts_e: List[Tuple[float, float]] = []
                    for ic, ie in zip(mc, me):
                        nc_id = map_core.get(ic)
                        ne_id = map_ent.get(ie)
                        if nc_id in core_mol._nodes and ne_id in mol_ent._nodes:
                            pts_c.append((float(core_mol._nodes[nc_id]["x"]), float(core_mol._nodes[nc_id]["y"])))
                            ex_raw = float(mol_ent._nodes[ne_id]["x"])
                            ey_raw = float(mol_ent._nodes[ne_id]["y"])
                            pts_e.append((-ex_raw if do_mir else ex_raw, ey_raw))
                    if len(pts_c) < 3:
                        continue
                    ccx = sum(p[0] for p in pts_c) / len(pts_c)
                    ccy = sum(p[1] for p in pts_c) / len(pts_c)
                    ecx = sum(p[0] for p in pts_e) / len(pts_e)
                    ecy = sum(p[1] for p in pts_e) / len(pts_e)
                    num = sum((xe - ecx) * (yc - ccy) - (ye - ecy) * (xc - ccx) for (xc, yc), (xe, ye) in zip(pts_c, pts_e))
                    den = sum((xe - ecx) * (xc - ccx) + (ye - ecy) * (yc - ccy) for (xc, yc), (xe, ye) in zip(pts_c, pts_e))
                    th = math.atan2(num, den)
                    cs_t, sn_t = math.cos(th), math.sin(th)
                    err = sum(
                        (((xe - ecx) * cs_t - (ye - ecy) * sn_t) - (xc - ccx)) ** 2
                        + (((xe - ecx) * sn_t + (ye - ecy) * cs_t) - (yc - ccy)) ** 2
                        for (xc, yc), (xe, ye) in zip(pts_c, pts_e)
                    )
                    if err < best_rmsd:
                        best_rmsd = err
                        best_theta = th
                        best_mirror = do_mir
                        best_ec = (ecx, ecy)

            if best_theta is None or (not best_mirror and abs(best_theta) < 0.03):
                return
            cs, sn = math.cos(best_theta), math.sin(best_theta)
            ecx, ecy = best_ec
            for nd in mol_ent._nodes.values():
                nx_raw = -float(nd["x"]) if best_mirror else float(nd["x"])
                rx = nx_raw - ecx
                ry = float(nd["y"]) - ecy
                nd["x"] = round(ecx + rx * cs - ry * sn, 2)
                nd["y"] = round(ecy + rx * sn + ry * cs, 2)
            # Mirror reflection swaps handedness: flip bond DoublePosition (Left <-> Right) so ring double bonds stay INSIDE the ring!
            if best_mirror:
                for bd in mol_ent._bonds:
                    dp = str(bd.get("double_position") or "").strip().lower()
                    if dp == "left":
                        bd["double_position"] = "Right"
                    elif dp == "right":
                        bd["double_position"] = "Left"
            for nid in list(mol_ent._nodes.keys()):
                if hasattr(mol_ent, "_auto_orient_node_label"):
                    mol_ent._auto_orient_node_label(nid)
            mol_ent._stamp_recipe = None
        except Exception:
            return

    for idx, ent in enumerate(entries):
        ename = str(ent.get("name") or f"{grid_name}_{idx + 1}")
        smi = str(ent.get("smiles") or core_smiles or "").strip()
        if not smi:
            raise ValueError(f"Scope entry #{idx + 1} ('{ename}') missing 'smiles' and no core_smiles provided.")
        m = Mol.stamp(smi, bond_length=wb.bond_length, label_size=wb.label_size)
        if ref_core_mol is not None and ent.get("smiles"):
            _align_mol_orientation_to_core(m, str(core_smiles).strip(), ref_core_mol)
        # Apply optional surgical modifications on top of the shared core so core alignment is 100% identical!
        if ent.get("grow") or ent.get("batch_modify") or ent.get("replace"):
            temp_wb._items.clear()
            temp_wb._named.clear()
            temp_wb.place(m, name=ename)
            if isinstance(ent.get("batch_modify"), dict):
                bm = ent["batch_modify"]
                batch_modify_sites(
                    temp_wb,
                    ename,
                    default_group=bm.get("default_group"),
                    target_pattern=bm.get("target_pattern", "OH"),
                    exceptions=bm.get("exceptions"),
                    replacements=bm.get("replacements"),
                    color=bm.get("color") or ent.get("highlight_color"),
                )
            if isinstance(ent.get("replace"), dict):
                batch_modify_sites(
                    temp_wb,
                    ename,
                    replacements=ent["replace"],
                    color=ent.get("highlight_color"),
                )
            for gspec in (ent.get("grow") or []):
                if isinstance(gspec, dict):
                    grow_substituent(
                        temp_wb,
                        ename,
                        gspec["site"],
                        gspec["group"],
                        bond_type=gspec.get("bond_type", "single"),
                        color=gspec.get("color") or ent.get("highlight_color"),
                        expand=bool(gspec.get("expand", False)),
                    )
            m = temp_wb.get(ename).mol.clone()
        built_mols.append((ename, m, dict(ent)))

    # Uniform cell width & molecule row height for razor-sharp grid alignment
    mol_widths = []
    mol_heights = []
    for _, m, _ in built_mols:
        x0, y0, x1, y1 = m.visual_bbox()
        mol_widths.append(x1 - x0)
        mol_heights.append(y1 - y0)

    cell_w = max(max(mol_widths, default=bl * 3.0) + float(col_gap_bl) * bl, bl * 4.0)
    mol_band_h = max(mol_heights, default=bl * 2.5)
    caption_band_h = cap_sz * 3.2
    cell_h = mol_band_h + caption_band_h + float(row_gap_bl) * bl

    placed_items: List[str] = []
    grid_records: List[Dict[str, Any]] = []

    for idx, (ename, m, ent) in enumerate(built_mols):
        row = idx // ncols
        col = idx % ncols
        cell_cx = ox_pt + col * cell_w + cell_w * 0.5
        cell_mol_cy = oy_pt + row * cell_h + mol_band_h * 0.5

        x0, y0, x1, y1 = m.visual_bbox()
        mw = x1 - x0
        wb.place(m, at=(cell_cx - mw * 0.5, cell_mol_cy), name=ename)
        placed_items.append(ename)

        # Build concise publication-style caption lines directly below each substrate
        lbl_bold = str(ent.get("label") or "").strip()
        yld = str(ent.get("yield") or ent.get("yield_text") or "").strip()
        sel = str(ent.get("selectivity") or ent.get("dr_ee") or "").strip()
        note = str(ent.get("note") or "").strip()

        line1_parts = [p for p in (f"**{lbl_bold}**" if lbl_bold else "", yld) if p]
        cap_lines: List[str] = []
        if line1_parts:
            cap_lines.append(", ".join(line1_parts) if (lbl_bold and yld) else " ".join(line1_parts))
        if sel:
            cap_lines.append(sel)
        if note:
            cap_lines.append(note)

        cap_name: Optional[str] = None
        if cap_lines:
            cap_name = f"{ename}_cap"
            cap_y = oy_pt + row * cell_h + mol_band_h + cap_sz * 1.15
            wb.text(
                "\n".join(cap_lines),
                at=(cell_cx, cap_y),
                name=cap_name,
                size=cap_sz,
                just="Center",
                color=str(ent.get("caption_color") or "#111827"),
            )
            placed_items.append(cap_name)

        grid_records.append(
            {
                "index": idx,
                "row": row,
                "col": col,
                "mol_name": ename,
                "caption_name": cap_name,
                "label": lbl_bold,
                "yield": yld,
            }
        )

    box_name: Optional[str] = None
    if group_title:
        box_name = f"{grid_name}_frame"
        wb.box(
            placed_items,
            label=group_title,
            label_pos="top_break",
            border="#94A3B8",
            fill=None,
            padding=bl * 0.6,
            name=box_name,
        )
        placed_items.append(box_name)

    grids_meta = wb.metadata.setdefault("scope_grids", {})
    grids_meta[grid_name] = {
        "cols": ncols,
        "count": len(built_mols),
        "cell_w_bl": round(cell_w / bl, 3),
        "cell_h_bl": round(cell_h / bl, 3),
        "items": placed_items,
        "frame": box_name,
    }

    return {
        "ok": True,
        "grid_name": grid_name,
        "count": len(built_mols),
        "rows": math.ceil(len(built_mols) / ncols),
        "cols": ncols,
        "items": placed_items,
        "entries": grid_records,
    }


# ---------------------------------------------------------------------------
# 3. Multi-Step Route Auto-Wrap / Serpentine Flow (`build_route_flow`)
# ---------------------------------------------------------------------------

def build_route_flow(
    wb: Canvas,
    steps: Sequence[Dict[str, Any]],
    *,
    max_width_bl: Optional[float] = None,
    style: str = "snake",
    arrow_len_bl: float = 2.6,
    gap_bl: float = 0.75,
    row_gap_bl: float = 2.4,
    origin_bl: Tuple[float, float] = (0.0, 0.0),
    route_name: str = "route",
) -> Dict[str, Any]:
    """Lay out a multi-step synthesis route with automatic page-width wrapping (`snake` serpentine or `wrap` rows)."""
    if not steps:
        raise ValueError("build_route_flow requires at least one step.")
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    if max_width_bl is not None:
        max_w_pt = max(float(max_width_bl) * bl, bl * 8.0)
    elif getattr(wb, "frame_width_pt", None):
        max_w_pt = max(float(wb.frame_width_pt) - bl * 2.0, bl * 10.0)
    else:
        max_w_pt = bl * 22.0

    arrow_pt = max(float(arrow_len_bl) * bl, bl * 1.8)
    gap_pt = max(float(gap_bl) * bl, bl * 0.45)
    row_gap_pt = max(float(row_gap_bl) * bl, bl * 1.6)
    ox_pt, oy_pt = float(origin_bl[0]) * bl, float(origin_bl[1]) * bl
    serpentine = str(style or "snake").strip().lower() == "snake"

    # Build all step molecules and measure widths/heights + exact condition widths for causal arrow sizing
    from .workbench.rich import measure_rich_spans, parse_workbench_text

    eff_cap_sz = float(wb.caption_size or wb.label_size or 10.0)
    parsed_steps: List[Dict[str, Any]] = []
    for idx, st in enumerate(steps):
        mname = str(st.get("name") or f"{route_name}_s{idx + 1}")
        smi = str(st.get("smiles") or "").strip()
        if not smi:
            raise ValueError(f"Route step #{idx + 1} missing 'smiles'.")
        m = Mol.stamp(smi, bond_length=wb.bond_length, label_size=wb.label_size)
        x0, y0, x1, y1 = m.visual_bbox()
        cond_w = 0.0
        for raw_c in (st.get("above"), st.get("below")):
            if raw_c and str(raw_c).strip():
                for ln_c in str(raw_c).splitlines():
                    if ln_c.strip():
                        wl, _ = measure_rich_spans(parse_workbench_text(ln_c, default_size=eff_cap_sz, auto_chem=True), default_size=eff_cap_sz)
                        cond_w = max(cond_w, wl)
        step_arrow_w = max(arrow_pt, cond_w + max(14.0, 1.1 * bl))
        parsed_steps.append(
            {
                "name": mname,
                "mol": m,
                "w": max(x1 - x0, bl * 1.2),
                "h": max(y1 - y0, bl * 1.2),
                "arrow_w": step_arrow_w,
                "above": st.get("above"),
                "below": st.get("below"),
                "label": st.get("label"),
                "yield": st.get("yield"),
            }
        )

    # Partition steps into horizontal rows that never exceed `max_w_pt`
    rows: List[List[Dict[str, Any]]] = []
    cur_row: List[Dict[str, Any]] = []
    cur_w = 0.0
    for s in parsed_steps:
        add_w = s["w"] if not cur_row else (gap_pt + s["arrow_w"] + gap_pt + s["w"])
        if cur_row and (cur_w + add_w) > max_w_pt:
            rows.append(cur_row)
            cur_row = [s]
            cur_w = s["w"]
        else:
            cur_row.append(s)
            cur_w += add_w
    if cur_row:
        rows.append(cur_row)

    placed_items: List[str] = []
    row_y = oy_pt
    prev_row_last: Optional[Dict[str, Any]] = None

    for r_idx, r_steps in enumerate(rows):
        row_h = max(s["h"] for s in r_steps)
        row_cy = row_y + row_h * 0.5
        rtl = serpentine and (r_idx % 2 == 1)

        # Compute horizontal placements for this row (each gap governed by the next step's actual condition width)
        if not rtl:
            cursor_x = ox_pt
            for c_idx, s in enumerate(r_steps):
                m: Mol = s["mol"]
                wb.place(m, at=(cursor_x, row_cy), name=s["name"])
                placed_items.append(s["name"])
                s["placed_bbox"] = wb.get(s["name"]).bbox
                next_aw = r_steps[c_idx + 1]["arrow_w"] if (c_idx + 1) < len(r_steps) else arrow_pt
                cursor_x += s["w"] + gap_pt + next_aw + gap_pt
        else:
            # Serpentine RTL: start directly underneath the previous row's last molecule!
            start_right = prev_row_last["placed_bbox"][2] if prev_row_last is not None else (ox_pt + max_w_pt)
            cursor_r = start_right
            for c_idx, s in enumerate(r_steps):
                m = s["mol"]
                wb.place(m, at=(cursor_r - s["w"], row_cy), name=s["name"])
                placed_items.append(s["name"])
                s["placed_bbox"] = wb.get(s["name"]).bbox
                next_aw = r_steps[c_idx + 1]["arrow_w"] if (c_idx + 1) < len(r_steps) else arrow_pt
                cursor_r -= s["w"] + gap_pt + next_aw + gap_pt

        # Optional caption below each molecule
        for s in r_steps:
            cap_parts = [p for p in (f"**{s['label']}**" if s.get("label") else "", s.get("yield") or "") if p]
            if cap_parts:
                bx0, by0, bx1, by1 = s["placed_bbox"]
                cname = f"{s['name']}_cap"
                wb.text(
                    ", ".join(cap_parts),
                    at=(0.5 * (bx0 + bx1), by1 + bl * 0.55),
                    name=cname,
                    size=float(wb.caption_size or 10.5),
                    just="Center",
                )
                placed_items.append(cname)

        # Connect previous row's last step to this row's first step
        if prev_row_last is not None:
            first_s = r_steps[0]
            aname = f"{route_name}_turn_{r_idx}"
            if serpentine:
                # Vertical turn arrow directly from prev_row_last down to first_s
                pb = prev_row_last["placed_bbox"]
                fb = first_s["placed_bbox"]
                ax = 0.5 * (0.5 * (pb[0] + pb[2]) + 0.5 * (fb[0] + fb[2]))
                wb.arrow(
                    (ax, pb[3] + gap_pt * 0.6),
                    (ax, fb[1] - gap_pt * 0.6),
                    above=first_s.get("above"),
                    below=first_s.get("below"),
                    name=aname,
                )
            else:
                # Wrap mode: short leading arrow to the left of first_s
                fb = first_s["placed_bbox"]
                fcy = 0.5 * (fb[1] + fb[3])
                wb.arrow(
                    (fb[0] - gap_pt - arrow_pt * 0.75, fcy),
                    (fb[0] - gap_pt * 0.6, fcy),
                    above=first_s.get("above"),
                    below=first_s.get("below"),
                    name=aname,
                )
            placed_items.append(aname)

        # Connect intra-row arrows between consecutive steps
        for c_idx in range(len(r_steps) - 1):
            src_s = r_steps[c_idx]
            dst_s = r_steps[c_idx + 1]
            aname = f"{route_name}_arr_{r_idx}_{c_idx + 1}"
            wb.arrow(
                wb.get(src_s["name"]),
                wb.get(dst_s["name"]),
                above=dst_s.get("above"),
                below=dst_s.get("below"),
                gap=gap_pt,
                name=aname,
            )
            placed_items.append(aname)

        prev_row_last = r_steps[-1]
        row_y += row_h + row_gap_pt

    return {
        "ok": True,
        "route_name": route_name,
        "style": "snake" if serpentine else "wrap",
        "step_count": len(parsed_steps),
        "row_count": len(rows),
        "max_width_bl": round(max_w_pt / bl, 2),
        "items": placed_items,
    }


# ---------------------------------------------------------------------------
# 4. Chemically Attached Curved Arrows (2e Full / 1e Fishhook) & TS Partial Bonds
# ---------------------------------------------------------------------------

def _resolve_chemical_anchor_pt(wb: Canvas, ref: Union[str, Dict[str, Any]]) -> Tuple[Tuple[float, float], Dict[str, Any]]:
    """Resolve a semantic chemical anchor to exact (x_pt, y_pt) + re-computable spec.

    Supported formats:
      - "mol:atom_ref"              (exact atom vertex)
      - "mol:lp:atom_ref"           (lone-pair point just outside atom along outward bisector)
      - "mol:bond:b1" / "mol:bond:u-v" (midpoint of a chemical bond)
      - "mol:between:u-v"           (midpoint between two atoms — e.g. forming bond target)
      - {"mol": ..., "kind": "atom|lp|bond|between", ...}
    """
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    if isinstance(ref, dict):
        mol_name = str(ref["mol"])
        kind = str(ref.get("kind", "atom")).lower()
        target = ref.get("target")
    else:
        parts = [p.strip() for p in str(ref).split(":")]
        if len(parts) == 2:
            mol_name, target = parts[0], parts[1]
            t_low = target.lower()
            if (len(target) >= 3 and any(sep in target[1:-1] for sep in ("=", "#", "-"))) or (t_low.startswith("b") and t_low[1:].isdigit()):
                kind = "bond"
            else:
                kind = "atom"
        elif len(parts) >= 3:
            mol_name, kind, target = parts[0], parts[1].lower(), ":".join(parts[2:])
        else:
            raise ValueError(f"Invalid chemical arrow anchor '{ref}'. Expected 'mol:atom' or 'mol:bond:b1' or 'mol:lp:atom'.")

    item, mol = _get_mol_item(wb, mol_name)
    if kind == "atom":
        t_atom = int(target) if isinstance(target, str) and target.strip().isdigit() else target
        nid = _resolve_atom_ref(wb, item, mol, t_atom)
        nd = mol._nodes[nid]
        return (float(nd["x"]), float(nd["y"])), {"mol": mol_name, "kind": "atom", "node_id": nid}

    if kind in ("lp", "lone_pair"):
        t_atom = int(target) if isinstance(target, str) and target.strip().isdigit() else target
        nid = _resolve_atom_ref(wb, item, mol, t_atom)
        nd = mol._nodes[nid]
        ang = math.radians(_pick_best_growth_angle_deg(mol, nid))
        px = float(nd["x"]) + bl * 0.34 * math.cos(ang)
        py = float(nd["y"]) + bl * 0.34 * math.sin(ang)
        return (px, py), {"mol": mol_name, "kind": "lp", "node_id": nid}

    if kind == "bond":
        anchors = extract_mol_anchors(wb, mol_name)["bonds"]
        t_str = str(target).strip()
        for b in anchors:
            if b["som"].lower() == t_str.lower() or b["bond_id"] == t_str:
                return (float(b["mx_pt"]), float(b["my_pt"])), {"mol": mol_name, "kind": "bond", "u": b["u"], "v": b["v"]}
        for sep in ("=", "#", "-"):
            if sep in t_str:
                u_raw, v_raw = [x.strip() for x in t_str.split(sep, 1)]
                want_order = "2" if sep == "=" else ("3" if sep == "#" else None)
                # Try direct atom ref pair first
                try:
                    u_nid = _resolve_atom_ref(wb, item, mol, int(u_raw) if u_raw.isdigit() else u_raw)
                    v_nid = _resolve_atom_ref(wb, item, mol, int(v_raw) if v_raw.isdigit() else v_raw)
                    for b in mol._bonds:
                        if {str(b["b"]), str(b["e"])} == {u_nid, v_nid}:
                            nu, nv = mol._nodes[u_nid], mol._nodes[v_nid]
                            return (0.5 * (float(nu["x"]) + float(nv["x"])), 0.5 * (float(nu["y"]) + float(nv["y"]))), {
                                "mol": mol_name, "kind": "bond", "u": u_nid, "v": v_nid,
                            }
                except Exception:
                    pass
                # Element-symbol bond match (e.g. "C=O", "C=C", "C-Br")
                from .surgical import _node_symbol
                e1, e2 = u_raw.lower(), v_raw.lower()
                for b in mol._bonds:
                    if want_order and str(b.get("order", "1")) not in (want_order, f"{want_order}.0"):
                        continue
                    bu, bv = str(b["b"]), str(b["e"])
                    nu, nv = mol._nodes[bu], mol._nodes[bv]
                    su, sv = _node_symbol(nu).strip().lower(), _node_symbol(nv).strip().lower()
                    if (su == e1 and sv == e2) or (su == e2 and sv == e1):
                        return (0.5 * (float(nu["x"]) + float(nv["x"])), 0.5 * (float(nu["y"]) + float(nv["y"]))), {
                            "mol": mol_name, "kind": "bond", "u": bu, "v": bv,
                        }
        raise KeyError(f"Bond '{target}' not found on '{mol_name}'.")

    if kind == "between":
        u_raw, v_raw = str(target).split("-", 1)
        u_nid = _resolve_atom_ref(wb, item, mol, u_raw)
        v_nid = _resolve_atom_ref(wb, item, mol, v_raw)
        nu, nv = mol._nodes[u_nid], mol._nodes[v_nid]
        return (0.5 * (float(nu["x"]) + float(nv["x"])), 0.5 * (float(nu["y"]) + float(nv["y"]))), {
            "mol": mol_name,
            "kind": "between",
            "u": u_nid,
            "v": v_nid,
        }

    raise ValueError(f"Unsupported chemical anchor kind '{kind}'.")


def _compute_detour_bend(
    wb: Canvas,
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    *,
    default_bend_pt: float,
) -> float:
    """Choose +bend vs -bend so the curved arrow mid-arc stays maximally clear of nearby molecule atoms."""
    mx, my = 0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1])
    dx, dy = p2[0] - p1[0], p2[1] - p1[1]
    ln = max(math.hypot(dx, dy), 1e-4)
    nx, ny = -dy / ln, dx / ln

    atom_pts: List[Tuple[float, float]] = []
    for it in wb._items:
        if it.kind == "mol":
            for nd in it.mol._nodes.values():
                ax, ay = float(nd["x"]), float(nd["y"])
                if math.hypot(ax - p1[0], ay - p1[1]) < 4.0 or math.hypot(ax - p2[0], ay - p2[1]) < 4.0:
                    continue
                atom_pts.append((ax, ay))

    if not atom_pts:
        return default_bend_pt

    best_bend = default_bend_pt
    best_clear = -1.0
    for mult in (1.0, -1.0, 1.45, -1.45):
        cand = default_bend_pt * mult
        cx, cy = mx + nx * cand, my + ny * cand
        min_d = min(math.hypot(ax - cx, ay - cy) for ax, ay in atom_pts)
        # Mild penalty for extreme bulge unless needed to dodge collision
        score = min_d - (abs(mult) - 1.0) * 6.0
        if score > best_clear:
            best_clear = score
            best_bend = cand
    return best_bend


def _node_is_visible_label(mol: Mol, nid: str) -> bool:
    nd = mol._nodes.get(nid)
    if nd is None:
        return False
    el = int(nd.get("element", 6) or 6)
    return bool(nd.get("label_spans")) or (el not in (0, 6)) or bool(nd.get("charge")) or bool(nd.get("isotope"))


def _pick_steric_open_normal(
    wb: Canvas,
    mol_name: str,
    p_a: Tuple[float, float],
    p_b: Tuple[float, float],
    exclude_nids: Sequence[str] = (),
) -> Tuple[float, float]:
    """Return unit normal pointing away from the molecular skeleton (VSEPR / steric open exterior side)."""
    dx, dy = p_b[0] - p_a[0], p_b[1] - p_a[1]
    L = max(math.hypot(dx, dy), 1e-4)
    # Screen-left normal (points UP on a rightward vector) and its opposite
    n_pos = (dy / L, -dx / L)
    n_neg = (-n_pos[0], -n_pos[1])
    mx, my = 0.5 * (p_a[0] + p_b[0]), 0.5 * (p_a[1] + p_b[1])

    excl = set(exclude_nids)
    other_pts: List[Tuple[float, float]] = []
    try:
        _, mol = _get_mol_item(wb, mol_name)
        for nid, nd in mol._nodes.items():
            if nid not in excl:
                other_pts.append((float(nd["x"]), float(nd["y"])))
    except Exception:
        pass

    if not other_pts:
        return n_pos

    # Score both normals by minimum steric distance from a probe shifted 0.7 * L along each normal
    probe_r = max(10.0, 0.75 * L)
    c_pos = (mx + n_pos[0] * probe_r, my + n_pos[1] * probe_r)
    c_neg = (mx + n_neg[0] * probe_r, my + n_neg[1] * probe_r)
    d_pos = min(math.hypot(ax - c_pos[0], ay - c_pos[1]) for ax, ay in other_pts)
    d_neg = min(math.hypot(ax - c_neg[0], ay - c_neg[1]) for ax, ay in other_pts)
    if abs(d_pos - d_neg) > 1.0:
        return n_pos if d_pos >= d_neg else n_neg
    # Mild upward preference (y < 0 in screen coords) when symmetric
    return n_pos if n_pos[1] <= n_neg[1] else n_neg


def _compute_electron_push_geometry(
    wb: Canvas,
    src_spec: Dict[str, Any],
    dst_spec: Dict[str, Any],
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    bl: float,
    *,
    bend_bl: Optional[float] = None,
    auto_detour: bool = True,
) -> Tuple[Tuple[float, float], Tuple[float, float], float]:
    """Construct chemically authentic electron-pushing arrow endpoints and arc bulge.

    Follows orbital/VSEPR geometry:
      - Bond-to-incident-atom polarization/cleavage (e.g. C=O -> O, C-Br -> Br):
        starts outside the pi/sigma bond on the sterically open side (`n_out`), slightly toward the donor
        end, and arcs smoothly onto the exterior lone-pair/orbital shell of the acceptor atom (never
        collapsing into a 4pt micro-stub buried inside the 'O' glyph!).
      - Inter-bond / nucleophilic attack (e.g. Nu -> C=O):
        departs from the donor's exterior shell and arrives outside the acceptor's glyph shell with a
        balanced steric-clearing arc.
      - Explicit `bend_bl` (positive or negative) always governs bulge magnitude/side freely.
    """
    # Case 1: Same-bond polarization / heterolysis / homolysis (bond u-v -> endpoint v, or atom -> its own bond)
    if (
        src_spec.get("kind") == "bond"
        and dst_spec.get("kind") in ("atom", "lp")
        and src_spec.get("mol") == dst_spec.get("mol")
        and dst_spec.get("node_id") in (src_spec.get("u"), src_spec.get("v"))
    ):
        _, mol = _get_mol_item(wb, src_spec["mol"])
        dst_nid = dst_spec["node_id"]
        other_nid = src_spec["v"] if dst_nid == src_spec["u"] else src_spec["u"]
        p_other = (float(mol._nodes[other_nid]["x"]), float(mol._nodes[other_nid]["y"]))
        p_dst = (float(mol._nodes[dst_nid]["x"]), float(mol._nodes[dst_nid]["y"]))
        bx, by = p_dst[0] - p_other[0], p_dst[1] - p_other[1]
        b_len = max(math.hypot(bx, by), 1e-4)
        ux, uy = bx / b_len, by / b_len

        n_out = _pick_steric_open_normal(wb, src_spec["mol"], p_other, p_dst, exclude_nids=(other_nid, dst_nid))
        # Screen-left normal of chord (p_other -> p_dst) is (uy, -ux); bend > 0 arches toward screen-left!
        left_n = (uy, -ux)
        out_sign = 1.0 if (n_out[0] * left_n[0] + n_out[1] * left_n[1]) >= 0.0 else -1.0
        if bend_bl is not None and abs(float(bend_bl)) > 1e-4:
            # Honor explicit sign override if user wants the arrow on the opposite side of the bond
            user_sign = 1.0 if float(bend_bl) >= 0.0 else -1.0
            if user_sign != out_sign:
                n_out = (-n_out[0], -n_out[1])
                out_sign = user_sign

        # Donor tail: outside the pi/sigma bond cloud (t=0.40 toward donor end, offset 0.28 BL into open side)
        t_tail = 0.40
        tail_off = max(3.6, 0.28 * bl)
        sp1 = (
            p_other[0] + ux * (t_tail * b_len) + n_out[0] * tail_off,
            p_other[1] + uy * (t_tail * b_len) + n_out[1] * tail_off,
        )
        # Acceptor head: exterior orbital/lone-pair shell of target atom (scaled to actual glyph width, e.g. 'Br'/'Cl' vs 'O')
        is_vis = _node_is_visible_label(mol, dst_nid)
        sym_d = str(mol._nodes[dst_nid].get("element", ""))
        from .surgical import _node_symbol as _nsym_p
        sym_len = max(1, len(_nsym_p(mol._nodes[dst_nid]).strip()))
        head_r = max(5.2, ((0.50 + 0.14 * (sym_len - 1)) if is_vis else 0.30) * bl)
        hx_dir = 0.78 * n_out[0] + 0.42 * ux
        hy_dir = 0.78 * n_out[1] + 0.42 * uy
        h_norm = max(math.hypot(hx_dir, hy_dir), 1e-4)
        sp2 = (
            p_dst[0] + (hx_dir / h_norm) * head_r,
            p_dst[1] + (hy_dir / h_norm) * head_r,
        )
        eff_chord = max(math.hypot(sp2[0] - sp1[0], sp2[1] - sp1[1]), 1e-3)
        if bend_bl is not None:
            final_bend = float(bend_bl) * bl
        else:
            # Graceful textbook outward arch (sagitta ~0.34 * chord, always arching outward along n_out)
            final_bend = out_sign * max(3.6, min(eff_chord * 0.36, bl * 0.44))
        return sp1, sp2, final_bend

    # Case 2: General inter-atom / bond-to-atom / lone-pair nucleophilic attack or elimination
    dx, dy = p2[0] - p1[0], p2[1] - p1[1]
    dist = max(math.hypot(dx, dy), 1e-3)
    ux_c, uy_c = dx / dist, dy / dist

    sp1, sp2 = p1, p2
    if src_spec.get("kind") == "atom":
        try:
            _, ms = _get_mol_item(wb, src_spec["mol"])
            vis_s = _node_is_visible_label(ms, src_spec["node_id"])
            # If the donor atom carries an explicit LonePair decoration, launch the arrow cleanly from the lone pair!
            lp_hit = None
            for dec in getattr(ms, "_decorations", ()) or ():
                if str(dec.get("symbol_type", "")).lower() == "lonepair":
                    lx_d, ly_d = float(dec.get("x", 0.0)), float(dec.get("y", 0.0))
                    if math.hypot(lx_d - p1[0], ly_d - p1[1]) <= 0.85 * bl:
                        lp_hit = (lx_d, ly_d)
                        break
            if lp_hit is not None:
                ldx, ldy = lp_hit[0] - p1[0], lp_hit[1] - p1[1]
                ll = max(1e-4, math.hypot(ldx, ldy))
                sp1 = (lp_hit[0] + (ldx / ll) * (0.20 * bl), lp_hit[1] + (ldy / ll) * (0.20 * bl))
            else:
                off_s = min(dist * 0.24, (0.42 if vis_s else 0.22) * bl)
                sp1 = (p1[0] + ux_c * off_s, p1[1] + uy_c * off_s)
                if vis_s and hasattr(ms, "atom_ink_bbox"):
                    ib = ms.atom_ink_bbox(src_spec["node_id"])
                    if ib is not None and (ib[0] - 2.0 <= sp1[0] <= ib[2] + 2.0 and ib[1] - 2.0 <= sp1[1] <= ib[3] + 2.0):
                        # Push outside full multi-char label (e.g. OH / NH2)
                        need_x = (ib[2] + 3.0 - p1[0]) / ux_c if ux_c > 0.2 else ((ib[0] - 3.0 - p1[0]) / ux_c if ux_c < -0.2 else off_s)
                        sp1 = (p1[0] + ux_c * min(dist * 0.36, max(off_s, need_x)), p1[1] + uy_c * min(dist * 0.36, max(off_s, need_x)))
        except Exception:
            off_s = min(dist * 0.24, 0.42 * bl)
            sp1 = (p1[0] + ux_c * off_s, p1[1] + uy_c * off_s)
    elif src_spec.get("kind") == "bond":
        try:
            _, ms = _get_mol_item(wb, src_spec["mol"])
            pu = (float(ms._nodes[src_spec["u"]]["x"]), float(ms._nodes[src_spec["u"]]["y"]))
            pv = (float(ms._nodes[src_spec["v"]]["x"]), float(ms._nodes[src_spec["v"]]["y"]))
            n_s = _pick_steric_open_normal(wb, src_spec["mol"], pu, pv, exclude_nids=(src_spec["u"], src_spec["v"]))
            # Bias tail slightly toward target side of bond normal
            if (n_s[0] * ux_c + n_s[1] * uy_c) < -0.25:
                n_s = (-n_s[0], -n_s[1])
            off_b = min(dist * 0.16, 0.22 * bl)
            sp1 = (p1[0] + n_s[0] * off_b, p1[1] + n_s[1] * off_b)
        except Exception:
            pass

    if dst_spec.get("kind") == "atom":
        try:
            _, md = _get_mol_item(wb, dst_spec["mol"])
            vis_d = _node_is_visible_label(md, dst_spec["node_id"])
        except Exception:
            vis_d = True
        off_d = min(dist * 0.26, (0.44 if vis_d else 0.24) * bl)
        sp2 = (p2[0] - ux_c * off_d, p2[1] - uy_c * off_d)

    eff_chord = max(math.hypot(sp2[0] - sp1[0], sp2[1] - sp1[1]), 1e-3)
    if bend_bl is not None:
        final_bend = float(bend_bl) * bl
    else:
        base_bend = max(3.6, min(eff_chord * 0.34, bl * 0.72))
        final_bend = _compute_detour_bend(wb, sp1, sp2, default_bend_pt=base_bend) if auto_detour else base_bend
        max_safe = max(4.0, eff_chord * 0.38)
        if abs(final_bend) > max_safe:
            final_bend = math.copysign(max_safe, final_bend)
    return sp1, sp2, final_bend


def attach_curved_arrow(
    wb: Canvas,
    source_ref: Union[str, Dict[str, Any]],
    target_ref: Union[str, Dict[str, Any]],
    *,
    electrons: int = 2,
    bend_bl: Optional[float] = None,
    auto_detour: bool = True,
    color: str = "#1D4ED8",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Create a chemically anchored electron-pushing arrow (electrons=2 full, electrons=1 fishhook half-arrow)."""
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    p1, src_spec = _resolve_chemical_anchor_pt(wb, source_ref)
    p2, dst_spec = _resolve_chemical_anchor_pt(wb, target_ref)

    sp1, sp2, final_bend = _compute_electron_push_geometry(
        wb, src_spec, dst_spec, p1, p2, bl, bend_bl=bend_bl, auto_detour=auto_detour
    )

    style = "half" if int(electrons) == 1 else "full"
    aname = name or f"push_{uuid.uuid4().hex[:6]}"
    wb.curved_arrow(sp1, sp2, style=style, bend=final_bend, color=color, name=aname)

    meta_list = wb.metadata.setdefault("attached_push_arrows", [])
    meta_list = [m for m in meta_list if m.get("name") != aname]
    meta_list.append(
        {
            "name": aname,
            "source": src_spec,
            "target": dst_spec,
            "electrons": int(electrons),
            "bend_bl": float(bend_bl) if bend_bl is not None else None,
            "bend_pt": round(final_bend, 2),
            "color": color,
        }
    )
    wb.metadata["attached_push_arrows"] = meta_list

    return {
        "ok": True,
        "name": aname,
        "electrons": int(electrons),
        "head_style": style,
        "source": src_spec,
        "target": dst_spec,
        "bend_bl": round(final_bend / bl, 3),
    }


def sync_attached_arrows(wb: Canvas) -> int:
    """Re-anchor all chemically attached electron-pushing arrows after molecules move or undergo surgical edits."""
    specs = wb.metadata.get("attached_push_arrows")
    if not isinstance(specs, list) or not specs:
        return 0
    updated = 0
    by_name = {it.name: it for it in wb._items}
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    for sp in specs:
        aname = sp.get("name")
        it = by_name.get(aname)
        if it is None or it.kind != "curved_arrow" or _is_locked(it):
            continue
        try:
            src_spec = sp["source"]
            dst_spec = sp["target"]
            p1, _ = _resolve_chemical_anchor_pt(wb, _spec_to_ref(src_spec))
            p2, _ = _resolve_chemical_anchor_pt(wb, _spec_to_ref(dst_spec))
            sp1, sp2, final_bend = _compute_electron_push_geometry(
                wb, src_spec, dst_spec, p1, p2, bl, bend_bl=sp.get("bend_bl"), auto_detour=True
            )
            # Reconstruct curved arrow cleanly in-place while preserving explicit style overrides
            idx = wb._items.index(it)
            wb._items.pop(idx)
            wb._named.pop(aname, None)
            style = "half" if int(sp.get("electrons", 2)) == 1 else "full"
            wb.curved_arrow(
                sp1,
                sp2,
                style=style,
                bend=final_bend,
                color=getattr(it, "color", sp.get("color", "#1D4ED8")),
                line_width=getattr(it, "line_width", None),
                head_size=getattr(it, "head_size", None),
                name=aname,
            )
            new_it = wb._items.pop()
            wb._items.insert(idx, new_it)
            updated += 1
        except Exception:
            continue
    return updated


def _spec_to_ref(spec: Dict[str, Any]) -> Dict[str, Any]:
    k = spec.get("kind", "atom")
    if k in ("atom", "lp"):
        return {"mol": spec["mol"], "kind": k, "target": spec["node_id"]}
    return {"mol": spec["mol"], "kind": k, "target": f"{spec['u']}-{spec['v']}"}


def add_ts_partial_bond(
    wb: Canvas,
    mol_name: str,
    u_ref: Union[int, str],
    v_ref: Union[int, str],
    *,
    add_dagger: bool = True,
    add_brackets: bool = False,
    color: str = "#000000",
) -> Dict[str, Any]:
    """Create a dashed forming/breaking transition-state partial bond plus optional TS dagger (‡) or TS bracket."""
    res = set_special_bond(wb, mol_name, u_ref, v_ref, kind="dashed", color=color)
    extra_items: List[str] = []
    if add_brackets:
        bname = f"{mol_name}_ts_bracket"
        wb._items = [x for x in wb._items if x.name != bname]
        wb.bracket(wb.get(mol_name), charge="‡", color=color, name=bname)
        extra_items.append(bname)
    elif add_dagger:
        bx0, by0, bx1, by1 = wb.get(mol_name).bbox
        bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
        dname = f"{mol_name}_ts_dagger"
        wb._items = [x for x in wb._items if x.name != dname]
        wb.text("‡", at=(bx1 + bl * 0.25, by0 + bl * 0.15), name=dname, size=max(12.0, float(wb.label_size or 14.0)), color=color)
        extra_items.append(dname)
    return {**res, "ts_partial_bond": True, "extra_items": extra_items}


# ---------------------------------------------------------------------------
# 5. Canvas Overlay Ghost Proposals & Confirmation State Machine
# ---------------------------------------------------------------------------

def propose_overlay(
    wb: Canvas,
    proposals: Sequence[Dict[str, Any]],
    *,
    replace: bool = False,
) -> Dict[str, Any]:
    """Project translucent preview ghosts / A-B candidate highlights onto the canvas awaiting human confirmation.

    Each proposal dict may contain:
      - id (optional, auto-generated)
      - group (optional mutual-exclusion group id, e.g. 'cf3_site_choice')
      - title (plain-language short label, e.g. '左侧苯环对位加 CF3')
      - target_mol (optional molecule name)
      - anchor_bl ([x_bl, y_bl] where the green ghost/badge is projected; auto-resolved if target_mol + atom_ref given)
      - preview_label (text shown inside the ghost bubble, e.g. '+ CF3')
      - action (dict executed upon accept_proposal, e.g. {'op': 'grow_substituent', 'mol': 'm1', 'atom_ref': 'para', 'group': 'CF3'})
    """
    existing = [] if replace else list(wb.metadata.get("pending_proposals") or [])
    added: List[Dict[str, Any]] = []
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)

    for idx, raw in enumerate(proposals):
        pid = str(raw.get("id") or f"prop_{uuid.uuid4().hex[:6]}")
        act = dict(raw.get("action") or {})
        anchor_bl = raw.get("anchor_bl")
        target_mol = raw.get("target_mol") or act.get("mol") or act.get("mol_name")

        # Auto-resolve anchor_bl from target_mol + atom_ref if omitted
        if anchor_bl is None and target_mol and ("atom_ref" in raw or "atom_ref" in act):
            try:
                it, mol = _get_mol_item(wb, str(target_mol))
                nid = _resolve_atom_ref(wb, it, mol, raw.get("atom_ref", act.get("atom_ref")))
                nd = mol._nodes[nid]
                anchor_bl = [round(float(nd["x"]) / bl, 3), round(float(nd["y"]) / bl, 3)]
            except Exception:
                anchor_bl = [0.0, 0.0]

        entry = {
            "id": pid,
            "group": str(raw.get("group") or "default"),
            "badge": str(raw.get("badge") or chr(ord("A") + (idx % 26))),
            "title": str(raw.get("title") or raw.get("preview_label") or f"候选方案 {idx + 1}"),
            "preview_label": str(raw.get("preview_label") or raw.get("title") or ""),
            "target_mol": target_mol,
            "anchor_bl": list(anchor_bl) if anchor_bl is not None else [0.0, 0.0],
            "action": act,
            "status": "pending",
        }
        existing = [p for p in existing if p.get("id") != pid]
        existing.append(entry)
        added.append(entry)

    wb.metadata["pending_proposals"] = existing
    return {"ok": True, "added": added, "pending_count": sum(1 for p in existing if p.get("status") == "pending")}


def list_proposals(wb: Canvas, *, pending_only: bool = True) -> List[Dict[str, Any]]:
    raw = list(wb.metadata.get("pending_proposals") or [])
    if pending_only:
        return [p for p in raw if p.get("status", "pending") == "pending"]
    return raw


def _execute_proposal_action(wb: Canvas, action: Dict[str, Any]) -> Dict[str, Any]:
    op = str(action.get("op") or "").strip().lower()
    if not op:
        return {"ok": True, "note": "Marker-only confirmation accepted."}
    if op == "grow_substituent":
        return grow_substituent(
            wb,
            str(action["mol"]),
            action["atom_ref"],
            str(action["group"]),
            bond_type=str(action.get("bond_type", "single")),
            angle_deg=action.get("angle_deg"),
            color=action.get("color"),
            expand=bool(action.get("expand", False)),
        )
    if op == "batch_modify_sites":
        return batch_modify_sites(
            wb,
            str(action["mol"]),
            default_group=action.get("default_group"),
            target_pattern=str(action.get("target_pattern", "OH")),
            exceptions=action.get("exceptions"),
            replacements=action.get("replacements"),
            color=action.get("color"),
        )
    if op == "expand_abbreviation":
        from .surgical import expand_abbreviation

        return expand_abbreviation(wb, str(action["mol"]), action["atom_ref"])
    if op == "contract_group":
        from .surgical import contract_group

        return contract_group(wb, str(action["mol"]), action["atom_refs"], alias=action.get("alias"))
    if op == "move":
        bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
        wb.move(str(action["name"]), dx=float(action.get("dx_bl", 0.0)) * bl, dy=float(action.get("dy_bl", 0.0)) * bl)
        sync_attached_arrows(wb)
        return {"ok": True, "moved": action["name"]}
    if op == "auto_reflow":
        return auto_reflow_overlaps(wb, respect_locked=True)
    if op == "ripple_shift":
        return ripple_shift(wb, str(action["anchor"]), dx_bl=action.get("dx_bl"))
    if op == "attach_curved_arrow":
        return attach_curved_arrow(
            wb,
            action["source"],
            action["target"],
            electrons=int(action.get("electrons", 2)),
            color=str(action.get("color", "#1D4ED8")),
        )
    raise ValueError(f"Unsupported proposal action op: '{op}'")


def accept_proposal(wb: Canvas, proposal_id: str) -> Dict[str, Any]:
    """Commit a pending ghost proposal onto the live canvas and dismiss sibling mutually exclusive proposals."""
    props = list(wb.metadata.get("pending_proposals") or [])
    target = next((p for p in props if p.get("id") == proposal_id and p.get("status", "pending") == "pending"), None)
    if target is None:
        raise KeyError(f"Pending proposal '{proposal_id}' not found.")

    exec_res = _execute_proposal_action(wb, dict(target.get("action") or {}))
    grp = target.get("group")
    remaining: List[Dict[str, Any]] = []
    for p in props:
        if p.get("id") == proposal_id:
            continue
        if grp and p.get("group") == grp:
            continue
        remaining.append(p)
    wb.metadata["pending_proposals"] = remaining
    return {"ok": True, "accepted_id": proposal_id, "result": exec_res, "pending_count": len(remaining)}


def reject_proposal(wb: Canvas, proposal_id: Optional[str] = None) -> Dict[str, Any]:
    """Dismiss one pending ghost proposal (or all pending proposals if proposal_id is None)."""
    props = list(wb.metadata.get("pending_proposals") or [])
    if proposal_id is None:
        n = len(props)
        wb.metadata["pending_proposals"] = []
        return {"ok": True, "dismissed_count": n, "pending_count": 0}
    new_props = [p for p in props if p.get("id") != proposal_id]
    wb.metadata["pending_proposals"] = new_props
    return {"ok": True, "dismissed_id": proposal_id, "pending_count": len(new_props)}
