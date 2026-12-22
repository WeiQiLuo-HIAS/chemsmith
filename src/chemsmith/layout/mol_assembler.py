"""Rigid-body scaffold assembler and hybrid sugar-aglycone stitcher."""

from __future__ import annotations

from collections import OrderedDict
import copy
import json
import math
import re
from typing import Any, Dict, List, Optional, Set, Tuple

from rdkit import Chem

from ..core.ir import AtomIR, BondIR, ChemIR, DisplayIntent, StereoIR, _element_z, ir_to_rdkit
from ..packs import PackBundle, load_packs
from ..scaffolds import ExocyclicSite, LockedSubgraph, ScaffoldMatch, default_scaffold_registry
from ..scaffolds.generic_coordgen import _enforce_sp_alkyne_collinearity, layout_subgraph_coordgen
from ..superatom import (
    AbbreviationRegistry,
    FoldedSuperatom,
    build_fragment_subgraph,
    default_abbreviation_registry,
    expand_abbreviate_exclude,
    fold_superatoms,
)
from .energy import (
    BridgeSpec,
    ExoPrior,
    build_priors_for_locked,
    collect_label_rects,
    dist_pt as _dist_pt,
    estimate_label_rect as _estimate_label_rect,
    evaluate_layout_energy,
    is_collinear_with_ring,
    label_hits_graph as _label_hits_graph,
    pt_seg_dist as _pt_seg_dist,
    rects_clearance as _rects_clearance,
    relax_peripheral_energy,
    ring_ext_angles,
    rot_xy as _rot_xy,
    seg_intersect as _seg_intersect,
)
from .models import (
    AssembledMolecule,
    AtomHaloGraphic,
    _expand_subgraph_selector,
    _resolve_color_idx,
)


def _resolve_hint_atom(
    key: Any,
    ir: ChemIR,
    scaffold_hits: List[Tuple[Any, ScaffoldMatch]],
    coords: Dict[str, Tuple[float, float]],
    extra_display_h: Dict[str, Dict[str, Any]],
) -> Optional[str]:
    k = str(key or "").strip()
    if not k:
        return None
    if k in coords:
        return k
    if k == "anomeric_h" and extra_display_h:
        return next(iter(extra_display_h.keys()))
    for _, m in scaffold_hits:
        if k in m.atom_map and m.atom_map[k] in coords:
            return m.atom_map[k]
    for a in ir.atoms:
        if a.id in coords and (a.label == k or a.id.endswith(f"_{k}") or a.id.endswith(f".{k}")):
            return a.id
    elem_hits = [a.id for a in ir.atoms if a.id in coords and a.element == k]
    if len(elem_hits) == 1:
        return elem_hits[0]
    return None


def _orient_unspecified_imines_outward(
    *,
    coords: Dict[str, Tuple[float, float]],
    ir: ChemIR,
    scaffold_hits: List[Tuple[Any, ScaffoldMatch]],
    adj_kept: Dict[str, List[str]],
    kept_ids: Set[str],
    superatoms: Dict[str, FoldedSuperatom],
    bond_pairs_all: List[Tuple[str, str]],
    crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]],
    bond_len: float,
    label_size: float,
) -> None:
    """Prefer outward anti (E) conformation for unspecified acyclic exocyclic imines (e.g. PTFAI -OC(=NPh)CF3)."""
    explicit_db_pairs: Set[frozenset[str]] = {
        frozenset((st.atoms[1], st.atoms[2]))
        for st in ir.stereo
        if st.kind == "double_bond" and len(st.atoms) >= 4 and st.value in ("E", "Z")
    }
    core_all: Set[str] = set()
    scaffold_centroids: List[Tuple[Set[str], Tuple[float, float]]] = []
    for _, m in scaffold_hits:
        cids = set(m.core_atom_ids)
        core_all |= cids
        c_pts = [coords[a] for a in cids if a in coords]
        if c_pts:
            scaffold_centroids.append(
                (cids, (sum(p[0] for p in c_pts) / len(c_pts), sum(p[1] for p in c_pts) / len(c_pts)))
            )

    b_ord_map: Dict[Tuple[str, str], float] = {}
    for b in ir.bonds:
        if b.kind in ("hbond", "ionic", "dative"):
            continue
        bo = float(b.order or 1.0)
        b_ord_map[(b.a, b.b)] = bo
        b_ord_map[(b.b, b.a)] = bo

    known_cross = {
        tuple(sorted((tuple(sorted(p1)), tuple(sorted(p2)))))
        for p1, p2 in crossing_pairs
    }

    for n_id in sorted(kept_ids):
        if n_id not in coords or n_id in core_all or n_id in superatoms:
            continue
        air_n = ir.atom_by_id(n_id)
        if air_n.element != "N" or air_n.charge != 0:
            continue
        n_nbs = [x for x in adj_kept.get(n_id, []) if x in coords]
        if len(n_nbs) != 2:
            continue
        b0 = b_ord_map.get((n_id, n_nbs[0]), 1.0)
        b1 = b_ord_map.get((n_id, n_nbs[1]), 1.0)
        if abs(b0 - 2.0) < 0.2 and abs(b1 - 1.0) < 0.2:
            c_id, r_id = n_nbs[0], n_nbs[1]
        elif abs(b1 - 2.0) < 0.2 and abs(b0 - 1.0) < 0.2:
            c_id, r_id = n_nbs[1], n_nbs[0]
        else:
            continue
        if c_id in core_all or c_id in superatoms or ir.atom_by_id(c_id).element != "C":
            continue
        if frozenset((c_id, n_id)) in explicit_db_pairs:
            continue

        # Collect acyclic R subtree attached to N avoiding C=N
        sub_r: Set[str] = set()
        q_r = [r_id]
        cyclic_r = False
        while q_r:
            cur = q_r.pop()
            if cur in sub_r:
                continue
            sub_r.add(cur)
            for nb in adj_kept.get(cur, []):
                if cur == r_id and nb == n_id:
                    continue
                if nb in (n_id, c_id):
                    cyclic_r = True
                    break
                if nb not in sub_r and nb in coords:
                    q_r.append(nb)
            if cyclic_r:
                break
        if cyclic_r or not sub_r or (sub_r & core_all):
            continue

        # Identify parent neighbor of C leading toward scaffold core (or O/S/N anchor like -O-C(=NPh)CF3)
        p_id: Optional[str] = None
        parent_centroid: Optional[Tuple[float, float]] = None
        if core_all:
            bfs_prev: Dict[str, Optional[str]] = {c: None for c in core_all if c in coords}
            bfs_root: Dict[str, str] = {c: c for c in core_all if c in coords}
            q_c = list(bfs_prev.keys())
            while q_c:
                cur = q_c.pop(0)
                if cur == c_id:
                    p_id = bfs_prev[cur]
                    root_c = bfs_root[cur]
                    for cids_s, cent_s in scaffold_centroids:
                        if root_c in cids_s:
                            parent_centroid = cent_s
                            break
                    break
                for nb in adj_kept.get(cur, []):
                    if nb == n_id or nb in sub_r:
                        continue
                    if nb not in bfs_prev and nb in coords:
                        bfs_prev[nb] = cur
                        bfs_root[nb] = bfs_root[cur]
                        q_c.append(nb)
        if p_id is None:
            c_others = [nb for nb in adj_kept.get(c_id, []) if nb != n_id and nb in coords and nb not in sub_r]
            het_others = [nb for nb in c_others if ir.atom_by_id(nb).element in ("O", "S", "N")]
            if len(het_others) == 1:
                p_id = het_others[0]
        if p_id is None or p_id not in coords:
            continue

        px, py = coords[p_id]
        cx, cy = coords[c_id]
        nx, ny = coords[n_id]
        rx, ry = coords[r_id]
        pc_len = math.hypot(cx - px, cy - py)
        if pc_len < 1e-4:
            continue
        u_pc = ((cx - px) / pc_len, (cy - py) / pc_len)
        ang_cn = math.atan2(ny - cy, nx - cx)
        ang_cur = math.atan2(ry - ny, rx - nx)
        rel = ((ang_cur - ang_cn + math.pi) % (2.0 * math.pi)) - math.pi
        if abs(rel) < math.radians(15.0) or abs(rel) > math.radians(165.0):
            continue
        ang_alt = ang_cn - rel
        delta = ang_alt - ang_cur

        orig_sub = {k: coords[k] for k in sub_r}
        alt_sub = {
            k: (
                nx + _rot_xy((orig_sub[k][0] - nx, orig_sub[k][1] - ny), delta)[0],
                ny + _rot_xy((orig_sub[k][0] - nx, orig_sub[k][1] - ny), delta)[1],
            )
            for k in sub_r
        }

        non_sub = [k for k in coords if k not in sub_r]
        sub_bonds = [(a, b) for a, b in bond_pairs_all if a in sub_r or b in sub_r]
        ext_bonds = [(a, b) for a, b in bond_pairs_all if a not in sub_r and b not in sub_r]

        u_ring: Optional[Tuple[float, float]] = None
        if parent_centroid is not None:
            rdx, rdy = nx - parent_centroid[0], ny - parent_centroid[1]
            rln = math.hypot(rdx, rdy)
            if rln > 1e-4:
                u_ring = (rdx / rln, rdy / rln)

        def _eval_pose(pose_sub: Dict[str, Tuple[float, float]], ang_cand: float) -> Tuple[bool, int, float, float]:
            merged = {**coords, **pose_sub}
            min_clr = float("inf")
            for ka in sub_r:
                pa = merged[ka]
                nbs_a = set(adj_kept.get(ka, ()))
                for kb in non_sub:
                    if kb in nbs_a:
                        continue
                    d_ab = _dist_pt(pa, merged[kb])
                    if d_ab < min_clr:
                        min_clr = d_ab
            cross_cnt = 0
            for a1, b1 in sub_bonds:
                if a1 not in merged or b1 not in merged:
                    continue
                for a2, b2 in ext_bonds:
                    if {a1, b1} & {a2, b2} or a2 not in merged or b2 not in merged:
                        continue
                    pair_k = tuple(sorted((tuple(sorted((a1, b1))), tuple(sorted((a2, b2))))))
                    if pair_k in known_cross:
                        continue
                    if _seg_intersect(merged[a1], merged[b1], merged[a2], merged[b2]):
                        cross_cnt += 1
            lbl_hits = 0
            all_boxes = collect_label_rects(merged, ir, adj_kept, superatoms, label_size=label_size)
            for oid, otxt, obx in all_boxes:
                if len(otxt) >= 2 and (oid in sub_r or _label_hits_graph(obx, oid, merged, sub_bonds, pad=1.5)):
                    if _label_hits_graph(obx, oid, merged, bond_pairs_all, pad=1.5):
                        lbl_hits += 1
            clean = (cross_cnt == 0 and lbl_hits == 0 and min_clr >= 0.58 * bond_len)
            u_nr = (math.cos(ang_cand), math.sin(ang_cand))
            dot_anti = u_nr[0] * u_pc[0] + u_nr[1] * u_pc[1]
            dot_ring = (u_nr[0] * u_ring[0] + u_nr[1] * u_ring[1]) if u_ring is not None else 0.0
            out_score = dot_anti + 0.45 * dot_ring
            return clean, cross_cnt, min_clr, out_score

        orig_clean, orig_cross, orig_clr, orig_out = _eval_pose(orig_sub, ang_cur)
        alt_clean, alt_cross, alt_clr, alt_out = _eval_pose(alt_sub, ang_alt)

        if (alt_clean and not orig_clean) or (alt_clean and orig_clean and alt_out > orig_out + 0.15):
            coords.update(alt_sub)
        elif (not orig_clean) and (alt_cross < orig_cross or (alt_cross == orig_cross and alt_clr > orig_clr + 0.10 * bond_len)):
            coords.update(alt_sub)


def _orient_abz_alkyne_dir(
    *,
    alkyne_dir: str,
    coords: Dict[str, Tuple[float, float]],
    ir: ChemIR,
    scaffold_hits: List[Tuple[Any, ScaffoldMatch]],
    adj_kept: Dict[str, List[str]],
    kept_ids: Set[str],
    superatoms: Dict[str, FoldedSuperatom],
    bond_pairs_all: List[Tuple[str, str]],
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]],
    crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]],
    bond_len: float,
    label_size: float,
) -> None:
    """Orient unfolded ortho-alkynylbenzoate (ABz) esters so C#CR points UP or DOWN relative to the phenyl ring."""
    alk_dir = str(alkyne_dir or "auto").strip().lower()
    if alk_dir not in ("up", "down"):
        return

    core_all: Set[str] = set()
    for _, m in scaffold_hits:
        core_all |= set(m.core_atom_ids)

    b_ord_map: Dict[Tuple[str, str], float] = {}
    for b in ir.bonds:
        if b.kind in ("hbond", "ionic", "dative"):
            continue
        bo = float(b.order or 1.0)
        b_ord_map[(b.a, b.b)] = bo
        b_ord_map[(b.b, b.a)] = bo

    known_cross = {
        tuple(sorted((tuple(sorted(p1)), tuple(sorted(p2)))))
        for p1, p2 in crossing_pairs
    }
    chiral_atoms = {
        st.atoms[0]
        for st in ir.stereo
        if st.kind == "tetrahedral" and st.atoms and st.value in ("R", "S")
    }

    def _collect_sub(start: str, blocked: str) -> Optional[Set[str]]:
        sub: Set[str] = set()
        q = [start]
        while q:
            cur = q.pop()
            if cur in sub:
                continue
            if cur in core_all:
                return None
            sub.add(cur)
            for nb in adj_kept.get(cur, ()):
                if cur == start and nb == blocked:
                    continue
                if nb == blocked:
                    return None
                if nb not in sub and nb in coords:
                    q.append(nb)
        return sub

    def _is_achiral(sub: Set[str]) -> bool:
        if sub & chiral_atoms:
            return False
        for (a_k, b_k), bs_v in bond_styles.items():
            if (a_k in sub or b_k in sub) and "wedge" in str(bs_v.get("display", "")).lower():
                return False
        return True

    def _find_aryl_six_ring(c_ipso: str, blocked: str) -> Optional[List[str]]:
        # DFS 6-atom all-carbon cycle containing c_ipso with >= 2 double/aromatic bonds
        found: Optional[List[str]] = None

        def _dfs(path: List[str]) -> None:
            nonlocal found
            if found is not None:
                return
            cur = path[-1]
            if len(path) == 6:
                if c_ipso in adj_kept.get(cur, ()):
                    dbl_cnt = sum(
                        1
                        for k in range(6)
                        if b_ord_map.get((path[k], path[(k + 1) % 6]), 1.0) >= 1.4
                    )
                    if dbl_cnt >= 2:
                        found = list(path)
                return
            for nb in adj_kept.get(cur, ()):
                if nb == blocked or nb in path or nb not in coords or nb in core_all or nb in superatoms:
                    continue
                if ir.atom_by_id(nb).element != "C":
                    continue
                _dfs(path + [nb])

        _dfs([c_ipso])
        return found

    def _reflect_map(src: Dict[str, Tuple[float, float]], keys: Set[str], p0: Tuple[float, float], p1: Tuple[float, float]) -> Dict[str, Tuple[float, float]]:
        vx, vy = p1[0] - p0[0], p1[1] - p0[1]
        ln = math.hypot(vx, vy)
        if ln < 1e-6:
            return dict(src)
        ux, uy = vx / ln, vy / ln
        out = dict(src)
        for k in keys:
            dx_k, dy_k = src[k][0] - p0[0], src[k][1] - p0[1]
            dp = dx_k * ux + dy_k * uy
            out[k] = (p0[0] + 2.0 * dp * ux - dx_k, p0[1] + 2.0 * dp * uy - dy_k)
        return out

    def _rotate_map(src: Dict[str, Tuple[float, float]], pivot: Tuple[float, float], rad: float) -> Dict[str, Tuple[float, float]]:
        return {
            k: (
                pivot[0] + _rot_xy((xy[0] - pivot[0], xy[1] - pivot[1]), rad)[0],
                pivot[1] + _rot_xy((xy[0] - pivot[0], xy[1] - pivot[1]), rad)[1],
            )
            for k, xy in src.items()
        }

    for c_acyl in sorted(kept_ids):
        if c_acyl not in coords or c_acyl in core_all or c_acyl in superatoms:
            continue
        if ir.atom_by_id(c_acyl).element != "C":
            continue
        nbs_c = [n for n in adj_kept.get(c_acyl, ()) if n in coords]
        if len(nbs_c) != 3:
            continue
        o_dbls = [
            n for n in nbs_c
            if n not in superatoms
            and ir.atom_by_id(n).element == "O"
            and abs(b_ord_map.get((c_acyl, n), 1.0) - 2.0) < 0.2
            and len(adj_kept.get(n, ())) == 1
        ]
        o_ests = [
            n for n in nbs_c
            if n not in superatoms
            and ir.atom_by_id(n).element == "O"
            and abs(b_ord_map.get((c_acyl, n), 1.0) - 1.0) < 0.2
            and len(adj_kept.get(n, ())) == 2
        ]
        c_ipsos = [
            n for n in nbs_c
            if n not in superatoms
            and ir.atom_by_id(n).element == "C"
            and abs(b_ord_map.get((c_acyl, n), 1.0) - 1.0) < 0.2
        ]
        if len(o_dbls) != 1 or len(o_ests) != 1 or len(c_ipsos) != 1:
            continue
        o_est = o_ests[0]
        c_ipso = c_ipsos[0]

        ph_ring = _find_aryl_six_ring(c_ipso, c_acyl)
        if ph_ring is None:
            continue
        ph_set = set(ph_ring)
        # Look for ortho-alkyne C_ortho - C_alk1 # C_alk2
        ortho_alk: Optional[Tuple[str, str, str]] = None
        for c_o in (ph_ring[1], ph_ring[5]):
            for nb_o in adj_kept.get(c_o, ()):
                if nb_o in ph_set or nb_o not in coords or nb_o in superatoms:
                    continue
                if ir.atom_by_id(nb_o).element != "C":
                    continue
                for nb_a in adj_kept.get(nb_o, ()):
                    if nb_a != c_o and nb_a in coords and b_ord_map.get((nb_o, nb_a), 1.0) >= 2.8:
                        ortho_alk = (c_o, nb_o, nb_a)
                        break
                if ortho_alk is not None:
                    break
            if ortho_alk is not None:
                break
        if ortho_alk is None:
            continue
        _, c_alk1, c_alk2 = ortho_alk

        aryl_sub = _collect_sub(c_ipso, c_acyl)
        ester_sub = _collect_sub(c_acyl, o_est)
        if aryl_sub is None or ester_sub is None:
            continue
        aryl_ach = _is_achiral(aryl_sub)
        ester_ach = _is_achiral(ester_sub)

        orig_est = {k: coords[k] for k in ester_sub}
        cands: List[Tuple[int, Dict[str, Tuple[float, float]]]] = [(0, orig_est)]
        if aryl_ach:
            cands.append((1, _reflect_map(orig_est, aryl_sub, orig_est[c_acyl], orig_est[c_ipso])))
        if ester_ach:
            swapped = _reflect_map(orig_est, ester_sub, coords[o_est], orig_est[c_acyl])
            cands.append((2, swapped))
            if aryl_ach:
                cands.append((2, _reflect_map(swapped, aryl_sub, swapped[c_acyl], swapped[c_ipso])))
        if o_est not in core_all:
            p_donor_id = next((n for n in adj_kept.get(o_est, ()) if n != c_acyl and n in coords), None)
            p_o = coords[o_est]
            for deg in (-120.0, 120.0, -60.0, 60.0):
                rot_e = _rotate_map(orig_est, p_o, math.radians(deg))
                if p_donor_id is not None:
                    v1x, v1y = coords[p_donor_id][0] - p_o[0], coords[p_donor_id][1] - p_o[1]
                    v2x, v2y = rot_e[c_acyl][0] - p_o[0], rot_e[c_acyl][1] - p_o[1]
                    n1 = math.hypot(v1x, v1y) or 1.0
                    n2 = math.hypot(v2x, v2y) or 1.0
                    bend_d = math.degrees(math.acos(max(-1.0, min(1.0, (v1x * v2x + v1y * v2y) / (n1 * n2)))))
                    if not (95.0 <= bend_d <= 150.0):
                        continue
                cands.append((3, rot_e))
                if aryl_ach:
                    cands.append((3, _reflect_map(rot_e, aryl_sub, rot_e[c_acyl], rot_e[c_ipso])))
                if ester_ach:
                    rot_sw = _reflect_map(rot_e, ester_sub, p_o, rot_e[c_acyl])
                    cands.append((3, rot_sw))
                    if aryl_ach:
                        cands.append((3, _reflect_map(rot_sw, aryl_sub, rot_sw[c_acyl], rot_sw[c_ipso])))

        non_sub = [k for k in coords if k not in ester_sub]
        sub_bonds = [(a, b) for a, b in bond_pairs_all if a in ester_sub or b in ester_sub]
        ext_bonds = [(a, b) for a, b in bond_pairs_all if a not in ester_sub and b not in ester_sub]

        best_pose: Optional[Dict[str, Tuple[float, float]]] = None
        best_key: Optional[Tuple[Any, ...]] = None
        for tier_cost, pose_sub in cands:
            merged = {**coords, **pose_sub}
            min_clr = float("inf")
            for ka in ester_sub:
                pa = merged[ka]
                nbs_a = set(adj_kept.get(ka, ()))
                for kb in non_sub:
                    if kb in nbs_a:
                        continue
                    d_ab = _dist_pt(pa, merged[kb])
                    if d_ab < min_clr:
                        min_clr = d_ab
            cross_cnt = 0
            for a1, b1 in sub_bonds:
                if a1 not in merged or b1 not in merged:
                    continue
                for a2, b2 in ext_bonds:
                    if {a1, b1} & {a2, b2} or a2 not in merged or b2 not in merged:
                        continue
                    pair_k = tuple(sorted((tuple(sorted((a1, b1))), tuple(sorted((a2, b2))))))
                    if pair_k in known_cross:
                        continue
                    if _seg_intersect(merged[a1], merged[b1], merged[a2], merged[b2]):
                        cross_cnt += 1
            lbl_hits = 0
            all_boxes = collect_label_rects(merged, ir, adj_kept, superatoms, label_size=label_size)
            sub_boxes = [(oid, otxt, obx) for oid, otxt, obx in all_boxes if oid in ester_sub]
            ext_boxes = [(oid, otxt, obx) for oid, otxt, obx in all_boxes if oid not in ester_sub]
            for oid, otxt, obx in all_boxes:
                if len(otxt) >= 2 and (oid in ester_sub or _label_hits_graph(obx, oid, merged, sub_bonds, pad=1.5)):
                    if _label_hits_graph(obx, oid, merged, bond_pairs_all, pad=1.5):
                        lbl_hits += 1
            for _, _, b_s in sub_boxes:
                for _, _, b_e in ext_boxes:
                    if _rects_clearance(b_s, b_e) < 0.5:
                        lbl_hits += 1

            clean = (cross_cnt == 0 and lbl_hits == 0 and min_clr >= 0.58 * bond_len)
            y_ph = sum(merged[a][1] for a in ph_ring) / 6.0
            y_alk = 0.5 * (merged[c_alk1][1] + merged[c_alk2][1])
            dir_margin = ((y_ph - y_alk) / bond_len) if alk_dir == "up" else ((y_alk - y_ph) / bond_len)
            dir_ok = dir_margin >= 0.15
            ys_all = [p[1] for p in merged.values()]
            span_y_bl = (max(ys_all) - min(ys_all)) / bond_len
            sc_key = (
                1 if clean else 0,
                1 if dir_ok else 0,
                -cross_cnt,
                -lbl_hits,
                round(-span_y_bl, 2) if dir_ok else round(dir_margin, 2),
                round(dir_margin, 2),
                -tier_cost,
                round(min(min_clr / bond_len, 1.5), 2),
            )
            if best_key is None or sc_key > best_key:
                best_key = sc_key
                best_pose = pose_sub

        if best_pose is not None:
            coords.update(best_pose)


def _apply_face_toward_hints(
    hints: List[Dict[str, Any]],
    coords: Dict[str, Tuple[float, float]],
    ir: ChemIR,
    scaffold_hits: List[Tuple[Any, ScaffoldMatch]],
    adj_kept: Dict[str, List[str]],
    kept_ids: Set[str],
    bond_pairs_all: List[Tuple[str, str]],
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]],
    crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]],
    extra_display_h: Dict[str, Dict[str, Any]],
    bond_len: float,
) -> None:
    """Discrete 1.000-BL dihedral/reflection selector orienting flexible sidechains toward a target atom."""
    core_all: Set[str] = set()
    for _, m in scaffold_hits:
        core_all |= set(m.core_atom_ids)
    if not core_all:
        return
    known_cross = {tuple(sorted((tuple(sorted(p1)), tuple(sorted(p2))))) for p1, p2 in crossing_pairs}
    # Identify ring bonds so we never rotate internal ring bonds as hinges
    single_bonds = {(b.a, b.b): b.order for b in ir.bonds if b.a in kept_ids and b.b in kept_ids}
    sp_atoms_ft = {
        aid_sp
        for b in ir.bonds
        if float(b.order or 1.0) >= 1.5
        for aid_sp in (b.a, b.b)
    }

    for hint in hints:
        if not isinstance(hint, dict):
            continue
        from_id = _resolve_hint_atom(hint.get("from"), ir, scaffold_hits, coords, extra_display_h)
        to_id = _resolve_hint_atom(hint.get("to"), ir, scaffold_hits, coords, extra_display_h)
        if not from_id or not to_id or from_id == to_id or from_id in core_all:
            continue

        # Find shortest path from any core_all atom to from_id
        parent: Dict[str, Optional[str]] = {c: None for c in core_all if c in coords}
        q_p = list(parent.keys())
        found_path: List[str] = []
        while q_p:
            cur = q_p.pop(0)
            if cur == from_id:
                p_walk: Optional[str] = cur
                while p_walk is not None:
                    found_path.append(p_walk)
                    p_walk = parent[p_walk]
                found_path.reverse()
                break
            for nb in adj_kept.get(cur, []):
                if nb not in parent and nb in coords:
                    parent[nb] = cur
                    q_p.append(nb)
        if len(found_path) < 2:
            continue

        # Collect up to 2 acyclic hinge bonds separating from_id subtree from core_all
        hinges: List[Tuple[str, str, Set[str]]] = []
        for idx_p in range(len(found_path) - 1):
            u, v = found_path[idx_p], found_path[idx_p + 1]
            # Check subtree from v avoiding edge (u, v)
            sub: Set[str] = set()
            q_s = [v]
            hits_u = False
            while q_s:
                cs = q_s.pop()
                if cs in sub:
                    continue
                sub.add(cs)
                for nb in adj_kept.get(cs, []):
                    if cs == v and nb == u:
                        continue
                    if nb == u:
                        hits_u = True
                        continue
                    if nb not in sub and nb in coords:
                        q_s.append(nb)
            if (not hits_u) and not (sub & core_all) and 1 <= len(sub) <= 35 and from_id in sub:
                hinges.append((u, v, sub))
                if len(hinges) >= 2:
                    break

        for u, v, sub in hinges:
            px, py = coords[u]
            rx, ry = coords[v]
            # Guard: do not reflect chiral centers carrying wedge/hash displays
            has_stereo_bond = any(
                (a_k in sub or b_k in sub) and ("wedge" in str(bs_d.get("display", "")).lower())
                for (a_k, b_k), bs_d in bond_styles.items()
            )
            cands: List[Dict[str, Tuple[float, float]]] = [{k: coords[k] for k in sub}]
            if not has_stereo_bond:
                vx, vy = rx - px, ry - py
                ln_uv = math.hypot(vx, vy) or 1.0
                ux, uy = vx / ln_uv, vy / ln_uv
                ref_cand: Dict[str, Tuple[float, float]] = {}
                for k in sub:
                    dx_k, dy_k = coords[k][0] - px, coords[k][1] - py
                    proj = dx_k * ux + dy_k * uy
                    ref_cand[k] = (px + 2.0 * proj * ux - dx_k, py + 2.0 * proj * uy - dy_k)
                cands.append(ref_cand)
            if u not in core_all and u not in sp_atoms_ft and len(adj_kept.get(u, [])) <= 2:
                p_prev = next((n for n in adj_kept.get(u, []) if n != v and n in coords), None)
                for deg in (-120.0, -60.0, 60.0, 120.0, 180.0):
                    rad = math.radians(deg)
                    cr, sr = math.cos(rad), math.sin(rad)
                    rot_c = {
                        k: (px + (coords[k][0] - px) * cr - (coords[k][1] - py) * sr, py + (coords[k][0] - px) * sr + (coords[k][1] - py) * cr)
                        for k in sub
                    }
                    if p_prev is not None and v in rot_c:
                        v1x, v1y = coords[p_prev][0] - px, coords[p_prev][1] - py
                        v2x, v2y = rot_c[v][0] - px, rot_c[v][1] - py
                        n1 = math.hypot(v1x, v1y) or 1.0
                        n2 = math.hypot(v2x, v2y) or 1.0
                        bend_deg = math.degrees(math.acos(max(-1.0, min(1.0, (v1x * v2x + v1y * v2y) / (n1 * n2)))))
                        if bend_deg > 160.0 or bend_deg < 80.0:
                            continue
                    cands.append(rot_c)

            # Evaluate collision-free distance to target
            non_sub = [k for k in coords if k not in sub]
            tx, ty = coords[to_id]
            best_dist = float("inf")
            best_cand: Optional[Dict[str, Tuple[float, float]]] = None
            sub_bonds = [(a, b) for a, b in bond_pairs_all if a in sub or b in sub]
            ext_bonds = [(a, b) for a, b in bond_pairs_all if a not in sub and b not in sub]

            def _cand_pos(k_id: str, c_dict: Dict[str, Tuple[float, float]]) -> Tuple[float, float]:
                return c_dict[k_id] if k_id in c_dict else coords[k_id]

            def _strict_cross(p1, p2, p3, p4) -> bool:
                den = (p1[0] - p2[0]) * (p3[1] - p4[1]) - (p1[1] - p2[1]) * (p3[0] - p4[0])
                if abs(den) < 1e-8:
                    return False
                t_v = ((p1[0] - p3[0]) * (p3[1] - p4[1]) - (p1[1] - p3[1]) * (p3[0] - p4[0])) / den
                u_v = -((p1[0] - p2[0]) * (p1[1] - p3[1]) - (p1[1] - p2[1]) * (p1[0] - p3[0])) / den
                return 0.02 < t_v < 0.98 and 0.02 < u_v < 0.98

            for cand in cands:
                ok_c = True
                for ka in sub:
                    ax, ay = cand[ka]
                    for kb in non_sub:
                        if kb in adj_kept.get(ka, []):
                            continue
                        bx, by = coords[kb]
                        if math.hypot(ax - bx, ay - by) < 0.55 * bond_len:
                            ok_c = False
                            break
                    if not ok_c:
                        break
                if ok_c:
                    for a1, b1 in sub_bonds:
                        for a2, b2 in ext_bonds:
                            if {a1, b1} & {a2, b2}:
                                continue
                            pair_k = tuple(sorted((tuple(sorted((a1, b1))), tuple(sorted((a2, b2))))))
                            if pair_k in known_cross:
                                continue
                            if _strict_cross(_cand_pos(a1, cand), _cand_pos(b1, cand), coords[a2], coords[b2]):
                                ok_c = False
                                break
                        if not ok_c:
                            break
                if ok_c:
                    d_t = math.hypot(cand[from_id][0] - tx, cand[from_id][1] - ty)
                    if d_t < best_dist:
                        best_dist = d_t
                        best_cand = cand
            if best_cand is not None:
                for k, xy in best_cand.items():
                    coords[k] = xy


_STEREO_FLIP_DISPLAY: Dict[str, str] = {
    "WedgeBegin": "WedgedHashBegin",
    "WedgedHashBegin": "WedgeBegin",
    "WedgeEnd": "WedgedHashEnd",
    "WedgedHashEnd": "WedgeEnd",
    "Hash": "WedgeBegin",
    "Hashed": "WedgeBegin",
    "WedgedHash": "WedgeBegin",
}

_DIRECTION_VECTORS: Dict[str, Tuple[float, float]] = {
    "right": (+1.0, 0.0),
    "arrow": (+1.0, 0.0),
    "left": (-1.0, 0.0),
    "up": (0.0, -1.0),
    "down": (0.0, +1.0),
}

_NON_METAL_ELEMENTS: Set[str] = {
    "H", "C", "N", "O", "F", "P", "S", "Cl", "Se", "Br", "I",
}

_METAL_LABEL_TOKENS: Tuple[str, ...] = (
    "Au", "Pd", "Pt", "Rh", "Ir", "Ru", "Ni", "Cu", "Ag", "Co", "Fe",
    "Zn", "Sn", "Hg", "Mg", "Li", "Mn", "Cr", "Mo", "W", "Ti", "Zr", "Al",
)


def _swap_stereo_display(disp: str) -> str:
    if not disp:
        return disp
    return _STEREO_FLIP_DISPLAY.get(str(disp).strip(), disp)


def _swap_double_position(dp: Optional[str]) -> Optional[str]:
    if not dp:
        return dp
    s = str(dp).strip()
    if s == "Left":
        return "Right"
    if s == "Right":
        return "Left"
    return dp


def _parse_transform_spec(raw_tf: Any) -> Optional[str]:
    if raw_tf is None:
        return None
    s = str(raw_tf).strip().lower().replace("-", "_").replace(" ", "_")
    if not s or s in ("auto", "none", "identity"):
        return None
    return s


def _apply_discrete_transform(
    *,
    transform_name: str,
    coords: Dict[str, Tuple[float, float]],
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]],
    extra_display_h: Dict[str, Dict[str, Any]],
    crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]],
    z_overrides: Dict[Tuple[str, str], int],
) -> Tuple[bool, bool]:
    """Apply a ChemDraw discrete 3D flip, 2D mirror, or discrete rotation in-place.

    Returns (stereo_swapped, double_position_swapped).
    """
    if not coords:
        return False, False
    tf = _parse_transform_spec(transform_name)
    if not tf:
        return False, False

    xs = [p[0] for p in coords.values()]
    ys = [p[1] for p in coords.values()]
    cx = 0.5 * (min(xs) + max(xs))
    cy = 0.5 * (min(ys) + max(ys))

    def _flip_stereo_and_crossings() -> None:
        for bs in bond_styles.values():
            d0 = str(bs.get("display", "") or "")
            if d0:
                bs["display"] = _swap_stereo_display(d0)
        for h_info in extra_display_h.values():
            d0 = str(h_info.get("display", "") or "")
            if d0:
                h_info["display"] = _swap_stereo_display(d0)
        for i_c in range(len(crossing_pairs)):
            p_front, p_rear = crossing_pairs[i_c]
            crossing_pairs[i_c] = (p_rear, p_front)
        for zk in list(z_overrides.keys()):
            z_overrides[zk] = -int(z_overrides[zk])

    def _flip_double_positions() -> None:
        for bs in bond_styles.values():
            if bs.get("double_position"):
                bs["double_position"] = _swap_double_position(bs["double_position"])

    if tf == "rotate_180_h":
        for aid, (x, y) in list(coords.items()):
            coords[aid] = (2.0 * cx - x, y)
        _flip_stereo_and_crossings()
        _flip_double_positions()
        return True, True

    if tf == "rotate_180_v":
        for aid, (x, y) in list(coords.items()):
            coords[aid] = (x, 2.0 * cy - y)
        _flip_stereo_and_crossings()
        _flip_double_positions()
        return True, True

    if tf == "mirror_h":
        for aid, (x, y) in list(coords.items()):
            coords[aid] = (2.0 * cx - x, y)
        _flip_double_positions()
        return False, True

    if tf == "mirror_v":
        for aid, (x, y) in list(coords.items()):
            coords[aid] = (x, 2.0 * cy - y)
        _flip_double_positions()
        return False, True

    m_rot = re.fullmatch(r"rotate_(-?\d+(?:\.\d+)?)", tf)
    if m_rot:
        deg = float(m_rot.group(1))
        if abs(deg % 360.0) > 1e-6:
            rad = math.radians(deg)
            for aid, (x, y) in list(coords.items()):
                rx, ry = _rot_xy((x - cx, y - cy), rad)
                coords[aid] = (cx + rx, cy + ry)
        return False, False

    return False, False


def _parse_face_toward_config(
    raw_ft: Any,
) -> Tuple[Optional[Dict[str, Any]], List[Dict[str, Any]]]:
    """Split DisplayIntent.face_toward into (directional_spec, legacy_from_to_hints)."""
    if not raw_ft:
        return None, []
    dir_spec: Optional[Dict[str, Any]] = None
    legacy_hints: List[Dict[str, Any]] = []

    if isinstance(raw_ft, str):
        d = raw_ft.strip().lower()
        if d in _DIRECTION_VECTORS:
            dir_spec = {"dir": d}
        return dir_spec, legacy_hints

    if isinstance(raw_ft, dict):
        if "from" in raw_ft and "to" in raw_ft and "dir" not in raw_ft and "direction" not in raw_ft:
            legacy_hints.append(dict(raw_ft))
        else:
            d = str(raw_ft.get("dir", raw_ft.get("direction", "")) or "").strip().lower()
            if d in _DIRECTION_VECTORS:
                dir_spec = dict(raw_ft)
                dir_spec["dir"] = d
        return dir_spec, legacy_hints

    if isinstance(raw_ft, (list, tuple)):
        for entry in raw_ft:
            if isinstance(entry, dict):
                if "from" in entry and "to" in entry and "dir" not in entry and "direction" not in entry:
                    legacy_hints.append(dict(entry))
                else:
                    d = str(entry.get("dir", entry.get("direction", "")) or "").strip().lower()
                    if d in _DIRECTION_VECTORS and dir_spec is None:
                        dir_spec = dict(entry)
                        dir_spec["dir"] = d
            elif isinstance(entry, str) and dir_spec is None:
                d = entry.strip().lower()
                if d in _DIRECTION_VECTORS:
                    dir_spec = {"dir": d}
    return dir_spec, legacy_hints


def _resolve_target_atom_selector(
    sel: Any,
    ir: ChemIR,
    coords: Dict[str, Tuple[float, float]],
    scaffold_hits: List[Tuple[Any, ScaffoldMatch]],
    superatoms: Dict[str, FoldedSuperatom],
    extra_display_h: Dict[str, Dict[str, Any]],
) -> Optional[str]:
    if sel is None or isinstance(sel, bool):
        return None
    if isinstance(sel, int):
        if 0 <= sel < len(ir.atoms) and ir.atoms[sel].id in coords:
            return ir.atoms[sel].id
        return None
    s = str(sel).strip()
    if not s:
        return None
    if s.isdigit():
        idx = int(s)
        if 0 <= idx < len(ir.atoms) and ir.atoms[idx].id in coords:
            return ir.atoms[idx].id
    # Direct atom id / scaffold role / label / unique element
    direct = _resolve_hint_atom(s, ir, scaffold_hits, coords, extra_display_h)
    if direct:
        return direct
    # Match superatom label (exact or containing token like "AuPPh3" / "Au")
    s_low = s.lower()
    for sa_id, sa in superatoms.items():
        if sa_id in coords and sa.label.lower() == s_low:
            return sa_id
    for sa_id, sa in superatoms.items():
        if sa_id in coords and s_low in sa.label.lower():
            return sa_id
    # Element match even if multiple (pick first terminal/outermost one)
    el_hits = [a.id for a in ir.atoms if a.id in coords and a.element.lower() == s_low]
    if el_hits:
        return el_hits[0]
    return None


def _find_six_rings_kept(
    kept_ids: Set[str],
    adj_kept: Dict[str, List[str]],
    coords: Dict[str, Tuple[float, float]],
) -> List[List[str]]:
    """Find chordless 6-membered rings within kept_ids for hexagonal grid snapping."""
    rings: List[List[str]] = []
    seen: Set[frozenset[str]] = set()
    nodes = sorted(a for a in kept_ids if a in coords and len(adj_kept.get(a, ())) >= 2)
    adj_sets = {a: set(adj_kept.get(a, ())) for a in nodes}

    def _dfs(start: str, path: List[str]) -> None:
        cur = path[-1]
        if len(path) == 6:
            if start in adj_sets.get(cur, ()):
                fset = frozenset(path)
                if fset in seen:
                    return
                for i_c in range(6):
                    u_c = path[i_c]
                    prev_c = path[(i_c - 1) % 6]
                    next_c = path[(i_c + 1) % 6]
                    if any(nb in fset and nb not in (prev_c, next_c) for nb in adj_sets.get(u_c, ())):
                        return
                seen.add(fset)
                rings.append(list(path))
            return
        for nb in adj_kept.get(cur, ()):
            if nb in adj_sets and nb not in path and nb >= start:
                _dfs(start, path + [nb])

    for nid in nodes:
        _dfs(nid, [nid])
    return rings


def _detect_reactive_bond(
    *,
    dir_spec: Dict[str, Any],
    ir: ChemIR,
    intent: DisplayIntent,
    coords: Dict[str, Tuple[float, float]],
    scaffold_hits: List[Tuple[Any, ScaffoldMatch]],
    adj_kept: Dict[str, List[str]],
    kept_ids: Set[str],
    superatoms: Dict[str, FoldedSuperatom],
    extra_display_h: Dict[str, Dict[str, Any]],
) -> Optional[Tuple[Optional[str], str]]:
    """Identify reactive bond (u_core, v_target) to orient along face_toward direction.

    u_core may be None, in which case the molecule centroid is used as the origin.
    """
    if not coords:
        return None
    pts = list(coords.values())
    cent = (sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts))

    def _pick_core_nb(v_id: str) -> Optional[str]:
        if v_id in superatoms and superatoms[v_id].parent_atom_id in coords:
            return superatoms[v_id].parent_atom_id
        nbs = [nb for nb in adj_kept.get(v_id, ()) if nb in coords]
        if len(nbs) == 1:
            return nbs[0]
        if nbs:
            # Prefer ring carbon / atom closest to molecule centroid
            return min(nbs, key=lambda nid: _dist_pt(coords[nid], cent))
        return None

    # 1. Explicit bond: [a, b]
    raw_b = dir_spec.get("bond")
    if isinstance(raw_b, (list, tuple)) and len(raw_b) == 2:
        a_id = _resolve_target_atom_selector(raw_b[0], ir, coords, scaffold_hits, superatoms, extra_display_h)
        b_id = _resolve_target_atom_selector(raw_b[1], ir, coords, scaffold_hits, superatoms, extra_display_h)
        if a_id and b_id and a_id != b_id:
            return (a_id, b_id)

    # 2. Explicit atom / site / target
    for key_t in ("atom", "site", "target"):
        if dir_spec.get(key_t) is not None:
            v_id = _resolve_target_atom_selector(
                dir_spec[key_t], ir, coords, scaffold_hits, superatoms, extra_display_h
            )
            if v_id:
                return (_pick_core_nb(v_id), v_id)

    # 3. Explicit hero_bond from intent / provenance
    hero_raw = getattr(intent, "hero_bond", None)
    hero_list = hero_raw if isinstance(hero_raw, list) else ([hero_raw] if hero_raw else [])
    for hb in hero_list:
        if isinstance(hb, dict) and isinstance(hb.get("bond"), (list, tuple)) and len(hb["bond"]) == 2:
            a_id = _resolve_target_atom_selector(hb["bond"][0], ir, coords, scaffold_hits, superatoms, extra_display_h)
            b_id = _resolve_target_atom_selector(hb["bond"][1], ir, coords, scaffold_hits, superatoms, extra_display_h)
            if a_id and b_id and a_id != b_id:
                if _dist_pt(coords[b_id], cent) >= _dist_pt(coords[a_id], cent):
                    return (a_id, b_id)
                return (b_id, a_id)

    # 4. Metal atom or metal-containing superatom bonded to a core carbon/atom
    ring_atoms: Set[str] = {
        aid for r in _find_six_rings_kept(kept_ids, adj_kept, coords) for aid in r
    }
    metal_cands: List[Tuple[int, int, str, Optional[str]]] = []
    for aid in sorted(kept_ids):
        if aid not in coords:
            continue
        if aid in superatoms:
            lbl = superatoms[aid].label
            if any(tok in lbl for tok in _METAL_LABEL_TOKENS):
                par = superatoms[aid].parent_atom_id
                in_r = 1 if par in ring_atoms else 0
                metal_cands.append((3, in_r, aid, par if par in coords else None))
        else:
            air = ir.atom_by_id(aid)
            z = _element_z(air.element)
            if z > 0 and air.element not in _NON_METAL_ELEMENTS and air.element not in ("B", "Si"):
                c_nbs = [
                    nb for nb in adj_kept.get(aid, ())
                    if nb in coords and ir.atom_by_id(nb).element == "C"
                ]
                par = (
                    min(c_nbs, key=lambda x: (0 if x in ring_atoms else 1, _dist_pt(coords[x], cent)))
                    if c_nbs
                    else _pick_core_nb(aid)
                )
                in_r = 1 if par in ring_atoms else 0
                metal_cands.append((4, in_r, aid, par))
    if metal_cands:
        metal_cands.sort(key=lambda x: (x[0], x[1], _dist_pt(coords[x[2]], cent)), reverse=True)
        _, _, v_m, u_m = metal_cands[0]
        return (u_m, v_m)

    # 5. Halogen / pseudohalogen / cross-coupling partner (I > Br > Cl > B/Bpin/OTf/OTs/OMs/Sn > F > Si)
    hal_prio = {"I": 10, "Br": 9, "Cl": 8, "B": 7, "F": 5, "Si": 4}
    lg_super_prio = {"OTf": 9, "ONf": 9, "OTs": 8, "OMs": 8, "Bpin": 8, "B(OH)2": 8, "SnBu3": 8, "SnMe3": 8, "N2": 7}
    cx_cands: List[Tuple[int, int, float, str, Optional[str]]] = []
    for aid in sorted(kept_ids):
        if aid not in coords:
            continue
        if aid in superatoms:
            pr = lg_super_prio.get(superatoms[aid].label, 0)
            if pr > 0:
                par = superatoms[aid].parent_atom_id
                cx_cands.append((pr, 1 if par in ring_atoms else 0, _dist_pt(coords[aid], cent), aid, par if par in coords else None))
        else:
            air = ir.atom_by_id(aid)
            pr = hal_prio.get(air.element, 0)
            if pr > 0:
                par = _pick_core_nb(aid)
                cx_cands.append((pr, 1 if par in ring_atoms else 0, _dist_pt(coords[aid], cent), aid, par))
    if cx_cands:
        cx_cands.sort(reverse=True)
        _, _, _, v_x, u_x = cx_cands[0]
        return (u_x, v_x)

    # 6. Wildcard / radical / labeled attachment site
    for aid in sorted(kept_ids):
        if aid not in coords:
            continue
        air = ir.atom_by_id(aid)
        if _element_z(air.element) == 0 or int(air.radical or 0) > 0:
            return (_pick_core_nb(aid), aid)

    # 7. Fallback: outermost terminal heteroatom or superatom
    term_cands: List[Tuple[int, float, str, Optional[str]]] = []
    for aid in sorted(kept_ids):
        if aid not in coords:
            continue
        if len(adj_kept.get(aid, ())) == 1:
            is_het = 1 if (aid in superatoms or ir.atom_by_id(aid).element != "C") else 0
            term_cands.append((is_het, _dist_pt(coords[aid], cent), aid, _pick_core_nb(aid)))
    if term_cands:
        term_cands.sort(reverse=True)
        return (term_cands[0][3], term_cands[0][2])

    return None


def _apply_directional_face_toward_d6(
    *,
    dir_spec: Dict[str, Any],
    coords: Dict[str, Tuple[float, float]],
    ir: ChemIR,
    intent: DisplayIntent,
    scaffold_hits: List[Tuple[Any, ScaffoldMatch]],
    adj_kept: Dict[str, List[str]],
    kept_ids: Set[str],
    superatoms: Dict[str, FoldedSuperatom],
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]],
    extra_display_h: Dict[str, Dict[str, Any]],
    crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]],
    z_overrides: Dict[Tuple[str, str], int],
) -> Tuple[bool, bool]:
    """Orient a non-sugar molecule via ONLY the 24-state discrete D6 symmetry group.

    D6 = {k * 30 deg | k = 0..11} x {normal, rotate_180_h}, preserving absolute (R)/(S) chirality
    and snapping 6-membered aromatic rings strictly onto the 30-degree hexagonal lattice.
    """
    if len(coords) < 2:
        return False, False
    d_name = str(dir_spec.get("dir", "") or "").strip().lower()
    tvec = _DIRECTION_VECTORS.get(d_name)
    if tvec is None:
        return False, False
    tx, ty = tvec

    reactive = _detect_reactive_bond(
        dir_spec=dir_spec,
        ir=ir,
        intent=intent,
        coords=coords,
        scaffold_hits=scaffold_hits,
        adj_kept=adj_kept,
        kept_ids=kept_ids,
        superatoms=superatoms,
        extra_display_h=extra_display_h,
    )
    if reactive is None:
        return False, False
    u_core, v_target = reactive
    if v_target not in coords:
        return False, False

    xs0 = [p[0] for p in coords.values()]
    ys0 = [p[1] for p in coords.values()]
    cx0 = 0.5 * (min(xs0) + max(xs0))
    cy0 = 0.5 * (min(ys0) + max(ys0))

    # Pre-snap 6-membered rings onto exact 30-degree hexagonal grid so ZERO crooked rings (e.g. 17 deg) survive!
    six_rings = _find_six_rings_kept(kept_ids, adj_kept, coords)
    if six_rings:
        residuals: List[float] = []
        for r in six_rings:
            for i_r in range(6):
                p1, p2 = coords[r[i_r]], coords[r[(i_r + 1) % 6]]
                ang_d = math.degrees(math.atan2(p2[1] - p1[1], p2[0] - p1[0]))
                # Distance to nearest multiple of 30 deg in (-15, +15]
                res = ((ang_d + 15.0) % 30.0) - 15.0
                residuals.append(res)
        if residuals:
            residuals.sort()
            med_res = residuals[len(residuals) // 2]
            if 0.25 < abs(med_res) <= 15.0:
                snap_rad = math.radians(-med_res)
                for aid, (x, y) in list(coords.items()):
                    rx, ry = _rot_xy((x - cx0, y - cy0), snap_rad)
                    coords[aid] = (cx0 + rx, cy0 + ry)

    # Recompute pivot after snap
    xs = [p[0] for p in coords.values()]
    ys = [p[1] for p in coords.values()]
    cx = 0.5 * (min(xs) + max(xs))
    cy = 0.5 * (min(ys) + max(ys))
    cent_all = (
        sum(p[0] for p in coords.values()) / len(coords),
        sum(p[1] for p in coords.values()) / len(coords),
    )

    # Identify fused shared ring edges (for horizontal/upright bicyclic tie-breaking)
    edge_ring_cnt: Dict[Tuple[str, str], int] = {}
    for r in six_rings:
        for i_r in range(6):
            ek = tuple(sorted((r[i_r], r[(i_r + 1) % 6])))
            edge_ring_cnt[ek] = edge_ring_cnt.get(ek, 0) + 1
    fused_edges = [ek for ek, cnt in edge_ring_cnt.items() if cnt >= 2]

    def _xform_pt(pt: Tuple[float, float], flip_h: bool, rad: float) -> Tuple[float, float]:
        px, py = pt
        if flip_h:
            px = 2.0 * cx - px
        rx, ry = _rot_xy((px - cx, py - cy), rad)
        return (cx + rx, cy + ry)

    best_state: Optional[Tuple[bool, float]] = None
    best_key: Optional[Tuple[Any, ...]] = None

    for flip_h in (False, True):
        for k in range(12):
            ang_deg = k * 30.0
            rad = math.radians(ang_deg)
            pv = _xform_pt(coords[v_target], flip_h, rad)
            pc = _xform_pt(cent_all, flip_h, rad)
            if u_core is not None and u_core in coords:
                pu = _xform_pt(coords[u_core], flip_h, rad)
            else:
                pu = pc

            bvx, bvy = pv[0] - pu[0], pv[1] - pu[1]
            bln = math.hypot(bvx, bvy)
            dot_bond = ((bvx * tx + bvy * ty) / bln) if bln > 1e-6 else 0.0

            cvx, cvy = pv[0] - pc[0], pv[1] - pc[1]
            cln = math.hypot(cvx, cvy)
            dot_cent = ((cvx * tx + cvy * ty) / cln) if cln > 1e-6 else 0.0

            # Tie-breaker: prefer upright benzene rings (vertical 90-deg edges) / clean horizontal fused cores
            upright_bonus = 0
            if fused_edges:
                fe_a, fe_b = fused_edges[0]
                pa_f = _xform_pt(coords[fe_a], flip_h, rad)
                pb_f = _xform_pt(coords[fe_b], flip_h, rad)
                dx_f, dy_f = abs(pb_f[0] - pa_f[0]), abs(pb_f[1] - pa_f[1])
                # Vertical shared bond = horizontal fused bicyclic (e.g. naphthalene / isocoumarin)
                if dy_f > dx_f * 2.0:
                    upright_bonus = 2
                elif dx_f > dy_f * 2.0:
                    upright_bonus = 1
            elif six_rings:
                r0 = six_rings[0]
                has_vert = False
                for i_r in range(6):
                    pa_r = _xform_pt(coords[r0[i_r]], flip_h, rad)
                    pb_r = _xform_pt(coords[r0[(i_r + 1) % 6]], flip_h, rad)
                    if abs(pb_r[0] - pa_r[0]) < 0.15 * max(1.0, abs(pb_r[1] - pa_r[1])):
                        has_vert = True
                        break
                upright_bonus = 1 if has_vert else 0

            # Prefer molecule overall span aligned horizontally when target is right/left
            rot_pen = min(ang_deg, 360.0 - ang_deg)
            key = (
                round(dot_bond, 3),
                round(dot_cent, 2),
                upright_bonus,
                1 if not flip_h else 0,
                -rot_pen,
            )
            if best_key is None or key > best_key:
                best_key = key
                best_state = (flip_h, ang_deg)

    if best_state is None:
        return False, False

    win_flip, win_deg = best_state
    s_swap = False
    dp_swap = False
    if win_flip:
        s1, d1 = _apply_discrete_transform(
            transform_name="rotate_180_h",
            coords=coords,
            bond_styles=bond_styles,
            extra_display_h=extra_display_h,
            crossing_pairs=crossing_pairs,
            z_overrides=z_overrides,
        )
        s_swap ^= s1
        dp_swap ^= d1
    if abs(win_deg % 360.0) > 1e-6:
        _apply_discrete_transform(
            transform_name=f"rotate_{int(round(win_deg))}",
            coords=coords,
            bond_styles=bond_styles,
            extra_display_h=extra_display_h,
            crossing_pairs=crossing_pairs,
            z_overrides=z_overrides,
        )
    return s_swap, dp_swap


def _apply_pseudo_ring_6_fold(
    *,
    coords: Dict[str, Tuple[float, float]],
    ir: ChemIR,
    scaffold_hits: List[Tuple[Any, ScaffoldMatch]],
    adj_kept: Dict[str, List[str]],
    kept_ids: Set[str],
    superatoms: Dict[str, FoldedSuperatom],
    bond_pairs_all: List[Tuple[str, str]],
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]],
    crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]],
    bond_len: float,
    label_size: float,
) -> None:
    """Fold acyclic 4-6 carbon chains terminating in a C=C alkene (e.g. n-pentenyl) onto a 60/120-deg unit-BL hexagonal loop.

    Leaves a crisp 1.000-BL open gap hinting 5-exo/6-endo cyclization, with the C=C double bond strictly inward.
    """
    core_all: Set[str] = set()
    scaffold_centroids: List[Tuple[Set[str], Tuple[float, float]]] = []
    for _, m in scaffold_hits:
        cids = set(m.core_atom_ids)
        core_all |= cids
        pts_c = [coords[a] for a in cids if a in coords]
        if pts_c:
            scaffold_centroids.append(
                (cids, (sum(p[0] for p in pts_c) / len(pts_c), sum(p[1] for p in pts_c) / len(pts_c)))
            )

    b_ord: Dict[Tuple[str, str], float] = {}
    for b in ir.bonds:
        if b.kind != "covalent":
            continue
        ov = float(b.order or 1.0)
        b_ord[(b.a, b.b)] = ov
        b_ord[(b.b, b.a)] = ov

    # Detect cyclic atoms via RDKit (or fallback cycle check) so we never break real rings
    ring_atoms: Set[str] = set(core_all)
    try:
        mol_r, id_to_idx = ir_to_rdkit(ir)
        idx_to_id = {v: k for k, v in id_to_idx.items()}
        for r_t in mol_r.GetRingInfo().AtomRings():
            for idx_a in r_t:
                if idx_a in idx_to_id:
                    ring_atoms.add(idx_to_id[idx_a])
    except Exception:
        pass

    chiral_atoms = {
        st.atoms[0]
        for st in ir.stereo
        if st.kind == "tetrahedral" and st.atoms and st.value in ("R", "S")
    }
    known_cross = {
        tuple(sorted((tuple(sorted(p1)), tuple(sorted(p2)))))
        for p1, p2 in crossing_pairs
    }

    def _is_acyclic_non_core(aid: str) -> bool:
        return (
            aid in coords
            and aid in kept_ids
            and aid not in ring_atoms
            and aid not in superatoms
        )

    def _collect_side_tree(root: str, blocked: Set[str]) -> Optional[Set[str]]:
        sub: Set[str] = set()
        q = [root]
        while q:
            cur = q.pop()
            if cur in sub:
                continue
            if cur in ring_atoms or cur in blocked:
                return None
            sub.add(cur)
            for nb in adj_kept.get(cur, ()):
                if nb in blocked:
                    if cur == root:
                        continue
                    return None
                if nb not in sub and nb in coords:
                    q.append(nb)
        return sub

    # Find terminal/near-terminal acyclic C=C alkenes
    alkene_pairs: List[Tuple[str, str]] = []
    seen_alk: Set[frozenset[str]] = set()
    for b in ir.bonds:
        if b.kind != "covalent":
            continue
        ov = float(b.order or 1.0)
        if not (1.8 <= ov <= 2.3):
            continue
        u, v = b.a, b.b
        if not (_is_acyclic_non_core(u) and _is_acyclic_non_core(v)):
            continue
        if ir.atom_by_id(u).element != "C" or ir.atom_by_id(v).element != "C":
            continue
        fk = frozenset((u, v))
        if fk in seen_alk:
            continue
        seen_alk.add(fk)
        deg_u = len([n for n in adj_kept.get(u, ()) if n in coords])
        deg_v = len([n for n in adj_kept.get(v, ()) if n in coords])
        if deg_v == 1 and deg_u >= 2:
            alkene_pairs.append((u, v))
        elif deg_u == 1 and deg_v >= 2:
            alkene_pairs.append((v, u))
        elif deg_u >= 2 and deg_v >= 2:
            # Allow substituted terminal alkene (e.g. -CH=C(Me)2): pick heavier side as c4
            alkene_pairs.append((u, v))
            alkene_pairs.append((v, u))

    folded_atoms: Set[str] = set()
    for c_inner, c_term in alkene_pairs:
        if c_inner in folded_atoms or c_term in folded_atoms:
            continue

        # Walk backward from c_inner along single-bonded acyclic atoms (len 4..6 total vertices)
        best_chain: Optional[Tuple[List[str], Optional[str]]] = None

        def _walk_back(path_rev: List[str]) -> None:
            nonlocal best_chain
            cur = path_rev[-1]
            # path_rev is [c_term, c_inner, ..., cur]
            n_cur = len(path_rev)
            # Check if cur is bonded to a ring/scaffold anchor (ideal 6-atom n-pentenyl O-C-C-C-C=C or 5-atom C-C-C-C=C!)
            ring_nbs = [nb for nb in adj_kept.get(cur, ()) if nb in ring_atoms and nb in coords and nb not in path_rev]
            if ring_nbs and 5 <= n_cur <= 6:
                chain_fwd = list(reversed(path_rev))
                cand = (chain_fwd, ring_nbs[0])
                # Prefer 6-atom chain (e.g. O-C1'-C2'-C3'-C4'=C5') over 5-atom
                if best_chain is None or (len(chain_fwd) == 6 and len(best_chain[0]) != 6):
                    best_chain = cand
                return
            if n_cur == 6:
                # Standalone 6-atom chain (e.g. HO-CH2-CH2-CH2-CH=CH2 or C=CCCCC)
                ext_nbs = [nb for nb in adj_kept.get(cur, ()) if nb not in path_rev and nb in coords]
                if not ext_nbs:
                    chain_fwd = list(reversed(path_rev))
                    if best_chain is None:
                        best_chain = (chain_fwd, None)
                return
            if n_cur >= 6:
                return
            for nb in adj_kept.get(cur, ()):
                if nb in path_rev or not _is_acyclic_non_core(nb):
                    continue
                if abs(b_ord.get((cur, nb), 1.0) - 1.0) > 0.2:
                    continue
                el_nb = ir.atom_by_id(nb).element
                if el_nb not in ("C", "O", "S", "N"):
                    continue
                if nb in chiral_atoms:
                    continue
                _walk_back(path_rev + [nb])
            # Also allow standalone 4-5 carbon alkene chain terminating cleanly
            if best_chain is None and n_cur in (4, 5):
                ext_nbs = [nb for nb in adj_kept.get(cur, ()) if nb not in path_rev and nb in coords]
                if not ext_nbs:
                    best_chain = (list(reversed(path_rev)), None)

        _walk_back([c_term, c_inner])
        if best_chain is None:
            continue

        chain, anchor_id = best_chain
        chain_set = set(chain)
        if chain_set & folded_atoms:
            continue
        if any(a in chiral_atoms for a in chain[1:]):
            continue

        # Collect acyclic side substituents attached to chain[1:]
        side_branches: Dict[str, List[Tuple[str, Set[str]]]] = {}
        movable_atoms: Set[str] = set(chain[1:])
        valid_sides = True
        for cid_k in chain[1:]:
            for nb in adj_kept.get(cid_k, ()):
                if nb in chain_set or nb == anchor_id or nb not in coords:
                    continue
                stree = _collect_side_tree(nb, chain_set | ({anchor_id} if anchor_id else set()))
                if stree is None or (stree & chiral_atoms):
                    valid_sides = False
                    break
                side_branches.setdefault(cid_k, []).append((nb, stree))
                movable_atoms |= stree
            if not valid_sides:
                break
        if not valid_sides:
            continue

        # Build candidate (ang0, turn_sign) hexagonal loops!
        p0 = coords[chain[0]]
        ang0_cands: List[Tuple[float, float]] = []  # (ang0_rad, bend_penalty)
        if anchor_id is not None and anchor_id in coords:
            p_anc = coords[anchor_id]
            ang_in = math.atan2(p0[1] - p_anc[1], p0[0] - p_anc[0])
            # Prefer upright canonical ChemDraw 30/90/150-deg hexagonal lattice orientations
            # whenever the anchor->O->C1' bend angle lies cleanly within [105, 150] deg
            # (keeps C1-O strictly beta-equatorial while forming a crisp 120-deg upright hexagon!).
            for deg0 in (30.0, -30.0, 150.0, -150.0, 90.0, -90.0):
                rad0 = math.radians(deg0)
                turn_ang = abs(math.degrees(math.atan2(math.sin(rad0 - ang_in), math.cos(rad0 - ang_in))))
                if 28.0 <= turn_ang <= 76.0:
                    ang0_cands.append((rad0, 0.15 * abs(turn_ang - 60.0)))
            if len(chain) == 5:
                # anchor_id acts as vertex 0, chain[0] is vertex 1 -> first turn at chain[0] is +-60 deg!
                for d_deg in (60.0, -60.0, 45.0, -45.0, 75.0, -75.0):
                    ang0_cands.append((ang_in + math.radians(d_deg), 8.0 + abs(abs(d_deg) - 60.0)))
            else:
                # 6-atom chain (e.g. O-C1'-C2'-C3'-C4'=C5'): anchor -> O -> C1' bends cleanly at ~120 deg (delta = +-60 deg)
                for d_deg in (60.0, -60.0, 45.0, -45.0, 75.0, -75.0, 90.0, -90.0, 30.0, -30.0):
                    ang0_cands.append((ang_in + math.radians(d_deg), 8.0 + abs(abs(d_deg) - 60.0)))
        else:
            # Standalone chain: try canonical 30-deg hexagonal lattice orientations
            for deg0 in (-30.0, 30.0, -90.0, 90.0, 150.0, -150.0, 0.0, 60.0, -60.0, 120.0, -120.0):
                ang0_cands.append((math.radians(deg0), 0.0 if int(abs(deg0)) % 60 == 30 else 5.0))

        # Find parent scaffold centroid (if any) so pseudo-ring extends smoothly outward
        parent_cent: Optional[Tuple[float, float]] = None
        if anchor_id is not None:
            for cids_s, cent_s in scaffold_centroids:
                if anchor_id in cids_s:
                    parent_cent = cent_s
                    break
            if parent_cent is None:
                ext_pts = [coords[k] for k in coords if k not in movable_atoms]
                if ext_pts:
                    parent_cent = (sum(p[0] for p in ext_pts) / len(ext_pts), sum(p[1] for p in ext_pts) / len(ext_pts))

        non_mov = [k for k in coords if k not in movable_atoms]
        mov_bonds = [(a, b) for a, b in bond_pairs_all if a in movable_atoms or b in movable_atoms]
        ext_bonds = [(a, b) for a, b in bond_pairs_all if a not in movable_atoms and b not in movable_atoms]

        best_pose: Optional[Tuple[Dict[str, Tuple[float, float]], Tuple[float, float]]] = None
        best_sc: Optional[Tuple[Any, ...]] = None

        for ang0, bend_pen in ang0_cands:
            for turn_s in (+1.0, -1.0):
                # For 5-atom chain anchored on ring atom, ensure turn_s continues the same sense as anchor->chain[0]->chain[1]
                pose: Dict[str, Tuple[float, float]] = {chain[0]: p0}
                for idx_c in range(len(chain) - 1):
                    th = ang0 + turn_s * idx_c * (math.pi / 3.0)
                    prev_pt = pose[chain[idx_c]]
                    pose[chain[idx_c + 1]] = (
                        prev_pt[0] + bond_len * math.cos(th),
                        prev_pt[1] + bond_len * math.sin(th),
                    )
                hex_pts = [pose[a] for a in chain]
                if len(chain) == 5 and anchor_id is not None and anchor_id in coords:
                    hex_pts.append(coords[anchor_id])
                h_cent = (
                    sum(p[0] for p in hex_pts) / len(hex_pts),
                    sum(p[1] for p in hex_pts) / len(hex_pts),
                )

                # Place side substituents rigidly outward from hexagon centroid
                for cid_k, br_list in side_branches.items():
                    pk = pose[cid_k]
                    ox, oy = pk[0] - h_cent[0], pk[1] - h_cent[1]
                    oln = math.hypot(ox, oy) or 1.0
                    base_out = math.atan2(oy / oln, ox / oln)
                    # Terminal alkene C5 with 1 substituent: point 120 deg from C4=C5 (outward!)
                    if cid_k == c_term:
                        p_prev_c = pose[c_inner]
                        ang_back = math.atan2(p_prev_c[1] - pk[1], p_prev_c[0] - pk[0])
                        cand_out_1 = ang_back + math.radians(120.0)
                        cand_out_2 = ang_back - math.radians(120.0)
                        d1 = math.cos(cand_out_1) * (ox / oln) + math.sin(cand_out_1) * (oy / oln)
                        d2 = math.cos(cand_out_2) * (ox / oln) + math.sin(cand_out_2) * (oy / oln)
                        if len(br_list) == 1:
                            br_angs = [cand_out_1 if d1 >= d2 else cand_out_2]
                        else:
                            br_angs = [cand_out_1, cand_out_2]
                    elif len(br_list) == 1:
                        br_angs = [base_out]
                    else:
                        br_angs = [base_out - math.radians(30.0), base_out + math.radians(30.0)]

                    for idx_b, (nb_root, stree) in enumerate(br_list):
                        targ_a = br_angs[min(idx_b, len(br_angs) - 1)]
                        orig_k = coords[cid_k]
                        orig_r = coords[nb_root]
                        orig_a = math.atan2(orig_r[1] - orig_k[1], orig_r[0] - orig_k[0])
                        d_rad = targ_a - orig_a
                        for s_aid in stree:
                            rx_s, ry_s = _rot_xy((coords[s_aid][0] - orig_k[0], coords[s_aid][1] - orig_k[1]), d_rad)
                            pose[s_aid] = (pk[0] + rx_s, pk[1] + ry_s)

                merged = {**coords, **pose}
                min_clr = float("inf")
                for ka in movable_atoms:
                    pa = merged[ka]
                    nbs_a = set(adj_kept.get(ka, ()))
                    for kb in non_mov:
                        if kb in nbs_a:
                            continue
                        d_ab = _dist_pt(pa, merged[kb])
                        if d_ab < min_clr:
                            min_clr = d_ab
                # Also check non-bonded clearance inside the folded pseudo-ring itself
                chain_list = list(movable_atoms)
                for ii in range(len(chain_list)):
                    ka = chain_list[ii]
                    nbs_a = set(adj_kept.get(ka, ()))
                    for jj in range(ii + 1, len(chain_list)):
                        kb = chain_list[jj]
                        if kb in nbs_a:
                            continue
                        d_ab = _dist_pt(merged[ka], merged[kb])
                        if d_ab < min_clr:
                            min_clr = d_ab

                cross_cnt = 0
                for a1, b1 in mov_bonds:
                    if a1 not in merged or b1 not in merged:
                        continue
                    for a2, b2 in ext_bonds:
                        if {a1, b1} & {a2, b2} or a2 not in merged or b2 not in merged:
                            continue
                        pk_c = tuple(sorted((tuple(sorted((a1, b1))), tuple(sorted((a2, b2))))))
                        if pk_c in known_cross:
                            continue
                        if _seg_intersect(merged[a1], merged[b1], merged[a2], merged[b2]):
                            cross_cnt += 1

                lbl_hits = 0
                all_boxes = collect_label_rects(merged, ir, adj_kept, superatoms, label_size=label_size)
                for oid, otxt, obx in all_boxes:
                    if len(otxt) >= 2 and (oid in movable_atoms or _label_hits_graph(obx, oid, merged, mov_bonds, pad=1.5)):
                        if _label_hits_graph(obx, oid, merged, bond_pairs_all, pad=1.5):
                            lbl_hits += 1

                clean = (cross_cnt == 0 and lbl_hits == 0 and min_clr >= 0.68 * bond_len)
                outward_sc = 0.0
                if parent_cent is not None:
                    # Prefer hexagon centroid well outside the parent scaffold!
                    vx_o, vy_o = p0[0] - parent_cent[0], p0[1] - parent_cent[1]
                    vo_ln = math.hypot(vx_o, vy_o) or 1.0
                    hx_o, hy_o = h_cent[0] - p0[0], h_cent[1] - p0[1]
                    ho_ln = math.hypot(hx_o, hy_o) or 1.0
                    outward_sc = (vx_o * hx_o + vy_o * hy_o) / (vo_ln * ho_ln)
                else:
                    # Standalone: prefer horizontal C4=C5 or clean bottom/top open gap with O on left
                    outward_sc = (h_cent[0] - p0[0]) / bond_len

                sc = (
                    1 if clean else 0,
                    -cross_cnt,
                    -lbl_hits,
                    round(-bend_pen, 1),
                    round(outward_sc, 2),
                    round(min(min_clr / bond_len, 1.4), 2),
                )
                if best_sc is None or sc > best_sc:
                    best_sc = sc
                    best_pose = (pose, h_cent)

        if best_pose is not None:
            win_pose, win_cent = best_pose
            coords.update(win_pose)
            folded_atoms |= movable_atoms
            # Force C=C double bond inward toward hexagon centroid!
            bs_entry = bond_styles.get((c_inner, c_term)) or bond_styles.get((c_term, c_inner))
            if bs_entry is not None:
                b_end, e_end = bs_entry["b"], bs_entry["e"]
            else:
                b_end, e_end = c_inner, c_term
                bs_entry = {"display": "", "b": b_end, "e": e_end}
                bond_styles[(b_end, e_end)] = bs_entry
            pb, pe = coords[b_end], coords[e_end]
            mx_d, my_d = 0.5 * (pb[0] + pe[0]), 0.5 * (pb[1] + pe[1])
            cross_in = (pe[0] - pb[0]) * (win_cent[1] - my_d) - (pe[1] - pb[1]) * (win_cent[0] - mx_d)
            bs_entry["double_position"] = "Left" if cross_in >= 0.0 else "Right"


def _relax_stitched_rotamers(
    *,
    coords: Dict[str, Tuple[float, float]],
    ir: ChemIR,
    locked_list: List[LockedSubgraph],
    adj_kept: Dict[str, List[str]],
    bond_pairs: List[Tuple[str, str]],
    superatoms: Dict[str, FoldedSuperatom],
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]],
    exo_priors: List[ExoPrior],
    known_cross: Set[Tuple[Tuple[str, str], Tuple[str, str]]],
    bond_len: float,
    label_size: float,
    scaffold_meta: List[Dict[str, Any]],
) -> None:
    """Sample acyclic peripheral hinge rotamers & non-chiral flips (e.g. C1-CH2-P(=O)Ph2) to avoid label/ring clashes."""
    core_all: Set[str] = set()
    internal_all: Set[str] = set()
    for lk in locked_list:
        core_all |= set(lk.match.core_atom_ids)
        internal_all |= set(lk.internal_atom_ids)
    if not core_all:
        return

    b_ord_map = {(b.a, b.b): b.order for b in ir.bonds} | {(b.b, b.a): b.order for b in ir.bonds}
    unsat_atoms = {
        aid_sp
        for b in ir.bonds
        if float(b.order or 1.0) >= 1.5
        for aid_sp in (b.a, b.b)
    }
    chiral_atoms = {
        st.atoms[0] for st in ir.stereo
        if st.kind == "tetrahedral" and st.atoms and st.value in ("R", "S")
    }

    hinges: List[Tuple[str, str, str, Set[str]]] = []
    seen_hinges: Set[Tuple[str, str]] = set()
    for b_ir in ir.bonds:
        if b_ir.kind != "covalent" or b_ir.order >= 1.5:
            continue
        for u, v in ((b_ir.a, b_ir.b), (b_ir.b, b_ir.a)):
            if u not in coords or v not in coords or (u, v) in seen_hinges:
                continue
            if u in core_all or u in internal_all or v in core_all or v in internal_all:
                continue
            if u in unsat_atoms:
                continue
            u_nbs = [n for n in adj_kept.get(u, []) if n in coords]
            if len(u_nbs) != 2:
                continue
            bs_uv = bond_styles.get((u, v)) or bond_styles.get((v, u)) or {}
            if "wedge" in str(bs_uv.get("display", "")).lower():
                continue
            p_prev = u_nbs[0] if u_nbs[1] == v else u_nbs[1]
            # BFS subtree beyond v avoiding u
            sub: Set[str] = set()
            q_s = [v]
            hits_u = False
            while q_s:
                cur = q_s.pop()
                if cur in sub:
                    continue
                sub.add(cur)
                for nb in adj_kept.get(cur, []):
                    if cur == v and nb == u:
                        continue
                    if nb == u:
                        hits_u = True
                        break
                    if nb not in sub and nb in coords:
                        q_s.append(nb)
                if hits_u:
                    break
            if hits_u or (sub & core_all) or (sub & internal_all) or not (1 <= len(sub) <= 32):
                continue
            seen_hinges.add((u, v))
            hinges.append((p_prev, u, v, sub))

    if not hinges:
        return

    core_centroids: Dict[str, Tuple[float, float]] = {}
    for lk in locked_list:
        c_pts = [coords[a] for a in lk.match.core_atom_ids if a in coords]
        if c_pts:
            rc = (sum(p[0] for p in c_pts) / len(c_pts), sum(p[1] for p in c_pts) / len(c_pts))
            for a in lk.match.core_atom_ids:
                core_centroids[a] = rc

    def _cur_e() -> float:
        return evaluate_layout_energy(
            coords=coords,
            ir=ir,
            adj=adj_kept,
            bond_pairs=bond_pairs,
            superatoms=superatoms,
            exo_priors=exo_priors,
            bridges=[],
            known_crossings=known_cross,
            bond_len=bond_len,
            label_size=label_size,
            scaffold_meta=scaffold_meta,
            record_hotspots=False,
        ).total

    for p_prev, u, v, sub in hinges:
        px, py = coords[u]
        vx0, vy0 = coords[v][0] - px, coords[v][1] - py
        ang_cur = math.atan2(vy0, vx0)
        ang_in = math.atan2(py - coords[p_prev][1], px - coords[p_prev][0])
        out_u_h: Optional[Tuple[float, float]] = None
        if p_prev in core_centroids:
            rcx_h, rcy_h = core_centroids[p_prev]
            ox_h, oy_h = coords[p_prev][0] - rcx_h, coords[p_prev][1] - rcy_h
            on_h = math.hypot(ox_h, oy_h)
            bx_h, by_h = px - coords[p_prev][0], py - coords[p_prev][1]
            bn_h = math.hypot(bx_h, by_h)
            if on_h > 1e-4:
                if bn_h > 1e-4 and (bx_h * ox_h) < -1e-2:
                    # Anchor bond intentionally projects opposite ring-centroid x (e.g. 4C1 C2-O2 down-left):
                    # follow the anchor bond outward so chains clear C1 / C1-H cleanly.
                    out_u_h = (bx_h / bn_h, by_h / bn_h)
                else:
                    out_u_h = (ox_h / on_h, oy_h / on_h)

        def _hinge_obj(ang_val: float) -> float:
            ce_v = _cur_e()
            if out_u_h is not None:
                o_dot = math.cos(ang_val) * out_u_h[0] + math.sin(ang_val) * out_u_h[1]
                turn_d = abs(((math.degrees(ang_val - ang_in) + 180.0) % 360.0) - 180.0)
                dev60 = abs(turn_d - 60.0)
                zz_pen = 0.0 if dev60 <= 6.0 else (0.15 if dev60 <= 18.0 else 0.25)
                return ce_v - 0.80 * o_dot + zz_pen
            return ce_v

        best_e = _hinge_obj(ang_cur)
        has_stereo_sub = bool(sub & chiral_atoms) or any(
            (a_k in sub or b_k in sub) and "wedge" in str(bs_v.get("display", "")).lower()
            for (a_k, b_k), bs_v in bond_styles.items()
        )
        # Build optional cyclic slot permutations around achiral v (e.g. swapping =O vs Ph around P)
        orig_sub = {k: coords[k] for k in sub}
        v_nbs = [n for n in adj_kept.get(v, []) if n != u and n in sub]
        v_slot_variants: List[Dict[str, Tuple[float, float]]] = [dict(orig_sub)]
        if len(v_nbs) >= 2 and v not in chiral_atoms and not has_stereo_sub:
            v_branches: List[Tuple[str, float, Set[str]]] = []
            pvx, pvy = orig_sub[v]
            disjoint_ok = True
            seen_v_all: Set[str] = {v}
            for wn in v_nbs:
                br_set: Set[str] = set()
                qw = [wn]
                while qw:
                    cw = qw.pop()
                    if cw in br_set:
                        continue
                    if cw in seen_v_all or cw not in sub:
                        disjoint_ok = False
                        break
                    br_set.add(cw)
                    seen_v_all.add(cw)
                    for nbw in adj_kept.get(cw, []):
                        if nbw != v and nbw in sub and nbw not in br_set:
                            qw.append(nbw)
                if not disjoint_ok:
                    break
                ang_w = math.atan2(orig_sub[wn][1] - pvy, orig_sub[wn][0] - pvx)
                v_branches.append((wn, ang_w, br_set))
            if disjoint_ok and len(v_branches) == len(v_nbs):
                for shift in range(1, len(v_branches)):
                    var_map: Dict[str, Tuple[float, float]] = {v: (pvx, pvy)}
                    for idx_b, (_, ang_src, br_set) in enumerate(v_branches):
                        ang_dst = v_branches[(idx_b + shift) % len(v_branches)][1]
                        d_b = ang_dst - ang_src
                        for bk in br_set:
                            rx_b, ry_b = _rot_xy((orig_sub[bk][0] - pvx, orig_sub[bk][1] - pvy), d_b)
                            var_map[bk] = (pvx + rx_b, pvy + ry_b)
                    v_slot_variants.append(var_map)

        # Sample natural sp3 zig-zag turns around u, plus pure 180-deg flip around u->v when achiral
        cand_angles = [ang_cur] + [ang_in + math.radians(t) for t in (60.0, -60.0, 45.0, -45.0, 35.0, -35.0, 75.0, -75.0)]
        mirrors = (False,) if (has_stereo_sub or len(sub) == 1) else (False, True)
        best_sub: Optional[Dict[str, Tuple[float, float]]] = None

        for var_idx, base_sub in enumerate(v_slot_variants):
            for target_ang in cand_angles:
                drot = target_ang - ang_cur
                ux_t, uy_t = math.cos(target_ang), math.sin(target_ang)
                for mf in mirrors:
                    if var_idx == 0 and abs(drot) < 1e-6 and not mf:
                        continue
                    for k in sub:
                        rx, ry = _rot_xy((base_sub[k][0] - px, base_sub[k][1] - py), drot)
                        if mf:
                            dp = rx * ux_t + ry * uy_t
                            rx, ry = 2.0 * dp * ux_t - rx, 2.0 * dp * uy_t - ry
                        coords[k] = (px + rx, py + ry)
                    ce = _hinge_obj(target_ang)
                    if ce < best_e - 1e-3:
                        best_e = ce
                        best_sub = {k: coords[k] for k in sub}

        coords.update(best_sub if best_sub is not None else orig_sub)


def _orient_symmetric_diaryl_phosphine_oxide(
    *,
    ir: ChemIR,
    kept_ids: Set[str],
    superatoms: Dict[str, FoldedSuperatom],
    coords: Dict[str, Tuple[float, float]],
    adj_kept: Dict[str, List[str]],
    bond_pairs_all: List[Tuple[str, str]],
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]],
    extra_display_h: Dict[str, Dict[str, Any]],
    bond_len: float,
) -> Set[str]:
    """Orient acyclic neutral R2P(=O)H cleanly: P=O UP, explicit P-H DOWN, R1 LEFT, R2 RIGHT (mirrored if achiral)."""
    oriented_parents: Set[str] = set()
    existing_h_parents = {info["parent"] for info in extra_display_h.values()}
    b_ord_map: Dict[Tuple[str, str], float] = {}
    b_inc_sum: Dict[str, float] = {aid: 0.0 for aid in kept_ids}
    for b in ir.bonds:
        if b.kind in ("hbond", "ionic", "dative"):
            continue
        bo = float(b.order or 1.0)
        b_ord_map[(b.a, b.b)] = bo
        b_ord_map[(b.b, b.a)] = bo
        if b.a in b_inc_sum:
            b_inc_sum[b.a] += bo
        if b.b in b_inc_sum:
            b_inc_sum[b.b] += bo

    chiral_atoms = {
        st.atoms[0]
        for st in ir.stereo
        if st.kind == "tetrahedral" and st.atoms and st.value in ("R", "S")
    }

    def _collect_branch(start: str, block: str) -> Optional[Set[str]]:
        comp: Set[str] = set()
        q = [start]
        while q:
            cur = q.pop()
            if cur in comp:
                continue
            comp.add(cur)
            for nb in adj_kept.get(cur, ()):
                if cur == start and nb == block:
                    continue
                if nb == block:
                    return None
                if nb not in comp and nb in coords:
                    q.append(nb)
        return comp

    def _is_achiral(sub: Set[str]) -> bool:
        if sub & chiral_atoms:
            return False
        for (a_k, b_k), bs_v in bond_styles.items():
            if (a_k in sub or b_k in sub) and "wedge" in str(bs_v.get("display", "")).lower():
                return False
        return True

    for aid in sorted(kept_ids):
        if aid in superatoms or aid not in coords or aid in existing_h_parents:
            continue
        air = ir.atom_by_id(aid)
        if air.element != "P" or air.charge != 0 or air.radical != 0:
            continue
        if aid in chiral_atoms:
            continue
        if any(
            aid in (a_k, b_k) and "wedge" in str(bs_v.get("display", "")).lower()
            for (a_k, b_k), bs_v in bond_styles.items()
        ):
            continue

        nbs = [n for n in adj_kept.get(aid, []) if n in coords]
        if len(nbs) != 3:
            continue

        if air.explicit_h is not None:
            nh = int(air.explicit_h)
        else:
            bo_s = b_inc_sum.get(aid, 0.0)
            target = 3 if 3 >= bo_s - 1e-6 else 5
            nh = max(0, int(round(target - bo_s - air.radical)))
        if nh != 1:
            continue

        o_cands = [
            nb
            for nb in nbs
            if nb not in superatoms
            and ir.atom_by_id(nb).element == "O"
            and abs(b_ord_map.get((aid, nb), 1.0) - 2.0) < 0.2
            and len([x for x in adj_kept.get(nb, []) if x in coords]) == 1
        ]
        if len(o_cands) != 1:
            continue
        o_id = o_cands[0]
        r_pair = [nb for nb in nbs if nb != o_id]
        if len(r_pair) != 2:
            continue
        r1, r2 = r_pair[0], r_pair[1]
        if abs(b_ord_map.get((aid, r1), 1.0) - 1.0) > 0.2 or abs(b_ord_map.get((aid, r2), 1.0) - 1.0) > 0.2:
            continue

        sub1 = _collect_branch(r1, aid)
        sub2 = _collect_branch(r2, aid)
        if sub1 is None or sub2 is None or (sub1 & sub2) or (o_id in sub1) or (o_id in sub2):
            continue

        px, py = coords[aid]
        ang1 = math.atan2(coords[r1][1] - py, coords[r1][0] - px)
        ang2 = math.atan2(coords[r2][1] - py, coords[r2][0] - px)
        d1 = math.pi - ang1
        d2 = -ang2

        sub1_ach = _is_achiral(sub1)
        sub2_ach = _is_achiral(sub2)

        def _build_pose(m1: bool, m2: bool) -> Dict[str, Tuple[float, float]]:
            pose: Dict[str, Tuple[float, float]] = {
                aid: (px, py),
                o_id: (px, py - 1.0 * bond_len),
            }
            for k in sub1:
                rx, ry = _rot_xy((coords[k][0] - px, coords[k][1] - py), d1)
                if m1:
                    ry = -ry
                pose[k] = (px + rx, py + ry)
            for k in sub2:
                rx, ry = _rot_xy((coords[k][0] - px, coords[k][1] - py), d2)
                if m2:
                    ry = -ry
                pose[k] = (px + rx, py + ry)
            return pose

        h_id = f"__h_p_{aid}"
        h_xy = (px, py + 0.90 * bond_len)
        group_ids = {aid, o_id} | sub1 | sub2
        other_ids = [k for k in coords if k not in group_ids]
        # Prefer (m1=False, m2=True) when sub2 is achiral for crisp left-right mirror symmetry
        mirror_opts: List[Tuple[bool, bool]] = []
        if sub2_ach:
            mirror_opts.append((False, True))
        mirror_opts.append((False, False))
        if sub1_ach:
            mirror_opts.append((True, False))
            if sub2_ach:
                mirror_opts.append((True, True))

        best_pose: Optional[Dict[str, Tuple[float, float]]] = None
        best_score = (-1e9, -1e9, -1e9)
        group_bonds = [(u, v) for u, v in bond_pairs_all if u in group_ids and v in group_ids] + [(aid, h_id)]
        ext_bonds = [(u, v) for u, v in bond_pairs_all if u not in group_ids or v not in group_ids]

        for idx_opt, (m1, m2) in enumerate(mirror_opts):
            cand = _build_pose(m1, m2)
            cand_all = {**coords, **cand, h_id: h_xy}
            adj_tmp_nbs = {
                k: set(adj_kept.get(k, ())) | ({h_id} if k == aid else set())
                for k in group_ids
            }
            adj_tmp_nbs[h_id] = {aid}

            g_keys = sorted(group_ids | {h_id})
            min_clr = float("inf")
            for i_g in range(len(g_keys)):
                ka = g_keys[i_g]
                pa = cand_all[ka]
                nbs_a = adj_tmp_nbs[ka]
                for j_g in range(i_g + 1, len(g_keys)):
                    kb = g_keys[j_g]
                    if kb in nbs_a:
                        continue
                    d_ab = _dist_pt(pa, cand_all[kb])
                    if d_ab < min_clr:
                        min_clr = d_ab
                for kb in other_ids:
                    if kb in nbs_a:
                        continue
                    d_ab = _dist_pt(pa, cand_all[kb])
                    if d_ab < min_clr:
                        min_clr = d_ab

            cross_cnt = 0
            for i_b in range(len(group_bonds)):
                u1, v1 = group_bonds[i_b]
                p1, p2 = cand_all[u1], cand_all[v1]
                for j_b in range(i_b + 1, len(group_bonds)):
                    u2, v2 = group_bonds[j_b]
                    if {u1, v1} & {u2, v2}:
                        continue
                    if _seg_intersect(p1, p2, cand_all[u2], cand_all[v2]):
                        cross_cnt += 1
                for u2, v2 in ext_bonds:
                    if {u1, v1} & {u2, v2} or u2 not in cand_all or v2 not in cand_all:
                        continue
                    if _seg_intersect(p1, p2, cand_all[u2], cand_all[v2]):
                        cross_cnt += 1

            ok_pose = (cross_cnt == 0 and min_clr >= 0.55 * bond_len)
            sc = (1 if ok_pose else 0, -cross_cnt, min(min_clr / bond_len, 0.90) - 0.001 * idx_opt)
            if ok_pose and idx_opt == 0 and min_clr >= 0.75 * bond_len:
                best_pose = cand
                best_score = sc
                break
            if sc > best_score:
                best_score = sc
                best_pose = cand

        if best_pose is not None and best_score[0] == 1:
            coords.update(best_pose)
            coords[h_id] = h_xy
            extra_display_h[h_id] = {"parent": aid, "display": ""}
            adj_kept.setdefault(aid, []).append(h_id)
            adj_kept[h_id] = [aid]
            bond_pairs_all.append((aid, h_id))
            oriented_parents.add(aid)
            existing_h_parents.add(aid)

    return oriented_parents


def _emit_explicit_ph_bonds(
    *,
    ir: ChemIR,
    kept_ids: Set[str],
    superatoms: Dict[str, FoldedSuperatom],
    coords: Dict[str, Tuple[float, float]],
    adj_kept: Dict[str, List[str]],
    bond_pairs_all: List[Tuple[str, str]],
    extra_display_h: Dict[str, Dict[str, Any]],
    bond_len: float,
) -> Set[str]:
    """Place explicit P-H bonds in the largest open angular sector on >=3-coord PH centers (e.g. Ph2P(O)H)."""
    cleared_parents: Set[str] = set()
    existing_h_parents = {info["parent"] for info in extra_display_h.values()}
    b_inc_sum: Dict[str, float] = {aid: 0.0 for aid in kept_ids}
    for b in ir.bonds:
        if b.kind in ("hbond", "ionic", "dative"):
            continue
        bo = float(b.order or 1.0)
        if b.a in b_inc_sum:
            b_inc_sum[b.a] += bo
        if b.b in b_inc_sum:
            b_inc_sum[b.b] += bo

    for aid in sorted(kept_ids):
        if aid in superatoms or aid not in coords or aid in existing_h_parents:
            continue
        air = ir.atom_by_id(aid)
        if air.element != "P" or air.charge != 0:
            continue
        nbs = [n for n in adj_kept.get(aid, []) if n in coords]
        if len(nbs) < 3:
            continue
        if air.explicit_h is not None:
            nh = int(air.explicit_h)
        else:
            bo_s = b_inc_sum.get(aid, 0.0)
            target = 3 if 3 >= bo_s - 1e-6 else 5
            nh = max(0, int(round(target - bo_s - air.radical)))
        if nh != 1:
            continue

        px, py = coords[aid]
        nbr_angs = sorted(math.atan2(coords[nb][1] - py, coords[nb][0] - px) for nb in nbs)
        best_gap = -1.0
        open_ang = -0.5 * math.pi
        for idx_a in range(len(nbr_angs)):
            a_curr = nbr_angs[idx_a]
            a_next = nbr_angs[(idx_a + 1) % len(nbr_angs)] + (2.0 * math.pi if idx_a + 1 == len(nbr_angs) else 0.0)
            gap = a_next - a_curr
            if gap > best_gap:
                best_gap = gap
                open_ang = a_curr + 0.5 * gap
        if best_gap < math.radians(85.0):
            continue

        hx = px + 0.88 * bond_len * math.cos(open_ang)
        hy = py + 0.88 * bond_len * math.sin(open_ang)
        if any(_dist_pt((hx, hy), coords[k]) < 0.55 * bond_len for k in coords if k != aid):
            continue
        if any(
            aid not in (u, v) and u in coords and v in coords and _seg_intersect((px, py), (hx, hy), coords[u], coords[v])
            for u, v in bond_pairs_all
        ):
            continue

        h_id = f"__h_p_{aid}"
        coords[h_id] = (hx, hy)
        extra_display_h[h_id] = {"parent": aid, "display": ""}
        adj_kept.setdefault(aid, []).append(h_id)
        adj_kept[h_id] = [aid]
        bond_pairs_all.append((aid, h_id))
        cleared_parents.add(aid)

    return cleared_parents


def _is_quaternary_carbon_branch_atom(air: AtomIR) -> bool:
    """Return True if an exocyclic C1 neighbor is a carbon/alkyl branch (including generic R/CH2R/CF2R)."""
    if air.element == "C":
        return True
    if air.element not in ("*", "R", "X"):
        return False
    lbl = (air.label or air.element or "").strip()
    if not lbl or lbl in ("*", "X", "LG", "Hal", "PG"):
        return False
    if lbl.startswith(("O", "S", "N", "F", "Br", "I", "Se", "Te", "P", "Cl")):
        return False
    if lbl.startswith("C"):
        return True
    if re.match(r"^R(?:['\u2032]*|\d+|_\{.*\}|\^\{.*\})*$", lbl):
        return True
    return lbl.startswith(("Me", "Et", "Pr", "Bu", "Ph", "Bn", "Ar", "All", "Vinyl", "Alk", "Cy", "Bz"))


_ASSEMBLE_MOL_CACHE: "OrderedDict[str, AssembledMolecule]" = OrderedDict()
_ASSEMBLE_MOL_CACHE_MAX = 256


def clear_assemble_cache() -> None:
    """Clear the in-process molecule assembly cache."""
    _ASSEMBLE_MOL_CACHE.clear()


def _make_assemble_cache_key(
    ir: ChemIR,
    intent: DisplayIntent,
    style: Dict[str, Any],
    bundle: PackBundle,
) -> Optional[str]:
    """Build a strict canonical cache key covering full IR graph, layout intent, style, and abbreviations."""
    try:
        ir_sig = {
            "atoms": [
                (
                    a.id,
                    a.element,
                    a.charge,
                    a.radical,
                    a.isotope,
                    a.explicit_h,
                    a.label,
                    a.role,
                    a.x,
                    a.y,
                )
                for a in ir.atoms
            ],
            "bonds": [
                (b.id, b.a, b.b, b.kind, b.order, b.double_position, b.display)
                for b in ir.bonds
            ],
            "stereo": [
                (s.kind, tuple(s.atoms), s.value, s.source, s.params)
                for s in (ir.stereo or ())
            ],
            "groups": [
                (g.kind, tuple(g.atom_ids), g.charge, g.repeat_label)
                for g in (ir.groups or ())
            ],
            "motifs": [
                (m.plugin, m.atom_map, m.params)
                for m in (ir.motifs or ())
            ],
            "identity": {
                k: v for k, v in (ir.identity or {}).items()
                if k in ("id", "name", "smiles")
            },
        }
        scene_dict_k = intent.scene if isinstance(intent.scene, dict) else {}
        intent_sig = {
            fname: getattr(intent, fname, None)
            for fname in getattr(DisplayIntent, "__dataclass_fields__", ())
            if fname not in ("scene", "_pose_seed")
        }
        intent_sig["_scene_mol_flags"] = {
            sk: scene_dict_k.get(sk)
            for sk in ("allow_halos", "suppress_decorations", "box_nodes", "minimal_thesis")
            if sk in scene_dict_k
        }
        style_sig = {
            k: style.get(k)
            for k in sorted(style.keys())
        }
        abbr_sig = [
            (it.get("label"), it.get("smiles"), it.get("priority", 50), it.get("default_collapse", True))
            for it in (bundle.abbreviations or ())
        ]
        return json.dumps(
            {"ir": ir_sig, "intent": intent_sig, "style": style_sig, "abbr": abbr_sig},
            sort_keys=True,
            default=str,
            separators=(",", ":"),
        )
    except Exception:
        return None


def assemble_molecule(
    ir: ChemIR,
    intent: Optional[DisplayIntent] = None,
    style_override: Optional[Dict[str, Any]] = None,
    bundle: Optional[PackBundle] = None,
    pose_seed: Optional[Any] = None,
) -> AssembledMolecule:
    """Assemble a ChemIR into exact coordinates + native Fragments + balls under DisplayIntent."""
    if intent is None:
        intent = DisplayIntent()
    if getattr(intent, "inherit_pose", None) is not False:
        eff_seed = pose_seed if pose_seed is not None else getattr(intent, "_pose_seed", None)
        if eff_seed is None and isinstance(getattr(ir, "provenance", None), dict):
            eff_seed = ir.provenance.get("_pose_seed")
        if eff_seed is not None:
            from .pose_seed import apply_pose_seed_to_intent
            intent = apply_pose_seed_to_intent(eff_seed, ir, intent)
    if bundle is None:
        bundle = load_packs()
    style = dict(bundle.styles.get(intent.style_pack, bundle.styles["standard_acs"]))
    if style_override:
        style.update(style_override)

    cache_key = _make_assemble_cache_key(ir, intent, style, bundle)
    if cache_key is not None and cache_key in _ASSEMBLE_MOL_CACHE:
        _ASSEMBLE_MOL_CACHE.move_to_end(cache_key)
        return copy.deepcopy(_ASSEMBLE_MOL_CACHE[cache_key])

    bond_len = float(style["bond_length"])
    label_size = float(style["label_size"])
    abbr_registry = default_abbreviation_registry(bundle)
    scaffold_registry = default_scaffold_registry()

    # Check if DisplayIntent.balls substitutes a subgraph!
    if intent.balls:
        from .balls import _assemble_with_balls
        mol_asm = _assemble_with_balls(ir, intent, style, bundle, abbr_registry, scaffold_registry)
    else:
        mol_asm = _assemble_core(ir, intent, style, abbr_registry, scaffold_registry, bond_len, label_size)

    _attach_sugar_spec_markush_pg(mol_asm, ir, intent, style)
    if cache_key is not None:
        _ASSEMBLE_MOL_CACHE[cache_key] = copy.deepcopy(mol_asm)
        _ASSEMBLE_MOL_CACHE.move_to_end(cache_key)
        while len(_ASSEMBLE_MOL_CACHE) > _ASSEMBLE_MOL_CACHE_MAX:
            _ASSEMBLE_MOL_CACHE.popitem(last=False)
    return mol_asm


def _attach_sugar_spec_markush_pg(
    mol_asm: AssembledMolecule,
    ir: ChemIR,
    intent: DisplayIntent,
    style: Dict[str, Any],
) -> None:
    """Attach crossing Markush protecting-group fragment(s) declared inside sugar_spec motifs."""
    if getattr(intent, "markush_protect", None):
        return
    for ann in getattr(intent, "annotations", None) or ():
        if isinstance(ann, dict) and ann.get("kind") == "markush_pg":
            return
    motifs_with_mp = [m for m in (ir.motifs or ()) if isinstance(m.params, dict) and m.params.get("markush_protect") is not None]
    if not motifs_with_mp:
        return

    from .scene_primitives import attach_markush_pg_crossing

    for idx_m, motif in enumerate(motifs_with_mp):
        mp_spec = motif.params.get("markush_protect")
        amap = motif.atom_map or {}
        # Detect left-facing (y_flip) pyranose so default (OPG)n sits on the non-anomeric exterior (right)
        is_left_facing_chair = False
        c1_id_m = str(amap.get("C1", ""))
        c4_id_m = str(amap.get("C4", ""))
        if c1_id_m in mol_asm.nodes and c4_id_m in mol_asm.nodes:
            is_left_facing_chair = float(mol_asm.nodes[c1_id_m]["x"]) < float(mol_asm.nodes[c4_id_m]["x"])
        default_side = "right" if is_left_facing_chair else "left"
        if isinstance(mp_spec, str):
            lbl = mp_spec.strip()
            bond_roles: Tuple[str, str] = ("C4", "C3")
            side = default_side
            length_bl = 1.25
            dy_bl = 0.0
            col_spec: Any = "fg"
        elif isinstance(mp_spec, dict):
            lbl = str(mp_spec.get("label", "(OPG)n") or "").strip()
            raw_bd = mp_spec.get("bond")
            if isinstance(raw_bd, (list, tuple)) and len(raw_bd) >= 2:
                bond_roles = (str(raw_bd[0]), str(raw_bd[1]))
            else:
                bond_roles = ("C4", "C3")
            side = str(mp_spec.get("side") or default_side)
            length_bl = float(mp_spec.get("length_bl", 1.25) or 1.25)
            dy_bl = float(mp_spec.get("dy_bl", 0.0) or 0.0)
            col_spec = mp_spec.get("color", "fg")
        else:
            continue
        if not lbl:
            continue
        b_u = str(amap.get(bond_roles[0], bond_roles[0]))
        b_v = str(amap.get(bond_roles[1], bond_roles[1]))
        col_idx = _resolve_color_idx(col_spec, style, default=3)
        mpg_asm = attach_markush_pg_crossing(
            mol_asm,
            style,
            label=lbl,
            bond=(b_u, b_v),
            length_bl=length_bl,
            color_idx=col_idx,
            side=side,
            dy_bl=dy_bl,
            tag=f"ss{idx_m}_{len(mol_asm.affiliated_assemblies)}",
        )
        if mpg_asm is not None:
            mol_asm.affiliated_assemblies.append(mpg_asm)


def _postprocess_chair_priors(
    priors: List[ExoPrior],
    lk: LockedSubgraph,
    rot_rad: float,
    ir: Optional[ChemIR] = None,
) -> None:
    """Enforce exact vertical C4 axial priors on 4C1/1C4 chairs and outward-right C6 rotamers on y_flip."""
    if lk.match.plugin_name != "pyranose":
        return
    meta = lk.meta or {}
    conf = str(meta.get("conformer", ""))
    view = str(meta.get("view", "default"))
    amap = lk.match.atom_map
    c4_id = amap.get("C4")
    rot_deg = math.degrees(rot_rad)
    for pr in priors:
        # Strict vertical C4 axial (dx = 0, +-90.00 deg) on 4C1/1C4 chairs
        if conf in ("4C1", "1C4") and pr.is_axial and pr.core_id == c4_id:
            pr.lock_angle = True
        # True 3D y_flip: C6->O6 points outward-right, NEVER backward into the ring
        if view == "y_flip" and pr.is_c6_rotamer:
            if conf == "4C1":
                cands = (45.0, 30.0, 60.0, 0.0)
            elif conf == "1C4":
                cands = (0.0, 120.0, 15.0, 135.0)
            else:
                cands = (45.0, 0.0, 60.0, 30.0)
            pr.c6_rotamer_degs = tuple((deg + rot_deg) for deg in cands)


def _refine_axial_c1_sidechains(
    *,
    lk: LockedSubgraph,
    ir: ChemIR,
    coords: Dict[str, Tuple[float, float]],
    adj_loc: Dict[str, List[str]],
    bp_loc: List[Tuple[str, str]],
    superatoms: Dict[str, FoldedSuperatom],
    stitched_frozen: Set[str],
    bond_len: float,
) -> None:
    """Refine stitched axial C1 sidechains for compact horizontal O-CH2-CF3 and clean downward-outward CH2-C(=O)R."""
    if lk.match.plugin_name != "pyranose" or "C1" not in lk.match.atom_map:
        return
    c1_id = lk.match.atom_map["C1"]
    if c1_id not in coords:
        return
    core_ids = set(lk.match.core_atom_ids)
    meta = lk.meta or {}
    view = str(meta.get("view", "default"))
    dx_out = -1.0 if view == "y_flip" else +1.0
    p_c1 = coords[c1_id]
    chair_cy = sum(coords[a][1] for a in core_ids if a in coords) / max(1, len(core_ids))

    bond_ord_map: Dict[Tuple[str, str], float] = {}
    for b in ir.bonds:
        if b.kind == "covalent":
            ov = float(b.order or 1.0)
            bond_ord_map[(b.a, b.b)] = ov
            bond_ord_map[(b.b, b.a)] = ov

    def _collect_subtree(root_id: str, blocked: Set[str]) -> Set[str]:
        vis: Set[str] = set()
        q = [root_id]
        while q:
            cur = q.pop()
            if cur in vis or cur in blocked:
                continue
            vis.add(cur)
            for nb in adj_loc.get(cur, ()):
                if nb not in vis and nb not in blocked and nb in coords:
                    q.append(nb)
        return vis

    def _check_pose_clean(pose: Dict[str, Tuple[float, float]]) -> Tuple[int, float]:
        mov = set(pose.keys())
        merged = {**coords, **pose}
        non_mov = [k for k in merged if k not in mov]
        min_clr = float("inf")
        for ka in mov:
            pa = merged[ka]
            nbs_a = set(adj_loc.get(ka, ()))
            for kb in non_mov:
                if kb in nbs_a:
                    continue
                d = _dist_pt(pa, merged[kb])
                if d < min_clr:
                    min_clr = d
        mov_b = [(u, v) for u, v in bp_loc if (u in mov or v in mov) and u in merged and v in merged]
        ext_b = [(u, v) for u, v in bp_loc if u not in mov and v not in mov and u in merged and v in merged]
        cross = 0
        for u1, v1 in mov_b:
            for u2, v2 in ext_b:
                if {u1, v1} & {u2, v2}:
                    continue
                if _seg_intersect(merged[u1], merged[v1], merged[u2], merged[v2]):
                    cross += 1
        return cross, min_clr

    c30 = math.cos(math.radians(30.0))
    s30 = math.sin(math.radians(30.0))

    for a1 in adj_loc.get(c1_id, ()):
        if a1 in core_ids or a1 not in coords or a1 in superatoms:
            continue
        if a1.startswith("__"):
            continue
        p1 = coords[a1]
        dx1, dy1 = p1[0] - p_c1[0], p1[1] - p_c1[1]
        # Require axial C1 bond (near-vertical)
        if abs(dx1) > 0.35 * bond_len or abs(dy1) < 0.65 * bond_len:
            continue
        dy_ax = +1.0 if dy1 > 0.0 else -1.0
        nbs_a1 = [n for n in adj_loc.get(a1, ()) if n != c1_id and n in coords and not n.startswith("__")]
        if len(nbs_a1) != 1:
            continue
        a2 = nbs_a1[0]
        el1 = ir.atom_by_id(a1).element

        # Pattern 1: Axial C1 -> O -> CH2 -> CF3 (compact horizontal zigzag: +90 -> +30 -> -30 deg)
        if el1 == "O" and a2 not in superatoms and ir.atom_by_id(a2).element == "C":
            nbs_a2 = [n for n in adj_loc.get(a2, ()) if n != a1 and n in coords and not n.startswith("__")]
            if len(nbs_a2) == 1:
                a3 = nbs_a2[0]
                is_cf3_sa = a3 in superatoms and superatoms[a3].label == "CF3"
                a3_sub_f: List[str] = []
                is_cf3_exp = False
                if (not is_cf3_sa) and a3 not in superatoms and ir.atom_by_id(a3).element == "C":
                    nbs_a3 = [n for n in adj_loc.get(a3, ()) if n != a2 and n in coords]
                    if len(nbs_a3) == 3 and all(
                        ir.atom_by_id(fn).element == "F" and len(adj_loc.get(fn, ())) == 1
                        for fn in nbs_a3
                    ):
                        is_cf3_exp = True
                        a3_sub_f = nbs_a3
                if is_cf3_sa or is_cf3_exp:
                    p2_new = (p1[0] + dx_out * c30 * bond_len, p1[1] + dy_ax * s30 * bond_len)
                    p3_new = (p2_new[0] + dx_out * c30 * bond_len, p2_new[1] - dy_ax * s30 * bond_len)
                    cand_pose: Dict[str, Tuple[float, float]] = {a2: p2_new, a3: p3_new}
                    if is_cf3_exp:
                        old_ang = math.atan2(coords[a3][1] - coords[a2][1], coords[a3][0] - coords[a2][0])
                        new_ang = math.atan2(p3_new[1] - p2_new[1], p3_new[0] - p2_new[0])
                        d_rad = new_ang - old_ang
                        for fn in a3_sub_f:
                            rx_f, ry_f = _rot_xy(
                                (coords[fn][0] - coords[a3][0], coords[fn][1] - coords[a3][1]), d_rad
                            )
                            cand_pose[fn] = (p3_new[0] + rx_f, p3_new[1] + ry_f)
                    cross, min_clr = _check_pose_clean(cand_pose)
                    if cross == 0 and min_clr >= 0.65 * bond_len:
                        coords.update(cand_pose)
                        stitched_frozen.update(cand_pose.keys())
                        continue

        # Pattern 2: Axial C1 -> CH2 -> C(=O)R (e.g. C1-CH2-C(=O)-Ph): extend cleanly downward-outward,
        # NEVER folding back up-left over the pyranose chair!
        if el1 == "C" and a2 not in superatoms and ir.atom_by_id(a2).element == "C":
            nbs_a2 = [n for n in adj_loc.get(a2, ()) if n != a1 and n in coords and not n.startswith("__")]
            o_double = [
                nb
                for nb in nbs_a2
                if ir.atom_by_id(nb).element == "O"
                and bond_ord_map.get((a2, nb), 1.0) >= 1.8
                and len(adj_loc.get(nb, ())) == 1
            ]
            if len(o_double) == 1 and len(nbs_a2) == 2:
                sub_tree = _collect_subtree(a2, {a1})
                if sub_tree and not (sub_tree & core_ids):
                    chiral_in_sub = any(
                        st.kind == "tetrahedral" and st.atoms and st.atoms[0] in sub_tree and st.value in ("R", "S")
                        for st in (ir.stereo or ())
                    )
                    mirror_choices = (False,) if chiral_in_sub else (False, True)
                    cur_ang = math.atan2(coords[a2][1] - p1[1], coords[a2][0] - p1[0])
                    targ_angs = (
                        math.atan2(dy_ax * s30, dx_out * c30),   # +30 deg (downward-outward canonical)
                        math.atan2(dy_ax * c30, dx_out * s30),   # +60 deg
                        math.atan2(0.0, dx_out),                 # 0 deg (horizontal outward)
                    )
                    best_k = None
                    best_pose: Optional[Dict[str, Tuple[float, float]]] = None
                    for idx_t, t_ang in enumerate(targ_angs):
                        d_rad = t_ang - cur_ang
                        ux_t, uy_t = math.cos(t_ang), math.sin(t_ang)
                        for do_mir in mirror_choices:
                            cand_p: Dict[str, Tuple[float, float]] = {}
                            for sid in sub_tree:
                                rx, ry = _rot_xy((coords[sid][0] - p1[0], coords[sid][1] - p1[1]), d_rad)
                                if do_mir:
                                    # Reflect across the a1 -> a2 bond axis (ux_t, uy_t)
                                    proj = rx * ux_t + ry * uy_t
                                    rx = 2.0 * proj * ux_t - rx
                                    ry = 2.0 * proj * uy_t - ry
                                cand_p[sid] = (p1[0] + rx, p1[1] + ry)
                            cross, min_clr = _check_pose_clean(cand_p)
                            min_out_x = min((pt[0] - p_c1[0]) * dx_out for pt in cand_p.values())
                            cent_y = sum(pt[1] for pt in cand_p.values()) / len(cand_p)
                            below_chair = 1 if (cent_y - chair_cy) * dy_ax >= 0.0 else 0
                            # Prefer aryl/R group extending downward-outward rather than folding upward over chair
                            r_other = next((nb for nb in nbs_a2 if nb != o_double[0]), None)
                            r_down_out = 0.0
                            if r_other and r_other in cand_p:
                                rvx = (cand_p[r_other][0] - cand_p[a2][0]) * dx_out
                                rvy = (cand_p[r_other][1] - cand_p[a2][1]) * dy_ax
                                r_down_out = (rvx + 0.6 * rvy) / bond_len
                            clean = 1 if (cross == 0 and min_clr >= 0.65 * bond_len) else 0
                            outward_ok = 1 if min_out_x >= -0.10 * bond_len else 0
                            sc_k = (
                                clean,
                                -cross,
                                outward_ok,
                                below_chair,
                                -idx_t,
                                round(r_down_out, 2),
                                round(min(min_clr / bond_len, 1.5), 2),
                            )
                            if best_k is None or sc_k > best_k:
                                best_k = sc_k
                                best_pose = cand_p
                    if best_pose is not None:
                        coords.update(best_pose)
                        stitched_frozen.update(best_pose.keys())




def _resolve_molecule_tint_idx(intent: DisplayIntent, style: Dict[str, Any]) -> int:
    """Resolve whole-molecule tint color index from intent.color, intent.style_role, or orientations.__molecule__."""
    mol_col_spec: Any = getattr(intent, "color", None)
    if not mol_col_spec and str(getattr(intent, "style_role", "") or "").strip().lower() == "failed_target":
        mol_col_spec = "#808080"
    if not mol_col_spec:
        mol_ori = (intent.orientations or {}).get("__molecule__", {})
        if isinstance(mol_ori, dict):
            mol_col_spec = mol_ori.get("color")
            if not mol_col_spec and str(mol_ori.get("style_role") or "").strip().lower() == "failed_target":
                mol_col_spec = "#808080"
    return _resolve_color_idx(mol_col_spec, style, default=3) if mol_col_spec else 3


def _try_assemble_symmetric_anhydride(
    ir: ChemIR,
    intent: DisplayIntent,
    style: Dict[str, Any],
    abbr_registry: AbbreviationRegistry,
    scaffold_registry,
    bond_len: float,
    label_size: float,
) -> Optional[AssembledMolecule]:
    """Detect symmetric acyclic carboxylic anhydride (R-C(=O))2O (|R| >= 4 heavy atoms) and emit curved parentheses."""
    auto_fold = bool(intent.abbreviate.get("auto_fold", True))
    if not auto_fold or intent.abbreviate.get("collapse_symmetric_anhydrides") is False:
        return None
    if intent.abbreviate.get("expand") or intent.face_toward or ir.has_non_closed_shell_features():
        return None
    if intent.orientations:
        for ok_ori, ov_ori in intent.orientations.items():
            if ok_ori == "align_core":
                continue
            if ok_ori == "__molecule__" and isinstance(ov_ori, dict) and not (set(ov_ori.keys()) - {"color", "style_role"}):
                continue
            return None
    if len(ir.atoms) < 13:  # minimum: O_br + 2*(C=O) + 2*4 = 13 heavy atoms (e.g. Piv2O)
        return None

    from ..core.rich_text import estimate_spans_bbox, parse_atom_label, parse_rich_text, resolve_atom_label_layout
    from ..superatom.fragment_engine import _branch_to_star_mol, _build_adj, compute_superatom_text_layout

    amap, adj = _build_adj(ir)
    all_ids = set(amap.keys())

    def _carbonyl_info(c_id: str, bridge_id: str) -> Optional[Tuple[str, str]]:
        air_c = amap[c_id]
        if air_c.element != "C" or air_c.charge != 0 or air_c.radical != 0:
            return None
        nbs = adj.get(c_id, [])
        if len(nbs) != 3:
            return None
        o_carb: Optional[str] = None
        r_root: Optional[str] = None
        for nb, bd in nbs:
            if nb == bridge_id:
                continue
            if bd.kind != "covalent":
                return None
            ord_v = float(bd.order or 1.0)
            if abs(ord_v - 2.0) < 0.1 and amap[nb].element == "O" and amap[nb].charge == 0 and len(adj.get(nb, [])) == 1:
                if o_carb is not None:
                    return None
                o_carb = nb
            elif abs(ord_v - 1.0) < 0.1:
                if r_root is not None:
                    return None
                r_root = nb
            else:
                return None
        if o_carb is None or r_root is None:
            return None
        return (o_carb, r_root)

    def _bfs_side(start_id: str, blocked_id: str) -> Set[str]:
        comp: Set[str] = set()
        q = [start_id]
        while q:
            cur = q.pop()
            if cur in comp or cur == blocked_id:
                continue
            comp.add(cur)
            for nb, _ in adj.get(cur, []):
                if nb not in comp and nb != blocked_id:
                    q.append(nb)
        return comp

    matched: Optional[Tuple[str, str, str, str, Set[str], Set[str]]] = None
    for a in ir.atoms:
        if a.element != "O" or a.charge != 0 or a.radical != 0 or a.isotope is not None:
            continue
        nbs_o = adj.get(a.id, [])
        if len(nbs_o) != 2:
            continue
        if any(bd.kind != "covalent" or abs(float(bd.order or 1.0) - 1.0) >= 0.1 for _, bd in nbs_o):
            continue
        c_a, c_b = nbs_o[0][0], nbs_o[1][0]
        if c_a == c_b:
            continue
        info_a = _carbonyl_info(c_a, a.id)
        info_b = _carbonyl_info(c_b, a.id)
        if info_a is None or info_b is None:
            continue
        o_carb_a, r_root_a = info_a
        o_carb_b, r_root_b = info_b
        comp_a = _bfs_side(c_a, a.id)
        if c_b in comp_a:
            continue  # cyclic anhydride (e.g. succinic / phthalic)
        comp_b = _bfs_side(c_b, a.id)
        if (comp_a & comp_b) or (comp_a | comp_b | {a.id}) != all_ids:
            continue
        ra_ids = comp_a - {c_a, o_carb_a}
        rb_ids = comp_b - {c_b, o_carb_b}
        if len(ra_ids) < 4 or len(ra_ids) != len(rb_ids):
            continue
        mol_a = _branch_to_star_mol(c_a, r_root_a, ra_ids, amap, ir)
        mol_b = _branch_to_star_mol(c_b, r_root_b, rb_ids, amap, ir)
        if mol_a is None or mol_b is None:
            continue
        if Chem.MolToSmiles(mol_a, isomericSmiles=True) != Chem.MolToSmiles(mol_b, isomericSmiles=True):
            continue
        matched = (a.id, c_a, o_carb_a, r_root_a, comp_a, comp_b)
        break

    if matched is None:
        return None

    o_br, c_a, o_carb_a, r_root_a, comp_a, comp_b = matched

    # Do not drop comp_b if explicit highlights reference atoms inside comp_b
    for hl in intent.highlights or []:
        if any(str(at) in comp_b for at in hl.get("atoms", [])):
            return None

    half_ids = comp_a | {o_br}
    half_atoms: List[AtomIR] = []
    for a in ir.atoms:
        if a.id not in half_ids:
            continue
        if a.id == o_br:
            half_atoms.append(
                AtomIR(
                    id=o_br,
                    element="O",
                    charge=0,
                    radical=0,
                    isotope=None,
                    explicit_h=0,
                    label=None,
                    role="anhydride_bridge",
                )
            )
        else:
            half_atoms.append(a)
    half_bonds = [b for b in ir.bonds if b.a in half_ids and b.b in half_ids]
    half_stereo: List[StereoIR] = []
    for st in ir.stereo:
        if not all(aid in half_ids for aid in st.atoms):
            continue
        nbr_ord = st.params.get("nbr_order")
        if nbr_ord and not all(aid in half_ids for aid in nbr_ord):
            continue
        half_stereo.append(st)

    half_ir = ChemIR(atoms=half_atoms, bonds=half_bonds, stereo=half_stereo)
    half_ori: Dict[str, Any] = {}
    if isinstance((intent.orientations or {}).get("__molecule__"), dict):
        mol_ori_src = intent.orientations["__molecule__"]
        mol_ori_keep = {k: v for k, v in mol_ori_src.items() if k in ("color", "style_role")}
        if mol_ori_keep:
            half_ori["__molecule__"] = mol_ori_keep
    half_intent = DisplayIntent(
        style_pack=intent.style_pack,
        style_role=intent.style_role,
        color=intent.color,
        abbreviate={
            **intent.abbreviate,
            "collapse_symmetric_anhydrides": False,
            "expand": list(intent.abbreviate.get("expand", [])) + [c_a, o_carb_a, o_br],
        },
        highlights=list(intent.highlights or []),
        annotations=[],
        orientations=half_ori,
    )
    mol_asm = _assemble_core(half_ir, half_intent, style, abbr_registry, scaffold_registry, bond_len, label_size)
    if not ({c_a, o_carb_a, o_br, r_root_a} <= set(mol_asm.nodes.keys())):
        return None

    parent_of: Dict[str, str] = {}
    for bd in mol_asm.bonds:
        b_id, e_id = bd["b"], bd["e"]
        if b_id in mol_asm.nodes and e_id in mol_asm.nodes:
            parent_of.setdefault(b_id, e_id)
            parent_of.setdefault(e_id, b_id)

    orig_nodes = {
        nid: {
            "x": float(nd["x"]),
            "y": float(nd["y"]),
            "inner": (
                [(float(inn["x"]), float(inn["y"])) for inn in nd["fragment_data"]["inner_nodes"]]
                if nd.get("fragment_data")
                else None
            ),
            "inner_disp": (
                [str(ib.get("display", "")) for ib in nd["fragment_data"]["inner_bonds"]]
                if nd.get("fragment_data")
                else None
            ),
        }
        for nid, nd in mol_asm.nodes.items()
    }
    orig_bond_disp = [str(bd.get("display", "")) for bd in mol_asm.bonds]
    orig_halos = [(float(hl.cx), float(hl.cy)) for hl in mol_asm.halos]
    orig_lines = [(tuple(ln["p1"]), tuple(ln["p2"])) for ln in mol_asm.extra_lines]

    def _swap_stereo_disp(d: str) -> str:
        return {
            "WedgeBegin": "WedgedHashBegin",
            "WedgedHashBegin": "WedgeBegin",
            "WedgeEnd": "WedgedHashEnd",
            "WedgedHashEnd": "WedgeEnd",
        }.get(d, d)

    def _apply_pose(mode: str, y_flip: bool) -> Tuple[bool, float]:
        """Orient half-anhydride with true 120-deg sp2 carbonyl and upright aryl ring; returns (ok, score)."""
        ca0 = (orig_nodes[c_a]["x"], orig_nodes[c_a]["y"])
        if mode == "trigonal_120":
            # Align C_acyl -> R_root along +150 deg (so R_root -> C_acyl is -30 deg up-right,
            # producing an upright regular benzene for aryl anhydrides such as MNBA and Bz2O),
            # with C_acyl = O straight UP (-90 deg) and C_acyl -> O_br at +30 deg down-right!
            rr0 = (orig_nodes[r_root_a]["x"], orig_nodes[r_root_a]["y"])
            ang_rr = math.atan2(rr0[1] - ca0[1], rr0[0] - ca0[0])
            c_in, s_in = math.cos(-ang_rr), math.sin(-ang_rr)
            ang_out = math.radians(150.0)
            c_out, s_out = math.cos(ang_out), math.sin(ang_out)

            def _xf(px: float, py: float) -> Tuple[float, float]:
                dx, dy = px - ca0[0], py - ca0[1]
                # Step 1: align C_acyl -> R_root along +x
                tx = c_in * dx - s_in * dy
                ty = s_in * dx + c_in * dy
                # Step 2: optional mirror of R across the C_acyl -> R_root bond axis
                if y_flip:
                    ty = -ty
                # Step 3: rotate +x to +150 deg (down-left)
                return (c_out * tx - s_out * ty, s_out * tx + c_out * ty)
        else:
            ob0 = (orig_nodes[o_br]["x"], orig_nodes[o_br]["y"])
            dtheta = math.radians(30.0) - math.atan2(ob0[1] - ca0[1], ob0[0] - ca0[0])
            ct, st = math.cos(dtheta), math.sin(dtheta)

            def _xf(px: float, py: float) -> Tuple[float, float]:
                dx, dy = px - ca0[0], py - ca0[1]
                rx = ct * dx - st * dy
                ry = st * dx + ct * dy
                if y_flip:
                    ry = -ry
                return (rx, ry)

        for nid, nd in mol_asm.nodes.items():
            nx, ny = _xf(orig_nodes[nid]["x"], orig_nodes[nid]["y"])
            nd["x"], nd["y"] = nx, ny
            fd = nd.get("fragment_data")
            if fd and orig_nodes[nid]["inner"] is not None:
                for inn, (ix0, iy0) in zip(fd["inner_nodes"], orig_nodes[nid]["inner"]):
                    inn["x"], inn["y"] = _xf(ix0, iy0)
                for ib, d0 in zip(fd["inner_bonds"], orig_nodes[nid]["inner_disp"] or []):
                    ib["display"] = _swap_stereo_disp(d0) if y_flip else d0
        for bd, d0 in zip(mol_asm.bonds, orig_bond_disp):
            bd["display"] = _swap_stereo_disp(d0) if y_flip else d0
            if {bd["b"], bd["e"]} == {c_a, o_carb_a}:
                bd["double_position"] = "Center"
            elif abs(float(bd.get("order", 1.0) or 1.0) - 2.0) < 0.2:
                # Recompute interior DoublePosition from final post-transform coordinates
                bd["double_position"] = None
        for hl, (hx0, hy0) in zip(mol_asm.halos, orig_halos):
            hl.cx, hl.cy = _xf(hx0, hy0)
        for ln, (lp1, lp2) in zip(mol_asm.extra_lines, orig_lines):
            ln["p1"] = _xf(lp1[0], lp1[1])
            ln["p2"] = _xf(lp2[0], lp2[1])

        if mode == "trigonal_120":
            mol_asm.nodes[c_a]["x"], mol_asm.nodes[c_a]["y"] = 0.0, 0.0
            mol_asm.nodes[o_carb_a]["x"], mol_asm.nodes[o_carb_a]["y"] = 0.0, -bond_len
            mol_asm.nodes[o_br]["x"], mol_asm.nodes[o_br]["y"] = (
                1.45 * bond_len * math.cos(math.radians(30.0)),
                1.45 * bond_len * math.sin(math.radians(30.0)),
            )
        else:
            vx_ob = float(mol_asm.nodes[o_br]["x"]) - float(mol_asm.nodes[c_a]["x"])
            vy_ob = float(mol_asm.nodes[o_br]["y"]) - float(mol_asm.nodes[c_a]["y"])
            ln_ob = math.hypot(vx_ob, vy_ob)
            if ln_ob > 1e-4:
                mol_asm.nodes[o_br]["x"] = float(mol_asm.nodes[c_a]["x"]) + (vx_ob / ln_ob) * 1.45 * bond_len
                mol_asm.nodes[o_br]["y"] = float(mol_asm.nodes[c_a]["y"]) + (vy_ob / ln_ob) * 1.45 * bond_len

        for nid, nd in mol_asm.nodes.items():
            fd = nd.get("fragment_data")
            if fd and nid in parent_of and parent_of[nid] in mol_asm.nodes:
                par = mol_asm.nodes[parent_of[nid]]
                fd["text_layout"] = compute_superatom_text_layout(
                    fd["label"],
                    (float(nd["x"]), float(nd["y"])),
                    (float(par["x"]), float(par["y"])),
                    label_size=label_size,
                )

        # Evaluate steric clearance, bond crossings, and right-parenthesis clearance
        x_ca_p = float(mol_asm.nodes[c_a]["x"])
        x_obr_p = float(mol_asm.nodes[o_br]["x"])
        x_rb_p = min(0.45 * x_ca_p + 0.55 * x_obr_p, x_obr_p - 0.65 * label_size - 2.5)
        p_oc = (float(mol_asm.nodes[o_carb_a]["x"]), float(mol_asm.nodes[o_carb_a]["y"]))
        p_ob = (float(mol_asm.nodes[o_br]["x"]), float(mol_asm.nodes[o_br]["y"]))
        ra_nodes = [nid for nid in mol_asm.nodes if nid not in (c_a, o_carb_a, o_br)]
        min_clr = min(
            (
                min(
                    _dist_pt((float(mol_asm.nodes[nid]["x"]), float(mol_asm.nodes[nid]["y"])), p_oc),
                    _dist_pt((float(mol_asm.nodes[nid]["x"]), float(mol_asm.nodes[nid]["y"])), p_ob),
                )
                for nid in ra_nodes
            ),
            default=2.0 * bond_len,
        )
        cross_cnt = 0
        b_list = mol_asm.bonds
        for i_b in range(len(b_list)):
            u1, v1 = b_list[i_b]["b"], b_list[i_b]["e"]
            p1, p2 = (mol_asm.nodes[u1]["x"], mol_asm.nodes[u1]["y"]), (mol_asm.nodes[v1]["x"], mol_asm.nodes[v1]["y"])
            for j_b in range(i_b + 1, len(b_list)):
                u2, v2 = b_list[j_b]["b"], b_list[j_b]["e"]
                if {u1, v1} & {u2, v2}:
                    continue
                p3, p4 = (mol_asm.nodes[u2]["x"], mol_asm.nodes[u2]["y"]), (mol_asm.nodes[v2]["x"], mol_asm.nodes[v2]["y"])
                if _seg_intersect(p1, p2, p3, p4):
                    cross_cnt += 1

        max_ra_x = max((float(mol_asm.nodes[nid]["x"]) for nid in ra_nodes), default=-bond_len)
        # Also penalize any right-extending fragment/heteroatom label protruding into x_rb
        max_lbl_x = max_ra_x
        frag_ob_clr = 3.0 * bond_len
        for nid in ra_nodes:
            nd = mol_asm.nodes[nid]
            fd = nd.get("fragment_data")
            if fd:
                tl = fd["text_layout"]
                tw = max(12.0, len(fd["label"]) * 0.62 * label_size)
                rx_e = tl["x"] if tl["justification"] == "Right" else (tl["x"] + tw)
                max_lbl_x = max(max_lbl_x, rx_e)
                frag_ob_clr = min(frag_ob_clr, _dist_pt((float(nd["x"]), float(nd["y"])), p_ob))

        ok_pose = (
            cross_cnt == 0
            and min_clr >= 0.72 * bond_len
            and max_ra_x < x_rb_p - 3.0
            and max_lbl_x < x_rb_p - 1.5
        )
        # Prefer trigonal_120 pose with C=O UP (y < y_ca), max clearance from O_carb/O_br,
        # and bulky superatom labels (e.g. NO2 on MNBA) kept UP/LEFT away from the right parenthesis & O_br!
        carb_up_bonus = 20.0 if p_oc[1] < float(mol_asm.nodes[c_a]["y"]) - 5.0 else 0.0
        mode_bonus = 60.0 if mode == "trigonal_120" else 0.0
        frag_oc_clr = min(
            (
                _dist_pt((float(mol_asm.nodes[nid]["x"]), float(mol_asm.nodes[nid]["y"])), p_oc)
                for nid in ra_nodes
                if mol_asm.nodes[nid].get("fragment_data")
            ),
            default=2.0 * bond_len,
        )
        score = (
            mode_bonus
            + carb_up_bonus
            + min(min_clr, 2.0 * bond_len)
            + 0.4 * min(frag_oc_clr, 3.0 * bond_len)
            + 0.8 * min(frag_ob_clr, 3.5 * bond_len)
            - 200.0 * cross_cnt
            - max(0.0, max_lbl_x - (x_rb_p - 2.0)) * 25.0
        )
        return ok_pose, score

    best_cfg: Tuple[str, bool] = ("trigonal_120", False)
    best_key = (-1, -1e9)
    for mode_c in ("trigonal_120", "rigid_rot"):
        for yf_c in (False, True):
            ok_c, sc_c = _apply_pose(mode_c, yf_c)
            key_c = (1 if ok_c else 0, sc_c)
            if key_c > best_key:
                best_key = key_c
                best_cfg = (mode_c, yf_c)
    _apply_pose(best_cfg[0], best_cfg[1])

    # Mark bridging O explicitly as neutral zero-H "O" (never "OH"!)
    mol_asm.nodes[o_br]["num_h"] = 0
    mol_asm.nodes[o_br]["explicit_label"] = "O"

    # Compute exact visual bounding box of all atoms/labels LEFT of bridging O (and collect all label rects for clearance!)
    nbr_xs_m: Dict[str, List[float]] = {}
    for bd in mol_asm.bonds:
        u, v = bd["b"], bd["e"]
        if u in mol_asm.nodes and v in mol_asm.nodes:
            nbr_xs_m.setdefault(u, []).append(float(mol_asm.nodes[v]["x"]))
            nbr_xs_m.setdefault(v, []).append(float(mol_asm.nodes[u]["x"]))

    left_xs: List[float] = []
    left_ys: List[float] = []
    all_node_label_rects: List[Tuple[float, float, float, float]] = []
    for nid, nd in mol_asm.nodes.items():
        nx, ny = float(nd["x"]), float(nd["y"])
        rect_n: Optional[Tuple[float, float, float, float]] = None
        if nd.get("fragment_data"):
            fd = nd["fragment_data"]
            tl = fd["text_layout"]
            lbl_s = fd["label"]
            sp_n = parse_atom_label(lbl_s, default_size=label_size, style=style)
            rect_n = estimate_spans_bbox(sp_n, float(tl["x"]), float(tl["y"]), str(tl.get("justification", "Left")), label_size)
        elif nd.get("custom_text") or nd.get("explicit_label"):
            dlbl, just_n, tx_n, ty_n = resolve_atom_label_layout(nd, nbr_xs_m.get(nid, []), bond_len=bond_len, label_size=label_size)
            sp_n = parse_atom_label(dlbl, default_size=label_size, style=style)
            rect_n = estimate_spans_bbox(sp_n, tx_n, ty_n, just_n, label_size)
        elif int(nd.get("element", 6)) != 6:
            sym_n = str(nd.get("symbol") or "O")
            rect_n = _estimate_label_rect(sym_n, nx, ny + 0.35 * label_size, "Center", label_size * 0.95)
        if rect_n is not None:
            all_node_label_rects.append(rect_n)
        if nid != o_br:
            left_xs.extend([nx - 3.0, nx + 3.0])
            left_ys.extend([ny - 3.0, ny + 3.0])
            if rect_n is not None:
                left_xs.extend([rect_n[0], rect_n[2]])
                left_ys.extend([rect_n[1], rect_n[3]])

    x_ca = float(mol_asm.nodes[c_a]["x"])
    y_ca = float(mol_asm.nodes[c_a]["y"])
    x_obr = float(mol_asm.nodes[o_br]["x"])
    y_obr = float(mol_asm.nodes[o_br]["y"])

    min_x_left = min(left_xs) if left_xs else (x_ca - bond_len)
    max_x_left = max(left_xs) if left_xs else (x_ca + 4.0)
    min_y_left = min(left_ys) if left_ys else (y_ca - bond_len)
    max_y_left = max(left_ys) if left_ys else (y_ca + bond_len)

    # Guarantee the right parenthesis cleanly clears EVERY atom/label inside the bracket (e.g. ortho C2-Me
    # and carbonyl =O on 2,6-disubstituted anhydrides like MNBA) while leaving comfortable breathing room before O_br.
    min_rb_x = max(x_ca + 0.38 * (x_obr - x_ca), max_x_left + 4.5)
    max_rb_x = x_obr - 0.58 * label_size - 3.5
    if min_rb_x > max_rb_x:
        # Extend C_acyl -> O_br gently along its exact bond vector (capped at 1.48 BL for Gate 2 hygiene)
        vx_e, vy_e = x_obr - x_ca, y_obr - y_ca
        ln_e = math.hypot(vx_e, vy_e) or 1.0
        ux_e, uy_e = vx_e / ln_e, vy_e / ln_e
        if ux_e > 0.25:
            need_dx = (min_rb_x - max_rb_x) + 1.5
            new_ln = min(1.52 * bond_len, ln_e + need_dx / ux_e)
            mol_asm.nodes[o_br]["x"] = x_ca + ux_e * new_ln
            mol_asm.nodes[o_br]["y"] = y_ca + uy_e * new_ln
            x_obr = float(mol_asm.nodes[o_br]["x"])
            y_obr = float(mol_asm.nodes[o_br]["y"])
            max_rb_x = x_obr - 0.58 * label_size - 3.5

    x_lb = min_x_left - 5.0
    x_rb = min(max(0.38 * x_ca + 0.62 * x_obr, min_rb_x), max_rb_x) if max_rb_x >= min_rb_x else 0.5 * (min_rb_x + max_rb_x)
    y_top = min(min_y_left - 5.5, y_ca - 0.85 * bond_len)
    y_bot = max(max_y_left + 5.5, y_obr + 0.55 * bond_len)

    sub_size = round(0.78 * label_size, 1)
    x_sub = x_rb + 2.2
    y_sub = y_bot + 3.2
    sp_sub = parse_rich_text("2", default_size=sub_size, style=style)
    for _ in range(12):
        r_sub = estimate_spans_bbox(sp_sub, x_sub, y_sub, "Left", sub_size)
        min_sub_clr = min((_rects_clearance(r_sub, nr) for nr in all_node_label_rects), default=20.0)
        bond_gap = r_sub[1] - (max(y_ca, y_obr) + 2.0)
        if min_sub_clr >= 2.5 and bond_gap >= 2.5:
            break
        y_bot += 4.0
        y_sub = y_bot + 3.2

    base_mol_col = int(mol_asm.nodes[c_a].get("color_idx", 3))
    mol_asm.graphics.extend([
        {
            "kind": "bracket",
            "bracket_type": "Round",
            "p1": (x_lb, y_bot),
            "p2": (x_lb, y_top),
            "color_idx": base_mol_col,
            "lip_size": 60.0,
            "line_width": 1.3,
        },
        {
            "kind": "bracket",
            "bracket_type": "Round",
            "p1": (x_rb, y_top),
            "p2": (x_rb, y_bot),
            "color_idx": base_mol_col,
            "lip_size": 60.0,
            "line_width": 1.3,
        },
    ])
    mol_asm.captions.append({
        "text": "2",
        "x": x_sub,
        "y": y_sub,
        "justification": "Left",
        "color_idx": base_mol_col,
        "size": sub_size,
    })
    mol_asm.ir = ir
    mol_asm.ball_stitch_info = {"symmetric_anhydride": {"bridge_o_id": o_br, "carbonyl_c_id": c_a}}
    return mol_asm


def _extract_anomeric_h_request(
    highlights: List[Dict[str, Any]],
    style: Dict[str, Any],
) -> Tuple[bool, Optional[int]]:
    """Detect whether DisplayIntent highlights request explicit anomeric C1-H (and its color)."""
    want = False
    col: Optional[int] = None
    for hl in highlights:
        if not isinstance(hl, dict) or hl.get("style") == "halo":
            continue
        sem_tag = hl.get("semantic", "")
        hl_atoms = hl.get("atoms", [])
        hl_bonds = hl.get("bonds", [])
        if sem_tag == "anomeric_h" or "anomeric_h" in hl_atoms or "anomeric_h" in hl_bonds:
            want = True
            col = _resolve_color_idx(hl.get("color", "accent_blue"), style, default=4)
    return want, col


def _attach_anomeric_h_to_locked(
    locked: LockedSubgraph,
    ir: ChemIR,
    adj: Dict[str, List[str]],
    bond_len: float,
    color_idx: Optional[int] = None,
) -> None:
    """Attach explicit C1-H onto a locked pyranose/furanose BEFORE external stitching & energy relaxation."""
    m = locked.match
    if m.plugin_name not in ("pyranose", "furanose"):
        return
    c1 = m.atom_map.get("C1")
    if not c1 or c1 not in locked.coords or len(adj.get(c1, [])) != 3:
        return
    nbs_exo = [n for n in adj[c1] if n not in m.core_atom_ids]
    if len(nbs_exo) != 1:
        return
    nb_exo = nbs_exo[0]
    try:
        c1_air = ir.atom_by_id(c1)
        if int(c1_air.radical or 0) > 0:
            return
    except KeyError:
        pass
    if any(
        float(b.order or 1.0) >= 2.0 and c1 in (b.a, b.b)
        for b in ir.bonds
    ):
        return

    h_id = f"__h_anom_{c1}"
    if h_id in locked.extra_display_h:
        if color_idx is not None:
            locked.extra_display_h[h_id]["color_idx"] = color_idx
        return

    meta = locked.meta or {}
    view_m = str(meta.get("view", m.params.get("view", "default")))
    is_xflip = view_m == "x_flip"
    exo_up_m = m.params.get("exo_up_by_id", {})
    if nb_exo in exo_up_m:
        is_exo_up = bool(exo_up_m[nb_exo])
    elif nb_exo in locked.coords:
        is_exo_up = (
            locked.coords[nb_exo][1] > locked.coords[c1][1]
            if is_xflip
            else locked.coords[nb_exo][1] < locked.coords[c1][1]
        )
    else:
        is_exo_up = False

    h_disp = ""
    if m.plugin_name == "pyranose":
        from ..scaffolds.pyranose_chair import chair_exo_lobes
        conf_m = str(meta.get("conformer", m.params.get("conformer", "4C1")))
        lobes_m = chair_exo_lobes(conf_m, view_m)
        h_face = "down" if is_exo_up else "up"
        ang_h = math.radians(lobes_m["C1"][h_face][0][0])
    else:
        is_flat_pent = any(
            set(ac["sites"] if isinstance(ac, dict) else ac) == {"C2", "C3"}
            for ac in m.params.get("acetals", [])
        )
        if is_flat_pent:
            ang_h = math.radians(-56.0 if not is_exo_up else +20.0)
            h_disp = "WedgeBegin" if not is_exo_up else "WedgedHashBegin"
        else:
            ang_h = math.radians(-90.0 if not is_exo_up else +90.0)

    hx = locked.coords[c1][0] + 0.90 * bond_len * math.cos(ang_h)
    hy = locked.coords[c1][1] + 0.90 * bond_len * math.sin(ang_h)
    locked.coords[h_id] = (hx, hy)
    h_entry: Dict[str, Any] = {"parent": c1, "display": h_disp}
    if color_idx is not None:
        h_entry["color_idx"] = color_idx
    locked.extra_display_h[h_id] = h_entry


def _chair_has_c4_eq_sphere(
    ir: ChemIR,
    match: ScaffoldMatch,
    intent: DisplayIntent,
    adj: Dict[str, List[str]],
) -> bool:
    """Detect whether DisplayIntent attaches a substituent sphere / ball onto a pyranose chair's C4 branch."""
    if match.plugin_name != "pyranose" or "C4" not in match.atom_map:
        return False
    spheres_spec = list(getattr(intent, "substituent_spheres", None) or []) + list(getattr(intent, "balls", None) or [])
    if not spheres_spec:
        return False
    c4_id = match.atom_map["C4"]
    core_ids = set(match.core_atom_ids)
    c4_exos = [nb for nb in adj.get(c4_id, []) if nb not in core_ids]
    if not c4_exos:
        return False
    # Collect the exocyclic branch rooted at C4 (without crossing back into the pyranose ring or C6)
    c6_id = match.atom_map.get("C6")
    c4_branch: Set[str] = set()
    q_b = list(c4_exos)
    while q_b:
        cur_b = q_b.pop()
        if cur_b in c4_branch or cur_b in core_ids or cur_b == c6_id:
            continue
        c4_branch.add(cur_b)
        for nb_b in adj.get(cur_b, []):
            if nb_b not in c4_branch and nb_b not in core_ids and nb_b != c6_id:
                q_b.append(nb_b)
    c4_and_branch = {c4_id} | c4_branch
    c4_near_labels: Set[str] = set()
    c4_has_wildcard = False
    for aid_n in c4_exos + [x for nb in c4_exos for x in adj.get(nb, []) if x != c4_id]:
        try:
            a_ir = ir.atom_by_id(aid_n)
            lbl_n = str(a_ir.label or "").strip()
            if lbl_n:
                c4_near_labels.add(lbl_n)
            if a_ir.element == "*":
                c4_has_wildcard = True
        except KeyError:
            pass

    for sp in spheres_spec:
        if not isinstance(sp, dict):
            continue
        sp_res = sp.get("residue") or sp.get("match_id")
        if sp_res and str(sp_res) != str(match.match_id):
            continue
        for sk in ("site", "position", "role"):
            sv = str(sp.get(sk) or "").strip().upper()
            if sv in ("C4", "O4", "4"):
                return True
        has_explicit_target = False
        for ak in ("atom", "attach_atom", "attach_atom_id", "atom_id", "node", "target"):
            av = sp.get(ak)
            if av:
                has_explicit_target = True
                if str(av) in c4_and_branch:
                    return True
        for lk in ("atoms", "subgraph_atoms"):
            lv = sp.get(lk)
            if isinstance(lv, (list, tuple)) and lv:
                has_explicit_target = True
                exp_s = _expand_subgraph_selector(list(lv), ir)
                if exp_s & c4_and_branch:
                    return True
        for gk in ("group", "label"):
            gv = str(sp.get(gk) or "").strip()
            if gv and gv in c4_near_labels:
                return True
        if c4_has_wildcard and (not has_explicit_target) and sp.get("node_idx") is None and sp.get("node_index") is None:
            return True
    return False


def _resolve_terminal_carbons_mode(intent: DisplayIntent, style: Dict[str, Any]) -> str:
    """Resolve unified terminal_carbons display policy across intent, style_overrides, and style pack."""
    so_dict = intent.style_overrides or {}
    raw_tc = (
        getattr(intent, "terminal_carbons", None)
        or so_dict.get("terminal_carbons")
        or style.get("terminal_carbons")
    )
    if raw_tc:
        return str(raw_tc).strip().lower()
    if getattr(intent, "explicit_methyl", None) or so_dict.get("explicit_methyl") or style.get("explicit_methyl"):
        return "all_me"
    if (
        getattr(intent, "explicit_heteroatom_me", None)
        or so_dict.get("explicit_heteroatom_me")
        or style.get("explicit_heteroatom_me")
    ):
        return "hetero_me"
    return "skeletal"


def _assemble_core(
    ir: ChemIR,
    intent: DisplayIntent,
    style: Dict[str, Any],
    abbr_registry: AbbreviationRegistry,
    scaffold_registry,
    bond_len: float,
    label_size: float,
) -> AssembledMolecule:
    non_h_atoms = [a for a in ir.atoms if a.element != "H"]
    has_explicit_coords = bool(non_h_atoms) and all(
        getattr(a, "x", None) is not None and getattr(a, "y", None) is not None
        for a in non_h_atoms
    )
    scaffolds_opt = getattr(intent, "scaffolds", None)
    if scaffolds_opt is None and isinstance(intent.orientations, dict):
        scaffolds_opt = (intent.orientations.get("__molecule__") or {}).get("scaffolds")
    skip_scaffolds = (
        has_explicit_coords
        or scaffolds_opt is False
        or (
            scaffolds_opt is not None
            and str(scaffolds_opt).strip().lower() in ("none", "off", "false", "coordgen_only", "generic_2d")
        )
    )
    alkyne_dir_opt = getattr(intent, "alkyne_dir", None)
    if alkyne_dir_opt is None and isinstance(intent.orientations, dict):
        alkyne_dir_opt = (intent.orientations.get("__molecule__") or {}).get("alkyne_dir")
    alkyne_dir_norm = str(alkyne_dir_opt or "auto").strip().lower()

    fold_hint_opt = getattr(intent, "fold_hint", None)
    if fold_hint_opt is None and isinstance(intent.orientations, dict):
        fold_hint_opt = (intent.orientations.get("__molecule__") or {}).get("fold_hint")
    fold_hint_norm = str(fold_hint_opt or "auto").strip().lower()
    if fold_hint_norm == "alkyne_up" and alkyne_dir_norm == "auto":
        alkyne_dir_norm = "up"
    elif fold_hint_norm == "alkyne_down" and alkyne_dir_norm == "auto":
        alkyne_dir_norm = "down"

    transform_opt = getattr(intent, "transform", None)
    if transform_opt is None and isinstance(intent.orientations, dict):
        transform_opt = (intent.orientations.get("__molecule__") or {}).get("transform")
    transform_norm = _parse_transform_spec(transform_opt)

    dir_face_spec, legacy_face_hints = _parse_face_toward_config(getattr(intent, "face_toward", None))

    if not skip_scaffolds:
        anh_asm = _try_assemble_symmetric_anhydride(
            ir, intent, style, abbr_registry, scaffold_registry, bond_len, label_size
        )
        if anh_asm is not None:
            return anh_asm

    tc_mode_eff = _resolve_terminal_carbons_mode(intent, style)
    diagnostics: List[Dict[str, Any]] = []
    highlights = list(intent.highlights or [])

    # 1. Match all scaffolds (excluding any residue explicitly requested as flat 'mills' projection,
    #    and excluding furanoses residing inside foldable nucleotide superatoms like UDP/GDP/CMP)
    raw_hits = [] if skip_scaffolds else scaffold_registry.match_all(ir, intent=intent)
    raw_expand_list = list(intent.abbreviate.get("expand", []) or [])
    if getattr(intent, "abbreviate_exclude", None):
        for _ex_it in intent.abbreviate_exclude:
            if _ex_it not in raw_expand_list:
                raw_expand_list.append(_ex_it)
    expand_atoms = _expand_subgraph_selector(raw_expand_list, ir)
    auto_fold = False if has_explicit_coords else bool(intent.abbreviate.get("auto_fold", True))
    force_abbr = {} if has_explicit_coords else dict(intent.abbreviate.get("force_abbreviate", {}))
    # Map any group names in abbreviate_exclude / abbreviate.expand (e.g. "SO2Me", "Ms", "OAc")
    # directly into force_abbr[label] = False so superatom folding skips them reliably.
    if raw_expand_list:
        for _ex_lbl in expand_abbreviate_exclude(raw_expand_list):
            if _ex_lbl not in force_abbr:
                force_abbr[_ex_lbl] = False
    if alkyne_dir_norm in ("up", "down") and force_abbr.get("OABz") is not True:
        force_abbr["OABz"] = False
    if fold_hint_norm == "pseudo_ring_6":
        for _alk_lbl in ("All", "OAll"):
            if force_abbr.get(_alk_lbl) is not True:
                force_abbr[_alk_lbl] = False

    if auto_fold and any(m.plugin_name == "furanose" and m.params.get("auto_matched") for _, m in raw_hits):
        nuc_labels = {e.label for e in abbr_registry.entries if e.category == "nucleotide"}
        if nuc_labels:
            pyr_prot: Set[str] = set()
            for _, pm in raw_hits:
                if pm.plugin_name == "pyranose":
                    pyr_prot |= set(pm.core_atom_ids)
                    if "C6" in pm.atom_map:
                        pyr_prot.add(pm.atom_map["C6"])
            # Also seed from all non-furanose ring atoms so detached nucleotides fold cleanly
            for _, pm in raw_hits:
                if pm.plugin_name != "furanose":
                    pyr_prot |= set(pm.core_atom_ids)
            if pyr_prot:
                nuc_fold = fold_superatoms(
                    ir,
                    protected_atom_ids=pyr_prot,
                    expand_atoms=expand_atoms,
                    allowed_labels=nuc_labels,
                    auto_fold=True,
                    force_abbreviate=force_abbr,
                    registry=abbr_registry,
                )
                nuc_branch_atoms: Set[str] = set()
                for sa in nuc_fold.superatoms.values():
                    if sa.label in nuc_labels:
                        nuc_branch_atoms |= set(sa.branch_atom_ids)
                if nuc_branch_atoms:
                    raw_hits = [
                        (plug, m) for (plug, m) in raw_hits
                        if not (
                            m.plugin_name == "furanose"
                            and m.params.get("auto_matched")
                            and set(m.core_atom_ids) <= nuc_branch_atoms
                        )
                    ]

    scaffold_hits = [
        (plug, m) for (plug, m) in raw_hits
        if intent.orientations.get(m.match_id, {}).get("projection") != "mills"
    ]
    protected_ids: Set[str] = set()
    for _, m in scaffold_hits:
        protected_ids |= set(m.core_atom_ids)

    # Also protect atoms that bridge two scaffolds, plus ring carbons C6 (hexopyranose) / C5 (hexofuranose) if needed,
    # Wait: allow C6-OR (where OR is OBn/OBz) to fold while keeping C6 itself!
    # So only protect scaffold core_atom_ids + acetal ketal carbons/oxygens + linkage bridge atoms + C6 carbon + hexofuranose C5/C6!
    adj = {a.id: ir.neighbor_ids(a.id) for a in ir.atoms}
    # Protect any ring atom that is inside an acetal / spiro ring attached to a sugar scaffold!
    for _, m in scaffold_hits:
        if m.plugin_name not in ("pyranose", "furanose"):
            continue
        # Protect C6 carbon and any multi-carbon glycerol sidechain carbons (Kdo C7-C8, Neu5Ac C7-C8-C9)
        # so protecting groups on O7/O8/O9 fold cleanly into crisp OAc/OBn/OBz superatoms!
        if "C6" in m.atom_map:
            protected_ids.add(m.atom_map["C6"])
        for g_cid in m.params.get("glycerol_carbons", ()):
            protected_ids.add(g_cid)
        if m.plugin_name == "furanose" and "C5" in m.atom_map:
            protected_ids.add(m.atom_map["C5"])
        # Protect cyclic acetal ring atoms (both explicit acetals and auto-detected 2,3 / 3,4 / 4,6 / 5,6 rings)
        acetal_site_pairs = [
            tuple(ac["sites"] if isinstance(ac, dict) else ac)
            for ac in m.params.get("acetals", [])
            if len(ac["sites"] if isinstance(ac, dict) else ac) == 2
        ]
        for ra, rb in (("C1", "C2"), ("C2", "C3"), ("C3", "C4"), ("C4", "C6"), ("C5", "C6")):
            if ra in m.atom_map and rb in m.atom_map and (ra, rb) not in acetal_site_pairs:
                acetal_site_pairs.append((ra, rb))
        for ra, rb in acetal_site_pairs:
            sa_id, sb_id = m.atom_map.get(ra), m.atom_map.get(rb)
            if not sa_id or not sb_id:
                continue
            s0_nbs = [x for x in adj[sa_id] if x not in m.core_atom_ids and x != m.atom_map.get("C5")]
            s1_nbs = [x for x in adj[sb_id] if x not in m.core_atom_ids and x != m.atom_map.get("C5")]
            for oa in s0_nbs:
                for ob in s1_nbs:
                    if oa == ob:
                        continue
                    common = (set(adj[oa]) & set(adj[ob])) - m.core_atom_ids - {sa_id, sb_id}
                    if common:
                        protected_ids.add(oa)
                        protected_ids.add(ob)
                        protected_ids.update(common)
                        for ck in common:
                            for sub in adj[ck]:
                                if sub not in (oa, ob) and ir.atom_by_id(sub).element == "C" and len(adj[sub]) == 1:
                                    protected_ids.add(sub)

    # Also protect any atom that connects >=2 distinct scaffold matches
    atom_to_scaffolds: Dict[str, Set[int]] = {}
    for sidx, (_, m) in enumerate(scaffold_hits):
        for cid in m.core_atom_ids:
            for nb in adj.get(cid, []):
                if nb not in protected_ids:
                    atom_to_scaffolds.setdefault(nb, set()).add(sidx)
    for aid, touched in atom_to_scaffolds.items():
        if len(touched) >= 2:
            protected_ids.add(aid)

    # 2. Superatom folding (including non-sugar organic/organometallic molecules)!
    if not scaffold_hits and (auto_fold or force_abbr) and len(ir.atoms) >= 5:
        _non_metals = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}
        special_core: Set[str] = {
            a.id for a in ir.atoms
            if _element_z(a.element) == 0
            or _element_z(a.element) not in _non_metals
            or int(a.radical or 0) != 0
            or bool(a.label)
        }
        for b_ir in ir.bonds:
            if b_ir.kind != "covalent":
                special_core.add(b_ir.a)
                special_core.add(b_ir.b)
        from ..superatom.fragment_engine import _branch_to_star_mol, _build_adj

        amap_ns, adj_ns = _build_adj(ir)
        all_ids = {a.id for a in ir.atoms}
        ring_cnt_est = max(0, len(ir.bonds) - len(ir.atoms) + 1)
        candidates: List[Tuple[int, int, str, Set[str], str]] = []
        for b_ir in ir.bonds:
            if b_ir.kind != "covalent":
                continue
            for p, r in ((b_ir.a, b_ir.b), (b_ir.b, b_ir.a)):
                comp: Set[str] = set()
                q_bfs = [r]
                touches_p_ring = False
                while q_bfs:
                    cur = q_bfs.pop()
                    if cur in comp:
                        continue
                    comp.add(cur)
                    for nb, _ in adj_ns.get(cur, []):
                        if cur == r and nb == p:
                            continue
                        if nb == p:
                            touches_p_ring = True
                            continue
                        if nb not in comp:
                            q_bfs.append(nb)
                if touches_p_ring or len(comp) < 2 or (comp & special_core) or (comp & expand_atoms):
                    continue
                if len(all_ids) - len(comp) < (1 if special_core else 2):
                    continue
                bmol = _branch_to_star_mol(p, r, comp, amap_ns, ir)
                if bmol is None:
                    continue
                entry = abbr_registry.match_branch(bmol, parent_atomic_num=_element_z(amap_ns[p].element))
                if entry is None:
                    continue
                if entry.label == "N2" and amap_ns[p].element != "C":
                    continue
                if force_abbr.get(entry.label) is False:
                    continue
                if not auto_fold and force_abbr.get(entry.label) is not True:
                    continue
                if entry.priority < 65 and force_abbr.get(entry.label) is not True:
                    continue
                if not special_core and ring_cnt_est == 1 and entry.label in ("Ph", "Mes", "Dipp") and force_abbr.get(entry.label) is not True:
                    continue
                if not special_core and entry.label in ("PPh2", "PCy2", "P(tBu)2", "P(o-Tol)2") and (len(all_ids) - len(comp)) <= 7 and force_abbr.get(entry.label) is not True:
                    continue
                candidates.append((int(entry.priority), len(comp), r, comp, entry.label))

        candidates.sort(key=lambda x: (x[0], x[1], x[2]), reverse=True)
        picked: Set[str] = set()
        for _, _, _, comp, _ in candidates:
            if comp & picked:
                continue
            rem = all_ids - (picked | comp)
            if len(rem) < (1 if special_core else 2) or (special_core and not (special_core <= rem)):
                continue
            start_rem = next(iter(rem))
            seen_rem: Set[str] = {start_rem}
            qr = [start_rem]
            while qr:
                c_r = qr.pop()
                for nb_r in adj.get(c_r, []):
                    if nb_r in rem and nb_r not in seen_rem:
                        seen_rem.add(nb_r)
                        qr.append(nb_r)
            if len(seen_rem) != len(rem):
                continue
            picked |= comp
        if picked:
            protected_ids = all_ids - picked

    if has_explicit_coords:
        protected_ids = {a.id for a in ir.atoms}

    folded = fold_superatoms(
        ir,
        protected_atom_ids=protected_ids,
        expand_atoms=expand_atoms,
        auto_fold=auto_fold,
        force_abbreviate=force_abbr,
        registry=abbr_registry,
    )

    kept_ids = set(folded.kept_atom_ids)
    superatoms = dict(folded.superatoms)

    # Fold single-attachment -[Au]P(c1ccccc1)(c1ccccc1)c1ccccc1 into compact superatom AuPPh3
    # (flips automatically to Ph3PAu when left-facing via rich_text.flip_left_chem_label!).
    if (
        not has_explicit_coords
        and (auto_fold or force_abbr.get("AuPPh3") is True)
        and force_abbr.get("AuPPh3") is not False
    ):
        from ..superatom.fragment_engine import _branch_to_star_mol, _build_adj

        amap_au, adj_au = _build_adj(ir)
        all_ids_au = {a.id for a in ir.atoms}
        core_all_au: Set[str] = set()
        for _, m_au in scaffold_hits:
            core_all_au |= set(m_au.core_atom_ids)
        for a_au in ir.atoms:
            au_id = a_au.id
            if (
                a_au.element != "Au"
                or au_id not in kept_ids
                or au_id in core_all_au
                or au_id in expand_atoms
            ):
                continue
            nbs_au = adj_au.get(au_id, [])
            if len(nbs_au) != 2:
                continue
            if any(b_au.kind != "covalent" or abs(float(b_au.order or 1.0) - 1.0) > 1e-3 for _, b_au in nbs_au):
                continue
            p_cand = [nb for nb, _ in nbs_au if amap_au[nb].element == "P"]
            host_cand = [nb for nb, _ in nbs_au if amap_au[nb].element != "P"]
            if len(p_cand) != 1 or len(host_cand) != 1:
                continue
            p_id, parent_id = p_cand[0], host_cand[0]
            # Collect full branch starting from au_id away from parent_id
            comp_au: Set[str] = set()
            q_au = [au_id]
            touches_host = False
            while q_au:
                cur_au = q_au.pop()
                if cur_au in comp_au:
                    continue
                comp_au.add(cur_au)
                for nb_u, b_u in adj_au.get(cur_au, []):
                    if cur_au == au_id and nb_u == parent_id:
                        continue
                    if nb_u == parent_id:
                        touches_host = True
                        continue
                    if b_u.kind != "covalent":
                        touches_host = True
                        continue
                    if nb_u not in comp_au:
                        q_au.append(nb_u)
            if touches_host or len(comp_au) != 20 or (comp_au & expand_atoms) or (comp_au & core_all_au):
                continue
            rem_au = all_ids_au - comp_au
            if len(rem_au) < 2:
                continue
            # Verify P + 3 unsubstituted phenyls (18 C + 1 P + 1 Au = 20 heavy atoms)
            elem_cnt_au: Dict[str, int] = {}
            for cid_u in comp_au:
                el_u = amap_au[cid_u].element
                elem_cnt_au[el_u] = elem_cnt_au.get(el_u, 0) + 1
            if elem_cnt_au != {"Au": 1, "P": 1, "C": 18}:
                continue
            bmol_au = _branch_to_star_mol(parent_id, au_id, comp_au, amap_au, ir)
            if bmol_au is None:
                continue
            # Exact subgraph check against [*][Au]P(c1ccccc1)(c1ccccc1)c1ccccc1 (charge-agnostic topology)
            p_branch_mol = _branch_to_star_mol(au_id, p_id, comp_au - {au_id}, amap_au, ir)
            if p_branch_mol is None:
                continue
            p_entry = abbr_registry.match_branch(p_branch_mol, parent_atomic_num=79)
            if p_entry is None or p_entry.label != "PPh3":
                continue
            smi_star_au = Chem.MolToSmiles(bmol_au, isomericSmiles=True)
            for cid_u in comp_au:
                if cid_u != au_id:
                    kept_ids.discard(cid_u)
                    superatoms.pop(cid_u, None)
            superatoms[au_id] = FoldedSuperatom(
                attach_atom_id=au_id,
                parent_atom_id=parent_id,
                label="AuPPh3",
                branch_atom_ids=comp_au,
                branch_smiles_star=smi_star_au,
            )

    # Helper to compute coords + bond_styles
    coords: Dict[str, Tuple[float, float]] = {}
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = {}
    crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]] = []
    z_overrides: Dict[Tuple[str, str], int] = {}
    extra_display_h: Dict[str, Dict[str, Any]] = {}
    locked_oxo_meta: Dict[str, Tuple[str, str, float]] = {}
    scaffold_label_just_hints: Dict[str, str] = {}
    energy_report: Optional[Dict[str, Any]] = None
    bond_pairs_all = [(b.a, b.b) for b in ir.bonds if b.a in kept_ids and b.b in kept_ids]
    adj_kept = {aid: [n for n in adj.get(aid, []) if n in kept_ids] for aid in kept_ids}
    oriented_ph_parents: Set[str] = set()
    _intent_oxo_conf = getattr(intent, "oxocarbenium_conformer", None)
    _intent_conf = getattr(intent, "conformer", None)
    _active_seed = None if getattr(intent, "inherit_pose", None) is False else getattr(intent, "_pose_seed", None)
    transform_handled_by_sugar = False
    face_toward_handled_by_sugar = False

    if not scaffold_hits:
        if has_explicit_coords:
            raw_xy: Dict[str, Tuple[float, float]] = {
                a.id: (float(getattr(a, "x")), float(getattr(a, "y")))
                for a in ir.atoms
                if getattr(a, "x", None) is not None and getattr(a, "y", None) is not None
            }
            bond_dists = sorted(
                d
                for d in (
                    math.hypot(raw_xy[b.a][0] - raw_xy[b.b][0], raw_xy[b.a][1] - raw_xy[b.b][1])
                    for b in ir.bonds
                    if b.a in raw_xy and b.b in raw_xy
                )
                if d > 1e-6
            )
            if bond_dists:
                nd_b = len(bond_dists)
                med_d = bond_dists[nd_b // 2] if (nd_b % 2 == 1) else 0.5 * (bond_dists[nd_b // 2 - 1] + bond_dists[nd_b // 2])
                scale_xy = bond_len if med_d < 5.0 else 1.0
            else:
                pts_r = list(raw_xy.values())
                pair_dists = sorted(
                    d
                    for i_p in range(len(pts_r))
                    for j_p in range(i_p + 1, len(pts_r))
                    if (d := math.hypot(pts_r[i_p][0] - pts_r[j_p][0], pts_r[i_p][1] - pts_r[j_p][1])) > 1e-6
                )
                if pair_dists:
                    med_p = pair_dists[len(pair_dists) // 2]
                    scale_xy = bond_len if med_p < 5.0 else 1.0
                else:
                    scale_xy = 1.0
            coords = {
                aid: (xy[0] * scale_xy, xy[1] * scale_xy)
                for aid, xy in raw_xy.items()
                if aid in kept_ids
            }
            # Place any explicit H atoms lacking explicit x/y cleanly off their neighbor
            for aid in sorted(kept_ids):
                if aid not in coords:
                    nbs_h = [nb for nb in adj_kept.get(aid, ()) if nb in coords]
                    if nbs_h:
                        px_h, py_h = coords[nbs_h[0]]
                        coords[aid] = (px_h, py_h - 0.85 * bond_len)
            bond_styles = {}
        else:
            # Pure generic molecule via RDKit rdCoordGen!
            coords, bond_styles = layout_subgraph_coordgen(ir, kept_ids, bond_len=bond_len)
            oriented_ph_parents = _orient_symmetric_diaryl_phosphine_oxide(
                ir=ir,
                kept_ids=kept_ids,
                superatoms=superatoms,
                coords=coords,
                adj_kept=adj_kept,
                bond_pairs_all=bond_pairs_all,
                bond_styles=bond_styles,
                extra_display_h=extra_display_h,
                bond_len=bond_len,
            )
        mol_ori_cfg = intent.orientations.get("__molecule__", {}) if isinstance(intent.orientations, dict) else {}
        rot_deg_mol = float(mol_ori_cfg.get("rotate_deg", 0.0)) if isinstance(mol_ori_cfg, dict) else 0.0
        if (
            abs(rot_deg_mol) <= 1e-3
            and (not has_explicit_coords)
            and _active_seed is not None
            and getattr(_active_seed, "core_angle_deg_30", None) is not None
            and not (isinstance(mol_ori_cfg, dict) and "rotate_deg" in mol_ori_cfg)
        ):
            from .pose_seed import measure_core_angle_deg_30
            tmp_nodes_s = {
                aid: {"x": coords[aid][0], "y": coords[aid][1], "element": _element_z(ir.atom_by_id(aid).element)}
                for aid in coords
                if aid in kept_ids
            }
            tmp_bonds_s = [
                {"b": b.a, "e": b.b, "order": b.order}
                for b in ir.bonds
                if b.a in tmp_nodes_s and b.b in tmp_nodes_s
            ]
            cur_ang_30 = measure_core_angle_deg_30(tmp_nodes_s, tmp_bonds_s)
            if cur_ang_30 is not None:
                delta_30 = ((int(_active_seed.core_angle_deg_30) - cur_ang_30 + 180) % 360) - 180
                if abs(delta_30) >= 15:
                    rot_deg_mol = float(delta_30)
        if abs(rot_deg_mol) > 1e-3:
            rot_rad_mol = math.radians(rot_deg_mol)
            for k in list(coords.keys()):
                coords[k] = _rot_xy(coords[k], rot_rad_mol)
        # Auto-mark internal bridged-cage crossings (e.g. 1-adamantyl) with CrossingBonds + Z separation
        for i_gb in range(len(bond_pairs_all)):
            u1, v1 = bond_pairs_all[i_gb]
            if u1 not in coords or v1 not in coords:
                continue
            for j_gb in range(i_gb + 1, len(bond_pairs_all)):
                u2, v2 = bond_pairs_all[j_gb]
                if {u1, v1} & {u2, v2} or u2 not in coords or v2 not in coords:
                    continue
                if _seg_intersect(coords[u1], coords[v1], coords[u2], coords[v2]):
                    crossing_pairs.append(((u1, v1), (u2, v2)))
                    z_overrides.setdefault((u1, v1), 5)
                    z_overrides.setdefault((u2, v2), -5)
        known_generic_cross = {tuple(sorted((tuple(sorted(p1)), tuple(sorted(p2))))) for p1, p2 in crossing_pairs}
        rep = evaluate_layout_energy(
            coords=coords,
            ir=ir,
            adj=adj_kept,
            bond_pairs=bond_pairs_all,
            superatoms=superatoms,
            exo_priors=[],
            bridges=[],
            known_crossings=known_generic_cross,
            bond_len=bond_len,
            label_size=label_size,
            record_hotspots=True,
        )
        energy_report = {"total": rep.total, "terms": rep.terms, "hotspots": rep.hotspots}
    elif len(scaffold_hits) == 1:
        # Single scaffold (possibly + external substituents / spiro / aryl-C-glycoside!)
        plug, match = scaffold_hits[0]
        want_anom_h, anom_h_col = _extract_anomeric_h_request(highlights, style)
        base_opts = dict(intent.orientations.get(match.match_id) or {})
        if match.plugin_name == "pyranose":
            if "oxocarbenium_conformer" not in base_opts and _intent_oxo_conf:
                base_opts["oxocarbenium_conformer"] = _intent_oxo_conf
            if "conformer" not in base_opts and _intent_conf:
                base_opts["conformer"] = _intent_conf
        elif match.plugin_name == "furanose":
            _fur_c = _intent_oxo_conf or _intent_conf
            if "conformer" not in base_opts and _fur_c and str(_fur_c).strip().lower() in ("3e", "e3", "envelope_330", "bicyclic_330"):
                base_opts["conformer"] = _fur_c
        seed_injected_c6 = False
        if _active_seed is not None and match.plugin_name == "pyranose":
            if "view" not in base_opts and getattr(_active_seed, "ring_xflip", False):
                base_opts["view"] = "x_flip"
            seed_c6 = getattr(_active_seed, "c6_rotamer", None)
            if "c6_rotamer" not in base_opts and seed_c6:
                if seed_c6 == "left_180":
                    base_opts["c6_rotamer"] = "left"
                    base_opts.pop("_c4_eq_has_sphere", None)
                    seed_injected_c6 = True
                elif seed_c6 == "upright_-28":
                    base_opts["c6_rotamer"] = "right"
                    if getattr(_active_seed, "c6_compact", False):
                        base_opts["_c4_eq_has_sphere"] = True
                    seed_injected_c6 = True
        if "c6_rotamer" not in base_opts and _chair_has_c4_eq_sphere(ir, match, intent, adj):
            base_opts["_c4_eq_has_sphere"] = True

        # Canonical 3D chirality-preserving flips on sugar scaffolds (pyranose chair / furanose Haworth):
        # pyranose y_flip is genuine 3D R_y(180) viewed from above (O5-C5 FRONT BOTTOM BOLD, C1 left, C4 right!).
        # pyranose x_flip is R_x(180) = (x, -y, -z) (vertical flip).
        # furanose left_anomer is R_y(180) = (-x, y, -z); left_anomer + rotate_deg=180 is R_x(180) = (x, -y, -z).
        if match.plugin_name in ("pyranose", "furanose") and transform_norm in ("rotate_180_h", "rotate_180_v") and "view" not in base_opts:
            cur_rdeg = float(base_opts.get("rotate_deg", 0.0))
            if match.plugin_name == "pyranose":
                base_opts["view"] = "y_flip" if transform_norm == "rotate_180_h" else "x_flip"
            else:
                base_opts["view"] = "left_anomer"
                if transform_norm == "rotate_180_v":
                    base_opts["rotate_deg"] = (cur_rdeg + 180.0) % 360.0
            transform_handled_by_sugar = True

        def _run_single_scaffold(opts_run: Dict[str, Any]):
            c_loc: Dict[str, Tuple[float, float]] = {}
            bs_loc: Dict[Tuple[str, str], Dict[str, Any]] = {}
            cp_loc: List[Tuple[Tuple[str, str], Tuple[str, str]]] = []
            zo_loc: Dict[Tuple[str, str], int] = {}
            eh_loc: Dict[str, Dict[str, Any]] = {}
            adj_loc = {k: list(v) for k, v in adj_kept.items()}
            bp_loc = list(bond_pairs_all)

            opts_with_lsz = dict(opts_run)
            opts_with_lsz.setdefault("label_size", label_size)
            lk_loc = plug.layout_2d(ir, match, bond_len=bond_len, options=opts_with_lsz)
            if want_anom_h:
                _attach_anomeric_h_to_locked(lk_loc, ir, adj, bond_len, color_idx=anom_h_col)
            c_loc.update(lk_loc.coords)
            bs_loc.update(lk_loc.bond_styles)
            cp_loc.extend(lk_loc.extra_crossing_pairs)
            zo_loc.update(lk_loc.z_overrides)
            if lk_loc.extra_display_h:
                eh_loc.update(lk_loc.extra_display_h)
                for h_id, h_info in lk_loc.extra_display_h.items():
                    pid = h_info["parent"]
                    adj_loc.setdefault(pid, []).append(h_id)
                    adj_loc[h_id] = [pid]
                    bp_loc.append((pid, h_id))

            placed_set = set(c_loc.keys())
            unplaced_loc = {aid for aid in kept_ids if aid not in placed_set}
            stitched_frozen: Set[str] = set()
            if unplaced_loc:
                stitched_frozen = _stitch_external_subgraphs(
                    ir=ir,
                    locked=[lk_loc],
                    unplaced=unplaced_loc,
                    kept_ids=kept_ids,
                    superatoms=superatoms,
                    coords=c_loc,
                    bond_styles=bs_loc,
                    bond_len=bond_len,
                    label_size=label_size,
                )
                _refine_axial_c1_sidechains(
                    lk=lk_loc,
                    ir=ir,
                    coords=c_loc,
                    adj_loc=adj_loc,
                    bp_loc=bp_loc,
                    superatoms=superatoms,
                    stitched_frozen=stitched_frozen,
                    bond_len=bond_len,
                )
                ext_bonds = [
                    (u, v) for u, v in bp_loc
                    if u in unplaced_loc and v in unplaced_loc and u in c_loc and v in c_loc
                ]
                for i_eb in range(len(ext_bonds)):
                    u1, v1 = ext_bonds[i_eb]
                    for j_eb in range(i_eb + 1, len(ext_bonds)):
                        u2, v2 = ext_bonds[j_eb]
                        if {u1, v1} & {u2, v2}:
                            continue
                        if _seg_intersect(c_loc[u1], c_loc[v1], c_loc[u2], c_loc[v2]):
                            k1_e = (u1, v1)
                            k2_e = (u2, v2)
                            cp_loc.append((k1_e, k2_e))
                            zo_loc.setdefault(k1_e, 5)
                            zo_loc.setdefault(k2_e, -5)

            rot_deg = float(opts_run.get("rotate_deg", 0.0))
            rot_rad = math.radians(rot_deg)
            if abs(rot_deg) > 1e-3:
                for k in list(c_loc.keys()):
                    c_loc[k] = _rot_xy(c_loc[k], rot_rad)

            priors_loc = build_priors_for_locked(lk_loc, ir, rot_rad, set(match.core_atom_ids))
            _postprocess_chair_priors(priors_loc, lk_loc, rot_rad, ir)
            known_cross_loc = {tuple(sorted((tuple(sorted(p1)), tuple(sorted(p2))))) for p1, p2 in cp_loc}
            frozen_loc = (
                set(match.core_atom_ids)
                | set(lk_loc.meta.get("protected_tail_ids", ()))
                | set(unplaced_loc)
                | stitched_frozen
                | set(lk_loc.extra_display_h.keys())
            )
            if match.plugin_name in ("pyranose", "furanose") and "C6" in match.atom_map:
                frozen_loc.add(match.atom_map["C6"])
            if match.plugin_name == "furanose" and "C5" in match.atom_map:
                frozen_loc.add(match.atom_map["C5"])
            sc_meta_loc = [{
                "idx": 0,
                "cx": sum(c_loc[a][0] for a in match.core_atom_ids if a in c_loc) / max(1, len(match.core_atom_ids)),
                "cy": sum(c_loc[a][1] for a in match.core_atom_ids if a in c_loc) / max(1, len(match.core_atom_ids)),
                "rot_deg": rot_deg,
                "view": lk_loc.meta.get("view", "default"),
            }]
            rep_loc = relax_peripheral_energy(
                coords=c_loc,
                ir=ir,
                adj=adj_loc,
                bond_pairs=bp_loc,
                superatoms=superatoms,
                exo_priors=priors_loc,
                bridges=[],
                known_crossings=known_cross_loc,
                frozen_ids=frozen_loc,
                bond_len=bond_len,
                label_size=label_size,
                scaffold_meta=sc_meta_loc,
                terminal_carbons=tc_mode_eff,
            )
            if unplaced_loc:
                _relax_stitched_rotamers(
                    coords=c_loc,
                    ir=ir,
                    locked_list=[lk_loc],
                    adj_kept=adj_loc,
                    bond_pairs=bp_loc,
                    superatoms=superatoms,
                    bond_styles=bs_loc,
                    exo_priors=priors_loc,
                    known_cross=known_cross_loc,
                    bond_len=bond_len,
                    label_size=label_size,
                    scaffold_meta=sc_meta_loc,
                )
                rep_loc = relax_peripheral_energy(
                    coords=c_loc,
                    ir=ir,
                    adj=adj_loc,
                    bond_pairs=bp_loc,
                    superatoms=superatoms,
                    exo_priors=priors_loc,
                    bridges=[],
                    known_crossings=known_cross_loc,
                    frozen_ids=frozen_loc,
                    bond_len=bond_len,
                    label_size=label_size,
                    scaffold_meta=sc_meta_loc,
                    terminal_carbons=tc_mode_eff,
                )
            return lk_loc, rep_loc, c_loc, bs_loc, cp_loc, zo_loc, eh_loc, adj_loc, bp_loc, unplaced_loc

        locked, rep, c_win, bs_win, cp_win, zo_win, eh_win, adj_win, bp_win, unplaced = _run_single_scaffold(base_opts)

        # Discrete 2-state {normal, left_facing_xflip} directional face_toward for sugars (ZERO upside-down/sideways sugars!).
        if (
            match.plugin_name in ("pyranose", "furanose")
            and dir_face_spec is not None
            and not transform_norm
            and "view" not in base_opts
        ):
            tvec_s = _DIRECTION_VECTORS.get(str(dir_face_spec.get("dir", "")).strip().lower())
            if tvec_s is not None:
                tx_s, ty_s = tvec_s
                alt_opts = dict(base_opts)
                if match.plugin_name == "pyranose":
                    alt_opts["view"] = "y_flip"
                else:
                    alt_opts["view"] = "left_anomer"
                cand_alt = _run_single_scaffold(alt_opts)

                def _sugar_face_score(c_map: Dict[str, Tuple[float, float]], eh_map: Dict[str, Dict[str, Any]]) -> float:
                    core_pts = [c_map[a] for a in match.core_atom_ids if a in c_map]
                    if not core_pts:
                        return 0.0
                    rcx = sum(p[0] for p in core_pts) / len(core_pts)
                    rcy = sum(p[1] for p in core_pts) / len(core_pts)
                    t_aid: Optional[str] = None
                    for k_sel in ("atom", "site", "target"):
                        if dir_face_spec.get(k_sel) is not None:
                            t_aid = _resolve_target_atom_selector(
                                dir_face_spec[k_sel], ir, c_map, scaffold_hits, superatoms, eh_map
                            )
                            if t_aid:
                                break
                    if not t_aid:
                        t_aid = match.atom_map.get("C1")
                    if not t_aid or t_aid not in c_map:
                        return 0.0
                    vx_s, vy_s = c_map[t_aid][0] - rcx, c_map[t_aid][1] - rcy
                    vln_s = math.hypot(vx_s, vy_s) or 1.0
                    return (vx_s * tx_s + vy_s * ty_s) / vln_s

                sc_norm = _sugar_face_score(c_win, eh_win)
                sc_alt = _sugar_face_score(cand_alt[2], cand_alt[6])
                if sc_alt > sc_norm + 0.05:
                    locked, rep, c_win, bs_win, cp_win, zo_win, eh_win, adj_win, bp_win, unplaced = cand_alt
                    base_opts = alt_opts
                face_toward_handled_by_sugar = True

        # Safeguard: if an inherited PoseSeed c6_rotamer causes a hard collision (>= 45 energy),
        # gracefully fall back to unconstrained C6 rotamer selection so PoseSeed never degrades geometry.
        if seed_injected_c6 and any(float(h.get("energy", 0.0)) >= 45.0 for h in rep.hotspots):
            unconstrained_opts = {k: v for k, v in base_opts.items() if k not in ("c6_rotamer", "_c4_eq_has_sphere")}
            if _chair_has_c4_eq_sphere(ir, match, intent, adj):
                unconstrained_opts["_c4_eq_has_sphere"] = True
            cand_fb = _run_single_scaffold(unconstrained_opts)
            fb_hard = sum(1 for h in cand_fb[1].hotspots if float(h.get("energy", 0.0)) >= 45.0)
            cur_hard = sum(1 for h in rep.hotspots if float(h.get("energy", 0.0)) >= 45.0)
            if fb_hard < cur_hard or (fb_hard == cur_hard and cand_fb[1].total < rep.total - 5.0):
                locked, rep, c_win, bs_win, cp_win, zo_win, eh_win, adj_win, bp_win, unplaced = cand_fb

        # Smart C5-C6-OR up-right flip when an unfolded bulky substituent on C4-eq of a 4C1 chair
        # crowds or clashes with left-pointing C6-OR (keeps standard D-Glcp(OBn)4 untouched!).
        if (
            match.plugin_name == "pyranose"
            and unplaced
            and (not base_opts.get("_c4_eq_has_sphere"))
            and "c6_rotamer" not in base_opts
            and (locked.meta or {}).get("conformer") == "4C1"
            and (locked.meta or {}).get("view", "default") == "default"
            and (locked.meta or {}).get("c6_rotamer_atoms")
            and "C4" in match.atom_map
        ):
            c4_id = match.atom_map["C4"]
            core_s = set(match.core_atom_ids)
            c6_id, c6_sub = locked.meta["c6_rotamer_atoms"][0]
            c4_exos_k = [nb for nb in adj_win.get(c4_id, []) if nb not in core_s]
            c4_branch_k: Set[str] = set()
            q_c4 = list(c4_exos_k)
            while q_c4:
                cur4 = q_c4.pop()
                if cur4 in c4_branch_k or cur4 in core_s or cur4 in (c6_id, c6_sub):
                    continue
                c4_branch_k.add(cur4)
                for nb4 in adj_win.get(cur4, []):
                    if nb4 not in c4_branch_k and nb4 not in core_s and nb4 not in (c6_id, c6_sub):
                        q_c4.append(nb4)
            if len(c4_branch_k) >= 2 and c6_id in c_win and c6_sub in c_win:
                c6_fled_right = (c_win[c6_sub][0] - c_win[c6_id][0]) > 0.15 * bond_len
                min_c4_c6_d = min(
                    (_dist_pt(c_win[c6_sub], c_win[b4]) for b4 in c4_branch_k if b4 in c_win),
                    default=2.0 * bond_len,
                )
                lrects_chk = collect_label_rects(c_win, ir, adj_win, superatoms, label_size=label_size)
                c6_rects = [rc for oid, _, rc in lrects_chk if oid == c6_sub]
                c4_rects = [rc for oid, _, rc in lrects_chk if oid in c4_branch_k]
                min_c4_c6_box = min(
                    (_rects_clearance(r1, r2) for r1 in c6_rects for r2 in c4_rects),
                    default=20.0,
                )
                if c6_fled_right or min_c4_c6_d < 0.72 * bond_len or min_c4_c6_box < 3.0 or bool(rep.hotspots):
                    cand_ur = _run_single_scaffold({**base_opts, "_c4_eq_has_sphere": True})
                    ur_rep = cand_ur[1]
                    if (len(ur_rep.hotspots) < len(rep.hotspots)) or (
                        len(ur_rep.hotspots) == len(rep.hotspots) and ur_rep.total < rep.total - 0.15
                    ):
                        locked, rep, c_win, bs_win, cp_win, zo_win, eh_win, adj_win, bp_win, unplaced = cand_ur

        coords.update(c_win)
        bond_styles.update(bs_win)
        crossing_pairs.extend(cp_win)
        z_overrides.update(zo_win)
        if eh_win:
            extra_display_h.update(eh_win)
        if (locked.meta or {}).get("oxocarbenium_conformer") and "O5" in match.atom_map:
            locked_oxo_meta[match.atom_map["O5"]] = (
                str(locked.meta["oxocarbenium_conformer"]),
                str(locked.meta.get("view", "default")),
                float(base_opts.get("rotate_deg", 0.0)),
            )
        if isinstance((locked.meta or {}).get("label_just_hints"), dict):
            scaffold_label_just_hints.update(locked.meta["label_just_hints"])
        adj_kept = adj_win
        bond_pairs_all = bp_win
        energy_report = {"total": rep.total, "terms": rep.terms, "hotspots": rep.hotspots}
    else:
        # Multi-scaffold unified energy-based assembly (disaccharides, branched/linear oligosaccharides)
        rep = _assemble_multi_scaffolds(
            ir=ir,
            scaffold_hits=scaffold_hits,
            kept_ids=kept_ids,
            superatoms=superatoms,
            intent=intent,
            style=style,
            coords=coords,
            bond_styles=bond_styles,
            crossing_pairs=crossing_pairs,
            z_overrides=z_overrides,
            bond_len=bond_len,
            label_size=label_size,
            diagnostics=diagnostics,
            extra_display_h=extra_display_h,
            locked_oxo_meta=locked_oxo_meta,
            scaffold_label_just_hints=scaffold_label_just_hints,
            pose_seed=_active_seed,
        )
        energy_report = {"total": rep.total, "terms": rep.terms, "hotspots": rep.hotspots}

    for h_id, h_info in extra_display_h.items():
        if h_id in coords:
            pid = h_info["parent"]
            if h_id not in adj_kept:
                adj_kept.setdefault(pid, []).append(h_id)
                adj_kept[h_id] = [pid]
                bond_pairs_all.append((pid, h_id))

    core_all_mol: Set[str] = set()
    for _, m in scaffold_hits:
        core_all_mol |= set(m.core_atom_ids)
    known_cross_all = {
        tuple(sorted((tuple(sorted(p1)), tuple(sorted(p2)))))
        for p1, p2 in crossing_pairs
    }
    if not has_explicit_coords:
        _enforce_sp_alkyne_collinearity(
            ir,
            coords,
            bond_len=bond_len,
            frozen_ids=core_all_mol,
            adj_override=adj_kept,
            bond_pairs_override=bond_pairs_all,
            known_crossings=known_cross_all,
        )

        _resolve_rotatable_branch_label_collisions(
            ir=ir,
            coords=coords,
            adj_kept=adj_kept,
            superatoms=superatoms,
            bond_pairs_all=bond_pairs_all,
            bond_styles=bond_styles,
            frozen_ids=core_all_mol,
            known_crossings=known_cross_all,
            bond_len=bond_len,
            label_size=label_size,
        )

        explicit_ph_parents = oriented_ph_parents | _emit_explicit_ph_bonds(
            ir=ir,
            kept_ids=kept_ids,
            superatoms=superatoms,
            coords=coords,
            adj_kept=adj_kept,
            bond_pairs_all=bond_pairs_all,
            extra_display_h=extra_display_h,
            bond_len=bond_len,
        )
    else:
        explicit_ph_parents = set()

    # Assemble nodes dict with Fragment subgraphs & colors
    pt = Chem.GetPeriodicTable()
    # Map highlight colors and semantic atom halos
    atom_color_ov: Dict[str, int] = {}
    bond_color_ov: Dict[Tuple[str, str], int] = {}
    bond_disp_ov: Dict[Tuple[str, str], str] = {}
    halos_out: List[AtomHaloGraphic] = []
    halo_atom_links: List[Tuple[AtomHaloGraphic, str]] = []

    def _find_quaternary_anomeric_ids() -> List[str]:
        c1_set = {
            m.atom_map["C1"]
            for _, m in scaffold_hits
            if m.plugin_name in ("pyranose", "furanose") and "C1" in m.atom_map
        }
        c5_set = {
            m.atom_map["C5"]
            for _, m in scaffold_hits
            if m.plugin_name in ("pyranose", "furanose") and "C5" in m.atom_map
        }
        found: Set[str] = set()
        for cid in c1_set:
            if len(adj.get(cid, [])) >= 4:
                found.add(cid)
        if not ir.has_non_closed_shell_features():
            try:
                from ..scaffolds.pyranose_chair import ir_to_rdkit
                mol_r, id_to_idx_r = ir_to_rdkit(ir)
                idx_to_id_r = {v: k for k, v in id_to_idx_r.items()}
                el_map = {a.id: a.element for a in ir.atoms}
                for ring in mol_r.GetRingInfo().AtomRings():
                    if len(ring) not in (5, 6):
                        continue
                    r_ids = [idx_to_id_r[x] for x in ring]
                    rset = set(r_ids)
                    o_in_ring = [a for a in r_ids if el_map.get(a) == "O"]
                    if len(o_in_ring) != 1:
                        continue
                    ro = o_in_ring[0]
                    for nb in adj.get(ro, []):
                        if nb not in rset or el_map.get(nb) != "C" or len(adj.get(nb, [])) < 4 or nb in c5_set:
                            continue
                        exos = [x for x in adj.get(nb, []) if x not in rset]
                        het_total = sum(1 for x in adj.get(nb, []) if el_map.get(x) in ("O", "N", "S", "F", "Cl", "Br"))
                        is_ar = any(mol_r.GetAtomWithIdx(id_to_idx_r[x]).GetIsAromatic() for x in exos)
                        if het_total >= 2 or is_ar or any(el_map.get(n) == "N" for x in exos for n in adj.get(x, [])):
                            found.add(nb)
            except Exception:
                pass
        return sorted(found)

    suppress_halos = bool(style.get("suppress_spot_halos")) and not bool((intent.scene or {}).get("allow_halos", False))
    for hl in highlights:
        if hl.get("style") == "halo":
            if suppress_halos:
                continue
            col_i = _resolve_color_idx(hl.get("color", "highlight_peach"), style, default=12)
            rad = float(hl.get("radius_bl", 0.34)) * bond_len
            halo_targets: List[str] = []
            for a_sel in hl.get("atoms", []):
                if a_sel == "quaternary_anomeric":
                    halo_targets.extend(_find_quaternary_anomeric_ids())
                elif a_sel in coords:
                    halo_targets.append(a_sel)
            for aid_h in dict.fromkeys(halo_targets):
                if aid_h in coords:
                    hx, hy = coords[aid_h]
                    hl_obj = AtomHaloGraphic(cx=hx, cy=hy, radius=rad, color_idx=col_i)
                    halos_out.append(hl_obj)
                    halo_atom_links.append((hl_obj, aid_h))
            continue

        col_i = _resolve_color_idx(hl.get("color", "accent_blue"), style, default=4)
        hl_atoms = list(hl.get("atoms", []))
        hl_bonds = list(hl.get("bonds", []))
        sem_tag = hl.get("semantic", "")

        # P0.5 semantic: "anomeric_h" -> ensure explicit C1-H bond + "H" label carries highlight color
        # (Already attached pre-stitching via _attach_anomeric_h_to_locked so external chains avoid C1-H!)
        if sem_tag == "anomeric_h" or "anomeric_h" in hl_atoms or "anomeric_h" in hl_bonds:
            from ..scaffolds.pyranose_chair import chair_exo_lobes
            for plug, m in scaffold_hits:
                if m.plugin_name not in ("pyranose", "furanose"):
                    continue
                c1 = m.atom_map.get("C1")
                if not c1 or c1 not in coords or len(adj.get(c1, [])) != 3:
                    continue
                h_id = f"__h_anom_{c1}"
                if h_id in extra_display_h and h_id in coords:
                    extra_display_h[h_id]["color_idx"] = col_i
                    continue
                nbs_exo = [n for n in adj[c1] if n not in m.core_atom_ids]
                if len(nbs_exo) != 1:
                    continue
                nb_exo = nbs_exo[0]
                exo_up_m = m.params.get("exo_up_by_id", {})
                if nb_exo in exo_up_m:
                    is_exo_up = bool(exo_up_m[nb_exo])
                elif nb_exo in coords:
                    is_exo_up = coords[nb_exo][1] < coords[c1][1]
                else:
                    is_exo_up = False
                h_disp = ""
                rot_m = math.radians(float(intent.orientations.get(m.match_id, {}).get("rotate_deg", 0.0)))
                if m.plugin_name == "pyranose":
                    conf_m = str(intent.orientations.get(m.match_id, {}).get("conformer", m.params.get("conformer", "4C1")))
                    view_m = str(intent.orientations.get(m.match_id, {}).get("view", m.params.get("view", "default")))
                    lobes_m = chair_exo_lobes(conf_m, view_m)
                    h_face = "down" if is_exo_up else "up"
                    ang_h = math.radians(lobes_m["C1"][h_face][0][0]) + rot_m
                else:
                    is_flat_pent = any(set(ac["sites"] if isinstance(ac, dict) else ac) == {"C2", "C3"} for ac in m.params.get("acetals", []))
                    if is_flat_pent:
                        ang_h = math.radians(-56.0 if not is_exo_up else +20.0) + rot_m
                        h_disp = "WedgeBegin" if not is_exo_up else "WedgedHashBegin"
                    else:
                        ang_h = math.radians(-90.0 if not is_exo_up else +90.0) + rot_m
                hx = coords[c1][0] + 0.90 * bond_len * math.cos(ang_h)
                hy = coords[c1][1] + 0.90 * bond_len * math.sin(ang_h)
                coords[h_id] = (hx, hy)
                extra_display_h[h_id] = {"parent": c1, "display": h_disp, "color_idx": col_i}
                adj_kept.setdefault(c1, []).append(h_id)
                adj_kept[h_id] = [c1]
                bond_pairs_all.append((c1, h_id))

        # P0.5 semantic: "quaternary_branch" -> color non-heteroatom carbon branch on quaternary C1
        if sem_tag == "quaternary_branch" or "quaternary_branch" in hl_atoms:
            for _, m in scaffold_hits:
                if m.plugin_name not in ("pyranose", "furanose"):
                    continue
                c1 = m.atom_map.get("C1")
                if not c1 or len(adj.get(c1, [])) < 4:
                    continue
                for nb_c in adj[c1]:
                    if nb_c in m.core_atom_ids:
                        continue
                    try:
                        if not _is_quaternary_carbon_branch_atom(ir.atom_by_id(nb_c)):
                            continue
                    except KeyError:
                        continue
                    q_br = [nb_c]
                    seen_br = {c1}
                    while q_br:
                        cur_b = q_br.pop()
                        if cur_b in seen_br or cur_b not in kept_ids:
                            continue
                        seen_br.add(cur_b)
                        atom_color_ov[cur_b] = col_i
                        for n_next in adj_kept.get(cur_b, []):
                            if n_next not in m.core_atom_ids:
                                bond_color_ov[(cur_b, n_next)] = bond_color_ov[(n_next, cur_b)] = col_i
                                if n_next not in seen_br:
                                    q_br.append(n_next)
                    bond_color_ov[(c1, nb_c)] = bond_color_ov[(nb_c, c1)] = col_i

        def _highlight_group_name(grp_name: str, res_prefix: Optional[str] = None) -> None:
            res_core_filter: Optional[Set[str]] = None
            if res_prefix:
                for _, m_hit in scaffold_hits:
                    if m_hit.match_id == res_prefix:
                        res_core_filter = set(m_hit.core_atom_ids)
                        break

            matched_direct = False
            for sa_id, sa in superatoms.items():
                if sa.label == grp_name:
                    if res_core_filter is None or sa.parent_atom_id in res_core_filter:
                        atom_color_ov[sa_id] = col_i
                        bond_color_ov[(sa.parent_atom_id, sa_id)] = bond_color_ov[(sa_id, sa.parent_atom_id)] = col_i
                        matched_direct = True
            if matched_direct:
                return

            # Graceful fallback when e.g. "CH2CF3" is kept as -CH2- + folded "CF3" (or explicit -CH2-CF3)
            if grp_name.startswith("CH2") and len(grp_name) > 3:
                sub_grp = grp_name[3:]
                matched_sub = False
                for sa_id, sa in superatoms.items():
                    if sa.label != sub_grp:
                        continue
                    par_id = sa.parent_atom_id
                    if par_id not in kept_ids or par_id in core_all_mol:
                        continue
                    try:
                        par_air = ir.atom_by_id(par_id)
                    except KeyError:
                        continue
                    par_nbs = [n for n in adj_kept.get(par_id, []) if n in kept_ids]
                    if par_air.element != "C" or len(par_nbs) != 2:
                        continue
                    other_nb = par_nbs[0] if par_nbs[1] == sa_id else par_nbs[1]
                    if res_core_filter is not None and other_nb not in res_core_filter:
                        continue
                    atom_color_ov[sa_id] = col_i
                    atom_color_ov[par_id] = col_i
                    bond_color_ov[(par_id, sa_id)] = bond_color_ov[(sa_id, par_id)] = col_i
                    bond_color_ov[(other_nb, par_id)] = bond_color_ov[(par_id, other_nb)] = col_i
                    matched_sub = True
                if matched_sub:
                    return

                if sub_grp == "CF3":
                    for cid_cf3 in sorted(kept_ids):
                        if cid_cf3 in core_all_mol or cid_cf3 in superatoms:
                            continue
                        try:
                            if ir.atom_by_id(cid_cf3).element != "C":
                                continue
                        except KeyError:
                            continue
                        nbs_cf3 = [n for n in adj_kept.get(cid_cf3, []) if n in kept_ids]
                        f_nbs = [n for n in nbs_cf3 if ir.atom_by_id(n).element == "F"]
                        c_nbs = [n for n in nbs_cf3 if ir.atom_by_id(n).element == "C"]
                        if len(f_nbs) != 3 or len(c_nbs) != 1:
                            continue
                        ch2_id = c_nbs[0]
                        if ch2_id in core_all_mol:
                            continue
                        ch2_nbs = [n for n in adj_kept.get(ch2_id, []) if n in kept_ids]
                        if len(ch2_nbs) != 2:
                            continue
                        anchor_id = ch2_nbs[0] if ch2_nbs[1] == cid_cf3 else ch2_nbs[1]
                        if res_core_filter is not None and anchor_id not in res_core_filter:
                            continue
                        for x_id in (ch2_id, cid_cf3, *f_nbs):
                            atom_color_ov[x_id] = col_i
                        bond_color_ov[(anchor_id, ch2_id)] = bond_color_ov[(ch2_id, anchor_id)] = col_i
                        bond_color_ov[(ch2_id, cid_cf3)] = bond_color_ov[(cid_cf3, ch2_id)] = col_i
                        for fn in f_nbs:
                            bond_color_ov[(cid_cf3, fn)] = bond_color_ov[(fn, cid_cf3)] = col_i

        for a_sel in hl_atoms:
            if a_sel in ("anomeric_h", "quaternary_branch"):
                continue
            if a_sel in kept_ids:
                atom_color_ov[a_sel] = col_i
                if a_sel in superatoms:
                    par_s = superatoms[a_sel].parent_atom_id
                    bond_color_ov[(par_s, a_sel)] = bond_color_ov[(a_sel, par_s)] = col_i
            elif isinstance(a_sel, str) and a_sel.startswith("group:"):
                grp = a_sel.split(":", 1)[1]
                _highlight_group_name(grp)
            elif isinstance(a_sel, str) and "." in a_sel:
                res_p, grp = a_sel.split(".", 1)
                _highlight_group_name(grp, res_prefix=res_p)

        for b_sel in hl_bonds:
            if b_sel == "anomeric_h":
                continue
            if isinstance(b_sel, (list, tuple)) and len(b_sel) == 2:
                k1, k2 = (b_sel[0], b_sel[1]), (b_sel[1], b_sel[0])
                bond_color_ov[k1] = bond_color_ov[k2] = col_i
                if hl.get("display"):
                    bond_disp_ov[k1] = bond_disp_ov[k2] = hl["display"]

    # Honor explicit hero_bond specs from DisplayIntent.hero_bond and cloned ir.provenance["hero_bonds"]
    hero_specs_raw: List[Any] = []
    _hb_intent = getattr(intent, "hero_bond", None)
    if _hb_intent is not None and _hb_intent is not False:
        if isinstance(_hb_intent, list):
            hero_specs_raw.extend(_hb_intent)
        else:
            hero_specs_raw.append(_hb_intent)
    if isinstance(getattr(ir, "provenance", None), dict):
        for hb_p in ir.provenance.get("hero_bonds") or ():
            hero_specs_raw.append(hb_p)

    for hb_item in hero_specs_raw:
        if hb_item is None or hb_item is False:
            continue
        hb_bond_pair: Optional[Tuple[str, str]] = None
        hb_site: Optional[str] = None
        hb_color: Any = "#6A6199"
        hb_disp = "Bold"
        if hb_item is True:
            hb_site = "C1"
        elif isinstance(hb_item, str):
            hb_site = "C1"
            hb_color = hb_item.strip() or "#6A6199"
        elif isinstance(hb_item, dict):
            if hb_item.get("color"):
                hb_color = hb_item["color"]
            if hb_item.get("display"):
                hb_disp = str(hb_item["display"])
            raw_b = hb_item.get("bond")
            if isinstance(raw_b, (list, tuple)) and len(raw_b) == 2:
                hb_bond_pair = (str(raw_b[0]), str(raw_b[1]))
            elif hb_item.get("site") is not None:
                hb_site = str(hb_item["site"]).strip()
            else:
                hb_site = "C1"
        hb_col_i = _resolve_color_idx(hb_color, style, default=4)
        if hb_bond_pair is not None:
            u_h, v_h = hb_bond_pair
            bond_color_ov[(u_h, v_h)] = bond_color_ov[(v_h, u_h)] = hb_col_i
            bond_disp_ov[(u_h, v_h)] = bond_disp_ov[(v_h, u_h)] = hb_disp
        elif hb_site:
            site_u = hb_site.upper()
            for _, m_hb in scaffold_hits:
                amap_hb = m_hb.atom_map or {}
                core_hb = set(m_hb.core_atom_ids)
                cid_hb = next((aid for rn, aid in amap_hb.items() if rn.upper() == site_u), None)
                if cid_hb and cid_hb in kept_ids:
                    exos_hb = [nb for nb in adj_kept.get(cid_hb, []) if nb not in core_hb]
                    for ex_h in exos_hb:
                        bond_color_ov[(cid_hb, ex_h)] = bond_color_ov[(ex_h, cid_hb)] = hb_col_i
                        bond_disp_ov[(cid_hb, ex_h)] = bond_disp_ov[(ex_h, cid_hb)] = hb_disp
                    break

    stereo_swap_parity = False
    dp_swap_parity = False

    if not has_explicit_coords:
        _orient_unspecified_imines_outward(
            coords=coords,
            ir=ir,
            scaffold_hits=scaffold_hits,
            adj_kept=adj_kept,
            kept_ids=kept_ids,
            superatoms=superatoms,
            bond_pairs_all=bond_pairs_all,
            crossing_pairs=crossing_pairs,
            bond_len=bond_len,
            label_size=label_size,
        )

        if alkyne_dir_norm in ("up", "down"):
            _orient_abz_alkyne_dir(
                alkyne_dir=alkyne_dir_norm,
                coords=coords,
                ir=ir,
                scaffold_hits=scaffold_hits,
                adj_kept=adj_kept,
                kept_ids=kept_ids,
                superatoms=superatoms,
                bond_pairs_all=bond_pairs_all,
                bond_styles=bond_styles,
                crossing_pairs=crossing_pairs,
                bond_len=bond_len,
                label_size=label_size,
            )

        if fold_hint_norm == "pseudo_ring_6":
            _apply_pseudo_ring_6_fold(
                coords=coords,
                ir=ir,
                scaffold_hits=scaffold_hits,
                adj_kept=adj_kept,
                kept_ids=kept_ids,
                superatoms=superatoms,
                bond_pairs_all=bond_pairs_all,
                bond_styles=bond_styles,
                crossing_pairs=crossing_pairs,
                bond_len=bond_len,
                label_size=label_size,
            )

        if legacy_face_hints:
            _apply_face_toward_hints(
                legacy_face_hints,
                coords,
                ir,
                scaffold_hits,
                adj_kept,
                kept_ids,
                bond_pairs_all,
                bond_styles,
                crossing_pairs,
                extra_display_h,
                bond_len,
            )

        has_sugar_scaffold = any(m.plugin_name in ("pyranose", "furanose") for _, m in scaffold_hits)
        if (
            dir_face_spec is not None
            and not face_toward_handled_by_sugar
            and not transform_norm
            and not has_sugar_scaffold
        ):
            s_ft, d_ft = _apply_directional_face_toward_d6(
                dir_spec=dir_face_spec,
                coords=coords,
                ir=ir,
                intent=intent,
                scaffold_hits=scaffold_hits,
                adj_kept=adj_kept,
                kept_ids=kept_ids,
                superatoms=superatoms,
                bond_styles=bond_styles,
                extra_display_h=extra_display_h,
                crossing_pairs=crossing_pairs,
                z_overrides=z_overrides,
            )
            stereo_swap_parity ^= s_ft
            dp_swap_parity ^= d_ft

    if transform_norm and not transform_handled_by_sugar:
        s_tf, d_tf = _apply_discrete_transform(
            transform_name=transform_norm,
            coords=coords,
            bond_styles=bond_styles,
            extra_display_h=extra_display_h,
            crossing_pairs=crossing_pairs,
            z_overrides=z_overrides,
        )
        stereo_swap_parity ^= s_tf
        dp_swap_parity ^= d_tf
        if transform_norm in ("rotate_180_h", "mirror_h", "flip_h", "hflip") and scaffold_label_just_hints:
            scaffold_label_just_hints = {
                k_h: ("Right" if v_h == "Left" else ("Left" if v_h == "Right" else v_h))
                for k_h, v_h in scaffold_label_just_hints.items()
            }
        # Keep oxocarbenium circled-charge offset synced if a discrete rotation was applied
        m_rot_oxo = re.fullmatch(r"rotate_(-?\d+(?:\.\d+)?)", transform_norm)
        if m_rot_oxo and locked_oxo_meta:
            add_deg_oxo = float(m_rot_oxo.group(1))
            for o5_k, (om_k, ov_k, or_k) in list(locked_oxo_meta.items()):
                locked_oxo_meta[o5_k] = (om_k, ov_k, (or_k + add_deg_oxo) % 360.0)

    # Refresh any atom halo coordinates after fold_hint / face_toward / transform
    for hl_obj, aid_h in halo_atom_links:
        if aid_h in coords:
            hl_obj.cx, hl_obj.cy = coords[aid_h]

    base_mol_col = _resolve_molecule_tint_idx(intent, style)

    extra_h_counts: Dict[str, int] = {}
    for _h_id, _h_info in extra_display_h.items():
        if _h_id in coords:
            _pid = _h_info["parent"]
            extra_h_counts[_pid] = extra_h_counts.get(_pid, 0) + 1

    # Resolve unified orthogonal terminal_carbons display policy:
    # "skeletal" | "hetero_me" | "all_me" | "alkene_ch2" | "all"
    so_dict = intent.style_overrides or {}
    tc_mode = tc_mode_eff

    # Precompute explicit terminal carbon labels so label_bond_compensation also accounts for them
    explicit_term_labels: Dict[str, str] = {}
    if tc_mode != "skeletal":
        for aid in sorted(kept_ids):
            if aid not in coords or aid in superatoms:
                continue
            air = ir.atom_by_id(aid)
            if (
                _element_z(air.element) != 6
                or air.charge
                or air.radical
                or air.isotope is not None
                or air.label
                or aid in explicit_ph_parents
                or extra_h_counts.get(aid, 0) > 0
                or len(adj.get(aid, ())) != 1
            ):
                continue
            nb_tc = adj[aid][0]
            if nb_tc not in kept_ids:
                continue
            b_tc = next(
                (
                    b_m for b_m in ir.bonds
                    if b_m.kind == "covalent"
                    and ((b_m.a == aid and b_m.b == nb_tc) or (b_m.b == aid and b_m.a == nb_tc))
                ),
                None,
            )
            if b_tc is None:
                continue
            ord_tc = float(b_tc.order or 1.0)
            if 0.8 <= ord_tc <= 1.25:
                if tc_mode in ("all_me", "all"):
                    explicit_term_labels[aid] = "Me"
                elif tc_mode == "hetero_me" and ir.atom_by_id(nb_tc).element in ("N", "O", "S", "P", "Si", "Se", "B"):
                    explicit_term_labels[aid] = "Me"
            elif 1.8 <= ord_tc <= 2.3 and tc_mode in ("alkene_ch2", "all"):
                explicit_term_labels[aid] = "CH2"

    # Optional uniform optical bond-length compensation for degree-1 terminal labeled bonds
    # (compensates for ~8-9 pt glyph halo trimming at 14 pt while preserving exact 0.00 deg bond angles).
    raw_lbc = getattr(intent, "label_bond_compensation", None)
    if raw_lbc is None:
        raw_lbc = so_dict.get("label_bond_compensation")
    if raw_lbc is None:
        raw_lbc = style.get("label_bond_compensation")
    comp_bl = 0.0
    if isinstance(raw_lbc, bool):
        comp_bl = 0.12 if raw_lbc else 0.0
    elif isinstance(raw_lbc, (int, float)):
        comp_bl = max(0.0, min(0.25, float(raw_lbc)))
    if comp_bl > 1e-4 and not has_explicit_coords:
        core_atom_set_lbc: Set[str] = {
            cid for _, sm_l in scaffold_hits for cid in sm_l.core_atom_ids
        }
        for aid in sorted(kept_ids):
            if aid not in coords or aid in core_atom_set_lbc:
                continue
            nbs_lbc = [n for n in adj.get(aid, ()) if n in coords]
            if len(nbs_lbc) != 1:
                continue
            par_id = nbs_lbc[0]
            air_l = ir.atom_by_id(aid)
            is_labeled_term = (
                aid in superatoms
                or aid in explicit_term_labels
                or _element_z(air_l.element) != 6
                or bool(air_l.label)
                or bool(air_l.charge)
            )
            if not is_labeled_term:
                continue
            px_l, py_l = coords[par_id]
            ax_l, ay_l = coords[aid]
            cur_len_l = math.hypot(ax_l - px_l, ay_l - py_l)
            if cur_len_l < 0.4 * bond_len or cur_len_l >= 1.22 * bond_len:
                continue
            target_len_l = min(cur_len_l + comp_bl * bond_len, 1.24 * bond_len)
            scale_l = target_len_l / cur_len_l
            cand_xy = (px_l + (ax_l - px_l) * scale_l, py_l + (ay_l - py_l) * scale_l)
            # Only apply compensation when the slightly extended terminal clears all non-bonded atoms cleanly
            if all(
                math.hypot(cand_xy[0] - ox, cand_xy[1] - oy) >= 0.64 * bond_len
                for oid, (ox, oy) in coords.items()
                if oid not in (aid, par_id)
            ):
                coords[aid] = cand_xy

    nodes_out: Dict[str, Dict[str, Any]] = {}
    for aid in sorted(kept_ids):
        if aid not in coords:
            continue
        air = ir.atom_by_id(aid)
        x, y = coords[aid]
        if aid in superatoms:
            sa = superatoms[aid]
            px, py = coords[sa.parent_atom_id]
            fdata = build_fragment_subgraph(
                label=sa.label,
                attach_xy=(x, y),
                parent_xy=(px, py),
                bond_len=bond_len,
                label_size=label_size,
                smiles_override=sa.branch_smiles_star,
                registry=abbr_registry,
                custom_dummy_label=sa.custom_dummy_label,
            )
            nodes_out[aid] = {
                "id": aid,
                "element": 0,
                "charge": 0,
                "x": x,
                "y": y,
                "node_type": "Fragment",
                "fragment_data": fdata,
                "color_idx": atom_color_ov.get(aid, base_mol_col),
                "num_h": None,
            }
        else:
            znum = _element_z(air.element)
            h_emitted = extra_h_counts.get(aid, 0)
            if aid in explicit_ph_parents:
                eff_num_h: Optional[int] = 0
            elif h_emitted > 0 and air.explicit_h is not None:
                eff_num_h = max(0, int(air.explicit_h) - h_emitted)
            else:
                eff_num_h = air.explicit_h
            node_dict: Dict[str, Any] = {
                "id": aid,
                "element": znum,
                "symbol": air.element,
                "charge": air.charge,
                "radical": air.radical,
                "isotope": air.isotope,
                "x": x,
                "y": y,
                "node_type": "Element" if znum > 0 else "GenericNickname",
                "custom_text": air.label if znum == 0 else None,
                "fragment_data": None,
                "color_idx": atom_color_ov.get(aid, base_mol_col),
                "num_h": eff_num_h,
            }
            if aid in explicit_term_labels:
                node_dict["explicit_label"] = explicit_term_labels[aid]
            nodes_out[aid] = node_dict

    for h_id, h_info in sorted(extra_display_h.items()):
        if h_id not in coords:
            continue
        pid = h_info["parent"]
        hx, hy = coords[h_id]
        h_col = int(h_info.get("color_idx", atom_color_ov.get(pid, base_mol_col)))
        nodes_out[h_id] = {
            "id": h_id,
            "element": 1,
            "symbol": "H",
            "charge": 0,
            "radical": 0,
            "isotope": None,
            "x": hx,
            "y": hy,
            "node_type": "Element",
            "custom_text": None,
            "explicit_label": "H",
            "fragment_data": None,
            "color_idx": h_col,
            "num_h": 0,
        }

    # Assemble bonds list
    # Resolve crossing pairs into bond keys
    cross_lookup: Dict[Tuple[str, str], Set[Tuple[str, str]]] = {}
    for p1, p2 in crossing_pairs:
        k1 = tuple(sorted(p1))
        k2 = tuple(sorted(p2))
        if _seg_intersect(coords[p1[0]], coords[p1[1]], coords[p2[0]], coords[p2[1]]):
            cross_lookup.setdefault(k1, set()).add(k2)
            cross_lookup.setdefault(k2, set()).add(k1)

    _BOND_DISPLAY_MAP = {
        "wavy": "Wavy",
        "wedge": "WedgeBegin",
        "hash": "WedgedHashBegin",
        "plain": "",
        "solid": "",
        "bold": "Bold",
        "dashed": "Dash",
        "dash": "Dash",
    }
    # Apply declarative site-level bond_styles / wavy_anomeric overrides (e.g. {"C1": "wavy"})
    intent_bond_styles = dict(getattr(intent, "bond_styles", None) or {})
    if getattr(intent, "wavy_anomeric", None):
        intent_bond_styles.setdefault("C1", "wavy")
    if intent_bond_styles:
        for site_k, st_raw in intent_bond_styles.items():
            disp_target = _BOND_DISPLAY_MAP.get(str(st_raw).strip().lower())
            if disp_target is None:
                continue
            sk_u = str(site_k).strip()
            if "-" in sk_u:
                pa_s, pb_s = [x.strip() for x in sk_u.split("-", 1)]
                bond_disp_ov[(pa_s, pb_s)] = disp_target
                bond_disp_ov[(pb_s, pa_s)] = disp_target
                continue
            role_key = "C1" if sk_u.lower() in ("c1", "anomeric") else sk_u
            for _, sm_bs in scaffold_hits:
                if role_key in sm_bs.atom_map:
                    core_a = sm_bs.atom_map[role_key]
                    core_s = set(sm_bs.core_atom_ids)
                    for b_bs in ir.bonds:
                        if abs(float(b_bs.order or 1.0) - 1.0) > 0.15:
                            continue
                        other_bs = b_bs.b if b_bs.a == core_a else (b_bs.a if b_bs.b == core_a else None)
                        if other_bs and other_bs not in core_s and other_bs in nodes_out:
                            bond_disp_ov[(core_a, other_bs)] = disp_target
                            bond_disp_ov[(other_bs, core_a)] = disp_target
    bonds_out: List[Dict[str, Any]] = []
    for b in ir.bonds:
        if b.a not in nodes_out or b.b not in nodes_out:
            continue
        k_ab = (b.a, b.b)
        k_ba = (b.b, b.a)
        bs = bond_styles.get(k_ab) or bond_styles.get(k_ba)
        b_node = bs["b"] if bs else b.a
        e_node = bs["e"] if bs else b.b
        if k_ab in bond_disp_ov:
            disp = bond_disp_ov[k_ab]
        elif b.display is not None:
            disp = _BOND_DISPLAY_MAP.get(str(b.display).strip().lower(), "")
            if stereo_swap_parity and disp:
                disp = _swap_stereo_display(disp)
        else:
            disp = bs["display"] if bs else ""
        if not disp and b.display is None and b.kind in ("partial", "hbond"):
            disp = "Dash"
        col = bond_color_ov.get(k_ab, base_mol_col)
        ksort = tuple(sorted((b.a, b.b)))
        zb = z_overrides.get(k_ab, z_overrides.get(k_ba, 0))
        if zb == 0 and ksort in cross_lookup:
            # Determine front vs rear: scaffold ring core bonds are rear (0), exocyclic axial-up bonds are front (5)
            # Check if this bond is one of the first pair members in crossing_pairs
            for front_p, rear_p in crossing_pairs:
                if tuple(sorted(front_p)) == ksort:
                    zb = 5
                    break
        if b.double_position:
            eff_dp = _swap_double_position(b.double_position) if dp_swap_parity else b.double_position
        else:
            eff_dp = bs.get("double_position") if bs else None
        bonds_out.append(
            {
                "id": b.id,
                "b": b_node,
                "e": e_node,
                "order": b.order,
                "kind": b.kind,
                "display": disp,
                "double_position": eff_dp,
                "color_idx": col,
                "z_boost": zb,
                "crosses_keys": sorted(cross_lookup.get(ksort, ())),
            }
        )

    for h_id, h_info in sorted(extra_display_h.items()):
        pid = h_info["parent"]
        if pid not in nodes_out or h_id not in nodes_out:
            continue
        k_ab = (pid, h_id)
        h_col = int(h_info.get("color_idx", bond_color_ov.get(k_ab, atom_color_ov.get(pid, base_mol_col))))
        bonds_out.append(
            {
                "id": f"__b_{h_id}",
                "b": pid,
                "e": h_id,
                "order": 1.0,
                "display": h_info.get("display", "WedgedHashBegin"),
                "color_idx": h_col,
                "z_boost": 0,
                "crosses_keys": [],
            }
        )

    # Emit native ChemDraw circled ⊕ (CirclePlus) graphic for pyranosyl oxocarbenium O5+ atoms
    # unless an explicit circled_charge annotation already targets O5.
    graphics_out: List[Dict[str, Any]] = []
    if locked_oxo_meta:
        _all_anns_chk = list(intent.annotations or []) + list((intent.scene or {}).get("annotations", []) or [])
        for o5_id, (oxo_mode_o5, oxo_view_o5, oxo_rot_deg) in locked_oxo_meta.items():
            nd_o5 = nodes_out.get(o5_id)
            if not nd_o5 or int(nd_o5.get("element", 0)) != 8 or int(nd_o5.get("charge", 0)) != 1:
                continue
            has_explicit_cc = any(
                isinstance(a, dict)
                and a.get("kind") == "circled_charge"
                and str(a.get("atom", "O5")) in ("O5", o5_id)
                for a in _all_anns_chk
            )
            if has_explicit_cc:
                continue
            if oxo_mode_o5 == "4H3_sideon":
                # In 4H3_sideon, C4 puckers UP above O5; place ⊕ cleanly in the open space below O5
                dx_bl, dy_bl = +0.06, +0.48
            elif oxo_mode_o5 == "3H4_sideon":
                # In 3H4_sideon, C4 puckers DOWN below O5; place ⊕ cleanly in the open space above O5
                dx_bl, dy_bl = +0.06, -0.48
            elif oxo_mode_o5 == "B25":
                dx_bl, dy_bl = -0.36, -0.44
            elif oxo_view_o5 == "y_flip":
                dx_bl, dy_bl = -0.36, +0.44
            else:
                dx_bl = +0.42
                dy_bl = +0.42 if oxo_view_o5 == "x_flip" else -0.42
            dx_c, dy_c = _rot_xy((dx_bl * bond_len, dy_bl * bond_len), math.radians(oxo_rot_deg))
            rad_c = 10.0
            nd_o5["suppress_inline_charge"] = True
            cc_list = nd_o5.setdefault("_circled_charges", [])
            if (dx_c, dy_c, rad_c) not in cc_list:
                cc_list.append((dx_c, dy_c, rad_c))
            graphics_out.append({
                "kind": "symbol",
                "symbol_type": "CirclePlus",
                "center": (float(nd_o5["x"]) + dx_c, float(nd_o5["y"]) + dy_c),
                "radius": rad_c,
                "color_idx": int(nd_o5.get("color_idx", base_mol_col)),
            })

    # Apply explicit semantic label justification hints from scaffold templates (e.g. strictly vertical
    # Haworth C3-BnO/HO facing left and C2-OBn/OH facing right with zero bond tilt) BEFORE collision relief.
    if not has_explicit_coords and scaffold_label_just_hints:
        from ..core.rich_text import flip_left_chem_label
        dy_sh = 0.39 * label_size
        for target_nid, just_req in scaffold_label_just_hints.items():
            if target_nid not in nodes_out:
                continue
            nd_sh = nodes_out[target_nid]
            j_norm = str(just_req).strip().capitalize()
            if j_norm not in ("Left", "Right"):
                continue
            nx_sh, ny_sh = float(nd_sh["x"]), float(nd_sh["y"])
            if nd_sh.get("node_type") == "Fragment" and isinstance(nd_sh.get("fragment_data"), dict):
                fd_sh = nd_sh["fragment_data"]
                if fd_sh.get("text_layout", {}).get("preserve_ltr"):
                    continue
                lbl_sh = str(fd_sh.get("label") or "")
                if j_norm == "Right":
                    fd_sh["text_layout"] = {
                        "justification": "Right",
                        "x": nx_sh + 0.39 * label_size,
                        "y": ny_sh + dy_sh,
                        "reversed_visual": True,
                        "preserve_ltr": False,
                    }
                else:
                    fac_sh = 0.33 if (lbl_sh and lbl_sh[0] in ("S", "N", "F", "I", "l")) else 0.39
                    fd_sh["text_layout"] = {
                        "justification": "Left",
                        "x": nx_sh - fac_sh * label_size,
                        "y": ny_sh + dy_sh,
                        "reversed_visual": False,
                        "preserve_ltr": False,
                    }
            else:
                nd_sh["label_justification"] = j_norm
                if j_norm == "Right" and nd_sh.get("custom_text"):
                    nd_sh["custom_text"] = flip_left_chem_label(str(nd_sh["custom_text"]))

    # General post-folding collision relief: flip near-vertical flippable superatom labels
    # (e.g. OBn <-> BnO on acyclic polyols or crowded Haworth sites) when flipping eliminates a label/bond clash.
    if not has_explicit_coords:
        _resolve_vertical_label_collisions(
            nodes_out=nodes_out,
            bonds_out=bonds_out,
            style=style,
            bond_len=bond_len,
            label_size=label_size,
        )

    # Honor explicit flip_label overrides from clone edits after automatic label collision relief
    flip_labels_map = (ir.provenance or {}).get("flip_labels") if isinstance(getattr(ir, "provenance", None), dict) else None
    if isinstance(flip_labels_map, dict) and flip_labels_map:
        from ..core.rich_text import flip_left_chem_label
        dy_fl = 0.39 * label_size
        for target_nid, just_req in flip_labels_map.items():
            if target_nid not in nodes_out:
                continue
            nd_fl = nodes_out[target_nid]
            nx_fl, ny_fl = float(nd_fl["x"]), float(nd_fl["y"])
            j_norm = str(just_req).strip().capitalize()
            if j_norm not in ("Left", "Right", "Center"):
                continue
            if nd_fl.get("node_type") == "Fragment" and isinstance(nd_fl.get("fragment_data"), dict):
                fd_fl = nd_fl["fragment_data"]
                lbl_fl = str(fd_fl.get("label") or "")
                if j_norm == "Right":
                    fd_fl["text_layout"] = {
                        "justification": "Right",
                        "x": nx_fl + 0.39 * label_size,
                        "y": ny_fl + dy_fl,
                        "reversed_visual": True,
                        "preserve_ltr": False,
                    }
                elif j_norm == "Left":
                    fac_fl = 0.33 if (lbl_fl and lbl_fl[0] in ("S", "N", "F", "I", "l")) else 0.39
                    fd_fl["text_layout"] = {
                        "justification": "Left",
                        "x": nx_fl - fac_fl * label_size,
                        "y": ny_fl + dy_fl,
                        "reversed_visual": False,
                        "preserve_ltr": False,
                    }
                else:
                    fd_fl["text_layout"] = {
                        "justification": "Center",
                        "x": nx_fl,
                        "y": ny_fl + dy_fl,
                        "reversed_visual": False,
                        "preserve_ltr": True,
                    }
            else:
                nd_fl["label_justification"] = j_norm
                if j_norm == "Right" and nd_fl.get("custom_text"):
                    nd_fl["custom_text"] = flip_left_chem_label(str(nd_fl["custom_text"]))

    # Also auto-detect any accidental crossing segments among placed bonds and verify CrossingBonds / Z separation!
    return AssembledMolecule(
        ir=ir,
        nodes=nodes_out,
        bonds=bonds_out,
        halos=halos_out,
        graphics=graphics_out,
        diagnostics=diagnostics,
        energy_report=energy_report,
        scaffold_matches=[m for _, m in scaffold_hits],
    )


def _resolve_vertical_label_collisions(
    *,
    nodes_out: Dict[str, Dict[str, Any]],
    bonds_out: List[Dict[str, Any]],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> None:
    """Flip near-vertical flippable superatom labels (e.g. OBn <-> BnO) when doing so clears a label/bond collision."""
    from ..core.rich_text import (
        estimate_spans_bbox,
        flip_left_chem_label,
        parse_atom_label,
        resolve_atom_label_layout,
    )

    adj_n: Dict[str, List[str]] = {nid: [] for nid in nodes_out}
    bo_sum: Dict[str, float] = {nid: 0.0 for nid in nodes_out}
    bond_segs: List[Tuple[str, str]] = []
    for bd in bonds_out:
        u, v = bd["b"], bd["e"]
        if u in nodes_out and v in nodes_out:
            adj_n[u].append(v)
            adj_n[v].append(u)
            bo = float(bd.get("order", 1.0) or 1.0)
            bo_sum[u] = bo_sum.get(u, 0.0) + bo
            bo_sum[v] = bo_sum.get(v, 0.0) + bo
            bond_segs.append((u, v))

    _VALENCES = {7: (3,), 8: (2,), 15: (3, 5), 16: (2, 4, 6), 9: (1,), 17: (1,), 35: (1,), 53: (1,), 5: (3,), 14: (4,)}
    _SYM_BY_Z = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 14: "Si", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}
    coords_n = {nid: (float(nd["x"]), float(nd["y"])) for nid, nd in nodes_out.items()}

    from ..core.label_truth import measure_label_runs_box, resolve_chem_label, resolve_node_label

    def _node_rect(nid: str, tl_override: Optional[Dict[str, Any]] = None) -> Optional[Tuple[float, float, float, float]]:
        nd = nodes_out[nid]
        nx, ny = float(nd["x"]), float(nd["y"])
        if nd.get("node_type") == "Fragment" and nd.get("fragment_data"):
            fd = nd["fragment_data"]
            tl = tl_override if tl_override is not None else fd["text_layout"]
            just = str(tl.get("justification", "Left"))
            tx_f = float(tl["x"])
            ty_f = float(tl["y"])
            nbs = adj_n.get(nid, [])
            left_g = False
            right_g = False
            if len(nbs) == 1:
                nb_nd = nodes_out[nbs[0]]
                dx_f = nx - float(nb_nd["x"])
                dy_f = ny - float(nb_nd["y"])
                ln_f = math.hypot(dx_f, dy_f)
                if ln_f > 1e-4:
                    left_g = dx_f < -0.35 * ln_f
                    right_g = dx_f > 0.35 * ln_f
            is_rev = (not tl.get("preserve_ltr")) and (
                left_g or (bool(tl.get("reversed_visual")) and not right_g)
            )
            if is_rev and just != "Right":
                just = "Right"
                tx_f = nx + 0.39 * label_size
            res_f = resolve_chem_label(
                str(fd["label"]),
                bond_dx=-1.0 if is_rev else 1.0,
                font_size=label_size,
                explicit_align=just,
                auto_flip_left=is_rev,
            )
            gbox = measure_label_runs_box((res_f.display_runs,), res_f.justification, tx_f, ty_f, default_size=label_size)
            if gbox is not None:
                return gbox
            disp = flip_left_chem_label(str(fd["label"])) if is_rev else str(fd["label"])
            sp = parse_atom_label(disp, default_size=label_size, style=style)
            return estimate_spans_bbox(sp, tx_f, ty_f, just, label_size)
        if (nd.get("custom_text") or nd.get("explicit_label")) and not nd.get("suppress_label"):
            if tl_override is not None and "custom_text" in tl_override:
                dlbl = str(tl_override["custom_text"])
                just = str(tl_override.get("justification", "Left"))
                tx = float(tl_override["x"])
                ty = float(tl_override["y"])
                res_g = resolve_chem_label(dlbl, font_size=label_size, explicit_align=just, auto_flip_left=False)
                gbox = measure_label_runs_box((res_g.display_runs,), res_g.justification, tx, ty, default_size=label_size)
                if gbox is not None:
                    return gbox
            else:
                nbr_pts = [(float(nodes_out[x]["x"]), float(nodes_out[x]["y"])) for x in adj_n.get(nid, [])]
                res_n = resolve_node_label(nd, nbr_pts, font_size=label_size, bond_len=bond_len)
                if res_n is not None:
                    dx0, dy0, dx1, dy1 = res_n.ink_bbox
                    return (nx + dx0, ny + dy0, nx + dx1, ny + dy1)
            nbr_xs = [float(nodes_out[x]["x"]) for x in adj_n.get(nid, [])]
            dlbl, just, tx, ty = resolve_atom_label_layout(nd, nbr_xs, bond_len=bond_len, label_size=label_size)
            sp = parse_atom_label(dlbl, default_size=label_size, style=style)
            return estimate_spans_bbox(sp, tx, ty, just, label_size)
        el = int(nd.get("element", 6) or 0)
        if el <= 0 or el == 6 or nd.get("suppress_label"):
            return None
        sym = str(nd.get("symbol") or _SYM_BY_Z.get(el, ""))
        if not sym:
            return None
        nh = nd.get("num_h")
        if nh is None:
            vals = _VALENCES.get(el)
            if vals:
                chg = int(nd.get("charge", 0) or 0)
                rad = int(nd.get("radical", 0) or 0)
                bs = bo_sum.get(nid, 0.0)
                tgt = vals[0]
                for v_c in vals:
                    tgt = v_c
                    if v_c >= bs - 1e-6:
                        break
                nh = max(0, int(round(tgt + chg - bs - rad)))
            else:
                nh = 0
        nh = int(nh)
        nbs = adj_n.get(nid, [])
        if nh <= 0:
            res_e = resolve_chem_label(sym, font_size=label_size, explicit_align="Center", auto_flip_left=False)
            gbox = measure_label_runs_box((res_e.display_runs,), res_e.justification, nx, ny + 0.35 * label_size, default_size=label_size)
            if gbox is not None:
                return gbox
            sp = parse_atom_label(sym, default_size=label_size, style=style)
            return estimate_spans_bbox(sp, nx, ny + 0.35 * label_size, "Center", label_size)
        h_part = "H" if nh == 1 else f"H{nh}"
        lj_ov = str((tl_override or {}).get("justification") or nd.get("label_justification") or "").strip().lower()
        if lj_ov == "right":
            left_face = True
        elif lj_ov == "left":
            left_face = False
        else:
            left_face = bool(nbs) and (sum(float(nodes_out[x]["x"]) for x in nbs) / len(nbs) > nx + 0.5)
        if left_face:
            lbl_e = f"{h_part}{sym}"
            just_e = "Right"
            tx_e = nx + 0.36 * label_size
        else:
            lbl_e = f"{sym}{h_part}"
            just_e = "Left"
            tx_e = nx - 0.36 * label_size
        res_e = resolve_chem_label(lbl_e, font_size=label_size, explicit_align=just_e, auto_flip_left=False)
        gbox = measure_label_runs_box((res_e.display_runs,), res_e.justification, tx_e, ny + 0.39 * label_size, default_size=label_size)
        if gbox is not None:
            return gbox
        sp = parse_atom_label(lbl_e, default_size=label_size, style=style)
        return estimate_spans_bbox(sp, tx_e, ny + 0.39 * label_size, just_e, label_size)

    def _score_rect(nid: str, rect: Tuple[float, float, float, float], all_rects: Dict[str, Tuple[float, float, float, float]]) -> Tuple[int, int, float]:
        overlaps = 0
        min_clr = 999.0
        for oid, orect in all_rects.items():
            if oid == nid:
                continue
            clr = _rects_clearance(rect, orect)
            if clr < min_clr:
                min_clr = clr
            if clr < 1.5:
                overlaps += 1
        bond_hits = 1 if _label_hits_graph(rect, nid, coords_n, bond_segs, pad=2.2) else 0
        return (overlaps, bond_hits, -min(min_clr, 12.0))

    flippable: List[str] = []
    for nid in sorted(nodes_out):
        nd = nodes_out[nid]
        is_frag = nd.get("node_type") == "Fragment" and bool(nd.get("fragment_data"))
        is_gen = (
            nd.get("node_type") == "GenericNickname"
            and bool(nd.get("custom_text"))
            and not nd.get("suppress_label")
            and not nd.get("label_justification")
            and (
                flip_left_chem_label(str(nd["custom_text"])) != str(nd["custom_text"]).strip()
                or len(str(nd["custom_text"]).strip()) >= 3
            )
        )
        is_protic_el = (
            nd.get("node_type", "Element") == "Element"
            and int(nd.get("element", 6) or 0) in (7, 8, 16)
            and not nd.get("charge")
            and not nd.get("radical")
            and not nd.get("suppress_label")
            and not nd.get("custom_text")
            and bo_sum.get(nid, 1.0) <= 1.25
        )
        if not (is_frag or is_gen or is_protic_el):
            continue
        if is_frag and nd["fragment_data"]["text_layout"].get("preserve_ltr"):
            continue
        nbs = adj_n.get(nid, [])
        if len(nbs) != 1:
            continue
        par = nodes_out[nbs[0]]
        dx = float(nd["x"]) - float(par["x"])
        dy = float(nd["y"]) - float(par["y"])
        ln = math.hypot(dx, dy)
        if ln > 1e-4 and abs(dx) <= 0.55 * ln:
            flippable.append(nid)

    if not flippable:
        return

    for _ in range(2):
        rects_now: Dict[str, Tuple[float, float, float, float]] = {}
        for nid in nodes_out:
            rc = _node_rect(nid)
            if rc is not None:
                rects_now[nid] = rc
        changed = False
        for nid in flippable:
            if nid not in rects_now:
                continue
            cur_score = _score_rect(nid, rects_now[nid], rects_now)
            # Only consider flipping if current placement collides or crowds (< 4.5 pt clearance)
            if cur_score[0] == 0 and cur_score[1] == 0 and (-cur_score[2]) >= 4.5:
                continue
            nd = nodes_out[nid]
            nx, ny = float(nd["x"]), float(nd["y"])
            dy_lbl = 0.39 * label_size
            if nd.get("node_type") == "Fragment" and nd.get("fragment_data"):
                fd = nd["fragment_data"]
                tl = fd["text_layout"]
                lbl = str(fd["label"])
                if tl.get("justification") == "Right":
                    factor = 0.33 if (lbl and lbl[0] in ("S", "N", "F", "I", "l")) else 0.39
                    alt_tl = {
                        "justification": "Left",
                        "x": nx - factor * label_size,
                        "y": ny + dy_lbl,
                        "reversed_visual": False,
                        "preserve_ltr": False,
                    }
                else:
                    alt_tl = {
                        "justification": "Right",
                        "x": nx + 0.39 * label_size,
                        "y": ny + dy_lbl,
                        "reversed_visual": True,
                        "preserve_ltr": False,
                    }
                alt_rect = _node_rect(nid, tl_override=alt_tl)
                if alt_rect is None:
                    continue
                alt_score = _score_rect(nid, alt_rect, rects_now)
                if (alt_score[0], alt_score[1]) < (cur_score[0], cur_score[1]) or (
                    (alt_score[0], alt_score[1]) == (cur_score[0], cur_score[1])
                    and (-alt_score[2]) > (-cur_score[2]) + 1.5
                ):
                    fd["text_layout"] = alt_tl
                    rects_now[nid] = alt_rect
                    changed = True
            elif nd.get("node_type") == "GenericNickname" and nd.get("custom_text"):
                orig_lbl = str(nd.get("custom_text") or "")
                flipped_lbl = flip_left_chem_label(orig_lbl)
                alt_gen = {
                    "custom_text": flipped_lbl,
                    "justification": "Right",
                    "x": nx + 0.36 * label_size,
                    "y": ny + dy_lbl,
                }
                alt_rect = _node_rect(nid, tl_override=alt_gen)
                if alt_rect is None:
                    continue
                alt_score = _score_rect(nid, alt_rect, rects_now)
                if (alt_score[0], alt_score[1]) < (cur_score[0], cur_score[1]) or (
                    (alt_score[0], alt_score[1]) == (cur_score[0], cur_score[1])
                    and (-alt_score[2]) > (-cur_score[2]) + 1.5
                ):
                    nd["custom_text"] = flipped_lbl
                    nd["label_justification"] = "Right"
                    rects_now[nid] = alt_rect
                    changed = True
            else:
                # Strictly vertical protic heteroatom (OH <-> HO, NH2 <-> H2N, SH <-> HS):
                # resolve label crowding via discrete LabelJustification flip rather than bending a 90 deg bond!
                cur_lj = str(nd.get("label_justification") or "").strip().capitalize()
                alt_lj = "Left" if cur_lj == "Right" else "Right"
                alt_rect = _node_rect(nid, tl_override={"justification": alt_lj})
                if alt_rect is None:
                    continue
                alt_score = _score_rect(nid, alt_rect, rects_now)
                if (alt_score[0], alt_score[1]) < (cur_score[0], cur_score[1]) or (
                    (alt_score[0], alt_score[1]) == (cur_score[0], cur_score[1])
                    and (-alt_score[2]) > (-cur_score[2]) + 1.5
                ):
                    nd["label_justification"] = alt_lj
                    rects_now[nid] = alt_rect
                    changed = True
        if not changed:
            break


def _resolve_rotatable_branch_label_collisions(
    *,
    ir: ChemIR,
    coords: Dict[str, Tuple[float, float]],
    adj_kept: Dict[str, List[str]],
    superatoms: Dict[str, FoldedSuperatom],
    bond_pairs_all: List[Tuple[str, str]],
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]],
    frozen_ids: Set[str],
    known_crossings: Set[Tuple[Tuple[str, str], Tuple[str, str]]],
    bond_len: float,
    label_size: float,
) -> None:
    """Resolve crowded/colliding rotatable achiral sidechains and labels (e.g. inward ortho-NO2 groups,
    or carbohydrate C1 sidechains whose amide C=O / aromatic tail folds back onto C1-OH or ring H)
    via exact 180-degree single-bond dihedral reflections that strictly preserve all stereocenters."""
    if len(coords) < 6:
        return

    adj_set: Dict[str, Set[str]] = {k: set(v) for k, v in adj_kept.items()}
    rects0 = collect_label_rects(coords, ir, adj_kept, superatoms, label_size=label_size)
    kept_sorted = sorted(coords.keys())

    def _is_geminal_or_bonded(a1: str, a2: str) -> bool:
        n1 = adj_set.get(a1, ())
        if a2 in n1:
            return True
        n2 = adj_set.get(a2, ())
        return bool(n1 and n2 and not n1.isdisjoint(n2))

    colliding_pairs: List[Tuple[str, str]] = []
    colliding_nodes: Set[str] = set()
    for i in range(len(rects0)):
        aid_i, lbl_i, r_i = rects0[i]
        for j in range(i + 1, len(rects0)):
            aid_j, lbl_j, r_j = rects0[j]
            if _is_geminal_or_bonded(aid_i, aid_j):
                continue
            clr0 = _rects_clearance(r_i, r_j)
            thresh = 5.5 if (aid_i in superatoms or aid_j in superatoms) else 4.8
            if clr0 < thresh:
                colliding_pairs.append((aid_i, aid_j))
                colliding_nodes.add(aid_i)
                colliding_nodes.add(aid_j)
        if _label_hits_graph(r_i, aid_i, coords, bond_pairs_all, pad=1.8):
            colliding_nodes.add(aid_i)

    # Also detect steric crowding between non-bonded, non-geminal atoms (e.g. sidechain curling back into ring/OH)
    for i in range(len(kept_sorted)):
        a1 = kept_sorted[i]
        p1 = coords[a1]
        for j in range(i + 1, len(kept_sorted)):
            a2 = kept_sorted[j]
            if _is_geminal_or_bonded(a1, a2):
                continue
            if _dist_pt(p1, coords[a2]) < 0.88 * bond_len:
                colliding_nodes.add(a1)
                colliding_nodes.add(a2)

    if not colliding_nodes:
        return

    # Stereo-protected atoms: only true tetrahedral stereocenters (and atoms with stereo bonds INSIDE the branch)
    # cannot be mirror-reflected in 2D. Reflecting a branch around incoming bond (u, v) leaves u, v, and the
    # u->v bond vector invariant (a pure C-C dihedral rotation), so an incoming wedge on (u, v) does NOT make v chiral.
    chiral_centers: Set[str] = set()
    for st in ir.stereo:
        if getattr(st, "kind", "") == "tetrahedral" and st.atoms:
            chiral_centers.add(st.atoms[0])
        elif st.atoms and len(st.atoms) == 1:
            chiral_centers.add(st.atoms[0])
    stereo_bond_pairs: Set[Tuple[str, str]] = set()
    for (u_s, v_s), bs in bond_styles.items():
        if bs.get("display"):
            stereo_bond_pairs.add((u_s, v_s))
            stereo_bond_pairs.add((v_s, u_s))
    for bd in ir.bonds:
        if bd.display:
            stereo_bond_pairs.add((bd.a, bd.b))
            stereo_bond_pairs.add((bd.b, bd.a))

    atom_el_map: Dict[str, str] = {a.id: str(a.element or "C") for a in ir.atoms}

    single_covalent: Set[Tuple[str, str]] = set()
    for bd in ir.bonds:
        if bd.kind == "covalent" and abs(float(bd.order or 1.0) - 1.0) <= 1e-3:
            if bd.a in coords and bd.b in coords:
                single_covalent.add((bd.a, bd.b))
                single_covalent.add((bd.b, bd.a))

    # Collect valid rotatable achiral cut-edge branches: (u, v, branch_set)
    branches: List[Tuple[str, str, Set[str]]] = []
    seen_br_keys: Set[Tuple[str, str]] = set()
    for u, v in sorted(single_covalent):
        if (u, v) in seen_br_keys or v in frozen_ids:
            continue
        seen_br_keys.add((u, v))
        # BFS from v without crossing edge (u, v)
        br: Set[str] = {v}
        q = [v]
        is_cycle = False
        while q:
            cur = q.pop()
            for nb in adj_kept.get(cur, ()):
                if cur == v and nb == u:
                    continue
                if nb == u:
                    is_cycle = True
                    break
                if nb not in br and nb in coords:
                    br.add(nb)
                    q.append(nb)
            if is_cycle:
                break
        if is_cycle:
            continue
        if len(br) < 2 or len(br) > 28:
            continue
        if not br.isdisjoint(frozen_ids) or not br.isdisjoint(chiral_centers):
            continue
        # Reject only if a wedge/hash bond exists strictly INSIDE the branch (not the incoming cut edge u-v)
        has_internal_stereo_bond = any(
            (a_s in br and b_s in br) for a_s, b_s in stereo_bond_pairs
        )
        if has_internal_stereo_bond:
            continue
        if br.isdisjoint(colliding_nodes):
            continue
        ax, ay = coords[u]
        bx, by = coords[v]
        if math.hypot(bx - ax, by - ay) <= 1e-4:
            continue
        branches.append((u, v, br))

    if not branches:
        return

    def _reflect_branch(
        src: Dict[str, Tuple[float, float]],
        u: str,
        v: str,
        br: Set[str],
    ) -> Dict[str, Tuple[float, float]]:
        out = dict(src)
        ax, ay = src[u]
        bx, by = src[v]
        ln = math.hypot(bx - ax, by - ay)
        if ln <= 1e-6:
            return out
        ux, uy = (bx - ax) / ln, (by - ay) / ln
        for aid in br:
            px, py = src[aid]
            vx, vy = px - ax, py - ay
            t = vx * ux + vy * uy
            fx, fy = ax + t * ux, ay + t * uy
            out[aid] = (2.0 * fx - px, 2.0 * fy - py)
        return out

    def _geminal_leaf_variants(
        src: Dict[str, Tuple[float, float]],
        u: str,
        v: str,
        br: Set[str],
    ) -> List[Dict[str, Tuple[float, float]]]:
        """If v is an achiral -CX2- hub (deg 4 with 2 identical terminal leaves like CF2/CMe2),
        generate clean ChemDraw-style reflex-sector splay candidates for those two leaves."""
        nbs = [nb for nb in adj_kept.get(v, ()) if nb in src]
        if len(nbs) != 4 or u not in nbs:
            return []
        others = [nb for nb in nbs if nb != u]
        leaves = [nb for nb in others if len(adj_kept.get(nb, ())) == 1 and nb not in superatoms]
        mains = [nb for nb in others if nb not in leaves]
        if len(leaves) != 2 or len(mains) != 1:
            return []
        if atom_el_map.get(leaves[0]) != atom_el_map.get(leaves[1]):
            return []
        vx, vy = src[v]
        m_id = mains[0]
        ang_u = math.atan2(src[u][1] - vy, src[u][0] - vx)
        ang_m = math.atan2(src[m_id][1] - vy, src[m_id][0] - vx)
        # Find the reflex sector (> pi) between ang_u and ang_m
        diff_ccw = (ang_m - ang_u) % (2.0 * math.pi)
        if diff_ccw < math.pi:
            # Reflex sector runs clockwise from ang_u to ang_m (i.e. CCW from ang_m to ang_u)
            sec_start = ang_m
            sec_span = 2.0 * math.pi - diff_ccw
        else:
            sec_start = ang_u
            sec_span = diff_ccw
        if sec_span < math.radians(150.0):
            return []
        l0_len = max(0.75 * bond_len, _dist_pt(src[v], src[leaves[0]]))
        l1_len = max(0.75 * bond_len, _dist_pt(src[v], src[leaves[1]]))
        cands: List[Dict[str, Tuple[float, float]]] = []
        mid_ang = sec_start + 0.5 * sec_span
        for bias_deg, half_deg in ((0.0, 24.0), (-22.0, 22.0), (22.0, 22.0), (-34.0, 20.0), (34.0, 20.0)):
            a0 = mid_ang + math.radians(bias_deg - half_deg)
            a1 = mid_ang + math.radians(bias_deg + half_deg)
            # Keep >= 42 deg clearance from both backbone bonds
            off0 = (a0 - sec_start) % (2.0 * math.pi)
            off1 = (a1 - sec_start) % (2.0 * math.pi)
            min_edge = math.radians(40.0)
            if off0 < min_edge or off1 > (sec_span - min_edge) or off0 >= off1:
                continue
            cand = dict(src)
            cand[leaves[0]] = (vx + l0_len * math.cos(a0), vy + l0_len * math.sin(a0))
            cand[leaves[1]] = (vx + l1_len * math.cos(a1), vy + l1_len * math.sin(a1))
            cands.append(cand)
        return cands

    def _score_coords(cand: Dict[str, Tuple[float, float]]) -> Tuple[int, int, int, int, int, int, float, float]:
        atom_clashes = 0
        atom_crowded = 0
        min_atom_d = 2.0 * bond_len
        for i in range(len(kept_sorted)):
            a1 = kept_sorted[i]
            p1 = cand[a1]
            for j in range(i + 1, len(kept_sorted)):
                a2 = kept_sorted[j]
                if _is_geminal_or_bonded(a1, a2):
                    continue
                d = _dist_pt(p1, cand[a2])
                if d < min_atom_d:
                    min_atom_d = d
                if d < 0.62 * bond_len:
                    atom_clashes += 1
                elif d < 0.88 * bond_len:
                    atom_crowded += 1

        crossings = 0
        for i in range(len(bond_pairs_all)):
            u1, v1 = bond_pairs_all[i]
            k1 = tuple(sorted((u1, v1)))
            for j in range(i + 1, len(bond_pairs_all)):
                u2, v2 = bond_pairs_all[j]
                if u1 in (u2, v2) or v1 in (u2, v2):
                    continue
                k2 = tuple(sorted((u2, v2)))
                if tuple(sorted((k1, k2))) in known_crossings:
                    continue
                if _seg_intersect(cand[u1], cand[v1], cand[u2], cand[v2]):
                    crossings += 1

        crects = collect_label_rects(cand, ir, adj_kept, superatoms, label_size=label_size)
        lbl_overlaps = 0
        lbl_crowded = 0
        lbl_bond_hits = 0
        min_clr = 20.0
        for i in range(len(crects)):
            aid_i, _, r_i = crects[i]
            if _label_hits_graph(r_i, aid_i, cand, bond_pairs_all, pad=1.8):
                lbl_bond_hits += 1
            for j in range(i + 1, len(crects)):
                aid_j, _, r_j = crects[j]
                if _is_geminal_or_bonded(aid_i, aid_j):
                    continue
                clr = _rects_clearance(r_i, r_j)
                if clr < min_clr:
                    min_clr = clr
                if clr < 2.2:
                    lbl_overlaps += 1
                elif clr < 5.2:
                    lbl_crowded += 1

        return (
            atom_clashes,
            crossings,
            lbl_overlaps,
            lbl_bond_hits,
            lbl_crowded,
            atom_crowded,
            -min(min_clr, 20.0),
            -min(min_atom_d, 2.0 * bond_len),
        )

    base_score = _score_coords(coords)
    # Build candidate move sets: single branch flips + symmetric disjoint pair flips
    branches.sort(key=lambda item: len(item[2]))
    moves: List[List[Tuple[str, str, Set[str]]]] = [[b] for b in branches[:16]]
    for nid1, nid2 in colliding_pairs[:4]:
        b1s = [b for b in branches if nid1 in b[2] and nid2 not in b[2]][:3]
        b2s = [b for b in branches if nid2 in b[2] and nid1 not in b[2]][:3]
        for b1 in b1s:
            for b2 in b2s:
                if b1[2].isdisjoint(b2[2]) and b1[0] not in b2[2] and b2[0] not in b1[2]:
                    moves.append([b1, b2])

    best_coords: Optional[Dict[str, Tuple[float, float]]] = None
    best_key: Optional[Tuple[int, int, int, int, int, int, int, float, float]] = None

    def _rank_key(
        sc: Tuple[int, int, int, int, int, int, float, float],
        is_sym_pair: bool,
    ) -> Tuple[int, int, int, int, int, int, int, float, float]:
        sym_pref = (
            0
            if (is_sym_pair and sc[0] == 0 and sc[1] == 0 and sc[2] == 0 and sc[3] == 0 and sc[4] == 0 and (-sc[6]) >= 4.5)
            else 1
        )
        return (sc[0], sc[1], sc[2], sc[3], sc[4], sc[5], sym_pref, sc[6], sc[7])

    core_cx = sum(coords[fid][0] for fid in frozen_ids if fid in coords) / max(1, sum(1 for fid in frozen_ids if fid in coords)) if frozen_ids else 0.0
    core_cy = sum(coords[fid][1] for fid in frozen_ids if fid in coords) / max(1, sum(1 for fid in frozen_ids if fid in coords)) if frozen_ids else 0.0
    has_frozen_core = any(fid in coords for fid in frozen_ids)

    def _folds_inward_over_core(cand: Dict[str, Tuple[float, float]], u: str, v: str, br: Set[str]) -> bool:
        if not has_frozen_core or u not in frozen_ids:
            return False
        # Outward radial direction from frozen scaffold centroid through attachment atom u
        rx = coords[u][0] - core_cx
        ry = coords[u][1] - core_cy
        rlen = math.hypot(rx, ry)
        if rlen < 1e-3:
            return False
        rx /= rlen
        ry /= rlen
        child_nbs = [nb for nb in adj_kept.get(v, ()) if nb != u and nb in cand]
        if not child_nbs:
            return False
        before_out = sum((coords[nb][0] - coords[v][0]) * rx + (coords[nb][1] - coords[v][1]) * ry for nb in child_nbs) / len(child_nbs)
        after_out = sum((cand[nb][0] - cand[v][0]) * rx + (cand[nb][1] - cand[v][1]) * ry for nb in child_nbs) / len(child_nbs)
        # Never flip an outward-extending scaffold substituent backward over the frozen ring (radially OR horizontally across the ring!)
        if before_out > 0.05 * bond_len and after_out < 0.05 * bond_len:
            return True
        side_x = coords[u][0] - core_cx
        if abs(side_x) > 0.20 * bond_len:
            sgn = 1.0 if side_x > 0 else -1.0
            bx_out = sum((coords[nb][0] - coords[v][0]) * sgn for nb in child_nbs) / len(child_nbs)
            ax_out = sum((cand[nb][0] - cand[v][0]) * sgn for nb in child_nbs) / len(child_nbs)
            if bx_out > 0.05 * bond_len and ax_out <= 0.05 * bond_len:
                return True
        return False

    base_key = _rank_key(base_score, False)
    for mv in moves:
        cand0 = coords
        for u, v, br in mv:
            cand0 = _reflect_branch(cand0, u, v, br)
        if base_score[0] == 0 and base_score[1] == 0:
            if any(_folds_inward_over_core(cand0, u, v, br) for u, v, br in mv):
                continue
        cand_list = [cand0]
        if len(mv) == 1:
            u0, v0, br0 = mv[0]
            cand_list.extend(_geminal_leaf_variants(cand0, u0, v0, br0))
        is_sym = len(mv) == 2 and len(mv[0][2]) == len(mv[1][2])
        for cand in cand_list:
            sc = _score_coords(cand)
            # Never accept increased atom clashes or bond crossings
            if (sc[0], sc[1]) > (base_score[0], base_score[1]):
                continue
            # Must strictly reduce clashes/overlaps/crowding OR open up minimum clearance significantly (>= 2.0 pt)
            improved_counts = (sc[0], sc[1], sc[2], sc[3], sc[4], sc[5]) < (
                base_score[0],
                base_score[1],
                base_score[2],
                base_score[3],
                base_score[4],
                base_score[5],
            )
            improved_clr = (
                (sc[0], sc[1], sc[2], sc[3], sc[4], sc[5])
                == (base_score[0], base_score[1], base_score[2], base_score[3], base_score[4], base_score[5])
                and ((-sc[6]) - (-base_score[6]) >= 2.0)
            )
            if not (improved_counts or improved_clr):
                continue
            rk = _rank_key(sc, is_sym)
            if best_key is None or rk < best_key:
                best_key = rk
                best_coords = cand

    if best_coords is not None and best_key is not None and best_key < base_key:
        coords.update(best_coords)


def _stitch_external_subgraphs(
    ir: ChemIR,
    locked: LockedSubgraph | Sequence[LockedSubgraph],
    unplaced: Set[str],
    kept_ids: Set[str],
    superatoms: Dict[str, FoldedSuperatom],
    coords: Dict[str, Tuple[float, float]],
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]],
    bond_len: float,
    label_size: float = 12.0,
) -> Set[str]:
    """Rigid-body stitch non-scaffold subgraphs (single-bond or spiro) onto locked scaffold(s)."""
    locked_list = [locked] if isinstance(locked, LockedSubgraph) else list(locked)
    adj = {a.id: [n for n in ir.neighbor_ids(a.id) if n in kept_ids] for a in ir.atoms if a.id in kept_ids}
    all_bond_pairs = [(b.a, b.b) for b in ir.bonds if b.a in kept_ids and b.b in kept_ids]
    extra_h_ids: Set[str] = set()
    for lk in locked_list:
        for h_id, h_info in (lk.extra_display_h or {}).items():
            if h_id in coords:
                pid = h_info["parent"]
                extra_h_ids.add(h_id)
                adj.setdefault(pid, [])
                if h_id not in adj[pid]:
                    adj[pid].append(h_id)
                adj[h_id] = [pid]
                all_bond_pairs.append((pid, h_id))
    placed = set(coords.keys())
    all_core_ids: Set[str] = set()
    all_internal_ids: Set[str] = set()
    all_sites: List[ExocyclicSite] = []
    for lk in locked_list:
        all_core_ids |= set(lk.match.core_atom_ids)
        all_internal_ids |= set(lk.internal_atom_ids)
        all_sites.extend(lk.exocyclic_sites)
    non_core_site_subs: Set[str] = {
        s.sub_atom_id for s in all_sites if s.sub_atom_id in placed and s.sub_atom_id not in all_internal_ids
    }
    stitched_frozen: Set[str] = set()

    # Partition `unplaced` into connected components, allowing bridges across non-internal exocyclic
    # site atoms (so spiro substituents + attached =O/substituents stay in a single rigid subgraph!)
    seen: Set[str] = set()
    components: List[Set[str]] = []
    for uid in sorted(unplaced):
        if uid in seen:
            continue
        comp: Set[str] = set()
        seen_trav: Set[str] = {uid}
        q = [uid]
        while q:
            cur = q.pop()
            if cur in unplaced:
                comp.add(cur)
                seen.add(cur)
            for nb in adj.get(cur, []):
                if nb in seen_trav:
                    continue
                if nb in unplaced or nb in non_core_site_subs:
                    seen_trav.add(nb)
                    q.append(nb)
        if comp:
            components.append(comp)

    for comp in components:
        touched_sites = [
            s for s in all_sites
            if s.sub_atom_id in comp or any(n in comp for n in adj.get(s.sub_atom_id, []))
        ]
        core_anchors_in_sites = {s.core_atom_id for s in touched_sites}

        is_placed_bridge_leaf = False
        if len(comp) == 1:
            _only_leaf = next(iter(comp))
            _placed_parents = [nb for nb in adj.get(_only_leaf, []) if nb in placed]
            if len(_placed_parents) == 1:
                _pp = _placed_parents[0]
                if len([nb for nb in adj.get(_pp, []) if nb in placed and nb != _only_leaf]) >= 2:
                    is_placed_bridge_leaf = True

        if len(core_anchors_in_sites) == 1 and not is_placed_bridge_leaf:
            core_anchor = next(iter(core_anchors_in_sites))
            site_subs = [s for s in touched_sites if s.core_atom_id == core_anchor]
            ring_ref: Optional[str] = None
            if len(site_subs) == 1:
                s0_id = site_subs[0].sub_atom_id
                for st in ir.stereo:
                    if st.kind == "double_bond" and len(st.atoms) >= 4:
                        a1_db, d1_db, d2_db, a2_db = st.atoms[:4]
                        if {d1_db, d2_db} == {core_anchor, s0_id}:
                            cand_ref = a1_db if d1_db == core_anchor else a2_db
                            if cand_ref in coords and cand_ref not in comp and cand_ref != s0_id:
                                ring_ref = cand_ref
                                break
            sub_graph_ids = set(comp) | {core_anchor} | {s.sub_atom_id for s in site_subs}
            if ring_ref:
                for rn in adj.get(core_anchor, []):
                    if rn in coords and rn not in comp:
                        sub_graph_ids.add(rn)
                sub_graph_ids.add(ring_ref)
            ext_coords, ext_styles = layout_subgraph_coordgen(ir, sub_graph_ids, bond_len=bond_len)
            if len(site_subs) == 1 and not ring_ref:
                s0_id = site_subs[0].sub_atom_id
                bs_anchor = ext_styles.get((s0_id, core_anchor)) or ext_styles.get((core_anchor, s0_id))
                if (
                    bs_anchor
                    and bs_anchor.get("b") == s0_id
                    and "wedge" in str(bs_anchor.get("display", "")).lower()
                ):
                    expanded_sub = set(sub_graph_ids)
                    for rn in adj.get(core_anchor, []):
                        if rn in coords and rn not in comp:
                            expanded_sub.add(rn)
                    if len(expanded_sub) > len(sub_graph_ids):
                        ext_coords, ext_styles = layout_subgraph_coordgen(ir, expanded_sub, bond_len=bond_len)

            p_anchor_locked = coords[core_anchor]
            p_anchor_ext = ext_coords[core_anchor]

            if len(site_subs) >= 2:
                # SPIRO rigid alignment using live world vectors
                s0, s1 = site_subs[0], site_subs[1]
                v_lock_0 = (coords[s0.sub_atom_id][0] - p_anchor_locked[0], coords[s0.sub_atom_id][1] - p_anchor_locked[1])
                v_lock_1 = (coords[s1.sub_atom_id][0] - p_anchor_locked[0], coords[s1.sub_atom_id][1] - p_anchor_locked[1])
                v_ext_0 = (ext_coords[s0.sub_atom_id][0] - p_anchor_ext[0], ext_coords[s0.sub_atom_id][1] - p_anchor_ext[1])
                v_ext_1 = (ext_coords[s1.sub_atom_id][0] - p_anchor_ext[0], ext_coords[s1.sub_atom_id][1] - p_anchor_ext[1])

                cr_lock = v_lock_0[0] * v_lock_1[1] - v_lock_0[1] * v_lock_1[0]
                cr_ext = v_ext_0[0] * v_ext_1[1] - v_ext_0[1] * v_ext_1[0]
                if (cr_lock * cr_ext) < 0.0:
                    for k in list(ext_coords.keys()):
                        x, y = ext_coords[k]
                        ext_coords[k] = (2 * p_anchor_ext[0] - x, y)
                    for st_k, st_v in ext_styles.items():
                        if st_v["display"] == "WedgeBegin":
                            st_v["display"] = "WedgedHashBegin"
                        elif st_v["display"] == "WedgedHashBegin":
                            st_v["display"] = "WedgeBegin"
                    v_ext_0 = (ext_coords[s0.sub_atom_id][0] - p_anchor_ext[0], ext_coords[s0.sub_atom_id][1] - p_anchor_ext[1])
                    v_ext_1 = (ext_coords[s1.sub_atom_id][0] - p_anchor_ext[0], ext_coords[s1.sub_atom_id][1] - p_anchor_ext[1])

                def _norm(v):
                    ln = math.hypot(v[0], v[1]) or 1.0
                    return (v[0] / ln, v[1] / ln)

                u_l0, u_l1 = _norm(v_lock_0), _norm(v_lock_1)
                u_e0, u_e1 = _norm(v_ext_0), _norm(v_ext_1)
                # Preserve strictly vertical axial spiro bonds (e.g. [4.5]-spiroketal C1-O at exact +-90.00 deg)
                # instead of splitting the small 3 deg pentagon-vs-chair mismatch onto the vertical axis!
                is_vert_0 = abs(u_l0[0]) < 0.03 and abs(u_l0[1]) > 0.99
                is_vert_1 = abs(u_l1[0]) < 0.03 and abs(u_l1[1]) > 0.99
                dot_l = max(-1.0, min(1.0, u_l0[0] * u_l1[0] + u_l0[1] * u_l1[1]))
                dot_e = max(-1.0, min(1.0, u_e0[0] * u_e1[0] + u_e0[1] * u_e1[1]))
                ang_mismatch = abs(math.degrees(math.acos(dot_l)) - math.degrees(math.acos(dot_e)))
                if (is_vert_0 ^ is_vert_1) and ang_mismatch < 15.0:
                    if is_vert_0:
                        dtheta = math.atan2(u_l0[1], u_l0[0]) - math.atan2(u_e0[1], u_e0[0])
                    else:
                        dtheta = math.atan2(u_l1[1], u_l1[0]) - math.atan2(u_e1[1], u_e1[0])
                else:
                    ang_lock = math.atan2(u_l0[1] + u_l1[1], u_l0[0] + u_l1[0])
                    ang_ext = math.atan2(u_e0[1] + u_e1[1], u_e0[0] + u_e1[0])
                    dtheta = ang_lock - ang_ext

                for k in list(ext_coords.keys()):
                    rx, ry = _rot_xy(ext_coords[k], dtheta, pivot=p_anchor_ext)
                    ext_coords[k] = (rx - p_anchor_ext[0] + p_anchor_locked[0], ry - p_anchor_ext[1] + p_anchor_locked[1])

                for k, xy in ext_coords.items():
                    if k != core_anchor and k not in all_core_ids:
                        coords[k] = xy
                        stitched_frozen.add(k)
                for bk, bv in ext_styles.items():
                    if not (set(bk) <= all_core_ids) and core_anchor not in bk:
                        bond_styles[bk] = bv
            elif len(site_subs) == 1:
                s0 = site_subs[0]
                p_sub_locked = coords[s0.sub_atom_id]
                v_lock = (p_sub_locked[0] - p_anchor_locked[0], p_sub_locked[1] - p_anchor_locked[1])
                v_ext = (ext_coords[s0.sub_atom_id][0] - p_anchor_ext[0], ext_coords[s0.sub_atom_id][1] - p_anchor_ext[1])
                dtheta = math.atan2(v_lock[1], v_lock[0]) - math.atan2(v_ext[1], v_ext[0])
                best_coords = None
                best_styles = None
                best_score = None
                best_scale = 1.0
                existing_atoms_map = {k: v for k, v in coords.items() if k not in comp}
                existing_pts = [
                    coords[k] for k in coords
                    if k not in (core_anchor, s0.sub_atom_id) and k not in comp
                ]
                existing_bonds = [
                    (u, v) for u, v in all_bond_pairs
                    if u in coords and v in coords and u not in comp and v not in comp
                ]
                comp_bonds = [
                    (u, v) for u, v in all_bond_pairs
                    if (u in comp or v in comp) and core_anchor not in (u, v)
                ]
                existing_boxes_full = collect_label_rects(
                    existing_atoms_map, ir, adj, superatoms, label_size=label_size
                )
                existing_boxes = [rc for _, _, rc in existing_boxes_full]

                # Outward radial unit vector from parent scaffold ring centroid through core_anchor
                # (when the anchor bond intentionally projects opposite centroid-x, e.g. 4C1 C2-O2 down-left,
                # follow the anchor bond vector outward so chains never fold back into C1 / C1-H).
                out_u_st: Optional[Tuple[float, float]] = None
                v_lock_n = math.hypot(v_lock[0], v_lock[1]) or 1.0
                for lk_s in locked_list:
                    if core_anchor in lk_s.match.core_atom_ids or core_anchor in lk_s.internal_atom_ids:
                        c_pts_s = [coords[a] for a in lk_s.match.core_atom_ids if a in coords]
                        if c_pts_s:
                            rcx_s = sum(p[0] for p in c_pts_s) / len(c_pts_s)
                            rcy_s = sum(p[1] for p in c_pts_s) / len(c_pts_s)
                            ox_s, oy_s = p_anchor_locked[0] - rcx_s, p_anchor_locked[1] - rcy_s
                            on_s = math.hypot(ox_s, oy_s)
                            if on_s > 1e-4:
                                if (v_lock[0] * ox_s) < -1e-2:
                                    out_u_st = (v_lock[0] / v_lock_n, v_lock[1] / v_lock_n)
                                else:
                                    out_u_st = (ox_s / on_s, oy_s / on_s)
                            break
                sub_children = [nb for nb in adj.get(s0.sub_atom_id, []) if nb in comp]

                is_strict_vert_c1_ax = (
                    abs(v_lock[0]) < 0.05 * bond_len
                    and abs(v_lock[1]) > 0.50 * bond_len
                    and any(
                        lk_s.match.plugin_name in ("pyranose", "furanose") and lk_s.match.atom_map.get("C1") == core_anchor
                        for lk_s in locked_list
                    )
                )
                ext_scales = (1.0, 1.14, 1.20, 1.25) if is_strict_vert_c1_ax else (1.0,)

                allowed_mirrors = (False, True)
                if ring_ref and ring_ref in coords and ring_ref in ext_coords:
                    ref_v_lock = (coords[ring_ref][0] - p_anchor_locked[0], coords[ring_ref][1] - p_anchor_locked[1])
                    want_sign = ref_v_lock[0] * v_lock[1] - ref_v_lock[1] * v_lock[0]
                    valid_mirrors: List[bool] = []
                    for mf in (False, True):
                        px_r, py_r = ext_coords[ring_ref][0] - p_anchor_ext[0], ext_coords[ring_ref][1] - p_anchor_ext[1]
                        rx_r, ry_r = _rot_xy((px_r, py_r), dtheta)
                        if mf:
                            ln_m = math.hypot(v_lock[0], v_lock[1]) or 1.0
                            ux_m, uy_m = v_lock[0] / ln_m, v_lock[1] / ln_m
                            dp_m = rx_r * ux_m + ry_r * uy_m
                            rx_r, ry_r = 2 * dp_m * ux_m - rx_r, 2 * dp_m * uy_m - ry_r
                        got_sign = rx_r * v_lock[1] - ry_r * v_lock[0]
                        if want_sign * got_sign > 0:
                            valid_mirrors.append(mf)
                    if valid_mirrors:
                        allowed_mirrors = tuple(valid_mirrors)

                for ext_scale in ext_scales:
                    shift_y = (ext_scale - 1.0) * v_lock[1]
                    p_sub_eff = (p_sub_locked[0], p_sub_locked[1] + shift_y)
                    for mirror_flag in allowed_mirrors:
                        cand = {}
                        for k, (x, y) in ext_coords.items():
                            px, py = x - p_anchor_ext[0], y - p_anchor_ext[1]
                            rx, ry = _rot_xy((px, py), dtheta)
                            if mirror_flag:
                                ln = math.hypot(v_lock[0], v_lock[1]) or 1.0
                                ux, uy = v_lock[0] / ln, v_lock[1] / ln
                                dotp = rx * ux + ry * uy
                                rx, ry = 2 * dotp * ux - rx, 2 * dotp * uy - ry
                            if k == core_anchor:
                                cand[k] = p_anchor_locked
                            else:
                                cand[k] = (p_anchor_locked[0] + rx, p_anchor_locked[1] + ry + shift_y)
                        clr = min(
                            (_dist_pt(cand[k], ep) for k in comp for ep in existing_pts),
                            default=bond_len,
                        )
                        cross_cnt = 0
                        for u1, v1 in comp_bonds:
                            if u1 not in cand or v1 not in cand:
                                continue
                            for u2, v2 in existing_bonds:
                                if u1 in (u2, v2) or v1 in (u2, v2):
                                    continue
                                p_u2 = p_sub_eff if u2 == s0.sub_atom_id else coords[u2]
                                p_v2 = p_sub_eff if v2 == s0.sub_atom_id else coords[v2]
                                if _seg_intersect(cand[u1], cand[v1], p_u2, p_v2):
                                    cross_cnt += 1
                        merged_pts = {
                            **existing_atoms_map,
                            s0.sub_atom_id: p_sub_eff,
                            **{k: cand[k] for k in comp if k in cand},
                        }
                        merged_bonds = existing_bonds + [
                            (u1, v1) for u1, v1 in comp_bonds if u1 in merged_pts and v1 in merged_pts
                        ]
                        cand_boxes_full = [
                            (oid, otxt, rc)
                            for oid, otxt, rc in collect_label_rects(merged_pts, ir, adj, superatoms, label_size=label_size)
                            if oid in comp
                        ]
                        lbl_hits = 0
                        for oid, otxt, obx in cand_boxes_full:
                            if len(otxt) >= 2 and _label_hits_graph(obx, oid, merged_pts, merged_bonds, pad=2.0):
                                lbl_hits += 1
                        for oid, otxt, obx in existing_boxes_full:
                            if (len(otxt) >= 2 or oid in extra_h_ids) and _label_hits_graph(obx, oid, merged_pts, merged_bonds, pad=2.0):
                                lbl_hits += 1
                        for hid in extra_h_ids:
                            h_xy = coords[hid]
                            for u1, v1 in comp_bonds:
                                if u1 in cand and v1 in cand and _pt_seg_dist(h_xy, cand[u1], cand[v1]) < 0.48 * bond_len:
                                    lbl_hits += 1
                        min_box_clr = min(
                            (_rects_clearance(b1, b2) for _, _, b1 in cand_boxes_full for b2 in existing_boxes),
                            default=20.0,
                        )
                        out_dot = 0.0
                        if out_u_st is not None and sub_children:
                            dots_c = []
                            for ch_id in sub_children:
                                if ch_id in cand:
                                    vx_c = cand[ch_id][0] - p_sub_eff[0]
                                    vy_c = cand[ch_id][1] - p_sub_eff[1]
                                    ln_c = math.hypot(vx_c, vy_c)
                                    if ln_c > 1e-4:
                                        dots_c.append((vx_c * out_u_st[0] + vy_c * out_u_st[1]) / ln_c)
                            if dots_c:
                                out_dot = sum(dots_c) / len(dots_c)
                        safe_clr = (
                            cross_cnt == 0
                            and lbl_hits == 0
                            and clr >= 0.68 * bond_len
                            and min_box_clr >= 2.0
                        )
                        sc_key = (
                            -cross_cnt,
                            -lbl_hits,
                            1 if safe_clr else 0,
                            -round(abs(ext_scale - 1.0), 3) if safe_clr else 0.0,
                            (1 if out_dot > 0.15 else 0) if safe_clr else 0,
                            round(out_dot, 3) if safe_clr else 0.0,
                            round(min(min_box_clr, 12.0), 2),
                            round(clr, 2),
                        )
                        if best_score is None or sc_key > best_score:
                            best_score = sc_key
                            best_coords = cand
                            best_scale = ext_scale
                            best_styles = {
                                bk: {
                                    **bv,
                                    "display": (
                                        "WedgedHashBegin" if (mirror_flag and bv["display"] == "WedgeBegin")
                                        else "WedgeBegin" if (mirror_flag and bv["display"] == "WedgedHashBegin")
                                        else bv["display"]
                                    ),
                                }
                                for bk, bv in ext_styles.items()
                            }
                assert best_coords is not None and best_styles is not None
                if abs(best_scale - 1.0) > 1e-6:
                    coords[s0.sub_atom_id] = best_coords[s0.sub_atom_id]
                for k in comp:
                    coords[k] = best_coords[k]
                    stitched_frozen.add(k)
                for bk, bv in best_styles.items():
                    if bk[0] in comp or bk[1] in comp:
                        if core_anchor not in bk:
                            bond_styles[bk] = bv
        else:
            anchor_map = {k: coords[k] for k in placed if any(nb in comp for nb in adj.get(k, []))}
            # When stitching a single substituent (e.g. F on a chiral -CHF- glycosidic bridge) onto a placed
            # bridge atom with >=2 placed neighbors, place it cleanly along the open bisector and compute exact stereo!
            handled_chiral_bridge_leaf = False
            if len(anchor_map) == 1 and len(comp) == 1:
                b_anchor = next(iter(anchor_map.keys()))
                leaf_id = next(iter(comp))
                placed_nbs = [nb for nb in adj.get(b_anchor, []) if nb in placed and nb != leaf_id]
                if len(placed_nbs) >= 2:
                    pa = coords[b_anchor]
                    u_vecs = []
                    for pnb in placed_nbs[:2]:
                        vx, vy = coords[pnb][0] - pa[0], coords[pnb][1] - pa[1]
                        ln = math.hypot(vx, vy) or 1.0
                        u_vecs.append((vx / ln, vy / ln))
                    bx_sum = u_vecs[0][0] + u_vecs[1][0]
                    by_sum = u_vecs[0][1] + u_vecs[1][1]
                    bn = math.hypot(bx_sum, by_sum)
                    if bn > 1e-4:
                        out_u = (-bx_sum / bn, -by_sum / bn)
                    else:
                        out_u = (-u_vecs[0][1], u_vecs[0][0])
                    # Choose the higher-clearance side between outward bisector and its opposite
                    cand_pts_b = [
                        (pa[0] + out_u[0] * bond_len, pa[1] + out_u[1] * bond_len),
                        (pa[0] - out_u[0] * bond_len, pa[1] - out_u[1] * bond_len),
                    ]
                    best_leaf_pt = max(
                        cand_pts_b,
                        key=lambda pt: min((_dist_pt(pt, coords[ok]) for ok in placed if ok != b_anchor), default=bond_len * 2.0),
                    )
                    coords[leaf_id] = best_leaf_pt
                    stitched_frozen.add(leaf_id)
                    # Compute exact WedgeBegin/WedgedHashBegin on (b_anchor, leaf_id) from ChemIR tetrahedral stereo
                    for st_ir in ir.stereo:
                        if st_ir.kind == "tetrahedral" and st_ir.atoms and st_ir.atoms[0] == b_anchor:
                            sub_ids_br = {b_anchor, leaf_id, placed_nbs[0], placed_nbs[1]}
                            cmap_br = {nid_b: coords[nid_b] for nid_b in sub_ids_br}
                            _, br_styles = layout_subgraph_coordgen(ir, sub_ids_br, bond_len=bond_len, coord_map=cmap_br)
                            # Re-evaluate wedge strictly on pinned coordinates
                            from rdkit.Geometry import Point3D
                            from ..core.ir import _perm_parity
                            rw_br = Chem.RWMol()
                            idx_m: Dict[str, int] = {}
                            for nid_b in sorted(sub_ids_br):
                                air_b = ir.atom_by_id(nid_b)
                                idx_m[nid_b] = rw_br.AddAtom(Chem.Atom(max(1, _element_z(air_b.element))))
                            for pnb_b in (placed_nbs[0], placed_nbs[1], leaf_id):
                                rw_br.AddBond(idx_m[b_anchor], idx_m[pnb_b], Chem.BondType.SINGLE)
                            mol_br = rw_br.GetMol()
                            conf_br = Chem.Conformer(mol_br.GetNumAtoms())
                            for nid_b, ix_b in idx_m.items():
                                conf_br.SetAtomPosition(ix_b, Point3D(coords[nid_b][0], -coords[nid_b][1], 0.0))
                            mol_br.AddConformer(conf_br, assignId=True)
                            parity_b = st_ir.params.get("parity")
                            nbr_ord_b = st_ir.params.get("nbr_order")
                            if parity_b in ("CW", "CCW") and nbr_ord_b:
                                mapped_b = [idx_m.get(n) for n in nbr_ord_b if n in idx_m]
                                c_at_b = mol_br.GetAtomWithIdx(idx_m[b_anchor])
                                act_b = [b.GetOtherAtom(c_at_b).GetIdx() for b in c_at_b.GetBonds()]
                                if len(mapped_b) == len(act_b) == 3 and set(mapped_b) == set(act_b):
                                    tag_b = Chem.ChiralType.CHI_TETRAHEDRAL_CW if parity_b == "CW" else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                                    if _perm_parity(mapped_b, act_b) % 2 == 1:
                                        tag_b = Chem.ChiralType.CHI_TETRAHEDRAL_CCW if tag_b == Chem.ChiralType.CHI_TETRAHEDRAL_CW else Chem.ChiralType.CHI_TETRAHEDRAL_CW
                                    c_at_b.SetChiralTag(tag_b)
                                    Chem.SanitizeMol(mol_br)
                                    Chem.WedgeMolBonds(mol_br, mol_br.GetConformer(0))
                                    # Check if RDKit wedged the leaf bond; if RDKit wedged a ring bond instead, compute leaf wedge directly
                                    disp_leaf = ""
                                    for rb in mol_br.GetBonds():
                                        if {rb.GetBeginAtomIdx(), rb.GetEndAtomIdx()} == {idx_m[b_anchor], idx_m[leaf_id]}:
                                            bd_dir = rb.GetBondDir()
                                            if bd_dir == Chem.BondDir.BEGINWEDGE:
                                                disp_leaf = "WedgeBegin"
                                            elif bd_dir == Chem.BondDir.BEGINDASH:
                                                disp_leaf = "WedgedHashBegin"
                                    if not disp_leaf:
                                        for cand_disp, rd_dir in (("WedgeBegin", Chem.BondDir.BEGINWEDGE), ("WedgedHashBegin", Chem.BondDir.BEGINDASH)):
                                            m_test = Chem.RWMol(mol_br)
                                            m_test.GetAtomWithIdx(idx_m[b_anchor]).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                                            for rb in m_test.GetBonds():
                                                rb.SetBondDir(Chem.BondDir.NONE)
                                            rb_l = m_test.GetBondBetweenAtoms(idx_m[b_anchor], idx_m[leaf_id])
                                            rb_l.SetBondDir(rd_dir)
                                            mt_mol = m_test.GetMol()
                                            Chem.AssignChiralTypesFromBondDirs(mt_mol, 0)
                                            if mt_mol.GetAtomWithIdx(idx_m[b_anchor]).GetChiralTag() == tag_b:
                                                disp_leaf = cand_disp
                                                break
                                    if disp_leaf:
                                        bond_styles[(b_anchor, leaf_id)] = {"b": b_anchor, "e": leaf_id, "display": disp_leaf}
                            break
                    handled_chiral_bridge_leaf = True
            if not handled_chiral_bridge_leaf:
                sub_graph_ids = set(comp) | set(anchor_map.keys())
                ext_coords, ext_styles = layout_subgraph_coordgen(ir, sub_graph_ids, bond_len=bond_len, coord_map=anchor_map)
                for k in comp:
                    coords[k] = ext_coords[k]
                    stitched_frozen.add(k)
                for bk, bv in ext_styles.items():
                    if bk[0] in comp or bk[1] in comp:
                        bond_styles[bk] = bv

    return stitched_frozen


def _dist_pt(a: Tuple[float, float], b: Tuple[float, float]) -> float:
    return math.hypot(a[0] - b[0], a[1] - b[1])


def _assemble_multi_scaffolds(
    ir: ChemIR,
    scaffold_hits: List[Tuple[Any, ScaffoldMatch]],
    kept_ids: Set[str],
    superatoms: Dict[str, FoldedSuperatom],
    intent: DisplayIntent,
    style: Dict[str, Any],
    coords: Dict[str, Tuple[float, float]],
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]],
    crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]],
    z_overrides: Dict[Tuple[str, str], int],
    bond_len: float,
    label_size: float,
    diagnostics: List[Dict[str, Any]],
    extra_display_h: Optional[Dict[str, Dict[str, Any]]] = None,
    locked_oxo_meta: Optional[Dict[str, Tuple[str, str, float]]] = None,
    scaffold_label_just_hints: Optional[Dict[str, str]] = None,
    pose_seed: Optional[Any] = None,
):
    """Unified 5-term energy two-wing glycosidic assembly + discrete branched x_flip + global relaxation."""
    from ..scaffolds.pyranose_chair import chair_exo_lobes
    from .energy import EnergyReport

    policy = intent.layout_policy or style.get("ring_orientation_policy", "horizontal_only")
    horizontal_only = policy == "horizontal_only"
    adj = {a.id: [n for n in ir.neighbor_ids(a.id) if n in kept_ids] for a in ir.atoms if a.id in kept_ids}
    bond_pairs = [(b.a, b.b) for b in ir.bonds if b.a in kept_ids and b.b in kept_ids]

    # Identify linkage graph topology cleanly using base layouts
    want_anom_h, anom_h_col = _extract_anomeric_h_request(list(intent.highlights or []), style)
    full_adj_ir = {a.id: ir.neighbor_ids(a.id) for a in ir.atoms}
    _ms_oxo_conf = getattr(intent, "oxocarbenium_conformer", None)
    _ms_conf = getattr(intent, "conformer", None)

    def _layout_scaffold_with_h(plug_i, m_i, opts_i):
        eff_opts = dict(opts_i or {})
        if m_i.plugin_name == "pyranose":
            if "oxocarbenium_conformer" not in eff_opts and _ms_oxo_conf:
                eff_opts["oxocarbenium_conformer"] = _ms_oxo_conf
            if "conformer" not in eff_opts and _ms_conf:
                eff_opts["conformer"] = _ms_conf
            if pose_seed is not None:
                if "view" not in eff_opts and getattr(pose_seed, "ring_xflip", False):
                    eff_opts["view"] = "x_flip"
                seed_c6_ms = getattr(pose_seed, "c6_rotamer", None)
                if "c6_rotamer" not in eff_opts and seed_c6_ms:
                    if seed_c6_ms == "left_180":
                        eff_opts["c6_rotamer"] = "left"
                    elif seed_c6_ms == "upright_-28":
                        eff_opts["c6_rotamer"] = "right"
        elif m_i.plugin_name == "furanose":
            _fc_ms = _ms_oxo_conf or _ms_conf
            if "conformer" not in eff_opts and _fc_ms and str(_fc_ms).strip().lower() in ("3e", "e3", "envelope_330", "bicyclic_330"):
                eff_opts["conformer"] = _fc_ms
        if "c6_rotamer" not in eff_opts and _chair_has_c4_eq_sphere(ir, m_i, intent, full_adj_ir):
            eff_opts["_c4_eq_has_sphere"] = True
        eff_opts.setdefault("label_size", label_size)
        lk_i = plug_i.layout_2d(ir, m_i, bond_len=bond_len, options=eff_opts)
        if want_anom_h:
            _attach_anomeric_h_to_locked(lk_i, ir, full_adj_ir, bond_len, color_idx=anom_h_col)
        return lk_i

    base_locked: List[LockedSubgraph] = [
        _layout_scaffold_with_h(plug, m, intent.orientations.get(m.match_id))
        for plug, m in scaffold_hits
    ]
    atom_owner: Dict[str, int] = {}
    for idx, lk in enumerate(base_locked):
        for aid in lk.coords:
            if aid in lk.match.core_atom_ids or aid in lk.internal_atom_ids:
                atom_owner[aid] = idx

    edges: List[Tuple[int, str, Optional[str], int, str]] = []
    bridge_ids: Set[str] = set()
    for aid in sorted(kept_ids):
        if aid in atom_owner:
            continue
        nbs = adj.get(aid, [])
        owners = [(atom_owner[nb], nb) for nb in nbs if nb in atom_owner]
        if len(owners) >= 2 and owners[0][0] != owners[1][0]:
            bridge_ids.add(aid)
            i0, a0 = owners[0]
            i1, a1 = owners[1]
            p0_name = base_locked[i0].match.plugin_name
            p1_name = base_locked[i1].match.plugin_name
            m0_c1 = base_locked[i0].match.atom_map.get("C1") if p0_name in ("pyranose", "furanose") else None
            m1_c1 = base_locked[i1].match.atom_map.get("C1") if p1_name in ("pyranose", "furanose") else None
            if a1 == m1_c1 and a0 != m0_c1:
                edges.append((i0, a0, aid, i1, a1))
            elif a0 == m0_c1 and a1 != m1_c1:
                edges.append((i1, a1, aid, i0, a0))
            elif a0 == m0_c1 and a1 == m1_c1:
                # 1<->1/2 linkage (e.g. Sucrose): put pyranose on LEFT (donor) and furanose on RIGHT (acceptor)
                if p0_name == "pyranose" and p1_name == "furanose":
                    edges.append((i1, a1, aid, i0, a0))
                else:
                    edges.append((i0, a0, aid, i1, a1))
            else:
                edges.append((i0, a0, aid, i1, a1))

    donors_set = {e[3] for e in edges}
    roots = [i for i in range(len(base_locked)) if i not in donors_set]
    root_idx = roots[0] if roots else len(base_locked) - 1

    # Hard carbohydrate rule: never auto-flip pyranose/furanose chairs upside down (x_flip)
    # unless explicitly requested by the user in intent.orientations.
    acc_sites_per_scaffold: Dict[int, Set[str]] = {i: set() for i in range(len(base_locked))}
    for acc_i, acc_c, _, _, _ in edges:
        acc_sites_per_scaffold[acc_i].add(acc_c)

    view_configs: List[Dict[int, str]] = [{}]
    # Only for rigid linear C1-C#C-C1 head-to-head pyranose alkyne dimers: allow x_flip (+180 deg = Y-axis flip)
    # so the second chair faces left with O5 upright at top and exact 180.0 deg alkyne collinearity.
    if not edges and len(scaffold_hits) >= 2:
        sp_c_ids = {
            aid_s
            for b_s in ir.bonds
            if float(b_s.order or 1.0) >= 2.5
            for aid_s in (b_s.a, b_s.b)
        }
        if sp_c_ids:
            c1_touching_sp = [
                i for i, (_, m) in enumerate(scaffold_hits)
                if m.plugin_name == "pyranose"
                and m.atom_map.get("C1")
                and any(nb in sp_c_ids for nb in adj.get(m.atom_map["C1"], []))
                and "view" not in intent.orientations.get(m.match_id, {})
            ]
            if len(c1_touching_sp) >= 2:
                for ci_sp in c1_touching_sp:
                    if ci_sp != root_idx:
                        view_configs.append({ci_sp: "x_flip"})
    # Prefer standard right-to-left horizontal view_configs with root=furanose placed horizontally alongside pyranose
    # (left_anomer keeps O4 upright at top and bold front C2-C3 at bottom).
    acc_left_fur_indices: Set[int] = set()
    for acc_i, acc_c, _, don_i, _ in edges:
        if (
            scaffold_hits[acc_i][1].plugin_name == "furanose"
            and acc_c == base_locked[acc_i].match.atom_map.get("C1")
            and "view" not in intent.orientations.get(scaffold_hits[acc_i][1].match_id, {})
        ):
            acc_left_fur_indices.add(acc_i)
            cfg_l = {acc_i: "left_anomer"}
            if cfg_l not in view_configs:
                view_configs.insert(0, cfg_l)
        # Also allow upright flat-pentagon furanose donors to expand horizontally rightward (left_anomer)
        # when leftward expansion is sterically crowded (e.g. axial 1->2 or bulky 3,4-ketal 1->6).
        if (
            scaffold_hits[don_i][1].plugin_name == "furanose"
            and (base_locked[don_i].meta or {}).get("projection") == "flat_pentagon"
            and "view" not in intent.orientations.get(scaffold_hits[don_i][1].match_id, {})
        ):
            cfg_dl = {don_i: "left_anomer"}
            if cfg_dl not in view_configs:
                view_configs.append(cfg_dl)

    def _effective_conf_view(lk: LockedSubgraph) -> Tuple[str, str]:
        meta = lk.meta or {}
        return (
            str(meta.get("conformer", lk.match.params.get("conformer", "4C1"))),
            str(meta.get("view", lk.match.params.get("view", "default"))),
        )

    def _site_lobes_and_opp(
        lk: LockedSubgraph,
        site: ExocyclicSite,
    ) -> Tuple[Optional[str], Tuple[Tuple[float, ...], bool], Optional[Tuple[Tuple[float, float], ...]]]:
        role_name = None
        for rn, aid in lk.match.atom_map.items():
            if aid == site.core_atom_id:
                role_name = rn
                break
        if site.is_up is None:
            loc_deg = math.degrees(math.atan2(site.dir_vec[1], site.dir_vec[0]))
            # Exocyclic sp3 C6-CH2 freely rotates; allow left, up-left, upward, and up-right lobes
            # (mirrored when C6 sits below C5 on 1C4/x_flip) so (1->6) disaccharides clear bulky
            # 3,4-protecting groups (e.g. axial-UP 3,4-O-isopropylidene on D-Galp) with upright chairs.
            if lk.match.plugin_name == "pyranose" and role_name == "C6":
                c5_id_l = lk.match.atom_map.get("C5")
                c6_above_c5 = (
                    c5_id_l in lk.coords
                    and site.core_atom_id in lk.coords
                    and lk.coords[site.core_atom_id][1] < lk.coords[c5_id_l][1]
                )
                if c6_above_c5:
                    c6_lobes = (loc_deg, -135.0, -105.0, -60.0, -30.0)
                else:
                    c6_lobes = (loc_deg, +135.0, +105.0, +60.0, +30.0)
                return role_name, (c6_lobes, False), None
            return role_name, ((loc_deg, loc_deg + 45.0, loc_deg - 45.0), False), None
        if lk.match.plugin_name == "pyranose":
            c_conf, c_view = _effective_conf_view(lk)
            lobes_tbl = chair_exo_lobes(c_conf, c_view)
            if role_name in lobes_tbl:
                f_lobes, _, is_ax = lobes_tbl[role_name]["up" if site.is_up else "down"]
                o_lobes, _, _ = lobes_tbl[role_name]["down" if site.is_up else "up"]
                opp_vecs = tuple((math.cos(math.radians(a)), math.sin(math.radians(a))) for a in o_lobes)
                return role_name, (f_lobes, is_ax), opp_vecs
        loc_deg = math.degrees(math.atan2(site.dir_vec[1], site.dir_vec[0]))
        if lk.match.plugin_name == "furanose":
            if role_name in ("C1", "C4"):
                is_left_f = (lk.meta or {}).get("view") == "left_anomer"
                # Fan outward cleanly within the SAME anomeric face (never crossing horizontal into the opposite face!)
                if not is_left_f:
                    if site.dir_vec[1] >= 0:  # alpha / down face (+20..+90 deg)
                        sec_deg = loc_deg + 42.0 if loc_deg < 55.0 else loc_deg - 42.0
                    else:  # beta / up face (-90..-18 deg)
                        sec_deg = loc_deg - 42.0 if loc_deg > -55.0 else loc_deg + 42.0
                else:
                    if site.dir_vec[1] >= 0:  # left_anomer down face (+90..+160 deg)
                        sec_deg = loc_deg - 42.0 if loc_deg > 125.0 else loc_deg + 42.0
                    else:  # left_anomer up face (-160..-90 deg)
                        sec_deg = loc_deg + 42.0 if loc_deg < -125.0 else loc_deg - 42.0
                opp_v = ((-site.dir_vec[0], -site.dir_vec[1]),)
                return role_name, ((loc_deg, sec_deg), False), opp_v
            is_vert_fur = abs(site.dir_vec[0]) < 0.15
            return role_name, ((loc_deg,), is_vert_fur), ((-site.dir_vec[0], -site.dir_vec[1]),)
        return role_name, ((loc_deg,), False), ((-site.dir_vec[0], -site.dir_vec[1]),)

    def _wing_angle_cands(
        f_lobes: Tuple[float, ...],
        is_axial: bool,
        is_unpinned_c6: bool,
        relief_mode: bool = False,
    ) -> Tuple[Tuple[float, int], ...]:
        if is_unpinned_c6:
            cands_c6: List[Tuple[float, int]] = []
            seen_c6: Set[int] = set()
            c6_deltas = (0.0, -12.0, +12.0) if len(f_lobes) >= 4 else (0.0, -14.0, +14.0, -28.0, +28.0, -45.0, +45.0)
            for l_idx, base_a in enumerate(f_lobes):
                for d in c6_deltas:
                    ang = base_a + d
                    key = round(((ang + 180.0) % 360.0 - 180.0) / 4.0)
                    if key not in seen_c6:
                        seen_c6.add(key)
                        cands_c6.append((ang, l_idx))
            return tuple(cands_c6)
        if is_axial:
            return tuple((f_lobes[0] + d, 0) for d in (0.0, -7.0, +7.0, -12.0, +12.0, -17.0, +17.0))
        cands: List[Tuple[float, int]] = []
        seen_a: Set[int] = set()
        deltas = (0.0, -14.0, +14.0, -26.0, +26.0) if relief_mode else (0.0, -12.0, +12.0, -22.0, +22.0)
        for l_idx, base_a in enumerate(f_lobes):
            for d in deltas:
                ang = base_a + d
                key = round(ang * 2)
                if key not in seen_a:
                    seen_a.add(key)
                    cands.append((ang, l_idx))
        return tuple(cands)

    def _solve_from_root(
        locked_list: List[LockedSubgraph],
        root_rot_deg: float,
        relief_mode: bool = False,
        rot_override_by_idx: Optional[Dict[int, float]] = None,
        reverse_edges: bool = False,
    ) -> Tuple[bool, EnergyReport, Dict[str, Tuple[float, float]], Dict[Tuple[str, str], Dict[str, Any]], List[Any], Dict[Tuple[str, str], int], Dict[str, Dict[str, Any]]]:
        local_h_map: Dict[str, Dict[str, Any]] = {}
        local_adj: Dict[str, List[str]] = {k: list(v) for k, v in adj.items()}
        local_bond_pairs: List[Tuple[str, str]] = list(bond_pairs)
        for lk_h in locked_list:
            for h_id, h_info in (lk_h.extra_display_h or {}).items():
                local_h_map[h_id] = dict(h_info)
                pid = h_info["parent"]
                local_adj.setdefault(pid, []).append(h_id)
                local_adj[h_id] = [pid]
                local_bond_pairs.append((pid, h_id))

        c_coords: Dict[str, Tuple[float, float]] = {}
        c_bstyles: Dict[Tuple[str, str], Dict[str, Any]] = {}
        c_cross: List[Any] = []
        c_zov: Dict[Tuple[str, str], int] = dict(locked_list[root_idx].z_overrides)

        root_rad = math.radians(root_rot_deg)
        for k, xy in locked_list[root_idx].coords.items():
            c_coords[k] = _rot_xy(xy, root_rad)
        c_bstyles.update(locked_list[root_idx].bond_styles)
        c_cross.extend(locked_list[root_idx].extra_crossing_pairs)

        placed_scaffolds: Set[int] = {root_idx}
        placed_rot: Dict[int, float] = {root_idx: root_rad}
        placed_bridges: List[BridgeSpec] = []
        frozen_linker_ids: Set[str] = set()
        remaining_edges = list(reversed(edges)) if reverse_edges else list(edges)

        # Precompute scaffold ownership for multi-atom linker discovery
        local_atom_owner: Dict[str, int] = {}
        for idx_l, lk_l in enumerate(locked_list):
            for aid_l in lk_l.coords:
                if aid_l in lk_l.match.core_atom_ids or aid_l in lk_l.internal_atom_ids:
                    local_atom_owner[aid_l] = idx_l

        def _try_place_multi_atom_linker() -> bool:
            """Find shortest multi-atom linker path from placed scaffold to unplaced scaffold and place both."""
            from collections import deque
            best_path: Optional[List[str]] = None
            best_end: Optional[Tuple[int, str, int, str]] = None
            for src_i in sorted(placed_scaffolds):
                src_lk = locked_list[src_i]
                src_anchors = sorted(src_lk.match.core_atom_ids | (src_lk.internal_atom_ids - src_lk.match.core_atom_ids))
                q_bfs: deque = deque()
                prev_map: Dict[str, Optional[str]] = {}
                for sa in src_anchors:
                    for nb in local_adj.get(sa, []):
                        if nb in local_atom_owner:
                            continue
                        if nb not in prev_map:
                            prev_map[nb] = sa
                            q_bfs.append((nb, sa, 1))
                while q_bfs:
                    cur, _, depth = q_bfs.popleft()
                    if best_path is not None and depth >= len(best_path):
                        continue
                    for nb in local_adj.get(cur, []):
                        if nb in local_atom_owner:
                            dst_i = local_atom_owner[nb]
                            if dst_i not in placed_scaffolds and depth >= 2:
                                path_nodes = [nb, cur]
                                back = prev_map[cur]
                                while back is not None:
                                    path_nodes.append(back)
                                    back = prev_map.get(back)
                                path_nodes.reverse()
                                if best_path is None or len(path_nodes) < len(best_path):
                                    best_path = path_nodes
                                    best_end = (src_i, path_nodes[0], dst_i, nb)
                        elif nb not in prev_map:
                            prev_map[nb] = cur
                            q_bfs.append((nb, sa, depth + 1))

            if best_path is None or best_end is None:
                return False

            fixed_i, fixed_c, moving_i, moving_c = best_end
            linker_spine = best_path[1:-1]  # length >= 2
            l_first, l_last = linker_spine[0], linker_spine[-1]
            # Collect full linker component L_atoms (spine + carbonyl/substituent branches off spine, stopping at scaffolds)
            l_atoms: Set[str] = set(linker_spine)
            q_la = list(linker_spine)
            while q_la:
                ca = q_la.pop()
                for nb in local_adj.get(ca, []):
                    if nb not in local_atom_owner and nb not in l_atoms:
                        l_atoms.add(nb)
                        q_la.append(nb)

            fixed_lk = locked_list[fixed_i]
            moving_lk = locked_list[moving_i]
            fixed_site = next((s for s in fixed_lk.exocyclic_sites if s.core_atom_id == fixed_c and s.sub_atom_id == l_first), None)
            moving_site = next((s for s in moving_lk.exocyclic_sites if s.core_atom_id == moving_c and s.sub_atom_id == l_last), None)
            fixed_c_world = c_coords[fixed_c]
            fixed_rot_rad = placed_rot[fixed_i]
            fixed_exts = ring_ext_angles(fixed_lk, fixed_c, fixed_rot_rad)
            fixed_cx = sum(c_coords[a][0] for a in fixed_lk.match.core_atom_ids if a in c_coords) / max(1, len(fixed_lk.match.core_atom_ids))

            if fixed_site is not None:
                _, (f_lobes, fixed_is_ax), fixed_opp_local = _site_lobes_and_opp(fixed_lk, fixed_site)
                f_ang_cands = _wing_angle_cands(f_lobes, fixed_is_ax, fixed_site.is_up is None)
                f_lobe_vecs_loc = tuple((math.cos(math.radians(a)), math.sin(math.radians(a))) for a in f_lobes)
            else:
                v0 = (c_coords[l_first][0] - fixed_c_world[0], c_coords[l_first][1] - fixed_c_world[1]) if l_first in c_coords else (1.0, 0.0)
                a0 = math.degrees(math.atan2(v0[1], v0[0])) - math.degrees(fixed_rot_rad)
                f_ang_cands = ((a0, 0),)
                f_lobe_vecs_loc = ((math.cos(math.radians(a0)), math.sin(math.radians(a0))),)
                fixed_opp_local = None

            if moving_site is not None:
                _, (m_lobes, moving_is_ax), moving_opp_local = _site_lobes_and_opp(moving_lk, moving_site)
                m_ang_cands = _wing_angle_cands(m_lobes, moving_is_ax, moving_site.is_up is None)
                m_lobe_vecs_loc = tuple((math.cos(math.radians(a)), math.sin(math.radians(a))) for a in m_lobes)
            else:
                m_ang_cands = ((180.0, 0), (0.0, 0))
                m_lobe_vecs_loc = ((-1.0, 0.0), (1.0, 0.0))
                moving_opp_local = None

            sp_atoms_pre = {
                aid_sp
                for b_sp in ir.bonds
                if float(b_sp.order or 1.0) >= 2.5
                for aid_sp in (b_sp.a, b_sp.b)
            }
            is_head_to_head_alkyne = (
                l_first in sp_atoms_pre
                and l_last in sp_atoms_pre
                and fixed_c == fixed_lk.match.atom_map.get("C1")
                and moving_c == moving_lk.match.atom_map.get("C1")
                and (moving_lk.meta or {}).get("view") == "x_flip"
            )
            mov_pref = intent.orientations.get(moving_lk.match.match_id, {})
            is_carb_mov = moving_lk.match.plugin_name in ("pyranose", "furanose")
            if "rotate_deg" in mov_pref:
                rot_cands = [float(mov_pref["rotate_deg"])]
            elif mov_pref.get("auto_rotate") is False:
                rot_cands = [0.0]
            elif is_carb_mov and not is_head_to_head_alkyne:
                rot_cands = [0.0, -15.0, +15.0, -25.0, +25.0]
            else:
                rot_cands = [0.0, 180.0] if horizontal_only else [0.0, 180.0, -90.0, +90.0]

            existing_atoms = {k: v for k, v in c_coords.items() if k not in l_atoms}
            existing_boxes = [rc for _, _, rc in collect_label_rects(existing_atoms, ir, local_adj, superatoms, label_size=label_size)]
            placed_bonds = [(u, v) for u, v in local_bond_pairs if u in existing_atoms and v in existing_atoms]

            def _score_linker_pose(
                linker_pts: Dict[str, Tuple[float, float]],
                linker_styles_cand: Dict[Tuple[str, str], Dict[str, Any]],
                mov_pts: Dict[str, Tuple[float, float]],
                f_w_ang: float,
                m_w_ang: float,
                rot_deg_c: float,
                f_lidx: int,
                m_lidx: int,
            ) -> Optional[float]:
                if fixed_exts and is_collinear_with_ring(f_w_ang, fixed_exts, min_sep_deg=14.0):
                    return None
                mov_exts = ring_ext_angles(moving_lk, moving_c, math.radians(rot_deg_c))
                if mov_exts and is_collinear_with_ring(m_w_ang, mov_exts, min_sep_deg=14.0):
                    return None
                new_pts = {**linker_pts, **mov_pts}
                new_bonds = [(u, v) for u, v in local_bond_pairs if (u in new_pts and v in new_pts) and not (u in existing_atoms and v in existing_atoms)]
                new_bonds.extend([(fixed_c, l_first), (moving_c, l_last)])
                all_tmp = {**existing_atoms, **new_pts}
                crossings = 0
                for u1, v1 in new_bonds:
                    p1, p2 = all_tmp[u1], all_tmp[v1]
                    for u2, v2 in placed_bonds:
                        if u1 in (u2, v2) or v1 in (u2, v2):
                            continue
                        if _seg_intersect(p1, p2, existing_atoms[u2], existing_atoms[v2]):
                            crossings += 1
                    for u2, v2 in new_bonds:
                        if u1 in (u2, v2) or v1 in (u2, v2) or (u1, v1) >= (u2, v2):
                            continue
                        if _seg_intersect(p1, p2, all_tmp[u2], all_tmp[v2]):
                            crossings += 1
                min_clr_bl = min(
                    (_dist_pt(p, ep) for k, p in new_pts.items() for ek, ep in existing_atoms.items() if ek not in local_adj.get(k, [])),
                    default=2.0 * bond_len,
                ) / bond_len
                if min_clr_bl < 0.48:
                    return None
                mov_bxs = [rc for _, _, rc in collect_label_rects(new_pts, ir, local_adj, superatoms, label_size=label_size)]
                min_box_clr = min((_rects_clearance(b1, b2) for b1 in mov_bxs for b2 in existing_boxes), default=20.0)
                rot_pen = 0.0 if (is_head_to_head_alkyne and abs(rot_deg_c - 180.0) < 1.0) else (25.0 if abs(rot_deg_c) > 1.0 else 0.0)
                f_loc_a = math.degrees(f_w_ang - fixed_rot_rad)
                m_loc_a = math.degrees(m_w_ang - math.radians(rot_deg_c))
                f_l_dev = min(abs((f_loc_a - fa + 180.0) % 360.0 - 180.0) for fa in f_lobes) if fixed_site is not None else 0.0
                m_l_dev = min(abs((m_loc_a - ma + 180.0) % 360.0 - 180.0) for ma in m_lobes) if moving_site is not None else 0.0
                ang_dev_pen = 0.04 * (f_l_dev * f_l_dev + m_l_dev * m_l_dev)
                e_s = 500.0 * crossings + 0.1 * (f_lidx + m_lidx) + rot_pen + ang_dev_pen
                if min_clr_bl < 0.72:
                    e_s += 5.0 * ((0.72 - min_clr_bl) / 0.18) ** 2 + (120.0 if min_clr_bl < 0.54 else 0.0)
                if min_box_clr < 3.5:
                    e_s += 3.0 * ((3.5 - min_box_clr) / 2.0) ** 2 + (150.0 if min_box_clr < 0.0 else 0.0)
                # Penalize rotating 3D chairs if an x_flip or rot=0 natural pose fits cleanly
                # Also reward natural step alignment without awkward C1<->linker foldback
                mov_cx = sum(mov_pts[a][0] for a in moving_lk.match.core_atom_ids if a in mov_pts) / max(1, len(moving_lk.match.core_atom_ids))
                if mov_cx < fixed_cx - 0.5 * bond_len:
                    e_s += 0.5
                return e_s

            sp_atoms_linker = {
                aid_sp
                for b_sp in ir.bonds
                if float(b_sp.order or 1.0) >= 2.5
                for aid_sp in (b_sp.a, b_sp.b)
            }
            l_first_sp = l_first in sp_atoms_linker
            l_last_sp = l_last in sp_atoms_linker

            best_res = None
            if len(linker_spine) == 2:
                mid_turns = (0.0,) if l_first_sp else (-60.0, +60.0, -45.0, +45.0, -75.0, +75.0, -120.0, +120.0, -90.0, +90.0)
                for f_ang_loc, f_lidx in f_ang_cands:
                    f_w_ang = math.radians(f_ang_loc) + fixed_rot_rad
                    ux_f, uy_f = math.cos(f_w_ang), math.sin(f_w_ang)
                    p_l1 = (fixed_c_world[0] + ux_f * bond_len, fixed_c_world[1] + uy_f * bond_len)
                    for mid_turn in mid_turns:
                        mid_ang = f_w_ang + math.radians(mid_turn)
                        ux_d, uy_d = math.cos(mid_ang), math.sin(mid_ang)
                        p_l2 = (p_l1[0] + ux_d * bond_len, p_l1[1] + uy_d * bond_len)
                        for rot_deg_c in rot_cands:
                            rot_r = math.radians(rot_deg_c)
                            pts_r = {k: _rot_xy(xy, rot_r) for k, xy in moving_lk.coords.items() if k not in l_atoms}
                            m_cands_eff = list(m_ang_cands)
                            if l_last_sp:
                                exact_m_loc = math.degrees(mid_ang + math.pi - rot_r)
                                if any(abs((exact_m_loc - a_m + 180.0) % 360.0 - 180.0) <= 45.0 for a_m, _ in m_ang_cands):
                                    m_cands_eff.insert(0, (exact_m_loc, 0))
                            for m_ang_loc, m_lidx in m_cands_eff:
                                m_w_ang = math.radians(m_ang_loc) + rot_r
                                ux_m, uy_m = math.cos(m_w_ang), math.sin(m_w_ang)
                                # Bond angle at l2: entering along (-ux_d, -uy_d), leaving along (-ux_m, -uy_m)
                                c_a = max(-1.0, min(1.0, ux_d * ux_m + uy_d * uy_m))
                                bend_deg = math.degrees(math.acos(c_a))
                                if l_last_sp:
                                    if bend_deg < 179.5:
                                        continue
                                elif not (70.0 <= bend_deg <= 155.0):
                                    continue
                                mov_c_w = (p_l2[0] - ux_m * bond_len, p_l2[1] - uy_m * bond_len)
                                sx, sy = mov_c_w[0] - pts_r[moving_c][0], mov_c_w[1] - pts_r[moving_c][1]
                                cand_mov = {k: (x + sx, y + sy) for k, (x, y) in pts_r.items()}
                                l_pts = {l_first: p_l1, l_last: p_l2}
                                sc = _score_linker_pose(l_pts, {}, cand_mov, f_w_ang, m_w_ang, rot_deg_c, f_lidx, m_lidx)
                                if sc is not None and (best_res is None or sc < best_res[0]):
                                    best_res = (sc, l_pts, {}, cand_mov, rot_r)
            else:
                l_sub_ids = set(l_atoms) | {fixed_c}
                ext_coords, ext_styles = layout_subgraph_coordgen(ir, l_sub_ids, bond_len=bond_len)
                p_fc_ext = ext_coords[fixed_c]
                v_ext_0 = (ext_coords[l_first][0] - p_fc_ext[0], ext_coords[l_first][1] - p_fc_ext[1])
                ang_ext_0 = math.atan2(v_ext_0[1], v_ext_0[0])
                l_prev = linker_spine[-2]
                for f_ang_loc, f_lidx in f_ang_cands:
                    f_w_ang = math.radians(f_ang_loc) + fixed_rot_rad
                    ux_f, uy_f = math.cos(f_w_ang), math.sin(f_w_ang)
                    dth = f_w_ang - ang_ext_0
                    for mirror_flag in (False, True):
                        al_pts: Dict[str, Tuple[float, float]] = {}
                        for ak, (ax, ay) in ext_coords.items():
                            if ak == fixed_c:
                                continue
                            rx, ry = _rot_xy((ax - p_fc_ext[0], ay - p_fc_ext[1]), dth)
                            if mirror_flag:
                                dp = rx * ux_f + ry * uy_f
                                rx, ry = 2.0 * dp * ux_f - rx, 2.0 * dp * uy_f - ry
                            al_pts[ak] = (fixed_c_world[0] + rx, fixed_c_world[1] + ry)
                        al_styles = {
                            bk: {
                                **bv,
                                "display": (
                                    "WedgedHashBegin" if (mirror_flag and bv["display"] == "WedgeBegin")
                                    else "WedgeBegin" if (mirror_flag and bv["display"] == "WedgedHashBegin")
                                    else bv["display"]
                                ),
                            }
                            for bk, bv in ext_styles.items()
                            if fixed_c not in bk
                        }
                        p_last = al_pts[l_last]
                        p_prev = al_pts[l_prev]
                        v_in = (p_prev[0] - p_last[0], p_prev[1] - p_last[1])
                        n_in = math.hypot(*v_in) or 1.0
                        ux_in, uy_in = v_in[0] / n_in, v_in[1] / n_in
                        for rot_deg_c in rot_cands:
                            rot_r = math.radians(rot_deg_c)
                            pts_r = {k: _rot_xy(xy, rot_r) for k, xy in moving_lk.coords.items() if k not in l_atoms}
                            m_cands_eff = list(m_ang_cands)
                            if l_last_sp:
                                exact_m_loc = math.degrees(math.atan2(uy_in, ux_in) - rot_r)
                                if any(abs((exact_m_loc - a_m + 180.0) % 360.0 - 180.0) <= 45.0 for a_m, _ in m_ang_cands):
                                    m_cands_eff.insert(0, (exact_m_loc, 0))
                            for m_ang_loc, m_lidx in m_cands_eff:
                                m_w_ang = math.radians(m_ang_loc) + rot_r
                                ux_m, uy_m = math.cos(m_w_ang), math.sin(m_w_ang)
                                # Bond angle at l_last: (ux_in, uy_in) vs (-ux_m, -uy_m)
                                c_a = max(-1.0, min(1.0, -(ux_in * ux_m + uy_in * uy_m)))
                                bend_deg = math.degrees(math.acos(c_a))
                                if l_last_sp:
                                    if bend_deg < 179.5:
                                        continue
                                elif not (65.0 <= bend_deg <= 165.0):
                                    continue
                                mov_c_w = (p_last[0] - ux_m * bond_len, p_last[1] - uy_m * bond_len)
                                sx, sy = mov_c_w[0] - pts_r[moving_c][0], mov_c_w[1] - pts_r[moving_c][1]
                                cand_mov = {k: (x + sx, y + sy) for k, (x, y) in pts_r.items()}
                                sc = _score_linker_pose(al_pts, al_styles, cand_mov, f_w_ang, m_w_ang, rot_deg_c, f_lidx, m_lidx)
                                if sc is not None and (best_res is None or sc < best_res[0]):
                                    best_res = (sc, al_pts, al_styles, cand_mov, rot_r)

            if best_res is None:
                return False
            _, win_lpts, win_lstyles, win_mpts, win_rotr = best_res
            c_coords.update(win_lpts)
            c_bstyles.update(win_lstyles)
            c_coords.update(win_mpts)
            c_bstyles.update(moving_lk.bond_styles)
            c_cross.extend(moving_lk.extra_crossing_pairs)
            c_zov.update(moving_lk.z_overrides)
            placed_scaffolds.add(moving_i)
            placed_rot[moving_i] = win_rotr
            frozen_linker_ids.update(l_atoms)
            return True

        while remaining_edges or len(placed_scaffolds) < len(locked_list):
            progressed = False
            for edge in list(remaining_edges):
                acc_i, acc_c, bridge_id, don_i, don_c = edge
                acc_placed = acc_i in placed_scaffolds
                don_placed = don_i in placed_scaffolds
                if not (acc_placed ^ don_placed) or bridge_id is None:
                    continue

                if acc_placed:
                    fixed_i, fixed_c, moving_i, moving_c = acc_i, acc_c, don_i, don_c
                    moving_is_donor = True
                else:
                    fixed_i, fixed_c, moving_i, moving_c = don_i, don_c, acc_i, acc_c
                    moving_is_donor = False

                fixed_lk = locked_list[fixed_i]
                moving_lk = locked_list[moving_i]
                fixed_site = next((s for s in fixed_lk.exocyclic_sites if s.core_atom_id == fixed_c and s.sub_atom_id == bridge_id), None)
                moving_site = next((s for s in moving_lk.exocyclic_sites if s.core_atom_id == moving_c and s.sub_atom_id == bridge_id), None)
                if fixed_site is None or moving_site is None:
                    continue

                fixed_c_world = c_coords[fixed_c]
                fixed_rot_rad = placed_rot[fixed_i]
                _, (f_lobes, fixed_is_ax), fixed_opp_local = _site_lobes_and_opp(fixed_lk, fixed_site)
                _, (m_lobes, moving_is_ax), moving_opp_local = _site_lobes_and_opp(moving_lk, moving_site)
                f_ang_cands = _wing_angle_cands(f_lobes, fixed_is_ax, fixed_site.is_up is None, relief_mode=relief_mode)
                m_ang_cands = _wing_angle_cands(m_lobes, moving_is_ax, moving_site.is_up is None, relief_mode=relief_mode)
                f_lobe_vecs_loc = tuple((math.cos(math.radians(a)), math.sin(math.radians(a))) for a in f_lobes)
                m_lobe_vecs_loc = tuple((math.cos(math.radians(a)), math.sin(math.radians(a))) for a in m_lobes)
                fixed_exts = ring_ext_angles(fixed_lk, fixed_c, fixed_rot_rad)
                # Also guard sp3 C5-C6-O6 linearity when fixed_c / moving_c is an exocyclic C6 carbon!
                fixed_c6_back_deg: Optional[float] = None
                if fixed_lk.match.plugin_name == "pyranose" and fixed_c == fixed_lk.match.atom_map.get("C6"):
                    c5_f = fixed_lk.match.atom_map.get("C5")
                    if c5_f in c_coords:
                        fixed_c6_back_deg = math.degrees(
                            math.atan2(c_coords[c5_f][1] - fixed_c_world[1], c_coords[c5_f][0] - fixed_c_world[0])
                        )
                moving_c6_back_loc_deg: Optional[float] = None
                if moving_lk.match.plugin_name == "pyranose" and moving_c == moving_lk.match.atom_map.get("C6"):
                    c5_m = moving_lk.match.atom_map.get("C5")
                    if c5_m in moving_lk.coords and moving_c in moving_lk.coords:
                        moving_c6_back_loc_deg = math.degrees(
                            math.atan2(
                                moving_lk.coords[c5_m][1] - moving_lk.coords[moving_c][1],
                                moving_lk.coords[c5_m][0] - moving_lk.coords[moving_c][0],
                            )
                        )

                mov_pref = intent.orientations.get(moving_lk.match.match_id, {})
                is_carb_mov = moving_lk.match.plugin_name in ("pyranose", "furanose")
                if "rotate_deg" in mov_pref:
                    rot_candidates = [float(mov_pref["rotate_deg"])]
                elif rot_override_by_idx and moving_i in rot_override_by_idx:
                    rot_candidates = [float(rot_override_by_idx[moving_i])]
                elif mov_pref.get("auto_rotate") is False:
                    rot_candidates = [0.0]
                elif is_carb_mov:
                    if relief_mode:
                        rot_candidates = [0.0, -25.0, +25.0]
                    else:
                        # Strictly keep carbohydrate chairs/Haworth rings upright (0.0 deg) in normal assembly;
                        # resolve bulky protecting-group clashes via discrete C6 flip / bridge spacing first.
                        rot_candidates = [0.0]
                elif relief_mode:
                    rot_candidates = [-30.0, 30.0, -55.0, 55.0, -90.0, 90.0, 150.0, -150.0, 0.0, 180.0]
                elif horizontal_only:
                    rot_candidates = [0.0, 180.0]
                else:
                    rot_candidates = [0.0, 180.0, -90.0, +90.0, -45.0, +45.0, -135.0, +135.0]

                known_edge_cross = {
                    tuple(sorted((tuple(sorted(p1)), tuple(sorted(p2)))))
                    for p1, p2 in (list(c_cross) + list(moving_lk.extra_crossing_pairs))
                }
                fixed_cx = sum(c_coords[a][0] for a in fixed_lk.match.core_atom_ids if a in c_coords) / max(1, len(fixed_lk.match.core_atom_ids))
                bridge_el = ir.atom_by_id(bridge_id).element

                # Allow movable non-bridge C6-OR on fixed acceptor to flip left<->right cleanly during bridge placement.
                # For classic 1->4 / 1->3 disaccharides where the donor approaches from the left of a 4C1 acceptor,
                # gently prefer flipping the right ring's C6-OR outward (up-right over O5) to clear the inter-ring cleft.
                fixed_c6_states: List[Tuple[Optional[str], Optional[Tuple[float, float]], float]] = [(None, None, 0.0)]
                f_meta = fixed_lk.meta or {}
                if not f_meta.get("c6_rotamer_opt"):
                    f_conf, f_view = _effective_conf_view(fixed_lk)
                    is_f_1c4 = f_conf in ("1C4", "2C5")
                    is_f_xf = f_view == "x_flip"
                    f_is_right_acc_c4 = (
                        moving_is_donor
                        and fixed_lk.match.plugin_name == "pyranose"
                        and not is_f_1c4
                        and not is_f_xf
                        and fixed_c in (fixed_lk.match.atom_map.get("C4"), fixed_lk.match.atom_map.get("C3"))
                    )
                    for c6_id, c6_sub in f_meta.get("c6_rotamer_atoms", []):
                        if c6_sub != bridge_id and c6_id in c_coords and c6_sub in c_coords:
                            r_ang = ((+30.0 if is_f_xf else -30.0) if not is_f_1c4 else (-120.0 if is_f_xf else +120.0)) + math.degrees(fixed_rot_rad)
                            p_c6 = c_coords[c6_id]
                            r_xy = (p_c6[0] + math.cos(math.radians(r_ang)) * bond_len, p_c6[1] + math.sin(math.radians(r_ang)) * bond_len)
                            c6_out_cost = -0.35 if f_is_right_acc_c4 else 0.10
                            fixed_c6_states.append((c6_sub, r_xy, c6_out_cost))

                # Allow movable non-bridge leaf C6-OR on moving scaffold to flip left<->right cleanly during disaccharide bridge placement
                moving_c6_states: List[Tuple[Optional[str], Optional[Tuple[float, float]], float]] = [(None, None, 0.0)]
                m_meta = moving_lk.meta or {}
                if len(edges) == 1 and not m_meta.get("c6_rotamer_opt"):
                    m_conf, m_view = _effective_conf_view(moving_lk)
                    is_m_1c4 = m_conf in ("1C4", "2C5")
                    is_m_xf = m_view == "x_flip"
                    m_is_right_acc_c4 = (
                        (not moving_is_donor)
                        and moving_lk.match.plugin_name == "pyranose"
                        and not is_m_1c4
                        and not is_m_xf
                        and moving_c in (moving_lk.match.atom_map.get("C4"), moving_lk.match.atom_map.get("C3"))
                    )
                    for mc6_id, mc6_sub in m_meta.get("c6_rotamer_atoms", []):
                        if (
                            mc6_sub != bridge_id
                            and mc6_id in moving_lk.coords
                            and mc6_sub in moving_lk.coords
                            and len(local_adj.get(mc6_sub, [])) == 1
                        ):
                            mr_ang = (+30.0 if is_m_xf else -30.0) if not is_m_1c4 else (-120.0 if is_m_xf else +120.0)
                            mp_c6 = moving_lk.coords[mc6_id]
                            mr_xy = (
                                mp_c6[0] + math.cos(math.radians(mr_ang)) * bond_len,
                                mp_c6[1] + math.sin(math.radians(mr_ang)) * bond_len,
                            )
                            mc6_out_cost = -0.35 if m_is_right_acc_c4 else 0.10
                            moving_c6_states.append((mc6_sub, mr_xy, mc6_out_cost))

                is_multi_edge = len(edges) >= 2
                if relief_mode:
                    fixed_lens = (1.00, 1.05, 1.15, 1.32, 1.48) if is_multi_edge else (1.00, 1.05, 1.15, 1.30, 1.40)
                    moving_lens = (1.00, 1.05, 1.15, 1.32, 1.48) if is_multi_edge else (1.00, 1.05, 1.15, 1.30, 1.40)
                    both_ax = fixed_is_ax and moving_is_ax
                    max_v = 158.0 if both_ax else 168.0
                    lobe_margin = 0.05
                else:
                    if is_multi_edge:
                        fixed_lens = (1.00, 1.15, 0.85, 1.28, 1.40)
                        moving_lens = (0.85, 1.00, 1.15, 0.75, 1.28, 1.40) if moving_is_donor else (1.00, 1.15, 0.85, 1.28, 1.40)
                    else:
                        fixed_lens = (1.00, 1.05, 1.15, 1.28)
                        moving_lens = (1.00, 1.05, 1.15, 1.28)
                    both_ax = fixed_is_ax and moving_is_ax
                    max_v = 152.0 if both_ax else 168.0
                    lobe_margin = 0.25

                # Precompute rotated moving points & label boxes once per (rotation, moving C6 rotamer state)
                rot_cache: Dict[Tuple[float, int], Tuple[float, Dict[str, Tuple[float, float]], List[Tuple[str, str, Tuple[float, float, float, float]]], List[Tuple[str, str]], float, Tuple[float, ...], Tuple[float, float], float]] = {}
                for rot_deg in rot_candidates:
                    rot_rad_c = math.radians(rot_deg)
                    mex_r = ring_ext_angles(moving_lk, moving_c, rot_rad_c)
                    for mc6_idx, (mc6_sub_ov, mc6_xy_ov, _) in enumerate(moving_c6_states):
                        pts_r = {
                            k: _rot_xy(mc6_xy_ov if (mc6_sub_ov and k == mc6_sub_ov and mc6_xy_ov is not None) else xy, rot_rad_c)
                            for k, xy in moving_lk.coords.items()
                            if k != bridge_id
                        }
                        bxf_r = collect_label_rects(pts_r, ir, local_adj, superatoms, label_size=label_size)
                        bxs_r = [rc for _, _, rc in bxf_r]
                        min_self_r = 20.0
                        for bi in range(len(bxs_r)):
                            for bj in range(bi + 1, len(bxs_r)):
                                min_self_r = min(min_self_r, _rects_clearance(bxs_r[bi], bxs_r[bj]))
                        cb_r = [(u, v) for u, v in local_bond_pairs if u in pts_r and v in pts_r]
                        mov_cx_r = sum(pts_r[a][0] for a in moving_lk.match.core_atom_ids if a in pts_r) / max(1, len(moving_lk.match.core_atom_ids))
                        rot_cache[(rot_deg, mc6_idx)] = (rot_rad_c, pts_r, bxf_r, cb_r, min_self_r, mex_r, (pts_r[moving_c][0], pts_r[moving_c][1]), mov_cx_r)

                is_fur_left_edge = (
                    (moving_lk.match.plugin_name == "furanose" and (moving_lk.meta or {}).get("view") == "left_anomer")
                    or (fixed_lk.match.plugin_name == "furanose" and (fixed_lk.meta or {}).get("view") == "left_anomer")
                )
                mov_is_left_fur = (
                    moving_lk.match.plugin_name == "furanose"
                    and (moving_lk.meta or {}).get("view") == "left_anomer"
                )
                expect_mov_right = (not moving_is_donor) or mov_is_left_fur
                fur_def_pen = 1.0 if (fixed_lk.match.plugin_name == "furanose" and fixed_lk.meta.get("view") == "default" and len(edges) == 1) else 0.0
                inv_bl = 1.0 / bond_len
                d2_054 = (0.54 * bond_len) ** 2

                def _score_pose(
                    existing_atoms: Dict[str, Tuple[float, float]],
                    existing_pts_vals: List[Tuple[float, float]],
                    existing_boxes_full: List[Tuple[str, str, Tuple[float, float, float, float]]],
                    existing_boxes: List[Tuple[float, float, float, float]],
                    placed_bonds: List[Tuple[str, str]],
                    placed_bonds_xy: List[Tuple[str, str, Tuple[float, float], Tuple[float, float]]],
                    f_w_ang: float,
                    f_len: float,
                    f_lidx: int,
                    m_w_ang: float,
                    m_len: float,
                    m_lidx: int,
                    rot_deg: float,
                    c6_pen: float,
                    prune_e: float = 1e12,
                    pre_bridge: Optional[Tuple[Tuple[float, float], float, Optional[Tuple[float, float, float, float]], float]] = None,
                    mc6_idx: int = 0,
                ) -> Optional[Tuple[float, Tuple[float, float], Dict[str, Tuple[float, float]], Tuple[float, float]]]:
                    rot_rad, pts_r, bxf_r, cand_bonds, min_self_box_clr, moving_exts, mov_c_rot, mov_cx_r = rot_cache[(rot_deg, mc6_idx)]
                    if pre_bridge is None:
                        if is_collinear_with_ring(f_w_ang, fixed_exts, min_sep_deg=16.0):
                            return None
                        if is_collinear_with_ring(m_w_ang, moving_exts, min_sep_deg=16.0):
                            return None
                        if fixed_c6_back_deg is not None:
                            c6_bend_f = abs((math.degrees(f_w_ang) - fixed_c6_back_deg + 180.0) % 360.0 - 180.0)
                            if c6_bend_f > 162.0 or c6_bend_f < 65.0:
                                return None
                        if moving_c6_back_loc_deg is not None:
                            c6_bend_m = abs((math.degrees(m_w_ang - rot_rad) - moving_c6_back_loc_deg + 180.0) % 360.0 - 180.0)
                            if c6_bend_m > 162.0 or c6_bend_m < 65.0:
                                return None

                    f_loc_ang = f_w_ang - fixed_rot_rad
                    v_f_loc = (math.cos(f_loc_ang), math.sin(f_loc_ang))
                    dot_fs = max(v_f_loc[0] * lv[0] + v_f_loc[1] * lv[1] for lv in f_lobe_vecs_loc)
                    if pre_bridge is None:
                        if fixed_opp_local is not None:
                            dot_fo = max(v_f_loc[0] * ov[0] + v_f_loc[1] * ov[1] for ov in fixed_opp_local)
                            if dot_fs <= dot_fo + lobe_margin:
                                return None
                        elif dot_fs < lobe_margin:
                            return None

                    m_loc_ang = m_w_ang - rot_rad
                    v_m_loc = (math.cos(m_loc_ang), math.sin(m_loc_ang))
                    dot_ms = max(v_m_loc[0] * lv[0] + v_m_loc[1] * lv[1] for lv in m_lobe_vecs_loc)
                    if pre_bridge is None:
                        if moving_opp_local is not None:
                            dot_mo = max(v_m_loc[0] * ov[0] + v_m_loc[1] * ov[1] for ov in moving_opp_local)
                            if dot_ms <= dot_mo + lobe_margin:
                                return None
                        elif dot_ms < lobe_margin:
                            return None

                    ux_f, uy_f = math.cos(f_w_ang), math.sin(f_w_ang)
                    ux_m, uy_m = math.cos(m_w_ang), math.sin(m_w_ang)
                    cos_v = max(-1.0, min(1.0, (-ux_f) * (-ux_m) + (-uy_f) * (-uy_m)))
                    v_deg = math.degrees(math.acos(cos_v))
                    if not (55.0 <= v_deg <= max_v):
                        return None

                    # Cheap base energy terms first — prune immediately if already >= prune_e
                    f_dev = math.degrees(math.acos(max(-1.0, min(1.0, dot_fs))))
                    m_dev = math.degrees(math.acos(max(-1.0, min(1.0, dot_ms))))
                    e_prior = 0.10 * (f_lidx + m_lidx) + c6_pen
                    e_prior += (1.8 * (f_dev / 15.0) ** 2 if fixed_is_ax else 0.40 * (f_dev / 20.0) ** 2)
                    e_prior += (1.8 * (m_dev / 15.0) ** 2 if moving_is_ax else 0.40 * (m_dev / 20.0) ** 2)

                    f_sep = min((abs((math.degrees(f_w_ang) - ex + 180.0) % 360.0 - 180.0) for ex in fixed_exts), default=90.0)
                    m_sep = min((abs((math.degrees(m_w_ang) - ex + 180.0) % 360.0 - 180.0) for ex in moving_exts), default=90.0)
                    e_corner = 0.0
                    for sep in (f_sep, m_sep):
                        if sep < 22.0:
                            e_corner += 2.5 * ((22.0 - sep) / 8.0) ** 2

                    # Prioritize uniform glycosidic C-O bond lengths in [1.00, 1.05] BL on disaccharides;
                    # allow gentler flexibility on crowded 3+ sugar branched oligosaccharides so adjacent
                    # donors never force crossings.
                    f_out_band = max(0.0, 1.00 - f_len) + max(0.0, f_len - 1.05)
                    m_out_band = max(0.0, 1.00 - m_len) + max(0.0, m_len - 1.05)
                    if is_multi_edge:
                        e_ether = (
                            1.0 * ((f_len - 1.0) ** 2 + (m_len - 1.0) ** 2)
                            + 0.9 * (f_len - m_len) ** 2
                        )
                    elif relief_mode:
                        # In steric-relief mode, gently prefer uniform ~1.00-1.15 BL bonds without
                        # ever forcing a 25-deg chair/pentagon tilt just to save 0.2 BL of bridge length.
                        e_ether = (
                            2.0 * ((f_len - 1.0) ** 2 + (m_len - 1.0) ** 2)
                            + 4.0 * (f_len - m_len) ** 2
                        )
                    else:
                        e_ether = (
                            0.6 * ((f_len - 1.0) ** 2 + (m_len - 1.0) ** 2)
                            + 8.0 * (f_len - m_len) ** 2
                            + 140.0 * (f_out_band ** 2 + m_out_band ** 2)
                            + 22.0 * (f_out_band + m_out_band)
                        )
                    if min(f_len, m_len) < 0.70 or max(f_len, m_len) > 1.50:
                        e_ether += 100.0
                    if v_deg < 58.0:
                        e_ether += 100.0
                    if both_ax and v_deg > 145.0:
                        e_ether += 2.5 * ((v_deg - 145.0) / 8.0) ** 2 + (100.0 if v_deg > 152.0 else 0.0)
                    elif (not both_ax) and v_deg > 158.0:
                        e_ether += 1.5 * ((v_deg - 158.0) / 8.0) ** 2 + (100.0 if v_deg > 166.0 else 0.0)

                    e_seed_glyc = 0.0
                    if pose_seed is not None:
                        _seed_dih = getattr(pose_seed, "glycosidic_dihedral_deg", None)
                        if _seed_dih is not None:
                            _don_ang_d = math.degrees(m_w_ang) if moving_is_donor else math.degrees(f_w_ang)
                            _d_ang_s = abs((_don_ang_d - float(_seed_dih) + 180.0) % 360.0 - 180.0)
                            e_seed_glyc += 0.08 * (_d_ang_s / 15.0) ** 2
                        _seed_wing = getattr(pose_seed, "glycosidic_wing_deg", None)
                        if _seed_wing is not None:
                            e_seed_glyc += 0.02 * ((v_deg - float(_seed_wing)) / 10.0) ** 2

                    e_base = e_prior + e_corner + e_ether + e_seed_glyc + (40.0 if abs(rot_deg) > 1.0 else 0.0) + fur_def_pen
                    if min_self_box_clr < 3.5:
                        e_base += 2.5 * ((3.5 - min_self_box_clr) / 2.0) ** 2 + (50.0 if min_self_box_clr < 1.5 else 0.0) + (200.0 if min_self_box_clr < 0.0 else 0.0)
                    if e_base >= prune_e:
                        return None

                    if pre_bridge is not None:
                        cand_bridge_xy, br_clr_bl, br_box, br_box_clr = pre_bridge
                    else:
                        cand_bridge_xy = (
                            fixed_c_world[0] + ux_f * f_len * bond_len,
                            fixed_c_world[1] + uy_f * f_len * bond_len,
                        )
                        br_clr_bl = min(
                            (_dist_pt(cand_bridge_xy, ep) for eid, ep in existing_atoms.items() if eid != fixed_c),
                            default=bond_len * 2.0,
                        ) * inv_bl
                        if br_clr_bl < 0.48:
                            return None
                        for u2, v2, ep1, ep2 in placed_bonds_xy:
                            if fixed_c in (u2, v2):
                                continue
                            ck_br = tuple(sorted((tuple(sorted((fixed_c, bridge_id))), tuple(sorted((u2, v2))))))
                            if ck_br not in known_edge_cross and _seg_intersect(fixed_c_world, cand_bridge_xy, ep1, ep2):
                                return None
                        br_box = (
                            _estimate_label_rect(bridge_el, cand_bridge_xy[0], cand_bridge_xy[1] + 0.35 * label_size, "Center", label_size * 0.9)
                            if bridge_el != "C"
                            else None
                        )
                        br_box_clr = min((_rects_clearance(br_box, eb) for eb in existing_boxes), default=20.0) if br_box else 20.0

                    mov_c_world = (
                        cand_bridge_xy[0] - ux_m * m_len * bond_len,
                        cand_bridge_xy[1] - uy_m * m_len * bond_len,
                    )
                    sx, sy = (mov_c_world[0] - mov_c_rot[0], mov_c_world[1] - mov_c_rot[1])

                    mov_cx = mov_cx_r + sx
                    e_flow_dir = 0.0
                    if (not expect_mov_right) and mov_cx > fixed_cx - 1.0 * bond_len:
                        e_flow_dir = 3.0 if is_fur_left_edge else 1.5
                    elif expect_mov_right and mov_cx < fixed_cx + 1.0 * bond_len:
                        e_flow_dir = 3.0 if is_fur_left_edge else 1.5
                    e_cur = e_base + e_flow_dir
                    if e_cur >= prune_e:
                        return None

                    cand_pts = {k: (px + sx, py + sy) for k, (px, py) in pts_r.items()}

                    # Fast squared-distance atom clearance check with early prune
                    min_d2 = (br_clr_bl * bond_len) ** 2
                    bx_br, by_br = cand_bridge_xy
                    for k, (px, py) in cand_pts.items():
                        if k != moving_c:
                            d2 = (px - bx_br) ** 2 + (py - by_br) ** 2
                            if d2 < min_d2:
                                min_d2 = d2
                        for ex, ey in existing_pts_vals:
                            d2 = (px - ex) ** 2 + (py - ey) ** 2
                            if d2 < min_d2:
                                min_d2 = d2
                        if min_d2 < d2_054 and e_cur + 120.0 >= prune_e:
                            return None
                    min_atom_bl = math.sqrt(min_d2) * inv_bl
                    e_atom = 0.0
                    if min_atom_bl < 0.70:
                        e_atom = (
                            3.5 * ((0.70 - min_atom_bl) / 0.18) ** 2
                            + (35.0 if min_atom_bl < 0.62 else 0.0)
                            + (120.0 if min_atom_bl < 0.54 else 0.0)
                        )
                    if e_cur + e_atom >= prune_e:
                        return None

                    cand_crossings = 0
                    for u1, v1 in cand_bonds:
                        p1, p2 = cand_pts[u1], cand_pts[v1]
                        for u2, v2, ep1, ep2 in placed_bonds_xy:
                            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                                continue
                            if _seg_intersect(p1, p2, ep1, ep2):
                                cand_crossings += 1
                                if e_cur + e_atom + 500.0 * cand_crossings >= prune_e:
                                    return None
                        if moving_c not in (u1, v1):
                            ck_mv = tuple(sorted((tuple(sorted((u1, v1))), tuple(sorted((fixed_c, bridge_id))))))
                            if ck_mv not in known_edge_cross and _seg_intersect(p1, p2, fixed_c_world, cand_bridge_xy):
                                cand_crossings += 1
                                if e_cur + e_atom + 500.0 * cand_crossings >= prune_e:
                                    return None
                            ck_mc_self = tuple(sorted((tuple(sorted((u1, v1))), tuple(sorted((moving_c, bridge_id))))))
                            if ck_mc_self not in known_edge_cross and _seg_intersect(p1, p2, mov_c_world, cand_bridge_xy):
                                cand_crossings += 1
                                if e_cur + e_atom + 500.0 * cand_crossings >= prune_e:
                                    return None
                    for u2, v2, ep1, ep2 in placed_bonds_xy:
                        if fixed_c not in (u2, v2):
                            ck_mc = tuple(sorted((tuple(sorted((moving_c, bridge_id))), tuple(sorted((u2, v2))))))
                            if ck_mc not in known_edge_cross and _seg_intersect(mov_c_world, cand_bridge_xy, ep1, ep2):
                                cand_crossings += 1
                                if e_cur + e_atom + 500.0 * cand_crossings >= prune_e:
                                    return None

                    if e_cur + e_atom + 500.0 * cand_crossings >= prune_e:
                        return None

                    # Fast AABB-guarded non-incident atom-to-bridge-segment clearance (prevents grazing O4/O3 glyphs)
                    pad_seg = 0.44 * bond_len
                    fx0 = min(fixed_c_world[0], bx_br) - pad_seg
                    fx1 = max(fixed_c_world[0], bx_br) + pad_seg
                    fy0 = min(fixed_c_world[1], by_br) - pad_seg
                    fy1 = max(fixed_c_world[1], by_br) + pad_seg
                    mx0 = min(mov_c_world[0], bx_br) - pad_seg
                    mx1 = max(mov_c_world[0], bx_br) + pad_seg
                    my0 = min(mov_c_world[1], by_br) - pad_seg
                    my1 = max(mov_c_world[1], by_br) + pad_seg
                    min_seg_bl = 2.0
                    for ek, (ex, ey) in existing_atoms.items():
                        if ek == fixed_c:
                            continue
                        if fx0 <= ex <= fx1 and fy0 <= ey <= fy1:
                            ds_f = _pt_seg_dist((ex, ey), fixed_c_world, cand_bridge_xy) * inv_bl
                            if ds_f < min_seg_bl:
                                min_seg_bl = ds_f
                        if mx0 <= ex <= mx1 and my0 <= ey <= my1:
                            ds_m = _pt_seg_dist((ex, ey), mov_c_world, cand_bridge_xy) * inv_bl
                            if ds_m < min_seg_bl:
                                min_seg_bl = ds_m
                    for k, (px, py) in cand_pts.items():
                        if k != moving_c and mx0 <= px <= mx1 and my0 <= py <= my1:
                            ds_m2 = _pt_seg_dist((px, py), mov_c_world, cand_bridge_xy) * inv_bl
                            if ds_m2 < min_seg_bl:
                                min_seg_bl = ds_m2
                        if fx0 <= px <= fx1 and fy0 <= py <= fy1:
                            ds_f2 = _pt_seg_dist((px, py), fixed_c_world, cand_bridge_xy) * inv_bl
                            if ds_f2 < min_seg_bl:
                                min_seg_bl = ds_f2
                    if min_seg_bl < 0.44:
                        e_atom += (
                            4.0 * ((0.44 - min_seg_bl) / 0.14) ** 2
                            + (80.0 if min_seg_bl < 0.34 else 0.0)
                            + (160.0 if min_seg_bl < 0.26 else 0.0)
                        )
                    if e_cur + e_atom + 500.0 * cand_crossings >= prune_e:
                        return None

                    cand_boxes_full = [(oid, otxt, (r0 + sx, r1 + sy, r2 + sx, r3 + sy)) for oid, otxt, (r0, r1, r2, r3) in bxf_r]
                    min_box_clr = br_box_clr
                    for _, _, b1 in cand_boxes_full:
                        for b2 in existing_boxes:
                            c_cl = _rects_clearance(b1, b2)
                            if c_cl < min_box_clr:
                                min_box_clr = c_cl
                        if br_box is not None:
                            c_cl = _rects_clearance(b1, br_box)
                            if c_cl < min_box_clr:
                                min_box_clr = c_cl
                    e_box = 0.0
                    if min_box_clr < 3.5:
                        e_box = 2.5 * ((3.5 - min_box_clr) / 2.0) ** 2 + (50.0 if min_box_clr < 1.5 else 0.0) + (200.0 if min_box_clr < 0.0 else 0.0)
                    e_partial = e_cur + e_atom + 500.0 * cand_crossings + e_box
                    if e_partial >= prune_e:
                        return None

                    all_cand_pts = {**existing_atoms, **cand_pts, bridge_id: cand_bridge_xy}
                    all_cand_bonds = placed_bonds + cand_bonds + [(fixed_c, bridge_id), (moving_c, bridge_id)]
                    label_graph_hits = 0
                    for oid, otxt, obx in cand_boxes_full:
                        if oid in superatoms and len(otxt) >= 2 and _label_hits_graph(obx, oid, all_cand_pts, all_cand_bonds, pad=2.5):
                            label_graph_hits += 1
                            if e_partial + 140.0 * label_graph_hits >= prune_e:
                                return None
                    for oid, otxt, obx in existing_boxes_full:
                        if oid in superatoms and len(otxt) >= 2 and _label_hits_graph(obx, oid, all_cand_pts, all_cand_bonds, pad=2.5):
                            label_graph_hits += 1
                            if e_partial + 140.0 * label_graph_hits >= prune_e:
                                return None

                    total_e = e_partial + 140.0 * label_graph_hits
                    return total_e, cand_bridge_xy, cand_pts, (sx, sy)

                best_e = 1e12
                best_tuple = None
                for c6_sub_ov, c6_xy_ov, c6_pen in fixed_c6_states:
                    existing_atoms = {k: v for k, v in c_coords.items() if k != bridge_id}
                    if c6_sub_ov and c6_xy_ov is not None:
                        existing_atoms[c6_sub_ov] = c6_xy_ov
                    existing_pts_vals = list(existing_atoms.values())
                    existing_boxes_full = collect_label_rects(existing_atoms, ir, local_adj, superatoms, label_size=label_size)
                    existing_boxes = [rc for _, _, rc in existing_boxes_full]
                    placed_bonds = [(u, v) for u, v in local_bond_pairs if u in existing_atoms and v in existing_atoms]
                    placed_bonds_xy = [(u, v, existing_atoms[u], existing_atoms[v]) for u, v in placed_bonds]

                    # Pre-filter valid (f_ang_loc, f_lidx, f_len) bridge candidates once per c6 state
                    valid_f_cands = []
                    for f_ang_loc, f_lidx in f_ang_cands:
                        f_w_ang = math.radians(f_ang_loc) + fixed_rot_rad
                        if is_collinear_with_ring(f_w_ang, fixed_exts, min_sep_deg=16.0):
                            continue
                        if fixed_c6_back_deg is not None:
                            c6_bend_f = abs((math.degrees(f_w_ang) - fixed_c6_back_deg + 180.0) % 360.0 - 180.0)
                            if c6_bend_f > 162.0 or c6_bend_f < 65.0:
                                continue
                        f_loc_ang = f_w_ang - fixed_rot_rad
                        v_f_loc = (math.cos(f_loc_ang), math.sin(f_loc_ang))
                        dot_fs_chk = max(v_f_loc[0] * lv[0] + v_f_loc[1] * lv[1] for lv in f_lobe_vecs_loc)
                        if fixed_opp_local is not None:
                            dot_fo_chk = max(v_f_loc[0] * ov[0] + v_f_loc[1] * ov[1] for ov in fixed_opp_local)
                            if dot_fs_chk <= dot_fo_chk + lobe_margin:
                                continue
                        elif dot_fs_chk < lobe_margin:
                            continue
                        ux_f_chk, uy_f_chk = math.cos(f_w_ang), math.sin(f_w_ang)
                        valid_flens = []
                        for f_len in fixed_lens:
                            c_bxy = (
                                fixed_c_world[0] + ux_f_chk * f_len * bond_len,
                                fixed_c_world[1] + uy_f_chk * f_len * bond_len,
                            )
                            b_clr = min(
                                (_dist_pt(c_bxy, ep) for eid, ep in existing_atoms.items() if eid != fixed_c),
                                default=bond_len * 2.0,
                            ) * inv_bl
                            if b_clr < 0.48:
                                continue
                            b_cross = False
                            for u2, v2, ep1, ep2 in placed_bonds_xy:
                                if fixed_c in (u2, v2):
                                    continue
                                ck_br = tuple(sorted((tuple(sorted((fixed_c, bridge_id))), tuple(sorted((u2, v2))))))
                                if ck_br not in known_edge_cross and _seg_intersect(fixed_c_world, c_bxy, ep1, ep2):
                                    b_cross = True
                                    break
                            if b_cross:
                                continue
                            b_bx = (
                                _estimate_label_rect(bridge_el, c_bxy[0], c_bxy[1] + 0.35 * label_size, "Center", label_size * 0.9)
                                if bridge_el != "C"
                                else None
                            )
                            b_bx_clr = min((_rects_clearance(b_bx, eb) for eb in existing_boxes), default=20.0) if b_bx else 20.0
                            valid_flens.append((f_len, (c_bxy, b_clr, b_bx, b_bx_clr)))
                        if valid_flens:
                            valid_f_cands.append((f_w_ang, f_lidx, ux_f_chk, uy_f_chk, valid_flens))

                    # Pre-filter valid (rot_deg, m_w_ang, m_lidx, ux_m, uy_m) once
                    valid_m_cands = []
                    for rot_deg in rot_candidates:
                        rot_rad = math.radians(rot_deg)
                        moving_exts_chk = rot_cache[(rot_deg, 0)][5]
                        for m_ang_loc, m_lidx in m_ang_cands:
                            m_w_ang = math.radians(m_ang_loc) + rot_rad
                            if is_collinear_with_ring(m_w_ang, moving_exts_chk, min_sep_deg=16.0):
                                continue
                            if moving_c6_back_loc_deg is not None:
                                c6_bend_m = abs((m_ang_loc - moving_c6_back_loc_deg + 180.0) % 360.0 - 180.0)
                                if c6_bend_m > 162.0 or c6_bend_m < 65.0:
                                    continue
                            m_loc_ang = m_w_ang - rot_rad
                            v_m_loc = (math.cos(m_loc_ang), math.sin(m_loc_ang))
                            dot_ms_chk = max(v_m_loc[0] * lv[0] + v_m_loc[1] * lv[1] for lv in m_lobe_vecs_loc)
                            if moving_opp_local is not None:
                                dot_mo_chk = max(v_m_loc[0] * ov[0] + v_m_loc[1] * ov[1] for ov in moving_opp_local)
                                if dot_ms_chk <= dot_mo_chk + lobe_margin:
                                    continue
                            elif dot_ms_chk < lobe_margin:
                                continue
                            valid_m_cands.append((rot_deg, rot_rad, m_w_ang, m_lidx, math.cos(m_w_ang), math.sin(m_w_ang)))

                    for f_w_ang, f_lidx, ux_f_chk, uy_f_chk, valid_flens in valid_f_cands:
                        for rot_deg, rot_rad, m_w_ang, m_lidx, ux_m_chk, uy_m_chk in valid_m_cands:
                            cos_v_chk = max(-1.0, min(1.0, (-ux_f_chk) * (-ux_m_chk) + (-uy_f_chk) * (-uy_m_chk)))
                            v_deg_chk = math.degrees(math.acos(cos_v_chk))
                            if not (55.0 <= v_deg_chk <= max_v):
                                continue
                            for mc6_idx, (_, _, mc6_pen) in enumerate(moving_c6_states):
                                eff_c6_pen = c6_pen + mc6_pen
                                for f_len, pre_br in valid_flens:
                                    for m_len in moving_lens:
                                        scored = _score_pose(
                                            existing_atoms, existing_pts_vals, existing_boxes_full, existing_boxes,
                                            placed_bonds, placed_bonds_xy,
                                            f_w_ang, f_len, f_lidx, m_w_ang, m_len, m_lidx, rot_deg, eff_c6_pen,
                                            prune_e=best_e, pre_bridge=pre_br, mc6_idx=mc6_idx,
                                        )
                                        if scored is not None and scored[0] < best_e:
                                            best_e = scored[0]
                                            best_tuple = (
                                                scored[1], scored[2], rot_rad, c6_sub_ov, c6_xy_ov,
                                                existing_atoms, existing_pts_vals, existing_boxes_full, existing_boxes,
                                                placed_bonds, placed_bonds_xy,
                                                f_w_ang, f_len, f_lidx, m_w_ang, m_len, m_lidx, rot_deg, eff_c6_pen, mc6_idx,
                                            )

                if best_tuple is None:
                    return (
                        False,
                        EnergyReport(total=1e9, terms={}, hotspots=[{"energy": 1e9, "code": "no_pose"}]),
                        c_coords,
                        c_bstyles,
                        c_cross,
                        c_zov,
                        local_h_map,
                        {},
                        None,
                        False,
                    )
                (
                    best_bridge_xy, best_cand_pts, rot_rad, c6_sub_ov, c6_xy_ov,
                    ex_at, ex_pv, ex_bxf, ex_bx, pl_bd, pl_bd_xy,
                    bf_ang, bf_len, bf_li, bm_ang, bm_len, bm_li, b_rdeg, b_c6p, b_mc6_idx,
                ) = best_tuple

                # Fine continuous coordinate polish on winning bridge pose (keep uniform [1.00, 1.05] BL on clean disaccharides!)
                _in_uniform_band = (not is_multi_edge) and (1.00 <= bf_len <= 1.05) and (1.00 <= bm_len <= 1.05) and best_e < 25.0
                _l_min_pol, _l_max_pol = (1.00, 1.05) if _in_uniform_band else ((0.70, 1.50) if is_multi_edge else (0.78, 1.40))
                _l_deltas_pol = (0.0, +0.025, +0.05) if _in_uniform_band else (0.0, -0.04, +0.04, +0.08)
                for df_a in (0.0, -3.0, +3.0, -6.0, +6.0):
                    for dm_a in (0.0, -3.0, +3.0, -6.0, +6.0):
                        for df_l in _l_deltas_pol:
                            f_l_try = bf_len + df_l
                            if f_l_try < _l_min_pol or f_l_try > _l_max_pol:
                                continue
                            for dm_l in _l_deltas_pol:
                                m_l_try = bm_len + dm_l
                                if m_l_try < _l_min_pol or m_l_try > _l_max_pol:
                                    continue
                                if df_a == 0.0 and dm_a == 0.0 and df_l == 0.0 and dm_l == 0.0:
                                    continue
                                sc = _score_pose(
                                    ex_at, ex_pv, ex_bxf, ex_bx, pl_bd, pl_bd_xy,
                                    bf_ang + math.radians(df_a), f_l_try, bf_li,
                                    bm_ang + math.radians(dm_a), m_l_try, bm_li,
                                    b_rdeg, b_c6p, prune_e=best_e - 1e-4, mc6_idx=b_mc6_idx,
                                )
                                if sc is not None and sc[0] < best_e - 1e-4:
                                    best_e = sc[0]
                                    best_bridge_xy = sc[1]
                                    best_cand_pts = sc[2]

                if c6_sub_ov and c6_xy_ov is not None:
                    c_coords[c6_sub_ov] = c6_xy_ov
                c_coords[bridge_id] = best_bridge_xy
                c_coords.update(best_cand_pts)
                c_bstyles.update(moving_lk.bond_styles)
                c_cross.extend(moving_lk.extra_crossing_pairs)
                c_zov.update(moving_lk.z_overrides)

                placed_scaffolds.add(moving_i)
                placed_rot[moving_i] = rot_rad
                placed_bridges.append(
                    BridgeSpec(
                        bridge_id=bridge_id,
                        a_id=fixed_c,
                        b_id=moving_c,
                        a_is_axial=fixed_is_ax,
                        b_is_axial=moving_is_ax,
                        a_is_donor=(not moving_is_donor),
                        a_scaffold_idx=fixed_i,
                        b_scaffold_idx=moving_i,
                    )
                )
                remaining_edges.remove(edge)
                progressed = True
                break

            if not progressed:
                if len(placed_scaffolds) < len(locked_list) and _try_place_multi_atom_linker():
                    continue
                for i, lk in enumerate(locked_list):
                    if i not in placed_scaffolds:
                        cur_max_x = max(p[0] for p in c_coords.values()) if c_coords else 0.0
                        min_x = min(p[0] for p in lk.coords.values())
                        for k, xy in lk.coords.items():
                            c_coords[k] = (xy[0] + cur_max_x - min_x + 2.5 * bond_len, xy[1])
                        c_bstyles.update(lk.bond_styles)
                        c_cross.extend(lk.extra_crossing_pairs)
                        c_zov.update(lk.z_overrides)
                        placed_scaffolds.add(i)
                        placed_rot[i] = 0.0
                break

        # Stitch any external atoms / superatom leaves (e.g. C1-CH2-UDP) not yet placed by locked_list
        unplaced_ext = {aid for aid in kept_ids if aid not in c_coords}
        ext_frozen: Set[str] = set()
        if unplaced_ext:
            ext_frozen = _stitch_external_subgraphs(
                ir=ir,
                locked=locked_list,
                unplaced=unplaced_ext,
                kept_ids=kept_ids,
                superatoms=superatoms,
                coords=c_coords,
                bond_styles=c_bstyles,
                bond_len=bond_len,
                label_size=label_size,
            )

        # Global 5-term peripheral & C6 rotamer relaxation across entire assembled oligosaccharide
        all_priors: List[ExoPrior] = []
        all_core_ids: Set[str] = set()
        frozen_tail_ids: Set[str] = set()
        sc_meta: List[Dict[str, Any]] = []
        ring_cx_by_idx: Dict[int, float] = {
            idx_c: sum(c_coords[a][0] for a in lk_c.match.core_atom_ids if a in c_coords) / max(1, len(lk_c.match.core_atom_ids))
            for idx_c, lk_c in enumerate(locked_list)
        }
        left_bridged_acc_indices: Set[int] = set()
        for br_p in placed_bridges:
            for acc_idx_b, acc_c_b, other_idx_b in (
                (br_p.a_scaffold_idx, br_p.a_id, br_p.b_scaffold_idx),
                (br_p.b_scaffold_idx, br_p.b_id, br_p.a_scaffold_idx),
            ):
                if 0 <= acc_idx_b < len(locked_list) and 0 <= other_idx_b < len(locked_list):
                    lk_acc = locked_list[acc_idx_b]
                    if (
                        lk_acc.match.plugin_name == "pyranose"
                        and acc_c_b in (lk_acc.match.atom_map.get("C4"), lk_acc.match.atom_map.get("C3"))
                        and ring_cx_by_idx.get(other_idx_b, 0.0) < ring_cx_by_idx.get(acc_idx_b, 0.0) - 0.5 * bond_len
                    ):
                        left_bridged_acc_indices.add(acc_idx_b)

        for s_idx, lk in enumerate(locked_list):
            all_core_ids |= set(lk.match.core_atom_ids)
            frozen_tail_ids |= set((lk.meta or {}).get("protected_tail_ids", ()))
            if lk.match.plugin_name in ("pyranose", "furanose") and "C6" in lk.match.atom_map:
                frozen_tail_ids.add(lk.match.atom_map["C6"])
            if lk.match.plugin_name == "furanose" and "C5" in lk.match.atom_map:
                frozen_tail_ids.add(lk.match.atom_map["C5"])
            s_rot = placed_rot.get(s_idx, 0.0)
            s_priors = build_priors_for_locked(lk, ir, s_rot, set(lk.match.core_atom_ids))
            _postprocess_chair_priors(s_priors, lk, s_rot, ir)
            if s_idx in left_bridged_acc_indices and not (lk.meta or {}).get("c6_rotamer_opt"):
                s_conf, s_view = _effective_conf_view(lk)
                if s_conf not in ("1C4", "2C5") and s_view != "x_flip":
                    s_rot_deg = math.degrees(s_rot)
                    out_degs = (-30.0 + s_rot_deg, 180.0 + s_rot_deg, 0.0 + s_rot_deg)
                    for pr_c6 in s_priors:
                        if pr_c6.is_c6_rotamer:
                            pr_c6.c6_rotamer_degs = out_degs
                            pr_c6.lobe_vecs = tuple(
                                (math.cos(math.radians(a_d)), math.sin(math.radians(a_d)))
                                for a_d in out_degs
                            )
            all_priors.extend(s_priors)
            sc_meta.append({
                "idx": s_idx,
                "cx": sum(c_coords[a][0] for a in lk.match.core_atom_ids if a in c_coords) / max(1, len(lk.match.core_atom_ids)),
                "cy": sum(c_coords[a][1] for a in lk.match.core_atom_ids if a in c_coords) / max(1, len(lk.match.core_atom_ids)),
                "rot_deg": math.degrees(s_rot),
                "view": (lk.meta or {}).get("view", "default"),
            })

        known_cross = {tuple(sorted((tuple(sorted(p1)), tuple(sorted(p2))))) for p1, p2 in c_cross}
        frozen_ids = all_core_ids | bridge_ids | frozen_tail_ids | frozen_linker_ids | unplaced_ext | ext_frozen | set(local_h_map.keys())
        raw_rep = evaluate_layout_energy(
            coords=c_coords,
            ir=ir,
            adj=local_adj,
            bond_pairs=local_bond_pairs,
            superatoms=superatoms,
            exo_priors=all_priors,
            bridges=placed_bridges,
            known_crossings=known_cross,
            bond_len=bond_len,
            label_size=label_size,
            scaffold_meta=sc_meta,
        )
        has_unfixable_frozen = any(
            (
                h.get("kind") == "unmarked_crossing"
                and all(a in frozen_ids for b_p in h.get("bonds", ()) for a in b_p)
            )
            or (
                h.get("kind") == "atom_crowding"
                and float(h.get("energy", 0.0)) >= 100.0
                and all(a in frozen_ids for a in h.get("atoms", ()))
            )
            for h in raw_rep.hotspots
        )
        deferred_relax = None
        if has_unfixable_frozen and len(locked_list) >= 3:
            rep = raw_rep
            deferred_relax = (
                local_adj,
                local_bond_pairs,
                all_priors,
                placed_bridges,
                known_cross,
                frozen_ids,
                sc_meta,
            )
        else:
            rep = relax_peripheral_energy(
                coords=c_coords,
                ir=ir,
                adj=local_adj,
                bond_pairs=local_bond_pairs,
                superatoms=superatoms,
                exo_priors=all_priors,
                bridges=placed_bridges,
                known_crossings=known_cross,
                frozen_ids=frozen_ids,
                bond_len=bond_len,
                label_size=label_size,
                scaffold_meta=sc_meta,
                terminal_carbons=_resolve_terminal_carbons_mode(intent, {}),
            )

        oxo_meta_out: Dict[str, Tuple[str, str, float]] = {}
        for s_idx, lk in enumerate(locked_list):
            if (lk.meta or {}).get("oxocarbenium_conformer") and "O5" in lk.match.atom_map:
                oxo_meta_out[lk.match.atom_map["O5"]] = (
                    str(lk.meta["oxocarbenium_conformer"]),
                    str(lk.meta.get("view", "default")),
                    math.degrees(placed_rot.get(s_idx, 0.0)),
                )

        hard_fail = any(float(h.get("energy", 0.0)) >= 45.0 for h in rep.hotspots)
        all_carb_upright = all(
            abs(math.degrees(placed_rot.get(s_idx, 0.0))) <= 1.0
            for s_idx, lk in enumerate(locked_list)
            if lk.match.plugin_name in ("pyranose", "furanose")
        )
        return (not hard_fail), rep, c_coords, c_bstyles, c_cross, c_zov, local_h_map, oxo_meta_out, deferred_relax, all_carb_upright

    root_pref = intent.orientations.get(base_locked[root_idx].match.match_id, {})
    is_carb_root = base_locked[root_idx].match.plugin_name in ("pyranose", "furanose")
    if "rotate_deg" in root_pref:
        root_rot_list = [float(root_pref["rotate_deg"])]
    elif root_pref.get("auto_rotate") is False:
        root_rot_list = [0.0]
    elif is_carb_root:
        # Never tilt carbohydrate root rings in normal assembly; relief_plans handles extreme steric fallback.
        root_rot_list = [0.0]
    elif horizontal_only:
        root_rot_list = [0.0, 180.0]
    else:
        root_rot_list = [0.0, 180.0, +90.0, -90.0, -45.0, +45.0]

    best_overall = None
    best_key = None
    for vcfg in view_configs:
        locked_for_cfg = []
        for idx, (plug, m) in enumerate(scaffold_hits):
            opts = dict(intent.orientations.get(m.match_id, {}))
            if idx in vcfg:
                opts["view"] = vcfg[idx]
            locked_for_cfg.append(_layout_scaffold_with_h(plug, m, opts))
        for rr in root_rot_list:
            cand = _solve_from_root(locked_for_cfg, rr)
            # Bonus -0.8 when a furanose C1 acceptor (e.g. Sucrose) adopts textbook horizontal left_anomer;
            # keep a mild +0.4 convention tie-breaker favoring donor-left over donor-right left_anomer when both are clean.
            has_acc_left = any(idx_v in acc_left_fur_indices and v == "left_anomer" for idx_v, v in vcfg.items())
            has_don_left = any(idx_v not in acc_left_fur_indices and v == "left_anomer" for idx_v, v in vcfg.items())
            fur_bonus = (0.8 if has_acc_left else 0.0) - (0.4 if has_don_left else 0.0)
            cand_key = (1 if cand[0] else 0, 1, 1 if (cand[0] and cand[9]) else 0, -(cand[1].total - fur_bonus))
            if best_key is None or cand_key > best_key:
                best_key = cand_key
                best_overall = cand
            # Stop searching rotations once an ultra-low-energy clean solution is found on default root rot=0
            if cand[0] and cand[1].total < 1.2 and abs(rr) < 1e-3:
                break

    assert best_overall is not None
    if not best_overall[0]:
        # Relief pass keeps carbohydrate scaffolds strictly upright (no auto x_flip, |rot_deg| <= 25 deg)
        # while expanding upright left_anomer on furanose donors, edge ordering, and gentle fan-out tilts on branched acceptors.
        relief_vcfgs: List[Dict[int, str]] = list(view_configs)
        for _, _, _, don_i, _ in edges:
            don_m = scaffold_hits[don_i][1]
            if (
                don_m.plugin_name == "furanose"
                and "view" not in intent.orientations.get(don_m.match_id, {})
            ):
                # Prefer upright flat-pentagon left_anomer (keeps regular pentagon & O4 on top!) before
                # falling back to bicyclic [3.3.0] envelope_330 only if no flat-pentagon relief succeeds.
                is_flat_don = (base_locked[don_i].meta or {}).get("projection") == "flat_pentagon"
                vw_order = ("left_anomer", "envelope_330") if is_flat_don else ("envelope_330", "left_anomer")
                for vw_cand in vw_order:
                    if (
                        vw_cand == "left_anomer"
                        and not is_flat_don
                        and (don_m.params.get("acetals") or any(
                            "C2" in don_m.atom_map and "C3" in don_m.atom_map
                            and set(adj.get(don_m.atom_map["C2"], [])) - set(don_m.core_atom_ids)
                            and set(adj.get(don_m.atom_map["C3"], [])) - set(don_m.core_atom_ids)
                            for _ in (0,)
                        ))
                    ):
                        continue
                    for base_vc in list(view_configs):
                        nvc = {**base_vc, don_i: vw_cand}
                        if nvc not in relief_vcfgs:
                            relief_vcfgs.append(nvc)

        branched_donors = [
            don_i
            for acc_i, _, _, don_i, _ in edges
            if len(acc_sites_per_scaffold[acc_i]) >= 2
            and "rotate_deg" not in intent.orientations.get(scaffold_hits[don_i][1].match_id, {})
        ]
        # Tuple of (rot_override_by_idx, reverse_edges, use_relief_mode)
        relief_plans: List[Tuple[Optional[Dict[int, float]], bool, bool]] = []
        if len(branched_donors) >= 2:
            d0, d1 = branched_donors[0], branched_donors[1]
            relief_plans.extend([
                ({d0: +25.0, d1: -25.0}, False, False),
                ({d0: -25.0, d1: +25.0}, False, False),
                ({d0: +25.0, d1: -25.0}, True, False),
                ({d0: -25.0, d1: +25.0}, True, False),
                ({d0: +20.0, d1: -20.0}, False, False),
                ({d0: -20.0, d1: +20.0}, False, False),
            ])
        # First try strictly upright steric relief (all carbohydrate rings locked at 0.0 deg, relaxing bridge length/angles)
        # before permitting any +-25 deg carbohydrate tilt.
        upright_carb_ov: Optional[Dict[int, float]] = {
            idx_c: 0.0
            for idx_c, (_, m_c) in enumerate(scaffold_hits)
            if m_c.plugin_name in ("pyranose", "furanose")
            and "rotate_deg" not in intent.orientations.get(m_c.match_id, {})
        } or None
        if upright_carb_ov:
            relief_plans.insert(0, (upright_carb_ov, False, True))
        relief_plans.append((None, False, True))
        if len(edges) >= 2:
            relief_plans.append((None, True, True))
        if len(branched_donors) >= 2:
            d0, d1 = branched_donors[0], branched_donors[1]
            relief_plans.extend([
                ({d0: +25.0, d1: -25.0}, False, True),
                ({d0: -25.0, d1: +25.0}, False, True),
                ({d0: +25.0, d1: -25.0}, True, True),
                ({d0: -25.0, d1: +25.0}, True, True),
            ])

        relief_root_rots = (
            list(root_rot_list)
            if ("rotate_deg" in root_pref or root_pref.get("auto_rotate") is False or not is_carb_root)
            else [0.0, +25.0, -25.0]
        )
        # Evaluate strictly upright root_rot=0.0 across ALL relief views (e.g. envelope_330) BEFORE rotating chairs +-25 deg!
        locked_by_vcfg = []
        for vcfg in relief_vcfgs:
            locked_for_cfg = []
            for idx, (plug, m) in enumerate(scaffold_hits):
                opts = dict(intent.orientations.get(m.match_id, {}))
                if idx in vcfg:
                    opts["view"] = vcfg[idx]
                locked_for_cfg.append(_layout_scaffold_with_h(plug, m, opts))
            vcfg_plans = (
                [(None, False, False)] + relief_plans
                if vcfg not in view_configs
                else relief_plans
            )
            locked_by_vcfg.append((vcfg, locked_for_cfg, vcfg_plans))

        best_clean_relief = False
        for rr in relief_root_rots:
            for vcfg, locked_for_cfg, vcfg_plans in locked_by_vcfg:
                is_env330_fallback = any(v == "envelope_330" for v in vcfg.values()) and (vcfg not in view_configs)
                for rot_ov, rev_e, use_rel in vcfg_plans:
                    cand = _solve_from_root(
                        locked_for_cfg,
                        rr,
                        relief_mode=use_rel,
                        rot_override_by_idx=rot_ov,
                        reverse_edges=rev_e,
                    )
                    has_acc_left_r = any(idx_v in acc_left_fur_indices and v == "left_anomer" for idx_v, v in vcfg.items())
                    has_don_left_r = any(idx_v not in acc_left_fur_indices and v == "left_anomer" for idx_v, v in vcfg.items())
                    fur_bonus = (0.8 if has_acc_left_r else 0.0) - (0.4 if has_don_left_r else 0.0)
                    # Keep saturated flat 2,3-O-isopropylidene furanosides in flat_pentagon (2,3-acetal
                    # folded cleanly downward below C3-C2) whenever a collision-free flat relief pose exists;
                    # only fall back to envelope_330 when no flat_pentagon pose succeeds.
                    cand_key = (
                        1 if cand[0] else 0,
                        0 if is_env330_fallback else 1,
                        1 if (cand[0] and cand[9]) else 0,
                        -(cand[1].total - fur_bonus),
                    )
                    if cand_key > best_key:
                        best_key = cand_key
                        best_overall = cand
                    n_rot_exp = (1 if abs(rr) > 1.0 else 0) + sum(1 for rv in (rot_ov or {}).values() if abs(rv) > 1.0)
                    if (not is_env330_fallback) and cand[0] and cand[9] and (not cand[1].hotspots) and (cand[1].total - 25.0 * n_rot_exp) < 10.0:
                        best_clean_relief = True
                        break
                if best_clean_relief:
                    break
            if best_clean_relief:
                break
            if abs(rr) < 1e-3 and best_key is not None and best_key[0] == 1 and best_key[1] == 1 and best_key[2] == 1:
                break

    chosen_ok, final_rep, c_coords, c_bstyles, c_cross, c_zov, win_h_map, win_oxo_meta, win_def_relax, _ = best_overall
    if win_def_relax is not None:
        w_adj, w_bp, w_priors, w_bridges, w_kc, w_frozen, w_sc_meta = win_def_relax
        final_rep = relax_peripheral_energy(
            coords=c_coords,
            ir=ir,
            adj=w_adj,
            bond_pairs=w_bp,
            superatoms=superatoms,
            exo_priors=w_priors,
            bridges=w_bridges,
            known_crossings=w_kc,
            frozen_ids=w_frozen,
            bond_len=bond_len,
            label_size=label_size,
            scaffold_meta=w_sc_meta,
            terminal_carbons=_resolve_terminal_carbons_mode(intent, {}),
        )
        chosen_ok = not any(float(h.get("energy", 0.0)) >= 45.0 for h in final_rep.hotspots)
    coords.update(c_coords)
    bond_styles.update(c_bstyles)
    crossing_pairs.extend(c_cross)
    z_overrides.update(c_zov)
    if extra_display_h is not None and win_h_map:
        extra_display_h.update(win_h_map)
    if locked_oxo_meta is not None and win_oxo_meta:
        locked_oxo_meta.update(win_oxo_meta)
    if scaffold_label_just_hints is not None:
        for lk_b in base_locked:
            lj_b = (lk_b.meta or {}).get("label_just_hints")
            if isinstance(lj_b, dict):
                scaffold_label_just_hints.update(lj_b)

    if not chosen_ok:
        diagnostics.append({
            "level": "warning",
            "code": "layout_crowded",
            "detail": f"Oligosaccharide energy high (E={final_rep.total:.1f}, hotspots={len(final_rep.hotspots)}).",
            "hotspots": final_rep.hotspots,
        })
        if horizontal_only:
            diagnostics.append({
                "level": "decision_needed",
                "code": "layout_decision_needed",
                "detail": (
                    "No collision-free horizontal chair arrangement exists under ring_orientation_policy='horizontal_only'. "
                    "Agent should ask the user how to resolve this steric clash."
                ),
                "options": ["x_flip", "use_ball", "switch_conformer", "allow_rotate"],
            })

    return final_rep

