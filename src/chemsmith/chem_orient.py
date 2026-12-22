"""Semantic chemical orientation, MCS pose-locking, and peripheral group abbreviation engine.

Eliminates manual angle math and random RDKit orientations so any human or AI Agent can simply ask for:
- `orient="double_top"` / `"double_right"` / `"upright"` / `"exo_up"` / `"carbonyl_up_right"` / `"carbonyl_right"` / `"feature_right"` / `"feature_left"`
- `align_pose_to="ref_mol"` (2D Kabsch rigid rotation + reflection lock against a reference molecule's MCS scaffold!)
- `abbreviate=True | ["Ph"]` (cleanly fold terminal unsubstituted phenyl rings into 'Ph' labels)
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from rdkit import Chem
from rdkit.Chem import rdFMCS

from .surgical import _build_rdkit_from_mol, _find_small_rings, _mol_adjacency, contract_group
from .workbench.canvas import Canvas
from .workbench.mol import Mol

__all__ = [
    "orient_mol_semantic",
    "align_mol_pose_to_reference",
    "abbreviate_peripheral_groups",
]


def _mol_center(mol: Mol) -> Tuple[float, float]:
    if not mol._nodes:
        return (0.0, 0.0)
    xs = [float(n["x"]) for n in mol._nodes.values()]
    ys = [float(n["y"]) for n in mol._nodes.values()]
    return (0.5 * (min(xs) + max(xs)), 0.5 * (min(ys) + max(ys)))


def _rotate_mol_ccw_screen(mol: Mol, delta_screen_deg: float) -> None:
    """Rotate `mol` so any vector's atan2(dy, dx) increases by `delta_screen_deg` (screen y-down convention).

    Verified against Mol.rotate: x' = x*cos(a) - y*sin(a), y' = x*sin(a) + y*cos(a) increases atan2(dy, dx) by +a!
    """
    if abs(float(delta_screen_deg)) < 1e-4:
        return
    mol.rotate(float(delta_screen_deg))


def _find_ring_atoms(mol: Mol) -> Set[str]:
    out: Set[str] = set()
    for r in _find_small_rings(mol, max_len=10):
        out.update(r)
    return out


def _find_double_bonds(mol: Mol, *, kind: str = "any") -> List[Dict[str, Any]]:
    """Find double bonds filtered by kind: 'cc' (C=C), 'co' (C=O), 'exo_cc', 'endo_cc', or 'any'."""
    ring_atoms = _find_ring_atoms(mol)
    out: List[Dict[str, Any]] = []
    for b in mol._bonds:
        if str(b.get("order", "1")) not in ("2", "2.0"):
            continue
        u, v = str(b["b"]), str(b["e"])
        nu, nv = mol._nodes.get(u), mol._nodes.get(v)
        if nu is None or nv is None:
            continue
        eu, ev = int(nu.get("element", 6) or 6), int(nv.get("element", 6) or 6)
        if kind == "co":
            if {eu, ev} == {6, 8}:
                out.append(b)
        elif kind == "cc":
            if eu == 6 and ev == 6:
                out.append(b)
        elif kind == "exo_cc":
            if eu == 6 and ev == 6 and ((u in ring_atoms) ^ (v in ring_atoms)):
                out.append(b)
        elif kind == "endo_cc":
            if eu == 6 and ev == 6 and (u in ring_atoms and v in ring_atoms):
                out.append(b)
        else:
            out.append(b)
    return out


def orient_mol_semantic(mol: Mol, orient: str) -> bool:
    """Orient `mol` in-place to a canonical publication-grade chemical pose (zero manual angle math)."""
    mode = str(orient or "").strip().lower().replace("-", "_").replace(" ", "_")
    if not mode or mode == "auto":
        return False

    adj = _mol_adjacency(mol)

    if mode in ("double_top", "alkene_top", "horizontal_top"):
        dbs = _find_double_bonds(mol, kind="endo_cc") or _find_double_bonds(mol, kind="cc") or _find_double_bonds(mol)
        if not dbs:
            return False
        db = dbs[0]
        nu, nv = mol._nodes[str(db["b"])], mol._nodes[str(db["e"])]
        ang = math.degrees(math.atan2(float(nv["y"]) - float(nu["y"]), float(nv["x"]) - float(nu["x"])))
        _rotate_mol_ccw_screen(mol, -ang)
        _, cy = _mol_center(mol)
        by = 0.5 * (float(mol._nodes[str(db["b"])]["y"]) + float(mol._nodes[str(db["e"])]["y"]))
        if by > cy:
            _rotate_mol_ccw_screen(mol, 180.0)
        mol._stamp_recipe = None
        return True

    if mode in ("double_right", "alkene_right", "square", "upright"):
        # Align primary C=C (or smallest ring edge) strictly vertical on the RIGHT side (e.g. cyclobutene, bicyclo[6.2.0])
        dbs = _find_double_bonds(mol, kind="endo_cc") or _find_double_bonds(mol, kind="cc")
        if dbs:
            db = dbs[0]
            nu, nv = mol._nodes[str(db["b"])], mol._nodes[str(db["e"])]
            ang = math.degrees(math.atan2(float(nv["y"]) - float(nu["y"]), float(nv["x"]) - float(nu["x"])))
            _rotate_mol_ccw_screen(mol, 90.0 - ang)
            cx, _ = _mol_center(mol)
            bx = 0.5 * (float(mol._nodes[str(db["b"])]["x"]) + float(mol._nodes[str(db["e"])]["x"]))
            if bx < cx - 0.5:
                mol.flip_h()
            # If there is a single exocyclic substituent on the ring, prefer placing it bottom-right cleanly
            ring_atoms = _find_ring_atoms(mol)
            exo_nodes = [nd for nid, nd in mol._nodes.items() if nid not in ring_atoms]
            if len(exo_nodes) == 1:
                _, cy = _mol_center(mol)
                if float(exo_nodes[0]["y"]) < cy:
                    mol.flip_v()
            mol._stamp_recipe = None
            return True
        # No double bond: align longest ring edge horizontally/vertically (upright square/hexagon)
        rings = _find_small_rings(mol, max_len=8)
        if rings:
            r0 = sorted(rings, key=len)[0]
            n0, n1 = mol._nodes[r0[0]], mol._nodes[r0[1]]
            ang = math.degrees(math.atan2(float(n1["y"]) - float(n0["y"]), float(n1["x"]) - float(n0["x"])))
            _rotate_mol_ccw_screen(mol, -ang)
            mol._stamp_recipe = None
            return True
        return False

    if mode in ("exo_up", "exocyclic_up", "double_up"):
        dbs = _find_double_bonds(mol, kind="exo_cc") or _find_double_bonds(mol, kind="cc") or _find_double_bonds(mol)
        if not dbs:
            return False
        db = dbs[0]
        u, v = str(db["b"]), str(db["e"])
        du, dv = len(adj.get(u, ())), len(adj.get(v, ()))
        c_in, c_out = (mol._nodes[u], mol._nodes[v]) if du >= dv else (mol._nodes[v], mol._nodes[u])
        ang = math.degrees(math.atan2(float(c_out["y"]) - float(c_in["y"]), float(c_out["x"]) - float(c_in["x"])))
        _rotate_mol_ccw_screen(mol, -90.0 - ang)
        mol._stamp_recipe = None
        return True

    if mode in ("carbonyl_up_right", "ketone_up_right"):
        dbs = _find_double_bonds(mol, kind="co")
        if not dbs:
            return False
        db = dbs[0]
        u, v = str(db["b"]), str(db["e"])
        c_nd, o_nd = (mol._nodes[v], mol._nodes[u]) if int(mol._nodes[u].get("element", 6) or 6) == 8 else (mol._nodes[u], mol._nodes[v])
        ang = math.degrees(math.atan2(float(o_nd["y"]) - float(c_nd["y"]), float(o_nd["x"]) - float(c_nd["x"])))
        # Screen y-down: -45 deg points upper-right!
        _rotate_mol_ccw_screen(mol, -45.0 - ang)
        mol._stamp_recipe = None
        return True

    if mode in ("carbonyl_right", "aldehyde_right", "cho_right"):
        dbs = _find_double_bonds(mol, kind="co")
        if not dbs:
            return False
        db = dbs[0]
        u, v = str(db["b"]), str(db["e"])
        o_id = u if int(mol._nodes[u].get("element", 6) or 6) == 8 else v
        c_id = v if o_id == u else u
        # Find parent atom attached to carbonyl C (excluding O)
        parent_id = next((nb for nb, _ in adj.get(c_id, ()) if nb != o_id), None)
        if parent_id is not None:
            cp, cc = mol._nodes[parent_id], mol._nodes[c_id]
            ang = math.degrees(math.atan2(float(cc["y"]) - float(cp["y"]), float(cc["x"]) - float(cp["x"])))
            _rotate_mol_ccw_screen(mol, 0.0 - ang)
            # Place carbonyl O cleanly upward-right (-60 deg)
            if float(mol._nodes[o_id]["y"]) > float(mol._nodes[c_id]["y"]):
                mol.flip_v()
        else:
            cc, co = mol._nodes[c_id], mol._nodes[o_id]
            ang = math.degrees(math.atan2(float(co["y"]) - float(cc["y"]), float(co["x"]) - float(cc["x"])))
            _rotate_mol_ccw_screen(mol, 0.0 - ang)
        mol._stamp_recipe = None
        return True

    if mode in ("feature_right", "feature_left", "ring_left", "phenyl_left", "phenyl_right"):
        # Compute centroid of largest ring (or aromatic ring for phenyl_left/right) vs feature atoms
        rings = _find_small_rings(mol, max_len=10)
        cx, _ = _mol_center(mol)
        if mode in ("phenyl_left", "phenyl_right"):
            arom_rings = [r for r in rings if len(r) == 6]
            if arom_rings:
                # Pick first 6-ring and ensure it sits on requested side
                rcx = sum(float(mol._nodes[nid]["x"]) for nid in arom_rings[0]) / 6.0
                if (mode == "phenyl_left" and rcx > cx) or (mode == "phenyl_right" and rcx < cx):
                    mol.flip_h()
                    mol._stamp_recipe = None
                    return True
            return False
        # Feature atoms = heteroatoms or smallest ring when bicyclic
        feat_xs: List[float] = []
        if len(rings) >= 2:
            small_r = sorted(rings, key=len)[0]
            feat_xs = [float(mol._nodes[nid]["x"]) for nid in small_r]
        if not feat_xs:
            feat_xs = [float(nd["x"]) for nd in mol._nodes.values() if int(nd.get("element", 6) or 6) != 6]
        if not feat_xs:
            dbs = _find_double_bonds(mol)
            if dbs:
                feat_xs = [float(mol._nodes[str(dbs[0]["b"])]["x"]), float(mol._nodes[str(dbs[0]["e"])]["x"])]
        if feat_xs:
            fx = sum(feat_xs) / float(len(feat_xs))
            want_right = mode in ("feature_right", "ring_left")
            if (want_right and fx < cx) or ((not want_right) and fx > cx):
                mol.flip_h()
                mol._stamp_recipe = None
                return True
        return False

    return False


def _kabsch_2d_angle_and_rmsd(
    src_pts: Sequence[Tuple[float, float]],
    ref_pts: Sequence[Tuple[float, float]],
) -> Tuple[float, float]:
    """Compute optimal 2D rigid rotation angle (deg, screen y-down) mapping src_pts -> ref_pts, plus RMSD."""
    n = len(src_pts)
    if n < 2:
        return (0.0, 1e9)
    scx = sum(p[0] for p in src_pts) / n
    scy = sum(p[1] for p in src_pts) / n
    rcx = sum(p[0] for p in ref_pts) / n
    rcy = sum(p[1] for p in ref_pts) / n

    dot_sum = 0.0
    cross_sum = 0.0
    for (sx, sy), (rx, ry) in zip(src_pts, ref_pts):
        ux, uy = sx - scx, sy - scy
        vx, vy = rx - rcx, ry - rcy
        dot_sum += ux * vx + uy * vy
        cross_sum += ux * vy - uy * vx

    ang_rad = math.atan2(cross_sum, dot_sum)
    ca, sa = math.cos(ang_rad), math.sin(ang_rad)
    sq_err = 0.0
    for (sx, sy), (rx, ry) in zip(src_pts, ref_pts):
        ux, uy = sx - scx, sy - scy
        tx = ux * ca - uy * sa
        ty = ux * sa + uy * ca
        vx, vy = rx - rcx, ry - rcy
        sq_err += (tx - vx) ** 2 + (ty - vy) ** 2
    return (math.degrees(ang_rad), math.sqrt(sq_err / n))


def align_mol_pose_to_reference(wb: Canvas, mol: Mol, ref_mol_name: str) -> Dict[str, Any]:
    """Lock `mol`'s 2D pose (rotation + optional mirror flip) onto `ref_mol_name`'s shared MCS core!"""
    ref_h = wb.get(str(ref_mol_name))
    ref_mol = getattr(ref_h, "mol", None)
    if ref_mol is None:
        return {"aligned": False, "reason": f"Reference '{ref_mol_name}' is not a molecule."}

    rm_src, _, idx2nid_src = _build_rdkit_from_mol(mol)
    rm_ref, _, idx2nid_ref = _build_rdkit_from_mol(ref_mol)
    if rm_src is None or rm_ref is None:
        return {"aligned": False, "reason": "Could not build RDKit graphs for MCS pose lock."}

    mcs = rdFMCS.FindMCS(
        [rm_ref, rm_src],
        ringMatchesRingOnly=True,
        completeRingsOnly=False,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        timeout=2,
    )
    if mcs.numAtoms < 3 or not mcs.smartsString:
        return {"aligned": False, "reason": "MCS core smaller than 3 atoms."}

    patt = Chem.MolFromSmarts(mcs.smartsString)
    if patt is None:
        return {"aligned": False, "reason": "Invalid MCS SMARTS."}

    ref_matches = rm_ref.GetSubstructMatches(patt, uniquify=True)
    src_matches = rm_src.GetSubstructMatches(patt, uniquify=False, maxMatches=64)
    if not ref_matches or not src_matches:
        return {"aligned": False, "reason": "MCS substructure match empty."}

    ref_match = ref_matches[0]
    ref_pts = [
        (float(ref_mol._nodes[idx2nid_ref[i]]["x"]), float(ref_mol._nodes[idx2nid_ref[i]]["y"]))
        for i in ref_match
        if i in idx2nid_ref and idx2nid_ref[i] in ref_mol._nodes
    ]
    if len(ref_pts) < 3:
        return {"aligned": False, "reason": "Too few valid reference MCS coordinates."}

    # Compute optional non-MCS reaction-site centroid relative to MCS center (breaks symmetry of bare 8-rings!)
    def _feature_vec(m_obj: Mol, idx2nid: Dict[int, str], match_set: Set[int], pts_override: Optional[Dict[str, Tuple[float, float]]] = None) -> Optional[Tuple[float, float]]:
        mcs_nids = {idx2nid[i] for i in match_set if i in idx2nid}
        if not mcs_nids:
            return None
        def _pt(nid: str) -> Tuple[float, float]:
            if pts_override and nid in pts_override:
                return pts_override[nid]
            nd = m_obj._nodes[nid]
            return (float(nd["x"]), float(nd["y"]))
        mx = sum(_pt(nid)[0] for nid in mcs_nids if nid in m_obj._nodes) / max(1, len(mcs_nids))
        my = sum(_pt(nid)[1] for nid in mcs_nids if nid in m_obj._nodes) / max(1, len(mcs_nids))
        rem = [nid for nid in m_obj._nodes if nid not in mcs_nids]
        if not rem:
            return None
        fx = sum(_pt(nid)[0] for nid in rem) / float(len(rem)) - mx
        fy = sum(_pt(nid)[1] for nid in rem) / float(len(rem)) - my
        nrm = math.hypot(fx, fy)
        return (fx / nrm, fy / nrm) if nrm > 1.0 else None

    ref_fvec = _feature_vec(ref_mol, idx2nid_ref, set(ref_match))

    # Evaluate all symmetry matches with and without horizontal reflection to pick exact lowest-cost pose!
    best: Optional[Tuple[float, float, bool, float]] = None
    cx_s, _ = _mol_center(mol)
    for sm in src_matches[:64]:
        raw_pts = [
            (float(mol._nodes[idx2nid_src[i]]["x"]), float(mol._nodes[idx2nid_src[i]]["y"]))
            for i in sm
            if i in idx2nid_src and idx2nid_src[i] in mol._nodes
        ]
        if len(raw_pts) != len(ref_pts):
            continue
        sm_set = set(sm)
        for do_flip_cand in (False, True):
            pts_c = [(2.0 * cx_s - px, py) for px, py in raw_pts] if do_flip_cand else raw_pts
            ang_c, rmsd_c = _kabsch_2d_angle_and_rmsd(pts_c, ref_pts)
            feat_pen = 0.0
            if ref_fvec is not None:
                pts_ov = (
                    {nid: (2.0 * cx_s - float(nd["x"]), float(nd["y"])) for nid, nd in mol._nodes.items()}
                    if do_flip_cand
                    else None
                )
                src_fv = _feature_vec(mol, idx2nid_src, sm_set, pts_ov)
                if src_fv is not None:
                    rad_c = math.radians(ang_c)
                    ca, sa = math.cos(rad_c), math.sin(rad_c)
                    rvx = src_fv[0] * ca - src_fv[1] * sa
                    rvy = src_fv[0] * sa + src_fv[1] * ca
                    cos_sim = rvx * ref_fvec[0] + rvy * ref_fvec[1]
                    # Strong tie-breaker so symmetric ring (e.g. cyclooctane) keeps reaction site on the SAME side!
                    feat_pen = (1.0 - cos_sim) * 4.0
            # Slight preference for non-flipped when tied (preserves 2D stereochemistry cleanly)
            flip_pen = 0.6 if do_flip_cand else 0.0
            score = rmsd_c + feat_pen + flip_pen
            if best is None or score < best[0]:
                best = (score, rmsd_c, do_flip_cand, ang_c)

    if best is None:
        return {"aligned": False, "reason": "No valid MCS coordinate alignment found."}

    _, rmsd, do_flip, rot_deg = best
    if do_flip:
        mol.flip_h(preserve_stereo=True)
    _rotate_mol_ccw_screen(mol, rot_deg)
    mol._stamp_recipe = None
    return {"aligned": True, "mcs_atoms": len(ref_pts), "flipped": do_flip, "rotated_deg": round(rot_deg, 1), "rmsd_pt": round(rmsd, 2)}


def abbreviate_peripheral_groups(
    wb: Canvas,
    mol_name: str,
    groups: Union[bool, Sequence[str]] = True,
) -> int:
    """Fold peripheral unsubstituted rings (e.g. 'Ph', 'OPh') into clean publication abbreviations."""
    want: Set[str] = {"ph"} if groups is True else {str(g).strip().lower() for g in (groups or [])}
    if not want:
        return 0
    folded = 0
    # Iteratively fold monosubstituted unsubstituted phenyl rings (leave molecule core intact if only 1 ring!)
    for _ in range(8):
        item = wb.get(mol_name)
        mol = item.mol
        rings = _find_small_rings(mol, max_len=6)
        adj = _mol_adjacency(mol)
        if len(rings) <= 1 and len(mol._nodes) <= 8:
            break
        hit_ring: Optional[List[str]] = None
        if "ph" in want:
            for r in rings:
                if len(r) != 6:
                    continue
                rset = set(r)
                if not all(int(mol._nodes[nid].get("element", 6) or 6) == 6 and not mol._nodes[nid].get("label_display") for nid in r):
                    continue
                # Must be benzene (3 double or aromatic bonds inside ring)
                n_unsat = sum(
                    1
                    for b in mol._bonds
                    if str(b["b"]) in rset and str(b["e"]) in rset and str(b.get("order", "1")) in ("2", "2.0", "1.5")
                )
                if n_unsat < 3:
                    continue
                # Must have exactly 1 external bond leaving this phenyl ring
                ext = [(nid, nb) for nid in r for nb, _ in adj.get(nid, ()) if nb not in rset]
                if len(ext) == 1:
                    hit_ring = r
                    break
        if hit_ring is None:
            break
        try:
            contract_group(wb, mol_name, hit_ring, alias="Ph")
            folded += 1
        except Exception:
            break
    return folded
