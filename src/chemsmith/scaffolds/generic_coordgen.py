"""Generic CoordGen layout helper for non-scaffold subgraphs & sidechains."""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Geometry import Point3D

from ..core.ir import BondIR, ChemIR, _element_z


def _seg_intersect_collinear(
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    p3: Tuple[float, float],
    p4: Tuple[float, float],
) -> bool:
    den = (p1[0] - p2[0]) * (p3[1] - p4[1]) - (p1[1] - p2[1]) * (p3[0] - p4[0])
    if abs(den) < 1e-8:
        return False
    t = ((p1[0] - p3[0]) * (p3[1] - p4[1]) - (p1[1] - p3[1]) * (p3[0] - p4[0])) / den
    u = -((p1[0] - p2[0]) * (p1[1] - p3[1]) - (p1[1] - p2[1]) * (p1[0] - p3[0])) / den
    return 0.02 < t < 0.98 and 0.02 < u < 0.98


def _enforce_sp_alkyne_collinearity(
    ir: ChemIR,
    coords: Dict[str, Tuple[float, float]],
    *,
    bond_len: float = 25.2,
    frozen_ids: Optional[Set[str]] = None,
    adj_override: Optional[Dict[str, List[str]]] = None,
    bond_pairs_override: Optional[Sequence[Tuple[str, str]]] = None,
    known_crossings: Optional[Set[Tuple[Tuple[str, str], Tuple[str, str]]]] = None,
) -> bool:
    """Rigidly rotate acyclic subtrees at acyclic triple-bond endpoints to exact 180.00 deg collinearity."""
    triple_bonds: List[Tuple[str, str]] = [
        (b.a, b.b)
        for b in ir.bonds
        if b.kind == "covalent" and float(b.order or 1.0) >= 2.5 and b.a in coords and b.b in coords
    ]
    if not triple_bonds:
        return False

    if adj_override is not None:
        adj: Dict[str, List[str]] = {
            k: [n for n in v if n in coords] for k, v in adj_override.items() if k in coords
        }
    else:
        adj = {k: [] for k in coords}
        for b in ir.bonds:
            if b.a in coords and b.b in coords:
                adj[b.a].append(b.b)
                adj[b.b].append(b.a)

    if bond_pairs_override is not None:
        all_bonds = [(u, v) for u, v in bond_pairs_override if u in coords and v in coords]
    else:
        all_bonds = [(b.a, b.b) for b in ir.bonds if b.a in coords and b.b in coords]

    f_set = frozen_ids or set()
    k_cross = known_crossings or set()
    moved = False

    def _is_acyclic_edge(u_e: str, v_e: str) -> bool:
        seen: Set[str] = {u_e}
        q = [u_e]
        while q:
            cur = q.pop()
            for nb in adj.get(cur, ()):
                if (cur == u_e and nb == v_e) or (cur == v_e and nb == u_e):
                    continue
                if nb == v_e:
                    return False
                if nb not in seen:
                    seen.add(nb)
                    q.append(nb)
        return True

    def _collect_branch(start: str, block: str) -> Optional[Set[str]]:
        comp: Set[str] = set()
        q = [start]
        while q:
            cur = q.pop()
            if cur in comp:
                continue
            comp.add(cur)
            for nb in adj.get(cur, ()):
                if cur == start and nb == block:
                    continue
                if nb == block:
                    return None
                if nb not in comp and nb in coords:
                    q.append(nb)
        return comp

    for a_id, b_id in triple_bonds:
        if not _is_acyclic_edge(a_id, b_id):
            continue
        for u, tp in ((a_id, b_id), (b_id, a_id)):
            u_nbs = [n for n in adj.get(u, ()) if n in coords]
            if len(u_nbs) != 2 or tp not in u_nbs:
                continue
            other = u_nbs[0] if u_nbs[1] == tp else u_nbs[1]
            ux, uy = coords[u]
            v_tp = (coords[tp][0] - ux, coords[tp][1] - uy)
            v_other = (coords[other][0] - ux, coords[other][1] - uy)
            n_tp = math.hypot(*v_tp)
            n_other = math.hypot(*v_other)
            if n_tp < 1e-6 or n_other < 1e-6:
                continue
            cos_a = max(-1.0, min(1.0, (v_tp[0] * v_other[0] + v_tp[1] * v_other[1]) / (n_tp * n_other)))
            ang_deg = math.degrees(math.acos(cos_a))
            if abs(180.0 - ang_deg) < 1e-4:
                continue

            comp_other = _collect_branch(other, u)
            comp_tp = _collect_branch(tp, u)
            if comp_other is None or comp_tp is None or (comp_other & comp_tp):
                continue

            other_frozen = bool(comp_other & f_set)
            tp_frozen = bool(comp_tp & f_set)
            if other_frozen and tp_frozen:
                continue
            if other_frozen:
                rot_comp, rot_nb, ref_nb = comp_tp, tp, other
            elif tp_frozen:
                rot_comp, rot_nb, ref_nb = comp_other, other, tp
            elif len(comp_tp) < len(comp_other):
                rot_comp, rot_nb, ref_nb = comp_tp, tp, other
            else:
                rot_comp, rot_nb, ref_nb = comp_other, other, tp

            target_ang = math.atan2(uy - coords[ref_nb][1], ux - coords[ref_nb][0])
            cur_ang = math.atan2(coords[rot_nb][1] - uy, coords[rot_nb][0] - ux)
            dtheta = (target_ang - cur_ang + math.pi) % (2.0 * math.pi) - math.pi
            if abs(dtheta) < 1e-6:
                continue

            cr, sr = math.cos(dtheta), math.sin(dtheta)
            cand: Dict[str, Tuple[float, float]] = {}
            for k in rot_comp:
                dx_k, dy_k = coords[k][0] - ux, coords[k][1] - uy
                cand[k] = (ux + dx_k * cr - dy_k * sr, uy + dx_k * sr + dy_k * cr)

            fixed_comp = [k for k in coords if k not in rot_comp]
            prev_min_clr = float("inf")
            new_min_clr = float("inf")
            for ka in rot_comp:
                nbs_ka = set(adj.get(ka, ()))
                ax0, ay0 = coords[ka]
                ax1, ay1 = cand[ka]
                for kb in fixed_comp:
                    if kb in nbs_ka:
                        continue
                    bx, by = coords[kb]
                    d0 = math.hypot(ax0 - bx, ay0 - by)
                    d1 = math.hypot(ax1 - bx, ay1 - by)
                    if d0 < prev_min_clr:
                        prev_min_clr = d0
                    if d1 < new_min_clr:
                        new_min_clr = d1

            if new_min_clr < min(0.55 * bond_len, prev_min_clr - 1e-3):
                continue

            rot_bonds = [(b1, b2) for b1, b2 in all_bonds if b1 in rot_comp or b2 in rot_comp]
            fixed_bonds = [(b1, b2) for b1, b2 in all_bonds if b1 not in rot_comp and b2 not in rot_comp]
            has_new_crossing = False
            for u1, v1 in rot_bonds:
                p1_old, p2_old = coords[u1], coords[v1]
                p1_new = cand[u1] if u1 in cand else coords[u1]
                p2_new = cand[v1] if v1 in cand else coords[v1]
                for u2, v2 in fixed_bonds:
                    if {u1, v1} & {u2, v2}:
                        continue
                    ck = tuple(sorted((tuple(sorted((u1, v1))), tuple(sorted((u2, v2))))))
                    if ck in k_cross:
                        continue
                    if _seg_intersect_collinear(p1_new, p2_new, coords[u2], coords[v2]):
                        if not _seg_intersect_collinear(p1_old, p2_old, coords[u2], coords[v2]):
                            has_new_crossing = True
                            break
                if has_new_crossing:
                    break
            if has_new_crossing:
                continue

            coords.update(cand)
            moved = True

    return moved

_BOND_TYPES = {
    1.0: Chem.BondType.SINGLE,
    1.5: Chem.BondType.AROMATIC,
    2.0: Chem.BondType.DOUBLE,
    3.0: Chem.BondType.TRIPLE,
}


def layout_subgraph_coordgen(
    ir: ChemIR,
    atom_ids: Set[str],
    bond_len: float = 25.2,
    coord_map: Optional[Dict[str, Tuple[float, float]]] = None,
) -> Tuple[Dict[str, Tuple[float, float]], Dict[Tuple[str, str], Dict[str, Any]]]:
    """Generate clean 2D coordinates (y-down screen points) and wedge/hash displays via RDKit."""
    id_list = sorted(atom_ids)
    rw = Chem.RWMol()
    id_to_idx: Dict[str, int] = {}

    for aid in id_list:
        air = ir.atom_by_id(aid)
        z = _element_z(air.element)
        atom = Chem.Atom(z)
        if air.charge:
            atom.SetFormalCharge(int(air.charge))
        if air.radical:
            atom.SetNumRadicalElectrons(int(air.radical))
        if air.isotope:
            atom.SetIsotope(int(air.isotope))
        if air.explicit_h is not None:
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(int(air.explicit_h))
        id_to_idx[aid] = rw.AddAtom(atom)

    for b in ir.bonds:
        if b.a in id_to_idx and b.b in id_to_idx:
            bt = _BOND_TYPES.get(float(b.order), Chem.BondType.SINGLE)
            rw.AddBond(id_to_idx[b.a], id_to_idx[b.b], bt)

    double_bond_specs: List[Tuple[int, int, int, int, str]] = []
    # Apply stereochemistry onto sub-mol BEFORE Compute2DCoords / WedgeMolBonds
    for st in ir.stereo:
        if st.kind == "tetrahedral" and st.atoms and st.atoms[0] in id_to_idx:
            cid = st.atoms[0]
            # Only apply if all stereocenter's neighbors are in id_to_idx
            cidx = id_to_idx[cid]
            atom = rw.GetAtomWithIdx(cidx)
            parity = st.params.get("parity")
            nbr_order = st.params.get("nbr_order")
            if parity in ("CW", "CCW") and nbr_order and all(n in id_to_idx for n in nbr_order):
                actual_nbrs = [b.GetOtherAtom(atom).GetIdx() for b in atom.GetBonds()]
                mapped = [id_to_idx[n] for n in nbr_order]
                if set(mapped) == set(actual_nbrs) and len(mapped) == len(actual_nbrs):
                    from ..core.ir import _perm_parity
                    tag = Chem.ChiralType.CHI_TETRAHEDRAL_CW if parity == "CW" else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                    if _perm_parity(mapped, actual_nbrs) % 2 == 1:
                        tag = (
                            Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                            if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW
                            else Chem.ChiralType.CHI_TETRAHEDRAL_CW
                        )
                    atom.SetChiralTag(tag)
        elif st.kind == "double_bond" and len(st.atoms) >= 4:
            if all(x in id_to_idx for x in st.atoms[:4]):
                a1, d1, d2, a2 = [id_to_idx[x] for x in st.atoms[:4]]
                bond = rw.GetBondBetweenAtoms(d1, d2)
                if bond is not None and st.value in ("E", "Z"):
                    bond.SetStereoAtoms(a1, a2)
                    b1 = rw.GetBondBetweenAtoms(a1, d1)
                    b2 = rw.GetBondBetweenAtoms(d2, a2)
                    if b1 is not None and b2 is not None:
                        b1.SetBondDir(
                            Chem.BondDir.ENDUPRIGHT if b1.GetBeginAtomIdx() == a1 else Chem.BondDir.ENDDOWNRIGHT
                        )
                        want_trans = st.value == "E"
                        b2.SetBondDir(
                            (Chem.BondDir.ENDUPRIGHT if b2.GetBeginAtomIdx() == d2 else Chem.BondDir.ENDDOWNRIGHT)
                            if want_trans
                            else (Chem.BondDir.ENDDOWNRIGHT if b2.GetBeginAtomIdx() == d2 else Chem.BondDir.ENDUPRIGHT)
                        )
                        double_bond_specs.append((a1, d1, d2, a2, st.value))

    allow_relaxed = ir.has_non_closed_shell_features() or any(
        b.kind in ("partial", "hbond", "dative", "ionic")
        for b in ir.bonds
        if b.a in id_to_idx and b.b in id_to_idx
    )

    mol = rw.GetMol()
    relaxed_mode = False
    if allow_relaxed:
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            relaxed_mode = True
            mol.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(
                mol,
                Chem.SanitizeFlags.SANITIZE_ALL
                ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
                ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
            )
    else:
        Chem.SanitizeMol(mol)

    if relaxed_mode:
        try:
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        except Exception:
            pass
    else:
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if double_bond_specs:
        for a1, d1, d2, a2, target_ez in double_bond_specs:
            db = mol.GetBondBetweenAtoms(d1, d2)
            if db is None:
                continue
            want = Chem.BondStereo.STEREOE if target_ez == "E" else Chem.BondStereo.STEREOZ
            if db.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ) and db.GetStereo() != want:
                b2 = mol.GetBondBetweenAtoms(d2, a2)
                if b2 is not None:
                    cur = b2.GetBondDir()
                    b2.SetBondDir(
                        Chem.BondDir.ENDDOWNRIGHT if cur == Chem.BondDir.ENDUPRIGHT else Chem.BondDir.ENDUPRIGHT
                    )
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    # Single-atom / monatomic ion guard (rdCoordGen produces NaN on 1-atom graphs)
    if len(id_list) <= 1:
        return {aid: (0.0, 0.0) for aid in id_list}, {}

    # Generate 2D coords via rdCoordGen (falls back to Compute2DCoords if coord_map given)
    if coord_map:
        # coord_map is in screen y-down points; convert to RDKit y-up (bond_len -> 1.5 A)
        scale_in = 1.5 / (bond_len or 25.2)
        cmap_rd = {
            id_to_idx[k]: Chem.rdGeometry.Point2D(v[0] * scale_in, -v[1] * scale_in)
            for k, v in coord_map.items()
            if k in id_to_idx
        }
        rdDepictor.Compute2DCoords(mol, coordMap=cmap_rd)
    else:
        try:
            from rdkit.Chem import rdCoordGen
            rdCoordGen.AddCoords(mol)
        except Exception:
            rdDepictor.Compute2DCoords(mol)

    conf = mol.GetConformer()
    # Normalize bond length strictly to bond_len unless pinned coord_map dictates scale
    def _bond_lens(c_obj):
        out_l = []
        for b in mol.GetBonds():
            p1 = c_obj.GetAtomPosition(b.GetBeginAtomIdx())
            p2 = c_obj.GetAtomPosition(b.GetEndAtomIdx())
            d = math.hypot(p2.x - p1.x, p2.y - p1.y)
            if math.isnan(d) or d > 1e-4:
                out_l.append(d)
        return out_l

    lens = _bond_lens(conf)
    med = sorted(lens)[len(lens) // 2] if lens else 1.5
    if not coord_map and lens and (
        any(math.isnan(v) for v in lens)
        or math.isnan(med)
        or med <= 1e-6
        or (min(lens) / med) < 0.62
        or (max(lens) / med) > 1.55
    ):
        try:
            rdDepictor.SetPreferCoordGen(False)
        except Exception:
            pass
        rdDepictor.Compute2DCoords(mol, canonOrient=True, clearConfs=True)
        conf = mol.GetConformer()
        lens = _bond_lens(conf)
        med = sorted(lens)[len(lens) // 2] if lens else 1.5
    scale_out = bond_len / (med if (med and not math.isnan(med) and med > 1e-6) else 1.5)

    coords: Dict[str, Tuple[float, float]] = {}
    for aid, idx in id_to_idx.items():
        p = conf.GetAtomPosition(idx)
        cx = 0.0 if math.isnan(p.x) else p.x * scale_out
        cy = 0.0 if math.isnan(p.y) else -p.y * scale_out
        coords[aid] = (cx, cy)

    if _enforce_sp_alkyne_collinearity(
        ir,
        coords,
        bond_len=bond_len,
        frozen_ids=set(coord_map.keys()) if coord_map else None,
    ):
        for aid, idx in id_to_idx.items():
            cx, cy = coords[aid]
            conf.SetAtomPosition(idx, Point3D(cx / scale_out, -cy / scale_out, 0.0))

    # Assign 2D wedge/hash marks cleanly from mol chiral centers
    try:
        Chem.WedgeMolBonds(mol, conf)
    except Exception:
        if not relaxed_mode:
            raise
    idx_to_id = {v: k for k, v in id_to_idx.items()}
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for b in mol.GetBonds():
        u_id = idx_to_id[b.GetBeginAtomIdx()]
        v_id = idx_to_id[b.GetEndAtomIdx()]
        bdir = b.GetBondDir()
        disp = ""
        if bdir == Chem.BondDir.BEGINWEDGE:
            disp = "WedgeBegin"
        elif bdir == Chem.BondDir.BEGINDASH:
            disp = "WedgedHashBegin"
        elif bdir == Chem.BondDir.UNKNOWN:
            disp = "Wavy"
        bond_styles[(u_id, v_id)] = {"display": disp, "b": u_id, "e": v_id}

    return coords, bond_styles
