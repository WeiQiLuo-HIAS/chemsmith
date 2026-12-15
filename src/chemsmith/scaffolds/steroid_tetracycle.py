"""Steroid cyclopentanoperhydrophenanthrene (6-6-6-5) IUPAC A-B-C-D scaffold plugin."""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from rdkit import Chem
from rdkit.Geometry import Point3D

from ..core.ir import ChemIR, ir_to_rdkit
from .base import ExocyclicSite, LockedSubgraph, ScaffoldMatch

_S3 = math.sqrt(3.0)
_COS18 = math.cos(math.radians(18.0))
_SIN18 = math.sin(math.radians(18.0))
_SIN36 = math.sin(math.radians(36.0))

# Exact 1.000-BL regular-polygon 6-6-6-5 IUPAC A-B-C-D left-to-right template (screen y-down)
_STEROID_UNIT_XY: Dict[str, Tuple[float, float]] = {
    # Ring A
    "C5": (0.0, 0.5),
    "C10": (0.0, -0.5),
    "C1": (-0.5 * _S3, -1.0),
    "C2": (-_S3, -0.5),
    "C3": (-_S3, 0.5),
    "C4": (-0.5 * _S3, 1.0),
    # Ring B
    "C6": (0.5 * _S3, 1.0),
    "C7": (_S3, 0.5),
    "C8": (_S3, -0.5),
    "C9": (0.5 * _S3, -1.0),
    # Ring C
    "C11": (0.5 * _S3, -2.0),
    "C12": (_S3, -2.5),
    "C13": (1.5 * _S3, -2.0),
    "C14": (1.5 * _S3, -1.0),
    # Ring D
    "C17": (1.5 * _S3 + _COS18, -2.0 - _SIN18),
    "C15": (1.5 * _S3 + _COS18, -1.0 + _SIN18),
    "C16": (1.5 * _S3 + _COS18 + _SIN36, -1.5),
}

_STEROID_RING_BONDS: Tuple[Tuple[str, str], ...] = (
    # Ring A
    ("C1", "C2"), ("C2", "C3"), ("C3", "C4"), ("C4", "C5"), ("C5", "C10"), ("C10", "C1"),
    # Ring B
    ("C5", "C6"), ("C6", "C7"), ("C7", "C8"), ("C8", "C9"), ("C9", "C10"),
    # Ring C
    ("C9", "C11"), ("C11", "C12"), ("C12", "C13"), ("C13", "C14"), ("C14", "C8"),
    # Ring D
    ("C13", "C17"), ("C17", "C16"), ("C16", "C15"), ("C15", "C14"),
)

# Outward exocyclic angles (degrees, screen y-down) for all 17 ring positions
_STEROID_EXO_DEG: Dict[str, float] = {
    "C1": -90.0,
    "C2": -150.0,
    "C3": 150.0,
    "C4": 90.0,
    "C5": 90.0,
    "C6": 90.0,
    "C7": 30.0,
    "C8": -90.0,
    "C9": 90.0,
    "C10": -90.0,
    "C11": -150.0,
    "C12": -90.0,
    "C13": -90.0,
    "C14": 90.0,
    "C15": 72.0,
    "C16": 0.0,
    "C17": -54.0,
}

# Bridgehead chiral junctions that receive explicit H (0.88 BL) when degree-3 sp3 with 1 implicit H
_BRIDGEHEAD_H_ROLES: Tuple[Tuple[str, float], ...] = (
    ("C8", -90.0),
    ("C9", 90.0),
    ("C14", 90.0),
    ("C5", 90.0),
)


def _uvec_deg(deg: float) -> Tuple[float, float]:
    rad = math.radians(deg)
    return (math.cos(rad), math.sin(rad))


def _collect_carbon_sssr_cycles(
    ir: ChemIR,
    c_adj: Dict[str, Set[str]],
) -> Tuple[List[List[str]], List[List[str]]]:
    """Return all minimal 5- and 6-membered all-carbon rings."""
    rings5: List[List[str]] = []
    rings6: List[List[str]] = []

    if not ir.has_non_closed_shell_features():
        try:
            mol, id_to_idx = ir_to_rdkit(ir)
            idx_to_id = {v: k for k, v in id_to_idx.items()}
            elem_map = {a.id: a.element for a in ir.atoms}
            for ring in Chem.GetSymmSSSR(mol):
                r_ids = [idx_to_id[ix] for ix in ring]
                if len(r_ids) not in (5, 6):
                    continue
                if not all(elem_map.get(aid) == "C" for aid in r_ids):
                    continue
                if len(r_ids) == 5:
                    rings5.append(r_ids)
                else:
                    rings6.append(r_ids)
            return rings5, rings6
        except Exception:
            pass

    # Fallback pure-graph bounded cycle finder for non-closed-shell ChemIR
    def _find_cycles(length: int) -> List[List[str]]:
        found: Set[frozenset[str]] = set()
        out: List[List[str]] = []
        cand_nodes = sorted(u for u, nbs in c_adj.items() if len(nbs) >= 2)

        def dfs(start: str, path: List[str]) -> None:
            cur = path[-1]
            if len(path) == length:
                if start in c_adj.get(cur, ()):
                    key = frozenset(path)
                    if key not in found:
                        found.add(key)
                        out.append(list(path))
                return
            for nxt in sorted(c_adj.get(cur, ())):
                if nxt > start and nxt not in path:
                    dfs(start, path + [nxt])

        for nid in cand_nodes:
            dfs(nid, [nid])
        return out

    return _find_cycles(5), _find_cycles(6)


def _walk_ring_from_edge(
    ring_atoms: Set[str],
    start: str,
    avoid: str,
    c_adj: Dict[str, Set[str]],
) -> Optional[List[str]]:
    """Walk a simple cycle starting at `start`, stepping away from `avoid` until ending at `avoid`."""
    n = len(ring_atoms)
    path = [start]
    cur = start
    prev = avoid
    while len(path) < n:
        nxts = [x for x in c_adj.get(cur, ()) if x in ring_atoms and x != prev]
        if len(nxts) != 1:
            return None
        nxt = nxts[0]
        if nxt in path:
            return None
        path.append(nxt)
        prev, cur = cur, nxt
    if path[-1] != avoid:
        return None
    return path


def _extract_ground_truth_chiral(ir: ChemIR, core_ids: Set[str]) -> Dict[str, Tuple[Chem.ChiralType, List[str]]]:
    """Return cid -> (RDKit ChiralType, heavy_nbr_order) for all chiral core atoms in ChemIR."""
    out: Dict[str, Tuple[Chem.ChiralType, List[str]]] = {}
    if not ir.has_non_closed_shell_features():
        try:
            mol, id_to_idx = ir_to_rdkit(ir)
            idx_to_id = {v: k for k, v in id_to_idx.items()}
            for cid in core_ids:
                if cid not in id_to_idx:
                    continue
                at = mol.GetAtomWithIdx(id_to_idx[cid])
                tag = at.GetChiralTag()
                if tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
                    nbrs = [idx_to_id[b.GetOtherAtom(at).GetIdx()] for b in at.GetBonds()]
                    out[cid] = (tag, nbrs)
            return out
        except Exception:
            pass

    # Fallback directly from StereoIR parity params
    for st in ir.stereo:
        if st.kind == "tetrahedral" and st.atoms and st.atoms[0] in core_ids:
            cid = st.atoms[0]
            parity = st.params.get("parity")
            nbr_order = st.params.get("nbr_order")
            if parity in ("CW", "CCW") and nbr_order:
                tag = (
                    Chem.ChiralType.CHI_TETRAHEDRAL_CW
                    if parity == "CW"
                    else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                )
                out[cid] = (tag, list(nbr_order))
    return out


def _verify_star_bond_dirs(
    cid: str,
    truth_tag: Chem.ChiralType,
    truth_nbr_order: List[str],
    coords: Dict[str, Tuple[float, float]],
    target_ids: Sequence[str],
    explicit_h_id: Optional[str] = None,
) -> Dict[str, str]:
    """Deterministically pick WedgeBegin/WedgedHashBegin matching RDKit 2D AssignChiralTypesFromBondDirs."""
    if truth_tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        return {}
    if any(nid not in coords for nid in truth_nbr_order):
        return {}
    if explicit_h_id is not None and explicit_h_id not in coords:
        return {}

    distinct_z = [9, 17, 35, 53]
    cx, cy = coords[cid]

    def _matches(assign: Dict[str, Chem.BondDir]) -> bool:
        rw = Chem.RWMol()
        c_idx = rw.AddAtom(Chem.Atom(6))
        nbr_idx_map: Dict[str, int] = {}
        for k, nid in enumerate(truth_nbr_order):
            ni = rw.AddAtom(Chem.Atom(distinct_z[k % 4]))
            rw.AddBond(c_idx, ni, Chem.BondType.SINGLE)
            nbr_idx_map[nid] = ni
        h_idx: Optional[int] = None
        if explicit_h_id is not None:
            h_idx = rw.AddAtom(Chem.Atom(1))
            rw.AddBond(c_idx, h_idx, Chem.BondType.SINGLE)
            nbr_idx_map[explicit_h_id] = h_idx

        mol = rw.GetMol()
        conf = Chem.Conformer(mol.GetNumAtoms())
        conf.SetAtomPosition(c_idx, Point3D(cx, -cy, 0.0))
        for nid, ni in nbr_idx_map.items():
            nx, ny = coords[nid]
            conf.SetAtomPosition(ni, Point3D(nx, -ny, 0.0))
        conf_id = mol.AddConformer(conf, assignId=True)
        for nid, bdir in assign.items():
            if nid in nbr_idx_map:
                mol.GetBondBetweenAtoms(c_idx, nbr_idx_map[nid]).SetBondDir(bdir)
        Chem.SanitizeMol(mol)
        Chem.AssignChiralTypesFromBondDirs(mol, conf_id)
        if explicit_h_id is not None:
            for b in mol.GetBonds():
                b.SetBondDir(Chem.BondDir.NONE)
            mol_check = Chem.RemoveHs(mol)
            Chem.SanitizeMol(mol_check)
            return mol_check.GetAtomWithIdx(0).GetChiralTag() == truth_tag
        return mol.GetAtomWithIdx(c_idx).GetChiralTag() == truth_tag

    if explicit_h_id is not None:
        if _matches({explicit_h_id: Chem.BondDir.BEGINWEDGE}):
            return {explicit_h_id: "WedgeBegin"}
        if _matches({explicit_h_id: Chem.BondDir.BEGINDASH}):
            return {explicit_h_id: "WedgedHashBegin"}
        return {}

    if len(target_ids) == 1:
        t0 = target_ids[0]
        if _matches({t0: Chem.BondDir.BEGINWEDGE}):
            return {t0: "WedgeBegin"}
        if _matches({t0: Chem.BondDir.BEGINDASH}):
            return {t0: "WedgedHashBegin"}
    elif len(target_ids) >= 2:
        t0, t1 = target_ids[0], target_ids[1]
        if _matches({t0: Chem.BondDir.BEGINWEDGE, t1: Chem.BondDir.BEGINDASH}):
            return {t0: "WedgeBegin", t1: "WedgedHashBegin"}
        if _matches({t0: Chem.BondDir.BEGINDASH, t1: Chem.BondDir.BEGINWEDGE}):
            return {t0: "WedgedHashBegin", t1: "WedgeBegin"}
    return {}


class SteroidPlugin:
    name = "steroid"
    priority = 48

    def match(self, ir: ChemIR) -> List[ScaffoldMatch]:
        matches: List[ScaffoldMatch] = []
        claimed: Set[str] = set()

        elem_map: Dict[str, str] = {a.id: a.element for a in ir.atoms}
        c_adj: Dict[str, Set[str]] = {a.id: set() for a in ir.atoms if a.element == "C"}
        for b in ir.bonds:
            if b.kind != "covalent":
                continue
            if b.a in c_adj and b.b in c_adj:
                c_adj[b.a].add(b.b)
                c_adj[b.b].add(b.a)

        rings5, rings6 = _collect_carbon_sssr_cycles(ir, c_adj)
        if not rings5 or len(rings6) < 3:
            return matches

        r6_sets = [set(r) for r in rings6]
        r5_sets = [set(r) for r in rings5]

        for rd_set in r5_sets:
            if rd_set & claimed:
                continue
            for ic, rc_set in enumerate(r6_sets):
                if rc_set & claimed:
                    continue
                cd = rc_set & rd_set
                if len(cd) != 2:
                    continue
                cd_list = list(cd)
                if cd_list[1] not in c_adj[cd_list[0]]:
                    continue

                for ib, rb_set in enumerate(r6_sets):
                    if ib == ic or (rb_set & claimed):
                        continue
                    if rb_set & rd_set:
                        continue
                    bc = rb_set & rc_set
                    if len(bc) != 2:
                        continue
                    bc_list = list(bc)
                    if bc_list[1] not in c_adj[bc_list[0]]:
                        continue

                    # Angular C-ring fusion: exactly one bond directly connects bc and cd -> (C8, C14)
                    c8_c14_pairs = [(u, v) for u in bc_list for v in cd_list if v in c_adj[u]]
                    if len(c8_c14_pairs) != 1:
                        continue
                    c8, c14 = c8_c14_pairs[0]
                    c9 = bc_list[1] if bc_list[0] == c8 else bc_list[0]
                    c13 = cd_list[1] if cd_list[0] == c14 else cd_list[0]

                    # Verify C9 - C11 - C12 - C13 path in Ring C
                    c_rem = rc_set - bc - cd
                    if len(c_rem) != 2:
                        continue
                    c11_opts = [x for x in c_rem if x in c_adj[c9]]
                    c12_opts = [x for x in c_rem if x in c_adj[c13]]
                    if len(c11_opts) != 1 or len(c12_opts) != 1 or c11_opts[0] == c12_opts[0]:
                        continue
                    c11, c12 = c11_opts[0], c12_opts[0]
                    if c12 not in c_adj[c11]:
                        continue

                    for ia, ra_set in enumerate(r6_sets):
                        if ia in (ib, ic) or (ra_set & claimed):
                            continue
                        if (ra_set & rc_set) or (ra_set & rd_set):
                            continue
                        ab = ra_set & rb_set
                        if len(ab) != 2:
                            continue
                        ab_list = list(ab)
                        if ab_list[1] not in c_adj[ab_list[0]]:
                            continue

                        # Staircase B-ring fusion: C10 in ab is directly bonded to C9 (and neither in ab to C8)
                        if any(u in c_adj[c8] for u in ab_list):
                            continue
                        c10_opts = [u for u in ab_list if u in c_adj[c9]]
                        if len(c10_opts) != 1:
                            continue
                        c10 = c10_opts[0]
                        c5 = ab_list[1] if ab_list[0] == c10 else ab_list[0]

                        # Verify C5 - C6 - C7 - C8 path in Ring B
                        b_rem = rb_set - ab - bc
                        if len(b_rem) != 2:
                            continue
                        c6_opts = [x for x in b_rem if x in c_adj[c5]]
                        c7_opts = [x for x in b_rem if x in c_adj[c8]]
                        if len(c6_opts) != 1 or len(c7_opts) != 1 or c6_opts[0] == c7_opts[0]:
                            continue
                        c6, c7 = c6_opts[0], c7_opts[0]
                        if c7 not in c_adj[c6]:
                            continue

                        # Walk Ring A: C10 -> C1 -> C2 -> C3 -> C4 -> C5
                        a_walk = _walk_ring_from_edge(ra_set, c10, c5, c_adj)
                        if a_walk is None or len(a_walk) != 6:
                            continue
                        _, c1, c2, c3, c4, _ = a_walk

                        # Walk Ring D: C13 -> C17 -> C16 -> C15 -> C14
                        d_walk = _walk_ring_from_edge(rd_set, c13, c14, c_adj)
                        if d_walk is None or len(d_walk) != 5:
                            continue
                        _, c17, c16, c15, _ = d_walk

                        core_ids = ra_set | rb_set | rc_set | rd_set
                        if len(core_ids) != 17 or (core_ids & claimed):
                            continue

                        # Ensure no extra cross-bridge bonds exist inside the 17-atom core
                        induced_bonds = sum(
                            1 for b_ir in ir.bonds
                            if b_ir.kind == "covalent" and b_ir.a in core_ids and b_ir.b in core_ids
                        )
                        if induced_bonds != 20:
                            continue

                        amap = {
                            "C1": c1, "C2": c2, "C3": c3, "C4": c4, "C5": c5,
                            "C6": c6, "C7": c7, "C8": c8, "C9": c9, "C10": c10,
                            "C11": c11, "C12": c12, "C13": c13, "C14": c14,
                            "C15": c15, "C16": c16, "C17": c17,
                        }
                        claimed |= core_ids
                        matches.append(
                            ScaffoldMatch(
                                plugin_name=self.name,
                                core_atom_ids=core_ids,
                                atom_map=amap,
                                params={"auto_matched": True},
                                match_id=f"steroid_{len(matches) + 1}",
                            )
                        )
                        break
                    else:
                        continue
                    break
                else:
                    continue
                break

        return matches

    def layout_2d(
        self,
        ir: ChemIR,
        match: ScaffoldMatch,
        bond_len: float = 25.2,
        options: Optional[Dict[str, Any]] = None,
    ) -> LockedSubgraph:
        amap = match.atom_map
        core_ids = set(match.core_atom_ids)

        coords: Dict[str, Tuple[float, float]] = {
            amap[role]: (xy[0] * bond_len, xy[1] * bond_len)
            for role, xy in _STEROID_UNIT_XY.items()
        }
        bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = {}
        for r_u, r_v in _STEROID_RING_BONDS:
            u_id, v_id = amap[r_u], amap[r_v]
            bond_styles[(u_id, v_id)] = {"display": "", "b": u_id, "e": v_id}

        bond_ord: Dict[Tuple[str, str], float] = {}
        bo_sum: Dict[str, float] = {a.id: 0.0 for a in ir.atoms}
        for b in ir.bonds:
            if b.kind != "covalent":
                continue
            ov = float(b.order or 1.0)
            bond_ord[(b.a, b.b)] = ov
            bond_ord[(b.b, b.a)] = ov
            bo_sum[b.a] = bo_sum.get(b.a, 0.0) + ov
            bo_sum[b.b] = bo_sum.get(b.b, 0.0) + ov

        truth_chiral = _extract_ground_truth_chiral(ir, core_ids)
        exocyclic_sites: List[ExocyclicSite] = []
        extra_display_h: Dict[str, Dict[str, Any]] = {}
        protected_tail_ids: List[str] = []

        # 1. Place exocyclic substituents on all 17 ring positions
        for role in (f"C{i}" for i in range(1, 18)):
            cid = amap[role]
            exo_nbs = sorted(n for n in ir.neighbor_ids(cid) if n not in core_ids)
            if not exo_nbs:
                continue

            p_core = coords[cid]
            base_deg = _STEROID_EXO_DEG[role]

            if len(exo_nbs) == 1:
                degs = [base_deg]
            elif len(exo_nbs) == 2:
                if role == "C17":
                    degs = [-80.0, -28.0]
                else:
                    degs = [base_deg - 28.0, base_deg + 28.0]
            else:
                span = 26.0 * (len(exo_nbs) - 1)
                degs = [base_deg - 0.5 * span + 26.0 * idx for idx in range(len(exo_nbs))]

            # Tentatively place exocyclic atoms
            for sub_id, deg in zip(exo_nbs, degs):
                ux, uy = _uvec_deg(deg)
                coords[sub_id] = (p_core[0] + ux * bond_len, p_core[1] + uy * bond_len)

            # Determine exact wedge/hash from RDKit 2D star parity verification
            disp_map: Dict[str, str] = {}
            if cid in truth_chiral:
                t_tag, t_nbrs = truth_chiral[cid]
                disp_map = _verify_star_bond_dirs(cid, t_tag, t_nbrs, coords, exo_nbs)
                # For quaternary C17 (e.g. ethinylestradiol), put beta/wedged group at higher angle (-80 deg)
                if role == "C17" and len(exo_nbs) == 2:
                    if disp_map.get(exo_nbs[0]) == "WedgedHashBegin" and disp_map.get(exo_nbs[1]) == "WedgeBegin":
                        exo_nbs = [exo_nbs[1], exo_nbs[0]]
                        for sub_id, deg in zip(exo_nbs, degs):
                            ux, uy = _uvec_deg(deg)
                            coords[sub_id] = (p_core[0] + ux * bond_len, p_core[1] + uy * bond_len)
                        disp_map = _verify_star_bond_dirs(cid, t_tag, t_nbrs, coords, exo_nbs)

            for sub_id, deg in zip(exo_nbs, degs):
                ux, uy = _uvec_deg(deg)
                disp = disp_map.get(sub_id, "")
                # Never wedge/hash a double or triple exocyclic bond (e.g. C3=O in testosterone)
                if bond_ord.get((cid, sub_id), 1.0) > 1.25:
                    disp = ""
                bond_styles[(cid, sub_id)] = {"display": disp, "b": cid, "e": sub_id}
                exocyclic_sites.append(
                    ExocyclicSite(
                        core_atom_id=cid,
                        sub_atom_id=sub_id,
                        core_xy=p_core,
                        sub_xy=coords[sub_id],
                        dir_vec=(ux, uy),
                        length_bl=1.0,
                        is_up=None,
                        display=disp,
                    )
                )
                # Protect angular C19 (C10-Me) and C18 (C13-Me) terminal methyls so they stay strictly vertical
                if role in ("C10", "C13") and len(exo_nbs) == 1:
                    sub_air = ir.atom_by_id(sub_id)
                    if (
                        sub_air.element == "C"
                        and len(ir.neighbor_ids(sub_id)) == 1
                        and abs(bond_ord.get((cid, sub_id), 1.0) - 1.0) <= 1e-4
                    ):
                        protected_tail_ids.append(sub_id)

        # 1b. Clean textbook 120-deg horizontal zigzag for classic acyclic C17 hydrocarbon side chains
        # (e.g. cholesterol isooctyl tail C20(Me)-C22-C23-C24-C25(Me)2) so C20-Me never clashes with C18-Me.
        c17_id = amap["C17"]
        c17_exos = sorted(n for n in ir.neighbor_ids(c17_id) if n not in core_ids)
        if len(c17_exos) == 1:
            c20_id = c17_exos[0]
            c20_air = ir.atom_by_id(c20_id)
            if (
                c20_air.element == "C"
                and abs(bond_ord.get((c17_id, c20_id), 1.0) - 1.0) <= 1e-4
                and not ir.has_non_closed_shell_features()
            ):
                # Collect entire acyclic substituent subtree rooted at c20_id
                tail_nodes: Set[str] = set()
                tail_queue = [c20_id]
                has_ring_or_non_c = False
                while tail_queue:
                    cur_t = tail_queue.pop(0)
                    if cur_t in tail_nodes:
                        has_ring_or_non_c = True
                        break
                    tail_nodes.add(cur_t)
                    if ir.atom_by_id(cur_t).element != "C":
                        has_ring_or_non_c = True
                        break
                    for nb_t in ir.neighbor_ids(cur_t):
                        if nb_t == c17_id:
                            continue
                        if nb_t in core_ids:
                            has_ring_or_non_c = True
                            break
                        if nb_t not in tail_nodes:
                            tail_queue.append(nb_t)
                    if has_ring_or_non_c:
                        break
                # Verify pure tree (edges == nodes - 1) and length >= 4 carbons (e.g. >= butyl / isooctyl)
                if not has_ring_or_non_c and len(tail_nodes) >= 4:
                    tail_edges = sum(
                        1
                        for u in tail_nodes
                        for v in ir.neighbor_ids(u)
                        if v in tail_nodes and u < v
                    )
                    if tail_edges == len(tail_nodes) - 1:
                        # Find longest path from c20_id inside tail_nodes
                        def _longest_chain(u: str, parent: str) -> List[str]:
                            children = [w for w in sorted(ir.neighbor_ids(u)) if w in tail_nodes and w != parent]
                            if not children:
                                return [u]
                            best: List[str] = []
                            for w in children:
                                cand = _longest_chain(w, u)
                                if len(cand) > len(best):
                                    best = cand
                            return [u] + best

                        main_chain = _longest_chain(c20_id, c17_id)
                        # Only handle clean aliphatic chains where every side branch off main_chain has <= 2 carbons
                        branch_ok = True
                        for m_idx, m_id in enumerate(main_chain):
                            prev_m = c17_id if m_idx == 0 else main_chain[m_idx - 1]
                            next_m = main_chain[m_idx + 1] if m_idx + 1 < len(main_chain) else None
                            side_nbs = [w for w in ir.neighbor_ids(m_id) if w in tail_nodes and w not in (prev_m, next_m)]
                            if len(side_nbs) > 2:
                                branch_ok = False
                                break
                            for s_nb in side_nbs:
                                sub_ch = _longest_chain(s_nb, m_id)
                                if len(sub_ch) > 2:
                                    branch_ok = False
                                    break
                            if not branch_ok:
                                break
                        if branch_ok and len(main_chain) >= 3:
                            # Place C17 -> C20 at -30 deg (outward right-up, clear of C18-Me at C13 -90 deg),
                            # then alternate +30 / -30 deg for a textbook 120-deg horizontal zigzag!
                            c17_xy = coords[c17_id]
                            ux0, uy0 = _uvec_deg(-30.0)
                            coords[c20_id] = (c17_xy[0] + ux0 * bond_len, c17_xy[1] + uy0 * bond_len)
                            # Re-verify C17 stereo display with updated C20 angle
                            if c17_id in truth_chiral:
                                t_tag17, t_nbrs17 = truth_chiral[c17_id]
                                dm17 = _verify_star_bond_dirs(c17_id, t_tag17, t_nbrs17, coords, [c20_id])
                                disp17 = dm17.get(c20_id, "")
                                bond_styles[(c17_id, c20_id)] = {"display": disp17, "b": c17_id, "e": c20_id}
                                for es in exocyclic_sites:
                                    if es.core_atom_id == c17_id and es.sub_atom_id == c20_id:
                                        es.sub_xy = coords[c20_id]
                                        es.dir_vec = (ux0, uy0)
                                        es.display = disp17

                            # Extract chiral ground truth for tail carbons (e.g. C20, C24)
                            tail_chiral = _extract_ground_truth_chiral(ir, tail_nodes)
                            step_degs = [-30.0]
                            for m_idx in range(1, len(main_chain)):
                                prev_id = main_chain[m_idx - 1]
                                cur_id = main_chain[m_idx]
                                deg_step = 30.0 if (m_idx % 2 == 1) else -30.0
                                step_degs.append(deg_step)
                                ux_s, uy_s = _uvec_deg(deg_step)
                                px_p, py_p = coords[prev_id]
                                coords[cur_id] = (px_p + ux_s * bond_len, py_p + uy_s * bond_len)
                                bond_styles[(prev_id, cur_id)] = {"display": "", "b": prev_id, "e": cur_id}

                            # Place side branches (e.g. C20-Me upward -90 deg, terminal gem-Me at 120 deg)
                            for m_idx, m_id in enumerate(main_chain):
                                prev_m = c17_id if m_idx == 0 else main_chain[m_idx - 1]
                                next_m = main_chain[m_idx + 1] if m_idx + 1 < len(main_chain) else None
                                side_nbs = sorted(w for w in ir.neighbor_ids(m_id) if w in tail_nodes and w not in (prev_m, next_m))
                                if not side_nbs:
                                    continue
                                # Outward 120-deg bisector of the zigzag vertex (peak -> -90 up, valley -> +90 down)
                                is_peak = (m_idx % 2 == 0)
                                bis_deg = -90.0 if is_peak else 90.0
                                if len(side_nbs) == 1:
                                    s_degs = [bis_deg]
                                else:
                                    s_degs = [bis_deg - 28.0, bis_deg + 28.0]
                                mx_p, my_p = coords[m_id]
                                for s_nb, s_deg in zip(side_nbs, s_degs):
                                    ux_b, uy_b = _uvec_deg(s_deg)
                                    coords[s_nb] = (mx_p + ux_b * bond_len, my_p + uy_b * bond_len)
                                    sub_children = [w for w in sorted(ir.neighbor_ids(s_nb)) if w in tail_nodes and w != m_id]
                                    for c_idx_s, c_nb in enumerate(sub_children):
                                        c_deg = s_deg + (60.0 if (is_peak == (c_idx_s == 0)) else -60.0)
                                        ux_c, uy_c = _uvec_deg(c_deg)
                                        coords[c_nb] = (coords[s_nb][0] + ux_c * bond_len, coords[s_nb][1] + uy_c * bond_len)
                                        bond_styles[(s_nb, c_nb)] = {"display": "", "b": s_nb, "e": c_nb}
                                # Verify chiral wedge/hash for branched chiral center (e.g. C20-Me)
                                s_disp_map: Dict[str, str] = {}
                                if m_id in tail_chiral:
                                    tt_m, tn_m = tail_chiral[m_id]
                                    s_disp_map = _verify_star_bond_dirs(m_id, tt_m, tn_m, coords, side_nbs)
                                for s_nb in side_nbs:
                                    disp_s = s_disp_map.get(s_nb, "")
                                    if bond_ord.get((m_id, s_nb), 1.0) > 1.25:
                                        disp_s = ""
                                    bond_styles[(m_id, s_nb)] = {"display": disp_s, "b": m_id, "e": s_nb}
                            protected_tail_ids.extend(sorted(tail_nodes))

        # 2. Emit explicit bridgehead H's (0.88 * bond_len) on chiral sp3 degree-3 junctions (C8, C9, C14, C5)
        for role, h_deg in _BRIDGEHEAD_H_ROLES:
            cid = amap[role]
            if cid not in truth_chiral:
                continue
            nbs = ir.neighbor_ids(cid)
            if len(nbs) != 3 or not all(n in core_ids for n in nbs):
                continue
            if any(abs(bond_ord.get((cid, n), 1.0) - 1.0) > 1e-4 for n in nbs):
                continue
            air = ir.atom_by_id(cid)
            if air.charge != 0 or air.radical != 0:
                continue
            imp_h = int(air.explicit_h) if air.explicit_h is not None else max(0, int(round(4.0 - bo_sum.get(cid, 3.0))))
            if imp_h != 1:
                continue

            h_id = f"__h_ster_{role}_{cid}"
            p_core = coords[cid]
            ux, uy = _uvec_deg(h_deg)
            coords[h_id] = (p_core[0] + ux * 0.88 * bond_len, p_core[1] + uy * 0.88 * bond_len)
            t_tag, t_nbrs = truth_chiral[cid]
            h_disp_map = _verify_star_bond_dirs(cid, t_tag, t_nbrs, coords, (), explicit_h_id=h_id)
            h_disp = h_disp_map.get(h_id, "")
            extra_display_h[h_id] = {"parent": cid, "display": h_disp}

        return LockedSubgraph(
            match=match,
            coords=coords,
            bond_styles=bond_styles,
            exocyclic_sites=exocyclic_sites,
            internal_atom_ids=set(core_ids),
            extra_display_h=extra_display_h,
            meta={
                "view": "default",
                "scaffold": "steroid",
                "protected_tail_ids": protected_tail_ids,
            },
        )

    def lift_3d(
        self,
        nodes: Dict[str, Dict[str, Any]],
        bonds: List[Dict[str, Any]],
        candidate_ring: List[str],
    ) -> Optional[Dict[str, Dict[str, Any]]]:
        return None
