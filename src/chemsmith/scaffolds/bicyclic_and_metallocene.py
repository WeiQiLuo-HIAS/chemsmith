"""Universal non-sugar organic scaffold plugins: norbornane and bicyclo[2.2.2]octane."""

from __future__ import annotations

from itertools import permutations
import math
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from rdkit import Chem
from rdkit.Geometry import Point3D

from ..core.ir import ChemIR, ir_to_rdkit
from .base import ExocyclicSite, LockedSubgraph, ScaffoldMatch
from .templates import BICYCLO_222, NORBORNANE

_NORB_BONDS: Tuple[Tuple[str, str], ...] = (
    ("C1", "C2"),
    ("C2", "C3"),
    ("C3", "C4"),
    ("C4", "C5"),
    ("C5", "C6"),
    ("C6", "C1"),
    ("C1", "C7"),
    ("C4", "C7"),
)

_NORB_OUTWARD: Dict[str, Tuple[float, float]] = {
    "C1": (-0.95, -0.31),
    "C2": (-0.64, +0.77),
    "C3": (+0.52, +0.85),
    "C4": (+0.95, -0.31),
    "C5": (+0.92, +0.39),
    "C6": (-0.42, +0.91),
    "C7": (0.00, -1.00),
}

_B222_BONDS: Tuple[Tuple[str, str], ...] = (
    ("C1", "C2"),
    ("C2", "C3"),
    ("C3", "C4"),
    ("C4", "C5"),
    ("C5", "C6"),
    ("C6", "C1"),
    ("C1", "C7"),
    ("C7", "C8"),
    ("C8", "C4"),
)

_B222_OUTWARD: Dict[str, Tuple[float, float]] = {
    "C1": (-0.99, +0.14),
    "C2": (-0.64, +0.77),
    "C3": (+0.52, +0.85),
    "C4": (+0.99, -0.14),
    "C5": (+0.92, +0.39),
    "C6": (-0.36, +0.93),
    "C7": (-0.60, -0.80),
    "C8": (+0.60, -0.80),
}

# True 3D right-handed Cartesian bicyclo[2.2.1]heptane cage matching ChemDraw's
# NORBORNANE perspective view (C1 left, C4 right, C7 apex +y, C2-C3 front +z, C6-C5 rear -z).
_NORB_3D: Dict[str, Tuple[float, float, float]] = {
    "C1": (-1.12, 0.00, 0.00),
    "C4": (+1.12, 0.00, 0.00),
    "C7": (0.00, +1.05, 0.00),
    "C2": (-0.77, -0.75, +1.10),
    "C3": (+0.77, -0.75, +1.10),
    "C6": (-0.77, -0.75, -1.10),
    "C5": (+0.77, -0.75, -1.10),
}

_NORB_RING_NBRS: Dict[str, Tuple[str, ...]] = {
    "C1": ("C2", "C6", "C7"),
    "C4": ("C3", "C5", "C7"),
    "C2": ("C1", "C3"),
    "C3": ("C2", "C4"),
    "C5": ("C4", "C6"),
    "C6": ("C5", "C1"),
    "C7": ("C1", "C4"),
}

# Canonical ChemDraw 2D perspective exo/endo substituent unit vectors (screen x-right, y-down)
_NORB_2D_EXO_ENDO: Dict[str, Tuple[Tuple[float, float], Tuple[float, float]]] = {
    "C2": ((-0.9135, -0.4067), (0.0000, +1.0000)),   # exo: -156 deg (up-left), endo: +90 deg (down)
    "C3": ((+0.9962, +0.0872), (0.0000, +1.0000)),   # exo: +5 deg (right, clear of C5), endo: +90 deg (down)
    "C5": ((+0.9135, -0.4067), (+0.1736, +0.9848)),  # exo: -24 deg (up-right), endo: +80 deg (down)
    "C6": ((-0.9135, -0.4067), (0.0000, +1.0000)),   # exo: -156 deg (up-left), endo: +90 deg (down)
}


def _v3_sub(
    a: Tuple[float, float, float], b: Tuple[float, float, float]
) -> Tuple[float, float, float]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _v3_add(
    a: Tuple[float, float, float], b: Tuple[float, float, float]
) -> Tuple[float, float, float]:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _v3_scale(v: Tuple[float, float, float], s: float) -> Tuple[float, float, float]:
    return (v[0] * s, v[1] * s, v[2] * s)


def _v3_norm(v: Tuple[float, float, float]) -> Tuple[float, float, float]:
    ln = math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    if ln < 1e-12:
        return (0.0, 1.0, 0.0)
    return (v[0] / ln, v[1] / ln, v[2] / ln)


def _v3_cross(
    a: Tuple[float, float, float], b: Tuple[float, float, float]
) -> Tuple[float, float, float]:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _norb_3d_exo_endo(
    role: str,
    mirror_x: float = 1.0,
) -> Tuple[Tuple[float, float, float], Tuple[float, float, float]]:
    """Exact tetrahedral (u_exo, u_endo) unit vectors on C2/C3/C5/C6 in _NORB_3D."""
    n1, n2 = _NORB_RING_NBRS[role]
    p = _NORB_3D[role]
    u1 = _v3_norm(_v3_sub(_NORB_3D[n1], p))
    u2 = _v3_norm(_v3_sub(_NORB_3D[n2], p))
    bis = _v3_norm((-u1[0] - u2[0], -u1[1] - u2[1], -u1[2] - u2[2]))
    nrm = _v3_norm(_v3_cross(u1, u2))
    if nrm[1] < 0.0:
        nrm = (-nrm[0], -nrm[1], -nrm[2])
    c = math.cos(math.radians(54.73561))
    s = math.sin(math.radians(54.73561))
    u_exo = _v3_norm((bis[0] * c + nrm[0] * s, bis[1] * c + nrm[1] * s, bis[2] * c + nrm[2] * s))
    u_endo = _v3_norm((bis[0] * c - nrm[0] * s, bis[1] * c - nrm[1] * s, bis[2] * c - nrm[2] * s))
    if mirror_x < 0.0:
        u_exo = (-u_exo[0], u_exo[1], u_exo[2])
        u_endo = (-u_endo[0], u_endo[1], u_endo[2])
    return u_exo, u_endo


def _norb_3d_bridgehead_vec(role: str, mirror_x: float = 1.0) -> Tuple[float, float, float]:
    base = (-1.0, 0.15, 0.0) if role == "C1" else (+1.0, 0.15, 0.0)
    u = _v3_norm(base)
    return (mirror_x * u[0], u[1], u[2])


def _chiral_tag_from_3d_star(
    center: Tuple[float, float, float],
    nbr_order: Sequence[str],
    nbr_pos: Dict[str, Tuple[float, float, float]],
    implicit_h: Optional[Tuple[float, float, float]] = None,
) -> Chem.ChiralType:
    """Compute exact RDKit ChiralTag from a 3D tetrahedral star."""
    rw = Chem.RWMol()
    c_idx = rw.AddAtom(Chem.Atom(6))
    pos: Dict[int, Tuple[float, float, float]] = {c_idx: center}
    distinct_z = (9, 17, 35, 53)
    for k, nid in enumerate(nbr_order):
        if nid not in nbr_pos:
            return Chem.ChiralType.CHI_UNSPECIFIED
        ni = rw.AddAtom(Chem.Atom(distinct_z[k % 4]))
        rw.AddBond(c_idx, ni, Chem.BondType.SINGLE)
        pos[ni] = nbr_pos[nid]
    if len(nbr_order) == 3 and implicit_h is not None:
        hi = rw.AddAtom(Chem.Atom(1))
        rw.AddBond(c_idx, hi, Chem.BondType.SINGLE)
        pos[hi] = implicit_h
    mol = rw.GetMol()
    conf = Chem.Conformer(mol.GetNumAtoms())
    for k, pt in pos.items():
        conf.SetAtomPosition(k, Point3D(*pt))
    mol.AddConformer(conf, assignId=True)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    return mol.GetAtomWithIdx(c_idx).GetChiralTag()


def _norb_orientation_bh_compatible(
    amap: Dict[str, str],
    core_ids: Set[str],
    truth_chiral: Dict[str, Tuple[Chem.ChiralType, List[str]]],
) -> bool:
    """Return True if this 3D orientation matches every chiral bridgehead (C1/C4) in truth_chiral."""
    id_to_role = {v: k for k, v in amap.items()}
    for bh_role in ("C1", "C4"):
        cid = amap[bh_role]
        if cid not in truth_chiral:
            continue
        t_tag, t_nbrs = truth_chiral[cid]
        c3 = _NORB_3D[bh_role]
        u_bh = _norb_3d_bridgehead_vec(bh_role)
        nbr_pos: Dict[str, Tuple[float, float, float]] = {}
        exo_list: List[str] = []
        for nid in t_nbrs:
            if nid in core_ids and nid in id_to_role:
                nbr_pos[nid] = _NORB_3D[id_to_role[nid]]
            else:
                exo_list.append(nid)
        if len(exo_list) == 1:
            nbr_pos[exo_list[0]] = _v3_add(c3, _v3_scale(u_bh, 1.4))
            imp_h = None
        elif len(exo_list) == 0:
            imp_h = _v3_add(c3, _v3_scale(u_bh, 1.09))
        else:
            continue
        got_tag = _chiral_tag_from_3d_star(c3, t_nbrs, nbr_pos, implicit_h=imp_h)
        if got_tag != t_tag:
            return False
    return True


def _norb_classify_exo_endo(
    amap: Dict[str, str],
    core_ids: Set[str],
    truth_chiral: Dict[str, Tuple[Chem.ChiralType, List[str]]],
) -> Dict[str, str]:
    """Map each chiral C2/C3/C5/C6 exocyclic substituent id to 'exo' or 'endo' from true 3D parity."""
    id_to_role = {v: k for k, v in amap.items()}
    sub_kind: Dict[str, str] = {}
    for role in ("C2", "C3", "C5", "C6"):
        cid = amap[role]
        if cid not in truth_chiral:
            continue
        t_tag, t_nbrs = truth_chiral[cid]
        c3 = _NORB_3D[role]
        u_exo, u_endo = _norb_3d_exo_endo(role)
        base_pos: Dict[str, Tuple[float, float, float]] = {}
        exo_nbs: List[str] = []
        for nid in t_nbrs:
            if nid in core_ids and nid in id_to_role:
                base_pos[nid] = _NORB_3D[id_to_role[nid]]
            else:
                exo_nbs.append(nid)
        if len(exo_nbs) == 1:
            s0 = exo_nbs[0]
            p_exo = dict(base_pos)
            p_exo[s0] = _v3_add(c3, _v3_scale(u_exo, 1.4))
            if _chiral_tag_from_3d_star(c3, t_nbrs, p_exo, implicit_h=_v3_add(c3, _v3_scale(u_endo, 1.09))) == t_tag:
                sub_kind[s0] = "exo"
            else:
                p_endo = dict(base_pos)
                p_endo[s0] = _v3_add(c3, _v3_scale(u_endo, 1.4))
                if _chiral_tag_from_3d_star(c3, t_nbrs, p_endo, implicit_h=_v3_add(c3, _v3_scale(u_exo, 1.09))) == t_tag:
                    sub_kind[s0] = "endo"
        elif len(exo_nbs) == 2:
            s0, s1 = exo_nbs[0], exo_nbs[1]
            p_a = dict(base_pos)
            p_a[s0] = _v3_add(c3, _v3_scale(u_exo, 1.4))
            p_a[s1] = _v3_add(c3, _v3_scale(u_endo, 1.4))
            if _chiral_tag_from_3d_star(c3, t_nbrs, p_a) == t_tag:
                sub_kind[s0] = "exo"
                sub_kind[s1] = "endo"
            else:
                p_b = dict(base_pos)
                p_b[s0] = _v3_add(c3, _v3_scale(u_endo, 1.4))
                p_b[s1] = _v3_add(c3, _v3_scale(u_exo, 1.4))
                if _chiral_tag_from_3d_star(c3, t_nbrs, p_b) == t_tag:
                    sub_kind[s0] = "endo"
                    sub_kind[s1] = "exo"
    return sub_kind


def _fit_2d_similarity(
    src_pts: Sequence[Tuple[float, float]],
    dst_pts: Sequence[Tuple[float, float]],
) -> Tuple[float, float, Tuple[float, float, float, float]]:
    """Proper 2D similarity (scale s > 0, det(R)=+1) mapping src -> dst.

    Returns (norm_rmsd, scale, (cos_t, sin_t, tx, ty)) where:
        dst ~= s * [[cos_t, -sin_t], [sin_t, cos_t]] @ src + (tx, ty)
    """
    n = len(src_pts)
    mx = sum(p[0] for p in src_pts) / n
    my = sum(p[1] for p in src_pts) / n
    qx = sum(p[0] for p in dst_pts) / n
    qy = sum(p[1] for p in dst_pts) / n
    src_c = [(p[0] - mx, p[1] - my) for p in src_pts]
    dst_c = [(p[0] - qx, p[1] - qy) for p in dst_pts]
    ss_src = sum(x * x + y * y for x, y in src_c)
    if ss_src < 1e-12:
        return 1e9, 1.0, (1.0, 0.0, 0.0, 0.0)
    a = sum(sx * dx + sy * dy for (sx, sy), (dx, dy) in zip(src_c, dst_c))
    b = sum(sx * dy - sy * dx for (sx, sy), (dx, dy) in zip(src_c, dst_c))
    hyp = math.hypot(a, b)
    if hyp < 1e-12:
        return 1e9, 1.0, (1.0, 0.0, 0.0, 0.0)
    cos_t = a / hyp
    sin_t = b / hyp
    scale = hyp / ss_src
    if scale < 1e-6:
        return 1e9, 1.0, (1.0, 0.0, 0.0, 0.0)
    err2 = 0.0
    for (sx, sy), (dx, dy) in zip(src_c, dst_c):
        px = scale * (cos_t * sx - sin_t * sy)
        py = scale * (sin_t * sx + cos_t * sy)
        err2 += (px - dx) ** 2 + (py - dy) ** 2
    norm_rmsd = math.sqrt(err2 / n) / scale
    tx = qx - scale * (cos_t * mx - sin_t * my)
    ty = qy - scale * (sin_t * mx + cos_t * my)
    return norm_rmsd, scale, (cos_t, sin_t, tx, ty)


def _seg_intersect_strict(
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


def _build_cov_graph(
    ir: ChemIR,
) -> Tuple[Dict[str, str], Dict[str, List[str]], Dict[Tuple[str, str], float]]:
    elem_map: Dict[str, str] = {a.id: a.element for a in ir.atoms}
    adj: Dict[str, List[str]] = {a.id: [] for a in ir.atoms}
    bond_ord: Dict[Tuple[str, str], float] = {}
    for b in ir.bonds:
        if b.kind != "covalent":
            continue
        adj.setdefault(b.a, []).append(b.b)
        adj.setdefault(b.b, []).append(b.a)
        ov = float(b.order or 1.0)
        bond_ord[(b.a, b.b)] = ov
        bond_ord[(b.b, b.a)] = ov
    return elem_map, adj, bond_ord


def _has_external_bridge_between_core(
    core_ids: Set[str],
    adj: Dict[str, List[str]],
) -> bool:
    """Return True if any non-core path connects two distinct atoms of core_ids (e.g. fused or larger cage)."""
    visited_ext: Set[str] = set()
    for cid in core_ids:
        for nb in adj.get(cid, ()):
            if nb in core_ids or nb in visited_ext:
                continue
            comp: Set[str] = set()
            touched_core: Set[str] = {cid}
            q = [nb]
            while q:
                cur = q.pop()
                if cur in comp:
                    continue
                comp.add(cur)
                for nxt in adj.get(cur, ()):
                    if nxt in core_ids:
                        touched_core.add(nxt)
                    elif nxt not in comp:
                        q.append(nxt)
            visited_ext |= comp
            if len(touched_core) >= 2:
                return True
    return False


def _ext_branch_score(
    cid: str,
    core_ids: Set[str],
    adj: Dict[str, List[str]],
    elem_map: Dict[str, str],
) -> Tuple[int, int, int, int]:
    """Score substitution weight on a core atom: (is_sub, max_branch_size, has_hetero, exo_count)."""
    exos = [n for n in adj.get(cid, ()) if n not in core_ids]
    if not exos:
        return (0, 0, 0, 0)
    max_sz = 0
    has_het = 0
    for nb in exos:
        if elem_map.get(nb, "C") != "C":
            has_het = 1
        seen: Set[str] = {cid, nb}
        q = [nb]
        sz = 0
        while q and sz < 64:
            cur = q.pop()
            sz += 1
            for nxt in adj.get(cur, ()):
                if nxt not in seen and nxt not in core_ids:
                    seen.add(nxt)
                    q.append(nxt)
        if sz > max_sz:
            max_sz = sz
    return (1, max_sz, has_het, len(exos))


def _resolve_star_wedge_display(
    cid: str,
    truth_tag: Chem.ChiralType,
    truth_nbr_order: List[str],
    coords: Dict[str, Tuple[float, float]],
    target_ids: List[str],
) -> Dict[str, str]:
    """Verify exact WedgeBegin/WedgedHashBegin on target bond(s) via RDKit 2D star parity."""
    if truth_tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        return {}
    if not target_ids or any(n not in coords for n in truth_nbr_order):
        return {}

    distinct_z = [9, 17, 35, 53]
    cx, cy = coords[cid]

    def _test_assign(assign: Dict[str, Chem.BondDir]) -> bool:
        rw = Chem.RWMol()
        c_idx = rw.AddAtom(Chem.Atom(6))
        nbr_idx_map: Dict[str, int] = {}
        for k, nid in enumerate(truth_nbr_order):
            ni = rw.AddAtom(Chem.Atom(distinct_z[k % 4]))
            rw.AddBond(c_idx, ni, Chem.BondType.SINGLE)
            nbr_idx_map[nid] = ni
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
        return mol.GetAtomWithIdx(c_idx).GetChiralTag() == truth_tag

    if len(target_ids) == 1:
        t0 = target_ids[0]
        if _test_assign({t0: Chem.BondDir.BEGINWEDGE}):
            return {t0: "WedgeBegin"}
        if _test_assign({t0: Chem.BondDir.BEGINDASH}):
            return {t0: "WedgedHashBegin"}
    elif len(target_ids) == 2:
        t0, t1 = target_ids[0], target_ids[1]
        if _test_assign({t0: Chem.BondDir.BEGINWEDGE, t1: Chem.BondDir.BEGINDASH}):
            return {t0: "WedgeBegin", t1: "WedgedHashBegin"}
        if _test_assign({t0: Chem.BondDir.BEGINDASH, t1: Chem.BondDir.BEGINWEDGE}):
            return {t0: "WedgedHashBegin", t1: "WedgeBegin"}
    return {}


def _extract_truth_chiral(
    ir: ChemIR,
    core_ids: Set[str],
) -> Dict[str, Tuple[Chem.ChiralType, List[str]]]:
    truth_chiral: Dict[str, Tuple[Chem.ChiralType, List[str]]] = {}
    if ir.has_non_closed_shell_features():
        return truth_chiral
    try:
        mol_t, id_to_idx_t = ir_to_rdkit(ir)
        idx_to_id_t = {v: k for k, v in id_to_idx_t.items()}
        true_chiral_idx = {
            idx
            for idx, _ in Chem.FindMolChiralCenters(mol_t, force=True, includeUnassigned=False)
        }
        for cid in core_ids:
            if cid in id_to_idx_t:
                cidx = id_to_idx_t[cid]
                if cidx not in true_chiral_idx:
                    continue
                at = mol_t.GetAtomWithIdx(cidx)
                tag = at.GetChiralTag()
                if tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
                    nbrs = [idx_to_id_t[b.GetOtherAtom(at).GetIdx()] for b in at.GetBonds()]
                    truth_chiral[cid] = (tag, nbrs)
    except Exception:
        pass
    return truth_chiral


def _layout_bicyclic_cage(
    *,
    ir: ChemIR,
    match: ScaffoldMatch,
    unit_xy: Dict[str, Tuple[float, float]],
    cage_bonds: Tuple[Tuple[str, str], ...],
    outward_map: Dict[str, Tuple[float, float]],
    role_order: Tuple[str, ...],
    crossing_pair_roles: Tuple[Tuple[str, str], Tuple[str, str]],
    scaffold_name: str,
    bond_len: float = 25.2,
    plain_3d_roles: Optional[Set[str]] = None,
    sub_exo_endo: Optional[Dict[str, str]] = None,
    exo_endo_2d_map: Optional[Dict[str, Tuple[Tuple[float, float], Tuple[float, float]]]] = None,
) -> LockedSubgraph:
    amap = match.atom_map
    core_ids = set(match.core_atom_ids)
    p3d_roles: Set[str] = set(plain_3d_roles or ())
    exo_endo_map = sub_exo_endo or {}
    dir_2d_map = exo_endo_2d_map or {}

    coords: Dict[str, Tuple[float, float]] = {
        amap[role]: (xy[0] * bond_len, xy[1] * bond_len)
        for role, xy in unit_xy.items()
    }
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = {}
    cage_bond_ids: List[Tuple[str, str]] = []
    for r_u, r_v in cage_bonds:
        u_id, v_id = amap[r_u], amap[r_v]
        cage_bond_ids.append((u_id, v_id))
        bond_styles[(u_id, v_id)] = {"display": "", "b": u_id, "e": v_id}

    front_roles, rear_roles = crossing_pair_roles
    front_k = (amap[front_roles[0]], amap[front_roles[1]])
    rear_k = (amap[rear_roles[0]], amap[rear_roles[1]])
    extra_crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]] = [(front_k, rear_k)]
    z_overrides: Dict[Tuple[str, str], int] = {front_k: 5, rear_k: -5}

    truth_chiral = _extract_truth_chiral(ir, core_ids)
    exocyclic_sites: List[ExocyclicSite] = []
    placed_exo_pts: List[Tuple[float, float]] = []

    def _pick_clear_angle(
        cid: str,
        base_ang_rad: float,
        deltas_deg: Sequence[float],
    ) -> Tuple[float, List[Tuple[str, str]]]:
        px, py = coords[cid]
        best_score = (-1e9, -1e9, -1e9)
        best_ang = base_ang_rad
        best_hits: List[Tuple[str, str]] = []
        for d_deg in deltas_deg:
            ang = base_ang_rad + math.radians(d_deg)
            ex_pt = (px + math.cos(ang) * bond_len, py + math.sin(ang) * bond_len)
            hits = [
                (u, v)
                for u, v in cage_bond_ids
                if cid not in (u, v) and _seg_intersect_strict((px, py), ex_pt, coords[u], coords[v])
            ]
            clr_core = min(
                (math.hypot(ex_pt[0] - coords[o][0], ex_pt[1] - coords[o][1]) for o in core_ids if o != cid),
                default=2.0 * bond_len,
            )
            clr_prev = min(
                (math.hypot(ex_pt[0] - p[0], ex_pt[1] - p[1]) for p in placed_exo_pts),
                default=2.0 * bond_len,
            )
            min_clr = min(clr_core, clr_prev)
            if not hits and min_clr >= 0.65 * bond_len:
                return ang, []
            sc = (-len(hits), min(min_clr / bond_len, 1.0), -abs(d_deg))
            if sc > best_score:
                best_score = sc
                best_ang = ang
                best_hits = hits
        return best_ang, best_hits

    for role in role_order:
        cid = amap[role]
        exo_nbs = sorted(n for n in ir.neighbor_ids(cid) if n not in core_ids)
        if not exo_nbs:
            # Pure ChemDraw 3D perspective cage: NEVER add fake wedge/hash on bridgehead bonds C1-C7 / C4-C7!
            continue

        p_core = coords[cid]
        ux0, uy0 = outward_map[role]
        base_ang = math.atan2(uy0, ux0)

        # True 3D perspective exo/endo directional placement for norbornane C2/C3/C5/C6
        if role in dir_2d_map and any(s in exo_endo_map for s in exo_nbs):
            exo_v, endo_v = dir_2d_map[role]
            chosen: List[Tuple[str, float, List[Tuple[str, str]]]] = []
            for sub_id in exo_nbs:
                knd = exo_endo_map.get(sub_id, "exo")
                dv = endo_v if knd == "endo" else exo_v
                target_ang = math.atan2(dv[1], dv[0])
                ang, hits = _pick_clear_angle(cid, target_ang, (0.0, 8.0, -8.0, 15.0, -15.0))
                chosen.append((sub_id, ang, hits))
        elif len(exo_nbs) == 1:
            ang, hits = _pick_clear_angle(
                cid,
                base_ang,
                (0.0, 15.0, -15.0, 30.0, -30.0, 45.0, -45.0, 60.0, -60.0, 90.0, -90.0, 120.0, -120.0),
            )
            chosen = [(exo_nbs[0], ang, hits)]
        else:
            best_pair = None
            for spread in (30.0, 36.0, 44.0):
                a1, h1 = _pick_clear_angle(cid, base_ang - math.radians(spread), (0.0, -15.0, 15.0))
                a2, h2 = _pick_clear_angle(cid, base_ang + math.radians(spread), (0.0, 15.0, -15.0))
                if not h1 and not h2:
                    best_pair = [(exo_nbs[0], a1, h1), (exo_nbs[1], a2, h2)]
                    break
                if best_pair is None:
                    best_pair = [(exo_nbs[0], a1, h1), (exo_nbs[1], a2, h2)]
            assert best_pair is not None
            chosen = best_pair
            for extra_sub in exo_nbs[2:]:
                ae, he = _pick_clear_angle(cid, base_ang, (0.0, 60.0, -60.0, 120.0, -120.0))
                chosen.append((extra_sub, ae, he))

        for sub_id, ang, hits in chosen:
            ux, uy = math.cos(ang), math.sin(ang)
            p_sub = (p_core[0] + ux * bond_len, p_core[1] + uy * bond_len)
            coords[sub_id] = p_sub
            placed_exo_pts.append(p_sub)
            for h_u, h_v in hits:
                extra_crossing_pairs.append(((cid, sub_id), (h_u, h_v)))
                z_overrides[(cid, sub_id)] = 5
                z_overrides.setdefault((h_u, h_v), -5)

        disp_map: Dict[str, str] = {}
        if cid in truth_chiral and role not in p3d_roles:
            t_tag, t_nbrs = truth_chiral[cid]
            disp_map = _resolve_star_wedge_display(cid, t_tag, t_nbrs, coords, [c[0] for c in chosen])

        for sub_id, ang, _ in chosen:
            ux, uy = math.cos(ang), math.sin(ang)
            disp = disp_map.get(sub_id, "")
            bond_styles[(cid, sub_id)] = {"display": disp, "b": cid, "e": sub_id}
            is_up_flag: Optional[bool] = None
            if sub_id in exo_endo_map:
                is_up_flag = (exo_endo_map[sub_id] == "exo")
            exocyclic_sites.append(
                ExocyclicSite(
                    core_atom_id=cid,
                    sub_atom_id=sub_id,
                    core_xy=p_core,
                    sub_xy=coords[sub_id],
                    dir_vec=(ux, uy),
                    length_bl=1.0,
                    is_up=is_up_flag,
                    display=disp,
                )
            )

    return LockedSubgraph(
        match=match,
        coords=coords,
        bond_styles=bond_styles,
        exocyclic_sites=exocyclic_sites,
        extra_crossing_pairs=extra_crossing_pairs,
        internal_atom_ids=set(core_ids),
        z_overrides=z_overrides,
        meta={"view": "default", "scaffold": scaffold_name},
    )


class NorbornanePlugin:
    """Classic ChemDraw bicyclo[2.2.1]heptane (norbornane / norbornene / camphor) scaffold plugin."""

    name = "norbornane"
    priority = 38

    def match(self, ir: ChemIR) -> List[ScaffoldMatch]:
        matches: List[ScaffoldMatch] = []
        claimed: Set[str] = set()
        elem_map, adj, bond_ord = _build_cov_graph(ir)

        # Bridgehead candidates: carbon with >=3 covalent neighbors, all incident covalent bonds single
        bh_cands = sorted(
            a.id
            for a in ir.atoms
            if a.element == "C"
            and len(adj.get(a.id, ())) >= 3
            and all(abs(bond_ord.get((a.id, nb), 1.0) - 1.0) <= 1e-4 for nb in adj.get(a.id, ()))
        )

        seen_cores: Set[frozenset[str]] = set()
        for idx_i in range(len(bh_cands)):
            bh_a = bh_cands[idx_i]
            if bh_a in claimed:
                continue
            nbs_a = set(adj.get(bh_a, ()))
            for idx_j in range(idx_i + 1, len(bh_cands)):
                bh_b = bh_cands[idx_j]
                if bh_b in claimed or bh_b in nbs_a:
                    continue
                nbs_b = set(adj.get(bh_b, ()))
                # 1-atom apex bridge C7: common neighbor of bh_a and bh_b
                c7_cands = sorted(
                    c for c in (nbs_a & nbs_b)
                    if c not in claimed and elem_map.get(c) in ("C", "O", "N")
                )
                if not c7_cands:
                    continue

                # 2-atom bridges: (u in nbs_a, v in nbs_b) with edge (u, v) and u != v
                two_bridges: List[Tuple[str, str]] = []
                for u in sorted(nbs_a):
                    if u in claimed or u == bh_b or elem_map.get(u) not in ("C", "O", "N", "S"):
                        continue
                    for v in sorted(adj.get(u, ())):
                        if (
                            v in nbs_b
                            and v != bh_a
                            and v != u
                            and v not in claimed
                            and elem_map.get(v) in ("C", "O", "N", "S")
                        ):
                            two_bridges.append((u, v))
                if len(two_bridges) < 2:
                    continue

                found_core = False
                for c7 in c7_cands:
                    for b_i in range(len(two_bridges)):
                        u1, v1 = two_bridges[b_i]
                        if c7 in (u1, v1):
                            continue
                        for b_j in range(b_i + 1, len(two_bridges)):
                            u2, v2 = two_bridges[b_j]
                            if c7 in (u2, v2) or ({u1, v1} & {u2, v2}):
                                continue
                            core_ids = {bh_a, bh_b, c7, u1, v1, u2, v2}
                            if len(core_ids) != 7 or (core_ids & claimed):
                                continue
                            ckey = frozenset(core_ids)
                            if ckey in seen_cores:
                                continue
                            # Exact induced bicyclo[2.2.1] graph: 7 atoms, exactly 8 covalent bonds, no aromatic bonds
                            induced_bonds = [
                                b for b in ir.bonds
                                if b.kind == "covalent" and b.a in core_ids and b.b in core_ids
                            ]
                            if len(induced_bonds) != 8:
                                continue
                            if any(abs(float(b.order or 1.0) - 1.5) < 0.1 for b in induced_bonds):
                                continue
                            # Reject fused/larger polycyclic cages (e.g. adamantane, benzonorbornadiene, tricycles)
                            if _has_external_bridge_between_core(core_ids, adj):
                                continue

                            seen_cores.add(ckey)
                            ext_sc = {u: _ext_branch_score(u, core_ids, adj, elem_map) for u in core_ids}
                            truth_chiral = _extract_truth_chiral(ir, core_ids)

                            # Canonicalize over (bh_a/bh_b swap) x (front/rear 2-atom bridge swap):
                            # FIRST require true 3D bridgehead chirality compatibility on (C1, C4),
                            # then keep substituents and C=C double bonds on unobstructed front (C2, C3)!
                            best_key = None
                            best_amap: Optional[Dict[str, str]] = None
                            orientations = [
                                (bh_a, bh_b, u1, v1, u2, v2),
                                (bh_a, bh_b, u2, v2, u1, v1),
                                (bh_b, bh_a, v1, u1, v2, u2),
                                (bh_b, bh_a, v2, u2, v1, u1),
                            ]
                            for c1, c4, c2, c3, c6, c5 in orientations:
                                cand_amap = {
                                    "C1": c1,
                                    "C2": c2,
                                    "C3": c3,
                                    "C4": c4,
                                    "C5": c5,
                                    "C6": c6,
                                    "C7": c7,
                                }
                                bh_ok = 1 if _norb_orientation_bh_compatible(cand_amap, core_ids, truth_chiral) else 0
                                rear_sub = ext_sc[c5][0] + ext_sc[c6][0]
                                front_sub = ext_sc[c2][0] + ext_sc[c3][0]
                                front_unsat = 1 if bond_ord.get((c2, c3), 1.0) >= 1.8 else 0
                                rear_unsat = 1 if bond_ord.get((c5, c6), 1.0) >= 1.8 else 0
                                key = (
                                    bh_ok,
                                    -rear_sub,
                                    -rear_unsat,
                                    front_unsat,
                                    front_sub,
                                    ext_sc[c2],
                                    ext_sc[c3],
                                    ext_sc[c1],
                                    ext_sc[c4],
                                    tuple(-ord(ch) for ch in f"{c1}|{c2}|{c3}|{c4}"),
                                )
                                if best_key is None or key > best_key:
                                    best_key = key
                                    best_amap = cand_amap
                            assert best_amap is not None
                            claimed |= core_ids
                            matches.append(
                                ScaffoldMatch(
                                    plugin_name=self.name,
                                    core_atom_ids=core_ids,
                                    atom_map=best_amap,
                                    params={"auto_matched": True},
                                    match_id=f"norb_{len(matches) + 1}",
                                )
                            )
                            found_core = True
                            break
                        if found_core:
                            break
                    if found_core:
                        break
        return matches

    def layout_2d(
        self,
        ir: ChemIR,
        match: ScaffoldMatch,
        bond_len: float = 25.2,
        options: Optional[Dict[str, Any]] = None,
    ) -> LockedSubgraph:
        core_ids = set(match.core_atom_ids)
        truth_chiral = _extract_truth_chiral(ir, core_ids)
        sub_exo_endo = _norb_classify_exo_endo(match.atom_map, core_ids, truth_chiral)
        return _layout_bicyclic_cage(
            ir=ir,
            match=match,
            unit_xy=NORBORNANE.coords,
            cage_bonds=_NORB_BONDS,
            outward_map=_NORB_OUTWARD,
            role_order=NORBORNANE.role_order,
            crossing_pair_roles=(("C3", "C4"), ("C5", "C6")),
            scaffold_name="norbornane",
            bond_len=bond_len,
            plain_3d_roles={"C1", "C2", "C3", "C4", "C5", "C6"},
            sub_exo_endo=sub_exo_endo,
            exo_endo_2d_map=_NORB_2D_EXO_ENDO,
        )

    def lift_3d(
        self,
        nodes: Dict[str, Dict[str, Any]],
        bonds: List[Dict[str, Any]],
        candidate_ring: List[str],
    ) -> Optional[Dict[str, Dict[str, Any]]]:
        """Lift a 2D ChemDraw perspective bicyclo[2.2.1]heptane cage to exact 3D stars.

        Pure disk-coordinate geometry (zero metadata hacks): fits the 7-atom cage via
        proper 2D similarity to NORBORNANE.coords (or horizontal mirror), then builds
        exact 3D tetrahedral stars for bridgeheads C1/C4 and plain-solid exo/endo C2/C3/C5/C6.
        """
        cage_set = set(candidate_ring)
        if len(cage_set) != 7:
            return None
        if any(nid not in nodes for nid in cage_set):
            return None

        # Build covalent adjacency and incident bond metadata
        cov_adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
        cage_adj: Dict[str, List[str]] = {nid: [] for nid in cage_set}
        bond_meta: Dict[Tuple[str, str], Dict[str, Any]] = {}
        cage_bond_count = 0
        for b in bonds:
            bk = str(b.get("kind", "covalent") or "covalent").lower()
            if bk != "covalent":
                continue
            u, v = b["b"], b["e"]
            if u in cov_adj and v in cov_adj:
                cov_adj[u].append(v)
                cov_adj[v].append(u)
                bond_meta[(u, v)] = b
                bond_meta[(v, u)] = b
                if u in cage_set and v in cage_set:
                    cage_adj[u].append(v)
                    cage_adj[v].append(u)
                    cage_bond_count += 1
        if cage_bond_count != 8:
            return None

        bhs = sorted(nid for nid in cage_set if len(cage_adj[nid]) == 3)
        if len(bhs) != 2:
            return None
        bh_a, bh_b = bhs
        if bh_b in cage_adj[bh_a]:
            return None
        na, nb = set(cage_adj[bh_a]), set(cage_adj[bh_b])
        c7_list = sorted(na & nb)
        if len(c7_list) != 1:
            return None
        c7 = c7_list[0]
        if len(cage_adj[c7]) != 2:
            return None

        # Extract the two disjoint 2-atom bridges (u_i adj bh_a, v_i adj bh_b)
        two_bridges: List[Tuple[str, str]] = []
        for u in sorted(na - {c7}):
            if len(cage_adj[u]) != 2:
                return None
            v_list = [w for w in cage_adj[u] if w != bh_a]
            if len(v_list) != 1 or v_list[0] not in (nb - {c7}):
                return None
            two_bridges.append((u, v_list[0]))
        if len(two_bridges) != 2:
            return None
        (u1, v1), (u2, v2) = two_bridges
        if {u1, v1} & {u2, v2}:
            return None

        # Fit 4 candidate labelings against NORBORNANE.coords (and mirror) via proper 2D similarity
        roles = NORBORNANE.role_order
        tmpl_std = [NORBORNANE.coords[r] for r in roles]
        tmpl_mir = [(-NORBORNANE.coords[r][0], NORBORNANE.coords[r][1]) for r in roles]
        orientations = [
            (bh_a, bh_b, u1, v1, u2, v2),
            (bh_a, bh_b, u2, v2, u1, v1),
            (bh_b, bh_a, v1, u1, v2, u2),
            (bh_b, bh_a, v2, u2, v1, u1),
        ]

        best_rmsd = 1e9
        best_rmap: Optional[Dict[str, str]] = None
        best_rot: Tuple[float, float, float, float] = (1.0, 0.0, 0.0, 0.0)
        best_mirror = False

        for is_mir, tmpl_pts in ((False, tmpl_std), (True, tmpl_mir)):
            for c1, c4, c2, c3, c6, c5 in orientations:
                rmap = {"C1": c1, "C2": c2, "C3": c3, "C4": c4, "C5": c5, "C6": c6, "C7": c7}
                disk_pts = [(nodes[rmap[r]]["x"], nodes[rmap[r]]["y"]) for r in roles]
                rmsd, _sc, xf = _fit_2d_similarity(tmpl_pts, disk_pts)
                if rmsd < best_rmsd:
                    best_rmsd = rmsd
                    best_rmap = rmap
                    best_rot = xf
                    best_mirror = is_mir

        if best_rmap is None or best_rmsd > 0.24:
            return None

        cos_t, sin_t, _, _ = best_rot
        mx = -1.0 if best_mirror else 1.0
        p3: Dict[str, Tuple[float, float, float]] = {
            r: (mx * xyz[0], xyz[1], xyz[2]) for r, xyz in _NORB_3D.items()
        }
        id_to_role = {v: k for k, v in best_rmap.items()}

        def _all_single(nid: str) -> bool:
            return all(
                abs(float(bond_meta[(nid, nb)].get("order", 1.0)) - 1.0) <= 1e-4
                for nb in cov_adj.get(nid, ())
                if (nid, nb) in bond_meta
            )

        _stereo_disps = {
            "wedgebegin",
            "wedgedhashbegin",
            "wedgeend",
            "wedgedhashend",
            "hash",
            "wavy",
        }

        stars: Dict[str, Dict[str, Any]] = {}

        # 1. Lift bridgeheads C1 and C4 in true 3D (pure plain solid cage, ZERO bridgehead wedges!)
        for bh_role in ("C1", "C4"):
            cid = best_rmap[bh_role]
            if not _all_single(cid):
                continue
            all_nbs = cov_adj.get(cid, ())
            exo_nbs = [nb for nb in all_nbs if nb not in cage_set]
            if len(exo_nbs) > 1:
                continue
            # If an external drawing explicitly put a wedge/hash on the bridgehead exocyclic bond, respect it.
            if any(
                (bond_meta.get((cid, nb), {}).get("display") or "").lower() in _stereo_disps
                for nb in exo_nbs
            ):
                continue
            c3 = p3[bh_role]
            u_bh = _norb_3d_bridgehead_vec(bh_role, mirror_x=mx)
            nbr_pos: Dict[str, Tuple[float, float, float]] = {
                nb: p3[id_to_role[nb]] for nb in cage_adj[cid]
            }
            if len(exo_nbs) == 1:
                nbr_pos[exo_nbs[0]] = _v3_add(c3, _v3_scale(u_bh, 1.4))
                stars[cid] = {"center": c3, "neighbors": nbr_pos, "implicit_h": None}
            else:
                stars[cid] = {
                    "center": c3,
                    "neighbors": nbr_pos,
                    "implicit_h": _v3_add(c3, _v3_scale(u_bh, 1.09)),
                }

        # 2. Lift plain-solid sp3 bridge carbons C2, C3, C5, C6 using 2D template-frame exo/endo geometry
        for role in ("C2", "C3", "C5", "C6"):
            cid = best_rmap[role]
            if not _all_single(cid):
                continue
            all_nbs = cov_adj.get(cid, ())
            exo_nbs = [nb for nb in all_nbs if nb not in cage_set]
            if len(exo_nbs) not in (1, 2):
                continue
            # If explicit 2D wedge/hash/wavy exists on exocyclic bond(s), defer this center to 2D bond dirs.
            if any(
                (bond_meta.get((cid, nb), {}).get("display") or "").lower() in _stereo_disps
                for nb in exo_nbs
            ):
                continue
            c3 = p3[role]
            u_exo, u_endo = _norb_3d_exo_endo(role, mirror_x=mx)
            nbr_pos = {nb: p3[id_to_role[nb]] for nb in cage_adj[cid]}

            cx2, cy2 = nodes[cid]["x"], nodes[cid]["y"]
            sub_ty: List[Tuple[float, str]] = []
            for nb in exo_nbs:
                dx = nodes[nb]["x"] - cx2
                dy = nodes[nb]["y"] - cy2
                ln = math.hypot(dx, dy)
                if ln < 1e-6:
                    ty = 0.0
                else:
                    # Inverse proper rotation R^T maps disk vector back to template frame (+ty = screen down)
                    ty = (-sin_t * dx + cos_t * dy) / ln
                sub_ty.append((ty, nb))

            if len(sub_ty) == 1:
                ty0, s0 = sub_ty[0]
                is_endo = ty0 > 0.50
                nbr_pos[s0] = _v3_add(c3, _v3_scale(u_endo if is_endo else u_exo, 1.4))
                imp_h = _v3_add(c3, _v3_scale(u_exo if is_endo else u_endo, 1.09))
                stars[cid] = {"center": c3, "neighbors": nbr_pos, "implicit_h": imp_h}
            else:
                sub_ty.sort(key=lambda item: item[0])
                s_exo = sub_ty[0][1]
                s_endo = sub_ty[1][1]
                nbr_pos[s_exo] = _v3_add(c3, _v3_scale(u_exo, 1.4))
                nbr_pos[s_endo] = _v3_add(c3, _v3_scale(u_endo, 1.4))
                stars[cid] = {"center": c3, "neighbors": nbr_pos, "implicit_h": None}

        return stars if stars else None


class Bicyclo222Plugin:
    """Classic ChemDraw bicyclo[2.2.2]octane (including quinuclidine and DABCO) scaffold plugin."""

    name = "bicyclo_222"
    priority = 39

    def match(self, ir: ChemIR) -> List[ScaffoldMatch]:
        matches: List[ScaffoldMatch] = []
        claimed: Set[str] = set()
        elem_map, adj, bond_ord = _build_cov_graph(ir)

        bh_cands = sorted(
            a.id
            for a in ir.atoms
            if a.element in ("C", "N")
            and len(adj.get(a.id, ())) >= 3
            and all(abs(bond_ord.get((a.id, nb), 1.0) - 1.0) <= 1e-4 for nb in adj.get(a.id, ()))
        )

        seen_cores: Set[frozenset[str]] = set()
        for idx_i in range(len(bh_cands)):
            bh_a = bh_cands[idx_i]
            if bh_a in claimed:
                continue
            nbs_a = set(adj.get(bh_a, ()))
            for idx_j in range(idx_i + 1, len(bh_cands)):
                bh_b = bh_cands[idx_j]
                if bh_b in claimed or bh_b in nbs_a:
                    continue
                nbs_b = set(adj.get(bh_b, ()))

                # Collect all 2-atom bridges (u in nbs_a, v in nbs_b) with edge (u, v)
                two_bridges: List[Tuple[str, str]] = []
                for u in sorted(nbs_a):
                    if u in claimed or u == bh_b or elem_map.get(u) not in ("C", "O", "N", "S"):
                        continue
                    for v in sorted(adj.get(u, ())):
                        if (
                            v in nbs_b
                            and v != bh_a
                            and v != u
                            and v not in claimed
                            and elem_map.get(v) in ("C", "O", "N", "S")
                        ):
                            two_bridges.append((u, v))
                if len(two_bridges) < 3:
                    continue

                found_core = False
                nb_len = len(two_bridges)
                for i1 in range(nb_len):
                    u1, v1 = two_bridges[i1]
                    for i2 in range(i1 + 1, nb_len):
                        u2, v2 = two_bridges[i2]
                        if {u1, v1} & {u2, v2}:
                            continue
                        for i3 in range(i2 + 1, nb_len):
                            u3, v3 = two_bridges[i3]
                            if ({u1, v1} | {u2, v2}) & {u3, v3}:
                                continue
                            core_ids = {bh_a, bh_b, u1, v1, u2, v2, u3, v3}
                            if len(core_ids) != 8 or (core_ids & claimed):
                                continue
                            ckey = frozenset(core_ids)
                            if ckey in seen_cores:
                                continue
                            induced_bonds = [
                                b for b in ir.bonds
                                if b.kind == "covalent" and b.a in core_ids and b.b in core_ids
                            ]
                            if len(induced_bonds) != 9:
                                continue
                            if any(abs(float(b.order or 1.0) - 1.5) < 0.1 for b in induced_bonds):
                                continue
                            if _has_external_bridge_between_core(core_ids, adj):
                                continue

                            seen_cores.add(ckey)
                            ext_sc = {u: _ext_branch_score(u, core_ids, adj, elem_map) for u in core_ids}

                            # Canonicalize over 2 bridgehead orders x 6 bridge permutations:
                            # place unsubstituted bridge on rear crossing (C6, C5), substituted/unsaturated on front (C2,C3)/(C7,C8)!
                            bridges_ab = [(u1, v1), (u2, v2), (u3, v3)]
                            best_key = None
                            best_amap: Optional[Dict[str, str]] = None
                            for flip_bh in (False, True):
                                c1, c4 = (bh_b, bh_a) if flip_bh else (bh_a, bh_b)
                                brs = [(v, u) for (u, v) in bridges_ab] if flip_bh else list(bridges_ab)
                                for perm in permutations(brs):
                                    (c2, c3), (c7, c8), (c6, c5) = perm
                                    rear_sub = ext_sc[c5][0] + ext_sc[c6][0]
                                    rear_unsat = 1 if bond_ord.get((c5, c6), 1.0) >= 1.8 else 0
                                    front_unsat = (1 if bond_ord.get((c2, c3), 1.0) >= 1.8 else 0) + (
                                        1 if bond_ord.get((c7, c8), 1.0) >= 1.8 else 0
                                    )
                                    key = (
                                        -rear_sub,
                                        -rear_unsat,
                                        front_unsat,
                                        ext_sc[c2],
                                        ext_sc[c3],
                                        ext_sc[c7],
                                        ext_sc[c8],
                                        ext_sc[c1],
                                        ext_sc[c4],
                                        tuple(-ord(ch) for ch in f"{c1}|{c2}|{c7}|{c6}"),
                                    )
                                    if best_key is None or key > best_key:
                                        best_key = key
                                        best_amap = {
                                            "C1": c1,
                                            "C2": c2,
                                            "C3": c3,
                                            "C4": c4,
                                            "C5": c5,
                                            "C6": c6,
                                            "C7": c7,
                                            "C8": c8,
                                        }
                            assert best_amap is not None
                            claimed |= core_ids
                            matches.append(
                                ScaffoldMatch(
                                    plugin_name=self.name,
                                    core_atom_ids=core_ids,
                                    atom_map=best_amap,
                                    params={"auto_matched": True},
                                    match_id=f"b222_{len(matches) + 1}",
                                )
                            )
                            found_core = True
                            break
                        if found_core:
                            break
                    if found_core:
                        break
        return matches

    def layout_2d(
        self,
        ir: ChemIR,
        match: ScaffoldMatch,
        bond_len: float = 25.2,
        options: Optional[Dict[str, Any]] = None,
    ) -> LockedSubgraph:
        return _layout_bicyclic_cage(
            ir=ir,
            match=match,
            unit_xy=BICYCLO_222.coords,
            cage_bonds=_B222_BONDS,
            outward_map=_B222_OUTWARD,
            role_order=BICYCLO_222.role_order,
            crossing_pair_roles=(("C3", "C4"), ("C5", "C6")),
            scaffold_name="bicyclo_222",
            bond_len=bond_len,
        )

    def lift_3d(
        self,
        nodes: Dict[str, Dict[str, Any]],
        bonds: List[Dict[str, Any]],
        candidate_ring: List[str],
    ) -> Optional[Dict[str, Dict[str, Any]]]:
        return None
