"""Pyranose chair scaffold plugin: level symmetric 4C1 / 1C4 / 2C5 chairs & 3D lift."""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Set, Tuple

from rdkit import Chem
from rdkit.Chem import AllChem

from ..core.ir import ChemIR, ir_to_rdkit
from .base import ExocyclicSite, LockedSubgraph, ScaffoldMatch


from .templates import (
    CHAIR_1C4_REL,
    CHAIR_1C4_XFLIP_REL,
    CHAIR_1C4_YFLIP_REL,
    CHAIR_4C1_REL,
    CHAIR_4C1_XFLIP_REL,
    CHAIR_4C1_YFLIP_REL,
    HALF_CHAIR_4H5_REL,
    HALF_CHAIR_4H5_XFLIP_REL,
    HALF_CHAIR_4H5_YFLIP_REL,
    HALF_CHAIR_5H4_REL,
    HALF_CHAIR_5H4_XFLIP_REL,
    HALF_CHAIR_5H4_YFLIP_REL,
    OXO_HALF_CHAIR_3H4_REL,
    OXO_HALF_CHAIR_3H4_XFLIP_REL,
    OXO_HALF_CHAIR_4H3_REL,
    OXO_HALF_CHAIR_4H3_XFLIP_REL,
    PYRANOSE_OXO_3H4_SIDEON_REL,
    PYRANOSE_OXO_4E_ENVELOPE_REL,
    PYRANOSE_OXO_4H3_SIDEON_REL,
    PYRANOSE_OXO_B25_BOAT_REL,
    PYRANOSE_OXO_CHAIR_1C4_REL,
    PYRANOSE_OXO_CHAIR_1C4_XFLIP_REL,
    PYRANOSE_OXO_CHAIR_1C4_YFLIP_REL,
    PYRANOSE_OXO_CHAIR_4C1_REL,
    PYRANOSE_OXO_CHAIR_4C1_XFLIP_REL,
    PYRANOSE_OXO_CHAIR_4C1_YFLIP_REL,
    get_pyranose_template,
)

_STANDARD_NON_METALS = {
    "H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "As", "Se", "Br", "Te", "I",
}


def _ir_to_proxy_rdkit(ir: ChemIR) -> Tuple[Chem.Mol, Dict[str, int]]:
    """Convert any ChemIR (including radicals, generic R/*, and metals) into a read-only closed-shell proxy Mol for 3D face detection."""
    if not ir.has_non_closed_shell_features():
        return ir_to_rdkit(ir)
    from ..core.ir import _BOND_ORDER_MAP, _perm_parity

    deg_map: Dict[str, float] = {a.id: 0.0 for a in ir.atoms}
    for b in ir.bonds:
        if b.kind not in ("hbond", "ionic"):
            bo = float(b.order or 1.0)
            deg_map[b.a] = deg_map.get(b.a, 0.0) + bo
            deg_map[b.b] = deg_map.get(b.b, 0.0) + bo

    rw = Chem.RWMol()
    id_to_idx: Dict[str, int] = {}
    proxy_substituted: Set[str] = set()
    for a in ir.atoms:
        sym = a.element
        if sym in ("*", "R", "X", "M") or sym not in _STANDARD_NON_METALS:
            proxy_substituted.add(a.id)
            lbl_u = (a.label or "").strip().lstrip("([").upper()
            if deg_map.get(a.id, 0) <= 1:
                if lbl_u.startswith(("O", "PG", "PO")):
                    z = 8
                elif lbl_u.startswith("N"):
                    z = 7
                elif lbl_u.startswith("S"):
                    z = 16
                else:
                    z = 9
            else:
                z = 6
            atom = Chem.Atom(z)
        else:
            pt = Chem.GetPeriodicTable()
            z = pt.GetAtomicNumber(sym)
            atom = Chem.Atom(z if z > 0 else 6)
            if a.charge:
                atom.SetFormalCharge(int(a.charge))
            if a.isotope is not None:
                atom.SetIsotope(int(a.isotope))
            if a.explicit_h is not None:
                atom.SetNoImplicit(True)
                atom.SetNumExplicitHs(int(a.explicit_h))
        atom.SetProp("_ir_id", a.id)
        id_to_idx[a.id] = rw.AddAtom(atom)

    for b in ir.bonds:
        if b.kind in ("hbond", "ionic"):
            continue
        bt = Chem.BondType.SINGLE if b.kind in ("dative", "partial") else _BOND_ORDER_MAP.get(float(b.order), Chem.BondType.SINGLE)
        rw.AddBond(id_to_idx[b.a], id_to_idx[b.b], bt)

    deferred_cip: List[Any] = []
    for st in ir.stereo:
        if st.kind == "tetrahedral" and st.atoms:
            cid = st.atoms[0]
            if cid not in id_to_idx:
                continue
            parity = st.params.get("parity")
            nbr_order = st.params.get("nbr_order")
            if parity in ("CW", "CCW"):
                cidx = id_to_idx[cid]
                atom = rw.GetAtomWithIdx(cidx)
                actual_nbrs = [b.GetOtherAtom(atom).GetIdx() for b in atom.GetBonds()]
                tag = Chem.ChiralType.CHI_TETRAHEDRAL_CW if parity == "CW" else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                if nbr_order and len(nbr_order) == len(actual_nbrs):
                    mapped_order = [id_to_idx[nid] for nid in nbr_order if nid in id_to_idx]
                    if set(mapped_order) == set(actual_nbrs) and len(mapped_order) == len(actual_nbrs):
                        if _perm_parity(mapped_order, actual_nbrs) % 2 == 1:
                            tag = (
                                Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                                if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW
                                else Chem.ChiralType.CHI_TETRAHEDRAL_CW
                            )
                atom.SetChiralTag(tag)
            elif st.value in ("R", "S") and cid not in proxy_substituted:
                deferred_cip.append(st)

    mol = rw.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        Chem.SanitizeMol(
            mol,
            sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
        )
    if deferred_cip:
        for st in deferred_cip:
            mol.GetAtomWithIdx(id_to_idx[st.atoms[0]]).SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        for _ in range(3):
            cip_map = dict(Chem.FindMolChiralCenters(mol, force=True, includeUnassigned=True, includeCIP=True))
            changed = False
            for st in deferred_cip:
                cidx = id_to_idx[st.atoms[0]]
                got = cip_map.get(cidx, "?")
                if got in ("R", "S") and got != st.value:
                    mol.GetAtomWithIdx(cidx).InvertChirality()
                    changed = True
            if not changed:
                break
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    else:
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol, id_to_idx


def _adiff_deg(a: float, b: float) -> float:
    return abs((a - b + 180.0) % 360.0 - 180.0)


def _ring_double_pos(
    b_xy: Tuple[float, float],
    e_xy: Tuple[float, float],
    ring_pts: List[Tuple[float, float]],
) -> str:
    """Return desktop-ChemDraw-exact DoublePosition ('Left'/'Right') placing offset stroke strictly inside ring_pts."""
    cx = sum(p[0] for p in ring_pts) / len(ring_pts)
    cy = sum(p[1] for p in ring_pts) / len(ring_pts)
    mx = 0.5 * (b_xy[0] + e_xy[0])
    my = 0.5 * (b_xy[1] + e_xy[1])
    cross = (e_xy[0] - b_xy[0]) * (cy - my) - (e_xy[1] - b_xy[1]) * (cx - mx)
    return "Left" if cross >= 0.0 else "Right"


def derive_chair_exo_priors(
    rel_verts: Dict[str, Tuple[float, float]],
    is_xflip: bool = False,
    *,
    is_yflip: bool = False,
    oxocarbenium: bool = False,
    glycal: bool = False,
    is_1c4: bool = False,
) -> Dict[str, Dict[str, Tuple[Tuple[float, ...], float, bool]]]:
    """Derive vertical axial and parallel-projected equatorial lobes purely from 6 ring vertices.

    Returns role -> {"up": (lobe_degs_tuple, base_len_bl, is_axial), "down": (...)},
    where "up"/"down" always denote TRUE chemical top/bottom faces.
    """
    roles = ("O5", "C1", "C2", "C3", "C4", "C5")
    pts = [rel_verts[r] for r in roles]
    cx = sum(p[0] for p in pts) / 6.0
    cy = sum(p[1] for p in pts) / 6.0
    out: Dict[str, Dict[str, Tuple[Tuple[float, ...], float, bool]]] = {}

    for k in range(1, 6):
        role = roles[k]
        p_prev, p_cur, p_next = pts[(k - 1) % 6], pts[k], pts[(k + 1) % 6]

        # 1. Axial bond: strict vertical perpendicular to ring chord plane (screen y-down)
        # In 4H3 / 3H4 oxocarbenium half-chairs, C2/O5 bow flatten C5-O5=C1-C2 without inverting true 3D top/bottom face parity!
        if oxocarbenium:
            if is_yflip:
                ref_chair = CHAIR_1C4_YFLIP_REL if is_1c4 else CHAIR_4C1_YFLIP_REL
            elif is_xflip:
                ref_chair = CHAIR_1C4_XFLIP_REL if is_1c4 else CHAIR_4C1_XFLIP_REL
            else:
                ref_chair = CHAIR_1C4_REL if is_1c4 else CHAIR_4C1_REL
            rp_prev, rp_cur, rp_next = ref_chair[roles[(k - 1) % 6]], ref_chair[role], ref_chair[roles[(k + 1) % 6]]
            ax_screen_down = rp_cur[1] > 0.5 * (rp_prev[1] + rp_next[1])
        else:
            ymid = 0.5 * (p_prev[1] + p_next[1])
            ax_screen_down = p_cur[1] > ymid
        ax_deg = +90.0 if ax_screen_down else -90.0

        # 2. Equatorial bond: parallel to next-nearest ring edges, pointing outward from ring centroid
        p_a, p_b = pts[(k + 1) % 6], pts[(k + 2) % 6]
        dx, dy = p_b[0] - p_a[0], p_b[1] - p_a[1]
        ln = math.hypot(dx, dy) or 1.0
        ux, uy = dx / ln, dy / ln
        d_plus = math.hypot(p_cur[0] + ux - cx, p_cur[1] + uy - cy)
        d_minus = math.hypot(p_cur[0] - ux - cx, p_cur[1] - uy - cy)
        if d_minus > d_plus:
            ux, uy = -ux, -uy
        eq_deg = math.degrees(math.atan2(uy, ux))

        # 3. Check central-crease geometry & avoid collinearity with flattened half-chair ring extensions
        ext1 = math.degrees(math.atan2(p_cur[1] - p_prev[1], p_cur[0] - p_prev[0]))
        ext2 = math.degrees(math.atan2(p_cur[1] - p_next[1], p_cur[0] - p_next[0]))
        sgn_xf = -1.0 if is_xflip else 1.0
        if oxocarbenium and not is_yflip:
            if not is_1c4:
                # Authentic 60-deg-sidewall 4H3 oxocarbenium half-chair (D-series):
                # C5 eq UP (-118 deg), C4 eq DOWN (+165 deg), C3 eq UP (180 deg horizontal LEFT),
                # C2 eq DOWN left-locked (~112-118 deg), C2 ax UP (-94 deg clearing O5+).
                if role == "C5":
                    eq_deg = sgn_xf * -118.0
                elif role == "C4":
                    eq_deg = sgn_xf * 165.0
                elif role == "C3":
                    eq_deg = 180.0
                elif role == "C2":
                    eq_deg = sgn_xf * 115.0
                    ax_deg = sgn_xf * -90.0
            else:
                # Exact 60-deg-sidewall 3H4 oxocarbenium half-chair mirror (L-series):
                # C4 eq UP (-165 deg), C5 eq DOWN (180 deg), C2 eq UP (-15 deg), C3 eq DOWN (+115 deg).
                if role == "C4":
                    eq_deg = sgn_xf * -165.0
                elif role == "C5":
                    eq_deg = 180.0
                elif role == "C2":
                    eq_deg = sgn_xf * -15.0
                elif role == "C3":
                    eq_deg = sgn_xf * 115.0
                    ax_deg = sgn_xf * -90.0
            if min(_adiff_deg(eq_deg, ext1), _adiff_deg(eq_deg, ext2)) < 14.0:
                eq_deg = 180.0 if min(_adiff_deg(180.0, ext1), _adiff_deg(180.0, ext2)) >= 14.0 else (sgn_xf * -165.0)
        elif glycal and not is_yflip:
            if not is_1c4:
                # Authentic 60-deg-sidewall 4H5 half-chair (D-series: C1=C2 glycal & C2=C3 Ferrier/lactone):
                # C5 eq UP (-118 deg), C4 eq DOWN (+165 deg), C3 eq UP (180 deg), C1 eq UP (-33 deg, clears C2->C1 ext).
                if role == "C5":
                    eq_deg = sgn_xf * -118.0
                elif role == "C4":
                    eq_deg = sgn_xf * 165.0
                elif role == "C3":
                    eq_deg = 180.0
                elif role == "C1":
                    eq_deg = sgn_xf * -33.0
            else:
                # Exact 60-deg-sidewall 5H4 half-chair mirror (L-series)
                if role == "C4":
                    eq_deg = sgn_xf * -165.0
                elif role == "C5":
                    eq_deg = 180.0
                elif role == "C3":
                    eq_deg = sgn_xf * 115.0
                elif role == "C1":
                    eq_deg = sgn_xf * 33.0
            if min(_adiff_deg(eq_deg, ext1), _adiff_deg(eq_deg, ext2)) < 14.0:
                eq_deg = 180.0 if min(_adiff_deg(180.0, ext1), _adiff_deg(180.0, ext2)) >= 14.0 else (sgn_xf * -165.0)
        elif glycal and is_yflip:
            if min(_adiff_deg(eq_deg, ext1), _adiff_deg(eq_deg, ext2)) < 14.0:
                eq_deg = 0.0 if p_cur[0] >= cx else 180.0

        # Map screen-up vs screen-down to true chemical "up" vs "down"
        # Note: y_flip is R_y(180 deg) viewed from ABOVE, so chemical UP stays screen UP!
        ax_is_chem_up = ax_screen_down if is_xflip else (not ax_screen_down)

        min_ext_ax = min(_adiff_deg(ax_deg, ext1), _adiff_deg(ax_deg, ext2))
        if (not is_1c4) and (not is_yflip) and role == "C2" and ax_is_chem_up:
            # Universal carbohydrate convention on 4C1 & 4H3: lock C2 equatorial-DOWN strictly DOWN-LEFT
            # (BnO on the left side, never flipping down-right toward C1 axial / radical / anomeric-H).
            if oxocarbenium:
                eq_lobes = (-115.0, -118.0, -112.0) if is_xflip else (115.0, 118.0, 112.0)
            else:
                eq_lobes = (-118.0, -126.0, -110.0) if is_xflip else (118.0, 126.0, 110.0)
        elif min_ext_ax > 60.0:
            # Reflected alternative equatorial lobe across vertical axis (for avoiding anomeric/neighboring axial crowding)
            alt_deg = (118.0 if eq_deg > 0 else -118.0) if abs(eq_deg) < 90.0 else (75.0 if eq_deg > 0 else -75.0)
            eq_lobes = (round(eq_deg, 1), alt_deg)
        else:
            eq_lobes = (round(eq_deg, 1),)

        # Crossing axial bonds get slightly longer base length so they emerge cleanly past crossed ring edge (and clear O5)
        is_cross_ax = (min_ext_ax > 60.0)
        if oxocarbenium and (not is_1c4) and (not is_yflip) and role == "C2":
            # In 4H3, C2 axial-UP crosses rear C5-O5 and rises cleanly above O5+ and C5-C6
            ax_len = 1.75
        elif oxocarbenium and is_1c4 and (not is_yflip) and role == "C3":
            # In 3H4, C3 axial-UP crosses rear C5-O5 and rises cleanly above O5+
            ax_len = 1.38
        elif is_yflip and (not is_1c4) and role == "C3" and is_cross_ax:
            # In 4C1 y_flip, C3 axial-DOWN crosses front-bottom O5-C5 and emerges cleanly below it
            ax_len = 1.44
        elif is_yflip and is_1c4 and role in ("C2", "C5") and is_cross_ax:
            # In 1C4 y_flip, C5 axial-UP crosses C2-C3 and C2 axial-DOWN crosses O5-C5
            ax_len = 1.44
        elif (not is_1c4) and role == "C2" and is_cross_ax:
            # In 4C1 (e.g. D-Manp), C2 axial-UP crosses C5-O5 and needs crisp vertical clearance above ring O5
            ax_len = 1.44
        elif is_1c4 and role == "C3" and is_cross_ax:
            # Symmetric 1C4 mirror: C3 axial-UP crosses C5-O5 and clears O5/C5 cleanly
            ax_len = 1.44
        else:
            ax_len = 1.27 if is_cross_ax else 1.00

        if ax_is_chem_up:
            out[role] = {
                "up": ((ax_deg,), ax_len, True),
                "down": (eq_lobes, 1.00, False),
            }
        else:
            out[role] = {
                "up": (eq_lobes, 1.00, False),
                "down": ((ax_deg,), ax_len, True),
            }
    return out


def _specialized_oxo_lobes(
    oxo_kind: str,
    is_xflip: bool = False,
) -> Dict[str, Dict[str, Tuple[Tuple[float, ...], float, bool]]]:
    """Canonical analytical substituent priors for 4E envelope, 4H3/3H4 side-on half-chairs, and B2,5 boat."""
    sgn = -1.0 if is_xflip else 1.0
    if oxo_kind == "4E":
        return {
            "C1": {"up": ((sgn * -15.0,), 1.00, False), "down": ((sgn * 90.0,), 1.00, True)},
            "C2": {"up": ((sgn * -90.0,), 1.65, True), "down": ((sgn * 115.0, sgn * 118.0, sgn * 112.0), 1.00, False)},
            "C3": {"up": ((sgn * -158.0,), 1.00, False), "down": ((sgn * 90.0,), 1.00, True)},
            "C4": {"up": ((sgn * -90.0,), 1.00, True), "down": ((sgn * 165.0,), 1.00, False)},
            "C5": {"up": ((sgn * -118.0, sgn * -75.0), 1.00, False), "down": ((sgn * 90.0,), 1.27, True)},
        }
    if oxo_kind == "4H3_sideon":
        return {
            "C1": {"up": ((-90.0,), 1.00, True), "down": ((+90.0,), 1.00, True)},
            "C2": {"up": ((-90.0,), 1.00, True), "down": ((+165.0,), 1.00, False)},
            "C3": {"up": ((+158.0,), 1.00, False), "down": ((+90.0,), 1.00, True)},
            "C4": {"up": ((-90.0,), 1.00, True), "down": ((-22.0,), 1.00, False)},
            "C5": {"up": ((-8.0,), 1.00, False), "down": ((+90.0,), 1.00, True)},
        }
    if oxo_kind == "3H4_sideon":
        return {
            "C1": {"up": ((-90.0,), 1.00, True), "down": ((+90.0,), 1.00, True)},
            "C2": {"up": ((-165.0,), 1.00, False), "down": ((+90.0,), 1.00, True)},
            "C3": {"up": ((-90.0,), 1.00, True), "down": ((-158.0,), 1.00, False)},
            "C4": {"up": ((+22.0,), 1.00, False), "down": ((+90.0,), 1.00, True)},
            "C5": {"up": ((-90.0,), 1.00, True), "down": ((+8.0,), 1.00, False)},
        }
    # B25 boat (C4-C3 flat floor, C5 stern UP-LEFT, C2 prow UP-RIGHT, O5=C1 upper bridge)
    return {
        "C1": {"up": ((-50.0,), 1.00, False), "down": ((+60.0,), 1.00, False)},
        "C2": {"up": ((-45.0,), 1.00, False), "down": ((+35.0,), 1.00, False)},
        "C3": {"up": ((-84.0,), 1.26, True), "down": ((+55.0,), 1.00, False)},
        "C4": {"up": ((-96.0,), 1.22, True), "down": ((+142.0,), 1.00, False)},
        "C5": {"up": ((-145.0,), 1.00, False), "down": ((+140.0,), 1.00, False)},
    }


def _is_bare_or_schematic_oxo(ir: ChemIR, amap: Dict[str, str], ring_ids: Set[str]) -> bool:
    """Return True when an oxocarbenium ring has <= 1 concrete substituent on C2..C5 (e.g. bare ring or single (PO)n)."""
    c2_5_exos: List[str] = []
    for role in ("C2", "C3", "C4", "C5"):
        cid = amap[role]
        c2_5_exos.extend(nb for nb in ir.neighbor_ids(cid) if nb not in ring_ids)
    if len(c2_5_exos) <= 1:
        return True
    non_generic = 0
    for nb in c2_5_exos:
        try:
            air = ir.atom_by_id(nb)
        except KeyError:
            continue
        if air.element not in ("*", "R", "X"):
            non_generic += 1
        else:
            lbl = (air.label or "").strip()
            if "(" not in lbl and ")" not in lbl:
                non_generic += 1
    return non_generic <= 1


def _resolve_oxo_mode(raw_conf: Optional[str], is_1c4: bool, is_bare: bool) -> Tuple[str, bool]:
    """Resolve explicit or default oxocarbenium conformer family -> (oxo_mode, eff_is_1c4)."""
    rc = str(raw_conf or "").strip().lower().replace(",", "")
    if rc in ("", "auto"):
        if is_bare:
            return ("3H4_generic" if is_1c4 else "4H3_generic"), is_1c4
        return ("chair_1C4" if is_1c4 else "chair_4C1"), is_1c4
    if rc in ("chair", "oxo_chair"):
        return ("chair_1C4" if is_1c4 else "chair_4C1"), is_1c4
    if rc in ("4c1", "chair_4c1", "oxo_chair_4c1", "pyranose_oxo_chair_4c1"):
        return "chair_4C1", False
    if rc in ("1c4", "2c5", "chair_1c4", "oxo_chair_1c4", "pyranose_oxo_chair_1c4"):
        return "chair_1C4", True
    if rc in ("4e", "envelope_4e", "pyranose_oxo_4e_envelope"):
        return "4E", False
    if rc in ("4h3_sideon", "woerpel_4h3", "pyranose_oxo_4h3_sideon"):
        return "4H3_sideon", False
    if rc in ("3h4_sideon", "woerpel_3h4", "pyranose_oxo_3h4_sideon"):
        return "3H4_sideon", True
    if rc in ("b25", "boat_b25", "pyranose_oxo_b25_boat", "boat"):
        return "B25", False
    if rc in ("3h4", "3h4_generic", "3h4_schematic", "oxo_half_chair_3h4", "pyranose_oxo_3h4"):
        return "3H4_generic", True
    if rc in ("4h3", "4h3_generic", "4h3_schematic", "oxo_half_chair_4h3", "pyranose_oxo_4h3"):
        return "4H3_generic", False
    if rc in ("half_chair_generic", "half_chair"):
        return ("3H4_generic" if is_1c4 else "4H3_generic"), is_1c4
    # Fallback for any unrecognized tag
    if is_bare:
        return ("3H4_generic" if is_1c4 else "4H3_generic"), is_1c4
    return ("chair_1C4" if is_1c4 else "chair_4C1"), is_1c4


def chair_exo_lobes(
    conformer: str = "4C1",
    view: str = "default",
    *,
    glycal: bool = False,
    oxocarbenium: bool = False,
) -> Dict[str, Dict[str, Tuple[Tuple[float, ...], float, bool]]]:
    conf_u = (conformer or "4C1").strip().upper().replace(",", "")
    is_xflip = view == "x_flip"
    is_yflip = view == "y_flip"
    if conf_u in ("4E", "ENVELOPE_4E", "PYRANOSE_OXO_4E_ENVELOPE"):
        return _specialized_oxo_lobes("4E", is_xflip=is_xflip)
    if conf_u in ("4H3_SIDEON", "WOERPEL_4H3", "PYRANOSE_OXO_4H3_SIDEON"):
        return _specialized_oxo_lobes("4H3_sideon", is_xflip=False)
    if conf_u in ("3H4_SIDEON", "WOERPEL_3H4", "PYRANOSE_OXO_3H4_SIDEON"):
        return _specialized_oxo_lobes("3H4_sideon", is_xflip=False)
    if conf_u in ("B25", "BOAT_B25", "PYRANOSE_OXO_B25_BOAT", "BOAT"):
        return _specialized_oxo_lobes("B25", is_xflip=False)
    if conf_u in (
        "OXO_CHAIR_4C1", "PYRANOSE_OXO_CHAIR_4C1", "CHAIR_4C1",
        "OXO_CHAIR_1C4", "PYRANOSE_OXO_CHAIR_1C4", "CHAIR_1C4",
    ):
        is_inv_c = "1C4" in conf_u
        if is_yflip:
            verts_c = CHAIR_1C4_YFLIP_REL if is_inv_c else CHAIR_4C1_YFLIP_REL
        elif is_xflip:
            verts_c = CHAIR_1C4_XFLIP_REL if is_inv_c else CHAIR_4C1_XFLIP_REL
        else:
            verts_c = CHAIR_1C4_REL if is_inv_c else CHAIR_4C1_REL
        return derive_chair_exo_priors(verts_c, is_xflip=is_xflip, is_yflip=is_yflip, oxocarbenium=False, glycal=False, is_1c4=is_inv_c)

    is_1c4 = conf_u in ("1C4", "2C5", "5H4", "3H4", "3H4_GENERIC", "3H4_SCHEMATIC", "OXO_HALF_CHAIR_3H4")
    is_glycal = glycal or conf_u in ("4H5", "5H4")
    is_oxo = (not is_glycal) and (
        oxocarbenium
        or conf_u in (
            "4H3", "3H4", "4H3_GENERIC", "3H4_GENERIC", "4H3_SCHEMATIC", "3H4_SCHEMATIC",
            "HALF_CHAIR_GENERIC", "OXO_HALF_CHAIR_4H3", "OXO_HALF_CHAIR_3H4",
        )
    )
    if is_glycal:
        if is_yflip:
            verts = HALF_CHAIR_5H4_YFLIP_REL if is_1c4 else HALF_CHAIR_4H5_YFLIP_REL
        elif is_xflip:
            verts = HALF_CHAIR_5H4_XFLIP_REL if is_1c4 else HALF_CHAIR_4H5_XFLIP_REL
        else:
            verts = HALF_CHAIR_5H4_REL if is_1c4 else HALF_CHAIR_4H5_REL
    elif is_oxo:
        if is_yflip:
            verts = PYRANOSE_OXO_CHAIR_1C4_YFLIP_REL if is_1c4 else PYRANOSE_OXO_CHAIR_4C1_YFLIP_REL
        elif is_xflip:
            verts = OXO_HALF_CHAIR_3H4_XFLIP_REL if is_1c4 else OXO_HALF_CHAIR_4H3_XFLIP_REL
        else:
            verts = OXO_HALF_CHAIR_3H4_REL if is_1c4 else OXO_HALF_CHAIR_4H3_REL
    elif is_yflip:
        verts = CHAIR_1C4_YFLIP_REL if is_1c4 else CHAIR_4C1_YFLIP_REL
    elif is_xflip:
        verts = CHAIR_1C4_XFLIP_REL if is_1c4 else CHAIR_4C1_XFLIP_REL
    else:
        verts = CHAIR_1C4_REL if is_1c4 else CHAIR_4C1_REL
    return derive_chair_exo_priors(verts, is_xflip=is_xflip, is_yflip=is_yflip, oxocarbenium=(is_oxo and not is_yflip), glycal=is_glycal, is_1c4=is_1c4)


# Canonical primary exocyclic bond vectors derived from 3D projection laws (angle_deg_y_down, length_bl)
EXOCYCLIC_4C1: Dict[str, Dict[str, Tuple[float, float]]] = {
    role: {face: (lobes[0], blen) for face, (lobes, blen, _) in fdict.items()}
    for role, fdict in chair_exo_lobes("4C1", "default").items()
}

EXOCYCLIC_1C4: Dict[str, Dict[str, Tuple[float, float]]] = {
    role: {face: (lobes[0], blen) for face, (lobes, blen, _) in fdict.items()}
    for role, fdict in chair_exo_lobes("1C4", "default").items()
}


def _unit_vec(deg_y_down: float) -> Tuple[float, float]:
    rad = math.radians(deg_y_down)
    return (math.cos(rad), math.sin(rad))


def _dist(a: Tuple[float, float], b: Tuple[float, float]) -> float:
    return math.hypot(a[0] - b[0], a[1] - b[1])


def _detect_up_down_analytic(
    mol: Chem.Mol,
    ring_ordered: List[int],  # [O5/O4, C1, C2, ...] clockwise viewed from UP
) -> Tuple[Dict[int, List[Tuple[int, bool]]], List[int]]:
    """O(1) deterministic topological tetrahedral parity for UP/DOWN of ring substituents.

    Returns (resolved_map, unresolved_ring_carbons) where unresolved_ring_carbons are ring
    atoms that have heavy exocyclic substituents but no explicit tetrahedral chiral tag.
    """
    ring_len = len(ring_ordered)
    ring_set = set(ring_ordered)
    res: Dict[int, List[Tuple[int, bool]]] = {}
    unresolved: List[int] = []
    for k in range(1, ring_len):
        c = ring_ordered[k]
        atom = mol.GetAtomWithIdx(c)
        nbrs = [b.GetOtherAtomIdx(c) for b in atom.GetBonds()]
        heavy_exos = [
            nb for nb in nbrs
            if nb not in ring_set and mol.GetAtomWithIdx(nb).GetAtomicNum() > 1
        ]
        if not heavy_exos:
            res[c] = []
            continue
        tag = atom.GetChiralTag()
        if tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            unresolved.append(c)
            continue
        prev_idx = ring_ordered[(k - 1) % ring_len]
        next_idx = ring_ordered[(k + 1) % ring_len]
        if len(nbrs) == 3 and atom.GetTotalNumHs() >= 1:
            nbrs4 = [nbrs[0], -1, nbrs[1], nbrs[2]]
        elif len(nbrs) == 4:
            nbrs4 = list(nbrs)
        else:
            unresolved.append(c)
            continue
        exo_all = [x for x in nbrs4 if x not in ring_set]
        if len(exo_all) != 2 or prev_idx not in nbrs4 or next_idx not in nbrs4:
            unresolved.append(c)
            continue
        e0, e1 = exo_all[0], exo_all[1]
        target = [prev_idx, next_idx, e0, e1]
        pos = {v: i for i, v in enumerate(nbrs4)}
        perm = [pos[v] for v in target]
        inversions = (
            (1 if perm[0] > perm[1] else 0)
            + (1 if perm[0] > perm[2] else 0)
            + (1 if perm[0] > perm[3] else 0)
            + (1 if perm[1] > perm[2] else 0)
            + (1 if perm[1] > perm[3] else 0)
            + (1 if perm[2] > perm[3] else 0)
        )
        is_cw_on_target = (tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW) ^ ((inversions & 1) == 1)
        e0_is_up = not is_cw_on_target
        exo_list: List[Tuple[int, bool]] = []
        for idx_e, is_up in ((e0, e0_is_up), (e1, not e0_is_up)):
            if idx_e == -1 or mol.GetAtomWithIdx(idx_e).GetAtomicNum() == 1:
                continue
            exo_list.append((idx_e, is_up))
        res[c] = exo_list
    return res, unresolved


def _build_local_ring_crop(
    mol: Chem.Mol,
    ring_ordered: List[int],
) -> Tuple[Optional[Chem.Mol], Dict[int, int]]:
    """Extract only the ring atoms + direct 1-hop exocyclic neighbors (<= 14 atoms) for fast 3D fallback."""
    ring_set = set(ring_ordered)
    keep_old: List[int] = list(ring_ordered)
    keep_set = set(keep_old)
    for r_ix in ring_ordered:
        a = mol.GetAtomWithIdx(r_ix)
        for b in a.GetBonds():
            nb = b.GetOtherAtomIdx(r_ix)
            if nb not in keep_set and mol.GetAtomWithIdx(nb).GetAtomicNum() > 1:
                keep_set.add(nb)
                keep_old.append(nb)
    old_to_new: Dict[int, int] = {}
    rw = Chem.RWMol()
    for old_ix in keep_old:
        oa = mol.GetAtomWithIdx(old_ix)
        na = Chem.Atom(oa.GetAtomicNum() if oa.GetAtomicNum() > 0 else 6)
        na.SetFormalCharge(oa.GetFormalCharge())
        if old_ix in ring_set:
            na.SetNoImplicit(oa.GetNoImplicit())
            na.SetNumExplicitHs(oa.GetNumExplicitHs())
        old_to_new[old_ix] = rw.AddAtom(na)
    added_bonds: Set[Tuple[int, int]] = set()
    for old_ix in ring_ordered:
        oa = mol.GetAtomWithIdx(old_ix)
        for b in oa.GetBonds():
            nb = b.GetOtherAtomIdx(old_ix)
            if nb not in old_to_new:
                continue
            key = (min(old_ix, nb), max(old_ix, nb))
            if key in added_bonds:
                continue
            added_bonds.add(key)
            rw.AddBond(old_to_new[old_ix], old_to_new[nb], b.GetBondType())
    # Preserve chiral tags on ring carbons matching exact original bond order
    for old_ix in ring_ordered:
        oa = mol.GetAtomWithIdx(old_ix)
        tag = oa.GetChiralTag()
        if tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            continue
        na = rw.GetAtomWithIdx(old_to_new[old_ix])
        old_nbrs = [b.GetOtherAtomIdx(old_ix) for b in oa.GetBonds() if b.GetOtherAtomIdx(old_ix) in old_to_new]
        new_nbrs = [b.GetOtherAtomIdx(old_to_new[old_ix]) for b in na.GetBonds()]
        mapped_old = [old_to_new[x] for x in old_nbrs]
        if len(mapped_old) == len(new_nbrs) and set(mapped_old) == set(new_nbrs):
            pos = {v: i for i, v in enumerate(mapped_old)}
            perm = [pos[v] for v in new_nbrs]
            inv = sum(1 for i in range(len(perm)) for j in range(i + 1, len(perm)) if perm[i] > perm[j])
            eff_tag = (
                (Chem.ChiralType.CHI_TETRAHEDRAL_CCW if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW else Chem.ChiralType.CHI_TETRAHEDRAL_CW)
                if (inv & 1) else tag
            )
            na.SetChiralTag(eff_tag)
    sub = rw.GetMol()
    try:
        Chem.SanitizeMol(sub)
        return sub, old_to_new
    except Exception:
        return None, {}


def _detect_up_down_via_3d_embed(
    mol: Chem.Mol,
    ring_ordered: List[int],  # [O5, C1, C2, C3, C4, C5]
    id_to_idx: Dict[str, int],
) -> Dict[int, List[Tuple[int, bool]]]:
    """Read exact UP/DOWN per ring carbon in O(1) via tetrahedral parity, with bounded <=14-atom local 3D fallback."""
    res, unresolved = _detect_up_down_analytic(mol, ring_ordered)
    if not unresolved:
        return res

    # Only ring carbons lacking explicit chiral tags need a geometric fallback.
    # Run 3D embed strictly on the <=14-atom cropped ring (NEVER on full 200-atom TES/oligosaccharide molecules!).
    sub, old_to_new = _build_local_ring_crop(mol, ring_ordered)
    embed_mol = sub if sub is not None else mol
    idx_map = old_to_new if sub is not None else {i: i for i in range(mol.GetNumAtoms())}

    m3 = Chem.AddHs(Chem.Mol(embed_mol))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.maxIterations = 40
    rc = AllChem.EmbedMolecule(m3, params)
    if rc != 0:
        params.useRandomCoords = True
        params.maxIterations = 40
        rc = AllChem.EmbedMolecule(m3, params)
    if rc != 0:
        return res
    conf = m3.GetConformer()

    def p3(ix: int) -> Tuple[float, float, float]:
        q = conf.GetAtomPosition(ix)
        return (q.x, q.y, q.z)

    def cross(a, b):
        return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])

    def dot(a, b):
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

    def sub_v(a, b):
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2])

    ring_len = len(ring_ordered)
    ring_set = set(ring_ordered)
    unresolved_set = set(unresolved)
    for k in range(1, ring_len):
        c = ring_ordered[k]
        if c not in unresolved_set:
            continue
        p_prev = p3(idx_map[ring_ordered[(k - 1) % ring_len]])
        p_c = p3(idx_map[c])
        p_next = p3(idx_map[ring_ordered[(k + 1) % ring_len]])
        normal = cross(sub_v(p_prev, p_c), sub_v(p_next, p_c))
        exo_list: List[Tuple[int, bool]] = []
        atom = mol.GetAtomWithIdx(c)
        for b in atom.GetBonds():
            nb = b.GetOtherAtom(atom).GetIdx()
            if nb in ring_set or mol.GetAtomWithIdx(nb).GetAtomicNum() == 1:
                continue
            if nb in idx_map:
                d = dot(sub_v(p3(idx_map[nb]), p_c), normal)
                exo_list.append((nb, d > 0.0))
        res[c] = exo_list
    return res


def _detect_glycerol_chain_rdkit(
    mol: Chem.Mol,
    c5_idx: int,
    c6_idx: int,
    max_len: int = 8,
) -> List[int]:
    """Walk a contiguous acyclic oxygenated carbon sidechain (>=2 carbons) attached at C5 (e.g. Kdo C7-C8, Neu5Ac C7-C8-C9)."""
    chain: List[int] = []
    prev = c5_idx
    cur = c6_idx
    has_internal_het = False
    _TERM_HETS = {"O", "N", "S", "F", "Cl", "Br", "I"}

    while len(chain) < max_len:
        atom = mol.GetAtomWithIdx(cur)
        if atom.GetAtomicNum() != 6 or atom.IsInRing():
            return []
        # All heavy-atom bonds on glycerol backbone carbons must be single (excludes -CO2H, C=O, C=C)
        heavy_bonds = [
            b for b in atom.GetBonds()
            if b.GetOtherAtom(atom).GetAtomicNum() > 1
        ]
        if any(b.GetBondType() != Chem.BondType.SINGLE for b in heavy_bonds):
            return []
        nbs = [
            b.GetOtherAtom(atom)
            for b in heavy_bonds
            if b.GetOtherAtom(atom).GetIdx() != prev
        ]
        if len(nbs) == 2:
            hets = [n for n in nbs if n.GetSymbol() in ("O", "N") and not n.IsInRing()]
            cs = [n for n in nbs if n.GetAtomicNum() == 6 and not n.IsInRing()]
            if len(hets) == 1 and len(cs) == 1:
                chain.append(cur)
                has_internal_het = True
                prev, cur = cur, cs[0].GetIdx()
                continue
            return []
        if len(nbs) == 1 and nbs[0].GetSymbol() in _TERM_HETS and not nbs[0].IsInRing():
            chain.append(cur)
            break
        if len(nbs) == 0:
            chain.append(cur)
            break
        return []

    if len(chain) >= 2 and has_internal_het:
        return chain
    return []


def _resolve_glycerol_wedge_display(
    cid: str,
    truth_tag: Chem.ChiralType,
    truth_nbr_order: List[str],
    coords: Dict[str, Tuple[float, float]],
    sub_id: str,
) -> str:
    """Resolve exact WedgeBegin/WedgedHashBegin on (cid -> sub_id) via RDKit 2D star parity (CIP-order independent)."""
    if truth_tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        return ""
    if sub_id not in coords or cid not in coords or any(n not in coords for n in truth_nbr_order):
        return ""
    from rdkit.Geometry import Point3D

    distinct_z = [9, 17, 35, 53]
    cx, cy = coords[cid]

    def _matches(bdir: Chem.BondDir) -> bool:
        rw = Chem.RWMol()
        c_idx = rw.AddAtom(Chem.Atom(6))
        nbr_idx_map: Dict[str, int] = {}
        for k, nid in enumerate(truth_nbr_order):
            ni = rw.AddAtom(Chem.Atom(distinct_z[k % 4]))
            rw.AddBond(c_idx, ni, Chem.BondType.SINGLE)
            nbr_idx_map[nid] = ni
        mol_s = rw.GetMol()
        conf = Chem.Conformer(mol_s.GetNumAtoms())
        conf.SetAtomPosition(c_idx, Point3D(cx, -cy, 0.0))
        for nid, ni in nbr_idx_map.items():
            nx, ny = coords[nid]
            conf.SetAtomPosition(ni, Point3D(nx, -ny, 0.0))
        conf_id = mol_s.AddConformer(conf, assignId=True)
        if sub_id in nbr_idx_map:
            mol_s.GetBondBetweenAtoms(c_idx, nbr_idx_map[sub_id]).SetBondDir(bdir)
        Chem.SanitizeMol(mol_s)
        Chem.AssignChiralTypesFromBondDirs(mol_s, conf_id)
        return mol_s.GetAtomWithIdx(c_idx).GetChiralTag() == truth_tag

    if _matches(Chem.BondDir.BEGINWEDGE):
        return "WedgeBegin"
    if _matches(Chem.BondDir.BEGINDASH):
        return "WedgedHashBegin"
    return ""


_EXPLICIT_CHAIR_CONFORMERS = frozenset({
    "chair",
    "chair_4c1",
    "4c1",
    "chair_1c4",
    "1c4",
    "2c5",
    "4h3",
    "3h4",
    "4h3_generic",
    "3h4_generic",
    "4h3_schematic",
    "3h4_schematic",
    "4h3_sideon",
    "3h4_sideon",
    "woerpel_4h3",
    "woerpel_3h4",
    "4e",
    "envelope_4e",
    "b25",
    "boat_b25",
    "boat",
    "4h5",
    "5h4",
    "half_chair",
    "half_chair_generic",
    "oxo_chair",
    "oxo_chair_4c1",
    "oxo_chair_1c4",
    "oxo_half_chair_4h3",
    "oxo_half_chair_3h4",
    "pyranose_oxo_4h3",
    "pyranose_oxo_3h4",
    "pyranose_oxo_4h3_sideon",
    "pyranose_oxo_3h4_sideon",
    "pyranose_oxo_4e_envelope",
    "pyranose_oxo_b25_boat",
    "pyranose_oxo_chair_4c1",
    "pyranose_oxo_chair_1c4",
})


def _norm_conf_token(raw: Any) -> str:
    return str(raw or "").strip().lower().replace(",", "")


def intent_allows_bare_pyranose(intent: Optional[Any]) -> bool:
    """Return True iff DisplayIntent explicitly requests Markush protection or any explicit pyranose/oxocarbenium conformer."""
    if intent is None:
        return False
    mp = getattr(intent, "markush_protect", None)
    if isinstance(mp, str) and mp.strip():
        return True
    if isinstance(mp, dict) and mp:
        return True
    for attr in ("conformer", "oxocarbenium_conformer"):
        if _norm_conf_token(getattr(intent, attr, None)) in _EXPLICIT_CHAIR_CONFORMERS:
            return True
    orients = getattr(intent, "orientations", None)
    if isinstance(orients, dict):
        for val in orients.values():
            if isinstance(val, dict):
                if _norm_conf_token(val.get("conformer")) in _EXPLICIT_CHAIR_CONFORMERS:
                    return True
                if _norm_conf_token(val.get("oxocarbenium_conformer")) in _EXPLICIT_CHAIR_CONFORMERS:
                    return True
    for ann in getattr(intent, "annotations", None) or ():
        if isinstance(ann, dict) and ann.get("kind") == "markush_pg":
            return True
    return False


class PyranoseChairPlugin:
    name = "pyranose"
    priority = 60

    def match(self, ir: ChemIR, *, allow_bare: bool = False) -> List[ScaffoldMatch]:
        matches: List[ScaffoldMatch] = []
        claimed: Set[str] = set()

        # 1. Explicit MotifTagIR hits
        for idx, motif in enumerate(ir.motifs):
            if motif.plugin != "pyranose":
                continue
            amap = dict(motif.atom_map)
            if "O6" in amap and "C2" in amap and "C6" in amap and "O5" not in amap:
                # Neu5Ac 2C5 ulopyranosonic numbering -> canonical chair slot mapping!
                slot_map = {
                    "O5": amap["O6"],
                    "C1": amap["C2"],
                    "C2": amap["C3"],
                    "C3": amap["C4"],
                    "C4": amap["C5"],
                    "C5": amap["C6"],
                }
                if "C7" in amap:
                    slot_map["C6"] = amap["C7"]
            else:
                slot_map = amap
            core_roles = ("O5", "C1", "C2", "C3", "C4", "C5")
            if not all(r in slot_map for r in core_roles):
                continue
            core_ids = {slot_map[r] for r in core_roles}
            if core_ids & claimed:
                continue
            claimed |= core_ids
            matches.append(
                ScaffoldMatch(
                    plugin_name=self.name,
                    core_atom_ids=core_ids,
                    atom_map=slot_map,
                    params=dict(motif.params),
                    match_id=motif.params.get("residue_id", f"pyr_{idx + 1}"),
                )
            )

        # 2. Automatic RDKit ring recognition on plain or non-closed-shell ChemIR (generic R/PG, radicals, endo-glycal, oxocarbenium)
        try:
            mol, id_to_idx = _ir_to_proxy_rdkit(ir)
        except Exception:
            return matches
        idx_to_id = {v: k for k, v in id_to_idx.items()}
        ir_atom_map = {a.id: a for a in ir.atoms}

        # Populate glycerol_carbons on explicit MotifTagIR matches (e.g. sugar_spec Neu5Ac / Kdo)
        for m_exp in matches:
            if "C5" in m_exp.atom_map and "C6" in m_exp.atom_map and "glycerol_carbons" not in m_exp.params:
                c5_ix = id_to_idx.get(m_exp.atom_map["C5"])
                c6_ix = id_to_idx.get(m_exp.atom_map["C6"])
                if c5_ix is not None and c6_ix is not None:
                    g_chain = _detect_glycerol_chain_rdkit(mol, c5_ix, c6_ix)
                    if g_chain:
                        m_exp.params["c6_kind"] = "glycerol"
                        m_exp.params["glycerol_carbons"] = [idx_to_id[ix] for ix in g_chain]

        _REVERSED_OXY_PREFIXES = (
            "H", "ME", "ET", "PR", "IPR", "BU", "TBU", "NBU", "PH", "BN", "BZ", "AC",
            "PIV", "PMB", "PG", "R", "TR", "ALL", "ALLOC", "MOM", "THP", "MEM", "BOM",
            "SEM", "EE", "TMS", "TES", "TBS", "TBDMS", "TIPS", "TBDPS", "TF", "TS",
            "MS", "NS", "BOC", "FMOC", "CBZ", "B", "P", "S",
        )

        def _is_sugar_oxy_dummy_label(raw_lbl: Optional[str]) -> bool:
            """True when a wildcard/R-group label explicitly denotes an oxygen-linked group (OBn, BnO, HO, AcO, OTBS, (OR)n)."""
            if not raw_lbl:
                return False
            s = str(raw_lbl).strip()
            # Strip outer Markush wrappers like "(OBn)3", "(OR)n", "[BnO]"
            s_clean = s.lstrip("([").split(")")[0].split("]")[0].strip()
            if not s_clean:
                return False
            u = s_clean.upper()
            if u in ("O", "OH", "HO", "OR", "RO", "OPG", "PGO", "PO"):
                return True
            if u.startswith("O") and len(u) >= 2 and s_clean[0] == "O":
                return True
            if u.endswith("O") and len(u) >= 2 and s_clean[-1] == "O":
                stem = u[:-1].rstrip("0123456789'")
                if stem in _REVERSED_OXY_PREFIXES:
                    return True
            return False

        def _is_sugar_het_or_generic(atom_ix: int) -> bool:
            sym = mol.GetAtomWithIdx(atom_ix).GetSymbol()
            if sym in ("O", "N", "S", "F"):
                return True
            aid_s = idx_to_id.get(atom_ix)
            if aid_s and aid_s in ir_atom_map:
                air = ir_atom_map[aid_s]
                if air.element in ("*", "R", "X"):
                    if _is_sugar_oxy_dummy_label(air.label):
                        return True
                    lbl_u = (air.label or "R").strip().lstrip("([").upper()
                    if lbl_u.endswith(("NH", "NH2", "NHAC", "NHBZ", "NHBOC", "N3")) or lbl_u.startswith("HN"):
                        return True
                    return lbl_u.startswith(("O", "N", "S", "PG", "PO", "LG", "NU", "R", "X"))
            return False

        ri = mol.GetRingInfo()
        for r_idx, ring in enumerate(ri.AtomRings()):
            if len(ring) != 6:
                continue
            ring_ids = {idx_to_id[ix] for ix in ring}
            if ring_ids & claimed:
                continue
            elems = [mol.GetAtomWithIdx(ix).GetSymbol() for ix in ring]
            if elems.count("O") != 1 or elems.count("C") != 5:
                continue
            ring_btypes = [
                mol.GetBondBetweenAtoms(ring[k], ring[(k + 1) % 6]).GetBondType()
                for k in range(6)
            ]
            o_pos = elems.index("O")
            o_idx = ring[o_pos]
            adj_a = ring[(o_pos + 1) % 6]
            adj_b = ring[(o_pos - 1) % 6]

            dbl_indices = [k for k, bt in enumerate(ring_btypes) if bt == Chem.BondType.DOUBLE]
            all_single = all(bt == Chem.BondType.SINGLE for bt in ring_btypes)
            is_endo_glycal = False
            is_oxocarbenium = False
            is_ring_alkene = False
            forced_step: Optional[int] = None

            if not all_single:
                if len(dbl_indices) != 1 or any(bt not in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE) for bt in ring_btypes):
                    continue
                dk = dbl_indices[0]
                da, db = ring[dk], ring[(dk + 1) % 6]
                if o_idx in (da, db):
                    # Intra-ring C1=O5+ oxocarbenium!
                    is_oxocarbenium = True
                    other_c = db if da == o_idx else da
                    forced_step = 1 if other_c == adj_a else -1
                elif da in (adj_a, adj_b) or db in (adj_a, adj_b):
                    # C1=C2 endo-glycal (one double-bond C is bonded directly to O5)!
                    is_endo_glycal = True
                    c1_cand = adj_a if adj_a in (da, db) else adj_b
                    forced_step = 1 if c1_cand == adj_a else -1
                else:
                    # Monounsaturated C2=C3 (Ferrier pyranose / 2,3-unsat delta-lactone) or C3=C4 pyranose!
                    is_ring_alkene = True

            # Law 4 projection gate: strained bis-fused 5-ring frameworks belong in flat Mills view,
            # EXCEPT clean bis-cis-fused 1,3-dioxolane cyclic acetals/ketals (e.g. 1,2:3,4-di-O-isopropylidene-alpha-D-Galp)
            # where every fused 5-ring is -O-C(R2)-O- on non-quaternary ring CH carbons and C5 is not 5-fused.
            ring_s = set(ring)
            ring_adj_edges = {
                frozenset((ring[k], ring[(k + 1) % 6])) for k in range(6)
            }
            fused_5_edge_count = 0
            all_clean_dioxolanes = True
            fused_5_exo_pairs: List[Tuple[int, int]] = []
            for r5 in ri.AtomRings():
                if len(r5) == 5:
                    shared = set(r5) & ring_s
                    if len(shared) == 2 and frozenset(shared) in ring_adj_edges:
                        fused_5_edge_count += 1
                        rem3 = [x for x in r5 if x not in shared]
                        rem_syms = sorted(mol.GetAtomWithIdx(x).GetSymbol() for x in rem3)
                        u_sh, v_sh = tuple(shared)
                        u_exo = [
                            n.GetIdx() for n in mol.GetAtomWithIdx(u_sh).GetNeighbors()
                            if n.GetIdx() not in ring_s and n.GetAtomicNum() > 1
                        ]
                        v_exo = [
                            n.GetIdx() for n in mol.GetAtomWithIdx(v_sh).GetNeighbors()
                            if n.GetIdx() not in ring_s and n.GetAtomicNum() > 1
                        ]
                        if (
                            rem_syms == ["C", "O", "O"]
                            and o_idx not in shared
                            and len(u_exo) == 1
                            and len(v_exo) == 1
                        ):
                            fused_5_exo_pairs.append((u_exo[0], v_exo[0]))
                        else:
                            all_clean_dioxolanes = False
            if fused_5_edge_count >= 2:
                both_o_adj_fused = (ri.NumAtomRings(adj_a) > 1) and (ri.NumAtomRings(adj_b) > 1)
                if (not all_clean_dioxolanes) or both_o_adj_fused:
                    continue

            # Distinguish C1 vs C5:
            def _is_acyl_or_aryl_c(c_atom: Chem.Atom, parent_idx: int) -> bool:
                """True for C-glycosyl carbonyl/amide/ester/nitrile/alkynyl/aryl carbons (not sp3 -CH2OH/-CH(OH)R)."""
                if c_atom.GetAtomicNum() != 6:
                    return False
                if c_atom.GetIsAromatic() or c_atom.IsInRing():
                    return True
                for b_x in c_atom.GetBonds():
                    other_x = b_x.GetOtherAtom(c_atom)
                    if other_x.GetIdx() == parent_idx:
                        continue
                    if b_x.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE):
                        return True
                return False

            def _score_as_c1(c_idx: int, other_idx: int) -> int:
                sc = 0
                atom_c = mol.GetAtomWithIdx(c_idx)
                c_air = ir_atom_map.get(idx_to_id.get(c_idx, ""))
                if c_air is not None and (c_air.radical > 0 or c_air.charge > 0):
                    sc += 5
                exo_c = [b.GetOtherAtom(atom_c) for b in atom_c.GetBonds() if b.GetOtherAtom(atom_c).GetIdx() not in ring_s and b.GetOtherAtom(atom_c).GetAtomicNum() > 1]
                if any(_is_sugar_het_or_generic(x.GetIdx()) or x.GetSymbol() == "Br" or x.GetSymbol() == "Cl" for x in exo_c):
                    sc += 4
                if any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(atom_c).GetIdx() not in ring_s for b in atom_c.GetBonds()):
                    sc += 4
                if len(exo_c) >= 2:
                    sc += 3
                if any(_is_acyl_or_aryl_c(x, c_idx) for x in exo_c):
                    sc += 3
                atom_o = mol.GetAtomWithIdx(other_idx)
                exo_o = [
                    b.GetOtherAtom(atom_o)
                    for b in atom_o.GetBonds()
                    if b.GetBondType() == Chem.BondType.SINGLE
                    and b.GetOtherAtom(atom_o).GetIdx() not in ring_s
                    and b.GetOtherAtom(atom_o).GetAtomicNum() > 1
                ]
                if len(exo_o) == 1 and exo_o[0].GetSymbol() == "C":
                    c6_cand = exo_o[0]

                    def _is_explicit_c6_oxy(nb_atom: Chem.Atom) -> bool:
                        if nb_atom.GetSymbol() == "O":
                            return True
                        nb_aid = idx_to_id.get(nb_atom.GetIdx())
                        if nb_aid and nb_aid in ir_atom_map:
                            nb_ir = ir_atom_map[nb_aid]
                            if nb_ir.element in ("*", "R", "X"):
                                return _is_sugar_oxy_dummy_label(nb_ir.label)
                        return False

                    c6_single_o = any(
                        b6.GetBondType() == Chem.BondType.SINGLE
                        and b6.GetOtherAtom(c6_cand).GetIdx() != other_idx
                        and _is_explicit_c6_oxy(b6.GetOtherAtom(c6_cand))
                        for b6 in c6_cand.GetBonds()
                    )
                    c6_has_unsat = any(
                        b6.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)
                        for b6 in c6_cand.GetBonds()
                    )
                    c6_has_n = any(
                        b6.GetOtherAtom(c6_cand).GetIdx() != other_idx and b6.GetOtherAtom(c6_cand).GetSymbol() == "N"
                        for b6 in c6_cand.GetBonds()
                    )
                    c6_has_f = any(
                        b6.GetOtherAtom(c6_cand).GetIdx() != other_idx and b6.GetOtherAtom(c6_cand).GetSymbol() == "F"
                        for b6 in c6_cand.GetBonds()
                    )
                    if c6_single_o and (not c6_has_unsat) and (not c6_has_n) and (not c6_has_f):
                        # Genuine sp3 C6 (-CH2OR or glycerol -CH(OR)-): decisive C5 signature
                        sc += 5
                    elif c6_single_o and c6_has_unsat and (not c6_has_n):
                        # Uronic acid C6 (-CO2H / -CO2R): moderate C5 signature (loses to C1-amide vs C5-CH2OR)
                        sc += 2
                    else:
                        # Clean tiebreaker for 6-deoxy sugars (L-Rhap, L-Fucp, including C-glycosides):
                        # prefer C5 having an exocyclic C6 (-CH3 / -CH2R) when candidate C1 lacks a matching carbon/methyl.
                        o_is_me = sum(1 for n in c6_cand.GetNeighbors() if n.GetAtomicNum() > 1) == 1
                        c_has_c = any(x.GetSymbol() == "C" for x in exo_c)
                        c_has_me = any(
                            x.GetSymbol() == "C" and sum(1 for n in x.GetNeighbors() if n.GetAtomicNum() > 1) == 1
                            for x in exo_c
                        )
                        if (not c_has_c) or (o_is_me and not c_has_me):
                            sc += 1
                return sc

            if forced_step is not None:
                step = forced_step
            else:
                sa = _score_as_c1(adj_a, adj_b)
                sb = _score_as_c1(adj_b, adj_a)
                if sa > sb:
                    step = 1
                elif sb > sa:
                    step = -1
                else:
                    # Symmetric tie-breaker (e.g. both C1 and C5 carry -CH2-R): prefer standard D-4C1 orientation
                    # with C5-C6 UP and maximum equatorial C2/C3/C4 substituents (C2=DOWN, C3=UP, C4=DOWN).
                    def _d_4c1_pref(st_dir: int) -> int:
                        cand_ord = [ring[(o_pos + k * st_dir) % 6] for k in range(6)]
                        umap = _detect_up_down_via_3d_embed(mol, cand_ord, id_to_idx)
                        pts = 0
                        c5_list = umap.get(cand_ord[5], [])
                        if c5_list and c5_list[0][1]:
                            pts += 4  # C5 substituent UP -> D-4C1
                        for r_pos, want_up in ((2, False), (3, True), (4, False)):
                            lst = umap.get(cand_ord[r_pos], [])
                            if lst and lst[0][1] == want_up:
                                pts += 1
                        return pts

                    step = 1 if _d_4c1_pref(1) >= _d_4c1_pref(-1) else -1
            ordered = [ring[(o_pos + k * step) % 6] for k in range(6)]  # [O5, C1, C2, C3, C4, C5]

            # Check if C1..C4 are predominantly hydroxy/heteroatom/generic-PG substituted
            hetero_count = 0
            for c_ix in ordered[1:5]:
                a = mol.GetAtomWithIdx(c_ix)
                if any(b.GetOtherAtom(a).GetIdx() not in ring_s and _is_sugar_het_or_generic(b.GetOtherAtom(a).GetIdx()) for b in a.GetBonds()):
                    hetero_count += 1
            c1_a = mol.GetAtomWithIdx(ordered[1])
            c1_has_exo_db = any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(c1_a).GetIdx() not in ring_s for b in c1_a.GetBonds())
            c1_exo_heavy = [b.GetOtherAtom(c1_a) for b in c1_a.GetBonds() if b.GetOtherAtom(c1_a).GetIdx() not in ring_s and b.GetOtherAtom(c1_a).GetAtomicNum() > 1]
            c1_has_acyl_c = any(_is_acyl_or_aryl_c(x, ordered[1]) for x in c1_exo_heavy)
            c5_a_chk = mol.GetAtomWithIdx(ordered[5])
            c5_has_oxy_c6 = any(
                b5.GetOtherAtom(c5_a_chk).GetIdx() not in ring_s
                and b5.GetOtherAtom(c5_a_chk).GetAtomicNum() == 6
                and any(
                    nb6.GetIdx() != ordered[5] and nb6.GetSymbol() == "O"
                    for nb6 in b5.GetOtherAtom(c5_a_chk).GetNeighbors()
                )
                for b5 in c5_a_chk.GetBonds()
            )
            c1_ir = ir_atom_map.get(idx_to_id.get(ordered[1], ""))
            ring_generic_labels = [
                (ir_atom_map[idx_to_id[nb.GetIdx()]].label or "")
                for r_ix in ordered[1:]
                for nb in mol.GetAtomWithIdx(r_ix).GetNeighbors()
                if nb.GetIdx() not in ring_s
                and idx_to_id.get(nb.GetIdx()) in ir_atom_map
                and ir_atom_map[idx_to_id[nb.GetIdx()]].element in ("*", "R", "X")
            ]
            c234_generic_labels = [
                (ir_atom_map[idx_to_id[nb.GetIdx()]].label or "")
                for r_ix in ordered[2:5]
                for nb in mol.GetAtomWithIdx(r_ix).GetNeighbors()
                if nb.GetIdx() not in ring_s
                and idx_to_id.get(nb.GetIdx()) in ir_atom_map
                and ir_atom_map[idx_to_id[nb.GetIdx()]].element in ("*", "R", "X")
            ]
            has_poly_pg = any(
                ("(" in lb and ")" in lb) or lb.strip().lstrip("([").upper().startswith(("OPG", "PGO", "PO", "PG"))
                for lb in c234_generic_labels
            )
            if allow_bare:
                min_het = 0
            elif has_poly_pg:
                min_het = 1
            elif (
                is_endo_glycal
                or is_oxocarbenium
                or is_ring_alkene
                or c1_has_exo_db
                or bool(ring_generic_labels)
                or (c1_has_acyl_c and c5_has_oxy_c6)
                or (c1_ir is not None and (c1_ir.radical > 0 or c1_ir.charge > 0))
            ):
                min_het = 2
            else:
                min_het = 3
            if hetero_count < min_het:
                continue

            # Determine orientation (clockwise from UP) & conformer using single 3D embed
            up_map = _detect_up_down_via_3d_embed(mol, ordered, id_to_idx)
            if fused_5_edge_count >= 2:
                exo_face_by_ix = {nb_ix: is_u for lst in up_map.values() for nb_ix, is_u in lst}
                if any(
                    (ua not in exo_face_by_ix) or (va not in exo_face_by_ix) or (exo_face_by_ix[ua] != exo_face_by_ix[va])
                    for ua, va in fused_5_exo_pairs
                ):
                    continue
            c5_exos = up_map.get(ordered[5], [])
            slot_map = {
                "O5": idx_to_id[ordered[0]],
                "C1": idx_to_id[ordered[1]],
                "C2": idx_to_id[ordered[2]],
                "C3": idx_to_id[ordered[3]],
                "C4": idx_to_id[ordered[4]],
                "C5": idx_to_id[ordered[5]],
            }
            exo_up_by_id: Dict[str, bool] = {}
            for c_ix, lst in up_map.items():
                for nb_ix, is_u in lst:
                    if nb_ix in idx_to_id:
                        exo_up_by_id[idx_to_id[nb_ix]] = is_u
            c5_exo_c = [
                b.GetOtherAtom(mol.GetAtomWithIdx(ordered[5]))
                for b in mol.GetAtomWithIdx(ordered[5]).GetBonds()
                if b.GetOtherAtom(mol.GetAtomWithIdx(ordered[5])).GetIdx() not in ring_s
                and b.GetOtherAtom(mol.GetAtomWithIdx(ordered[5])).GetAtomicNum() == 6
            ]
            extra_params: Dict[str, Any] = {}
            is_unsat_23 = (
                is_ring_alkene
                and mol.GetBondBetweenAtoms(ordered[2], ordered[3]).GetBondType() == Chem.BondType.DOUBLE
            )
            is_unsat_34 = (
                is_ring_alkene
                and (not is_unsat_23)
                and mol.GetBondBetweenAtoms(ordered[3], ordered[4]).GetBondType() == Chem.BondType.DOUBLE
            )
            if is_endo_glycal:
                extra_params["glycal"] = "endo_12"
            if is_oxocarbenium:
                extra_params["oxocarbenium"] = True
            if is_unsat_23:
                extra_params["unsat_edge"] = "C2=C3"
            elif is_unsat_34:
                extra_params["unsat_edge"] = "C3=C4"
            if c5_exo_c:
                acyclic_c = [a for a in c5_exo_c if not a.IsInRing()]
                c6_atom = acyclic_c[0] if acyclic_c else c5_exo_c[0]
                slot_map["C6"] = idx_to_id[c6_atom.GetIdx()]
                if not c6_atom.IsInRing():
                    g_chain = _detect_glycerol_chain_rdkit(mol, ordered[5], c6_atom.GetIdx())
                    if g_chain:
                        extra_params["c6_kind"] = "glycerol"
                        extra_params["glycerol_carbons"] = [idx_to_id[ix] for ix in g_chain]

            if "C6" in slot_map and slot_map["C6"] in exo_up_by_id:
                is_d_conf = bool(exo_up_by_id[slot_map["C6"]])
            else:
                is_d_conf = (c5_exos and c5_exos[0][1]) or not c5_exos
            if is_endo_glycal or is_unsat_23:
                conformer = "4H5" if is_d_conf else "5H4"
            elif is_oxocarbenium:
                conformer = "4H3" if is_d_conf else "3H4"
            else:
                conformer = "4C1" if is_d_conf else "1C4"

            # Kinetic anomeric effect (Giese/Crich): mono-substituted anomeric radical C1 keeps its
            # substituent equatorial (beta on 4C1) and leaves the axial alpha-face open for the radical dot.
            if c1_ir is not None and c1_ir.radical >= 1 and len(c1_exo_heavy) == 1:
                c1_sub_id = idx_to_id.get(c1_exo_heavy[0].GetIdx())
                if c1_sub_id:
                    exo_up_by_id[c1_sub_id] = is_d_conf

            claimed |= ring_ids
            matches.append(
                ScaffoldMatch(
                    plugin_name=self.name,
                    core_atom_ids=ring_ids,
                    atom_map=slot_map,
                    params={
                        "conformer": conformer,
                        "exo_up_by_id": exo_up_by_id,
                        "auto_matched": True,
                        **extra_params,
                    },
                    match_id=f"pyr_{len(matches) + 1}",
                )
            )

        return matches

    def _resolve_exo_up_map(self, ir: ChemIR, match: ScaffoldMatch) -> Dict[str, bool]:
        """Return atom_id -> is_up for all exocyclic atoms bonded to C1..C5."""
        if "exo_up_by_id" in match.params:
            return dict(match.params["exo_up_by_id"])

        # Reconstruct from ChemIR StereoIR / truth table params using 3D conformer or CIP parity
        conformer = match.params.get("conformer", "4C1")
        sugar_name = match.params.get("sugar")
        anomer = match.params.get("anomer", "alpha")
        amap = match.atom_map
        ring_set = {amap[r] for r in ("O5", "C1", "C2", "C3", "C4", "C5")}

        # Fallback to 3D embed on proxy RDKit Mol (works for standard AND modified/generic sugars!)
        try:
            mol, id_to_idx = _ir_to_proxy_rdkit(ir)
            idx_to_id = {v: k for k, v in id_to_idx.items()}
            ordered = [id_to_idx[amap[r]] for r in ("O5", "C1", "C2", "C3", "C4", "C5")]
            up_map = _detect_up_down_via_3d_embed(mol, ordered, id_to_idx)
            out: Dict[str, bool] = {}
            for _, lst in up_map.items():
                for nb_ix, is_u in lst:
                    if nb_ix in idx_to_id:
                        out[idx_to_id[nb_ix]] = is_u
            if out:
                match.params.setdefault("exo_up_by_id", dict(out))
                return out
        except Exception:
            pass
        return {}

    def layout_2d(
        self,
        ir: ChemIR,
        match: ScaffoldMatch,
        bond_len: float = 25.2,
        options: Optional[Dict[str, Any]] = None,
    ) -> LockedSubgraph:
        options = options or {}
        intent_opt = options.get("intent")
        raw_conf = (
            options.get("oxocarbenium_conformer")
            or options.get("conformer")
            or (
                (getattr(intent_opt, "oxocarbenium_conformer", None) or getattr(intent_opt, "conformer", None))
                if intent_opt is not None
                else None
            )
        )
        conformer = str(match.params.get("conformer", "4C1") if (not raw_conf or str(raw_conf).lower() == "auto") else raw_conf)
        conf_norm_in = conformer.strip().lower().replace(",", "")
        if conf_norm_in in ("flat_hexagon", "flat", "hexagon", "diacetonide_flat", "twist_boat_flat", "diacetonide_gal_flat"):
            want_flat = conf_norm_in in ("flat_hexagon", "flat", "hexagon")
            if not want_flat:
                # Auto-apply flat hexagon selectively to pyranoses bearing BOTH 1,2- and 3,4-fused 5-ring acetals
                # (e.g. CAS 4064-06-6 1,2:3,4-di-O-isopropylidene-alpha-D-Galp), keeping ordinary donor pyranoses in 4C1!
                amap_p = match.atom_map
                rset_p = {amap_p["O5"], amap_p["C1"], amap_p["C2"], amap_p["C3"], amap_p["C4"], amap_p["C5"]}
                def _has_fused_5ring(ra: str, rb: str) -> bool:
                    ea = [n for n in ir.neighbor_ids(amap_p[ra]) if n not in rset_p and ir.atom_by_id(n).element in ("O", "N", "S")]
                    eb = [n for n in ir.neighbor_ids(amap_p[rb]) if n not in rset_p and ir.atom_by_id(n).element in ("O", "N", "S")]
                    for oa in ea:
                        na = set(ir.neighbor_ids(oa)) - rset_p
                        for ob in eb:
                            if na & (set(ir.neighbor_ids(ob)) - rset_p):
                                return True
                    return False
                want_flat = _has_fused_5ring("C1", "C2") and _has_fused_5ring("C3", "C4")
            if want_flat:
                return self._layout_flat_hexagon(ir, match, bond_len=bond_len, options=options)
        if conf_norm_in in ("chair", "chair_4c1", "4c1"):
            conformer = "4C1"
        elif conf_norm_in in ("chair_1c4", "1c4"):
            conformer = "1C4"
        if conformer.lower() == "auto":
            exo_probe = self._resolve_exo_up_map(ir, match)
            c6_probe = match.atom_map.get("C6")
            conformer = ("4C1" if exo_probe[c6_probe] else "1C4") if (c6_probe and c6_probe in exo_probe) else "4C1"
        view = str(options.get("view", match.params.get("view", "default")))
        is_1c4 = conformer.upper().replace(",", "") in (
            "1C4", "2C5", "5H4", "3H4", "CHAIR_1C4",
            "3H4_GENERIC", "3H4_SCHEMATIC", "3H4_SIDEON", "WOERPEL_3H4",
            "OXO_CHAIR_1C4", "PYRANOSE_OXO_CHAIR_1C4", "PYRANOSE_OXO_3H4_SIDEON",
        )
        is_xflip = view == "x_flip"
        is_yflip = view == "y_flip"

        amap = match.atom_map
        c4, c3, c2, c1, o5, c5 = amap["C4"], amap["C3"], amap["C2"], amap["C1"], amap["O5"], amap["C5"]
        ring_ids = {o5, c1, c2, c3, c4, c5}
        b_ord_map = {(b.a, b.b): b.order for b in ir.bonds} | {(b.b, b.a): b.order for b in ir.bonds}
        bond_ir_map = {(b.a, b.b): b for b in ir.bonds} | {(b.b, b.a): b for b in ir.bonds}
        defined_stereo_atoms: Set[str] = {
            st.atoms[0]
            for st in ir.stereo
            if st.kind == "tetrahedral"
            and st.atoms
            and (st.value in ("R", "S") or st.params.get("parity") in ("CW", "CCW"))
        }
        unassigned_stereo_atoms: Set[str] = {
            st.atoms[0]
            for st in ir.stereo
            if st.kind == "tetrahedral"
            and st.atoms
            and st.atoms[0] not in defined_stereo_atoms
            and (st.value == "?" or st.source == "unspecified")
        }
        _DISP_TO_CDXML = {
            "wavy": "Wavy",
            "wedge": "WedgeBegin",
            "hash": "WedgedHashBegin",
            "plain": "",
            "bold": "Bold",
        }
        is_endo_glycal = (match.params.get("glycal") == "endo_12") or (b_ord_map.get((c1, c2), 1.0) >= 2.0)
        is_oxocarbenium = (not is_endo_glycal) and (
            bool(match.params.get("oxocarbenium")) or (b_ord_map.get((c1, o5), 1.0) >= 2.0)
        )
        is_unsat_23 = (
            (not is_endo_glycal)
            and (not is_oxocarbenium)
            and ((match.params.get("unsat_edge") == "C2=C3") or (b_ord_map.get((c2, c3), 1.0) >= 2.0))
        )
        is_unsat_34 = (
            (not is_endo_glycal)
            and (not is_oxocarbenium)
            and (not is_unsat_23)
            and ((match.params.get("unsat_edge") == "C3=C4") or (b_ord_map.get((c3, c4), 1.0) >= 2.0))
        )

        oxo_mode = ""
        if is_oxocarbenium:
            is_bare_oxo = _is_bare_or_schematic_oxo(ir, amap, ring_ids)
            oxo_mode, is_1c4 = _resolve_oxo_mode(raw_conf, is_1c4, is_bare_oxo)
            if oxo_mode in ("4H3_sideon", "3H4_sideon", "B25"):
                is_xflip = False
                is_yflip = False

        if is_endo_glycal or is_unsat_23:
            effective_conformer = "5H4" if is_1c4 else "4H5"
            if is_yflip:
                rel_verts = HALF_CHAIR_5H4_YFLIP_REL if is_1c4 else HALF_CHAIR_4H5_YFLIP_REL
            elif is_xflip:
                rel_verts = HALF_CHAIR_5H4_XFLIP_REL if is_1c4 else HALF_CHAIR_4H5_XFLIP_REL
            else:
                rel_verts = HALF_CHAIR_5H4_REL if is_1c4 else HALF_CHAIR_4H5_REL
            lobes_table = chair_exo_lobes(effective_conformer, view, glycal=True, oxocarbenium=False)
        elif is_oxocarbenium:
            if oxo_mode == "chair_4C1" or (is_yflip and not is_1c4 and oxo_mode not in ("4E", "4H3_sideon", "3H4_sideon", "B25")):
                effective_conformer = "4C1"
                if is_yflip:
                    rel_verts = PYRANOSE_OXO_CHAIR_4C1_YFLIP_REL
                elif is_xflip:
                    rel_verts = PYRANOSE_OXO_CHAIR_4C1_XFLIP_REL
                else:
                    rel_verts = PYRANOSE_OXO_CHAIR_4C1_REL
                lobes_table = chair_exo_lobes("4C1", view, glycal=False, oxocarbenium=False)
            elif oxo_mode == "chair_1C4" or (is_yflip and is_1c4 and oxo_mode not in ("4E", "4H3_sideon", "3H4_sideon", "B25")):
                effective_conformer = "1C4"
                if is_yflip:
                    rel_verts = PYRANOSE_OXO_CHAIR_1C4_YFLIP_REL
                elif is_xflip:
                    rel_verts = PYRANOSE_OXO_CHAIR_1C4_XFLIP_REL
                else:
                    rel_verts = PYRANOSE_OXO_CHAIR_1C4_REL
                lobes_table = chair_exo_lobes("1C4", view, glycal=False, oxocarbenium=False)
            elif oxo_mode == "4E":
                effective_conformer = "4E"
                rel_verts = {k: (x, -y) for k, (x, y) in PYRANOSE_OXO_4E_ENVELOPE_REL.items()} if is_xflip else PYRANOSE_OXO_4E_ENVELOPE_REL
                lobes_table = chair_exo_lobes("4E", view, glycal=False, oxocarbenium=False)
            elif oxo_mode == "4H3_sideon":
                effective_conformer = "4H3_sideon"
                rel_verts = PYRANOSE_OXO_4H3_SIDEON_REL
                lobes_table = chair_exo_lobes("4H3_sideon", "default", glycal=False, oxocarbenium=False)
            elif oxo_mode == "3H4_sideon":
                effective_conformer = "3H4_sideon"
                rel_verts = PYRANOSE_OXO_3H4_SIDEON_REL
                lobes_table = chair_exo_lobes("3H4_sideon", "default", glycal=False, oxocarbenium=False)
            elif oxo_mode == "B25":
                effective_conformer = "B25"
                rel_verts = PYRANOSE_OXO_B25_BOAT_REL
                lobes_table = chair_exo_lobes("B25", "default", glycal=False, oxocarbenium=False)
            else:
                effective_conformer = "3H4" if is_1c4 else "4H3"
                if is_xflip:
                    rel_verts = OXO_HALF_CHAIR_3H4_XFLIP_REL if is_1c4 else OXO_HALF_CHAIR_4H3_XFLIP_REL
                else:
                    rel_verts = OXO_HALF_CHAIR_3H4_REL if is_1c4 else OXO_HALF_CHAIR_4H3_REL
                lobes_table = chair_exo_lobes(effective_conformer, view, glycal=False, oxocarbenium=True)
        elif is_yflip:
            effective_conformer = conformer
            rel_verts = CHAIR_1C4_YFLIP_REL if is_1c4 else CHAIR_4C1_YFLIP_REL
            lobes_table = chair_exo_lobes(effective_conformer, view, glycal=False, oxocarbenium=False)
        elif is_xflip:
            effective_conformer = conformer
            rel_verts = CHAIR_1C4_XFLIP_REL if is_1c4 else CHAIR_4C1_XFLIP_REL
            lobes_table = chair_exo_lobes(effective_conformer, view, glycal=False, oxocarbenium=False)
        else:
            effective_conformer = conformer
            rel_verts = CHAIR_1C4_REL if is_1c4 else CHAIR_4C1_REL
            lobes_table = chair_exo_lobes(effective_conformer, view, glycal=False, oxocarbenium=False)

        coords: Dict[str, Tuple[float, float]] = {}
        for role in ("O5", "C1", "C2", "C3", "C4", "C5"):
            rx, ry = rel_verts[role]
            coords[amap[role]] = (rx * bond_len, ry * bond_len)

        ring_pts_xy = [coords[amap[r]] for r in ("O5", "C1", "C2", "C3", "C4", "C5")]
        extra_crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]] = []
        if is_oxocarbenium and oxo_mode in ("4H3_sideon", "3H4_sideon"):
            # Family 3: Stereoelectronic side-on horizontal half-chair:
            # C2->C1 WedgeBegin, centered horizontal C1=O5 in front (z=+10), C5->O5 WedgeBegin,
            # rear C3-C4 crossing cleanly behind C1=O5 (z=-5).
            bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = {
                (c2, c1): {"display": "WedgeBegin", "b": c2, "e": c1},
                (c1, o5): {"display": "", "b": c1, "e": o5, "double_position": "Center"},
                (c5, o5): {"display": "WedgeBegin", "b": c5, "e": o5},
                (c2, c3): {"display": "", "b": c2, "e": c3},
                (c3, c4): {"display": "", "b": c3, "e": c4},
                (c4, c5): {"display": "", "b": c4, "e": c5},
            }
            z_overrides: Dict[Tuple[str, str], int] = {(c1, o5): 10, (c3, c4): -5}
            extra_crossing_pairs.append(((c1, o5), (c3, c4)))
        elif is_oxocarbenium and oxo_mode == "B25":
            # Family 4: B2,5 boat: C4-C3 flat horizontal front floor Bold (z=+10),
            # C5->C4 WedgeBegin, C2->C3 WedgeBegin, O5=C1 horizontal upper bridge with inner double bond below.
            bond_styles = {
                (c4, c3): {"display": "Bold", "b": c4, "e": c3},
                (c5, c4): {"display": "WedgeBegin", "b": c5, "e": c4},
                (c2, c3): {"display": "WedgeBegin", "b": c2, "e": c3},
                (o5, c1): {"display": "", "b": o5, "e": c1, "double_position": _ring_double_pos(coords[o5], coords[c1], ring_pts_xy)},
                (c5, o5): {"display": "", "b": c5, "e": o5},
                (c1, c2): {"display": "", "b": c1, "e": c2},
            }
            z_overrides = {(c4, c3): 10}
        elif is_yflip:
            # True 3D R_y(180 deg) viewed from above: O5-C5 is FRONT BOTTOM Bold (z=+10),
            # C1->O5 WedgeBegin, C5->C4 WedgeEnd (C2-C3 is back top).
            bond_styles = {
                (c1, o5): (
                    {"display": "", "b": c1, "e": o5, "double_position": _ring_double_pos(coords[c1], coords[o5], ring_pts_xy)}
                    if is_oxocarbenium
                    else ({"display": "", "b": c1, "e": o5} if is_endo_glycal else {"display": "WedgeBegin", "b": c1, "e": o5})
                ),
                (o5, c5): {"display": "Bold", "b": o5, "e": c5},
                (c5, c4): {"display": "WedgeEnd", "b": c5, "e": c4},
                (c4, c3): (
                    {"display": "", "b": c4, "e": c3, "double_position": _ring_double_pos(coords[c4], coords[c3], ring_pts_xy)}
                    if is_unsat_34
                    else {"display": "", "b": c4, "e": c3}
                ),
                (c3, c2): (
                    {"display": "", "b": c3, "e": c2, "double_position": _ring_double_pos(coords[c3], coords[c2], ring_pts_xy)}
                    if is_unsat_23
                    else {"display": "", "b": c3, "e": c2}
                ),
                (c2, c1): (
                    {"display": "", "b": c2, "e": c1, "double_position": _ring_double_pos(coords[c2], coords[c1], ring_pts_xy)}
                    if is_endo_glycal
                    else {"display": "", "b": c2, "e": c1}
                ),
            }
            z_overrides = {(o5, c5): 10}
        elif is_xflip:
            # 3D X-axis flip: C5-O5 is Bold front (z=+10), C3-C2 is rear
            bond_styles = {
                (c4, c5): {"display": "WedgeBegin", "b": c4, "e": c5},
                (c5, o5): {"display": "Bold", "b": c5, "e": o5},
                (o5, c1): (
                    {"display": "", "b": o5, "e": c1, "double_position": _ring_double_pos(coords[o5], coords[c1], ring_pts_xy)}
                    if is_oxocarbenium
                    else ({"display": "", "b": o5, "e": c1} if is_endo_glycal else {"display": "WedgeEnd", "b": o5, "e": c1})
                ),
                (c2, c1): (
                    {"display": "", "b": c2, "e": c1, "double_position": _ring_double_pos(coords[c2], coords[c1], ring_pts_xy)}
                    if is_endo_glycal
                    else {"display": "", "b": c1, "e": c2}
                ),
                (c2, c3): (
                    {"display": "", "b": c2, "e": c3, "double_position": _ring_double_pos(coords[c2], coords[c3], ring_pts_xy)}
                    if is_unsat_23
                    else {"display": "", "b": c2, "e": c3}
                ),
                (c3, c4): (
                    {"display": "", "b": c3, "e": c4, "double_position": _ring_double_pos(coords[c3], coords[c4], ring_pts_xy)}
                    if is_unsat_34
                    else {"display": "", "b": c3, "e": c4}
                ),
            }
            z_overrides = {(c5, o5): 10}
        elif is_endo_glycal:
            # 4H5/5H4 endo-glycal C1=C2: planar sp2 C1=C2 -> plain line with desktop-ChemDraw-exact inner double bond
            bond_styles = {
                (c4, c3): {"display": "WedgeBegin", "b": c4, "e": c3},
                (c3, c2): {"display": "Bold", "b": c3, "e": c2},
                (c2, c1): {"display": "", "b": c2, "e": c1, "double_position": _ring_double_pos(coords[c2], coords[c1], ring_pts_xy)},
                (c1, o5): {"display": "", "b": c1, "e": o5},
                (o5, c5): {"display": "", "b": o5, "e": c5},
                (c5, c4): {"display": "", "b": c5, "e": c4},
            }
            z_overrides = {(c3, c2): 10}
        elif is_unsat_23:
            # 2,3-unsaturated Ferrier pyranose & 2,3-unsaturated delta-lactone half-chair:
            # planar front C3=C2 with inner double bond and flush plain C4-C3 / C2-C1 joins.
            bond_styles = {
                (c4, c3): {"display": "", "b": c4, "e": c3},
                (c3, c2): {"display": "Bold", "b": c3, "e": c2, "double_position": _ring_double_pos(coords[c3], coords[c2], ring_pts_xy)},
                (c2, c1): {"display": "", "b": c2, "e": c1},
                (c1, o5): {"display": "", "b": c1, "e": o5},
                (o5, c5): {"display": "", "b": o5, "e": c5},
                (c5, c4): {"display": "", "b": c5, "e": c4},
            }
            z_overrides = {(c3, c2): 10}
        elif is_unsat_34:
            # 3,4-unsaturated pyranose: planar C4=C3 with inner double bond, Bold C3-C2 front edge, WedgeEnd C2-C1.
            bond_styles = {
                (c4, c3): {"display": "", "b": c4, "e": c3, "double_position": _ring_double_pos(coords[c4], coords[c3], ring_pts_xy)},
                (c3, c2): {"display": "Bold", "b": c3, "e": c2},
                (c2, c1): {"display": "WedgeEnd", "b": c2, "e": c1},
                (c1, o5): {"display": "", "b": c1, "e": o5},
                (o5, c5): {"display": "", "b": o5, "e": c5},
                (c5, c4): {"display": "", "b": c5, "e": c4},
            }
            z_overrides = {(c3, c2): 10}
        elif is_oxocarbenium:
            # Chair-direct (4C1/1C4), 4E envelope, and 60-deg-sidewall 4H3/3H4 oxocarbenium bond styles:
            # C4->C3 WedgeBegin, C3-C2 Bold, C2->C1 WedgeEnd (flush Bold miter), O5=C1 desktop-ChemDraw-exact inner double bond.
            bond_styles = {
                (c4, c3): {"display": "WedgeBegin", "b": c4, "e": c3},
                (c3, c2): {"display": "Bold", "b": c3, "e": c2},
                (c2, c1): {"display": "WedgeEnd", "b": c2, "e": c1},
                (c1, o5): {"display": "", "b": c1, "e": o5, "double_position": _ring_double_pos(coords[c1], coords[o5], ring_pts_xy)},
                (o5, c5): {"display": "", "b": o5, "e": c5},
                (c5, c4): {"display": "", "b": c5, "e": c4},
            }
            z_overrides = {(c3, c2): 10}
        else:
            # Standard chair: C3-C2 is Bold front (z=+10), O5-C5 is rear
            bond_styles = {
                (c4, c3): {"display": "WedgeBegin", "b": c4, "e": c3},
                (c3, c2): {"display": "Bold", "b": c3, "e": c2},
                (c2, c1): {"display": "WedgeEnd", "b": c2, "e": c1},
                (c1, o5): {"display": "", "b": c1, "e": o5},
                (o5, c5): {"display": "", "b": o5, "e": c5},
                (c5, c4): {"display": "", "b": c5, "e": c4},
            }
            z_overrides = {(c3, c2): 10}

        exo_up_map = self._resolve_exo_up_map(ir, match)
        anom_style = str(options.get("anomeric_bond_style", "auto")).lower()
        exocyclic_sites: List[ExocyclicSite] = []
        internal_ids: Set[str] = set(ring_ids)
        protected_tail_ids: Set[str] = set()
        c6_rotamer_atoms: List[Tuple[str, str]] = []  # (c6_id, c6_sub_id)

        # Smart compact C5-C6-OR up-right flip over O5 when a 4C1 chair carries a sphere / bulky
        # substituent at C4-eq (e.g. 4-O-Man-sphere-2,3,6-tri-O-Bn-alpha-D-Glcp-OMe) without C2 axial-UP clash.
        effective_c6_rot_opt = options.get("c6_rotamer")
        use_compact_c6_up_right = False
        if (
            (not is_1c4)
            and (not is_xflip)
            and (not is_yflip)
            and (not is_endo_glycal)
            and (not is_oxocarbenium)
            and str(effective_c6_rot_opt or "").lower() != "left"
            and "C6" in amap
            and ir.atom_by_id(amap["C6"]).element == "C"
        ):
            c6_id_chk = amap["C6"]
            c6_ex_chk = [x for x in ir.neighbor_ids(c6_id_chk) if x != c5]
            c2_has_ax_up = any(exo_up_map.get(x, False) for x in ir.neighbor_ids(c2) if x not in ring_ids)
            c4_ex_chk = [x for x in ir.neighbor_ids(c4) if x not in ring_ids]
            has_46_ring_chk = any(
                bool((set(ir.neighbor_ids(o4c)) & set(ir.neighbor_ids(o6c))) - ring_ids - {c6_id_chk})
                for o4c in c4_ex_chk
                for o6c in c6_ex_chk
            )
            if len(c6_ex_chk) == 1 and (not c2_has_ax_up) and (not has_46_ring_chk):
                def _is_ball_ph(aid_b: str) -> bool:
                    try:
                        ab = ir.atom_by_id(aid_b)
                    except KeyError:
                        return False
                    return ab.role == "ball_placeholder" or aid_b.startswith("__ball_ph_")

                c4_eq_has_ball = False
                for nb4 in c4_ex_chk:
                    if exo_up_map.get(nb4, False):
                        continue
                    if _is_ball_ph(nb4) or any(_is_ball_ph(x2) for x2 in ir.neighbor_ids(nb4) if x2 != c4):
                        c4_eq_has_ball = True
                        break
                has_c4_eq = any(not exo_up_map.get(nb4, False) for nb4 in c4_ex_chk)
                if c4_eq_has_ball or (has_c4_eq and bool(options.get("_c4_eq_has_sphere"))):
                    use_compact_c6_up_right = True
                    effective_c6_rot_opt = "right"

        ring_order = (o5, c1, c2, c3, c4, c5)
        sp2_ring_atoms: Set[str] = set()
        for rk in range(6):
            ru, rv = ring_order[rk], ring_order[(rk + 1) % 6]
            if b_ord_map.get((ru, rv), 1.0) >= 2.0:
                sp2_ring_atoms.add(ru)
                sp2_ring_atoms.add(rv)

        # Place exocyclic anchor stubs on C1..C5 directly from analytical 3D projection priors
        # (C1 axial stays strictly vertical dx=0; C2 equatorial on 4C1/4H3 starts strictly DOWN-LEFT).
        for role in ("C1", "C2", "C3", "C4", "C5"):
            cid = amap[role]
            cxy = coords[cid]
            nbs = [nb for nb in ir.neighbor_ids(cid) if nb not in ring_ids]
            rk_idx = ("O5", "C1", "C2", "C3", "C4", "C5").index(role)
            p_prev_xy = coords[amap[("O5", "C1", "C2", "C3", "C4", "C5")[(rk_idx - 1) % 6]]]
            p_next_xy = coords[amap[("O5", "C1", "C2", "C3", "C4", "C5")[(rk_idx + 1) % 6]]]
            # Check for 3- or 4-membered spiro ring on this vertex (e.g. C1 diazirine/epoxide)
            spiro_placed: Set[str] = set()
            if len(nbs) == 2 and cid not in sp2_ring_atoms:
                na, nb_s = nbs[0], nbs[1]
                nbs_a = set(ir.neighbor_ids(na)) - {cid}
                nbs_b = set(ir.neighbor_ids(nb_s)) - {cid}
                is_spiro_3 = nb_s in nbs_a
                is_spiro_4 = (not is_spiro_3) and any((x not in ring_ids) and (x in nbs_b) for x in nbs_a)
                if is_spiro_3 or is_spiro_4:
                    if role == "C1":
                        bis_deg = 0.5 * (lobes_table["C1"]["up"][0][0] + lobes_table["C1"]["down"][0][0])
                    else:
                        v1_s = (p_prev_xy[0] - cxy[0], p_prev_xy[1] - cxy[1])
                        v2_s = (p_next_xy[0] - cxy[0], p_next_xy[1] - cxy[1])
                        n1_s = math.hypot(*v1_s) or 1.0
                        n2_s = math.hypot(*v2_s) or 1.0
                        bis_deg = math.degrees(math.atan2(-(v1_s[1] / n1_s + v2_s[1] / n2_s), -(v1_s[0] / n1_s + v2_s[0] / n2_s)))
                    half_ang = 30.0 if is_spiro_3 else 45.0
                    # Glyph-aware clearance for 3-membered spiro rings where BOTH ring vertices bear
                    # explicit heteroatom labels (e.g. diaziridine NH-NH, diazirine N=N, dioxirane O-O):
                    # scale edge length from label_size/bond_len so the connecting N-N / N=N bond stays
                    # crisp across both thesis_clean (25.2 pt) and standard_acs (14.4 pt) styles.
                    spiro_len_bl = 1.0
                    if is_spiro_3:
                        el_a_sp = str(ir.atom_by_id(na).element or "C")
                        el_b_sp = str(ir.atom_by_id(nb_s).element or "C")
                        if el_a_sp != "C" and el_b_sp != "C":
                            lsz_opt = float(options.get("label_size") or (0.50 * bond_len))
                            lbl_ratio = lsz_opt / max(bond_len, 1.0)
                            spiro_len_bl = max(1.26, min(1.42, 0.62 + 1.35 * lbl_ratio))
                    up_a = bool(exo_up_map.get(na, True))
                    up_b = bool(exo_up_map.get(nb_s, False))
                    if up_a == up_b:
                        ordered_sp = (na, nb_s)
                        angs_sp = (bis_deg - half_ang, bis_deg + half_ang)
                    elif up_a:
                        ordered_sp = (na, nb_s)
                        angs_sp = (bis_deg - half_ang, bis_deg + half_ang)
                    else:
                        ordered_sp = (nb_s, na)
                        angs_sp = (bis_deg - half_ang, bis_deg + half_ang)
                    for sp_n, sp_ang in zip(ordered_sp, angs_sp):
                        uv_s = _unit_vec(sp_ang)
                        sxy_s = (cxy[0] + uv_s[0] * bond_len * spiro_len_bl, cxy[1] + uv_s[1] * bond_len * spiro_len_bl)
                        coords[sp_n] = sxy_s
                        spiro_placed.add(sp_n)
                        exocyclic_sites.append(
                            ExocyclicSite(
                                core_atom_id=cid,
                                sub_atom_id=sp_n,
                                core_xy=cxy,
                                sub_xy=sxy_s,
                                dir_vec=uv_s,
                                length_bl=spiro_len_bl,
                                is_up=exo_up_map.get(sp_n),
                                display="",
                            )
                        )

            # For non-spiro quaternary C1 with unassigned stereo, deterministically assign carbon branches
            # to the UP/equatorial slot and heteroatoms (O/N/S) to the DOWN/axial slot so two branches never collide.
            quat_c1_up: Dict[str, bool] = {}
            if (
                role == "C1"
                and len(nbs) >= 2
                and not spiro_placed
                and cid not in sp2_ring_atoms
                and all(b_ord_map.get((cid, x), 1.0) < 2.0 for x in nbs)
            ):
                missing_exo = [x for x in nbs if x not in exo_up_map]
                if (cid not in defined_stereo_atoms) or missing_exo:
                    if len(nbs) == 2 and len(missing_exo) == 1 and cid in defined_stereo_atoms:
                        known_nb = next(x for x in nbs if x in exo_up_map)
                        quat_c1_up[missing_exo[0]] = not exo_up_map[known_nb]
                    else:
                        c1_sorted = sorted(
                            nbs,
                            key=lambda nid: (1 if ir.atom_by_id(nid).element in ("O", "N", "S", "F", "Cl", "Br", "I") else 0, nid),
                        )
                        # Anomeric effect: heteroatom/electronegative group occupies the axial slot,
                        # alkyl/carbon group occupies the equatorial slot (4C1: eq=up, ax=down; 1C4: eq=down, ax=up).
                        quat_c1_up[c1_sorted[0]] = not is_1c4
                        for other_nb in c1_sorted[1:]:
                            quat_c1_up[other_nb] = is_1c4

            for nb in nbs:
                if nb in spiro_placed:
                    continue
                if cid in sp2_ring_atoms or b_ord_map.get((cid, nb), 1.0) >= 2.0:
                    # Planar sp2 substituent along outward bisector (with clean lactone/alkene overrides on C2=C3)
                    sgn_sp2 = -1.0 if is_xflip else 1.0
                    if is_unsat_23 and role == "C1" and b_ord_map.get((cid, nb), 1.0) >= 2.0:
                        uv = _unit_vec(sgn_sp2 * (-12.0 if is_1c4 else +12.0))
                    elif is_unsat_23 and role == "C2" and not is_1c4:
                        uv = _unit_vec(sgn_sp2 * 116.0)
                    else:
                        v1 = (p_prev_xy[0] - cxy[0], p_prev_xy[1] - cxy[1])
                        v2 = (p_next_xy[0] - cxy[0], p_next_xy[1] - cxy[1])
                        n1 = math.hypot(*v1) or 1.0
                        n2 = math.hypot(*v2) or 1.0
                        bx = -(v1[0] / n1 + v2[0] / n2)
                        by = -(v1[1] / n1 + v2[1] / n2)
                        bln = math.hypot(bx, by)
                        if bln < 1e-4:
                            uv = (0.0, -1.0) if oxo_mode == "4H3_sideon" else (0.0, 1.0)
                        else:
                            uv = (bx / bln, by / bln)
                            if oxo_mode not in ("4H3_sideon", "3H4_sideon", "B25"):
                                rcx_s = sum(p[0] for p in ring_pts_xy) / 6.0
                                rcy_s = sum(p[1] for p in ring_pts_xy) / 6.0
                                if uv[0] * (cxy[0] - rcx_s) + uv[1] * (cxy[1] - rcy_s) < 0.0:
                                    uv = (-uv[0], -uv[1])
                    sxy = (cxy[0] + uv[0] * bond_len, cxy[1] + uv[1] * bond_len)
                    coords[nb] = sxy
                    if oxo_mode in ("4H3_sideon", "3H4_sideon", "B25") or is_unsat_23:
                        protected_tail_ids.add(nb)
                    exocyclic_sites.append(
                        ExocyclicSite(
                            core_atom_id=cid,
                            sub_atom_id=nb,
                            core_xy=cxy,
                            sub_xy=sxy,
                            dir_vec=uv,
                            length_bl=1.0,
                            is_up=None,
                            display="",
                        )
                    )
                    continue

                b_ir = bond_ir_map.get((cid, nb))
                b_disp_ir = (b_ir.display or "").strip().lower() if (b_ir and b_ir.display) else ""
                has_stereo_at_c = cid in defined_stereo_atoms
                is_c1_rad = (role == "C1" and len(nbs) == 1 and int(ir.atom_by_id(cid).radical or 0) >= 1)
                if is_c1_rad:
                    # Kinetic anomeric effect (Giese/Crich): unpaired electron occupies the axial alpha-face
                    # (straight DOWN on 4C1), so the exocyclic substituent ALWAYS occupies the equatorial beta-slot!
                    is_up = not is_1c4
                else:
                    is_up = quat_c1_up[nb] if nb in quat_c1_up else exo_up_map.get(nb, False)
                face_key = "up" if is_up else "down"
                lobe_degs, len_bl, is_ax = lobes_table[role][face_key]
                ang_deg = lobe_degs[0]
                disp_exo = ""
                set_bond_style_explicit = False
                is_up_site: Optional[bool] = is_up
                if b_disp_ir in _DISP_TO_CDXML:
                    disp_exo = _DISP_TO_CDXML[b_disp_ir]
                    set_bond_style_explicit = True
                is_unassigned_c1 = (
                    role == "C1"
                    and (not is_c1_rad)
                    and (cid in unassigned_stereo_atoms)
                    and (not b_disp_ir)
                    and anom_style != "plain"
                )
                if (not is_c1_rad) and (not is_1c4) and len(nbs) == 1 and role == "C1" and (
                    b_disp_ir == "wavy"
                    or anom_style == "wavy"
                    or is_unassigned_c1
                    or (nb not in exo_up_map and not has_stereo_at_c and not b_disp_ir)
                ):
                    # Bisector between beta-equatorial and alpha-axial (+37.4 deg down-right on 4C1)
                    ang_deg = -37.4 if is_xflip else +37.4
                    len_bl = 1.0
                    is_ax = False
                    protected_tail_ids.add(nb)
                    if b_disp_ir == "wavy" or anom_style == "wavy" or is_unassigned_c1:
                        disp_exo = "Wavy"
                        set_bond_style_explicit = True
                        is_up_site = None
                elif is_1c4 and len(nbs) == 1 and role == "C1" and (
                    b_disp_ir == "wavy" or anom_style == "wavy" or is_unassigned_c1
                ):
                    disp_exo = "Wavy"
                    set_bond_style_explicit = True
                    is_up_site = None
                    ang_deg = 0.5 * (lobes_table["C1"]["up"][0][0] + lobes_table["C1"]["down"][0][0])
                    len_bl = 1.0
                    is_ax = False
                    protected_tail_ids.add(nb)
                elif (
                    role == "C1"
                    and (not is_c1_rad)
                    and (cid in unassigned_stereo_atoms)
                    and (not b_disp_ir)
                    and len(nbs) == 2
                    and not spiro_placed
                ):
                    # Unassigned quaternary C1 on a 3D chair: NEVER emit a contradictory Wavy bond
                    # alongside an equatorial plain bond; draw BOTH bonds as clean plain solid bonds
                    # (heteroatom axial via anomeric effect, carbon equatorial).
                    disp_exo = "Solid"
                    set_bond_style_explicit = True
                elif not is_1c4 and len(nbs) == 1 and role == "C2" and (
                    b_disp_ir == "wavy"
                    or (nb not in exo_up_map and not has_stereo_at_c)
                ):
                    # Point down-left below front bold C3-C2 instead of straight up into O5
                    ang_deg = -125.0 if is_xflip else +125.0
                    len_bl = 1.0
                    is_ax = False
                    protected_tail_ids.add(nb)
                    if b_disp_ir == "wavy":
                        disp_exo = "Wavy"
                        set_bond_style_explicit = True
                        is_up_site = None
                    elif not b_disp_ir:
                        disp_exo = ""
                cross_key = None
                z_boost = 0

                # Universal 3D crossing-bond depth ordering (invariant to sugar identity)
                if oxo_mode in ("4H3_sideon", "3H4_sideon"):
                    # Side-on horizontal half-chairs project all C2..C5 substituents outward with zero extra crossings
                    pass
                elif oxo_mode == "B25":
                    if role == "C3" and is_up:
                        cross_key = (o5, c1)
                        z_boost = 5
                        extra_crossing_pairs.append(((cid, nb), (o5, c1)))
                        z_overrides[(cid, nb)] = 5
                        z_overrides[(o5, c1)] = -5
                        protected_tail_ids.add(nb)
                    elif role == "C4" and is_up:
                        cross_key = (c5, o5)
                        z_boost = 5
                        extra_crossing_pairs.append(((cid, nb), (c5, o5)))
                        z_overrides[(cid, nb)] = 5
                        z_overrides[(c5, o5)] = -5
                        protected_tail_ids.add(nb)
                elif is_ax and is_yflip:
                    if (not is_1c4) and role == "C3" and (not is_up):
                        cross_key = (o5, c5)
                        z_boost = -5
                        extra_crossing_pairs.append(((cid, nb), (o5, c5)))
                        z_overrides[(cid, nb)] = -5
                        z_overrides[(o5, c5)] = 10
                    elif is_1c4 and role == "C5" and is_up:
                        cross_key = (c2, c3)
                        z_boost = 5
                        extra_crossing_pairs.append(((cid, nb), (c2, c3)))
                        z_overrides[(cid, nb)] = 5
                        z_overrides[(c2, c3)] = -5
                    elif is_1c4 and role == "C2" and (not is_up):
                        cross_key = (o5, c5)
                        z_boost = -5
                        extra_crossing_pairs.append(((cid, nb), (o5, c5)))
                        z_overrides[(cid, nb)] = -5
                        z_overrides[(o5, c5)] = 10
                elif is_ax and not is_xflip:
                    if (not is_1c4) and role == "C2" and is_up:
                        cross_key = (o5, c5)
                        z_boost = 5
                        extra_crossing_pairs.append(((cid, nb), (o5, c5)))
                        z_overrides[(cid, nb)] = 5
                        z_overrides[(o5, c5)] = -5
                    elif (not is_1c4) and role == "C5" and (not is_up):
                        cross_key = (c3, c2)
                        z_boost = -5
                        extra_crossing_pairs.append(((cid, nb), (c3, c2)))
                        z_overrides[(cid, nb)] = -5
                        z_overrides[(c3, c2)] = 10
                    elif is_1c4 and role == "C3" and is_up:
                        cross_key = (o5, c5)
                        z_boost = 5
                        extra_crossing_pairs.append(((cid, nb), (o5, c5)))
                        z_overrides[(cid, nb)] = 5
                        z_overrides[(o5, c5)] = -5
                elif is_ax and is_xflip:
                    if (not is_1c4) and role == "C2" and is_up:
                        cross_key = (c5, o5)
                        z_boost = -5
                        extra_crossing_pairs.append(((cid, nb), (c5, o5)))
                        z_overrides[(cid, nb)] = -5
                        z_overrides[(c5, o5)] = 10
                    elif (not is_1c4) and role == "C5" and (not is_up):
                        cross_key = (c3, c2)
                        z_boost = 5
                        extra_crossing_pairs.append(((cid, nb), (c3, c2)))
                        z_overrides[(cid, nb)] = 5
                        z_overrides[(c3, c2)] = -5
                    elif is_1c4 and role == "C3" and is_up:
                        cross_key = (c5, o5)
                        z_boost = -5
                        extra_crossing_pairs.append(((cid, nb), (c5, o5)))
                        z_overrides[(cid, nb)] = -5
                        z_overrides[(c5, o5)] = 10

                if use_compact_c6_up_right and role == "C5" and amap.get("C6") == nb:
                    ang_deg = -112.0
                    len_bl = 0.86

                uv = _unit_vec(ang_deg)
                sxy = (cxy[0] + uv[0] * len_bl * bond_len, cxy[1] + uv[1] * len_bl * bond_len)
                coords[nb] = sxy
                if disp_exo or set_bond_style_explicit:
                    bond_styles[(cid, nb)] = {"display": disp_exo, "b": cid, "e": nb}

                exocyclic_sites.append(
                    ExocyclicSite(
                        core_atom_id=cid,
                        sub_atom_id=nb,
                        core_xy=cxy,
                        sub_xy=sxy,
                        dir_vec=uv,
                        length_bl=len_bl,
                        is_up=is_up_site,
                        display=disp_exo,
                        z_boost=z_boost,
                        crossing_bond_key=cross_key,
                    )
                )

                # Initial neutral C6 -> O6 placement; global energy optimizer selects optimal left/right rotamer
                if role == "C5" and amap.get("C6") == nb and ir.atom_by_id(nb).element == "C":
                    c6_nbs = [x for x in ir.neighbor_ids(nb) if x != cid]
                    if len(c6_nbs) == 1:
                        internal_ids.add(nb)
                        c6_sub = c6_nbs[0]
                        c6_rot_opt = effective_c6_rot_opt
                        skip_chair_c6_rot = False
                        if oxo_mode == "4H3_sideon":
                            init_ang = +52.0 if is_up else +30.0
                            protected_tail_ids.add(c6_sub)
                            skip_chair_c6_rot = True
                        elif oxo_mode == "3H4_sideon":
                            init_ang = -30.0 if is_up else +60.0
                            protected_tail_ids.add(c6_sub)
                            skip_chair_c6_rot = True
                        elif oxo_mode == "B25":
                            init_ang = 180.0
                            protected_tail_ids.add(c6_sub)
                            skip_chair_c6_rot = True
                        elif use_compact_c6_up_right:
                            init_ang = -28.0
                            protected_tail_ids.add(c6_sub)
                        elif is_yflip:
                            # On y_flip, C5 is front-bottom-right and C6 projects up-right (-14.8 deg on 4C1)
                            # or down-right (+63.1 deg on 1C4): bend C6->O6 cleanly OUTSIDE to the right!
                            if not is_1c4:
                                init_ang = +45.0 if str(c6_rot_opt or "").lower() != "left" else +135.0
                            else:
                                init_ang = 0.0 if str(c6_rot_opt or "").lower() != "left" else +120.0
                            protected_tail_ids.add(c6_sub)
                        elif c6_rot_opt == "right":
                            init_ang = (+30.0 if is_xflip else -30.0) if not is_1c4 else (-120.0 if is_xflip else +120.0)
                        elif is_1c4 and (effective_conformer == "5H4" or is_unsat_34):
                            # Crisp 120-deg tetrahedral C5-C6-O6 kink on 5H4 (avoids 180-deg collinear C5-C6-O6 stick!)
                            init_ang = (+120.0 if is_xflip else -120.0) if effective_conformer == "5H4" else (+135.0 if is_xflip else -135.0)
                            protected_tail_ids.add(c6_sub)
                            skip_chair_c6_rot = True
                        else:
                            init_ang = 180.0
                        u6 = _unit_vec(init_ang)
                        sub6_xy = (sxy[0] + u6[0] * bond_len, sxy[1] + u6[1] * bond_len)
                        coords[c6_sub] = sub6_xy
                        if not skip_chair_c6_rot:
                            c6_rotamer_atoms.append((nb, c6_sub))
                        exocyclic_sites.pop()
                        exocyclic_sites.append(
                            ExocyclicSite(
                                core_atom_id=nb,
                                sub_atom_id=c6_sub,
                                core_xy=sxy,
                                sub_xy=sub6_xy,
                                dir_vec=u6,
                                length_bl=1.0,
                                is_up=None,
                            )
                        )
                    elif len(c6_nbs) >= 2 and (
                        match.params.get("c6_kind") == "glycerol" or match.params.get("glycerol_carbons")
                    ):
                        # General >=2-carbon oxygenated glycerol sidechain layout (Kdo C7-C8, Neu5Ac C7-C8-C9, etc.)
                        g_chain: List[str] = list(match.params.get("glycerol_carbons") or [])
                        if not g_chain or g_chain[0] != nb:
                            # Reconstruct chain directly from IR if params omitted glycerol_carbons
                            g_chain = [nb]
                            g_prev = cid
                            g_cur = nb
                            while len(g_chain) < 8:
                                gnbs = [x for x in ir.neighbor_ids(g_cur) if x != g_prev]
                                c_nxts = [x for x in gnbs if ir.atom_by_id(x).element == "C"]
                                if len(gnbs) == 2 and len(c_nxts) == 1:
                                    g_prev, g_cur = g_cur, c_nxts[0]
                                    g_chain.append(g_cur)
                                else:
                                    break

                        if len(g_chain) >= 2:
                            sgn = -1.0 if is_xflip else 1.0
                            c4_has_up_4c1 = (not is_1c4) and any(
                                exo_up_map.get(x, False)
                                for x in ir.neighbor_ids(c4)
                                if x not in ring_ids
                            )

                            # Ground-truth RDKit ChiralTag & exact neighbor bond order for each glycerol stereocenter
                            g_truth_chiral: Dict[str, Tuple[Chem.ChiralType, List[str]]] = {}
                            try:
                                mol_g, id_to_idx_g = _ir_to_proxy_rdkit(ir)
                                idx_to_id_g = {v: k for k, v in id_to_idx_g.items()}
                                for gid in g_chain:
                                    if gid in id_to_idx_g and gid in defined_stereo_atoms:
                                        at_g = mol_g.GetAtomWithIdx(id_to_idx_g[gid])
                                        tag_g = at_g.GetChiralTag()
                                        if tag_g in (
                                            Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                                            Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
                                        ):
                                            nbrs_g = [
                                                idx_to_id_g[b_g.GetOtherAtom(at_g).GetIdx()]
                                                for b_g in at_g.GetBonds()
                                                if b_g.GetOtherAtom(at_g).GetIdx() in idx_to_id_g
                                            ]
                                            g_truth_chiral[gid] = (tag_g, nbrs_g)
                            except Exception:
                                pass

                            def _backbone_step_deg(step_k: int) -> float:
                                """Canonical 120-deg zigzag angle (deg, screen y-down) for g_k -> g_{k+1}."""
                                if is_1c4:
                                    return sgn * (-135.0 if step_k % 2 == 0 else +165.0)
                                if c4_has_up_4c1:
                                    # Clear axial-UP substituent on C4 (e.g. D-manno-Kdo) before extending upper-left
                                    if step_k == 0:
                                        return sgn * -60.0
                                    return sgn * -120.0 if step_k % 2 == 1 else 180.0
                                return 180.0 if step_k % 2 == 0 else sgn * -120.0

                            def _het_sub_deg(step_k: int) -> float:
                                """Exterior 120-deg substituent angle (deg) for internal glycerol g_k -> o_k."""
                                if is_1c4:
                                    if step_k == 0:
                                        return sgn * -60.0
                                    return sgn * (-75.0 if step_k % 2 == 1 else +105.0)
                                if c4_has_up_4c1:
                                    if step_k == 0:
                                        return sgn * -10.0
                                    return 0.0 if step_k % 2 == 1 else sgn * -60.0
                                return sgn * (-60.0 if step_k % 2 == 0 else +120.0)

                            exocyclic_sites.pop()
                            coords[g_chain[0]] = sxy
                            internal_ids.add(g_chain[0])
                            protected_tail_ids.add(g_chain[0])

                            # 1 & 2. Evaluate canonical 0-deg glycerol layout first; if an internal/terminal
                            # glycerol substituent collides with an axial-UP ring substituent (e.g. 5C2 D-Kdo
                            # with axial C3-SMe/STol + C5-OAc), rigidly rotate the C7+ glycerol subtree around
                            # g_chain[0] to the smallest collision-free angle and recompute exact RDKit stereo wedges.
                            g_chain_set = set(g_chain)
                            obs_rects: List[Tuple[float, float, float, float]] = []
                            obs_pts: List[Tuple[float, float]] = []
                            ring_cx_g = sum(coords[amap[rk]][0] for rk in ("O5", "C1", "C2", "C3", "C4", "C5")) / 6.0
                            for r_chk in ("C1", "C2", "C3", "C4"):
                                r_cid = amap[r_chk]
                                for r_nb in ir.neighbor_ids(r_cid):
                                    if r_nb in ring_ids or r_nb not in coords:
                                        continue
                                    px_o, py_o = coords[r_nb]
                                    obs_pts.append((px_o, py_o))
                                    # Estimate visual label footprint of non-carbon / multi-atom substituent
                                    at_o = ir.atom_by_id(r_nb)
                                    is_heavy_lbl = at_o.element != "C" or len(ir.neighbor_ids(r_nb)) >= 2
                                    if is_heavy_lbl:
                                        if px_o < ring_cx_g - 0.15 * bond_len:
                                            # Left-facing label (e.g. AcO on C4-UP)
                                            obs_rects.append((px_o - 1.15 * bond_len, py_o - 0.34 * bond_len, px_o + 0.28 * bond_len, py_o + 0.34 * bond_len))
                                        else:
                                            # Right-facing or central axial label (e.g. SMe/STol/OAc on C2-UP)
                                            obs_rects.append((px_o - 0.28 * bond_len, py_o - 0.34 * bond_len, px_o + 1.18 * bond_len, py_o + 0.34 * bond_len))

                            def _rect_overlap(r1: Tuple[float, float, float, float], r2: Tuple[float, float, float, float]) -> float:
                                ox = min(r1[2], r2[2]) - max(r1[0], r2[0])
                                oy = min(r1[3], r2[3]) - max(r1[1], r2[1])
                                return max(0.0, ox) * max(0.0, oy)

                            def _build_glycerol_candidate(rot_deg: float) -> Tuple[Dict[str, Tuple[float, float]], List[Tuple[str, str, Tuple[float, float], Tuple[float, float], Tuple[float, float]]], float]:
                                cand_coords: Dict[str, Tuple[float, float]] = {g_chain[0]: sxy}
                                for k_g in range(len(g_chain) - 1):
                                    g_cur_id = g_chain[k_g]
                                    g_nxt_id = g_chain[k_g + 1]
                                    u_step = _unit_vec(_backbone_step_deg(k_g) + sgn * rot_deg)
                                    p_cur_g = cand_coords[g_cur_id]
                                    cand_coords[g_nxt_id] = (
                                        p_cur_g[0] + u_step[0] * bond_len,
                                        p_cur_g[1] + u_step[1] * bond_len,
                                    )
                                het_placements: List[Tuple[str, str, Tuple[float, float], Tuple[float, float], Tuple[float, float]]] = []
                                pen = 0.0
                                for k_g, g_id in enumerate(g_chain):
                                    p_g = cand_coords[g_id]
                                    g_prev_id = cid if k_g == 0 else g_chain[k_g - 1]
                                    g_next_id = g_chain[k_g + 1] if k_g + 1 < len(g_chain) else None
                                    o_cands = [
                                        x for x in ir.neighbor_ids(g_id)
                                        if x != g_prev_id and x != g_next_id and x not in g_chain_set
                                    ]
                                    if not o_cands:
                                        continue
                                    o_id = o_cands[0]
                                    base_o_deg = _het_sub_deg(k_g) if g_next_id is not None else _backbone_step_deg(k_g)
                                    u_o = _unit_vec(base_o_deg + sgn * rot_deg)
                                    p_o = (p_g[0] + u_o[0] * bond_len, p_g[1] + u_o[1] * bond_len)
                                    cand_coords[o_id] = p_o
                                    het_placements.append((g_id, o_id, p_g, p_o, u_o))

                                    # Score atom clearance & label box overlap against ring obstacles
                                    if u_o[0] < -0.20:
                                        o_rect = (p_o[0] - 1.15 * bond_len, p_o[1] - 0.34 * bond_len, p_o[0] + 0.25 * bond_len, p_o[1] + 0.34 * bond_len)
                                    else:
                                        o_rect = (p_o[0] - 0.25 * bond_len, p_o[1] - 0.34 * bond_len, p_o[0] + 1.18 * bond_len, p_o[1] + 0.34 * bond_len)
                                    for ob_r in obs_rects:
                                        ov = _rect_overlap(o_rect, ob_r)
                                        if ov > 0.0:
                                            pen += 100.0 + ov
                                    for ob_p in obs_pts:
                                        d_bl_o = math.hypot(p_o[0] - ob_p[0], p_o[1] - ob_p[1]) / max(bond_len, 1.0)
                                        if d_bl_o < 0.85:
                                            pen += 200.0 * (0.85 - d_bl_o)
                                for g_id_chk in g_chain[1:]:
                                    pg_c = cand_coords[g_id_chk]
                                    for ob_p in obs_pts:
                                        d_bl_g = math.hypot(pg_c[0] - ob_p[0], pg_c[1] - ob_p[1]) / max(bond_len, 1.0)
                                        if d_bl_g < 0.72:
                                            pen += 150.0 * (0.72 - d_bl_g)
                                return cand_coords, het_placements, pen

                            best_cand = _build_glycerol_candidate(0.0)
                            if best_cand[2] > 1e-6:
                                best_pen = best_cand[2]
                                for rot_try in (-30.0, -40.0, -20.0, -50.0, +25.0):
                                    cand_try = _build_glycerol_candidate(rot_try)
                                    # Tie-break toward smaller rotation magnitudes once collision-free
                                    if cand_try[2] + 1e-6 < best_pen:
                                        best_cand = cand_try
                                        best_pen = cand_try[2]
                                        if best_pen <= 1e-6:
                                            break

                            win_coords, win_hets, _ = best_cand
                            for gid_w in g_chain[1:]:
                                coords[gid_w] = win_coords[gid_w]
                                internal_ids.add(gid_w)
                                protected_tail_ids.add(gid_w)

                            for g_id, o_id, p_g, p_o, u_o in win_hets:
                                coords[o_id] = p_o
                                internal_ids.add(o_id)
                                protected_tail_ids.add(o_id)

                                disp_o = ""
                                if g_id in g_truth_chiral:
                                    t_tag_g, t_nbrs_g = g_truth_chiral[g_id]
                                    disp_o = _resolve_glycerol_wedge_display(g_id, t_tag_g, t_nbrs_g, coords, o_id)
                                    if disp_o:
                                        bond_styles[(g_id, o_id)] = {"display": disp_o, "b": g_id, "e": o_id}

                                # Expose site for external stitching (unfolded protecting groups / glycosidic linkages)
                                if len(ir.neighbor_ids(o_id)) >= 2:
                                    exocyclic_sites.append(
                                        ExocyclicSite(
                                            core_atom_id=g_id,
                                            sub_atom_id=o_id,
                                            core_xy=p_g,
                                            sub_xy=p_o,
                                            dir_vec=u_o,
                                            length_bl=1.0,
                                            is_up=None,
                                            display=disp_o,
                                        )
                                    )

        # General intramolecular [3.2.1] 1,5-bridged ketal handling (e.g. dioxabicyclooctane):
        # detect C5 exocyclic neighbor directly bonded to a C1 exocyclic neighbor.
        c5_exos_all = [nb for nb in ir.neighbor_ids(c5) if nb not in ring_ids]
        c1_exos_all = [nb for nb in ir.neighbor_ids(c1) if nb not in ring_ids]
        for br_a in c5_exos_all:
            if br_a == amap.get("C6") and ir.atom_by_id(br_a).element == "C" and any(
                x != c5 and x not in ring_ids and ir.atom_by_id(x).element == "O" and len(ir.neighbor_ids(x)) == 1
                for x in ir.neighbor_ids(br_a)
            ):
                continue
            br_a_nbs = set(ir.neighbor_ids(br_a))
            br_b = next((x for x in c1_exos_all if x in br_a_nbs), None)
            if br_b is not None:
                is_up_a = exo_up_map.get(br_a, False)
                # Mirror Y cleanly for top bridge vs bottom bridge, and X-invert for x_flip / 1C4
                sgn_y = -1.0 if is_up_a else 1.0
                if is_xflip:
                    sgn_y = -sgn_y
                if not is_1c4:
                    ang_a = 70.0 * sgn_y
                    ang_b = 110.0 * sgn_y
                    la, lb = 1.05, 1.05
                else:
                    ang_a = 72.0 * sgn_y
                    ang_b = 108.0 * sgn_y
                    la = lb = 1.42 if sgn_y > 0 else 1.28
                ua = _unit_vec(ang_a)
                ub = _unit_vec(ang_b)
                pa = (coords[c5][0] + ua[0] * la * bond_len, coords[c5][1] + ua[1] * la * bond_len)
                pb = (coords[c1][0] + ub[0] * lb * bond_len, coords[c1][1] + ub[1] * lb * bond_len)
                coords[br_a] = pa
                coords[br_b] = pb
                internal_ids.update([br_a, br_b])
                protected_tail_ids.update([br_a, br_b])
                exocyclic_sites = [s for s in exocyclic_sites if s.sub_atom_id not in (br_a, br_b)]
                # Check crossing of (c5, br_a) against front/rear chair edges (c3, c2) or (c2, c1)
                def _seg_x(p1, p2, p3, p4):
                    den = (p1[0] - p2[0]) * (p3[1] - p4[1]) - (p1[1] - p2[1]) * (p3[0] - p4[0])
                    if abs(den) < 1e-8:
                        return False
                    t_v = ((p1[0] - p3[0]) * (p3[1] - p4[1]) - (p1[1] - p3[1]) * (p3[0] - p4[0])) / den
                    u_v = -((p1[0] - p2[0]) * (p1[1] - p3[1]) - (p1[1] - p2[1]) * (p1[0] - p3[0])) / den
                    return 0.03 < t_v < 0.97 and 0.03 < u_v < 0.97
                for u_r, v_r in ((c3, c2), (c2, c1), (c4, c3)):
                    if _seg_x(coords[c5], pa, coords[u_r], coords[v_r]):
                        extra_crossing_pairs = [
                            p for p in extra_crossing_pairs
                            if {tuple(sorted(p[0])), tuple(sorted(p[1]))} != {tuple(sorted((c5, br_a))), tuple(sorted((u_r, v_r)))}
                        ]
                        extra_crossing_pairs.append(((c5, br_a), (u_r, v_r)))
                        is_bold_r = (bond_styles.get((u_r, v_r), {}).get("display") == "Bold") or (bond_styles.get((v_r, u_r), {}).get("display") == "Bold")
                        if is_bold_r:
                            z_overrides[(c5, br_a)] = -5
                            z_overrides[(u_r, v_r)] = 10
                if not is_1c4:
                    c2_exos = [nb for nb in ir.neighbor_ids(c2) if nb not in ring_ids]
                    if len(c2_exos) == 1:
                        c2_exo = c2_exos[0]
                        if (
                            exo_up_map.get(c2_exo, False) == is_up_a
                            and len(ir.neighbor_ids(c2_exo)) == 1
                            and c2_exo in coords
                        ):
                            ang_c2 = 93.0 * sgn_y
                            u_c2 = _unit_vec(ang_c2)
                            sxy_c2 = (
                                coords[c2][0] + u_c2[0] * 1.14 * bond_len,
                                coords[c2][1] + u_c2[1] * 1.14 * bond_len,
                            )
                            if _seg_x(coords[c2], sxy_c2, pa, pb):
                                coords[c2_exo] = sxy_c2
                                protected_tail_ids.add(c2_exo)
                                extra_crossing_pairs.append(((c2, c2_exo), (br_a, br_b)))
                                z_overrides[(c2, c2_exo)] = -5
                                z_overrides[(br_a, br_b)] = 10
                                exocyclic_sites = [
                                    ExocyclicSite(
                                        core_atom_id=s.core_atom_id,
                                        sub_atom_id=s.sub_atom_id,
                                        core_xy=s.core_xy,
                                        sub_xy=sxy_c2,
                                        dir_vec=u_c2,
                                        length_bl=1.14,
                                        is_up=s.is_up,
                                        display=s.display,
                                        z_boost=-5,
                                        crossing_bond_key=(br_a, br_b),
                                    )
                                    if s.sub_atom_id == c2_exo
                                    else s
                                    for s in exocyclic_sites
                                ]
                break

        def _seg_cross(p1, p2, p3, p4):
            den = (p1[0] - p2[0]) * (p3[1] - p4[1]) - (p1[1] - p2[1]) * (p3[0] - p4[0])
            if abs(den) < 1e-8:
                return False
            t_v = ((p1[0] - p3[0]) * (p3[1] - p4[1]) - (p1[1] - p3[1]) * (p3[0] - p4[0])) / den
            u_v = -((p1[0] - p2[0]) * (p1[1] - p3[1]) - (p1[1] - p2[1]) * (p1[0] - p3[0])) / den
            return 0.03 < t_v < 0.97 and 0.03 < u_v < 0.97

        # Chair-fused 5-ring cyclic acetal / 1,2-orthoester / 1,2-acyloxonium handling
        for role_a, role_b in (("C1", "C2"), ("C2", "C3"), ("C3", "C4")):
            ca, cb = amap[role_a], amap[role_b]
            ex_a = [n for n in ir.neighbor_ids(ca) if n not in ring_ids]
            ex_b = [n for n in ir.neighbor_ids(cb) if n not in ring_ids]
            acetal_hit = None
            for oa in ex_a:
                for ob in ex_b:
                    common = (set(ir.neighbor_ids(oa)) & set(ir.neighbor_ids(ob))) - ring_ids
                    if len(common) == 1:
                        acetal_hit = (oa, ob, next(iter(common)))
                        break
                if acetal_hit:
                    break
            if acetal_hit is None:
                continue

            oa, ob, ck = acetal_hit
            pa0, pb0 = coords[ca], coords[cb]
            abx, aby = pb0[0] - pa0[0], pb0[1] - pa0[1]
            ab_len = math.hypot(abx, aby) or 1.0
            n1 = (-aby / ab_len, abx / ab_len)
            n2 = (aby / ab_len, -abx / ab_len)
            va_pref = _unit_vec(lobes_table[role_a]["up" if exo_up_map.get(oa, False) else "down"][0][0])
            vb_pref = _unit_vec(lobes_table[role_b]["up" if exo_up_map.get(ob, False) else "down"][0][0])
            pref_sum = (va_pref[0] + vb_pref[0], va_pref[1] + vb_pref[1])
            pref_len = math.hypot(pref_sum[0], pref_sum[1]) or 1.0
            pref_dir = (pref_sum[0] / pref_len, pref_sum[1] / pref_len)
            n_out = n1 if (n1[0] * pref_dir[0] + n1[1] * pref_dir[1]) >= (n2[0] * pref_dir[0] + n2[1] * pref_dir[1]) else n2
            base_ang = math.degrees(math.atan2(pref_dir[1], pref_dir[0]))

            # Test whether projecting along pref_dir goes into/across rear ring bonds
            rear_ring_edges = [
                tuple(sorted((ring_order[k], ring_order[(k + 1) % 6])))
                for k in range(6)
                if {ring_order[k], ring_order[(k + 1) % 6]} != {ca, cb}
            ]
            avoid_pts = [coords[r] for r in ring_order if r not in (ca, cb)]
            if "C6" in amap and amap["C6"] in coords:
                avoid_pts.append(coords[amap["C6"]])
            rot_c6_subs = {sub6 for _, sub6 in c6_rotamer_atoms}
            for prev_id, prev_xy in coords.items():
                if prev_id not in ring_ids and prev_id not in (oa, ob, ck, amap.get("C6")) and prev_id not in rot_c6_subs:
                    avoid_pts.append(prev_xy)
            _ac_oxo_flag = is_oxocarbenium and (oxo_mode in ("4H3_generic", "3H4_generic"))
            _ac_lobes_def = chair_exo_lobes(effective_conformer, "default", glycal=is_endo_glycal, oxocarbenium=_ac_oxo_flag)
            up_a_vecs = [_unit_vec(a) for a in _ac_lobes_def[role_a]["up"][0]]
            dn_a_vecs = [_unit_vec(a) for a in _ac_lobes_def[role_a]["down"][0]]
            up_b_vecs = [_unit_vec(a) for a in _ac_lobes_def[role_b]["up"][0]]
            dn_b_vecs = [_unit_vec(a) for a in _ac_lobes_def[role_b]["down"][0]]
            is_ax_a = lobes_table[role_a]["up" if exo_up_map.get(oa, False) else "down"][2]
            is_ax_b = lobes_table[role_b]["up" if exo_up_map.get(ob, False) else "down"][2]

            def _keeps_face(c_xy, o_xy, want_up, up_vs, dn_vs):
                vx_c, vy_c = o_xy[0] - c_xy[0], o_xy[1] - c_xy[1]
                if is_xflip:
                    vy_c = -vy_c
                ln_c = math.hypot(vx_c, vy_c) or 1.0
                vx_c, vy_c = vx_c / ln_c, vy_c / ln_c
                du = max(vx_c * u2[0] + vy_c * u2[1] for u2 in up_vs)
                dd = max(vx_c * d2[0] + vy_c * d2[1] for d2 in dn_vs)
                got_up = du > dd if abs(du - dd) > 0.05 else (vy_c < 0.0)
                return got_up == want_up

            def _lobe_dev_deg(c_xy, o_xy, pref_v):
                vx_c, vy_c = o_xy[0] - c_xy[0], o_xy[1] - c_xy[1]
                ln_c = math.hypot(vx_c, vy_c) or 1.0
                dot_p = max(-1.0, min(1.0, (vx_c * pref_v[0] + vy_c * pref_v[1]) / ln_c))
                return math.degrees(math.acos(dot_p))

            ck_subs_pre = [x for x in ir.neighbor_ids(ck) if x not in (oa, ob)]
            is_12_orthoester = (
                role_a == "C1"
                and role_b == "C2"
                and ir.atom_by_id(oa).element == "O"
                and ir.atom_by_id(ob).element == "O"
                and ir.atom_by_id(ck).element == "C"
                and len(ck_subs_pre) == 2
                and any(ir.atom_by_id(s_id).element in ("O", "S", "N") for s_id in ck_subs_pre)
            )
            # Compact squat ChemDraw 1,2-cis dioxolane on 4C1 (e.g. 1,2:3,4-di-O-isopropylidene-alpha-D-Galp):
            # C1->O1 straight down (0, +1.00 BL), C2->O2 tilted slightly left (+116 deg, 1.00 BL),
            # CMe2 squat (+0.275 BL below O1, O1-Ck = O2-Ck = 0.86 BL), methyls splayed (+150 deg / +45 deg).
            is_12_cis_4c1_base = (
                role_a == "C1"
                and role_b == "C2"
                and (not is_1c4)
                and (not is_endo_glycal)
                and (not is_oxocarbenium)
                and (not exo_up_map.get(oa, False))
                and (not exo_up_map.get(ob, False))
            )
            is_compact_12_cis_4c1 = is_12_cis_4c1_base and (not is_12_orthoester)
            best_ac = None
            best_sc = -1e9
            if is_compact_12_cis_4c1:
                sgn_y12 = -1.0 if is_xflip else 1.0
                poa12 = (pa0[0], pa0[1] + sgn_y12 * bond_len)
                u_o2_12 = _unit_vec(sgn_y12 * 116.0)
                pob12 = (pb0[0] + u_o2_12[0] * bond_len, pb0[1] + u_o2_12[1] * bond_len)
                d_oo12 = _dist(poa12, pob12) or 1.0
                mx12, my12 = 0.5 * (poa12[0] + pob12[0]), 0.5 * (poa12[1] + pob12[1])
                ux12, uy12 = (pob12[0] - poa12[0]) / d_oo12, (pob12[1] - poa12[1]) / d_oo12
                n12_a, n12_b = (-uy12, ux12), (uy12, -ux12)
                no12 = n12_a if (n12_a[1] * sgn_y12 >= n12_b[1] * sgn_y12) else n12_b
                h12 = math.sqrt(max((0.86 * bond_len) ** 2 - (0.5 * d_oo12) ** 2, (0.40 * bond_len) ** 2))
                pck12 = (mx12 + no12[0] * h12, my12 + no12[1] * h12)
                best_ac = (poa12, pob12, pck12, no12)
            elif is_12_cis_4c1_base and is_12_orthoester:
                # Full regular-pentagon 1,2-orthoester dioxolane (O1-Ck = O2-Ck = 0.96 BL, O1-Ck-O2 ~ 109 deg)
                # so the narrow downward V substituents on Ck stay >= 24 deg away from 180-deg ring extensions.
                sgn_y12 = -1.0 if is_xflip else 1.0
                u_o1_oe = _unit_vec(sgn_y12 * 85.0)
                u_o2_oe = _unit_vec(sgn_y12 * 118.0)
                poa12 = (pa0[0] + u_o1_oe[0] * bond_len, pa0[1] + u_o1_oe[1] * bond_len)
                pob12 = (pb0[0] + u_o2_oe[0] * bond_len, pb0[1] + u_o2_oe[1] * bond_len)
                d_oo12 = _dist(poa12, pob12) or 1.0
                mx12, my12 = 0.5 * (poa12[0] + pob12[0]), 0.5 * (poa12[1] + pob12[1])
                ux12, uy12 = (pob12[0] - poa12[0]) / d_oo12, (pob12[1] - poa12[1]) / d_oo12
                n12_a, n12_b = (-uy12, ux12), (uy12, -ux12)
                no12 = n12_a if (n12_a[1] * sgn_y12 >= n12_b[1] * sgn_y12) else n12_b
                h12 = math.sqrt(max((0.96 * bond_len) ** 2 - (0.5 * d_oo12) ** 2, (0.48 * bond_len) ** 2))
                pck12 = (mx12 + no12[0] * h12, my12 + no12[1] * h12)
                best_ac = (poa12, pob12, pck12, no12)
            for leg_tier in (() if best_ac is not None else ((0.96, 1.00, 1.06), (1.12, 1.18, 1.24))):
                for tilt in (0.0, -6.0, +6.0, -12.0, +12.0, -20.0, +20.0, -28.0, +28.0, -36.0, +36.0, -44.0, +44.0):
                    b_a_ang = base_ang + tilt
                    for splay in (4.0, 10.0, 16.0, 22.0, 28.0, 34.0):
                        for leg_bl in leg_tier:
                            u1 = _unit_vec(b_a_ang + splay)
                            u2 = _unit_vec(b_a_ang - splay)
                            cand_oa1 = (pa0[0] + u1[0] * leg_bl * bond_len, pa0[1] + u1[1] * leg_bl * bond_len)
                            cand_oa2 = (pa0[0] + u2[0] * leg_bl * bond_len, pa0[1] + u2[1] * leg_bl * bond_len)
                            if _dist(cand_oa1, pb0) >= _dist(cand_oa2, pb0):
                                poa = cand_oa1
                                pob = (pb0[0] + u2[0] * leg_bl * bond_len, pb0[1] + u2[1] * leg_bl * bond_len)
                            else:
                                poa = cand_oa2
                                pob = (pb0[0] + u1[0] * leg_bl * bond_len, pb0[1] + u1[1] * leg_bl * bond_len)
                            if _seg_cross(pa0, poa, pb0, pob):
                                continue
                            if not _keeps_face(pa0, poa, exo_up_map.get(oa, False), up_a_vecs, dn_a_vecs):
                                continue
                            if not _keeps_face(pb0, pob, exo_up_map.get(ob, False), up_b_vecs, dn_b_vecs):
                                continue
                            d_oo = _dist(poa, pob)
                            if d_oo > 1.90 * bond_len or d_oo < 0.70 * bond_len:
                                continue
                            mx_o, my_o = 0.5 * (poa[0] + pob[0]), 0.5 * (poa[1] + pob[1])
                            ux_o, uy_o = (pob[0] - poa[0]) / d_oo, (pob[1] - poa[1]) / d_oo
                            no1, no2 = (-uy_o, ux_o), (uy_o, -ux_o)
                            out_vx = mx_o - 0.5 * (pa0[0] + pb0[0])
                            out_vy = my_o - 0.5 * (pa0[1] + pb0[1])
                            no = no1 if (no1[0] * out_vx + no1[1] * out_vy) >= (no2[0] * out_vx + no2[1] * out_vy) else no2
                            h_ck = math.sqrt(max((0.96 * bond_len) ** 2 - (0.5 * d_oo) ** 2, (0.45 * bond_len) ** 2))
                            pck = (mx_o + no[0] * h_ck, my_o + no[1] * h_ck)
                            if (
                                _seg_cross(poa, pck, pb0, pob)
                                or _seg_cross(pob, pck, pa0, poa)
                                or _seg_cross(poa, pck, pa0, pb0)
                                or _seg_cross(pob, pck, pa0, pb0)
                            ):
                                continue
                            min_clr = min(
                                min((_dist(pt, rp) / bond_len for pt in (poa, pob, pck) for rp in avoid_pts), default=2.0),
                                _dist(poa, pa0) / bond_len,
                                _dist(pob, pb0) / bond_len,
                                _dist(pck, pa0) / bond_len,
                                _dist(pck, pb0) / bond_len,
                                _dist(poa, pb0) / bond_len,
                                _dist(pob, pa0) / bond_len,
                            )
                            cross_cnt = 0
                            for sg1 in ((ca, oa, pa0, poa), (cb, ob, pb0, pob), (oa, ck, poa, pck), (ob, ck, pob, pck)):
                                for r_u, r_v in rear_ring_edges:
                                    if sg1[0] in (r_u, r_v) or sg1[1] in (r_u, r_v):
                                        continue
                                    if _seg_cross(sg1[2], sg1[3], coords[r_u], coords[r_v]):
                                        cross_cnt += 1
                            dev_a = _lobe_dev_deg(pa0, poa, va_pref)
                            dev_b = _lobe_dev_deg(pb0, pob, vb_pref)
                            ax_pen = (0.35 if (is_ax_a and dev_a > 18.0) or (is_ax_b and dev_b > 18.0) else 0.0)
                            sc = (
                                min(min_clr, 1.15)
                                - 0.015 * abs(tilt)
                                - 0.010 * (dev_a + dev_b)
                                - ax_pen
                                - 1.2 * abs(leg_bl - 1.0)
                                - 0.25 * abs(d_oo / bond_len - 1.25)
                                - 0.50 * cross_cnt
                            )
                            if min_clr >= 0.52 and sc > best_sc:
                                best_sc = sc
                                best_ac = (poa, pob, pck, no)
                if best_ac is not None:
                    break
            if best_ac is None:
                # Fallback clean outward placement along pref_dir
                u1 = _unit_vec(base_ang + 18.0)
                u2 = _unit_vec(base_ang - 18.0)
                cand1 = (pa0[0] + u1[0] * bond_len, pa0[1] + u1[1] * bond_len)
                cand2 = (pa0[0] + u2[0] * bond_len, pa0[1] + u2[1] * bond_len)
                if _dist(cand1, pb0) >= _dist(cand2, pb0):
                    poa, pob = cand1, (pb0[0] + u2[0] * bond_len, pb0[1] + u2[1] * bond_len)
                else:
                    poa, pob = cand2, (pb0[0] + u1[0] * bond_len, pb0[1] + u1[1] * bond_len)
                mx_o, my_o = 0.5 * (poa[0] + pob[0]), 0.5 * (poa[1] + pob[1])
                d_oo = _dist(poa, pob) or 1.0
                ux_f, uy_f = (pob[0] - poa[0]) / d_oo, (pob[1] - poa[1]) / d_oo
                nf1, nf2 = (-uy_f, ux_f), (uy_f, -ux_f)
                out_fx = mx_o - 0.5 * (pa0[0] + pb0[0])
                out_fy = my_o - 0.5 * (pa0[1] + pb0[1])
                nf = nf1 if (nf1[0] * out_fx + nf1[1] * out_fy) >= (nf2[0] * out_fx + nf2[1] * out_fy) else nf2
                h_ck = math.sqrt(max((0.96 * bond_len) ** 2 - (0.5 * d_oo) ** 2, (0.45 * bond_len) ** 2))
                pck = (mx_o + nf[0] * h_ck, my_o + nf[1] * h_ck)
                best_ac = (poa, pob, pck, nf)

            poa, pob, pck, no_ck = best_ac
            coords[oa] = poa
            coords[ob] = pob
            coords[ck] = pck
            internal_ids.update([oa, ob, ck])
            protected_tail_ids.update([oa, ob, ck])
            exocyclic_sites = [s for s in exocyclic_sites if s.sub_atom_id not in (oa, ob)]

            # Replace any prior single-bond crossing on oa/ob and register actual ketal segment crossings
            extra_crossing_pairs = [
                p for p in extra_crossing_pairs
                if oa not in p[0] and oa not in p[1] and ob not in p[0] and ob not in p[1]
            ]
            for seg_ids, p_s, p_e in (
                ((ca, oa), pa0, poa),
                ((cb, ob), pb0, pob),
                ((oa, ck), poa, pck),
                ((ob, ck), pob, pck),
            ):
                for r_u, r_v in rear_ring_edges:
                    if seg_ids[0] in (r_u, r_v):
                        continue
                    if _seg_cross(p_s, p_e, coords[r_u], coords[r_v]):
                        extra_crossing_pairs.append((seg_ids, (r_u, r_v)))
                        is_bold_r = (bond_styles.get((r_u, r_v), {}).get("display") == "Bold") or (bond_styles.get((r_v, r_u), {}).get("display") == "Bold")
                        if is_bold_r:
                            z_overrides[seg_ids] = -5
                            z_overrides[(r_u, r_v)] = 10
                        else:
                            z_overrides[seg_ids] = 5
                            z_overrides[(r_u, r_v)] = -5

            ck_subs = [x for x in ir.neighbor_ids(ck) if x not in (oa, ob)]
            ck_ang = math.degrees(math.atan2(no_ck[1], no_ck[0]))
            if len(ck_subs) == 2:
                if is_compact_12_cis_4c1:
                    sgn_y12 = -1.0 if is_xflip else 1.0
                    # Canonical ChemDraw symmetrically splayed down-left (+150 deg) and down-right (+45 deg) methyls
                    sub_angs = [sgn_y12 * 150.0, sgn_y12 * 45.0]
                elif is_12_orthoester:
                    # Narrow V (+-28..35 deg off outward bisector) strictly anti-collinear with upper O-Ck ring bonds
                    ext_a = math.degrees(math.atan2(pck[1] - poa[1], pck[0] - poa[0]))
                    ext_b = math.degrees(math.atan2(pck[1] - pob[1], pck[0] - pob[0]))
                    best_subs = (ck_ang - 29.0, ck_ang + 29.0)
                    best_sub_sc = (-1, -1e9)
                    sub_avoid = avoid_pts + [pa0, pb0, poa, pob]
                    for dt in (0.0, -4.0, +4.0, -8.0, +8.0):
                        for sp_m in (29.0, 31.0, 28.0, 33.0, 35.0):
                            a_pair = (ck_ang + dt - sp_m, ck_ang + dt + sp_m)
                            min_ext_sep = min(
                                abs(((a_s - ext_r + 180.0) % 360.0) - 180.0)
                                for a_s in a_pair
                                for ext_r in (ext_a, ext_b)
                            )
                            pts_pair = [
                                (pck[0] + _unit_vec(a_deg)[0] * bond_len, pck[1] + _unit_vec(a_deg)[1] * bond_len)
                                for a_deg in a_pair
                            ]
                            clr_m = min(
                                (_dist(mp, ap) / bond_len for mp in pts_pair for ap in sub_avoid),
                                default=2.0,
                            )
                            cand_sc = (
                                1 if min_ext_sep >= 22.0 else 0,
                                min(min_ext_sep, 32.0) * 0.05 + min(clr_m, 1.2) - 0.01 * abs(dt) - 0.005 * abs(sp_m - 30.0),
                            )
                            if cand_sc > best_sub_sc:
                                best_sub_sc = cand_sc
                                best_subs = a_pair
                    sub_angs = list(best_subs)
                else:
                    best_subs = (ck_ang - 36.0, ck_ang + 36.0)
                    best_sub_sc = -1e9
                    sub_avoid = avoid_pts + [pa0, pb0, poa, pob]
                    for dt in (0.0, -10.0, +10.0, -20.0, +20.0):
                        for sp_m in (36.0, 32.0, 42.0):
                            a_pair = (ck_ang + dt - sp_m, ck_ang + dt + sp_m)
                            pts_pair = [
                                (pck[0] + _unit_vec(a_deg)[0] * bond_len, pck[1] + _unit_vec(a_deg)[1] * bond_len)
                                for a_deg in a_pair
                            ]
                            clr_m = min(
                                (_dist(mp, ap) / bond_len for mp in pts_pair for ap in sub_avoid),
                                default=2.0,
                            )
                            sc_m = min(clr_m, 1.2) - 0.008 * abs(dt) - 0.004 * abs(sp_m - 36.0)
                            if sc_m > best_sub_sc:
                                best_sub_sc = sc_m
                                best_subs = a_pair
                    sub_angs = list(best_subs)
            elif len(ck_subs) == 1:
                sub_angs = [ck_ang]
            else:
                sub_angs = []
            for s_id, s_deg in zip(ck_subs, sub_angs):
                uv_s = _unit_vec(s_deg)
                s_xy = (pck[0] + uv_s[0] * bond_len, pck[1] + uv_s[1] * bond_len)
                coords[s_id] = s_xy
                if len(ir.neighbor_ids(s_id)) == 1:
                    internal_ids.add(s_id)
                    protected_tail_ids.add(s_id)
                else:
                    exocyclic_sites.append(
                        ExocyclicSite(
                            core_atom_id=ck,
                            sub_atom_id=s_id,
                            core_xy=pck,
                            sub_xy=s_xy,
                            dir_vec=uv_s,
                            length_bl=1.0,
                            is_up=None,
                        )
                    )
            if len(ck_subs) == 2 and not ir.has_non_closed_shell_features():
                ck_cip = next(
                    (st.value for st in ir.stereo if st.kind == "tetrahedral" and st.atoms and st.atoms[0] == ck and st.value in ("R", "S")),
                    "",
                )
                if ck_cip:
                    s0, s1 = ck_subs[0], ck_subs[1]
                    d0, d1 = _pick_5ring_ck_disps(
                        ir, ck, oa, ob, s0, s1,
                        pck, poa, pob, coords[s0], coords[s1], ck_cip,
                    )
                    if d0 and d1:
                        bond_styles[(ck, s0)] = {"display": d0, "b": ck, "e": s0}
                        bond_styles[(ck, s1)] = {"display": d1, "b": ck, "e": s1}
                        protected_tail_ids.update([s0, s1])

        # Chair-fused 4,6-O-acetal / 4,6-O-benzylidene handling (trans-decalin & cis-decalin)
        if "C6" in amap:
            c6_id = amap["C6"]
            o4_cands = [n for n in ir.neighbor_ids(c4) if n not in ring_ids]
            c6_ex_nbs = [n for n in ir.neighbor_ids(c6_id) if n != c5]
            b46_hit = None
            for o4_cand in o4_cands:
                for o6_cand in c6_ex_nbs:
                    common46 = (set(ir.neighbor_ids(o4_cand)) & set(ir.neighbor_ids(o6_cand))) - ring_ids - {c6_id}
                    if len(common46) == 1:
                        b46_hit = (o4_cand, o6_cand, next(iter(common46)))
                        break
                if b46_hit:
                    break
            if b46_hit is not None:
                o4_id, o6_id, ck46 = b46_hit
                is_trans_46 = exo_up_map.get(c6_id, True) != exo_up_map.get(o4_id, False)
                if is_oxocarbenium and oxo_mode == "B25" and is_trans_46:
                    # Clean left-fused trans-chair 4,6-O-acetal / 4,6-O-benzylidene on B2,5 boat
                    coords[c6_id] = (coords[c5][0] - 0.940 * bond_len, coords[c5][1] - 0.280 * bond_len)
                    coords[o6_id] = (coords[c6_id][0] - 0.920 * bond_len, coords[c6_id][1] + 0.240 * bond_len)
                    coords[ck46] = (coords[o6_id][0] + 0.620 * bond_len, coords[o6_id][1] + 0.620 * bond_len)
                    coords[o4_id] = (coords[c4][0] - 0.955 * bond_len, coords[c4][1] + 0.240 * bond_len)
                    v_eq_out = (-0.960 * bond_len, +0.240 * bond_len)
                elif is_oxocarbenium and oxo_mode == "B25" and (not is_trans_46):
                    # Clean cis-fused 4,6-O-acetal on B2,5 boat (e.g. D-Galp+/D-Talp+ B2,5), clearing O5+
                    coords[c6_id] = (coords[c5][0] - 0.880 * bond_len, coords[c5][1] - 0.480 * bond_len)
                    coords[o4_id] = (coords[c4][0] - 0.560 * bond_len, coords[c4][1] - 0.880 * bond_len)
                    coords[o6_id] = (coords[c6_id][0] - 0.160 * bond_len, coords[c6_id][1] - 0.980 * bond_len)
                    coords[ck46] = (coords[o4_id][0] - 0.240 * bond_len, coords[o4_id][1] - 0.960 * bond_len)
                    v_eq_out = (-0.940 * bond_len, -0.340 * bond_len)
                    extra_crossing_pairs.append(((c4, o4_id), (c5, o5)))
                    z_overrides[(c4, o4_id)] = 5
                    z_overrides[(c5, o5)] = -5
                elif is_trans_46:
                    # Exact vector-parallel chair-chair trans-decalin fusion
                    v1 = (coords[c4][0] - coords[c3][0], coords[c4][1] - coords[c3][1])
                    v2 = (coords[c3][0] - coords[c2][0], coords[c3][1] - coords[c2][1])
                    v3 = (coords[c4][0] - coords[c5][0], coords[c4][1] - coords[c5][1])
                    coords[c6_id] = (coords[c5][0] + v1[0], coords[c5][1] + v1[1])
                    coords[o6_id] = (coords[c6_id][0] + v2[0], coords[c6_id][1] + v2[1])
                    coords[ck46] = (coords[o6_id][0] + v3[0], coords[o6_id][1] + v3[1])
                    coords[o4_id] = (coords[c4][0] + v2[0], coords[c4][1] + v2[1])
                    v_eq_out = v2
                else:
                    # Cis-decalin (e.g. 4,6-O-benzylidene-D-Galp): exact 1.00-1.03 BL cis-fused 6-ring
                    ax_sign_y = -1.0 if ((not is_1c4) != is_xflip) else +1.0
                    xsgn_cis = -1.0 if is_yflip else 1.0
                    coords[o4_id] = (coords[c4][0], coords[c4][1] + ax_sign_y * bond_len)
                    c6_cis_deg = (-76.0 if ax_sign_y < 0 else +76.0) if is_yflip else (-104.0 if ax_sign_y < 0 else +104.0)
                    u_c6_cis = _unit_vec(c6_cis_deg)
                    coords[c6_id] = (coords[c5][0] + u_c6_cis[0] * bond_len, coords[c5][1] + u_c6_cis[1] * bond_len)
                    coords[ck46] = (coords[o4_id][0] + 0.20 * xsgn_cis * bond_len, coords[o4_id][1] + 0.98 * ax_sign_y * bond_len)
                    coords[o6_id] = (coords[c6_id][0] + 0.45 * xsgn_cis * bond_len, coords[c6_id][1] + 0.89 * ax_sign_y * bond_len)
                    # Horizontal outward equatorial vector clears O6->C7 extension by 21 deg and axial by 90 deg!
                    v_eq_out = (1.0 if is_yflip else -1.0, 0.0)

                internal_ids.update([c6_id, o4_id, o6_id, ck46])
                protected_tail_ids.update([c6_id, o4_id, o6_id, ck46])
                exocyclic_sites = [s for s in exocyclic_sites if s.sub_atom_id not in (o4_id, c6_id, o6_id)]
                c6_rotamer_atoms = []

                ck46_subs = [x for x in ir.neighbor_ids(ck46) if x not in (o4_id, o6_id)]
                eq_len = math.hypot(*v_eq_out) or 1.0
                u_eq = (v_eq_out[0] / eq_len, v_eq_out[1] / eq_len)
                ax_s46 = -1.0 if ((not is_1c4) != is_xflip) else +1.0
                if is_trans_46:
                    u_ax = (0.0, ax_s46)
                else:
                    # Slight outward tilt (-105 deg / +105 deg) clears O4->C7 extension cleanly while staying axial
                    ax_cis_deg = ((-75.0 if is_yflip else -105.0) if ax_s46 < 0 else (+75.0 if is_yflip else +105.0))
                    u_ax = _unit_vec(ax_cis_deg)
                if len(ck46_subs) == 1:
                    sub46 = ck46_subs[0]
                    target_ck_cip = next(
                        (st.value for st in ir.stereo if st.kind == "tetrahedral" and st.atoms and st.atoms[0] == ck46),
                        "",
                    )
                    # Invariant B: 3D chair-fused (4C1/1C4) 4,6-O-acetal C7-Ph is drawn as a PURE PLAIN SOLID
                    # equatorial (or axial) bond with ZERO 2D wedge/hash; 3D lift_3d recovers exact CIP!
                    # Non-chair boat/envelope/half-chair oxocarbeniums (e.g. B2,5) retain explicit 2D wedge/hash on C7.
                    is_non_chair_oxo_46 = bool(
                        is_oxocarbenium and oxo_mode in ("B25", "4E", "4H3", "3H4", "4H3_sideon", "3H4_sideon")
                    )
                    want_eq_ck = True
                    if (not is_non_chair_oxo_46) and target_ck_cip in ("R", "S"):
                        want_eq_ck = (target_ck_cip == "S") if is_1c4 else (target_ck_cip == "R")
                    u_sub46 = u_eq if want_eq_ck else u_ax
                    sub46_xy = (coords[ck46][0] + u_sub46[0] * bond_len, coords[ck46][1] + u_sub46[1] * bond_len)
                    coords[sub46] = sub46_xy
                    disp_ck46 = ""
                    if is_non_chair_oxo_46 and target_ck_cip in ("R", "S"):
                        disp_ck46 = _pick_acetal_ck_disp(
                            coords[ck46], coords[o4_id], coords[o6_id], sub46_xy, target_ck_cip,
                        )
                    if disp_ck46:
                        bond_styles[(ck46, sub46)] = {"display": disp_ck46, "b": ck46, "e": sub46}
                        protected_tail_ids.add(sub46)
                    if len(ir.neighbor_ids(sub46)) == 1:
                        internal_ids.add(sub46)
                        protected_tail_ids.add(sub46)
                    else:
                        exocyclic_sites.append(
                            ExocyclicSite(
                                core_atom_id=ck46,
                                sub_atom_id=sub46,
                                core_xy=coords[ck46],
                                sub_xy=sub46_xy,
                                dir_vec=u_sub46,
                                length_bl=1.0,
                                is_up=None,
                                display=disp_ck46,
                            )
                        )
                elif len(ck46_subs) == 2:
                    for s_id, uv_k in zip(ck46_subs, (u_eq, u_ax)):
                        s_xy = (coords[ck46][0] + uv_k[0] * bond_len, coords[ck46][1] + uv_k[1] * bond_len)
                        coords[s_id] = s_xy
                        if len(ir.neighbor_ids(s_id)) == 1:
                            internal_ids.add(s_id)
                            protected_tail_ids.add(s_id)
                        else:
                            exocyclic_sites.append(
                                ExocyclicSite(
                                    core_atom_id=ck46,
                                    sub_atom_id=s_id,
                                    core_xy=coords[ck46],
                                    sub_xy=s_xy,
                                    dir_vec=uv_k,
                                    length_bl=1.0,
                                    is_up=None,
                                )
                            )

        extra_display_h: Dict[str, Dict[str, Any]] = {}
        if options.get("anomeric_h") and c1 not in sp2_ring_atoms:
            c1_exo_nbs = [nb for nb in ir.neighbor_ids(c1) if nb not in ring_ids]
            c1_rad = int(ir.atom_by_id(c1).radical or 0)
            if len(c1_exo_nbs) == 1 and c1_rad == 0 and b_ord_map.get((c1, c1_exo_nbs[0]), 1.0) < 2.0:
                nb_exo = c1_exo_nbs[0]
                is_exo_up = (
                    bool(exo_up_map[nb_exo])
                    if nb_exo in exo_up_map
                    else (coords[nb_exo][1] < coords[c1][1] if not is_xflip else coords[nb_exo][1] > coords[c1][1])
                )
                h_face = "down" if is_exo_up else "up"
                h_ang_deg = lobes_table["C1"][h_face][0][0]
                h_uv = _unit_vec(h_ang_deg)
                h_id = f"__h_anom_{c1}"
                coords[h_id] = (
                    coords[c1][0] + 0.90 * bond_len * h_uv[0],
                    coords[c1][1] + 0.90 * bond_len * h_uv[1],
                )
                extra_display_h[h_id] = {"parent": c1, "display": ""}

        match.params["_effective_conformer"] = effective_conformer
        meta_out: Dict[str, Any] = {
            "conformer": effective_conformer,
            "view": view,
            "c6_rotamer_opt": effective_c6_rot_opt,
            "c6_rotamer_atoms": c6_rotamer_atoms,
            "protected_tail_ids": protected_tail_ids,
        }
        if is_oxocarbenium:
            meta_out["oxocarbenium_conformer"] = oxo_mode

        return LockedSubgraph(
            match=match,
            coords=coords,
            bond_styles=bond_styles,
            exocyclic_sites=exocyclic_sites,
            extra_crossing_pairs=extra_crossing_pairs,
            z_overrides=z_overrides,
            internal_atom_ids=internal_ids,
            extra_display_h=extra_display_h,
            meta=meta_out,
        )

    def _layout_flat_hexagon(
        self,
        ir: ChemIR,
        match: ScaffoldMatch,
        bond_len: float = 25.2,
        options: Optional[Dict[str, Any]] = None,
    ) -> LockedSubgraph:
        """Literature flat-top regular hexagon projection for 1,2:3,4-diacetal pyranoses (e.g. CAS 4064-06-6
        1,2:3,4-di-O-isopropylidene-alpha-D-Galp) with plain ring bonds and explicit stereo wedges/hashes."""
        options = options or {}
        view = str(options.get("view", match.params.get("view", "default")))
        is_xflip = view == "x_flip"
        is_yflip = view == "y_flip"
        flip_stereo = is_xflip ^ is_yflip

        amap = match.atom_map
        o5, c1, c2, c3, c4, c5 = amap["O5"], amap["C1"], amap["C2"], amap["C3"], amap["C4"], amap["C5"]
        ring_ids = {o5, c1, c2, c3, c4, c5}
        exo_up_map = self._resolve_exo_up_map(ir, match)

        defined_stereo_atoms: Set[str] = {
            st.atoms[0]
            for st in ir.stereo
            if st.kind == "tetrahedral"
            and st.atoms
            and (st.value in ("R", "S") or st.params.get("parity") in ("CW", "CCW"))
        }

        # Exact flat-top regular hexagon (all 6 edges = 1.000 * bond_len):
        # C5 top-left, O5 top-right, C1 mid-right, C2 bottom-right, C3 bottom-left, C4 mid-left.
        s3_2 = math.sqrt(3.0) * 0.5
        base_rel: Dict[str, Tuple[float, float]] = {
            "C5": (-0.5, -s3_2),
            "O5": (+0.5, -s3_2),
            "C1": (+1.0,  0.0),
            "C2": (+0.5, +s3_2),
            "C3": (-0.5, +s3_2),
            "C4": (-1.0,  0.0),
        }
        coords: Dict[str, Tuple[float, float]] = {}
        for rk, (rx, ry) in base_rel.items():
            if is_yflip:
                rx = -rx
            if is_xflip:
                ry = -ry
            coords[amap[rk]] = (rx * bond_len, ry * bond_len)

        # Plain solid ring bonds (zero chair bold/wedge perspective on flat twist-boat hexagon)
        bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = {
            (o5, c1): {"display": "", "b": o5, "e": c1},
            (c1, c2): {"display": "", "b": c1, "e": c2},
            (c2, c3): {"display": "", "b": c2, "e": c3},
            (c3, c4): {"display": "", "b": c3, "e": c4},
            (c4, c5): {"display": "", "b": c4, "e": c5},
            (c5, o5): {"display": "", "b": c5, "e": o5},
        }
        internal_ids: Set[str] = set(ring_ids)
        protected_tail_ids: Set[str] = set()
        exocyclic_sites: List[ExocyclicSite] = []
        acetal_atoms_placed: Set[str] = set()

        def _stereo_disp(ring_c: str, sub_id: str) -> str:
            if ring_c not in defined_stereo_atoms and sub_id not in exo_up_map:
                return ""
            is_up = bool(exo_up_map.get(sub_id, True))
            if flip_stereo:
                is_up = not is_up
            return "WedgeBegin" if is_up else "WedgedHashBegin"

        # 1. Fused 5-membered cyclic acetals / ketals on (C1,C2), (C3,C4), (C2,C3) as exact regular pentagons
        for role_a, role_b in (("C1", "C2"), ("C3", "C4"), ("C2", "C3")):
            ca, cb = amap[role_a], amap[role_b]
            ex_a = [n for n in ir.neighbor_ids(ca) if n not in ring_ids and n not in acetal_atoms_placed]
            ex_b = [n for n in ir.neighbor_ids(cb) if n not in ring_ids and n not in acetal_atoms_placed]
            found_k = None
            for oa in ex_a:
                if ir.atom_by_id(oa).element not in ("O", "N", "S"):
                    continue
                na = set(ir.neighbor_ids(oa)) - ring_ids
                for ob in ex_b:
                    if ir.atom_by_id(ob).element not in ("O", "N", "S"):
                        continue
                    shared = na & (set(ir.neighbor_ids(ob)) - ring_ids)
                    if shared:
                        found_k = (oa, ob, sorted(shared)[0])
                        break
                if found_k is not None:
                    break
            if found_k is None:
                continue

            oa, ob, kc = found_k
            pa, pb = coords[ca], coords[cb]
            mx, my = 0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])
            # Outward normal points away from hexagon center (0, 0)
            n_len = math.hypot(mx, my) or 1.0
            nx, ny = mx / n_len, my / n_len
            tx, ty = pb[0] - pa[0], pb[1] - pa[1]
            t_len = math.hypot(tx, ty) or 1.0
            tx, ty = tx / t_len, ty / t_len

            # Exact regular pentagon (all 5 sides = 1.000 * bond_len, all interior angles = 108 deg)
            cos18 = math.cos(math.radians(18.0))
            sin18 = math.sin(math.radians(18.0))
            apex_h = cos18 + math.sin(math.radians(36.0))
            poa = (pa[0] + bond_len * (cos18 * nx - sin18 * tx), pa[1] + bond_len * (cos18 * ny - sin18 * ty))
            pob = (pb[0] + bond_len * (cos18 * nx + sin18 * tx), pb[1] + bond_len * (cos18 * ny + sin18 * ty))
            pkc = (mx + apex_h * bond_len * nx, my + apex_h * bond_len * ny)

            coords[oa] = poa
            coords[ob] = pob
            coords[kc] = pkc
            internal_ids.update([oa, ob, kc])
            protected_tail_ids.update([oa, ob, kc])
            acetal_atoms_placed.update([oa, ob, kc])

            da = _stereo_disp(ca, oa)
            db = _stereo_disp(cb, ob)
            bond_styles[(ca, oa)] = {"display": da, "b": ca, "e": oa}
            bond_styles[(cb, ob)] = {"display": db, "b": cb, "e": ob}
            bond_styles[(oa, kc)] = {"display": "", "b": oa, "e": kc}
            bond_styles[(ob, kc)] = {"display": "", "b": ob, "e": kc}

            # Geminal substituents on ketal apex (e.g. CMe2 methyls) fanning cleanly outward at +/-38 deg
            kc_subs = [n for n in ir.neighbor_ids(kc) if n not in (oa, ob) and n not in ring_ids]
            out_ang = math.degrees(math.atan2(ny, nx))
            if len(kc_subs) == 1:
                ang_list = [out_ang]
            else:
                ang_list = [out_ang - 38.0 + (76.0 * i / max(1, len(kc_subs) - 1)) for i in range(len(kc_subs))]
            for sub_k, ang_k in zip(kc_subs, ang_list):
                uk = _unit_vec(ang_k)
                psub = (pkc[0] + uk[0] * bond_len, pkc[1] + uk[1] * bond_len)
                coords[sub_k] = psub
                internal_ids.add(sub_k)
                protected_tail_ids.add(sub_k)
                bond_styles[(kc, sub_k)] = {"display": "", "b": kc, "e": sub_k}
                if len(ir.neighbor_ids(sub_k)) >= 2:
                    exocyclic_sites.append(
                        ExocyclicSite(
                            core_atom_id=kc,
                            sub_atom_id=sub_k,
                            core_xy=pkc,
                            sub_xy=psub,
                            dir_vec=uk,
                            length_bl=1.0,
                            is_up=None,
                            display="",
                        )
                    )

        # 2. C5-C6 vertical wedge/hash stem + C6-O6 up-right arm (clean for both -CH2OH and 1->6 disaccharides!)
        c6_id = amap.get("C6")
        if c6_id and c6_id not in acetal_atoms_placed and c6_id in ir.neighbor_ids(c5):
            pc5 = coords[c5]
            u_c6 = (0.0, +1.0 if is_xflip else -1.0)
            pc6 = (pc5[0] + u_c6[0] * bond_len, pc5[1] + u_c6[1] * bond_len)
            coords[c6_id] = pc6
            internal_ids.add(c6_id)
            protected_tail_ids.add(c6_id)
            dc6 = _stereo_disp(c5, c6_id)
            bond_styles[(c5, c6_id)] = {"display": dc6, "b": c5, "e": c6_id}
            acetal_atoms_placed.add(c6_id)

            c6_nbs = [n for n in ir.neighbor_ids(c6_id) if n != c5]
            if len(c6_nbs) == 1:
                o6 = c6_nbs[0]
                ang_o6 = -150.0 if is_yflip else -30.0
                if is_xflip:
                    ang_o6 = -ang_o6
                u_o6 = _unit_vec(ang_o6)
                po6 = (pc6[0] + u_o6[0] * bond_len, pc6[1] + u_o6[1] * bond_len)
                coords[o6] = po6
                protected_tail_ids.add(o6)
                bond_styles[(c6_id, o6)] = {"display": "", "b": c6_id, "e": o6}
                exocyclic_sites.append(
                    ExocyclicSite(
                        core_atom_id=c6_id,
                        sub_atom_id=o6,
                        core_xy=pc6,
                        sub_xy=po6,
                        dir_vec=u_o6,
                        length_bl=1.0,
                        is_up=None,
                        display="",
                    )
                )
            else:
                exocyclic_sites.append(
                    ExocyclicSite(
                        core_atom_id=c5,
                        sub_atom_id=c6_id,
                        core_xy=pc5,
                        sub_xy=pc6,
                        dir_vec=u_c6,
                        length_bl=1.0,
                        is_up=exo_up_map.get(c6_id),
                        display=dc6,
                    )
                )

        # 3. Any remaining non-acetal exocyclic substituents on C1..C5 radially outward with exact stereo
        for role in ("C1", "C2", "C3", "C4", "C5"):
            cid = amap[role]
            cxy = coords[cid]
            rem = [n for n in ir.neighbor_ids(cid) if n not in ring_ids and n not in acetal_atoms_placed]
            if not rem:
                continue
            rad_ang = math.degrees(math.atan2(cxy[1], cxy[0]))
            for idx_r, sub_id in enumerate(rem):
                ang_s = rad_ang if len(rem) == 1 else (rad_ang - 28.0 + 56.0 * idx_r)
                us = _unit_vec(ang_s)
                sxy = (cxy[0] + us[0] * bond_len, cxy[1] + us[1] * bond_len)
                coords[sub_id] = sxy
                ds = _stereo_disp(cid, sub_id)
                bond_styles[(cid, sub_id)] = {"display": ds, "b": cid, "e": sub_id}
                exocyclic_sites.append(
                    ExocyclicSite(
                        core_atom_id=cid,
                        sub_atom_id=sub_id,
                        core_xy=cxy,
                        sub_xy=sxy,
                        dir_vec=us,
                        length_bl=1.0,
                        is_up=exo_up_map.get(sub_id),
                        display=ds,
                    )
                )

        rot_deg = float(options.get("rotate_deg", 0.0) or 0.0)
        if abs(rot_deg) > 1e-6:
            rad = math.radians(rot_deg)
            cr, sr = math.cos(rad), math.sin(rad)
            def _rot(pt: Tuple[float, float]) -> Tuple[float, float]:
                return (pt[0] * cr - pt[1] * sr, pt[0] * sr + pt[1] * cr)
            coords = {k: _rot(v) for k, v in coords.items()}
            exocyclic_sites = [
                ExocyclicSite(
                    core_atom_id=s.core_atom_id,
                    sub_atom_id=s.sub_atom_id,
                    core_xy=_rot(s.core_xy),
                    sub_xy=_rot(s.sub_xy),
                    dir_vec=_rot(s.dir_vec),
                    length_bl=s.length_bl,
                    is_up=s.is_up,
                    display=s.display,
                )
                for s in exocyclic_sites
            ]

        match.params["_effective_conformer"] = "flat_hexagon"
        return LockedSubgraph(
            match=match,
            coords=coords,
            bond_styles=bond_styles,
            exocyclic_sites=exocyclic_sites,
            extra_crossing_pairs=[],
            z_overrides={},
            internal_atom_ids=internal_ids,
            extra_display_h={},
            meta={
                "conformer": "flat_hexagon",
                "view": view,
                "protected_tail_ids": protected_tail_ids,
            },
        )

    def lift_3d(
        self,
        nodes: Dict[str, Dict[str, Any]],
        bonds: List[Dict[str, Any]],
        candidate_ring: List[str],
    ) -> Optional[Dict[str, Dict[str, Any]]]:
        """Lift a parsed 6-membered chair, glycal, or oxocarbenium ring (all 6 families) back to exact 3D local stars."""
        if len(candidate_ring) != 6:
            return None
        bmap: Dict[Tuple[str, str], Dict[str, Any]] = {}
        adj: Dict[str, List[str]] = {nid: [] for nid in candidate_ring}
        ring_set = set(candidate_ring)
        for b in bonds:
            u, v = b["b"], b["e"]
            bmap[(u, v)] = b
            bmap[(v, u)] = b
            if u in ring_set and v in ring_set:
                adj.setdefault(u, []).append(v)
                adj.setdefault(v, []).append(u)

        o_nodes = [nid for nid in candidate_ring if nodes[nid].get("element") == 8]
        if len(o_nodes) != 1:
            return None
        o5 = o_nodes[0]
        nbs_o = adj[o5]
        if len(nbs_o) != 2:
            return None
        pts_raw = {nid: (nodes[nid]["x"], nodes[nid]["y"]) for nid in candidate_ring}

        bold_pair = None
        for i in range(6):
            u, v = candidate_ring[i], candidate_ring[(i + 1) % 6]
            disp = (bmap.get((u, v), {}).get("display") or "").lower()
            if disp == "bold":
                bold_pair = (u, v)
                break

        is_xflip = False
        is_yflip = False
        is_sideon_oxo = False
        is_b25_oxo = False

        if bold_pair is None:
            # Check for side-on horizontal oxocarbenium half-chair (4H3_sideon / 3H4_sideon):
            # no Bold bond, intra-ring O5=C1 double bond, and no exocyclic wedges on C2..C5.
            c1_dbl = [x for x in nbs_o if float(bmap.get((o5, x), {}).get("order", 1.0)) >= 2.0]
            if len(c1_dbl) != 1:
                return None
            c1 = c1_dbl[0]
            order = [o5, c1]
            while len(order) < 6:
                cur = order[-1]
                nxt = [x for x in adj[cur] if x != order[-2]][0]
                order.append(nxt)
            pts2d = {nid: pts_raw[nid] for nid in order}
            is_sideon_oxo = True
        else:
            # Distinguish standard view (C3-C2 Bold), B2,5 boat (C3-C4 Bold + O5=C1 double),
            # 3D Y-flipped view (C5-O5 Bold, CLOCKWISE viewed from above), and 3D X-flipped view (C5-O5 Bold, CCW from below).
            if o5 in bold_pair:
                c5 = bold_pair[1] if bold_pair[0] == o5 else bold_pair[0]
                c1 = [x for x in nbs_o if x != c5][0]
                order = [o5, c1]
                while len(order) < 6:
                    cur = order[-1]
                    nxt = [x for x in adj[cur] if x != order[-2]][0]
                    order.append(nxt)
                if (bmap.get((order[0], order[5]), {}).get("display") or "").lower() != "bold":
                    return None
                signed_area2_o5 = sum(
                    pts_raw[order[i]][0] * pts_raw[order[(i + 1) % 6]][1]
                    - pts_raw[order[(i + 1) % 6]][0] * pts_raw[order[i]][1]
                    for i in range(6)
                )
                if signed_area2_o5 > 0.0:
                    # True 3D R_y(180 deg) viewed from ABOVE: O5->C1->C2->C3->C4->C5 is CLOCKWISE!
                    is_yflip = True
                    pts2d = {nid: pts_raw[nid] for nid in order}
                else:
                    # Reflecting across X-axis (y -> -y) maps an X-flipped chair back onto canonical CLOCKWISE order!
                    is_xflip = True
                    pts2d = {nid: (pts_raw[nid][0], -pts_raw[nid][1]) for nid in order}
            else:
                order = [o5, nbs_o[0]]
                while len(order) < 6:
                    cur = order[-1]
                    nxt = [x for x in adj[cur] if x != order[-2]][0]
                    order.append(nxt)
                pts2d = {nid: pts_raw[nid] for nid in order}
                signed_area2 = sum(
                    pts2d[order[i]][0] * pts2d[order[(i + 1) % 6]][1]
                    - pts2d[order[(i + 1) % 6]][0] * pts2d[order[i]][1]
                    for i in range(6)
                )
                if signed_area2 < 0:
                    order = [o5] + list(reversed(order[1:]))
                if (bmap.get((order[2], order[3]), {}).get("display") or "").lower() == "bold":
                    pass
                elif (
                    (bmap.get((order[3], order[4]), {}).get("display") or "").lower() == "bold"
                    and float(bmap.get((order[0], order[1]), {}).get("order", 1.0)) >= 2.0
                ):
                    is_b25_oxo = True
                else:
                    return None

        is_endo_glycal = (not is_sideon_oxo) and (not is_b25_oxo) and float(bmap.get((order[1], order[2]), {}).get("order", 1.0)) >= 2.0
        is_oxocarbenium = (not is_endo_glycal) and float(bmap.get((order[0], order[1]), {}).get("order", 1.0)) >= 2.0
        is_unsat_23 = (
            (not is_sideon_oxo)
            and (not is_b25_oxo)
            and (not is_endo_glycal)
            and (not is_oxocarbenium)
            and float(bmap.get((order[2], order[3]), {}).get("order", 1.0)) >= 2.0
        )
        sp2_order_indices: Set[int] = set()
        for k_e in range(6):
            u_e, v_e = order[k_e], order[(k_e + 1) % 6]
            if float(bmap.get((u_e, v_e), {}).get("order", 1.0)) >= 2.0:
                sp2_order_indices.add(k_e)
                sp2_order_indices.add((k_e + 1) % 6)

        role_names_fit = ("O5", "C1", "C2", "C3", "C4", "C5")
        cx = sum(pts2d[n][0] for n in order) / 6.0
        cy = sum(pts2d[n][1] for n in order) / 6.0
        obs_c = [(pts2d[nid][0] - cx, pts2d[nid][1] - cy) for nid in order]
        r_obs = math.sqrt(sum(px * px + py * py for px, py in obs_c) / 6.0) or 1.0
        obs_n = [(px / r_obs, py / r_obs) for px, py in obs_c]

        def _kabsch_fit(tpl: Dict[str, Tuple[float, float]]) -> Tuple[float, float]:
            tx = sum(tpl[r][0] for r in role_names_fit) / 6.0
            ty = sum(tpl[r][1] for r in role_names_fit) / 6.0
            tq = [(tpl[r][0] - tx, tpl[r][1] - ty) for r in role_names_fit]
            r_tpl = math.sqrt(sum(qx * qx + qy * qy for qx, qy in tq) / 6.0) or 1.0
            qn = [(qx / r_tpl, qy / r_tpl) for qx, qy in tq]
            num = sum(p[0] * q[1] - p[1] * q[0] for p, q in zip(obs_n, qn))
            den = sum(p[0] * q[0] + p[1] * q[1] for p, q in zip(obs_n, qn))
            rot = math.atan2(num, den)
            cr_rot, sr_rot = math.cos(rot), math.sin(rot)
            err = sum(
                (cr_rot * p[0] - sr_rot * p[1] - q[0]) ** 2
                + (sr_rot * p[0] + cr_rot * p[1] - q[1]) ** 2
                for p, q in zip(obs_n, qn)
            )
            return rot, err

        if is_sideon_oxo:
            rot_4h3s, err_4h3s = _kabsch_fit(PYRANOSE_OXO_4H3_SIDEON_REL)
            rot_3h4s, err_3h4s = _kabsch_fit(PYRANOSE_OXO_3H4_SIDEON_REL)
            if min(err_4h3s, err_3h4s) > 0.45:
                return None
            if err_3h4s < err_4h3s:
                best_rot = rot_3h4s
                lobes_ref = chair_exo_lobes("3H4_sideon", "default")
            else:
                best_rot = rot_4h3s
                lobes_ref = chair_exo_lobes("4H3_sideon", "default")
            is_1c4 = False
        elif is_b25_oxo:
            best_rot, err_b25 = _kabsch_fit(PYRANOSE_OXO_B25_BOAT_REL)
            if err_b25 > 0.55:
                return None
            lobes_ref = chair_exo_lobes("B25", "default")
            is_1c4 = False
        elif is_oxocarbenium:
            if is_yflip:
                oxo_cands = (
                    ("4C1", PYRANOSE_OXO_CHAIR_4C1_YFLIP_REL, False, False),
                    ("1C4", PYRANOSE_OXO_CHAIR_1C4_YFLIP_REL, True, False),
                )
            else:
                oxo_cands = (
                    ("4C1", PYRANOSE_OXO_CHAIR_4C1_REL, False, False),
                    ("1C4", PYRANOSE_OXO_CHAIR_1C4_REL, True, False),
                    ("4E", PYRANOSE_OXO_4E_ENVELOPE_REL, False, False),
                    ("4H3", OXO_HALF_CHAIR_4H3_REL, False, True),
                    ("3H4", OXO_HALF_CHAIR_3H4_REL, True, True),
                )
            best_err = 1e9
            best_rot = 0.0
            best_conf_name = "4C1"
            is_1c4 = False
            best_oxo_flag = False
            for cname, ctpl, c_is_1c4, c_oxo_flag in oxo_cands:
                c_rot, c_err = _kabsch_fit(ctpl)
                if c_err < best_err:
                    best_err = c_err
                    best_rot = c_rot
                    best_conf_name = cname
                    is_1c4 = c_is_1c4
                    best_oxo_flag = c_oxo_flag
            lobes_ref = chair_exo_lobes(best_conf_name, "y_flip" if is_yflip else "default", glycal=False, oxocarbenium=best_oxo_flag)
        else:
            use_half_chair = is_endo_glycal or is_unsat_23
            if is_yflip:
                tpl_d = HALF_CHAIR_4H5_YFLIP_REL if use_half_chair else CHAIR_4C1_YFLIP_REL
                tpl_l = HALF_CHAIR_5H4_YFLIP_REL if use_half_chair else CHAIR_1C4_YFLIP_REL
            else:
                tpl_d = HALF_CHAIR_4H5_REL if use_half_chair else CHAIR_4C1_REL
                tpl_l = HALF_CHAIR_5H4_REL if use_half_chair else CHAIR_1C4_REL
            rot_4c1, err_4c1 = _kabsch_fit(tpl_d)
            rot_1c4, err_1c4 = _kabsch_fit(tpl_l)
            is_1c4 = err_1c4 < err_4c1
            best_rot = rot_1c4 if is_1c4 else rot_4c1
            lobes_ref = chair_exo_lobes(
                ("5H4" if is_1c4 else "4H5") if use_half_chair else ("1C4" if is_1c4 else "4C1"),
                "y_flip" if is_yflip else "default",
                glycal=use_half_chair,
                oxocarbenium=False,
            )
        ct, st = math.cos(best_rot), math.sin(best_rot)

        def to_canon(xy: Tuple[float, float]) -> Tuple[float, float]:
            rx, ry = (xy[0], -xy[1]) if is_xflip else xy
            px, py = rx - cx, ry - cy
            return (ct * px - st * py, st * px + ct * py)

        canon_ring = {nid: to_canon(pts_raw[nid]) for nid in order}

        # Build exact 3D chair coords matching canon vertices
        d = 1.54
        R = d * math.sqrt(8.0 / 9.0)
        h = R / math.sqrt(32.0)
        sign_conf = -1.0 if is_1c4 else 1.0
        role_names = ["O5", "C1", "C2", "C3", "C4", "C5"]
        k_map = {"C1": 0, "C2": 1, "C3": 2, "C4": 3, "C5": 4, "O5": 5}
        coords3d: Dict[str, Tuple[float, float, float]] = {}
        for role, nid in zip(role_names, order):
            k = k_map[role]
            th = math.radians(k * 60.0)
            y3 = (-1.0 if k % 2 == 0 else 1.0) * h * sign_conf
            coords3d[nid] = (R * math.cos(th), y3, R * math.sin(th))

        stars: Dict[str, Dict[str, Any]] = {}
        exo_is_up_lifted: Dict[str, bool] = {}

        ring_adj_all: Dict[str, List[str]] = {nid: [] for nid in order}
        full_adj: Dict[str, List[str]] = {}
        for b in bonds:
            u, v = b["b"], b["e"]
            if u in nodes and v in nodes:
                full_adj.setdefault(u, []).append(v)
                full_adj.setdefault(v, []).append(u)
            if u in ring_adj_all and v not in ring_adj_all and v in nodes:
                ring_adj_all[u].append(v)
            elif v in ring_adj_all and u not in ring_adj_all and u in nodes:
                ring_adj_all[v].append(u)

        for idx_in_order, role in enumerate(role_names):
            if role == "O5" or idx_in_order in sp2_order_indices:
                continue
            cid = order[idx_in_order]
            if any(float(bmap.get((cid, ex), {}).get("order", 1.0)) >= 2.0 for ex in ring_adj_all.get(cid, [])):
                continue
            if (
                role == "C1"
                and len(ring_adj_all.get(cid, [])) == 2
                and all((bmap.get((cid, ex), {}).get("display") or "").lower() == "solid" for ex in ring_adj_all[cid])
            ):
                continue
            p_c = coords3d[cid]
            p_prev = coords3d[order[(idx_in_order - 1) % 6]]
            p_next = coords3d[order[(idx_in_order + 1) % 6]]
            u = [p_prev[i] - p_c[i] for i in range(3)]
            v = [p_next[i] - p_c[i] for i in range(3)]
            nu = math.sqrt(sum(c * c for c in u))
            nv = math.sqrt(sum(c * c for c in v))
            u = [c / nu for c in u]
            v = [c / nv for c in v]
            bis = [-(u[i] + v[i]) for i in range(3)]
            nb_norm = math.sqrt(sum(c * c for c in bis))
            bis = [c / nb_norm for c in bis]
            cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
            nc = math.sqrt(sum(c * c for c in cr))
            cr = [c / nc for c in cr]
            if cr[1] < 0:
                cr = [-c for c in cr]
            c54, s54 = math.sqrt(1.0 / 3.0), math.sqrt(2.0 / 3.0)
            vu = [c54 * bis[i] + s54 * cr[i] for i in range(3)]
            vd = [c54 * bis[i] - s54 * cr[i] for i in range(3)]
            if vu[1] < vd[1]:
                vu, vd = vd, vu

            up_vecs = [_unit_vec(a) for a in lobes_ref[role]["up"][0]]
            dn_vecs = [_unit_vec(a) for a in lobes_ref[role]["down"][0]]
            c2_canon = canon_ring[cid]

            nbr_3d: Dict[str, Tuple[float, float, float]] = {
                order[(idx_in_order - 1) % 6]: p_prev,
                order[(idx_in_order + 1) % 6]: p_next,
            }
            used_up = False
            used_dn = False
            for ex in ring_adj_all[cid]:
                ex_canon = to_canon((nodes[ex]["x"], nodes[ex]["y"]))
                vx, vy = ex_canon[0] - c2_canon[0], ex_canon[1] - c2_canon[1]
                n2 = math.hypot(vx, vy) or 1.0
                vx, vy = vx / n2, vy / n2
                dot_up = max(vx * uv2[0] + vy * uv2[1] for uv2 in up_vecs)
                dot_dn = max(vx * dv2[0] + vy * dv2[1] for dv2 in dn_vecs)
                is_up = dot_up > dot_dn if abs(dot_up - dot_dn) > 0.05 else (vy < 0.0)
                exo_is_up_lifted[ex] = is_up
                vec3 = vu if is_up else vd
                if is_up:
                    used_up = True
                else:
                    used_dn = True
                nbr_3d[ex] = (p_c[0] + 1.48 * vec3[0], p_c[1] + 1.48 * vec3[1], p_c[2] + 1.48 * vec3[2])

            implicit_h = None
            if len(ring_adj_all[cid]) == 1:
                vec_h = vd if used_up else vu
                implicit_h = (p_c[0] + 1.09 * vec_h[0], p_c[1] + 1.09 * vec_h[1], p_c[2] + 1.09 * vec_h[2])

            stars[cid] = {
                "center": p_c,
                "neighbors": nbr_3d,
                "implicit_h": implicit_h,
            }

        # Lift chair-fused 4,6-O-acetal (C4-C5-C6-O6-C7-O4) to exact 3D diamond-lattice chair-chair coords
        # so plain solid equatorial/axial C7-Ph (Invariant B) recovers 100% exact CIP without wedges/hashes!
        if (not is_sideon_oxo) and (not is_b25_oxo):
            c4_id, c5_id = order[4], order[5]
            c3_id, c2_id = order[3], order[2]
            c6_cands = [x for x in ring_adj_all.get(c5_id, []) if nodes[x].get("element") == 6]
            o4_cands = [x for x in ring_adj_all.get(c4_id, []) if nodes[x].get("element") == 8]
            acetal46: Optional[Tuple[str, str, str, str]] = None
            for c6_cand in c6_cands:
                c6_nbs = [x for x in full_adj.get(c6_cand, []) if x != c5_id and x not in ring_set]
                for o6_cand in c6_nbs:
                    if nodes[o6_cand].get("element") != 8:
                        continue
                    o6_nbs = set(full_adj.get(o6_cand, [])) - {c6_cand} - ring_set
                    for o4_cand in o4_cands:
                        o4_nbs = set(full_adj.get(o4_cand, [])) - {c4_id} - ring_set
                        shared_c7 = [
                            x for x in (o6_nbs & o4_nbs)
                            if nodes[x].get("element") == 6
                            and all(
                                float(bmap.get((u_a, v_a), {}).get("order", 1.0)) < 1.5
                                for u_a, v_a in ((c5_id, c6_cand), (c6_cand, o6_cand), (o6_cand, x), (x, o4_cand), (o4_cand, c4_id))
                            )
                        ]
                        if len(shared_c7) == 1:
                            acetal46 = (c6_cand, o6_cand, shared_c7[0], o4_cand)
                            break
                    if acetal46 is not None:
                        break
                if acetal46 is not None:
                    break

            if acetal46 is not None:
                c6_id, o6_id, c7_id, o4_id = acetal46
                c7_exos = [
                    x for x in full_adj.get(c7_id, [])
                    if x not in (o4_id, o6_id) and x in nodes
                ]
                # Only lift C7 into 3D stars if C7 is tetrahedral with plain solid exocyclic bonds
                # (preserves backward compatibility if an external legacy CDXML explicitly wedged C7-Ph!)
                has_explicit_c7_stereo = any(
                    (bmap.get((c7_id, ex), {}).get("display") or "").lower()
                    in ("wedgebegin", "wedgeend", "wedgedhashbegin", "wedgedhashend", "hash", "wavy")
                    for ex in c7_exos
                )
                has_c7_dbl = any(
                    float(bmap.get((c7_id, ex), {}).get("order", 1.0)) >= 1.8
                    for ex in c7_exos
                )
                if c7_exos and (not has_explicit_c7_stereo) and (not has_c7_dbl):
                    def _add3(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> Tuple[float, float, float]:
                        return (a[0] + b[0], a[1] + b[1], a[2] + b[2])

                    def _sub3(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> Tuple[float, float, float]:
                        return (a[0] - b[0], a[1] - b[1], a[2] - b[2])

                    def _norm3(a: Tuple[float, float, float]) -> Tuple[float, float, float]:
                        ln3 = math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]) or 1.0
                        return (a[0] / ln3, a[1] / ln3, a[2] / ln3)

                    is_trans_46 = exo_is_up_lifted.get(c6_id, not is_1c4) != exo_is_up_lifted.get(o4_id, is_1c4)
                    v_c5_c6 = _sub3(coords3d[c4_id], coords3d[c3_id])
                    p3_c6 = _add3(coords3d[c5_id], v_c5_c6)
                    if is_trans_46:
                        v_c4_o4 = _sub3(coords3d[c3_id], coords3d[c2_id])
                        p3_o4 = _add3(coords3d[c4_id], v_c4_o4)
                        p3_o6 = _add3(p3_c6, v_c4_o4)
                        p3_c7 = _add3(p3_o6, _sub3(coords3d[c4_id], coords3d[c5_id]))
                        v_c7_eq = _norm3(v_c4_o4)
                        v_c7_ax = (0.0, sign_conf, 0.0)
                    else:
                        v_ax3 = (0.0, sign_conf * d, 0.0)
                        p3_o4 = _add3(coords3d[c4_id], v_ax3)
                        p3_o6 = _add3(p3_c6, v_ax3)
                        p3_c7 = _add3(p3_o4, v_c5_c6)
                        u1_7 = _norm3(_sub3(p3_o4, p3_c7))
                        u2_7 = _norm3(_sub3(p3_o6, p3_c7))
                        bis7 = _norm3((-(u1_7[0] + u2_7[0]), -(u1_7[1] + u2_7[1]), -(u1_7[2] + u2_7[2])))
                        cr7 = _norm3((
                            u1_7[1] * u2_7[2] - u1_7[2] * u2_7[1],
                            u1_7[2] * u2_7[0] - u1_7[0] * u2_7[2],
                            u1_7[0] * u2_7[1] - u1_7[1] * u2_7[0],
                        ))
                        c54_7, s54_7 = math.sqrt(1.0 / 3.0), math.sqrt(2.0 / 3.0)
                        cand_a7 = tuple(c54_7 * bis7[i] + s54_7 * cr7[i] for i in range(3))
                        cand_b7 = tuple(c54_7 * bis7[i] - s54_7 * cr7[i] for i in range(3))
                        if abs(cand_a7[1]) >= abs(cand_b7[1]):
                            v_c7_ax, v_c7_eq = cand_a7, cand_b7
                        else:
                            v_c7_ax, v_c7_eq = cand_b7, cand_a7

                    # Canonical 2D equatorial vs axial reference vectors at C7
                    c7_can = to_canon((nodes[c7_id]["x"], nodes[c7_id]["y"]))
                    if is_trans_46:
                        eq2_raw = (canon_ring[c3_id][0] - canon_ring[c2_id][0], canon_ring[c3_id][1] - canon_ring[c2_id][1])
                        eq2_ln = math.hypot(*eq2_raw) or 1.0
                        eq2_u = (eq2_raw[0] / eq2_ln, eq2_raw[1] / eq2_ln)
                    else:
                        eq2_u = (1.0, 0.0) if is_yflip else (-1.0, 0.0)
                    ax2_u = (0.0, -sign_conf)

                    nbr_3d_c7: Dict[str, Tuple[float, float, float]] = {
                        o4_id: p3_o4,
                        o6_id: p3_o6,
                    }
                    used_eq_7 = False
                    for ex7 in c7_exos:
                        ex7_can = to_canon((nodes[ex7]["x"], nodes[ex7]["y"]))
                        vx7, vy7 = ex7_can[0] - c7_can[0], ex7_can[1] - c7_can[1]
                        n7 = math.hypot(vx7, vy7) or 1.0
                        vx7, vy7 = vx7 / n7, vy7 / n7
                        dot_eq7 = vx7 * eq2_u[0] + vy7 * eq2_u[1]
                        dot_ax7 = vx7 * ax2_u[0] + vy7 * ax2_u[1]
                        is_eq7 = dot_eq7 >= dot_ax7
                        if is_eq7:
                            used_eq_7 = True
                        vec7 = v_c7_eq if is_eq7 else v_c7_ax
                        nbr_3d_c7[ex7] = (
                            p3_c7[0] + 1.48 * vec7[0],
                            p3_c7[1] + 1.48 * vec7[1],
                            p3_c7[2] + 1.48 * vec7[2],
                        )
                    imp_h7 = None
                    if len(c7_exos) == 1:
                        vh7 = v_c7_ax if used_eq_7 else v_c7_eq
                        imp_h7 = (
                            p3_c7[0] + 1.09 * vh7[0],
                            p3_c7[1] + 1.09 * vh7[1],
                            p3_c7[2] + 1.09 * vh7[2],
                        )
                    stars[c7_id] = {
                        "center": p3_c7,
                        "neighbors": nbr_3d_c7,
                        "implicit_h": imp_h7,
                    }

        return stars


def _pick_acetal_ck_disp(
    ck_xy: Tuple[float, float],
    o4_xy: Tuple[float, float],
    o6_xy: Tuple[float, float],
    sub_xy: Tuple[float, float],
    target_cip: str,
) -> str:
    """Compute WedgeBegin or WedgedHashBegin on (ck -> sub) so 2D bond-dirs recover target_cip."""
    if target_cip not in ("R", "S"):
        return ""
    from rdkit.Geometry import Point3D

    for cand_disp in ("WedgeBegin", "WedgedHashBegin"):
        rw = Chem.RWMol()
        ck_i = rw.AddAtom(Chem.Atom(6))
        o4_i = rw.AddAtom(Chem.Atom(8))
        c4_i = rw.AddAtom(Chem.Atom(6))
        c4_o = rw.AddAtom(Chem.Atom(8))
        c4_c = rw.AddAtom(Chem.Atom(6))
        o6_i = rw.AddAtom(Chem.Atom(8))
        c6_i = rw.AddAtom(Chem.Atom(6))
        sub_i = rw.AddAtom(Chem.Atom(6))
        rw.AddBond(ck_i, o4_i, Chem.BondType.SINGLE)
        rw.AddBond(o4_i, c4_i, Chem.BondType.SINGLE)
        rw.AddBond(c4_i, c4_o, Chem.BondType.SINGLE)
        rw.AddBond(c4_i, c4_c, Chem.BondType.SINGLE)
        rw.AddBond(ck_i, o6_i, Chem.BondType.SINGLE)
        rw.AddBond(o6_i, c6_i, Chem.BondType.SINGLE)
        rw.AddBond(ck_i, sub_i, Chem.BondType.SINGLE)
        b_sub = rw.GetBondBetweenAtoms(ck_i, sub_i)
        b_sub.SetBondDir(
            Chem.BondDir.BEGINWEDGE if cand_disp == "WedgeBegin" else Chem.BondDir.BEGINDASH
        )
        mol = rw.GetMol()
        conf = Chem.Conformer(mol.GetNumAtoms())
        pts = {
            ck_i: (ck_xy[0], -ck_xy[1], 0.0),
            o4_i: (o4_xy[0], -o4_xy[1], 0.0),
            o6_i: (o6_xy[0], -o6_xy[1], 0.0),
            sub_i: (sub_xy[0], -sub_xy[1], 0.0),
            c4_i: (o4_xy[0] + 15.0, -o4_xy[1] + 5.0, 0.0),
            c4_o: (o4_xy[0] + 25.0, -o4_xy[1] + 10.0, 0.0),
            c4_c: (o4_xy[0] + 25.0, -o4_xy[1], 0.0),
            c6_i: (o6_xy[0] + 15.0, -o6_xy[1] - 5.0, 0.0),
        }
        for k, pt in pts.items():
            conf.SetAtomPosition(k, Point3D(*pt))
        cid_conf = mol.AddConformer(conf, assignId=True)
        Chem.SanitizeMol(mol)
        Chem.AssignChiralTypesFromBondDirs(mol, cid_conf)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        cip = dict(Chem.FindMolChiralCenters(mol, includeCIP=True)).get(ck_i)
        if cip == target_cip:
            return cand_disp
    return ""


def _pick_5ring_ck_disps(
    ir: ChemIR,
    ck: str,
    oa: str,
    ob: str,
    s0: str,
    s1: str,
    pck: Tuple[float, float],
    poa: Tuple[float, float],
    pob: Tuple[float, float],
    ps0: Tuple[float, float],
    ps1: Tuple[float, float],
    target_cip: str,
) -> Tuple[str, str]:
    """Choose (WedgeBegin, WedgedHashBegin) or reverse on ck->(s0, s1) matching target_cip."""
    if target_cip not in ("R", "S"):
        return ("", "")
    from rdkit.Chem import rdDepictor
    from rdkit.Geometry import Point3D

    base_mol, id_to_idx = ir_to_rdkit(ir)
    ck_i = id_to_idx.get(ck)
    s0_i = id_to_idx.get(s0)
    s1_i = id_to_idx.get(s1)
    if ck_i is None or s0_i is None or s1_i is None:
        return ("", "")

    pos_ov = {
        id_to_idx[ck]: (pck[0], -pck[1], 0.0),
        id_to_idx[oa]: (poa[0], -poa[1], 0.0),
        id_to_idx[ob]: (pob[0], -pob[1], 0.0),
        s0_i: (ps0[0], -ps0[1], 0.0),
        s1_i: (ps1[0], -ps1[1], 0.0),
    }
    for d0, d1 in (("WedgeBegin", "WedgedHashBegin"), ("WedgedHashBegin", "WedgeBegin")):
        m = Chem.Mol(base_mol)
        for a in m.GetAtoms():
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        for b in m.GetBonds():
            b.SetBondDir(Chem.BondDir.NONE)
        rdDepictor.Compute2DCoords(m)
        conf = m.GetConformer()
        for ix, pt in pos_ov.items():
            conf.SetAtomPosition(ix, Point3D(*pt))
        b0 = m.GetBondBetweenAtoms(ck_i, s0_i)
        b1 = m.GetBondBetweenAtoms(ck_i, s1_i)
        if b0 is None or b1 is None:
            continue
        # Ensure bond begin matches ck_i before assigning BEGINWEDGE/BEGINDASH
        if b0.GetBeginAtomIdx() == ck_i:
            b0.SetBondDir(Chem.BondDir.BEGINWEDGE if d0 == "WedgeBegin" else Chem.BondDir.BEGINDASH)
        else:
            b0.SetBondDir(Chem.BondDir.BEGINDASH if d0 == "WedgeBegin" else Chem.BondDir.BEGINWEDGE)
        if b1.GetBeginAtomIdx() == ck_i:
            b1.SetBondDir(Chem.BondDir.BEGINWEDGE if d1 == "WedgeBegin" else Chem.BondDir.BEGINDASH)
        else:
            b1.SetBondDir(Chem.BondDir.BEGINDASH if d1 == "WedgeBegin" else Chem.BondDir.BEGINWEDGE)
        Chem.AssignChiralTypesFromBondDirs(m, conf.GetId())
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
        got = dict(Chem.FindMolChiralCenters(m, includeCIP=True)).get(ck_i)
        if got == target_cip:
            return (d0, d1)
    return ("", "")
