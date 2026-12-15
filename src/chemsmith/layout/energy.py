"""Unified 5-term carbohydrate aesthetic energy evaluator & local discrete/continuous optimizer."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from ..core.ir import ChemIR
from ..core.rich_text import _heteroatom_h_on_left
from ..scaffolds.base import ExocyclicSite, LockedSubgraph
from ..scaffolds.pyranose_chair import chair_exo_lobes
from ..superatom import FoldedSuperatom, compute_superatom_text_layout


def rot_xy(xy: Tuple[float, float], rad: float, pivot: Tuple[float, float] = (0.0, 0.0)) -> Tuple[float, float]:
    ct, st = math.cos(rad), math.sin(rad)
    px, py = xy[0] - pivot[0], xy[1] - pivot[1]
    return (pivot[0] + ct * px - st * py, pivot[1] + st * px + ct * py)


def dist_pt(a: Tuple[float, float], b: Tuple[float, float]) -> float:
    return math.hypot(a[0] - b[0], a[1] - b[1])


def pt_seg_dist(pt: Tuple[float, float], p1: Tuple[float, float], p2: Tuple[float, float]) -> float:
    """Return shortest Euclidean distance from point pt to line segment p1-p2."""
    dx, dy = p2[0] - p1[0], p2[1] - p1[1]
    l2 = dx * dx + dy * dy
    if l2 < 1e-12:
        return math.hypot(pt[0] - p1[0], pt[1] - p1[1])
    t = max(0.0, min(1.0, ((pt[0] - p1[0]) * dx + (pt[1] - p1[1]) * dy) / l2))
    return math.hypot(pt[0] - (p1[0] + t * dx), pt[1] - (p1[1] + t * dy))


def seg_intersect(
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    p3: Tuple[float, float],
    p4: Tuple[float, float],
    eps: float = 0.025,
) -> bool:
    x1, y1 = p1
    x2, y2 = p2
    x3, y3 = p3
    x4, y4 = p4
    if (x1 < x3 and x2 < x3 and x1 < x4 and x2 < x4) or (x1 > x3 and x2 > x3 and x1 > x4 and x2 > x4):
        return False
    if (y1 < y3 and y2 < y3 and y1 < y4 and y2 < y4) or (y1 > y3 and y2 > y3 and y1 > y4 and y2 > y4):
        return False
    denom = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
    if abs(denom) < 1e-8:
        return False
    t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / denom
    u = -((x1 - x2) * (y1 - y3) - (y1 - y2) * (x1 - x3)) / denom
    return eps < t < 1.0 - eps and eps < u < 1.0 - eps


def estimate_label_rect(
    text: str,
    x: float,
    y: float,
    justification: str,
    label_size: float = 14.0,
) -> Tuple[float, float, float, float]:
    w = max(0.55, len(text)) * 0.65 * label_size
    top = y - 0.72 * label_size
    bottom = y + 0.14 * label_size
    if justification == "Right":
        return (x - w, top, x, bottom)
    if justification == "Center":
        return (x - 0.5 * w, top, x + 0.5 * w, bottom)
    return (x, top, x + w, bottom)


def rects_clearance(r1: Tuple[float, float, float, float], r2: Tuple[float, float, float, float]) -> float:
    dx = max(0.0, r1[0] - r2[2], r2[0] - r1[2])
    dy = max(0.0, r1[1] - r2[3], r2[1] - r1[3])
    if dx > 0 or dy > 0:
        return math.hypot(dx, dy)
    ox = min(r1[2], r2[2]) - max(r1[0], r2[0])
    oy = min(r1[3], r2[3]) - max(r1[1], r2[1])
    return -min(ox, oy)


def label_hits_graph(
    rect: Tuple[float, float, float, float],
    owner_id: str,
    pts: Dict[str, Tuple[float, float]],
    bonds: Sequence[Tuple[str, str]],
    pad: float = 3.0,
) -> bool:
    """Return True if a multi-char label bbox encroaches on any non-incident atom or bond."""
    x0, y0, x1, y1 = rect[0] - pad, rect[1] - pad, rect[2] + pad, rect[3] + pad
    edges = (
        ((x0, y0), (x1, y0)),
        ((x1, y0), (x1, y1)),
        ((x1, y1), (x0, y1)),
        ((x0, y1), (x0, y0)),
    )
    for k, (px, py) in pts.items():
        if k == owner_id:
            continue
        if x0 <= px <= x1 and y0 <= py <= y1:
            return True
    for u, v in bonds:
        if owner_id == u or owner_id == v or u not in pts or v not in pts:
            continue
        p1, p2 = pts[u], pts[v]
        p1x, p1y = p1
        p2x, p2y = p2
        if (p1x < x0 and p2x < x0) or (p1x > x1 and p2x > x1) or (p1y < y0 and p2y < y0) or (p1y > y1 and p2y > y1):
            continue
        if (x0 <= p1x <= x1 and y0 <= p1y <= y1) or (x0 <= p2x <= x1 and y0 <= p2y <= y1):
            return True
        if any(seg_intersect(p1, p2, e1, e2, eps=0.0) for e1, e2 in edges):
            return True
    return False


def collect_label_rects(
    pts: Dict[str, Tuple[float, float]],
    ir: ChemIR,
    adj: Dict[str, List[str]],
    superatoms: Dict[str, FoldedSuperatom],
    label_size: float = 14.0,
    bond_pairs: Optional[Sequence[Tuple[str, str]]] = None,
    terminal_carbons: str = "skeletal",
) -> List[Tuple[str, str, Tuple[float, float, float, float]]]:
    rects: List[Tuple[str, str, Tuple[float, float, float, float]]] = []
    bo_sum: Dict[str, float] = {}
    for bd in ir.bonds:
        if bd.kind in ("hbond", "ionic", "dative"):
            continue
        bo = float(bd.order or 1.0)
        bo_sum[bd.a] = bo_sum.get(bd.a, 0.0) + bo
        bo_sum[bd.b] = bo_sum.get(bd.b, 0.0) + bo

    active_b: Optional[List[Tuple[str, str]]] = None

    def _get_active_bonds() -> List[Tuple[str, str]]:
        nonlocal active_b
        if active_b is None:
            if bond_pairs is not None:
                active_b = [(u, v) for u, v in bond_pairs if u in pts and v in pts]
            else:
                seen_b: Set[Tuple[str, str]] = set()
                tmp_b: List[Tuple[str, str]] = []
                for u_k, nbs_k in adj.items():
                    if u_k not in pts:
                        continue
                    for v_k in nbs_k:
                        if v_k not in pts:
                            continue
                        pair_k = (u_k, v_k) if u_k < v_k else (v_k, u_k)
                        if pair_k not in seen_b:
                            seen_b.add(pair_k)
                            tmp_b.append(pair_k)
                active_b = tmp_b
        return active_b

    for k, (kx, ky) in pts.items():
        if k in superatoms:
            sa = superatoms[k]
            par_xy = pts.get(sa.parent_atom_id)
            if par_xy:
                tl = compute_superatom_text_layout(sa.label, (kx, ky), par_xy, label_size)
                rect_k = estimate_label_rect(sa.label, tl["x"], tl["y"], tl["justification"], label_size)
                # Discrete 2-state label flip ({OAc/AcO, OTES/TESO}) for strictly vertical superatoms:
                # matches the final label side-flip pass so energy evaluation never hallucinates a clash
                # on vertical axial bonds (e.g. D-Gal C4 axial-up) that cleanly flip left into open space.
                if abs(par_xy[0] - kx) <= 0.6 and len(sa.label) >= 2:
                    ab_list = _get_active_bonds()
                    if label_hits_graph(rect_k, k, pts, ab_list, pad=2.5):
                        alt_side = "Right" if tl["justification"] == "Left" else "Left"
                        tl_alt = compute_superatom_text_layout(sa.label, (kx, ky), par_xy, label_size, force_side=alt_side)
                        rect_alt = estimate_label_rect(sa.label, tl_alt["x"], tl_alt["y"], tl_alt["justification"], label_size)
                        if not label_hits_graph(rect_alt, k, pts, ab_list, pad=2.5):
                            rect_k = rect_alt
                rects.append((k, sa.label, rect_k))
        else:
            try:
                air = ir.atom_by_id(k)
                el = air.element
                chg_k = int(air.charge or 0)
                rad_k = int(air.radical or 0)
                exp_h = air.explicit_h
                exp_lbl = air.label
            except KeyError:
                el = "H"
                chg_k = 0
                rad_k = 0
                exp_h = None
                exp_lbl = None
            nbs_k = [n for n in adj.get(k, []) if n in pts]
            if (
                not exp_lbl
                and terminal_carbons != "skeletal"
                and el == "C"
                and chg_k == 0
                and rad_k == 0
                and len(nbs_k) == 1
            ):
                nb_tc = nbs_k[0]
                bo_tc = bo_sum.get(k, 1.0)
                if 0.8 <= bo_tc <= 1.25:
                    if terminal_carbons in ("all_me", "all"):
                        exp_lbl = "Me"
                    elif terminal_carbons == "hetero_me":
                        try:
                            if ir.atom_by_id(nb_tc).element in ("N", "O", "S", "P", "Si", "Se", "B"):
                                exp_lbl = "Me"
                        except KeyError:
                            pass
                elif 1.8 <= bo_tc <= 2.3 and terminal_carbons in ("alkene_ch2", "all"):
                    exp_lbl = "CH2"
            if exp_lbl:
                dx_nbs = [kx - pts[n][0] for n in nbs_k]
                mean_dx = (sum(dx_nbs) / len(dx_nbs)) if dx_nbs else 0.0
                if mean_dx < -0.5:
                    rects.append((k, exp_lbl, estimate_label_rect(exp_lbl, kx + 0.36 * label_size, ky + 0.35 * label_size, "Right", label_size)))
                else:
                    rects.append((k, exp_lbl, estimate_label_rect(exp_lbl, kx - 0.36 * label_size, ky + 0.35 * label_size, "Left", label_size)))
            elif el != "C":
                deg = len(adj.get(k, []))
                val_shells = {
                    "B": (3,), "N": (3,), "O": (2,), "F": (1,),
                    "Si": (4,), "P": (3, 5), "S": (2, 4, 6), "Cl": (1,), "Br": (1,), "I": (1,),
                }
                if exp_h is not None:
                    num_h = max(0, int(exp_h))
                else:
                    sh = val_shells.get(el)
                    if el == "H" and chg_k > 0:
                        num_h = 0
                    elif sh:
                        if chg_k > 0 and el in ("N", "O", "P", "S", "Cl", "Br", "I"):
                            tgt = sh[0] + chg_k
                        elif chg_k < 0:
                            tgt = max(0, sh[0] + chg_k)
                        else:
                            tgt = sh[0]
                            for cand_s in sh:
                                tgt = cand_s
                                if cand_s >= bo_sum.get(k, 0.0) - 1e-6:
                                    break
                        num_h = max(0, int(round(tgt - bo_sum.get(k, 0.0) - rad_k)))
                    else:
                        num_h = 0

                if num_h > 0:
                    nbr_pts = [pts[n] for n in nbs_k]
                    nbr_xs = [p[0] for p in nbr_pts]
                    h_on_left = _heteroatom_h_on_left(kx, ky, nbr_xs, nbr_pts=nbr_pts)
                    h_txt = "H" if num_h == 1 else f"H{num_h}"
                    txt = f"{h_txt}{el}" if h_on_left else f"{el}{h_txt}"
                    if el in ("O", "S") and deg == 1 and bo_sum.get(k, 1.0) <= 1.1 and chg_k == 0:
                        top = ky - 0.37 * label_size
                        bottom = ky + 0.49 * label_size
                        if h_on_left:
                            # ChemDraw flips "OH" -> "HO" leftward from O atom
                            rects.append((k, txt, (kx - 1.15 * label_size, top, kx + 0.42 * label_size, bottom)))
                        else:
                            rects.append((k, txt, (kx - 0.42 * label_size, top, kx + 1.15 * label_size, bottom)))
                    else:
                        tx_h = kx + 0.36 * label_size if h_on_left else kx - 0.36 * label_size
                        just_h = "Right" if h_on_left else "Left"
                        rects.append((k, txt, estimate_label_rect(txt, tx_h, ky + 0.35 * label_size, just_h, label_size)))
                else:
                    rects.append((k, el, estimate_label_rect(el, kx, ky + 0.35 * label_size, "Center", label_size * 0.9)))
    return rects


def ring_ext_angles(lk: LockedSubgraph, core_id: str, rot_rad: float) -> Tuple[float, ...]:
    """Return incoming ring-bond extension angles (deg) at core_id in world frame."""
    if lk.match.plugin_name != "pyranose":
        return ()
    am = lk.match.atom_map
    ring_keys = ("O5", "C1", "C2", "C3", "C4", "C5")
    ring_ids = [am.get(r) for r in ring_keys]
    if core_id not in ring_ids:
        return ()
    idx_r = ring_ids.index(core_id)
    p_c = rot_xy(lk.coords[core_id], rot_rad)
    p_prev = rot_xy(lk.coords[am[ring_keys[(idx_r - 1) % 6]]], rot_rad)
    p_next = rot_xy(lk.coords[am[ring_keys[(idx_r + 1) % 6]]], rot_rad)
    return (
        math.degrees(math.atan2(p_c[1] - p_prev[1], p_c[0] - p_prev[0])),
        math.degrees(math.atan2(p_c[1] - p_next[1], p_c[0] - p_next[0])),
    )


def _ang_diff_deg(a: float, b: float) -> float:
    return abs((a - b + 180.0) % 360.0 - 180.0)


def is_collinear_with_ring(ang_rad: float, ext_angles: Tuple[float, ...], min_sep_deg: float = 16.0) -> bool:
    if not ext_angles:
        return False
    ang_deg = math.degrees(ang_rad)
    return any(_ang_diff_deg(ang_deg, ext) < min_sep_deg for ext in ext_angles)


def _uvec(deg: float) -> Tuple[float, float]:
    r = math.radians(deg)
    return (math.cos(r), math.sin(r))


@dataclass
class ExoPrior:
    """Analytical 3D-projection & stereo guard prior for a scaffold exocyclic bond."""

    core_id: str
    sub_id: str
    lobe_vecs: Tuple[Tuple[float, float], ...]
    opp_vecs: Tuple[Tuple[float, float], ...]
    is_axial: bool
    ring_ext_degs: Tuple[float, ...]
    base_len_bl: float = 1.0
    face_tol_cos: float = 0.22
    is_c6_rotamer: bool = False
    c6_rotamer_degs: Tuple[float, ...] = ()
    lock_angle: bool = False
    strict_x_sign: int = 0
    rot_rad: float = 0.0


@dataclass
class BridgeSpec:
    """Glycosidic bridge specification for sp3 ether bend evaluation."""

    bridge_id: str
    a_id: str
    b_id: str
    a_is_axial: bool
    b_is_axial: bool
    a_is_donor: bool = True
    a_scaffold_idx: int = -1
    b_scaffold_idx: int = -1


@dataclass
class EnergyReport:
    """Structured 5-term energy breakdown and actionable hotspots."""

    total: float
    terms: Dict[str, float]
    hotspots: List[Dict[str, Any]] = field(default_factory=list)


def build_priors_for_locked(
    lk: LockedSubgraph,
    ir: ChemIR,
    rot_rad: float,
    core_ids_all: Set[str],
) -> List[ExoPrior]:
    """Construct analytical ExoPrior entries for a placed scaffold rotated by rot_rad."""
    priors: List[ExoPrior] = []
    rot_deg = math.degrees(rot_rad)
    meta = lk.meta or {}
    conformer = str(meta.get("conformer", lk.match.params.get("conformer", "4C1")))
    view = str(meta.get("view", lk.match.params.get("view", "default")))
    conf_u = conformer.upper()
    is_1c4 = conf_u in ("1C4", "2C5", "5H4", "3H4")
    is_xflip = view == "x_flip"

    if lk.match.plugin_name == "pyranose":
        lobes_table = chair_exo_lobes(conformer, view)
        role_of = {aid: rn for rn, aid in lk.match.atom_map.items() if rn in lobes_table}
        for site in lk.exocyclic_sites:
            rn = role_of.get(site.core_atom_id)
            if rn is not None and site.is_up is not None:
                face_k = "up" if site.is_up else "down"
                opp_k = "down" if site.is_up else "up"
                lobe_degs, base_len_bl, is_ax = lobes_table[rn][face_k]
                opp_degs, _, _ = lobes_table[rn][opp_k]
                lobe_vecs = tuple(_uvec(a + rot_deg) for a in lobe_degs)
                opp_vecs = tuple(_uvec(a + rot_deg) for a in opp_degs)
                exts = ring_ext_angles(lk, site.core_atom_id, rot_rad)
                lock_c1_ax = (rn == "C1" and is_ax)
                c2_eq_left_lock = -1 if ((not is_1c4) and rn == "C2" and (not is_ax) and conf_u != "4H5") else 0
                priors.append(
                    ExoPrior(
                        core_id=site.core_atom_id,
                        sub_id=site.sub_atom_id,
                        lobe_vecs=lobe_vecs,
                        opp_vecs=opp_vecs,
                        is_axial=is_ax,
                        ring_ext_degs=exts,
                        base_len_bl=base_len_bl,
                        face_tol_cos=0.22,
                        lock_angle=lock_c1_ax,
                        strict_x_sign=c2_eq_left_lock,
                        rot_rad=rot_rad,
                    )
                )
        for c6_id, c6_sub in meta.get("c6_rotamer_atoms", []):
            rot_opt = meta.get("c6_rotamer_opt")
            if rot_opt == "left":
                raw_degs = (180.0,)
            elif rot_opt == "right":
                raw_degs = ((+30.0 if is_xflip else -30.0),) if not is_1c4 else ((-120.0 if is_xflip else +120.0),)
            else:
                if not is_1c4:
                    raw_degs = (
                        (180.0, +30.0, +60.0, +150.0, +135.0, +105.0)
                        if is_xflip
                        else (180.0, -30.0, -60.0, -150.0, -135.0, -105.0)
                    )
                else:
                    raw_degs = (
                        (180.0, -120.0, -150.0, -135.0, -105.0, -60.0)
                        if is_xflip
                        else (180.0, +120.0, +150.0, +135.0, +105.0, +60.0)
                    )
            world_degs = tuple((a + rot_deg) for a in raw_degs)
            priors.append(
                ExoPrior(
                    core_id=c6_id,
                    sub_id=c6_sub,
                    lobe_vecs=tuple(_uvec(a) for a in world_degs),
                    opp_vecs=(),
                    is_axial=False,
                    ring_ext_degs=(),
                    base_len_bl=1.0,
                    is_c6_rotamer=True,
                    c6_rotamer_degs=world_degs,
                )
            )
    else:
        # Furanose or other scaffold: preserve outward exocyclic vector within tight cone
        # (Allow anomeric/corner bridging vertices C1/C4 to fan cleanly up to 42 deg outward)
        meta_lk = lk.meta or {}
        is_left_f = meta_lk.get("view") == "left_anomer"
        corner_ids = {lk.match.atom_map.get("C1"), lk.match.atom_map.get("C4")}
        for site in lk.exocyclic_sites:
            w_dir = rot_xy(site.dir_vec, rot_rad)
            wn = math.hypot(*w_dir) or 1.0
            w_u = (w_dir[0] / wn, w_dir[1] / wn)
            if getattr(site, "lock_angle", False):
                priors.append(
                    ExoPrior(
                        core_id=site.core_atom_id,
                        sub_id=site.sub_atom_id,
                        lobe_vecs=(w_u,),
                        opp_vecs=((-w_u[0], -w_u[1]),),
                        is_axial=True,
                        ring_ext_degs=(),
                        base_len_bl=site.length_bl,
                        lock_angle=True,
                        rot_rad=rot_rad,
                    )
                )
            elif lk.match.plugin_name == "furanose" and site.core_atom_id in corner_ids and site.is_up is not None:
                loc_deg = math.degrees(math.atan2(site.dir_vec[1], site.dir_vec[0]))
                if not is_left_f:
                    if site.dir_vec[1] >= 0:
                        sec_deg = loc_deg + 42.0 if loc_deg < 55.0 else loc_deg - 42.0
                    else:
                        sec_deg = loc_deg - 42.0 if loc_deg > -55.0 else loc_deg + 42.0
                else:
                    if site.dir_vec[1] >= 0:
                        sec_deg = loc_deg - 42.0 if loc_deg > 125.0 else loc_deg + 42.0
                    else:
                        sec_deg = loc_deg + 42.0 if loc_deg < -125.0 else loc_deg - 42.0
                fan_u = _uvec(sec_deg + rot_deg)
                lobes = (w_u, fan_u)
                priors.append(
                    ExoPrior(
                        core_id=site.core_atom_id,
                        sub_id=site.sub_atom_id,
                        lobe_vecs=lobes,
                        opp_vecs=(),
                        is_axial=False,
                        ring_ext_degs=(),
                        base_len_bl=site.length_bl,
                    )
                )
            else:
                is_vert_haworth = (site.is_up is not None and abs(site.dir_vec[0]) < 0.15)
                priors.append(
                    ExoPrior(
                        core_id=site.core_atom_id,
                        sub_id=site.sub_atom_id,
                        lobe_vecs=(w_u,),
                        opp_vecs=(),
                        is_axial=is_vert_haworth,
                        ring_ext_degs=(),
                        base_len_bl=site.length_bl,
                    )
                )
    return priors


def evaluate_layout_energy(
    coords: Dict[str, Tuple[float, float]],
    ir: ChemIR,
    adj: Dict[str, List[str]],
    bond_pairs: Sequence[Tuple[str, str]],
    superatoms: Dict[str, FoldedSuperatom],
    exo_priors: Sequence[ExoPrior],
    bridges: Sequence[BridgeSpec],
    known_crossings: Set[Tuple[Tuple[str, str], Tuple[str, str]]],
    bond_len: float,
    label_size: float,
    scaffold_meta: Optional[Sequence[Dict[str, Any]]] = None,
    record_hotspots: bool = True,
    terminal_carbons: str = "skeletal",
) -> EnergyReport:
    """Evaluate unified 5-term aesthetic energy E = E_prior + E_corner + E_ether + E_clearance + E_flow."""
    e_prior = 0.0
    e_corner = 0.0
    e_ether = 0.0
    e_clearance = 0.0
    e_flow = 0.0
    hotspots: List[Dict[str, Any]] = []

    # 1. E_prior + E_corner
    for ep in exo_priors:
        if ep.core_id not in coords or ep.sub_id not in coords:
            continue
        p0, p1 = coords[ep.core_id], coords[ep.sub_id]
        vx, vy = p1[0] - p0[0], p1[1] - p0[1]
        d_pt = math.hypot(vx, vy)
        if d_pt < 1e-6:
            e_prior += 200.0
            continue
        ux, uy = vx / d_pt, vy / d_pt
        len_bl = d_pt / bond_len

        dots = [max(-1.0, min(1.0, ux * lx + uy * ly)) for lx, ly in ep.lobe_vecs]
        best_idx = max(range(len(dots)), key=lambda idx: dots[idx] - (0.002 * idx if not ep.is_c6_rotamer else 0.0))
        best_dot = dots[best_idx]
        dev_deg = math.degrees(math.acos(best_dot))

        e_i = 0.10 * best_idx
        if ep.is_axial:
            e_i += 1.8 * (dev_deg / 15.0) ** 2
            if dev_deg > 20.0:
                e_i += 60.0
        elif ep.is_c6_rotamer:
            e_i += 0.35 * (dev_deg / 18.0) ** 2
            if dev_deg > 35.0:
                e_i += 50.0
        else:
            e_i += 0.40 * (dev_deg / 20.0) ** 2
            if dev_deg > 34.0:
                e_i += 60.0

        if ep.opp_vecs:
            max_opp = max(ux * ox + uy * oy for ox, oy in ep.opp_vecs)
            if best_dot <= max_opp + ep.face_tol_cos:
                e_i += 120.0
                if record_hotspots:
                    hotspots.append({
                        "kind": "stereo_guard",
                        "atoms": [ep.core_id, ep.sub_id],
                        "energy": round(e_i, 2),
                        "detail": "Substituent rotated close to opposite stereochemical face",
                        "suggested_knobs": ["view='x_flip'", "allow_rotate"],
                    })

        e_i += 0.8 * (len_bl - ep.base_len_bl) ** 2
        e_prior += e_i

        if ep.ring_ext_degs:
            ang_deg = math.degrees(math.atan2(uy, ux))
            min_ext = min(_ang_diff_deg(ang_deg, ex) for ex in ep.ring_ext_degs)
            if min_ext < 22.0:
                ec = 2.5 * ((22.0 - min_ext) / 8.0) ** 2
                if min_ext < 14.5:
                    ec += 100.0
                e_corner += ec
                if record_hotspots and ec > 6.0:
                    hotspots.append({
                        "kind": "ring_collinearity",
                        "atoms": [ep.core_id, ep.sub_id],
                        "energy": round(ec, 2),
                        "detail": f"Exocyclic bond within {min_ext:.1f} deg of ring edge extension",
                        "suggested_knobs": ["view='x_flip'", "conformer"],
                    })

    # 2. E_ether
    for br in bridges:
        if br.bridge_id not in coords or br.a_id not in coords or br.b_id not in coords:
            continue
        pb = coords[br.bridge_id]
        pa = coords[br.a_id]
        pc = coords[br.b_id]
        va = (pa[0] - pb[0], pa[1] - pb[1])
        vb = (pc[0] - pb[0], pc[1] - pb[1])
        la = math.hypot(*va) / bond_len
        lb = math.hypot(*vb) / bond_len
        if la < 1e-4 or lb < 1e-4:
            e_ether += 200.0
            continue
        cos_v = max(-1.0, min(1.0, (va[0] * vb[0] + va[1] * vb[1]) / (la * bond_len * lb * bond_len)))
        v_deg = math.degrees(math.acos(cos_v))
        both_ax = br.a_is_axial and br.b_is_axial

        ee = 0.0
        if v_deg < 58.0:
            ee += 100.0
        if both_ax:
            if v_deg > 145.0:
                ee += 2.5 * ((v_deg - 145.0) / 8.0) ** 2
            if v_deg > 152.0:
                ee += 100.0
        else:
            if v_deg > 158.0:
                ee += 1.5 * ((v_deg - 158.0) / 8.0) ** 2
            if v_deg > 166.0:
                ee += 100.0
        ee += 1.0 * ((la - 1.0) ** 2 + (lb - 1.0) ** 2) + 0.9 * (la - lb) ** 2
        if min(la, lb) < 0.70 or max(la, lb) > 1.50:
            ee += 100.0
        e_ether += ee
        if record_hotspots and ee > 6.0:
            hotspots.append({
                "kind": "ether_geometry",
                "atoms": [br.a_id, br.bridge_id, br.b_id],
                "energy": round(ee, 2),
                "detail": f"Glycosidic bridge angle={v_deg:.1f} deg, arms=({la:.2f}, {lb:.2f}) BL",
                "suggested_knobs": ["view='x_flip'", "c6_rotamer='right'", "balls"],
            })

    # 3. E_clearance (non-bonded atoms + label bboxes + label-graph halo + unmarked crossings)
    nids = sorted(coords.keys())
    for i in range(len(nids)):
        a = nids[i]
        pa = coords[a]
        nbr_a = set(adj.get(a, ()))
        for j in range(i + 1, len(nids)):
            b = nids[j]
            if b in nbr_a:
                continue
            d_bl = dist_pt(pa, coords[b]) / bond_len
            if d_bl < 0.70:
                ec_a = 3.5 * ((0.70 - d_bl) / 0.18) ** 2
                if d_bl < 0.61:
                    ec_a += 22.0
                if d_bl < 0.54:
                    ec_a += 120.0
                e_clearance += ec_a
                if record_hotspots and ec_a > 6.0:
                    hotspots.append({
                        "kind": "atom_crowding",
                        "atoms": [a, b],
                        "energy": round(ec_a, 2),
                        "detail": f"Non-bonded atoms within {d_bl:.2f} BL",
                        "suggested_knobs": ["view='x_flip'", "balls"],
                    })

    active_bonds = [(u, v) for u, v in bond_pairs if u in coords and v in coords]
    rects_full = collect_label_rects(
        coords, ir, adj, superatoms, label_size=label_size, bond_pairs=active_bonds, terminal_carbons=terminal_carbons
    )
    for i in range(len(rects_full)):
        id1, t1, r1 = rects_full[i]
        for j in range(i + 1, len(rects_full)):
            id2, t2, r2 = rects_full[j]
            clr_pt = rects_clearance(r1, r2)
            if clr_pt < 3.5:
                el_c = 2.5 * ((3.5 - clr_pt) / 2.0) ** 2
                if clr_pt < 1.5:
                    el_c += 50.0
                if clr_pt < 0.0:
                    el_c += 200.0
                e_clearance += el_c
                if record_hotspots and el_c > 6.0:
                    hotspots.append({
                        "kind": "label_crowding",
                        "atoms": [id1, id2],
                        "labels": [t1, t2],
                        "energy": round(el_c, 2),
                        "detail": f"Label clearance {clr_pt:.1f} pt between '{t1}' and '{t2}'",
                        "suggested_knobs": ["view='x_flip'", "c6_rotamer", "abbreviate.expand"],
                    })

    for oid, otxt, obx in rects_full:
        if len(otxt) >= 2 or oid.startswith("__h_"):
            pad_lbl = 2.5 if oid in superatoms else 1.0
            if label_hits_graph(obx, oid, coords, active_bonds, pad=pad_lbl):
                e_clearance += 140.0
                if record_hotspots:
                    hotspots.append({
                        "kind": "label_graph_overlap",
                        "atoms": [oid],
                        "labels": [otxt],
                        "energy": 140.0,
                        "detail": f"Multi-character label '{otxt}' encroaches on neighboring bond/atom",
                        "suggested_knobs": ["view='x_flip'", "c6_rotamer"],
                    })

    for i in range(len(active_bonds)):
        u1, v1 = active_bonds[i]
        p1, p2 = coords[u1], coords[v1]
        for j in range(i + 1, len(active_bonds)):
            u2, v2 = active_bonds[j]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            if seg_intersect(p1, p2, coords[u2], coords[v2]):
                ck = tuple(sorted((tuple(sorted((u1, v1))), tuple(sorted((u2, v2))))))
                if ck not in known_crossings:
                    e_clearance += 500.0
                    if record_hotspots:
                        hotspots.append({
                            "kind": "unmarked_crossing",
                            "bonds": [[u1, v1], [u2, v2]],
                            "energy": 500.0,
                            "detail": "Unintended bond crossing between scaffolds/substituents",
                            "suggested_knobs": ["view='x_flip'", "allow_rotate", "balls"],
                        })

    # 4. E_flow
    if scaffold_meta:
        meta_by_idx = {m["idx"]: m for m in scaffold_meta if "idx" in m}
        for sm in scaffold_meta:
            if abs(float(sm.get("rot_deg", 0.0))) > 1.0:
                e_flow += 25.0
            if sm.get("view") == "x_flip":
                e_flow += 0.6
        for br in bridges:
            sa = meta_by_idx.get(br.a_scaffold_idx)
            sb = meta_by_idx.get(br.b_scaffold_idx)
            if sa and sb:
                don_m, acc_m = (sa, sb) if br.a_is_donor else (sb, sa)
                dx_da = don_m["cx"] - acc_m["cx"]
                dy_da = abs(don_m["cy"] - acc_m["cy"])
                if don_m.get("view") == "left_anomer":
                    if dx_da < 1.0 * bond_len and dy_da < 1.8 * bond_len:
                        e_flow += 1.5
                else:
                    if dx_da > -1.0 * bond_len and dy_da < 1.8 * bond_len:
                        e_flow += 1.5
                # Gently discourage vertical stacking of two bulky sugar rings when a clean horizontal layout exists
                if abs(dx_da) < 1.8 * bond_len and dy_da > 1.8 * bond_len:
                    e_flow += 1.2

    total = e_prior + e_corner + e_ether + e_clearance + e_flow
    return EnergyReport(
        total=round(total, 4),
        terms={
            "prior": round(e_prior, 3),
            "corner": round(e_corner, 3),
            "ether": round(e_ether, 3),
            "clearance": round(e_clearance, 3),
            "flow": round(e_flow, 3),
        },
        hotspots=hotspots,
    )


def relax_peripheral_energy(
    coords: Dict[str, Tuple[float, float]],
    ir: ChemIR,
    adj: Dict[str, List[str]],
    bond_pairs: Sequence[Tuple[str, str]],
    superatoms: Dict[str, FoldedSuperatom],
    exo_priors: Sequence[ExoPrior],
    bridges: Sequence[BridgeSpec],
    known_crossings: Set[Tuple[Tuple[str, str], Tuple[str, str]]],
    frozen_ids: Set[str],
    bond_len: float,
    label_size: float,
    scaffold_meta: Optional[Sequence[Dict[str, Any]]] = None,
    terminal_carbons: str = "skeletal",
) -> EnergyReport:
    """Minimize unified 5-term energy over discrete lobes/C6 rotamers and fine peripheral angles."""
    prior_map: Dict[Tuple[str, str], ExoPrior] = {(ep.core_id, ep.sub_id): ep for ep in exo_priors}

    # Movable leaves: degree-1 placed atoms not in frozen_ids (ring cores, bridges, glycerol tails, stitched rings)
    sp_atoms: Set[str] = {
        aid_sp
        for b in ir.bonds
        if float(b.order or 1.0) >= 2.5
        for aid_sp in (b.a, b.b)
    }
    leaves: List[Tuple[str, str, Optional[ExoPrior]]] = []
    for aid in sorted(coords.keys()):
        if aid in frozen_ids:
            continue
        nbs = [n for n in adj.get(aid, ()) if n in coords]
        if len(nbs) != 1:
            continue
        par = nbs[0]
        if par in sp_atoms:
            continue
        ep = prior_map.get((par, aid))
        leaves.append((aid, par, ep))

    def _cur_report(record_hotspots: bool = False) -> EnergyReport:
        return evaluate_layout_energy(
            coords=coords,
            ir=ir,
            adj=adj,
            bond_pairs=bond_pairs,
            superatoms=superatoms,
            exo_priors=exo_priors,
            bridges=bridges,
            known_crossings=known_crossings,
            bond_len=bond_len,
            label_size=label_size,
            scaffold_meta=scaffold_meta,
            record_hotspots=record_hotspots,
            terminal_carbons=terminal_carbons,
        )

    def _cur_energy() -> float:
        return _cur_report(record_hotspots=False).total

    init_rep = _cur_report(record_hotspots=True)
    best_e = init_rep.total

    def _violates_x_sign(ep_chk: Optional[ExoPrior], ang_deg_w: float) -> bool:
        if ep_chk is None or ep_chk.strict_x_sign == 0:
            return False
        loc_rad = math.radians(ang_deg_w) - ep_chk.rot_rad
        return (math.cos(loc_rad) * ep_chk.strict_x_sign) < 0.17

    # Pass 1: Strictly discrete lobe & C6 rotamer global search (zero arbitrary angle skewing)
    for aid, par, ep in leaves:
        if ep is None or ep.lock_angle:
            continue
        cands_deg: List[float] = []
        if ep.is_c6_rotamer and ep.c6_rotamer_degs:
            cands_deg = list(ep.c6_rotamer_degs)
        elif len(ep.lobe_vecs) > 1:
            cands_deg = [math.degrees(math.atan2(v[1], v[0])) for v in ep.lobe_vecs]
        if len(cands_deg) <= 1:
            continue

        orig_xy = coords[aid]
        px, py = coords[par]
        cur_len = dist_pt((px, py), orig_xy) or bond_len
        best_xy = orig_xy
        p1_lens = (cur_len, 0.92 * bond_len, 0.86 * bond_len) if best_e >= 40.0 else (cur_len,)
        p1_deltas = (0.0,) if best_e < 80.0 else (0.0, -10.0, +10.0)
        for cd in cands_deg:
            for p1_d in p1_deltas:
                ang_try = cd + p1_d
                if _violates_x_sign(ep, ang_try):
                    continue
                if ep.ring_ext_degs and is_collinear_with_ring(math.radians(ang_try), ep.ring_ext_degs, min_sep_deg=15.5):
                    continue
                ux, uy = _uvec(ang_try)
                for p1_l in p1_lens:
                    coords[aid] = (px + ux * p1_l, py + uy * p1_l)
                    ce = _cur_energy()
                    if ce < best_e - 1e-4:
                        best_e = ce
                        best_xy = coords[aid]
        coords[aid] = best_xy

    # Fast exit when clean: never distort textbook scaffold bond angles when zero hotspots exist!
    post_p1_rep = _cur_report(record_hotspots=True)
    best_e = post_p1_rep.total
    if not post_p1_rep.hotspots:
        return post_p1_rep

    def _collect_hotspot_atoms(rep_h: EnergyReport) -> Set[str]:
        hs_atoms: Set[str] = set()
        for h in rep_h.hotspots:
            for a in h.get("atoms", ()) or ():
                hs_atoms.add(str(a))
            for bp in h.get("bonds", ()) or ():
                for a in bp:
                    hs_atoms.add(str(a))
        # Expand 1 hop so a leaf sharing a ring carbon with a clashing neighbor can cooperate
        expanded = set(hs_atoms)
        for a in hs_atoms:
            for nb in adj.get(a, ()):
                expanded.add(nb)
        return expanded

    # Pass 2: Hotspot-targeted relief ONLY on leaves involved in real clashes.
    # All axial scaffold bonds (C1/C2/C3/C4) remain strictly vertical (+-90.0 deg); only vertical elongation is allowed.
    hot_atoms = _collect_hotspot_atoms(post_p1_rep)
    for _ in range(2):
        improved = False
        for aid, par, ep in leaves:
            if aid not in hot_atoms and par not in hot_atoms:
                continue
            px, py = coords[par]
            orig_xy = coords[aid]
            dx, dy = orig_xy[0] - px, orig_xy[1] - py
            cur_len = math.hypot(dx, dy) or bond_len
            base_deg = math.degrees(math.atan2(dy, dx))
            if ep is not None and (ep.lock_angle or ep.is_axial):
                # Strictly preserve vertical axial shaft angle (dx=0); only allow strictly vertical elongation if needed
                deltas = (0.0,)
                len_choices = (ep.base_len_bl * bond_len, 1.08 * bond_len, 1.15 * bond_len, 1.22 * bond_len)
            else:
                deltas = (
                    (0.0, -6.0, +6.0, -12.0, +12.0, -18.0, +18.0, -26.0, +26.0)
                    if best_e >= 40.0
                    else (0.0, -6.0, +6.0, -12.0, +12.0)
                )
                len_choices = (cur_len, bond_len, 1.08 * bond_len, 0.92 * bond_len) if (ep is None or abs(cur_len - bond_len) < 0.16 * bond_len) else (cur_len,)

            best_xy = orig_xy
            for dd in deltas:
                ca_deg = base_deg + dd
                if _violates_x_sign(ep, ca_deg):
                    continue
                ux, uy = _uvec(ca_deg)
                if ep is not None and ep.ring_ext_degs:
                    if is_collinear_with_ring(math.radians(ca_deg), ep.ring_ext_degs, min_sep_deg=15.5):
                        continue
                for lm in len_choices:
                    coords[aid] = (px + ux * lm, py + uy * lm)
                    ce = _cur_energy()
                    if ce < best_e - 1e-4:
                        best_e = ce
                        best_xy = coords[aid]
                        improved = True
            coords[aid] = best_xy
        if not improved:
            break
        mid_rep = _cur_report(record_hotspots=True)
        best_e = mid_rep.total
        if not mid_rep.hotspots:
            return mid_rep
        hot_atoms = _collect_hotspot_atoms(mid_rep)

    # Pass 3 (only if a hard label/clearance clash >= 80 remains): coupled 2-leaf relief on clashing adjacent pyranose ring sites
    if best_e >= 80.0 and len(leaves) >= 2:
        adj_sets = {k: set(v) for k, v in adj.items()}
        for i_l in range(len(leaves)):
            if best_e < 40.0:
                break
            aid1, par1, ep1 = leaves[i_l]
            if ep1 is None or ep1.lock_angle or not ep1.ring_ext_degs:
                continue
            if aid1 not in hot_atoms and par1 not in hot_atoms:
                continue
            for j_l in range(i_l + 1, len(leaves)):
                if best_e < 40.0:
                    break
                aid2, par2, ep2 = leaves[j_l]
                if ep2 is None or ep2.lock_angle or not ep2.ring_ext_degs:
                    continue
                if par2 not in adj_sets.get(par1, ()):
                    continue
                p1x, p1y = coords[par1]
                p2x, p2y = coords[par2]
                orig1, orig2 = coords[aid1], coords[aid2]
                orig_pair_e = best_e
                cand_best_e = best_e
                b1 = math.degrees(math.atan2(ep1.lobe_vecs[0][1], ep1.lobe_vecs[0][0])) if ep1.lobe_vecs else math.degrees(math.atan2(orig1[1] - p1y, orig1[0] - p1x))
                b2 = math.degrees(math.atan2(ep2.lobe_vecs[0][1], ep2.lobe_vecs[0][0])) if ep2.lobe_vecs else math.degrees(math.atan2(orig2[1] - p2y, orig2[0] - p2x))
                # Keep axial bonds strictly vertical even in coupled relief; only elongate vertically!
                d1s = (0.0,) if ep1.is_axial else (0.0, -8.0, -14.0, -17.5, +8.0, +14.0)
                d2s = (0.0,) if ep2.is_axial else (0.0, -8.0, -14.0, -17.5, +8.0, +14.0)
                l1_opts = (ep1.base_len_bl * bond_len, 1.14 * bond_len, 1.24 * bond_len) if ep1.is_axial else (bond_len, 1.12 * bond_len, 0.92 * bond_len)
                l2_opts = (ep2.base_len_bl * bond_len, 1.14 * bond_len, 1.24 * bond_len) if ep2.is_axial else (bond_len, 1.12 * bond_len, 0.92 * bond_len)
                best_pair = (orig1, orig2)
                for dd1 in d1s:
                    a1 = b1 + dd1
                    if _violates_x_sign(ep1, a1):
                        continue
                    if is_collinear_with_ring(math.radians(a1), ep1.ring_ext_degs, min_sep_deg=15.5):
                        continue
                    u1x, u1y = _uvec(a1)
                    for dd2 in d2s:
                        a2 = b2 + dd2
                        if _violates_x_sign(ep2, a2):
                            continue
                        if is_collinear_with_ring(math.radians(a2), ep2.ring_ext_degs, min_sep_deg=15.5):
                            continue
                        u2x, u2y = _uvec(a2)
                        for lm1 in l1_opts:
                            coords[aid1] = (p1x + u1x * lm1, p1y + u1y * lm1)
                            for lm2 in l2_opts:
                                coords[aid2] = (p2x + u2x * lm2, p2y + u2y * lm2)
                                ce = _cur_energy()
                                if ce < cand_best_e - 1e-4:
                                    cand_best_e = ce
                                    best_pair = (coords[aid1], coords[aid2])
                if cand_best_e < orig_pair_e - 20.0:
                    best_e = cand_best_e
                    coords[aid1], coords[aid2] = best_pair
                else:
                    coords[aid1], coords[aid2] = orig1, orig2

    return _cur_report(record_hotspots=True)
