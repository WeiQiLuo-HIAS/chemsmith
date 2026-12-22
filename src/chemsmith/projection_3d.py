"""ChemSmith Universal 3D Cage / Bridged-Ring Projection & Auto-CrossingBonds Engine.

Pure chemistry-first 3D-to-2D projection engine for ANY bridged, caged, polycyclic, spiro,
or 3D stereochemical molecule (adamantane, norbornene, bicyclo[1.1.1]pentane, cubane,
quinuclidine, DABCO, Selectfluor, camphor, bullvalene, twisted biaryls, etc.):

1. Generates a real MMFF/UFF-optimized 3D conformer via local RDKit ETKDGv3 (preserving
   exact tetrahedral/bridgehead geometry and stereochemistry).
2. Aligns the 3D scaffold onto canonical principal inertia axes (PCA).
3. Either uses caller-specified camera angles (azimuth_deg, elevation_deg, roll_deg,
   perspective) or runs a fast clarity-score optimizer over canonical oblique viewpoints
   that maximizes projected bond clarity, avoids eclipsed atoms/shortened bonds, keeps
   crossings near ~60-90 deg, and keeps crossing points cleanly away from atom labels.
4. Normalizes projected median bond length to the active document `bond_length` (BL).
5. Computes exact 3D depth Z-ordering at every 2D bond intersection and automatically
   injects mutual CDXML-native `CrossingBonds` knockout pairs (front over rear).
6. For crowded 4-coordinate charged centers (e.g. bridgehead `[N+]`, `[P+]`, `[B-]`),
   automatically places standalone crisp formal charge glyphs in the widest open angular
   sector around the heteroatom so charges never collide with incident 3D cage bonds.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .workbench.rich import RichSpan

__all__ = [
    "project_smiles_to_3d_mol_data",
    "parse_view_3d_spec",
    "VIEW_3D_PRESETS",
]

VIEW_3D_PRESETS: Dict[str, Dict[str, float]] = {
    "oblique": {"azimuth_deg": 24.0, "elevation_deg": 22.0, "roll_deg": 0.0, "perspective": 0.08},
    "isometric": {"azimuth_deg": 35.0, "elevation_deg": 30.0, "roll_deg": 0.0, "perspective": 0.06},
    "front": {"azimuth_deg": 12.0, "elevation_deg": 14.0, "roll_deg": 0.0, "perspective": 0.08},
    "side": {"azimuth_deg": 62.0, "elevation_deg": 18.0, "roll_deg": 0.0, "perspective": 0.08},
    "top_oblique": {"azimuth_deg": 22.0, "elevation_deg": 48.0, "roll_deg": 0.0, "perspective": 0.06},
}


def parse_view_3d_spec(
    view_3d: Any,
    *,
    azimuth_deg: Optional[float] = None,
    elevation_deg: Optional[float] = None,
    roll_deg: Optional[float] = None,
    perspective: Optional[float] = None,
) -> Optional[Dict[str, Any]]:
    """Normalize user/Agent `view_3d` option into a canonical projection config or None."""
    has_explicit_angles = any(v is not None for v in (azimuth_deg, elevation_deg, roll_deg, perspective))
    if not view_3d and not has_explicit_angles:
        return None

    cfg: Dict[str, Any] = {
        "auto_optimize": False,
        "azimuth_deg": 24.0,
        "elevation_deg": 22.0,
        "roll_deg": 0.0,
        "perspective": 0.08,
    }
    if view_3d is True or str(view_3d or "").strip().lower() in ("auto", "best", "1", "true", "yes"):
        cfg["auto_optimize"] = not (azimuth_deg is not None or elevation_deg is not None)
    elif isinstance(view_3d, str):
        key = view_3d.strip().lower().replace("-", "_").replace(" ", "_")
        if key in VIEW_3D_PRESETS:
            cfg.update(VIEW_3D_PRESETS[key])
            cfg["auto_optimize"] = False
        else:
            cfg["auto_optimize"] = True
    elif isinstance(view_3d, dict):
        preset_k = str(view_3d.get("preset") or "").strip().lower()
        if preset_k in VIEW_3D_PRESETS:
            cfg.update(VIEW_3D_PRESETS[preset_k])
        for k_src, k_dst in (
            ("azimuth_deg", "azimuth_deg"),
            ("azimuth", "azimuth_deg"),
            ("az", "azimuth_deg"),
            ("elevation_deg", "elevation_deg"),
            ("elevation", "elevation_deg"),
            ("el", "elevation_deg"),
            ("roll_deg", "roll_deg"),
            ("roll", "roll_deg"),
            ("perspective", "perspective"),
        ):
            if view_3d.get(k_src) is not None:
                cfg[k_dst] = float(view_3d[k_src])
        if "auto_optimize" in view_3d:
            cfg["auto_optimize"] = bool(view_3d["auto_optimize"])
        elif not any(k in view_3d for k in ("azimuth_deg", "azimuth", "az", "elevation_deg", "elevation", "el", "preset")):
            cfg["auto_optimize"] = True

    if azimuth_deg is not None:
        cfg["azimuth_deg"] = float(azimuth_deg)
        cfg["auto_optimize"] = False
    if elevation_deg is not None:
        cfg["elevation_deg"] = float(elevation_deg)
        cfg["auto_optimize"] = False
    if roll_deg is not None:
        cfg["roll_deg"] = float(roll_deg)
    if perspective is not None:
        cfg["perspective"] = max(0.0, min(0.30, float(perspective)))
    return cfg


def _seg_intersect_params(
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    p3: Tuple[float, float],
    p4: Tuple[float, float],
    margin: float = 0.06,
) -> Optional[Tuple[float, float]]:
    x1, y1 = p1
    x2, y2 = p2
    x3, y3 = p3
    x4, y4 = p4
    den = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
    if abs(den) < 1e-9:
        return None
    t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / den
    u = -((x1 - x2) * (y1 - y3) - (y1 - y2) * (x1 - x3)) / den
    hi = 1.0 - margin
    if margin < t < hi and margin < u < hi:
        return (t, u)
    return None


def _mat_mul_3x3(a: Sequence[Sequence[float]], b: Sequence[Sequence[float]]) -> List[List[float]]:
    return [
        [sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]


def _euler_rot_matrix(az_deg: float, el_deg: float, roll_deg: float) -> List[List[float]]:
    """Right-handed camera rotation: yaw around Y (azimuth), pitch around X (elevation), roll around Z."""
    az = math.radians(az_deg)
    el = math.radians(el_deg)
    rl = math.radians(roll_deg)
    ca, sa = math.cos(az), math.sin(az)
    ce, se = math.cos(el), math.sin(el)
    cr, sr = math.cos(rl), math.sin(rl)
    ry = [[ca, 0.0, sa], [0.0, 1.0, 0.0], [-sa, 0.0, ca]]
    rx = [[1.0, 0.0, 0.0], [0.0, ce, -se], [0.0, se, ce]]
    rz = [[cr, -sr, 0.0], [sr, cr, 0.0], [0.0, 0.0, 1.0]]
    return _mat_mul_3x3(rz, _mat_mul_3x3(rx, ry))


def _canonical_pca_frame(pts3: List[Tuple[float, float, float]], ring_indices: Sequence[int]) -> List[Tuple[float, float, float]]:
    """Center 3D coordinates and align principal axes (largest variance -> Y upright, second -> X, third -> Z)."""
    import numpy as np

    arr = np.asarray(pts3, dtype=float)
    core = arr[list(ring_indices)] if len(ring_indices) >= 4 else arr
    center = core.mean(axis=0)
    arr_c = arr - center
    core_c = core - center
    cov = np.cov(core_c.T) if len(core_c) >= 3 else np.eye(3)
    eigvals, eigvecs = np.linalg.eigh(cov)
    # Sort descending by variance
    order = np.argsort(eigvals)[::-1]
    v0 = eigvecs[:, order[0]]  # primary axis -> upright Y
    v1 = eigvecs[:, order[1]]  # secondary axis -> X
    v2 = np.cross(v1, v0)
    n2 = float(np.linalg.norm(v2))
    if n2 < 1e-8:
        v2 = eigvecs[:, order[2]]
    else:
        v2 = v2 / n2
    # Re-orthogonalize v1 = cross(v0, v2) for strict right-handed frame (X=v1, Y=v0, Z=v2)
    v1 = np.cross(v0, v2)
    v1 = v1 / max(float(np.linalg.norm(v1)), 1e-8)
    v0 = v0 / max(float(np.linalg.norm(v0)), 1e-8)
    basis = np.vstack([v1, v0, v2])  # rows are new X, Y, Z
    # Deterministic sign convention so orientation never flips randomly across runs
    rot = arr_c @ basis.T
    if float(np.sum(rot[:, 0] ** 3)) < 0:
        rot[:, 0] *= -1.0
        rot[:, 2] *= -1.0
    return [(float(p[0]), float(p[1]), float(p[2])) for p in rot]


def _project_points(
    pts3: Sequence[Tuple[float, float, float]],
    az_deg: float,
    el_deg: float,
    roll_deg: float,
    perspective: float,
) -> Tuple[List[Tuple[float, float]], List[float]]:
    R = _euler_rot_matrix(az_deg, el_deg, roll_deg)
    cam: List[Tuple[float, float, float]] = []
    max_r = 1e-6
    for x, y, z in pts3:
        cx = R[0][0] * x + R[0][1] * y + R[0][2] * z
        cy = R[1][0] * x + R[1][1] * y + R[1][2] * z
        cz = R[2][0] * x + R[2][1] * y + R[2][2] * z
        cam.append((cx, cy, cz))
        r = math.hypot(cx, cy, cz)
        if r > max_r:
            max_r = r

    pts2: List[Tuple[float, float]] = []
    zs: List[float] = []
    persp = max(0.0, min(0.30, float(perspective)))
    for cx, cy, cz in cam:
        # Screen Y is down, so negate camera Y; positive cz is closer to viewer -> slightly larger
        denom = max(0.45, 1.0 - persp * (cz / max_r))
        sc = 1.0 / denom
        pts2.append((cx * sc, -cy * sc))
        zs.append(cz)
    return pts2, zs


def _score_projection(
    pts2: Sequence[Tuple[float, float]],
    zs: Sequence[float],
    bonds_idx: Sequence[Tuple[int, int]],
    labeled_mask: Sequence[bool],
) -> float:
    """Clarity score for a 3D->2D chemical projection (higher is cleaner & more ChemDraw-like)."""
    n = len(pts2)
    if n < 2 or not bonds_idx:
        return 0.0
    blens = [math.hypot(pts2[v][0] - pts2[u][0], pts2[v][1] - pts2[u][1]) for u, v in bonds_idx]
    sorted_bl = sorted(blens)
    med_bl = max(1e-4, sorted_bl[len(sorted_bl) // 2])
    norm2 = [(x / med_bl, y / med_bl) for x, y in pts2]

    # 1. Strongly penalize eclipsed / nearly overlapping atoms
    min_atom_d = 99.0
    eclipsed_pen = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            d = math.hypot(norm2[i][0] - norm2[j][0], norm2[i][1] - norm2[j][1])
            if d < min_atom_d:
                min_atom_d = d
            if d < 0.42:
                eclipsed_pen += (0.42 - d) * 45.0

    # 2. Penalize severely foreshortened bonds (bonds pointing straight at camera)
    short_pen = 0.0
    for bl_v in blens:
        ratio = bl_v / med_bl
        if ratio < 0.48:
            short_pen += (0.48 - ratio) * 30.0
        elif ratio > 1.75:
            short_pen += (ratio - 1.75) * 6.0

    # 2b. Reward well-spread angular fans at every vertex (prevents two bridges from collapsing together on one side)
    adj_norm: Dict[int, List[Tuple[float, float]]] = {i: [] for i in range(n)}
    for u, v in bonds_idx:
        adj_norm[u].append(norm2[v])
        adj_norm[v].append(norm2[u])
    pinch_pen = 0.0
    for i, nbrs in adj_norm.items():
        if len(nbrs) >= 2:
            angs_i = sorted(math.atan2(p[1] - norm2[i][1], p[0] - norm2[i][0]) for p in nbrs)
            for k in range(len(angs_i)):
                gap_a = angs_i[(k + 1) % len(angs_i)] - angs_i[k]
                if k + 1 == len(angs_i):
                    gap_a += 2.0 * math.pi
                if gap_a < 0.42:  # < 24 deg between two incident bonds looks pinched
                    pinch_pen += (0.42 - gap_a) * 32.0

    # 3. Inspect crossings: moderate clean crossings are expected for 3D cages,
    #    but shallow grazing crossings or crossings too close to labeled atoms are penalized
    cross_pen = 0.0
    n_cross = 0
    m = len(bonds_idx)
    for i in range(m):
        u1, v1 = bonds_idx[i]
        p1, p2 = norm2[u1], norm2[v1]
        for j in range(i + 1, m):
            u2, v2 = bonds_idx[j]
            if u1 in (u2, v2) or v1 in (u2, v2):
                continue
            hit = _seg_intersect_params(p1, p2, norm2[u2], norm2[v2], margin=0.02)
            if hit is not None:
                n_cross += 1
                t, u = hit
                dx1, dy1 = p2[0] - p1[0], p2[1] - p1[1]
                dx2, dy2 = norm2[v2][0] - norm2[u2][0], norm2[v2][1] - norm2[u2][1]
                l1, l2 = math.hypot(dx1, dy1), math.hypot(dx2, dy2)
                sin_ang = abs(dx1 * dy2 - dy1 * dx2) / max(1e-6, l1 * l2)
                if sin_ang < 0.45:
                    cross_pen += (0.45 - sin_ang) * 22.0
                # Keep crossing points away from endpoints, especially labeled heteroatoms
                end_clearance = min(t * l1, (1.0 - t) * l1, u * l2, (1.0 - u) * l2)
                req_clr = 0.36 if (labeled_mask[u1] or labeled_mask[v1] or labeled_mask[u2] or labeled_mask[v2]) else 0.24
                if end_clearance < req_clr:
                    cross_pen += (req_clr - end_clearance) * 38.0
                # Ensure crossing bonds have genuine 3D depth separation
                z_a = zs[u1] + t * (zs[v1] - zs[u1])
                z_b = zs[u2] + u * (zs[v2] - zs[u2])
                if abs(z_a - z_b) < 0.15:
                    cross_pen += 5.0

    # 4. Mild preference for clean few crossings (1-4 for cages) and non-degenerate bounding box
    xs = [p[0] for p in norm2]
    ys = [p[1] for p in norm2]
    w = max(xs) - min(xs)
    h = max(ys) - min(ys)
    spread_bonus = min(3.2, min_atom_d * 2.8) + 0.30 * min(w, h)
    # Slightly penalize excessive crossing clutter
    clutter_pen = max(0, n_cross - 3) * 1.4

    return spread_bonus - eclipsed_pen - short_pen - pinch_pen - cross_pen - clutter_pen


def _find_widest_open_angle(center: Tuple[float, float], nbr_pts: Sequence[Tuple[float, float]]) -> float:
    """Return screen-coordinate angle (radians) bisecting the widest open sector around `center`."""
    if not nbr_pts:
        return -math.pi * 0.25
    angs = sorted(math.atan2(p[1] - center[1], p[0] - center[0]) for p in nbr_pts)
    if len(angs) == 1:
        return angs[0] + math.pi
    best_gap = -1.0
    best_mid = -math.pi * 0.25
    for i in range(len(angs)):
        a0 = angs[i]
        a1 = angs[(i + 1) % len(angs)] + (2.0 * math.pi if i + 1 == len(angs) else 0.0)
        gap = a1 - a0
        if gap > best_gap:
            best_gap = gap
            best_mid = a0 + 0.5 * gap
    return best_mid


def project_smiles_to_3d_mol_data(
    smiles: str,
    *,
    bond_length: float = 25.2,
    label_size: float = 14.0,
    color: str = "#000000",
    view_3d: Any = True,
    azimuth_deg: Optional[float] = None,
    elevation_deg: Optional[float] = None,
    roll_deg: Optional[float] = None,
    perspective: Optional[float] = None,
    random_seed: int = 42,
) -> Dict[str, Any]:
    """Generate 3D-projected Mol nodes, bonds (with CrossingBonds & Z-order), and decorations for any SMILES."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    cfg = parse_view_3d_spec(
        view_3d,
        azimuth_deg=azimuth_deg,
        elevation_deg=elevation_deg,
        roll_deg=roll_deg,
        perspective=perspective,
    ) or {"auto_optimize": True, "azimuth_deg": 24.0, "elevation_deg": 22.0, "roll_deg": 0.0, "perspective": 0.08}

    mol_raw = Chem.MolFromSmiles(str(smiles).strip())
    if mol_raw is None:
        raise ValueError(f"Invalid SMILES for 3D projection: {smiles!r}")

    # Build 3D conformer on H-complete graph for true tetrahedral/bridgehead geometry
    mol_h = Chem.AddHs(mol_raw)
    params = AllChem.ETKDGv3()
    params.randomSeed = int(random_seed)
    params.useRandomCoords = False
    status = AllChem.EmbedMolecule(mol_h, params)
    if status != 0:
        params.useRandomCoords = True
        status = AllChem.EmbedMolecule(mol_h, params)
    if status != 0:
        raise ValueError(f"RDKit could not generate a 3D conformer for {smiles!r}")

    try:
        if AllChem.MMFFHasAllMoleculeParams(mol_h):
            AllChem.MMFFOptimizeMolecule(mol_h, maxIters=300)
        else:
            AllChem.UFFOptimizeMolecule(mol_h, maxIters=300)
    except Exception:
        try:
            AllChem.UFFOptimizeMolecule(mol_h, maxIters=200)
        except Exception:
            pass

    mol_3d = Chem.RemoveHs(mol_h)
    conf = mol_3d.GetConformer()
    n_atoms = mol_3d.GetNumAtoms()
    raw_pts3 = [(float(conf.GetAtomPosition(i).x), float(conf.GetAtomPosition(i).y), float(conf.GetAtomPosition(i).z)) for i in range(n_atoms)]

    ring_indices = [i for i in range(n_atoms) if mol_3d.GetAtomWithIdx(i).IsInRing()]
    pts3 = _canonical_pca_frame(raw_pts3, ring_indices)

    bonds_idx: List[Tuple[int, int]] = []
    bond_objs = list(mol_3d.GetBonds())
    for b in bond_objs:
        bonds_idx.append((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))

    labeled_mask = [
        (mol_3d.GetAtomWithIdx(i).GetAtomicNum() != 6 or mol_3d.GetAtomWithIdx(i).GetFormalCharge() != 0)
        for i in range(n_atoms)
    ]

    persp = float(cfg["perspective"])
    chosen_az = float(cfg["azimuth_deg"])
    chosen_el = float(cfg["elevation_deg"])
    chosen_roll = float(cfg["roll_deg"])

    if cfg.get("auto_optimize"):
        best_score = -1e9
        candidates = [
            (az, el)
            for az in (-64.0, -48.0, -34.0, -22.0, -12.0, 12.0, 22.0, 34.0, 48.0, 64.0)
            for el in (16.0, 26.0, 38.0, 50.0, -24.0)
        ]
        for cand_az, cand_el in candidates:
            p2, zs_c = _project_points(pts3, cand_az, cand_el, chosen_roll, persp)
            sc = _score_projection(p2, zs_c, bonds_idx, labeled_mask)
            if sc > best_score:
                best_score = sc
                chosen_az, chosen_el = cand_az, cand_el

    pts2, zs = _project_points(pts3, chosen_az, chosen_el, chosen_roll, persp)

    # Scale projected median bond length cleanly to document `bond_length`
    proj_lens = [math.hypot(pts2[v][0] - pts2[u][0], pts2[v][1] - pts2[u][1]) for u, v in bonds_idx]
    if proj_lens:
        proj_lens_sorted = sorted(proj_lens)
        med_proj = max(1e-4, proj_lens_sorted[len(proj_lens_sorted) // 2])
    else:
        med_proj = 1.0
    scale = float(bond_length) / med_proj

    # Center at origin in document points
    cx2 = sum(p[0] for p in pts2) / float(max(1, n_atoms))
    cy2 = sum(p[1] for p in pts2) / float(max(1, n_atoms))
    scaled2 = [(round((p[0] - cx2) * scale, 2), round((p[1] - cy2) * scale, 2)) for p in pts2]

    # Build Mol-compatible nodes dict
    nd_map: Dict[str, Dict[str, Any]] = {}
    decs: List[Dict[str, Any]] = []
    adj_pts: Dict[int, List[Tuple[float, float]]] = {i: [] for i in range(n_atoms)}
    for u, v in bonds_idx:
        adj_pts[u].append(scaled2[v])
        adj_pts[v].append(scaled2[u])

    for i in range(n_atoms):
        atom = mol_3d.GetAtomWithIdx(i)
        nid = str(i + 1)
        z_num = int(atom.GetAtomicNum())
        sym = atom.GetSymbol()
        chg = int(atom.GetFormalCharge())
        n_hs = int(atom.GetTotalNumHs())
        deg = len(adj_pts[i])
        x_i, y_i = scaled2[i]

        # Crowded 4-coordinate charged heteroatoms (e.g. bridgehead N+ in Selectfluor / DABCO+):
        # detach formal charge cleanly into the widest open angular sector so it never collides with cage bonds!
        detach_charge = bool(chg != 0 and z_num != 6 and deg >= 3 and n_hs == 0)

        lbl_spans: Optional[List[RichSpan]] = None
        if z_num != 6:
            if detach_charge:
                lbl_spans = [RichSpan(sym, color=color, size=label_size)]
            elif n_hs == 0 and chg == 0:
                lbl_spans = [RichSpan(sym, color=color, size=label_size)]

        nd_d: Dict[str, Any] = {
            "id": nid,
            "x": x_i,
            "y": y_i,
            "element": z_num,
            "color": color,
            "node_type": "Element",
            "charge": chg,
            "isotope": int(atom.GetIsotope() or 0),
            "radical": int(atom.GetNumRadicalElectrons() or 0),
            "num_hydrogens": n_hs if (z_num != 6 or chg != 0) else None,
            "label_size": float(label_size),
            "label_just": "Center",
            "label_offset": None,
            "label_spans": lbl_spans,
            "suppress_inline_charge": detach_charge,
        }
        nd_map[nid] = nd_d

        if detach_charge:
            ang_open = _find_widest_open_angle((x_i, y_i), adj_pts[i])
            dist_c = max(float(label_size) * 0.86, float(bond_length) * 0.56)
            chg_txt = "+" if chg == 1 else ("−" if chg == -1 else (f"{chg}+" if chg > 1 else f"{abs(chg)}−"))
            decs.append(
                {
                    "kind": "text_symbol",
                    "subtype": "charge_plus" if chg > 0 else "charge_minus",
                    "x": round(x_i + dist_c * math.cos(ang_open), 2),
                    "y": round(y_i + dist_c * math.sin(ang_open), 2),
                    "text": chg_txt,
                    "just": "Center",
                    "size": round(float(label_size) * 0.90, 1),
                    "bold": True,
                    "color": color,
                }
            )

    # Compute bond Z-ordering from 3D midpoint depth and exact 3D crossing pairs
    n_bonds = len(bond_objs)
    bond_mid_z = [0.5 * (zs[u] + zs[v]) for u, v in bonds_idx]
    # Rank from back (smallest z -> z_rank=1) to front (largest z -> z_rank=n_bonds)
    order_back_to_front = sorted(range(n_bonds), key=lambda bi: bond_mid_z[bi])
    z_rank = {bi: idx + 1 for idx, bi in enumerate(order_back_to_front)}

    crossing_map: Dict[int, List[int]] = {bi: [] for bi in range(n_bonds)}
    over_constraints: List[Tuple[int, int]] = []  # (over_bi, under_bi)

    for i in range(n_bonds):
        u1, v1 = bonds_idx[i]
        p1, p2 = scaled2[u1], scaled2[v1]
        for j in range(i + 1, n_bonds):
            u2, v2 = bonds_idx[j]
            if u1 in (u2, v2) or v1 in (u2, v2):
                continue
            hit = _seg_intersect_params(p1, p2, scaled2[u2], scaled2[v2], margin=0.02)
            if hit is not None:
                t, u = hit
                z_i = zs[u1] + t * (zs[v1] - zs[u1])
                z_j = zs[u2] + u * (zs[v2] - zs[u2])
                if z_i >= z_j:
                    over_bi, under_bi = i, j
                else:
                    over_bi, under_bi = j, i
                crossing_map[over_bi].append(under_bi)
                crossing_map[under_bi].append(over_bi)
                over_constraints.append((over_bi, under_bi))

    # Enforce strict z_rank[over] > z_rank[under] for every crossing pair
    for _ in range(max(2, len(over_constraints) + 1)):
        changed = False
        for over_bi, under_bi in over_constraints:
            if z_rank[over_bi] <= z_rank[under_bi]:
                z_rank[over_bi] = z_rank[under_bi] + 1
                changed = True
        if not changed:
            break

    order_str_map = {1.0: "1", 1.5: "1.5", 2.0: "2", 3.0: "3"}
    bd_list: List[Dict[str, Any]] = []
    for bi, b in enumerate(bond_objs):
        u, v = bonds_idx[bi]
        bid = str(1001 + bi)
        ord_f = float(b.GetBondTypeAsDouble())
        bd_list.append(
            {
                "id": bid,
                "b": str(u + 1),
                "e": str(v + 1),
                "order": order_str_map.get(ord_f, "1"),
                "color": color,
                "z": int(z_rank[bi]),
                "crossing_bonds": [str(1001 + cb) for cb in crossing_map[bi]],
                "is_markush": False,
            }
        )

    return {
        "nodes": nd_map,
        "bonds": bd_list,
        "decorations": decs,
        "meta_3d": {
            "smiles": str(smiles).strip(),
            "azimuth_deg": round(chosen_az, 1),
            "elevation_deg": round(chosen_el, 1),
            "roll_deg": round(chosen_roll, 1),
            "perspective": round(persp, 3),
            "crossing_pairs": len(over_constraints),
        },
    }
