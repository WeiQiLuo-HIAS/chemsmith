"""ChemSmith Pro v0.8.7 Core 2: Offline Chem3D Engine — ETKDGv3 3D Conformer, MMFF94 Minimization,
Auto-Optimal Perspective 2D Projection & Quantum-Chemistry `.xyz` Export.

Agent-First Design (zero blind angle-guessing!):
- `generate_3d_projection`: Accepts a SMILES, chemical name (e.g. `"adamantane"`, `"camphor"`,
  `"cubane"`), or existing canvas molecule name; generates a true 3D conformer via RDKit ETKDGv3;
  optimizes geometry with MMFF94 (or UFF fallback); automatically computes an aesthetically optimal
  3D viewing orientation via principal-axis alignment + classic perspective tilt (`view="auto"`), or
  accepts explicit `view="front"|"top"|"side"` / `rot_deg=(rx, ry, rz)`; projects onto the live
  2D vector canvas as a fully editable `Mol` with automatic 3D crossing white knockouts AND true
  Z-depth progressive foreground-black to background-gray shading!
- `export_xyz_3d`: Directly emits standard Cartesian `.xyz` files ready for Gaussian, ORCA, xTB,
  or Crest DFT workflows.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

from .chem_name import name_to_structure
from .chemdraw_tools import resolve_bond_crossings
from .reaction_workflow import _unique_name
from .snap_align import _item_bbox, _unwrap_item
from .surgical import _build_expanded_rdkit_from_mol, _get_mol_item
from .workbench.canvas import Canvas
from .workbench.mol import Mol, _DEFAULT_BL
from .workbench.rich import normalize_hex_color

__all__ = [
    "generate_3d_conformer",
    "generate_3d_projection",
    "export_xyz_3d",
]


def _resolve_input_rdkit_mol(
    target: str,
    wb: Optional[Canvas] = None,
) -> Tuple[Chem.Mol, str]:
    s = str(target or "").strip()
    if wb is not None:
        try:
            _, live_m = _get_mol_item(wb, s)
            rm = _build_expanded_rdkit_from_mol(live_m)
            if rm is not None:
                return rm, s
        except Exception:
            pass
    # Try direct SMILES first, then offline chemical name dictionary/IUPAC
    RDLogger.DisableLog("rdApp.*")
    try:
        rm = Chem.MolFromSmiles(s)
    finally:
        RDLogger.EnableLog("rdApp.*")
    if rm is None:
        nres = name_to_structure(s, allow_online=False)
        if nres.get("ok") and nres.get("smiles"):
            rm = Chem.MolFromSmiles(str(nres["smiles"]))
    if rm is None:
        raise ValueError(f"Could not parse '{target}' as canvas molecule, SMILES, or chemical name.")
    return rm, s


def generate_3d_conformer(
    target: str,
    *,
    wb: Optional[Canvas] = None,
    force_field: str = "MMFF94",
    seed: int = 42,
    max_iters: int = 400,
) -> Tuple[Chem.Mol, Dict[str, Any]]:
    """Generate an ETKDGv3 3D conformer and energy-minimize with MMFF94 (fallback UFF)."""
    base_mol, label = _resolve_input_rdkit_mol(target, wb=wb)
    mol_h = Chem.AddHs(base_mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed)
    cid = AllChem.EmbedMolecule(mol_h, params)
    if cid < 0:
        cid = AllChem.EmbedMolecule(mol_h, randomSeed=int(seed), useRandomCoords=True)
    if cid < 0:
        raise ValueError(f"3D conformer embedding failed for '{target}'.")

    ff_used = "none"
    energy_kcal: Optional[float] = None
    ff_req = str(force_field or "MMFF94").strip().upper()
    if ff_req != "NONE":
        if ff_req.startswith("MMFF") and AllChem.MMFFHasAllMoleculeParams(mol_h):
            try:
                props = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s" if "S" in ff_req else "MMFF94")
                ff = AllChem.MMFFGetMoleculeForceField(mol_h, props, confId=cid)
                if ff is not None:
                    ff.Minimize(maxIts=int(max_iters))
                    energy_kcal = round(float(ff.CalcEnergy()), 3)
                    ff_used = "MMFF94"
            except Exception:
                pass
        if ff_used == "none":
            try:
                ff = AllChem.UFFGetMoleculeForceField(mol_h, confId=cid)
                if ff is not None:
                    ff.Minimize(maxIts=int(max_iters))
                    energy_kcal = round(float(ff.CalcEnergy()), 3)
                    ff_used = "UFF"
            except Exception:
                pass

    return mol_h, {
        "source": label,
        "force_field": ff_used,
        "energy_kcal_mol": energy_kcal,
        "atom_count_with_h": mol_h.GetNumAtoms(),
        "heavy_atom_count": base_mol.GetNumHeavyAtoms(),
    }


def _jacobi_pca_axes(coords: Sequence[Tuple[float, float, float]]) -> Tuple[Tuple[float, float, float], Tuple[float, float, float], Tuple[float, float, float]]:
    """Compute orthonormal principal axes (pure Python 3x3 symmetric Jacobi eigensolver, zero numpy needed)."""
    n = max(1, len(coords))
    mx = sum(p[0] for p in coords) / n
    my = sum(p[1] for p in coords) / n
    mz = sum(p[2] for p in coords) / n
    # 3x3 covariance matrix
    c = [[0.0, 0.0, 0.0] for _ in range(3)]
    for x, y, z in coords:
        dx, dy, dz = x - mx, y - my, z - mz
        v = (dx, dy, dz)
        for i in range(3):
            for j in range(3):
                c[i][j] += v[i] * v[j]
    # Identity eigenvector matrix V
    V = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for _ in range(24):
        # Find largest off-diagonal
        p, q, best = 0, 1, abs(c[0][1])
        for i, j in ((0, 2), (1, 2)):
            if abs(c[i][j]) > best:
                p, q, best = i, j, abs(c[i][j])
        if best < 1e-10:
            break
        diff = c[q][q] - c[p][p]
        if abs(diff) < 1e-12:
            theta = 0.25 * math.pi
        else:
            theta = 0.5 * math.atan2(2.0 * c[p][q], diff)
        cs, sn = math.cos(theta), math.sin(theta)
        # Rotate c
        cpp, cqq, cpq = c[p][p], c[q][q], c[p][q]
        c[p][p] = cs * cs * cpp - 2.0 * sn * cs * cpq + sn * sn * cqq
        c[q][q] = sn * sn * cpp + 2.0 * sn * cs * cpq + cs * cs * cqq
        c[p][q] = c[q][p] = 0.0
        for r in range(3):
            if r != p and r != q:
                crp, crq = c[r][p], c[r][q]
                c[r][p] = c[p][r] = cs * crp - sn * crq
                c[r][q] = c[q][r] = sn * crp + cs * crq
        for r in range(3):
            vrp, vrq = V[r][p], V[r][q]
            V[r][p] = cs * vrp - sn * vrq
            V[r][q] = sn * vrp + cs * vrq

    eig_pairs = [(c[i][i], (V[0][i], V[1][i], V[2][i])) for i in range(3)]
    eig_pairs.sort(key=lambda t: t[0], reverse=True)
    u0, u1, u2 = eig_pairs[0][1], eig_pairs[1][1], eig_pairs[2][1]
    # Ensure right-handed basis (det > 0) so chirality is NEVER mirrored!
    cross = (
        u0[1] * u1[2] - u0[2] * u1[1],
        u0[2] * u1[0] - u0[0] * u1[2],
        u0[0] * u1[1] - u0[1] * u1[0],
    )
    dot = cross[0] * u2[0] + cross[1] * u2[1] + cross[2] * u2[2]
    if dot < 0.0:
        u2 = (-u2[0], -u2[1], -u2[2])
    return u0, u1, u2


def _rotate_xyz(
    pts: Sequence[Tuple[float, float, float]],
    rx_deg: float,
    ry_deg: float,
    rz_deg: float,
) -> List[Tuple[float, float, float]]:
    rx, ry, rz = math.radians(rx_deg), math.radians(ry_deg), math.radians(rz_deg)
    cx, sx = math.cos(rx), math.sin(rx)
    cy, sy = math.cos(ry), math.sin(ry)
    cz, sz = math.cos(rz), math.sin(rz)
    out: List[Tuple[float, float, float]] = []
    for x, y, z in pts:
        # Rotate X
        y1, z1 = y * cx - z * sx, y * sx + z * cx
        # Rotate Y
        x2, z2 = x * cy + z1 * sy, -x * sy + z1 * cy
        # Rotate Z
        x3, y3 = x2 * cz - y1 * sz, x2 * sz + y1 * cz
        out.append((x3, y3, z2))
    return out


def _lerp_hex_gray(t_front_0_to_1: float, front_hex: str = "#000000", back_hex: str = "#94A3B8") -> str:
    """Interpolate cleanly between back_hex (t=0, far) and front_hex (t=1, near)."""
    t = max(0.0, min(1.0, float(t_front_0_to_1)))
    f = normalize_hex_color(front_hex).lstrip("#")
    b = normalize_hex_color(back_hex).lstrip("#")
    fr, fg, fb = int(f[0:2], 16), int(f[2:4], 16), int(f[4:6], 16)
    br, bg, bb = int(b[0:2], 16), int(b[2:4], 16), int(b[4:6], 16)
    r = int(round(br + t * (fr - br)))
    g = int(round(bg + t * (fg - bg)))
    bl_c = int(round(bb + t * (fb - bb)))
    return f"#{r:02X}{g:02X}{bl_c:02X}"


def generate_3d_projection(
    wb: Canvas,
    target: str,
    *,
    view: str = "auto",
    rot_deg: Optional[Sequence[float]] = None,
    depth_fade: bool = True,
    fade_color: str = "#64748B",
    include_explicit_h: bool = False,
    target_anchor: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    force_field: str = "MMFF94",
    export_xyz_path: Optional[Union[str, Path]] = None,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Generate an ETKDGv3 + MMFF94 3D conformer and project it as a live editable 2D vector Mol with true Z-depth!

    - Automatically picks an optimal perspective viewing angle (`view="auto"`) via PCA + 3D tilt so Agents never guess angles.
    - Resolves 3D front/back bond crossings cleanly with white knockouts based on true Z coordinates.
    - Applies progressive Z-depth fading (near bonds crisp black -> far bonds soft slate gray).
    - Optionally writes a ready-to-run quantum-chemistry `.xyz` file simultaneously.
    """
    mol_h, info = generate_3d_conformer(target, wb=wb, force_field=force_field)
    if export_xyz_path is not None:
        xyz_p = Path(export_xyz_path).expanduser().resolve()
        xyz_p.parent.mkdir(parents=True, exist_ok=True)
        xyz_p.write_text(Chem.MolToXYZBlock(mol_h), encoding="utf-8")
        info["xyz_path"] = str(xyz_p)

    proj_mol = mol_h if include_explicit_h else Chem.RemoveHs(mol_h)
    conf = proj_mol.GetConformer()
    n_atoms = proj_mol.GetNumAtoms()
    raw_pts = [
        (float(conf.GetAtomPosition(i).x), float(conf.GetAtomPosition(i).y), float(conf.GetAtomPosition(i).z))
        for i in range(n_atoms)
    ]
    # Center at origin
    mx = sum(p[0] for p in raw_pts) / max(1, n_atoms)
    my = sum(p[1] for p in raw_pts) / max(1, n_atoms)
    mz = sum(p[2] for p in raw_pts) / max(1, n_atoms)
    centered = [(x - mx, y - my, z - mz) for x, y, z in raw_pts]

    # Align to right-handed principal axes (preserves exact 3D stereochemistry!)
    u0, u1, u2 = _jacobi_pca_axes(centered)
    aligned = [
        (
            x * u0[0] + y * u0[1] + z * u0[2],
            x * u1[0] + y * u1[1] + z * u1[2],
            x * u2[0] + y * u2[1] + z * u2[2],
        )
        for x, y, z in centered
    ]

    if rot_deg is not None and len(rot_deg) >= 3:
        rx, ry, rz = float(rot_deg[0]), float(rot_deg[1]), float(rot_deg[2])
    else:
        vk = str(view or "auto").strip().lower()
        view_presets = {
            "auto": (18.0, 24.0, 0.0),
            "front": (0.0, 0.0, 0.0),
            "top": (90.0, 0.0, 0.0),
            "side": (0.0, 90.0, 0.0),
            "isometric": (35.3, 45.0, 0.0),
        }
        rx, ry, rz = view_presets.get(vk, (18.0, 24.0, 0.0))

    pts3 = _rotate_xyz(aligned, rx, ry, rz)

    # Scale average 3D bond length (~1.52 A) cleanly onto canvas bond_length (pt)
    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    bond_lens_3d = []
    for b in proj_mol.GetBonds():
        p1, p2 = pts3[b.GetBeginAtomIdx()], pts3[b.GetEndAtomIdx()]
        d = math.hypot(p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2])
        if d > 0.3:
            bond_lens_3d.append(d)
    avg_a = (sum(bond_lens_3d) / len(bond_lens_3d)) if bond_lens_3d else 1.52
    scale = bl / max(0.5, avg_a)

    # Build a native editable Mol with projected (x, -y) coordinates and Z-ordered bonds
    live_mol = Mol(
        nodes={},
        bonds=[],
        bond_length=bl,
        label_size=max(7.5, float(wb.label_size or 10.0) * 0.88),
    )
    live_mol.line_width = max(0.55, float(wb.line_width or 0.60))
    zs = [p[2] for p in pts3]
    z_min, z_max = (min(zs), max(zs)) if zs else (0.0, 1.0)
    z_span = max(0.2, z_max - z_min)

    idx_to_nid: Dict[int, str] = {}
    for i in range(n_atoms):
        atom = proj_mol.GetAtomWithIdx(i)
        px = pts3[i][0] * scale
        py = -pts3[i][1] * scale  # screen Y-down
        z_norm = (pts3[i][2] - z_min) / z_span  # 0 = farthest back, 1 = nearest front
        col_i = _lerp_hex_gray(z_norm, "#000000", fade_color) if depth_fade else "#000000"
        nd = live_mol._make_carbon_node(px, py, color=col_i)
        z_num = atom.GetAtomicNum()
        nd["element"] = z_num
        nd["charge"] = int(atom.GetFormalCharge())
        nd["num_h"] = int(atom.GetTotalNumHs()) if z_num != 6 else 0
        if atom.GetIsotope() > 0:
            nd["isotope"] = int(atom.GetIsotope())
        live_mol._nodes[nd["id"]] = nd
        idx_to_nid[i] = nd["id"]

    # Sort bonds back-to-front by midpoint Z so nearer bonds sit naturally on top!
    bond_records = []
    for b in proj_mol.GetBonds():
        u_i, v_i = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        z_mid = 0.5 * (pts3[u_i][2] + pts3[v_i][2])
        bt = b.GetBondType()
        ord_s = "2" if bt == Chem.BondType.DOUBLE else ("3" if bt == Chem.BondType.TRIPLE else ("1.5" if bt == Chem.BondType.AROMATIC else "1"))
        bond_records.append((z_mid, u_i, v_i, ord_s))
    bond_records.sort(key=lambda r: r[0])

    for z_idx, (z_mid, u_i, v_i, ord_s) in enumerate(bond_records, 1):
        z_norm = (z_mid - z_min) / z_span
        col_b = _lerp_hex_gray(z_norm, "#000000", fade_color) if depth_fade else "#000000"
        bid = live_mol._alloc_id()
        live_mol._bonds.append(
            {
                "id": bid,
                "b": idx_to_nid[u_i],
                "e": idx_to_nid[v_i],
                "order": ord_s,
                "display": "Bold" if (depth_fade and z_norm >= 0.85 and ord_s == "1") else "",
                "double_position": "Center" if ord_s == "2" else "",
                "color": col_b,
                "z": z_idx,
                "crossing_bonds": [],
                "is_markush": False,
            }
        )

    # Position on canvas cleanly
    m_bb = live_mol.visual_bbox()
    mcx, mcy = 0.5 * (float(m_bb[0]) + float(m_bb[2])), 0.5 * (float(m_bb[1]) + float(m_bb[3]))
    if at_bl is not None and len(at_bl) >= 2:
        tx, ty = float(at_bl[0]) * bl, float(at_bl[1]) * bl
    elif target_anchor:
        it = _unwrap_item(wb.get(target_anchor))
        x0, y0, x1, y1 = _item_bbox(it)
        pad = 1.4 * bl
        w_m = float(m_bb[2] - m_bb[0])
        h_m = float(m_bb[3] - m_bb[1])
        sd = str(side or "right").strip().lower()
        if sd == "left":
            tx, ty = x0 - pad - 0.5 * w_m, 0.5 * (y0 + y1)
        elif sd == "bottom":
            tx, ty = 0.5 * (x0 + x1), y1 + pad + 0.5 * h_m
        elif sd == "top":
            tx, ty = 0.5 * (x0 + x1), y0 - pad - 0.5 * h_m
        else:
            tx, ty = x1 + pad + 0.5 * w_m, 0.5 * (y0 + y1)
    else:
        tx, ty = 0.0, 0.0

    m_name = _unique_name(wb, str(name or "mol_3d"))
    wb.place(live_mol, align_cx=tx, align_y=ty, name=m_name)

    # Auto-resolve 3D bond crossings so foreground bonds cleanly knock out underlying background bonds!
    cross_res = resolve_bond_crossings(wb, m_name)
    return {
        "ok": True,
        "mol_name": m_name,
        "view": view,
        "rot_deg": [round(rx, 1), round(ry, 1), round(rz, 1)],
        "crossings_resolved": cross_res.get("crossing_count", 0),
        "depth_fade": bool(depth_fade),
        **info,
    }


def export_xyz_3d(
    target: str,
    out_path: Union[str, Path],
    *,
    wb: Optional[Canvas] = None,
    force_field: str = "MMFF94",
    seed: int = 42,
) -> Dict[str, Any]:
    """Generate an energy-minimized 3D conformer and write a standard `.xyz` Cartesian file for Gaussian/ORCA/xTB."""
    mol_h, info = generate_3d_conformer(target, wb=wb, force_field=force_field, seed=seed)
    dst = Path(out_path).expanduser().resolve()
    dst.parent.mkdir(parents=True, exist_ok=True)
    xyz_txt = Chem.MolToXYZBlock(mol_h)
    dst.write_text(xyz_txt, encoding="utf-8")
    return {
        "ok": True,
        "path": str(dst),
        "xyz_preview": "\n".join(xyz_txt.splitlines()[:6]),
        **info,
    }
