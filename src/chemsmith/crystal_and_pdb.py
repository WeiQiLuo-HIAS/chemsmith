"""ChemSmith Pro v0.8.9 Core 1: Single-Crystal `.cif` & `.pdb` Parser + Publication 3D/ORTEP Vector Projection.

Agent-First Design (zero Diamond/Mercury screenshots, zero manual trigonometry):
1. `import_cif_structure`: Parses standard crystallographic `.cif` files (or raw CIF text) offline:
   - Extracts unit-cell parameters (`a, b, c, alpha, beta, gamma`) stripping uncertainty parentheses.
   - Transforms fractional coordinates (`_atom_site_fract_x/y/z`) to exact Cartesian Å for ALL 7
     crystal systems (triclinic -> cubic), or reads `_atom_site_Cartn_x/y/z` directly.
   - Infers covalent & metal-coordination bonds automatically via covalent radii.
   - Projects along right-handed PCA optimal viewing axis onto the live canvas either as an editable
     2D/3D `Mol` (`style="wireframe"`) OR publication-grade CPK Ball-and-Stick / ORTEP thermal
     ellipsoid style (`style="ball_stick"` / `style="ortep"`), with optional automatic metal-ligand
     or key bond-length annotations (`Å`) and unit-cell caption!
2. `import_pdb_ligand`: Parses `.pdb` `HETATM` ligand (filtering `HOH`/`WAT` automatically, or
   explicit `resname`) / `ATOM` records + `CONECT` topology and projects directly onto the live canvas.
"""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from rdkit import Chem

from .chem3d_bridge import _jacobi_pca_axes, _lerp_hex_gray, _rotate_xyz
from .chemdraw_tools import resolve_bond_crossings
from .labware_and_tlc import _resolve_center
from .reaction_workflow import _unique_name
from .top_journal_primitives import make_vector_text, register_canvas_item
from .workbench.canvas import Canvas, _VectorDrawingItem
from .workbench.mol import Mol, _DEFAULT_BL
from .workbench.rich import normalize_hex_color

__all__ = [
    "parse_cif_text",
    "import_cif_structure",
    "parse_pdb_ligand_text",
    "import_pdb_ligand",
]

# Standard covalent radii (Å) covering organic, main-group, and common organometallic centers
_COV_RADII: Dict[str, float] = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Br": 1.20, "I": 1.39,
    "Li": 1.28, "Na": 1.66, "K": 2.03, "Mg": 1.41, "Al": 1.21, "Se": 1.20,
    "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26,
    "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Zr": 1.75, "Mo": 1.54, "Ru": 1.46,
    "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Sn": 1.39, "W": 1.62, "Re": 1.51,
    "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Pb": 1.46,
}

_METALS = {
    "Li", "Na", "K", "Mg", "Al", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu",
    "Zn", "Zr", "Mo", "Ru", "Rh", "Pd", "Ag", "Sn", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Pb",
}

_CPK_COLORS: Dict[str, str] = {
    "C": "#334155", "H": "#CBD5E1", "N": "#2563EB", "O": "#DC2626", "S": "#CA8A04",
    "P": "#EA580C", "F": "#16A34A", "Cl": "#15803D", "Br": "#991B1B", "I": "#7E22CE",
    "B": "#EC4899", "Si": "#94A3B8", "Pd": "#0284C7", "Pt": "#475569", "Fe": "#B45309",
    "Cu": "#C2410C", "Ru": "#0D9488", "Rh": "#0F766E", "Ir": "#1D4ED8", "Au": "#D97706",
    "Ni": "#16A34A", "Co": "#4F46E5", "Zn": "#64748B", "Mn": "#7C3AED", "Cr": "#2563EB",
}

_NUM_RE = re.compile(r"^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?")
_WATER_RES = {"HOH", "WAT", "DOD", "H2O", "SOL"}


def _clean_cif_float(token: str) -> float:
    s = str(token or "").strip().strip("'\"")
    s = re.sub(r"\([^)]*\)", "", s)
    m = _NUM_RE.match(s)
    if not m:
        raise ValueError(f"Invalid numeric CIF token: {token!r}")
    return float(m.group(0))


def _clean_element(raw_sym: str, fallback_label: str = "") -> str:
    cand = str(raw_sym or "").strip().strip("'\"")
    if not cand or cand in (".", "?"):
        cand = str(fallback_label or "").strip().strip("'\"")
    m = re.match(r"^([A-Za-z]{1,2})", cand)
    if not m:
        return "C"
    el = m.group(1)
    el_c = el[0].upper() + (el[1:].lower() if len(el) > 1 else "")
    pt = Chem.GetPeriodicTable()
    try:
        if pt.GetAtomicNumber(el_c) > 0:
            return el_c
    except Exception:
        pass
    try:
        if pt.GetAtomicNumber(el_c[0]) > 0:
            return el_c[0]
    except Exception:
        pass
    return "C"


def _tokenize_cif_row(line: str) -> List[str]:
    out: List[str] = []
    i, n = 0, len(line)
    while i < n:
        while i < n and line[i].isspace():
            i += 1
        if i >= n or line[i] == "#":
            break
        if line[i] in ("'", '"'):
            q = line[i]
            i += 1
            start = i
            while i < n and not (line[i] == q and (i + 1 >= n or line[i + 1].isspace())):
                i += 1
            out.append(line[start:i])
            if i < n and line[i] == q:
                i += 1
        else:
            start = i
            while i < n and not line[i].isspace():
                i += 1
            out.append(line[start:i])
    return out


def _fract_to_cart(
    fx: float,
    fy: float,
    fz: float,
    a: float,
    b: float,
    c: float,
    alpha_deg: float,
    beta_deg: float,
    gamma_deg: float,
) -> Tuple[float, float, float]:
    """Exact fractional -> Cartesian Å transformation for any triclinic/monoclinic/orthorhombic/cubic cell."""
    al = math.radians(alpha_deg)
    be = math.radians(beta_deg)
    ga = math.radians(gamma_deg)
    ca, cb, cg = math.cos(al), math.cos(be), math.cos(ga)
    sg = max(1e-6, math.sin(ga))
    vol_term = max(1e-8, 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg)
    omega = math.sqrt(vol_term)
    x = a * fx + b * cg * fy + c * cb * fz
    y = b * sg * fy + c * ((ca - cb * cg) / sg) * fz
    z = c * (omega / sg) * fz
    return (x, y, z)


def _infer_bonds_3d(atoms: Sequence[Dict[str, Any]], *, scale_tol: float = 1.22) -> List[Tuple[int, int, float]]:
    bonds: List[Tuple[int, int, float]] = []
    n = len(atoms)
    for i in range(n):
        ai = atoms[i]
        ri = _COV_RADII.get(ai["element"], 0.85)
        xi, yi, zi = ai["xyz"]
        for j in range(i + 1, n):
            aj = atoms[j]
            rj = _COV_RADII.get(aj["element"], 0.85)
            xj, yj, zj = aj["xyz"]
            d = math.hypot(xj - xi, yj - yi, zj - zi)
            if d < 0.45:
                continue
            max_d = (ri + rj) * scale_tol + (0.20 if (ai["element"] in _METALS or aj["element"] in _METALS) else 0.0)
            if d <= max_d:
                bonds.append((i, j, d))
    return bonds


def parse_cif_text(cif_text: str) -> Dict[str, Any]:
    """Parse standard `.cif` text into unit cell dict, Cartesian atom list, and inferred bonds."""
    lines = str(cif_text or "").splitlines()
    cell: Dict[str, float] = {"a": 10.0, "b": 10.0, "c": 10.0, "alpha": 90.0, "beta": 90.0, "gamma": 90.0}
    space_group = ""
    formula = ""

    cell_tag_map = {
        "_cell_length_a": "a",
        "_cell_length_b": "b",
        "_cell_length_c": "c",
        "_cell_angle_alpha": "alpha",
        "_cell_angle_beta": "beta",
        "_cell_angle_gamma": "gamma",
    }

    atoms_raw: List[Dict[str, Any]] = []
    i, n = 0, len(lines)
    while i < n:
        ln = lines[i].strip()
        if not ln or ln.startswith("#"):
            i += 1
            continue
        low = ln.lower()
        if low.startswith("loop_"):
            i += 1
            headers: List[str] = []
            while i < n and lines[i].strip().startswith("_"):
                headers.append(lines[i].strip().lower())
                i += 1
            is_atom_loop = any(h.startswith("_atom_site_") for h in headers)
            while i < n:
                row_s = lines[i].strip()
                if not row_s or row_s.startswith("#"):
                    i += 1
                    continue
                if row_s.lower().startswith(("loop_", "data_", "_")):
                    break
                if is_atom_loop:
                    toks = _tokenize_cif_row(row_s)
                    if len(toks) >= len(headers):
                        rec = {headers[k]: toks[k] for k in range(len(headers))}
                        atoms_raw.append(rec)
                i += 1
            continue

        toks = _tokenize_cif_row(ln)
        if len(toks) >= 2:
            k0 = toks[0].lower()
            if k0 in cell_tag_map:
                try:
                    cell[cell_tag_map[k0]] = _clean_cif_float(toks[1])
                except Exception:
                    pass
            elif k0 in ("_symmetry_space_group_name_h-m", "_space_group_name_h-m_alt"):
                space_group = toks[1]
            elif k0 == "_chemical_formula_sum":
                formula = toks[1]
        i += 1

    atoms: List[Dict[str, Any]] = []
    for idx, rec in enumerate(atoms_raw):
        lbl = rec.get("_atom_site_label", f"A{idx + 1}")
        el = _clean_element(rec.get("_atom_site_type_symbol", ""), lbl)
        if "_atom_site_cartn_x" in rec and "_atom_site_cartn_y" in rec and "_atom_site_cartn_z" in rec:
            xyz = (
                _clean_cif_float(rec["_atom_site_cartn_x"]),
                _clean_cif_float(rec["_atom_site_cartn_y"]),
                _clean_cif_float(rec["_atom_site_cartn_z"]),
            )
        elif "_atom_site_fract_x" in rec and "_atom_site_fract_y" in rec and "_atom_site_fract_z" in rec:
            xyz = _fract_to_cart(
                _clean_cif_float(rec["_atom_site_fract_x"]),
                _clean_cif_float(rec["_atom_site_fract_y"]),
                _clean_cif_float(rec["_atom_site_fract_z"]),
                cell["a"], cell["b"], cell["c"],
                cell["alpha"], cell["beta"], cell["gamma"],
            )
        else:
            continue
        u_iso = 0.035
        if "_atom_site_u_iso_or_equiv" in rec:
            try:
                u_iso = max(0.01, min(0.15, _clean_cif_float(rec["_atom_site_u_iso_or_equiv"])))
            except Exception:
                pass
        atoms.append({"label": lbl, "element": el, "xyz": xyz, "u_iso": u_iso})

    if not atoms:
        raise ValueError("No valid `_atom_site_` atomic coordinates found in CIF input.")

    bonds = _infer_bonds_3d(atoms)
    return {
        "cell": cell,
        "space_group": space_group,
        "formula": formula,
        "atoms": atoms,
        "bonds": bonds,
    }


def _project_3d_atoms_to_canvas(
    wb: Canvas,
    atoms: Sequence[Dict[str, Any]],
    bonds: Sequence[Tuple[int, int, float]],
    *,
    style: str = "ortep",
    view: str = "auto",
    rot_deg: Optional[Sequence[float]] = None,
    include_h: bool = False,
    depth_fade: bool = True,
    annotate_bonds: bool = True,
    caption: Optional[str] = None,
    target: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Shared publication 3D projection engine supporting editable `wireframe` Mol OR `ball_stick`/`ortep` vector rendering."""
    keep_idx = [i for i, a in enumerate(atoms) if include_h or a["element"] != "H"]
    if not keep_idx:
        keep_idx = list(range(len(atoms)))
    old_to_new = {old_i: new_i for new_i, old_i in enumerate(keep_idx)}
    filt_atoms = [atoms[i] for i in keep_idx]
    filt_bonds = [
        (old_to_new[u], old_to_new[v], d)
        for u, v, d in bonds
        if u in old_to_new and v in old_to_new
    ]

    raw_pts = [a["xyz"] for a in filt_atoms]
    n_at = len(raw_pts)
    mx = sum(p[0] for p in raw_pts) / max(1, n_at)
    my = sum(p[1] for p in raw_pts) / max(1, n_at)
    mz = sum(p[2] for p in raw_pts) / max(1, n_at)
    centered = [(x - mx, y - my, z - mz) for x, y, z in raw_pts]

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
        presets = {"auto": (16.0, 22.0, 0.0), "front": (0.0, 0.0, 0.0), "top": (90.0, 0.0, 0.0), "side": (0.0, 90.0, 0.0), "isometric": (35.3, 45.0, 0.0)}
        rx, ry, rz = presets.get(vk, (16.0, 22.0, 0.0))

    pts3 = _rotate_xyz(aligned, rx, ry, rz)
    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    avg_a = (sum(d for _, _, d in filt_bonds) / len(filt_bonds)) if filt_bonds else 1.54
    scale = (1.12 * bl) / max(0.5, avg_a)

    pts2 = [(p[0] * scale, -p[1] * scale) for p in pts3]
    zs = [p[2] for p in pts3]
    z_min, z_max = (min(zs), max(zs)) if zs else (0.0, 1.0)
    z_span = max(0.2, z_max - z_min)

    xs = [p[0] for p in pts2]
    ys = [p[1] for p in pts2]
    w_pt = max(2.2 * bl, (max(xs) - min(xs)) + 1.4 * bl)
    h_pt = max(2.2 * bl, (max(ys) - min(ys)) + 1.4 * bl)
    cx, cy = _resolve_center(wb, target=target, at_bl=at_bl, side=side, w_pt=w_pt, h_pt=h_pt, bl=bl)
    dx = cx - 0.5 * (min(xs) + max(xs))
    dy = cy - 0.5 * (min(ys) + max(ys))
    pts2 = [(x + dx, y + dy) for x, y in pts2]

    st = str(style or "ortep").strip().lower()
    item_name = _unique_name(wb, str(name or "crystal_3d"))

    # Mode A: Editable native Mol (`wireframe`)
    if st == "wireframe":
        pt_tbl = Chem.GetPeriodicTable()
        live_mol = Mol(nodes={}, bonds=[], bond_length=bl, label_size=float(wb.label_size or 11.0))
        idx_to_nid: Dict[int, str] = {}
        for i, a in enumerate(filt_atoms):
            px, py = pts2[i]
            z_norm = (pts3[i][2] - z_min) / z_span
            col_i = _lerp_hex_gray(z_norm, "#000000", "#94A3B8") if depth_fade else "#000000"
            nd = live_mol._make_carbon_node(px, py, color=col_i)
            el = a["element"]
            z_num = int(pt_tbl.GetAtomicNumber(el)) if el != "C" else 6
            if z_num != 6:
                nd["element"] = z_num
                nd["label_display"] = el
                nd["color"] = _CPK_COLORS.get(el, col_i) if el in _METALS else col_i
            live_mol._nodes[nd["id"]] = nd
            idx_to_nid[i] = nd["id"]

        for z_idx, (u, v, _d) in enumerate(sorted(filt_bonds, key=lambda t: 0.5 * (pts3[t[0]][2] + pts3[t[1]][2])), 1):
            zu = 0.5 * (pts3[u][2] + pts3[v][2])
            z_norm = (zu - z_min) / z_span
            bcol = _lerp_hex_gray(z_norm, "#000000", "#94A3B8") if depth_fade else "#000000"
            is_coord = filt_atoms[u]["element"] in _METALS or filt_atoms[v]["element"] in _METALS
            live_mol._bonds.append({
                "id": live_mol._alloc_id(),
                "b": idx_to_nid[u],
                "e": idx_to_nid[v],
                "order": "1",
                "display": "Dash" if is_coord else "",
                "double_position": "",
                "color": bcol,
                "z": z_idx,
                "crossing_bonds": [],
                "is_markush": False,
            })

        wb.place(live_mol, align_cx=cx, align_y=cy, name=item_name)
        try:
            resolve_bond_crossings(wb, item_name)
        except Exception:
            pass
        return {
            "ok": True,
            "name": item_name,
            "style": "wireframe",
            "atom_count": len(filt_atoms),
            "bond_count": len(filt_bonds),
            "key_bond_lengths_A": [
                {"a1": filt_atoms[u]["label"], "a2": filt_atoms[v]["label"], "dist_A": round(d, 3)}
                for u, v, d in filt_bonds[:6]
            ],
        }

    # Mode B: Publication CPK Ball-and-Stick or ORTEP Thermal Ellipsoid pure-vector drawing
    lines: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    texts: List[Any] = []
    lsz = max(7.4, float(wb.label_size or 10.5) * 0.72)

    # Sort bonds back-to-front by average Z
    for u, v, _d in sorted(filt_bonds, key=lambda t: 0.5 * (pts3[t[0]][2] + pts3[t[1]][2])):
        x1, y1 = pts2[u]
        x2, y2 = pts2[v]
        z_norm = (0.5 * (pts3[u][2] + pts3[v][2]) - z_min) / z_span
        bcol = _lerp_hex_gray(z_norm, "#1E293B", "#94A3B8") if depth_fade else "#1E293B"
        is_coord = filt_atoms[u]["element"] in _METALS or filt_atoms[v]["element"] in _METALS
        lines.append({
            "x0": x1, "y0": y1, "x1": x2, "y1": y2,
            "color": bcol,
            "line_width": 1.45 if is_coord else 2.2,
            "dashed": is_coord,
        })

    # Sort atoms back-to-front so foreground ellipsoids overlap cleanly over background bonds
    for idx in sorted(range(n_at), key=lambda k: pts3[k][2]):
        a = filt_atoms[idx]
        px, py = pts2[idx]
        el = a["element"]
        col = _CPK_COLORS.get(el, "#475569")
        base_r = (0.28 if el in _METALS else (0.19 if el == "C" else 0.22)) * bl
        z_norm = (pts3[idx][2] - z_min) / z_span
        persp_r = base_r * (0.86 + 0.24 * z_norm)
        rx_el = persp_r * (1.18 if st == "ortep" else 1.0)
        ry_el = persp_r * (0.86 if st == "ortep" else 1.0)

        ovals.append({
            "cx": px, "cy": py, "rx": rx_el, "ry": ry_el,
            "fill": col, "stroke": "#0F172A", "line_width": 1.0,
        })
        if st == "ortep":
            # Crisp white equatorial & meridian ORTEP ellipsoid crosslines
            lines.append({"x0": px - rx_el * 0.78, "y0": py, "x1": px + rx_el * 0.78, "y1": py, "color": "#FFFFFF", "line_width": 0.75})
            lines.append({"x0": px, "y0": py - ry_el * 0.78, "x1": px, "y1": py + ry_el * 0.78, "color": "#FFFFFF", "line_width": 0.75})
        if el != "C":
            texts.append(make_vector_text(a["label"], px + rx_el + 0.16 * bl, py - ry_el * 0.65, size=lsz, color="#0F172A", bold=(el in _METALS), just="left"))

    # Optional automatic key bond-length annotations (prioritize metal-ligand bonds, up to 3 crisp readouts)
    key_bonds = [t for t in filt_bonds if filt_atoms[t[0]]["element"] in _METALS or filt_atoms[t[1]]["element"] in _METALS]
    if not key_bonds:
        key_bonds = list(filt_bonds)
    annotated: List[Dict[str, Any]] = []
    if annotate_bonds:
        for u, v, d in key_bonds[:2]:
            x1, y1 = pts2[u]
            x2, y2 = pts2[v]
            mx_b, my_b = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
            dx_b, dy_b = x2 - x1, y2 - y1
            blen = max(1e-4, math.hypot(dx_b, dy_b))
            nx_b, ny_b = -dy_b / blen, dx_b / blen
            # Push bond length readout cleanly outward along bond normal so it never overlaps central metal label
            if (mx_b + nx_b * 10.0 - cx) ** 2 + (my_b + ny_b * 10.0 - cy) ** 2 < (mx_b - nx_b * 10.0 - cx) ** 2 + (my_b - ny_b * 10.0 - cy) ** 2:
                nx_b, ny_b = -nx_b, -ny_b
            texts.append(make_vector_text(f"{d:.2f} Å", mx_b + nx_b * 0.48 * bl, my_b + ny_b * 0.48 * bl, size=lsz * 0.88, color="#0284C7", bold=True))
            annotated.append({"a1": filt_atoms[u]["label"], "a2": filt_atoms[v]["label"], "dist_A": round(d, 3)})

    if caption:
        bot_y = max(p[1] for p in pts2) + 0.72 * bl
        texts.append(make_vector_text(str(caption), cx, bot_y, size=lsz * 1.08, color="#334155", bold=True))

    vi = _VectorDrawingItem(
        name=item_name,
        semantic_role="crystal_structure",
        lines=lines,
        ovals=ovals,
        texts=texts,
    )
    register_canvas_item(wb, vi)

    return {
        "ok": True,
        "name": item_name,
        "style": st,
        "atom_count": len(filt_atoms),
        "bond_count": len(filt_bonds),
        "annotated_bonds": annotated,
        "bbox": list(vi.bbox()),
    }


def import_cif_structure(
    wb: Canvas,
    cif_source: Union[str, Path],
    *,
    style: str = "ortep",
    view: str = "auto",
    rot_deg: Optional[Sequence[float]] = None,
    include_h: bool = False,
    depth_fade: bool = True,
    annotate_bonds: bool = True,
    show_cell_caption: bool = True,
    target: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Import a `.cif` file path or raw CIF text and render publication-grade crystal projection onto Canvas."""
    raw_s = str(cif_source or "")
    p = Path(raw_s).expanduser()
    if "\n" not in raw_s and p.is_file():
        cif_text = p.read_text(encoding="utf-8", errors="ignore")
        default_name = p.stem
    else:
        cif_text = raw_s
        default_name = "cif_crystal"

    parsed = parse_cif_text(cif_text)
    cell = parsed["cell"]
    cap = None
    if show_cell_caption:
        sg = f" ({parsed['space_group']})" if parsed["space_group"] else ""
        cap = f"a={cell['a']:.2f}, b={cell['b']:.2f}, c={cell['c']:.2f} Å{sg}"

    res = _project_3d_atoms_to_canvas(
        wb,
        parsed["atoms"],
        parsed["bonds"],
        style=style,
        view=view,
        rot_deg=rot_deg,
        include_h=include_h,
        depth_fade=depth_fade,
        annotate_bonds=annotate_bonds,
        caption=cap,
        target=target,
        side=side,
        at_bl=at_bl,
        name=name or default_name,
    )
    res["cell"] = cell
    res["space_group"] = parsed["space_group"]
    return res


def parse_pdb_ligand_text(pdb_text: str, *, resname: Optional[str] = None) -> Dict[str, Any]:
    """Extract ligand atoms (`HETATM`, skipping water, or fallback `ATOM`) and `CONECT` bonds from `.pdb` text."""
    het_atoms: List[Dict[str, Any]] = []
    std_atoms: List[Dict[str, Any]] = []
    serial_map: Dict[int, int] = {}
    conect_pairs: List[Tuple[int, int]] = []

    req_res = str(resname or "").strip().upper()

    for ln in str(pdb_text or "").splitlines():
        rec = ln[:6].strip().upper()
        if rec in ("HETATM", "ATOM") and len(ln) >= 54:
            rname = ln[17:20].strip().upper()
            if rec == "HETATM" and not req_res and rname in _WATER_RES:
                continue
            if req_res and rname != req_res:
                continue
            try:
                serial = int(ln[6:11].strip())
                x = float(ln[30:38].strip())
                y = float(ln[38:46].strip())
                z = float(ln[46:54].strip())
            except Exception:
                continue
            aname = ln[12:16].strip()
            el_col = ln[76:78].strip() if len(ln) >= 78 else ""
            el = _clean_element(el_col, aname)
            entry = {"serial": serial, "label": aname or el, "resname": rname, "element": el, "xyz": (x, y, z), "u_iso": 0.03}
            if rec == "HETATM":
                het_atoms.append(entry)
            else:
                std_atoms.append(entry)
        elif rec == "CONECT" and len(ln) >= 16:
            toks = ln.split()
            if len(toks) >= 3:
                try:
                    s0 = int(toks[1])
                    for tok in toks[2:]:
                        conect_pairs.append((s0, int(tok)))
                except Exception:
                    pass

    chosen = het_atoms if het_atoms else std_atoms
    if not chosen:
        raise ValueError("No ligand HETATM or ATOM coordinates found in PDB input.")

    # If multiple HETATM residue names exist and none specified, pick the largest ligand residue
    if not req_res and het_atoms:
        by_res: Dict[str, List[Dict[str, Any]]] = {}
        for a in het_atoms:
            by_res.setdefault(a["resname"], []).append(a)
        best_res = max(by_res.keys(), key=lambda r: len(by_res[r]))
        chosen = by_res[best_res]

    for idx, a in enumerate(chosen):
        serial_map[a["serial"]] = idx

    bonds_set = set()
    bonds: List[Tuple[int, int, float]] = []
    for s0, s1 in conect_pairs:
        if s0 in serial_map and s1 in serial_map:
            u, v = sorted((serial_map[s0], serial_map[s1]))
            if u != v and (u, v) not in bonds_set:
                bonds_set.add((u, v))
                p0, p1 = chosen[u]["xyz"], chosen[v]["xyz"]
                bonds.append((u, v, math.hypot(p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2])))

    if not bonds:
        bonds = _infer_bonds_3d(chosen)

    return {
        "resname": chosen[0]["resname"] if chosen else "",
        "atoms": chosen,
        "bonds": bonds,
    }


def import_pdb_ligand(
    wb: Canvas,
    pdb_source: Union[str, Path],
    *,
    resname: Optional[str] = None,
    style: str = "ball_stick",
    view: str = "auto",
    rot_deg: Optional[Sequence[float]] = None,
    include_h: bool = False,
    depth_fade: bool = True,
    annotate_bonds: bool = False,
    target: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Import a `.pdb` ligand (`HETATM` or `ATOM`) and project directly onto the live Canvas."""
    raw_s = str(pdb_source or "")
    p = Path(raw_s).expanduser()
    if "\n" not in raw_s and p.is_file():
        pdb_text = p.read_text(encoding="utf-8", errors="ignore")
        default_name = p.stem
    else:
        pdb_text = raw_s
        default_name = "pdb_ligand"

    parsed = parse_pdb_ligand_text(pdb_text, resname=resname)
    res = _project_3d_atoms_to_canvas(
        wb,
        parsed["atoms"],
        parsed["bonds"],
        style=style,
        view=view,
        rot_deg=rot_deg,
        include_h=include_h,
        depth_fade=depth_fade,
        annotate_bonds=annotate_bonds,
        caption=f"PDB Ligand: {parsed['resname']}" if parsed["resname"] else None,
        target=target,
        side=side,
        at_bl=at_bl,
        name=name or (parsed["resname"] or default_name),
    )
    res["resname"] = parsed["resname"]
    return res
