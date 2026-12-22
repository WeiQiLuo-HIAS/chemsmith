"""ChemSmith Pro v0.8.6 Core 2: ChemDraw Mass Fragmentation Tool & Isotope Tracer Labeling (HRMS-Linked).

Dual-native core (Agent 1-line semantic invocation + Human right-click/menu):
1. `add_mass_fragmentation`: ChemDraw Mass Fragmentation / Cleavage Tool upgraded.
   Slices any covalent bond on a canvas molecule (automatically expanding folded abbreviations &
   preserving isotope labels in memory), computes mass-conserving homolytic radical fragment
   formulas, exact monoisotopic masses, and molecular weights for BOTH halves, and draws the
   classic diagonal cleavage slash + directional side arrows + Exact Mass labels directly on canvas.
2. `set_isotope_label`: Marks any atom with publication-standard superscript isotope notation
   (`^{13}C`, `^{15}N`, `^{18}O`, `D`, `T`, `^{14}C`, `^{32}P`, etc.), optionally colored for KIE
   or mechanistic tracing, and seamlessly propagates exact isotopic masses into HRMS, MW, elemental
   analysis, and stoichiometry calculations.
"""

from __future__ import annotations

import copy
import math
import re
import uuid
from collections import Counter
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from .surgical import (
    _build_expanded_rdkit_from_mol,
    _build_rdkit_from_mol,
    _check_not_locked,
    _get_mol_item,
    _mol_adjacency,
    _node_symbol,
    _resolve_atom_ref,
    expand_abbreviation,
    resolve_abbr_smiles,
)
from .top_journal_primitives import _find_bond_by_ref, make_vector_text, register_canvas_item
from .workbench.canvas import Canvas, _VectorDrawingItem
from .workbench.mol import _DEFAULT_BL
from .workbench.rich import normalize_hex_color, parse_workbench_text

__all__ = [
    "ISOTOPE_PRESETS",
    "add_mass_fragmentation",
    "set_isotope_label",
]

# Common chemistry isotope tracer specs: token -> (mass_number, atomic_number, element_symbol, display_markup)
ISOTOPE_PRESETS: Dict[str, Tuple[int, int, str, str]] = {
    "d": (2, 1, "H", "D"),
    "2h": (2, 1, "H", "D"),
    "deuterium": (2, 1, "H", "D"),
    "t": (3, 1, "H", "T"),
    "3h": (3, 1, "H", "T"),
    "tritium": (3, 1, "H", "T"),
    "13c": (13, 6, "C", "^{13}C"),
    "14c": (14, 6, "C", "^{14}C"),
    "15n": (15, 7, "N", "^{15}N"),
    "17o": (17, 8, "O", "^{17}O"),
    "18o": (18, 8, "O", "^{18}O"),
    "19f": (19, 9, "F", "^{19}F"),
    "31p": (31, 15, "P", "^{31}P"),
    "32p": (32, 15, "P", "^{32}P"),
    "33s": (33, 16, "S", "^{33}S"),
    "34s": (34, 16, "S", "^{34}S"),
    "35cl": (35, 17, "Cl", "^{35}Cl"),
    "37cl": (37, 17, "Cl", "^{37}Cl"),
    "79br": (79, 35, "Br", "^{79}Br"),
    "81br": (81, 35, "Br", "^{81}Br"),
    "10b": (10, 5, "B", "^{10}B"),
    "11b": (11, 5, "B", "^{11}B"),
}

_ISO_PARSE_RE = re.compile(r"^[\^\{]?(\d{1,3})\}?([A-Za-z]{1,2})$")


def _compute_fragment_mass_and_formula(frag_mol: Chem.Mol) -> Dict[str, Any]:
    """Compute exact monoisotopic mass, average MW, and Hill formula for a homolytic fragment (dummy [*] excluded).

    Preserves exact atom count of the cleaved radical fragment without adding an extra H at the cut bond!
    """
    pt = Chem.GetPeriodicTable()
    # Add explicit hydrogens ONLY to real atoms (RDKit preserves dummy [*] with 0 H, and radical site keeps original H count)
    mh = Chem.AddHs(frag_mol)
    counts: Counter = Counter()
    exact_mass = 0.0
    avg_mw = 0.0
    for atom in mh.GetAtoms():
        z = atom.GetAtomicNum()
        if z <= 0:
            continue
        sym = atom.GetSymbol()
        iso = atom.GetIsotope()
        if iso > 0:
            em = float(pt.GetMassForIsotope(z, iso))
            am = em
            key = f"^{iso}{sym}" if not (z == 1 and iso == 2) else "D"
        else:
            em = float(pt.GetMostCommonIsotopeMass(z))
            am = float(pt.GetAtomicWeight(z))
            key = sym
        exact_mass += em
        avg_mw += am
        counts[key] += 1

    ordered = []
    if "C" in counts:
        ordered.append("C")
        if "H" in counts:
            ordered.append("H")
    for k in sorted(counts.keys()):
        if k not in ordered:
            ordered.append(k)
    formula = "".join(f"{k}{counts[k] if counts[k] > 1 else ''}" for k in ordered)
    return {
        "formula": formula,
        "exact_mass": round(exact_mass, 4),
        "molecular_weight": round(avg_mw, 2),
    }


def _expand_scratch_preserving_cut_bond(
    mol: Any,
    u_id: str,
    v_id: str,
) -> Tuple[Optional[Chem.Mol], Optional[int], Optional[int]]:
    """Expand abbreviations on a deep-copied scratch Mol while tracking the exact RDKit indices of bond (u_id, v_id)."""
    _SIMPLE = {
        "", "C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B", "Si", "H",
        "OH", "HO", "NH", "HN", "NH2", "H2N", "SH", "HS", "CH", "CH2", "CH3", "H3C", "D", "T", "2H", "3H",
    }
    scratch_wb = Canvas(bond_length=float(mol.bond_length or _DEFAULT_BL))
    h_sc = scratch_wb.place(copy.deepcopy(mol), at=(0.0, 0.0), name="__frag_scratch")
    sc_mol = getattr(h_sc, "_item", h_sc).mol

    cur_u, cur_v = u_id, v_id
    for _ in range(3):
        adj = _mol_adjacency(sc_mol)
        cands = []
        for nid, nd in list(sc_mol._nodes.items()):
            if int(nd.get("isotope", 0) or 0) > 0:
                continue
            if len(adj.get(nid, ())) != 1:
                continue
            lbl = _node_symbol(nd)
            if lbl and lbl not in _SIMPLE and resolve_abbr_smiles(lbl) is not None:
                cands.append(nid)
        if not cands:
            break
        did_any = False
        for nid in cands:
            if nid not in sc_mol._nodes:
                continue
            try:
                res_ex = expand_abbreviation(scratch_wb, "__frag_scratch", nid)
                root_new = str(res_ex.get("root_node_id", ""))
                if nid == cur_u and root_new:
                    cur_u = root_new
                if nid == cur_v and root_new:
                    cur_v = root_new
                did_any = True
            except Exception:
                pass
        if not did_any:
            break

    rmol, n2i, _ = _build_rdkit_from_mol(sc_mol)
    if rmol is None or cur_u not in n2i or cur_v not in n2i:
        return None, None, None
    return rmol, n2i[cur_u], n2i[cur_v]


def add_mass_fragmentation(
    wb: Canvas,
    mol_name: str,
    bond_ref: Union[str, Sequence[Any]],
    *,
    decimals: int = 2,
    color: str = "#DC2626",
    show_formula: bool = True,
    show_mw: bool = False,
    label_size: float = 8.2,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Slice a chemical bond, compute mass-conserving Exact Mass for both halves, and draw ChemDraw fragmentation markers."""
    item, mol = _get_mol_item(wb, mol_name)
    bond = _find_bond_by_ref(mol, bond_ref, wb, item)
    if bond is None:
        raise KeyError(f"Bond '{bond_ref}' not found on molecule '{mol_name}'.")

    u_id, v_id = str(bond["b"]), str(bond["e"])
    nu, nv = mol._nodes[u_id], mol._nodes[v_id]
    ux, uy = float(nu["x"]), float(nu["y"])
    vx, vy = float(nv["x"]), float(nv["y"])
    dx, dy = vx - ux, vy - uy
    L = math.hypot(dx, dy)
    if L < 1e-3:
        raise ValueError("Cannot fragment zero-length bond.")

    rmol, iu, iv = _expand_scratch_preserving_cut_bond(mol, u_id, v_id)
    if rmol is None or iu is None or iv is None:
        raise ValueError(f"Could not build RDKit graph for mass fragmentation on '{mol_name}'.")

    rbond = rmol.GetBondBetweenAtoms(iu, iv)
    if rbond is None:
        raise ValueError(f"Could not map bond ({u_id}, {v_id}) into RDKit graph.")

    parent_info = _compute_fragment_mass_and_formula(rmol)
    # Use FragmentOnBonds with addDummies=True so cleaved valence stays capped by [*] (zero extra H added!)
    frag_combined = Chem.FragmentOnBonds(rmol, [rbond.GetIdx()], addDummies=True, dummyLabels=[(1, 2)])
    frags = list(Chem.GetMolFrags(frag_combined, asMols=True, sanitizeFrags=False))
    if len(frags) < 2:
        raise ValueError(
            "Selected bond is inside a ring; cutting one ring bond does not separate two fragments. "
            "Pick an acyclic bond or exocyclic bond for mass fragmentation."
        )

    # Identify which fragment contains original atom iu (side u) vs iv (side v)
    frag_atom_tuples = list(Chem.GetMolFrags(frag_combined, asMols=False))
    info_u: Optional[Dict[str, Any]] = None
    info_v: Optional[Dict[str, Any]] = None
    for f_mol, f_indices in zip(frags, frag_atom_tuples):
        f_info = _compute_fragment_mass_and_formula(f_mol)
        if iu in f_indices:
            info_u = f_info
        elif iv in f_indices:
            info_v = f_info
    if info_u is None or info_v is None:
        info_u = _compute_fragment_mass_and_formula(frags[0])
        info_v = _compute_fragment_mass_and_formula(frags[1])

    # Geometry: draw classic ChemDraw fragmentation slash across bond midpoint + bent arrows toward both sides
    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    col_hex = normalize_hex_color(color, default="#DC2626")
    mx, my = 0.5 * (ux + vx), 0.5 * (uy + vy)
    tx, ty = dx / L, dy / L  # unit vector u -> v
    nx, ny = -ty, tx         # perpendicular unit vector

    half_slash = 0.48 * bl
    arm_len = 0.42 * bl
    # Main slash line across midpoint
    p_top = (mx + nx * half_slash, my + ny * half_slash)
    p_bot = (mx - nx * half_slash, my - ny * half_slash)
    # Bent directional tips: p_top bends toward u (-tx, -ty), p_bot bends toward v (+tx, +ty)
    tip_u = (p_top[0] - tx * arm_len, p_top[1] - ty * arm_len)
    tip_v = (p_bot[0] + tx * arm_len, p_bot[1] + ty * arm_len)

    lines: List[Dict[str, Any]] = [
        {"x0": p_top[0], "y0": p_top[1], "x1": p_bot[0], "y1": p_bot[1], "color": col_hex, "line_width": 1.25},
        {"x0": p_top[0], "y0": p_top[1], "x1": tip_u[0], "y1": tip_u[1], "color": col_hex, "line_width": 1.15},
        {"x0": p_bot[0], "y0": p_bot[1], "x1": tip_v[0], "y1": tip_v[1], "color": col_hex, "line_width": 1.15},
    ]

    # Small crisp arrowheads at tip_u and tip_v
    def _arrowhead_lines(tip: Tuple[float, float], dir_x: float, dir_y: float) -> List[Dict[str, Any]]:
        ahl = 4.2
        wing = 2.4
        bx, by = tip[0] - dir_x * ahl, tip[1] - dir_y * ahl
        px, py = -dir_y * wing, dir_x * wing
        return [
            {"x0": tip[0], "y0": tip[1], "x1": bx + px, "y1": by + py, "color": col_hex, "line_width": 1.1},
            {"x0": tip[0], "y0": tip[1], "x1": bx - px, "y1": by - py, "color": col_hex, "line_width": 1.1},
        ]

    lines.extend(_arrowhead_lines(tip_u, -tx, -ty))
    lines.extend(_arrowhead_lines(tip_v, tx, ty))

    dec = max(0, min(4, int(decimals)))

    def _fmt_label(info: Dict[str, Any]) -> str:
        val = info["molecular_weight"] if show_mw else info["exact_mass"]
        mass_s = f"{val:.{dec}f}"
        if show_formula and info.get("formula"):
            return f"{info['formula']}\n{mass_s}"
        return f"m/z {mass_s}"

    # Place fragment mass/formula labels clearly outside surrounding atoms (never colliding with nearby =O/heteroatoms)
    mol_pts = [(float(nd["x"]), float(nd["y"])) for nd in mol._nodes.values()]

    def _clear_label_pt(base_x: float, base_y: float, push_dx: float, push_dy: float) -> Tuple[float, float]:
        plen = max(1e-4, math.hypot(push_dx, push_dy))
        ux_p, uy_p = push_dx / plen, push_dy / plen
        best_pt = (base_x, base_y)
        best_d = -1.0
        for mult in (0.0, 0.35, 0.70, 1.05, 1.40):
            cx_c = base_x + ux_p * mult * bl
            cy_c = base_y + uy_p * mult * bl
            min_d = min((math.hypot(cx_c - ax, cy_c - ay) for ax, ay in mol_pts), default=2.0 * bl)
            if min_d >= 1.05 * bl:
                return (cx_c, cy_c)
            if min_d > best_d:
                best_d = min_d
                best_pt = (cx_c, cy_c)
        return best_pt

    lbl_u_pos = _clear_label_pt(
        tip_u[0] - tx * 0.55 * bl + nx * 0.55 * bl,
        tip_u[1] - ty * 0.55 * bl + ny * 0.55 * bl,
        nx - 0.35 * tx,
        ny - 0.35 * ty,
    )
    lbl_v_pos = _clear_label_pt(
        tip_v[0] + tx * 0.55 * bl - nx * 0.55 * bl,
        tip_v[1] + ty * 0.55 * bl - ny * 0.55 * bl,
        -nx + 0.35 * tx,
        -ny + 0.35 * ty,
    )
    texts = [
        make_vector_text(_fmt_label(info_u), lbl_u_pos[0], lbl_u_pos[1], size=float(label_size), color=col_hex, bold=True, auto_chem=True),
        make_vector_text(_fmt_label(info_v), lbl_v_pos[0], lbl_v_pos[1], size=float(label_size), color=col_hex, bold=True, auto_chem=True),
    ]

    item_name = str(name or f"ms_frag_{mol_name}_{uuid.uuid4().hex[:4]}")
    v_item = _VectorDrawingItem(
        lines=lines,
        texts=texts,
        name=item_name,
        semantic_role="mass_fragmentation",
        meta={"mass_fragmentation": {"mol": mol_name, "bond": [u_id, v_id]}},
    )
    register_canvas_item(wb, v_item, to_back=False)

    return {
        "ok": True,
        "name": item_name,
        "mol_name": mol_name,
        "bond": [u_id, v_id],
        "parent_formula": parent_info["formula"],
        "parent_exact_mass": parent_info["exact_mass"],
        "sum_fragment_exact_mass": round(info_u["exact_mass"] + info_v["exact_mass"], 4),
        "fragments": [
            {"side": "u", "atom": u_id, **info_u},
            {"side": "v", "atom": v_id, **info_v},
        ],
    }


# ---------------------------------------------------------------------------
# 2. Isotope Tracer Labeling (`set_isotope_label`) — Linked Directly to HRMS
# ---------------------------------------------------------------------------

def _resolve_isotope_spec(
    isotope: Union[int, str],
    current_element_z: int,
) -> Tuple[int, int, str]:
    """Resolve isotope spec like '13C', 'D', '15N', '18O', or integer mass -> (mass_num, z, display_markup)."""
    pt = Chem.GetPeriodicTable()
    if isinstance(isotope, int):
        z = max(1, int(current_element_z or 6))
        sym = pt.GetElementSymbol(z)
        if z == 1 and isotope == 2:
            return 2, 1, "D"
        if z == 1 and isotope == 3:
            return 3, 1, "T"
        return int(isotope), z, f"^{{{int(isotope)}}}{sym}"

    raw = str(isotope or "").strip()
    low = raw.lower().replace("^", "").replace("{", "").replace("}", "").replace(" ", "")
    if low in ISOTOPE_PRESETS:
        m_num, z, _, markup = ISOTOPE_PRESETS[low]
        return m_num, z, markup

    if low.isdigit():
        return _resolve_isotope_spec(int(low), current_element_z)

    m = _ISO_PARSE_RE.match(raw.replace(" ", ""))
    if m:
        m_num = int(m.group(1))
        el_raw = m.group(2)
        el_canon = el_raw[0].upper() + (el_raw[1:].lower() if len(el_raw) > 1 else "")
        z = int(pt.GetAtomicNumber(el_canon))
        if z <= 0:
            raise ValueError(f"Unknown element symbol in isotope spec '{isotope}'.")
        if z == 1 and m_num == 2:
            return 2, 1, "D"
        if z == 1 and m_num == 3:
            return 3, 1, "T"
        return m_num, z, f"^{{{m_num}}}{el_canon}"

    raise ValueError(f"Unrecognized isotope specification '{isotope}'. Examples: '13C', 'D', '15N', '18O', '14C'.")


def set_isotope_label(
    wb: Canvas,
    mol_name: str,
    atom_ref: Union[int, str, Tuple[float, float], Dict[str, Any]],
    isotope: Union[int, str] = "13C",
    *,
    color: Optional[str] = None,
    clear: bool = False,
) -> Dict[str, Any]:
    """Label an atom with a specific isotope (`13C`, `D`, `15N`, `18O`, etc.) with superscript rendering & HRMS sync."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    nid = _resolve_atom_ref(wb, item, mol, atom_ref)
    nd = mol._nodes[nid]

    if clear or str(isotope).strip().lower() in ("0", "clear", "none", ""):
        nd["isotope"] = 0
        z = int(nd.get("element", 6) or 6)
        nd["label_display"] = ""
        nd["label_spans"] = None
        if color:
            nd["color"] = normalize_hex_color(color)
        mol._stamp_recipe = None
        return {"ok": True, "mol_name": mol_name, "node_id": nid, "isotope": 0, "cleared": True}

    cur_z = int(nd.get("element", 6) or 6)
    old_lbl = str(nd.get("label_display") or "").strip()
    mass_num, z, markup = _resolve_isotope_spec(isotope, cur_z)
    # Preserve terminal implicit hydrogens (e.g. OH -> ^{18}OH, NH2 -> ^{15}NH2) when element is unchanged
    if z == cur_z and z in (7, 8, 16) and markup.startswith("^"):
        pt = Chem.GetPeriodicTable()
        sym = pt.GetElementSymbol(z)
        if old_lbl in (f"{sym}H", f"{sym}H2", f"{sym}H3"):
            markup = f"{markup}{old_lbl[len(sym):]}"
        elif old_lbl in (f"H{sym}", f"H2{sym}", f"H3{sym}"):
            markup = f"{old_lbl[:-len(sym)]}{markup}"
        elif not old_lbl:
            # Infer implicit H count from current bond order sum
            bond_sum = 0.0
            for b in mol._bonds:
                if str(b.get("b")) == nid or str(b.get("e")) == nid:
                    o_s = str(b.get("order", "1") or "1")
                    bond_sum += 1.5 if o_s == "1.5" else float(o_s) if o_s.replace(".", "", 1).isdigit() else 1.0
            def_val = {7: 3, 8: 2, 16: 2}.get(z, 0)
            imp_h = max(0, int(round(def_val - bond_sum)))
            if imp_h == 1:
                markup = f"{markup}H"
            elif imp_h > 1:
                markup = f"{markup}H_{imp_h}"
    col_hex = normalize_hex_color(color) if color else str(nd.get("color", "#000000"))

    nd["element"] = z
    nd["isotope"] = mass_num
    nd["color"] = col_hex
    nd["node_type"] = ""
    nd["label_display"] = markup
    nd["label_spans"] = parse_workbench_text(
        markup,
        default_color=col_hex,
        default_size=float(mol.label_size or 11.0),
        auto_chem=False,
    )
    mol._stamp_recipe = None

    # Compute updated isotopic exact mass & [M+H]+ HRMS right away
    rmol = _build_expanded_rdkit_from_mol(mol)
    exact_mass = None
    if rmol is not None:
        exact_mass = _compute_fragment_mass_and_formula(rmol)["exact_mass"]

    return {
        "ok": True,
        "mol_name": mol_name,
        "node_id": nid,
        "element_z": z,
        "isotope": mass_num,
        "label": markup,
        "color": col_hex,
        "updated_exact_mass": exact_mass,
    }
