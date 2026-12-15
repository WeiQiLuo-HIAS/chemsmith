"""Pluggable 3D rigid scaffold templates and bio-cartoon builders (SNFG glycans & peptide beads).

All 3D scaffolds build live editable `Mol` instances with exact stereo wedges,
dative coordination arrows, π-coordination rings, and CDXML native CrossingBonds.
All bio-cartoons emit pure-vector geometry specs for Canvas._VectorDrawingItem.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .mol import Mol
from .rich import normalize_font_name, normalize_hex_color, parse_workbench_text

# ---------------------------------------------------------------------------
# 1. Pluggable 3D Rigid Scaffold Templates (12 Top-Journal Scaffolds)
# ---------------------------------------------------------------------------


def _build_mol_from_spec(
    nodes_spec: Sequence[Tuple[str, float, float, int, Optional[str], Dict[str, Any]]],
    bonds_spec: Sequence[Tuple[str, str, str, str, Dict[str, Any]]],
    *,
    bond_length: float = 25.2,
    label_size: float = 14.0,
    decorations: Optional[Sequence[Dict[str, Any]]] = None,
    auto_crossing: bool = False,
    template_name: str = "",
) -> Mol:
    """Construct a live editable `Mol` directly from 2D/3D projected coordinates & semantic roles."""
    nodes: Dict[str, Dict[str, Any]] = {}
    role_ids: Dict[str, str] = {}
    bl = float(bond_length)

    for idx, (role, x_bl, y_bl, elem, label_txt, extra) in enumerate(nodes_spec):
        nid = f"n_{idx}"
        col = normalize_hex_color(str(extra.get("color", "#000000")))
        lsz = float(extra.get("label_size", label_size))
        spans = None
        ljust = str(extra.get("just", "") or "")
        loff = None
        if label_txt:
            spans = parse_workbench_text(str(label_txt), default_color=col, default_size=lsz, auto_chem=True)
            if not ljust:
                ljust = "Center"
            if ljust == "Center":
                loff = (0.0, 0.35 * lsz)
            elif ljust == "Right":
                loff = (0.36 * lsz, 0.35 * lsz)
            else:
                loff = (-0.36 * lsz, 0.35 * lsz)
        nodes[nid] = {
            "id": nid,
            "x": float(x_bl) * bl,
            "y": float(y_bl) * bl,
            "element": int(elem),
            "charge": int(extra.get("charge", 0)),
            "isotope": int(extra.get("isotope", 0)),
            "num_h": extra.get("num_h", 0 if elem == 6 else None),
            "radical": int(extra.get("radical", 0)),
            "color": col,
            "node_type": "Element",
            "label_just": ljust,
            "label_display": "",
            "label_spans": spans,
            "label_size": lsz,
            "label_offset": loff,
            "inner_fragment": None,
        }
        if role:
            role_ids[role] = nid

    bonds: List[Dict[str, Any]] = []
    for bi, (r1, r2, order, display, extra) in enumerate(bonds_spec):
        u = role_ids[r1]
        v = role_ids[r2]
        bonds.append(
            {
                "id": f"b_{bi}",
                "b": u,
                "e": v,
                "order": str(order),
                "display": str(display or ""),
                "double_position": str(extra.get("double_position", "")),
                "color": normalize_hex_color(str(extra.get("color", "#000000"))),
                "z": int(extra.get("z", 5)),
                "crossing_bonds": [],
                "is_markush": False,
            }
        )

    decs: List[Dict[str, Any]] = []
    for d in decorations or ():
        dc = dict(d)
        if dc.get("scale_bl", True):
            for k_xy in ("x", "y", "x1", "y1", "x2", "y2", "radius"):
                if k_xy in dc and dc[k_xy] is not None:
                    dc[k_xy] = float(dc[k_xy]) * bl
        dc.pop("scale_bl", None)
        decs.append(dc)

    m = Mol(
        nodes=nodes,
        bonds=bonds,
        decorations=decs,
        role_ids=role_ids,
        bond_length=bl,
        label_size=label_size,
    )
    if auto_crossing:
        m.bridge_gap(auto=True)
    return m


def _tpl_bcp_111(bond_length: float = 25.2, *, propellane: bool = False) -> Mol:
    """Bicyclo[1.1.1]pentane (BCP) or [1.1.1]Propellane in textbook 3D perspective with crossing gap."""
    nodes = [
        ("C1", -0.82, 0.00, 6, None, {}),
        ("C3",  0.82, 0.00, 6, None, {}),
        ("C2",  0.00, -0.78, 6, None, {}),   # top bridge
        ("C4", -0.14,  0.66, 6, None, {}),   # front-bottom bridge (bold/wedge perspective)
        ("C5",  0.22,  0.24, 6, None, {}),   # rear-middle bridge (behind front bond)
    ]
    bonds = [
        # Rear bridge first (lower Z)
        ("C1", "C5", "1", "", {"z": 2}),
        ("C5", "C3", "1", "", {"z": 2}),
        # Top bridge
        ("C1", "C2", "1", "", {"z": 5}),
        ("C2", "C3", "1", "", {"z": 5}),
        # Front-bottom bridge (elevated Z + bold perspective)
        ("C1", "C4", "1", "WedgeBegin", {"z": 9}),
        ("C4", "C3", "1", "Bold", {"z": 9}),
    ]
    if propellane:
        bonds.append(("C1", "C3", "1", "", {"z": 6}))
    return _build_mol_from_spec(nodes, bonds, bond_length=bond_length, auto_crossing=True, template_name="propellane_111" if propellane else "bcp_111")


def _tpl_bcb_110(bond_length: float = 25.2) -> Mol:
    """Bicyclo[1.1.0]butane (BCB) butterfly strained scaffold."""
    nodes = [
        ("C1", 0.00, -0.58, 6, None, {}),   # top bridgehead
        ("C3", 0.00,  0.58, 6, None, {}),   # bottom bridgehead
        ("C2", -0.86, 0.14, 6, None, {}),   # left wing
        ("C4",  0.86, 0.14, 6, None, {}),   # right wing
    ]
    bonds = [
        ("C1", "C3", "1", "", {"z": 4}),
        ("C1", "C2", "1", "", {"z": 6}),
        ("C1", "C4", "1", "", {"z": 6}),
        ("C3", "C2", "1", "Bold", {"z": 8}),
        ("C3", "C4", "1", "Bold", {"z": 8}),
    ]
    return _build_mol_from_spec(nodes, bonds, bond_length=bond_length, template_name="bcb_110")


def _tpl_bch_311(bond_length: float = 25.2) -> Mol:
    """Bicyclo[3.1.1]heptane (meta-arene bioisostere) 3D perspective."""
    nodes = [
        ("C1", -0.78, -0.15, 6, None, {}),  # left bridgehead
        ("C5",  0.78, -0.15, 6, None, {}),  # right bridgehead
        ("C2", -0.86, -1.05, 6, None, {}),  # 3-carbon upper arch
        ("C3",  0.00, -1.45, 6, None, {}),
        ("C4",  0.86, -1.05, 6, None, {}),
        ("C6", -0.08,  0.68, 6, None, {}),  # front 1-carbon bridge
        ("C7",  0.18,  0.22, 6, None, {}),  # rear 1-carbon bridge
    ]
    bonds = [
        ("C1", "C7", "1", "", {"z": 2}),
        ("C7", "C5", "1", "", {"z": 2}),
        ("C1", "C2", "1", "", {"z": 5}),
        ("C2", "C3", "1", "", {"z": 5}),
        ("C3", "C4", "1", "", {"z": 5}),
        ("C4", "C5", "1", "", {"z": 5}),
        ("C1", "C6", "1", "WedgeBegin", {"z": 9}),
        ("C6", "C5", "1", "Bold", {"z": 9}),
    ]
    return _build_mol_from_spec(nodes, bonds, bond_length=bond_length, auto_crossing=True, template_name="bch_311")


def _tpl_cubane(bond_length: float = 25.2) -> Mol:
    """3D perspective Cubane with crisp automatic CrossingBonds knockouts."""
    ox, oy = 0.44, -0.40
    nodes = [
        # Front face (lower left)
        ("C1", -0.50, -0.50, 6, None, {}),
        ("C2",  0.50, -0.50, 6, None, {}),
        ("C3",  0.50,  0.50, 6, None, {}),
        ("C4", -0.50,  0.50, 6, None, {}),
        # Rear face (shifted up-right)
        ("C5", -0.50 + ox, -0.50 + oy, 6, None, {}),
        ("C6",  0.50 + ox, -0.50 + oy, 6, None, {}),
        ("C7",  0.50 + ox,  0.50 + oy, 6, None, {}),
        ("C8", -0.50 + ox,  0.50 + oy, 6, None, {}),
    ]
    bonds = [
        # Rear edges (low Z so front edges cut clean gaps across them!)
        ("C5", "C8", "1", "", {"z": 2}),
        ("C8", "C7", "1", "", {"z": 2}),
        ("C4", "C8", "1", "", {"z": 2}),
        # Mid edges
        ("C5", "C6", "1", "", {"z": 5}),
        ("C6", "C7", "1", "", {"z": 5}),
        ("C1", "C5", "1", "", {"z": 6}),
        ("C2", "C6", "1", "", {"z": 6}),
        ("C3", "C7", "1", "", {"z": 6}),
        # Front face (high Z)
        ("C1", "C2", "1", "", {"z": 10}),
        ("C2", "C3", "1", "", {"z": 10}),
        ("C3", "C4", "1", "", {"z": 10}),
        ("C4", "C1", "1", "", {"z": 10}),
    ]
    return _build_mol_from_spec(nodes, bonds, bond_length=bond_length, auto_crossing=True, template_name="cubane")


def _tpl_octahedral_photocatalyst(kind: str, bond_length: float = 25.2) -> Mol:
    """Octahedral Ir(ppy)2(bpy)+, fac-Ir(ppy)3, or Ru(bpy)3 2+ photocatalyst in crisp textbook projection."""
    metal = "Ru" if kind == "ru_bpy3" else "Ir"
    charge_txt = "2+" if kind == "ru_bpy3" else ("+" if kind == "ir_ppy2_bpy" else "")
    m_col = "#1D4ED8" if kind == "ir_ppy2_bpy" else ("#B45309" if kind == "ru_bpy3" else "#0F766E")
    lsz_m = min(12.5, 0.54 * float(bond_length))

    # Well-spaced octahedral metal-ligand bonds (~1.30 BL) so dative arrows & wedges have crisp visible shafts
    nodes: List[Tuple[str, float, float, int, Optional[str], Dict[str, Any]]] = [
        ("M", 0.0, 0.0, 77 if metal == "Ir" else 44, metal, {"color": m_col, "label_size": lsz_m}),
        # Wing 1 (top-left chelate: axial-up N1 + eq-left-up L1)
        ("N1", -0.32, -1.32, 7, "N", {"color": "#1E3A8A", "label_size": lsz_m}),
        ("L1", -1.32, -0.46, 7 if kind == "ru_bpy3" else 6, "N" if kind == "ru_bpy3" else None, {"color": "#1E3A8A" if kind == "ru_bpy3" else "#000000", "label_size": lsz_m}),
        ("W1a", -1.38, -1.56, 6, None, {}),
        ("W1b", -2.20, -1.20, 6, None, {}),
        ("W1c", -2.14, -0.24, 6, None, {}),
        ("W1d", -1.04, -2.22, 6, None, {}),
        ("W1e", -0.10, -2.44, 6, None, {}),
        ("W1f",  0.34, -1.88, 6, None, {}),
        # Wing 2 (bottom-left chelate: axial-down N2 + eq-left-down L2)
        ("N2", -0.32,  1.32, 7, "N", {"color": "#1E3A8A", "label_size": lsz_m}),
        ("L2", -1.32,  0.46, 7 if kind == "ru_bpy3" else 6, "N" if kind == "ru_bpy3" else None, {"color": "#1E3A8A" if kind == "ru_bpy3" else "#000000", "label_size": lsz_m}),
        ("W2a", -1.38,  1.56, 6, None, {}),
        ("W2b", -2.20,  1.20, 6, None, {}),
        ("W2c", -2.14,  0.24, 6, None, {}),
        ("W2d", -1.04,  2.22, 6, None, {}),
        ("W2e", -0.10,  2.44, 6, None, {}),
        ("W2f",  0.34,  1.88, 6, None, {}),
        # Wing 3 (right equatorial chelate: bpy or 3rd ppy)
        ("N3",  1.28, -0.58, 7, "N", {"color": "#1E3A8A", "label_size": lsz_m}),
        ("L3",  1.28,  0.58, 6 if kind == "ir_ppy3" else 7, None if kind == "ir_ppy3" else "N", {"color": "#000000" if kind == "ir_ppy3" else "#1E3A8A", "label_size": lsz_m}),
        ("W3a",  2.14, -0.38, 6, None, {}),
        ("W3b",  2.14,  0.38, 6, None, {}),
        ("W3c",  2.86, -0.86, 6, None, {}),
        ("W3d",  2.72, -1.72, 6, None, {}),
        ("W3e",  1.86, -1.86, 6, None, {}),
        ("W3f",  1.18, -1.30, 6, None, {}),
        ("W3g",  2.86,  0.86, 6, None, {}),
        ("W3h",  2.72,  1.72, 6, None, {}),
        ("W3i",  1.86,  1.86, 6, None, {}),
        ("W3j",  1.18,  1.30, 6, None, {}),
    ]
    bonds: List[Tuple[str, str, str, str, Dict[str, Any]]] = [
        ("N1", "M", "dative", "Dative", {"color": m_col, "z": 8}),
        ("N2", "M", "dative", "Dative", {"color": m_col, "z": 8}),
        ("N3", "M", "dative", "Dative", {"color": m_col, "z": 9}),
        ("L1", "M", "1", "WedgedHashBegin", {"z": 4}),
        ("L2", "M", "1", "WedgeBegin", {"z": 9}),
        ("L3", "M", "dative" if kind != "ir_ppy3" else "1", "Dative" if kind != "ir_ppy3" else "WedgeBegin", {"color": m_col if kind != "ir_ppy3" else "#000000", "z": 9}),
        ("N1", "W1a", "1", "", {}), ("W1a", "L1", "1", "", {}),
        ("L1", "W1c", "2", "", {}), ("W1c", "W1b", "1", "", {}), ("W1b", "W1a", "2", "", {}),
        ("W1a", "W1d", "1", "", {}), ("W1d", "W1e", "2", "", {}), ("W1e", "W1f", "1", "", {}), ("W1f", "N1", "2", "", {}),
        ("N2", "W2a", "1", "", {}), ("W2a", "L2", "1", "", {}),
        ("L2", "W2c", "2", "", {}), ("W2c", "W2b", "1", "", {}), ("W2b", "W2a", "2", "", {}),
        ("W2a", "W2d", "1", "", {}), ("W2d", "W2e", "2", "", {}), ("W2e", "W2f", "1", "", {}), ("W2f", "N2", "2", "", {}),
        ("N3", "W3a", "1", "", {}), ("W3a", "W3b", "1", "", {}), ("W3b", "L3", "1", "", {}),
        ("W3a", "W3c", "2", "", {}), ("W3c", "W3d", "1", "", {}), ("W3d", "W3e", "2", "", {}), ("W3e", "W3f", "1", "", {}), ("W3f", "N3", "2", "", {}),
        ("W3b", "W3g", "2", "", {}), ("W3g", "W3h", "1", "", {}), ("W3h", "W3i", "2", "", {}), ("W3i", "W3j", "1", "", {}), ("W3j", "L3", "2", "", {}),
    ]
    decs: List[Dict[str, Any]] = []
    if charge_txt:
        decs.append({"kind": "text_symbol", "x": 3.05, "y": -2.10, "text": charge_txt, "just": "Left", "size": 11.5, "bold": True, "color": m_col, "scale_bl": True})
    return _build_mol_from_spec(nodes, bonds, bond_length=bond_length, decorations=decs, auto_crossing=True, template_name=kind)


def _tpl_rh2_paddlewheel(bond_length: float = 25.2) -> Mol:
    """Dirhodium(II) tetracarboxylate paddlewheel complex Rh2(O2CR)4 with spacious perspective bridges."""
    m_col = "#0F766E"
    lsz_m = min(12.0, 0.52 * float(bond_length))
    nodes = [
        ("Rh1", 0.0, -0.92, 45, "Rh", {"color": m_col, "label_size": lsz_m}),
        ("Rh2", 0.0,  0.92, 45, "Rh", {"color": m_col, "label_size": lsz_m}),
        # Left equatorial carboxylate bridge
        ("OL1", -1.58, -0.98, 8, "O", {"label_size": lsz_m}),
        ("OL2", -1.58,  0.98, 8, "O", {"label_size": lsz_m}),
        ("CL",  -2.25,  0.00, 6, None, {}),
        ("RL",  -3.10,  0.00, 6, "R", {"just": "Right", "label_size": lsz_m}),
        # Right equatorial carboxylate bridge
        ("OR1",  1.58, -0.98, 8, "O", {"label_size": lsz_m}),
        ("OR2",  1.58,  0.98, 8, "O", {"label_size": lsz_m}),
        ("CR",   2.25,  0.00, 6, None, {}),
        ("RR",   3.10,  0.00, 6, "R", {"just": "Left", "label_size": lsz_m}),
        # Front-skewed carboxylate bridge (pushed clearly right-forward)
        ("OF1",  0.74, -0.46, 8, "O", {"label_size": lsz_m}),
        ("OF2",  0.74,  1.52, 8, "O", {"label_size": lsz_m}),
        ("CF",   1.18,  0.53, 6, None, {}),
        # Rear-skewed carboxylate bridge (pushed clearly left-back)
        ("OB1", -0.74, -1.52, 8, "O", {"label_size": lsz_m}),
        ("OB2", -0.74,  0.46, 8, "O", {"label_size": lsz_m}),
        ("CB",  -1.18, -0.53, 6, None, {}),
    ]
    bonds = [
        ("Rh1", "OB1", "1", "WedgedHashBegin", {"z": 2}),
        ("Rh2", "OB2", "1", "WedgedHashBegin", {"z": 2}),
        ("OB1", "CB", "1", "", {"z": 2}),
        ("OB2", "CB", "2", "", {"z": 2}),
        ("Rh1", "Rh2", "1", "", {"color": m_col, "z": 5}),
        ("Rh1", "OL1", "1", "", {"z": 5}),
        ("Rh2", "OL2", "1", "", {"z": 5}),
        ("OL1", "CL", "2", "", {"z": 5}),
        ("OL2", "CL", "1", "", {"z": 5}),
        ("CL", "RL", "1", "", {"z": 5}),
        ("Rh1", "OR1", "1", "", {"z": 5}),
        ("Rh2", "OR2", "1", "", {"z": 5}),
        ("OR1", "CR", "2", "", {"z": 5}),
        ("OR2", "CR", "1", "", {"z": 5}),
        ("CR", "RR", "1", "", {"z": 5}),
        ("Rh1", "OF1", "1", "WedgeBegin", {"z": 9}),
        ("Rh2", "OF2", "1", "WedgeBegin", {"z": 9}),
        ("OF1", "CF", "1", "", {"z": 9}),
        ("OF2", "CF", "2", "", {"z": 9}),
    ]
    return _build_mol_from_spec(nodes, bonds, bond_length=bond_length, auto_crossing=True, template_name="rh2_paddlewheel")


def _tpl_metalloporphyrin(bond_length: float = 25.2) -> Mol:
    """3D tilted perspective metalloporphyrin M(Por) with bold front rim and axial coordination site."""
    m_col = "#B91C1C"
    lsz_m = min(12.5, 0.54 * float(bond_length))
    nodes = [
        ("M",  0.00,  0.00, 26, "Fe", {"color": m_col, "label_size": lsz_m}),
        ("N1", -1.24, -0.46, 7, "N", {"color": "#1E3A8A", "label_size": lsz_m}),
        ("N2",  1.24, -0.46, 7, "N", {"color": "#1E3A8A", "label_size": lsz_m}),
        ("N3",  1.24,  0.48, 7, "N", {"color": "#1E3A8A", "label_size": lsz_m}),
        ("N4", -1.24,  0.48, 7, "N", {"color": "#1E3A8A", "label_size": lsz_m}),
        ("M_top",   0.00, -1.04, 6, None, {}),
        ("M_right", 2.62,  0.00, 6, None, {}),
        ("M_bot",   0.00,  1.12, 6, None, {}),
        ("M_left", -2.62,  0.00, 6, None, {}),
        ("P1a", -1.96, -0.90, 6, None, {}), ("P1b", -0.92, -1.08, 6, None, {}),
        ("P2a",  0.92, -1.08, 6, None, {}), ("P2b",  1.96, -0.90, 6, None, {}),
        ("P3a",  2.04,  0.96, 6, None, {}), ("P3b",  0.96,  1.16, 6, None, {}),
        ("P4a", -0.96,  1.16, 6, None, {}), ("P4b", -2.04,  0.96, 6, None, {}),
    ]
    bonds = [
        ("N1", "M", "1", "WedgedHashBegin", {"color": m_col, "z": 3}),
        ("N2", "M", "1", "WedgedHashBegin", {"color": m_col, "z": 3}),
        ("N3", "M", "1", "WedgeBegin", {"color": m_col, "z": 8}),
        ("N4", "M", "1", "WedgeBegin", {"color": m_col, "z": 8}),
        ("M_left", "P1a", "1", "", {"z": 4}), ("P1a", "P1b", "2", "", {"z": 4}), ("P1b", "M_top", "1", "", {"z": 4}),
        ("M_top", "P2a", "2", "", {"z": 4}), ("P2a", "P2b", "1", "", {"z": 4}), ("P2b", "M_right", "2", "", {"z": 4}),
        ("N1", "P1a", "1", "", {"z": 4}), ("N1", "P1b", "1", "", {"z": 4}),
        ("N2", "P2a", "1", "", {"z": 4}), ("N2", "P2b", "1", "", {"z": 4}),
        ("M_right", "P3a", "1", "WedgeBegin", {"z": 9}), ("P3a", "P3b", "1", "Bold", {"z": 10}), ("P3b", "M_bot", "1", "Bold", {"z": 10}),
        ("M_bot", "P4a", "1", "Bold", {"z": 10}), ("P4a", "P4b", "1", "Bold", {"z": 10}), ("P4b", "M_left", "1", "WedgeEnd", {"z": 9}),
        ("N3", "P3a", "1", "", {"z": 7}), ("N3", "P3b", "1", "", {"z": 7}),
        ("N4", "P4a", "1", "", {"z": 7}), ("N4", "P4b", "1", "", {"z": 7}),
    ]
    return _build_mol_from_spec(nodes, bonds, bond_length=bond_length, template_name="metalloporphyrin")


def _tpl_cp2ticl2(bond_length: float = 25.2) -> Mol:
    """Bent metallocene Cp2TiCl2 with two tilted η5-Cp rings and crisp wedge/hash Cl ligands."""
    m_col = "#1D4ED8"
    lsz_m = min(12.5, 0.54 * float(bond_length))
    nodes = [
        ("Ti",  0.00,  0.00, 22, "Ti", {"color": m_col, "label_size": lsz_m}),
        ("Cl1", 1.38, -0.82, 17, "Cl", {"color": "#15803D", "just": "Left", "label_size": lsz_m}),
        ("Cl2", 1.38,  0.82, 17, "Cl", {"color": "#15803D", "just": "Left", "label_size": lsz_m}),
        ("U1", -1.86, -1.04, 6, None, {}),
        ("U2", -1.04, -1.56, 6, None, {}),
        ("U3", -0.24, -1.44, 6, None, {}),
        ("U4", -0.60, -0.88, 6, None, {}),
        ("U5", -1.56, -0.66, 6, None, {}),
        ("D1", -1.86,  1.04, 6, None, {}),
        ("D2", -1.56,  0.66, 6, None, {}),
        ("D3", -0.60,  0.88, 6, None, {}),
        ("D4", -0.24,  1.44, 6, None, {}),
        ("D5", -1.04,  1.56, 6, None, {}),
    ]
    bonds = [
        ("Ti", "Cl1", "1", "WedgedHashBegin", {"z": 4}),
        ("Ti", "Cl2", "1", "WedgeBegin", {"z": 9}),
        ("U1", "U2", "1", "", {"z": 5}), ("U2", "U3", "1", "", {"z": 5}),
        ("U3", "U4", "1", "", {"z": 7}), ("U4", "U5", "1", "Bold", {"z": 9}), ("U5", "U1", "1", "", {"z": 7}),
        ("D1", "D2", "1", "", {"z": 5}), ("D2", "D3", "1", "", {"z": 5}),
        ("D3", "D4", "1", "", {"z": 7}), ("D4", "D5", "1", "Bold", {"z": 9}), ("D5", "D1", "1", "", {"z": 7}),
    ]
    m = _build_mol_from_spec(nodes, bonds, bond_length=bond_length, template_name="cp2ticl2")
    m.pi_bond("Ti", ["U1", "U2", "U3", "U4", "U5"], kind="eta5", color=m_col, ring_circle=True)
    m.pi_bond("Ti", ["D1", "D2", "D3", "D4", "D5"], kind="eta5", color=m_col, ring_circle=True)
    return m


def _tpl_w10o32(bond_length: float = 25.2) -> Mol:
    """Decatungstate [W10O32]4- (TBADT) iconic polyoxometalate double-pyramid cage skeleton."""
    w_col = "#1E3A8A"
    o_col = "#DC2626"
    lsz_w = min(10.5, 0.46 * float(bond_length))
    nodes = [
        ("W_top", 0.00, -2.35, 74, "W", {"color": w_col, "label_size": lsz_w}),
        ("W_bot", 0.00,  2.35, 74, "W", {"color": w_col, "label_size": lsz_w}),
        ("WU1", -1.48, -1.06, 74, "W", {"color": w_col, "label_size": lsz_w}),
        ("WU2", -0.48, -0.72, 74, "W", {"color": w_col, "label_size": lsz_w}),
        ("WU3",  1.48, -1.06, 74, "W", {"color": w_col, "label_size": lsz_w}),
        ("WU4",  0.48, -1.42, 74, "W", {"color": w_col, "label_size": lsz_w}),
        ("WD1", -1.48,  1.06, 74, "W", {"color": w_col, "label_size": lsz_w}),
        ("WD2", -0.48,  1.42, 74, "W", {"color": w_col, "label_size": lsz_w}),
        ("WD3",  1.48,  1.06, 74, "W", {"color": w_col, "label_size": lsz_w}),
        ("WD4",  0.48,  0.72, 74, "W", {"color": w_col, "label_size": lsz_w}),
        ("OB1", -1.48,  0.00, 8, "O", {"color": o_col, "label_size": lsz_w}),
        ("OB2", -0.48,  0.34, 8, "O", {"color": o_col, "label_size": lsz_w}),
        ("OB3",  1.48,  0.00, 8, "O", {"color": o_col, "label_size": lsz_w}),
        ("OB4",  0.48, -0.34, 8, "O", {"color": o_col, "label_size": lsz_w}),
    ]
    bonds = [
        ("W_top", "WU4", "1", "", {"z": 2}), ("WU4", "OB4", "1", "", {"z": 2}), ("OB4", "WD4", "1", "", {"z": 2}), ("WD4", "W_bot", "1", "", {"z": 2}),
        ("WU1", "WU4", "1", "", {"z": 3}), ("WU4", "WU3", "1", "", {"z": 3}),
        ("WD1", "WD4", "1", "", {"z": 3}), ("WD4", "WD3", "1", "", {"z": 3}),
        ("W_top", "WU1", "1", "", {"z": 5}), ("W_top", "WU3", "1", "", {"z": 5}),
        ("WU1", "OB1", "1", "", {"z": 5}), ("OB1", "WD1", "1", "", {"z": 5}),
        ("WU3", "OB3", "1", "", {"z": 5}), ("OB3", "WD3", "1", "", {"z": 5}),
        ("WD1", "W_bot", "1", "", {"z": 5}), ("WD3", "W_bot", "1", "", {"z": 5}),
        ("W_top", "WU2", "1", "", {"z": 9}),
        ("WU1", "WU2", "1", "", {"z": 9}), ("WU2", "WU3", "1", "", {"z": 9}),
        ("WU2", "OB2", "1", "", {"z": 10}), ("OB2", "WD2", "1", "", {"z": 10}),
        ("WD1", "WD2", "1", "", {"z": 9}), ("WD2", "WD3", "1", "", {"z": 9}),
        ("WD2", "W_bot", "1", "", {"z": 9}),
    ]
    decs = [
        {"kind": "text_symbol", "x": 1.82, "y": -2.18, "text": "4−", "just": "Left", "size": 11.0, "bold": True, "color": w_col, "scale_bl": True},
    ]
    return _build_mol_from_spec(nodes, bonds, bond_length=bond_length, decorations=decs, auto_crossing=True, template_name="w10o32")


RIGID_3D_BUILDERS: Dict[str, Any] = {
    "bcp_111": lambda bl=25.2: _tpl_bcp_111(bl, propellane=False),
    "bcp": lambda bl=25.2: _tpl_bcp_111(bl, propellane=False),
    "bicyclo_111_pentane": lambda bl=25.2: _tpl_bcp_111(bl, propellane=False),
    "propellane_111": lambda bl=25.2: _tpl_bcp_111(bl, propellane=True),
    "propellane": lambda bl=25.2: _tpl_bcp_111(bl, propellane=True),
    "bcb_110": lambda bl=25.2: _tpl_bcb_110(bl),
    "bcb": lambda bl=25.2: _tpl_bcb_110(bl),
    "bch_311": lambda bl=25.2: _tpl_bch_311(bl),
    "bch": lambda bl=25.2: _tpl_bch_311(bl),
    "cubane": lambda bl=25.2: _tpl_cubane(bl),
    "ir_ppy2_bpy": lambda bl=25.2: _tpl_octahedral_photocatalyst("ir_ppy2_bpy", bl),
    "ir_ppy3": lambda bl=25.2: _tpl_octahedral_photocatalyst("ir_ppy3", bl),
    "ru_bpy3": lambda bl=25.2: _tpl_octahedral_photocatalyst("ru_bpy3", bl),
    "rh2_paddlewheel": lambda bl=25.2: _tpl_rh2_paddlewheel(bl),
    "rh2_oac4": lambda bl=25.2: _tpl_rh2_paddlewheel(bl),
    "metalloporphyrin": lambda bl=25.2: _tpl_metalloporphyrin(bl),
    "porphyrin_3d": lambda bl=25.2: _tpl_metalloporphyrin(bl),
    "cp2ticl2": lambda bl=25.2: _tpl_cp2ticl2(bl),
    "metallocene": lambda bl=25.2: _tpl_cp2ticl2(bl),
    "w10o32": lambda bl=25.2: _tpl_w10o32(bl),
    "tbadt": lambda bl=25.2: _tpl_w10o32(bl),
}

RIGID_3D_CANONICAL_NAMES: Tuple[str, ...] = (
    "ir_ppy2_bpy",
    "ir_ppy3",
    "ru_bpy3",
    "rh2_paddlewheel",
    "metalloporphyrin",
    "cp2ticl2",
    "w10o32",
    "bcp_111",
    "propellane_111",
    "bcb_110",
    "bch_311",
    "cubane",
)


def build_rigid_3d_template(name: str, *, bond_length: float = 25.2) -> Optional[Mol]:
    """Return a live editable 3D rigid scaffold `Mol` for `name`, or None if not in this pack."""
    key = str(name or "").strip().lower().replace("-", "_").replace(" ", "_")
    fn = RIGID_3D_BUILDERS.get(key)
    if fn is None:
        return None
    return fn(float(bond_length))


# ---------------------------------------------------------------------------
# 2. SNFG Glycan Cartoon Chain Builder (Official NCBI/SNFG Symbols & Colors)
# ---------------------------------------------------------------------------

SNFG_MONOSACCHARIDES: Dict[str, Tuple[str, str]] = {
    # canonical_name_lower: (shape, hex_fill)
    "glc": ("circle", "#0072BC"),
    "gal": ("circle", "#FFD400"),
    "man": ("circle", "#00A651"),
    "glcnac": ("square", "#0072BC"),
    "galnac": ("square", "#FFD400"),
    "mannac": ("square", "#00A651"),
    "fuc": ("triangle", "#ED1C24"),
    "rha": ("triangle", "#00A651"),
    "qui": ("triangle", "#0072BC"),
    "xyl": ("star", "#F47920"),
    "neu5ac": ("diamond", "#A54399"),
    "sia": ("diamond", "#A54399"),
    "neu5gc": ("diamond", "#8FCCE9"),
    "kdn": ("diamond", "#00A651"),
    "glca": ("diamond_split", "#0072BC"),
    "gala": ("diamond_split", "#FFD400"),
    "idoa": ("diamond_split", "#A17A4D"),
    "glcn": ("square_split", "#0072BC"),
    "galn": ("square_split", "#FFD400"),
}


def _emit_snfg_symbol(
    sugar_name: str,
    cx: float,
    cy: float,
    r: float,
    *,
    rects: List[Dict[str, Any]],
    ovals: List[Dict[str, Any]],
    polygons: List[Dict[str, Any]],
    override_color: Optional[str] = None,
) -> None:
    key = str(sugar_name or "glc").strip().lower().replace("-", "").replace("_", "")
    shape, default_col = SNFG_MONOSACCHARIDES.get(key, ("circle", "#94A3B8"))
    fill_c = normalize_hex_color(override_color) if override_color else default_col
    bdr = "#111827"
    lw = 1.2

    if shape == "circle":
        ovals.append({"cx": cx, "cy": cy, "rx": r, "ry": r, "fill": fill_c, "stroke": bdr, "line_width": lw, "layer": "foreground"})
    elif shape == "square":
        rects.append({"x0": cx - r, "y0": cy - r, "x1": cx + r, "y1": cy + r, "fill": fill_c, "stroke": bdr, "line_width": lw, "rounded": False, "layer": "foreground"})
    elif shape == "square_split":
        rects.append({"x0": cx - r, "y0": cy - r, "x1": cx + r, "y1": cy + r, "fill": "#FFFFFF", "stroke": bdr, "line_width": lw, "rounded": False, "layer": "foreground"})
        polygons.append({"points": [(cx - r, cy - r), (cx + r, cy - r), (cx + r, cy + r)], "fill": fill_c, "stroke": bdr, "line_width": 0.9, "closed": True, "layer": "foreground"})
    elif shape == "triangle":
        pts = [(cx, cy - 1.12 * r), (cx + 1.08 * r, cy + 0.86 * r), (cx - 1.08 * r, cy + 0.86 * r)]
        polygons.append({"points": pts, "fill": fill_c, "stroke": bdr, "line_width": lw, "closed": True, "layer": "foreground"})
    elif shape == "diamond":
        pts = [(cx, cy - 1.15 * r), (cx + 1.15 * r, cy), (cx, cy + 1.15 * r), (cx - 1.15 * r, cy)]
        polygons.append({"points": pts, "fill": fill_c, "stroke": bdr, "line_width": lw, "closed": True, "layer": "foreground"})
    elif shape == "diamond_split":
        top_pts = [(cx, cy - 1.15 * r), (cx + 1.15 * r, cy), (cx - 1.15 * r, cy)]
        bot_pts = [(cx - 1.15 * r, cy), (cx + 1.15 * r, cy), (cx, cy + 1.15 * r)]
        polygons.append({"points": top_pts, "fill": fill_c, "stroke": bdr, "line_width": lw, "closed": True, "layer": "foreground"})
        polygons.append({"points": bot_pts, "fill": "#FFFFFF", "stroke": bdr, "line_width": lw, "closed": True, "layer": "foreground"})
    elif shape == "star":
        pts_s: List[Tuple[float, float]] = []
        for k_s in range(10):
            ang = math.radians(-90.0 + k_s * 36.0)
            rk = 1.18 * r if k_s % 2 == 0 else 0.52 * r
            pts_s.append((cx + rk * math.cos(ang), cy + rk * math.sin(ang)))
        polygons.append({"points": pts_s, "fill": fill_c, "stroke": bdr, "line_width": lw, "closed": True, "layer": "foreground"})


def build_snfg_chain_spec(
    chain: Union[Sequence[Any], Dict[str, Any]],
    *,
    direction: str = "rtl",
    step_x: float = 44.0,
    step_y: float = 38.0,
    symbol_radius: float = 10.5,
    show_labels: bool = False,
    reducing_end_label: Optional[str] = None,
    reducing_end_mol: Optional[Mol] = None,
    link_size: float = 8.5,
    font_family: Optional[str] = None,
) -> Dict[str, Any]:
    """Build an official SNFG glycan cartoon (linear or branched N/O-glycan tree)."""
    rects: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    lines: List[Dict[str, Any]] = []
    texts: List[Dict[str, Any]] = []
    mols: List[Mol] = []

    r = float(symbol_radius)
    dx_dir = -float(step_x) if str(direction or "rtl").strip().lower() in ("rtl", "left") else float(step_x)

    # Convert linear list into nested tree (root = reducing end)
    def _to_tree(raw: Any) -> Dict[str, Any]:
        if isinstance(raw, dict):
            return raw
        if isinstance(raw, (list, tuple)):
            # Expect non-reducing -> reducing OR reducing -> non-reducing; list of items:
            # e.g. ["Neu5Ac", ("α2-6", "Gal"), ("β1-4", "GlcNAc")] -> reverse so root is last when rtl
            seq = list(raw)
            if not seq:
                raise ValueError("SNFG chain cannot be empty.")
            if str(direction or "rtl").strip().lower() in ("rtl", "left"):
                # Rightmost element is reducing end (root); link labels sit on the bond going to parent
                # Normalize items into (sugar, link_to_right_parent)
                items_p: List[Tuple[str, str]] = []
                for elem in seq:
                    if isinstance(elem, (list, tuple)) and len(elem) >= 2:
                        items_p.append((str(elem[1]), str(elem[0])))
                    elif isinstance(elem, dict):
                        items_p.append((str(elem.get("sugar", "Glc")), str(elem.get("link", ""))))
                    else:
                        items_p.append((str(elem), ""))
                # Build from rightmost root leftward
                cur: Dict[str, Any] = {"sugar": items_p[-1][0], "children": []}
                prev_link = items_p[-1][1]
                for s_name, s_link in reversed(items_p[:-1]):
                    child_node: Dict[str, Any] = {"sugar": s_name, "link": prev_link, "children": []}
                    cur["children"] = [child_node]
                    cur = child_node
                    prev_link = s_link
                # Rebuild cleanly from root
                root_n: Dict[str, Any] = {"sugar": items_p[-1][0], "children": []}
                ptr = root_n
                for idx_i in range(len(items_p) - 2, -1, -1):
                    lk = items_p[idx_i + 1][1] or items_p[idx_i][1]
                    ch = {"sugar": items_p[idx_i][0], "link": lk, "children": []}
                    ptr["children"] = [ch]
                    ptr = ch
                return root_n
            else:
                items_p = []
                for elem in seq:
                    if isinstance(elem, (list, tuple)) and len(elem) >= 2:
                        items_p.append((str(elem[1]), str(elem[0])))
                    elif isinstance(elem, dict):
                        items_p.append((str(elem.get("sugar", "Glc")), str(elem.get("link", ""))))
                    else:
                        items_p.append((str(elem), ""))
                root_n = {"sugar": items_p[0][0], "children": []}
                ptr = root_n
                for s_name, s_link in items_p[1:]:
                    ch = {"sugar": s_name, "link": s_link, "children": []}
                    ptr["children"] = [ch]
                    ptr = ch
                return root_n
        raise ValueError(f"Unsupported SNFG chain input: {raw!r}")

    tree = _to_tree(chain)

    def _layout_node(nd: Dict[str, Any], x: float, y: float) -> None:
        s_name = str(nd.get("sugar") or nd.get("name") or "Glc")
        children = list(nd.get("children") or [])
        # Separate vertical side branches (e.g. core α1-6 Fuc) from forward main branches
        fwd_children = [c for c in children if str(c.get("branch_dir", "")).strip().lower() not in ("up", "down")]
        side_children = [c for c in children if str(c.get("branch_dir", "")).strip().lower() in ("up", "down")]

        n_fwd = len(fwd_children)
        for ci, ch in enumerate(fwd_children):
            cy_off = (ci - 0.5 * (n_fwd - 1)) * float(step_y) if n_fwd > 1 else 0.0
            cx_c = x + dx_dir
            cy_c = y + cy_off
            lines.append({"x0": x, "y0": y, "x1": cx_c, "y1": cy_c, "color": "#111827", "line_width": 1.45})
            lk_txt = str(ch.get("link") or "").strip()
            if lk_txt:
                mx, my = 0.5 * (x + cx_c), 0.5 * (y + cy_c)
                texts.append(
                    {
                        "content": lk_txt,
                        "x": mx,
                        "y": my - 5.5,
                        "just": "Center",
                        "size": float(link_size),
                        "color": "#334155",
                        "bold": False,
                        "italic": False,
                        "font_family": normalize_font_name(font_family),
                        "auto_chem": False,
                    }
                )
            _layout_node(ch, cx_c, cy_c)

        for ch in side_children:
            bdir = str(ch.get("branch_dir", "down")).strip().lower()
            cy_c = y + (float(step_y) if bdir == "down" else -float(step_y))
            cx_c = x
            lines.append({"x0": x, "y0": y, "x1": cx_c, "y1": cy_c, "color": "#111827", "line_width": 1.45})
            lk_txt = str(ch.get("link") or "").strip()
            if lk_txt:
                texts.append(
                    {
                        "content": lk_txt,
                        "x": x + 6.0,
                        "y": 0.5 * (y + cy_c) + 0.34 * float(link_size),
                        "just": "Left",
                        "size": float(link_size),
                        "color": "#334155",
                        "bold": False,
                        "italic": False,
                        "font_family": normalize_font_name(font_family),
                        "auto_chem": False,
                    }
                )
            _layout_node(ch, cx_c, cy_c)

        _emit_snfg_symbol(s_name, x, y, r, rects=rects, ovals=ovals, polygons=polygons, override_color=nd.get("color"))
        if show_labels or nd.get("label"):
            lbl_s = str(nd.get("label") or s_name)
            texts.append(
                {
                    "content": lbl_s,
                    "x": x,
                    "y": y + r + 10.5,
                    "just": "Center",
                    "size": max(8.0, float(link_size)),
                    "color": "#1E293B",
                    "bold": False,
                    "italic": False,
                    "font_family": normalize_font_name(font_family),
                    "auto_chem": False,
                }
            )

    _layout_node(tree, 0.0, 0.0)

    # Optional reducing-end linkage to text (e.g. '—Asn') or live Mol structure
    end_dir = 1.0 if dx_dir < 0 else -1.0
    if reducing_end_mol is not None and isinstance(reducing_end_mol, Mol):
        mc = reducing_end_mol.clone()
        mb = mc.visual_bbox()
        stub_end = end_dir * (r + 18.0)
        lines.append({"x0": end_dir * r, "y0": 0.0, "x1": stub_end, "y1": 0.0, "color": "#111827", "line_width": 1.45})
        if end_dir > 0:
            mc._translate(stub_end + 4.0 - mb[0], -0.5 * (mb[1] + mb[3]))
        else:
            mc._translate(stub_end - 4.0 - mb[2], -0.5 * (mb[1] + mb[3]))
        mols.append(mc)
    elif reducing_end_label and str(reducing_end_label).strip():
        stub_end = end_dir * (r + 16.0)
        lines.append({"x0": end_dir * r, "y0": 0.0, "x1": stub_end, "y1": 0.0, "color": "#111827", "line_width": 1.45})
        texts.append(
            {
                "content": str(reducing_end_label).strip(),
                "x": stub_end + end_dir * 4.0,
                "y": 0.34 * 10.0,
                "just": "Left" if end_dir > 0 else "Right",
                "size": 10.0,
                "color": "#0F172A",
                "bold": True,
                "italic": False,
                "font_family": normalize_font_name(font_family),
                "auto_chem": True,
            }
        )

    return {
        "rects": rects,
        "ovals": ovals,
        "polygons": polygons,
        "curves": [],
        "lines": lines,
        "arrows": [],
        "texts": texts,
        "mols": mols,
    }


# ---------------------------------------------------------------------------
# 3. Peptide / Protein Bead-on-a-String Builder (with Disulfides & Side-Chain Mols)
# ---------------------------------------------------------------------------

_AA_CLASS_COLORS: Dict[str, Tuple[str, str]] = {
    # code: (fill_hex, text_hex)
    "K": ("#DBEAFE", "#1E3A8A"), "R": ("#DBEAFE", "#1E3A8A"), "H": ("#E0E7FF", "#3730A3"),
    "D": ("#FEE2E2", "#991B1B"), "E": ("#FEE2E2", "#991B1B"),
    "C": ("#FEF3C7", "#92400E"), "M": ("#FEF9C3", "#854D0E"),
    "S": ("#DCFCE7", "#166534"), "T": ("#DCFCE7", "#166534"), "N": ("#D1FAE5", "#065F46"), "Q": ("#D1FAE5", "#065F46"),
    "F": ("#F3E8FF", "#6B21A8"), "Y": ("#F3E8FF", "#6B21A8"), "W": ("#EDE9FE", "#5B21B6"),
    "P": ("#FFEDD5", "#9A3412"),
}


def build_peptide_beads_spec(
    sequence: Union[str, Sequence[Any]],
    *,
    spacing: float = 34.0,
    radius: float = 12.0,
    shape: str = "sphere",
    n_term: Optional[str] = "H2N",
    c_term: Optional[str] = "CO2H",
    disulfides: Optional[Sequence[Tuple[int, int]]] = None,
    font_size: float = 10.0,
    font_family: Optional[str] = None,
) -> Dict[str, Any]:
    """Build a peptide bead-on-a-string cartoon with optional disulfide arches and side-chain Mol attachments."""
    if isinstance(sequence, str):
        raw_s = sequence.strip()
        if "-" in raw_s:
            residues: List[Any] = [tok.strip() for tok in raw_s.split("-") if tok.strip()]
        else:
            residues = [ch for ch in raw_s if not ch.isspace()]
    else:
        residues = list(sequence)
    if not residues:
        raise ValueError("Canvas.peptide_beads requires a non-empty residue sequence.")

    rects: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    curves: List[Dict[str, Any]] = []
    lines: List[Dict[str, Any]] = []
    texts: List[Dict[str, Any]] = []
    mols: List[Mol] = []

    r = float(radius)
    sp = float(spacing)
    sh_k = str(shape or "sphere").strip().lower()
    centers: List[Tuple[float, float]] = []

    # Backbone peptide bonds
    if len(residues) >= 2:
        lines.append({"x0": 0.0, "y0": 0.0, "x1": (len(residues) - 1) * sp, "y1": 0.0, "color": "#334155", "line_width": 1.6})

    for i, res in enumerate(residues):
        cx = i * sp
        cy = 0.0
        centers.append((cx, cy))
        if isinstance(res, dict):
            aa_lbl = str(res.get("aa") or res.get("label") or res.get("code") or "X").strip()
            key1 = aa_lbl[0].upper() if aa_lbl else "X"
            def_fill, def_tcol = _AA_CLASS_COLORS.get(key1, ("#F1F5F9", "#0F172A"))
            f_col = normalize_hex_color(str(res.get("fill") or res.get("color") or def_fill))
            t_col = normalize_hex_color(str(res.get("text_color") or def_tcol))
            b_col = normalize_hex_color(str(res.get("border") or "#475569"))
            side_mol = res.get("mol")
            side_dir = str(res.get("mol_dir", "down")).strip().lower()
            highlight = bool(res.get("highlight", False))
        else:
            aa_lbl = str(res).strip()
            key1 = aa_lbl[0].upper() if aa_lbl else "X"
            f_col, t_col = _AA_CLASS_COLORS.get(key1, ("#F1F5F9", "#0F172A"))
            b_col = "#475569"
            side_mol = None
            side_dir = "down"
            highlight = False

        rx_b = r * (1.35 if len(aa_lbl) >= 3 else 1.0)
        if sh_k == "pill" or len(aa_lbl) >= 3:
            rects.append({
                "x0": cx - rx_b, "y0": cy - r * 0.88, "x1": cx + rx_b, "y1": cy + r * 0.88,
                "fill": f_col, "stroke": "#DC2626" if highlight else b_col,
                "line_width": 1.8 if highlight else 1.15, "rounded": True, "corner_radius": 900, "layer": "foreground",
            })
        else:
            ovals.append({
                "cx": cx, "cy": cy, "rx": r, "ry": r,
                "fill": f_col, "gradient_sphere": (sh_k == "sphere"),
                "stroke": "#DC2626" if highlight else b_col,
                "line_width": 1.8 if highlight else 1.1, "layer": "foreground",
            })
        texts.append({
            "content": aa_lbl,
            "x": cx,
            "y": cy + 0.34 * float(font_size),
            "just": "Center",
            "size": float(font_size),
            "color": t_col,
            "bold": True,
            "italic": False,
            "font_family": normalize_font_name(font_family),
            "auto_chem": False,
        })

        if isinstance(side_mol, Mol):
            mc = side_mol.clone()
            mb = mc.visual_bbox()
            sgn_m = -1.0 if side_dir in ("up", "above", "top") else 1.0
            y_edge = cy + sgn_m * r
            y_tip = y_edge + sgn_m * 16.0
            lines.append({"x0": cx, "y0": y_edge, "x1": cx, "y1": y_tip, "color": "#334155", "line_width": 1.45})
            if sgn_m > 0:
                mc._translate(cx - 0.5 * (mb[0] + mb[2]), y_tip + 3.0 - mb[1])
            else:
                mc._translate(cx - 0.5 * (mb[0] + mb[2]), y_tip - 3.0 - mb[3])
            mols.append(mc)

    # N-term & C-term caps
    if n_term and str(n_term).strip():
        lines.append({"x0": -r - 12.0, "y0": 0.0, "x1": -r, "y1": 0.0, "color": "#334155", "line_width": 1.5})
        texts.append({
            "content": str(n_term).strip(),
            "x": -r - 15.0,
            "y": 0.34 * float(font_size),
            "just": "Right",
            "size": float(font_size),
            "color": "#0F172A",
            "bold": True,
            "italic": False,
            "font_family": normalize_font_name(font_family),
            "auto_chem": True,
        })
    if c_term and str(c_term).strip():
        x_last = centers[-1][0]
        lines.append({"x0": x_last + r, "y0": 0.0, "x1": x_last + r + 12.0, "y1": 0.0, "color": "#334155", "line_width": 1.5})
        texts.append({
            "content": str(c_term).strip(),
            "x": x_last + r + 15.0,
            "y": 0.34 * float(font_size),
            "just": "Left",
            "size": float(font_size),
            "color": "#0F172A",
            "bold": True,
            "italic": False,
            "font_family": normalize_font_name(font_family),
            "auto_chem": True,
        })

    # Optional overhead disulfide bridge arches (e.g. disulfides=[(1, 5)])
    for di, pair in enumerate(disulfides or ()):
        if len(pair) < 2:
            continue
        i0, i1 = int(pair[0]), int(pair[1])
        if 0 <= i0 < len(centers) and 0 <= i1 < len(centers) and i0 != i1:
            x0_d, x1_d = centers[min(i0, i1)][0], centers[max(i0, i1)][0]
            arch_h = r + 16.0 + di * 14.0
            lines.append({"x0": x0_d, "y0": -r, "x1": x0_d, "y1": -arch_h, "color": "#B45309", "line_width": 1.35})
            lines.append({"x0": x1_d, "y0": -r, "x1": x1_d, "y1": -arch_h, "color": "#B45309", "line_width": 1.35})
            xm_d = 0.5 * (x0_d + x1_d)
            lines.append({"x0": x0_d, "y0": -arch_h, "x1": xm_d - 14.0, "y1": -arch_h, "color": "#B45309", "line_width": 1.35})
            lines.append({"x0": xm_d + 14.0, "y0": -arch_h, "x1": x1_d, "y1": -arch_h, "color": "#B45309", "line_width": 1.35})
            texts.append({
                "content": "S–S",
                "x": xm_d,
                "y": -arch_h + 0.34 * (float(font_size) - 1.0),
                "just": "Center",
                "size": float(font_size) - 1.0,
                "color": "#B45309",
                "bold": True,
                "italic": False,
                "font_family": normalize_font_name(font_family),
                "auto_chem": False,
            })

    return {
        "rects": rects,
        "ovals": ovals,
        "polygons": polygons,
        "curves": curves,
        "lines": lines,
        "arrows": [],
        "texts": texts,
        "mols": mols,
    }


__all__ = [
    "RIGID_3D_CANONICAL_NAMES",
    "SNFG_MONOSACCHARIDES",
    "build_rigid_3d_template",
    "build_snfg_chain_spec",
    "build_peptide_beads_spec",
]
