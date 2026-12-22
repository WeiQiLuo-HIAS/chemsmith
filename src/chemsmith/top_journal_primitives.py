"""Top-Journal Visual Primitives & ChemDraw-Transcending Spatial Shapes (v0.8.4).

Built directly from the 440-paper (3,553-figure) 2020-2026 top-journal visual audit
and real lab figure workflows:
1. `style_substructure`: Semantic substructure styling (by group name like 'CF3'/'OMe',
   SMARTS, ring 'R1', or explicit atom/bond refs) -> local atom/bond recolor, bold
   hero-bond emphasis, and/or attached soft highlight glow/capsule/ring-fill underneath
   the black core.
2. `add_bond_cut`: Perpendicular wavy cleavage slash, double-slash cut, or dashed
   scission marker centered precisely on any covalent bond midpoint, with optional callout.
3. `add_spatial_shape`: 5 pure-vector, restraint-first spatial primitives replacing
   ad-hoc distorted orbitals:
   - `pocket`      (chiral catalytic / enzyme C/U-shaped binding cavity)
   - `steric_wall` (translucent steric blocking shield / wall)
   - `cone`        (ligand Tolman steric cone / sector)
   - `surface`     (hatched solid support / electrode / Au(111) / SiO2 surface)
   - `cloud`       (smooth organic shaded blob / electronic cloud patch)
4. `attach_sphere_cap`: Semantic wrapper exposing native 3D shaded spheres (`sShaded`),
   solid-phase resin beads, capsules, and geometric placeholders on any atom site.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from rdkit import Chem

from .surgical import (
    _build_rdkit_from_mol,
    _check_not_locked,
    _find_small_rings,
    _get_mol_item,
    _mol_adjacency,
    _node_symbol,
    _resolve_atom_ref,
    extract_mol_anchors,
)
from .workbench.canvas import Canvas, ItemHandle, _TextItem, _VectorDrawingItem
from .workbench.rich import normalize_hex_color, parse_workbench_text

__all__ = [
    "SPATIAL_SHAPE_KINDS",
    "BIOMED_MOTIF_KINDS",
    "JOURNAL_PALETTES",
    "style_metrics",
    "filled_arrowhead_polygon",
    "make_vector_text",
    "register_canvas_item",
    "style_substructure",
    "add_bond_cut",
    "add_atom_dot",
    "add_spatial_shape",
    "add_biomed_motif",
    "attach_sphere_cap",
    "add_cycle_badge",
    "add_block_arrow",
    "add_wave_bundle",
    "add_atom_highlight",
    "set_journal_palette",
]

# Restrained top-journal 2-color / 3-color palettes to stop weak models from rainbow coloring
JOURNAL_PALETTES: Dict[str, Dict[str, str]] = {
    "navy_plum": {
        "name": "Navy & Plum (Nature/Science TOC)",
        "primary": "#1E466E",
        "accent": "#7E0066",
        "secondary": "#4B6F94",
        "bulb_tint": "#8DB3D1",
        "neutral": "#111827",
        "muted": "#64748B",
    },
    "slate_crimson": {
        "name": "Slate & Crimson (JACS/Angew)",
        "primary": "#1F2937",
        "accent": "#B91C1C",
        "secondary": "#2563EB",
        "bulb_tint": "#93C5FD",
        "neutral": "#111827",
        "muted": "#6B7280",
    },
    "teal_coral": {
        "name": "Teal & Coral (Chem/Nat. Chem.)",
        "primary": "#0F5C6E",
        "accent": "#C2410C",
        "secondary": "#2B7A8C",
        "bulb_tint": "#7DD3FC",
        "neutral": "#0F172A",
        "muted": "#64748B",
    },
    "cobalt_amber": {
        "name": "Cobalt & Amber (Photocatalysis)",
        "primary": "#1D4ED8",
        "accent": "#B45309",
        "secondary": "#3B82F6",
        "bulb_tint": "#93C5FD",
        "neutral": "#111827",
        "muted": "#64748B",
    },
    "acs_mono": {
        "name": "Classic ACS Monochrome",
        "primary": "#000000",
        "accent": "#000000",
        "secondary": "#374151",
        "bulb_tint": "#CBD5E1",
        "neutral": "#000000",
        "muted": "#6B7280",
    },
}


def style_metrics(wb: Optional[Canvas]) -> Dict[str, float]:
    """Return publication-grade stroke/font/arrowhead metrics scaled strictly to the active canvas stylesheet.

    Ensures ACS 1996 (bl=14.4 pt, lw=0.60 pt) renders with crisp fine journal lines rather than bloated 1.4 pt strokes,
    while larger presentation canvases (bl=25.2 pt, lw=1.1–1.2 pt) scale proportionally.
    """
    bl = max(8.0, float(getattr(wb, "bond_length", 14.4) or 14.4))
    raw_lw = getattr(wb, "line_width", None)
    if raw_lw is not None and float(raw_lw) > 0.0:
        lw = max(0.55, float(raw_lw))
    else:
        lw = max(0.58, round(bl * 0.044, 2))
    raw_bold = getattr(wb, "bold_width", None)
    bold_lw = max(lw * 2.5, float(raw_bold)) if (raw_bold is not None and float(raw_bold) > 0.0) else max(lw * 2.8, bl * 0.135)
    raw_lsz = getattr(wb, "label_size", None)
    lsz = float(raw_lsz) if (raw_lsz is not None and float(raw_lsz) > 0.0) else (10.0 if bl <= 18.0 else 11.0)
    cap_sz = max(6.2, min(lsz * 0.84, bl * 0.52))
    head_len = max(3.2, min(7.0, bl * 0.28))
    head_hw = head_len * 0.36
    return {
        "bl": bl,
        "lw": lw,
        "thin_lw": max(0.45, lw * 0.80),
        "med_lw": max(0.65, lw * 1.18),
        "bold_lw": bold_lw,
        "bold_w": bold_lw,
        "lsz": lsz,
        "label_size": lsz,
        "cap_sz": cap_sz,
        "head_len": head_len,
        "head_hw": head_hw,
        "arrow_hl": head_len,
        "arrow_hw": head_hw,
        "pad_rx": max(3.0, bl * 0.25),
        "pad_ry": max(2.8, bl * 0.23),
    }


def filled_arrowhead_polygon(
    ex: float,
    ey: float,
    ux: float,
    uy: float,
    *,
    color: str,
    length: float = 4.4,
    half_width: float = 1.6,
    side: str = "both",
    layer: str = "foreground",
) -> Dict[str, Any]:
    """Build a crisp ChemDraw-style solid notched arrowhead (or single-barbed fishhook) polygon."""
    px, py = -uy, ux
    tip = (ex, ey)
    notch = (ex - ux * (length * 0.76), ey - uy * (length * 0.76))
    left_w = (ex - ux * length + px * half_width, ey - uy * length + py * half_width)
    right_w = (ex - ux * length - px * half_width, ey - uy * length - py * half_width)
    sd = str(side or "both").strip().lower()
    if sd == "left":
        pts = [tip, left_w, notch]
    elif sd == "right":
        pts = [tip, notch, right_w]
    else:
        pts = [tip, left_w, notch, right_w]
    return {
        "points": pts,
        "closed": True,
        "fill": color,
        "fill_opacity": 1.0,
        "stroke": None,
        "line_width": 0.0,
        "layer": layer,
    }


def register_canvas_item(wb: Canvas, item: Any, *, to_back: bool = False) -> Any:
    """Append (or insert at back) a Canvas item and register its ItemHandle in `_by_id` and `_named`."""
    if to_back:
        wb._items.insert(0, item)
    else:
        wb._items.append(item)
    return wb._register_handle(ItemHandle(item, wb), getattr(item, "name", None))


def make_vector_text(
    text: str,
    x: float,
    y: float,
    *,
    size: float = 10.0,
    color: str = "#000000",
    bold: bool = False,
    italic: bool = False,
    auto_chem: bool = False,
    just: str = "Center",
) -> _TextItem:
    col = normalize_hex_color(color)
    spans = parse_workbench_text(
        str(text),
        default_color=col,
        default_bold=bool(bold),
        default_italic=bool(italic),
        auto_chem=bool(auto_chem),
    )
    return _TextItem(
        spans,
        x=float(x),
        y=float(y),
        just=just,
        size=float(size),
        raw_content=str(text),
        default_color=col,
        default_bold=bool(bold),
    )

SPATIAL_SHAPE_KINDS = ("pocket", "steric_wall", "cone", "surface", "cloud")

BIOMED_MOTIF_KINDS = (
    "pill",
    "tablet",
    "antibody",
    "receptor",
    "membrane",
    "dna_helix",
    "liposome",
    "cell",
    "mitochondria",
    "bullseye",
)

_BIOMED_ALIASES: Dict[str, str] = {
    "capsule": "pill",
    "drug": "pill",
    "medicine": "pill",
    "药丸": "pill",
    "胶囊": "pill",
    "药片": "tablet",
    "mab": "antibody",
    "igg": "antibody",
    "adc": "antibody",
    "抗体": "antibody",
    "protein": "receptor",
    "enzyme": "receptor",
    "poi": "receptor",
    "e3": "receptor",
    "靶蛋白": "receptor",
    "受体": "receptor",
    "bilayer": "membrane",
    "lipid_bilayer": "membrane",
    "细胞膜": "membrane",
    "dna": "dna_helix",
    "rna": "dna_helix",
    "helix": "dna_helix",
    "双螺旋": "dna_helix",
    "nanoparticle": "liposome",
    "np": "liposome",
    "micelle": "liposome",
    "脂质体": "liposome",
    "纳米球": "liposome",
    "细胞": "cell",
    "mito": "mitochondria",
    "线粒体": "mitochondria",
    "target": "bullseye",
    "靶心": "bullseye",
}

_GROUP_TO_SMARTS: Dict[str, str] = {
    "cf3": "[CX4](F)(F)F",
    "ocf3": "O[CX4](F)(F)F",
    "no2": "[N+](=O)[O-]",
    "cn": "C#N",
    "cho": "[CX3H1]=O",
    "co2h": "C(=O)[OH]",
    "cooh": "C(=O)[OH]",
    "co2me": "C(=O)O[CH3]",
    "co2et": "C(=O)O[CH2][CH3]",
    "ome": "O[CH3]",
    "oet": "O[CH2][CH3]",
    "oac": "OC(=O)[CH3]",
    "obz": "OC(=O)c1ccccc1",
    "obn": "O[CH2]c1ccccc1",
    "oh": "[OX2H]",
    "nh2": "[NX3H2]",
    "nme2": "N([CH3])[CH3]",
    "ph": "c1ccccc1",
    "bn": "[CH2]c1ccccc1",
    "ac": "C(=O)[CH3]",
    "ts": "S(=O)(=O)c1ccc(C)cc1",
    "ms": "S(=O)(=O)[CH3]",
    "tf": "S(=O)(=O)C(F)(F)F",
    "boc": "C(=O)OC(C)(C)C",
    "tbu": "[CX4]([CH3])([CH3])[CH3]",
    "bpin": "B1OC(C)(C)C(C)(C)O1",
    "b(oh)2": "B(O)O",
    "f": "[F]",
    "cl": "[Cl]",
    "br": "[Br]",
    "i": "[I]",
}


def _find_bond_by_ref(mol: Any, bond_ref: Union[str, Sequence[Any]], wb: Canvas, item: Any) -> Optional[Dict[str, Any]]:
    if isinstance(bond_ref, (list, tuple)) and len(bond_ref) == 2:
        u = _resolve_atom_ref(wb, item, mol, bond_ref[0])
        v = _resolve_atom_ref(wb, item, mol, bond_ref[1])
        for b in mol._bonds:
            if {b["b"], b["e"]} == {u, v}:
                return b
        return None
    s = str(bond_ref or "").strip()
    anchors = extract_mol_anchors(wb, item.name)["bonds"]
    for ba in anchors:
        if ba["som"].lower() == s.lower() or str(ba["bond_id"]) == s:
            for b in mol._bonds:
                if {str(b["b"]), str(b["e"])} == {str(ba["u"]), str(ba["v"])}:
                    return b
    for b in mol._bonds:
        if str(b.get("id", "")) == s:
            return b
    for sep in ("=", "#", "-"):
        if sep in s and len(s) >= 3 and s[0] != sep and s[-1] != sep:
            p1, p2 = [x.strip() for x in s.split(sep, 1)]
            want_ord = "2" if sep == "=" else ("3" if sep == "#" else None)
            try:
                u = _resolve_atom_ref(wb, item, mol, int(p1) if p1.isdigit() else p1)
                v = _resolve_atom_ref(wb, item, mol, int(p2) if p2.isdigit() else p2)
                for b in mol._bonds:
                    if {str(b["b"]), str(b["e"])} == {u, v}:
                        return b
            except Exception:
                pass
            # Element-pair fallback e.g. "C=O", "C=C", "C#N", "C-N", "C-O", "C-Br"
            e1, e2 = p1.lower(), p2.lower()
            for b in mol._bonds:
                if want_ord and str(b.get("order", "1")) not in (want_ord, f"{want_ord}.0"):
                    continue
                nu = mol._nodes.get(str(b["b"])) or {}
                nv = mol._nodes.get(str(b["e"])) or {}
                su = _node_symbol(nu).strip().lower()
                sv = _node_symbol(nv).strip().lower()
                if (su == e1 and sv == e2) or (su == e2 and sv == e1):
                    return b
    return None


_FLIPPED_ABBR_EQUIV: Dict[str, Tuple[str, ...]] = {
    "cf3": ("cf3", "f3c"),
    "f3c": ("cf3", "f3c"),
    "ocf3": ("ocf3", "f3co"),
    "f3co": ("ocf3", "f3co"),
    "ome": ("ome", "meo", "och3", "h3co"),
    "meo": ("ome", "meo", "och3", "h3co"),
    "oet": ("oet", "eto"),
    "obn": ("obn", "bno"),
    "bno": ("obn", "bno"),
    "oh": ("oh", "ho"),
    "ho": ("oh", "ho"),
    "nh2": ("nh2", "h2n"),
    "h2n": ("nh2", "h2n"),
    "no2": ("no2", "o2n"),
    "o2n": ("no2", "o2n"),
    "cn": ("cn", "nc"),
    "nc": ("cn", "nc"),
    "co2h": ("co2h", "ho2c", "cooh", "hooc"),
    "cooh": ("co2h", "ho2c", "cooh", "hooc"),
    "co2me": ("co2me", "meo2c", "coome"),
    "co2et": ("co2et", "eto2c", "cooet"),
    "oac": ("oac", "aco"),
    "obz": ("obz", "bzo"),
    "ots": ("ots", "tso"),
    "otf": ("otf", "tfo"),
    "cho": ("cho", "ohc"),
    "ohc": ("cho", "ohc"),
}


def _match_nodes_by_semantic_query(wb: Canvas, item: Any, mol: Any, query: str) -> Set[str]:
    """Match node IDs inside `mol` by group alias, abbreviated label (incl. flipped F3C/MeO), ring ID ('R1'), or SMARTS/SMILES."""
    q = str(query or "").strip()
    if not q:
        return set()
    ql = q.lower().lstrip("-")
    matched: Set[str] = set()

    # 1. Ring identifier e.g. 'R1', 'R2'
    if ql.startswith("r") and ql[1:].isdigit():
        rings = _find_small_rings(mol)
        ridx = int(ql[1:]) - 1
        if 0 <= ridx < len(rings):
            return set(rings[ridx])

    # 2. Direct abbreviated/explicit label match on nodes (handles flipped left-side F3C/MeO/HO/O2N/HO2C + Unicode subscripts!)
    _sub_trans = str.maketrans("₀₁₂₃₄₅₆₇₈₉⁺⁻", "0123456789+-")
    equiv_set = set(_FLIPPED_ABBR_EQUIV.get(ql.translate(_sub_trans), (ql.translate(_sub_trans),)))
    for nid, nd in mol._nodes.items():
        sym = _node_symbol(nd).strip().lower().lstrip("-")
        sym_clean = sym.replace(" ", "").translate(_sub_trans)
        if sym_clean in equiv_set:
            matched.add(nid)
    if matched:
        return matched

    # 3. RDKit SMARTS / SMILES substructure match on reconstructed graph
    rmol, _, idx_to_nid = _build_rdkit_from_mol(mol)
    if rmol is not None:
        smarts = _GROUP_TO_SMARTS.get(ql, q)
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:
            patt = Chem.MolFromSmiles(q)
        if patt is not None:
            for hit in rmol.GetSubstructMatches(patt):
                for aidx in hit:
                    nid = idx_to_nid.get(int(aidx))
                    if nid:
                        matched.add(nid)
    return matched


def _match_bonds_by_semantic_query(mol: Any, query: str) -> List[Dict[str, Any]]:
    """Match chemical bonds by intuitive chemistry terms: 'C=C', 'C=O', 'CHO', 'ring_far'/'ring_bottom'."""
    q = str(query or "").strip().lower().replace(" ", "")
    if not q:
        return []
    out: List[Dict[str, Any]] = []
    if q in ("c=c", "alkene", "double", "double_bond"):
        for b in mol._bonds:
            if str(b.get("order", "1")) in ("2", "2.0"):
                nu, nv = mol._nodes.get(str(b["b"])) or {}, mol._nodes.get(str(b["e"])) or {}
                if q in ("double", "double_bond") or (int(nu.get("element", 6) or 6) == 6 and int(nv.get("element", 6) or 6) == 6):
                    out.append(b)
        return out
    if q in ("c=o", "carbonyl", "cho", "aldehyde", "ketone"):
        for b in mol._bonds:
            if str(b.get("order", "1")) in ("2", "2.0"):
                nu, nv = mol._nodes.get(str(b["b"])) or {}, mol._nodes.get(str(b["e"])) or {}
                if {int(nu.get("element", 6) or 6), int(nv.get("element", 6) or 6)} == {6, 8}:
                    out.append(b)
        return out
    if q in ("ring_far", "ring_bottom", "generic_ring", "dashed_ring"):
        # Select the half of the primary ring furthest from its double bond / heteroatom / substituent
        rings = _find_small_rings(mol, max_len=10)
        if not rings:
            return []
        ring = sorted(rings, key=len, reverse=True)[0]
        rset = set(ring)
        adj = _mol_adjacency(mol)
        # Anchor atoms = ring atoms touching a double bond, heteroatom, or exocyclic substituent
        anchors: Set[str] = set()
        for nid in ring:
            nd = mol._nodes.get(nid) or {}
            if int(nd.get("element", 6) or 6) != 6:
                anchors.add(nid)
            for nb, bd in adj.get(nid, ()):
                if nb not in rset or str(bd.get("order", "1")) in ("2", "2.0"):
                    anchors.add(nid)
        # Collect single C-C ring bonds not incident to anchor atoms (or bottom-most if none)
        cands: List[Tuple[int, float, Dict[str, Any]]] = []
        for b in mol._bonds:
            if str(b.get("order", "1")) != "1":
                continue
            u, v = str(b["b"]), str(b["e"])
            if u not in rset or v not in rset:
                continue
            nu, nv = mol._nodes[u], mol._nodes[v]
            if int(nu.get("element", 6) or 6) != 6 or int(nv.get("element", 6) or 6) != 6:
                continue
            touch_cnt = (1 if u in anchors else 0) + (1 if v in anchors else 0)
            my = 0.5 * (float(nu["y"]) + float(nv["y"]))
            cands.append((touch_cnt, -my, b))
        cands.sort(key=lambda t: (t[0], t[1]))
        want_n = max(1, len(ring) // 2)
        non_anchor = [b for tc, _, b in cands if tc == 0]
        if len(non_anchor) >= 2:
            return non_anchor
        return [b for _, _, b in cands[:want_n]]
    return []


def style_substructure(
    wb: Canvas,
    mol_name: str,
    *,
    match: Optional[str] = None,
    atoms: Optional[Sequence[Any]] = None,
    bonds: Optional[Sequence[Any]] = None,
    ring: Optional[str] = None,
    color: Optional[str] = None,
    bold: bool = False,
    bold_label: bool = False,
    bond_style: Optional[str] = None,
    include_connecting_bond: bool = True,
    bond_color_mode: str = "full",
    glow_color: Optional[str] = None,
    glow_mode: str = "auto",
    glow_opacity: float = 0.28,
    glow_width_bl: float = 0.36,
    glow_label: Optional[str] = None,
) -> Dict[str, Any]:
    """Recolor, restyle bonds (dotted/dashed/bold/wedge), and/or attach an underneath soft highlight glow to a semantic fragment.

    Keeps the rest of the parent molecule untouched (pure black).
    """
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)

    sel_nodes: Set[str] = set()
    sel_bonds: List[Dict[str, Any]] = []
    exact_bond_mode = False

    if ring:
        sem_ring_bonds = _match_bonds_by_semantic_query(mol, ring)
        if sem_ring_bonds:
            sel_bonds.extend(sem_ring_bonds)
            exact_bond_mode = True
            for sb in sem_ring_bonds:
                sel_nodes.add(str(sb["b"]))
                sel_nodes.add(str(sb["e"]))
        else:
            sel_nodes.update(_match_nodes_by_semantic_query(wb, item, mol, ring))
    if match:
        sem_bonds = _match_bonds_by_semantic_query(mol, match)
        if sem_bonds:
            sel_bonds.extend(sem_bonds)
            exact_bond_mode = True
            for sb in sem_bonds:
                sel_nodes.add(str(sb["b"]))
                sel_nodes.add(str(sb["e"]))
        else:
            sel_nodes.update(_match_nodes_by_semantic_query(wb, item, mol, match))
    if atoms:
        for aref in atoms:
            sel_nodes.add(_resolve_atom_ref(wb, item, mol, aref))
    if bonds:
        for bref in bonds:
            b = _find_bond_by_ref(mol, bref, wb, item)
            if b is not None:
                sel_bonds.append(b)
                exact_bond_mode = True
                sel_nodes.add(str(b["b"]))
                sel_nodes.add(str(b["e"]))

    if not sel_nodes and not sel_bonds:
        raise ValueError(f"No atoms or bonds matched query on '{mol_name}' (match={match!r}, ring={ring!r}).")

    # Collect internal bonds (and optionally the single connecting bond into the parent core)
    bond_ids_seen: Set[str] = {str(b.get("id")) for b in sel_bonds}
    if not exact_bond_mode:
        for b in mol._bonds:
            bid = str(b.get("id"))
            if bid in bond_ids_seen:
                continue
            u, v = str(b["b"]), str(b["e"])
            if u in sel_nodes and v in sel_nodes:
                sel_bonds.append(b)
                bond_ids_seen.add(bid)
            elif include_connecting_bond and len(sel_nodes) >= 1 and ((u in sel_nodes) ^ (v in sel_nodes)):
                # Only color the connecting stem when styling a substituent (not a ring or whole core)
                if not ring and not bonds:
                    sel_bonds.append(b)
                    bond_ids_seen.add(bid)

    col_hex = normalize_hex_color(color) if color else None
    colored_atoms = 0
    styled_bonds = 0

    if col_hex or bold_label:
        from dataclasses import replace as _dc_replace_s

        for nid in sel_nodes:
            nd = mol._nodes.get(nid)
            if nd is not None:
                if col_hex:
                    nd["color"] = col_hex
                if nd.get("label_spans"):
                    new_sps = []
                    for sp in nd["label_spans"]:
                        sp2 = sp.with_color(col_hex) if col_hex else sp
                        if bold_label:
                            sp2 = _dc_replace_s(sp2, bold=True)
                        new_sps.append(sp2)
                    nd["label_spans"] = new_sps
                elif bold_label and int(nd.get("element", 6) or 6) not in (0, 6):
                    # Materialize bold heteroatom label (e.g. bold blue F)
                    sym_b = _node_symbol(nd)
                    if sym_b:
                        nd["label_spans"] = parse_workbench_text(
                            sym_b,
                            default_color=col_hex or str(nd.get("color") or "#000000"),
                            default_size=float(nd.get("label_size") or mol.label_size or 14.0),
                            default_bold=True,
                            auto_chem=True,
                        )
                        nd["label_just"] = "Center"
                colored_atoms += 1
        if col_hex:
            bcm = str(bond_color_mode or "full").strip().lower()
            for b in sel_bonds:
                u_b, v_b = str(b["b"]), str(b["e"])
                is_conn = (u_b in sel_nodes) ^ (v_b in sel_nodes)
                if bcm == "none" and is_conn:
                    continue
                if bcm == "half" and is_conn:
                    # ChemDraw half-bond atom-color inheritance: keep parent half in its original color,
                    # tint only the half attached to the styled substituent/atom.
                    base_c = str(b.get("color") or "#000000")
                    if u_b in sel_nodes:
                        b["color"] = col_hex
                        b["end_color"] = base_c
                    else:
                        b["color"] = base_c
                        b["end_color"] = col_hex
                else:
                    b["color"] = col_hex
                    b.pop("end_color", None)
                styled_bonds += 1

    if bold:
        for b in sel_bonds:
            # Preserve wedge/hash stereo if present; otherwise mark Bold hero bond
            cur_disp = str(b.get("display") or "").lower()
            if "wedge" not in cur_disp and "hash" not in cur_disp:
                b["display"] = "Bold"
            b["bold"] = True
            styled_bonds += 1

    if bond_style:
        bs_map = {
            "dotted": "Dot",
            "dot": "Dot",
            "dashed": "Dash",
            "dash": "Dash",
            "bold": "Bold",
            "wedge": "WedgeBegin",
            "hash": "WedgedHashBegin",
            "wavy": "Wavy",
            "solid": "",
            "plain": "",
        }
        disp_val = bs_map.get(str(bond_style).strip().lower(), str(bond_style))
        for b in sel_bonds:
            b["display"] = disp_val
            styled_bonds += 1
        mol._stamp_recipe = None

    glow_applied = False
    if glow_color:
        g_mode = str(glow_mode or "auto").strip().lower()
        if ring or g_mode in ("ring", "ring_fill", "polygon"):
            mol.highlight(
                ring=list(sel_nodes),
                mode="ring_fill",
                color=glow_color,
                opacity=float(glow_opacity),
                label=glow_label,
            )
            glow_applied = True
        elif len(sel_bonds) >= 1 and g_mode in ("auto", "capsule", "cloud", "bond"):
            pairs = [(str(b["b"]), str(b["e"])) for b in sel_bonds]
            mol.highlight(
                bonds=pairs,
                mode="capsule" if g_mode in ("auto", "bond") else g_mode,
                color=glow_color,
                opacity=float(glow_opacity),
                width_bl=float(glow_width_bl),
                label=glow_label,
            )
            glow_applied = True
        else:
            mol.highlight(
                sites=list(sel_nodes),
                mode="halo" if g_mode == "auto" else g_mode,
                color=glow_color,
                opacity=float(glow_opacity),
                label=glow_label,
            )
            glow_applied = True

    return {
        "ok": True,
        "mol": item.name,
        "matched_atoms": sorted(sel_nodes),
        "matched_bond_ids": sorted(bond_ids_seen),
        "colored_atoms": colored_atoms,
        "styled_bonds": styled_bonds,
        "bold": bool(bold),
        "color": col_hex,
        "glow_applied": glow_applied,
    }


def add_bond_cut(
    wb: Canvas,
    mol_name: str,
    bond_ref: Union[str, Sequence[Any]],
    *,
    style: str = "wavy",
    color: str = "#DC2626",
    label: Optional[str] = None,
    length_bl: float = 0.92,
    line_width: float = 1.65,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Place a crisp perpendicular cleavage/scission marker centered on a covalent bond midpoint."""
    item, mol = _get_mol_item(wb, mol_name)
    b = _find_bond_by_ref(mol, bond_ref, wb, item)
    if b is None:
        raise KeyError(f"Bond '{bond_ref}' not found on '{mol_name}'.")

    nu = mol._nodes[str(b["b"])]
    nv = mol._nodes[str(b["e"])]
    ux, uy = float(nu["x"]), float(nu["y"])
    vx, vy = float(nv["x"]), float(nv["y"])
    mx, my = 0.5 * (ux + vx), 0.5 * (uy + vy)
    dx_b, dy_b = vx - ux, vy - uy
    L_b = math.hypot(dx_b, dy_b) or 1.0
    tx, ty = dx_b / L_b, dy_b / L_b
    # Perpendicular unit normal pointing visually "upward" when possible
    nx, ny = -ty, tx
    if ny > 0:
        nx, ny = -nx, -ny

    bl = max(1.0, float(wb.bond_length or 25.2))
    half_len = 0.5 * max(0.35, float(length_bl)) * bl
    col_hex = normalize_hex_color(color)
    st_low = str(style or "wavy").strip().lower()

    lines: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    texts: List[_TextItem] = []

    if st_low in ("double_slash", "slash", "break"):
        sep = 0.11 * bl
        tilt = 0.16 * bl
        for sgn in (-1.0, 1.0):
            cx_s = mx + sgn * sep * tx
            cy_s = my + sgn * sep * ty
            lines.append(
                {
                    "x0": cx_s - half_len * nx - tilt * tx,
                    "y0": cy_s - half_len * ny - tilt * ty,
                    "x1": cx_s + half_len * nx + tilt * tx,
                    "y1": cy_s + half_len * ny + tilt * ty,
                    "color": col_hex,
                    "line_width": float(line_width),
                }
            )
    elif st_low in ("dashed", "dash", "line"):
        lines.append(
            {
                "x0": mx - half_len * nx,
                "y0": my - half_len * ny,
                "x1": mx + half_len * nx,
                "y1": my + half_len * ny,
                "color": col_hex,
                "line_width": float(line_width),
                "dashed": True,
            }
        )
    else:
        # Smooth sinusoidal wavy cleavage polyline strictly perpendicular to the bond
        amp = 0.11 * bl
        n_pts = 21
        w_pts: List[Tuple[float, float]] = []
        for i in range(n_pts):
            frac = -1.0 + 2.0 * (i / float(n_pts - 1))
            s_along = frac * half_len
            s_perp = amp * math.sin(frac * 2.5 * math.pi)
            w_pts.append((mx + s_along * nx + s_perp * tx, my + s_along * ny + s_perp * ty))
        polygons.append(
            {
                "points": w_pts,
                "closed": False,
                "stroke": col_hex,
                "line_width": float(line_width),
                "layer": "foreground",
            }
        )

    if label:
        if abs(nx) >= abs(ny):
            # Horizontal cut line: anchor text cleanly outward from the tip so long labels never cross the cut!
            tip_pad = 0.24 * bl
            lx = mx + (half_len + tip_pad) * nx
            ly = my + (half_len + tip_pad) * ny + 0.30 * max(8.5, float(wb.caption_size or 10.0) * 0.9)
            just_l = "Left" if nx >= 0.0 else "Right"
        else:
            lx = mx + (half_len + 0.42 * bl) * nx
            ly = my + (half_len + 0.42 * bl) * ny
            just_l = "Center"
        texts.append(
            make_vector_text(
                str(label),
                x=lx,
                y=ly,
                size=max(8.5, float(wb.caption_size or 10.0) * 0.9),
                color=col_hex,
                bold=True,
                just=just_l,
            )
        )

    cut_name = name or f"cut_{item.name}_{b.get('id', 'b')}"
    v_item = _VectorDrawingItem(
        lines=lines,
        polygons=polygons,
        texts=texts,
        meta={
            "bond_cut": {
                "mol": item.name,
                "bond_id": str(b.get("id", "")),
                "u": str(b["b"]),
                "v": str(b["e"]),
                "style": st_low,
            }
        },
        name=cut_name,
        semantic_role="bond_cut",
    )
    register_canvas_item(wb, v_item, to_back=False)
    return {
        "ok": True,
        "name": v_item.name,
        "mol": item.name,
        "bond_id": str(b.get("id", "")),
        "style": st_low,
        "midpoint_bl": [round(mx / bl, 3), round(my / bl, 3)],
    }


def _rot_pt(x: float, y: float, cx: float, cy: float, angle_deg: float) -> Tuple[float, float]:
    if abs(angle_deg) < 1e-6:
        return (x, y)
    rad = math.radians(angle_deg)
    ca, sa = math.cos(rad), math.sin(rad)
    dx, dy = x - cx, y - cy
    return (cx + dx * ca - dy * sa, cy + dx * sa + dy * ca)


def add_spatial_shape(
    wb: Canvas,
    kind: str,
    *,
    target: Optional[str] = None,
    at_bl: Optional[Sequence[float]] = None,
    side: str = "behind",
    width_bl: float = 3.8,
    height_bl: float = 2.6,
    angle_deg: float = 0.0,
    color: str = "#3B82F6",
    fill_opacity: float = 0.16,
    stroke: Optional[str] = None,
    line_width: float = 1.25,
    dashed: bool = False,
    label: Optional[str] = None,
    layer: str = "bg",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Add a pure-vector spatial visual primitive replacing ad-hoc distorted orbitals.

    Kinds:
      - 'pocket'      : C/U-shaped chiral catalytic / enzyme binding cavity (default opening right)
      - 'steric_wall' : curved translucent steric shield / blocking wall
      - 'cone'        : Tolman steric cone / wedge sector
      - 'surface'     : solid support / Au(111) / SiO2 / electrode hatched surface plane
      - 'cloud'       : smooth free-aspect organic shaded blob / cloud patch
    """
    k_low = str(kind or "cloud").strip().lower().replace("-", "_")
    if k_low not in SPATIAL_SHAPE_KINDS:
        raise ValueError(f"Unknown spatial shape kind {kind!r}. Choices: {', '.join(SPATIAL_SHAPE_KINDS)}")

    bl = max(1.0, float(wb.bond_length or 25.2))
    w = max(0.8, float(width_bl)) * bl
    h = max(0.5, float(height_bl)) * bl

    # Resolve center position semantically from target or explicit coordinates
    if at_bl is not None and len(at_bl) >= 2:
        cx, cy = float(at_bl[0]) * bl, float(at_bl[1]) * bl
    elif target:
        t_it = wb.get(target)
        bx0, by0, bx1, by1 = t_it.bbox() if callable(getattr(t_it, "bbox", None)) else t_it.bbox
        tcx, tcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
        s_low = str(side or "behind").strip().lower()
        if s_low == "top":
            cx, cy = tcx, by0 - 0.55 * h - 0.25 * bl
        elif s_low == "bottom":
            cx, cy = tcx, by1 + 0.55 * h + 0.25 * bl
        elif s_low == "left":
            cx, cy = bx0 - 0.55 * w - 0.25 * bl, tcy
        elif s_low == "right":
            cx, cy = bx1 + 0.55 * w + 0.25 * bl, tcy
        else:
            cx, cy = tcx, tcy
            if width_bl == 3.8 and height_bl == 2.6:
                if k_low == "pocket":
                    # Inner C-cavity must wrap cleanly OUTSIDE the molecule bounding box (never slice through rings!)
                    mol_w = max(1.0 * bl, bx1 - bx0)
                    mol_h = max(1.0 * bl, by1 - by0)
                    w = max(w, (mol_w + 1.30 * bl) / 0.68)
                    h = max(h, (mol_h + 1.55 * bl) / 0.68)
                    cx = tcx - 0.14 * w
                else:
                    w = max(w, (bx1 - bx0) + 1.1 * bl)
                    h = max(h, (by1 - by0) + 0.9 * bl)
    else:
        cx, cy = 0.0, 0.0

    fill_hex = normalize_hex_color(color)
    stroke_hex = normalize_hex_color(stroke) if stroke else fill_hex
    op = max(0.05, min(0.95, float(fill_opacity)))
    lay_s = str(layer or "bg").strip().lower()
    if lay_s not in ("bg", "mid", "foreground"):
        lay_s = "bg"

    polygons: List[Dict[str, Any]] = []
    lines: List[Dict[str, Any]] = []
    texts: List[_TextItem] = []

    if k_low == "pocket":
        # Smooth C-shaped binding cavity opening toward +x (rotate by angle_deg for any orientation)
        rx_out, ry_out = 0.5 * w, 0.5 * h
        rx_in, ry_in = 0.35 * w, 0.36 * h
        n_arc = 22
        outer_pts: List[Tuple[float, float]] = []
        # Outer arc from +52 deg through 180 deg to +308 deg
        for i in range(n_arc + 1):
            a = math.radians(52.0 + (256.0 * i / float(n_arc)))
            outer_pts.append((cx + rx_out * math.cos(a), cy + ry_out * math.sin(a)))
        inner_pts: List[Tuple[float, float]] = []
        # Inner cavity arc returning from 308 deg back to 52 deg (shifted toward +x so target sits inside cavity)
        in_cx = cx + 0.14 * w
        for i in range(n_arc + 1):
            a = math.radians(308.0 - (256.0 * i / float(n_arc)))
            inner_pts.append((in_cx + rx_in * math.cos(a), cy + ry_in * math.sin(a)))
        pts = [_rot_pt(px, py, cx, cy, angle_deg) for px, py in (outer_pts + inner_pts)]
        polygons.append(
            {
                "points": pts,
                "closed": True,
                "fill": fill_hex,
                "fill_opacity": op,
                "stroke": stroke_hex,
                "line_width": float(line_width),
                "layer": lay_s,
            }
        )
    elif k_low == "steric_wall":
        # Smooth crescent / convex steric barrier shield
        rx, ry = 0.5 * w, 0.5 * h
        pts_raw: List[Tuple[float, float]] = []
        n_s = 18
        for i in range(n_s + 1):
            t = -1.0 + 2.0 * (i / float(n_s))
            px = cx + rx * t
            py = cy - ry * 0.45 * (1.0 - t * t) - 0.18 * ry
            pts_raw.append((px, py))
        for i in range(n_s, -1, -1):
            t = -1.0 + 2.0 * (i / float(n_s))
            px = cx + rx * t
            py = cy + ry * 0.28 * (1.0 - 0.6 * t * t) + 0.16 * ry
            pts_raw.append((px, py))
        pts = [_rot_pt(px, py, cx, cy, angle_deg) for px, py in pts_raw]
        polygons.append(
            {
                "points": pts,
                "closed": True,
                "fill": fill_hex,
                "fill_opacity": op,
                "stroke": stroke_hex,
                "line_width": float(line_width),
                "layer": lay_s,
            }
        )
    elif k_low == "cone":
        # Tolman steric cone / wedge sector with apex at left-center fanning to right
        apex_x, apex_y = cx - 0.45 * w, cy
        r_cone = 0.90 * w
        half_ang = math.degrees(math.atan2(0.5 * h, max(1.0, r_cone)))
        pts_raw = [(apex_x, apex_y)]
        n_c = 16
        for i in range(n_c + 1):
            a = math.radians(-half_ang + 2.0 * half_ang * (i / float(n_c)))
            pts_raw.append((apex_x + r_cone * math.cos(a), apex_y + r_cone * math.sin(a)))
        pts = [_rot_pt(px, py, cx, cy, angle_deg) for px, py in pts_raw]
        polygons.append(
            {
                "points": pts,
                "closed": True,
                "fill": fill_hex,
                "fill_opacity": op,
                "stroke": stroke_hex,
                "line_width": float(line_width),
                "layer": lay_s,
            }
        )
    elif k_low == "surface":
        # Solid support / electrode / crystal face plane with standard diagonal hatching
        slab_h = max(0.32 * bl, 0.30 * h)
        x0, x1 = cx - 0.5 * w, cx + 0.5 * w
        y_top, y_bot = cy, cy + slab_h
        rect_pts = [_rot_pt(px, py, cx, cy, angle_deg) for px, py in ((x0, y_top), (x1, y_top), (x1, y_bot), (x0, y_bot))]
        polygons.append(
            {
                "points": rect_pts,
                "closed": True,
                "fill": fill_hex,
                "fill_opacity": max(0.10, op),
                "stroke": None,
                "line_width": 0.0,
                "layer": lay_s,
            }
        )
        p_t0 = _rot_pt(x0, y_top, cx, cy, angle_deg)
        p_t1 = _rot_pt(x1, y_top, cx, cy, angle_deg)
        lines.append({"x0": p_t0[0], "y0": p_t0[1], "x1": p_t1[0], "y1": p_t1[1], "color": stroke_hex, "line_width": max(1.6, float(line_width) * 1.25)})
        # Diagonal hatching ticks underneath top boundary
        step = max(6.0, 0.34 * bl)
        cur_x = x0 + 0.25 * step
        while cur_x < x1 - 0.1 * step:
            h0 = _rot_pt(cur_x, y_top, cx, cy, angle_deg)
            h1 = _rot_pt(max(x0, cur_x - 0.65 * slab_h), y_bot, cx, cy, angle_deg)
            lines.append({"x0": h0[0], "y0": h0[1], "x1": h1[0], "y1": h1[1], "color": stroke_hex, "line_width": 0.85})
            cur_x += step
    else:
        # Smooth organic shaded cloud / blob (gentle harmonic superellipse contour)
        rx, ry = 0.5 * w, 0.5 * h
        pts_raw = []
        n_b = 36
        for i in range(n_b):
            a = 2.0 * math.pi * (i / float(n_b))
            mod = 1.0 + 0.06 * math.cos(3.0 * a) + 0.04 * math.sin(2.0 * a)
            pts_raw.append((cx + rx * mod * math.cos(a), cy + ry * mod * math.sin(a)))
        pts = [_rot_pt(px, py, cx, cy, angle_deg) for px, py in pts_raw]
        polygons.append(
            {
                "points": pts,
                "closed": True,
                "fill": fill_hex,
                "fill_opacity": op,
                "stroke": stroke_hex if (stroke or dashed) else None,
                "line_width": float(line_width) if (stroke or dashed) else 0.0,
                "layer": lay_s,
            }
        )

    if label:
        lx_s = cx
        if k_low == "surface":
            ly = cy + max(0.32 * bl, 0.30 * h) + 0.48 * bl
        elif k_low == "pocket":
            if target and str(side or "behind").strip().lower() == "behind":
                # Place pocket label along outer left/upper-left flank so it never collides with top H-bond labels
                lx_s = cx - 0.34 * w
                ly = cy - 0.50 * h - 0.44 * bl
            else:
                ly = cy + 0.54 * h + 0.44 * bl
        elif k_low == "cone":
            ly = cy + 0.56 * h + 0.44 * bl
        else:
            ly = cy
        texts.append(
            make_vector_text(
                str(label),
                x=lx_s,
                y=ly,
                size=max(7.2, float(wb.caption_size or 9.0) * 0.90),
                color=stroke_hex,
                bold=True,
                auto_chem=True,
            )
        )

    sh_name = name or f"{k_low}_{len(wb._items) + 1}"
    v_item = _VectorDrawingItem(
        polygons=polygons,
        lines=lines,
        texts=texts,
        meta={
            "spatial_shape": {
                "kind": k_low,
                "target": target or "",
                "side": side,
                "angle_deg": float(angle_deg),
                "layer": lay_s,
            }
        },
        name=sh_name,
        semantic_role=f"spatial_{k_low}",
    )
    register_canvas_item(wb, v_item, to_back=(lay_s == "bg"))
    bb = v_item.bbox()
    return {
        "ok": True,
        "name": v_item.name,
        "kind": k_low,
        "layer": lay_s,
        "bbox_bl": [round(bb[0] / bl, 2), round(bb[1] / bl, 2), round(bb[2] / bl, 2), round(bb[3] / bl, 2)],
    }


def attach_sphere_cap(
    wb: Canvas,
    mol_name: str,
    atom_ref: Any,
    label: Optional[str] = None,
    *,
    shape: str = "sphere",
    color: str = "#2563EB",
    border_color: Optional[str] = None,
    bond_color: Optional[str] = None,
    bond_style: str = "",
    radius_bl: Optional[float] = None,
    stem_length_bl: Optional[float] = None,
    dir_hint: Union[str, int, float] = "auto",
    label_color: str = "#FFFFFF",
    label_size: Optional[float] = None,
    label_bold: bool = True,
    line_width: float = 1.15,
    flip_c6: bool = False,
    replace: Optional[bool] = None,
) -> Dict[str, Any]:
    """Attach a 3D shaded sphere (`sShaded`), resin bead, capsule, or geometric badge directly onto a bond site."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    nid = _resolve_atom_ref(wb, item, mol, atom_ref)
    bl = max(1.0, float(wb.bond_length or 25.2))
    eff_dir: Union[str, int, float] = dir_hint
    cap_site = nid

    # When targeting an existing single-bonded terminal atom/substituent (e.g. -CH3, -O, -Cl, -STol,
    # or dummy [*]), replace the terminal node in-place along its existing bond vector instead of
    # appending an unwanted extra CH2/heteroatom spacer bond (unless replace=False is explicitly asked).
    nd_t = mol._nodes.get(nid, {})
    has_explicit_lbl = bool(nd_t.get("label_spans") or nd_t.get("label"))
    cur_lbl = str(_node_symbol(nd_t) or nd_t.get("label") or "").strip()
    adj_bonds = [b for b in mol._bonds if str(b.get("b")) == nid or str(b.get("e")) == nid]
    is_terminal_single = len(adj_bonds) == 1 and str(adj_bonds[0].get("order", "1")) == "1"
    label_str = "" if label is None else str(label).strip()
    replace_end_nid: Optional[str] = None
    _is_replaceable_terminal = (
        not has_explicit_lbl  # implicit terminal -CH3 / -C
        or int(nd_t.get("element", 6)) in (0, 1, 7, 8, 9, 15, 16, 17, 35, 53)
        or str(nd_t.get("node_type") or "") == "Fragment"
        or cur_lbl.lower() == label_str.lower()
        or str(atom_ref).strip().lower() == cur_lbl.lower()
    )
    if is_terminal_single and replace is not False and (
        replace is True
        or (label is not None and label_str == "")
        or _is_replaceable_terminal
    ):
        b0 = adj_bonds[0]
        parent_id = str(b0["e"]) if str(b0["b"]) == nid else str(b0["b"])
        if parent_id in mol._nodes:
            px, py = float(mol._nodes[parent_id]["x"]), float(mol._nodes[parent_id]["y"])
            nx_t, ny_t = float(nd_t["x"]), float(nd_t["y"])
            if eff_dir == "auto":
                eff_dir = math.degrees(math.atan2(ny_t - py, nx_t - px))
            mol._stamp_recipe = None
            cap_site = parent_id
            replace_end_nid = nid

    # Chemical valence guard: never silently append a 5th covalent bond onto a saturated neutral carbon!
    if replace_end_nid is None:
        site_nd = mol._nodes.get(cap_site, {})
        if int(site_nd.get("element", 6)) == 6 and int(site_nd.get("charge", 0) or 0) == 0:
            order_sum = 0.0
            for b_chk in mol._bonds:
                if str(b_chk.get("b")) == cap_site or str(b_chk.get("e")) == cap_site:
                    o_str = str(b_chk.get("order", "1")).strip().lower()
                    order_sum += 1.5 if o_str in ("1.5", "aromatic") else float(o_str or 1.0)
            if order_sum >= 3.99:
                raise ValueError(
                    f"Cannot attach extra cap bond to already 4-valent carbon '{cap_site}' on '{item.name}' "
                    f"(current bond-order sum={order_sum:g}). Target a terminal substituent atom (or use SMILES map anchor ':1') instead."
                )

    # Respect explicit empty string label="" (blank 3D sphere, never print implicit carbon 'C'!)
    if label is None:
        eff_label = cur_lbl if (has_explicit_lbl and cur_lbl != "C") else ""
    else:
        eff_label = label_str

    kwargs: Dict[str, Any] = {
        "shape": str(shape or "sphere"),
        "dir": eff_dir,
        "display": str(bond_style or ""),
        "color": normalize_hex_color(color),
        "label_color": normalize_hex_color(label_color),
        "label_bold": bool(label_bold),
        "line_width": float(line_width),
        "flip_c6": bool(flip_c6),
    }
    if replace_end_nid is not None:
        kwargs["replace_end_id"] = replace_end_nid
    if label_size is not None:
        kwargs["label_size"] = float(label_size)
    if bond_color:
        kwargs["bond_color"] = normalize_hex_color(bond_color)
    if border_color is not None:
        kwargs["border"] = normalize_hex_color(border_color) if str(border_color).strip() else None
    if radius_bl is not None:
        kwargs["radius"] = float(radius_bl) * bl
    if stem_length_bl is not None:
        kwargs["length_bl"] = float(stem_length_bl)
    mol.cap(cap_site, eff_label, **kwargs)
    return {
        "ok": True,
        "mol": item.name,
        "site": nid,
        "shape": kwargs["shape"],
        "label": eff_label,
        "color": kwargs["color"],
    }


def add_biomed_motif(
    wb: Canvas,
    kind: str,
    *,
    target: Optional[str] = None,
    at_bl: Optional[Sequence[float]] = None,
    side: str = "right",
    size_bl: float = 2.6,
    width_bl: Optional[float] = None,
    height_bl: Optional[float] = None,
    angle_deg: Optional[float] = None,
    color: Optional[str] = None,
    accent: Optional[str] = None,
    label: Optional[str] = None,
    layer: Optional[str] = None,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Add a clean, pure-vector medicinal-chemistry / chemical-biology motif onto the Canvas.

    Supported kinds (with aliases):
      - 'pill'         : Two-tone tilted pharmaceutical capsule with crisp specular highlight
      - 'tablet'       : Scored circular pharmaceutical tablet
      - 'antibody'     : Classic two-tone Y-shaped mAb with Fab/Fc connection anchors (ADC ready)
      - 'receptor'     : Target protein / enzyme body with concave binding notch (PROTAC / inhibitor ready)
      - 'membrane'     : Phospholipid bilayer membrane (hydrophilic heads + hydrophobic wavy tails)
      - 'dna_helix'    : Intertwined double-helix segment with base-pair rungs
      - 'liposome'     : Double-shell drug-delivery liposome / PEGylated nanoparticle
      - 'cell'         : Soft double-walled eukaryotic cell silhouette with nucleus (defaults to 'bg')
      - 'mitochondria' : Outer oval membrane + inner folded cristae
      - 'bullseye'     : Concentric targeting bullseye emblem
    """
    raw_k = str(kind or "pill").strip().lower().replace("-", "_").replace(" ", "_")
    k = _BIOMED_ALIASES.get(raw_k, raw_k)
    if k not in BIOMED_MOTIF_KINDS:
        raise ValueError(f"Unknown biomed motif {kind!r}. Choices: {', '.join(BIOMED_MOTIF_KINDS)}")

    bl = max(1.0, float(wb.bond_length or 25.2))
    sz = max(1.1, float(size_bl)) * bl
    w = float(width_bl) * bl if width_bl is not None else (sz * 2.2 if k in ("membrane", "dna_helix") else sz)
    h = float(height_bl) * bl if height_bl is not None else (sz * 0.72 if k in ("membrane", "dna_helix") else sz)
    if k == "cell":
        if width_bl is None:
            w = max(sz * 1.9, 5.2 * bl)
        if height_bl is None:
            h = max(sz * 1.45, 4.0 * bl)

    eff_ang = float(angle_deg) if angle_deg is not None else (-32.0 if k == "pill" else 0.0)
    eff_layer = str(layer or ("bg" if k in ("cell", "membrane") else "mid")).strip().lower()
    if eff_layer not in ("bg", "mid", "foreground"):
        eff_layer = "mid"

    # Resolve center semantically from target or explicit coordinates
    if at_bl is not None and len(at_bl) >= 2:
        cx, cy = float(at_bl[0]) * bl, float(at_bl[1]) * bl
    elif target:
        t_it = wb.get(target)
        bx0, by0, bx1, by1 = t_it.bbox() if callable(getattr(t_it, "bbox", None)) else t_it.bbox
        tcx, tcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
        s_low = str(side or "right").strip().lower()
        if s_low == "behind":
            cx, cy = tcx, tcy
        elif s_low == "left":
            cx, cy = bx0 - 0.55 * w - 0.45 * bl, tcy
        elif s_low == "top":
            cx, cy = tcx, by0 - 0.55 * h - 0.45 * bl
        elif s_low == "bottom":
            cx, cy = tcx, by1 + 0.55 * h + 0.45 * bl
        else:
            cx, cy = bx1 + 0.55 * w + 0.45 * bl, tcy
    else:
        cx, cy = 0.0, 0.0

    polygons: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    lines: List[Dict[str, Any]] = []
    texts: List[_TextItem] = []
    anchors_pt: Dict[str, Tuple[float, float]] = {}

    def rp(px: float, py: float) -> Tuple[float, float]:
        return _rot_pt(px, py, cx, cy, eff_ang)

    if k == "pill":
        c1 = normalize_hex_color(color or "#2563EB")
        c2 = normalize_hex_color(accent or "#EFF6FF")
        stroke_c = "#1E3A8A" if not color else c1
        rad_p = 0.28 * sz
        half_body = 0.28 * sz
        n_arc = 24
        lw_p = style_metrics(wb)["lw"] * 1.15
        # Left colored half-capsule (rigorous closed semicircle + rectangle seam)
        l_pts: List[Tuple[float, float]] = [(cx, cy - rad_p)]
        for i in range(n_arc + 1):
            a = math.radians(-90.0 - 180.0 * (i / float(n_arc)))
            l_pts.append((cx - half_body + rad_p * math.cos(a), cy + rad_p * math.sin(a)))
        l_pts.append((cx, cy + rad_p))
        polygons.append(
            {
                "points": [rp(x, y) for x, y in l_pts],
                "closed": True,
                "fill": c1,
                "fill_opacity": 0.94,
                "stroke": stroke_c,
                "line_width": lw_p,
                "layer": eff_layer,
            }
        )
        # Right light half-capsule (exact mirror seam at x = cx)
        r_pts: List[Tuple[float, float]] = [(cx, cy - rad_p)]
        for i in range(n_arc + 1):
            a = math.radians(-90.0 + 180.0 * (i / float(n_arc)))
            r_pts.append((cx + half_body + rad_p * math.cos(a), cy + rad_p * math.sin(a)))
        r_pts.append((cx, cy + rad_p))
        polygons.append(
            {
                "points": [rp(x, y) for x, y in r_pts],
                "closed": True,
                "fill": c2,
                "fill_opacity": 0.98,
                "stroke": stroke_c,
                "line_width": lw_p,
                "layer": eff_layer,
            }
        )
        # Subtle glossy highlight bar across upper ridge
        gl0 = rp(cx - half_body * 0.72, cy - rad_p * 0.48)
        gl1 = rp(cx + half_body * 0.55, cy - rad_p * 0.48)
        lines.append({"x0": gl0[0], "y0": gl0[1], "x1": gl1[0], "y1": gl1[1], "color": "#FFFFFF", "line_width": max(1.1, 0.065 * sz)})
        anchors_pt["left"] = rp(cx - half_body - rad_p, cy)
        anchors_pt["right"] = rp(cx + half_body + rad_p, cy)

    elif k == "tablet":
        c1 = normalize_hex_color(color or "#EFF6FF")
        stroke_c = normalize_hex_color(accent or "#2563EB")
        rt = 0.42 * sz
        ovals.append(
            {
                "cx": cx,
                "cy": cy,
                "rx": rt,
                "ry": rt,
                "fill": c1,
                "fill_opacity": 0.96,
                "stroke": stroke_c,
                "line_width": 1.5,
                "layer": eff_layer,
            }
        )
        ovals.append(
            {
                "cx": cx,
                "cy": cy,
                "rx": rt * 0.80,
                "ry": rt * 0.80,
                "fill": None,
                "stroke": stroke_c,
                "line_width": 0.75,
                "dashed": False,
                "layer": eff_layer,
            }
        )
        s0 = rp(cx - rt * 0.68, cy)
        s1 = rp(cx + rt * 0.68, cy)
        lines.append({"x0": s0[0], "y0": s0[1], "x1": s1[0], "y1": s1[1], "color": stroke_c, "line_width": 1.2})
        anchors_pt["left"] = (cx - rt, cy)
        anchors_pt["right"] = (cx + rt, cy)

    elif k == "antibody":
        # Classic two-tone Y-shaped mAb (heavy chains + light chains) ready for ADC linker attachment
        c_heavy = normalize_hex_color(color or "#1D4ED8")
        c_light = normalize_hex_color(accent or "#60A5FA")
        lw_h = max(3.6, 0.12 * sz)
        lw_l = max(2.8, 0.095 * sz)
        stem_top = cy + 0.04 * sz
        stem_bot = cy + 0.56 * sz
        arm_dx = 0.44 * sz
        arm_top = cy - 0.46 * sz
        sep = 0.085 * sz

        # Pair of heavy chains (Fc stem + Fab arms)
        for sgn in (-1.0, 1.0):
            p0 = rp(cx + sgn * sep, stem_bot)
            p1 = rp(cx + sgn * sep, stem_top)
            p2 = rp(cx + sgn * (sep + arm_dx), arm_top)
            lines.append({"x0": p0[0], "y0": p0[1], "x1": p1[0], "y1": p1[1], "color": c_heavy, "line_width": lw_h})
            lines.append({"x0": p1[0], "y0": p1[1], "x1": p2[0], "y1": p2[1], "color": c_heavy, "line_width": lw_h})
            # Light chain parallel along upper outer Fab arm
            lp1 = rp(cx + sgn * (sep + 0.22 * arm_dx + 0.12 * sz), stem_top - 0.10 * sz)
            lp2 = rp(cx + sgn * (sep + 0.92 * arm_dx + 0.12 * sz), arm_top + 0.06 * sz)
            lines.append({"x0": lp1[0], "y0": lp1[1], "x1": lp2[0], "y1": lp2[1], "color": c_light, "line_width": lw_l})

        # Hinge disulfide bridges
        for dy_h in (0.14 * sz, 0.24 * sz):
            h0 = rp(cx - sep * 0.9, stem_top + dy_h)
            h1 = rp(cx + sep * 0.9, stem_top + dy_h)
            lines.append({"x0": h0[0], "y0": h0[1], "x1": h1[0], "y1": h1[1], "color": "#475569", "line_width": 1.1})

        anchors_pt["fab_left"] = rp(cx - sep - arm_dx, arm_top)
        anchors_pt["fab_right"] = rp(cx + sep + arm_dx, arm_top)
        anchors_pt["fc_bottom"] = rp(cx, stem_bot)
        anchors_pt["hinge_right"] = rp(cx + sep + 0.18 * sz, stem_top + 0.18 * sz)

    elif k == "receptor":
        # Rounded target protein / enzyme body with concave binding notch opening toward +x
        c_fill = normalize_hex_color(color or "#0D9488")
        c_stroke = normalize_hex_color(accent or c_fill)
        rx, ry = 0.52 * w, 0.46 * h
        pts_raw: List[Tuple[float, float]] = []
        n_arc = 28
        # Outer body from +38 deg around back (180 deg) to +322 deg
        for i in range(n_arc + 1):
            a = math.radians(38.0 + 284.0 * (i / float(n_arc)))
            # Subtle organic bi-lobe modulation
            lobe = 1.0 + 0.05 * math.cos(2.0 * a)
            pts_raw.append((cx + rx * lobe * math.cos(a), cy + ry * lobe * math.sin(a)))
        # Concave semicircular binding notch carved inward on +x side
        notch_r = 0.26 * min(w, h)
        notch_cx = cx + 0.44 * rx
        for i in range(15):
            a = math.radians(-85.0 - 190.0 * (i / 14.0))
            pts_raw.append((notch_cx + notch_r * math.cos(a), cy + notch_r * math.sin(a)))
        polygons.append(
            {
                "points": [rp(x, y) for x, y in pts_raw],
                "closed": True,
                "fill": c_fill,
                "fill_opacity": 0.20,
                "stroke": c_stroke,
                "line_width": 1.6,
                "layer": eff_layer,
            }
        )
        anchors_pt["pocket"] = rp(notch_cx, cy)
        anchors_pt["back"] = rp(cx - rx, cy)

    elif k == "membrane":
        # Phospholipid bilayer: top & bottom rows of polar heads + wavy hydrophobic double tails
        c_head = normalize_hex_color(color or "#0284C7")
        c_tail = normalize_hex_color(accent or "#94A3B8")
        r_head = max(3.6, 0.15 * bl)
        step = r_head * 2.35
        n_lipids = max(5, int(round(w / step)))
        span = (n_lipids - 1) * step
        x_start = cx - 0.5 * span
        y_top = cy - 0.42 * h
        y_bot = cy + 0.42 * h
        tail_len = max(5.0, 0.34 * h)

        for i in range(n_lipids):
            lx = x_start + i * step
            for y_row, sgn in ((y_top, 1.0), (y_bot, -1.0)):
                hp = rp(lx, y_row)
                ovals.append(
                    {
                        "cx": hp[0],
                        "cy": hp[1],
                        "rx": r_head,
                        "ry": r_head,
                        "fill": c_head,
                        "fill_opacity": 0.85,
                        "stroke": c_head,
                        "line_width": 0.7,
                        "layer": eff_layer,
                    }
                )
                for dx_t in (-0.34 * r_head, 0.34 * r_head):
                    t0 = rp(lx + dx_t, y_row + sgn * r_head)
                    t1 = rp(lx + dx_t * 1.45, y_row + sgn * (r_head + 0.5 * tail_len))
                    t2 = rp(lx + dx_t * 0.7, y_row + sgn * (r_head + tail_len))
                    lines.append({"x0": t0[0], "y0": t0[1], "x1": t1[0], "y1": t1[1], "color": c_tail, "line_width": 0.9})
                    lines.append({"x0": t1[0], "y0": t1[1], "x1": t2[0], "y1": t2[1], "color": c_tail, "line_width": 0.9})
        anchors_pt["top"] = rp(cx, y_top - r_head)
        anchors_pt["bottom"] = rp(cx, y_bot + r_head)

    elif k == "dna_helix":
        c1 = normalize_hex_color(color or "#2563EB")
        c2 = normalize_hex_color(accent or "#DC2626")
        n_pts = 44
        amp = 0.42 * h
        x0, x1 = cx - 0.5 * w, cx + 0.5 * w
        strand1: List[Tuple[float, float]] = []
        strand2: List[Tuple[float, float]] = []
        for i in range(n_pts):
            t = i / float(n_pts - 1)
            px = x0 + t * w
            phase = t * 3.0 * math.pi
            strand1.append(rp(px, cy + amp * math.sin(phase)))
            strand2.append(rp(px, cy - amp * math.sin(phase)))
        # Base-pair rungs at regular intervals
        n_rungs = 11
        for j in range(1, n_rungs):
            t = j / float(n_rungs)
            px = x0 + t * w
            phase = t * 3.0 * math.pi
            dy_r = amp * math.sin(phase)
            if abs(dy_r) > 0.14 * amp:
                p_a = rp(px, cy + dy_r * 0.92)
                p_b = rp(px, cy - dy_r * 0.92)
                lines.append({"x0": p_a[0], "y0": p_a[1], "x1": p_b[0], "y1": p_b[1], "color": "#94A3B8", "line_width": 1.15})
        polygons.append({"points": strand1, "closed": False, "stroke": c1, "line_width": 2.1, "layer": eff_layer})
        polygons.append({"points": strand2, "closed": False, "stroke": c2, "line_width": 2.1, "layer": eff_layer})
        anchors_pt["left"] = rp(x0, cy)
        anchors_pt["right"] = rp(x1, cy)

    elif k == "liposome":
        c1 = normalize_hex_color(color or "#0284C7")
        c2 = normalize_hex_color(accent or "#E0F2FE")
        r_out = 0.48 * sz
        r_in = 0.34 * sz
        ovals.append({"cx": cx, "cy": cy, "rx": r_out, "ry": r_out, "fill": c2, "fill_opacity": 0.45, "stroke": c1, "line_width": 1.8, "layer": eff_layer})
        ovals.append({"cx": cx, "cy": cy, "rx": r_in, "ry": r_in, "fill": "#FFFFFF", "fill_opacity": 0.92, "stroke": c1, "line_width": 1.2, "dashed": True, "layer": eff_layer})
        # Polar head dots around outer perimeter
        n_dots = 16
        r_dot = max(2.2, 0.055 * sz)
        for i in range(n_dots):
            a = 2.0 * math.pi * (i / float(n_dots))
            dx_d, dy_d = (r_out + 0.2 * r_dot) * math.cos(a), (r_out + 0.2 * r_dot) * math.sin(a)
            ovals.append({"cx": cx + dx_d, "cy": cy + dy_d, "rx": r_dot, "ry": r_dot, "fill": c1, "fill_opacity": 0.9, "stroke": None, "line_width": 0.0, "layer": eff_layer})
        anchors_pt["center"] = (cx, cy)
        anchors_pt["right"] = (cx + r_out, cy)

    elif k == "cell":
        c_mem = normalize_hex_color(color or "#0EA5E9")
        c_nuc = normalize_hex_color(accent or "#6366F1")
        rx, ry = 0.50 * w, 0.48 * h
        ovals.append({"cx": cx, "cy": cy, "rx": rx, "ry": ry, "fill": c_mem, "fill_opacity": 0.09, "stroke": c_mem, "line_width": 1.8, "layer": eff_layer})
        ovals.append({"cx": cx, "cy": cy, "rx": rx * 0.94, "ry": ry * 0.94, "fill": None, "stroke": c_mem, "line_width": 0.85, "dashed": True, "layer": eff_layer})
        # Soft offset nucleus
        ovals.append({"cx": cx - 0.14 * rx, "cy": cy + 0.05 * ry, "rx": 0.28 * rx, "ry": 0.28 * ry, "fill": c_nuc, "fill_opacity": 0.16, "stroke": c_nuc, "line_width": 1.2, "layer": eff_layer})
        anchors_pt["cytoplasm"] = (cx + 0.28 * rx, cy - 0.10 * ry)
        anchors_pt["nucleus"] = (cx - 0.14 * rx, cy + 0.05 * ry)

    elif k == "mitochondria":
        c1 = normalize_hex_color(color or "#EA580C")
        c2 = normalize_hex_color(accent or "#FFEDD5")
        rx, ry = 0.52 * sz, 0.30 * sz
        ovals.append({"cx": cx, "cy": cy, "rx": rx, "ry": ry, "fill": c2, "fill_opacity": 0.72, "stroke": c1, "line_width": 1.6, "layer": eff_layer})
        # Inner folded cristae wave
        cr_pts: List[Tuple[float, float]] = []
        n_c = 25
        for i in range(n_c):
            t = -0.82 + 1.64 * (i / float(n_c - 1))
            px = cx + rx * t
            py = cy + (0.58 * ry if i % 2 == 0 else -0.58 * ry) * math.sqrt(max(0.15, 1.0 - t * t))
            cr_pts.append(rp(px, py))
        polygons.append({"points": cr_pts, "closed": False, "stroke": c1, "line_width": 1.25, "layer": eff_layer})
        anchors_pt["center"] = (cx, cy)

    else:  # bullseye
        c1 = normalize_hex_color(color or "#DC2626")
        r_out = 0.45 * sz
        for frac, f_op in ((1.0, 0.12), (0.66, 0.22), (0.30, 0.85)):
            ovals.append({"cx": cx, "cy": cy, "rx": r_out * frac, "ry": r_out * frac, "fill": c1, "fill_opacity": f_op, "stroke": c1, "line_width": 1.35, "layer": eff_layer})
        anchors_pt["center"] = (cx, cy)

    if label:
        if k == "antibody":
            ly = cy + 0.56 * sz + 0.62 * bl
        elif k in ("pill", "membrane", "dna_helix", "bullseye", "receptor", "tablet", "liposome", "mitochondria"):
            ly = cy + 0.58 * h + 0.44 * bl
        else:
            ly = cy
        lx = cx
        texts.append(
            make_vector_text(
                str(label),
                x=lx,
                y=ly,
                size=max(8.2, float(wb.caption_size or 10.0) * 0.92),
                color=normalize_hex_color(color or "#0F172A"),
                bold=True,
                auto_chem=True,
            )
        )

    m_name = name or f"{k}_{len(wb._items) + 1}"
    v_item = _VectorDrawingItem(
        ovals=ovals,
        polygons=polygons,
        lines=lines,
        texts=texts,
        meta={"biomed_motif": {"kind": k, "angle_deg": eff_ang, "layer": eff_layer}},
        name=m_name,
        semantic_role=f"biomed_{k}",
    )
    register_canvas_item(wb, v_item, to_back=(eff_layer == "bg"))
    bb = v_item.bbox()
    return {
        "ok": True,
        "name": v_item.name,
        "kind": k,
        "layer": eff_layer,
        "anchors_bl": {ak: [round(ax / bl, 2), round(ay / bl, 2)] for ak, (ax, ay) in anchors_pt.items()},
        "bbox_bl": [round(bb[0] / bl, 2), round(bb[1] / bl, 2), round(bb[2] / bl, 2), round(bb[3] / bl, 2)],
    }


def add_atom_dot(
    wb: Canvas,
    mol_name: str,
    atom_refs: Union[int, str, Sequence[Union[int, str]]],
    *,
    color: str = "#DC2626",
    radius_bl: float = 0.14,
    hollow: bool = False,
    border_color: str = "#FFFFFF",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Place crisp colored tracking dot(s) directly on atom vertices (classic journal carbon-tracking dots)."""
    item, mol = _get_mol_item(wb, mol_name)
    refs = [atom_refs] if isinstance(atom_refs, (int, str)) else list(atom_refs or [])
    if not refs:
        raise ValueError("add_atom_dot requires at least one atom reference.")
    bl = max(1.0, float(wb.bond_length or 25.2))
    r_pt = max(1.8, float(radius_bl) * bl)
    col_hex = normalize_hex_color(color)
    bdr_hex = normalize_hex_color(border_color) if border_color else None

    ovals: List[Dict[str, Any]] = []
    marked: List[str] = []
    for ref in refs:
        nid = _resolve_atom_ref(wb, item, mol, int(ref) if isinstance(ref, str) and ref.strip().isdigit() else ref)
        nd = mol._nodes[nid]
        ax, ay = float(nd["x"]), float(nd["y"])
        ovals.append(
            {
                "cx": ax,
                "cy": ay,
                "rx": r_pt,
                "ry": r_pt,
                "fill": "#FFFFFF" if hollow else col_hex,
                "fill_opacity": 1.0,
                "stroke": col_hex if hollow else bdr_hex,
                "line_width": 1.2 if hollow else 0.7,
                "layer": "foreground",
            }
        )
        marked.append(nid)

    d_name = name or f"{item.name}_dot_{len(wb._items) + 1}"
    v_item = _VectorDrawingItem(
        ovals=ovals,
        meta={"atom_dot": {"mol": item.name, "nodes": marked, "color": col_hex}},
        name=d_name,
        semantic_role="atom_dot",
    )
    register_canvas_item(wb, v_item, to_back=False)
    return {"ok": True, "name": v_item.name, "mol": item.name, "nodes": marked, "color": col_hex}


def _resolve_relative_center(
    wb: Canvas,
    half_w: float,
    half_h: float,
    *,
    at_bl: Optional[Tuple[float, float]] = None,
    right_of: Optional[str] = None,
    left_of: Optional[str] = None,
    below: Optional[str] = None,
    above: Optional[str] = None,
    between: Optional[Sequence[str]] = None,
    align_y: Optional[str] = None,
    gap_bl: float = 0.85,
) -> Tuple[float, float]:
    bl = max(1.0, float(wb.bond_length or 25.2))
    gap_pt = float(gap_bl) * bl
    if at_bl is not None:
        return (float(at_bl[0]) * bl, float(at_bl[1]) * bl)
    if between and len(between) >= 2:
        bb_a = wb.get(str(between[0])).bbox
        bb_b = wb.get(str(between[1])).bbox
        cx = 0.5 * (bb_a[2] + bb_b[0])
        cy = 0.5 * (0.5 * (bb_a[1] + bb_a[3]) + 0.5 * (bb_b[1] + bb_b[3]))
        if align_y:
            b_ay = wb.get(str(align_y)).bbox
            cy = 0.5 * (b_ay[1] + b_ay[3])
        return (cx, cy)
    cx, cy = 0.0, 0.0
    if right_of:
        bb = wb.get(str(right_of)).bbox
        cx = bb[2] + gap_pt + half_w
        cy = 0.5 * (bb[1] + bb[3])
    elif left_of:
        bb = wb.get(str(left_of)).bbox
        cx = bb[0] - gap_pt - half_w
        cy = 0.5 * (bb[1] + bb[3])
    elif below:
        bb = wb.get(str(below)).bbox
        cx = 0.5 * (bb[0] + bb[2])
        cy = bb[3] + gap_pt + half_h
    elif above:
        bb = wb.get(str(above)).bbox
        cx = 0.5 * (bb[0] + bb[2])
        cy = bb[1] - gap_pt - half_h
    if align_y:
        b_ay = wb.get(str(align_y)).bbox
        cy = 0.5 * (b_ay[1] + b_ay[3])
    return (cx, cy)


def add_cycle_badge(
    wb: Canvas,
    label: str = "Catalysis",
    *,
    radius_bl: float = 1.65,
    color: Optional[str] = None,
    text_color: Optional[str] = None,
    fill: Optional[str] = None,
    fill_opacity: float = 0.0,
    line_width: Optional[float] = None,
    gap_deg: float = 38.0,
    gap_center_deg: float = -42.0,
    clockwise: bool = True,
    head_scale: float = 1.0,
    segments: int = 1,
    font_size: Optional[float] = None,
    bold: bool = True,
    at_bl: Optional[Tuple[float, float]] = None,
    right_of: Optional[str] = None,
    left_of: Optional[str] = None,
    below: Optional[str] = None,
    above: Optional[str] = None,
    between: Optional[Sequence[str]] = None,
    align_y: Optional[str] = None,
    gap_bl: float = 0.85,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Draw a clean single-ring catalytic cycle emblem with an open circular arrow and centered label.

    Angles use screen-Y-down polar convention (0=right, -45=upper-right, -90=top, 90=bottom).
    """
    bl = max(1.0, float(wb.bond_length or 25.2))
    m = style_metrics(wb)
    r = max(16.0, float(radius_bl) * bl)
    pal = getattr(wb, "_meta", {}).get("palette") if isinstance(getattr(wb, "_meta", None), dict) else None
    default_col = (pal or {}).get("accent") if isinstance(pal, dict) else None
    col_hex = normalize_hex_color(color or default_col or "#7E0066")
    txt_hex = normalize_hex_color(text_color or col_hex)
    lw = float(line_width if line_width is not None else max(1.9, float(m.get("lw_thick", m.get("lw", 1.2))) * 1.4))

    cx, cy = _resolve_relative_center(
        wb,
        r,
        r,
        at_bl=at_bl,
        right_of=right_of,
        left_of=left_of,
        below=below,
        above=above,
        between=between,
        align_y=align_y,
        gap_bl=gap_bl,
    )

    ovals: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    texts: List[Dict[str, Any]] = []

    if fill and float(fill_opacity) > 0.0:
        ovals.append({
            "cx": cx,
            "cy": cy,
            "rx": r * 0.94,
            "ry": r * 0.94,
            "fill": normalize_hex_color(fill),
            "fill_opacity": float(fill_opacity),
            "stroke": None,
            "line_width": 0.0,
            "layer": "bg",
        })

    # Circular arc(s) spanning (360 / segments - gap_deg), each ending cleanly with chord-aligned arrowhead
    n_arcs = max(1, min(4, int(segments or 1)))
    seg_span = 360.0 / float(n_arcs)
    half_gap = max(2.5, min(seg_span * 0.40, 0.5 * float(gap_deg)))
    gc = float(gap_center_deg)
    hs = max(0.5, min(2.5, float(head_scale)))
    hl = max(5.5, min(16.0, 0.175 * r * hs))
    hw = max(2.2, hl * 0.42)
    ang_trim_deg = math.degrees((0.46 * hl) / max(10.0, r))
    chord_deg = math.degrees((0.92 * hl) / max(10.0, r))

    for seg_idx in range(n_arcs):
        gc_i = gc + seg_idx * seg_span
        if clockwise:
            a_start = gc_i + half_gap
            a_end = gc_i - half_gap + seg_span
            a_arc_end = a_end - ang_trim_deg
            a_base = a_end - chord_deg
        else:
            a_start = gc_i - half_gap
            a_end = gc_i + half_gap - seg_span
            a_arc_end = a_end + ang_trim_deg
            a_base = a_end + chord_deg

        n_seg = max(24, int(round(72 / n_arcs)))
        arc_pts: List[Tuple[float, float]] = []
        for i in range(n_seg + 1):
            t = i / float(n_seg)
            ang = math.radians(a_start + (a_arc_end - a_start) * t)
            arc_pts.append((cx + r * math.cos(ang), cy + r * math.sin(ang)))
        polygons.append({
            "points": arc_pts,
            "fill": None,
            "stroke": col_hex,
            "line_width": lw,
            "closed": False,
            "layer": "foreground",
        })

        end_rad = math.radians(a_end)
        base_rad = math.radians(a_base)
        tip_x = cx + r * math.cos(end_rad)
        tip_y = cy + r * math.sin(end_rad)
        base_x = cx + r * math.cos(base_rad)
        base_y = cy + r * math.sin(base_rad)
        # Align arrowhead axis strictly to the arc chord from arrow-base to arrow-tip so large heads hug the circle!
        cdx, cdy = tip_x - base_x, tip_y - base_y
        clen = math.hypot(cdx, cdy)
        if clen > 1e-4:
            tx, ty = cdx / clen, cdy / clen
        else:
            tx, ty = (-math.sin(end_rad), math.cos(end_rad)) if clockwise else (math.sin(end_rad), -math.cos(end_rad))
        polygons.append(filled_arrowhead_polygon(tip_x, tip_y, tx, ty, color=col_hex, length=hl, half_width=hw, side="both"))

    # Centered multi-line text inside the cycle emblem
    raw_lines = [ln.strip() for ln in str(label or "").replace("\\n", "\n").splitlines() if ln.strip()]
    if raw_lines:
        fsz = float(font_size if font_size is not None else max(10.5, min(14.5, r * 0.30)))
        line_h = fsz * 1.26
        total_h = (len(raw_lines) - 1) * line_h
        # Baseline is ~0.34*fsz below vertical center of capital letters
        y_top_base = cy - 0.5 * total_h + 0.34 * fsz
        for li, ln_txt in enumerate(raw_lines):
            texts.append(
                make_vector_text(
                    ln_txt,
                    cx,
                    y_top_base + li * line_h,
                    size=fsz,
                    color=txt_hex,
                    bold=bold,
                    just="Center",
                )
            )

    b_name = name or f"cycle_badge_{len(wb._items) + 1}"
    v_item = _VectorDrawingItem(
        ovals=ovals,
        polygons=polygons,
        texts=texts,
        meta={"cycle_badge": {"label": label, "radius_bl": radius_bl, "color": col_hex}},
        name=b_name,
        semantic_role="cycle_badge",
    )
    register_canvas_item(wb, v_item, to_back=False)
    bb = v_item.bbox()
    return {
        "ok": True,
        "name": v_item.name,
        "bbox_bl": [round(bb[0] / bl, 2), round(bb[1] / bl, 2), round(bb[2] / bl, 2), round(bb[3] / bl, 2)],
    }


def add_block_arrow(
    wb: Canvas,
    *,
    length_bl: float = 1.65,
    shaft_height_bl: float = 0.24,
    head_length_bl: float = 0.52,
    head_height_bl: float = 0.58,
    angle_deg: float = 0.0,
    rounded_tail: bool = True,
    headless: bool = False,
    chevron_notch: Optional[float] = None,
    color: Optional[str] = None,
    above: Optional[str] = None,
    below: Optional[str] = None,
    label_size: Optional[float] = None,
    label_color: Optional[str] = None,
    at_bl: Optional[Tuple[float, float]] = None,
    right_of: Optional[str] = None,
    left_of: Optional[str] = None,
    below_item: Optional[str] = None,
    above_item: Optional[str] = None,
    between: Optional[Sequence[str]] = None,
    align_y: Optional[str] = None,
    gap_bl: float = 0.65,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Draw a modern sleek top-journal filled block flow arrow (rounded or flat tail, crisp chevron tip)."""
    bl = max(1.0, float(wb.bond_length or 25.2))
    pal = getattr(wb, "_meta", {}).get("palette") if isinstance(getattr(wb, "_meta", None), dict) else None
    default_col = (pal or {}).get("secondary") or (pal or {}).get("primary") if isinstance(pal, dict) else None
    col_hex = normalize_hex_color(color or default_col or "#4B6F94")

    tot_len = max(14.0, float(length_bl) * bl)
    hl = min(tot_len * 0.58, max(6.0, float(head_length_bl) * bl))
    sh = max(2.6, float(shaft_height_bl) * bl)
    hh = max(sh * 1.75, float(head_height_bl) * bl)

    rad = math.radians(float(angle_deg))
    ux, uy = math.cos(rad), -math.sin(rad)
    # Half extents for relative centering
    half_w = 0.5 * (abs(ux) * tot_len + abs(uy) * hh)
    half_h = 0.5 * (abs(uy) * tot_len + abs(ux) * hh)

    cx, cy = _resolve_relative_center(
        wb,
        half_w,
        half_h,
        at_bl=at_bl,
        right_of=right_of,
        left_of=left_of,
        below=below_item,
        above=above_item,
        between=between,
        align_y=align_y,
        gap_bl=gap_bl,
    )

    # Construct sleek filled arrow polygon in local frame centered at (0, 0) pointing +X
    x_tail = -0.5 * tot_len
    x_tip = 0.5 * tot_len
    x_neck = x_tip - hl
    eff_notch = (0.22 if rounded_tail else 0.0) if chevron_notch is None else max(0.0, min(0.45, float(chevron_notch)))
    x_notch = x_neck + eff_notch * hl
    r_tail = 0.5 * sh

    local_pts: List[Tuple[float, float]] = []
    if headless:
        # Solid flat flow bar (used on the left side of sandwich reaction arrows: SM —[light + cat]→ Prod)
        local_pts = [
            (x_tail, r_tail),
            (x_tail, -r_tail),
            (x_tip, -r_tail),
            (x_tip, r_tail),
        ]
    else:
        if rounded_tail:
            # Smooth semicircular tail cap from bottom (+90 deg -> +270 deg via left)
            cx_cap = x_tail + r_tail
            n_cap = 12
            for ci in range(n_cap + 1):
                a_c = math.pi * 0.5 + math.pi * (ci / float(n_cap))
                local_pts.append((cx_cap + r_tail * math.cos(a_c), r_tail * math.sin(a_c)))
        else:
            local_pts.append((x_tail, r_tail))
            local_pts.append((x_tail, -r_tail))

        local_pts.extend([
            (x_notch, -r_tail),
            (x_neck, -0.5 * hh),
            (x_tip, 0.0),
            (x_neck, 0.5 * hh),
            (x_notch, r_tail),
        ])

    # Rotate into screen coordinates (screen-Y-down: x' = x*ux - y*(-uy) = x*ux + y*uy? Wait: perpendicular of (ux, uy) is (-uy, ux))
    px_u, py_u = -uy, ux
    world_pts = [(cx + lx * ux + ly * px_u, cy + lx * uy + ly * py_u) for lx, ly in local_pts]

    polygons: List[Dict[str, Any]] = [
        {
            "points": world_pts,
            "fill": col_hex,
            "stroke": None,
            "line_width": 0.0,
            "closed": True,
            "layer": "foreground",
        }
    ]
    texts: List[Dict[str, Any]] = []
    lsz = float(label_size if label_size is not None else max(9.5, float(getattr(wb, "caption_size", 11.0) or 11.0)))
    lcol = normalize_hex_color(label_color or col_hex)
    if above and str(above).strip():
        texts.append(make_vector_text(str(above).strip(), cx, cy - 0.5 * hh - 5.5, size=lsz, color=lcol, just="Center"))
    if below and str(below).strip():
        texts.append(make_vector_text(str(below).strip(), cx, cy + 0.5 * hh + lsz + 3.0, size=lsz, color=lcol, just="Center"))

    a_name = name or f"block_arrow_{len(wb._items) + 1}"
    v_item = _VectorDrawingItem(
        polygons=polygons,
        texts=texts,
        meta={"block_arrow": {"length_bl": length_bl, "color": col_hex, "angle_deg": angle_deg}},
        name=a_name,
        semantic_role="block_arrow",
    )
    register_canvas_item(wb, v_item, to_back=False)
    bb = v_item.bbox()
    return {
        "ok": True,
        "name": v_item.name,
        "bbox_bl": [round(bb[0] / bl, 2), round(bb[1] / bl, 2), round(bb[2] / bl, 2), round(bb[3] / bl, 2)],
    }


def add_wave_bundle(
    wb: Canvas,
    *,
    count: int = 6,
    width_bl: float = 1.40,
    height_bl: float = 1.95,
    cycles: float = 5.0,
    amplitude_bl: float = 0.075,
    line_width: Optional[float] = None,
    color: Optional[str] = None,
    angle_deg: float = 0.0,
    arrow_head: bool = False,
    head_length: Optional[float] = None,
    head_width: Optional[float] = None,
    label: Optional[str] = None,
    label_side: str = "left",
    label_color: Optional[str] = None,
    label_size: Optional[float] = None,
    label_bold: bool = False,
    at_bl: Optional[Tuple[float, float]] = None,
    right_of: Optional[str] = None,
    left_of: Optional[str] = None,
    below: Optional[str] = None,
    above: Optional[str] = None,
    between: Optional[Sequence[str]] = None,
    align_y: Optional[str] = None,
    gap_bl: float = 0.45,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Draw a fully parametric pure-vector bundle of sinusoidal irradiation / photon / acoustic waves."""
    bl = max(1.0, float(wb.bond_length or 25.2))
    m = style_metrics(wb)
    n_waves = max(1, min(16, int(count)))
    w_pt = max(10.0, float(width_bl) * bl)
    h_pt = max(6.0, float(height_bl) * bl) if n_waves > 1 else max(4.0, 2.2 * float(amplitude_bl) * bl)
    amp_pt = max(0.8, float(amplitude_bl) * bl)
    cyc = max(1.0, float(cycles))
    lw = float(line_width if line_width is not None else max(1.0, float(m.get("lw", 1.4)) * 1.10))
    col_hex = normalize_hex_color(color or "#0281FF")

    rad = math.radians(float(angle_deg))
    ux, uy = math.cos(rad), -math.sin(rad)
    px_u, py_u = -uy, ux

    half_w = 0.5 * (abs(ux) * w_pt + abs(uy) * (h_pt + 2.0 * amp_pt))
    half_h = 0.5 * (abs(uy) * w_pt + abs(ux) * (h_pt + 2.0 * amp_pt))
    cx, cy = _resolve_relative_center(
        wb,
        half_w,
        half_h,
        at_bl=at_bl,
        right_of=right_of,
        left_of=left_of,
        below=below,
        above=above,
        between=between,
        align_y=align_y,
        gap_bl=gap_bl,
    )

    polygons: List[Dict[str, Any]] = []
    n_pts = max(48, int(round(cyc * 18)))
    hl_w = (
        float(head_length)
        if head_length is not None
        else (max(7.8, min(12.5, lw * 7.2)) if arrow_head else 0.0)
    )
    hw_w = (
        float(head_width)
        if head_width is not None
        else (hl_w * 0.27)
    )
    neck_w = min(2.8, 0.28 * hl_w) if arrow_head else 0.0
    eff_w = max(8.0, w_pt - (0.76 * hl_w + neck_w if arrow_head else 0.0))

    for wi in range(n_waves):
        y_off = 0.0 if n_waves == 1 else (-0.5 * h_pt + h_pt * (wi / float(n_waves - 1)))
        pts_world: List[Tuple[float, float]] = []
        for pi in range(n_pts + 1):
            t = pi / float(n_pts)
            lx = -0.5 * w_pt + eff_w * t
            ly = y_off + amp_pt * math.sin(2.0 * math.pi * cyc * t)
            pts_world.append((cx + lx * ux + ly * px_u, cy + lx * uy + ly * py_u))
        if arrow_head and neck_w > 0.2:
            # Short straight tangent neck connecting the sine end cleanly into the arrowhead notch
            nx_lx = -0.5 * w_pt + eff_w + neck_w + 0.12 * hl_w
            pts_world.append((cx + nx_lx * ux + y_off * px_u, cy + nx_lx * uy + y_off * py_u))
        polygons.append({
            "points": pts_world,
            "fill": None,
            "stroke": col_hex,
            "line_width": lw,
            "closed": False,
            "layer": "foreground",
        })
        if arrow_head:
            tip_lx = 0.5 * w_pt
            tip_x = cx + tip_lx * ux + y_off * px_u
            tip_y = cy + tip_lx * uy + y_off * py_u
            polygons.append(filled_arrowhead_polygon(tip_x, tip_y, ux, uy, color=col_hex, length=hl_w, half_width=hw_w, side="both"))

    texts: List[Dict[str, Any]] = []
    if label and str(label).strip():
        lsz_w = float(label_size if label_size is not None else max(10.5, float(getattr(wb, "caption_size", 12.0) or 12.0)))
        lcol_w = normalize_hex_color(label_color or col_hex)
        lside = str(label_side or "left").strip().lower()
        gap_w = 5.5
        if lside == "left":
            texts.append(make_vector_text(str(label).strip(), cx - half_w - gap_w, cy + 0.34 * lsz_w, size=lsz_w, color=lcol_w, bold=label_bold, just="Right"))
        elif lside == "right":
            texts.append(make_vector_text(str(label).strip(), cx + half_w + gap_w, cy + 0.34 * lsz_w, size=lsz_w, color=lcol_w, bold=label_bold, just="Left"))
        elif lside == "above":
            texts.append(make_vector_text(str(label).strip(), cx, cy - half_h - gap_w, size=lsz_w, color=lcol_w, bold=label_bold, just="Center"))
        else:
            texts.append(make_vector_text(str(label).strip(), cx, cy + half_h + lsz_w + 2.0, size=lsz_w, color=lcol_w, bold=label_bold, just="Center"))

    w_name = name or f"wave_bundle_{len(wb._items) + 1}"
    v_item = _VectorDrawingItem(
        polygons=polygons,
        texts=texts,
        meta={"wave_bundle": {"count": n_waves, "width_bl": width_bl, "height_bl": height_bl, "cycles": cyc, "color": col_hex}},
        name=w_name,
        semantic_role="wave_bundle",
    )
    register_canvas_item(wb, v_item, to_back=False)
    bb = v_item.bbox()
    return {
        "ok": True,
        "name": v_item.name,
        "count": n_waves,
        "bbox_bl": [round(bb[0] / bl, 2), round(bb[1] / bl, 2), round(bb[2] / bl, 2), round(bb[3] / bl, 2)],
    }


def add_atom_highlight(
    wb: Canvas,
    mol_name: str,
    *,
    atoms: Optional[Sequence[Any]] = None,
    match: Optional[str] = None,
    bonds: Optional[Sequence[Sequence[Any]]] = None,
    ring: Optional[str] = None,
    mode: str = "halo",
    color: str = "#93C5FD",
    opacity: float = 0.30,
    radius_bl: float = 0.44,
    width_bl: float = 0.48,
    stroke: Optional[str] = None,
    line_width: float = 1.15,
    dashed: bool = False,
    label: Optional[str] = None,
    label_color: Optional[str] = None,
    label_size: Optional[float] = None,
) -> Dict[str, Any]:
    """Apply translucent atom halos (with optional crisp circle stroke), bond capsules, or ring fills natively onto a Mol."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    sel_ids: List[str] = []
    if atoms:
        for aref in atoms:
            sel_ids.append(_resolve_atom_ref(wb, item, mol, aref))
    if match:
        for nid in _match_nodes_by_semantic_query(wb, item, mol, str(match)):
            if nid not in sel_ids:
                sel_ids.append(nid)
    ring_ids: Optional[List[str]] = None
    if ring:
        ring_ids = list(_match_nodes_by_semantic_query(wb, item, mol, str(ring)))
    bond_pairs: Optional[List[Tuple[str, str]]] = None
    if bonds:
        bond_pairs = []
        for bp in bonds:
            if isinstance(bp, (list, tuple)) and len(bp) >= 2:
                bond_pairs.append((_resolve_atom_ref(wb, item, mol, bp[0]), _resolve_atom_ref(wb, item, mol, bp[1])))
    if not sel_ids and not ring_ids and not bond_pairs:
        raise ValueError(f"atom_highlight found no matching atoms/bonds/ring on '{mol_name}'.")
    mol.highlight(
        sites=sel_ids or None,
        bonds=bond_pairs,
        ring=ring_ids,
        mode=mode,
        color=color,
        opacity=float(opacity),
        radius_bl=float(radius_bl),
        width_bl=float(width_bl),
        stroke=stroke,
        line_width=float(line_width),
        dashed=bool(dashed),
        label=label,
        label_color=label_color,
        label_size=label_size,
    )
    return {"ok": True, "mol": item.name, "atoms": sel_ids, "mode": mode, "color": color, "stroke": stroke}


def set_journal_palette(
    wb: Canvas,
    palette: str = "navy_plum",
    *,
    primary: Optional[str] = None,
    accent: Optional[str] = None,
    secondary: Optional[str] = None,
    apply_existing: bool = False,
) -> Dict[str, Any]:
    """Lock a restrained 2-color / 3-color top-journal palette on the live Canvas."""
    pk = str(palette or "navy_plum").strip().lower().replace("-", "_").replace(" ", "_")
    base = dict(JOURNAL_PALETTES.get(pk, JOURNAL_PALETTES["navy_plum"]))
    if primary:
        base["primary"] = normalize_hex_color(primary)
    if accent:
        base["accent"] = normalize_hex_color(accent)
    if secondary:
        base["secondary"] = normalize_hex_color(secondary)
    base["id"] = pk if pk in JOURNAL_PALETTES else "custom"

    if not hasattr(wb, "_meta") or not isinstance(wb._meta, dict):
        wb._meta = {}
    wb._meta["palette"] = base
    wb.default_skeleton_color = base["primary"]

    recolored: List[str] = []
    if apply_existing:
        for it in wb._items:
            if getattr(it, "kind", "") == "mol" and not getattr(it, "locked", False):
                it.mol.recolor(base["primary"])
                recolored.append(it.name)

    return {
        "ok": True,
        "palette": base,
        "available_palettes": sorted(JOURNAL_PALETTES.keys()),
        "recolored_items": recolored,
    }
