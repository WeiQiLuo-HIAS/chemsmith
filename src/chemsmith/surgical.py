"""ChemSmith v0.9.0 Core 1: Visual Snap Kernel, Chem-SoM Magnifier & In-Place Surgical Editing.

Pure engine core (zero harness glue, discipline-neutral):
1. Chem-SoM Magnifier (`render_mol_som`, `render_canvas_som`):
   Generates high-resolution annotated snapshots with crisp short tags (`1, 2, 3...` for atoms,
   `[4:OBn]` for expandable abbreviations, `b1...` for bonds, `M1/A1/T1` for canvas items) plus
   structured anchor tables so any human, plugin, or multimodal AI can point without guessing IDs.
2. Chemical Snap Kernel (`snap_point`):
   Snaps any raw canvas/normalized coordinate to the exact nearest atom vertex, bond midpoint,
   ring centroid, item handle, or alignment guide within a configurable BL tolerance.
3. In-Place Surgical Chemistry (`grow_substituent`, `batch_modify_sites`, `expand_abbreviation`,
   `contract_group`, `add_electronic_feature`, `set_special_bond`, `compute_and_annotate_cip`):
   Performs localized chemical edits directly on live Mol nodes/bonds without redrawing the rest
   of the molecule, preserving 99% of existing geometry, stereochemistry, styling, and locks.
"""

from __future__ import annotations

import copy
import io
import math
import re
import tempfile
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import rdDepictor

from .canvas.vector_doc import VRect, cdxml_text_to_vector_doc
from .render.png_renderer import render_png
from .superatom.fragment_engine import default_abbreviation_registry
from .workbench.canvas import Canvas, _CanvasItem
from .workbench.mol import Mol, _DEFAULT_BL
from .workbench.rich import normalize_hex_color

__all__ = [
    "COMMON_ABBR_SMILES",
    "resolve_abbr_smiles",
    "list_expandable_abbreviations",
    "extract_mol_anchors",
    "render_mol_som",
    "render_canvas_som",
    "snap_point",
    "grow_substituent",
    "batch_modify_sites",
    "expand_abbreviation",
    "contract_group",
    "add_electronic_feature",
    "set_special_bond",
    "compute_and_annotate_cip",
]


# ---------------------------------------------------------------------------
# 1. Universal Organic / Peptide / Ligand / Protecting-Group Abbreviation Map
#    Each entry maps canonical alias -> dummy-star SMILES `[*]-...`
# ---------------------------------------------------------------------------

COMMON_ABBR_SMILES: Dict[str, str] = {
    # Simple alkyl / aryl / fluorinated
    "Me": "[*]C",
    "Et": "[*]CC",
    "Pr": "[*]CCC",
    "nPr": "[*]CCC",
    "n-Pr": "[*]CCC",
    "iPr": "[*]C(C)C",
    "i-Pr": "[*]C(C)C",
    "Bu": "[*]CCCC",
    "nBu": "[*]CCCC",
    "n-Bu": "[*]CCCC",
    "iBu": "[*]CC(C)C",
    "i-Bu": "[*]CC(C)C",
    "sBu": "[*]C(C)CC",
    "s-Bu": "[*]C(C)CC",
    "tBu": "[*]C(C)(C)C",
    "t-Bu": "[*]C(C)(C)C",
    "Cy": "[*]C1CCCCC1",
    "cHex": "[*]C1CCCCC1",
    "Ph": "[*]c1ccccc1",
    "Tol": "[*]c1ccc(C)cc1",
    "p-Tol": "[*]c1ccc(C)cc1",
    "Mes": "[*]c1c(C)cc(C)cc1C",
    "C6F5": "[*]c1c(F)c(F)c(F)c(F)c1F",
    "Bn": "[*]Cc1ccccc1",
    "PMB": "[*]Cc1ccc(OC)cc1",
    "All": "[*]CC=C",
    "Allyl": "[*]CC=C",
    "Vinyl": "[*]C=C",
    "CF3": "[*]C(F)(F)F",
    "CHF2": "[*]C(F)F",
    "OCF3": "[*]OC(F)(F)F",
    "Py": "[*]c1ccccn1",
    "2-Py": "[*]c1ccccn1",
    "3-Py": "[*]c1cccnc1",
    "4-Py": "[*]c1ccncc1",
    "Np": "[*]c1ccc2ccccc2c1",
    "1-Np": "[*]c1cccc2ccccc12",
    "2-Np": "[*]c1ccc2ccccc2c1",
    # Alkoxy / aryloxy / protected OH
    "OH": "[*]O",
    "OMe": "[*]OC",
    "OEt": "[*]OCC",
    "OiPr": "[*]OC(C)C",
    "OtBu": "[*]OC(C)(C)C",
    "OPh": "[*]Oc1ccccc1",
    "OBn": "[*]OCc1ccccc1",
    "OPMB": "[*]OCc1ccc(OC)cc1",
    "OAll": "[*]OCC=C",
    "OAc": "[*]OC(=O)C",
    "OBz": "[*]OC(=O)c1ccccc1",
    "OPiv": "[*]OC(=O)C(C)(C)C",
    "OTs": "[*]OS(=O)(=O)c1ccc(C)cc1",
    "OMs": "[*]OS(=O)(=O)C",
    "OTf": "[*]OS(=O)(=O)C(F)(F)F",
    "ONs": "[*]OS(=O)(=O)c1ccc([N+](=O)[O-])cc1",
    "OTMS": "[*]O[Si](C)(C)C",
    "OTES": "[*]O[Si](CC)(CC)CC",
    "OTBS": "[*]O[Si](C)(C)C(C)(C)C",
    "OTBDMS": "[*]O[Si](C)(C)C(C)(C)C",
    "OTIPS": "[*]O[Si](C(C)C)(C(C)C)C(C)C",
    "OTBDPS": "[*]O[Si](c1ccccc1)(c1ccccc1)C(C)(C)C",
    "OMOM": "[*]OCOC",
    "OSEM": "[*]OCOCC[Si](C)(C)C",
    "OTHP": "[*]OC1CCCCO1",
    # Acyl / sulfonyl / silyl / carbamate protecting groups
    "Ac": "[*]C(=O)C",
    "Bz": "[*]C(=O)c1ccccc1",
    "Piv": "[*]C(=O)C(C)(C)C",
    "Boc": "[*]C(=O)OC(C)(C)C",
    "Cbz": "[*]C(=O)OCc1ccccc1",
    "Fmoc": "[*]C(=O)OCC1c2ccccc2-c2ccccc21",
    "Alloc": "[*]C(=O)OCC=C",
    "Troc": "[*]C(=O)OCC(Cl)(Cl)Cl",
    "Ts": "[*]S(=O)(=O)c1ccc(C)cc1",
    "Ms": "[*]S(=O)(=O)C",
    "Tf": "[*]S(=O)(=O)C(F)(F)F",
    "Ns": "[*]S(=O)(=O)c1ccc([N+](=O)[O-])cc1",
    "TMS": "[*][Si](C)(C)C",
    "TES": "[*][Si](CC)(CC)CC",
    "TBS": "[*][Si](C)(C)C(C)(C)C",
    "TBDMS": "[*][Si](C)(C)C(C)(C)C",
    "TIPS": "[*][Si](C(C)C)(C(C)C)C(C)C",
    "TBDPS": "[*][Si](c1ccccc1)(c1ccccc1)C(C)(C)C",
    "MOM": "[*]COC",
    "SEM": "[*]COCC[Si](C)(C)C",
    "THP": "[*]C1CCCCO1",
    # Sulfur / nitrogen / boron / phosphorus / carbonyl functional groups
    "SMe": "[*]SC",
    "SEt": "[*]SCC",
    "SPh": "[*]Sc1ccccc1",
    "STol": "[*]Sc1ccc(C)cc1",
    "SO2Me": "[*]S(=O)(=O)C",
    "SO2Ph": "[*]S(=O)(=O)c1ccccc1",
    "SO2Tol": "[*]S(=O)(=O)c1ccc(C)cc1",
    "NH2": "[*]N",
    "NHMe": "[*]NC",
    "NMe2": "[*]N(C)C",
    "NEt2": "[*]N(CC)CC",
    "NHAc": "[*]NC(=O)C",
    "NHBoc": "[*]NC(=O)OC(C)(C)C",
    "NHCbz": "[*]NC(=O)OCc1ccccc1",
    "NHFmoc": "[*]NC(=O)OCC1c2ccccc2-c2ccccc21",
    "NPhth": "[*]N1C(=O)c2ccccc2C1=O",
    "Phth": "[*]N1C(=O)c2ccccc2C1=O",
    "NO2": "[*][N+](=O)[O-]",
    "CN": "[*]C#N",
    "N3": "[*]N=[N+]=[N-]",
    "CO2H": "[*]C(=O)O",
    "COOH": "[*]C(=O)O",
    "CO2Me": "[*]C(=O)OC",
    "COOMe": "[*]C(=O)OC",
    "CO2Et": "[*]C(=O)OCC",
    "COOEt": "[*]C(=O)OCC",
    "CO2tBu": "[*]C(=O)OC(C)(C)C",
    "CO2Bn": "[*]C(=O)OCc1ccccc1",
    "CONMe2": "[*]C(=O)N(C)C",
    "CHO": "[*]C=O",
    "Bpin": "[*]B1OC(C)(C)C(C)(C)O1",
    "B(OH)2": "[*]B(O)O",
    "PPh2": "[*]P(c1ccccc1)c1ccccc1",
    "PPh3": "[*][P+](c1ccccc1)(c1ccccc1)c1ccccc1",
    "PCy2": "[*]P(C1CCCCC1)C1CCCCC1",
}

_ABBR_LOWER_LOOKUP: Dict[str, str] = {k.lower(): k for k in COMMON_ABBR_SMILES}

# Reversed left-facing displays (e.g. "BnO" -> "OBn", "HO" -> "OH", "F3C" -> "CF3")
_REVERSED_LABEL_MAP: Dict[str, str] = {
    "ho": "OH",
    "meo": "OMe",
    "eto": "OEt",
    "bno": "OBn",
    "bzo": "OBz",
    "aco": "OAc",
    "pivo": "OPiv",
    "tso": "OTs",
    "mso": "OMs",
    "tfo": "OTf",
    "tbso": "OTBS",
    "tbdmso": "OTBS",
    "tipso": "OTIPS",
    "tbdpso": "OTBDPS",
    "tmso": "OTMS",
    "teso": "OTES",
    "pmbo": "OPMB",
    "momo": "OMOM",
    "semo": "OSEM",
    "thpo": "OTHP",
    "pho": "OPh",
    "f3c": "CF3",
    "f3co": "OCF3",
    "o2n": "NO2",
    "nc": "CN",
    "h2n": "NH2",
    "me2n": "NMe2",
    "et2n": "NEt2",
    "acnh": "NHAc",
    "bochn": "NHBoc",
    "cbzhn": "NHCbz",
    "fmochn": "NHFmoc",
    "tols": "STol",
    "phs": "SPh",
    "mes": "SMe",
    "ets": "SEt",
    "pinb": "Bpin",
    "meo2c": "CO2Me",
    "eto2c": "CO2Et",
    "ho2c": "CO2H",
    "ohc": "CHO",
}


def resolve_abbr_smiles(label: str) -> Optional[Tuple[str, str]]:
    """Resolve a chemical group abbreviation (personal custom registry first, then built-in & flipped forms)."""
    raw = str(label or "").strip()
    if not raw:
        return None
    # Strip leading/trailing whitespace or punctuation like "-"
    clean = raw.strip(" -·•")
    low = clean.lower()
    # 1. User / Agent persistent custom nickname registry (~/.chemsmith/custom_nicknames.json)
    try:
        from .chem_polish import lookup_custom_nickname

        custom_hit = lookup_custom_nickname(clean)
        if custom_hit is not None and custom_hit[1]:
            return custom_hit
    except Exception:
        pass
    if low in _ABBR_LOWER_LOOKUP:
        canon = _ABBR_LOWER_LOOKUP[low]
        return canon, COMMON_ABBR_SMILES[canon]
    if low in _REVERSED_LABEL_MAP:
        canon = _REVERSED_LABEL_MAP[low]
        if canon in COMMON_ABBR_SMILES:
            return canon, COMMON_ABBR_SMILES[canon]
    # Fallback to AbbreviationRegistry from packs
    reg = default_abbreviation_registry()
    entry = reg.get(clean)
    if entry is not None:
        return entry.label, entry.smiles
    for e in reg.entries:
        if e.label.lower() == low:
            return e.label, e.smiles
    return None


def list_expandable_abbreviations() -> List[str]:
    """Return sorted list of all built-in expandable chemical abbreviations."""
    names = set(COMMON_ABBR_SMILES.keys())
    try:
        reg = default_abbreviation_registry()
        for e in reg.entries:
            names.add(e.label)
    except Exception:
        pass
    return sorted(names)


# ---------------------------------------------------------------------------
# 2. Internal Mol / Canvas Helpers
# ---------------------------------------------------------------------------

_PT = Chem.GetPeriodicTable()


def _get_mol_item(wb: Canvas, mol_name: str) -> Tuple[_CanvasItem, Mol]:
    for it in wb._items:
        if it.kind == "mol" and (it.name == mol_name or it.item_id == mol_name):
            return it, it.mol
    raise KeyError(f"Molecule '{mol_name}' not found on canvas.")


def _check_not_locked(item: _CanvasItem) -> None:
    if bool(getattr(item, "locked", False)):
        raise PermissionError(
            f"Object '{item.name}' is physically locked (locked=True) and cannot be modified until unlocked."
        )


def _mol_adjacency(mol: Mol) -> Dict[str, List[Tuple[str, Dict[str, Any]]]]:
    adj: Dict[str, List[Tuple[str, Dict[str, Any]]]] = {nid: [] for nid in mol._nodes}
    for b in mol._bonds:
        u, v = str(b.get("b", "")), str(b.get("e", ""))
        if u in adj and v in adj:
            adj[u].append((v, b))
            adj[v].append((u, b))
    return adj


def _node_symbol(nd: Dict[str, Any]) -> str:
    spans = nd.get("label_spans")
    if spans:
        txt = "".join(
            str(getattr(sp, "text", None) if not isinstance(sp, dict) else sp.get("text", ""))
            for sp in spans
        ).strip()
        if txt:
            return txt
    lbl = str(nd.get("label_display") or "").strip()
    if lbl:
        return lbl
    z = int(nd.get("element", 6) or 6)
    if z <= 0:
        return "*"
    try:
        return _PT.GetElementSymbol(z)
    except Exception:
        return "C"


def _build_aligned_vdoc(wb: Canvas, pad_pt: float) -> Tuple[Any, float, float]:
    """Build a VectorDoc with exact (off_x, off_y) offset from canvas pt coordinates into VectorDoc pt coordinates."""
    bbs = [it.bbox() for it in wb._items]
    if bbs:
        fw = max(120.0, (max(b[2] for b in bbs) - min(b[0] for b in bbs)) + 2.0 * pad_pt)
        fh = max(100.0, (max(b[3] for b in bbs) - min(b[1] for b in bbs)) + 2.0 * pad_pt)
    else:
        fw, fh = 320.0, 220.0
    xml_txt, page_w, page_h, meta = wb._build_cdxml(
        margin_pt=pad_pt,
        frame_width_pt=fw,
        frame_height_pt=fh,
        white_frame=True,
        center_in_frame=False,
    )
    vdoc = cdxml_text_to_vector_doc(xml_txt, pad=0.0)
    frame_vr = next(
        (
            it_v
            for it_v in vdoc.items
            if isinstance(it_v, VRect)
            and it_v.fill is None
            and (it_v.stroke or "").upper() == "#FFFFFF"
            and abs((it_v.x2 - it_v.x1) - page_w) < 2.5
            and abs((it_v.y2 - it_v.y1) - page_h) < 2.5
        ),
        None,
    )
    off_x = float(meta.get("offset_dx", 0.0)) + (float(frame_vr.x1) if frame_vr is not None else 0.0)
    off_y = float(meta.get("offset_dy", 0.0)) + (float(frame_vr.y1) if frame_vr is not None else 0.0)
    return vdoc, off_x, off_y


def _find_small_rings(mol: Mol, max_len: int = 8) -> List[List[str]]:
    """Return simple chordless/small cycles of length 3..max_len in `mol`."""
    adj = _mol_adjacency(mol)
    node_ids = sorted(mol._nodes.keys(), key=lambda x: (len(x), x))
    rings: List[List[str]] = []
    seen_sets: Set[frozenset] = set()

    for start in node_ids:
        stack: List[Tuple[str, List[str]]] = [(start, [start])]
        while stack:
            cur, path = stack.pop()
            if len(path) > max_len:
                continue
            for nxt, _ in adj.get(cur, ()):
                if nxt == start and len(path) >= 3:
                    fset = frozenset(path)
                    if fset not in seen_sets:
                        seen_sets.add(fset)
                        rings.append(list(path))
                elif nxt not in path and nxt > start and len(path) < max_len:
                    stack.append((nxt, path + [nxt]))
    # Keep smallest chordless cycles (skip fused outer perimeters that are unions of two smaller rings)
    rings.sort(key=len)
    basis: List[List[str]] = []
    for r in rings:
        rset = set(r)
        is_union = False
        for i in range(len(basis)):
            for j in range(i + 1, len(basis)):
                if rset <= (set(basis[i]) | set(basis[j])) and len(r) > max(len(basis[i]), len(basis[j])):
                    is_union = True
                    break
            if is_union:
                break
        if not is_union:
            basis.append(r)
    return basis


def _resolve_atom_ref(
    wb: Canvas,
    mol_item: _CanvasItem,
    mol: Mol,
    atom_ref: Union[int, str, Tuple[float, float], Dict[str, Any]],
) -> str:
    """Resolve a human/AI atom reference (SoM int index 1..N, node_id, site name, 'para', or (x_bl, y_bl)) to node_id."""
    anchors = extract_mol_anchors(wb, mol_item.name)["atoms"]
    by_som = {str(a["som"]): a["node_id"] for a in anchors}
    by_id = {a["node_id"]: a["node_id"] for a in anchors}

    # Tuple/list or dict coordinates -> chemical snap
    if isinstance(atom_ref, (tuple, list)) and len(atom_ref) == 2:
        snapped = snap_point(wb, float(atom_ref[0]), float(atom_ref[1]), mol_name=mol_item.name, prefer="atom")
        if snapped and snapped.get("node_id"):
            return str(snapped["node_id"])
        raise ValueError(f"No atom near coordinate {atom_ref} on '{mol_item.name}'.")
    if isinstance(atom_ref, dict):
        if "node_id" in atom_ref and str(atom_ref["node_id"]) in by_id:
            return str(atom_ref["node_id"])
        if "som" in atom_ref and str(atom_ref["som"]) in by_som:
            return by_som[str(atom_ref["som"])]
        if "x_bl" in atom_ref and "y_bl" in atom_ref:
            return _resolve_atom_ref(wb, mol_item, mol, (float(atom_ref["x_bl"]), float(atom_ref["y_bl"])))

    if isinstance(atom_ref, int):
        key = str(atom_ref)
        if key in by_som:
            return by_som[key]
        if key in by_id:
            return key
        raise KeyError(f"SoM atom index {atom_ref} out of range for '{mol_item.name}' (1..{len(anchors)}).")

    s = str(atom_ref).strip()
    if s.startswith("#"):
        s = s[1:].strip()
    if ":" in s and s.split(":", 1)[0] == mol_item.name:
        s = s.split(":", 1)[1].strip()
    # Keep pure numeric strings ("2") 100% consistent with int(2): SoM index first, then raw node_id.
    if s.isdigit():
        if s in by_som:
            return by_som[s]
        if s in by_id:
            return s
    if s in by_id:
        return s
    if s in by_som:
        return by_som[s]

    # Try Mol role / site aliases (e.g. "C1", "C2", "n_0", "O2")
    try:
        nid = mol._resolve_site_id(s)
        if nid in mol._nodes:
            return nid
    except Exception:
        pass

    # Try chemical role match in anchors (e.g. "para", "ortho", "meta", "C2")
    low = s.lower()
    if low in ("leftmost", "left", "first"):
        return min(anchors, key=lambda a: (float(a["x_pt"]), float(a["y_pt"])))["node_id"]
    if low in ("rightmost", "right", "last"):
        return max(anchors, key=lambda a: (float(a["x_pt"]), -float(a["y_pt"])))["node_id"]
    if low in ("topmost", "top"):
        return min(anchors, key=lambda a: (float(a["y_pt"]), float(a["x_pt"])))["node_id"]
    if low in ("bottommost", "bottom"):
        return max(anchors, key=lambda a: (float(a["y_pt"]), -float(a["x_pt"])))["node_id"]

    # Also match flipped left-side group labels (e.g. querying "OTf" finds "TfO", "STol" finds "TolS", "OMe" finds "MeO")
    from .workbench.mol import _unflip_right_chem_label, flip_left_chem_label

    flipped_q = ""
    unflipped_q = ""
    try:
        flipped_q = str(flip_left_chem_label(s) or "").strip().lower()
        unflipped_q = str(_unflip_right_chem_label(s) or "").strip().lower()
    except Exception:
        pass
    for a in anchors:
        if low in [r.lower() for r in a.get("roles", [])]:
            return a["node_id"]
        a_lbl = a.get("label", "").lower()
        if a_lbl == low or (flipped_q and a_lbl == flipped_q) or (unflipped_q and a_lbl == unflipped_q):
            return a["node_id"]
        if a_lbl:
            try:
                if (
                    str(flip_left_chem_label(a.get("label", "")) or "").strip().lower() == low
                    or str(_unflip_right_chem_label(a.get("label", "")) or "").strip().lower() == low
                ):
                    return a["node_id"]
            except Exception:
                pass

    # Common heteroatom/group shorthands (valence-accurate: "OH" matches hydroxyl -OH, NEVER carbonyl =O!)
    _GROUP_H_SPEC = {
        "oh": (8, 1), "ho": (8, 1),
        "nh2": (7, 2), "h2n": (7, 2),
        "nh": (7, 1), "hn": (7, 1),
        "sh": (16, 1), "hs": (16, 1),
        "=o": (8, 0), "carbonyl_o": (8, 0), "oxo": (8, 0),
    }
    if low in _GROUP_H_SPEC:
        want_el, want_h = _GROUP_H_SPEC[low]
        adj_q = _mol_adjacency(mol)

        def _approx_h(a_entry: Dict[str, Any]) -> int:
            nid_q = a_entry["node_id"]
            nd_q = mol._nodes.get(nid_q, {})
            if nd_q.get("num_h") is not None:
                return int(nd_q["num_h"])
            bo_q = sum(float(bd_q.get("order", 1.0) or 1.0) for _, bd_q in adj_q.get(nid_q, ()))
            val_q = {7: 3, 8: 2, 16: 2}.get(want_el, 2)
            return max(0, int(round(val_q - bo_q - abs(int(nd_q.get("charge", 0) or 0)))))

        cands_exact = [a for a in anchors if int(a.get("element", 0)) == want_el and _approx_h(a) == want_h]
        if cands_exact:
            return cands_exact[0]["node_id"]
        cands_g = [a for a in anchors if int(a.get("element", 0)) == want_el and int(a.get("degree", 0)) <= 2]
        if cands_g:
            return cands_g[0]["node_id"]

    # Element-indexed topological aliases (e.g. "C1", "C2", "O1", "N1") on any generic molecule
    m_el_idx = re.fullmatch(r"([A-Z][a-z]?)(\d+)", s)
    if m_el_idx:
        sym_q, idx_q = m_el_idx.group(1), int(m_el_idx.group(2))
        if idx_q >= 1:
            pt = Chem.GetPeriodicTable()
            try:
                z_q = pt.GetAtomicNumber(sym_q)
            except Exception:
                z_q = 0
            if z_q > 0:
                same_el = [a for a in anchors if int(a.get("element", 0)) == z_q]
                if idx_q <= len(same_el):
                    return same_el[idx_q - 1]["node_id"]

    raise KeyError(f"Could not resolve atom reference '{atom_ref}' on '{mol_item.name}'.")


_PERIODIC_ELEMENTS: Set[str] = {
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
    "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds",
    "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
}


def _is_simple_atom_or_hydride_label(label: str) -> bool:
    """Return True iff label is a plain single periodic-table element or trivial hydride/charge form."""
    s = str(label or "").strip()
    if not s:
        return True
    _SIMPLE = {
        "C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B", "Si", "H",
        "OH", "HO", "NH", "HN", "NH2", "H2N", "NH3", "H3N", "SH", "HS",
        "PH", "HP", "PH2", "H2P", "BH", "HB", "BH2", "H2B",
        "CH", "HC", "CH2", "H2C", "CH3", "H3C", "D", "T", "2H", "3H",
        "OH2", "H2O",
    }
    if s in _SIMPLE:
        return True
    # Strip trailing formal charge markers like +, -, 2+, 2-, 3+
    base = re.sub(r"[0-9]*[+\-\u2212]+$", "", s).strip()
    if base in _SIMPLE:
        return True
    # Strip leading isotope mass prefix like 13C, 15N, 18O, 2H
    m_iso = re.match(r"^(?:\^?\{?\d{1,3}\}?)([A-Z][a-z]?)$", base)
    if m_iso:
        base = m_iso.group(1)
    return base in _PERIODIC_ELEMENTS


def _audit_unresolved_mol_labels(mol: Mol) -> List[str]:
    """Return deduplicated list of unresolved abbreviation/placeholder/Markush labels on a live Mol."""
    unresolved: List[str] = []
    seen: Set[str] = set()

    def _add(tok: str) -> None:
        t = str(tok or "").strip() or "*"
        if t not in seen:
            seen.add(t)
            unresolved.append(t)

    for nd in (mol._nodes or {}).values():
        lbl = _node_symbol(nd)
        if nd.get("is_markush"):
            _add(lbl or "R")
            continue
        ntype = str(nd.get("node_type") or "")
        if ntype in ("Fragment", "GenericNickname", "Nickname") or nd.get("inner_fragment") is not None:
            _add(lbl or "*")
            continue
        raw_z = nd.get("element", 6)
        try:
            z = int(raw_z) if raw_z is not None else 6
        except Exception:
            z = 0
        if z <= 0:
            _add(lbl or "*")
            continue
        if int(nd.get("isotope", 0) or 0) > 0:
            continue
        if lbl and not _is_simple_atom_or_hydride_label(lbl):
            _add(lbl)
    return unresolved


def _build_rdkit_from_mol(mol: Mol) -> Tuple[Optional[Chem.Mol], Dict[str, int], Dict[int, str]]:
    """Construct a best-effort RDKit Mol from live Mol._nodes/_bonds for CIP & topology analysis."""
    rw = Chem.RWMol()
    nid_to_idx: Dict[str, int] = {}
    idx_to_nid: Dict[int, str] = {}
    pt = Chem.GetPeriodicTable()
    for nid, nd in mol._nodes.items():
        lbl = _node_symbol(nd)
        iso = int(nd.get("isotope", 0) or 0)
        raw_z = nd.get("element", 6)
        z = int(raw_z) if raw_z is not None else 6
        if nd.get("is_markush") or nd.get("node_type") in ("Fragment", "GenericNickname", "Nickname") or nd.get("inner_fragment") is not None:
            z = 0  # dummy for superatom unless resolved
        elif z <= 0:
            z = 0
        elif iso > 0:
            pass  # Explicit isotope-labeled real element (e.g. 13C, 15N, 18O, D/2H, T/3H)
        elif lbl in ("D", "2H"):
            z, iso = 1, 2
        elif lbl in ("T", "3H"):
            z, iso = 1, 3
        elif lbl and not _is_simple_atom_or_hydride_label(lbl):
            # Superatom text label -> treat as dummy atom with high-priority placeholder
            z = 0
        elif lbl and re.fullmatch(r"[A-Z][a-z]?", re.sub(r"[0-9]*[+\-\u2212]+$", "", lbl).strip()):
            try:
                z_lbl = int(pt.GetAtomicNumber(re.sub(r"[0-9]*[+\-\u2212]+$", "", lbl).strip()))
                if z_lbl > 0:
                    z = z_lbl
            except Exception:
                pass
        atom = Chem.Atom(z)
        if iso > 0 and z > 0:
            atom.SetIsotope(iso)
        chg = int(nd.get("charge", 0) or 0)
        if chg:
            atom.SetFormalCharge(chg)
        rad = int(nd.get("radical", 0) or 0)
        if rad:
            atom.SetNumRadicalElectrons(rad)
        idx = rw.AddAtom(atom)
        nid_to_idx[nid] = idx
        idx_to_nid[idx] = nid

    bond_dirs: List[Tuple[int, int, str]] = []
    for b in mol._bonds:
        u, v = str(b.get("b", "")), str(b.get("e", ""))
        if u not in nid_to_idx or v not in nid_to_idx or u == v:
            continue
        iu, iv = nid_to_idx[u], nid_to_idx[v]
        if rw.GetBondBetweenAtoms(iu, iv) is not None:
            continue
        raw_ord = str(b.get("order", "1") or "1").strip().lower()
        if raw_ord in ("2", "2.0"):
            bt = Chem.BondType.DOUBLE
        elif raw_ord in ("3", "3.0"):
            bt = Chem.BondType.TRIPLE
        elif raw_ord == "1.5":
            bt = Chem.BondType.AROMATIC
        elif raw_ord == "dative":
            bt = Chem.BondType.DATIVE
        else:
            bt = Chem.BondType.SINGLE
        rw.AddBond(iu, iv, bt)
        disp = str(b.get("display", "") or "").lower()
        if "hash" in disp:
            bond_dirs.append((iu, iv, "down"))
        elif "wedge" in disp:
            bond_dirs.append((iu, iv, "up"))

    rmol = rw.GetMol()
    # Attach 2D conformer (flip Y because CDXML Y grows downward while RDKit 2D math Y grows upward)
    bl = max(float(mol.bond_length or _DEFAULT_BL), 1.0)
    conf = Chem.Conformer(rmol.GetNumAtoms())
    for nid, idx in nid_to_idx.items():
        nd = mol._nodes[nid]
        conf.SetAtomPosition(idx, (float(nd["x"]) / bl * 1.5, -float(nd["y"]) / bl * 1.5, 0.0))
    rmol.AddConformer(conf, assignId=True)
    for iu, iv, dkind in bond_dirs:
        bd = rmol.GetBondBetweenAtoms(iu, iv)
        if bd is not None:
            if bd.GetBeginAtomIdx() == iu:
                bd.SetBondDir(Chem.BondDir.BEGINWEDGE if dkind == "up" else Chem.BondDir.BEGINDASH)
            else:
                bd.SetBondDir(Chem.BondDir.BEGINWEDGE if dkind == "up" else Chem.BondDir.BEGINDASH)
    try:
        Chem.SanitizeMol(rmol)
        Chem.AssignChiralTypesFromBondDirs(rmol)
        try:
            Chem.DetectBondStereochemistry(rmol)
        except Exception:
            pass
        Chem.AssignStereochemistry(rmol, cleanIt=True, force=True)
        return rmol, nid_to_idx, idx_to_nid
    except Exception:
        try:
            rmol.UpdatePropertyCache(strict=False)
            Chem.GetSymmSSSR(rmol)
            Chem.AssignChiralTypesFromBondDirs(rmol)
            try:
                Chem.DetectBondStereochemistry(rmol)
            except Exception:
                pass
            Chem.AssignStereochemistry(rmol, cleanIt=True, force=True)
            return rmol, nid_to_idx, idx_to_nid
        except Exception:
            return None, nid_to_idx, idx_to_nid


def _build_expanded_rdkit_with_audit(mol: Mol) -> Tuple[Optional[Chem.Mol], List[str]]:
    """Expand all registered built-in/custom abbreviations in memory and audit any unresolved labels.

    Returns `(rdkit_mol, unresolved_labels)`. Whenever ANY unresolved abbreviation, placeholder,
    or Markush group remains (or any dummy atom `*` survives), returns `(None, unresolved_labels)`
    so downstream MW/formula/stoichiometry calculations NEVER silently omit unknown groups.
    """
    needs_expand = False
    for nd in (mol._nodes or {}).values():
        if int(nd.get("isotope", 0) or 0) > 0:
            continue
        lbl = _node_symbol(nd)
        if nd.get("node_type") in ("Fragment", "GenericNickname", "Nickname") or nd.get("inner_fragment") is not None:
            if lbl and resolve_abbr_smiles(lbl) is not None:
                needs_expand = True
                break
        if lbl and not _is_simple_atom_or_hydride_label(lbl) and resolve_abbr_smiles(lbl) is not None:
            needs_expand = True
            break

    target_mol = mol
    if needs_expand:
        scratch_wb = Canvas(bond_length=float(mol.bond_length or _DEFAULT_BL))
        h_scratch = scratch_wb.place(copy.deepcopy(mol), at=(0.0, 0.0), name="__scratch_expand")
        target_mol = getattr(h_scratch, "_item", h_scratch).mol

        for _pass in range(3):
            adj = _mol_adjacency(target_mol)
            candidates: List[str] = []
            for nid, nd in list(target_mol._nodes.items()):
                if len(adj.get(nid, ())) != 1:
                    continue
                lbl = _node_symbol(nd)
                if lbl and not _is_simple_atom_or_hydride_label(lbl) and resolve_abbr_smiles(lbl) is not None:
                    candidates.append(nid)
            if not candidates:
                break
            expanded_any = False
            for nid in candidates:
                if nid not in target_mol._nodes:
                    continue
                try:
                    expand_abbreviation(scratch_wb, "__scratch_expand", nid)
                    expanded_any = True
                except Exception:
                    pass
            if not expanded_any:
                break

    unresolved = _audit_unresolved_mol_labels(target_mol)
    if unresolved:
        return None, unresolved

    rmol, _, _ = _build_rdkit_from_mol(target_mol)
    if rmol is None:
        return None, []
    if any(atom.GetAtomicNum() <= 0 or atom.GetSymbol() == "*" for atom in rmol.GetAtoms()):
        return None, ["*"]
    return rmol, []


def _build_expanded_rdkit_from_mol(mol: Mol) -> Optional[Chem.Mol]:
    """Build an exact RDKit Mol from a live Mol by expanding all known/custom terminal abbreviations in memory.

    Returns None if any unresolved abbreviation/placeholder label remains so callers never silently omit groups.
    """
    rmol, unresolved = _build_expanded_rdkit_with_audit(mol)
    if unresolved:
        return None
    return rmol


# ---------------------------------------------------------------------------
# 3. Chem-SoM Visual Magnifier & Structured Anchor Table
# ---------------------------------------------------------------------------

def _topological_node_order(
    mol: Mol,
    adj: Dict[str, List[Tuple[str, Dict[str, Any]]]],
    rings: Sequence[Sequence[str]],
    bl: float,
) -> List[str]:
    """Order molecule atoms by chemical-graph topology (connected backbone chains & ring walks left-to-right).

    Unlike pixel Y-band slicing (which scrambles a horizontal zigzag chain like CCCCO into C2,C4,C1,C3,O5),
    this preserves chemical connectivity: chains walk 1-2-3-4-5 along bonds, and rings walk smoothly around
    their perimeter before emitting exocyclic substituents.
    """
    all_nids = list(mol._nodes.keys())
    if len(all_nids) <= 1:
        return all_nids

    def _xy(nid: str) -> Tuple[float, float]:
        nd = mol._nodes[nid]
        return float(nd["x"]), float(nd["y"])

    # 1. Partition into connected components
    seen_cc: Set[str] = set()
    components: List[List[str]] = []
    for start in sorted(all_nids, key=lambda n: (_xy(n)[0], _xy(n)[1], n)):
        if start in seen_cc:
            continue
        comp: List[str] = []
        q = [start]
        seen_cc.add(start)
        while q:
            u = q.pop(0)
            comp.append(u)
            for v, _ in adj.get(u, ()):
                if v in mol._nodes and v not in seen_cc:
                    seen_cc.add(v)
                    q.append(v)
        components.append(comp)

    # Sort separate components by generous row bands (~2.4 BL) then leftmost X
    components.sort(
        key=lambda c: (
            round(min(_xy(n)[1] for n in c) / max(1.0, bl * 2.4)),
            min(_xy(n)[0] for n in c),
        )
    )

    ring_by_node: Dict[str, List[List[str]]] = {}
    for r in rings:
        rlist = list(r)
        for rn in rlist:
            ring_by_node.setdefault(rn, []).append(rlist)

    def _longest_chain_from(root: str, comp_set: Set[str]) -> List[str]:
        """Find longest simple acyclic path starting at `root` (preferring rightward carbon backbone)."""
        best_path: List[str] = [root]

        def _dfs(u: str, path: List[str], visited: Set[str]) -> None:
            nonlocal best_path
            if len(path) > len(best_path):
                best_path = list(path)
            elif len(path) == len(best_path):
                # Tie-break: prefer path reaching further right and containing more carbons
                dx_cur = _xy(path[-1])[0] - _xy(path[0])[0]
                dx_best = _xy(best_path[-1])[0] - _xy(best_path[0])[0]
                if dx_cur > dx_best + 0.5:
                    best_path = list(path)
            # Only search deeper while component is small/acyclic
            nbs = [v for v, _ in adj.get(u, ()) if v in comp_set and v not in visited]
            nbs.sort(key=lambda v: (-_xy(v)[0], _xy(v)[1], v))
            for v in nbs:
                visited.add(v)
                path.append(v)
                _dfs(v, path, visited)
                path.pop()
                visited.remove(v)

        _dfs(root, [root], {root})
        return best_path

    ordered: List[str] = []
    for comp in components:
        comp_set = set(comp)
        has_rings = any(n in ring_by_node for n in comp)
        if not has_rings and len(comp) <= 64:
            # Pure acyclic / branched chain: start at leftmost terminal atom and walk the primary chemical chain
            terminals = [n for n in comp if sum(1 for v, _ in adj.get(n, ()) if v in comp_set) <= 1]
            root = min(terminals or comp, key=lambda n: (_xy(n)[0], _xy(n)[1], n))
            main_chain = _longest_chain_from(root, comp_set)
            emitted: Set[str] = set()
            for n in main_chain:
                if n not in emitted:
                    ordered.append(n)
                    emitted.add(n)
            # Attach branches in order of their backbone anchor point
            def _emit_branch(u: str) -> None:
                nbs = [v for v, _ in adj.get(u, ()) if v in comp_set and v not in emitted]
                nbs.sort(key=lambda v: (_xy(v)[0], _xy(v)[1], v))
                for v in nbs:
                    emitted.add(v)
                    ordered.append(v)
                    _emit_branch(v)

            for n in main_chain:
                _emit_branch(n)
            for n in sorted(comp, key=lambda k: (_xy(k)[0], _xy(k)[1], k)):
                if n not in emitted:
                    emitted.add(n)
                    ordered.append(n)
        else:
            # Cyclic or polycyclic component: walk connected backbone left-to-right, traversing each ring cleanly
            emitted_c: Set[str] = set()
            # Start from leftmost terminal (if substituent chain leads into ring) or leftmost atom
            terminals_c = [n for n in comp if sum(1 for v, _ in adj.get(n, ()) if v in comp_set) <= 1]
            leftmost_any = min(comp, key=lambda n: (_xy(n)[0], _xy(n)[1], n))
            leftmost_term = min(terminals_c, key=lambda n: (_xy(n)[0], _xy(n)[1], n)) if terminals_c else leftmost_any
            start_c = leftmost_term if _xy(leftmost_term)[0] <= _xy(leftmost_any)[0] + 0.35 * bl else leftmost_any

            def _walk_ring(rnodes: List[str], entry: str) -> List[str]:
                if entry not in rnodes:
                    return []
                idx_e = rnodes.index(entry)
                seq_fwd = rnodes[idx_e:] + rnodes[:idx_e]
                seq_rev = [entry] + list(reversed(seq_fwd[1:]))
                # Choose clockwise perimeter walk in screen (y-down) coords: top branch first (smaller y)
                if len(seq_fwd) >= 3:
                    y_fwd = _xy(seq_fwd[1])[1]
                    y_rev = _xy(seq_rev[1])[1]
                    if y_rev < y_fwd - 0.5:
                        return seq_rev
                return seq_fwd

            def _dfs_cyclic(u: str) -> None:
                if u in emitted_c:
                    return
                emitted_c.add(u)
                ordered.append(u)
                # If entering an unvisited ring, walk its perimeter contiguously first
                for rnodes in ring_by_node.get(u, ()):
                    if any(rn not in emitted_c for rn in rnodes):
                        walk = _walk_ring(rnodes, u)
                        newly = []
                        for rn in walk:
                            if rn not in emitted_c:
                                emitted_c.add(rn)
                                ordered.append(rn)
                                newly.append(rn)
                        for rn in newly:
                            _dfs_cyclic(rn)
                # Continue to remaining unvisited neighbors (preferring rightward ring/heavy backbone, then substituents)
                nbs = [v for v, _ in adj.get(u, ()) if v in comp_set and v not in emitted_c]
                nbs.sort(key=lambda v: (0 if v in ring_by_node else 1, _xy(v)[0], _xy(v)[1], v))
                for v in nbs:
                    _dfs_cyclic(v)

            _dfs_cyclic(start_c)
            for n in sorted(comp, key=lambda k: (_xy(k)[0], _xy(k)[1], k)):
                if n not in emitted_c:
                    _dfs_cyclic(n)

    return ordered


def extract_mol_anchors(wb: Canvas, mol_name: str) -> Dict[str, Any]:
    """Extract deterministic SoM indices, ring centroids, chemical roles (para/ortho/OH/expandable), and bond midpoints."""
    item, mol = _get_mol_item(wb, mol_name)
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    adj = _mol_adjacency(mol)
    rings = _find_small_rings(mol, max_len=8)
    ring_membership: Dict[str, List[int]] = {nid: [] for nid in mol._nodes}
    ring_infos: List[Dict[str, Any]] = []
    for ridx, rnodes in enumerate(rings):
        cx = sum(float(mol._nodes[n]["x"]) for n in rnodes) / len(rnodes)
        cy = sum(float(mol._nodes[n]["y"]) for n in rnodes) / len(rnodes)
        for n in rnodes:
            ring_membership[n].append(ridx)
        ring_infos.append(
            {
                "ring_id": f"R{ridx + 1}",
                "size": len(rnodes),
                "node_ids": list(rnodes),
                "cx_pt": round(cx, 2),
                "cy_pt": round(cy, 2),
                "cx_bl": round(cx / bl, 3),
                "cy_bl": round(cy / bl, 3),
            }
        )

    # Identify para / ortho / meta positions on monosubstituted 6-membered rings!
    ring_pos_roles: Dict[str, List[str]] = {nid: [] for nid in mol._nodes}
    for ridx, rnodes in enumerate(rings):
        if len(rnodes) == 6:
            rset = set(rnodes)
            # Find ring atoms that have exocyclic bonds
            sub_indices = [
                i for i, n in enumerate(rnodes)
                if any(nb not in rset for nb, _ in adj.get(n, ()))
            ]
            if len(sub_indices) == 1:
                s0 = sub_indices[0]
                ring_pos_roles[rnodes[s0]].append("ipso")
                ring_pos_roles[rnodes[(s0 + 1) % 6]].append("ortho")
                ring_pos_roles[rnodes[(s0 + 5) % 6]].append("ortho")
                ring_pos_roles[rnodes[(s0 + 2) % 6]].append("meta")
                ring_pos_roles[rnodes[(s0 + 4) % 6]].append("meta")
                ring_pos_roles[rnodes[(s0 + 3) % 6]].append("para")
            elif len(sub_indices) >= 2:
                # For disubstituted/fused 6-rings, still flag unsubstituted atoms opposite a substituted atom as para_candidate
                for i, n in enumerate(rnodes):
                    if i not in sub_indices and ((i + 3) % 6) in sub_indices:
                        ring_pos_roles[n].append("para")

    # Reverse role_ids lookup from Mol (e.g. C1, C2, O2...)
    nid_to_roles: Dict[str, List[str]] = {nid: [] for nid in mol._nodes}
    for rname, rnid in (mol._role_ids or {}).items():
        if rnid in nid_to_roles and not str(rname).startswith("n_"):
            nid_to_roles[rnid].append(str(rname))

    # Chemical-graph topological ordering (backbone chains & rings left-to-right, immune to zigzag Y-jitter)
    ordered_nids = _topological_node_order(mol, adj, rings, bl)

    atoms_out: List[Dict[str, Any]] = []
    nid_to_som: Dict[str, int] = {}
    for idx, nid in enumerate(ordered_nids, start=1):
        nid_to_som[nid] = idx
        nd = mol._nodes[nid]
        sym = _node_symbol(nd)
        deg = len(adj.get(nid, ()))
        expandable_info = resolve_abbr_smiles(sym)
        is_expandable = bool(
            (nd.get("inner_fragment") is not None)
            or (
                expandable_info is not None
                and expandable_info[0] not in ("OH", "NH2", "Me", "CHO")
                and deg == 1
            )
        )
        roles: List[str] = list(nid_to_roles.get(nid, ())) + list(ring_pos_roles.get(nid, ()))
        if ring_membership.get(nid):
            roles.append("ring_atom")
        if deg == 1:
            roles.append("terminal")
            bo_1 = sum(float(bd_1.get("order", 1.0) or 1.0) for _, bd_1 in adj.get(nid, ()))
            el_1 = int(nd.get("element", 6) or 6)
            if el_1 == 8 or sym in ("O", "OH", "HO"):
                if bo_1 <= 1.25:
                    roles.append("terminal_OH")
                else:
                    roles.append("carbonyl_O")
            elif el_1 == 7 or sym in ("N", "NH2", "H2N"):
                if bo_1 <= 1.25:
                    roles.append("terminal_NH2")
        if is_expandable:
            roles.append("expandable_abbr")

        atoms_out.append(
            {
                "som": idx,
                "node_id": nid,
                "label": sym,
                "element": int(nd.get("element", 6) or 6),
                "degree": deg,
                "x_pt": round(float(nd["x"]), 2),
                "y_pt": round(float(nd["y"]), 2),
                "x_bl": round(float(nd["x"]) / bl, 3),
                "y_bl": round(float(nd["y"]) / bl, 3),
                "charge": int(nd.get("charge", 0) or 0),
                "radical": int(nd.get("radical", 0) or 0),
                "expandable": is_expandable,
                "expand_target": expandable_info[0] if (is_expandable and expandable_info) else None,
                "rings": [f"R{r + 1}" for r in ring_membership.get(nid, ())],
                "roles": list(dict.fromkeys(roles)),
            }
        )

    bonds_out: List[Dict[str, Any]] = []
    for bidx, b in enumerate(mol._bonds, start=1):
        u, v = str(b.get("b", "")), str(b.get("e", ""))
        if u not in mol._nodes or v not in mol._nodes:
            continue
        nu, nv = mol._nodes[u], mol._nodes[v]
        mx = 0.5 * (float(nu["x"]) + float(nv["x"]))
        my = 0.5 * (float(nu["y"]) + float(nv["y"]))
        bonds_out.append(
            {
                "som": f"b{bidx}",
                "bond_id": str(b.get("id", f"b{bidx}")),
                "u": u,
                "v": v,
                "u_som": nid_to_som.get(u),
                "v_som": nid_to_som.get(v),
                "order": str(b.get("order", "1") or "1"),
                "display": str(b.get("display", "") or ""),
                "mx_pt": round(mx, 2),
                "my_pt": round(my, 2),
                "mx_bl": round(mx / bl, 3),
                "my_bl": round(my / bl, 3),
            }
        )

    return {
        "mol_name": mol_name,
        "locked": bool(getattr(item, "locked", False)),
        "bond_length_pt": bl,
        "atoms": atoms_out,
        "bonds": bonds_out,
        "rings": ring_infos,
    }


def _load_som_font(size_px: int) -> ImageFont.ImageFont:
    for cand in (
        "C:/Windows/Fonts/arialbd.ttf",
        "C:/Windows/Fonts/arial.ttf",
        "C:/Windows/Fonts/segoeui.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
    ):
        if Path(cand).is_file():
            try:
                return ImageFont.truetype(cand, size_px)
            except Exception:
                pass
    return ImageFont.load_default()


def render_mol_som(
    wb: Canvas,
    mol_name: str,
    *,
    out_png: Optional[Union[str, Path]] = None,
    width_px: int = 960,
    include_bonds: bool = False,
) -> Dict[str, Any]:
    """Render a high-contrast Chem-SoM zoomed magnifier PNG for one molecule + structured anchor table."""
    item, mol = _get_mol_item(wb, mol_name)
    anchors = extract_mol_anchors(wb, mol_name)

    # Render an isolated single-molecule vector doc so annotations are crystal clear
    sub_wb = Canvas(
        preset=wb.preset,
        bond_length=wb.bond_length,
        label_size=wb.label_size,
        white_frame=False,
        use_local_prefs=False,
    )
    sub_wb.place(mol.clone(), name=mol_name)
    pad_pt = max(24.0, float(wb.bond_length or _DEFAULT_BL) * 1.15)
    vdoc, ox, oy = _build_aligned_vdoc(sub_wb, pad_pt)
    with tempfile.NamedTemporaryFile(suffix=".png", delete=False) as tf:
        tmp_png = Path(tf.name)
    try:
        render_png(vdoc, tmp_png, width_px=max(480, int(width_px)), pad_px=0)
        img = Image.open(tmp_png).convert("RGBA")
    finally:
        tmp_png.unlink(missing_ok=True)
    draw = ImageDraw.Draw(img)

    # Coordinate mapping from CDXML pt -> PNG px
    scale = img.width / max(vdoc.width, 1.0)

    font_atom = _load_som_font(max(13, int(round(13 * img.width / 760))))
    font_bond = _load_som_font(max(11, int(round(11 * img.width / 760))))
    r_atom = max(10, int(round(11 * img.width / 760)))

    # Draw subtle bond midpoint badges if requested
    if include_bonds:
        for b in anchors["bonds"]:
            px = int(round((b["mx_pt"] + ox) * scale))
            py = int(round((b["my_pt"] + oy) * scale))
            txt = b["som"]
            tb = draw.textbbox((0, 0), txt, font=font_bond)
            tw, th = tb[2] - tb[0], tb[3] - tb[1]
            draw.rounded_rectangle(
                [px - tw // 2 - 4, py - th // 2 - 2, px + tw // 2 + 4, py + th // 2 + 2],
                radius=5,
                fill=(220, 252, 231, 228),
                outline=(21, 128, 61, 230),
                width=1,
            )
            draw.text((px - tw // 2, py - th // 2 - 1), txt, fill=(20, 83, 45, 255), font=font_bond)
            b["norm_x"] = round(px / max(img.width, 1), 4)
            b["norm_y"] = round(py / max(img.height, 1), 4)

    # Draw crisp SoM atom markers slightly offset outward from incident bonds so atom symbols stay legible
    adj = _mol_adjacency(mol)
    for a in anchors["atoms"]:
        nid = a["node_id"]
        ax_pt, ay_pt = a["x_pt"], a["y_pt"]
        px = int(round((ax_pt + ox) * scale))
        py = int(round((ay_pt + oy) * scale))
        a["norm_x"] = round(px / max(img.width, 1), 4)
        a["norm_y"] = round(py / max(img.height, 1), 4)

        # Compute outward nudge direction away from bonded neighbors
        nbs = adj.get(nid, ())
        dx_out, dy_out = 0.0, -1.0
        if nbs:
            vx = sum(ax_pt - float(mol._nodes[nb]["x"]) for nb, _ in nbs)
            vy = sum(ay_pt - float(mol._nodes[nb]["y"]) for nb, _ in nbs)
            norm = math.hypot(vx, vy)
            if norm > 1e-3:
                dx_out, dy_out = vx / norm, vy / norm
        off_px = int(round(r_atom * 1.45)) if a["label"] != "C" else int(round(r_atom * 0.95))
        bx = max(r_atom + 4, min(img.width - r_atom - 4, int(round(px + dx_out * off_px))))
        by = max(r_atom + 4, min(img.height - r_atom - 4, int(round(py + dy_out * off_px))))

        # Thin leader line connecting badge to exact atom vertex
        draw.line([(px, py), (bx, by)], fill=(148, 163, 184, 190), width=1)
        draw.ellipse([px - 2, py - 2, px + 2, py + 2], fill=(220, 38, 38, 220))

        is_exp = bool(a.get("expandable"))
        is_para = "para" in (a.get("roles") or [])
        if is_exp:
            tag_txt = f"{a['som']}:{a['expand_target'] or a['label']}"
            fill_bg = (29, 78, 216, 238)
            outline_c = (255, 255, 255, 255)
        elif is_para:
            tag_txt = f"{a['som']}p"
            fill_bg = (180, 83, 9, 238)
            outline_c = (255, 255, 255, 255)
        else:
            tag_txt = str(a["som"])
            fill_bg = (15, 23, 42, 230)
            outline_c = (255, 255, 255, 255)

        tb = draw.textbbox((0, 0), tag_txt, font=font_atom)
        tw, th = tb[2] - tb[0], tb[3] - tb[1]
        pad_x = max(6, r_atom - tw // 2)
        pad_y = max(3, r_atom - th // 2)
        draw.rounded_rectangle(
            [bx - tw // 2 - pad_x, by - th // 2 - pad_y, bx + tw // 2 + pad_x, by + th // 2 + pad_y],
            radius=r_atom,
            fill=fill_bg,
            outline=outline_c,
            width=2,
        )
        draw.text((bx - tw // 2, by - th // 2 - 1), tag_txt, fill=(255, 255, 255, 255), font=font_atom)

    # Header strip with concise legend
    header_h = 34
    out_img = Image.new("RGBA", (img.width, img.height + header_h), (255, 255, 255, 255))
    out_img.paste(img, (0, header_h))
    hd = ImageDraw.Draw(out_img)
    hd.rectangle([0, 0, img.width, header_h], fill=(248, 250, 252, 255))
    hd.line([(0, header_h - 1), (img.width, header_h - 1)], fill=(226, 232, 240, 255), width=1)
    hdr_txt = (
        f"Chem-SoM: {mol_name}  |  {len(anchors['atoms'])} atoms, {len(anchors['bonds'])} bonds  |  "
        f"Blue=expandable group  Amber=para  Dark=atom index"
    )
    hd.text((12, 9), hdr_txt, fill=(30, 41, 59, 255), font=_load_som_font(12))

    buf = io.BytesIO()
    out_img.convert("RGB").save(buf, format="PNG")
    out_bytes = buf.getvalue()
    saved_path: Optional[str] = None
    if out_png is not None:
        p = Path(out_png).expanduser().resolve()
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(out_bytes)
        saved_path = str(p)

    return {
        "ok": True,
        "mol_name": mol_name,
        "png_path": saved_path,
        "png_bytes_len": len(out_bytes),
        "width_px": out_img.width,
        "height_px": out_img.height,
        **anchors,
    }


def render_canvas_som(
    wb: Canvas,
    *,
    out_png: Optional[Union[str, Path]] = None,
    width_px: int = 1600,
) -> Dict[str, Any]:
    """Render full-canvas SoM overview with short object codes (`M1`, `A1`, `T1`) and red conflict callouts."""
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    vdoc, ox, oy = _build_aligned_vdoc(wb, max(18.0, bl * 0.8))
    with tempfile.NamedTemporaryFile(suffix=".png", delete=False) as tf:
        tmp_png = Path(tf.name)
    try:
        render_png(vdoc, tmp_png, width_px=max(720, int(width_px)), pad_px=0)
        img = Image.open(tmp_png).convert("RGBA")
    finally:
        tmp_png.unlink(missing_ok=True)
    draw = ImageDraw.Draw(img)
    scale = img.width / max(vdoc.width, 1.0)

    font_tag = _load_som_font(13)
    prefix_map = {"mol": "M", "arrow": "A", "curved_arrow": "C", "text": "T", "box": "B", "table": "G", "image": "I"}
    counters: Dict[str, int] = {}
    items_out: List[Dict[str, Any]] = []

    for it in wb._items:
        pref = prefix_map.get(it.kind, "O")
        counters[pref] = counters.get(pref, 0) + 1
        code = f"{pref}{counters[pref]}"
        x0, y0, x1, y1 = it.bbox()
        px0, py0 = int(round((x0 + ox) * scale)), int(round((y0 + oy) * scale))
        px1, py1 = int(round((x1 + ox) * scale)), int(round((y1 + oy) * scale))
        locked = bool(getattr(it, "locked", False))
        tag = f"{code}:{it.name}" + (" [LOCK]" if locked else "")
        tb = draw.textbbox((0, 0), tag, font=font_tag)
        tw, th = tb[2] - tb[0], tb[3] - tb[1]
        tx = max(4, min(img.width - tw - 12, px0))
        ty = max(4, py0 - th - 6)
        bg = (71, 85, 105, 225) if locked else (37, 99, 235, 225)
        draw.rectangle([px0, py0, px1, py1], outline=bg, width=1)
        draw.rounded_rectangle([tx, ty, tx + tw + 8, ty + th + 4], radius=4, fill=bg)
        draw.text((tx + 4, ty + 2), tag, fill=(255, 255, 255, 255), font=font_tag)
        items_out.append(
            {
                "som": code,
                "name": it.name,
                "kind": it.kind,
                "locked": locked,
                "bbox_bl": [round(x0 / bl, 3), round(y0 / bl, 3), round(x1 / bl, 3), round(y1 / bl, 3)],
                "center_bl": [round(0.5 * (x0 + x1) / bl, 3), round(0.5 * (y0 + y1) / bl, 3)],
            }
        )

    conflicts = wb.conflicts() or []
    for cf in conflicts:
        bx = cf.get("bbox") or cf.get("overlap_bbox")
        if isinstance(bx, (list, tuple)) and len(bx) == 4:
            cx0, cy0, cx1, cy1 = [float(v) for v in bx]
            draw.rectangle(
                [int((cx0 + ox) * scale) - 3, int((cy0 + oy) * scale) - 3, int((cx1 + ox) * scale) + 3, int((cy1 + oy) * scale) + 3],
                outline=(220, 38, 38, 245),
                width=3,
            )

    buf = io.BytesIO()
    img.convert("RGB").save(buf, format="PNG")
    out_bytes = buf.getvalue()
    saved_path: Optional[str] = None
    if out_png is not None:
        p = Path(out_png).expanduser().resolve()
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(out_bytes)
        saved_path = str(p)

    return {
        "ok": True,
        "png_path": saved_path,
        "png_bytes_len": len(out_bytes),
        "width_px": img.width,
        "height_px": img.height,
        "items": items_out,
        "conflict_count": len(conflicts),
        "conflicts": conflicts,
    }


# ---------------------------------------------------------------------------
# 4. Chemical Magnetic Snap Kernel (`snap_point`)
# ---------------------------------------------------------------------------

def snap_point(
    wb: Canvas,
    x_bl: float,
    y_bl: float,
    *,
    radius_bl: float = 0.65,
    mol_name: Optional[str] = None,
    prefer: Optional[str] = None,
) -> Dict[str, Any]:
    """Magnetically snap any raw coordinate (x_bl, y_bl) to nearest atom, bond midpoint, ring centroid, or item."""
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    x_pt = float(x_bl) * bl
    y_pt = float(y_bl) * bl
    max_r_pt = max(0.05, float(radius_bl)) * bl

    candidates: List[Tuple[float, float, Dict[str, Any]]] = []
    pref = (prefer or "").strip().lower()

    for it in wb._items:
        if mol_name and it.name != mol_name:
            continue
        if it.kind == "mol":
            mol: Mol = it.mol
            anchors = extract_mol_anchors(wb, it.name)
            for a in anchors["atoms"]:
                d = math.hypot(a["x_pt"] - x_pt, a["y_pt"] - y_pt)
                if d <= max_r_pt:
                    # Slight priority bonus for exact atom vertices when radius is shared with bond midpoints
                    w = 0.78 if pref in ("", "atom") else (1.15 if pref == "bond_mid" else 0.95)
                    candidates.append(
                        (
                            d * w,
                            d,
                            {
                                "snapped": True,
                                "kind": "atom",
                                "item_name": it.name,
                                "mol_name": it.name,
                                "node_id": a["node_id"],
                                "som": a["som"],
                                "label": a["label"],
                                "x_bl": a["x_bl"],
                                "y_bl": a["y_bl"],
                                "distance_bl": round(d / bl, 4),
                            },
                        )
                    )
            for b in anchors["bonds"]:
                d = math.hypot(b["mx_pt"] - x_pt, b["my_pt"] - y_pt)
                if d <= max_r_pt:
                    w = 0.72 if pref == "bond_mid" else 1.0
                    candidates.append(
                        (
                            d * w,
                            d,
                            {
                                "snapped": True,
                                "kind": "bond_mid",
                                "item_name": it.name,
                                "mol_name": it.name,
                                "bond_id": b["bond_id"],
                                "som": b["som"],
                                "u": b["u"],
                                "v": b["v"],
                                "order": b["order"],
                                "x_bl": b["mx_bl"],
                                "y_bl": b["my_bl"],
                                "distance_bl": round(d / bl, 4),
                            },
                        )
                    )
            for r in anchors["rings"]:
                d = math.hypot(r["cx_pt"] - x_pt, r["cy_pt"] - y_pt)
                if d <= max_r_pt * 1.15:
                    w = 0.70 if pref == "ring_center" else 1.12
                    candidates.append(
                        (
                            d * w,
                            d,
                            {
                                "snapped": True,
                                "kind": "ring_center",
                                "item_name": it.name,
                                "mol_name": it.name,
                                "ring_id": r["ring_id"],
                                "node_ids": r["node_ids"],
                                "x_bl": r["cx_bl"],
                                "y_bl": r["cy_bl"],
                                "distance_bl": round(d / bl, 4),
                            },
                        )
                    )
        else:
            x0, y0, x1, y1 = it.bbox()
            # Distance from point to item bbox
            dx = max(x0 - x_pt, 0.0, x_pt - x1)
            dy = max(y0 - y_pt, 0.0, y_pt - y1)
            d = math.hypot(dx, dy)
            if d <= max_r_pt:
                cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
                w = 0.85 if pref == "item" else 1.15
                candidates.append(
                    (
                        d * w,
                        d,
                        {
                            "snapped": True,
                            "kind": "item",
                            "item_kind": it.kind,
                            "item_name": it.name,
                            "x_bl": round(cx / bl, 3),
                            "y_bl": round(cy / bl, 3),
                            "distance_bl": round(d / bl, 4),
                        },
                    )
                )

    if candidates:
        candidates.sort(key=lambda t: (t[0], t[1]))
        return candidates[0][2]

    # Alignment guide snap if point is close to an existing item's horizontal/vertical center
    best_gx, best_gy = x_bl, y_bl
    guides: List[str] = []
    guide_tol_pt = 0.22 * bl
    for it in wb._items:
        x0, y0, x1, y1 = it.bbox()
        cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        if abs(x_pt - cx) <= guide_tol_pt:
            best_gx = round(cx / bl, 3)
            guides.append(f"align_x:{it.name}")
        if abs(y_pt - cy) <= guide_tol_pt:
            best_gy = round(cy / bl, 3)
            guides.append(f"align_y:{it.name}")

    return {
        "snapped": bool(guides),
        "kind": "guide" if guides else "canvas",
        "guides": guides,
        "x_bl": round(best_gx, 3),
        "y_bl": round(best_gy, 3),
        "distance_bl": round(math.hypot(best_gx - x_bl, best_gy - y_bl), 4),
    }


# ---------------------------------------------------------------------------
# 5. In-Place Surgical Chemistry Operations (Zero Redraw of Unchanged Core)
# ---------------------------------------------------------------------------

def _pick_best_growth_angle_deg(mol: Mol, nid: str) -> float:
    """Choose the cleanest outward bond angle (deg, CDXML screen coords: 0=right, 90=down, -90=up)."""
    nd = mol._nodes[nid]
    ax, ay = float(nd["x"]), float(nd["y"])
    bl = max(float(mol.bond_length or _DEFAULT_BL), 1.0)
    adj = _mol_adjacency(mol)
    nb_ids = [nb for nb, _ in adj.get(nid, ())]

    candidate_angles: List[float] = []
    if not nb_ids:
        candidate_angles = [0.0, -30.0, 30.0, -90.0, 90.0]
    elif len(nb_ids) == 1:
        nx, ny = float(mol._nodes[nb_ids[0]]["x"]), float(mol._nodes[nb_ids[0]]["y"])
        back = math.degrees(math.atan2(ay - ny, ax - nx))
        candidate_angles = [back - 60.0, back + 60.0, back, back - 90.0, back + 90.0]
    else:
        # Bisector pointing strictly AWAY from sum of unit vectors to existing neighbors
        ux = sum((float(mol._nodes[nb]["x"]) - ax) / max(math.hypot(float(mol._nodes[nb]["x"]) - ax, float(mol._nodes[nb]["y"]) - ay), 1e-6) for nb in nb_ids)
        uy = sum((float(mol._nodes[nb]["y"]) - ay) / max(math.hypot(float(mol._nodes[nb]["x"]) - ax, float(mol._nodes[nb]["y"]) - ay), 1e-6) for nb in nb_ids)
        if math.hypot(ux, uy) > 1e-3:
            out_deg = math.degrees(math.atan2(-uy, -ux))
            candidate_angles = [out_deg, out_deg + 20.0, out_deg - 20.0, out_deg + 45.0, out_deg - 45.0]
        else:
            # Largest angular gap between incident bonds
            angs = sorted(math.degrees(math.atan2(float(mol._nodes[nb]["y"]) - ay, float(mol._nodes[nb]["x"]) - ax)) for nb in nb_ids)
            best_mid, best_gap = 0.0, -1.0
            for i in range(len(angs)):
                a1 = angs[i]
                a2 = angs[(i + 1) % len(angs)] + (360.0 if i + 1 == len(angs) else 0.0)
                if a2 - a1 > best_gap:
                    best_gap = a2 - a1
                    best_mid = (a1 + a2) * 0.5
            candidate_angles = [best_mid, best_mid + 20.0, best_mid - 20.0]

    # Score candidate endpoints by maximum minimum-distance to all other atoms in `mol`
    best_ang = candidate_angles[0]
    best_score = -1e9
    for idx, ang in enumerate(candidate_angles):
        rad = math.radians(ang)
        tx = ax + bl * math.cos(rad)
        ty = ay + bl * math.sin(rad)
        min_d = 1e9
        for oid, ond in mol._nodes.items():
            if oid == nid:
                continue
            d = math.hypot(float(ond["x"]) - tx, float(ond["y"]) - ty)
            if d < min_d:
                min_d = d
        # Slight preference for the canonical geometric angle (earlier in list) once clearance is comfortable
        score = min(min_d, bl * 1.45) - idx * (bl * 0.04)
        if score > best_score:
            best_score = score
            best_ang = ang
    return best_ang


def grow_substituent(
    wb: Canvas,
    mol_name: str,
    atom_ref: Union[int, str, Tuple[float, float], Dict[str, Any]],
    group_label: str,
    *,
    bond_type: str = "single",
    angle_deg: Optional[float] = None,
    color: Optional[str] = None,
    expand: bool = False,
) -> Dict[str, Any]:
    """Grow a new bond + substituent group in-place from a target atom without perturbing the core geometry."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    nid = _resolve_atom_ref(wb, item, mol, atom_ref)

    ang = float(angle_deg) if angle_deg is not None else _pick_best_growth_angle_deg(mol, nid)
    style_key = str(bond_type or "single").strip().lower()
    new_nid = mol.grow_bond(nid, style=style_key, angle_deg=ang, color=color)

    lbl = str(group_label or "").strip()
    if lbl and lbl.upper() != "C":
        mol.set_label(new_nid, lbl, color=color or "black")
        # Normalize left-facing label justification automatically
        src_x = float(mol._nodes[nid]["x"])
        new_x = float(mol._nodes[new_nid]["x"])
        mol._nodes[new_nid]["label_just"] = "Right" if new_x < src_x - 1.0 else "Left"

    expanded_info: Optional[Dict[str, Any]] = None
    if expand and lbl and resolve_abbr_smiles(lbl) is not None:
        expanded_info = expand_abbreviation(wb, mol_name, new_nid)

    return {
        "ok": True,
        "mol_name": mol_name,
        "parent_node_id": nid,
        "new_node_id": new_nid,
        "group_label": lbl or "CH3",
        "angle_deg": round(ang, 2),
        "expanded": expanded_info,
    }


def _protect_label_for_heteroatom(orig_label: str, pg: str) -> str:
    """Convert ('OH', 'Bn') -> 'OBn', ('OH', 'OBn') -> 'OBn', ('OBn', 'OH') -> 'OH', ('NH2', 'Boc') -> 'NHBoc'."""
    g = str(pg or "").strip()
    if not g:
        return orig_label
    o = str(orig_label or "").strip()
    if g in ("OH", "SH", "NH2", "H"):
        return g
    # If caller already included heteroatom prefix (OBn, OAc, NHBoc, STol), keep directly
    if len(g) >= 2 and g[0] in ("O", "S", "N") and (g[1].isupper() or g.startswith(("NH", "OM", "OE", "OB", "OA", "OT", "OP", "OS"))):
        return g
    if o in ("O", "OH", "HO") or o.startswith("O"):
        return f"O{g}"
    if o in ("S", "SH", "HS") or o.startswith("S"):
        return f"S{g}"
    if o in ("N", "NH", "NH2", "H2N") or o.startswith("N"):
        return f"NH{g}"
    return g


def batch_modify_sites(
    wb: Canvas,
    mol_name: str,
    *,
    default_group: Optional[str] = None,
    target_pattern: str = "OH",
    exceptions: Optional[Sequence[Union[int, str]]] = None,
    replacements: Optional[Dict[Union[int, str], str]] = None,
    color: Optional[str] = None,
) -> Dict[str, Any]:
    """In-place batch modification with exceptions and specific-site overrides.

    Handles natural-chemistry requests like:
    'per-Bn protected mannose, except C2 free OH, and C1 = STol' without redrawing the core.
    """
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    adj = _mol_adjacency(mol)

    # Resolve exception node IDs (if caller passed a core ring carbon like "C2", also exclude its attached exocyclic OH/OR!)
    exc_nids: Set[str] = set()
    for ex in exceptions or ():
        try:
            enid = _resolve_atom_ref(wb, item, mol, ex)
            exc_nids.add(enid)
            for nb, _ in adj.get(enid, ()):
                if len(adj.get(nb, ())) == 1 and int(mol._nodes[nb].get("element", 6) or 6) in (7, 8, 16):
                    exc_nids.add(nb)
        except Exception:
            pass

    pat = str(target_pattern or "OH").strip().upper()
    modified_batch: List[Dict[str, str]] = []

    if default_group:
        for nid, nd in list(mol._nodes.items()):
            if nid in exc_nids:
                continue
            if len(adj.get(nid, ())) != 1:
                continue
            sym = _node_symbol(nd)
            z = int(nd.get("element", 6) or 6)
            matched = False
            if pat == "OH":
                matched = (z == 8 and sym in ("O", "OH", "HO")) or (sym in ("OH", "HO"))
            elif pat == "NH":
                matched = (z == 7 and sym in ("N", "NH", "NH2", "H2N")) or sym in ("NH2", "H2N")
            elif pat == "SH":
                matched = (z == 16 and sym in ("S", "SH", "HS")) or sym in ("SH", "HS")
            elif pat in ("OR", "O_ALL", "PROTECTED_O"):
                matched = (z == 8) or sym.startswith("O") or sym.endswith("O")
            elif pat == "ALL_TERMINAL":
                matched = True
            else:
                matched = sym.upper() == pat
            if matched:
                new_lbl = _protect_label_for_heteroatom(sym, default_group)
                mol.set_label(nid, new_lbl, color=color or nd.get("color") or "black")
                modified_batch.append({"node_id": nid, "from": sym, "to": new_lbl})

    modified_replacements: List[Dict[str, str]] = []
    for raw_ref, new_grp in (replacements or {}).items():
        rnid = _resolve_atom_ref(wb, item, mol, raw_ref)
        # If target is a ring carbon that already carries a terminal heteroatom/substituent, replace that terminal substituent;
        # otherwise if target itself is terminal, replace it directly; else grow a new bond from that ring carbon!
        deg = len(adj.get(rnid, ()))
        if deg == 1:
            old_s = _node_symbol(mol._nodes[rnid])
            mol.set_label(rnid, str(new_grp).strip(), color=color or mol._nodes[rnid].get("color") or "black")
            modified_replacements.append({"ref": str(raw_ref), "node_id": rnid, "mode": "replace_terminal", "from": old_s, "to": str(new_grp).strip()})
        else:
            term_hetero = [
                nb for nb, _ in adj.get(rnid, ())
                if len(adj.get(nb, ())) == 1 and (int(mol._nodes[nb].get("element", 6) or 6) in (7, 8, 16) or bool(mol._nodes[nb].get("label_display")))
            ]
            if term_hetero:
                tnid = term_hetero[0]
                old_s = _node_symbol(mol._nodes[tnid])
                mol.set_label(tnid, str(new_grp).strip(), color=color or mol._nodes[tnid].get("color") or "black")
                modified_replacements.append({"ref": str(raw_ref), "node_id": tnid, "mode": "replace_exocyclic", "from": old_s, "to": str(new_grp).strip()})
            else:
                g = grow_substituent(wb, mol_name, rnid, str(new_grp).strip(), color=color)
                modified_replacements.append({"ref": str(raw_ref), "node_id": g["new_node_id"], "mode": "grow", "from": "", "to": str(new_grp).strip()})

    return {
        "ok": True,
        "mol_name": mol_name,
        "batch_modified_count": len(modified_batch),
        "batch_modified": modified_batch,
        "exceptions_preserved": sorted(exc_nids),
        "replacements": modified_replacements,
    }


def _alloc_mol_node_id(mol: Mol) -> str:
    used = set(mol._nodes.keys())
    num = int(getattr(mol, "_next_id_num", 500) or 500)
    while str(num) in used:
        num += 1
    mol._next_id_num = num + 1
    return str(num)


def _alloc_mol_bond_id(mol: Mol) -> str:
    used = {str(b.get("id", "")) for b in mol._bonds}
    num = int(getattr(mol, "_next_id_num", 500) or 500)
    while str(num) in used:
        num += 1
    mol._next_id_num = num + 1
    return str(num)


def expand_abbreviation(
    wb: Canvas,
    mol_name: str,
    atom_ref: Union[int, str, Tuple[float, float], Dict[str, Any]],
    *,
    preserve_color: bool = True,
) -> Dict[str, Any]:
    """Expand a folded group/superatom label (e.g. Ph, OBn, Boc, STol, OTs) in-place into full editable atoms & bonds."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    nid = _resolve_atom_ref(wb, item, mol, atom_ref)
    nd = mol._nodes[nid]
    adj = _mol_adjacency(mol)
    nbs = adj.get(nid, ())
    if len(nbs) != 1:
        raise ValueError(f"Abbreviation node '{nid}' must be a single-attachment terminal group (degree={len(nbs)}).")

    parent_id, conn_bond = nbs[0]
    pnd = mol._nodes[parent_id]
    raw_lbl = _node_symbol(nd)
    resolved = resolve_abbr_smiles(raw_lbl)
    if resolved is None:
        raise ValueError(f"Group '{raw_lbl}' is not a known expandable chemical abbreviation.")
    canon_lbl, star_smi = resolved

    rmol = Chem.MolFromSmiles(star_smi)
    if rmol is None:
        raise ValueError(f"Failed to parse fragment SMILES for '{canon_lbl}': {star_smi}")
    rdDepictor.Compute2DCoords(rmol)
    conf = rmol.GetConformer()

    # Locate dummy [*] atom (Z=0) and its attached root atom in the fragment
    star_idx = None
    for a in rmol.GetAtoms():
        if a.GetAtomicNum() == 0:
            star_idx = a.GetIdx()
            break
    if star_idx is None:
        raise ValueError(f"Fragment SMILES missing attachment [*] atom: {star_smi}")
    star_nbs = list(rmol.GetAtomWithIdx(star_idx).GetNeighbors())
    if not star_nbs:
        raise ValueError(f"Fragment [*] has no neighbor: {star_smi}")
    root_idx = star_nbs[0].GetIdx()

    # Compute fragment bond length scale & transform so ([*] -> root) aligns with (parent -> nid)
    p_star = conf.GetAtomPosition(star_idx)
    p_root = conf.GetAtomPosition(root_idx)
    # Note: flip RDKit Y -> CDXML Y (downward)
    fx0, fy0 = float(p_star.x), -float(p_star.y)
    fx1, fy1 = float(p_root.x), -float(p_root.y)
    frag_bl = math.hypot(fx1 - fx0, fy1 - fy0)
    if frag_bl < 1e-4:
        frag_bl = 1.5
    target_bl = max(float(mol.bond_length or _DEFAULT_BL), 1.0)
    scale = target_bl / frag_bl

    px, py = float(pnd["x"]), float(pnd["y"])
    nx, ny = float(nd["x"]), float(nd["y"])
    target_ang = math.atan2(ny - py, nx - px)
    frag_ang = math.atan2(fy1 - fy0, fx1 - fx0)
    d_ang = target_ang - frag_ang

    def _transform_coords(mirror: bool) -> Dict[int, Tuple[float, float]]:
        out_xy: Dict[int, Tuple[float, float]] = {}
        c_rot, s_rot = math.cos(d_ang), math.sin(d_ang)
        # Rotate fragment vector in local axis frame: optional mirror across ([*] -> root) axis
        ux, uy = math.cos(frag_ang), math.sin(frag_ang)
        vx, vy = -uy, ux
        for a in rmol.GetAtoms():
            idx = a.GetIdx()
            if idx == star_idx:
                continue
            pos = conf.GetAtomPosition(idx)
            rx, ry = float(pos.x) - fx0, (-float(pos.y)) - fy0
            if mirror:
                along = rx * ux + ry * uy
                perp = -(rx * vx + ry * vy)
                rx = along * ux + perp * vx
                ry = along * uy + perp * vy
            tx = px + (rx * c_rot - ry * s_rot) * scale
            ty = py + (rx * s_rot + ry * c_rot) * scale
            out_xy[idx] = (round(tx, 2), round(ty, 2))
        return out_xy

    # Choose between normal vs mirrored orientation by maximizing clearance from existing core atoms
    xy_norm = _transform_coords(False)
    xy_mirr = _transform_coords(True)

    def _clearance(xy_map: Dict[int, Tuple[float, float]]) -> float:
        min_d = 1e9
        for fx, fy in xy_map.values():
            for oid, ond in mol._nodes.items():
                if oid in (nid, parent_id):
                    continue
                d = math.hypot(float(ond["x"]) - fx, float(ond["y"]) - fy)
                if d < min_d:
                    min_d = d
        return min_d

    chosen_xy = xy_mirr if _clearance(xy_mirr) > _clearance(xy_norm) + 0.5 else xy_norm

    # Remove old superatom node & its single connecting bond
    old_color = normalize_hex_color(nd.get("color") or "#000000") if preserve_color else "#000000"
    old_label_size = float(nd.get("label_size") or mol.label_size or 14.0)
    old_disp = str(conn_bond.get("display") or "")
    old_bcolor = str(conn_bond.get("color") or old_color)
    del mol._nodes[nid]
    mol._bonds = [b for b in mol._bonds if b is not conn_bond]

    # Insert all real atoms from expanded fragment
    idx_to_new_nid: Dict[int, str] = {}
    new_node_ids: List[str] = []
    for a in rmol.GetAtoms():
        idx = a.GetIdx()
        if idx == star_idx:
            continue
        new_id = _alloc_mol_node_id(mol)
        idx_to_new_nid[idx] = new_id
        new_node_ids.append(new_id)
        z = a.GetAtomicNum()
        tx, ty = chosen_xy[idx]
        mol._nodes[new_id] = {
            "id": new_id,
            "x": tx,
            "y": ty,
            "element": z,
            "charge": int(a.GetFormalCharge()),
            "radical": int(a.GetNumRadicalElectrons()),
            "isotope": int(a.GetIsotope()),
            "num_h": None,
            "node_type": "Element",
            "color": old_color,
            "label_just": "",
            "label_display": "",
            "label_spans": None,
            "label_size": old_label_size,
            "label_offset": None,
            "inner_fragment": None,
            "is_markush": False,
        }

    # Reconnect parent_id -> root_nid preserving original stereochemical display (wedge/hash/wavy)
    root_new_nid = idx_to_new_nid[root_idx]
    mol._bonds.append(
        {
            "id": _alloc_mol_bond_id(mol),
            "b": parent_id,
            "e": root_new_nid,
            "order": "1",
            "display": old_disp,
            "double_position": "",
            "color": old_bcolor,
            "z": 10,
            "crossing_bonds": [],
            "is_markush": False,
        }
    )

    # Kekulize aromatic rings so double bonds render cleanly in ChemDraw & SVG
    try:
        Chem.Kekulize(rmol, clearAromaticFlags=True)
    except Exception:
        pass

    # Precompute geometric ring centers in final canvas coords so every ring double bond sits strictly INSIDE its ring!
    ring_centers: List[Tuple[Set[int], float, float]] = []
    try:
        for r_atoms in rmol.GetRingInfo().AtomRings():
            r_set = {int(ai) for ai in r_atoms if int(ai) != star_idx and int(ai) in chosen_xy}
            if len(r_set) >= 3:
                rcx = sum(chosen_xy[ai][0] for ai in r_set) / float(len(r_set))
                rcy = sum(chosen_xy[ai][1] for ai in r_set) / float(len(r_set))
                ring_centers.append((r_set, rcx, rcy))
    except Exception:
        pass

    for bd in rmol.GetBonds():
        u_i, v_i = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
        if star_idx in (u_i, v_i):
            continue
        bt = bd.GetBondType()
        ord_s = "2" if bt == Chem.BondType.DOUBLE else ("3" if bt == Chem.BondType.TRIPLE else "1")
        dp_s = ""
        if ord_s == "2":
            ring_hit = next((rc for rc in ring_centers if u_i in rc[0] and v_i in rc[0]), None)
            if ring_hit is not None:
                ux_b, uy_b = chosen_xy[u_i]
                vx_b, vy_b = chosen_xy[v_i]
                _, rcx, rcy = ring_hit
                cross_in = (vx_b - ux_b) * (rcy - uy_b) - (vy_b - uy_b) * (rcx - ux_b)
                dp_s = "Left" if cross_in >= 0.0 else "Right"
            else:
                dp_s = "Center"
        mol._bonds.append(
            {
                "id": _alloc_mol_bond_id(mol),
                "b": idx_to_new_nid[u_i],
                "e": idx_to_new_nid[v_i],
                "order": ord_s,
                "display": "",
                "double_position": dp_s,
                "color": old_bcolor,
                "z": 10,
                "crossing_bonds": [],
                "is_markush": False,
            }
        )

    return {
        "ok": True,
        "mol_name": mol_name,
        "expanded_from": canon_lbl,
        "parent_node_id": parent_id,
        "root_node_id": root_new_nid,
        "added_node_ids": new_node_ids,
        "added_atom_count": len(new_node_ids),
    }


def contract_group(
    wb: Canvas,
    mol_name: str,
    atom_refs: Union[int, str, Sequence[Union[int, str]]],
    *,
    alias: Optional[str] = None,
) -> Dict[str, Any]:
    """Contract a single-attachment substituent subtree in-place back into a clean chemical abbreviation label."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    adj = _mol_adjacency(mol)

    if isinstance(atom_refs, (int, str)):
        seed_ids = {_resolve_atom_ref(wb, item, mol, atom_refs)}
    else:
        seed_ids = {_resolve_atom_ref(wb, item, mol, r) for r in atom_refs}
    if not seed_ids:
        raise ValueError("No atoms provided to contract.")

    # If a single root atom was passed, identify its bridge to the core and collect the substituent subtree.
    # Never rely solely on atom count (large groups like OTs/Fmoc/OTBDPS can outnumber a phenyl core!);
    # prefer keeping ring cores and earlier-created core atoms intact.
    if len(seed_ids) == 1:
        root_id = next(iter(seed_ids))
        rings = _find_small_rings(mol, max_len=8)
        ring_atom_set: Set[str] = {n for r in rings for n in r}
        candidates_sub: List[Tuple[Tuple[int, int, int], str, Set[str]]] = []
        for nb, _ in adj.get(root_id, ()):
            visited: Set[str] = {root_id}
            q = [root_id]
            while q:
                cur = q.pop()
                for nxt, _ in adj.get(cur, ()):
                    if cur == root_id and nxt == nb:
                        continue
                    if nxt not in visited:
                        visited.add(nxt)
                        q.append(nxt)
            if nb not in visited and len(visited) < len(mol._nodes):
                # Prefer cutting where `nb` is a ring atom and `root_id` is exocyclic (0 < 1),
                # then where `nb` has smaller numeric ID (older core atom), then smaller subtree size.
                nb_in_ring_rank = 0 if (nb in ring_atom_set and root_id not in ring_atom_set) else 1
                try:
                    nb_id_num = int(re.sub(r"\D", "", nb) or "999999")
                    root_id_num = int(re.sub(r"\D", "", root_id) or "999999")
                    older_core_rank = 0 if nb_id_num < root_id_num else 1
                except Exception:
                    older_core_rank = 1
                candidates_sub.append(((nb_in_ring_rank, older_core_rank, len(visited)), nb, visited))
        if not candidates_sub:
            raise ValueError(f"Atom '{root_id}' is not a single-attachment substituent root (inside core ring?).")
        candidates_sub.sort(key=lambda t: t[0])
        _, parent_id, branch_ids = candidates_sub[0]
    else:
        branch_ids = set(seed_ids)
        boundary: List[Tuple[str, str]] = []
        for n in branch_ids:
            for nb, _ in adj.get(n, ()):
                if nb not in branch_ids:
                    boundary.append((nb, n))
        if len(boundary) != 1:
            raise ValueError(f"Selected atoms must have exactly 1 bond to the rest of the molecule (found {len(boundary)}).")
        parent_id, root_id = boundary[0]

    # Auto-infer standard abbreviation label if alias not explicitly supplied
    chosen_alias = str(alias or "").strip()
    if not chosen_alias:
        # Build RDKit star-fragment from branch_ids and match against AbbreviationRegistry & COMMON_ABBR_SMILES
        rw = Chem.RWMol()
        b_map: Dict[str, int] = {}
        star_i = rw.AddAtom(Chem.Atom(0))
        for nid in sorted(branch_ids):
            nd = mol._nodes[nid]
            a = Chem.Atom(int(nd.get("element", 6) or 6))
            a.SetFormalCharge(int(nd.get("charge", 0) or 0))
            b_map[nid] = rw.AddAtom(a)
        rw.AddBond(star_i, b_map[root_id], Chem.BondType.SINGLE)
        for b in mol._bonds:
            u, v = str(b.get("b", "")), str(b.get("e", ""))
            if u in b_map and v in b_map:
                ord_s = str(b.get("order", "1") or "1")
                bt = Chem.BondType.DOUBLE if ord_s == "2" else (Chem.BondType.TRIPLE if ord_s == "3" else Chem.BondType.SINGLE)
                if rw.GetBondBetweenAtoms(b_map[u], b_map[v]) is None:
                    rw.AddBond(b_map[u], b_map[v], bt)
        try:
            bmol = rw.GetMol()
            Chem.SanitizeMol(bmol)
            reg = default_abbreviation_registry()
            m_entry = reg.match_branch(bmol, parent_atomic_num=int(mol._nodes[parent_id].get("element", 6) or 6))
            if m_entry is not None:
                chosen_alias = m_entry.label
            else:
                target_smi = Chem.MolToSmiles(bmol, isomericSmiles=False)
                for lbl_k, smi_v in COMMON_ABBR_SMILES.items():
                    cm = Chem.MolFromSmiles(smi_v)
                    if cm is not None and Chem.MolToSmiles(cm, isomericSmiles=False) == target_smi:
                        chosen_alias = lbl_k
                        break
        except Exception:
            pass
    if not chosen_alias:
        chosen_alias = "R"

    # Keep root_id at its exact position (preserve bond length & direction from parent_id!), drop all other branch nodes
    drop_ids = branch_ids - {root_id}
    for did in drop_ids:
        mol._nodes.pop(did, None)
    mol._bonds = [b for b in mol._bonds if str(b.get("b", "")) not in drop_ids and str(b.get("e", "")) not in drop_ids]

    rnd = mol._nodes[root_id]
    rnd["element"] = 6
    rnd["label_display"] = chosen_alias
    rnd["node_type"] = "Element"
    p_x = float(mol._nodes[parent_id]["x"])
    r_x = float(rnd["x"])
    rnd["label_just"] = "Right" if r_x < p_x - 1.0 else "Left"
    mol.set_label(root_id, chosen_alias, color=rnd.get("color") or "black")

    return {
        "ok": True,
        "mol_name": mol_name,
        "contracted_to": chosen_alias,
        "node_id": root_id,
        "removed_atom_count": len(drop_ids),
    }


def add_electronic_feature(
    wb: Canvas,
    mol_name: str,
    atom_ref: Union[int, str, Tuple[float, float], Dict[str, Any]],
    feature: str,
    *,
    pos: Union[str, float, int] = "auto",
    color: str = "black",
) -> Dict[str, Any]:
    """Attach lone pair, radical dot, formal charge badge, delta+/delta- partial charge, or p-orbital to an atom."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    nid = _resolve_atom_ref(wb, item, mol, atom_ref)
    fk = str(feature or "").strip().lower().replace("-", "_")

    if fk in ("delta_plus", "delta+", "d+", "partial_plus"):
        nd = mol._nodes[nid]
        ang = _pick_best_growth_angle_deg(mol, nid)
        bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
        tx = float(nd["x"]) + bl * 0.48 * math.cos(math.radians(ang))
        ty = float(nd["y"]) + bl * 0.48 * math.sin(math.radians(ang))
        tname = f"{mol_name}_{nid}_dplus"
        wb.text("δ+", at=(tx, ty), name=tname, color=color, size=max(9.0, float(wb.label_size or 12.0) * 0.85))
        return {"ok": True, "mol_name": mol_name, "node_id": nid, "feature": "delta_plus", "text_item": tname}

    if fk in ("delta_minus", "delta-", "d-", "partial_minus"):
        nd = mol._nodes[nid]
        ang = _pick_best_growth_angle_deg(mol, nid)
        bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
        tx = float(nd["x"]) + bl * 0.48 * math.cos(math.radians(ang))
        ty = float(nd["y"]) + bl * 0.48 * math.sin(math.radians(ang))
        tname = f"{mol_name}_{nid}_dminus"
        wb.text("δ−", at=(tx, ty), name=tname, color=color, size=max(9.0, float(wb.label_size or 12.0) * 0.85))
        return {"ok": True, "mol_name": mol_name, "node_id": nid, "feature": "delta_minus", "text_item": tname}

    map_dec = {
        "lone_pair": "lone_pair",
        "lp": "lone_pair",
        "radical": "radical",
        "dot": "radical",
        "carbene": "carbene",
        "plus": "circled_plus",
        "+": "circled_plus",
        "circled_plus": "circled_plus",
        "minus": "circled_minus",
        "-": "circled_minus",
        "circled_minus": "circled_minus",
        "orbital": "p_shaded",
        "p_orbital": "p_shaded",
        "lobe": "lobe_shaded",
    }
    dec_kind = map_dec.get(fk, fk)
    mol.decorate(nid, dec_kind, pos=pos, color=color)
    if fk in ("plus", "+", "circled_plus"):
        mol._nodes[nid]["charge"] = max(1, int(mol._nodes[nid].get("charge", 0) or 0) + 1)
    elif fk in ("minus", "-", "circled_minus"):
        mol._nodes[nid]["charge"] = min(-1, int(mol._nodes[nid].get("charge", 0) or 0) - 1)
    elif fk in ("radical", "dot"):
        mol._nodes[nid]["radical"] = 1
    return {"ok": True, "mol_name": mol_name, "node_id": nid, "feature": dec_kind}


def set_special_bond(
    wb: Canvas,
    mol_name: str,
    u_ref: Union[int, str, Sequence[Union[int, str]]],
    v_ref: Union[int, str],
    *,
    kind: str = "dative",
    color: Optional[str] = None,
) -> Dict[str, Any]:
    """Set or create a special bond: dative (coordination arrow), multicenter (ring centroid -> metal), dashed, wavy, wedge, hash."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    k = str(kind or "dative").strip().lower()

    if k in ("multicenter", "eta", "haptic", "ring_metal"):
        # u_ref can be a ring_id ("R1") or list of ring atom refs; v_ref is the metal atom
        anchors = extract_mol_anchors(wb, mol_name)
        ring_nids: List[str] = []
        if isinstance(u_ref, str) and u_ref.upper().startswith("R"):
            for r in anchors["rings"]:
                if r["ring_id"].upper() == u_ref.upper():
                    ring_nids = list(r["node_ids"])
                    break
        elif isinstance(u_ref, (list, tuple)):
            ring_nids = [_resolve_atom_ref(wb, item, mol, x) for x in u_ref]
        elif anchors["rings"]:
            ring_nids = list(anchors["rings"][0]["node_ids"])
        if len(ring_nids) < 3:
            raise ValueError("Multicenter bond requires a ring (e.g. 'R1' or >=3 ring atoms).")

        metal_nid = _resolve_atom_ref(wb, item, mol, v_ref)
        cx = sum(float(mol._nodes[n]["x"]) for n in ring_nids) / len(ring_nids)
        cy = sum(float(mol._nodes[n]["y"]) for n in ring_nids) / len(ring_nids)
        # Create a clean invisible MultiAttachment dummy node at the ring centroid and bond it to the metal
        mc_nid = _alloc_mol_node_id(mol)
        mol._nodes[mc_nid] = {
            "id": mc_nid,
            "x": round(cx, 2),
            "y": round(cy, 2),
            "element": 0,
            "charge": 0,
            "radical": 0,
            "isotope": 0,
            "num_h": 0,
            "node_type": "MultiAttachment",
            "color": normalize_hex_color(color or "#000000"),
            "label_just": "",
            "label_display": "",
            "label_spans": None,
            "label_size": float(mol.label_size or 14.0),
            "label_offset": None,
            "inner_fragment": None,
            "is_markush": False,
        }
        mol._bonds.append(
            {
                "id": _alloc_mol_bond_id(mol),
                "b": mc_nid,
                "e": metal_nid,
                "order": "1",
                "display": "Dash" if k == "eta" else "",
                "double_position": "",
                "color": normalize_hex_color(color or "#000000"),
                "z": 10,
                "crossing_bonds": [],
                "is_markush": False,
            }
        )
        return {
            "ok": True,
            "mol_name": mol_name,
            "kind": "multicenter",
            "centroid_node_id": mc_nid,
            "metal_node_id": metal_nid,
            "hapticity": len(ring_nids),
        }

    u_nid = _resolve_atom_ref(wb, item, mol, u_ref)
    v_nid = _resolve_atom_ref(wb, item, mol, v_ref)
    existing = None
    for b in mol._bonds:
        if {str(b.get("b", "")), str(b.get("e", ""))} == {u_nid, v_nid}:
            existing = b
            break

    if k == "dative":
        if existing is None:
            existing = {
                "id": _alloc_mol_bond_id(mol),
                "b": u_nid,
                "e": v_nid,
                "order": "dative",
                "display": "Dative",
                "double_position": "",
                "color": normalize_hex_color(color or "#000000"),
                "z": 10,
                "crossing_bonds": [],
                "is_markush": False,
            }
            mol._bonds.append(existing)
        else:
            existing["b"] = u_nid
            existing["e"] = v_nid
            existing["order"] = "dative"
            existing["display"] = "Dative"
            if color:
                existing["color"] = normalize_hex_color(color)
        return {"ok": True, "mol_name": mol_name, "kind": "dative", "u": u_nid, "v": v_nid}

    if existing is None:
        mol.connect_atoms(u_nid, v_nid, style=k, color=color)
    else:
        mol.set_bond((u_nid, v_nid), style=k, color=color)
    return {"ok": True, "mol_name": mol_name, "kind": k, "u": u_nid, "v": v_nid}


def compute_and_annotate_cip(
    wb: Canvas,
    mol_name: str,
    *,
    annotate: bool = True,
    color: str = "#1D4ED8",
) -> Dict[str, Any]:
    """Deterministically compute CIP stereochemistry ((R)/(S) chiral centers & (E)/(Z) double bonds) via RDKit."""
    item, mol = _get_mol_item(wb, mol_name)
    if annotate:
        _check_not_locked(item)
    rmol, nid_to_idx, idx_to_nid = _build_rdkit_from_mol(mol)
    if rmol is None:
        return {"ok": False, "mol_name": mol_name, "error": "Could not build RDKit graph for CIP perception."}

    chiral: List[Dict[str, Any]] = []
    dbl_stereo: List[Dict[str, Any]] = []
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    lbl_sz = max(8.5, float(wb.label_size or 12.0) * 0.78)

    # Read double-bond (E)/(Z) stereo BEFORE FindMolChiralCenters (modern CIP pass can reset bond stereo tags)
    raw_dbl_stereo: List[Tuple[str, str, str]] = []
    for bd in rmol.GetBonds():
        if bd.GetBondType() != Chem.BondType.DOUBLE:
            continue
        st = bd.GetStereo()
        if st in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
            tag = "(E)" if st == Chem.BondStereo.STEREOE else "(Z)"
            u = idx_to_nid.get(bd.GetBeginAtomIdx())
            v = idx_to_nid.get(bd.GetEndAtomIdx())
            if u and v and u in mol._nodes and v in mol._nodes:
                raw_dbl_stereo.append((u, v, tag))

    try:
        centers = Chem.FindMolChiralCenters(rmol, includeUnassigned=False, useLegacyImplementation=False)
    except Exception:
        centers = Chem.FindMolChiralCenters(rmol, includeUnassigned=False)

    created_labels: List[str] = []
    for aidx, cip in centers:
        nid = idx_to_nid.get(aidx)
        if not nid or nid not in mol._nodes:
            continue
        chiral.append({"node_id": nid, "cip": f"({cip})"})
        if annotate:
            nd = mol._nodes[nid]
            ang = _pick_best_growth_angle_deg(mol, nid)
            tx = float(nd["x"]) + bl * 0.44 * math.cos(math.radians(ang))
            ty = float(nd["y"]) + bl * 0.44 * math.sin(math.radians(ang))
            tname = f"{mol_name}_{nid}_cip"
            # Remove prior CIP tag if re-running
            wb._items = [x for x in wb._items if x.name != tname]
            wb.text(f"({cip})", at=(tx, ty), name=tname, color=color, size=lbl_sz, italic=True)
            created_labels.append(tname)

    for u, v, tag in raw_dbl_stereo:
        dbl_stereo.append({"u": u, "v": v, "cip": tag})
        if annotate:
            nu, nv = mol._nodes[u], mol._nodes[v]
            mx, my = 0.5 * (float(nu["x"]) + float(nv["x"])), 0.5 * (float(nu["y"]) + float(nv["y"]))
            dx, dy = float(nv["x"]) - float(nu["x"]), float(nv["y"]) - float(nu["y"])
            ln = max(math.hypot(dx, dy), 1e-4)
            nx_p, ny_p = -dy / ln, dx / ln
            tx, ty = mx + nx_p * bl * 0.36, my + ny_p * bl * 0.36
            tname = f"{mol_name}_{u}_{v}_ez"
            wb._items = [x for x in wb._items if x.name != tname]
            wb.text(tag, at=(tx, ty), name=tname, color=color, size=lbl_sz, italic=True)
            created_labels.append(tname)

    return {
        "ok": True,
        "mol_name": mol_name,
        "chiral_centers": chiral,
        "double_bonds": dbl_stereo,
        "annotated_items": created_labels,
    }
