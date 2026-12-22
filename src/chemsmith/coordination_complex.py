"""General-purpose transition-metal coordination complex builder for ChemSmith.

Constructs arbitrary coordination complexes (octahedral, square planar, tetrahedral,
trigonal bipyramidal, square pyramidal, linear, or custom directional layouts) as
100% native editable ChemDraw ``Mol`` objects (with native CDXML ``Dative``,
``WedgeBegin``, ``WedgedHashBegin``, ``Double``, ``Triple``, and ``Dash`` bonds),
optional intramolecular bridging atoms (e.g. ``O-H···O`` H-bonds or mu-bridges),
and optional single outer charge brackets ``[ ... ]+`` + bottom caption.
"""

from __future__ import annotations

from dataclasses import replace as _dc_replace
import math
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from rdkit import Chem

from .core.label_truth import flip_left_chem_label
from .workbench.canvas import Canvas, ItemHandle
from .workbench.mol import Mol
from .workbench.rich import RichSpan, normalize_hex_color, parse_workbench_text

__all__ = [
    "GEOMETRY_PRESETS_DEG",
    "build_coordination_complex",
]

# Standard mathematical polar angles in degrees: 0=right, 90=up, 180=left, -90=down.
_DIR_ANGLES_DEG: Dict[str, float] = {
    "right": 0.0,
    "east": 0.0,
    "e": 0.0,
    "up": 90.0,
    "top": 90.0,
    "north": 90.0,
    "n": 90.0,
    "left": 180.0,
    "west": 180.0,
    "w": 180.0,
    "down": -90.0,
    "bottom": -90.0,
    "south": -90.0,
    "s": -90.0,
    "up_right": 40.0,
    "top_right": 40.0,
    "ne": 40.0,
    "up_left": 145.0,
    "top_left": 145.0,
    "nw": 145.0,
    "down_left": -145.0,
    "bottom_left": -145.0,
    "sw": -145.0,
    "down_right": -40.0,
    "bottom_right": -40.0,
    "se": -40.0,
}

GEOMETRY_PRESETS_DEG: Dict[str, List[Tuple[float, str]]] = {
    "octahedral": [
        (90.0, "single"),
        (0.0, "single"),
        (-90.0, "single"),
        (180.0, "single"),
        (145.0, "hash"),
        (-145.0, "wedge"),
    ],
    "square_planar": [
        (45.0, "single"),
        (135.0, "single"),
        (-135.0, "single"),
        (-45.0, "single"),
    ],
    "tetrahedral": [
        (90.0, "single"),
        (-30.0, "single"),
        (-145.0, "wedge"),
        (155.0, "hash"),
    ],
    "trigonal_bipyramidal": [
        (90.0, "single"),
        (-90.0, "single"),
        (0.0, "single"),
        (145.0, "hash"),
        (-145.0, "wedge"),
    ],
    "square_pyramidal": [
        (90.0, "single"),
        (35.0, "hash"),
        (145.0, "hash"),
        (-145.0, "wedge"),
        (-35.0, "wedge"),
    ],
    "linear": [
        (180.0, "single"),
        (0.0, "single"),
    ],
}

_PT = Chem.GetPeriodicTable()

# Carboxylate / acyloxy patterns:
# 1) O-bound anionic acyloxy: OC(=O)CF3, OC(=O)R, TFA, OAc, OBz, O2CCF3, O2CR
_ACYL_O_RE = re.compile(
    r"^(?:O-?C\(=O\)-?|O2C-?|O\(C=O\)-?)(.+)$",
    re.IGNORECASE,
)
# 2) Carbonyl-O bound carboxylic acid/ester: O=C(CF3)O, O=C(CF3)OH, O=C(OH)CF3, O=C(O)CF3
_CARB_O_RE = re.compile(
    r"^O=C\(([^)]+)\)(OH?|OR?)$",
    re.IGNORECASE,
)
_CARB_O_ALT_RE = re.compile(
    r"^O=C(?:-?([A-Za-z0-9_]+)-?(OH?)|\((OH?)\)(.+))$",
    re.IGNORECASE,
)

# Short named ligands for chemist ergonomics
_NAMED_LIGAND_SHORTHANDS: Dict[str, str] = {
    "tfa": "OC(=O)CF3",
    "tfa_h": "O=C(CF3)O",
    "tfah": "O=C(CF3)O",
    "oac": "OC(=O)Me",
    "obz": "OC(=O)Ph",
    "mecn": "N#C-CH3",
    "ch3cn": "N#C-CH3",
    "acetonitrile": "N#C-CH3",
    "co": "C#O",
    "cn": "C#N",
    "n2": "N#N",
    "h2o": "OH2",
    "water": "OH2",
    "oh2": "OH2",
}


def _resolve_angle_deg(val: Any, fallback: float = 0.0) -> float:
    if val is None:
        return float(fallback)
    if isinstance(val, (int, float)):
        return float(val)
    s = str(val).strip().lower().replace("-", "_").replace(" ", "_")
    if s in _DIR_ANGLES_DEG:
        return _DIR_ANGLES_DEG[s]
    try:
        return float(s)
    except ValueError:
        return float(fallback)


def _unit_vec(angle_deg: float) -> Tuple[float, float]:
    """Convert standard math angle (0=right, 90=up, -90=down) into screen-Y-down unit vector."""
    rad = math.radians(float(angle_deg))
    return math.cos(rad), -math.sin(rad)


_ELEMENT_Z: Dict[str, int] = {
    _PT.GetElementSymbol(z): z for z in range(1, 119)
}


def _atomic_num_from_text(text: str) -> int:
    s = re.sub(r"[^A-Za-z]", "", str(text or ""))
    if not s:
        return 6
    # Match exact element symbol (e.g. Fe, Cl, Br, Pd, Ir) without matching CH3 -> Ch
    if len(s) >= 2 and s[0].isupper() and s[1].islower():
        cand2 = s[:2]
        if cand2 in _ELEMENT_Z:
            return _ELEMENT_Z[cand2]
    cand1 = s[0].upper()
    if cand1 in _ELEMENT_Z:
        return _ELEMENT_Z[cand1]
    return 0


def _normalize_center_text(center: str) -> str:
    """Convert common oxidation-state notations like Fe(III), Fe^III, Fe^{III} into crisp rich markup."""
    s = str(center or "M").strip()
    # Bare Roman oxidation state in parentheses after element symbol: Fe(III) -> Fe^{III}
    m_rom = re.match(r"^([A-Z][a-z]?)\(([IVX]+)\)$", s)
    if m_rom:
        return f"{m_rom.group(1)}^{{{m_rom.group(2)}}}"
    # Fe^III -> Fe^{III}
    s = re.sub(r"\^([IVX]+)\b", r"^{\1}", s)
    return s


def _make_rich_spans(
    text: str,
    *,
    color: str,
    size: float,
    bold: bool = False,
    auto_chem: bool = True,
) -> List[RichSpan]:
    spans = parse_workbench_text(
        str(text),
        default_color=normalize_hex_color(color),
        default_size=float(size),
        auto_chem=auto_chem,
    )
    if bold:
        return [_dc_replace(sp, bold=True) for sp in spans]
    return spans


def _orient_terminal_label(label: str, ux: float) -> str:
    """Mirror asymmetric terminal group labels when pointing left (ux < -0.25) so C/O attaches cleanly."""
    s = str(label or "").strip()
    if not s:
        return s
    if ux < -0.25:
        if s in ("CF3", "CF₃"):
            return "F3C"
        if s in ("CH3", "CH₃"):
            return "H3C"
        if s in ("OH",):
            return "HO"
        if s in ("OH2", "H2O"):
            return "H2O"
        if s in ("NH2",):
            return "H2N"
        if s in ("NO2",):
            return "O2N"
        if s in ("CO2Me",):
            return "MeO2C"
        if s in ("CO2Et",):
            return "EtO2C"
        flipped = flip_left_chem_label(s)
        if flipped:
            return flipped
    return s


def _parse_linear_chain(spec: str) -> Optional[List[Tuple[str, str]]]:
    """Parse linear multi-bond ligand like 'N#C-CH3', 'C#O', 'N#N', 'O=C=O', 'N#-CH3'.

    Returns list of (atom_label, bond_order_to_next) where the last entry has bond_order_to_next=''.
    """
    s = str(spec or "").strip()
    if not any(ch in s for ch in ("#", "=", "-")):
        return None
    # Do not confuse branched parentheses or aromatic rings with linear chains
    if any(ch in s for ch in ("(", ")", "[", "]", "1", "2")):
        return None
    tokens = re.split(r"([#=-])", s)
    if len(tokens) < 3 or len(tokens) % 2 == 0:
        return None
    pairs: List[Tuple[str, str]] = []
    order_map = {"-": "1", "=": "2", "#": "3"}
    for i in range(0, len(tokens), 2):
        atom_tok = tokens[i].strip()
        bond_tok = tokens[i + 1].strip() if i + 1 < len(tokens) else ""
        if i == 0 and not atom_tok:
            return None
        if i == len(tokens) - 1 and not atom_tok:
            return None
        pairs.append((atom_tok, order_map.get(bond_tok, "")))
    return pairs


def _bond_spec_to_cdxml(
    bond_kind: str,
    src_id: str,
    dst_id: str,
    *,
    color: str,
    bid: str,
) -> Dict[str, Any]:
    """Convert intuitive bond style into native Mol/CDXML bond dict.

    Convention for ligand -> center bond:
      - `src_id` is center metal, `dst_id` is ligand donor atom.
      - `bond_kind == 'dative'`: arrow points FROM ligand donor TO center metal (L -> M).
      - `bond_kind == 'dative_out'`: arrow points FROM center metal TO ligand donor (M -> L).
      - `bond_kind == 'wedge'`: solid wedge widening from center toward donor (or `wedge_to_center` reversed).
      - `bond_kind == 'hash'`: hashed wedge widening from center toward donor (`WedgedHashBegin`, M -> L).
      - `bond_kind == 'hash_to_center'`: hashed wedge widening from donor toward center (`WedgedHashBegin`, L -> M).
    """
    bk = str(bond_kind or "single").strip().lower().replace("-", "_")
    col = normalize_hex_color(color)
    b_id, e_id = src_id, dst_id
    order = "1"
    display = ""

    if bk in ("dative", "coord", "coordinate", "dative_in", "arrow_to_center"):
        # Arrow points from donor (dst_id) -> metal (src_id)
        b_id, e_id = dst_id, src_id
        order = "dative"
        display = "Dative"
    elif bk in ("dative_out", "arrow_from_center"):
        b_id, e_id = src_id, dst_id
        order = "dative"
        display = "Dative"
    elif bk in ("double", "2"):
        order = "2"
    elif bk in ("triple", "3"):
        order = "3"
    elif bk in ("wedge", "up", "solid_wedge"):
        order = "1"
        display = "WedgeBegin"
    elif bk in ("wedge_to_center", "wedge_rev"):
        b_id, e_id = dst_id, src_id
        order = "1"
        display = "WedgeBegin"
    elif bk in ("hash", "down", "wedged_hash", "hashed_wedge"):
        order = "1"
        display = "WedgedHashBegin"
    elif bk in ("hash_to_center", "hash_rev"):
        b_id, e_id = dst_id, src_id
        order = "1"
        display = "WedgedHashBegin"
    elif bk in ("dashed", "dash", "hbond"):
        order = "1"
        display = "Dash"
    elif bk in ("bold",):
        order = "1"
        display = "Bold"

    bd: Dict[str, Any] = {
        "id": bid,
        "b": b_id,
        "e": e_id,
        "order": order,
        "color": col,
    }
    if display:
        bd["display"] = display
    return bd


def _pick_atom_color(
    atom_colors: Dict[str, str],
    default_color: str,
    *keys: str,
) -> str:
    if not atom_colors:
        return default_color
    low_map = {str(k).strip().lower(): normalize_hex_color(v) for k, v in atom_colors.items()}
    for k in keys:
        ks = str(k or "").strip().lower()
        if ks and ks in low_map:
            return low_map[ks]
    return default_color


def build_coordination_complex(
    wb: Canvas,
    center: str,
    ligands: Sequence[Dict[str, Any]],
    *,
    geometry: str = "custom",
    at_bl: Optional[Tuple[float, float]] = None,
    right_of: Optional[str] = None,
    left_of: Optional[str] = None,
    below: Optional[str] = None,
    above: Optional[str] = None,
    align_y: Optional[str] = None,
    gap_bl: float = 1.8,
    skeleton_color: Optional[str] = None,
    center_color: Optional[str] = None,
    center_bold: bool = False,
    label_size: Optional[float] = None,
    extra_bonds: Optional[Sequence[Dict[str, Any]]] = None,
    bridges: Optional[Sequence[Dict[str, Any]]] = None,
    bracket: Optional[Union[bool, Dict[str, Any]]] = None,
    caption: Optional[str] = None,
    caption_color: Optional[str] = None,
    caption_size: Optional[float] = None,
    caption_bold: bool = True,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Assemble an arbitrary transition-metal coordination complex natively on ``wb``."""
    bl = max(8.0, float(wb.bond_length or 25.2))
    lsize = float(label_size if label_size is not None else getattr(wb, "label_size", 14.0) or 14.0)
    skel_col = normalize_hex_color(
        skeleton_color
        or getattr(wb, "default_skeleton_color", None)
        or "#000000"
    )
    c_col = normalize_hex_color(center_color or skel_col)

    nodes: Dict[str, Dict[str, Any]] = {}
    bonds: List[Dict[str, Any]] = []
    extra_decs: List[Dict[str, Any]] = []
    anchors: Dict[str, str] = {}
    next_id = 100

    def alloc_id() -> str:
        nonlocal next_id
        next_id += 1
        return str(next_id)

    def add_node(
        x: float,
        y: float,
        *,
        label: str = "",
        element: Optional[int] = None,
        color: str = skel_col,
        bold: bool = False,
        size: float = lsize,
        just: str = "Center",
        auto_chem: bool = True,
    ) -> str:
        nid = alloc_id()
        el = int(element) if element is not None else (_atomic_num_from_text(label) if label else 6)
        nd: Dict[str, Any] = {
            "id": nid,
            "x": float(x),
            "y": float(y),
            "element": el,
            "color": normalize_hex_color(color),
            "node_type": "Element" if el > 0 else "Nickname",
            "charge": 0,
            "isotope": 0,
            "radical": 0,
            "num_hydrogens": None,
            "label_size": float(size),
            "label_just": just,
            "label_offset": None,
        }
        if label:
            nd["label_spans"] = _make_rich_spans(
                label,
                color=color,
                size=size,
                bold=bold,
                auto_chem=auto_chem,
            )
            nd["num_hydrogens"] = 0
        else:
            nd["label_spans"] = None
        nodes[nid] = nd
        return nid

    # 1. Center metal atom at local origin (0, 0)
    center_lbl = _normalize_center_text(center)
    center_nid = add_node(
        0.0,
        0.0,
        label=center_lbl,
        element=_atomic_num_from_text(center_lbl) or 26,
        color=c_col,
        bold=center_bold,
        size=lsize * 1.04,
    )
    anchors["center"] = center_nid
    anchors["metal"] = center_nid
    anchors["M"] = center_nid

    geom_slots = GEOMETRY_PRESETS_DEG.get(str(geometry or "custom").strip().lower(), [])

    # 2. Attach every ligand around the metal center
    for idx, lig in enumerate(ligands or ()):
        if not isinstance(lig, dict):
            continue
        lid = str(lig.get("id") or lig.get("name") or f"L{idx + 1}").strip()
        default_ang, default_bond = geom_slots[idx] if idx < len(geom_slots) else (idx * 60.0, "single")
        ang_deg = _resolve_angle_deg(lig.get("angle", lig.get("angle_deg", lig.get("dir"))), fallback=default_ang)
        ux, uy = _unit_vec(ang_deg)

        bond_kind = str(lig.get("bond") or lig.get("bond_style") or default_bond).strip().lower()
        is_dative = bond_kind in ("dative", "coord", "coordinate", "dative_in", "dative_out", "arrow_to_center")
        default_len = 1.55 if is_dative else 1.24
        len_bl = float(lig.get("length_bl") or default_len)
        len_pt = len_bl * bl

        lig_col = normalize_hex_color(lig.get("color") or skel_col)
        bond_col = normalize_hex_color(lig.get("bond_color") or lig_col)
        atom_colors = dict(lig.get("atom_colors") or {})
        bold_atoms = {str(x).strip().lower() for x in (lig.get("bold_atoms") or ())}

        raw_spec = str(lig.get("spec") or lig.get("ligand") or lig.get("label") or "L").strip()
        canon_spec = raw_spec if lig.get("keep_label") else _NAMED_LIGAND_SHORTHANDS.get(raw_spec.lower(), raw_spec)

        dx0 = ux * len_pt
        dy0 = uy * len_pt

        # --- Case A: Carboxylate / acyloxy ligands ---
        m_acyl = _ACYL_O_RE.match(canon_spec)
        m_carb = _CARB_O_RE.match(canon_spec) or _CARB_O_ALT_RE.match(canon_spec)

        if m_acyl:
            # O(donor) - C(=O) - R
            r_raw = m_acyl.group(1).strip()
            donor_col = _pick_atom_color(atom_colors, lig_col, "donor", "o", "o_donor")
            donor_nid = add_node(
                dx0,
                dy0,
                label="O",
                element=8,
                color=donor_col,
                bold=("o" in bold_atoms or "donor" in bold_atoms),
            )
            anchors[f"{lid}:donor"] = donor_nid
            anchors[f"{lid}:O"] = donor_nid
            anchors[f"{lid}:O_donor"] = donor_nid
            bonds.append(_bond_spec_to_cdxml(bond_kind, center_nid, donor_nid, color=bond_col, bid=alloc_id()))

            # Choose direction from donor O to carbonyl C
            c_ang_opt = lig.get("carbon_angle")
            if c_ang_opt is not None:
                c_ang = _resolve_angle_deg(c_ang_opt, ang_deg)
            else:
                bside = str(lig.get("branch_side") or "auto").strip().lower()
                if bside == "right":
                    c_ang = ang_deg - 48.0
                elif bside == "left":
                    c_ang = ang_deg + 48.0
                elif bside == "down":
                    c_ang = -120.0 if ux < 0 else -60.0
                elif bside == "up":
                    c_ang = 120.0 if ux < 0 else 60.0
                else:
                    # Default outward 120 deg bend away from horizontal clutter
                    c_ang = (ang_deg - 52.0) if ang_deg >= 0 else (ang_deg + 52.0)

            c_len = float(lig.get("c_length_bl", 0.96)) * bl
            cux, cuy = _unit_vec(c_ang)
            cx_pt = dx0 + cux * c_len
            cy_pt = dy0 + cuy * c_len
            c_nid = add_node(cx_pt, cy_pt, label="", element=6, color=lig_col)
            anchors[f"{lid}:C"] = c_nid
            bonds.append({"id": alloc_id(), "b": donor_nid, "e": c_nid, "order": "1", "color": lig_col})

            # Carbonyl =O and R branches at 120 deg from O->C vector
            carb_ang_opt = lig.get("carbonyl_angle")
            r_ang_opt = lig.get("r_angle")
            carb_side = str(lig.get("carbonyl_side") or "auto").strip().lower()
            if carb_ang_opt is not None:
                carb_ang = _resolve_angle_deg(carb_ang_opt, c_ang - 60.0)
            elif carb_side == "right":
                carb_ang = c_ang - 60.0
            elif carb_side == "left":
                carb_ang = c_ang + 60.0
            elif carb_side == "down":
                carb_ang = -90.0
            elif carb_side == "up":
                carb_ang = 90.0
            else:
                # Place carbonyl O on the clockwise side of O->C unless flipped
                carb_ang = c_ang + (60.0 if lig.get("flip") else -60.0)

            if r_ang_opt is not None:
                r_ang = _resolve_angle_deg(r_ang_opt, c_ang + 60.0)
            else:
                # Choose opposite 120 deg branch from carbonyl O
                diff = ((carb_ang - c_ang + 180.0) % 360.0) - 180.0
                r_ang = c_ang - (60.0 if diff >= 0 else -60.0)

            o2_len = float(lig.get("carbonyl_length_bl", 0.94)) * bl
            o2ux, o2uy = _unit_vec(carb_ang)
            o2_col = _pick_atom_color(atom_colors, lig_col, "o_carbonyl", "carbonyl", "o2")
            o2_nid = add_node(
                cx_pt + o2ux * o2_len,
                cy_pt + o2uy * o2_len,
                label="O",
                element=8,
                color=o2_col,
                bold=("o_carbonyl" in bold_atoms or "carbonyl" in bold_atoms),
            )
            anchors[f"{lid}:O_carbonyl"] = o2_nid
            anchors[f"{lid}:carbonyl"] = o2_nid
            bonds.append(
                {
                    "id": alloc_id(),
                    "b": c_nid,
                    "e": o2_nid,
                    "order": "2",
                    "double_position": "Center",
                    "color": lig_col,
                }
            )

            r_len = float(lig.get("r_length_bl", 0.98)) * bl
            rux, ruy = _unit_vec(r_ang)
            r_lbl = _orient_terminal_label(r_raw, rux)
            r_col = _pick_atom_color(atom_colors, lig_col, "r", r_raw, r_lbl)
            r_nid = add_node(
                cx_pt + rux * r_len,
                cy_pt + ruy * r_len,
                label=r_lbl,
                element=6,
                color=r_col,
                bold=("r" in bold_atoms or r_raw.lower() in bold_atoms or r_lbl.lower() in bold_atoms),
            )
            anchors[f"{lid}:R"] = r_nid
            bonds.append({"id": alloc_id(), "b": c_nid, "e": r_nid, "order": "1", "color": lig_col})

        elif m_carb:
            # Carbonyl-O bound carboxylic acid: M <- O = C(R) - O(H)
            r_raw = m_carb.group(1).strip()
            oh_raw = m_carb.group(2).strip()
            donor_col = _pick_atom_color(atom_colors, lig_col, "donor", "o_carbonyl", "carbonyl", "o")
            donor_nid = add_node(
                dx0,
                dy0,
                label="O",
                element=8,
                color=donor_col,
                bold=("donor" in bold_atoms or "o_carbonyl" in bold_atoms),
            )
            anchors[f"{lid}:donor"] = donor_nid
            anchors[f"{lid}:O_carbonyl"] = donor_nid
            anchors[f"{lid}:carbonyl"] = donor_nid
            bonds.append(_bond_spec_to_cdxml(bond_kind, center_nid, donor_nid, color=bond_col, bid=alloc_id()))

            c_ang = _resolve_angle_deg(lig.get("carbon_angle"), ang_deg - 45.0 if ux < 0 else ang_deg + 45.0)
            c_len = float(lig.get("c_length_bl", 0.94)) * bl
            cux, cuy = _unit_vec(c_ang)
            cx_pt = dx0 + cux * c_len
            cy_pt = dy0 + cuy * c_len
            c_nid = add_node(cx_pt, cy_pt, label="", element=6, color=lig_col)
            anchors[f"{lid}:C"] = c_nid
            bonds.append(
                {
                    "id": alloc_id(),
                    "b": donor_nid,
                    "e": c_nid,
                    "order": "2",
                    "double_position": "Center",
                    "color": lig_col,
                }
            )

            oh_ang = _resolve_angle_deg(lig.get("hydroxyl_angle"), c_ang + 60.0 if ux < 0 else c_ang - 60.0)
            r_ang = _resolve_angle_deg(lig.get("r_angle"), c_ang - 60.0 if ux < 0 else c_ang + 60.0)

            oh_len = float(lig.get("hydroxyl_length_bl", 0.96)) * bl
            ohux, ohuy = _unit_vec(oh_ang)
            oh_lbl = _orient_terminal_label(oh_raw, ohux) if oh_raw.upper() == "OH" else oh_raw
            oh_col = _pick_atom_color(atom_colors, lig_col, "o_hydroxyl", "hydroxyl", "oh", "o")
            oh_nid = add_node(
                cx_pt + ohux * oh_len,
                cy_pt + ohuy * oh_len,
                label=oh_lbl,
                element=8,
                color=oh_col,
                bold=("o_hydroxyl" in bold_atoms or "oh" in bold_atoms),
            )
            anchors[f"{lid}:O_hydroxyl"] = oh_nid
            anchors[f"{lid}:O"] = oh_nid
            bonds.append({"id": alloc_id(), "b": c_nid, "e": oh_nid, "order": "1", "color": lig_col})

            r_len = float(lig.get("r_length_bl", 0.98)) * bl
            rux, ruy = _unit_vec(r_ang)
            r_lbl = _orient_terminal_label(r_raw, rux)
            r_col = _pick_atom_color(atom_colors, lig_col, "r", r_raw, r_lbl)
            r_nid = add_node(
                cx_pt + rux * r_len,
                cy_pt + ruy * r_len,
                label=r_lbl,
                element=6,
                color=r_col,
                bold=("r" in bold_atoms or r_raw.lower() in bold_atoms or r_lbl.lower() in bold_atoms),
            )
            anchors[f"{lid}:R"] = r_nid
            bonds.append({"id": alloc_id(), "b": c_nid, "e": r_nid, "order": "1", "color": lig_col})

        else:
            # --- Case B: Linear multi-bond chain (e.g. N#C-CH3, C#O, N#N) ---
            lin_chain = _parse_linear_chain(canon_spec)
            if lin_chain is not None:
                implicit_sp_c = bool(lig.get("implicit_sp_carbon", True))
                seg_bl = float(lig.get("segment_length_bl", 0.96))
                seg_pt = seg_bl * bl
                prev_nid = center_nid
                for seg_idx, (tok, next_ord) in enumerate(lin_chain):
                    px = dx0 + ux * (seg_idx * seg_pt)
                    py = dy0 + uy * (seg_idx * seg_pt)
                    is_mid_sp_c = (
                        implicit_sp_c
                        and tok == "C"
                        and 0 < seg_idx < len(lin_chain) - 1
                        and (next_ord == "3" or lin_chain[seg_idx - 1][1] == "3")
                    )
                    lbl_use = "" if is_mid_sp_c else (
                        _orient_terminal_label(tok, ux) if seg_idx == len(lin_chain) - 1 else tok
                    )
                    lbl_just = "Center"
                    if lbl_use and len(lbl_use) >= 2 and seg_idx == len(lin_chain) - 1:
                        if ux > 0.6:
                            lbl_just = "Left"
                        elif ux < -0.6:
                            lbl_just = "Right"
                    node_col = _pick_atom_color(
                        atom_colors,
                        lig_col,
                        "donor" if seg_idx == 0 else f"a{seg_idx}",
                        tok,
                        lbl_use,
                    )
                    nid_cur = add_node(
                        px,
                        py,
                        label=lbl_use,
                        element=_atomic_num_from_text(tok) if tok else 6,
                        color=node_col,
                        bold=(tok.lower() in bold_atoms or (seg_idx == 0 and "donor" in bold_atoms)),
                        just=lbl_just,
                    )
                    if seg_idx == 0:
                        anchors[f"{lid}:donor"] = nid_cur
                        anchors[f"{lid}:{tok}"] = nid_cur
                        bonds.append(_bond_spec_to_cdxml(bond_kind, center_nid, nid_cur, color=bond_col, bid=alloc_id()))
                    else:
                        prev_ord = lin_chain[seg_idx - 1][1] or "1"
                        seg_col = normalize_hex_color(lig.get("chain_bond_color") or lig_col)
                        bd_seg: Dict[str, Any] = {
                            "id": alloc_id(),
                            "b": prev_nid,
                            "e": nid_cur,
                            "order": prev_ord,
                            "color": seg_col,
                        }
                        if prev_ord == "2":
                            bd_seg["double_position"] = "Center"
                        bonds.append(bd_seg)
                    anchors[f"{lid}:a{seg_idx}"] = nid_cur
                    if seg_idx == len(lin_chain) - 1:
                        anchors[f"{lid}:end"] = nid_cur
                    prev_nid = nid_cur
            else:
                # --- Case C: Simple monoatomic/abbreviated ligand or general SMILES fragment ---
                is_simple_lbl = (
                    len(canon_spec) <= 10
                    and not any(ch in canon_spec for ch in ("1", "2", "(", ")", "=", "#", "@", "/", "\\"))
                )
                if is_simple_lbl:
                    lbl_use = _orient_terminal_label(canon_spec, ux) if not lig.get("keep_label") else canon_spec
                    donor_col = _pick_atom_color(atom_colors, lig_col, "donor", canon_spec, lbl_use)
                    is_bold_l = bool(lig.get("bold") or "donor" in bold_atoms or canon_spec.lower() in bold_atoms)
                    rot_deg_l = float(lig.get("rotation") or 0.0)
                    if abs(rot_deg_l) > 1e-2:
                        # Invisible bond-endpoint anchor + native CDXML rotated text_symbol decoration
                        donor_nid = add_node(dx0, dy0, label="", element=6, color=donor_col)
                        # Push rotated label slightly past bond endpoint along outward direction (ux, uy)
                        text_pad = float(lig.get("label_offset_bl", 0.30)) * bl
                        est_half = 0.24 * len(lbl_use) * lsize
                        extra_decs.append(
                            {
                                "kind": "text_symbol",
                                "subtype": "rotated_ligand",
                                "x": round(dx0 + ux * (text_pad + est_half), 2),
                                "y": round(dy0 + uy * (text_pad + est_half), 2),
                                "text": lbl_use,
                                "just": "Center",
                                "size": float(lsize),
                                "bold": is_bold_l,
                                "rich": True,
                                "rotation": rot_deg_l,
                                "color": donor_col,
                            }
                        )
                    else:
                        lbl_just_s = "Left" if (ux > 0.6 and len(lbl_use) >= 2) else ("Right" if (ux < -0.6 and len(lbl_use) >= 2) else "Center")
                        donor_nid = add_node(
                            dx0,
                            dy0,
                            label=lbl_use,
                            element=_atomic_num_from_text(canon_spec) or 0,
                            color=donor_col,
                            bold=is_bold_l,
                            just=lbl_just_s,
                        )
                    anchors[f"{lid}:donor"] = donor_nid
                    anchors[f"{lid}:end"] = donor_nid
                    bonds.append(_bond_spec_to_cdxml(bond_kind, center_nid, donor_nid, color=bond_col, bid=alloc_id()))
                else:
                    # General RDKit SMILES fragment stitched cleanly onto the donor bond end
                    sub_mol = Mol.stamp(canon_spec, bond_length=bl, label_size=lsize, skeleton_color=lig_col)
                    sub_nodes = list(sub_mol._nodes.values())
                    if not sub_nodes:
                        raise ValueError(f"Ligand '{lid}' spec '{canon_spec}' produced no atoms.")
                    # Pick donor atom: explicit index or first heteroatom (P, N, O, S) else first node
                    donor_idx = lig.get("donor_index")
                    if donor_idx is not None and 0 <= int(donor_idx) < len(sub_nodes):
                        src_donor = sub_nodes[int(donor_idx)]
                    else:
                        het = [n for n in sub_nodes if int(n.get("element", 6) or 6) in (15, 7, 8, 16)]
                        src_donor = het[0] if het else sub_nodes[0]

                    sx0, sy0 = float(src_donor["x"]), float(src_donor["y"])
                    # Align fragment centroid along outward direction (ux, uy)
                    if len(sub_nodes) > 1:
                        cx_sub = sum(float(n["x"]) for n in sub_nodes) / len(sub_nodes)
                        cy_sub = sum(float(n["y"]) for n in sub_nodes) / len(sub_nodes)
                        vx, vy = cx_sub - sx0, cy_sub - sy0
                        if math.hypot(vx, vy) > 1e-3:
                            cur_ang = math.atan2(vy, vx)
                            tgt_ang = math.atan2(uy, ux)
                            rot = tgt_ang - cur_ang
                            ca, sa = math.cos(rot), math.sin(rot)
                        else:
                            ca, sa = 1.0, 0.0
                    else:
                        ca, sa = 1.0, 0.0

                    id_map: Dict[str, str] = {}
                    for old_id, nd_sub in sub_mol._nodes.items():
                        rx = float(nd_sub["x"]) - sx0
                        ry = float(nd_sub["y"]) - sy0
                        nx_new = dx0 + rx * ca - ry * sa
                        ny_new = dy0 + rx * sa + ry * ca
                        new_id = alloc_id()
                        nd_copy = dict(nd_sub)
                        nd_copy["id"] = new_id
                        nd_copy["x"] = nx_new
                        nd_copy["y"] = ny_new
                        nodes[new_id] = nd_copy
                        id_map[old_id] = new_id

                    for bd_sub in sub_mol._bonds:
                        b_old, e_old = str(bd_sub["b"]), str(bd_sub["e"])
                        if b_old in id_map and e_old in id_map:
                            bd_copy = dict(bd_sub)
                            bd_copy["id"] = alloc_id()
                            bd_copy["b"] = id_map[b_old]
                            bd_copy["e"] = id_map[e_old]
                            bonds.append(bd_copy)

                    donor_nid = id_map[str(src_donor["id"])]
                    anchors[f"{lid}:donor"] = donor_nid
                    bonds.append(_bond_spec_to_cdxml(bond_kind, center_nid, donor_nid, color=bond_col, bid=alloc_id()))

    # 3. Extra internal / secondary coordination bonds (e.g. hemilabile carbonyl O -> Fe dative arrow)
    def resolve_anchor(ref: str) -> str:
        key = str(ref or "").strip()
        if key in anchors:
            return anchors[key]
        low_k = key.lower()
        for ak, av in anchors.items():
            if ak.lower() == low_k:
                return av
        raise ValueError(f"Unknown complex anchor '{ref}'. Available: {', '.join(sorted(anchors.keys()))}")

    for eb in extra_bonds or ():
        if not isinstance(eb, dict):
            continue
        from_id = resolve_anchor(str(eb.get("from") or ""))
        to_id = resolve_anchor(str(eb.get("to") or "center"))
        bkind = str(eb.get("bond") or "dative").strip().lower()
        bcol = normalize_hex_color(eb.get("color") or skel_col)
        # Note: for extra_bonds, `from -> to` is explicit (dative points from -> to)
        if bkind in ("dative", "coord", "coordinate"):
            bonds.append(
                {
                    "id": alloc_id(),
                    "b": from_id,
                    "e": to_id,
                    "order": "dative",
                    "display": "Dative",
                    "color": bcol,
                }
            )
        else:
            bonds.append(_bond_spec_to_cdxml(bkind, from_id, to_id, color=bcol, bid=alloc_id()))

    # 4. Intramolecular bridging atoms (e.g. O - H ... O hydrogen bond bridge)
    for br_idx, br in enumerate(bridges or ()):
        if not isinstance(br, dict):
            continue
        id_a = resolve_anchor(str(br.get("from") or ""))
        id_b = resolve_anchor(str(br.get("to") or ""))
        na, nb = nodes[id_a], nodes[id_b]
        ax, ay = float(na["x"]), float(na["y"])
        bx, by = float(nb["x"]), float(nb["y"])
        mx, my = 0.5 * (ax + bx), 0.5 * (ay + by)
        dx_ab, dy_ab = bx - ax, by - ay
        dist_ab = max(1e-3, math.hypot(dx_ab, dy_ab))
        # Perpendicular unit vector
        px_u, py_u = -dy_ab / dist_ab, dx_ab / dist_ab
        side = str(br.get("side") or "auto").strip().lower()
        if side == "left":
            if px_u > 0:
                px_u, py_u = -px_u, -py_u
        elif side == "right":
            if px_u < 0:
                px_u, py_u = -px_u, -py_u
        elif side == "up":
            if py_u > 0:
                px_u, py_u = -px_u, -py_u
        elif side == "down":
            if py_u < 0:
                px_u, py_u = -px_u, -py_u
        else:
            # Push outward away from metal center (0, 0)
            if mx * px_u + my * py_u < 0:
                px_u, py_u = -px_u, -py_u

        off_bl = float(br.get("offset_bl", 0.45))
        hx = mx + px_u * off_bl * bl
        hy = my + py_u * off_bl * bl
        br_atom = str(br.get("atom") or br.get("label") or "H").strip()
        br_col = normalize_hex_color(br.get("color") or skel_col)
        br_bold = bool(br.get("bold", False))
        br_nid = add_node(
            hx,
            hy,
            label=br_atom,
            element=_atomic_num_from_text(br_atom) or 1,
            color=br_col,
            bold=br_bold,
        )
        br_id = str(br.get("id") or f"bridge{br_idx + 1}")
        anchors[br_id] = br_nid

        bcol_br = normalize_hex_color(br.get("bond_color") or skel_col)
        ba_kind = str(br.get("bond_from") or br.get("from_bond") or br.get("from_style") or "hash").strip().lower()
        bb_kind = str(br.get("bond_to") or br.get("to_bond") or br.get("to_style") or "single").strip().lower()
        bonds.append(_bond_spec_to_cdxml(ba_kind, br_nid, id_a, color=bcol_br, bid=alloc_id()))
        bonds.append(_bond_spec_to_cdxml(bb_kind, br_nid, id_b, color=bcol_br, bid=alloc_id()))

    # 5. Assemble into a native Mol and place cleanly on Canvas
    mol = Mol(
        nodes=nodes,
        bonds=bonds,
        decorations=extra_decs,
        bond_length=bl,
        label_size=lsize,
        style_pack=str(getattr(wb, "style_pack", "thesis_minimal") or "thesis_minimal"),
    )

    mol_name = str(name or f"complex_{len(wb._items) + 1}")
    place_kw: Dict[str, Any] = {"name": mol_name, "semantic_role": "coordination_complex"}
    if at_bl is not None:
        place_kw["x"] = float(at_bl[0]) * bl
        place_kw["y"] = float(at_bl[1]) * bl
    elif right_of:
        place_kw["right_of"] = wb.get(right_of)
        place_kw["gap"] = float(gap_bl) * bl
    elif left_of:
        place_kw["left_of"] = wb.get(left_of)
        place_kw["gap"] = float(gap_bl) * bl
    elif below:
        place_kw["below"] = wb.get(below)
        place_kw["gap"] = float(gap_bl) * bl
    elif above:
        place_kw["above"] = wb.get(above)
        place_kw["gap"] = float(gap_bl) * bl
    else:
        place_kw["x"] = 0.0
        place_kw["y"] = 0.0

    mol_handle = wb.place(mol, **place_kw)
    if align_y:
        b_ay = wb.get(str(align_y)).bbox
        b_cur = mol_handle.bbox
        mol_handle._item.translate(0.0, 0.5 * (b_ay[1] + b_ay[3]) - 0.5 * (b_cur[1] + b_cur[3]))
    created_items: List[str] = [mol_handle.name]
    outer_handle: ItemHandle = mol_handle

    # 6. Optional single outer charge bracket `[ ... ]+`
    bracket_name: Optional[str] = None
    if bracket:
        br_cfg = bracket if isinstance(bracket, dict) else {}
        raw_corner = br_cfg.get("corner_charge")
        br_charge = str(br_cfg.get("charge") or "").strip()
        if raw_corner is True:
            inner_corner = br_charge or "+"
            br_charge = ""
        else:
            inner_corner = str(raw_corner or "").strip()
        br_color = normalize_hex_color(br_cfg.get("color") or "#111827")
        default_br_lw = max(1.2, float(getattr(wb, "line_width", 1.55) or 1.55))
        br_lw = float(br_cfg.get("line_width", default_br_lw))
        base_pad = float(br_cfg.get("pad_bl")) if br_cfg.get("pad_bl") is not None else None
        pad_x = float(br_cfg.get("pad_x_bl", base_pad if base_pad is not None else 0.50)) * bl
        pad_y = float(br_cfg.get("pad_y_bl", base_pad if base_pad is not None else 0.36)) * bl
        lip = float(br_cfg.get("lip_bl", 0.34)) * bl
        br_h = wb.bracket(
            mol_handle,
            charge=br_charge,
            pad_x=pad_x,
            pad_y=pad_y,
            lip=lip,
            color=br_color,
            line_width=br_lw,
            name=f"{mol_name}_bracket",
        )
        bracket_name = br_h.name
        created_items.append(br_h.name)
        outer_handle = br_h
        # Optional inner upper-right ChemDraw single-corner charge bracket `┐+`
        if inner_corner:
            from .top_journal_primitives import make_vector_text, register_canvas_item
            from .workbench.canvas import _VectorDrawingItem

            br_it = br_h._item
            arm = float(br_cfg.get("corner_size_bl", 0.92)) * bl
            cx_r = float(br_it.x1) - 0.55 * bl
            cy_t = float(br_it.y0) + 0.50 * bl
            v_corner = _VectorDrawingItem(
                polygons=[
                    {
                        "points": [(cx_r - arm, cy_t), (cx_r, cy_t), (cx_r, cy_t + arm)],
                        "fill": None,
                        "stroke": br_color,
                        "line_width": br_lw,
                        "closed": False,
                        "layer": "foreground",
                    }
                ],
                texts=[
                    make_vector_text(
                        inner_corner,
                        cx_r + 4.5,
                        cy_t + 3.5,
                        size=max(10.0, lsize * 0.85),
                        color=br_color,
                        bold=True,
                        just="Left",
                    )
                ],
                meta={"corner_charge": inner_corner},
                name=f"{mol_name}_corner_charge",
                semantic_role="charge_corner",
            )
            register_canvas_item(wb, v_corner, to_back=False)
            created_items.append(v_corner.name)

    # 7. Optional centered caption below the complex / bracket
    caption_name: Optional[str] = None
    if caption and str(caption).strip():
        cap_col = normalize_hex_color(caption_color or skel_col)
        cap_sz = float(caption_size if caption_size is not None else max(11.0, lsize * 0.90))
        cap_txt = caption.strip()
        bb_out = outer_handle.bbox
        cx_out = 0.5 * (bb_out[0] + bb_out[2])
        # If bracket has charge sticking out right, center caption under the bracket body itself
        if bracket_name:
            br_it = wb.get(bracket_name)._item
            cx_out = 0.5 * (float(br_it.x0) + float(br_it.x1))
            y_bot = float(br_it.y1)
        else:
            y_bot = bb_out[3]
        cap_h = wb.text(
            cap_txt,
            at=(cx_out, y_bot + 0.65 * bl),
            size=cap_sz,
            color=cap_col,
            bold=bool(caption_bold),
            just="Center",
            name=f"{mol_name}_caption",
            semantic_role="caption",
        )
        caption_name = cap_h.name
        created_items.append(cap_h.name)

    bb_final = outer_handle.bbox
    return {
        "ok": True,
        "name": mol_handle.name,
        "bracket_name": bracket_name,
        "caption_name": caption_name,
        "items": created_items,
        "anchors": sorted(anchors.keys()),
        "node_count": len(mol._nodes),
        "bond_count": len(mol._bonds),
        "bbox_bl": [
            round(bb_final[0] / bl, 2),
            round(bb_final[1] / bl, 2),
            round(bb_final[2] / bl, 2),
            round(bb_final[3] / bl, 2),
        ],
    }
