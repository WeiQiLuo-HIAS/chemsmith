"""Live editable molecule stamp (Mol) for ChemSmith Agent-ChemDraw Workbench."""

from __future__ import annotations

import copy
import difflib
import math
import re
import xml.etree.ElementTree as ET
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

from rdkit import Chem

from ..core.ir import INTENT_KEYS, DisplayIntent, ir_apply_protect_oh, ir_from_generic_haworth, ir_from_smiles
from ..core.label_truth import estimate_char_width, flip_left_chem_label
from ..core.rich_text import _ALREADY_REVERSED_CHEM_LABELS, _LEFT_CHEM_LABEL_FLIPS
from ..core.sugar_truth import SUGAR_TRUTH_TABLE, compile_sugar_spec, parse_sugar_name
from ..io.cdxml_writer import scene_to_cdxml_text
from ..layout import assemble_scene
from ..layout.models import summarize_molecule_scaffolds
from .kernel import collect_attached_subtree, ray_exit_bbox, solve_subtree_discrete_swing
from .rich import (
    ColorTable,
    RichSpan,
    measure_rich_bbox,
    measure_rich_spans,
    normalize_hex_color,
    parse_workbench_text,
    resolve_highlight_hex,
    spans_to_s_elements,
)

_PT = Chem.GetPeriodicTable()
_DEFAULT_BL = 25.20

# Built-in named chemical templates so chemists/agents never hand-type boilerplate tetra-OBn SMILES
_NAMED_TEMPLATES: Dict[str, Dict[str, Any]] = {
    "pyranose_4c1": {
        "smiles": "O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "conformer": "4C1",
        "clear_c1": True,
        "strip_if_unprotected": True,
    },
    "4c1": {"alias": "pyranose_4c1"},
    "chair": {"alias": "pyranose_4c1"},
    "pyranose": {"alias": "pyranose_4c1"},
    "pyranose_1c4": {
        "smiles": "O[C@@H]1O[C@@H](C)[C@H](OCc2ccccc2)[C@@H](OCc2ccccc2)[C@@H]1OCc2ccccc2",
        "conformer": "1C4",
        "clear_c1": True,
        "strip_if_unprotected": True,
    },
    "1c4": {"alias": "pyranose_1c4"},
    "exo_glycal": {
        "smiles": "C=C1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "conformer": "4C1",
        "clear_c1": False,
        "strip_if_unprotected": True,
    },
    "exoglycal": {"alias": "exo_glycal"},
    "endo_glycal": {
        "smiles": "C1=CO[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "conformer": "4H5",
        "clear_c1": False,
        "strip_if_unprotected": True,
    },
    "glycal": {"alias": "endo_glycal"},
    "1,2_glycal": {"alias": "endo_glycal"},
    "oxo_4h3": {
        "smiles": "CC1=[O+][C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "oxocarbenium_conformer": "4H3",
        "clear_c1": True,
        "strip_if_unprotected": True,
    },
    "4h3": {"alias": "oxo_4h3"},
    "oxo": {"alias": "oxo_4h3"},
    "oxocarbenium": {"alias": "oxo_4h3"},
    "oxo_chair_4c1": {
        "smiles": "CC1=[O+][C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "oxocarbenium_conformer": "chair_4C1",
        "clear_c1": True,
        "strip_if_unprotected": True,
    },
    "oxo_4c1": {"alias": "oxo_chair_4c1"},
    "chair_oxo": {"alias": "oxo_chair_4c1"},
    # First-class generic (OPG)n carbohydrate skeletons & reactive intermediates (one-line stamp!)
    "generic_pyranose_4c1": {
        "smiles": "O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "conformer": "4C1",
        "clear_c1": True,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
    },
    "generic_chair": {"alias": "generic_pyranose_4c1"},
    "generic_4c1": {"alias": "generic_pyranose_4c1"},
    "generic_donor": {"alias": "generic_pyranose_4c1"},
    "generic_pyranose": {"alias": "generic_pyranose_4c1"},
    "generic_pyranose_1c4": {
        "smiles": "O[C@@H]1O[C@@H](C)[C@H](OCc2ccccc2)[C@@H](OCc2ccccc2)[C@@H]1OCc2ccccc2",
        "conformer": "1C4",
        "clear_c1": True,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
    },
    "generic_1c4": {"alias": "generic_pyranose_1c4"},
    "generic_exo_glycal": {
        "smiles": "C=C1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "conformer": "4C1",
        "clear_c1": False,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
    },
    "generic_exoglycal": {"alias": "generic_exo_glycal"},
    "generic_1_methylene": {"alias": "generic_exo_glycal"},
    "generic_endo_glycal": {
        "smiles": "C1=CO[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "conformer": "4H5",
        "clear_c1": False,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
    },
    "generic_glycal": {"alias": "generic_endo_glycal"},
    "generic_1,2_glycal": {"alias": "generic_endo_glycal"},
    "generic_4h3_oxo": {
        "smiles": "CC1=[O+][C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "oxocarbenium_conformer": "4H3",
        "clear_c1": True,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
    },
    "generic_pyranose_4h3_oxo": {"alias": "generic_4h3_oxo"},
    "generic_oxo": {"alias": "generic_4h3_oxo"},
    "generic_oxocarbenium": {"alias": "generic_4h3_oxo"},
    "generic_oxo_4h3": {"alias": "generic_4h3_oxo"},
    "generic_3h4_oxo": {
        "smiles": "CC1=[O+][C@@H](C)[C@H](OCc2ccccc2)[C@@H](OCc2ccccc2)[C@@H]1OCc2ccccc2",
        "oxocarbenium_conformer": "3H4",
        "clear_c1": True,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
    },
    "generic_pyranose_3h4_oxo": {"alias": "generic_3h4_oxo"},
    "generic_oxo_3h4": {"alias": "generic_3h4_oxo"},
    "generic_4h3_sideon_oxo": {
        "smiles": "CC1=[O+][C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "oxocarbenium_conformer": "4H3_sideon",
        "clear_c1": True,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
    },
    "generic_woerpel_4h3": {"alias": "generic_4h3_sideon_oxo"},
    "oxo_4h3_sideon": {
        "smiles": "CC1=[O+][C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "oxocarbenium_conformer": "4H3_sideon",
        "clear_c1": True,
        "strip_if_unprotected": True,
    },
    "generic_oxo_chair_4c1": {
        "smiles": "CC1=[O+][C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "oxocarbenium_conformer": "chair_4C1",
        "clear_c1": True,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
    },
    "generic_chair_oxo": {"alias": "generic_oxo_chair_4c1"},
    "generic_furanose_oxo": {
        "smiles": "CC1=[O+][C@H](CO)[C@@H](O)[C@H]1O",
        "oxocarbenium_conformer": "3E",
        "clear_c1": True,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
    },
    "generic_furanose_3e_oxo": {"alias": "generic_furanose_oxo"},
    "generic_3e_oxo": {"alias": "generic_furanose_oxo"},
    "furanose_oxo_3e": {
        "smiles": "CC1=[O+][C@H](CO)[C@@H](O)[C@H]1O",
        "oxocarbenium_conformer": "3E",
        "clear_c1": True,
        "strip_if_unprotected": True,
    },
    # Verified high-order fused protected carbohydrate donor/acceptor presets (eliminating manual SMILES CIP flips)
    "glc_46_benzylidene_ome": {
        "smiles": "CO[C@H]1O[C@@H]2CO[C@@H](c3ccccc3)O[C@H]2[C@H](O)[C@H]1O",
        "conformer": "4C1",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "46_benzylidene_glc_ome": {"alias": "glc_46_benzylidene_ome"},
    "glc_46_benzylidene_2cf3_ome": {
        "smiles": "CO[C@H]1O[C@@H]2CO[C@@H](c3ccccc3)O[C@H]2[C@H](O)[C@H]1C(F)(F)F",
        "conformer": "4C1",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "46_benzylidene_2cf3_glc_ome": {"alias": "glc_46_benzylidene_2cf3_ome"},
    "glc_46_benzylidene_stol": {
        "smiles": "Cc1ccc(S[C@@H]2O[C@@H]3CO[C@@H](c4ccccc4)O[C@H]3[C@H](O)[C@H]2O)cc1",
        "conformer": "4C1",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "man_46_benzylidene_stol": {
        "smiles": "Cc1ccc(S[C@H]2O[C@@H]3CO[C@@H](c4ccccc4)O[C@H]3[C@H](O)[C@@H]2O)cc1",
        "conformer": "4C1",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "gal_34_acetonide_ome": {
        "smiles": "CO[C@H]1O[C@H](CO)[C@H]2OC(C)(C)O[C@@H]2[C@H]1O",
        "conformer": "4C1",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "rha_23_acetonide_stol": {
        "smiles": "Cc1ccc(S[C@@H]2O[C@@H](C)[C@H](O)[C@H]3OC(C)(C)O[C@@H]23)cc1",
        "conformer": "1C4",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "23_acetonide_rha_stol": {"alias": "rha_23_acetonide_stol"},
    "generic_c1_radical": {
        "smiles": "O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "conformer": "4C1",
        "clear_c1": True,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
        "post_decorate": ("C1", "radical"),
    },
    "generic_anomeric_radical": {"alias": "generic_c1_radical"},
    "generic_pyranose_radical": {"alias": "generic_c1_radical"},
    "generic_c1_carbene": {
        "smiles": "O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "conformer": "4C1",
        "clear_c1": True,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
        "post_decorate": ("C1", "carbene"),
    },
    "generic_anomeric_carbene": {"alias": "generic_c1_carbene"},
    "generic_pyranose_carbene": {"alias": "generic_c1_carbene"},
    "generic_singlet_carbene": {
        "smiles": "O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "conformer": "4C1",
        "clear_c1": True,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
        "post_decorate": ("C1", "singlet_carbene"),
    },
    "singlet_carbene": {"alias": "generic_singlet_carbene"},
    "glycosylidene": {"alias": "generic_singlet_carbene"},
    "generic_radical_orbital": {
        "smiles": "O[C@H]1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "conformer": "4C1",
        "clear_c1": True,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
        "post_decorate": ("C1", "radical_orbital"),
    },
    "anomeric_radical_orbital": {"alias": "generic_radical_orbital"},
    "generic_lactone": {
        "smiles": "O=C1O[C@H](COCc2ccccc2)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1OCc2ccccc2",
        "conformer": "4C1",
        "clear_c1": False,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
    },
    "generic_aldonolactone": {"alias": "generic_lactone"},
    "generic_sugar_lactone": {"alias": "generic_lactone"},
    "sugar_lactone": {"alias": "generic_lactone"},
    "lactone": {"alias": "generic_lactone"},
    "generic_spiroketal": {
        "smiles": "O[C@H]1[C@@H](O)[C@H](O)[C@@H](CO)O[C@@]12CCCO2",
        "conformer": "4C1",
        "clear_c1": False,
        "default_protect": "(OPG)n",
        "strip_if_unprotected": True,
    },
    "generic_45_spiroketal": {"alias": "generic_spiroketal"},
    "spiroketal_45": {"alias": "generic_spiroketal"},
    "generic_spiro": {"alias": "generic_spiroketal"},
    "generic_haworth_donor": {
        "generic_haworth": True,
        "variant": "donor",
        "default_pg": "(OPG)n",
        "default_c1": "OABz",
        "default_c1_dir": "wavy",
    },
    "generic_haworth": {"alias": "generic_haworth_donor"},
    "generic_haworth_oxo": {
        "generic_haworth": True,
        "variant": "oxocarbenium",
        "default_pg": "(OPG)n",
        "default_c1": "",
        "default_c1_dir": "plain",
        "circled_charge": True,
    },
    "generic_haworth_oxocarbenium": {"alias": "generic_haworth_oxo"},
    "1,2_orthoester": {
        "smiles": "CO[C@]1(C)O[C@H]2[C@@H](OCc3ccccc3)[C@H](OCc3ccccc3)[C@@H](COCc3ccccc3)O[C@H]2O1",
        "conformer": "4C1",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "4,6_isopropylidene": {
        "smiles": "CC1(C)OC[C@H]2O[C@H](O)[C@H](O)[C@@H](O)[C@H]2O1",
        "conformer": "4C1",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "4,6_benzylidene": {
        "smiles": "O[C@H]1O[C@H]2CO[C@@H](c3ccccc3)O[C@H]2[C@@H](O)[C@H]1O",
        "conformer": "4C1",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "diacetonide_gal_flat": {
        "smiles": "CC1(C)O[C@H]2O[C@H](CO)[C@@H]3OC(C)(C)O[C@@H]3[C@H]2O1",
        "conformer": "flat_hexagon",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "diacetonide_gal": {"alias": "diacetonide_gal_flat"},
    "diacetone_gal": {"alias": "diacetonide_gal_flat"},
    "gal_diacetonide_flat": {"alias": "diacetonide_gal_flat"},
    # Common general organic scaffolds, ligands, and reagents (zero boilerplate SMILES typing)
    "benzene": {"smiles": "c1ccccc1", "clear_c1": False, "strip_if_unprotected": False},
    "cyclohexane": {"smiles": "C1CCCCC1", "clear_c1": False, "strip_if_unprotected": False},
    "piperidine": {"smiles": "C1CCNCC1", "clear_c1": False, "strip_if_unprotected": False},
    "pyridine": {"smiles": "c1ccncc1", "clear_c1": False, "strip_if_unprotected": False},
    "indole": {"smiles": "c1ccc2[nH]ccc2c1", "clear_c1": False, "strip_if_unprotected": False},
    "naphthalene": {"smiles": "c1ccc2ccccc2c1", "clear_c1": False, "strip_if_unprotected": False},
    "norbornane": {"smiles": "C1CC2CCC1C2", "clear_c1": False, "strip_if_unprotected": False},
    "adamantane": {"smiles": "C1C2CC3CC1CC(C2)C3", "clear_c1": False, "strip_if_unprotected": False},
    "estrane": {
        "smiles": "C[C@]12CC[C@H]3[C@@H](CCc4ccccc43)[C@@H]1CC[C@@H]2O",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "steroid": {"alias": "estrane"},
    "pph3": {"smiles": "c1ccc(P(c2ccccc2)c2ccccc2)cc1", "clear_c1": False, "strip_if_unprotected": False},
    "dmap": {"smiles": "CN(C)c1ccncc1", "clear_c1": False, "strip_if_unprotected": False},
    "tempo": {"smiles": "CC1(C)CCCC(C)(C)N1[O]", "clear_c1": False, "strip_if_unprotected": False},
    "mnba": {
        "smiles": "Cc1cccc([N+](=O)[O-])c1C(=O)OC(=O)c1c(C)cccc1[N+](=O)[O-]",
        "clear_c1": False,
        "strip_if_unprotected": False,
    },
    "selectfluor": {
        "smiles": "F[N+]12CC[N+](CCl)(CC1)CC2",
        "clear_c1": False,
        "strip_if_unprotected": False,
        "post_rotate_deg": 90.0,
        "default_counterion": "2BF4-",
    },
    "selectfluor_3d": {
        "custom_builder": "selectfluor_3d",
        "default_counterion": "2BF4-",
    },
    "selectfluor_persp": {"alias": "selectfluor_3d"},
    "dabco_3d": {
        "custom_builder": "dabco_3d",
    },
}

_CARDINAL_ANGLES: Dict[str, float] = {
    "right": 0.0,
    "east": 0.0,
    "left": 180.0,
    "west": 180.0,
    "up": -90.0,
    "north": -90.0,
    "down": 90.0,
    "south": 90.0,
    "up_right": -30.0,
    "ne": -30.0,
    "down_right": 30.0,
    "se": 30.0,
    "up_left": -150.0,
    "nw": -150.0,
    "down_left": 150.0,
    "sw": 150.0,
}

_WEDGE_SWAP: Dict[str, str] = {
    "WedgeBegin": "WedgedHashBegin",
    "WedgedHashBegin": "WedgeBegin",
    "WedgeEnd": "WedgedHashEnd",
    "WedgedHashEnd": "WedgeEnd",
}

_CH2_CHAIN_RE = re.compile(r"^-?CH2-?(.+)$")
_O_PARA_PH_RE = re.compile(r"^-?O-(?:p-)?(?:Ph|C6H4)(?:-(.+))?$")
_O_SIMPLE_RE = re.compile(r"^-O-(.+)$")


def _unflip_right_chem_label(label: str) -> str:
    """Restore a left-flipped chemical label (e.g. BnO -> OBn, Ac2N -> NAc2, PpgO -> OPpg, HO -> OH) to right-facing order."""
    s = str(label or "").strip()
    if not s or len(s) < 2:
        return label
    for fwd, rev in _LEFT_CHEM_LABEL_FLIPS.items():
        if rev == s:
            return fwd
    if s == "HO":
        return "OH"
    if s == "HS":
        return "SH"
    if s == "H2N":
        return "NH2"
    if s.endswith("O2SO") and len(s) >= 5:
        return "OSO2" + s[:-4]
    if s.endswith("O2S") and len(s) >= 4:
        return "SO2" + s[:-3]
    if s.endswith("O2C") and len(s) >= 4:
        return "CO2" + s[:-3]
    if s.endswith("2N") and len(s) >= 4:
        return "N" + s[:-2] + "2"
    if s.endswith("HN") and len(s) >= 3:
        return "NH" + s[:-2]
    if s.endswith("O") and not s.startswith("O"):
        return "O" + s[:-1]
    if s.endswith("S") and not s.startswith("S"):
        return "S" + s[:-1]
    return s


def _normalize_tpl_key(name: str) -> str:
    return name.strip().lower().replace("-", "_").replace(" ", "_")


def _resolve_template(name: str) -> Optional[Dict[str, Any]]:
    k = _normalize_tpl_key(name)
    entry = _NAMED_TEMPLATES.get(k)
    while entry is not None and "alias" in entry:
        entry = _NAMED_TEMPLATES.get(entry["alias"])
    return entry


def _is_markush_protect_pattern(p_str: str) -> bool:
    s = str(p_str or "").strip()
    if not s:
        return False
    su = s.upper()
    return (
        ("(" in s and ")" in s)
        or su in ("OPG", "PGO", "OR", "RO", "PG", "PO", "OPGN", "PGON", "ORN", "RON", "OBNN", "OACN", "OBZN")
        or s.endswith(")n")
        or s.endswith("]n")
    )


def _try_parse_truth_sugar(name: str) -> Optional[Tuple[str, Any]]:
    """Return (anomer, SugarTruthEntry) when name is a known sugar_truth name (e.g. 'alpha-D-Neu5Ac', 'beta-D-Glcp')."""
    s = str(name or "").strip()
    if not s:
        return None
    # Fast-reject obvious SMILES syntax characters so SMILES strings never hit sugar parser
    if any(ch in s for ch in ("=", "#", "(", ")", "[", "]", "@", "/", "\\", ".")):
        return None
    try:
        return parse_sugar_name(s)
    except ValueError:
        return None


def _rgb01_elem_to_hex(el: ET.Element) -> str:
    r = max(0, min(255, int(round(float(el.attrib.get("r", "0")) * 255.0))))
    g = max(0, min(255, int(round(float(el.attrib.get("g", "0")) * 255.0))))
    b = max(0, min(255, int(round(float(el.attrib.get("b", "0")) * 255.0))))
    return f"#{r:02X}{g:02X}{b:02X}"


def _parse_xy(s: Optional[str]) -> Tuple[float, float]:
    if not s:
        return (0.0, 0.0)
    parts = s.strip().split()
    return (float(parts[0]), float(parts[1]))


_PEPTIDE_AA3_MAP: Dict[str, str] = {
    "gly": "G", "ala": "A", "val": "V", "leu": "L", "ile": "I",
    "pro": "P", "phe": "F", "tyr": "Y", "trp": "W", "ser": "S",
    "thr": "T", "cys": "C", "met": "M", "asn": "N", "gln": "Q",
    "asp": "D", "glu": "E", "lys": "K", "arg": "R", "his": "H",
}


def _try_peptide_sequence_to_smiles(spec: str) -> Optional[str]:
    """Convert standard hyphenated 3-letter peptide sequences (e.g. 'Ala-Gly-Phe-Ser') to stereo SMILES."""
    raw = str(spec or "").strip()
    if "-" not in raw:
        return None
    tokens = [t.strip() for t in raw.split("-") if t.strip()]
    if len(tokens) < 2:
        return None
    if not all(t.lower() in _PEPTIDE_AA3_MAP for t in tokens):
        return None
    seq1 = "".join(_PEPTIDE_AA3_MAP[t.lower()] for t in tokens)
    rd_pep = Chem.MolFromSequence(seq1)
    if rd_pep is None:
        return None
    return Chem.MolToSmiles(rd_pep, isomericSmiles=True)


def _shift_xml_subtree(el: ET.Element, dx: float, dy: float) -> None:
    for node in el.iter():
        if "p" in node.attrib:
            pts = node.attrib["p"].split()
            if len(pts) >= 2:
                node.attrib["p"] = f"{float(pts[0]) + dx:.2f} {float(pts[1]) + dy:.2f}"
        if "BoundingBox" in node.attrib:
            pts = [float(v) for v in node.attrib["BoundingBox"].split()]
            if len(pts) == 4:
                node.attrib["BoundingBox"] = (
                    f"{pts[0] + dx:.2f} {pts[1] + dy:.2f} {pts[2] + dx:.2f} {pts[3] + dy:.2f}"
                )


def _transform_xml_subtree(
    el: ET.Element,
    fn: Callable[[float, float], Tuple[float, float]],
) -> None:
    for node in el.iter():
        if "p" in node.attrib:
            pts = node.attrib["p"].split()
            if len(pts) >= 2:
                nx, ny = fn(float(pts[0]), float(pts[1]))
                node.attrib["p"] = f"{nx:.2f} {ny:.2f}"


def _element_symbol(z: int) -> str:
    if 1 <= z <= 118:
        try:
            return _PT.GetElementSymbol(int(z))
        except Exception:
            return ""
    return ""


def _label_anchor_offset(just: str, font_size: float) -> Tuple[float, float]:
    j = (just or "Left").strip().lower()
    if j == "right":
        return (0.36 * font_size, 0.39 * font_size)
    if j == "center":
        return (0.0, 0.35 * font_size)
    return (-0.36 * font_size, 0.39 * font_size)


def _plain_text_of_spans(spans: Optional[Sequence[RichSpan]]) -> str:
    if not spans:
        return ""
    return "".join(sp.text for sp in spans).strip()


def _ring_double_pos(
    p_b: Tuple[float, float],
    p_e: Tuple[float, float],
    ring_centroid: Tuple[float, float],
) -> str:
    mx = 0.5 * (p_b[0] + p_e[0])
    my = 0.5 * (p_b[1] + p_e[1])
    cross = (p_e[0] - p_b[0]) * (ring_centroid[1] - my) - (p_e[1] - p_b[1]) * (ring_centroid[0] - mx)
    return "Left" if cross >= 0.0 else "Right"


class Mol:
    """Live editable ChemDraw molecule stamp with site-aware chemistry operations."""

    def __init__(
        self,
        *,
        nodes: Dict[str, Dict[str, Any]],
        bonds: List[Dict[str, Any]],
        decorations: Optional[List[Dict[str, Any]]] = None,
        bond_length: float = _DEFAULT_BL,
        label_size: float = 14.0,
        style_pack: str = "thesis_minimal",
        role_ids: Optional[Dict[str, str]] = None,
        stamp_recipe: Optional[Dict[str, Any]] = None,
        edit_log: Optional[List[Tuple[str, Tuple[Any, ...], Dict[str, Any]]]] = None,
        transform_history: Optional[List[Dict[str, Any]]] = None,
        scaffold_summary: Optional[List[Dict[str, Any]]] = None,
    ) -> None:
        self._nodes: Dict[str, Dict[str, Any]] = nodes
        self._bonds: List[Dict[str, Any]] = bonds
        self._decorations: List[Dict[str, Any]] = list(decorations or [])
        self.bond_length: float = float(bond_length)
        self.label_size: float = float(label_size)
        self.style_pack: str = str(style_pack)
        self._next_id_num: int = self._compute_next_id_start()
        self._role_ids: Dict[str, str] = dict(role_ids or {})
        self._stamp_recipe: Optional[Dict[str, Any]] = copy.deepcopy(stamp_recipe) if stamp_recipe else None
        self._edit_log: List[Tuple[str, Tuple[Any, ...], Dict[str, Any]]] = list(edit_log or [])
        self._transform_history: List[Dict[str, Any]] = [copy.deepcopy(t) for t in (transform_history or [])]
        self._scaffold_summary: List[Dict[str, Any]] = [copy.deepcopy(s) for s in (scaffold_summary or [])]
        self._replaying: bool = False
        if not self._role_ids:
            rinfo = self._detect_sugar_ring()
            if rinfo is not None:
                self._role_ids = dict(rinfo["roles"])

    def _compute_next_id_start(self) -> int:
        mx = 100
        for nid in self._nodes:
            if nid.isdigit():
                mx = max(mx, int(nid))
        for bd in self._bonds:
            bid = str(bd.get("id", ""))
            if bid.isdigit():
                mx = max(mx, int(bid))
        return mx + 10

    def _alloc_id(self) -> str:
        val = self._next_id_num
        self._next_id_num += 1
        return str(val)

    # ------------------------------------------------------------------
    # Construction & Cloning
    # ------------------------------------------------------------------

    @classmethod
    def from_cdxml_fragment(
        cls,
        frag_el: ET.Element,
        *,
        colortable: Optional[Dict[int, str]] = None,
        bond_length: float = _DEFAULT_BL,
        label_size: float = 14.0,
        style_pack: str = "thesis_minimal",
        role_ids: Optional[Dict[str, str]] = None,
    ) -> "Mol":
        ct = dict(colortable or {2: "#FFFFFF", 3: "#000000"})
        nodes: Dict[str, Dict[str, Any]] = {}
        bonds: List[Dict[str, Any]] = []

        for ch in frag_el:
            if ch.tag == "n":
                nid = str(ch.attrib["id"])
                nx, ny = _parse_xy(ch.attrib.get("p"))
                cidx = int(ch.attrib.get("color", "3"))
                col_hex = ct.get(cidx, "#000000")
                nt = ch.attrib.get("NodeType", "Element")
                el = int(ch.attrib.get("Element", "6" if nt == "Element" else "0"))
                chg = int(ch.attrib.get("Charge", "0"))
                iso = int(ch.attrib.get("Isotope", "0"))
                num_h = int(ch.attrib["NumHydrogens"]) if "NumHydrogens" in ch.attrib else None
                rad_raw = str(ch.attrib.get("Radical", "")).strip().lower()
                rad = 1 if rad_raw == "doublet" else (2 if rad_raw in ("triplet", "singlet") else 0)
                just = ch.attrib.get("LabelJustification") or ch.attrib.get("LabelAlignment") or ""

                t_el = ch.find("t")
                spans: Optional[List[RichSpan]] = None
                lbl_sz = float(label_size)
                lbl_off: Optional[Tuple[float, float]] = None
                if t_el is not None:
                    just = (
                        t_el.attrib.get("Justification")
                        or t_el.attrib.get("LabelJustification")
                        or t_el.attrib.get("LabelAlignment")
                        or just
                    )
                    if "p" in t_el.attrib:
                        tx, ty = _parse_xy(t_el.attrib["p"])
                        lbl_off = (tx - nx, ty - ny)
                    parsed_spans: List[RichSpan] = []
                    for s_el in t_el.findall("s"):
                        stxt = s_el.text or ""
                        if not stxt:
                            continue
                        fc = int(s_el.attrib.get("face", "0"))
                        scidx = int(s_el.attrib.get("color", str(cidx)))
                        scol = ct.get(scidx, col_hex)
                        ssz = float(s_el.attrib.get("size", str(label_size)))
                        lbl_sz = ssz
                        fid = int(s_el.attrib.get("font", "3"))
                        is_sym = fid == 7
                        is_formula = (fc & 96) == 96
                        scr = "normal" if is_formula else ("super" if (fc & 64) else ("sub" if (fc & 32) else "normal"))
                        parsed_spans.append(
                            RichSpan(
                                text=stxt,
                                color=scol,
                                bold=bool(fc & 1),
                                italic=bool(fc & 2),
                                script=scr,
                                is_symbol=is_sym,
                                size=ssz,
                            )
                        )
                    if parsed_spans:
                        spans = parsed_spans

                inner_frag = ch.find("fragment")
                nodes[nid] = {
                    "id": nid,
                    "x": nx,
                    "y": ny,
                    "element": el,
                    "charge": chg,
                    "radical": rad,
                    "isotope": iso,
                    "num_h": num_h,
                    "node_type": nt,
                    "color": col_hex,
                    "label_just": just,
                    "label_display": ch.attrib.get("LabelDisplay", ""),
                    "label_spans": spans,
                    "label_size": lbl_sz,
                    "label_offset": lbl_off,
                    "inner_fragment": copy.deepcopy(inner_frag) if inner_frag is not None else None,
                    "is_markush": False,
                }
            elif ch.tag == "b":
                cidx = int(ch.attrib.get("color", "3"))
                bonds.append(
                    {
                        "id": str(ch.attrib.get("id", "")),
                        "b": str(ch.attrib["B"]),
                        "e": str(ch.attrib["E"]),
                        "order": str(ch.attrib.get("Order", "1")),
                        "display": str(ch.attrib.get("Display", "")),
                        "double_position": str(ch.attrib.get("DoublePosition", "")),
                        "color": ct.get(cidx, "#000000"),
                        "z": int(ch.attrib.get("Z", "1")) if str(ch.attrib.get("Z", "1")).isdigit() else 1,
                        "crossing_bonds": [tok for tok in (ch.attrib.get("CrossingBonds") or "").split() if tok],
                        "is_markush": False,
                    }
                )

        return cls(
            nodes=nodes,
            bonds=bonds,
            bond_length=bond_length,
            label_size=label_size,
            style_pack=style_pack,
            role_ids=role_ids,
        )

    @classmethod
    def stamp(
        cls,
        smiles_or_template: Optional[str] = None,
        *,
        smiles: Optional[str] = None,
        template: Optional[str] = None,
        sugar_spec: Optional[Dict[str, Any]] = None,
        subs: Optional[Dict[str, str]] = None,
        acetals: Optional[Sequence[Any]] = None,
        anomeric_quat: Optional[Dict[str, str]] = None,
        conformer: str = "auto",
        oxocarbenium_conformer: str = "auto",
        dummy_labels: Optional[Union[Dict[int, str], Sequence[str]]] = None,
        scaffolds: bool = True,
        protect: Optional[str] = None,
        pg: Optional[str] = None,
        c1: Optional[str] = None,
        c1_dir: str = "auto",
        counterion: Optional[str] = None,
        keep: Sequence[str] = ("C1",),
        transform: Optional[str] = None,
        style_pack: str = "thesis_minimal",
        explicit_heteroatom_me: bool = False,
        anhydride_shorthand: Optional[Union[str, bool]] = None,
        skeleton_color: Optional[str] = None,
        view_3d: Any = None,
        azimuth_deg: Optional[float] = None,
        elevation_deg: Optional[float] = None,
        roll_deg: Optional[float] = None,
        perspective: Optional[float] = None,
        **kwargs: Any,
    ) -> "Mol":
        """Stamp any molecule from a SMILES string, named template, or sugar_truth name/spec into a live editable Mol."""
        if protect is None and pg is not None:
            protect = pg
        # Check pluggable 3D rigid scaffold pack (BCP, propellane, BCB, BCH, cubane, photocatalysts, paddlewheel, porphyrin, metallocene, POM)
        rigid_key = str(template if template is not None else (smiles_or_template if (smiles_or_template is not None and smiles is None) else "")).strip()
        if rigid_key and sugar_spec is None:
            from .packs_3d import build_rigid_3d_template

            bl_3d = float(kwargs.get("bond_length", _DEFAULT_BL))
            m_3d = build_rigid_3d_template(rigid_key, bond_length=bl_3d)
            if m_3d is not None:
                if isinstance(subs, dict):
                    for s_k, s_v in subs.items():
                        if s_k in m_3d._role_ids:
                            nid_s = m_3d._role_ids[s_k]
                            if m_3d._nodes[nid_s].get("label_spans"):
                                m_3d.set_label(s_k, str(s_v))
                            else:
                                m_3d.attach(s_k, str(s_v), dir="auto")
                if skeleton_color is not None and str(skeleton_color).strip():
                    m_3d.tint_skeleton(str(skeleton_color))
                return m_3d

        tpl_spec: Optional[Dict[str, Any]] = None
        eff_sugar_spec: Optional[Dict[str, Any]] = copy.deepcopy(sugar_spec) if isinstance(sugar_spec, dict) else None
        raw_smi: Optional[str] = smiles
        sugar_pg_applied = False
        is_generic_haworth_tpl = False

        if eff_sugar_spec is not None:
            if subs and "residues" not in eff_sugar_spec:
                merged_subs = dict(eff_sugar_spec.get("subs") or {})
                merged_subs.update(subs)
                eff_sugar_spec["subs"] = merged_subs
            if acetals and "residues" not in eff_sugar_spec:
                eff_sugar_spec["acetals"] = list(acetals)
            if anomeric_quat and "residues" not in eff_sugar_spec:
                eff_sugar_spec["anomeric_quat"] = dict(anomeric_quat)
            if protect and not _is_markush_protect_pattern(str(protect)) and not eff_sugar_spec.get("pg"):
                eff_sugar_spec["pg"] = str(protect).strip()
                sugar_pg_applied = True
            if conformer != "auto" and "residues" not in eff_sugar_spec and not eff_sugar_spec.get("conformer"):
                eff_sugar_spec["conformer"] = conformer
        elif template is not None:
            tpl_spec = _resolve_template(str(template))
            if tpl_spec is None:
                parsed_s = _try_parse_truth_sugar(str(template))
                if parsed_s is not None:
                    eff_sugar_spec = {"sugar": str(template).strip()}
                    if subs:
                        eff_sugar_spec["subs"] = dict(subs)
                    if acetals:
                        eff_sugar_spec["acetals"] = list(acetals)
                    if anomeric_quat:
                        eff_sugar_spec["anomeric_quat"] = dict(anomeric_quat)
                    if protect and not _is_markush_protect_pattern(str(protect)):
                        eff_sugar_spec["pg"] = str(protect).strip()
                        sugar_pg_applied = True
                    if conformer != "auto":
                        eff_sugar_spec["conformer"] = conformer
                else:
                    cand_names = sorted(set(_NAMED_TEMPLATES.keys()) | {f"alpha-{k}" for k in SUGAR_TRUTH_TABLE} | {f"beta-{k}" for k in SUGAR_TRUTH_TABLE})
                    close = difflib.get_close_matches(str(template).strip(), cand_names, n=4, cutoff=0.45)
                    hint = f" Did you mean {close}?" if close else ""
                    raise ValueError(
                        f"Unknown Workbench template {template!r}.{hint} "
                        f"Call chem_catalog(section='templates') to list built-in organic and sugar_truth templates."
                    )
        elif smiles_or_template is not None and raw_smi is None:
            cand = _resolve_template(str(smiles_or_template))
            if cand is not None:
                tpl_spec = cand
            else:
                parsed_s = _try_parse_truth_sugar(str(smiles_or_template))
                if parsed_s is not None:
                    eff_sugar_spec = {"sugar": str(smiles_or_template).strip()}
                    if subs:
                        eff_sugar_spec["subs"] = dict(subs)
                    if acetals:
                        eff_sugar_spec["acetals"] = list(acetals)
                    if anomeric_quat:
                        eff_sugar_spec["anomeric_quat"] = dict(anomeric_quat)
                    if protect and not _is_markush_protect_pattern(str(protect)):
                        eff_sugar_spec["pg"] = str(protect).strip()
                        sugar_pg_applied = True
                    if conformer != "auto":
                        eff_sugar_spec["conformer"] = conformer
                else:
                    pep_smi = _try_peptide_sequence_to_smiles(str(smiles_or_template))
                    if pep_smi is not None:
                        raw_smi = pep_smi
                    else:
                        cand_txt = str(smiles_or_template)
                        from rdkit import Chem as _Chem, RDLogger as _RDLogger

                        _RDLogger.DisableLog("rdApp.error")
                        try:
                            _is_smi = _Chem.MolFromSmiles(cand_txt) is not None
                        finally:
                            _RDLogger.EnableLog("rdApp.error")
                        if not _is_smi:
                            try:
                                from ..chem_name import name_to_structure

                                _nm_res = name_to_structure(cand_txt, allow_online=False)
                                raw_smi = _nm_res["smiles"] if _nm_res.get("ok") else cand_txt
                            except Exception:
                                raw_smi = cand_txt
                        else:
                            raw_smi = cand_txt

        eff_conformer = conformer
        eff_oxo_conf = oxocarbenium_conformer
        gh_spec_built: Optional[Dict[str, Any]] = None
        if tpl_spec is not None:
            if tpl_spec.get("generic_haworth"):
                is_generic_haworth_tpl = True
                gh_pg = protect if protect is not None else tpl_spec.get("default_pg", "(OPG)n")
                eff_c1_gh = c1
                if eff_c1_gh is None and isinstance(subs, dict) and "C1" in subs:
                    eff_c1_gh = subs["C1"]
                if eff_c1_gh is None:
                    eff_c1_gh = tpl_spec.get("default_c1", "")
                eff_c1_dir_gh = (
                    c1_dir
                    if (c1_dir and str(c1_dir).strip().lower() != "auto")
                    else tpl_spec.get("default_c1_dir", "plain")
                )
                gh_spec_built = {
                    "variant": tpl_spec.get("variant", "donor"),
                    "pg_label": str(gh_pg) if gh_pg is not None else "",
                    "anomeric_group": str(eff_c1_gh) if eff_c1_gh is not None else "",
                    "anomeric_bond": str(eff_c1_dir_gh),
                    "circled_charge": bool(tpl_spec.get("circled_charge", False)),
                }
                if counterion:
                    gh_spec_built["counterion"] = str(counterion)
            elif "smiles" in tpl_spec:
                raw_smi = tpl_spec["smiles"]
            if eff_conformer == "auto" and "conformer" in tpl_spec:
                eff_conformer = tpl_spec["conformer"]
            if eff_oxo_conf == "auto" and "oxocarbenium_conformer" in tpl_spec:
                eff_oxo_conf = tpl_spec["oxocarbenium_conformer"]

        if tpl_spec is not None and tpl_spec.get("custom_builder") in ("selectfluor_3d", "dabco_3d"):
            # Classic 3D oblique-perspective bicyclo[2.2.2] cage (DABCO / Selectfluor):
            # three strictly parallel-projected ethyl bridges, front vertical bridge crossing over
            # back-left bridge with native CDXML CrossingBonds halo, clean separate '+' charges.
            is_sf = tpl_spec["custom_builder"] == "selectfluor_3d"
            col_c = normalize_hex_color(skeleton_color or "#000000")
            bl_c = float(kwargs.get("bond_length", _DEFAULT_BL))
            lsz_c = float(kwargs.get("label_size", 14.0))
            nd_map: Dict[str, Dict[str, Any]] = {}
            bd_list: List[Dict[str, Any]] = []
            decs_c: List[Dict[str, Any]] = []

            def _mk_nd(nid: str, ux: float, uy: float, el: int, lbl: str = "", chg: int = 0) -> None:
                nd_d: Dict[str, Any] = {
                    "id": nid,
                    "x": round(ux * bl_c, 2),
                    "y": round(uy * bl_c, 2),
                    "element": el,
                    "color": col_c,
                    "node_type": "Element",
                    "charge": chg,
                    "isotope": 0,
                    "radical": 0,
                    "num_hydrogens": 0 if lbl else None,
                    "label_size": lsz_c,
                    "label_just": "Center",
                    "label_offset": None,
                    "label_spans": [RichSpan(lbl, color=col_c, size=lsz_c)] if lbl else None,
                }
                nd_map[nid] = nd_d

            # 3D oblique cage coordinates in BL units (back-upper N_b, front-lower N_f)
            # Keep generous horizontal clearance between front vertical bridge (-0.26) and upper N (+0.34)
            # so the back-left horizontal bridge displays a crisp visible dash cleanly into N with zero dot slivers.
            _mk_nd("101", 0.34, -0.30, 7, "N", chg=1 if is_sf else 0)
            _mk_nd("102", -0.26, 0.48, 7, "N", chg=1 if is_sf else 0)
            _mk_nd("103", -0.78, -0.08, 6)   # back-left C
            _mk_nd("104", -1.20, 0.72, 6)    # front-left C
            _mk_nd("105", 1.24, -0.04, 6)    # back-right C
            _mk_nd("106", 0.74, 0.74, 6)     # front-right C
            _mk_nd("107", 0.34, -1.26, 6)    # top-back apex C
            _mk_nd("108", -0.26, -0.46, 6)   # top-front shoulder C

            # Bonds (b_back_left=201 crossed under b_front_vert=209)
            bd_list.extend([
                {"id": "201", "b": "101", "e": "103", "order": "1", "color": col_c, "z": 1, "crossing_bonds": ["209"], "is_markush": False},
                {"id": "202", "b": "103", "e": "104", "order": "1", "color": col_c, "z": 2, "crossing_bonds": [], "is_markush": False},
                {"id": "203", "b": "104", "e": "102", "order": "1", "color": col_c, "z": 3, "crossing_bonds": [], "is_markush": False},
                {"id": "204", "b": "101", "e": "105", "order": "1", "color": col_c, "z": 2, "crossing_bonds": [], "is_markush": False},
                {"id": "205", "b": "105", "e": "106", "order": "1", "color": col_c, "z": 2, "crossing_bonds": [], "is_markush": False},
                {"id": "206", "b": "106", "e": "102", "order": "1", "color": col_c, "z": 3, "crossing_bonds": [], "is_markush": False},
                {"id": "207", "b": "101", "e": "107", "order": "1", "color": col_c, "z": 4, "crossing_bonds": [], "is_markush": False},
                {"id": "208", "b": "107", "e": "108", "order": "1", "color": col_c, "z": 6, "crossing_bonds": [], "is_markush": False},
                {"id": "209", "b": "108", "e": "102", "order": "1", "color": col_c, "z": 10, "crossing_bonds": ["201"], "is_markush": False},
            ])
            if is_sf:
                _mk_nd("109", 0.88, -0.94, 6)          # CH2
                _mk_nd("110", 1.72, -0.72, 17, "Cl")   # Cl
                _mk_nd("111", -0.46, 1.38, 9, "F")     # F
                bd_list.extend([
                    {"id": "210", "b": "101", "e": "109", "order": "1", "color": col_c, "z": 4, "crossing_bonds": [], "is_markush": False},
                    {"id": "211", "b": "109", "e": "110", "order": "1", "color": col_c, "z": 4, "crossing_bonds": [], "is_markush": False},
                    {"id": "212", "b": "102", "e": "111", "order": "1", "color": col_c, "z": 4, "crossing_bonds": [], "is_markush": False},
                ])
                # Crisp standalone '+' formal charges tucked cleanly beside both bridgehead nitrogens
                plus_sz = round(lsz_c * 0.92, 1)
                decs_c.append({"kind": "text_symbol", "subtype": "charge_plus", "x": round(0.76 * bl_c, 2), "y": round(-0.24 * bl_c, 2), "text": "+", "just": "Center", "size": plus_sz, "bold": True, "color": col_c})
                decs_c.append({"kind": "text_symbol", "subtype": "charge_plus", "x": round(0.28 * bl_c, 2), "y": round(0.32 * bl_c, 2), "text": "+", "just": "Center", "size": plus_sz, "bold": True, "color": col_c})

            mol = cls(
                nodes=nd_map,
                bonds=bd_list,
                decorations=decs_c,
                bond_length=bl_c,
                label_size=lsz_c,
                style_pack=style_pack,
            )
            eff_ci = counterion if counterion is not None else tpl_spec.get("default_counterion")
            if eff_ci is not None and str(eff_ci).strip():
                _, _, x1_ci, y1_ci = mol.visual_bbox()
                mol._decorations.append(
                    {
                        "kind": "text_symbol",
                        "subtype": "counterion",
                        "x": round(0.32 * bl_c, 2),
                        "y": round(1.52 * bl_c, 2),
                        "text": str(eff_ci).strip(),
                        "just": "Left",
                        "size": max(9.5, round(lsz_c * 0.90, 1)),
                        "bold": False,
                        "rich": True,
                        "color": col_c,
                    }
                )
            return mol

        if gh_spec_built is not None:
            ir = ir_from_generic_haworth(gh_spec_built)
        elif eff_sugar_spec is not None:
            ir = compile_sugar_spec(eff_sugar_spec)
            if eff_conformer == "auto" and isinstance(eff_sugar_spec.get("conformer"), str):
                eff_conformer = eff_sugar_spec["conformer"]
        else:
            if not raw_smi:
                raise ValueError("Mol.stamp requires a SMILES string, named template, or sugar_spec.")
            # Universal 3D cage / bridged-ring perspective projection engine (works for ANY SMILES!)
            from ..projection_3d import parse_view_3d_spec, project_smiles_to_3d_mol_data

            v3d_cfg = parse_view_3d_spec(
                view_3d,
                azimuth_deg=azimuth_deg,
                elevation_deg=elevation_deg,
                roll_deg=roll_deg,
                perspective=perspective,
            )
            if v3d_cfg is not None:
                bl_3d_p = float(kwargs.get("bond_length", _DEFAULT_BL))
                lsz_3d_p = float(kwargs.get("label_size", 14.0))
                col_3d_p = normalize_hex_color(skeleton_color or "#000000")
                proj = project_smiles_to_3d_mol_data(
                    str(raw_smi),
                    bond_length=bl_3d_p,
                    label_size=lsz_3d_p,
                    color=col_3d_p,
                    view_3d=v3d_cfg,
                )
                mol_p = cls(
                    nodes=proj["nodes"],
                    bonds=proj["bonds"],
                    decorations=proj["decorations"],
                    bond_length=bl_3d_p,
                    label_size=lsz_3d_p,
                    style_pack=style_pack,
                )
                eff_ci_p = counterion if counterion is not None else (tpl_spec.get("default_counterion") if tpl_spec else None)
                if eff_ci_p is not None and str(eff_ci_p).strip():
                    _, _, x1_p, y1_p = mol_p.visual_bbox()
                    mol_p._decorations.append(
                        {
                            "kind": "text_symbol",
                            "subtype": "counterion",
                            "x": round(x1_p - 0.15 * bl_3d_p, 2),
                            "y": round(y1_p + 0.18 * bl_3d_p, 2),
                            "text": str(eff_ci_p).strip(),
                            "just": "Left",
                            "size": max(9.5, round(lsz_3d_p * 0.90, 1)),
                            "bold": False,
                            "rich": True,
                            "color": col_3d_p,
                        }
                    )
                return mol_p
            ir = ir_from_smiles(str(raw_smi))
            if (
                tpl_spec is None
                and protect is not None
                and str(protect).strip()
                and not _is_markush_protect_pattern(str(protect).strip())
                and keep == ("C1",)
            ):
                ir_prot = ir_apply_protect_oh(ir, str(protect).strip())
                if ir_prot is not ir:
                    ir = ir_prot
                    sugar_pg_applied = True
        rich_dummy_reformat: Dict[str, str] = {}
        if dummy_labels is not None:
            dummies = [a for a in ir.atoms if a.element == "*"]
            if isinstance(dummy_labels, dict):
                pairs = [(int(k), str(v)) for k, v in dummy_labels.items()]
            else:
                pairs = [(i, str(v)) for i, v in enumerate(dummy_labels)]
            for idx, lbl in pairs:
                if 0 <= idx < len(dummies):
                    # Pass plain safe text to ChemIR if rich markup present, then apply exact rich spans after stamp
                    if any(tok in lbl for tok in ("^", "_", "*", "{")):
                        safe_key = f"__WB{idx}__"
                        dummies[idx].label = safe_key
                        rich_dummy_reformat[safe_key] = lbl
                    else:
                        dummies[idx].label = lbl

        raw_anh_sh = anhydride_shorthand
        if raw_anh_sh is None and "symmetric_anhydride_shorthand" in kwargs:
            raw_anh_sh = kwargs.get("symmetric_anhydride_shorthand")
        anh_mode = ""
        if isinstance(raw_anh_sh, bool):
            anh_mode = "bracket2" if raw_anh_sh else ""
        elif raw_anh_sh is not None:
            anh_mode = str(raw_anh_sh).strip().lower()
        want_anh_collapse = anh_mode in ("bracket2", "round", "parentheses", "square", "square_bracket2", "true", "yes", "1")
        want_square_anh = anh_mode in ("square", "square_bracket2")

        intent_dict: Dict[str, Any] = {
            "style_pack": style_pack,
            "scene": {"kind": "single"},
            # Default: keep symmetric anhydrides (like MNBA / Bz2O / Boc2O) fully expanded as one fragment;
            # opt in to compact (ArCO)2O bracket shorthand via anhydride_shorthand="bracket2" | "square".
            "abbreviate": {"collapse_symmetric_anhydrides": bool(want_anh_collapse)},
        }
        if not scaffolds:
            intent_dict["scaffolds"] = False
        if eff_conformer and eff_conformer != "auto":
            intent_dict["conformer"] = eff_conformer
        if eff_oxo_conf and eff_oxo_conf != "auto":
            intent_dict["oxocarbenium_conformer"] = eff_oxo_conf
        if transform:
            intent_dict["transform"] = transform
        if explicit_heteroatom_me:
            intent_dict["explicit_heteroatom_me"] = True
        for k, v in kwargs.items():
            if k in INTENT_KEYS and v is not None:
                if k == "abbreviate" and isinstance(v, dict):
                    merged_abbr = dict(intent_dict.get("abbreviate") or {})
                    merged_abbr.update(v)
                    intent_dict["abbreviate"] = merged_abbr
                else:
                    intent_dict[k] = v

        di = DisplayIntent.from_dict(intent_dict)
        scene = assemble_scene([ir], intent=di)
        cdxml_text = scene_to_cdxml_text(scene)
        root = ET.fromstring(cdxml_text)

        ct: Dict[int, str] = {2: "#FFFFFF", 3: "#000000"}
        ct_el = root.find("colortable")
        if ct_el is not None:
            for i_c, c_el in enumerate(ct_el.findall("color")):
                ct[2 + i_c] = _rgb01_elem_to_hex(c_el)

        bl = float(root.attrib.get("BondLength", str(_DEFAULT_BL)))
        lsz = float(root.attrib.get("LabelSize", "14.0"))
        page = root.find("page")
        frags = page.findall("fragment") if page is not None else []
        if not frags:
            raise RuntimeError(f"Failed to stamp molecule fragment from {raw_smi!r}.")

        # Map exact ground-truth scaffold roles (O5, C1..C5, etc.) from AssembledMolecule -> XML node IDs
        exact_role_ids: Dict[str, str] = {}
        scaff_summary: List[Dict[str, Any]] = []
        if scene.molecules:
            m_asm = scene.molecules[0]
            scaff_summary = summarize_molecule_scaffolds(m_asm)
            xml_nids = [str(n.attrib["id"]) for n in frags[0].findall("n") if "id" in n.attrib]
            asm_keys = list(m_asm.nodes.keys())
            if len(xml_nids) == len(asm_keys):
                asm_to_xml = dict(zip(asm_keys, xml_nids))
                # Register stable SMILES-order ('smi:1'..) & SMILES atom-map ('map:1', ':1') anchors
                # so atom references never drift across rotations, flips, or bond-length edits.
                for smi_idx, a_ir in enumerate(getattr(ir, "atoms", ()) or (), start=1):
                    x_nid = asm_to_xml.get(getattr(a_ir, "id", ""))
                    if not x_nid:
                        continue
                    exact_role_ids[f"smi:{smi_idx}"] = x_nid
                    a_role = str(getattr(a_ir, "role", "") or "").strip()
                    if a_role:
                        exact_role_ids[a_role] = x_nid
                        if a_role.startswith("map:") and a_role[4:]:
                            exact_role_ids[f":{a_role[4:]}"] = x_nid
                for sm in getattr(m_asm, "scaffold_matches", ()) or ():
                    pk = str(getattr(sm, "plugin_name", "") or "").lower()
                    if pk in ("pyranose", "furanose"):
                        for rk, aid in (getattr(sm, "atom_map", {}) or {}).items():
                            if aid in asm_to_xml:
                                exact_role_ids[str(rk)] = asm_to_xml[aid]
                        break

        mol = cls.from_cdxml_fragment(
            frags[0],
            colortable=ct,
            bond_length=bl,
            label_size=lsz,
            style_pack=style_pack,
            role_ids=exact_role_ids or None,
        )
        mol._scaffold_summary = scaff_summary
        # Preserve page-level native decorations emitted by assemble_scene:
        #   - GraphicType="Symbol" (oxocarbenium O5+ CirclePlus, radical Electron, LonePair, CircleMinus)
        #   - GraphicType="Orbital" (shaded/empty orbital clouds)
        #   - GraphicType="Line" (e.g. generic_haworth left wavy scission line)
        #   - GraphicType="Bracket" & repeat/counterion <t> captions (symmetric anhydrides, generic_haworth)
        if page is not None:
            for g_el in page.findall("graphic"):
                gtype = str(g_el.attrib.get("GraphicType") or "")
                bb_parts = [float(v) for v in (g_el.attrib.get("BoundingBox") or "").split()]
                c_idx_g = int(g_el.attrib.get("color", "3") or "3")
                g_col = ct.get(c_idx_g, "#000000")
                if gtype == "Symbol" and len(bb_parts) == 4:
                    mol._decorations.append(
                        {
                            "kind": "symbol",
                            "symbol_type": str(g_el.attrib.get("SymbolType", "Electron")),
                            "x": bb_parts[0],
                            "y": bb_parts[1],
                            "x2": bb_parts[2],
                            "y2": bb_parts[3],
                            "color": g_col,
                        }
                    )
                elif gtype == "Orbital":
                    c3 = [float(v) for v in (g_el.attrib.get("Center3D") or "").split()]
                    m3 = [float(v) for v in (g_el.attrib.get("MajorAxisEnd3D") or "").split()]
                    if len(c3) >= 2 and len(m3) >= 2:
                        mol._decorations.append(
                            {
                                "kind": "orbital",
                                "orbital_type": str(g_el.attrib.get("OrbitalType", "lobeShaded")),
                                "x": c3[0],
                                "y": c3[1],
                                "tip_x": m3[0],
                                "tip_y": m3[1],
                                "line_width": float(g_el.attrib.get("LineWidth", "1.15") or "1.15"),
                                "color": g_col,
                            }
                        )
                elif gtype == "Line" and len(bb_parts) == 4:
                    mol._decorations.append(
                        {
                            "kind": "line",
                            "x1": bb_parts[0],
                            "y1": bb_parts[1],
                            "x2": bb_parts[2],
                            "y2": bb_parts[3],
                            "line_type": str(g_el.attrib.get("LineType", "")),
                            "line_width": float(g_el.attrib.get("LineWidth", "1.59") or "1.59"),
                            "color": g_col,
                        }
                    )
                elif gtype == "Bracket" and want_anh_collapse and len(bb_parts) == 4:
                    btype = "Square" if want_square_anh else str(g_el.attrib.get("BracketType", "Round"))
                    mol._decorations.append(
                        {
                            "kind": "bracket",
                            "x1": bb_parts[0],
                            "y1": bb_parts[1],
                            "x2": bb_parts[2],
                            "y2": bb_parts[3],
                            "bracket_type": btype,
                            "lip_size": float(g_el.attrib.get("LipSize", "60") or "60"),
                            "line_width": float(g_el.attrib.get("LineWidth", "1.30") or "1.30"),
                            "color": g_col,
                        }
                    )
            if want_anh_collapse or is_generic_haworth_tpl:
                for t_el in page.findall("t"):
                    tx_p, ty_p = _parse_xy(t_el.attrib.get("p"))
                    s_els = t_el.findall("s")
                    txt_c = "".join(s.text or "" for s in s_els)
                    if not txt_c.strip():
                        continue
                    sz_c = float(s_els[0].attrib.get("size", str(round(0.78 * lsz, 1)))) if s_els else round(0.78 * lsz, 1)
                    c_idx_t = int(s_els[0].attrib.get("color", "3") or "3") if s_els else 3
                    face_t = int(s_els[0].attrib.get("face", "0") or "0") if s_els else 0
                    just_c = str(t_el.attrib.get("Justification", t_el.attrib.get("CaptionJustification", "Left")) or "Left")
                    mol._decorations.append(
                        {
                            "kind": "text_symbol",
                            "subtype": "repeat_count" if want_anh_collapse else "page_caption",
                            "x": tx_p,
                            "y": ty_p,
                            "text": txt_c,
                            "just": just_c,
                            "size": sz_c,
                            "bold": bool(face_t & 1),
                            "color": ct.get(c_idx_t, "#000000"),
                        }
                    )
        mol._stamp_recipe = {
            "smiles_or_template": smiles_or_template,
            "smiles": smiles,
            "template": template,
            "sugar_spec": copy.deepcopy(sugar_spec) if isinstance(sugar_spec, dict) else None,
            "subs": copy.deepcopy(subs) if isinstance(subs, dict) else None,
            "acetals": copy.deepcopy(list(acetals)) if acetals is not None else None,
            "anomeric_quat": copy.deepcopy(anomeric_quat) if isinstance(anomeric_quat, dict) else None,
            "conformer": conformer,
            "oxocarbenium_conformer": oxocarbenium_conformer,
            "dummy_labels": copy.deepcopy(dummy_labels),
            "scaffolds": scaffolds,
            "protect": protect,
            "c1": c1,
            "c1_dir": c1_dir,
            "counterion": counterion,
            "keep": tuple(keep),
            "transform": transform,
            "style_pack": style_pack,
            "explicit_heteroatom_me": explicit_heteroatom_me,
            "anhydride_shorthand": anhydride_shorthand,
            "kwargs": copy.deepcopy(kwargs),
        }

        # Re-apply any rich-text dummy labels (e.g. R^1, R^2, R_f) cleanly
        if rich_dummy_reformat:
            for nid, nd in mol._nodes.items():
                ptxt = _plain_text_of_spans(nd.get("label_spans"))
                if ptxt in rich_dummy_reformat:
                    raw_rich = rich_dummy_reformat[ptxt]
                    nd["label_spans"] = parse_workbench_text(
                        raw_rich,
                        default_color=nd["color"],
                        default_size=nd.get("label_size", lsz),
                        auto_chem=True,
                    )

        # Optional explicit Me on heteroatom-attached terminal methyls (e.g. OMe/NMe/SMe)
        if explicit_heteroatom_me:
            adj = mol._adj_map()
            for nid, nd in mol._nodes.items():
                if (
                    nd["element"] == 6
                    and nd["node_type"] == "Element"
                    and not nd.get("label_spans")
                    and len(adj.get(nid, [])) == 1
                ):
                    nb_id, bd = adj[nid][0]
                    if str(bd.get("order", "1")) == "1" and mol._nodes[nb_id]["element"] in (7, 8, 15, 16):
                        dx = nd["x"] - mol._nodes[nb_id]["x"]
                        just = "Right" if dx < -2.0 else ("Left" if dx > 2.0 else "Center")
                        nd["node_type"] = "GenericNickname"
                        nd["element"] = 0
                        nd["label_just"] = just
                        nd["label_spans"] = [RichSpan("Me", color=nd["color"], size=lsz)]
                        nd["label_size"] = lsz
                        nd["label_offset"] = _label_anchor_offset(just, lsz)

        # Template cleanup, Markush / concrete-OH protection, C1 shorthand & reactive-intermediate decoration
        mol._replaying = True
        try:
            if tpl_spec is not None and not is_generic_haworth_tpl:
                if tpl_spec.get("clear_c1"):
                    mol.clear_site("C1")
                eff_prot = protect if protect is not None else tpl_spec.get("default_protect")
                if eff_prot is not None and str(eff_prot).strip():
                    p_str = str(eff_prot).strip()
                    if _is_markush_protect_pattern(p_str):
                        mol.markush(p_str, keep=keep)
                    else:
                        # Concrete protecting group (e.g. "Bn", "Ac", "Bz", "TBS") on a named sugar template:
                        # keep full ring substituents and swap OBn -> O{pg} or cap free -OH cleanly!
                        pg_clean = p_str[1:] if (p_str.startswith("O") and len(p_str) >= 2 and p_str[1].isupper()) else p_str
                        swapped = 0
                        if pg_clean.lower() != "bn":
                            swapped = mol.swap_group("OBn", f"O{pg_clean}")
                        else:
                            # Already OBn-protected template: check if OBn labels exist
                            swapped = sum(
                                1 for nd_x in mol._nodes.values()
                                if _plain_text_of_spans(nd_x.get("label_spans")) in ("OBn", "BnO")
                            )
                        if swapped == 0:
                            capped = mol.protect_oh(pg_clean, keep=keep if keep != ("C1",) else ())
                            if capped == 0:
                                mol.markush(p_str, keep=keep)
                elif tpl_spec.get("strip_if_unprotected"):
                    mol._strip_ring_substituents(keep=keep)

                eff_c1 = c1
                if eff_c1 is None and isinstance(subs, dict) and "C1" in subs:
                    eff_c1 = subs["C1"]
                if eff_c1 is not None and str(eff_c1).strip():
                    if not tpl_spec.get("clear_c1"):
                        mol.clear_site("C1")
                    mol.attach("C1", str(eff_c1).strip(), dir=c1_dir)

                post_dec = tpl_spec.get("post_decorate")
                if isinstance(post_dec, (tuple, list)) and len(post_dec) >= 2:
                    mol.decorate(str(post_dec[0]), str(post_dec[1]))
                if tpl_spec.get("post_rotate_deg"):
                    mol.rotate(float(tpl_spec["post_rotate_deg"]))
            elif not is_generic_haworth_tpl:
                if protect and not sugar_pg_applied:
                    p_str = str(protect).strip()
                    is_markush_pat = _is_markush_protect_pattern(p_str)
                    if is_markush_pat:
                        mol.markush(p_str, keep=keep)
                    else:
                        # Concrete protecting group (e.g. "TES", "TBS", "Bn", "Ac") on a real SMILES
                        # (including disaccharides/oligosaccharides): cap free -OH groups cleanly without stripping rings!
                        capped = mol.protect_oh(p_str, keep=keep if keep != ("C1",) else ())
                        if capped == 0:
                            mol.markush(p_str, keep=keep)
                if c1 is not None and str(c1).strip() and eff_sugar_spec is None:
                    mol.clear_site("C1")
                    mol.attach("C1", str(c1).strip(), dir=c1_dir)
            if skeleton_color:
                mol._apply_recolor(str(skeleton_color), sites=None)
            # Attach salt counterion label (e.g. '2BF4-', 'PF6-', 'OTf-') on lower-right for non-generic-haworth mols
            eff_ci = counterion
            if eff_ci is None and tpl_spec is not None and not is_generic_haworth_tpl:
                eff_ci = tpl_spec.get("default_counterion")
            if eff_ci is not None and str(eff_ci).strip() and not is_generic_haworth_tpl:
                x0_ci, y0_ci, x1_ci, y1_ci = mol.visual_bbox()
                ci_col = normalize_hex_color(skeleton_color or mol.dominant_color())
                ci_sz = max(9.5, round(lsz * 0.90, 1))
                mol._decorations.append(
                    {
                        "kind": "text_symbol",
                        "subtype": "counterion",
                        "x": x1_ci + 0.22 * bl,
                        "y": y1_ci - 0.08 * bl,
                        "text": str(eff_ci).strip(),
                        "just": "Left",
                        "size": ci_sz,
                        "bold": False,
                        "rich": True,
                        "color": ci_col,
                    }
                )
        finally:
            mol._replaying = False

        # Enforce uniform median bond length on plain 2D SMILES when RDKit produces extreme macrocycle/bicyclic scale blowup,
        # while strictly preserving 3D chair/furanose perspective conformers and intentional label_bond_compensation.
        has_3d_conf = bool(
            conformer
            or oxocarbenium_conformer
            or (mol._scaffold_summary and any(s.get("conformer") for s in mol._scaffold_summary))
        )
        has_comp = bool(kwargs.get("label_bond_compensation"))
        if tpl_spec is None and eff_sugar_spec is None and not is_generic_haworth_tpl and not has_3d_conf and not has_comp and len(mol._bonds) >= 2:
            b_lens = []
            for bd_n in mol._bonds:
                nu_n = mol._nodes.get(str(bd_n.get("b", "")))
                nv_n = mol._nodes.get(str(bd_n.get("e", "")))
                if nu_n is not None and nv_n is not None:
                    dl_n = math.hypot(float(nv_n["x"]) - float(nu_n["x"]), float(nv_n["y"]) - float(nu_n["y"]))
                    if dl_n > 1e-3:
                        b_lens.append(dl_n)
            if b_lens:
                b_lens.sort()
                med_bl = b_lens[len(b_lens) // 2]
                if med_bl > 1e-3 and (med_bl > bl * 1.22 or med_bl < bl * 0.72):
                    sc_n = bl / med_bl
                    cx_n = sum(float(n["x"]) for n in mol._nodes.values()) / float(len(mol._nodes))
                    cy_n = sum(float(n["y"]) for n in mol._nodes.values()) / float(len(mol._nodes))
                    for nd_n in mol._nodes.values():
                        nd_n["x"] = cx_n + (float(nd_n["x"]) - cx_n) * sc_n
                        nd_n["y"] = cy_n + (float(nd_n["y"]) - cy_n) * sc_n
                    for dec_n in mol._decorations:
                        if "x" in dec_n:
                            dec_n["x"] = cx_n + (float(dec_n["x"]) - cx_n) * sc_n
                        if "y" in dec_n:
                            dec_n["y"] = cy_n + (float(dec_n["y"]) - cy_n) * sc_n
                        if "points" in dec_n and isinstance(dec_n["points"], list):
                            dec_n["points"] = [
                                (cx_n + (float(px) - cx_n) * sc_n, cy_n + (float(py) - cy_n) * sc_n)
                                for px, py in dec_n["points"]
                            ]

        return mol

    def clone(self) -> "Mol":
        """Create an exact independent deep copy (Ctrl+C / Ctrl+V) with zero drift."""
        nodes_c: Dict[str, Dict[str, Any]] = {}
        for nid, nd in self._nodes.items():
            nd_c = dict(nd)
            if nd.get("label_spans") is not None:
                nd_c["label_spans"] = list(nd["label_spans"])
            if nd.get("inner_fragment") is not None:
                nd_c["inner_fragment"] = copy.deepcopy(nd["inner_fragment"])
            nodes_c[nid] = nd_c
        bonds_c = [
            {**bd, "crossing_bonds": list(bd.get("crossing_bonds") or [])}
            for bd in self._bonds
        ]
        decs_c = [dict(d) for d in self._decorations]
        out = Mol(
            nodes=nodes_c,
            bonds=bonds_c,
            decorations=decs_c,
            bond_length=self.bond_length,
            label_size=self.label_size,
            style_pack=self.style_pack,
            role_ids=self._role_ids,
            stamp_recipe=self._stamp_recipe,
            edit_log=[
                (mname, tuple(a.clone() if isinstance(a, Mol) else copy.deepcopy(a) for a in args), copy.deepcopy(kw))
                for mname, args, kw in self._edit_log
            ],
            transform_history=self._transform_history,
            scaffold_summary=self._scaffold_summary,
        )
        out._next_id_num = self._next_id_num
        return out

    # ------------------------------------------------------------------
    # Graph & Chemical Site Introspection
    # ------------------------------------------------------------------

    def _adj_map(self) -> Dict[str, List[Tuple[str, Dict[str, Any]]]]:
        adj: Dict[str, List[Tuple[str, Dict[str, Any]]]] = {nid: [] for nid in self._nodes}
        for bd in self._bonds:
            u, v = bd["b"], bd["e"]
            if u in adj and v in adj:
                adj[u].append((v, bd))
                adj[v].append((u, bd))
        return adj

    def _detect_sugar_ring(self) -> Optional[Dict[str, Any]]:
        """Detect primary pyranose (6-ring) or furanose (5-ring) and map canonical atom roles."""
        adj = self._adj_map()
        o_cands = [
            nid
            for nid, nd in self._nodes.items()
            if nd["element"] == 8 and not nd.get("is_markush") and len(adj.get(nid, [])) == 2
        ]
        if not o_cands:
            return None

        def find_cycles(start: str, target_len: int) -> List[List[str]]:
            found: List[List[str]] = []

            def dfs(curr: str, path: List[str]) -> None:
                if len(path) == target_len:
                    if any(nb == start for nb, _ in adj[curr]):
                        found.append(list(path))
                    return
                for nb, _ in adj[curr]:
                    if nb not in path:
                        dfs(nb, path + [nb])

            dfs(start, [start])
            return found

        # Prefer 6-ring pyranose with strictly 1 ring oxygen (never confuse 4,6-dioxane acetal ring!)
        best_pyranose: Optional[Tuple[int, float, List[str]]] = None
        for o_id in o_cands:
            for cyc in find_cycles(o_id, 6):
                o_cnt = sum(1 for x in cyc if self._nodes[x]["element"] == 8)
                score = (0 if o_cnt == 1 else 1, -self._nodes[o_id]["x"])
                if best_pyranose is None or score < (best_pyranose[0], best_pyranose[1]):
                    best_pyranose = (score[0], score[1], cyc)

        if best_pyranose is not None:
            ring = best_pyranose[2]
            ring_set = set(ring)
            o5_id = ring[0]
            nbs_o5 = [nb for nb, _ in adj[o5_id] if nb in ring_set]
            # Preserve previously locked C1/C5 roles across flip_h / flip_v / rotate!
            prev_roles = getattr(self, "_role_ids", {}) or {}
            if (
                prev_roles.get("O5") == o5_id
                and prev_roles.get("C1") in nbs_o5
                and prev_roles.get("C5") in nbs_o5
            ):
                c1_id = prev_roles["C1"]
                c5_id = prev_roles["C5"]
            else:
                # Standard chair has C1 right of O5 and C5 left of O5
                c1_id = max(nbs_o5, key=lambda i: self._nodes[i]["x"])
                c5_id = min(nbs_o5, key=lambda i: self._nodes[i]["x"])
                if len(nbs_o5) == 2:
                    b0 = next((bd for nb, bd in adj[o5_id] if nb == nbs_o5[0]), None)
                    b1 = next((bd for nb, bd in adj[o5_id] if nb == nbs_o5[1]), None)
                    if b0 and str(b0.get("order")) == "2" and (not b1 or str(b1.get("order")) != "2"):
                        c1_id, c5_id = nbs_o5[0], nbs_o5[1]
                    elif b1 and str(b1.get("order")) == "2" and (not b0 or str(b0.get("order")) != "2"):
                        c1_id, c5_id = nbs_o5[1], nbs_o5[0]
            c2_id = next(nb for nb, _ in adj[c1_id] if nb in ring_set and nb != o5_id)
            c4_id = next(nb for nb, _ in adj[c5_id] if nb in ring_set and nb != o5_id)
            c3_id = next(i for i in ring_set if i not in {o5_id, c1_id, c2_id, c4_id, c5_id})
            role_map: Dict[str, str] = {
                "O5": o5_id,
                "C1": c1_id,
                "C2": c2_id,
                "C3": c3_id,
                "C4": c4_id,
                "C5": c5_id,
            }
            # Index C6 if present on C5
            c6_cands = [
                nb
                for nb, _ in adj[c5_id]
                if nb not in ring_set and self._nodes[nb]["element"] == 6
            ]
            if len(c6_cands) == 1:
                role_map["C6"] = c6_cands[0]
            # Index C_exo if C1 has an exocyclic double bond
            for nb, bd in adj[c1_id]:
                if nb not in ring_set and str(bd.get("order", "1")) == "2":
                    role_map["C_exo"] = nb
                    break
            xs = [self._nodes[i]["x"] for i in ring_set]
            ys = [self._nodes[i]["y"] for i in ring_set]
            return {
                "kind": "pyranose",
                "ring_order": [o5_id, c1_id, c2_id, c3_id, c4_id, c5_id],
                "ring_set": ring_set,
                "roles": role_map,
                "ring_cx": 0.5 * (min(xs) + max(xs)),
                "ring_cy": 0.5 * (min(ys) + max(ys)),
                "is_oxo": any(
                    {bd["b"], bd["e"]} == {o5_id, c1_id} and str(bd.get("order", "1")) == "2"
                    for bd in self._bonds
                ),
            }

        # Furanose 5-ring fallback
        best_furanose: Optional[Tuple[int, float, List[str]]] = None
        for o_id in o_cands:
            for cyc in find_cycles(o_id, 5):
                o_cnt = sum(1 for x in cyc if self._nodes[x]["element"] == 8)
                score = (0 if o_cnt == 1 else 1, -self._nodes[o_id]["x"])
                if best_furanose is None or score < (best_furanose[0], best_furanose[1]):
                    best_furanose = (score[0], score[1], cyc)

        if best_furanose is not None:
            ring = best_furanose[2]
            ring_set = set(ring)
            o4_id = ring[0]
            nbs_o4 = [nb for nb, _ in adj[o4_id] if nb in ring_set]
            prev_roles = getattr(self, "_role_ids", {}) or {}
            if (
                prev_roles.get("O4") == o4_id
                and prev_roles.get("C1") in nbs_o4
                and prev_roles.get("C4") in nbs_o4
            ):
                c1_id = prev_roles["C1"]
                c4_id = prev_roles["C4"]
            else:
                c1_id = max(nbs_o4, key=lambda i: self._nodes[i]["x"])
                c4_id = min(nbs_o4, key=lambda i: self._nodes[i]["x"])
            c2_id = next(nb for nb, _ in adj[c1_id] if nb in ring_set and nb != o4_id)
            c3_id = next(nb for nb, _ in adj[c4_id] if nb in ring_set and nb != o4_id)
            role_map = {"O4": o4_id, "C1": c1_id, "C2": c2_id, "C3": c3_id, "C4": c4_id}
            c5_cands = [nb for nb, _ in adj[c4_id] if nb not in ring_set and self._nodes[nb]["element"] == 6]
            if len(c5_cands) == 1:
                role_map["C5"] = c5_cands[0]
            xs = [self._nodes[i]["x"] for i in ring_set]
            ys = [self._nodes[i]["y"] for i in ring_set]
            return {
                "kind": "furanose",
                "ring_order": [o4_id, c1_id, c2_id, c3_id, c4_id],
                "ring_set": ring_set,
                "roles": role_map,
                "ring_cx": 0.5 * (min(xs) + max(xs)),
                "ring_cy": 0.5 * (min(ys) + max(ys)),
                "is_oxo": any(
                    {bd["b"], bd["e"]} == {o4_id, c1_id} and str(bd.get("order", "1")) == "2"
                    for bd in self._bonds
                ),
            }

        return None

    def _resolve_site_id(self, name: str) -> str:
        s = str(name or "").strip()
        if not s:
            raise KeyError("Empty site name.")
        if s in self._nodes:
            return s
        if self._role_ids:
            if s in self._role_ids and self._role_ids[s] in self._nodes:
                return self._role_ids[s]
            s_low = s.lower()
            for rk, rv in self._role_ids.items():
                if rk.lower() == s_low and rv in self._nodes:
                    return rv
        rinfo = self._detect_sugar_ring()
        if rinfo is not None:
            roles = rinfo["roles"]
            if s in roles:
                return roles[s]
            for rk, rv in roles.items():
                if rk.lower() == s.lower():
                    return rv
        # Match by n_<idx> order
        if s.startswith("n_") and s[2:].isdigit():
            idx = int(s[2:])
            keys = list(self._nodes.keys())
            if 0 <= idx < len(keys):
                return keys[idx]
        # Match dummy atom explicitly when querying '*' or 'R' placeholder
        if s in ("*", "[*]"):
            for nid, nd in self._nodes.items():
                if int(nd.get("element", 6)) == 0 or _plain_text_of_spans(nd.get("label_spans")) == "*":
                    return nid
        # Match by node label text (supporting plain or markup forms like 'R3' and 'R^3')
        s_plain = re.sub(r"[_^{}*]", "", s)
        for nid, nd in self._nodes.items():
            ptxt = _plain_text_of_spans(nd.get("label_spans"))
            if ptxt and (ptxt == s or (s_plain and ptxt == s_plain)):
                return nid
        # Match by unique element symbol
        el_hits = [nid for nid, nd in self._nodes.items() if _element_symbol(nd["element"]) == s]
        if len(el_hits) == 1:
            return el_hits[0]
        if len(el_hits) > 1:
            return el_hits[0]
        raise KeyError(f"Unknown chemical site {name!r}; available sites: {sorted(self.sites().keys())}")

    def sites(self) -> Dict[str, Tuple[float, float]]:
        """Return mapping of named chemical sites -> (x, y) coordinates."""
        out: Dict[str, Tuple[float, float]] = {}
        for rname, nid in self._role_ids.items():
            if nid in self._nodes:
                nd = self._nodes[nid]
                out[rname] = (nd["x"], nd["y"])
        rinfo = self._detect_sugar_ring()
        if rinfo is not None:
            for rname, nid in rinfo["roles"].items():
                nd = self._nodes[nid]
                out.setdefault(rname, (nd["x"], nd["y"]))
        for idx, (nid, nd) in enumerate(self._nodes.items()):
            out.setdefault(f"n_{idx}", (nd["x"], nd["y"]))
            ptxt = _plain_text_of_spans(nd.get("label_spans"))
            if ptxt and ptxt not in out:
                out[ptxt] = (nd["x"], nd["y"])
            sym = _element_symbol(nd["element"])
            if sym and sym != "C" and sym not in out:
                out[sym] = (nd["x"], nd["y"])
        return out

    def site(self, name: str) -> Tuple[float, float]:
        """Return (x, y) coordinates of a named chemical site (e.g. 'C1', 'O5', 'C_exo', 'ring_center')."""
        if str(name).strip().lower() == "ring_center":
            return (self.ring_cx, self.ring_cy)
        nid = self._resolve_site_id(name)
        nd = self._nodes[nid]
        return (nd["x"], nd["y"])

    @property
    def ring_cy(self) -> float:
        rinfo = self._detect_sugar_ring()
        if rinfo is not None:
            return float(rinfo["ring_cy"])
        _, y0, _, y1 = self.visual_bbox()
        return 0.5 * (y0 + y1)

    @property
    def ring_cx(self) -> float:
        rinfo = self._detect_sugar_ring()
        if rinfo is not None:
            return float(rinfo["ring_cx"])
        x0, _, x1, _ = self.visual_bbox()
        return 0.5 * (x0 + x1)

    # ------------------------------------------------------------------
    # Live Editing Operations (ChemDraw Atom/Bond/Markush/Decoration Tools)
    # ------------------------------------------------------------------

    def _strip_ring_substituents(self, keep: Sequence[str] = ("C1",)) -> "Mol":
        rinfo = self._detect_sugar_ring()
        if rinfo is None:
            return self
        adj = self._adj_map()
        ring_set: Set[str] = set(rinfo["ring_set"])
        roles = rinfo["roles"]

        keep_nodes: Set[str] = set(ring_set)
        # Keep any existing Markush nodes if not regenerating them here
        for nid, nd in self._nodes.items():
            if nd.get("is_markush"):
                keep_nodes.add(nid)

        seeds: List[str] = []
        for kname in keep:
            kid = roles.get(str(kname))
            if kid is None:
                for rk, rv in roles.items():
                    if rk.lower() == str(kname).lower():
                        kid = rv
                        break
            if kid is not None and kid in adj:
                for nb, _ in adj[kid]:
                    if nb not in ring_set:
                        seeds.append(nb)

        stack = list(seeds)
        while stack:
            curr = stack.pop()
            if curr in keep_nodes:
                continue
            keep_nodes.add(curr)
            for nb, _ in adj.get(curr, []):
                if nb not in keep_nodes:
                    stack.append(nb)

        self._bonds = [
            bd for bd in self._bonds if bd["b"] in keep_nodes and bd["e"] in keep_nodes
        ]
        self._nodes = {nid: nd for nid, nd in self._nodes.items() if nid in keep_nodes}
        return self

    def markush(
        self,
        label: str = "(OPG)n",
        *,
        keep: Sequence[str] = ("C1",),
        color: str = "black",
        size: float = 13.0,
        bond_sites: Optional[Tuple[str, str]] = None,
        length_in: float = 12.0,
        length_out: float = 19.0,
    ) -> "Mol":
        """Strip non-kept ring substituents and add crisp ChemDraw Markush floating bond across C4–C3."""
        # Remove any existing Markush nodes/bonds first so calling .markush() is idempotent
        mk_ids = {nid for nid, nd in self._nodes.items() if nd.get("is_markush")}
        if mk_ids:
            self._bonds = [
                bd for bd in self._bonds if not bd.get("is_markush") and bd["b"] not in mk_ids and bd["e"] not in mk_ids
            ]
            self._nodes = {nid: nd for nid, nd in self._nodes.items() if nid not in mk_ids}

        self._strip_ring_substituents(keep=keep)

        rinfo = self._detect_sugar_ring()
        if rinfo is None:
            return self
        roles = rinfo["roles"]
        if bond_sites is not None:
            u_id = roles.get(bond_sites[0]) or self._resolve_site_id(bond_sites[0])
            v_id = roles.get(bond_sites[1]) or self._resolve_site_id(bond_sites[1])
        elif rinfo["kind"] == "pyranose":
            c4_id, c3_id, c5_id = roles["C4"], roles["C3"], roles["C5"]
            p4, p3 = self._nodes[c4_id], self._nodes[c3_id]
            m43_x = 0.5 * (p4["x"] + p3["x"])
            m43_y = 0.5 * (p4["y"] + p3["y"])
            # On stereoelectronic side-on 4H3/3H4, C4-C3 crosses directly through the ring center near O5;
            # on 3D rotate_180_h (y_flip), C4-C3 is the flat top-back edge while C4-C5 is the outer sidewall.
            c43_through_center = math.hypot(m43_x - rinfo["ring_cx"], m43_y - rinfo["ring_cy"]) < 0.35 * self.bond_length
            if c43_through_center or abs(p4["y"] - p3["y"]) < 0.65 * abs(p4["x"] - p3["x"]):
                u_id, v_id = c4_id, c5_id
            else:
                u_id, v_id = c4_id, c3_id
        else:
            u_id, v_id = roles["C3"], roles["C2"]

        pu = self._nodes[u_id]
        pv = self._nodes[v_id]
        mx = 0.5 * (pu["x"] + pv["x"])
        my = 0.5 * (pu["y"] + pv["y"])

        # Point Markush stub outward away from ring center (left on standard chair, right if flipped/side-on C4-C5)
        out_sign = -1.0 if mx <= rinfo["ring_cx"] + 1e-3 else 1.0
        just = "Right" if out_sign < 0 else "Left"
        in_x = mx - out_sign * float(length_in)
        out_x = mx + out_sign * float(length_out)

        col_hex = normalize_hex_color(color)
        id_in = self._alloc_id()
        id_out = self._alloc_id()
        id_b = self._alloc_id()

        # Register mutual CrossingBonds with the crossed ring bond for native ChemDraw white halo & clean Gate 2
        crossed_ring_ids: List[str] = []
        ring_z_max = 1
        for bd_r in self._bonds:
            if {bd_r["b"], bd_r["e"]} == {u_id, v_id}:
                rbid = str(bd_r.get("id") or "")
                if rbid:
                    crossed_ring_ids.append(rbid)
                    cbl = list(bd_r.get("crossing_bonds") or [])
                    if id_b not in cbl:
                        cbl.append(id_b)
                    bd_r["crossing_bonds"] = cbl
                ring_z_max = max(ring_z_max, int(bd_r.get("z", 1) or 1))

        spans = parse_workbench_text(
            label,
            default_color=col_hex,
            default_size=float(size),
            auto_chem=True,
        )

        self._nodes[id_in] = {
            "id": id_in,
            "x": in_x,
            "y": my,
            "element": 6,
            "charge": 0,
            "radical": 0,
            "isotope": 0,
            "num_h": None,
            "node_type": "Element",
            "color": col_hex,
            "label_just": "",
            "label_display": "",
            "label_spans": None,
            "label_size": float(size),
            "label_offset": None,
            "inner_fragment": None,
            "is_markush": True,
        }
        self._nodes[id_out] = {
            "id": id_out,
            "x": out_x,
            "y": my,
            "element": 0,
            "charge": 0,
            "radical": 0,
            "isotope": 0,
            "num_h": None,
            "node_type": "GenericNickname",
            "color": col_hex,
            "label_just": just,
            "label_display": "",
            "label_spans": spans,
            "label_size": float(size),
            "label_offset": _label_anchor_offset(just, float(size)),
            "inner_fragment": None,
            "is_markush": True,
        }
        self._bonds.append(
            {
                "id": id_b,
                "b": id_in,
                "e": id_out,
                "order": "1",
                "display": "",
                "double_position": "",
                "color": col_hex,
                "z": max(10, ring_z_max + 5),
                "crossing_bonds": crossed_ring_ids,
                "is_markush": True,
            }
        )
        self._record_edit(
            "markush",
            (label,),
            {
                "keep": tuple(keep),
                "color": color,
                "size": size,
                "bond_sites": bond_sites,
                "length_in": length_in,
                "length_out": length_out,
            },
        )
        return self

    def _record_edit(self, method_name: str, args: Tuple[Any, ...], kwargs: Dict[str, Any]) -> None:
        if not self._replaying:
            self._edit_log.append(
                (
                    method_name,
                    tuple(a.clone() if isinstance(a, Mol) else copy.deepcopy(a) for a in args),
                    copy.deepcopy(kwargs),
                )
            )

    def clear_site(self, site: str) -> "Mol":
        """Delete all exocyclic substituents attached to `site` (preserving ring atoms & bonds)."""
        nid = self._resolve_site_id(site)
        rinfo = self._detect_sugar_ring()
        ring_set: Set[str] = set(rinfo["ring_set"]) if rinfo is not None else {nid}
        adj = self._adj_map()

        to_delete: Set[str] = set()
        seeds = [
            nb
            for nb, _ in adj.get(nid, [])
            if nb not in ring_set and not self._nodes[nb].get("is_markush")
        ]
        stack = list(seeds)
        while stack:
            curr = stack.pop()
            if curr in to_delete or curr in ring_set:
                continue
            to_delete.add(curr)
            for nb, _ in adj.get(curr, []):
                if nb not in to_delete and nb not in ring_set and not self._nodes[nb].get("is_markush"):
                    stack.append(nb)

        if to_delete:
            self._bonds = [
                bd for bd in self._bonds if bd["b"] not in to_delete and bd["e"] not in to_delete
            ]
            self._nodes = {k: v for k, v in self._nodes.items() if k not in to_delete}
        self._record_edit("clear_site", (site,), {})
        return self

    def clear_charge(self, site: str) -> "Mol":
        """Clear formal charge attribute on `site`."""
        nid = self._resolve_site_id(site)
        self._nodes[nid]["charge"] = 0
        self._record_edit("clear_charge", (site,), {})
        return self

    def _resolve_attach_angle(
        self,
        src_id: str,
        dir_spec: Union[str, int, float],
        *,
        is_wavy: bool = False,
    ) -> Tuple[float, Optional[float]]:
        """Resolve attachment bond angle (degrees, screen y-down) and optional default length_bl."""
        if isinstance(dir_spec, (int, float)):
            return (float(dir_spec), None)
        d = str(dir_spec or "eq").strip().lower().replace("-", "_")
        if d in _CARDINAL_ANGLES:
            return (_CARDINAL_ANGLES[d], None)

        rinfo = self._detect_sugar_ring()
        adj = self._adj_map()

        # Exocyclic double-bond cis/trans to O5 (e.g. (Z)-CF3-exo-glycal)
        if d in ("cis_o5", "cis", "z", "trans_o5", "trans", "e"):
            if rinfo is not None and "C1" in rinfo["roles"] and "O5" in rinfo["roles"]:
                c1_id = rinfo["roles"]["C1"]
                o5_id = rinfo["roles"]["O5"]
                p_c1 = self._nodes[c1_id]
                p_src = self._nodes[src_id]
                p_o5 = self._nodes[o5_id]
                ang_db = math.degrees(math.atan2(p_src["y"] - p_c1["y"], p_src["x"] - p_c1["x"]))
                cand_a = ang_db - 60.0
                cand_b = ang_db + 60.0
                pa = (
                    p_src["x"] + self.bond_length * math.cos(math.radians(cand_a)),
                    p_src["y"] + self.bond_length * math.sin(math.radians(cand_a)),
                )
                pb = (
                    p_src["x"] + self.bond_length * math.cos(math.radians(cand_b)),
                    p_src["y"] + self.bond_length * math.sin(math.radians(cand_b)),
                )
                da = math.hypot(pa[0] - p_o5["x"], pa[1] - p_o5["y"])
                db = math.hypot(pb[0] - p_o5["x"], pb[1] - p_o5["y"])
                want_cis = d in ("cis_o5", "cis", "z")
                ang = (cand_a if da <= db else cand_b) if want_cis else (cand_a if da > db else cand_b)
                return (ang, None)
            return (-21.0 if d in ("cis_o5", "cis", "z") else 99.0, None)

        if d == "wavy" or is_wavy:
            if rinfo is not None and rinfo["roles"].get("C1") == src_id:
                is_xflip = self._nodes[src_id]["x"] < rinfo["ring_cx"]
                return (180.0 - 37.41 if is_xflip else 37.41, None)
            return (37.41, None)

        if d == "auto":
            if rinfo is not None and rinfo["roles"].get("C1") == src_id and rinfo["is_oxo"]:
                d = "eq"
            else:
                d = "eq"

        if rinfo is not None and src_id in rinfo["ring_set"]:
            ring_order: List[str] = rinfo["ring_order"]
            k = ring_order.index(src_id)
            p_prev = self._nodes[ring_order[(k - 1) % len(ring_order)]]
            p_cur = self._nodes[src_id]
            p_next = self._nodes[ring_order[(k + 1) % len(ring_order)]]
            role_by_id = {v: r for r, v in rinfo["roles"].items()}
            role = role_by_id.get(src_id, "")
            is_xflip = self._nodes[rinfo["roles"]["C1"]]["x"] < rinfo["ring_cx"]

            if d in ("alpha", "beta"):
                if role == "C1":
                    if rinfo["kind"] == "furanose":
                        return (90.0 if d == "alpha" else -90.0, 0.94)
                    ymid_c1 = 0.5 * (p_prev["y"] + p_next["y"])
                    is_down_ax = p_cur["y"] > ymid_c1
                    if d == "alpha":
                        return (90.0, 0.94) if is_down_ax else (165.0 if is_xflip else 15.0, None)
                    return (-165.0 if is_xflip else -15.0, None) if is_down_ax else (-90.0, 0.94)
                d = "ax" if d == "alpha" else "eq"

            if d in ("ax", "axial"):
                ymid = 0.5 * (p_prev["y"] + p_next["y"])
                ax_deg = 90.0 if p_cur["y"] > ymid else -90.0
                return (ax_deg, 0.94)

            if d in ("eq", "equatorial"):
                if role == "C1":
                    if rinfo["is_oxo"]:
                        if rinfo["kind"] == "furanose":
                            return (150.0 if is_xflip else 30.0, None)
                        v1x, v1y = p_prev["x"] - p_cur["x"], p_prev["y"] - p_cur["y"]
                        v2x, v2y = p_next["x"] - p_cur["x"], p_next["y"] - p_cur["y"]
                        l1, l2 = math.hypot(v1x, v1y) or 1.0, math.hypot(v2x, v2y) or 1.0
                        bx, by = -(v1x / l1 + v2x / l2), -(v1y / l1 + v2y / l2)
                        if math.hypot(bx, by) > 1e-4:
                            return (math.degrees(math.atan2(by, bx)), None)
                        return (170.0 if is_xflip else 10.0, None)
                    ymid_c1 = 0.5 * (p_prev["y"] + p_next["y"])
                    is_yflip = p_cur["y"] < ymid_c1
                    if is_yflip:
                        return (165.0 if is_xflip else 15.0, None)
                    return (-165.0 if is_xflip else -15.0, None)
                if role == "C2":
                    return (55.0 if is_xflip else 125.0, 0.94)
                # General equatorial: parallel to next-nearest ring edge pointing outward from ring center
                p_a = self._nodes[ring_order[(k + 1) % len(ring_order)]]
                p_b = self._nodes[ring_order[(k + 2) % len(ring_order)]]
                dx, dy = p_b["x"] - p_a["x"], p_b["y"] - p_a["y"]
                ln = math.hypot(dx, dy) or 1.0
                ux, uy = dx / ln, dy / ln
                rcx, rcy = rinfo["ring_cx"], rinfo["ring_cy"]
                if math.hypot(p_cur["x"] - ux - rcx, p_cur["y"] - uy - rcy) > math.hypot(
                    p_cur["x"] + ux - rcx, p_cur["y"] + uy - rcy
                ):
                    ux, uy = -ux, -uy
                return (math.degrees(math.atan2(uy, ux)), None)

        # Generic open bisector fallback for arbitrary atoms
        p_cur = self._nodes[src_id]
        nbr_angs = [
            math.atan2(self._nodes[nb]["y"] - p_cur["y"], self._nodes[nb]["x"] - p_cur["x"])
            for nb, _ in adj.get(src_id, [])
        ]
        if not nbr_angs:
            return (0.0, None)
        if len(nbr_angs) == 1:
            return (math.degrees(nbr_angs[0]) + 180.0, None)
        s_angs = sorted(nbr_angs)
        best_gap = -1.0
        open_ang = 0.0
        for i_a in range(len(s_angs)):
            a0 = s_angs[i_a]
            a1 = s_angs[(i_a + 1) % len(s_angs)] + (2.0 * math.pi if i_a + 1 == len(s_angs) else 0.0)
            if a1 - a0 > best_gap:
                best_gap = a1 - a0
                open_ang = a0 + 0.5 * best_gap
        return (math.degrees(open_ang), None)

    def _add_node_and_bond(
        self,
        src_id: str,
        dx: float,
        dy: float,
        *,
        label: Optional[str] = None,
        element: int = 6,
        num_h: Optional[int] = None,
        order: Union[int, float, str] = 1,
        display: str = "",
        color: str = "#000000",
        label_size: float = 14.0,
        just: str = "auto",
    ) -> str:
        src = self._nodes[src_id]
        nx, ny = src["x"] + dx, src["y"] + dy
        col_hex = normalize_hex_color(color)
        nid = self._alloc_id()
        bid = self._alloc_id()

        nd: Dict[str, Any] = {
            "id": nid,
            "x": nx,
            "y": ny,
            "element": int(element),
            "charge": 0,
            "radical": 0,
            "isotope": 0,
            "num_h": num_h,
            "node_type": "Element",
            "color": col_hex,
            "label_just": "",
            "label_display": "",
            "label_spans": None,
            "label_size": float(label_size),
            "label_offset": None,
            "inner_fragment": None,
            "is_markush": False,
        }

        if label is not None and str(label).strip():
            raw_lbl = str(label).strip()
            vlen = math.hypot(dx, dy) or 1.0
            ux = dx / vlen
            if str(just).strip().lower() == "auto":
                has_rich = any(tok in raw_lbl for tok in ("^", "_", "*", "{"))
                plain_cmp = re.sub(r"[_^{}*]", "", raw_lbl)
                is_already_rev = plain_cmp in _ALREADY_REVERSED_CHEM_LABELS
                flipped_cand = raw_lbl if has_rich else flip_left_chem_label(raw_lbl)
                did_flip = flipped_cand != raw_lbl
                if ux < -0.60 or (ux < -0.35 and (is_already_rev or did_flip)):
                    eff_just = "Right"
                    raw_lbl = flipped_cand
                elif ux > 0.35:
                    eff_just = "Left"
                else:
                    # Mostly vertical / steep-downward bond (e.g. C1 ax 90°, C2 eq 125°):
                    # center single-char or primed tokens (H, R, R'); left-anchor multi-char (Nu, OR, LG, Rf) on first atom
                    stripped = plain_cmp.replace("'", "").replace("\u2032", "")
                    eff_just = "Center" if len(stripped) <= 1 else "Left"
            else:
                eff_just = str(just).strip().capitalize()

            nd["node_type"] = "GenericNickname"
            nd["element"] = 0
            nd["num_h"] = None
            nd["label_just"] = eff_just
            nd["label_spans"] = parse_workbench_text(
                raw_lbl,
                default_color=col_hex,
                default_size=float(label_size),
                auto_chem=True,
            )
            nd["label_size"] = float(label_size)
            nd["label_offset"] = _label_anchor_offset(eff_just, float(label_size))

        self._nodes[nid] = nd
        ord_str = str(int(order)) if isinstance(order, (int, float)) and float(order) in (1.0, 2.0, 3.0) else str(order)
        self._bonds.append(
            {
                "id": bid,
                "b": src_id,
                "e": nid,
                "order": ord_str,
                "display": str(display or ""),
                "double_position": "",
                "color": col_hex,
                "z": 5,
                "crossing_bonds": [],
                "is_markush": False,
            }
        )
        return nid

    def attach(
        self,
        site: str,
        group: Union[str, "Mol"],
        *,
        dir: Union[str, int, float] = "eq",
        order: Union[int, float, str] = 1,
        display: str = "",
        color: str = "black",
        length_bl: Optional[float] = None,
        label_size: float = 14.0,
        just: str = "auto",
        anchor_site: Optional[str] = None,
        bond_color: Optional[str] = None,
        preserve_sub_colors: bool = True,
    ) -> "Mol":
        """Attach a substituent, chain shorthand (-CH2-R, -CH2-CF3, -O-Ph-OH), or sub-Mol onto `site`."""
        self._record_edit(
            "attach",
            (site, group),
            {
                "dir": dir,
                "order": order,
                "display": display,
                "color": color,
                "length_bl": length_bl,
                "label_size": label_size,
                "just": just,
                "anchor_site": anchor_site,
                "bond_color": bond_color,
                "preserve_sub_colors": preserve_sub_colors,
            },
        )
        src_id = self._resolve_site_id(site)
        is_wavy = str(dir).strip().lower() == "wavy" or str(display).strip().lower() == "wavy"
        eff_disp = "Wavy" if is_wavy and not display else str(display or "")
        ang_deg, default_len = self._resolve_attach_angle(src_id, dir, is_wavy=is_wavy)
        bl_mult = float(length_bl) if length_bl is not None else (default_len if default_len is not None else 1.0)
        bl = self.bond_length * bl_mult
        col_hex = normalize_hex_color(color)
        eff_bond_col = normalize_hex_color(bond_color) if bond_color else col_hex

        # Case 1: Attach another Mol object
        if isinstance(group, Mol):
            sub = group.clone()
            anc_id = sub._resolve_site_id(anchor_site) if anchor_site else next(iter(sub._nodes.keys()))
            src = self._nodes[src_id]
            target_x = src["x"] + bl * math.cos(math.radians(ang_deg))
            target_y = src["y"] + bl * math.sin(math.radians(ang_deg))
            ax, ay = sub._nodes[anc_id]["x"], sub._nodes[anc_id]["y"]
            sub._translate(target_x - ax, target_y - ay)
            sub_has_custom_colors = any(
                normalize_hex_color(nd.get("color", "#000000")) != "#000000" for nd in sub._nodes.values()
            ) or any(
                normalize_hex_color(bd.get("color", "#000000")) != "#000000" for bd in sub._bonds
            )
            if color != "black" and (not preserve_sub_colors or not sub_has_custom_colors):
                sub.recolor(col_hex)
            id_map: Dict[str, str] = {}
            for old_nid, nd in sub._nodes.items():
                new_nid = self._alloc_id()
                id_map[old_nid] = new_nid
                nd["id"] = new_nid
                self._nodes[new_nid] = nd
            for bd in sub._bonds:
                bd["id"] = self._alloc_id()
                bd["b"] = id_map[bd["b"]]
                bd["e"] = id_map[bd["e"]]
                self._bonds.append(bd)
            self._decorations.extend(sub._decorations)
            self._bonds.append(
                {
                    "id": self._alloc_id(),
                    "b": src_id,
                    "e": id_map[anc_id],
                    "order": str(order),
                    "display": eff_disp,
                    "double_position": "",
                    "color": eff_bond_col,
                    "z": 5,
                    "crossing_bonds": [],
                    "is_markush": False,
                }
            )
            return self

        grp = str(group or "").strip()
        # Interpret leading '=' or '#' naturally as genuine double/triple bonds (e.g. c1='=O', c1='=CH2')
        if str(order) in ("1", "1.0"):
            if grp.startswith("="):
                order = 2
                grp = grp[1:].strip()
                if grp.upper() == "CH2":
                    grp = ""
                if str(dir).strip().lower() in ("auto", "eq", "equatorial"):
                    rinfo_db = self._detect_sugar_ring()
                    if rinfo_db is not None and src_id in rinfo_db["ring_set"]:
                        uv_ext = self._widest_exterior_dir(src_id)
                        ang_deg = math.degrees(math.atan2(uv_ext[1], uv_ext[0]))
            elif grp.startswith("#"):
                order = 3
                grp = grp[1:].strip()
        if not grp:
            # Bare skeletal bond (e.g. methyl, or =CH2 when order=2)
            self._add_node_and_bond(
                src_id,
                bl * math.cos(math.radians(ang_deg)),
                bl * math.sin(math.radians(ang_deg)),
                label=None,
                order=order,
                display=eff_disp,
                color=col_hex,
                label_size=label_size,
                just=just,
            )
            return self
        if str(order) in ("2", "2.0") and grp in ("O", "S"):
            self._add_node_and_bond(
                src_id,
                bl * math.cos(math.radians(ang_deg)),
                bl * math.sin(math.radians(ang_deg)),
                label=None,
                element=8 if grp == "O" else 16,
                num_h=0,
                order=2,
                display=eff_disp,
                color=col_hex,
                label_size=label_size,
                just=just,
            )
            return self

        # Case 2: 2-bond -CH2-<X> zigzag shorthand (e.g. -CH2-R, CH2R, -CH2-CF3, CH2CF3)
        m_ch2 = _CH2_CHAIN_RE.match(grp)
        if m_ch2 and str(order) == "1":
            tail_lbl = m_ch2.group(1).strip()
            c_mid = self._add_node_and_bond(
                src_id,
                bl * math.cos(math.radians(ang_deg)),
                bl * math.sin(math.radians(ang_deg)),
                label=None,
                order=1,
                display=eff_disp,
                color=col_hex,
                label_size=label_size,
            )
            # Clean textbook zigzag: from right-up (-15° / -10°) bend down-right (+35° / +38°)
            if -60.0 <= ang_deg <= 10.0:
                ang2 = 38.0 if ang_deg >= -12.0 else 35.0
            elif 170.0 <= abs(ang_deg) <= 180.0 or ang_deg <= -120.0:
                ang2 = 145.0
            else:
                ang2 = ang_deg + 60.0
            self._add_node_and_bond(
                c_mid,
                self.bond_length * math.cos(math.radians(ang2)),
                self.bond_length * math.sin(math.radians(ang2)),
                label=tail_lbl,
                order=1,
                color=col_hex,
                label_size=label_size,
                just=just,
            )
            return self

        # Case 3: -O-Ph-<Y> / -O-p-Ph-<Y> phenolic aryl ether (e.g. Compain's -O-Ph-OH!)
        m_oph = _O_PARA_PH_RE.match(grp)
        if m_oph and str(order) == "1":
            para_sub = (m_oph.group(1) or "").strip()
            o_len = self.bond_length * (length_bl if length_bl is not None else 0.92)
            o_id = self._add_node_and_bond(
                src_id,
                o_len * math.cos(math.radians(ang_deg)),
                o_len * math.sin(math.radians(ang_deg)),
                label=None,
                element=8,
                num_h=0,
                order=1,
                display=eff_disp,
                color=col_hex,
                label_size=label_size,
            )
            # 120° ether bend down-right (+30°) into vertical para-substituted phenyl ring
            bend_deg = 30.0 if abs(ang_deg - 90.0) < 35.0 else (ang_deg + 60.0)
            bl_r = self.bond_length
            v0 = self._add_node_and_bond(
                o_id,
                bl_r * math.cos(math.radians(bend_deg)),
                bl_r * math.sin(math.radians(bend_deg)),
                label=None,
                element=6,
                order=1,
                color=col_hex,
            )
            # Regular vertical hexagon starting at top-left v0 with exact 120° angles to O-v0 (+30°)
            # Edges: -30° (to top), +30° (to top-right), +90° (to bot-right=para), +150° (to bot), -150° (to bot-left), -90° (close to v0)
            edge_degs = [bend_deg - 60.0, bend_deg, bend_deg + 60.0, bend_deg + 120.0, bend_deg + 180.0]
            ring_ids = [v0]
            curr = v0
            for ed in edge_degs:
                nxt = self._add_node_and_bond(
                    curr,
                    bl_r * math.cos(math.radians(ed)),
                    bl_r * math.sin(math.radians(ed)),
                    label=None,
                    element=6,
                    order=1,
                    color=col_hex,
                )
                ring_ids.append(nxt)
                curr = nxt
            # Close hexagon bond (v5 -> v0)
            close_bid = self._alloc_id()
            self._bonds.append(
                {
                    "id": close_bid,
                    "b": ring_ids[5],
                    "e": ring_ids[0],
                    "order": "1",
                    "display": "",
                    "double_position": "",
                    "color": col_hex,
                    "z": 5,
                    "crossing_bonds": [],
                    "is_markush": False,
                }
            )
            # Set alternating Kekule double bonds strictly inside the ring
            rcx = sum(self._nodes[i]["x"] for i in ring_ids) / 6.0
            rcy = sum(self._nodes[i]["y"] for i in ring_ids) / 6.0
            dbl_pairs = {
                frozenset((ring_ids[0], ring_ids[1])),
                frozenset((ring_ids[2], ring_ids[3])),
                frozenset((ring_ids[4], ring_ids[5])),
            }
            for bd in self._bonds:
                if frozenset((bd["b"], bd["e"])) in dbl_pairs:
                    bd["order"] = "2"
                    pb = (self._nodes[bd["b"]]["x"], self._nodes[bd["b"]]["y"])
                    pe = (self._nodes[bd["e"]]["x"], self._nodes[bd["e"]]["y"])
                    bd["double_position"] = _ring_double_pos(pb, pe, (rcx, rcy))
            # Attach optional para substituent (e.g. OH) along collinear bisector
            if para_sub:
                self._add_node_and_bond(
                    ring_ids[3],
                    bl_r * math.cos(math.radians(bend_deg)),
                    bl_r * math.sin(math.radians(bend_deg)),
                    label=para_sub,
                    order=1,
                    color=col_hex,
                    label_size=label_size,
                    just="Left",
                )
            return self

        # Case 4: General -O-<X> 2-bond ether chain
        m_os = _O_SIMPLE_RE.match(grp)
        if m_os and str(order) == "1":
            tail_o = m_os.group(1).strip()
            o_id = self._add_node_and_bond(
                src_id,
                bl * math.cos(math.radians(ang_deg)),
                bl * math.sin(math.radians(ang_deg)),
                label=None,
                element=8,
                num_h=0,
                order=1,
                display=eff_disp,
                color=col_hex,
                label_size=label_size,
            )
            ang2 = ang_deg + (60.0 if ang_deg <= 30.0 else -60.0)
            self._add_node_and_bond(
                o_id,
                self.bond_length * math.cos(math.radians(ang2)),
                self.bond_length * math.sin(math.radians(ang2)),
                label=tail_o,
                order=1,
                color=col_hex,
                label_size=label_size,
                just=just,
            )
            return self

        # Case 5: Single terminal group label (H, R', Nu, Me, OR, OH, CF3, OABz, BzO, Rf, LG, etc.)
        self._add_node_and_bond(
            src_id,
            bl * math.cos(math.radians(ang_deg)),
            bl * math.sin(math.radians(ang_deg)),
            label=grp,
            order=order,
            display=eff_disp,
            color=col_hex,
            label_size=label_size,
            just=just,
        )
        return self

    def set_label(
        self,
        site_or_text: str,
        new_text: str,
        *,
        color: Optional[str] = None,
        just: Optional[str] = None,
        size: Optional[float] = None,
        all_matches: bool = False,
    ) -> "Mol":
        """Edit or format an existing atom/substituent label (supporting R^1, CF_3, R_f, etc.)."""
        query = str(site_or_text or "").strip()
        targets: List[str] = []

        # 1. Exact label text match across labeled nodes (supporting plain 'R3' or markup 'R^3')
        query_plain = re.sub(r"[_^{}*]", "", query)
        for nid, nd in self._nodes.items():
            ptxt = _plain_text_of_spans(nd.get("label_spans"))
            if ptxt and (ptxt == query or ptxt == query_plain):
                targets.append(nid)
                if not all_matches:
                    break

        # 2. Otherwise resolve as site id; if unlabeled ring atom with 1 exocyclic terminal substituent, relabel that substituent
        if not targets:
            nid = self._resolve_site_id(query)
            rinfo = self._detect_sugar_ring()
            if rinfo is not None and nid in rinfo["ring_set"] and not self._nodes[nid].get("label_spans"):
                adj = self._adj_map()
                exo_nbs = [nb for nb, _ in adj.get(nid, []) if nb not in rinfo["ring_set"]]
                if len(exo_nbs) == 1:
                    nid = exo_nbs[0]
            targets = [nid]

        for nid in targets:
            nd = self._nodes[nid]
            col_hex = normalize_hex_color(color) if color is not None else nd["color"]
            sz = float(size) if size is not None else float(nd.get("label_size", self.label_size))
            eff_just = str(just).strip().capitalize() if just else (nd.get("label_just") or "Left")
            nd["node_type"] = "GenericNickname"
            nd["element"] = 0
            nd["charge"] = 0
            nd["radical"] = 0
            nd["num_h"] = None
            nd["inner_fragment"] = None
            nd["color"] = col_hex
            # Clear stale radical/charge symbol decorations attached to the replaced node
            if self._decorations:
                nx_old, ny_old = float(nd.get("x", 0.0)), float(nd.get("y", 0.0))
                sym_r = max(12.0, 0.72 * float(self.bond_length or 25.2))
                self._decorations = [
                    d for d in self._decorations
                    if not (
                        d.get("kind") == "symbol"
                        and math.hypot(float(d.get("x", 0.0)) - nx_old, float(d.get("y", 0.0)) - ny_old) <= sym_r
                    )
                ]
            nd["label_just"] = eff_just
            nd["label_size"] = sz
            nd["label_spans"] = parse_workbench_text(
                str(new_text),
                default_color=col_hex,
                default_size=sz,
                auto_chem=True,
            )
            nd["label_offset"] = _label_anchor_offset(eff_just, sz)
            if just is None:
                self._auto_orient_node_label(nid)
        self._record_edit(
            "set_label",
            (site_or_text, new_text),
            {"color": color, "just": just, "size": size, "all_matches": all_matches},
        )
        return self

    def set_label_just(
        self,
        site_or_text: str,
        justification: str,
        *,
        auto_flip_text: bool = True,
        all_matches: bool = False,
    ) -> "Mol":
        """Change label justification ('Left'|'Right'|'Center'|'Auto') on any atom/substituent without altering bond geometry."""
        raw_j = str(justification or "").strip().lower()
        just_map = {"left": "Left", "right": "Right", "center": "Center", "auto": "Auto"}
        if raw_j not in just_map:
            raise ValueError(f"Unsupported justification {justification!r}; expected Left, Right, Center, or Auto.")
        eff_just = just_map[raw_j]

        query = str(site_or_text or "").strip()
        targets: List[str] = []
        if query in self._nodes:
            targets = [query]
        else:
            query_plain = re.sub(r"[_^{}*]", "", query)
            for nid, nd in self._nodes.items():
                ptxt = _plain_text_of_spans(nd.get("label_spans"))
                if ptxt and (ptxt == query or ptxt == query_plain):
                    targets.append(nid)
                    if not all_matches:
                        break
        if not targets:
            nid = self._resolve_site_id(query)
            rinfo = self._detect_sugar_ring()
            if rinfo is not None and nid in rinfo["ring_set"] and not self._nodes[nid].get("label_spans"):
                adj = self._adj_map()
                exo_nbs = [nb for nb, _ in adj.get(nid, []) if nb not in rinfo["ring_set"]]
                if len(exo_nbs) == 1:
                    nid = exo_nbs[0]
            targets = [nid]

        for nid in targets:
            nd = self._nodes[nid]
            sz = float(nd.get("label_size", self.label_size))
            nd["label_just"] = "" if eff_just == "Auto" else eff_just
            if nd.get("label_spans"):
                if eff_just in ("Left", "Right", "Center"):
                    nd["label_offset"] = _label_anchor_offset(eff_just, sz)
                if auto_flip_text and eff_just in ("Left", "Right"):
                    ptxt = _plain_text_of_spans(nd["label_spans"])
                    if ptxt:
                        flipped = flip_left_chem_label(ptxt) if eff_just == "Right" else _unflip_right_chem_label(ptxt)
                        if flipped != ptxt:
                            nd["label_spans"] = parse_workbench_text(
                                flipped,
                                default_color=nd["color"],
                                default_size=sz,
                                auto_chem=True,
                            )
        self._record_edit(
            "set_label_just",
            (site_or_text, eff_just),
            {"auto_flip_text": bool(auto_flip_text), "all_matches": bool(all_matches)},
        )
        return self

    def swap_substituents(
        self,
        sub_a: str,
        sub_b: str,
        *,
        center: Optional[str] = None,
    ) -> "Mol":
        """Swap the spatial bond directions of two acyclic single-bonded substituents attached to the same center atom.

        Rotates each substituent subtree (plus any cap/symbol decorations anchored on its atoms) cleanly
        around the shared center atom while preserving exact bond lengths, internal angles, and chemical
        connectivity, and refreshes terminal label orientation automatically.
        """
        nid_a = self._resolve_site_id(str(sub_a))
        nid_b = self._resolve_site_id(str(sub_b))
        if nid_a == nid_b:
            return self
        adj = self._adj_map()
        if center is not None:
            cid = self._resolve_site_id(str(center))
        else:
            nbs_a = {nb for nb, _ in adj.get(nid_a, [])}
            nbs_b = {nb for nb, _ in adj.get(nid_b, [])}
            common = [n for n in nbs_a & nbs_b if n in self._nodes]
            if not common:
                raise ValueError(
                    f"Substituents '{sub_a}' ({nid_a}) and '{sub_b}' ({nid_b}) do not share a common parent atom."
                )
            cid = common[0]

        sub_set_a = collect_attached_subtree(self._nodes, self._bonds, cid, nid_a)
        sub_set_b = collect_attached_subtree(self._nodes, self._bonds, cid, nid_b)
        if not sub_set_a or not sub_set_b:
            raise ValueError(
                f"Cannot swap cyclic/ring bonds around center atom '{cid}'; both branches must be acyclic substituents."
            )
        if sub_set_a & sub_set_b:
            raise ValueError(f"Subtrees for '{sub_a}' and '{sub_b}' share a ring and cannot be swapped.")

        cx_p, cy_p = float(self._nodes[cid]["x"]), float(self._nodes[cid]["y"])
        ang_a = math.atan2(float(self._nodes[nid_a]["y"]) - cy_p, float(self._nodes[nid_a]["x"]) - cx_p)
        ang_b = math.atan2(float(self._nodes[nid_b]["y"]) - cy_p, float(self._nodes[nid_b]["x"]) - cx_p)

        def _collect_decos_for(nids: Set[str]) -> List[Dict[str, Any]]:
            # Match cap_shape / symbol decorations whose center lies near any atom in nids
            picked: List[Dict[str, Any]] = []
            max_r = max(16.0, 0.85 * float(self.bond_length or _DEFAULT_BL))
            for dec in self._decorations:
                if dec.get("kind") not in ("cap_shape", "symbol"):
                    continue
                dx_d, dy_d = float(dec.get("x", 0.0)), float(dec.get("y", 0.0))
                # Pick nearest atom in the entire molecule; assign decoration if its nearest atom is in nids
                best_n = min(
                    self._nodes.keys(),
                    key=lambda k: math.hypot(float(self._nodes[k]["x"]) - dx_d, float(self._nodes[k]["y"]) - dy_d),
                )
                if best_n in nids:
                    d_min = math.hypot(float(self._nodes[best_n]["x"]) - dx_d, float(self._nodes[best_n]["y"]) - dy_d)
                    if d_min <= max_r:
                        picked.append(dec)
            return picked

        decos_a = _collect_decos_for(sub_set_a)
        decos_b = _collect_decos_for(sub_set_b)

        def _rot_branch(nids: Set[str], decos: List[Dict[str, Any]], d_rad: float) -> None:
            ca, sa = math.cos(d_rad), math.sin(d_rad)
            for n_i in nids:
                nd = self._nodes[n_i]
                rx, ry = float(nd["x"]) - cx_p, float(nd["y"]) - cy_p
                nd["x"] = cx_p + rx * ca - ry * sa
                nd["y"] = cy_p + rx * sa + ry * ca
            for dec in decos:
                rx, ry = float(dec["x"]) - cx_p, float(dec["y"]) - cy_p
                dec["x"] = cx_p + rx * ca - ry * sa
                dec["y"] = cy_p + rx * sa + ry * ca
                if "x2" in dec and "y2" in dec:
                    rx2, ry2 = float(dec["x2"]) - cx_p, float(dec["y2"]) - cy_p
                    dec["x2"] = cx_p + rx2 * ca - ry2 * sa
                    dec["y2"] = cy_p + rx2 * sa + ry2 * ca

        _rot_branch(sub_set_a, decos_a, ang_b - ang_a)
        _rot_branch(sub_set_b, decos_b, ang_a - ang_b)

        # Refresh auto label orientation on moved labeled atoms
        for n_i in sub_set_a | sub_set_b:
            if self._nodes[n_i].get("label_spans"):
                self._auto_orient_node_label(n_i)
        self._stamp_recipe = None
        self._record_edit("swap_substituents", (sub_a, sub_b), {"center": center})
        return self

    def swap_group(
        self,
        old_group: str,
        new_group: str,
        *,
        sites: Optional[Sequence[str]] = None,
        color: Optional[str] = None,
    ) -> int:
        """Replace matching substituent labels (e.g. 'OBn' -> 'OAc' or 'OH') in place while preserving bond geometry & left/right orientation."""
        old_clean = str(old_group or "").strip()
        new_clean = str(new_group or "").strip()
        if not old_clean or not new_clean:
            raise ValueError("Mol.swap_group requires non-empty old_group and new_group.")
        old_plain = re.sub(r"[_^{}*]", "", old_clean)
        old_variants = {
            old_plain,
            flip_left_chem_label(old_plain),
            _unflip_right_chem_label(old_plain),
        }
        want_plain_oh = old_plain in ("OH", "HO")
        new_is_plain_oh = re.sub(r"[_^{}*]", "", new_clean) in ("OH", "HO")

        allowed_nids: Optional[Set[str]] = None
        if sites is not None:
            allowed_nids = set()
            rinfo = self._detect_sugar_ring()
            adj_s = self._adj_map()
            for s in sites:
                nid = self._resolve_site_id(str(s))
                allowed_nids.add(nid)
                if rinfo is not None and nid in rinfo["ring_set"]:
                    for nb, _ in adj_s.get(nid, []):
                        if nb not in rinfo["ring_set"]:
                            allowed_nids.add(nb)

        adj = self._adj_map()
        replaced = 0
        for nid, nd in self._nodes.items():
            if allowed_nids is not None and nid not in allowed_nids:
                continue
            if nd.get("is_markush"):
                continue
            ptxt = _plain_text_of_spans(nd.get("label_spans"))
            is_free_oh = (
                want_plain_oh
                and not ptxt
                and int(nd.get("element", 6)) == 8
                and int(nd.get("charge", 0) or 0) == 0
                and len(adj.get(nid, [])) == 1
                and str(adj[nid][0][1].get("order", "1")) in ("1", "1.0")
            )
            if not (is_free_oh or (ptxt and ptxt in old_variants)):
                continue

            sz = float(nd.get("label_size", self.label_size))
            col_hex = normalize_hex_color(color) if color is not None else nd["color"]
            cur_just = str(nd.get("label_just") or "").strip().capitalize()
            if cur_just not in ("Left", "Right", "Center"):
                nbs = adj.get(nid, [])
                if nbs:
                    p_nd = self._nodes[nbs[0][0]]
                    cur_just = "Right" if nd["x"] < p_nd["x"] - 1.5 else "Left"
                else:
                    cur_just = "Left"

            if new_is_plain_oh:
                nd["node_type"] = "Element"
                nd["element"] = 8
                nd["num_h"] = 1
                nd["inner_fragment"] = None
                nd["label_spans"] = None
                nd["label_offset"] = None
                nd["label_just"] = cur_just
                nd["color"] = col_hex
            else:
                has_rich = any(tok in new_clean for tok in ("^", "_", "*", "{"))
                disp_txt = new_clean if has_rich else (flip_left_chem_label(new_clean) if cur_just == "Right" else new_clean)
                nd["node_type"] = "GenericNickname"
                nd["element"] = 0
                nd["num_h"] = None
                nd["inner_fragment"] = None
                nd["color"] = col_hex
                nd["label_just"] = cur_just
                nd["label_size"] = sz
                nd["label_spans"] = parse_workbench_text(
                    disp_txt,
                    default_color=col_hex,
                    default_size=sz,
                    auto_chem=True,
                )
                nd["label_offset"] = _label_anchor_offset(cur_just, sz)
            replaced += 1

        self._record_edit(
            "swap_group",
            (old_group, new_group),
            {"sites": list(sites) if sites is not None else None, "color": color},
        )
        return replaced

    def _apply_recolor(self, color: str, *, sites: Optional[Sequence[str]] = None) -> "Mol":
        col_hex = normalize_hex_color(color)
        if sites is None:
            for nd in self._nodes.values():
                nd["color"] = col_hex
                if nd.get("label_spans"):
                    nd["label_spans"] = [sp.with_color(col_hex) for sp in nd["label_spans"]]
            for bd in self._bonds:
                bd["color"] = col_hex
            for dec in self._decorations:
                if dec.get("kind") != "highlight":
                    dec["color"] = col_hex
            return self

        target_ids = {self._resolve_site_id(s) for s in sites}
        for nid in target_ids:
            nd = self._nodes[nid]
            nd["color"] = col_hex
            if nd.get("label_spans"):
                nd["label_spans"] = [sp.with_color(col_hex) for sp in nd["label_spans"]]
        for bd in self._bonds:
            if bd["b"] in target_ids or bd["e"] in target_ids:
                bd["color"] = col_hex
        return self

    def recolor(self, color: str, *, sites: Optional[Sequence[str]] = None) -> "Mol":
        """Recolor entire molecule or selected sites & their incident bonds."""
        self._record_edit("recolor", (color,), {"sites": list(sites) if sites is not None else None})
        return self._apply_recolor(color, sites=sites)

    def dim(self, color: str = "#808080") -> "Mol":
        """Fluent shorthand for dimming failed / N.D. target molecules."""
        col_hex = normalize_hex_color(color)
        self._record_edit("dim", (col_hex,), {})
        return self._apply_recolor(col_hex, sites=None)

    def tint_skeleton(
        self,
        color: str = "#808080",
        *,
        keep_sites: Optional[Sequence[str]] = None,
        highlight_bonds: Optional[Sequence[Tuple[str, str]]] = None,
        highlight_color: Optional[str] = None,
    ) -> "Mol":
        """Tint the molecule skeleton uniformly while preserving selected sites or highlighting newly formed bonds."""
        col_hex = normalize_hex_color(color)
        self._record_edit(
            "tint_skeleton",
            (col_hex,),
            {
                "keep_sites": list(keep_sites) if keep_sites is not None else None,
                "highlight_bonds": [list(p) for p in highlight_bonds] if highlight_bonds is not None else None,
                "highlight_color": highlight_color,
            },
        )
        keep_ids: Set[str] = set()
        if keep_sites:
            for s in keep_sites:
                try:
                    keep_ids.add(self._resolve_site_id(str(s)))
                except Exception:
                    pass
        hl_pairs: Set[Tuple[str, str]] = set()
        if highlight_bonds:
            for pair in highlight_bonds:
                if len(pair) >= 2:
                    try:
                        u = self._resolve_site_id(str(pair[0]))
                        v = self._resolve_site_id(str(pair[1]))
                        hl_pairs.add((u, v))
                        hl_pairs.add((v, u))
                    except Exception:
                        pass
        hl_hex = normalize_hex_color(highlight_color) if highlight_color else None
        for nid, nd in self._nodes.items():
            if nid in keep_ids:
                continue
            nd["color"] = col_hex
            if nd.get("label_spans"):
                nd["label_spans"] = [sp.with_color(col_hex) for sp in nd["label_spans"]]
        for bd in self._bonds:
            pair = (bd["b"], bd["e"])
            if pair in hl_pairs:
                if hl_hex:
                    bd["color"] = hl_hex
                continue
            if bd["b"] in keep_ids and bd["e"] in keep_ids:
                continue
            bd["color"] = col_hex
        for dec in self._decorations:
            if dec.get("kind") not in ("highlight", "highlight_poly", "highlight_ring", "cap_shape"):
                dec["color"] = col_hex
        return self

    def highlight(
        self,
        sites: Optional[Union[str, Sequence[str]]] = None,
        *,
        bonds: Optional[Sequence[Tuple[str, str]]] = None,
        ring: Optional[Sequence[str]] = None,
        mode: str = "auto",
        color: str = "blue",
        opacity: float = 0.30,
        radius_bl: float = 0.44,
        width_bl: float = 0.50,
        stroke: Optional[str] = None,
        line_width: float = 1.4,
        dashed: bool = False,
        label: Optional[str] = None,
        label_color: Optional[str] = None,
        label_size: Optional[float] = None,
    ) -> "Mol":
        """Highlight atoms, bonds, curved fragment paths (capsule/cloud), or rings natively on Workbench Mol."""
        self._record_edit(
            "highlight",
            (sites,),
            {
                "bonds": [list(p) for p in bonds] if bonds is not None else None,
                "ring": list(ring) if ring is not None else None,
                "mode": mode,
                "color": color,
                "opacity": opacity,
                "radius_bl": radius_bl,
                "width_bl": width_bl,
                "stroke": stroke,
                "line_width": line_width,
                "dashed": dashed,
                "label": label,
                "label_color": label_color,
                "label_size": label_size,
            },
        )
        hl_col = resolve_highlight_hex(color)
        st_col = normalize_hex_color(stroke) if stroke else None
        op_v = max(0.05, min(1.0, float(opacity)))
        m_low = str(mode or "auto").strip().lower().replace("-", "_")

        def _make_capsule_poly(p1: Tuple[float, float], p2: Tuple[float, float], half_w: float) -> List[Tuple[float, float]]:
            dx_c, dy_c = p2[0] - p1[0], p2[1] - p1[1]
            L_c = math.hypot(dx_c, dy_c)
            if L_c < 1e-4:
                return [(p1[0] + half_w * math.cos(2 * math.pi * k / 20), p1[1] + half_w * math.sin(2 * math.pi * k / 20)) for k in range(20)]
            base_ang = math.atan2(dy_c, dx_c)
            pts_c: List[Tuple[float, float]] = []
            # Semicircle around p2 (from -90 deg to +90 deg relative to p1->p2)
            n_arc = 10
            for k in range(n_arc + 1):
                a = base_ang - 0.5 * math.pi + math.pi * (k / float(n_arc))
                pts_c.append((p2[0] + half_w * math.cos(a), p2[1] + half_w * math.sin(a)))
            # Semicircle around p1 (from +90 deg to +270 deg)
            for k in range(n_arc + 1):
                a = base_ang + 0.5 * math.pi + math.pi * (k / float(n_arc))
                pts_c.append((p1[0] + half_w * math.cos(a), p1[1] + half_w * math.sin(a)))
            return pts_c

        # 1. Explicit ring polygon fill (with optional ring-size center badge e.g. '6+1', '14')
        if ring is not None or m_low in ("ring_fill", "polygon", "poly"):
            raw_ring = list(ring) if ring is not None else ([sites] if isinstance(sites, str) else list(sites or ()))
            r_ids = [self._resolve_site_id(str(s)) for s in raw_ring]
            if len(r_ids) >= 3:
                cx_r = sum(self._nodes[nid]["x"] for nid in r_ids) / float(len(r_ids))
                cy_r = sum(self._nodes[nid]["y"] for nid in r_ids) / float(len(r_ids))
                ordered = sorted(
                    r_ids,
                    key=lambda nid: math.atan2(self._nodes[nid]["y"] - cy_r, self._nodes[nid]["x"] - cx_r),
                )
                expand = 0.08 * self.bond_length
                pts_r: List[Tuple[float, float]] = []
                for nid in ordered:
                    nx_r, ny_r = self._nodes[nid]["x"], self._nodes[nid]["y"]
                    vx, vy = nx_r - cx_r, ny_r - cy_r
                    vl = math.hypot(vx, vy) or 1.0
                    pts_r.append((nx_r + (vx / vl) * expand, ny_r + (vy / vl) * expand))
                self._decorations.append(
                    {
                        "kind": "highlight_poly",
                        "points": pts_r,
                        "color": hl_col,
                        "opacity": op_v,
                        "stroke": st_col,
                        "line_width": float(line_width),
                    }
                )
                if label and str(label).strip():
                    lsz = float(label_size if label_size is not None else max(9.5, self.label_size - 3.0))
                    lcol = normalize_hex_color(label_color) if label_color else "#0F172A"
                    self._decorations.append(
                        {
                            "kind": "text_symbol",
                            "subtype": "ring_label",
                            "x": cx_r,
                            "y": cy_r + 0.34 * lsz,
                            "text": str(label).strip(),
                            "just": "Center",
                            "size": lsz,
                            "bold": True,
                            "color": lcol,
                        }
                    )
            return self

        # 2. Bond / multi-bond capsule envelope
        pair_list: List[Tuple[str, str]] = []
        if bonds:
            for bp in bonds:
                if len(bp) >= 2:
                    pair_list.append((self._resolve_site_id(str(bp[0])), self._resolve_site_id(str(bp[1]))))
        site_list = [sites] if isinstance(sites, str) else list(sites or ())
        resolved_sites = [self._resolve_site_id(str(s)) for s in site_list]

        if m_low in ("capsule", "bond_capsule", "cloud", "ribbon") or (pair_list and m_low == "auto"):
            hw = 0.5 * float(width_bl) * self.bond_length
            if not pair_list and len(resolved_sites) >= 2:
                # Build bond segments among resolved_sites (or sequential pairs if no direct bond)
                site_set = set(resolved_sites)
                for bd in self._bonds:
                    if bd["b"] in site_set and bd["e"] in site_set:
                        pair_list.append((bd["b"], bd["e"]))
                if not pair_list:
                    for i_s in range(len(resolved_sites) - 1):
                        pair_list.append((resolved_sites[i_s], resolved_sites[i_s + 1]))
            for u_id, v_id in pair_list:
                p1 = (self._nodes[u_id]["x"], self._nodes[u_id]["y"])
                p2 = (self._nodes[v_id]["x"], self._nodes[v_id]["y"])
                self._decorations.append(
                    {
                        "kind": "highlight_poly",
                        "points": _make_capsule_poly(p1, p2, hw),
                        "color": hl_col,
                        "opacity": op_v,
                        "stroke": st_col,
                        "line_width": float(line_width),
                    }
                )
            if not pair_list and len(resolved_sites) == 1:
                nd0 = self._nodes[resolved_sites[0]]
                self._decorations.append(
                    {
                        "kind": "highlight",
                        "x": nd0["x"],
                        "y": nd0["y"],
                        "radius": float(radius_bl) * self.bond_length,
                        "color": hl_col,
                        "opacity": op_v,
                    }
                )
            return self

        # 3. Single-atom hollow ring or soft translucent halo
        r_px = float(radius_bl) * self.bond_length
        for nid in resolved_sites:
            nd = self._nodes[nid]
            if m_low in ("ring", "atom_ring", "outline", "circle_outline"):
                ring_col = st_col or normalize_hex_color(color)
                self._decorations.append(
                    {
                        "kind": "highlight_ring",
                        "x": nd["x"],
                        "y": nd["y"],
                        "radius": r_px,
                        "color": ring_col,
                        "line_width": float(line_width),
                        "dashed": bool(dashed),
                    }
                )
            else:
                hl_dec: Dict[str, Any] = {
                    "kind": "highlight",
                    "x": nd["x"],
                    "y": nd["y"],
                    "radius": r_px,
                    "color": hl_col,
                    "opacity": op_v,
                }
                if st_col:
                    hl_dec["stroke"] = st_col
                    hl_dec["line_width"] = float(line_width)
                    hl_dec["dashed"] = bool(dashed)
                self._decorations.append(hl_dec)
        return self

    def cap(
        self,
        site: str,
        label: str = "",
        *,
        shape: str = "sphere",
        dir: Union[str, int, float] = "auto",
        length_bl: float = 1.08,
        display: str = "",
        bond_color: Optional[str] = None,
        color: Optional[str] = None,
        border: Optional[str] = None,
        line_width: float = 1.15,
        radius: Optional[float] = None,
        width: Optional[float] = None,
        height: Optional[float] = None,
        label_color: str = "black",
        label_size: Optional[float] = None,
        label_bold: bool = True,
        flip_c6: bool = False,
        replace_end_id: Optional[str] = None,
    ) -> "Mol":
        """Seamlessly cap a covalent bond endpoint with a 3D shaded sphere, resin bead, capsule, or geometric placeholder."""
        self._record_edit(
            "cap",
            (site, label),
            {
                "shape": shape,
                "dir": dir,
                "length_bl": length_bl,
                "display": display,
                "bond_color": bond_color,
                "color": color,
                "border": border,
                "line_width": line_width,
                "radius": radius,
                "width": width,
                "height": height,
                "label_color": label_color,
                "label_size": label_size,
                "label_bold": label_bold,
                "flip_c6": flip_c6,
            },
        )
        src_id = self._resolve_site_id(site)
        if flip_c6:
            # Flip exocyclic C6 outward away from bulky C4 substituents on pyranose chairs
            c5_id = self._role_ids.get("C5")
            c6_id = self._role_ids.get("C6")
            if c5_id in self._nodes and c6_id in self._nodes:
                c5_x = self._nodes[c5_id]["x"]
                # Mirror C6 and its terminal subtree across vertical line through C5
                adj_c6 = self._adj_map()
                sub_c6: Set[str] = set()
                q_c6 = [c6_id]
                while q_c6:
                    cur_c6 = q_c6.pop(0)
                    if cur_c6 in sub_c6 or cur_c6 == c5_id:
                        continue
                    sub_c6.add(cur_c6)
                    for nb_c6, _ in adj_c6.get(cur_c6, []):
                        if nb_c6 != c5_id and nb_c6 not in sub_c6:
                            q_c6.append(nb_c6)
                for sid_c6 in sub_c6:
                    nd_c6 = self._nodes[sid_c6]
                    nd_c6["x"] = 2.0 * c5_x - nd_c6["x"]
                    lj_c6 = str(nd_c6.get("label_just") or "")
                    if lj_c6 == "Left":
                        nd_c6["label_just"] = "Right"
                    elif lj_c6 == "Right":
                        nd_c6["label_just"] = "Left"

        sh_k = str(shape or "sphere").strip().lower().replace("-", "_")
        if sh_k == "pill":
            sh_k = "capsule"
        elif sh_k in ("flat", "flat_circle", "solid_circle", "dot", "disc", "disk"):
            sh_k = "circle"
        if color is None:
            eff_col = "#CBD5E1" if sh_k == "resin" else "#E6D5F7"
        else:
            eff_col = normalize_hex_color(color)
        eff_border = normalize_hex_color(border) if border else ("#475569" if sh_k == "resin" else None)
        b_col = normalize_hex_color(bond_color) if bond_color else "#000000"
        eff_disp = str(display or "").strip()
        disp_map_cap = {
            "wedge": "WedgeBegin",
            "hash": "WedgedHashBegin",
            "dashed": "Dash",
            "wavy": "Wavy",
            "bold": "Bold",
            "solid": "",
            "plain": "",
        }
        eff_disp = disp_map_cap.get(eff_disp.lower(), eff_disp)

        lbl_str = str(label or "").strip()
        lsz = float(label_size if label_size is not None else max(9.5, self.label_size - 2.5))
        if lbl_str:
            tw_c, th_c = measure_rich_spans(
                parse_workbench_text(lbl_str, default_bold=label_bold, default_size=lsz, auto_chem=True),
                default_size=lsz,
            )
        else:
            tw_c, th_c = (0.0, 0.0)

        if sh_k == "capsule":
            rx_c = 0.5 * float(width) if width is not None else max(15.0, 0.5 * tw_c + 8.5)
            ry_c = 0.5 * float(height) if height is not None else max(10.0, 0.5 * th_c + 4.5)
        else:
            min_r = 12.0 if sh_k == "resin" else (9.5 if not lbl_str else max(11.5, 0.5 * tw_c + 5.5))
            r_val = float(radius) if radius is not None else min_r
            rx_c = 0.5 * float(width) if width is not None else r_val
            ry_c = 0.5 * float(height) if height is not None else r_val

        ang_deg, _ = self._resolve_attach_angle(src_id, dir, is_wavy=(eff_disp == "Wavy"))
        ux_c = math.cos(math.radians(ang_deg))
        uy_c = math.sin(math.radians(ang_deg))
        bl_px = float(length_bl) * self.bond_length
        # Distance from cap center to its boundary along the incoming bond ray
        edge_dist = math.sqrt((rx_c * ux_c) ** 2 + (ry_c * uy_c) ** 2) if (rx_c > 0 and ry_c > 0) else rx_c
        src_nd = self._nodes[src_id]
        # Bond terminates cleanly at the cap boundary (with 1.5 pt overlap underneath the foreground cap)
        end_x = src_nd["x"] + ux_c * (bl_px + 1.5)
        end_y = src_nd["y"] + uy_c * (bl_px + 1.5)
        cap_cx = src_nd["x"] + ux_c * (bl_px + edge_dist)
        cap_cy = src_nd["y"] + uy_c * (bl_px + edge_dist)

        if replace_end_id is not None and str(replace_end_id) in self._nodes:
            # In-place replacement of an existing terminal atom: strictly preserves 1-based node ordering!
            end_nid = str(replace_end_id)
            nd_rep = self._nodes[end_nid]
            old_rx, old_ry = float(nd_rep.get("x", 0.0)), float(nd_rep.get("y", 0.0))
            if self._decorations:
                sym_r = max(12.0, 0.72 * float(self.bond_length or 25.2))
                self._decorations = [
                    d for d in self._decorations
                    if not (
                        d.get("kind") == "symbol"
                        and math.hypot(float(d.get("x", 0.0)) - old_rx, float(d.get("y", 0.0)) - old_ry) <= sym_r
                    )
                ]
            nd_rep["x"] = end_x
            nd_rep["y"] = end_y
            nd_rep["element"] = 6
            nd_rep["charge"] = 0
            nd_rep["isotope"] = 0
            nd_rep["num_h"] = 0
            nd_rep["radical"] = 0
            nd_rep["color"] = b_col
            nd_rep["node_type"] = "Element"
            nd_rep["label_just"] = ""
            nd_rep["label_display"] = ""
            nd_rep["label_spans"] = None
            nd_rep["label_offset"] = None
            nd_rep["inner_fragment"] = None
            # Reuse existing connecting bond between src_id and end_nid (update display & color)
            reused_b = None
            for bd_ex in self._bonds:
                if {str(bd_ex.get("b")), str(bd_ex.get("e"))} == {src_id, end_nid}:
                    reused_b = bd_ex
                    break
            if reused_b is not None:
                reused_b["b"] = src_id
                reused_b["e"] = end_nid
                reused_b["order"] = "1"
                reused_b["display"] = eff_disp
                reused_b["color"] = b_col
            else:
                self._bonds.append(
                    {
                        "id": self._alloc_id(),
                        "b": src_id,
                        "e": end_nid,
                        "order": "1",
                        "display": eff_disp,
                        "double_position": "",
                        "color": b_col,
                        "z": 5,
                        "crossing_bonds": [],
                        "is_markush": False,
                    }
                )
        else:
            end_nid = self._alloc_id()
            self._nodes[end_nid] = {
                "id": end_nid,
                "x": end_x,
                "y": end_y,
                "element": 6,
                "charge": 0,
                "isotope": 0,
                "num_h": 0,
                "radical": 0,
                "color": b_col,
                "node_type": "Element",
                "label_just": "",
                "label_display": "",
                "label_spans": None,
                "label_size": self.label_size,
                "label_offset": None,
                "inner_fragment": None,
            }
            self._bonds.append(
                {
                    "id": self._alloc_id(),
                    "b": src_id,
                    "e": end_nid,
                    "order": "1",
                    "display": eff_disp,
                    "double_position": "",
                    "color": b_col,
                    "z": 5,
                    "crossing_bonds": [],
                    "is_markush": False,
                }
            )
        self._decorations.append(
            {
                "kind": "cap_shape",
                "shape": sh_k,
                "x": cap_cx,
                "y": cap_cy,
                "rx": rx_c,
                "ry": ry_c,
                "color": eff_col,
                "border": eff_border,
                "line_width": float(line_width),
                "label": lbl_str,
                "label_color": normalize_hex_color(label_color),
                "label_size": lsz,
                "label_bold": bool(label_bold),
            }
        )
        return self

    def repeat_bracket(
        self,
        bonds_or_sites: Sequence[Any],
        *,
        subscript: str = "n",
        style: str = "square",
        color: str = "black",
        line_width: float = 1.35,
        height_bl: Optional[float] = None,
        lip_size: Optional[float] = None,
        label_size: float = 11.0,
        italic_sub: bool = True,
    ) -> "Mol":
        """Draw bond-crossing polymer / chain / variable-ring-size repeat brackets (-[...]-n / -(CH2)n-)."""
        self._record_edit(
            "repeat_bracket",
            (list(bonds_or_sites),),
            {
                "subscript": subscript,
                "style": style,
                "color": color,
                "line_width": line_width,
                "height_bl": height_bl,
                "lip_size": lip_size,
                "label_size": label_size,
                "italic_sub": italic_sub,
            },
        )
        col_hex = normalize_hex_color(color)
        btype = "Round" if str(style or "square").strip().lower().startswith("r") else "Square"
        cut_bonds: List[Tuple[str, str]] = []
        in_set: Set[str] = set()
        if bonds_or_sites and isinstance(bonds_or_sites[0], (list, tuple)) and len(bonds_or_sites[0]) == 2:
            for pair in bonds_or_sites:
                u_p = self._resolve_site_id(str(pair[0]))
                v_p = self._resolve_site_id(str(pair[1]))
                cut_bonds.append((u_p, v_p))
                in_set.add(v_p)
        else:
            # Resolve atom subset and find all bonds crossing from inside to outside
            in_set = {self._resolve_site_id(str(s)) for s in bonds_or_sites}
            for bd in self._bonds:
                u, v = bd["b"], bd["e"]
                if (u in in_set) ^ (v in in_set):
                    # Store as (outside, inside) so direction points into the repeat unit
                    cut_bonds.append((u, v) if v in in_set else (v, u))
            if not cut_bonds and len(in_set) == 2:
                ids2 = list(in_set)
                cut_bonds.append((ids2[0], ids2[1]))

        if not cut_bonds:
            return self

        grp_key = f"bg_{len(self._decorations)}"
        sub_s_meta = str(subscript or "n").strip()
        inner_atoms_list = sorted(in_set)

        eff_h_bl = float(height_bl) if height_bl is not None else (0.72 if len(cut_bonds) == 1 else 1.15)
        eff_lip = float(lip_size) if lip_size is not None else (16.0 if (btype == "Round" and len(cut_bonds) == 1) else (34.0 if btype == "Round" else 65.0))
        half_h = 0.5 * eff_h_bl * self.bond_length
        rightmost_info: Optional[Tuple[float, float, float, float]] = None  # (bx, by, out_ux, out_uy)

        if len(cut_bonds) == 1:
            # Single-bond repeat / variable-ring bracket: straddle 16% and 84% along the bond
            u, v = cut_bonds[0]
            pu = (self._nodes[u]["x"], self._nodes[u]["y"])
            pv = (self._nodes[v]["x"], self._nodes[v]["y"])
            if pu[0] > pv[0]:
                pu, pv = pv, pu
            dx_b, dy_b = pv[0] - pu[0], pv[1] - pu[1]
            L_b = math.hypot(dx_b, dy_b) or 1.0
            ux_b, uy_b = dx_b / L_b, dy_b / L_b
            nx_b, ny_b = -uy_b, ux_b
            p_left = (pu[0] + 0.16 * dx_b, pu[1] + 0.16 * dy_b)
            p_right = (pu[0] + 0.84 * dx_b, pu[1] + 0.84 * dy_b)
            lx1, ly1 = p_left[0] - nx_b * half_h, p_left[1] - ny_b * half_h
            lx2, ly2 = p_left[0] + nx_b * half_h, p_left[1] + ny_b * half_h
            if -(ly2 - ly1) * ux_b + (lx2 - lx1) * uy_b < 0:
                lx1, ly1, lx2, ly2 = lx2, ly2, lx1, ly1
            rx1, ry1 = p_right[0] + nx_b * half_h, p_right[1] + ny_b * half_h
            rx2, ry2 = p_right[0] - nx_b * half_h, p_right[1] - ny_b * half_h
            if -(ry2 - ry1) * (-ux_b) + (rx2 - rx1) * (-uy_b) < 0:
                rx1, ry1, rx2, ry2 = rx2, ry2, rx1, ry1
            for idx_b, (bx1, by1, bx2, by2) in enumerate(((lx1, ly1, lx2, ly2), (rx1, ry1, rx2, ry2))):
                self._decorations.append(
                    {
                        "kind": "bracket",
                        "x1": bx1,
                        "y1": by1,
                        "x2": bx2,
                        "y2": by2,
                        "bracket_type": btype,
                        "lip_size": eff_lip,
                        "line_width": float(line_width),
                        "color": col_hex,
                        "group_key": grp_key,
                        "cut_bond": (u, v),
                        "inner_atom": v if idx_b == 0 else u,
                        "inner_atoms": inner_atoms_list,
                        "subscript": sub_s_meta,
                    }
                )
            r_bot = (rx1, ry1) if ry1 >= ry2 else (rx2, ry2)
            rightmost_info = (r_bot[0], r_bot[1], ux_b, uy_b)
        else:
            # Multi-bond repeat unit: use vertical brackets aligned to overall chain axis (publication standard)
            mids = [
                (0.5 * (self._nodes[u]["x"] + self._nodes[v]["x"]), 0.5 * (self._nodes[u]["y"] + self._nodes[v]["y"]))
                for u, v in cut_bonds
            ]
            mcx = sum(m[0] for m in mids) / float(len(mids))
            mcy = sum(m[1] for m in mids) / float(len(mids))
            # Overall chain axis from leftmost to rightmost cut midpoint
            ordered_m = sorted(mids, key=lambda p: p[0])
            adx = ordered_m[-1][0] - ordered_m[0][0]
            ady = ordered_m[-1][1] - ordered_m[0][1]
            aL = math.hypot(adx, ady) or 1.0
            if abs(ady) <= 0.35 * abs(adx):
                # Nearly horizontal chain: crisp upright vertical brackets
                bnx, bny = 0.0, 1.0
            else:
                bnx, bny = -ady / aL, adx / aL
            for (u, v), (mx, my) in zip(cut_bonds, mids):
                bx1, by1 = mx - bnx * half_h, my - bny * half_h
                bx2, by2 = mx + bnx * half_h, my + bny * half_h
                in_x, in_y = mcx - mx, mcy - my
                if -(by2 - by1) * in_x + (bx2 - bx1) * in_y < 0:
                    bx1, by1, bx2, by2 = bx2, by2, bx1, by1
                self._decorations.append(
                    {
                        "kind": "bracket",
                        "x1": bx1,
                        "y1": by1,
                        "x2": bx2,
                        "y2": by2,
                        "bracket_type": btype,
                        "lip_size": eff_lip,
                        "line_width": float(line_width),
                        "color": col_hex,
                        "group_key": grp_key,
                        "cut_bond": (u, v),
                        "inner_atom": v,
                        "inner_atoms": inner_atoms_list,
                        "subscript": sub_s_meta,
                    }
                )
                bot_pt = (bx1, by1) if by1 >= by2 else (bx2, by2)
                out_len = math.hypot(mx - mcx, my - mcy) or 1.0
                out_ux, out_uy = (mx - mcx) / out_len, (my - mcy) / out_len
                if rightmost_info is None or bot_pt[0] > rightmost_info[0]:
                    rightmost_info = (bot_pt[0], bot_pt[1], out_ux, out_uy)

        sub_s = str(subscript or "").strip()
        if sub_s and rightmost_info is not None:
            rbx, rby, _, _ = rightmost_info
            is_var_it = bool(italic_sub) and any(ch.isalpha() for ch in sub_s)
            self._decorations.append(
                {
                    "kind": "text_symbol",
                    "subtype": "repeat_count",
                    "x": rbx + 4.5,
                    "y": rby + 3.5,
                    "text": sub_s,
                    "just": "Left",
                    "size": float(label_size),
                    "bold": False,
                    "italic": is_var_it,
                    "color": col_hex,
                }
            )
        return self

    def protect_oh(
        self,
        pg: str,
        *,
        keep: Sequence[str] = (),
        label_size: Optional[float] = None,
    ) -> int:
        """Cap all terminal free -OH groups with a concrete protecting group (e.g. 'TES' -> 'OTES'/'TESO').

        Safe on disaccharides, oligosaccharides, and lactones: preserves every ring and glycosidic linkage.
        Returns the number of hydroxyl oxygens protected.
        """
        raw_pg = str(pg or "").strip()
        if not raw_pg:
            return 0
        core_pg = raw_pg[1:] if (len(raw_pg) >= 2 and raw_pg[0] == "O" and raw_pg[1].isupper()) else raw_pg
        right_lbl = f"O{core_pg}"
        left_lbl = f"{core_pg}O"
        keep_ids: Set[str] = set()
        for ks in keep:
            try:
                keep_ids.add(self._resolve_site_id(str(ks)))
            except Exception:
                pass
        adj = self._adj_map()
        count = 0
        for nid, nd in self._nodes.items():
            if (
                nd.get("element") != 8
                or nd.get("node_type", "Element") != "Element"
                or nd.get("charge")
                or nd.get("radical")
                or nd.get("label_spans")
                or nd.get("inner_fragment") is not None
            ):
                continue
            nbs = adj.get(nid, [])
            if len(nbs) != 1:
                continue
            parent_id, bd = nbs[0]
            if parent_id in keep_ids:
                continue
            try:
                ord_val = float(bd.get("order", "1"))
            except (TypeError, ValueError):
                continue
            if abs(ord_val - 1.0) > 0.15:
                continue
            parent = self._nodes.get(parent_id)
            if parent is None:
                continue
            dx = float(nd["x"]) - float(parent["x"])
            sz = float(label_size) if label_size is not None else float(nd.get("label_size", self.label_size))
            if dx < -2.5:
                just = "Right"
                lbl_text = left_lbl
            elif dx > 2.5:
                just = "Left"
                lbl_text = right_lbl
            else:
                # Near-vertical -OH (e.g. galactose axial C4-OH): point away from the more crowded horizontal side!
                ox_n, oy_n = float(nd["x"]), float(nd["y"])
                crowd_right = 0
                crowd_left = 0
                for oid, ond in self._nodes.items():
                    if oid in (nid, parent_id):
                        continue
                    odx = float(ond["x"]) - ox_n
                    ody = float(ond["y"]) - oy_n
                    if abs(ody) <= 1.2 * self.bond_length and abs(odx) <= 2.4 * self.bond_length:
                        if odx > 2.0:
                            crowd_right += 1
                        elif odx < -2.0:
                            crowd_left += 1
                if crowd_right > crowd_left:
                    just = "Right"
                    lbl_text = left_lbl
                else:
                    just = "Left"
                    lbl_text = right_lbl
            nd["node_type"] = "GenericNickname"
            nd["element"] = 0
            nd["num_h"] = None
            nd["label_just"] = just
            nd["label_spans"] = parse_workbench_text(
                lbl_text,
                default_color=nd["color"],
                default_size=sz,
                auto_chem=True,
            )
            nd["label_size"] = sz
            nd["label_offset"] = _label_anchor_offset(just, sz)
            count += 1
        if count > 0:
            self._record_edit("protect_oh", (pg,), {"keep": tuple(keep), "label_size": label_size})
        return count

    def show_terminal_me(
        self,
        *,
        include_alkene_ch2: bool = False,
        label_size: Optional[float] = None,
    ) -> "Mol":
        """Explicitly label unlabeled terminal carbons as 'Me' (and optionally alkene '=CH_2')."""
        self._record_edit(
            "show_terminal_me",
            (),
            {"include_alkene_ch2": bool(include_alkene_ch2), "label_size": label_size},
        )
        adj = self._adj_map()
        for nid, nd in self._nodes.items():
            el = nd.get("element")
            if (
                el not in (None, "C", "6", 6, "")
                or nd.get("node_type", "Element") != "Element"
                or nd.get("is_markush")
                or nd.get("is_truncation_tip")
                or nd.get("label_spans")
                or nd.get("inner_fragment") is not None
                or nd.get("charge")
                or nd.get("radical")
                or nd.get("isotope")
            ):
                continue
            nbs = adj.get(nid, [])
            if len(nbs) != 1:
                continue
            parent_id, bd = nbs[0]
            parent = self._nodes.get(parent_id)
            if parent is None:
                continue
            try:
                ord_val = float(bd.get("order", "1"))
            except (TypeError, ValueError):
                continue
            dx = float(nd["x"]) - float(parent["x"])
            sz = float(label_size) if label_size is not None else float(nd.get("label_size", self.label_size))
            if 1.8 <= ord_val < 2.5:
                if not include_alkene_ch2:
                    continue
                just = "Right" if dx < -3.0 else "Left"
                lbl_text = "CH_2"
            elif 0.8 <= ord_val <= 1.25:
                just = "Right" if dx < -3.0 else ("Left" if dx > 3.0 else "Center")
                lbl_text = "Me"
            else:
                continue
            nd["node_type"] = "GenericNickname"
            nd["element"] = 0
            nd["num_h"] = None
            nd["label_just"] = just
            nd["label_spans"] = parse_workbench_text(
                lbl_text,
                default_color=nd["color"],
                default_size=sz,
                auto_chem=True,
            )
            nd["label_size"] = sz
            nd["label_offset"] = _label_anchor_offset(just, sz)
        return self

    def set_bond(
        self,
        site_or_pair: Union[str, Tuple[str, str]],
        style: str = "wavy",
        *,
        target: Optional[str] = None,
        color: Optional[str] = None,
    ) -> "Mol":
        """Change visual bond style on a semantic site (e.g. 'C1', 'anomeric') or explicit atom pair.

        Styles: 'wavy' | 'wedge' | 'hash' | 'bold' | 'dashed' | 'dative' | 'dative_end' | 'solid' (or 'plain').
        """
        disp_map = {
            "wavy": "Wavy",
            "wedge": "WedgeBegin",
            "hash": "WedgedHashBegin",
            "bold": "Bold",
            "dashed": "Dash",
            "dash": "Dash",
            "dotted": "Dot",
            "dot": "Dot",
            "dative": "Dative",
            "coord": "Dative",
            "coordinate": "Dative",
            "dative_begin": "Dative",
            "dative_end": "DativeEnd",
            "dative_rev": "DativeEnd",
            "solid": "",
            "plain": "",
            "single": "",
            "double": "",
            "triple": "",
        }
        order_override_map = {
            "single": "1",
            "double": "2",
            "triple": "3",
        }
        st_key = str(style or "").strip().lower().replace("-", "_")
        if st_key not in disp_map:
            raise ValueError(f"Unknown bond style {style!r}; expected one of {sorted(disp_map.keys())}.")
        disp_val = disp_map[st_key]
        ord_val_override = order_override_map.get(st_key)
        col_hex = normalize_hex_color(color) if color else None
        self._record_edit("set_bond", (site_or_pair, style), {"target": target, "color": color})

        adj = self._adj_map()
        matched_bonds: List[Dict[str, Any]] = []
        orient_pair: Optional[Tuple[str, str]] = None
        if isinstance(site_or_pair, (tuple, list)) and len(site_or_pair) == 2:
            a1 = self._resolve_site_id(str(site_or_pair[0]))
            a2 = self._resolve_site_id(str(site_or_pair[1]))
            orient_pair = (a1, a2)
            for bd in self._bonds:
                if (bd["b"] == a1 and bd["e"] == a2) or (bd["b"] == a2 and bd["e"] == a1):
                    matched_bonds.append(bd)
        else:
            raw_s = str(site_or_pair).strip()
            if "-" in raw_s:
                s1, s2 = [x.strip() for x in raw_s.split("-", 1)]
                a1 = self._resolve_site_id(s1)
                a2 = self._resolve_site_id(s2)
                orient_pair = (a1, a2)
                for bd in self._bonds:
                    if (bd["b"] == a1 and bd["e"] == a2) or (bd["b"] == a2 and bd["e"] == a1):
                        matched_bonds.append(bd)
            else:
                site_name = "C1" if raw_s.lower() == "anomeric" else raw_s
                cid = self._resolve_site_id(site_name)
                tgt_id = self._resolve_site_id(str(target)) if target is not None else None

                def _is_ring_edge(u_id: str, v_id: str) -> bool:
                    # True graph-theoretic cycle check: (u, v) is in a ring iff u can still reach v without this edge.
                    seen_r: Set[str] = {u_id}
                    stack_r: List[str] = [u_id]
                    while stack_r:
                        cur_r = stack_r.pop()
                        for n_r, _ in adj.get(cur_r, []):
                            if (cur_r == u_id and n_r == v_id) or (cur_r == v_id and n_r == u_id):
                                continue
                            if n_r == v_id:
                                return True
                            if n_r not in seen_r:
                                seen_r.add(n_r)
                                stack_r.append(n_r)
                    return False

                for nb_id, bd in adj.get(cid, []):
                    if tgt_id is not None:
                        if nb_id == tgt_id:
                            orient_pair = (cid, tgt_id)
                            matched_bonds.append(bd)
                        continue
                    try:
                        ord_v = float(bd.get("order", "1"))
                    except (TypeError, ValueError):
                        ord_v = 1.0
                    if abs(ord_v - 1.0) <= 0.15 and not _is_ring_edge(cid, nb_id):
                        matched_bonds.append(bd)

        for bd in matched_bonds:
            if ord_val_override is not None:
                bd["order"] = ord_val_override
                if ord_val_override != "1":
                    bd["display"] = ""
                    if ord_val_override == "2" and not bd.get("double_position"):
                        bd["double_position"] = "Center"
            elif disp_val in ("WedgeBegin", "WedgedHashBegin", "Wavy"):
                bd["order"] = "1"
            if disp_val in ("Dative", "DativeEnd") and orient_pair is not None:
                # Ensure arrow points from orient_pair[0] -> orient_pair[1] for 'dative'
                if bd["b"] != orient_pair[0]:
                    bd["b"], bd["e"] = bd["e"], bd["b"]
            bd["display"] = disp_val
            if disp_val == "Dative":
                bd["order"] = "dative"
            if col_hex is not None:
                bd["color"] = col_hex
        return self

    def bridge_gap(
        self,
        over_bond: Optional[Tuple[str, str]] = None,
        under_bond: Optional[Tuple[str, str]] = None,
        *,
        auto: bool = False,
    ) -> "Mol":
        """Register 3D bond-crossing knockout gaps (CDXML native `CrossingBonds`) explicitly or automatically."""
        self._record_edit(
            "bridge_gap",
            (list(over_bond) if over_bond is not None else None, list(under_bond) if under_bond is not None else None),
            {"auto": bool(auto)},
        )

        def _find_bond(pair: Tuple[str, str]) -> Optional[Dict[str, Any]]:
            u = self._resolve_site_id(str(pair[0]))
            v = self._resolve_site_id(str(pair[1]))
            for bd in self._bonds:
                if (bd["b"] == u and bd["e"] == v) or (bd["b"] == v and bd["e"] == u):
                    return bd
            return None

        def _seg_hit(p1: Tuple[float, float], p2: Tuple[float, float], p3: Tuple[float, float], p4: Tuple[float, float]) -> bool:
            x1, y1 = p1
            x2, y2 = p2
            x3, y3 = p3
            x4, y4 = p4
            denom = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
            if abs(denom) < 1e-6:
                return False
            t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / denom
            u = -((x1 - x2) * (y1 - y3) - (y1 - y2) * (x1 - x3)) / denom
            return 0.05 < t < 0.95 and 0.05 < u < 0.95

        if over_bond is not None and under_bond is not None:
            bo = _find_bond(over_bond)
            bu = _find_bond(under_bond)
            if bo is None or bu is None or bo is bu:
                raise ValueError(f"bridge_gap: could not locate distinct bonds {over_bond!r} and {under_bond!r}.")
            bo["z"] = max(int(bo.get("z", 5) or 5), int(bu.get("z", 5) or 5) + 2)
            cbs = list(bo.get("crossing_bonds") or [])
            if bu["id"] not in cbs:
                cbs.append(bu["id"])
            bo["crossing_bonds"] = cbs
            return self

        # Auto-detect all strict non-adjacent intersecting bond pairs
        heavy = {"bold", "wedgebegin", "wedgeend", "hollowwedgebegin"}
        n_b = len(self._bonds)
        for i in range(n_b):
            bi = self._bonds[i]
            if bi["b"] not in self._nodes or bi["e"] not in self._nodes:
                continue
            p1 = (self._nodes[bi["b"]]["x"], self._nodes[bi["b"]]["y"])
            p2 = (self._nodes[bi["e"]]["x"], self._nodes[bi["e"]]["y"])
            for j in range(i + 1, n_b):
                bj = self._bonds[j]
                if bj["b"] in (bi["b"], bi["e"]) or bj["e"] in (bi["b"], bi["e"]):
                    continue
                if bj["b"] not in self._nodes or bj["e"] not in self._nodes:
                    continue
                p3 = (self._nodes[bj["b"]]["x"], self._nodes[bj["b"]]["y"])
                p4 = (self._nodes[bj["e"]]["x"], self._nodes[bj["e"]]["y"])
                if not _seg_hit(p1, p2, p3, p4):
                    continue
                hi = str(bi.get("display", "") or "").lower() in heavy
                hj = str(bj.get("display", "") or "").lower() in heavy
                if hi != hj:
                    bo, bu = (bi, bj) if hi else (bj, bi)
                else:
                    zi, zj = int(bi.get("z", 5) or 5), int(bj.get("z", 5) or 5)
                    if zi != zj:
                        bo, bu = (bi, bj) if zi > zj else (bj, bi)
                    else:
                        yi = 0.5 * (p1[1] + p2[1])
                        yj = 0.5 * (p3[1] + p4[1])
                        bo, bu = (bi, bj) if yi >= yj else (bj, bi)
                bo["z"] = max(int(bo.get("z", 5) or 5), int(bu.get("z", 5) or 5) + 2)
                cbs = list(bo.get("crossing_bonds") or [])
                if bu["id"] not in cbs:
                    cbs.append(bu["id"])
                bo["crossing_bonds"] = cbs
        return self

    def pi_bond(
        self,
        metal_site: str,
        target_sites: Sequence[str],
        *,
        kind: str = "auto",
        color: Optional[str] = None,
        dashed: bool = True,
        ring_circle: bool = True,
        circle_dashed: bool = False,
        line_width: float = 1.35,
    ) -> "Mol":
        """Draw an organometallic η2/η3/η5/η6 π-coordination bond from `metal_site` to bond midpoint or ring centroid."""
        self._record_edit(
            "pi_bond",
            (metal_site, list(target_sites)),
            {
                "kind": kind,
                "color": color,
                "dashed": bool(dashed),
                "ring_circle": bool(ring_circle),
                "circle_dashed": bool(circle_dashed),
                "line_width": float(line_width),
            },
        )
        m_id = self._resolve_site_id(str(metal_site))
        t_ids = [self._resolve_site_id(str(s)) for s in target_sites]
        if len(t_ids) < 2:
            raise ValueError("Mol.pi_bond requires at least 2 target_sites (e.g. alkene pair or Cp/arene ring atoms).")
        mx, my = float(self._nodes[m_id]["x"]), float(self._nodes[m_id]["y"])
        tx = sum(float(self._nodes[tid]["x"]) for tid in t_ids) / float(len(t_ids))
        ty = sum(float(self._nodes[tid]["y"]) for tid in t_ids) / float(len(t_ids))
        col_hex = normalize_hex_color(color) if color else self._nodes[m_id].get("color", "#000000")

        dx_p, dy_p = tx - mx, ty - my
        L_p = math.hypot(dx_p, dy_p) or 1.0
        ux_p, uy_p = dx_p / L_p, dy_p / L_p
        # Trim neatly outside metal symbol text and slightly before target midpoint
        trim_m = min(0.32 * L_p, 0.36 * self.bond_length)
        trim_t = min(0.18 * L_p, 2.5) if len(t_ids) <= 3 else 0.0
        self._decorations.append(
            {
                "kind": "line",
                "line_type": "Dashed" if dashed else "",
                "x1": mx + ux_p * trim_m,
                "y1": my + uy_p * trim_m,
                "x2": tx - ux_p * trim_t,
                "y2": ty - uy_p * trim_t,
                "line_width": float(line_width),
                "color": col_hex,
            }
        )

        k_low = str(kind or "auto").strip().lower()
        n_t = len(t_ids)
        if (k_low in ("eta5", "eta6", "ring", "cp", "arene") or (k_low == "auto" and n_t >= 5)) and ring_circle:
            avg_r = sum(math.hypot(float(self._nodes[tid]["x"]) - tx, float(self._nodes[tid]["y"]) - ty) for tid in t_ids) / float(n_t)
            self._decorations.append(
                {
                    "kind": "highlight_ring",
                    "x": tx,
                    "y": ty,
                    "radius": max(4.5, 0.54 * avg_r),
                    "color": col_hex,
                    "line_width": max(1.0, float(line_width) * 0.9),
                    "dashed": bool(circle_dashed),
                }
            )
        elif k_low in ("eta3", "allyl") or (k_low == "auto" and n_t == 3):
            # Inner dashed delocalization line across the 3-atom allyl array
            p_a = (float(self._nodes[t_ids[0]]["x"]), float(self._nodes[t_ids[0]]["y"]))
            p_b = (float(self._nodes[t_ids[1]]["x"]), float(self._nodes[t_ids[1]]["y"]))
            p_c = (float(self._nodes[t_ids[2]]["x"]), float(self._nodes[t_ids[2]]["y"]))
            for p_u, p_v in ((p_a, p_b), (p_b, p_c)):
                # Pull 22% toward metal center so dashed π line runs neatly along the inner face
                q1 = (p_u[0] + 0.16 * (mx - p_u[0]), p_u[1] + 0.16 * (my - p_u[1]))
                q2 = (p_v[0] + 0.16 * (mx - p_v[0]), p_v[1] + 0.16 * (my - p_v[1]))
                self._decorations.append(
                    {
                        "kind": "line",
                        "line_type": "Dashed",
                        "x1": q1[0],
                        "y1": q1[1],
                        "x2": q2[0],
                        "y2": q2[1],
                        "line_width": max(1.0, float(line_width) * 0.85),
                        "color": col_hex,
                    }
                )
        return self

    def atom_ink_bbox(self, site: str) -> Tuple[float, float, float, float]:
        """Return exact true visual ink bounding box (x0, y0, x1, y1) for atom/site `site`."""
        nid = self._resolve_site_id(site)
        nd = self._nodes[nid]
        x, y = float(nd["x"]), float(nd["y"])
        sz = float(nd.get("label_size", self.label_size))
        spans = nd.get("label_spans")
        if spans:
            just = nd.get("label_just") or "Left"
            ox, oy = nd.get("label_offset") or _label_anchor_offset(just, sz)
            return measure_rich_bbox(spans, x + ox, y + oy, just=just, default_size=sz)
        if int(nd.get("element", 6)) not in (0, 6):
            sym = _element_symbol(int(nd["element"]))
            if sym:
                adj = self._adj_map()
                nbs = adj.get(nid, [])
                bo_sum = sum(
                    float(bd["order"])
                    for _, bd in nbs
                    if str(bd.get("order", "1")).replace(".", "", 1).isdigit()
                )
                num_h = nd.get("num_h")
                if num_h is None:
                    shells = {7: 3, 8: 2, 9: 1, 15: 3, 16: 2, 17: 1, 35: 1, 53: 1}
                    base_v = shells.get(int(nd["element"]), 0)
                    num_h = max(0, int(round(base_v + int(nd.get("charge", 0)) - bo_sum))) if base_v else 0
                disp = sym + (f"H{num_h}" if num_h > 1 else ("H" if num_h == 1 else ""))
                w_h = sum(estimate_char_width(ch, sz) for ch in disp)
                if num_h > 0 and nbs:
                    avg_nx = sum(float(self._nodes[nb]["x"]) for nb, _ in nbs) / len(nbs)
                    if x < avg_nx - 0.5:
                        x0, x1 = x + 0.36 * sz - w_h, x + 0.36 * sz
                    else:
                        x0, x1 = x - 0.36 * sz, x - 0.36 * sz + w_h
                else:
                    x0, x1 = x - 0.5 * w_h, x + 0.5 * w_h
                return (x0, y - 0.45 * sz, x1, y + 0.45 * sz)
        # Unlabeled skeletal carbon vertex: compact core radius
        r_core = max(2.2, 0.11 * self.bond_length)
        return (x - r_core, y - r_core, x + r_core, y + r_core)

    def all_ink_bboxes(self, *, exclude_sites: Sequence[str] = ()) -> List[Tuple[float, float, float, float]]:
        """Return visual ink boxes of all atoms/labels in this Mol (optionally excluding endpoint sites)."""
        ex_ids: Set[str] = set()
        for s in exclude_sites:
            try:
                ex_ids.add(self._resolve_site_id(s))
            except Exception:
                pass
        return [self.atom_ink_bbox(nid) for nid in self._nodes if nid not in ex_ids]

    def clearance_point(
        self,
        site: str,
        toward_xy: Tuple[float, float],
        *,
        margin: Optional[float] = None,
    ) -> Tuple[float, float]:
        """Return exact start/end anchor on the outer perimeter of `site`'s true ink box facing `toward_xy`."""
        nid = self._resolve_site_id(site)
        nd = self._nodes[nid]
        ox, oy = float(nd["x"]), float(nd["y"])
        box = self.atom_ink_bbox(nid)
        pad = float(margin) if margin is not None else max(2.4, 0.11 * self.bond_length)
        tx, ty = float(toward_xy[0]), float(toward_xy[1])
        return ray_exit_bbox((ox, oy), (tx - ox, ty - oy), box, pad=pad, max_dist=max(24.0, 1.2 * self.bond_length))

    def _auto_orient_node_label(self, nid: str) -> None:
        """Orient a degree-1 terminal contracted label (OH<->HO, CO2Me<->MeO2C) away from its incoming bond."""
        nd = self._nodes.get(nid)
        if not nd or not nd.get("label_spans"):
            return
        adj = self._adj_map()
        nbs = adj.get(nid, [])
        if len(nbs) != 1:
            return
        nb_id = nbs[0][0]
        nb = self._nodes.get(nb_id)
        if nb is None:
            return
        dx = float(nd["x"]) - float(nb["x"])
        if abs(dx) < 0.12 * self.bond_length:
            return
        want_just = "Right" if dx < 0.0 else "Left"
        sz = float(nd.get("label_size", self.label_size))
        ptxt = _plain_text_of_spans(nd["label_spans"])
        nd["label_just"] = want_just
        nd["label_offset"] = _label_anchor_offset(want_just, sz)
        if ptxt:
            flipped = flip_left_chem_label(ptxt) if want_just == "Right" else _unflip_right_chem_label(ptxt)
            if flipped != ptxt:
                nd["label_spans"] = parse_workbench_text(
                    flipped,
                    default_color=nd["color"],
                    default_size=sz,
                    auto_chem=True,
                )

    def nudge_atoms(
        self,
        sites: Sequence[str],
        *,
        dx_bl: float = 0.0,
        dy_bl: float = 0.0,
        dx: Optional[float] = None,
        dy: Optional[float] = None,
    ) -> "Mol":
        """Translate a subset of atoms by exact bond-length (BL) or point offsets, like ChemDraw arrow-key nudging."""
        off_x = float(dx) if dx is not None else float(dx_bl) * self.bond_length
        off_y = float(dy) if dy is not None else float(dy_bl) * self.bond_length
        if abs(off_x) < 1e-6 and abs(off_y) < 1e-6:
            return self
        resolved: Set[str] = set()
        for s in sites:
            resolved.add(self._resolve_site_id(s))
        old_xy: Dict[str, Tuple[float, float]] = {
            nid: (float(self._nodes[nid]["x"]), float(self._nodes[nid]["y"])) for nid in resolved
        }
        for nid in resolved:
            self._nodes[nid]["x"] = old_xy[nid][0] + off_x
            self._nodes[nid]["y"] = old_xy[nid][1] + off_y
            self._auto_orient_node_label(nid)
        # Shift decorations pinned to nudged atoms
        for dec in self._decorations:
            if dec.get("anchor_id") in resolved:
                if "x" in dec:
                    dec["x"] = float(dec["x"]) + off_x
                if "y" in dec:
                    dec["y"] = float(dec["y"]) + off_y
        self._record_edit(
            "nudge_atoms",
            (list(sites),),
            {"dx_bl": float(dx_bl), "dy_bl": float(dy_bl), "dx": dx, "dy": dy},
        )
        return self

    def swing(
        self,
        site: str,
        deg: Optional[float] = None,
        *,
        auto: bool = False,
        flip: bool = False,
        anchor: Optional[str] = None,
    ) -> "Mol":
        """Rigidly rotate or auto-resolve collisions for an exocyclic substituent subtree without distorting the core.

        - ``mol.swing("C3", deg=30)`` rotates the exocyclic branch attached to C3 by +30 deg (CW in screen y-down).
        - ``mol.swing("C3", flip=True)`` mirrors the exocyclic branch across its attachment bond axis.
        - ``mol.swing("C3", auto=True)`` runs the deterministic FragmentSolver to pick the closest clash-free canonical angle.
        """
        adj = self._adj_map()
        nid = self._resolve_site_id(site)
        anchor_id: Optional[str] = self._resolve_site_id(anchor) if anchor is not None else None
        sub_ids: Set[str] = set()

        if anchor_id is not None:
            sub_ids = collect_attached_subtree(self._nodes, self._bonds, anchor_id, nid)
        else:
            # First try treating `nid` as a ring/core anchor with exocyclic substituent(s)
            exo_candidates: List[Tuple[str, Set[str]]] = []
            for nb, _ in adj.get(nid, []):
                st = collect_attached_subtree(self._nodes, self._bonds, nid, nb)
                if st:
                    exo_candidates.append((nb, st))
            if len(exo_candidates) == 1:
                anchor_id = nid
                sub_ids = exo_candidates[0][1]
            elif len(exo_candidates) > 1:
                # Pick the smallest non-trivial substituent branch (or the one with a label / exocyclic group)
                exo_candidates.sort(key=lambda pair: (len(pair[1]), pair[0]))
                anchor_id = nid
                sub_ids = exo_candidates[0][1]
            else:
                # `nid` itself may be the first atom of a substituent; pivot around its parent neighbor
                for nb, _ in adj.get(nid, []):
                    st = collect_attached_subtree(self._nodes, self._bonds, nb, nid)
                    if st and len(st) < len(self._nodes):
                        anchor_id = nb
                        sub_ids = st
                        break

        if not anchor_id or not sub_ids:
            return self

        eff_deg = float(deg) if deg is not None else 0.0
        eff_mirror = bool(flip)
        if auto or (deg is None and not flip):
            eff_deg, eff_mirror, _ = solve_subtree_discrete_swing(
                self._nodes,
                self._bonds,
                anchor_id,
                sub_ids,
                bond_length=self.bond_length,
            )

        if abs(eff_deg) > 1e-5 or eff_mirror:
            ax, ay = float(self._nodes[anchor_id]["x"]), float(self._nodes[anchor_id]["y"])
            direct_child = next(
                (nb for nb, _ in adj.get(anchor_id, []) if nb in sub_ids),
                next(iter(sub_ids)),
            )
            adx = float(self._nodes[direct_child]["x"]) - ax
            ady = float(self._nodes[direct_child]["y"]) - ay
            alen = math.hypot(adx, ady) or 1.0
            ux_ax, uy_ax = adx / alen, ady / alen
            rad = math.radians(eff_deg)
            c, s = math.cos(rad), math.sin(rad)

            for sid in sub_ids:
                rx = float(self._nodes[sid]["x"]) - ax
                ry = float(self._nodes[sid]["y"]) - ay
                if eff_mirror:
                    proj = rx * ux_ax + ry * uy_ax
                    rx = 2.0 * proj * ux_ax - rx
                    ry = 2.0 * proj * uy_ax - ry
                self._nodes[sid]["x"] = ax + rx * c - ry * s
                self._nodes[sid]["y"] = ay + rx * s + ry * c

            for sid in sub_ids:
                self._auto_orient_node_label(sid)

        self._record_edit(
            "swing",
            (site,),
            {"deg": eff_deg, "auto": bool(auto), "flip": bool(eff_mirror), "anchor": anchor},
        )
        return self

    def _widest_exterior_dir(self, nid: str) -> Tuple[float, float]:
        """Return unit vector (ux, uy) bisecting the widest open exterior angular gap around atom `nid`."""
        nd = self._nodes[nid]
        sx, sy = float(nd["x"]), float(nd["y"])
        adj = self._adj_map()
        angs: List[float] = []
        for nb, _ in adj.get(nid, []):
            nb_nd = self._nodes.get(nb)
            if nb_nd is None:
                continue
            dx = float(nb_nd["x"]) - sx
            dy = float(nb_nd["y"]) - sy
            if math.hypot(dx, dy) > 1e-4:
                angs.append(math.atan2(dy, dx))
        if not angs:
            return (0.0, -1.0)
        if len(angs) == 1:
            a = angs[0] + math.pi
            return (math.cos(a), math.sin(a))
        angs.sort()
        best_gap = -1.0
        best_mid = -0.5 * math.pi
        for i in range(len(angs)):
            a0 = angs[i]
            a1 = angs[(i + 1) % len(angs)]
            gap = (a1 - a0) % (2.0 * math.pi)
            if gap > best_gap:
                best_gap = gap
                best_mid = a0 + 0.5 * gap
        return (math.cos(best_mid), math.sin(best_mid))

    def decorate(
        self,
        site: str,
        kind: str,
        *,
        pos: Union[str, float, int, Tuple[float, float]] = "auto",
        color: str = "black",
        size: Optional[float] = None,
        radius: Optional[float] = None,
        length_bl: Optional[float] = None,
        orbital_type: Optional[str] = None,
    ) -> "Mol":
        """Add native CDXML chemical decoration on a site: 'lone_pair', 'radical', 'carbene', 'orbital'/'lobe_shaded'/'p_shaded', 'circled_plus', 'circled_minus', 'highlight'."""
        self._record_edit(
            "decorate",
            (site, kind),
            {
                "pos": pos,
                "color": color,
                "size": size,
                "radius": radius,
                "length_bl": length_bl,
                "orbital_type": orbital_type,
            },
        )
        nid = self._resolve_site_id(site)
        nd = self._nodes[nid]
        sx, sy = float(nd["x"]), float(nd["y"])
        k = str(kind or "").strip().lower().replace("-", "_")
        col_hex = normalize_hex_color(color)
        bl = float(self.bond_length)

        def _dir_from_pos(default_uv: Tuple[float, float]) -> Tuple[float, float]:
            if isinstance(pos, (int, float)):
                rad = math.radians(float(pos))
                return (math.cos(rad), math.sin(rad))
            if isinstance(pos, (tuple, list)) and len(pos) >= 2:
                ln = math.hypot(float(pos[0]), float(pos[1]))
                if ln > 1e-4:
                    return (float(pos[0]) / ln, float(pos[1]) / ln)
                return default_uv
            p = str(pos or "auto").strip().lower().replace("-", "_")
            if p == "auto":
                return default_uv
            dir_presets = {
                "above": (0.0, -1.0),
                "top": (0.0, -1.0),
                "up": (0.0, -1.0),
                "below": (0.0, 1.0),
                "bottom": (0.0, 1.0),
                "down": (0.0, 1.0),
                "left": (-1.0, 0.0),
                "right": (1.0, 0.0),
                "top_right": (0.7071, -0.7071),
                "up_right": (0.7071, -0.7071),
                "top_left": (-0.7071, -0.7071),
                "up_left": (-0.7071, -0.7071),
                "bottom_right": (0.7071, 0.7071),
                "down_right": (0.7071, 0.7071),
                "bottom_left": (-0.7071, 0.7071),
                "down_left": (-0.7071, 0.7071),
            }
            return dir_presets.get(p, default_uv)

        def resolve_offset(default_dist_bl: float) -> Tuple[float, float, Tuple[float, float]]:
            ext_uv = self._widest_exterior_dir(nid)
            if isinstance(pos, (tuple, list)) and len(pos) >= 2:
                ox_v, oy_v = float(pos[0]), float(pos[1])
                ln_v = math.hypot(ox_v, oy_v)
                uv_v = (ox_v / ln_v, oy_v / ln_v) if ln_v > 1e-4 else ext_uv
                return (ox_v, oy_v, uv_v)
            uv = _dir_from_pos(ext_uv)
            dist = default_dist_bl * bl
            # For auto-placed lone pairs/radicals on heteroatoms or labeled nodes (e.g. OH, NH2, SH, CO2H),
            # inspect the real rendered atom ink bbox (which includes implicit H text!) and pick a clear direction.
            if str(pos or "auto").strip().lower() == "auto":
                ib = self.atom_ink_bbox(nid)
                el_n = int(nd.get("element", 6) or 6)
                has_txt = bool(nd.get("label_spans")) or (el_n != 6)
                if has_txt and ib is not None:
                    sp_chk = max(4.2, 0.26 * bl) * 0.55 if k in ("lone_pair", "lonepair", "lp") else 1.5
                    def _hits_ink(px_t: float, py_t: float, uv_t: Tuple[float, float]) -> bool:
                        tx_t, ty_t = -uv_t[1] * sp_chk, uv_t[0] * sp_chk
                        for qx, qy in ((px_t, py_t), (px_t + tx_t, py_t + ty_t), (px_t - tx_t, py_t - ty_t)):
                            if ib[0] - 2.6 <= qx <= ib[2] + 2.6 and ib[1] - 2.6 <= qy <= ib[3] + 2.6:
                                return True
                        return False

                    tx_c, ty_c = sx + uv[0] * dist, sy + uv[1] * dist
                    tail_right = (ib[2] - sx) > 0.45 * bl
                    tail_left = (sx - ib[0]) > 0.45 * bl
                    if _hits_ink(tx_c, ty_c, uv) or (tail_right and uv[0] > 0.45) or (tail_left and uv[0] < -0.45):
                        # Collect neighbor bond directions so we stay well clear of covalent bonds too
                        nbr_vecs: List[Tuple[float, float]] = []
                        for b in self._bonds:
                            if str(b.get("b")) == nid or str(b.get("e")) == nid:
                                onid = str(b["e"]) if str(b["b"]) == nid else str(b["b"])
                                if onid in self._nodes:
                                    dx_b = float(self._nodes[onid]["x"]) - sx
                                    dy_b = float(self._nodes[onid]["y"]) - sy
                                    dl_b = max(1e-4, math.hypot(dx_b, dy_b))
                                    nbr_vecs.append((dx_b / dl_b, dy_b / dl_b))
                        best_cand = (0.0, -1.0)
                        best_dist = max(dist, 0.56 * bl)
                        best_score = -1e9
                        for cand_uv in ((0.0, -1.0), (0.0, 1.0), (-0.7071, -0.7071), (0.7071, -0.7071), (-0.7071, 0.7071), (0.7071, 0.7071), (-1.0, 0.0), (1.0, 0.0)):
                            # Never place a heteroatom's lone pair out past its attached H (H has no lone pair!)
                            if (tail_right and cand_uv[0] > 0.45) or (tail_left and cand_uv[0] < -0.45):
                                continue
                            # Compute minimum distance along cand_uv to clear the ink bbox completely
                            d_try = max(dist, 0.44 * bl)
                            if abs(cand_uv[1]) > 0.5:
                                half_h = max(abs(sy - ib[1]), abs(ib[3] - sy))
                                d_try = max(d_try, (half_h + 3.4) / abs(cand_uv[1]))
                            elif abs(cand_uv[0]) > 0.5:
                                span_x = (ib[2] - sx) if cand_uv[0] > 0 else (sx - ib[0])
                                d_try = max(d_try, (max(0.0, span_x) + 3.6) / abs(cand_uv[0]))
                            px_c = sx + cand_uv[0] * d_try
                            py_c = sy + cand_uv[1] * d_try
                            in_box = _hits_ink(px_c, py_c, cand_uv)
                            max_dot = max((cand_uv[0] * bx + cand_uv[1] * by for bx, by in nbr_vecs), default=-1.0)
                            # Prefer close, clear vertical positions over far-right over-H positions
                            dist_pen = 0.06 * (d_try / max(1.0, bl))
                            sc = (-10.0 if in_box else 0.0) - max_dot - dist_pen + (0.25 if cand_uv == (0.0, -1.0) else 0.0)
                            if sc > best_score:
                                best_score = sc
                                best_cand = cand_uv
                                best_dist = d_try
                        uv = best_cand
                        dist = best_dist
            return (uv[0] * dist, uv[1] * dist, uv)

        if k in ("lone_pair", "lonepair", "lp"):
            dx_o, dy_o, uv = resolve_offset(0.36)
            # Tangent perpendicular to exterior bisector; centered symmetrically around (sx+dx_o, sy+dy_o)
            sp_lp = max(4.2, 0.24 * bl)
            tx_v, ty_v = -uv[1] * (0.5 * sp_lp), uv[0] * (0.5 * sp_lp)
            self._decorations.append(
                {
                    "kind": "symbol",
                    "symbol_type": "LonePair",
                    "x": sx + dx_o - tx_v,
                    "y": sy + dy_o - ty_v,
                    "x2": sx + dx_o + tx_v,
                    "y2": sy + dy_o + ty_v,
                    "color": col_hex,
                }
            )
            return self

        if k in ("radical", "dot", "electron"):
            nd["radical"] = 0
            # Deduplicate any pre-existing Electron symbol near this atom so SMILES + decorate never double-dot
            self._decorations = [
                d
                for d in self._decorations
                if not (
                    d.get("kind") == "symbol"
                    and str(d.get("symbol_type", "")).lower() == "electron"
                    and math.hypot(float(d.get("x", 0.0)) - sx, float(d.get("y", 0.0)) - sy) < 0.85 * bl
                )
            ]
            dx_o, dy_o, _ = resolve_offset(0.36)
            self._decorations.append(
                {
                    "kind": "symbol",
                    "symbol_type": "Electron",
                    "x": sx + dx_o,
                    "y": sy + dy_o,
                    "x2": sx + dx_o + 4.0,
                    "y2": sy + dy_o + 4.0,
                    "color": col_hex,
                }
            )
            return self

        if k in ("carbene", "carbene_shaded", "carbene_filled"):
            # One-word pit-of-success glycosylidene carbene: soft shaded orbital cloud + tightly centered native LonePair
            uv = _dir_from_pos(self._widest_exterior_dir(nid))
            orb_len = float(length_bl if length_bl is not None else 0.94) * bl
            ot_eff = str(orbital_type or ("lobeFilled" if k == "carbene_filled" else "lobeShaded"))
            self._decorations.append(
                {
                    "kind": "orbital",
                    "orbital_type": ot_eff,
                    "x": sx,
                    "y": sy,
                    "tip_x": sx + uv[0] * orb_len,
                    "tip_y": sy + uv[1] * orb_len,
                    "color": col_hex,
                    "line_width": 1.15,
                }
            )
            # Peak visual belly of teardrop lobe lies at ~0.62 * orb_len; keep dots snugly centered inside lobe width
            lp_dist = 0.62 * orb_len
            sp_lp = max(4.4, 0.21 * bl)
            tx_v, ty_v = -uv[1] * sp_lp, uv[0] * sp_lp
            self._decorations.append(
                {
                    "kind": "symbol",
                    "symbol_type": "LonePair",
                    "x": sx + uv[0] * lp_dist,
                    "y": sy + uv[1] * lp_dist,
                    "x2": sx + uv[0] * lp_dist + tx_v,
                    "y2": sy + uv[1] * lp_dist + ty_v,
                    "color": col_hex,
                }
            )
            return self

        if k in ("singlet_carbene", "glycosylidene", "carbene_singlet"):
            # Textbook singlet carbene: vertical transparent empty p-lobes + horizontal shaded sp2 lobe with centered LonePair
            uv_sp2 = _dir_from_pos((1.0, 0.0))
            p_len = 0.72 * bl
            sp2_len = float(length_bl if length_bl is not None else 0.94) * bl
            px_v, py_v = -uv_sp2[1], uv_sp2[0]
            for sgn_p in (-1.0, 1.0):
                self._decorations.append(
                    {
                        "kind": "orbital",
                        "orbital_type": "lobe",
                        "x": sx,
                        "y": sy,
                        "tip_x": sx + sgn_p * px_v * p_len,
                        "tip_y": sy + sgn_p * py_v * p_len,
                        "color": col_hex,
                        "line_width": 1.15,
                    }
                )
            self._decorations.append(
                {
                    "kind": "orbital",
                    "orbital_type": str(orbital_type or "lobeShaded"),
                    "x": sx,
                    "y": sy,
                    "tip_x": sx + uv_sp2[0] * sp2_len,
                    "tip_y": sy + uv_sp2[1] * sp2_len,
                    "color": col_hex,
                    "line_width": 1.15,
                }
            )
            lp_dist = 0.62 * sp2_len
            sp_lp = max(4.4, 0.22 * bl)
            tx_v, ty_v = -uv_sp2[1] * sp_lp, uv_sp2[0] * sp_lp
            self._decorations.append(
                {
                    "kind": "symbol",
                    "symbol_type": "LonePair",
                    "x": sx + uv_sp2[0] * lp_dist,
                    "y": sy + uv_sp2[1] * lp_dist,
                    "x2": sx + uv_sp2[0] * lp_dist + tx_v,
                    "y2": sy + uv_sp2[1] * lp_dist + ty_v,
                    "color": col_hex,
                }
            )
            return self

        if k in ("radical_orbital", "anomeric_radical_orbital", "p_radical"):
            # Textbook anomeric glycosyl radical: upper empty p-lobe + axial shaded lower lobe enclosing centered Electron dot
            nd["radical"] = 0
            uv_dn = _dir_from_pos((0.0, 1.0))
            up_len = 0.58 * bl
            dn_len = float(length_bl if length_bl is not None else 0.88) * bl
            self._decorations.append(
                {
                    "kind": "orbital",
                    "orbital_type": "lobe",
                    "x": sx,
                    "y": sy,
                    "tip_x": sx - uv_dn[0] * up_len,
                    "tip_y": sy - uv_dn[1] * up_len,
                    "color": col_hex,
                    "line_width": 1.15,
                }
            )
            self._decorations.append(
                {
                    "kind": "orbital",
                    "orbital_type": str(orbital_type or "lobeShaded"),
                    "x": sx,
                    "y": sy,
                    "tip_x": sx + uv_dn[0] * dn_len,
                    "tip_y": sy + uv_dn[1] * dn_len,
                    "color": col_hex,
                    "line_width": 1.15,
                }
            )
            el_dist = 0.63 * dn_len
            ex_d = sx + uv_dn[0] * el_dist
            ey_d = sy + uv_dn[1] * el_dist
            self._decorations.append(
                {
                    "kind": "symbol",
                    "symbol_type": "Electron",
                    "x": ex_d,
                    "y": ey_d,
                    "x2": ex_d + 4.0,
                    "y2": ey_d + 4.0,
                    "color": col_hex,
                }
            )
            return self

        _ORB_KIND_MAP = {
            "orbital": "lobeShaded",
            "orbital_shaded": "lobeShaded",
            "lobe_shaded": "lobeShaded",
            "sp3_shaded": "lobeShaded",
            "lobe": "lobe",
            "orbital_empty": "lobe",
            "empty_orbital": "lobe",
            "lobe_filled": "lobeFilled",
            "orbital_filled": "lobeFilled",
            "p_orbital": "pShaded",
            "p_shaded": "pShaded",
            "p": "p",
            "p_empty": "p",
            "p_filled": "pFilled",
        }
        if k in _ORB_KIND_MAP:
            uv = _dir_from_pos(self._widest_exterior_dir(nid))
            orb_len = float(length_bl if length_bl is not None else 0.88) * bl
            ot_eff = str(orbital_type or _ORB_KIND_MAP[k])
            self._decorations.append(
                {
                    "kind": "orbital",
                    "orbital_type": ot_eff,
                    "x": sx,
                    "y": sy,
                    "tip_x": sx + uv[0] * orb_len,
                    "tip_y": sy + uv[1] * orb_len,
                    "color": col_hex,
                    "line_width": 1.15,
                }
            )
            return self

        if k in ("circled_plus", "circle_plus", "plus", "cation"):
            nd["charge"] = 0
            dx_o, dy_o, _ = resolve_offset(0.48)
            r_c = float(size if size is not None else max(8.5, 0.36 * bl))
            self._decorations.append(
                {
                    "kind": "symbol",
                    "symbol_type": "CirclePlus",
                    "x": sx + dx_o,
                    "y": sy + dy_o,
                    "x2": sx + dx_o + r_c,
                    "y2": sy + dy_o + r_c,
                    "color": col_hex,
                }
            )
            return self

        if k in ("circled_minus", "circle_minus", "minus", "anion"):
            nd["charge"] = 0
            dx_o, dy_o, _ = resolve_offset(0.48)
            r_c = float(size if size is not None else max(8.5, 0.36 * bl))
            self._decorations.append(
                {
                    "kind": "symbol",
                    "symbol_type": "CircleMinus",
                    "x": sx + dx_o,
                    "y": sy + dy_o,
                    "x2": sx + dx_o + r_c,
                    "y2": sy + dy_o + r_c,
                    "color": col_hex,
                }
            )
            return self

        if k in ("highlight", "halo", "soft_highlight"):
            dx_o = float(pos[0]) if (isinstance(pos, (tuple, list)) and len(pos) >= 2) else 0.0
            dy_o = float(pos[1]) if (isinstance(pos, (tuple, list)) and len(pos) >= 2) else 0.0
            self._decorations.append(
                {
                    "kind": "highlight",
                    "x": sx + dx_o,
                    "y": sy + dy_o,
                    "radius": float(radius if radius is not None else 0.48 * bl),
                    "color": resolve_highlight_hex(color),
                    "opacity": 0.30,
                }
            )
            return self

        raise ValueError(
            f"Unknown decoration kind {kind!r}; supported kinds: "
            "lone_pair, radical, carbene, carbene_shaded, orbital/lobe_shaded/lobe/p_shaded/p, circled_plus, circled_minus, highlight."
        )

    def truncate(
        self,
        site: str,
        *,
        dir: Union[str, float, int] = "auto",
        replace: Optional[str] = None,
        keep_atom: bool = False,
        display: str = "",
        length_bl: float = 0.90,
        wave_len_bl: float = 0.78,
        color: Optional[str] = None,
        line_width: Optional[float] = None,
    ) -> "Mol":
        """Draw a standard ChemDraw perpendicular wavy scission/attachment cut (`-⌇`) at `site`.

        Works seamlessly on:
          - A ring/internal site (e.g. `mol.truncate("C1", dir="alpha")` or `mol.truncate("C1", replace="OH")`):
            replaces a matching terminal placeholder (preserving wedge/hash stereo!) or appends a clean stub bond
            capped by a native CDXML perpendicular `LineType="Wavy"` cut bar.
          - A 1-degree terminal site (e.g. `mol.truncate("O1")`): converts the terminal bond directly into a
            stereochemically faithful cut stub (or keeps the atom and appends `-O-⌇` when `keep_atom=True`).
        """
        self._record_edit(
            "truncate",
            (site,),
            {
                "dir": dir,
                "replace": replace,
                "keep_atom": bool(keep_atom),
                "display": display,
                "length_bl": float(length_bl),
                "wave_len_bl": float(wave_len_bl),
                "color": color,
                "line_width": line_width,
            },
        )
        nid = self._resolve_site_id(site)
        adj = self._adj_map()
        bl = float(self.bond_length)
        stub_len = max(0.35, float(length_bl)) * bl
        col_hex = normalize_hex_color(color) if color else self.dominant_color()
        lw = float(line_width if line_width is not None else 1.59)

        def _norm_disp(raw_d: str) -> str:
            low = str(raw_d or "").strip().lower().replace("-", "_")
            return {
                "wedge": "WedgeBegin",
                "wedgebegin": "WedgeBegin",
                "up": "WedgeBegin",
                "hash": "WedgedHashBegin",
                "hashed": "WedgedHashBegin",
                "wedgedhashbegin": "WedgedHashBegin",
                "down": "WedgedHashBegin",
                "bold": "Bold",
                "wavy": "Wavy",
                "plain": "",
                "none": "",
                "": "",
            }.get(low, str(raw_d or ""))

        def _node_matches_query(cand_id: str, query: str) -> bool:
            q = str(query or "").strip().lower()
            if not q or q == "auto":
                return True
            if cand_id.lower() == q:
                return True
            cnd = self._nodes[cand_id]
            el_num = int(cnd.get("element", 6) or 6)
            el_sym = _element_symbol(el_num).lower()
            spans = cnd.get("label_spans") or []
            lbl_txt = "".join(sp.text for sp in spans).strip().lower() if spans else ""
            if q in (el_sym, lbl_txt):
                return True
            if q in ("oh", "ho", "o") and (el_num == 8 or lbl_txt in ("oh", "ho", "o")):
                return True
            if q in ("sh", "hs", "s") and (el_num == 16 or lbl_txt in ("sh", "hs", "s")):
                return True
            if q in ("nh2", "h2n", "n") and (el_num == 7 or lbl_txt in ("nh2", "h2n", "n")):
                return True
            if lbl_txt and (q == lbl_txt or lbl_txt.startswith(q)):
                return True
            return False

        def _convert_terminal_to_stub(parent_id: str, leaf_id: str, bd: Dict[str, Any]) -> Tuple[float, float, float, float]:
            pnd = self._nodes[parent_id]
            lnd = self._nodes[leaf_id]
            dx_b = float(lnd["x"]) - float(pnd["x"])
            dy_b = float(lnd["y"]) - float(pnd["y"])
            ln_b = math.hypot(dx_b, dy_b)
            if ln_b < 1e-4:
                ux_b, uy_b = 1.0, 0.0
            else:
                ux_b, uy_b = dx_b / ln_b, dy_b / ln_b
            lnd["x"] = float(pnd["x"]) + ux_b * stub_len
            lnd["y"] = float(pnd["y"]) + uy_b * stub_len
            lnd["element"] = 6
            lnd["charge"] = 0
            lnd["radical"] = 0
            lnd["isotope"] = 0
            lnd["num_h"] = None
            lnd["node_type"] = "Element"
            lnd["label_spans"] = None
            lnd["label_offset"] = None
            lnd["label_just"] = ""
            lnd["label_display"] = ""
            lnd["inner_fragment"] = None
            lnd["is_truncation_tip"] = True
            lnd["color"] = col_hex
            if str(display or "").strip():
                bd["display"] = _norm_disp(display)
                bd["b"] = parent_id
                bd["e"] = leaf_id
            if color:
                bd["color"] = col_hex
            return (float(lnd["x"]), float(lnd["y"]), ux_b, uy_b)

        def _append_stub_from(anchor_id: str) -> Tuple[float, float, float, float]:
            and_nd = self._nodes[anchor_id]
            nbs_a = adj.get(anchor_id, [])
            # When extending from a terminal protic label (OH/SH/NH2), reduce valence H naturally (OH -> O, SH -> S, NH2 -> NH)
            if len(nbs_a) == 1:
                spans_a = and_nd.get("label_spans") or []
                lbl_a = "".join(sp.text for sp in spans_a).strip() if spans_a else ""
                el_a_cur = int(and_nd.get("element", 6) or 6)
                if lbl_a in ("OH", "HO") or (not lbl_a and el_a_cur == 8):
                    and_nd["element"] = 8
                    and_nd["num_h"] = 0
                    and_nd["node_type"] = "Element"
                    and_nd["label_spans"] = None
                    and_nd["inner_fragment"] = None
                elif lbl_a in ("SH", "HS") or (not lbl_a and el_a_cur == 16):
                    and_nd["element"] = 16
                    and_nd["num_h"] = 0
                    and_nd["node_type"] = "Element"
                    and_nd["label_spans"] = None
                    and_nd["inner_fragment"] = None
                elif lbl_a in ("NH2", "H2N") or (not lbl_a and el_a_cur == 7):
                    and_nd["element"] = 7
                    and_nd["num_h"] = 1
                    and_nd["node_type"] = "Element"
                    and_nd["label_spans"] = None
                    and_nd["inner_fragment"] = None
            d_str = str(dir or "auto").strip().lower()
            if d_str == "auto" and len(nbs_a) == 1:
                # For a 1-degree heteroatom like O/S, bend 60 deg outward from parent->anchor for a natural ether angle
                par_id = nbs_a[0][0]
                pnd = self._nodes[par_id]
                base_ang = math.atan2(float(and_nd["y"]) - float(pnd["y"]), float(and_nd["x"]) - float(pnd["x"]))
                el_a = int(and_nd.get("element", 6) or 6)
                if el_a in (7, 8, 16):
                    cx_m, cy_m = self.ring_cx, self.ring_cy
                    cands = [base_ang + math.radians(60.0), base_ang - math.radians(60.0)]
                    best_a = max(
                        cands,
                        key=lambda a: math.hypot(
                            float(and_nd["x"]) + stub_len * math.cos(a) - cx_m,
                            float(and_nd["y"]) + stub_len * math.sin(a) - cy_m,
                        ),
                    )
                    ang_deg = math.degrees(best_a)
                else:
                    ang_deg = math.degrees(base_ang)
            else:
                ang_deg, _ = self._resolve_attach_angle(anchor_id, dir, is_wavy=False)
            eff_disp = _norm_disp(display)
            rad = math.radians(ang_deg)
            ux_s, uy_s = math.cos(rad), math.sin(rad)
            tip_id = self._add_node_and_bond(
                anchor_id,
                stub_len * ux_s,
                stub_len * uy_s,
                label=None,
                element=6,
                order=1,
                display=eff_disp,
                color=col_hex,
            )
            self._nodes[tip_id]["is_truncation_tip"] = True
            tnd = self._nodes[tip_id]
            return (float(tnd["x"]), float(tnd["y"]), ux_s, uy_s)

        nbs = adj.get(nid, [])
        if replace is not None and str(replace).strip():
            term_nbs = [(nb_id, bd) for nb_id, bd in nbs if len(adj.get(nb_id, [])) == 1]
            matches = [(nb_id, bd) for nb_id, bd in term_nbs if _node_matches_query(nb_id, str(replace))]
            if str(replace).strip().lower() == "auto" and len(matches) > 1:
                het_matches = [
                    (nb_id, bd)
                    for nb_id, bd in matches
                    if int(self._nodes[nb_id].get("element", 6) or 6) != 6
                    or self._nodes[nb_id].get("label_spans")
                ]
                if het_matches:
                    matches = het_matches
            if not matches:
                raise ValueError(
                    f"Mol.truncate(site={site!r}, replace={replace!r}): no matching 1-degree terminal neighbor found on {site!r}."
                )
            target_nb, target_bd = matches[0]
            if keep_atom:
                tip_x, tip_y, ux, uy = _append_stub_from(target_nb)
            else:
                tip_x, tip_y, ux, uy = _convert_terminal_to_stub(nid, target_nb, target_bd)
        elif len(nbs) == 1 and (not keep_atom) and str(dir or "auto").strip().lower() == "auto":
            parent_id, bd_p = nbs[0]
            tip_x, tip_y, ux, uy = _convert_terminal_to_stub(parent_id, nid, bd_p)
        else:
            tip_x, tip_y, ux, uy = _append_stub_from(nid)

        # Perpendicular native CDXML LineType="Wavy" scission bar flush at stub tip
        px, py = -uy, ux
        half_w = 0.5 * max(0.35, float(wave_len_bl)) * bl
        cx_w = tip_x + ux * (0.03 * bl)
        cy_w = tip_y + uy * (0.03 * bl)
        self._decorations.append(
            {
                "kind": "line",
                "line_type": "Wavy",
                "x1": cx_w - px * half_w,
                "y1": cy_w - py * half_w,
                "x2": cx_w + px * half_w,
                "y2": cy_w + py * half_w,
                "line_width": lw,
                "color": col_hex,
            }
        )
        return self

    # ------------------------------------------------------------------
    # Rigid & Symmetry Transforms
    # ------------------------------------------------------------------

    def _translate(self, dx: float, dy: float) -> "Mol":
        if abs(dx) < 1e-9 and abs(dy) < 1e-9:
            return self
        for nd in self._nodes.values():
            nd["x"] += dx
            nd["y"] += dy
            if nd.get("inner_fragment") is not None:
                _shift_xml_subtree(nd["inner_fragment"], dx, dy)
        for dec in self._decorations:
            if dec.get("kind") in ("bracket", "line"):
                dec["x1"] += dx
                dec["y1"] += dy
                dec["x2"] += dx
                dec["y2"] += dy
            elif dec.get("kind") == "highlight_poly":
                dec["points"] = [(px + dx, py + dy) for px, py in dec.get("points", ())]
            elif dec.get("kind") == "orbital":
                dec["x"] += dx
                dec["y"] += dy
                dec["tip_x"] += dx
                dec["tip_y"] += dy
            elif dec.get("kind") == "symbol":
                dec["x"] += dx
                dec["y"] += dy
                if "x2" in dec:
                    dec["x2"] += dx
                if "y2" in dec:
                    dec["y2"] += dy
            else:
                dec["x"] += dx
                dec["y"] += dy
        return self

    def _try_3d_restamp_flip(self, axis: str) -> bool:
        """Re-stamp true 3D chair/sugar templates (rotate_180_h/v); preserve 2D rotations and active bond_length."""
        if not self._stamp_recipe:
            return False
        rec_raw = self._stamp_recipe
        # True 3D restamp is only for 3D carbohydrate/chair templates; plain 2D molecules use fast 2D flip
        # so custom rotations, stylesheet bond_length scaling, and edits are never wiped!
        is_3d_sugar = bool(
            rec_raw.get("sugar_spec")
            or rec_raw.get("conformer")
            or rec_raw.get("oxocarbenium_conformer")
            or rec_raw.get("template")
            or (self._scaffold_summary and any(s.get("conformer") for s in self._scaffold_summary))
        )
        if not is_3d_sugar:
            return False
        if any(t.get("op") == "rotate" for t in self._transform_history):
            return False
        cur_tr = str(rec_raw.get("transform") or "").strip().lower()
        if axis == "h":
            next_tr = None if cur_tr == "rotate_180_h" else "rotate_180_h"
        else:
            next_tr = None if cur_tr == "rotate_180_v" else "rotate_180_v"
        old_cx, old_cy = self.ring_cx, self.ring_cy
        old_bl = float(self.bond_length or _DEFAULT_BL)
        old_ls = float(self.label_size or 11.0)
        rec = copy.deepcopy(rec_raw)
        saved_edits = [
            (mname, tuple(a.clone() if isinstance(a, Mol) else copy.deepcopy(a) for a in args), copy.deepcopy(kw))
            for mname, args, kw in self._edit_log
        ]
        try:
            fresh = Mol.stamp(
                rec["smiles_or_template"],
                smiles=rec["smiles"],
                template=rec["template"],
                sugar_spec=rec.get("sugar_spec"),
                subs=rec.get("subs"),
                acetals=rec.get("acetals"),
                anomeric_quat=rec.get("anomeric_quat"),
                conformer=rec["conformer"],
                oxocarbenium_conformer=rec["oxocarbenium_conformer"],
                dummy_labels=rec["dummy_labels"],
                scaffolds=rec["scaffolds"],
                protect=rec["protect"],
                c1=rec.get("c1"),
                c1_dir=str(rec.get("c1_dir") or "auto"),
                counterion=rec.get("counterion"),
                keep=rec["keep"],
                transform=next_tr,
                style_pack=rec["style_pack"],
                explicit_heteroatom_me=rec["explicit_heteroatom_me"],
                anhydride_shorthand=rec.get("anhydride_shorthand"),
                **(rec.get("kwargs") or {}),
            )
            fresh._replaying = True
            try:
                for mname, args, kw in saved_edits:
                    getattr(fresh, mname)(*args, **kw)
            finally:
                fresh._replaying = False
            fresh._edit_log = saved_edits
            if abs(float(fresh.bond_length or _DEFAULT_BL) - old_bl) > 0.05 and float(fresh.bond_length or _DEFAULT_BL) > 1e-3:
                sc = old_bl / float(fresh.bond_length or _DEFAULT_BL)
                fcx, fcy = fresh.ring_cx, fresh.ring_cy
                for nd_f in fresh._nodes.values():
                    nd_f["x"] = fcx + (float(nd_f["x"]) - fcx) * sc
                    nd_f["y"] = fcy + (float(nd_f["y"]) - fcy) * sc
                    nd_f["label_size"] = old_ls
                for dec_f in fresh._decorations:
                    if "x" in dec_f:
                        dec_f["x"] = fcx + (float(dec_f["x"]) - fcx) * sc
                    if "y" in dec_f:
                        dec_f["y"] = fcy + (float(dec_f["y"]) - fcy) * sc
                fresh.bond_length = old_bl
                fresh.label_size = old_ls
            fresh._translate(old_cx - fresh.ring_cx, old_cy - fresh.ring_cy)
        except Exception:
            return False

        self._nodes = fresh._nodes
        self._bonds = fresh._bonds
        self._decorations = fresh._decorations
        self._role_ids = fresh._role_ids
        self._next_id_num = fresh._next_id_num
        self._stamp_recipe = fresh._stamp_recipe
        self._edit_log = fresh._edit_log
        self._scaffold_summary = fresh._scaffold_summary
        return True

    def flip_chair(self, conformer: Optional[str] = None) -> "Mol":
        """Switch pyranose conformer in-place (default toggles 4C1 <-> 1C4 / 5C2 <-> 2C5 / 4H3 <-> 3H4) preserving position & edits."""
        if not self._stamp_recipe:
            raise RuntimeError("Mol.flip_chair requires a stamped Mol with preserved source provenance.")
        cur_conf = ""
        if self._scaffold_summary:
            cur_conf = str(self._scaffold_summary[0].get("conformer") or "").strip().upper()
        if not cur_conf:
            cur_conf = str(self._stamp_recipe.get("conformer") or "4C1").strip().upper()

        if conformer is not None and str(conformer).strip():
            target_conf = str(conformer).strip()
        else:
            flip_pairs = {
                "4C1": "1C4",
                "5C2": "2C5",
                "1C4": "4C1",
                "2C5": "4C1",
                "4H3": "3H4",
                "3H4": "4H3",
                "4H5": "5H4",
                "5H4": "4H5",
            }
            target_conf = flip_pairs.get(cur_conf, "1C4")

        old_cx, old_cy = self.ring_cx, self.ring_cy
        rec = copy.deepcopy(self._stamp_recipe)
        ss = copy.deepcopy(rec.get("sugar_spec"))
        if isinstance(ss, dict) and "residues" not in ss:
            ss["conformer"] = target_conf
        saved_edits = [
            (mname, tuple(a.clone() if isinstance(a, Mol) else copy.deepcopy(a) for a in args), copy.deepcopy(kw))
            for mname, args, kw in self._edit_log
        ]
        fresh = Mol.stamp(
            rec["smiles_or_template"],
            smiles=rec["smiles"],
            template=rec["template"],
            sugar_spec=ss,
            subs=rec.get("subs"),
            acetals=rec.get("acetals"),
            anomeric_quat=rec.get("anomeric_quat"),
            conformer=target_conf,
            oxocarbenium_conformer=target_conf if target_conf.upper() in ("4H3", "3H4", "4E", "B25") else rec["oxocarbenium_conformer"],
            dummy_labels=rec["dummy_labels"],
            scaffolds=rec["scaffolds"],
            protect=rec["protect"],
            c1=rec.get("c1"),
            c1_dir=str(rec.get("c1_dir") or "auto"),
            counterion=rec.get("counterion"),
            keep=rec["keep"],
            transform=rec.get("transform"),
            style_pack=rec["style_pack"],
            explicit_heteroatom_me=rec["explicit_heteroatom_me"],
            anhydride_shorthand=rec.get("anhydride_shorthand"),
            **(rec.get("kwargs") or {}),
        )
        fresh._replaying = True
        try:
            for mname, args, kw in saved_edits:
                getattr(fresh, mname)(*args, **kw)
        finally:
            fresh._replaying = False
        fresh._edit_log = saved_edits
        fresh._translate(old_cx - fresh.ring_cx, old_cy - fresh.ring_cy)

        self._nodes = fresh._nodes
        self._bonds = fresh._bonds
        self._decorations = fresh._decorations
        self._role_ids = fresh._role_ids
        self._next_id_num = fresh._next_id_num
        self._stamp_recipe = fresh._stamp_recipe
        self._edit_log = fresh._edit_log
        self._scaffold_summary = fresh._scaffold_summary
        self._transform_history.append({"op": "flip_chair", "conformer": target_conf})
        return self

    def flip_h(self, *, preserve_stereo: bool = True) -> "Mol":
        """True 3D horizontal flip (`transform="rotate_180_h"`, solid front bold) with 2D chirality-preserving fallback."""
        self._transform_history.append({"op": "flip_h", "preserve_stereo": bool(preserve_stereo)})
        if preserve_stereo and self._try_3d_restamp_flip("h"):
            return self
        cx = self.ring_cx
        for nd in self._nodes.values():
            nd["x"] = 2.0 * cx - nd["x"]
            if nd.get("inner_fragment") is not None:
                _transform_xml_subtree(nd["inner_fragment"], lambda x, y: (2.0 * cx - x, y))
            j = (nd.get("label_just") or "").strip().lower()
            if j == "left":
                nd["label_just"] = "Right"
                nd["label_offset"] = _label_anchor_offset("Right", nd.get("label_size", self.label_size))
            elif j == "right":
                nd["label_just"] = "Left"
                nd["label_offset"] = _label_anchor_offset("Left", nd.get("label_size", self.label_size))
        for bd in self._bonds:
            if preserve_stereo and bd.get("display") in _WEDGE_SWAP:
                bd["display"] = _WEDGE_SWAP[bd["display"]]
            dp = bd.get("double_position", "")
            if dp == "Left":
                bd["double_position"] = "Right"
            elif dp == "Right":
                bd["double_position"] = "Left"
        for dec in self._decorations:
            if dec.get("kind") == "bracket":
                nx1, nx2 = 2.0 * cx - dec["x1"], 2.0 * cx - dec["x2"]
                # Swap p1 <-> p2 so inward-facing curved/square bracket flips cleanly across vertical axis
                dec["x1"], dec["y1"], dec["x2"], dec["y2"] = nx2, dec["y2"], nx1, dec["y1"]
            elif dec.get("kind") == "line":
                dec["x1"] = 2.0 * cx - dec["x1"]
                dec["x2"] = 2.0 * cx - dec["x2"]
            elif dec.get("kind") == "orbital":
                dec["x"] = 2.0 * cx - dec["x"]
                dec["tip_x"] = 2.0 * cx - dec["tip_x"]
            elif dec.get("kind") == "symbol":
                dec["x"] = 2.0 * cx - dec["x"]
                if "x2" in dec:
                    dec["x2"] = 2.0 * cx - dec["x2"]
            else:
                dec["x"] = 2.0 * cx - dec["x"]
                if dec.get("just") == "Left":
                    dec["just"] = "Right"
                elif dec.get("just") == "Right":
                    dec["just"] = "Left"
        return self

    def flip_v(self, *, preserve_stereo: bool = True) -> "Mol":
        """True 3D vertical flip (`transform="rotate_180_v"`, solid front bold) with 2D chirality-preserving fallback."""
        self._transform_history.append({"op": "flip_v", "preserve_stereo": bool(preserve_stereo)})
        if preserve_stereo and self._try_3d_restamp_flip("v"):
            return self
        cy = self.ring_cy
        for nd in self._nodes.values():
            nd["y"] = 2.0 * cy - nd["y"]
            if nd.get("inner_fragment") is not None:
                _transform_xml_subtree(nd["inner_fragment"], lambda x, y: (x, 2.0 * cy - y))
        for bd in self._bonds:
            if preserve_stereo and bd.get("display") in _WEDGE_SWAP:
                bd["display"] = _WEDGE_SWAP[bd["display"]]
            dp = bd.get("double_position", "")
            if dp == "Left":
                bd["double_position"] = "Right"
            elif dp == "Right":
                bd["double_position"] = "Left"
        for dec in self._decorations:
            if dec.get("kind") == "bracket":
                ny1, ny2 = 2.0 * cy - dec["y1"], 2.0 * cy - dec["y2"]
                dec["x1"], dec["y1"], dec["x2"], dec["y2"] = dec["x2"], ny2, dec["x1"], ny1
            elif dec.get("kind") == "line":
                dec["y1"] = 2.0 * cy - dec["y1"]
                dec["y2"] = 2.0 * cy - dec["y2"]
            elif dec.get("kind") == "orbital":
                dec["y"] = 2.0 * cy - dec["y"]
                dec["tip_y"] = 2.0 * cy - dec["tip_y"]
            elif dec.get("kind") == "symbol":
                dec["y"] = 2.0 * cy - dec["y"]
                if "y2" in dec:
                    dec["y2"] = 2.0 * cy - dec["y2"]
            else:
                dec["y"] = 2.0 * cy - dec["y"]
        return self

    def rotate(self, deg: float) -> "Mol":
        """Rotate molecule clockwise by `deg` degrees (screen y-down) around its center."""
        self._transform_history.append({"op": "rotate", "deg": float(deg)})
        cx, cy = self.ring_cx, self.ring_cy
        rad = math.radians(float(deg))
        c, s = math.cos(rad), math.sin(rad)

        def rot_pt(x: float, y: float) -> Tuple[float, float]:
            dx, dy = x - cx, y - cy
            return (cx + dx * c - dy * s, cy + dx * s + dy * c)

        for nd in self._nodes.values():
            nd["x"], nd["y"] = rot_pt(nd["x"], nd["y"])
            if nd.get("inner_fragment") is not None:
                _transform_xml_subtree(nd["inner_fragment"], rot_pt)
        for dec in self._decorations:
            if dec.get("kind") in ("bracket", "line"):
                dec["x1"], dec["y1"] = rot_pt(dec["x1"], dec["y1"])
                dec["x2"], dec["y2"] = rot_pt(dec["x2"], dec["y2"])
            elif dec.get("kind") == "highlight_poly":
                dec["points"] = [rot_pt(px, py) for px, py in dec.get("points", ())]
            elif dec.get("kind") == "orbital":
                dec["x"], dec["y"] = rot_pt(dec["x"], dec["y"])
                dec["tip_x"], dec["tip_y"] = rot_pt(dec["tip_x"], dec["tip_y"])
            elif dec.get("kind") == "symbol":
                dec["x"], dec["y"] = rot_pt(dec["x"], dec["y"])
                if "x2" in dec and "y2" in dec:
                    dec["x2"], dec["y2"] = rot_pt(dec["x2"], dec["y2"])
            else:
                dec["x"], dec["y"] = rot_pt(dec["x"], dec["y"])
        return self

    # ------------------------------------------------------------------
    # True Visual Ink Bounding Box
    # ------------------------------------------------------------------

    def visual_bbox(self) -> Tuple[float, float, float, float]:
        """Compute accurate true visual ink bounds (x0, y0, x1, y1) including all labels & decorations."""
        xs: List[float] = []
        ys: List[float] = []
        adj = self._adj_map()

        for nid, nd in self._nodes.items():
            x, y = float(nd["x"]), float(nd["y"])
            xs.extend([x - 1.5, x + 1.5])
            ys.extend([y - 1.5, y + 1.5])

            spans = nd.get("label_spans")
            sz = float(nd.get("label_size", self.label_size))
            if spans:
                just = nd.get("label_just") or "Left"
                ox, oy = nd.get("label_offset") or _label_anchor_offset(just, sz)
                bx0, by0, bx1, by1 = measure_rich_bbox(
                    spans,
                    x + ox,
                    y + oy,
                    just=just,
                    default_size=sz,
                )
                xs.extend([bx0, bx1])
                ys.extend([by0, by1])
            elif nd["element"] not in (0, 6):
                # Implicit heteroatom label (O, OH, HO, NH2, Br, Cl, etc.)
                sym = _element_symbol(nd["element"])
                if sym:
                    nbs = adj.get(nid, [])
                    bo_sum = sum(
                        float(bd["order"])
                        for _, bd in nbs
                        if str(bd.get("order", "1")).replace(".", "", 1).isdigit()
                    )
                    num_h = nd.get("num_h")
                    if num_h is None:
                        shells = {7: 3, 8: 2, 9: 1, 15: 3, 16: 2, 17: 1, 35: 1, 53: 1}
                        base_v = shells.get(nd["element"], 0)
                        num_h = max(0, int(round(base_v + nd.get("charge", 0) - bo_sum))) if base_v else 0
                    disp = sym + (f"H{num_h}" if num_h > 1 else ("H" if num_h == 1 else ""))
                    w_h = sum(estimate_char_width(ch, sz) for ch in disp)
                    if num_h > 0 and nbs:
                        avg_nx = sum(self._nodes[nb]["x"] for nb, _ in nbs) / len(nbs)
                        if x < avg_nx - 0.5:
                            xs.extend([x + 0.36 * sz - w_h, x + 0.36 * sz])
                        else:
                            xs.extend([x - 0.36 * sz, x - 0.36 * sz + w_h])
                    else:
                        xs.extend([x - 0.5 * w_h, x + 0.5 * w_h])
                    ys.extend([y - 0.45 * sz, y + 0.45 * sz])

        for dec in self._decorations:
            if dec["kind"] in ("highlight", "highlight_ring"):
                r = float(dec.get("radius", 12.0))
                xs.extend([dec["x"] - r, dec["x"] + r])
                ys.extend([dec["y"] - r, dec["y"] + r])
            elif dec["kind"] == "highlight_poly":
                for px_h, py_h in dec.get("points", ()):
                    xs.append(float(px_h))
                    ys.append(float(py_h))
            elif dec["kind"] == "cap_shape":
                rx_c = float(dec.get("rx", 12.0))
                ry_c = float(dec.get("ry", rx_c))
                xs.extend([dec["x"] - rx_c, dec["x"] + rx_c])
                ys.extend([dec["y"] - ry_c, dec["y"] + ry_c])
            elif dec["kind"] == "bracket":
                lip_pad = 6.0
                xs.extend([min(dec["x1"], dec["x2"]) - lip_pad, max(dec["x1"], dec["x2"]) + lip_pad])
                ys.extend([min(dec["y1"], dec["y2"]) - 2.0, max(dec["y1"], dec["y2"]) + 2.0])
            elif dec["kind"] == "line":
                pad_l = 4.0 if str(dec.get("line_type", "")).lower() == "wavy" else 1.5
                xs.extend([min(dec["x1"], dec["x2"]) - pad_l, max(dec["x1"], dec["x2"]) + pad_l])
                ys.extend([min(dec["y1"], dec["y2"]) - pad_l, max(dec["y1"], dec["y2"]) + pad_l])
            elif dec["kind"] == "orbital":
                ox_o, oy_o = float(dec["x"]), float(dec["y"])
                tx_o, ty_o = float(dec["tip_x"]), float(dec["tip_y"])
                l_o = math.hypot(tx_o - ox_o, ty_o - oy_o)
                bw_o = 0.38 * l_o + 2.0
                xs.extend([min(ox_o, tx_o) - bw_o, max(ox_o, tx_o) + bw_o])
                ys.extend([min(oy_o, ty_o) - bw_o, max(oy_o, ty_o) + bw_o])
                ot_o = str(dec.get("orbital_type", "")).lower()
                if ot_o in ("p", "pshaded", "pfilled"):
                    rx_o, ry_o = 2.0 * ox_o - tx_o, 2.0 * oy_o - ty_o
                    xs.extend([rx_o - bw_o, rx_o + bw_o])
                    ys.extend([ry_o - bw_o, ry_o + bw_o])
            elif dec["kind"] == "symbol":
                sx_s, sy_s = float(dec["x"]), float(dec["y"])
                pad_s = max(4.5, 0.24 * self.bond_length)
                xs.extend([sx_s - pad_s, sx_s + pad_s])
                ys.extend([sy_s - pad_s, sy_s + pad_s])
            else:
                sz_d = float(dec.get("size", 12.0))
                just_d = str(dec.get("just", "Center") or "Center")
                if dec.get("rich") or dec.get("subtype") == "counterion":
                    sp_d = parse_workbench_text(
                        str(dec["text"]),
                        default_color=str(dec.get("color") or "#000000"),
                        default_size=sz_d,
                        default_bold=bool(dec.get("bold")),
                        default_italic=bool(dec.get("italic")),
                        auto_chem=True,
                    )
                else:
                    sp_d = [RichSpan(dec["text"], bold=bool(dec.get("bold")), size=sz_d)]
                bx0, by0, bx1, by1 = measure_rich_bbox(sp_d, dec["x"], dec["y"], just=just_d, default_size=sz_d)
                rot_d = abs(float(dec.get("rotation") or 0.0)) % 180.0
                if 45.0 <= rot_d <= 135.0:
                    # Swap horizontal/vertical spans around anchor center for vertical rotated text
                    hw_r = 0.5 * (bx1 - bx0)
                    hh_r = 0.5 * (by1 - by0)
                    cx_r, cy_r = float(dec["x"]), float(dec["y"])
                    bx0, bx1 = cx_r - hh_r, cx_r + hh_r
                    by0, by1 = cy_r - hw_r, cy_r + hw_r
                xs.extend([bx0, bx1])
                ys.extend([by0, by1])

        if not xs:
            return (0.0, 0.0, 10.0, 10.0)
        return (min(xs), min(ys), max(xs), max(ys))

    # ------------------------------------------------------------------
    # Pure DTD-Valid CDXML Serialization
    # ------------------------------------------------------------------

    def to_xml_elements(
        self,
        alloc_id: Callable[[], str],
        alloc_z: Callable[[], str],
        color_table: ColorTable,
        *,
        dx: float = 0.0,
        dy: float = 0.0,
    ) -> Tuple[List[ET.Element], ET.Element, List[ET.Element]]:
        """Serialize into (bg_graphics, <fragment>, fg_decorations) shifted by (dx, dy)."""
        bg_elems: List[ET.Element] = []
        fg_elems: List[ET.Element] = []

        # 1. Background highlights (lowest Z)
        for dec in self._decorations:
            if dec["kind"] == "highlight":
                cx = dec["x"] + dx
                cy = dec["y"] + dy
                r = float(dec.get("radius", 12.0))
                cidx = color_table.register(dec["color"])
                bg_elems.append(
                    ET.Element(
                        "graphic",
                        {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "GraphicType": "Oval",
                            "OvalType": "Circle Filled",
                            "FillType": "Solid",
                            "FillOpacity": f"{float(dec.get('opacity', 0.30)):.2f}",
                            "BoundingBox": f"{cx - r:.2f} {cy - r:.2f} {cx + r:.2f} {cy + r:.2f}",
                            "Center3D": f"{cx:.2f} {cy:.2f} 0",
                            "MajorAxisEnd3D": f"{cx + r:.2f} {cy:.2f} 0",
                            "MinorAxisEnd3D": f"{cx:.2f} {cy + r:.2f} 0",
                            "color": str(cidx),
                        },
                    )
                )
                if dec.get("stroke"):
                    scidx_h = color_table.register(str(dec["stroke"]))
                    s_attr_h: Dict[str, str] = {
                        "id": alloc_id(),
                        "Z": alloc_z(),
                        "GraphicType": "Oval",
                        "OvalType": "Circle",
                        "FillType": "None",
                        "BoundingBox": f"{cx - r:.2f} {cy - r:.2f} {cx + r:.2f} {cy + r:.2f}",
                        "Center3D": f"{cx:.2f} {cy:.2f} 0",
                        "MajorAxisEnd3D": f"{cx + r:.2f} {cy:.2f} 0",
                        "MinorAxisEnd3D": f"{cx:.2f} {cy + r:.2f} 0",
                        "LineWidth": f"{float(dec.get('line_width', 1.15)):.2f}",
                        "color": str(scidx_h),
                    }
                    if dec.get("dashed"):
                        s_attr_h["LineType"] = "Dashed"
                    bg_elems.append(ET.Element("graphic", s_attr_h))
            elif dec["kind"] == "highlight_poly":
                pts_hp = [(float(px_h) + dx, float(py_h) + dy) for px_h, py_h in dec.get("points", ())]
                if len(pts_hp) >= 3:
                    xs_h = [p[0] for p in pts_hp]
                    ys_h = [p[1] for p in pts_hp]
                    cpts_s = " ".join(f"{p[0]:.2f} {p[1]:.2f}" for p in pts_hp)
                    cidx = color_table.register(dec["color"])
                    bg_elems.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Polygon",
                                "FillType": "Solid",
                                "FillOpacity": f"{float(dec.get('opacity', 0.30)):.2f}",
                                "BoundingBox": f"{min(xs_h):.2f} {min(ys_h):.2f} {max(xs_h):.2f} {max(ys_h):.2f}",
                                "CurvePoints": cpts_s,
                                "color": str(cidx),
                            },
                        )
                    )
                    if dec.get("stroke"):
                        scidx = color_table.register(str(dec["stroke"]))
                        bg_elems.append(
                            ET.Element(
                                "graphic",
                                {
                                    "id": alloc_id(),
                                    "Z": alloc_z(),
                                    "GraphicType": "Polygon",
                                    "FillType": "None",
                                    "BoundingBox": f"{min(xs_h):.2f} {min(ys_h):.2f} {max(xs_h):.2f} {max(ys_h):.2f}",
                                    "CurvePoints": cpts_s,
                                    "LineWidth": f"{float(dec.get('line_width', 1.3)):.2f}",
                                    "color": str(scidx),
                                },
                            )
                        )
            elif dec["kind"] == "orbital":
                cidx = color_table.register(dec.get("color", "#000000"))
                ox_o = float(dec["x"]) + dx
                oy_o = float(dec["y"]) + dy
                tx_o = float(dec["tip_x"]) + dx
                ty_o = float(dec["tip_y"]) + dy
                l_o = math.hypot(tx_o - ox_o, ty_o - oy_o)
                otype_str = str(dec.get("orbital_type", "lobeShaded"))
                ot_low = otype_str.lower()
                if ot_low in ("s", "sshaded", "sfilled"):
                    r_sp = max(4.0, l_o)
                    orb_attr: Dict[str, str] = {
                        "id": alloc_id(),
                        "Z": alloc_z(),
                        "GraphicType": "Orbital",
                        "OvalType": "Circle Shaded" if "shaded" in ot_low else "Circle Filled",
                        "OrbitalType": otype_str,
                        "Center3D": f"{ox_o:.2f} {oy_o:.2f} 0",
                        "MajorAxisEnd3D": f"{ox_o + r_sp:.2f} {oy_o:.2f} 0",
                        "MinorAxisEnd3D": f"{ox_o:.2f} {oy_o + r_sp:.2f} 0",
                        "BoundingBox": f"{ox_o - r_sp:.2f} {oy_o - r_sp:.2f} {ox_o + r_sp:.2f} {oy_o + r_sp:.2f}",
                        "LineWidth": f"{float(dec.get('line_width', 1.15)):.2f}",
                        "color": str(cidx),
                    }
                else:
                    bw_o = 0.38 * l_o
                    orb_attr = {
                        "id": alloc_id(),
                        "Z": alloc_z(),
                        "GraphicType": "Orbital",
                        "OrbitalType": otype_str,
                        "Center3D": f"{ox_o:.2f} {oy_o:.2f} 0",
                        "MajorAxisEnd3D": f"{tx_o:.2f} {ty_o:.2f} 0",
                        "BoundingBox": (
                            f"{min(ox_o, tx_o) - bw_o:.2f} {min(oy_o, ty_o) - bw_o:.2f} "
                            f"{max(ox_o, tx_o) + bw_o:.2f} {max(oy_o, ty_o) + bw_o:.2f}"
                        ),
                        "LineWidth": f"{float(dec.get('line_width', 1.15)):.2f}",
                        "color": str(cidx),
                    }
                bg_elems.append(ET.Element("graphic", orb_attr))

        # 2. Molecular <fragment>
        frag = ET.Element("fragment", {"id": alloc_id()})
        node_id_map: Dict[str, str] = {}
        bond_id_map: Dict[str, str] = {}

        for nid in self._nodes:
            node_id_map[nid] = alloc_id()
        # Emit bonds in ascending original Z order so CrossingBonds preserve exact front/rear layering!
        ordered_bonds = sorted(enumerate(self._bonds), key=lambda pair: (int(pair[1].get("z", 1) or 1), pair[0]))
        for idx_b, bd in ordered_bonds:
            old_bid = bd.get("id") or f"b_{idx_b}"
            bond_id_map[old_bid] = alloc_id()

        for nid, nd in self._nodes.items():
            x = nd["x"] + dx
            y = nd["y"] + dy
            cidx = color_table.register(nd["color"])
            n_attr: Dict[str, str] = {
                "id": node_id_map[nid],
                "p": f"{x:.2f} {y:.2f}",
                "Z": alloc_z(),
            }
            nt = nd.get("node_type", "Element")
            if nt and nt != "Element":
                n_attr["NodeType"] = nt
            if nt == "Fragment":
                n_attr["NeedsClean"] = "yes"
            el = int(nd.get("element", 6))
            if el not in (0, 6) and nt == "Element":
                n_attr["Element"] = str(el)
            chg = int(nd.get("charge", 0) or 0)
            if chg:
                n_attr["Charge"] = str(chg)
            rad = int(nd.get("radical", 0) or 0)
            if rad == 1:
                n_attr["Radical"] = "Doublet"
            elif rad >= 2:
                n_attr["Radical"] = "Triplet"
            iso = int(nd.get("isotope", 0) or 0)
            if iso:
                n_attr["Isotope"] = str(iso)
            if nd.get("num_h") is not None and nt == "Element":
                n_attr["NumHydrogens"] = str(int(nd["num_h"]))
            if nd.get("label_just"):
                n_attr["LabelJustification"] = str(nd["label_just"])
            if nd.get("label_display"):
                n_attr["LabelDisplay"] = str(nd["label_display"])
            if cidx != 3:
                n_attr["color"] = str(cidx)

            n_el = ET.SubElement(frag, "n", n_attr)

            # Folded superatom inner <fragment> (if preserved from stamp)
            if nd.get("inner_fragment") is not None and nt == "Fragment":
                inn_c = copy.deepcopy(nd["inner_fragment"])
                inn_c.tail = None
                _shift_xml_subtree(inn_c, dx, dy)
                inner_id_map: Dict[str, str] = {}
                for sub_el in inn_c.iter():
                    if "id" in sub_el.attrib:
                        old_s = sub_el.attrib["id"]
                        new_s = alloc_id()
                        inner_id_map[old_s] = new_s
                        sub_el.attrib["id"] = new_s
                    if "Z" in sub_el.attrib:
                        sub_el.attrib["Z"] = alloc_z()
                for sub_b in inn_c.findall("b"):
                    if sub_b.attrib.get("B") in inner_id_map:
                        sub_b.attrib["B"] = inner_id_map[sub_b.attrib["B"]]
                    if sub_b.attrib.get("E") in inner_id_map:
                        sub_b.attrib["E"] = inner_id_map[sub_b.attrib["E"]]
                n_el.append(inn_c)

            # Explicit rich label <t> WITH exact baseline p="{tx} {ty}" so cdxml_to_vector_doc NEVER clips!
            spans = nd.get("label_spans")
            if spans:
                just = nd.get("label_just") or "Left"
                sz = float(nd.get("label_size", self.label_size))
                ox, oy = nd.get("label_offset") or _label_anchor_offset(just, sz)
                tx = x + ox
                ty = y + oy
                t_attrs = {
                    "p": f"{tx:.2f} {ty:.2f}",
                    "Justification": just,
                    "LabelJustification": just,
                    "LabelAlignment": just,
                }
                if nd.get("label_line_height") is not None:
                    t_attrs["LineHeight"] = f"{float(nd['label_line_height']):.3f}"
                t_el = ET.SubElement(n_el, "t", t_attrs)
                spans_to_s_elements(t_el, spans, color_table, default_size=sz)

        # Emit bonds in ascending original Z order so CrossingBonds preserve exact front/rear layering!
        ordered_bonds = sorted(enumerate(self._bonds), key=lambda pair: (int(pair[1].get("z", 1) or 1), pair[0]))
        for idx_b, bd in ordered_bonds:
            if bd["b"] not in node_id_map or bd["e"] not in node_id_map:
                continue
            old_bid = bd.get("id") or f"b_{idx_b}"
            cidx = color_table.register(bd["color"])
            b_attr: Dict[str, str] = {
                "id": bond_id_map[old_bid],
                "Z": alloc_z(),
                "B": node_id_map[bd["b"]],
                "E": node_id_map[bd["e"]],
            }
            ord_s = str(bd.get("order", "1"))
            if ord_s and ord_s != "1":
                b_attr["Order"] = ord_s
            if bd.get("display"):
                b_attr["Display"] = str(bd["display"])
            if bd.get("double_position") in ("Left", "Right", "Center"):
                b_attr["DoublePosition"] = str(bd["double_position"])
            if bd.get("line_width") is not None:
                b_attr["LineWidth"] = f"{float(bd['line_width']):.2f}"
            if bd.get("bold_width") is not None:
                b_attr["BoldWidth"] = f"{float(bd['bold_width']):.2f}"
            if bd.get("bond_spacing") is not None:
                b_attr["BondSpacing"] = f"{float(bd['bond_spacing']):.1f}"
            if bd.get("hash_spacing") is not None:
                b_attr["HashSpacing"] = f"{float(bd['hash_spacing']):.2f}"
            if bd.get("dash_pattern"):
                dp_b = bd["dash_pattern"]
                b_attr["DashPattern"] = ",".join(f"{float(v):.1f}" for v in dp_b) if isinstance(dp_b, (list, tuple)) else str(dp_b)
            if bd.get("stroke_opacity") is not None and float(bd["stroke_opacity"]) < 0.999:
                b_attr["StrokeOpacity"] = f"{float(bd['stroke_opacity']):.3f}"
            if cidx != 3:
                b_attr["color"] = str(cidx)
            if bd.get("end_color"):
                ecidx = color_table.register(str(bd["end_color"]))
                if ecidx != cidx:
                    b_attr["EndColor"] = str(ecidx)
            cbs = [bond_id_map[cb] for cb in (bd.get("crossing_bonds") or []) if cb in bond_id_map]
            if cbs:
                b_attr["CrossingBonds"] = " ".join(cbs)
            ET.SubElement(frag, "b", b_attr)

        # Lookup map from unordered node pair -> emitted CDXML bond ID for native <bracketedgroup> binding
        pair_to_bond_id: Dict[Tuple[str, str], str] = {}
        for bd in self._bonds:
            old_bid = bd["id"]
            if old_bid in bond_id_map:
                pair_to_bond_id[(bd["b"], bd["e"])] = bond_id_map[old_bid]
                pair_to_bond_id[(bd["e"], bd["b"])] = bond_id_map[old_bid]
        bracket_groups: Dict[str, Dict[str, Any]] = {}

        # 3. Foreground decorations (•, ••, ⊕, ⊖, wavy lines, symmetric-anhydride brackets & repeat counts)
        for dec in self._decorations:
            if dec["kind"] == "line":
                cidx = color_table.register(dec.get("color", "#000000"))
                l_attr: Dict[str, str] = {
                    "id": alloc_id(),
                    "Z": alloc_z(),
                    "GraphicType": "Line",
                    "BoundingBox": (
                        f"{dec['x1'] + dx:.2f} {dec['y1'] + dy:.2f} "
                        f"{dec['x2'] + dx:.2f} {dec['y2'] + dy:.2f}"
                    ),
                    "color": str(cidx),
                    "LineWidth": f"{float(dec.get('line_width', 1.59)):.2f}",
                }
                if dec.get("line_type"):
                    l_attr["LineType"] = str(dec["line_type"])
                fg_elems.append(ET.Element("graphic", l_attr))
            elif dec["kind"] == "bracket":
                cidx = color_table.register(dec.get("color", "#000000"))
                gid_br = alloc_id()
                fg_elems.append(
                    ET.Element(
                        "graphic",
                        {
                            "id": gid_br,
                            "Z": alloc_z(),
                            "GraphicType": "Bracket",
                            "BracketType": str(dec.get("bracket_type", "Round")),
                            "LipSize": f"{float(dec.get('lip_size', 60.0)):.0f}",
                            "BoundingBox": (
                                f"{dec['x1'] + dx:.2f} {dec['y1'] + dy:.2f} "
                                f"{dec['x2'] + dx:.2f} {dec['y2'] + dy:.2f}"
                            ),
                            "color": str(cidx),
                            "LineWidth": f"{float(dec.get('line_width', 1.30)):.2f}",
                        },
                    )
                )
                gkey = dec.get("group_key")
                if gkey:
                    grp = bracket_groups.setdefault(
                        str(gkey),
                        {
                            "subscript": str(dec.get("subscript", "n") or "n"),
                            "inner_atoms": list(dec.get("inner_atoms") or ()),
                            "attachments": [],
                        },
                    )
                    cb = dec.get("cut_bond")
                    bid_cb = pair_to_bond_id.get((cb[0], cb[1])) if isinstance(cb, (list, tuple)) and len(cb) == 2 else None
                    ia_nid = dec.get("inner_atom")
                    ia_id = node_id_map.get(str(ia_nid)) if ia_nid else None
                    grp["attachments"].append((gid_br, bid_cb, ia_id))
            elif dec["kind"] == "symbol":
                cidx = color_table.register(dec.get("color", "#000000"))
                sx_s = float(dec["x"]) + dx
                sy_s = float(dec["y"]) + dy
                x2_s = float(dec.get("x2", dec["x"] + 4.0)) + dx
                y2_s = float(dec.get("y2", dec["y"] + 4.0)) + dy
                fg_elems.append(
                    ET.Element(
                        "graphic",
                        {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "GraphicType": "Symbol",
                            "SymbolType": str(dec.get("symbol_type", "Electron")),
                            "BoundingBox": f"{sx_s:.2f} {sy_s:.2f} {x2_s:.2f} {y2_s:.2f}",
                            "color": str(cidx),
                        },
                    )
                )
            elif dec["kind"] == "highlight_ring":
                cx_r = float(dec["x"]) + dx
                cy_r = float(dec["y"]) + dy
                r_r = float(dec.get("radius", 10.0))
                cidx = color_table.register(dec.get("color", "#B83227"))
                r_attr = {
                    "id": alloc_id(),
                    "Z": alloc_z(),
                    "GraphicType": "Oval",
                    "OvalType": "Circle",
                    "FillType": "None",
                    "Center3D": f"{cx_r:.2f} {cy_r:.2f} 0",
                    "MajorAxisEnd3D": f"{cx_r + r_r:.2f} {cy_r:.2f} 0",
                    "MinorAxisEnd3D": f"{cx_r:.2f} {cy_r + r_r:.2f} 0",
                    "BoundingBox": f"{cx_r - r_r:.2f} {cy_r - r_r:.2f} {cx_r + r_r:.2f} {cy_r + r_r:.2f}",
                    "LineWidth": f"{float(dec.get('line_width', 1.5)):.2f}",
                    "color": str(cidx),
                }
                if dec.get("dashed"):
                    r_attr["LineType"] = "Dashed"
                fg_elems.append(ET.Element("graphic", r_attr))
            elif dec["kind"] == "cap_shape":
                cx_c = float(dec["x"]) + dx
                cy_c = float(dec["y"]) + dy
                rx_c = float(dec.get("rx", 12.0))
                ry_c = float(dec.get("ry", rx_c))
                sh_c = str(dec.get("shape", "sphere")).lower()
                cidx = color_table.register(dec.get("color", "#E6D5F7"))
                lw_c = float(dec.get("line_width", 1.15))
                if sh_c in ("sphere", "resin"):
                    fg_elems.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Orbital",
                                "OvalType": "Circle Shaded",
                                "OrbitalType": "sShaded",
                                "Center3D": f"{cx_c:.2f} {cy_c:.2f} 0",
                                "MajorAxisEnd3D": f"{cx_c + rx_c:.2f} {cy_c:.2f} 0",
                                "MinorAxisEnd3D": f"{cx_c:.2f} {cy_c + ry_c:.2f} 0",
                                "BoundingBox": f"{cx_c - rx_c:.2f} {cy_c - ry_c:.2f} {cx_c + rx_c:.2f} {cy_c + ry_c:.2f}",
                                "LineWidth": f"{lw_c:.2f}",
                                "color": str(cidx),
                            },
                        )
                    )
                    if dec.get("border"):
                        bcidx = color_table.register(str(dec["border"]))
                        fg_elems.append(
                            ET.Element(
                                "graphic",
                                {
                                    "id": alloc_id(),
                                    "Z": alloc_z(),
                                    "GraphicType": "Oval",
                                    "OvalType": "Circle",
                                    "FillType": "None",
                                    "ChemSmithLayer": "foreground",
                                    "Center3D": f"{cx_c:.2f} {cy_c:.2f} 0",
                                    "MajorAxisEnd3D": f"{cx_c + rx_c:.2f} {cy_c:.2f} 0",
                                    "MinorAxisEnd3D": f"{cx_c:.2f} {cy_c + ry_c:.2f} 0",
                                    "BoundingBox": f"{cx_c - rx_c:.2f} {cy_c - ry_c:.2f} {cx_c + rx_c:.2f} {cy_c + ry_c:.2f}",
                                    "LineWidth": f"{lw_c:.2f}",
                                    "color": str(bcidx),
                                },
                            )
                        )
                elif sh_c == "circle":
                    fg_elems.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Oval",
                                "OvalType": "Circle Filled",
                                "FillType": "Solid",
                                "FillOpacity": "1.00",
                                "ChemSmithLayer": "foreground",
                                "Center3D": f"{cx_c:.2f} {cy_c:.2f} 0",
                                "MajorAxisEnd3D": f"{cx_c + rx_c:.2f} {cy_c:.2f} 0",
                                "MinorAxisEnd3D": f"{cx_c:.2f} {cy_c + ry_c:.2f} 0",
                                "BoundingBox": f"{cx_c - rx_c:.2f} {cy_c - ry_c:.2f} {cx_c + rx_c:.2f} {cy_c + ry_c:.2f}",
                                "LineWidth": "0.00",
                                "color": str(cidx),
                            },
                        )
                    )
                    if dec.get("border"):
                        bcidx = color_table.register(str(dec["border"]))
                        fg_elems.append(
                            ET.Element(
                                "graphic",
                                {
                                    "id": alloc_id(),
                                    "Z": alloc_z(),
                                    "GraphicType": "Oval",
                                    "OvalType": "Circle",
                                    "FillType": "None",
                                    "ChemSmithLayer": "foreground",
                                    "Center3D": f"{cx_c:.2f} {cy_c:.2f} 0",
                                    "MajorAxisEnd3D": f"{cx_c + rx_c:.2f} {cy_c:.2f} 0",
                                    "MinorAxisEnd3D": f"{cx_c:.2f} {cy_c + ry_c:.2f} 0",
                                    "BoundingBox": f"{cx_c - rx_c:.2f} {cy_c - ry_c:.2f} {cx_c + rx_c:.2f} {cy_c + ry_c:.2f}",
                                    "LineWidth": f"{lw_c:.2f}",
                                    "color": str(bcidx),
                                },
                            )
                        )
                elif sh_c == "capsule":
                    bb_c = f"{cx_c - rx_c:.2f} {cy_c - ry_c:.2f} {cx_c + rx_c:.2f} {cy_c + ry_c:.2f}"
                    fg_elems.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Rectangle",
                                "RectangleType": "RoundEdge Filled",
                                "FillType": "Solid",
                                "CornerRadius": "900",
                                "ChemSmithLayer": "foreground",
                                "BoundingBox": bb_c,
                                "color": str(cidx),
                                "LineWidth": "0.00",
                            },
                        )
                    )
                    if dec.get("border"):
                        bcidx = color_table.register(str(dec["border"]))
                        fg_elems.append(
                            ET.Element(
                                "graphic",
                                {
                                    "id": alloc_id(),
                                    "Z": alloc_z(),
                                    "GraphicType": "Rectangle",
                                    "RectangleType": "RoundEdge",
                                    "CornerRadius": "900",
                                    "ChemSmithLayer": "foreground",
                                    "BoundingBox": bb_c,
                                    "color": str(bcidx),
                                    "LineWidth": f"{lw_c:.2f}",
                                },
                            )
                        )
                else:
                    # Geometric placeholder polygons (square, diamond, triangle, star)
                    pts_g: List[Tuple[float, float]] = []
                    if sh_c == "square":
                        pts_g = [
                            (cx_c - rx_c, cy_c - ry_c),
                            (cx_c + rx_c, cy_c - ry_c),
                            (cx_c + rx_c, cy_c + ry_c),
                            (cx_c - rx_c, cy_c + ry_c),
                        ]
                    elif sh_c == "diamond":
                        pts_g = [
                            (cx_c, cy_c - ry_c * 1.15),
                            (cx_c + rx_c * 1.15, cy_c),
                            (cx_c, cy_c + ry_c * 1.15),
                            (cx_c - rx_c * 1.15, cy_c),
                        ]
                    elif sh_c == "triangle":
                        r_t = max(rx_c, ry_c) * 1.18
                        for kt in range(3):
                            at = math.radians(-90.0 + 120.0 * kt)
                            pts_g.append((cx_c + r_t * math.cos(at), cy_c + r_t * math.sin(at)))
                    else:  # 5-pointed star
                        r_out = max(rx_c, ry_c) * 1.20
                        r_in = r_out * 0.46
                        for ks in range(10):
                            as_r = math.radians(-90.0 + 36.0 * ks)
                            rr = r_out if ks % 2 == 0 else r_in
                            pts_g.append((cx_c + rr * math.cos(as_r), cy_c + rr * math.sin(as_r)))
                    xs_g = [p[0] for p in pts_g]
                    ys_g = [p[1] for p in pts_g]
                    cpts_g = " ".join(f"{p[0]:.2f} {p[1]:.2f}" for p in pts_g)
                    bb_g = f"{min(xs_g):.2f} {min(ys_g):.2f} {max(xs_g):.2f} {max(ys_g):.2f}"
                    fg_elems.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Polygon",
                                "FillType": "Solid",
                                "FillOpacity": "1.00",
                                "ChemSmithLayer": "foreground",
                                "BoundingBox": bb_g,
                                "CurvePoints": cpts_g,
                                "color": str(cidx),
                            },
                        )
                    )
                    if dec.get("border"):
                        bcidx = color_table.register(str(dec["border"]))
                        fg_elems.append(
                            ET.Element(
                                "graphic",
                                {
                                    "id": alloc_id(),
                                    "Z": alloc_z(),
                                    "GraphicType": "Polygon",
                                    "FillType": "None",
                                    "ChemSmithLayer": "foreground",
                                    "BoundingBox": bb_g,
                                    "CurvePoints": cpts_g,
                                    "LineWidth": f"{lw_c:.2f}",
                                    "color": str(bcidx),
                                },
                            )
                        )
                if dec.get("label"):
                    sz_c = float(dec.get("label_size", 11.0))
                    lbl_spans = parse_workbench_text(
                        str(dec["label"]),
                        default_color=str(dec.get("label_color", "#000000")),
                        default_bold=bool(dec.get("label_bold", True)),
                        default_size=sz_c,
                        auto_chem=True,
                    )
                    t_c = ET.Element(
                        "t",
                        {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "p": f"{cx_c:.2f} {cy_c + 0.34 * sz_c:.2f}",
                            "Justification": "Center",
                            "CaptionJustification": "Center",
                            "LabelJustification": "Center",
                        },
                    )
                    spans_to_s_elements(t_c, lbl_spans, color_table, default_size=sz_c)
                    fg_elems.append(t_c)
            elif dec["kind"] == "text_symbol":
                tx = dec["x"] + dx
                ty = dec["y"] + dy
                sz_d = float(dec.get("size", 12.0))
                just_d = str(dec.get("just", "Center") or "Center")
                t_attrs: Dict[str, str] = {
                    "id": alloc_id(),
                    "Z": alloc_z(),
                    "p": f"{tx:.2f} {ty:.2f}",
                    "Justification": just_d,
                    "CaptionJustification": just_d,
                    "LabelJustification": just_d,
                }
                if dec.get("rotation"):
                    t_attrs["RotationAngle"] = f"{float(dec['rotation']):.2f}"
                t_el = ET.Element("t", t_attrs)
                if dec.get("rich") or dec.get("subtype") == "counterion":
                    sp_list = parse_workbench_text(
                        str(dec["text"]),
                        default_color=str(dec["color"]),
                        default_size=sz_d,
                        default_bold=bool(dec.get("bold")),
                        default_italic=bool(dec.get("italic")),
                        auto_chem=True,
                    )
                    spans_to_s_elements(t_el, sp_list, color_table, default_size=sz_d)
                else:
                    sp = RichSpan(
                        text=str(dec["text"]),
                        color=dec["color"],
                        bold=bool(dec.get("bold")),
                        italic=bool(dec.get("italic")),
                        size=sz_d,
                    )
                    spans_to_s_elements(t_el, [sp], color_table, default_size=sz_d)
                fg_elems.append(t_el)

        # Emit native ChemDraw <bracketedgroup> (0x8017) with <bracketattachment> & <crossingbond> bindings
        for grp in bracket_groups.values():
            sub_lbl = str(grp.get("subscript", "n") or "n").strip()
            is_num_rep = False
            try:
                float(sub_lbl)
                is_num_rep = True
            except ValueError:
                is_num_rep = False
            bg_attrs: Dict[str, str] = {
                "id": alloc_id(),
                "BracketUsage": "MultipleGroup" if is_num_rep else "SRU",
            }
            if is_num_rep:
                bg_attrs["RepeatCount"] = sub_lbl
            else:
                bg_attrs["SRULabel"] = sub_lbl
            obj_ids = [node_id_map[nid] for nid in grp.get("inner_atoms", ()) if nid in node_id_map]
            if obj_ids:
                bg_attrs["BracketedObjectIDs"] = " ".join(obj_ids)
            bg_el = ET.Element("bracketedgroup", bg_attrs)
            for gid_br, bid_cb, ia_id in grp.get("attachments", ()):
                ba_el = ET.SubElement(bg_el, "bracketattachment", {"id": alloc_id(), "GraphicID": gid_br})
                if bid_cb and ia_id:
                    ET.SubElement(ba_el, "crossingbond", {"id": alloc_id(), "BondID": bid_cb, "InnerAtomID": ia_id})
            fg_elems.append(bg_el)

        return bg_elems, frag, fg_elems

    # ------------------------------------------------------------------
    # Semantic Introspection & Lossless Document Serialization (.csmith.json)
    # ------------------------------------------------------------------

    def dominant_color(self) -> str:
        """Return the most common normalized hex color across atoms and bonds."""
        counts: Dict[str, int] = {}
        for nd in self._nodes.values():
            c = normalize_hex_color(str(nd.get("color", "#000000")))
            counts[c] = counts.get(c, 0) + 1
        for bd in self._bonds:
            c = normalize_hex_color(str(bd.get("color", "#000000")))
            counts[c] = counts.get(c, 0) + 1
        if not counts:
            return "#000000"
        return max(counts.items(), key=lambda kv: kv[1])[0]

    def is_dimmed(self) -> bool:
        """Return True when the molecule's dominant color is neutral medium/light gray."""
        col = self.dominant_color()
        if len(col) == 7 and col.startswith("#"):
            r = int(col[1:3], 16)
            g = int(col[3:5], 16)
            b = int(col[5:7], 16)
            if max(r, g, b) - min(r, g, b) <= 12 and 80 <= r <= 205:
                return True
        return False

    def has_explicit_terminal_me(self) -> bool:
        """Return True if explicit 'Me' or 'CH2' terminal labels are present or show_terminal_me was applied."""
        for mname, _, _ in self._edit_log:
            if mname == "show_terminal_me":
                return True
        for nd in self._nodes.values():
            ptxt = _plain_text_of_spans(nd.get("label_spans"))
            if ptxt in ("Me", "CH2"):
                return True
        return False

    def detect_motifs(self) -> List[str]:
        """Detect universal chemical scaffold/motif tags from SMILES provenance and live graph."""
        motifs: List[str] = []

        def add_tag(tag: str) -> None:
            if tag not in motifs:
                motifs.append(tag)

        rec = self._stamp_recipe or {}
        tpl_raw = str(rec.get("template") or rec.get("smiles_or_template") or "").strip().lower()
        if tpl_raw in ("exo_glycal", "exoglycal", "generic_exo_glycal", "generic_exoglycal", "generic_1_methylene"):
            add_tag("exo_glycal")
        if "oxo" in tpl_raw or tpl_raw in ("4h3", "3h4"):
            add_tag("oxocarbenium")

        rinfo = self._detect_sugar_ring()
        if rinfo is not None:
            ring_sz = len(rinfo.get("ring_set") or ())
            if ring_sz == 6:
                add_tag("pyranose")
            elif ring_sz == 5:
                add_tag("furanose")
            if self._role_ids.get("O5") in self._nodes:
                o_nd = self._nodes[self._role_ids["O5"]]
                if int(o_nd.get("charge", 0) or 0) > 0:
                    add_tag("oxocarbenium")

        raw_smi = rec.get("smiles")
        if not raw_smi and rec.get("smiles_or_template"):
            sot = str(rec["smiles_or_template"])
            cand = _resolve_template(sot)
            if cand is not None:
                raw_smi = cand.get("smiles")
            elif _try_parse_truth_sugar(sot) is None:
                pep_s = _try_peptide_sequence_to_smiles(sot)
                raw_smi = pep_s if pep_s is not None else sot
        if raw_smi:
            try:
                rmol = Chem.MolFromSmiles(str(raw_smi))
                if rmol is not None:
                    acetonide_q = Chem.MolFromSmarts("[#6;R1]1(-[CH3])(-[CH3])[#8;R1][#6;R][#6;R][#8;R1]1")
                    furanose_q = Chem.MolFromSmarts("[#8;R]1[#6;R][#6;R][#6;R][#6;R]1")
                    pyranose_q = Chem.MolFromSmarts("[#8;R]1[#6;R][#6;R][#6;R][#6;R][#6;R]1")
                    exo_glycal_q = Chem.MolFromSmarts("[#8;R]-[#6;R](=[CH2])")
                    oxo_q = Chem.MolFromSmarts("[#8+;R]=[#6;R]")
                    n_acet = len(rmol.GetSubstructMatches(acetonide_q)) if acetonide_q else 0
                    has_fur = bool(furanose_q and rmol.HasSubstructMatch(furanose_q))
                    has_pyr = bool(pyranose_q and rmol.HasSubstructMatch(pyranose_q))
                    if has_fur:
                        add_tag("furanose")
                    if has_pyr:
                        add_tag("pyranose")
                    if n_acet >= 1:
                        add_tag("acetonide")
                    if n_acet >= 2 and has_fur:
                        add_tag("diacetonide_furanose")
                    if exo_glycal_q and rmol.HasSubstructMatch(exo_glycal_q):
                        add_tag("exo_glycal")
                    if oxo_q and rmol.HasSubstructMatch(oxo_q):
                        add_tag("oxocarbenium")
                    if any(a.GetIsAromatic() for a in rmol.GetAtoms()):
                        add_tag("aromatic")
            except Exception:
                pass

        # Live graph check for exocyclic C=C adjacent to ring oxygen (e.g. post-attach exo-glycal)
        adj = self._adj_map()
        for bd in self._bonds:
            if str(bd.get("order", "1")) in ("2", "2.0"):
                u, v = bd["b"], bd["e"]
                nu, nv = self._nodes.get(u), self._nodes.get(v)
                if not nu or not nv:
                    continue
                for c_id, term_id in ((u, v), (v, u)):
                    if len(adj.get(term_id, [])) == 1 and any(
                        self._nodes.get(nb, {}).get("element") == 8 for nb, _ in adj.get(c_id, [])
                    ):
                        add_tag("exo_glycal")
                        break

        return motifs

    @staticmethod
    def _encode_json_val(val: Any) -> Any:
        if isinstance(val, Mol):
            return {"__mol_doc__": val.to_doc()}
        if isinstance(val, tuple):
            return {"__tuple__": [Mol._encode_json_val(x) for x in val]}
        if isinstance(val, list):
            return [Mol._encode_json_val(x) for x in val]
        if isinstance(val, dict):
            return {str(k): Mol._encode_json_val(v) for k, v in val.items()}
        if isinstance(val, (str, int, float, bool)) or val is None:
            return val
        return str(val)

    @staticmethod
    def _decode_json_val(val: Any) -> Any:
        if isinstance(val, dict):
            if "__mol_doc__" in val and len(val) == 1:
                return Mol.from_doc(val["__mol_doc__"])
            if "__tuple__" in val and len(val) == 1:
                return tuple(Mol._decode_json_val(x) for x in val["__tuple__"])
            return {k: Mol._decode_json_val(v) for k, v in val.items()}
        if isinstance(val, list):
            return [Mol._decode_json_val(x) for x in val]
        return val

    def _serialize_edit_entry(
        self,
        mname: str,
        args: Tuple[Any, ...],
        kw: Dict[str, Any],
    ) -> Dict[str, Any]:
        return {
            "op": str(mname),
            "args": [self._encode_json_val(a) for a in args],
            "kwargs": {str(k): self._encode_json_val(v) for k, v in kw.items()},
        }

    def _pick_open_angle_rad(self, nid: str) -> float:
        """Choose a natural ChemDraw growth angle (radians, screen y-down) away from existing neighbors."""
        nd = self._nodes[nid]
        x0, y0 = float(nd["x"]), float(nd["y"])
        adj = self._adj_map()
        nbs = adj.get(nid, [])
        if not nbs:
            return math.radians(-30.0)
        angles = sorted(
            math.atan2(float(self._nodes[nb]["y"]) - y0, float(self._nodes[nb]["x"]) - x0)
            for nb, _ in nbs
            if nb in self._nodes
        )
        if not angles:
            return math.radians(-30.0)
        if len(angles) == 1:
            # Prefer a 120-degree zig-zag turning outward from the molecule centroid
            a_back = angles[0]
            cands = (a_back + math.radians(120.0), a_back - math.radians(120.0))
            xs = [float(n["x"]) for n in self._nodes.values()]
            ys = [float(n["y"]) for n in self._nodes.values()]
            cx = sum(xs) / max(1, len(xs))
            cy = sum(ys) / max(1, len(ys))
            bl = float(self.bond_length)
            best_a = cands[0]
            best_d = -1.0
            for ca in cands:
                px, py = x0 + bl * math.cos(ca), y0 + bl * math.sin(ca)
                d = math.hypot(px - cx, py - cy)
                if d > best_d:
                    best_d = d
                    best_a = ca
            return best_a
        # Multi-neighbor vertex: bisect the largest angular gap
        best_gap = -1.0
        best_mid = math.radians(-30.0)
        for i in range(len(angles)):
            a1 = angles[i]
            a2 = angles[i + 1] if (i + 1) < len(angles) else (angles[0] + 2.0 * math.pi)
            gap = a2 - a1
            if gap > best_gap:
                best_gap = gap
                best_mid = a1 + 0.5 * gap
        return best_mid

    def _make_carbon_node(self, x: float, y: float, *, color: str = "#000000") -> Dict[str, Any]:
        nid = self._alloc_id()
        return {
            "id": nid,
            "x": float(x),
            "y": float(y),
            "element": 6,
            "charge": 0,
            "radical": 0,
            "isotope": 0,
            "num_h": None,
            "node_type": "Element",
            "color": normalize_hex_color(color),
            "label_just": "",
            "label_display": "",
            "label_spans": None,
            "label_size": float(self.label_size),
            "label_offset": None,
            "inner_fragment": None,
            "is_markush": False,
            "is_truncation_tip": False,
        }

    def grow_bond(
        self,
        site_or_id: str,
        *,
        style: str = "single",
        angle_deg: Optional[float] = None,
        color: Optional[str] = None,
    ) -> str:
        """Grow a new 1.0 BL chemical bond and terminal carbon atom from an existing atom vertex."""
        nid = self._resolve_site_id(str(site_or_id))
        nd = self._nodes[nid]
        x0, y0 = float(nd["x"]), float(nd["y"])
        ang = math.radians(float(angle_deg)) if angle_deg is not None else self._pick_open_angle_rad(nid)
        bl = float(self.bond_length)
        nx = x0 + bl * math.cos(ang)
        ny = y0 + bl * math.sin(ang)
        col_hex = normalize_hex_color(color) if color else str(nd.get("color", "#000000"))

        # Clear stale terminal hydrogen count/label on heteroatoms (e.g. OH -> O) when adding a new bond
        if nd.get("element", 6) != 6 and nd.get("num_h") is not None and int(nd["num_h"]) > 0:
            nd["num_h"] = max(0, int(nd["num_h"]) - 1)
        plain_lbl = _plain_text_of_spans(nd.get("label_spans"))
        if plain_lbl in ("OH", "HO", "SH", "HS"):
            nd["label_spans"] = None
            nd["label_display"] = ""
            nd["num_h"] = 0
        elif plain_lbl in ("NH2", "H2N"):
            nd["label_spans"] = None
            nd["label_display"] = ""
            nd["num_h"] = 1
        elif plain_lbl in ("NH", "HN"):
            nd["label_spans"] = None
            nd["label_display"] = ""
            nd["num_h"] = 0

        new_node = self._make_carbon_node(nx, ny, color=col_hex)
        new_id = new_node["id"]
        self._nodes[new_id] = new_node

        st_key = str(style or "single").strip().lower().replace("-", "_")
        order_s = {"single": "1", "double": "2", "triple": "3"}.get(st_key, "1")
        disp_s = {
            "wedge": "WedgeBegin",
            "hash": "WedgedHashBegin",
            "wavy": "Wavy",
            "bold": "Bold",
            "dashed": "Dash",
            "dash": "Dash",
            "dotted": "Dot",
            "dot": "Dot",
            "dative": "Dative",
        }.get(st_key, "")
        bid = self._alloc_id()
        self._bonds.append(
            {
                "id": bid,
                "b": nid,
                "e": new_id,
                "order": order_s,
                "display": disp_s,
                "double_position": "Center" if order_s == "2" else "",
                "color": col_hex,
                "z": 1,
                "crossing_bonds": [],
                "is_markush": False,
            }
        )
        self._stamp_recipe = None
        return new_id

    def connect_atoms(
        self,
        u_site: str,
        v_site: str,
        *,
        style: str = "single",
        color: Optional[str] = None,
    ) -> str:
        """Connect two existing atoms with a chemical bond (ring closure / drag-snap), or update existing bond."""
        u = self._resolve_site_id(str(u_site))
        v = self._resolve_site_id(str(v_site))
        if u == v:
            raise ValueError("Cannot connect an atom to itself.")
        for bd in self._bonds:
            if {bd["b"], bd["e"]} == {u, v}:
                self.set_bond((u, v), style=style, color=color)
                return str(bd.get("id") or "")
        for nid in (u, v):
            nd = self._nodes[nid]
            if nd.get("element", 6) != 6 and nd.get("num_h") is not None and int(nd["num_h"]) > 0:
                nd["num_h"] = max(0, int(nd["num_h"]) - 1)
            plain_lbl = _plain_text_of_spans(nd.get("label_spans"))
            if plain_lbl in ("OH", "HO", "SH", "HS"):
                nd["label_spans"] = None
                nd["label_display"] = ""
                nd["num_h"] = 0
            elif plain_lbl in ("NH2", "H2N"):
                nd["label_spans"] = None
                nd["label_display"] = ""
                nd["num_h"] = 1
            elif plain_lbl in ("NH", "HN"):
                nd["label_spans"] = None
                nd["label_display"] = ""
                nd["num_h"] = 0
        st_key = str(style or "single").strip().lower().replace("-", "_")
        order_s = {"single": "1", "double": "2", "triple": "3"}.get(st_key, "1")
        disp_s = {
            "wedge": "WedgeBegin",
            "hash": "WedgedHashBegin",
            "wavy": "Wavy",
            "bold": "Bold",
            "dashed": "Dash",
            "dash": "Dash",
            "dotted": "Dot",
            "dot": "Dot",
            "dative": "Dative",
        }.get(st_key, "")
        col_hex = normalize_hex_color(color) if color else str(self._nodes[u].get("color", "#000000"))
        bid = self._alloc_id()
        self._bonds.append(
            {
                "id": bid,
                "b": u,
                "e": v,
                "order": order_s,
                "display": disp_s,
                "double_position": "Center" if order_s == "2" else "",
                "color": col_hex,
                "z": 1,
                "crossing_bonds": [],
                "is_markush": False,
            }
        )
        self._stamp_recipe = None
        return bid

    def set_element_hotkey(self, site_or_id: str, symbol_or_group: str) -> "Mol":
        """ChemDraw-style instant hotkey atom/group swap (e.g. 'O', 'N', 'Cl', 'NHBoc', 'C')."""
        nid = self._resolve_site_id(str(site_or_id))
        tok = str(symbol_or_group or "").strip()
        nd = self._nodes[nid]
        plain_elements = {
            "C": 6, "N": 7, "O": 8, "S": 16, "P": 15,
            "F": 9, "Cl": 17, "Br": 35, "I": 53, "B": 5, "Si": 14, "H": 1,
        }
        if not tok or tok == "C":
            nd["element"] = 6
            nd["node_type"] = "Element"
            nd["label_spans"] = None
            nd["label_display"] = ""
            nd["num_h"] = None
            nd["inner_fragment"] = None
            self._stamp_recipe = None
            return self
        if tok in plain_elements:
            nd["element"] = plain_elements[tok]
            nd["node_type"] = "Element"
            nd["label_spans"] = None
            nd["label_display"] = ""
            nd["num_h"] = None
            nd["inner_fragment"] = None
            self._stamp_recipe = None
            return self
        self.set_label(nid, tok)
        self._stamp_recipe = None
        return self

    def check_valences(self) -> List[Dict[str, Any]]:
        """Fast ChemDraw-style live valence audit returning red-box warnings for hypervalent atoms."""
        adj = self._adj_map()
        max_val_map = {
            6: 4.0,   # C
            7: 3.0,   # N (N+ -> 4)
            8: 2.0,   # O (O+ -> 3)
            9: 1.0,   # F
            17: 1.0,  # Cl
            35: 1.0,  # Br
            53: 1.0,  # I
            5: 3.0,   # B (B- -> 4)
            14: 4.0,  # Si
            15: 5.0,  # P
            16: 6.0,  # S
        }
        warnings: List[Dict[str, Any]] = []
        for nid, nd in self._nodes.items():
            if nd.get("is_markush") or nd.get("node_type", "Element") != "Element":
                continue
            # Skip abbreviated superatom nicknames (e.g. CO2Me, Ph, OBn)
            lbl_txt = _plain_text_of_spans(nd.get("label_spans"))
            if lbl_txt and lbl_txt not in ("C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B", "Si", "OH", "HO", "NH", "HN", "NH2", "H2N", "SH", "HS", "CH3", "H3C", "Me"):
                continue
            el = int(nd.get("element", 6) or 6)
            if el not in max_val_map:
                continue
            chg = int(nd.get("charge", 0) or 0)
            rad = int(nd.get("radical", 0) or 0)
            vmax = max_val_map[el]
            if el == 7 and chg > 0:
                vmax = 4.0
            elif el == 8 and chg > 0:
                vmax = 3.0
            elif el == 5 and chg < 0:
                vmax = 4.0
            bond_sum = 0.0
            for _, bd in adj.get(nid, []):
                if bd.get("is_markush"):
                    continue
                if str(bd.get("display", "")) in ("Dative", "DativeEnd"):
                    continue
                try:
                    bond_sum += float(bd.get("order", "1"))
                except (TypeError, ValueError):
                    bond_sum += 1.0
            eff_val = bond_sum + rad
            if eff_val > vmax + 0.05:
                sym = _element_symbol(el) or f"Z{el}"
                warnings.append(
                    {
                        "node_id": nid,
                        "element": sym,
                        "valence": round(eff_val, 1),
                        "max_valence": round(vmax, 1),
                        "x": float(nd["x"]),
                        "y": float(nd["y"]),
                        "message": f"化合价异常：{sym} 键级 {eff_val:g}（常规上限 {vmax:g}）",
                    }
                )
        return warnings

    def fuse_or_attach_ring(
        self,
        ring_kind: str,
        *,
        bond_uv: Optional[Tuple[str, str]] = None,
        node_id: Optional[str] = None,
        color: Optional[str] = None,
    ) -> List[str]:
        """Fuse a benzene/cyclohexane/cyclopentane ring onto an existing bond, or attach it to an atom."""
        rk = str(ring_kind or "benzene").strip().lower()
        n_sides = 5 if "5" in rk or "pent" in rk else 6
        is_aromatic = rk in ("benzene", "phenyl", "ph", "ring_benzene")
        col_hex = normalize_hex_color(color) if color else self.dominant_color()

        def _min_dist_to_existing(pt_x: float, pt_y: float, skip_ids: Set[str]) -> float:
            ds = [
                math.hypot(pt_x - float(n["x"]), pt_y - float(n["y"]))
                for k, n in self._nodes.items()
                if k not in skip_ids
            ]
            return min(ds) if ds else 1e6

        if bond_uv is not None:
            u = self._resolve_site_id(str(bond_uv[0]))
            v = self._resolve_site_id(str(bond_uv[1]))
            shared_bd = next(
                (bd for bd in self._bonds if {bd["b"], bd["e"]} == {u, v}),
                None,
            )
            if shared_bd is None:
                raise ValueError(f"Bond ({u}, {v}) not found for ring fusion.")
            ux, uy = float(self._nodes[u]["x"]), float(self._nodes[u]["y"])
            vx, vy = float(self._nodes[v]["x"]), float(self._nodes[v]["y"])
            dx, dy = vx - ux, vy - uy
            L = math.hypot(dx, dy)
            if L < 4.0:
                L = float(self.bond_length)
                dx, dy = L, 0.0
            ex, ey = dx / L, dy / L
            # Two candidate outward normals (left/right of u->v)
            apothem = L / (2.0 * math.tan(math.pi / n_sides))
            mx, my = 0.5 * (ux + vx), 0.5 * (uy + vy)
            cand_sides = [
                (-ey, ex),
                (ey, -ex),
            ]
            skip_s = {u, v}
            best_norm = max(
                cand_sides,
                key=lambda nm: _min_dist_to_existing(mx + nm[0] * apothem, my + nm[1] * apothem, skip_s),
            )
            cx = mx + best_norm[0] * apothem
            cy = my + best_norm[1] * apothem
            rad = L / (2.0 * math.sin(math.pi / n_sides))
            ang_u = math.atan2(uy - cy, ux - cx)
            ang_v = math.atan2(vy - cy, vx - cx)
            # Determine step sign from v continuing around the polygon back to u
            diff_uv = (ang_v - ang_u + math.pi) % (2.0 * math.pi) - math.pi
            step_ang = (2.0 * math.pi / n_sides) * (1.0 if diff_uv >= 0 else -1.0)

            new_ids: List[str] = []
            for k in range(1, n_sides - 1):
                a_k = ang_v + step_ang * k
                nd_k = self._make_carbon_node(cx + rad * math.cos(a_k), cy + rad * math.sin(a_k), color=col_hex)
                self._nodes[nd_k["id"]] = nd_k
                new_ids.append(nd_k["id"])

            chain = [v, *new_ids, u]
            # Check bridgehead valency so aromatic-on-aromatic fusion yields valid 10-pi naphthalene
            # while aromatic-on-saturated fusion (e.g. cyclohexane -> tetralin) places 3 double bonds.
            adj_cur = self._adj_map()
            bridge_has_dbl = any(
                str(bd_nb.get("order", "1")) in ("2", "1.5")
                for bh in (u, v)
                for _, bd_nb in adj_cur.get(bh, [])
            )
            for idx_e in range(len(chain) - 1):
                a_id, b_id = chain[idx_e], chain[idx_e + 1]
                is_dbl = is_aromatic and (
                    (idx_e % 2 == 1) if bridge_has_dbl else (idx_e % 2 == 0)
                )
                pa = (float(self._nodes[a_id]["x"]), float(self._nodes[a_id]["y"]))
                pb = (float(self._nodes[b_id]["x"]), float(self._nodes[b_id]["y"]))
                self._bonds.append(
                    {
                        "id": self._alloc_id(),
                        "b": a_id,
                        "e": b_id,
                        "order": "2" if is_dbl else "1",
                        "display": "",
                        "double_position": _ring_double_pos(pa, pb, (cx, cy)) if is_dbl else "",
                        "color": col_hex,
                        "z": 1,
                        "crossing_bonds": [],
                        "is_markush": False,
                    }
                )
            self._stamp_recipe = None
            return new_ids

        if node_id is not None:
            # Attach ring via a 1.0 BL single bond along the open angle of `node_id`
            first_id = self.grow_bond(node_id, style="single", color=col_hex)
            p_src = self._nodes[self._resolve_site_id(str(node_id))]
            p_v0 = self._nodes[first_id]
            ang_out = math.atan2(float(p_v0["y"]) - float(p_src["y"]), float(p_v0["x"]) - float(p_src["x"]))
            bl = float(self.bond_length)
            rad = bl / (2.0 * math.sin(math.pi / n_sides))
            cx = float(p_v0["x"]) + rad * math.cos(ang_out)
            cy = float(p_v0["y"]) + rad * math.sin(ang_out)
            ang_v0 = ang_out + math.pi
            ring_ids = [first_id]
            for k in range(1, n_sides):
                a_k = ang_v0 + k * (2.0 * math.pi / n_sides)
                nd_k = self._make_carbon_node(cx + rad * math.cos(a_k), cy + rad * math.sin(a_k), color=col_hex)
                self._nodes[nd_k["id"]] = nd_k
                ring_ids.append(nd_k["id"])
            for idx_e in range(n_sides):
                a_id = ring_ids[idx_e]
                b_id = ring_ids[(idx_e + 1) % n_sides]
                is_dbl = is_aromatic and (idx_e % 2 == 0)
                pa = (float(self._nodes[a_id]["x"]), float(self._nodes[a_id]["y"]))
                pb = (float(self._nodes[b_id]["x"]), float(self._nodes[b_id]["y"]))
                self._bonds.append(
                    {
                        "id": self._alloc_id(),
                        "b": a_id,
                        "e": b_id,
                        "order": "2" if is_dbl else "1",
                        "display": "",
                        "double_position": _ring_double_pos(pa, pb, (cx, cy)) if is_dbl else "",
                        "color": col_hex,
                        "z": 1,
                        "crossing_bonds": [],
                        "is_markush": False,
                    }
                )
            self._stamp_recipe = None
            return ring_ids

        raise ValueError("fuse_or_attach_ring requires either bond_uv or node_id.")

    def clean_structure(
        self,
        *,
        preserve_templates: bool = True,
        enforce_chair: bool = False,
    ) -> Dict[str, Any]:
        """Template-aware ChemDraw-class structure cleanup (never flattens 4C1/1C4 chairs or 3D cages).

        - Ordinary 2D organic molecules: full RDKit 2D coordinate cleanup normalized to `self.bond_length`,
          rigidly aligned (rotation + translation only, zero chirality flip) back onto the original pose.
        - Molecules containing pyranose chairs, 3D bridged/cage scaffolds, or transition-metal cores:
          locks the stereochemical/3D core (plus well-formed direct axial/equatorial stubs) via RDKit
          `coordMap` and cleanly normalizes distorted peripheral chains/substituents without flattening!
        - When `enforce_chair=True`: upgrades flat 6-membered pyranose rings (5C+1O) to canonical 4C1 chair.
        """
        from rdkit import Geometry
        from rdkit.Chem import AllChem
        from ..scaffolds.templates import get_pyranose_template

        real_nids = [nid for nid, nd in self._nodes.items() if not nd.get("is_markush")]
        if len(real_nids) <= 1:
            return {"ok": True, "changed": False, "preserved_templates": [], "locked_atoms": 0, "summary": "无需规整"}

        bl = float(self.bond_length or _DEFAULT_BL)
        orig_pts: Dict[str, Tuple[float, float]] = {
            nid: (float(self._nodes[nid]["x"]), float(self._nodes[nid]["y"]))
            for nid in real_nids
        }
        orig_cx = sum(p[0] for p in orig_pts.values()) / len(orig_pts)
        orig_cy = sum(p[1] for p in orig_pts.values()) / len(orig_pts)

        # Build topology-faithful RDKit mirror (abstract nicknames use placeholder C so 2D layout never fails)
        rw = Chem.RWMol()
        nid_to_idx: Dict[str, int] = {}
        idx_to_nid: Dict[int, str] = {}
        for nid in real_nids:
            nd = self._nodes[nid]
            el = nd.get("element", 6)
            try:
                anum = int(el)
            except Exception:
                anum = _PT.GetAtomicNumber(str(el)) if isinstance(el, str) else 6
            if anum <= 0 or anum > 118 or nd.get("node_type") in ("GenericNickname", "Nickname", "Fragment"):
                anum = 6
            a = Chem.Atom(anum)
            if nd.get("charge"):
                try:
                    a.SetFormalCharge(int(nd["charge"]))
                except Exception:
                    pass
            idx = rw.AddAtom(a)
            nid_to_idx[nid] = idx
            idx_to_nid[idx] = nid

        omap = {
            "1": Chem.BondType.SINGLE,
            "2": Chem.BondType.DOUBLE,
            "3": Chem.BondType.TRIPLE,
            "1.5": Chem.BondType.AROMATIC,
        }
        seen_edges: Set[Tuple[int, int]] = set()
        for bd in self._bonds or []:
            if bd.get("is_markush"):
                continue
            u_s = str(bd.get("b") or bd.get("u") or "")
            v_s = str(bd.get("e") or bd.get("v") or "")
            if u_s in nid_to_idx and v_s in nid_to_idx and u_s != v_s:
                iu, iv = nid_to_idx[u_s], nid_to_idx[v_s]
                ek = (min(iu, iv), max(iu, iv))
                if ek not in seen_edges:
                    seen_edges.add(ek)
                    try:
                        rw.AddBond(iu, iv, omap.get(str(bd.get("order", "1")), Chem.BondType.SINGLE))
                    except Exception:
                        pass

        rdm = rw.GetMol()
        try:
            Chem.SanitizeMol(rdm)
        except Exception:
            try:
                Chem.SanitizeMol(
                    rdm,
                    Chem.SanitizeFlags.SANITIZE_FINDRADICALS
                    | Chem.SanitizeFlags.SANITIZE_SYMMRINGS
                    | Chem.SanitizeFlags.SANITIZE_SETAROMATICITY,
                )
            except Exception:
                try:
                    Chem.GetSymmSSSR(rdm)
                except Exception:
                    pass

        try:
            sssr_rings: List[List[int]] = [list(r) for r in Chem.GetSymmSSSR(rdm)]
        except Exception:
            sssr_rings = []

        locked_nids: Set[str] = set()
        preserved_labels: List[str] = []
        chair_upgraded = False

        def _is_chair_like_ring(ring_nids: List[str]) -> bool:
            """Geometric detector distinguishing chair/half-chair projections from flat regular hexagons."""
            if len(ring_nids) != 6:
                return False
            pts = [orig_pts[n] for n in ring_nids]
            angles: List[float] = []
            for k in range(6):
                p_prev = pts[(k - 1) % 6]
                p_cur = pts[k]
                p_next = pts[(k + 1) % 6]
                v1 = (p_prev[0] - p_cur[0], p_prev[1] - p_cur[1])
                v2 = (p_next[0] - p_cur[0], p_next[1] - p_cur[1])
                n1, n2 = math.hypot(*v1), math.hypot(*v2)
                if n1 < 1e-4 or n2 < 1e-4:
                    continue
                cos_a = max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / (n1 * n2)))
                angles.append(math.degrees(math.acos(cos_a)))
            # Compute PCA aspect ratio of the 6 vertices
            cx_r = sum(p[0] for p in pts) / 6.0
            cy_r = sum(p[1] for p in pts) / 6.0
            sxx = sum((p[0] - cx_r) ** 2 for p in pts)
            syy = sum((p[1] - cy_r) ** 2 for p in pts)
            sxy = sum((p[0] - cx_r) * (p[1] - cy_r) for p in pts)
            tr = sxx + syy
            det = max(0.0, (sxx - syy) ** 2 + 4.0 * sxy * sxy)
            l1 = 0.5 * (tr + math.sqrt(det))
            l2 = max(1e-6, 0.5 * (tr - math.sqrt(det)))
            aspect = math.sqrt(l1 / l2)
            sharp_cnt = sum(1 for a in angles if a < 90.0 or a > 142.0)
            return sharp_cnt >= 2 or aspect >= 1.52

        def _is_pyranose_ring(ring_idx: List[int]) -> Optional[int]:
            """Return index of ring oxygen if this 6-membered ring is 5C + 1O saturated/oxocarbenium pyranose."""
            if len(ring_idx) != 6:
                return None
            o_idxs = [i for i in ring_idx if int(self._nodes[idx_to_nid[i]].get("element", 6)) == 8]
            c_idxs = [i for i in ring_idx if int(self._nodes[idx_to_nid[i]].get("element", 6)) == 6]
            if len(o_idxs) == 1 and len(c_idxs) == 5:
                return o_idxs[0]
            return None

        if preserve_templates or enforce_chair:
            # (a) Explicit sugar / conformer role metadata from ChemSmith semantic truth
            sugar_roles = [self._role_ids[k] for k in ("C1", "C2", "C3", "C4", "C5", "O5") if k in self._role_ids and self._role_ids[k] in orig_pts]
            if len(sugar_roles) >= 5:
                locked_nids.update(sugar_roles)
                conf_name = ""
                for sc in (self._scaffold_summary or []):
                    if isinstance(sc, dict) and sc.get("conformer"):
                        conf_name = str(sc["conformer"])
                        break
                preserved_labels.append(f"糖环构象 ({conf_name})" if conf_name else "糖环椅式")

            # (b) Explicit 3D cage / metallocene / folded template recipes
            _3d_keys = (
                "adamantane", "norbornane", "bcp_", "bch_", "cubane", "estrane",
                "cp2ti", "rh2_", "ir_ppy", "ru_bpy", "oxo", "spiro", "haworth", "chair", "4c1", "1c4",
            )
            rec_str = ""
            if isinstance(self._stamp_recipe, dict):
                rec_str = " ".join(str(v) for v in self._stamp_recipe.values() if isinstance(v, str)).lower()
            if any(k in rec_str for k in _3d_keys) and sssr_rings:
                for r in sssr_rings:
                    for ai in r:
                        locked_nids.add(idx_to_nid[ai])
                if "3D 骨架模板" not in preserved_labels and not preserved_labels:
                    preserved_labels.append("3D 骨架模板")

            # (c) Pure geometry + topology detection (works even on imported .cdx / hand-drawn structures!)
            for r in sssr_rings:
                r_nids = [idx_to_nid[ai] for ai in r]
                o_idx = _is_pyranose_ring(r)
                if o_idx is not None:
                    if _is_chair_like_ring(r_nids):
                        locked_nids.update(r_nids)
                        if not any("糖环" in s or "椅式" in s for s in preserved_labels):
                            preserved_labels.append("吡喃糖椅式")
                    elif enforce_chair:
                        # Upgrade flat 6-membered pyranose ring in-place to canonical 4C1 chair template!
                        o_pos = r.index(o_idx)
                        ordered_idx = r[o_pos:] + r[:o_pos]
                        # Heuristic: choose direction so C5 (the ring carbon bearing an exocyclic CH2/C) sits at index 5
                        adj_r = self._adj_map()
                        def _exo_carbon_score(nid_c: str) -> int:
                            r_set = set(r_nids)
                            sc_v = 0
                            for nb_id, _ in adj_r.get(nid_c, []):
                                if nb_id not in r_set and int(self._nodes[nb_id].get("element", 6)) == 6:
                                    sc_v += 2
                            return sc_v

                        c_after = idx_to_nid[ordered_idx[1]]
                        c_before = idx_to_nid[ordered_idx[-1]]
                        if _exo_carbon_score(c_after) > _exo_carbon_score(c_before):
                            ordered_idx = [ordered_idx[0]] + list(reversed(ordered_idx[1:]))
                        role_seq = ("O5", "C1", "C2", "C3", "C4", "C5")
                        tpl = get_pyranose_template("4C1")
                        rcx = sum(orig_pts[n][0] for n in r_nids) / 6.0
                        rcy = sum(orig_pts[n][1] for n in r_nids) / 6.0
                        for ai_k, rname in zip(ordered_idx, role_seq):
                            tx, ty = tpl.coords[rname]
                            nid_k = idx_to_nid[ai_k]
                            orig_pts[nid_k] = (rcx + tx * bl, rcy + ty * bl)
                            self._nodes[nid_k]["x"] = orig_pts[nid_k][0]
                            self._nodes[nid_k]["y"] = orig_pts[nid_k][1]
                            locked_nids.add(nid_k)
                        chair_upgraded = True
                        preserved_labels.append("已扶正为 4C1 椅式")

            # (d) Bridged / cage polycycles (two rings sharing >= 3 atoms: adamantane, norbornane, BCP, [3.3.0])
            for i in range(len(sssr_rings)):
                s_i = set(sssr_rings[i])
                for j in range(i + 1, len(sssr_rings)):
                    if len(s_i & set(sssr_rings[j])) >= 3:
                        for ai in (s_i | set(sssr_rings[j])):
                            locked_nids.add(idx_to_nid[ai])
                        if "3D 桥环 / 笼状骨架" not in preserved_labels:
                            preserved_labels.append("3D 桥环 / 笼状骨架")

            # (e) Transition metal coordination core
            for nid in real_nids:
                el_n = int(self._nodes[nid].get("element", 6) or 6)
                if (21 <= el_n <= 30) or (39 <= el_n <= 48) or (57 <= el_n <= 80):
                    locked_nids.add(nid)
                    for nb_id, _ in self._adj_map().get(nid, []):
                        if nb_id in orig_pts:
                            locked_nids.add(nb_id)
                    if "金属配位核" not in preserved_labels:
                        preserved_labels.append("金属配位核")

            # Keep well-formed direct axial/equatorial stubs attached to a preserved chair ring intact
            if locked_nids and not chair_upgraded:
                adj_cur = self._adj_map()
                extra_stubs: Set[str] = set()
                for nid in list(locked_nids):
                    p0 = orig_pts[nid]
                    for nb_id, _ in adj_cur.get(nid, []):
                        if nb_id in locked_nids or nb_id not in orig_pts:
                            continue
                        nb_deg = len(adj_cur.get(nb_id, []))
                        if nb_deg == 1:
                            dist_b = math.hypot(orig_pts[nb_id][0] - p0[0], orig_pts[nb_id][1] - p0[1])
                            if 0.78 * bl <= dist_b <= 1.28 * bl:
                                extra_stubs.add(nb_id)
                locked_nids.update(extra_stubs)

        rdkit_bl = 1.5
        scale_to_rd = rdkit_bl / bl
        scale_from_rd = bl / rdkit_bl
        new_pts: Dict[str, Tuple[float, float]] = {}

        if locked_nids:
            unlocked_nids = [n for n in real_nids if n not in locked_nids]
            if not unlocked_nids:
                # Entire molecule is a preserved 3D/chair core — keep exact coordinates intact
                new_pts = dict(orig_pts)
            else:
                lock_list = list(locked_nids)
                lcx = sum(orig_pts[n][0] for n in lock_list) / len(lock_list)
                lcy = sum(orig_pts[n][1] for n in lock_list) / len(lock_list)
                coord_map: Dict[int, Any] = {}
                for n in lock_list:
                    rx = (orig_pts[n][0] - lcx) * scale_to_rd
                    ry = -(orig_pts[n][1] - lcy) * scale_to_rd
                    coord_map[nid_to_idx[n]] = Geometry.Point2D(rx, ry)
                try:
                    AllChem.Compute2DCoords(rdm, coordMap=coord_map, canonOrient=False, clearConfs=True)
                    conf = rdm.GetConformer()
                    # Align RDKit's locked-atom centroid exactly onto (lcx, lcy) so peripheral bonds join seamlessly
                    rd_lock_pts = {}
                    for n in lock_list:
                        pt = conf.GetAtomPosition(nid_to_idx[n])
                        rd_lock_pts[n] = (lcx + pt.x * scale_from_rd, lcy - pt.y * scale_from_rd)
                    shift_x = sum(orig_pts[n][0] - rd_lock_pts[n][0] for n in lock_list) / len(lock_list)
                    shift_y = sum(orig_pts[n][1] - rd_lock_pts[n][1] for n in lock_list) / len(lock_list)
                    for n in real_nids:
                        if n in locked_nids:
                            new_pts[n] = orig_pts[n]
                        else:
                            pt = conf.GetAtomPosition(nid_to_idx[n])
                            new_pts[n] = (lcx + pt.x * scale_from_rd + shift_x, lcy - pt.y * scale_from_rd + shift_y)
                except Exception:
                    new_pts = dict(orig_pts)
        else:
            # Full ChemDraw-style 2D organic cleanup + rigid Kabsch rotation alignment (preserves orientation & chirality)
            try:
                AllChem.Compute2DCoords(rdm, clearConfs=True)
                conf = rdm.GetConformer()
                raw_new: Dict[str, Tuple[float, float]] = {}
                for n in real_nids:
                    pt = conf.GetAtomPosition(nid_to_idx[n])
                    raw_new[n] = (pt.x * scale_from_rd, -pt.y * scale_from_rd)
                # Normalize median bond length precisely to `bl`
                blens = []
                for bd in self._bonds or []:
                    u_s, v_s = str(bd.get("b") or ""), str(bd.get("e") or "")
                    if u_s in raw_new and v_s in raw_new:
                        d_b = math.hypot(raw_new[v_s][0] - raw_new[u_s][0], raw_new[v_s][1] - raw_new[u_s][1])
                        if d_b > 1e-3:
                            blens.append(d_b)
                if blens:
                    blens.sort()
                    med_b = blens[len(blens) // 2]
                    k_sc = bl / med_b
                    raw_new = {n: (p[0] * k_sc, p[1] * k_sc) for n, p in raw_new.items()}

                ncx = sum(p[0] for p in raw_new.values()) / len(raw_new)
                ncy = sum(p[1] for p in raw_new.values()) / len(raw_new)
                # Optimal 2D pure rotation (no reflection) aligning raw_new -> orig_pts
                num = 0.0
                den = 0.0
                for n in real_nids:
                    px, py = orig_pts[n][0] - orig_cx, orig_pts[n][1] - orig_cy
                    qx, qy = raw_new[n][0] - ncx, raw_new[n][1] - ncy
                    num += qx * py - qy * px
                    den += qx * px + qy * py
                theta = math.atan2(num, den) if (abs(num) > 1e-6 or abs(den) > 1e-6) else 0.0
                # Snap gentle orientation to clean 15-degree ChemDraw increments
                theta = math.radians(round(math.degrees(theta) / 15.0) * 15.0)
                ct, st = math.cos(theta), math.sin(theta)
                for n in real_nids:
                    qx, qy = raw_new[n][0] - ncx, raw_new[n][1] - ncy
                    new_pts[n] = (orig_cx + qx * ct - qy * st, orig_cy + qx * st + qy * ct)
            except Exception:
                new_pts = dict(orig_pts)

        # Write cleaned coordinates back while keeping all labels, colors, stereo wedges, and charges lossless
        max_delta = 0.0
        for nid, (nx, ny) in new_pts.items():
            ox, oy = float(self._nodes[nid]["x"]), float(self._nodes[nid]["y"])
            max_delta = max(max_delta, math.hypot(nx - ox, ny - oy))
            self._nodes[nid]["x"] = float(nx)
            self._nodes[nid]["y"] = float(ny)

        # Refresh ring double-bond inner placement and heteroatom/group left-right orientation
        ring_centers: List[Tuple[Set[str], Tuple[float, float]]] = []
        for r in sssr_rings:
            r_set = {idx_to_nid[ai] for ai in r}
            rcx = sum(float(self._nodes[n]["x"]) for n in r_set) / len(r_set)
            rcy = sum(float(self._nodes[n]["y"]) for n in r_set) / len(r_set)
            ring_centers.append((r_set, (rcx, rcy)))
        for bd in self._bonds or []:
            if str(bd.get("order", "1")) == "2":
                u_s, v_s = str(bd.get("b") or ""), str(bd.get("e") or "")
                if u_s in self._nodes and v_s in self._nodes:
                    for r_set, rc in ring_centers:
                        if u_s in r_set and v_s in r_set:
                            pa = (float(self._nodes[u_s]["x"]), float(self._nodes[u_s]["y"]))
                            pb = (float(self._nodes[v_s]["x"]), float(self._nodes[v_s]["y"]))
                            bd["double_position"] = _ring_double_pos(pa, pb, rc)
                            break

        for nid in real_nids:
            if nid not in locked_nids or chair_upgraded:
                try:
                    self._auto_orient_node_label(nid)
                except Exception:
                    pass

        # Hard invariant: snap near-vertical axial/terminal bonds to exact 90.0 deg
        from ..invariants import enforce_vertical_bonds

        vert_fixed = enforce_vertical_bonds(self, tol_deg=8.0)

        if max_delta > 0.25 or chair_upgraded or vert_fixed > 0:
            self._stamp_recipe = None

        if preserved_labels:
            uniq_lbls = list(dict.fromkeys(preserved_labels))
            summary = f"已完成规整（已自动保护：{'、'.join(uniq_lbls)}）"
        else:
            summary = "已完成结构规整（键长与键角已恢复标准）"

        return {
            "ok": True,
            "changed": bool(max_delta > 0.25 or chair_upgraded),
            "preserved_templates": list(dict.fromkeys(preserved_labels)),
            "locked_atoms": len(locked_nids),
            "chair_upgraded": chair_upgraded,
            "summary": summary,
        }

    def analyze(self) -> Dict[str, Any]:
        """Compute exact RDKit formula, MW, exact mass, and 4-decimal HRMS adducts from live graph truth.

        Uses the exact same abbreviation-expansion + unresolved-label audit as `reaction_table` and
        `compute_elemental_analysis`: any unresolved abbreviation/placeholder label halts MW calculation
        cleanly instead of silently dropping fragments or falling back to a stale SMILES recipe.
        """
        from rdkit.Chem import Descriptors, rdMolDescriptors

        rdm = None
        smi = ""
        unresolved_labels: List[str] = []
        if self._nodes:
            try:
                from ..surgical import _build_expanded_rdkit_with_audit

                rdm, unresolved_labels = _build_expanded_rdkit_with_audit(self)
                if rdm is not None:
                    smi = Chem.MolToSmiles(rdm, isomericSmiles=True)
            except Exception:
                rdm = None

        if unresolved_labels:
            lbl_str = ", ".join(unresolved_labels)
            return {
                "ok": False,
                "unresolved_labels": unresolved_labels,
                "error": f"当前结构含未解析的基团/缩写标签 ({lbl_str})，暂停计算精确分子量；请展开完整结构或先注册对应缩写。",
            }

        if rdm is None and not self._nodes and isinstance(self._stamp_recipe, dict):
            rec_smi = self._stamp_recipe.get("smiles") or self._stamp_recipe.get("smiles_or_template")
            if isinstance(rec_smi, str) and rec_smi.strip():
                pep_s = _try_peptide_sequence_to_smiles(rec_smi)
                cand_s = pep_s or rec_smi.strip()
                rdm = Chem.MolFromSmiles(cand_s)
                if rdm is not None:
                    smi = Chem.MolToSmiles(rdm, isomericSmiles=True)

        if rdm is None:
            return {"ok": False, "error": "当前结构含通式/未解析基团或无法构建合法化学图，无法直接计算精确分子量"}

        formula = rdMolDescriptors.CalcMolFormula(rdm)
        mw = Descriptors.MolWt(rdm)
        exact = Descriptors.ExactMolWt(rdm)
        h_mass = 1.007276
        na_mass = 22.989218
        k_mass = 38.963158
        return {
            "ok": True,
            "smiles": smi,
            "formula": formula,
            "mw": round(mw, 2),
            "exact_mass": round(exact, 4),
            "m_plus_h": round(exact + h_mass, 4),
            "m_plus_na": round(exact + na_mass, 4),
            "m_plus_k": round(exact + k_mass, 4),
            "m_minus_h": round(exact - h_mass, 4),
        }

    def inspect(self) -> Dict[str, Any]:
        """Return a chemist-readable summary of conformer, ring substituent faces/eq-ax, motifs, and metrics."""
        scaffs = [copy.deepcopy(s) for s in (self._scaffold_summary or [])]
        if scaffs:
            summary_txt = "; ".join(str(s.get("text") or "") for s in scaffs if s.get("text"))
        else:
            motifs = self.detect_motifs()
            summary_txt = (
                f"molecule ({len(self._nodes)} nodes, {len(self._bonds)} bonds"
                + (f", motifs={','.join(motifs)}" if motifs else "")
                + ")"
            )
        return {
            "node_count": len(self._nodes),
            "bond_count": len(self._bonds),
            "style_pack": self.style_pack,
            "dominant_color": self.dominant_color(),
            "motifs": self.detect_motifs(),
            "scaffolds": scaffs,
            "summary": summary_txt,
        }

    def to_doc(self) -> Dict[str, Any]:
        """Serialize live Mol losslessly into a JSON-compatible semantic + exact-graph dict."""
        nodes_out: Dict[str, Dict[str, Any]] = {}
        for nid, nd in self._nodes.items():
            spans = nd.get("label_spans")
            inn = nd.get("inner_fragment")
            off = nd.get("label_offset")
            nodes_out[str(nid)] = {
                "id": str(nd.get("id", nid)),
                "x": float(nd["x"]),
                "y": float(nd["y"]),
                "element": int(nd.get("element", 6)),
                "charge": int(nd.get("charge", 0) or 0),
                "radical": int(nd.get("radical", 0) or 0),
                "isotope": int(nd.get("isotope", 0) or 0),
                "num_h": int(nd["num_h"]) if nd.get("num_h") is not None else None,
                "node_type": str(nd.get("node_type", "Element")),
                "color": normalize_hex_color(str(nd.get("color", "#000000"))),
                "label_just": str(nd.get("label_just", "")),
                "label_display": str(nd.get("label_display", "")),
                "label_spans": [sp.to_dict() for sp in spans] if spans is not None else None,
                "label_size": float(nd.get("label_size", self.label_size)),
                "label_offset": [float(off[0]), float(off[1])] if off is not None else None,
                "label_line_height": float(nd["label_line_height"]) if nd.get("label_line_height") is not None else None,
                "inner_fragment_xml": ET.tostring(inn, encoding="unicode") if inn is not None else None,
                "is_markush": bool(nd.get("is_markush", False)),
                "is_truncation_tip": bool(nd.get("is_truncation_tip", False)),
            }

        bonds_out: List[Dict[str, Any]] = []
        for bd in self._bonds:
            bonds_out.append(
                {
                    "id": str(bd.get("id", "")),
                    "b": str(bd["b"]),
                    "e": str(bd["e"]),
                    "order": str(bd.get("order", "1")),
                    "display": str(bd.get("display", "")),
                    "double_position": str(bd.get("double_position", "")),
                    "color": normalize_hex_color(str(bd.get("color", "#000000"))),
                    "z": int(bd.get("z", 1)),
                    "crossing_bonds": [str(c) for c in (bd.get("crossing_bonds") or [])],
                    "is_markush": bool(bd.get("is_markush", False)),
                    **(
                        {
                            k_ex: bd[k_ex]
                            for k_ex in ("line_width", "bold_width", "bond_spacing", "hash_spacing", "dash_pattern", "stroke_opacity", "end_color")
                            if bd.get(k_ex) is not None
                        }
                    ),
                }
            )

        decs_out = [copy.deepcopy(d) for d in self._decorations]

        return {
            "source": self._encode_json_val(self._stamp_recipe) if self._stamp_recipe else None,
            "role_map": dict(self._role_ids),
            "edit_log": [self._serialize_edit_entry(m, a, kw) for m, a, kw in self._edit_log],
            "transforms": [copy.deepcopy(t) for t in self._transform_history],
            "metrics": {
                "bond_length": float(self.bond_length),
                "label_size": float(self.label_size),
                "style_pack": str(self.style_pack),
                "next_id_num": int(self._next_id_num),
            },
            "summary": {
                "dominant_color": self.dominant_color(),
                "is_dimmed": self.is_dimmed(),
                "has_explicit_terminal_me": self.has_explicit_terminal_me(),
                "motifs": self.detect_motifs(),
                "scaffolds": [copy.deepcopy(s) for s in (self._scaffold_summary or [])],
            },
            "graph": {
                "nodes": nodes_out,
                "bonds": bonds_out,
                "decorations": decs_out,
            },
        }

    @classmethod
    def from_doc(cls, doc: Dict[str, Any]) -> "Mol":
        """Rehydrate an exact live editable Mol from a serialized Mol doc dict."""
        if not isinstance(doc, dict):
            raise ValueError("Mol.from_doc expects a dict.")
        graph = doc.get("graph") or {}
        raw_nodes = graph.get("nodes") or {}
        nodes: Dict[str, Dict[str, Any]] = {}
        for nid, nd in raw_nodes.items():
            raw_spans = nd.get("label_spans")
            spans = [RichSpan.from_dict(sp) for sp in raw_spans] if raw_spans is not None else None
            off = nd.get("label_offset")
            lbl_off = (float(off[0]), float(off[1])) if (isinstance(off, (list, tuple)) and len(off) == 2) else None
            inn_xml = nd.get("inner_fragment_xml")
            inn_el = ET.fromstring(inn_xml) if inn_xml else None
            nodes[str(nid)] = {
                "id": str(nd.get("id", nid)),
                "x": float(nd["x"]),
                "y": float(nd["y"]),
                "element": int(nd.get("element", 6)),
                "charge": int(nd.get("charge", 0) or 0),
                "radical": int(nd.get("radical", 0) or 0),
                "isotope": int(nd.get("isotope", 0) or 0),
                "num_h": int(nd["num_h"]) if nd.get("num_h") is not None else None,
                "node_type": str(nd.get("node_type", "Element")),
                "color": normalize_hex_color(str(nd.get("color", "#000000"))),
                "label_just": str(nd.get("label_just", "")),
                "label_display": str(nd.get("label_display", "")),
                "label_spans": spans,
                "label_size": float(nd.get("label_size", 14.0)),
                "label_offset": lbl_off,
                **(
                    {"label_line_height": float(nd["label_line_height"])}
                    if nd.get("label_line_height") is not None
                    else {}
                ),
                "inner_fragment": inn_el,
                "is_markush": bool(nd.get("is_markush", False)),
                "is_truncation_tip": bool(nd.get("is_truncation_tip", False)),
            }

        bonds: List[Dict[str, Any]] = []
        for bd in graph.get("bonds") or []:
            bonds.append(
                {
                    "id": str(bd.get("id", "")),
                    "b": str(bd["b"]),
                    "e": str(bd["e"]),
                    "order": str(bd.get("order", "1")),
                    "display": str(bd.get("display", "")),
                    "double_position": str(bd.get("double_position", "")),
                    "color": normalize_hex_color(str(bd.get("color", "#000000"))),
                    "z": int(bd.get("z", 1)),
                    "crossing_bonds": [str(c) for c in (bd.get("crossing_bonds") or [])],
                    "is_markush": bool(bd.get("is_markush", False)),
                    **(
                        {
                            k_ex: bd[k_ex]
                            for k_ex in ("line_width", "bold_width", "bond_spacing", "hash_spacing", "dash_pattern", "stroke_opacity", "end_color")
                            if bd.get(k_ex) is not None
                        }
                    ),
                }
            )

        decs = [copy.deepcopy(d) for d in (graph.get("decorations") or [])]
        metrics = doc.get("metrics") or {}
        stamp_recipe = cls._decode_json_val(doc.get("source")) if doc.get("source") is not None else None
        edit_log: List[Tuple[str, Tuple[Any, ...], Dict[str, Any]]] = []
        for entry in doc.get("edit_log") or []:
            if isinstance(entry, dict) and entry.get("op"):
                raw_args = entry.get("args") or []
                raw_kw = entry.get("kwargs") or {}
                edit_log.append(
                    (
                        str(entry["op"]),
                        tuple(cls._decode_json_val(a) for a in raw_args),
                        {str(k): cls._decode_json_val(v) for k, v in raw_kw.items()},
                    )
                )

        summary_doc = doc.get("summary") if isinstance(doc.get("summary"), dict) else {}
        out = cls(
            nodes=nodes,
            bonds=bonds,
            decorations=decs,
            bond_length=float(metrics.get("bond_length", _DEFAULT_BL)),
            label_size=float(metrics.get("label_size", 14.0)),
            style_pack=str(metrics.get("style_pack", "thesis_minimal")),
            role_ids={str(k): str(v) for k, v in (doc.get("role_map") or {}).items()},
            stamp_recipe=stamp_recipe if isinstance(stamp_recipe, dict) else None,
            edit_log=edit_log,
            transform_history=[copy.deepcopy(t) for t in (doc.get("transforms") or [])],
            scaffold_summary=summary_doc.get("scaffolds") if isinstance(summary_doc.get("scaffolds"), list) else None,
        )
        if metrics.get("next_id_num") is not None:
            out._next_id_num = int(metrics["next_id_num"])
        return out


__all__ = ["Mol"]
