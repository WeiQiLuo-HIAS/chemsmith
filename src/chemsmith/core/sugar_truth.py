"""Single source of truth for monosaccharides and declarative SugarSpec compiler."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

from .ir import AtomIR, BondIR, ChemIR, MotifTagIR, StereoIR, _perm_parity, ir_from_rdkit, verify_ir


@dataclass(frozen=True)
class SugarTruthEntry:
    canonical_name: str
    ring_type: str  # pyranose | furanose | ulopyranosonic
    series: str  # D | L
    default_conformer: str  # 4C1 | 1C4 | 2C5 | haworth
    ring_stereo_up: Dict[str, bool]  # ring C -> substituent UP (+y)
    c2_group: str = "OH"  # OH | NHAc | H
    c6_kind: str = "CH2OH"  # CH2OH | CH3 | COOH | H | CH(OH)CH2OH | glycerol
    alpha_is_up: Optional[bool] = None  # Explicit override when pentopyranose/ulopyranosonic differs from hexose rule
    c5_side_cip: Optional[str] = None  # For hexofuranoses (e.g. D-Manf C5 = "R")
    ref_inchikey_alpha: Optional[str] = None
    ref_inchikey_beta: Optional[str] = None


SUGAR_TRUTH_TABLE: Dict[str, SugarTruthEntry] = {
    # 8 D-hexopyranoses (default 4C1)
    "D-Glcp": SugarTruthEntry(
        canonical_name="D-Glcp",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": False, "C3": True, "C4": False, "C5": True},
        ref_inchikey_alpha="WQZGKKKJIJFFOK-DVKNGEFBSA-N",
        ref_inchikey_beta="WQZGKKKJIJFFOK-VFUOTHLCSA-N",
    ),
    "D-Manp": SugarTruthEntry(
        canonical_name="D-Manp",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": True, "C3": True, "C4": False, "C5": True},
        ref_inchikey_alpha="WQZGKKKJIJFFOK-PQMKYFCFSA-N",
        ref_inchikey_beta="WQZGKKKJIJFFOK-RWOPYEJCSA-N",
    ),
    "D-Galp": SugarTruthEntry(
        canonical_name="D-Galp",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": False, "C3": True, "C4": True, "C5": True},
        ref_inchikey_alpha="WQZGKKKJIJFFOK-PHYPRBDBSA-N",
        ref_inchikey_beta="WQZGKKKJIJFFOK-FPRJBGLDSA-N",
    ),
    "D-Allp": SugarTruthEntry(
        canonical_name="D-Allp",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": False, "C3": False, "C4": False, "C5": True},
        ref_inchikey_alpha="WQZGKKKJIJFFOK-UKFBFLRUSA-N",
        ref_inchikey_beta=None,
    ),
    "D-Altp": SugarTruthEntry(
        canonical_name="D-Altp",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": True, "C3": False, "C4": False, "C5": True},
        ref_inchikey_alpha="WQZGKKKJIJFFOK-TVIMKVIFSA-N",
        ref_inchikey_beta=None,
    ),
    "D-Gulp": SugarTruthEntry(
        canonical_name="D-Gulp",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": False, "C3": False, "C4": True, "C5": True},
        ref_inchikey_alpha="WQZGKKKJIJFFOK-RXRWUWDJSA-N",
        ref_inchikey_beta=None,
    ),
    "D-Idop": SugarTruthEntry(
        canonical_name="D-Idop",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": True, "C3": False, "C4": True, "C5": True},
        ref_inchikey_alpha="WQZGKKKJIJFFOK-RDQKPOQOSA-N",
        ref_inchikey_beta=None,
    ),
    "D-Talp": SugarTruthEntry(
        canonical_name="D-Talp",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": True, "C3": True, "C4": True, "C5": True},
        ref_inchikey_alpha="WQZGKKKJIJFFOK-URLGYRAOSA-N",
        ref_inchikey_beta=None,
    ),
    # 6-deoxy sugars
    "L-Rhap": SugarTruthEntry(
        canonical_name="L-Rhap",
        ring_type="pyranose",
        series="L",
        default_conformer="1C4",
        ring_stereo_up={"C2": False, "C3": False, "C4": True, "C5": False},
        c6_kind="CH3",
        ref_inchikey_alpha="SHZGCJCMOBCMKK-HGVZOGFYSA-N",
        ref_inchikey_beta="SHZGCJCMOBCMKK-YJRYQGEOSA-N",
    ),
    "L-Fucp": SugarTruthEntry(
        canonical_name="L-Fucp",
        ring_type="pyranose",
        series="L",
        default_conformer="1C4",
        ring_stereo_up={"C2": True, "C3": False, "C4": False, "C5": False},
        c6_kind="CH3",
        ref_inchikey_alpha="SHZGCJCMOBCMKK-SXUWKVJYSA-N",
        ref_inchikey_beta=None,
    ),
    "D-Quip": SugarTruthEntry(
        canonical_name="D-Quip",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": False, "C3": True, "C4": False, "C5": True},
        c6_kind="CH3",
        ref_inchikey_alpha="SHZGCJCMOBCMKK-DVKNGEFBSA-N",
        ref_inchikey_beta=None,
    ),
    # Amino sugars
    "D-GlcNAc": SugarTruthEntry(
        canonical_name="D-GlcNAc",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": False, "C3": True, "C4": False, "C5": True},
        c2_group="NHAc",
        ref_inchikey_alpha=None,
        ref_inchikey_beta="OVRNDRQMDRJTHS-FMDGEEDCSA-N",
    ),
    "D-GalNAc": SugarTruthEntry(
        canonical_name="D-GalNAc",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": False, "C3": True, "C4": True, "C5": True},
        c2_group="NHAc",
        ref_inchikey_alpha="OVRNDRQMDRJTHS-CBQIKETKSA-N",
        ref_inchikey_beta="OVRNDRQMDRJTHS-JAJWTYFOSA-N",
    ),
    # Uronic acids
    "D-GlcA": SugarTruthEntry(
        canonical_name="D-GlcA",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": False, "C3": True, "C4": False, "C5": True},
        c6_kind="COOH",
        ref_inchikey_alpha="AEMOLEFTQBMNLQ-WAXACMCWSA-N",
        ref_inchikey_beta="AEMOLEFTQBMNLQ-QIUUJYRFSA-N",
    ),
    "L-IdoA": SugarTruthEntry(
        canonical_name="L-IdoA",
        ring_type="pyranose",
        series="L",
        default_conformer="1C4",
        ring_stereo_up={"C2": False, "C3": True, "C4": False, "C5": False},
        c6_kind="COOH",
        ref_inchikey_alpha="AEMOLEFTQBMNLQ-VCSGLWQLSA-N",
        ref_inchikey_beta=None,
    ),
    # Pentopyranoses
    "D-Xylp": SugarTruthEntry(
        canonical_name="D-Xylp",
        ring_type="pyranose",
        series="D",
        default_conformer="4C1",
        ring_stereo_up={"C2": False, "C3": True, "C4": False},
        c6_kind="H",
        ref_inchikey_alpha=None,
        ref_inchikey_beta="SRBFZHDQGSBBOR-KKQCNMDGSA-N",
    ),
    "L-Arap": SugarTruthEntry(
        canonical_name="L-Arap",
        ring_type="pyranose",
        series="L",
        default_conformer="4C1",
        ring_stereo_up={"C2": False, "C3": True, "C4": True},
        c6_kind="H",
        alpha_is_up=False,
        ref_inchikey_alpha="SRBFZHDQGSBBOR-KLVWXMOXSA-N",
        ref_inchikey_beta=None,
    ),
    # Furanoses (Haworth)
    "D-Ribf": SugarTruthEntry(
        canonical_name="D-Ribf",
        ring_type="furanose",
        series="D",
        default_conformer="haworth",
        ring_stereo_up={"C2": False, "C3": False, "C4": True},
        c6_kind="CH2OH",
        ref_inchikey_alpha="HMFHBZSHGGEWLO-AIHAYLRMSA-N",
        ref_inchikey_beta="HMFHBZSHGGEWLO-TXICZTDVSA-N",
    ),
    "D-Manf": SugarTruthEntry(
        canonical_name="D-Manf",
        ring_type="furanose",
        series="D",
        default_conformer="haworth",
        ring_stereo_up={"C2": True, "C3": True, "C4": True},
        c6_kind="CH(OH)CH2OH",
        c5_side_cip="R",
        ref_inchikey_alpha="AVVWPBAENSWJCB-DVKNGEFBSA-N",
        ref_inchikey_beta="AVVWPBAENSWJCB-VFUOTHLCSA-N",
    ),
    "D-Glcf": SugarTruthEntry(
        canonical_name="D-Glcf",
        ring_type="furanose",
        series="D",
        default_conformer="haworth",
        ring_stereo_up={"C2": False, "C3": True, "C4": True},
        c6_kind="CH(OH)CH2OH",
        c5_side_cip="R",
        ref_inchikey_alpha="AVVWPBAENSWJCB-UKFBFLRUSA-N",
        ref_inchikey_beta=None,
    ),
    # Sialic acid (Neu5Ac)
    "D-Neu5Ac": SugarTruthEntry(
        canonical_name="D-Neu5Ac",
        ring_type="ulopyranosonic",
        series="D",
        default_conformer="2C5",
        ring_stereo_up={"C4": False, "C5": True, "C6": False},
        c2_group="NHAc",
        c6_kind="glycerol",
        ref_inchikey_alpha="SQVRNKJHWKZAKO-YRMXFSIDSA-N",
        ref_inchikey_beta="SQVRNKJHWKZAKO-PFQGKNLYSA-N",
    ),
}

_ALIASES: Dict[str, str] = {}
for _k in list(SUGAR_TRUTH_TABLE.keys()):
    _ALIASES[_k.lower()] = _k
# Convenience short aliases
for _short, _canon in [
    ("d-glc", "D-Glcp"),
    ("glc", "D-Glcp"),
    ("glcp", "D-Glcp"),
    ("d-man", "D-Manp"),
    ("man", "D-Manp"),
    ("manp", "D-Manp"),
    ("d-gal", "D-Galp"),
    ("gal", "D-Galp"),
    ("galp", "D-Galp"),
    ("l-rha", "L-Rhap"),
    ("rha", "L-Rhap"),
    ("rhap", "L-Rhap"),
    ("l-fuc", "L-Fucp"),
    ("fuc", "L-Fucp"),
    ("fucp", "L-Fucp"),
    ("d-qui", "D-Quip"),
    ("glcnac", "D-GlcNAc"),
    ("galnac", "D-GalNAc"),
    ("glca", "D-GlcA"),
    ("idoa", "L-IdoA"),
    ("neu5ac", "D-Neu5Ac"),
    ("manf", "D-Manf"),
    ("ribf", "D-Ribf"),
    ("glcf", "D-Glcf"),
]:
    _ALIASES[_short] = _canon


def parse_sugar_name(name: str) -> Tuple[str, SugarTruthEntry]:
    """Parse names like 'alpha-D-Manp', 'β-L-Rhap', 'D-Glcp' into (anomer, SugarTruthEntry)."""
    s = name.strip()
    s = s.replace("α", "alpha").replace("β", "beta")
    anomer = "unspecified"
    m = re.match(r"^(alpha|beta|a|b)[-\s]+(.+)$", s, flags=re.IGNORECASE)
    if m:
        tok = m.group(1).lower()
        anomer = "alpha" if tok in ("alpha", "a") else "beta"
        s = m.group(2).strip()
    key = _ALIASES.get(s.lower())
    if key is None:
        raise ValueError(f"Unknown sugar name: {name!r}")
    return anomer, SUGAR_TRUTH_TABLE[key]


def anomeric_is_up(entry: SugarTruthEntry, anomer: str) -> Optional[bool]:
    """Return True if anomeric heavy substituent points UP (+y), False if DOWN (-y)."""
    if anomer == "unspecified":
        return None
    if entry.alpha_is_up is not None:
        return entry.alpha_is_up if anomer == "alpha" else (not entry.alpha_is_up)
    if entry.ring_type == "ulopyranosonic":
        # Verified against PubChem alpha/beta-D-Neu5Ac in 2C5: alpha OH = eq DOWN, beta OH = ax UP
        return anomer == "beta"
    # Standard pyranose & furanose Fischer-to-Haworth convention:
    # D-series: alpha = DOWN, beta = UP; L-series: alpha = UP, beta = DOWN
    if entry.series == "D":
        return anomer == "beta"
    return anomer == "alpha"


_GENERIC_TOKEN_PREFIX = "__GENERIC__:"

_GENERIC_FLIP_TO_CANON: Dict[str, str] = {
    "PGO": "OPG",
    "PgO": "OPg",
    "RO": "OR",
    "R'O": "OR'",
    "ArO": "OAr",
    "PGHN": "NHPG",
    "PgHN": "NHPg",
    "RHN": "NHR",
    "PGS": "SPG",
    "PgS": "SPg",
    "RS": "SR",
    "ArS": "SAr",
}

_REAL_FLIP_TO_CANON: Dict[str, str] = {
    "BnO": "OBn",
    "AcO": "OAc",
    "BzO": "OBz",
    "MeO": "OMe",
    "EtO": "OEt",
    "PivO": "OPiv",
    "LevO": "OLev",
    "PMBO": "OPMB",
    "NapO": "ONap",
    "MpO": "OMp",
    "TMSO": "OTMS",
    "TESO": "OTES",
    "TBSO": "OTBS",
    "TIPSO": "OTIPS",
    "TBDPSO": "OTBDPS",
    "TfO": "OTf",
    "TsO": "OTs",
    "MsO": "OMs",
    "HO": "OH",
}

_GENERIC_LABEL_RE = re.compile(
    r"^(?:O(?:PG|Pg|P|R|Ar|Acyl)|(?:NH|N|S)(?:PG|Pg|P|R|Ar)|(?:PG|Pg|P|R|X|LG|Nu|Ar|E|Z))(?:\d+|['\u2032]+)?$"
)


def _resolve_generic_label(sub_name: str) -> Optional[str]:
    """Return canonical heteroatom-first generic label (e.g. 'OPG', 'OR', 'PG') or None."""
    s = str(sub_name or "").strip()
    if not s:
        return None
    if s in _GENERIC_FLIP_TO_CANON:
        return _GENERIC_FLIP_TO_CANON[s]
    # Handle indexed/primed flipped oxygen forms like PG1O -> OPG1, R1O -> OR1, P1O -> OP1
    m_flip = re.match(r"^((?:PG|Pg|P|R|Ar)(?:\d+|['\u2032]+))O$", s)
    if m_flip:
        return "O" + m_flip.group(1)
    if _GENERIC_LABEL_RE.match(s):
        return s
    return None


def _norm_pos_key(pos_key: Any) -> str:
    """Normalize residue position keys (2, '2', 'c2', 'C2') -> 'C2'."""
    s = str(pos_key).strip()
    if s.isdigit():
        return f"C{s}"
    if len(s) >= 2 and s[0] in ("c", "C") and s[1:].isdigit():
        return f"C{s[1:]}"
    return s


def _pg_to_oxy_sub(pg_val: str) -> str:
    """Convert a protecting group token (e.g. 'PG', 'Bn', 'OPG', 'PGO') into an O-linked substituent name."""
    s = str(pg_val or "").strip()
    if not s:
        return "OH"
    if s in ("H", "OH", "NH2", "NHAc", "F", "Cl", "Br", "I") or "[*]" in s:
        return s
    if s in _GENERIC_FLIP_TO_CANON:
        return _GENERIC_FLIP_TO_CANON[s]
    if s in _REAL_FLIP_TO_CANON:
        return _REAL_FLIP_TO_CANON[s]
    m_flip = re.match(r"^((?:PG|Pg|P|R|Ar)(?:\d+|['\u2032]+))O$", s)
    if m_flip:
        return "O" + m_flip.group(1)
    if s.startswith(("NH", "NP", "S")):
        return s
    if s[0] == "O" and len(s) >= 2 and not s.startswith(("Os", "Og")):
        return s
    return f"O{s}"


def _infer_pg_from_markush(mp_raw: Any, registry_map: Dict[str, str]) -> Optional[str]:
    """Infer default O-protecting group from a markush_protect spec (e.g. '(OPG)n' -> 'OPG', '(OR)n' -> 'OR')."""
    if mp_raw is None:
        return None
    raw_lbl = mp_raw if isinstance(mp_raw, str) else (mp_raw.get("label") if isinstance(mp_raw, dict) else None)
    if not raw_lbl:
        return None
    s = str(raw_lbl).strip()
    s = re.sub(r"_\{[^}]*\}\s*$", "", s)
    s = re.sub(r"[nmxk]\s*$", "", s)
    if s.startswith("(") and s.endswith(")"):
        s = s[1:-1].strip()
    if not s:
        return None
    cand = _pg_to_oxy_sub(s)
    if _resolve_generic_label(cand) is not None:
        return cand
    if cand in registry_map or (cand.startswith("O") and cand[1:] in registry_map):
        return cand
    return None


def _sub_smiles_for_name(sub_name: str, registry_map: Dict[str, str]) -> str:
    s_in = _REAL_FLIP_TO_CANON.get(sub_name, sub_name)
    if s_in in registry_map:
        return registry_map[s_in]
    if f"O{s_in}" in registry_map:
        return registry_map[f"O{s_in}"]
    if s_in.startswith("O") and len(s_in) > 1 and s_in[1:] in registry_map and registry_map[s_in[1:]].startswith("[*]O"):
        return registry_map[s_in[1:]]
    if s_in == "OH":
        return "[*]O"
    if s_in == "H":
        return "[*][H]"
    if s_in == "NH2":
        return "[*]N"
    if s_in in ("F", "Cl", "Br", "I"):
        return f"[*]{s_in}"
    if "[*]" in s_in:
        return s_in
    gen_lbl = _resolve_generic_label(s_in)
    if gen_lbl is not None:
        return f"{_GENERIC_TOKEN_PREFIX}{gen_lbl}"
    raise ValueError(f"Unknown substituent {sub_name!r}; register in abbreviations.json or pass [*] SMILES")


def _load_abbr_smiles_map() -> Dict[str, str]:
    from ..packs import load_packs

    bundle = load_packs()
    return {item["label"]: item["smiles"] for item in bundle.abbreviations}


def _tet_dirs_at_ring_vertex(
    coords: Dict[str, Tuple[float, float, float]],
    ring_order: List[str],
    k: int,
) -> Tuple[List[float], List[float]]:
    p = coords[ring_order[k]]
    p1 = coords[ring_order[(k - 1) % len(ring_order)]]
    p2 = coords[ring_order[(k + 1) % len(ring_order)]]
    u = [p1[i] - p[i] for i in range(3)]
    v = [p2[i] - p[i] for i in range(3)]
    nu = math.sqrt(sum(c * c for c in u))
    nv = math.sqrt(sum(c * c for c in v))
    u = [c / nu for c in u]
    v = [c / nv for c in v]
    bis = [-(u[i] + v[i]) for i in range(3)]
    nb = math.sqrt(sum(c * c for c in bis))
    bis = [c / nb for c in bis]
    cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    nc = math.sqrt(sum(c * c for c in cr))
    cr = [c / nc for c in cr]
    if cr[1] < 0:
        cr = [-c for c in cr]
    c54, s54 = math.sqrt(1.0 / 3.0), math.sqrt(2.0 / 3.0)
    vu = [c54 * bis[i] + s54 * cr[i] for i in range(3)]
    vd = [c54 * bis[i] - s54 * cr[i] for i in range(3)]
    if vu[1] < vd[1]:
        vu, vd = vd, vu
    return vu, vd


def _attach_smiles_branch_3d(
    rw: Chem.RWMol,
    pos: Dict[int, Tuple[float, float, float]],
    anchor_idx: int,
    direction: Tuple[float, float, float],
    smiles_with_star: str,
    tag_map: Dict[int, str],
    prefix: str,
    recorded_stereo: Optional[Dict[str, List[Any]]] = None,
) -> int:
    """Attach a SMILES branch containing one [*] atom onto anchor_idx at direction. Returns root atom idx."""
    if smiles_with_star == "[*][H]":
        h_idx = rw.AddAtom(Chem.Atom(1))
        rw.AddBond(anchor_idx, h_idx, Chem.BondType.SINGLE)
        p0 = pos[anchor_idx]
        pos[h_idx] = (p0[0] + 1.09 * direction[0], p0[1] + 1.09 * direction[1], p0[2] + 1.09 * direction[2])
        tag_map[h_idx] = f"{prefix}_H"
        return h_idx

    if smiles_with_star.startswith(_GENERIC_TOKEN_PREFIX):
        gen_lbl = smiles_with_star[len(_GENERIC_TOKEN_PREFIX):]
        da = Chem.Atom(0)
        da.SetProp("atomLabel", gen_lbl)
        d_idx = rw.AddAtom(da)
        rw.AddBond(anchor_idx, d_idx, Chem.BondType.SINGLE)
        p0 = pos[anchor_idx]
        d_nrm = math.sqrt(sum(c * c for c in direction)) or 1.0
        pos[d_idx] = (
            p0[0] + 1.48 * direction[0] / d_nrm,
            p0[1] + 1.48 * direction[1] / d_nrm,
            p0[2] + 1.48 * direction[2] / d_nrm,
        )
        tag_map[d_idx] = f"{prefix}_G"
        return d_idx

    frag = Chem.MolFromSmiles(smiles_with_star)
    if frag is None:
        raise ValueError(f"Invalid substituent SMILES: {smiles_with_star!r}")
    frag = Chem.Mol(frag)
    try:
        frag_k = Chem.Mol(frag)
        Chem.Kekulize(frag_k, clearAromaticFlags=True)
        frag = frag_k
    except Exception:
        pass
    Chem.AssignStereochemistry(frag, cleanIt=True, force=True)

    star_idx = None
    for a in frag.GetAtoms():
        if a.GetAtomicNum() == 0:
            star_idx = a.GetIdx()
            break
    if star_idx is None:
        raise ValueError(f"Substituent SMILES must contain [*] attachment point: {smiles_with_star!r}")

    star_nbrs = [b.GetOtherAtom(frag.GetAtomWithIdx(star_idx)).GetIdx() for b in frag.GetAtomWithIdx(star_idx).GetBonds()]
    if len(star_nbrs) != 1:
        raise ValueError(f"Substituent [*] must have degree 1: {smiles_with_star!r}")
    root_local = star_nbrs[0]

    has_frag_stereo = any(
        a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in frag.GetAtoms()
    ) or any(
        b.GetStereo() != Chem.BondStereo.STEREONONE for b in frag.GetBonds()
    )

    p0 = pos[anchor_idx]
    d_nrm = math.sqrt(sum(c * c for c in direction)) or 1.0
    d_unit = (direction[0] / d_nrm, direction[1] / d_nrm, direction[2] / d_nrm)
    root_pos = (p0[0] + 1.48 * d_unit[0], p0[1] + 1.48 * d_unit[1], p0[2] + 1.48 * d_unit[2])

    if has_frag_stereo:
        frag_h = Chem.AddHs(frag)
        Chem.AssignStereochemistry(frag_h, cleanIt=True, force=True)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        params.maxIterations = 50
        rc = AllChem.EmbedMolecule(frag_h, params)
        if rc != 0:
            params.useRandomCoords = True
            params.maxIterations = 50
            rc = AllChem.EmbedMolecule(frag_h, params)
        if rc != 0:
            raise ValueError(f"Failed to generate 3D conformer for chiral substituent: {smiles_with_star!r}")
        conf3d = frag_h.GetConformer()
        p_star = conf3d.GetAtomPosition(star_idx)
        p_root = conf3d.GetAtomPosition(root_local)
        vx, vy, vz = p_root.x - p_star.x, p_root.y - p_star.y, p_root.z - p_star.z
        vn = math.sqrt(vx * vx + vy * vy + vz * vz) or 1.0
        u = (vx / vn, vy / vn, vz / vn)
        v = d_unit
        dot = max(-1.0, min(1.0, u[0] * v[0] + u[1] * v[1] + u[2] * v[2]))
        cx_uv = (
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        )
        cn = math.sqrt(cx_uv[0] ** 2 + cx_uv[1] ** 2 + cx_uv[2] ** 2)

        def _rot_vec(vec: Tuple[float, float, float]) -> Tuple[float, float, float]:
            if cn < 1e-8:
                if dot > 0.0:
                    return vec
                # 180-degree proper rotation (det(R) = +1) around an orthogonal axis
                ax = (1.0, 0.0, 0.0) if abs(u[0]) < 0.9 else (0.0, 1.0, 0.0)
                ox_a = (
                    ax[1] * u[2] - ax[2] * u[1],
                    ax[2] * u[0] - ax[0] * u[2],
                    ax[0] * u[1] - ax[1] * u[0],
                )
                on = math.sqrt(ox_a[0] ** 2 + ox_a[1] ** 2 + ox_a[2] ** 2) or 1.0
                k = (ox_a[0] / on, ox_a[1] / on, ox_a[2] / on)
                kd = k[0] * vec[0] + k[1] * vec[1] + k[2] * vec[2]
                return (2.0 * kd * k[0] - vec[0], 2.0 * kd * k[1] - vec[1], 2.0 * kd * k[2] - vec[2])
            k = (cx_uv[0] / cn, cx_uv[1] / cn, cx_uv[2] / cn)
            cos_t, sin_t = dot, cn
            kd = k[0] * vec[0] + k[1] * vec[1] + k[2] * vec[2]
            kxv = (
                k[1] * vec[2] - k[2] * vec[1],
                k[2] * vec[0] - k[0] * vec[2],
                k[0] * vec[1] - k[1] * vec[0],
            )
            return (
                vec[0] * cos_t + kxv[0] * sin_t + k[0] * kd * (1.0 - cos_t),
                vec[1] * cos_t + kxv[1] * sin_t + k[1] * kd * (1.0 - cos_t),
                vec[2] * cos_t + kxv[2] * sin_t + k[2] * kd * (1.0 - cos_t),
            )

        local_to_rw: Dict[int, int] = {}
        for a in frag_h.GetAtoms():
            if a.GetIdx() == star_idx:
                continue
            na = Chem.Atom(a.GetAtomicNum())
            na.SetFormalCharge(a.GetFormalCharge())
            na.SetNumRadicalElectrons(a.GetNumRadicalElectrons())
            na.SetIsAromatic(a.GetIsAromatic())
            if a.GetIsotope():
                na.SetIsotope(a.GetIsotope())
            if a.GetNoImplicit():
                na.SetNoImplicit(True)
            if a.GetNumExplicitHs():
                na.SetNumExplicitHs(a.GetNumExplicitHs())
            ridx = rw.AddAtom(na)
            local_to_rw[a.GetIdx()] = ridx
            tag_map[ridx] = f"{prefix}_{a.GetIdx()}"
            q = conf3d.GetAtomPosition(a.GetIdx())
            rx_v, ry_v, rz_v = _rot_vec((q.x - p_root.x, q.y - p_root.y, q.z - p_root.z))
            pos[ridx] = (root_pos[0] + rx_v, root_pos[1] + ry_v, root_pos[2] + rz_v)

        for b in frag_h.GetBonds():
            u_idx, v_idx = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if u_idx == star_idx or v_idx == star_idx:
                continue
            u_rw, v_rw = local_to_rw[u_idx], local_to_rw[v_idx]
            rw.AddBond(u_rw, v_rw, b.GetBondType())
            nb = rw.GetBondBetweenAtoms(u_rw, v_rw)
            if nb is not None:
                nb.SetIsAromatic(b.GetIsAromatic())

        root_rw = local_to_rw[root_local]
        rw.AddBond(anchor_idx, root_rw, Chem.BondType.SINGLE)

        if recorded_stereo is not None:
            for a in frag_h.GetAtoms():
                if a.GetIdx() == star_idx:
                    continue
                tag = a.GetChiralTag()
                if tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
                    ridx = local_to_rw[a.GetIdx()]
                    mapped_nbrs = [
                        anchor_idx if b.GetOtherAtom(a).GetIdx() == star_idx else local_to_rw[b.GetOtherAtom(a).GetIdx()]
                        for b in a.GetBonds()
                    ]
                    cip = a.GetProp("_CIPCode") if a.HasProp("_CIPCode") else None
                    recorded_stereo["tetrahedral"].append((ridx, mapped_nbrs, tag, cip))
            for b in frag.GetBonds():
                bs = b.GetStereo()
                if bs in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
                    sat = list(b.GetStereoAtoms())
                    if len(sat) == 2:
                        d1_rw = local_to_rw[b.GetBeginAtomIdx()]
                        d2_rw = local_to_rw[b.GetEndAtomIdx()]
                        sa0_rw = anchor_idx if sat[0] == star_idx else local_to_rw[sat[0]]
                        sa1_rw = anchor_idx if sat[1] == star_idx else local_to_rw[sat[1]]
                        recorded_stereo["double_bonds"].append((d1_rw, d2_rw, sa0_rw, sa1_rw, bs))
                elif (
                    b.GetBondType() == Chem.BondType.DOUBLE
                    and bs == Chem.BondStereo.STEREONONE
                    and b.GetBeginAtomIdx() != star_idx
                    and b.GetEndAtomIdx() != star_idx
                ):
                    recorded_stereo.setdefault("unspec_double_bonds", []).append(
                        (local_to_rw[b.GetBeginAtomIdx()], local_to_rw[b.GetEndAtomIdx()])
                    )
        return root_rw

    # Simple local 3D placement using BFS distance from root (preserving explicit H & valence)
    local_to_rw = {}
    for a in frag.GetAtoms():
        if a.GetIdx() == star_idx:
            continue
        na = Chem.Atom(a.GetAtomicNum())
        na.SetFormalCharge(a.GetFormalCharge())
        na.SetNumRadicalElectrons(a.GetNumRadicalElectrons())
        na.SetIsAromatic(a.GetIsAromatic())
        if a.GetIsotope():
            na.SetIsotope(a.GetIsotope())
        if a.GetNoImplicit():
            na.SetNoImplicit(True)
        if a.GetNumExplicitHs():
            na.SetNumExplicitHs(a.GetNumExplicitHs())
        ridx = rw.AddAtom(na)
        local_to_rw[a.GetIdx()] = ridx
        tag_map[ridx] = f"{prefix}_{a.GetIdx()}"

    for b in frag.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if u == star_idx or v == star_idx:
            continue
        u_rw, v_rw = local_to_rw[u], local_to_rw[v]
        rw.AddBond(u_rw, v_rw, b.GetBondType())
        nb = rw.GetBondBetweenAtoms(u_rw, v_rw)
        if nb is not None:
            nb.SetIsAromatic(b.GetIsAromatic())
        if recorded_stereo is not None and b.GetBondType() == Chem.BondType.DOUBLE:
            recorded_stereo.setdefault("unspec_double_bonds", []).append((u_rw, v_rw))

    root_rw = local_to_rw[root_local]
    rw.AddBond(anchor_idx, root_rw, Chem.BondType.SINGLE)

    # Place root along direction, other fragment atoms deterministically relative to root
    pos[root_rw] = root_pos

    # Non-critical bond geometry for acyclic protecting group substituents
    from rdkit.Chem import rdDepictor
    rdDepictor.Compute2DCoords(frag)
    conf2d = frag.GetConformer()
    r2 = conf2d.GetAtomPosition(root_local)
    for lidx, ridx in local_to_rw.items():
        if lidx == root_local:
            continue
        q = conf2d.GetAtomPosition(lidx)
        pos[ridx] = (
            root_pos[0] + (q.x - r2.x) * 0.9,
            root_pos[1] + (q.y - r2.y) * 0.9,
            root_pos[2] + 0.05 * ((lidx % 3) - 1),
        )
    return root_rw


def _validate_residue(
    res_name: str,
    entry: SugarTruthEntry,
    subs: Dict[str, str],
    acetals: List[Any],
    anomer: str,
    anomeric_quat: Optional[Dict[str, str]],
) -> None:
    if entry.c6_kind == "CH3" and "C6" in subs:
        raise ValueError(
            f"INVALID_6DEOXY_C6_SUB: residue {res_name!r} ({entry.canonical_name}) is 6-deoxy and cannot accept C6 substituent {subs['C6']!r}"
        )
    if entry.c6_kind == "H" and "C6" in subs:
        raise ValueError(
            f"INVALID_PENTOSE_C6_SUB: residue {res_name!r} ({entry.canonical_name}) is a pentose without C6"
        )
    for ac in acetals:
        sites = ac["sites"] if isinstance(ac, dict) else ac
        if len(sites) != 2:
            raise ValueError(f"INVALID_ACETAL_SITES: {ac!r}")
        s1, s2 = sites
        anom_pos = "C2" if entry.ring_type == "ulopyranosonic" else "C1"
        u1 = anomeric_is_up(entry, anomer) if s1 == anom_pos else entry.ring_stereo_up.get(s1)
        u2 = anomeric_is_up(entry, anomer) if s2 == anom_pos else entry.ring_stereo_up.get(s2)
        if u1 is not None and u2 is not None:
            # Vicinal ring diol cyclic acetal must be CIS!
            if u1 != u2:
                raise ValueError(
                    f"INVALID_TRANS_ACETAL: residue {res_name!r} ({entry.canonical_name}) has trans substituents at {s1} (up={u1}) and {s2} (up={u2}); cannot form fused 5-membered cyclic acetal"
                )
    if anomeric_quat and len(anomeric_quat) > 2:
        raise ValueError(f"INVALID_ANOMERIC_QUAT: max 2 substituents (alpha, beta), got {anomeric_quat!r}")


def compile_sugar_spec(spec: Dict[str, Any]) -> ChemIR:
    """Compile a declarative SugarSpec (single residue or oligosaccharide) into ChemIR."""
    abbr_map = _load_abbr_smiles_map()

    if "residues" in spec:
        residues_spec = dict(spec["residues"])
        linkages = list(spec.get("linkages", []))
    else:
        residues_spec = {"r1": dict(spec)}
        linkages = []

    rw = Chem.RWMol()
    pos: Dict[int, Tuple[float, float, float]] = {}
    tag_map: Dict[int, str] = {}
    motif_specs: List[Tuple[str, SugarTruthEntry, str, Dict[str, int], Dict[str, str], List[Any], str, Dict[str, Any]]] = []
    # map residue.position -> (carbon_rw_idx, exocyclic_O_or_N_or_None, dir_vec)
    site_attach_points: Dict[Tuple[str, str], Tuple[int, Optional[int], Tuple[float, float, float]]] = {}
    recorded_stereo: Dict[str, List[Any]] = {"tetrahedral": [], "double_bonds": [], "unspec_double_bonds": []}

    def _attach(anchor_idx: int, direction: Tuple[float, float, float], smi_star: str, pref: str) -> int:
        return _attach_smiles_branch_3d(
            rw, pos, anchor_idx, direction, smi_star, tag_map, pref, recorded_stereo=recorded_stereo
        )

    # Build a set of linked sites so we replace the OH/anomeric site cleanly instead of creating then deleting atoms
    linked_targets: Dict[Tuple[str, str], Dict[str, Any]] = {}
    linked_donors: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for idx, lk in enumerate(linkages):
        d_res, d_pos = lk["from"].split(".")
        a_res, a_pos = lk["to"].split(".")
        linked_donors[(d_res, d_pos)] = {"idx": idx, **lk}
        linked_targets[(a_res, a_pos)] = {"idx": idx, **lk}

    top_pg_default = spec.get("pg")
    is_single_res_spec = "residues" not in spec

    for res_idx, (res_id, rspec) in enumerate(residues_spec.items()):
        anomer, entry = parse_sugar_name(rspec["sugar"])
        conformer = rspec.get("conformer", entry.default_conformer)

        # Merge pg_map / positions / subs (precedence: subs > positions > pg_map)
        subs: Dict[str, str] = {}
        raw_pg_map = rspec.get("pg_map")
        if isinstance(raw_pg_map, dict):
            for pk, pv in raw_pg_map.items():
                if pv is not None:
                    subs[_norm_pos_key(pk)] = _pg_to_oxy_sub(str(pv))
        raw_positions = rspec.get("positions")
        if isinstance(raw_positions, dict):
            for pk, pv in raw_positions.items():
                if pv is not None:
                    subs[_norm_pos_key(pk)] = str(pv).strip()
        raw_subs = rspec.get("subs")
        if isinstance(raw_subs, dict):
            for pk, pv in raw_subs.items():
                if pv is not None:
                    subs[_norm_pos_key(pk)] = str(pv).strip()

        pg_raw = rspec.get("pg", top_pg_default if top_pg_default is not None else None)
        mp_raw = rspec.get("markush_protect", spec.get("markush_protect") if is_single_res_spec else None)
        keep_raw = rspec.get("keep_positions")
        if keep_raw is None and isinstance(mp_raw, dict) and "keep_positions" in mp_raw:
            keep_raw = mp_raw.get("keep_positions")
        if keep_raw is None and is_single_res_spec:
            keep_raw = spec.get("keep_positions")

        strip_mode = (keep_raw is not None) or (mp_raw is not None)
        keep_set: set[str] = {_norm_pos_key(p) for p in (keep_raw or [])}

        if pg_raw is not None and str(pg_raw).strip():
            default_oxy_sub = _pg_to_oxy_sub(str(pg_raw))
        elif mp_raw is not None:
            default_oxy_sub = _infer_pg_from_markush(mp_raw, abbr_map) or "OH"
        else:
            default_oxy_sub = "OH"

        protect_anomeric = rspec.get("protect_anomeric", True)
        if pg_raw is not None and str(pg_raw).strip() and protect_anomeric:
            c1_default_sub = default_oxy_sub
        elif strip_mode and "C1" in keep_set:
            c1_default_sub = default_oxy_sub
        else:
            c1_default_sub = "OH"

        acetals = list(rspec.get("acetals", []))
        anomeric_quat = rspec.get("anomeric_quat")
        _validate_residue(res_id, entry, subs, acetals, anomer, anomeric_quat)

        # Offset each residue in 3D space only to prevent accidental coordinate collision (stars are local!)
        ox = res_idx * 30.0

        # Track which ring positions are in acetals
        acetal_sites: Dict[str, Tuple[int, str]] = {}
        for ac_idx, ac in enumerate(acetals):
            sites = ac["sites"] if isinstance(ac, dict) else ac
            kind = ac.get("kind", "isopropylidene") if isinstance(ac, dict) else "isopropylidene"
            acetal_sites[_norm_pos_key(sites[0])] = (ac_idx, kind)
            acetal_sites[_norm_pos_key(sites[1])] = (ac_idx, kind)

        def _pos_kept(pos_name: str) -> bool:
            return (
                (not strip_mode)
                or (pos_name in keep_set)
                or (pos_name in subs)
                or (pos_name in acetal_sites)
                or ((res_id, pos_name) in linked_targets)
                or ((res_id, pos_name) in linked_donors)
            )

        atom_map_idx: Dict[str, int] = {}

        if entry.ring_type in ("pyranose", "ulopyranosonic"):
            d = 1.54
            R = d * math.sqrt(8.0 / 9.0)
            h = R / math.sqrt(32.0)
            sign_conf = 1.0 if conformer == "4C1" else -1.0
            if entry.ring_type == "ulopyranosonic":
                ring_labels = ["C2", "C3", "C4", "C5", "C6", "O6"]
                ring_elems = [6, 6, 6, 6, 6, 8]
                anom_cname = "C2"
                c_tail_name = "C6"
            else:
                ring_labels = ["C1", "C2", "C3", "C4", "C5", "O5"]
                ring_elems = [6, 6, 6, 6, 6, 8]
                anom_cname = "C1"
                c_tail_name = "C5"

            ring_coords: Dict[str, Tuple[float, float, float]] = {}
            for k, (rlab, znum) in enumerate(zip(ring_labels, ring_elems)):
                th = math.radians(k * 60.0)
                y = (-1.0 if k % 2 == 0 else 1.0) * h * sign_conf
                c3d = (ox + R * math.cos(th), y, R * math.sin(th))
                ring_coords[rlab] = c3d
                aidx = rw.AddAtom(Chem.Atom(znum))
                atom_map_idx[rlab] = aidx
                pos[aidx] = c3d
                tag_map[aidx] = f"{res_id}.{rlab}"

            for k in range(6):
                rw.AddBond(atom_map_idx[ring_labels[k]], atom_map_idx[ring_labels[(k + 1) % 6]], Chem.BondType.SINGLE)

            # Anomeric substituents
            vu, vd = _tet_dirs_at_ring_vertex(ring_coords, ring_labels, 0)
            p_anom = ring_coords[anom_cname]
            if entry.ring_type == "ulopyranosonic":
                # Neu5Ac C2: OH/OR + COOH (alpha => OH eq DOWN, COOH ax UP)
                c2_up = anomeric_is_up(entry, anomer)
                if c2_up is None:
                    raise ValueError(f"Neu5Ac requires alpha or beta anomer on {res_id}")
                v_or = vu if c2_up else vd
                v_co = vd if c2_up else vu
                # COOH
                co_sub = subs.get("C1", "CO2H")
                _attach(atom_map_idx[anom_cname], tuple(v_co), _sub_smiles_for_name(co_sub, abbr_map), f"{res_id}.C1")
                if (res_id, anom_cname) in linked_donors:
                    site_attach_points[(res_id, anom_cname)] = (atom_map_idx[anom_cname], None, tuple(v_or))
                else:
                    anom_sub = subs.get("C2", c1_default_sub)
                    _attach(atom_map_idx[anom_cname], tuple(v_or), _sub_smiles_for_name(anom_sub, abbr_map), f"{res_id}.C2sub")
            elif anomeric_quat:
                # Dual substitution on C1 (quaternary center!)
                a_up = anomeric_is_up(entry, "alpha")
                b_up = anomeric_is_up(entry, "beta")
                v_alpha = vu if a_up else vd
                v_beta = vu if b_up else vd
                if "alpha" in anomeric_quat:
                    _attach(atom_map_idx["C1"], tuple(v_alpha), _sub_smiles_for_name(anomeric_quat["alpha"], abbr_map), f"{res_id}.C1a")
                elif (res_id, "C1") in linked_donors:
                    site_attach_points[(res_id, "C1")] = (atom_map_idx["C1"], None, tuple(v_alpha))
                else:
                    _attach(atom_map_idx["C1"], tuple(v_alpha), _sub_smiles_for_name(subs.get("C1", c1_default_sub), abbr_map), f"{res_id}.C1a")

                if "beta" in anomeric_quat:
                    _attach(atom_map_idx["C1"], tuple(v_beta), _sub_smiles_for_name(anomeric_quat["beta"], abbr_map), f"{res_id}.C1b")
                elif (res_id, "C1") in linked_donors and "alpha" in anomeric_quat:
                    site_attach_points[(res_id, "C1")] = (atom_map_idx["C1"], None, tuple(v_beta))
                elif "alpha" in anomeric_quat:
                    _attach(atom_map_idx["C1"], tuple(v_beta), _sub_smiles_for_name(subs.get("C1", c1_default_sub), abbr_map), f"{res_id}.C1b")
            else:
                if (res_id, "C1") in linked_donors:
                    lk_anom = linked_donors[(res_id, "C1")].get("anomer", anomer)
                    is_up = anomeric_is_up(entry, lk_anom if lk_anom != "unspecified" else anomer)
                else:
                    is_up = anomeric_is_up(entry, anomer)
                if is_up is not None:
                    v_sub = vu if is_up else vd
                    v_h = vd if is_up else vu
                    h_idx = rw.AddAtom(Chem.Atom(1))
                    rw.AddBond(atom_map_idx["C1"], h_idx, Chem.BondType.SINGLE)
                    pos[h_idx] = tuple(p_anom[i] + 1.09 * v_h[i] for i in range(3))
                    tag_map[h_idx] = f"{res_id}.H1"
                else:
                    v_sub = vd
                if (res_id, "C1") in linked_donors:
                    site_attach_points[(res_id, "C1")] = (atom_map_idx["C1"], None, tuple(v_sub))
                elif "C1" not in acetal_sites:
                    c1_sub = subs.get("C1", c1_default_sub)
                    _attach(atom_map_idx["C1"], tuple(v_sub), _sub_smiles_for_name(c1_sub, abbr_map), f"{res_id}.C1sub")

            # Ring carbons C2, C3, C4 (or C3, C4, C5 for Neu5Ac)
            mid_positions = ["C3", "C4", "C5"] if entry.ring_type == "ulopyranosonic" else ["C2", "C3", "C4"]
            for k, cname in enumerate(mid_positions, start=1):
                vu, vd = _tet_dirs_at_ring_vertex(ring_coords, ring_labels, k)
                pc = ring_coords[cname]
                if entry.ring_type == "ulopyranosonic" and cname == "C3":
                    # CH2
                    continue
                if not _pos_kept(cname):
                    continue
                is_up = entry.ring_stereo_up[cname]
                v_sub = vu if is_up else vd
                v_h = vd if is_up else vu
                h_idx = rw.AddAtom(Chem.Atom(1))
                rw.AddBond(atom_map_idx[cname], h_idx, Chem.BondType.SINGLE)
                pos[h_idx] = tuple(pc[i] + 1.09 * v_h[i] for i in range(3))
                tag_map[h_idx] = f"{res_id}.H_{cname}"

                if (res_id, cname) in linked_targets:
                    site_attach_points[(res_id, cname)] = (atom_map_idx[cname], None, tuple(v_sub))
                elif cname in subs:
                    _attach(atom_map_idx[cname], tuple(v_sub), _sub_smiles_for_name(subs[cname], abbr_map), f"{res_id}.{cname}sub")
                elif (entry.ring_type == "pyranose" and cname == "C2" and entry.c2_group == "NHAc") or (
                    entry.ring_type == "ulopyranosonic" and cname == "C5"
                ):
                    _attach(atom_map_idx[cname], tuple(v_sub), _sub_smiles_for_name("NHAc", abbr_map), f"{res_id}.{cname}nhac")
                elif cname not in acetal_sites:
                    _attach(atom_map_idx[cname], tuple(v_sub), _sub_smiles_for_name(default_oxy_sub, abbr_map), f"{res_id}.O_{cname}")

            # Tail carbon (C5 for pyranose, C6 for Neu5Ac)
            vu, vd = _tet_dirs_at_ring_vertex(ring_coords, ring_labels, 4)
            ptail = ring_coords[c_tail_name]
            tail_kept = (
                (not strip_mode)
                or (c_tail_name in keep_set)
                or ("C6" in keep_set)
                or ("C6" in subs)
                or (c_tail_name in subs)
                or ("C6" in acetal_sites)
                or ((res_id, "C6") in linked_targets)
            )
            if entry.c6_kind == "H" or not tail_kept:
                # Pentopyranose or Markush-stripped C5: C5 is bare CH2 (no C6)
                pass
            else:
                is_up = entry.ring_stereo_up[c_tail_name]
                v_sub = vu if is_up else vd
                v_h = vd if is_up else vu
                h_idx = rw.AddAtom(Chem.Atom(1))
                rw.AddBond(atom_map_idx[c_tail_name], h_idx, Chem.BondType.SINGLE)
                pos[h_idx] = tuple(ptail[i] + 1.09 * v_h[i] for i in range(3))
                tag_map[h_idx] = f"{res_id}.H_{c_tail_name}"

                if entry.c6_kind == "CH3":
                    _attach(atom_map_idx[c_tail_name], tuple(v_sub), "[*]C", f"{res_id}.C6")
                elif entry.c6_kind == "COOH":
                    c6_sub = subs.get("C6", "CO2H")
                    if c6_sub == "OH":
                        c6_sub = "CO2H"
                    elif c6_sub == "OMe":
                        c6_sub = "CO2Me"
                    _attach(atom_map_idx[c_tail_name], tuple(v_sub), _sub_smiles_for_name(c6_sub, abbr_map), f"{res_id}.C6")
                elif entry.c6_kind == "CH2OH":
                    # Add C6 methylene carbon first, then attach subs["C6"] (default default_oxy_sub) onto C6!
                    c6_idx = rw.AddAtom(Chem.Atom(6))
                    atom_map_idx["C6"] = c6_idx
                    rw.AddBond(atom_map_idx[c_tail_name], c6_idx, Chem.BondType.SINGLE)
                    p6 = tuple(ptail[i] + 1.54 * v_sub[i] for i in range(3))
                    pos[c6_idx] = p6
                    tag_map[c6_idx] = f"{res_id}.C6"
                    if (res_id, "C6") in linked_targets:
                        site_attach_points[(res_id, "C6")] = (c6_idx, None, tuple(v_sub))
                    elif "C6" not in acetal_sites:
                        c6_sub = subs.get("C6", default_oxy_sub)
                        if c6_sub in ("CO2Me", "CO2H", "CO2Et"):
                            # Uronic ester substitute replaces C6 directly if explicitly passed
                            raise ValueError("Use uronic sugar name (e.g. D-GlcA) for C6 carboxyl derivatives")
                        _attach(c6_idx, tuple(v_sub), _sub_smiles_for_name(c6_sub, abbr_map), f"{res_id}.C6sub")
                    else:
                        site_attach_points[(res_id, "C6")] = (c6_idx, None, tuple(v_sub))
                elif entry.c6_kind == "glycerol":
                    # Neu5Ac C7(R)-C8(R)-C9(OH) glycerol chain using exact local tetrahedral bases
                    def _local_tet_3(p_anchor, p_cur, swap_last: bool):
                        b1 = [p_anchor[i] - p_cur[i] for i in range(3)]
                        nb1 = math.sqrt(sum(c * c for c in b1)) or 1.0
                        b1 = [c / nb1 for c in b1]
                        ref = [0.0, 0.0, 1.0] if abs(b1[2]) < 0.9 else [0.0, 1.0, 0.0]
                        e1 = [b1[1] * ref[2] - b1[2] * ref[1], b1[2] * ref[0] - b1[0] * ref[2], b1[0] * ref[1] - b1[1] * ref[0]]
                        ne1 = math.sqrt(sum(c * c for c in e1)) or 1.0
                        e1 = [c / ne1 for c in e1]
                        e2 = [b1[1] * e1[2] - b1[2] * e1[1], b1[2] * e1[0] - b1[0] * e1[2], b1[0] * e1[1] - b1[1] * e1[0]]
                        c109, s109 = -1.0 / 3.0, math.sqrt(8.0 / 9.0)
                        ds = [
                            [c109 * b1[i] + s109 * (math.cos(math.radians(k * 120.0)) * e1[i] + math.sin(math.radians(k * 120.0)) * e2[i]) for i in range(3)]
                            for k in range(3)
                        ]
                        return (ds[0], ds[2], ds[1]) if swap_last else (ds[0], ds[1], ds[2])

                    c7 = rw.AddAtom(Chem.Atom(6))
                    c8 = rw.AddAtom(Chem.Atom(6))
                    c9 = rw.AddAtom(Chem.Atom(6))
                    o7 = rw.AddAtom(Chem.Atom(8))
                    o8 = rw.AddAtom(Chem.Atom(8))
                    o9 = rw.AddAtom(Chem.Atom(8))
                    h7 = rw.AddAtom(Chem.Atom(1))
                    h8 = rw.AddAtom(Chem.Atom(1))
                    atom_map_idx["C7"] = c7
                    atom_map_idx["C8"] = c8
                    atom_map_idx["C9"] = c9
                    rw.AddBond(atom_map_idx[c_tail_name], c7, Chem.BondType.SINGLE)
                    rw.AddBond(c7, c8, Chem.BondType.SINGLE)
                    rw.AddBond(c7, o7, Chem.BondType.SINGLE)
                    rw.AddBond(c7, h7, Chem.BondType.SINGLE)
                    rw.AddBond(c8, c9, Chem.BondType.SINGLE)
                    rw.AddBond(c8, o8, Chem.BondType.SINGLE)
                    rw.AddBond(c8, h8, Chem.BondType.SINGLE)
                    rw.AddBond(c9, o9, Chem.BondType.SINGLE)
                    p7 = tuple(ptail[i] + 1.54 * v_sub[i] for i in range(3))
                    pos[c7] = p7
                    d_o7, d_c8, d_h7 = _local_tet_3(ptail, p7, swap_last=False)
                    pos[o7] = tuple(p7[i] + 1.43 * d_o7[i] for i in range(3))
                    p8 = tuple(p7[i] + 1.54 * d_c8[i] for i in range(3))
                    pos[c8] = p8
                    pos[h7] = tuple(p7[i] + 1.09 * d_h7[i] for i in range(3))
                    d_o8, d_c9, d_h8 = _local_tet_3(p7, p8, swap_last=False)
                    pos[o8] = tuple(p8[i] + 1.43 * d_o8[i] for i in range(3))
                    p9 = tuple(p8[i] + 1.54 * d_c9[i] for i in range(3))
                    pos[c9] = p9
                    pos[h8] = tuple(p8[i] + 1.09 * d_h8[i] for i in range(3))
                    pos[o9] = tuple(p9[i] + 1.43 * d_c9[i] for i in range(3))
                    for a_ix, nm_ix in [(c7, "C7"), (c8, "C8"), (c9, "C9"), (o7, "O7"), (o8, "O8"), (o9, "O9"), (h7, "H7"), (h8, "H8")]:
                        tag_map[a_ix] = f"{res_id}.{nm_ix}"

        elif entry.ring_type == "furanose":
            R = 1.54 / (2.0 * math.sin(math.pi / 5.0))
            angles_deg = [270.0, 342.0, 54.0, 126.0, 198.0]
            ring_labels = ["O4", "C1", "C2", "C3", "C4"]
            ring_elems = [8, 6, 6, 6, 6]
            ring_coords = {}
            for rlab, znum, ang in zip(ring_labels, ring_elems, angles_deg):
                th = math.radians(ang)
                c3d = (ox + R * math.cos(th), 0.0, R * math.sin(th))
                ring_coords[rlab] = c3d
                aidx = rw.AddAtom(Chem.Atom(znum))
                atom_map_idx[rlab] = aidx
                pos[aidx] = c3d
                tag_map[aidx] = f"{res_id}.{rlab}"
            for k in range(5):
                rw.AddBond(atom_map_idx[ring_labels[k]], atom_map_idx[ring_labels[(k + 1) % 5]], Chem.BondType.SINGLE)

            def fur_dir(cname: str, is_up: bool) -> Tuple[float, float, float]:
                px, _, pz = ring_coords[cname]
                dx = px - ox
                dz = pz
                rn = math.hypot(dx, dz) or 1.0
                return (0.4 * dx / rn, 0.9 if is_up else -0.9, 0.4 * dz / rn)

            # C1
            if anomeric_quat:
                a_up = anomeric_is_up(entry, "alpha")
                b_up = anomeric_is_up(entry, "beta")
                if "alpha" in anomeric_quat:
                    _attach(atom_map_idx["C1"], fur_dir("C1", bool(a_up)), _sub_smiles_for_name(anomeric_quat["alpha"], abbr_map), f"{res_id}.C1a")
                elif (res_id, "C1") in linked_donors:
                    site_attach_points[(res_id, "C1")] = (atom_map_idx["C1"], None, fur_dir("C1", bool(a_up)))
                if "beta" in anomeric_quat:
                    _attach(atom_map_idx["C1"], fur_dir("C1", bool(b_up)), _sub_smiles_for_name(anomeric_quat["beta"], abbr_map), f"{res_id}.C1b")
                elif (res_id, "C1") in linked_donors and "alpha" in anomeric_quat:
                    site_attach_points[(res_id, "C1")] = (atom_map_idx["C1"], None, fur_dir("C1", bool(b_up)))
            else:
                if (res_id, "C1") in linked_donors:
                    lk_anom = linked_donors[(res_id, "C1")].get("anomer", anomer)
                    is_up = anomeric_is_up(entry, lk_anom if lk_anom != "unspecified" else anomer)
                else:
                    is_up = anomeric_is_up(entry, anomer)
                if is_up is not None:
                    h_idx = rw.AddAtom(Chem.Atom(1))
                    rw.AddBond(atom_map_idx["C1"], h_idx, Chem.BondType.SINGLE)
                    vh = fur_dir("C1", not is_up)
                    p1 = ring_coords["C1"]
                    pos[h_idx] = (p1[0] + vh[0], p1[1] + vh[1], p1[2] + vh[2])
                    tag_map[h_idx] = f"{res_id}.H1"
                d_c1 = fur_dir("C1", bool(is_up))
                if (res_id, "C1") in linked_donors:
                    site_attach_points[(res_id, "C1")] = (atom_map_idx["C1"], None, d_c1)
                else:
                    _attach(atom_map_idx["C1"], d_c1, _sub_smiles_for_name(subs.get("C1", c1_default_sub), abbr_map), f"{res_id}.C1sub")

            # C2, C3
            for cname in ("C2", "C3"):
                if not _pos_kept(cname):
                    continue
                is_up = entry.ring_stereo_up[cname]
                pc = ring_coords[cname]
                vh = fur_dir(cname, not is_up)
                h_idx = rw.AddAtom(Chem.Atom(1))
                rw.AddBond(atom_map_idx[cname], h_idx, Chem.BondType.SINGLE)
                pos[h_idx] = (pc[0] + vh[0], pc[1] + vh[1], pc[2] + vh[2])
                tag_map[h_idx] = f"{res_id}.H_{cname}"
                v_sub = fur_dir(cname, is_up)
                if (res_id, cname) in linked_targets:
                    site_attach_points[(res_id, cname)] = (atom_map_idx[cname], None, v_sub)
                elif cname in subs:
                    _attach(atom_map_idx[cname], v_sub, _sub_smiles_for_name(subs[cname], abbr_map), f"{res_id}.{cname}sub")
                elif cname not in acetal_sites:
                    _attach(atom_map_idx[cname], v_sub, _sub_smiles_for_name(default_oxy_sub, abbr_map), f"{res_id}.O_{cname}")

            # C4 + C5 (+ C6 for hexofuranoses)
            fur_tail_kept = (
                (not strip_mode)
                or any(p in keep_set for p in ("C4", "C5", "C6"))
                or ("C5" in subs)
                or ("C6" in subs)
                or ("C5" in acetal_sites)
                or ("C6" in acetal_sites)
                or ((res_id, "C5") in linked_targets)
                or ((res_id, "C6") in linked_targets)
            )
            if fur_tail_kept:
                is_up_c4 = entry.ring_stereo_up["C4"]
                p4 = ring_coords["C4"]
                vh4 = fur_dir("C4", not is_up_c4)
                h4_idx = rw.AddAtom(Chem.Atom(1))
                rw.AddBond(atom_map_idx["C4"], h4_idx, Chem.BondType.SINGLE)
                pos[h4_idx] = (p4[0] + vh4[0], p4[1] + vh4[1], p4[2] + vh4[2])
                tag_map[h4_idx] = f"{res_id}.H_C4"

                v_c4 = fur_dir("C4", is_up_c4)
                c5_idx = rw.AddAtom(Chem.Atom(6))
                atom_map_idx["C5"] = c5_idx
                rw.AddBond(atom_map_idx["C4"], c5_idx, Chem.BondType.SINGLE)
                p5 = (p4[0] + 1.5 * v_c4[0], p4[1] + 1.5 * v_c4[1], p4[2] + 1.5 * v_c4[2])
                pos[c5_idx] = p5
                tag_map[c5_idx] = f"{res_id}.C5"

                if entry.c6_kind == "CH2OH":
                    if (res_id, "C5") in linked_targets:
                        site_attach_points[(res_id, "C5")] = (c5_idx, None, v_c4)
                    elif "C5" not in acetal_sites:
                        _attach(c5_idx, v_c4, _sub_smiles_for_name(subs.get("C5", default_oxy_sub), abbr_map), f"{res_id}.C5sub")
                    else:
                        site_attach_points[(res_id, "C5")] = (c5_idx, None, v_c4)
                elif entry.c6_kind == "CH(OH)CH2OH":
                    c6_idx = rw.AddAtom(Chem.Atom(6))
                    h5_idx = rw.AddAtom(Chem.Atom(1))
                    atom_map_idx["C6"] = c6_idx
                    rw.AddBond(c5_idx, c6_idx, Chem.BondType.SINGLE)
                    rw.AddBond(c5_idx, h5_idx, Chem.BondType.SINGLE)
                    tag_map[c6_idx] = f"{res_id}.C6"
                    tag_map[h5_idx] = f"{res_id}.H_C5"

                    # Local tetrahedral basis around C5->C4 bond
                    b1 = [p4[i] - p5[i] for i in range(3)]
                    nb1 = math.sqrt(sum(c * c for c in b1))
                    b1 = [c / nb1 for c in b1]
                    ref = [0.0, 0.0, 1.0]
                    e1 = [b1[1] * ref[2] - b1[2] * ref[1], b1[2] * ref[0] - b1[0] * ref[2], b1[0] * ref[1] - b1[1] * ref[0]]
                    ne1 = math.sqrt(sum(c * c for c in e1)) or 1.0
                    e1 = [c / ne1 for c in e1]
                    e2 = [b1[1] * e1[2] - b1[2] * e1[1], b1[2] * e1[0] - b1[0] * e1[2], b1[0] * e1[1] - b1[1] * e1[0]]
                    c109, s109 = -1.0 / 3.0, math.sqrt(8.0 / 9.0)
                    dirs = [
                        [c109 * b1[i] + s109 * (math.cos(math.radians(k * 120.0)) * e1[i] + math.sin(math.radians(k * 120.0)) * e2[i]) for i in range(3)]
                        for k in range(3)
                    ]
                    order = [0, 1, 2] if (entry.c5_side_cip or "R") == "R" else [0, 2, 1]
                    v_o5, v_c6, v_h5 = dirs[order[0]], dirs[order[1]], dirs[order[2]]
                    pos[c6_idx] = tuple(p5[i] + 1.54 * v_c6[i] for i in range(3))
                    pos[h5_idx] = tuple(p5[i] + 1.09 * v_h5[i] for i in range(3))
                    if (res_id, "C5") in linked_targets:
                        site_attach_points[(res_id, "C5")] = (c5_idx, None, tuple(v_o5))
                    elif "C5" not in acetal_sites:
                        _attach(c5_idx, tuple(v_o5), _sub_smiles_for_name(subs.get("C5", default_oxy_sub), abbr_map), f"{res_id}.O5sub")
                    else:
                        # Wait: acetal will attach O5 at C5; store direction!
                        site_attach_points[(res_id, "C5")] = (c5_idx, None, tuple(v_o5))
                    if (res_id, "C6") in linked_targets:
                        site_attach_points[(res_id, "C6")] = (c6_idx, None, tuple(v_c6))
                    elif "C6" not in acetal_sites:
                        _attach(c6_idx, tuple(v_c6), _sub_smiles_for_name(subs.get("C6", default_oxy_sub), abbr_map), f"{res_id}.C6sub")
                    else:
                        site_attach_points[(res_id, "C6")] = (c6_idx, None, tuple(v_c6))

        extra_motif_meta: Dict[str, Any] = {}
        if pg_raw is not None and str(pg_raw).strip():
            extra_motif_meta["pg"] = str(pg_raw).strip()
        if mp_raw is not None:
            extra_motif_meta["markush_protect"] = mp_raw
        if keep_raw is not None:
            extra_motif_meta["keep_positions"] = sorted(keep_set)

        # Construct cyclic acetals for this residue
        for ac_idx, ac in enumerate(acetals):
            sites = ac["sites"] if isinstance(ac, dict) else ac
            kind = ac.get("kind", "isopropylidene") if isinstance(ac, dict) else "isopropylidene"
            s1, s2 = _norm_pos_key(sites[0]), _norm_pos_key(sites[1])
            c_a, c_b = atom_map_idx[s1], atom_map_idx[s2]
            o_a = rw.AddAtom(Chem.Atom(8))
            o_b = rw.AddAtom(Chem.Atom(8))
            c_k = rw.AddAtom(Chem.Atom(6))
            rw.AddBond(c_a, o_a, Chem.BondType.SINGLE)
            rw.AddBond(c_b, o_b, Chem.BondType.SINGLE)
            rw.AddBond(o_a, c_k, Chem.BondType.SINGLE)
            rw.AddBond(o_b, c_k, Chem.BondType.SINGLE)
            tag_map[o_a] = f"{res_id}.ac{ac_idx}_Oa"
            tag_map[o_b] = f"{res_id}.ac{ac_idx}_Ob"
            tag_map[c_k] = f"{res_id}.ac{ac_idx}_Ck"

            # Position O_a and O_b accurately along the cis substituents!
            for sname, o_idx, c_idx in [(s1, o_a, c_a), (s2, o_b, c_b)]:
                if (res_id, sname) in site_attach_points:
                    _, _, dvec = site_attach_points[(res_id, sname)]
                elif entry.ring_type == "furanose" and sname in ("C2", "C3"):
                    is_u = entry.ring_stereo_up[sname]
                    dx = pos[c_idx][0] - ox
                    dz = pos[c_idx][2]
                    rn = math.hypot(dx, dz) or 1.0
                    dvec = (0.4 * dx / rn, 0.9 if is_u else -0.9, 0.4 * dz / rn)
                else:
                    # pyranose ring carbon
                    k_ring = ring_labels.index(sname)
                    vu_l, vd_l = _tet_dirs_at_ring_vertex(ring_coords, ring_labels, k_ring)
                    if sname == anom_cname:
                        is_u = bool(anomeric_is_up(entry, anomer))
                    else:
                        is_u = entry.ring_stereo_up[sname]
                    dvec = tuple(vu_l if is_u else vd_l)
                pos[o_idx] = (pos[c_idx][0] + 1.43 * dvec[0], pos[c_idx][1] + 1.43 * dvec[1], pos[c_idx][2] + 1.43 * dvec[2])
            pa, pb = pos[o_a], pos[o_b]
            pos[c_k] = ((pa[0] + pb[0]) * 0.5, (pa[1] + pb[1]) * 0.5 - 0.5, (pa[2] + pb[2]) * 0.5)

            if kind == "isopropylidene":
                m1 = rw.AddAtom(Chem.Atom(6))
                m2 = rw.AddAtom(Chem.Atom(6))
                rw.AddBond(c_k, m1, Chem.BondType.SINGLE)
                rw.AddBond(c_k, m2, Chem.BondType.SINGLE)
                pos[m1] = (pos[c_k][0] + 0.9, pos[c_k][1] - 0.9, pos[c_k][2])
                pos[m2] = (pos[c_k][0] - 0.9, pos[c_k][1] - 0.9, pos[c_k][2])
                tag_map[m1] = f"{res_id}.ac{ac_idx}_Me1"
                tag_map[m2] = f"{res_id}.ac{ac_idx}_Me2"
            elif kind == "benzylidene":
                # Place equatorial phenyl outward from ring and axial H on opposite side for deterministic CIP stereo
                ph_dir = (-0.95, 0.25, -0.25)
                _attach_smiles_branch_3d(rw, pos, c_k, ph_dir, "[*]c1ccccc1", tag_map, f"{res_id}.ac{ac_idx}_Ph")
                hk = rw.AddAtom(Chem.Atom(1))
                rw.AddBond(c_k, hk, Chem.BondType.SINGLE)
                pos[hk] = (pos[c_k][0], pos[c_k][1] + 1.09, pos[c_k][2])
                tag_map[hk] = f"{res_id}.ac{ac_idx}_Hk"
            else:
                raise ValueError(f"Unsupported acetal kind: {kind!r}")

        motif_specs.append((res_id, entry, conformer, atom_map_idx, subs, acetals, anomer, extra_motif_meta))

    # Connect inter-residue linkages
    for idx, lk in enumerate(linkages):
        d_res, d_pos = lk["from"].split(".")
        a_res, a_pos = lk["to"].split(".")
        bridge_sym = lk.get("atom", "O")
        c_don, _, d_dir = site_attach_points[(d_res, d_pos)]
        c_acc, _, _ = site_attach_points[(a_res, a_pos)]
        if bridge_sym == "direct":
            rw.AddBond(c_don, c_acc, Chem.BondType.SINGLE)
        else:
            z_br = {"O": 8, "S": 16, "N": 7, "C": 6}.get(bridge_sym)
            if z_br is None:
                raise ValueError(f"Unsupported linkage atom: {bridge_sym!r}")
            br_idx = rw.AddAtom(Chem.Atom(z_br))
            rw.AddBond(c_don, br_idx, Chem.BondType.SINGLE)
            rw.AddBond(br_idx, c_acc, Chem.BondType.SINGLE)
            pdon = pos[c_don]
            pos[br_idx] = (pdon[0] + 1.43 * d_dir[0], pdon[1] + 1.43 * d_dir[1], pdon[2] + 1.43 * d_dir[2])
            tag_map[br_idx] = f"link_{idx + 1}_{bridge_sym}"

    mol = rw.GetMol()
    conf = Chem.Conformer(mol.GetNumAtoms())
    for idx, p in pos.items():
        conf.SetAtomPosition(idx, Point3D(*p))
    mol.AddConformer(conf, assignId=True)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)

    # Verify and enforce all recorded substituent tetrahedral & double-bond stereocenters
    if recorded_stereo["tetrahedral"] or recorded_stereo["double_bonds"]:
        for ridx, mapped_nbrs, orig_tag, _ in recorded_stereo["tetrahedral"]:
            atom = mol.GetAtomWithIdx(ridx)
            actual_nbrs = [b.GetOtherAtom(atom).GetIdx() for b in atom.GetBonds()]
            if set(mapped_nbrs) == set(actual_nbrs) and len(mapped_nbrs) == len(actual_nbrs):
                parity = _perm_parity(mapped_nbrs, actual_nbrs) % 2
                want_tag = (
                    orig_tag
                    if parity == 0
                    else (
                        Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                        if orig_tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW
                        else Chem.ChiralType.CHI_TETRAHEDRAL_CW
                    )
                )
                if atom.GetChiralTag() != want_tag:
                    atom.SetChiralTag(want_tag)
        for d1_rw, d2_rw, sa0_rw, sa1_rw, bs in recorded_stereo["double_bonds"]:
            db = mol.GetBondBetweenAtoms(d1_rw, d2_rw)
            if db is None:
                continue
            db.SetStereoAtoms(sa0_rw, sa1_rw)
            b1 = mol.GetBondBetweenAtoms(sa0_rw, d1_rw)
            b2 = mol.GetBondBetweenAtoms(d2_rw, sa1_rw)
            if b1 is not None and b2 is not None:
                b1.SetBondDir(
                    Chem.BondDir.ENDUPRIGHT if b1.GetBeginAtomIdx() == sa0_rw else Chem.BondDir.ENDDOWNRIGHT
                )
                want_trans = bs == Chem.BondStereo.STEREOE
                b2.SetBondDir(
                    (Chem.BondDir.ENDUPRIGHT if b2.GetBeginAtomIdx() == d2_rw else Chem.BondDir.ENDDOWNRIGHT)
                    if want_trans
                    else (Chem.BondDir.ENDDOWNRIGHT if b2.GetBeginAtomIdx() == d2_rw else Chem.BondDir.ENDUPRIGHT)
                )
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        for d1_rw, d2_rw, _, sa1_rw, bs in recorded_stereo["double_bonds"]:
            db = mol.GetBondBetweenAtoms(d1_rw, d2_rw)
            if (
                db is not None
                and db.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)
                and db.GetStereo() != bs
            ):
                b2 = mol.GetBondBetweenAtoms(d2_rw, sa1_rw)
                if b2 is not None:
                    b2.SetBondDir(
                        Chem.BondDir.ENDDOWNRIGHT
                        if b2.GetBondDir() == Chem.BondDir.ENDUPRIGHT
                        else Chem.BondDir.ENDUPRIGHT
                    )
                    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    # Clear any spurious E/Z double-bond stereo inferred from arbitrary 3D placement of unspecified substituent double bonds
    for u_rw, v_rw in recorded_stereo.get("unspec_double_bonds", []):
        db = mol.GetBondBetweenAtoms(u_rw, v_rw)
        if db is not None and db.GetBondType() == Chem.BondType.DOUBLE:
            db.SetStereo(Chem.BondStereo.STEREONONE)
            for end_idx in (u_rw, v_rw):
                for adj_b in mol.GetAtomWithIdx(end_idx).GetBonds():
                    if adj_b.GetIdx() != db.GetIdx() and adj_b.GetBondDir() != Chem.BondDir.NONE:
                        adj_b.SetBondDir(Chem.BondDir.NONE)

    # Fix Neu5Ac C7/C8 CIP to exact (R, R) if needed
    # (3D glycerol coords above give C7=R, C8=R — verify and enforce)
    mol_no_h = Chem.RemoveHs(mol)

    # Preserve our semantic IDs if unique
    ir = ir_from_rdkit(mol_no_h, prefix="s")
    # Also map idx -> ir.atoms[idx].id from mol_no_h
    rw_idx_to_ir_id: Dict[int, str] = {}
    for ir_idx, atom in enumerate(mol_no_h.GetAtoms()):
        rw_idx_to_ir_id[ir_idx] = ir.atoms[ir_idx].id

    # Because RemoveHs renumbers indices, recover atom_map via _ir_tag property!
    for atom in mol.GetAtoms():
        if atom.GetIdx() in tag_map:
            atom.SetProp("_sugar_tag", tag_map[atom.GetIdx()])
    mol_clean = Chem.RemoveHs(mol)
    tag_to_ir_id: Dict[str, str] = {}
    for idx, atom in enumerate(mol_clean.GetAtoms()):
        if atom.HasProp("_sugar_tag"):
            tag_to_ir_id[atom.GetProp("_sugar_tag")] = ir.atoms[idx].id

    motifs: List[MotifTagIR] = []
    for res_id, entry, conformer, amap_rw, subs, acetals, anomer, extra_motif_meta in motif_specs:
        ir_map: Dict[str, str] = {}
        for role, rw_idx in amap_rw.items():
            t = tag_map.get(rw_idx)
            if t and t in tag_to_ir_id:
                ir_map[role] = tag_to_ir_id[t]
        plugin = "furanose" if entry.ring_type == "furanose" else "pyranose"
        motifs.append(
            MotifTagIR(
                plugin=plugin,
                atom_map=ir_map,
                params={
                    "residue_id": res_id,
                    "sugar": entry.canonical_name,
                    "series": entry.series,
                    "conformer": conformer,
                    "anomer": anomer,
                    "c2_group": entry.c2_group,
                    "c6_kind": entry.c6_kind,
                    "acetals": acetals,
                    "subs": subs,
                    **extra_motif_meta,
                },
            )
        )
    ir.motifs = motifs
    ir.provenance = {"source": "sugar_spec", "spec": spec}
    verify_ir(ir)
    return ir
