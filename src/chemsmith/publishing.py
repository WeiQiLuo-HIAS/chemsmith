"""ChemSmith v0.9.0 Core 4: Deterministic Analytical Chemistry & Publication-Grade Export (TIFF / Vector PDF / Vector EPS).

Pure offline engine (zero external binaries required):
1. `compute_elemental_analysis`: Exact IUPAC theoretical elemental analysis percentages (C, H, N, O, ...)
   + Supporting Information ready string (`Anal. Calcd for C...`) + MW + 4-decimal HRMS adducts.
2. `generate_reaction_stoich_table`: Reads molecules and condition labels directly from a live Canvas
   reaction scheme to produce a ready-to-paste experimental stoichiometry table (equiv, mmol, mg, theoretical
   yield, Markdown + Excel/Word TSV).
3. `export_publication_formats`:
   - 600 dpi LZW-compressed lossless TIFF at exact journal physical column width (e.g. ACS 85 mm / 175 mm).
   - Pure native Vector PDF 1.4 directly from `VectorDoc` paths & Type1 fonts (infinitely scalable).
   - Pure native Vector EPS 3.0 (`%!PS-Adobe-3.0 EPSF-3.0`) directly from `VectorDoc` paths & fonts.
"""

from __future__ import annotations

import math
import re
import tempfile
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from PIL import Image
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from .canvas.vector_doc import (
    VArc,
    VArrow,
    VBracket,
    VDot,
    VLine,
    VOrbital,
    VOval,
    VPolygon,
    VRect,
    VText,
    VWavy,
    VectorDoc,
    cdxml_text_to_vector_doc,
)
from .render.png_renderer import render_png
from .surgical import (
    _build_expanded_rdkit_from_mol,
    _build_expanded_rdkit_with_audit,
    _build_rdkit_from_mol,
    _get_mol_item,
)
from .workbench.canvas import Canvas

__all__ = [
    "UnresolvedAbbreviationError",
    "compute_elemental_analysis",
    "set_mol_stoich",
    "generate_reaction_stoich_table",
    "render_vector_doc_to_pdf",
    "render_vector_docs_to_pdf",
    "render_vector_doc_to_eps",
    "render_vector_doc_to_tiff600",
    "export_publication_formats",
]


class UnresolvedAbbreviationError(ValueError):
    """Raised when a molecule contains unresolved abbreviation/placeholder labels that prevent exact MW calculation."""

    def __init__(self, unresolved_labels: Sequence[str], target: str = "") -> None:
        self.unresolved_labels: List[str] = [str(x) for x in unresolved_labels if str(x).strip()] or ["*"]
        self.target: str = str(target or "")
        lbls = ", ".join(self.unresolved_labels)
        who = f" '{self.target}'" if self.target else ""
        super().__init__(
            f"Molecule{who} contains unresolved label(s) [{lbls}]; cannot compute exact formula or molecular weight."
        )

# IUPAC standard atomic weights for elemental analysis
_ATOMIC_WEIGHTS: Dict[str, float] = {
    "H": 1.008, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999,
    "F": 18.9984, "Na": 22.9898, "Mg": 24.305, "Al": 26.9815, "Si": 28.085,
    "P": 30.9738, "S": 32.06, "Cl": 35.45, "K": 39.0983, "Ca": 40.078,
    "Ti": 47.867, "Fe": 55.845, "Co": 58.933, "Ni": 58.693, "Cu": 63.546,
    "Zn": 65.38, "Se": 78.971, "Br": 79.904, "Pd": 106.42, "Ag": 107.868,
    "Sn": 118.71, "I": 126.904, "Ir": 192.217, "Pt": 195.084, "Au": 196.967,
    "Li": 6.94, "Cs": 132.905, "Ru": 101.07, "Rh": 102.906, "W": 183.84,
}


def _mol_from_input(target: Union[str, Chem.Mol], wb: Optional[Canvas] = None) -> Chem.Mol:
    if isinstance(target, Chem.Mol):
        if any(a.GetAtomicNum() <= 0 or a.GetSymbol() == "*" for a in target.GetAtoms()):
            raise UnresolvedAbbreviationError(["*"])
        return target
    s = str(target or "").strip()
    if wb is not None:
        found_live = False
        live_mol = None
        try:
            _, live_mol = _get_mol_item(wb, s)
            found_live = True
        except Exception:
            found_live = False
        if found_live and live_mol is not None:
            rmol, unresolved = _build_expanded_rdkit_with_audit(live_mol)
            if unresolved:
                raise UnresolvedAbbreviationError(unresolved, target=s)
            if rmol is not None:
                return rmol
            raise ValueError(f"Could not construct valid chemical graph for canvas molecule '{s}'.")
    rmol = Chem.MolFromSmiles(s)
    if rmol is None:
        raise ValueError(f"Could not parse molecule '{s}' for chemical analysis.")
    if any(a.GetAtomicNum() <= 0 or a.GetSymbol() == "*" for a in rmol.GetAtoms()):
        raise UnresolvedAbbreviationError(["*"], target=s)
    return rmol


def compute_elemental_analysis(
    target: Union[str, Chem.Mol],
    *,
    wb: Optional[Canvas] = None,
) -> Dict[str, Any]:
    """Compute exact formula, MW, 4-decimal HRMS adducts, and SI-ready theoretical elemental analysis (%)."""
    rmol = _mol_from_input(target, wb=wb)
    if any(atom.GetAtomicNum() <= 0 or atom.GetSymbol() == "*" for atom in rmol.GetAtoms()):
        raise UnresolvedAbbreviationError(["*"], target=str(target) if isinstance(target, str) else "")
    mol_h = Chem.AddHs(rmol)
    counts: Counter = Counter()
    for atom in mol_h.GetAtoms():
        sym = atom.GetSymbol()
        if atom.GetAtomicNum() <= 0 or sym == "*":
            raise UnresolvedAbbreviationError(["*"], target=str(target) if isinstance(target, str) else "")
        counts[sym] += 1

    pt = Chem.GetPeriodicTable()
    total_w = 0.0
    elem_mass: Dict[str, float] = {}
    for sym, cnt in counts.items():
        aw = _ATOMIC_WEIGHTS.get(sym)
        if aw is None:
            try:
                aw = float(pt.GetAtomicWeight(sym))
            except Exception:
                aw = 0.0
        m_val = aw * cnt
        elem_mass[sym] = m_val
        total_w += m_val

    if total_w <= 0.0:
        raise ValueError("Molecule has zero computable atomic mass.")

    # Hill order for formula & elemental analysis string (C, H, then alphabetical)
    ordered_syms = []
    if "C" in counts:
        ordered_syms.append("C")
        if "H" in counts:
            ordered_syms.append("H")
    for sym in sorted(counts.keys()):
        if sym not in ordered_syms:
            ordered_syms.append(sym)

    formula = "".join(f"{s}{counts[s] if counts[s] > 1 else ''}" for s in ordered_syms)
    pcts = {s: round(elem_mass[s] / total_w * 100.0, 2) for s in ordered_syms}
    ea_parts = ", ".join(f"{s}, {pcts[s]:.2f}" for s in ordered_syms)
    si_line = f"Anal. Calcd for {formula}: {ea_parts}."

    exact_mass = float(rdMolDescriptors.CalcExactMolWt(rmol))
    mw = float(Descriptors.MolWt(rmol))
    hrms = {
        "[M+H]+": round(exact_mass + 1.007276, 4),
        "[M+Na]+": round(exact_mass + 22.989218, 4),
        "[M+NH4]+": round(exact_mass + 18.033823, 4),
        "[M-H]-": round(exact_mass - 1.007276, 4),
    }

    return {
        "ok": True,
        "formula": formula,
        "molecular_weight": round(mw, 2),
        "exact_mass": round(exact_mass, 4),
        "hrms": hrms,
        "percentages": pcts,
        "si_text": si_line,
    }


# ---------------------------------------------------------------------------
# Enhanced Canvas Reaction Stoichiometry & Reagent Calculator (Surpassing ChemDraw)
# - Auto-expands ALL folded abbreviations (built-in + personal custom nicknames)
# - Parses reaction arrow conditions: equiv, mol%, molarity (0.1 M solvent volume),
#   reagent purity (e.g. 60% NaH), liquid density (uL/mL), & stock molarity (2.5 M n-BuLi)
# - Formula parser + offline reagent/solvent library + custom nicknames + Agent handoff
# ---------------------------------------------------------------------------

_EQUIV_RE = re.compile(r"([0-9]+(?:\.[0-9]+)?)\s*(?:eq(?:uiv)?\.?|当量)", re.IGNORECASE)
_MOLPCT_RE = re.compile(r"([0-9]+(?:\.[0-9]+)?)\s*mol\s*%", re.IGNORECASE)
_MOLARITY_RE = re.compile(r"([0-9]+(?:\.[0-9]+)?)\s*(?:M\b|mol\s*/\s*L)", re.IGNORECASE)
_PURITY_RE = re.compile(r"([0-9]+(?:\.[0-9]+)?)\s*%(?!\s*mol)", re.IGNORECASE)
_TEMP_OR_TIME_RE = re.compile(
    r"^(?:-?\d+(?:\.\d+)?\s*(?:°?C|K|h|hr|hrs|min|d|days|s|rpm|W|nm|bar|atm|psi)|r\.?t\.?|reflux|heat|Δ|hν|dark|N2|Ar|air|microwave|MW)$",
    re.IGNORECASE,
)

# Curated offline lab reagent / catalyst / base / acid / solvent table:
# key (lower) -> (canonical_name, formula, mw, density_g_ml, default_molarity_M, default_purity, default_role)
_REAGENT_CATALOG: Dict[str, Tuple[str, str, float, Optional[float], Optional[float], float, str]] = {
    # Catalysts & Metals
    "pd(pph3)4": ("Pd(PPh3)4", "C72H60P4Pd", 1155.56, None, None, 1.0, "Catalyst"),
    "pd(oac)2": ("Pd(OAc)2", "C4H6O4Pd", 224.51, None, None, 1.0, "Catalyst"),
    "pd2(dba)3": ("Pd2(dba)3", "C51H42O3Pd2", 915.72, None, None, 1.0, "Catalyst"),
    "pd(dppf)cl2": ("Pd(dppf)Cl2", "C34H28Cl2FeP2Pd", 731.70, None, None, 1.0, "Catalyst"),
    "pdcl2(pph3)2": ("PdCl2(PPh3)2", "C36H30Cl2P2Pd", 701.90, None, None, 1.0, "Catalyst"),
    "pd(pph3)2cl2": ("PdCl2(PPh3)2", "C36H30Cl2P2Pd", 701.90, None, None, 1.0, "Catalyst"),
    "cui": ("CuI", "CuI", 190.45, None, None, 1.0, "Catalyst"),
    "cu(otf)2": ("Cu(OTf)2", "C2CuF6O6S2", 361.68, None, None, 1.0, "Catalyst"),
    "agotf": ("AgOTf", "CAgF3O3S", 256.94, None, None, 1.0, "Promoter"),
    "nicl2": ("NiCl2", "Cl2Ni", 129.60, None, None, 1.0, "Catalyst"),
    "nicl2(dme)": ("NiCl2(dme)", "C4H10Cl2NiO2", 219.72, None, None, 1.0, "Catalyst"),
    "fecl3": ("FeCl3", "Cl3Fe", 162.20, None, None, 1.0, "Catalyst"),
    "aucl(pph3)": ("PPh3AuCl", "C18H15AuClP", 494.71, None, None, 1.0, "Catalyst"),
    "pph3aucl": ("PPh3AuCl", "C18H15AuClP", 494.71, None, None, 1.0, "Catalyst"),
    "pph3auotf": ("PPh3AuOTf", "C19H15AuF3O3PS", 608.32, None, None, 1.0, "Catalyst"),
    # Ligands
    "pph3": ("PPh3", "C18H15P", 262.29, None, None, 1.0, "Ligand"),
    "xphos": ("XPhos", "C33H49P", 476.72, None, None, 1.0, "Ligand"),
    "sphos": ("SPhos", "C26H35O2P", 410.53, None, None, 1.0, "Ligand"),
    "ruphos": ("RuPhos", "C30H43O2P", 466.64, None, None, 1.0, "Ligand"),
    "brettphos": ("BrettPhos", "C35H53O2P", 536.77, None, None, 1.0, "Ligand"),
    "binap": ("BINAP", "C44H32P2", 622.67, None, None, 1.0, "Ligand"),
    "xantphos": ("Xantphos", "C39H32OP2", 578.62, None, None, 1.0, "Ligand"),
    "dppf": ("dppf", "C34H28FeP2", 554.38, None, None, 1.0, "Ligand"),
    "bpy": ("2,2'-bpy", "C10H8N2", 156.18, None, None, 1.0, "Ligand"),
    "dtbbpy": ("dtbbpy", "C18H24N2", 268.40, None, None, 1.0, "Ligand"),
    # Bases & Inorganic Salts
    "k2co3": ("K2CO3", "CK2O3", 138.21, None, None, 1.0, "Base"),
    "cs2co3": ("Cs2CO3", "CCs2O3", 325.82, None, None, 1.0, "Base"),
    "na2co3": ("Na2CO3", "CNa2O3", 105.99, None, None, 1.0, "Base"),
    "nahco3": ("NaHCO3", "CHNaO3", 84.01, None, None, 1.0, "Base"),
    "k3po4": ("K3PO4", "K3O4P", 212.27, None, None, 1.0, "Base"),
    "kotbu": ("KOtBu", "C4H9KO", 112.21, None, None, 1.0, "Base"),
    "naotbu": ("NaOtBu", "C4H9NaO", 96.10, None, None, 1.0, "Base"),
    "koh": ("KOH", "HKO", 56.11, None, None, 1.0, "Base"),
    "naoh": ("NaOH", "HNaO", 40.00, None, None, 1.0, "Base"),
    "lioh": ("LiOH", "HLiO", 23.95, None, None, 1.0, "Base"),
    "nah": ("NaH", "HNa", 24.00, None, None, 0.60, "Base (60% disp.)"),
    "et3n": ("Et3N", "C6H15N", 101.19, 0.726, None, 1.0, "Base"),
    "tea": ("Et3N", "C6H15N", 101.19, 0.726, None, 1.0, "Base"),
    "dipea": ("DIPEA", "C8H19N", 129.25, 0.742, None, 1.0, "Base"),
    "hunig": ("DIPEA", "C8H19N", 129.25, 0.742, None, 1.0, "Base"),
    "dbu": ("DBU", "C9H16N2", 152.24, 1.018, None, 1.0, "Base"),
    "pyridine": ("Pyridine", "C5H5N", 79.10, 0.982, None, 1.0, "Base"),
    "py": ("Pyridine", "C5H5N", 79.10, 0.982, None, 1.0, "Base"),
    "dmap": ("DMAP", "C7H10N2", 122.17, None, None, 1.0, "Catalyst / Base"),
    "2,6-lutidine": ("2,6-Lutidine", "C7H9N", 107.15, 0.923, None, 1.0, "Base"),
    "lutidine": ("2,6-Lutidine", "C7H9N", 107.15, 0.923, None, 1.0, "Base"),
    "dtbmp": ("DTBMP", "C14H23N", 205.34, None, None, 1.0, "Base"),
    "ttbp": ("TTBP", "C16H28N2", 248.41, None, None, 1.0, "Base"),
    "imidazole": ("Imidazole", "C3H4N2", 68.08, None, None, 1.0, "Base"),
    "n-buli": ("n-BuLi", "C4H9Li", 64.06, None, 2.5, 1.0, "Base (stock)"),
    "buli": ("n-BuLi", "C4H9Li", 64.06, None, 2.5, 1.0, "Base (stock)"),
    "lihmids": ("LiHMDS", "C6H18LiNSi2", 167.33, None, 1.0, 1.0, "Base (stock)"),
    "lihmds": ("LiHMDS", "C6H18LiNSi2", 167.33, None, 1.0, 1.0, "Base (stock)"),
    "nahmds": ("NaHMDS", "C6H18NNaSi2", 183.38, None, 1.0, 1.0, "Base (stock)"),
    "khmds": ("KHMDS", "C6H18KNSi2", 199.48, None, 1.0, 1.0, "Base (stock)"),
    "lda": ("LDA", "C6H14LiN", 107.12, None, 2.0, 1.0, "Base (stock)"),
    # Acids, Promoters, Coupling & Oxidants/Reductants
    "tmsotf": ("TMSOTf", "C4H9F3O3SSi", 222.26, 1.228, None, 1.0, "Lewis Acid"),
    "tfoh": ("TfOH", "CHF3O3S", 150.08, 1.696, None, 1.0, "Acid"),
    "bf3·oet2": ("BF3·OEt2", "C4H10BF3O", 141.93, 1.150, None, 1.0, "Lewis Acid"),
    "bf3.oet2": ("BF3·OEt2", "C4H10BF3O", 141.93, 1.150, None, 1.0, "Lewis Acid"),
    "bf3-oet2": ("BF3·OEt2", "C4H10BF3O", 141.93, 1.150, None, 1.0, "Lewis Acid"),
    "tfa": ("TFA", "C2HF3O2", 114.02, 1.489, None, 1.0, "Acid"),
    "acoh": ("AcOH", "C2H4O2", 60.05, 1.049, None, 1.0, "Acid"),
    "ptsa": ("p-TsOH·H2O", "C7H10O4S", 190.22, None, None, 1.0, "Acid"),
    "tsoh": ("p-TsOH·H2O", "C7H10O4S", 190.22, None, None, 1.0, "Acid"),
    "nis": ("NIS", "C4H4INO2", 224.98, None, None, 1.0, "Promoter / Halogenator"),
    "nbs": ("NBS", "C4H4BrNO2", 177.98, None, None, 1.0, "Halogenator"),
    "ncs": ("NCS", "C4H4ClNO2", 133.53, None, None, 1.0, "Halogenator"),
    "mcpba": ("mCPBA", "C7H5ClO3", 172.57, None, None, 0.77, "Oxidant (77%)"),
    "dmp": ("Dess-Martin periodinane", "C13H13IO8", 424.14, None, None, 1.0, "Oxidant"),
    "ibx": ("IBX", "C7H5IO4", 280.02, None, None, 1.0, "Oxidant"),
    "nabh4": ("NaBH4", "BH4Na", 37.83, None, None, 1.0, "Reductant"),
    "lialh4": ("LiAlH4", "AlH4Li", 37.95, None, None, 1.0, "Reductant"),
    "lah": ("LiAlH4", "AlH4Li", 37.95, None, None, 1.0, "Reductant"),
    "dibal-h": ("DIBAL-H", "C8H19Al", 142.22, None, 1.0, 1.0, "Reductant (stock)"),
    "hatu": ("HATU", "C10H15F6N6OP", 380.23, None, None, 1.0, "Coupling Reagent"),
    "hbtu": ("HBTU", "C11H16F6N5OP", 379.24, None, None, 1.0, "Coupling Reagent"),
    "edci": ("EDCI·HCl", "C8H18ClN3", 191.70, None, None, 1.0, "Coupling Reagent"),
    "edc": ("EDCI·HCl", "C8H18ClN3", 191.70, None, None, 1.0, "Coupling Reagent"),
    "hobt": ("HOBt", "C6H5N3O", 135.12, None, None, 1.0, "Additive"),
    "dcc": ("DCC", "C13H22N2", 206.33, None, None, 1.0, "Coupling Reagent"),
    "tbaf": ("TBAF", "C16H36FN", 261.46, None, 1.0, 1.0, "Desilylating (1 M)"),
    "tbscl": ("TBSCl", "C6H15ClSi", 150.72, None, None, 1.0, "Reagent"),
    "tmscl": ("TMSCl", "C3H9ClSi", 108.64, 0.856, None, 1.0, "Reagent"),
    "ac2o": ("Ac2O", "C4H6O3", 102.09, 1.082, None, 1.0, "Reagent"),
    "boc2o": ("Boc2O", "C10H18O5", 218.25, 0.950, None, 1.0, "Reagent"),
    "bnbr": ("BnBr", "C7H7Br", 171.03, 1.438, None, 1.0, "Reagent"),
    "mei": ("MeI", "CH3I", 141.94, 2.280, None, 1.0, "Reagent"),
    "tscl": ("TsCl", "C7H7ClO2S", 190.65, None, None, 1.0, "Reagent"),
    "mscl": ("MsCl", "CH3ClO2S", 114.55, 1.480, None, 1.0, "Reagent"),
    "tf2o": ("Tf2O", "C2F6O5S2", 282.14, 1.677, None, 1.0, "Reagent"),
    "b2pin2": ("B2pin2", "C12H24B2O4", 253.94, None, None, 1.0, "Reagent"),
    # Common Solvents
    "thf": ("THF", "C4H8O", 72.11, 0.889, None, 1.0, "Solvent"),
    "dcm": ("DCM", "CH2Cl2", 84.93, 1.326, None, 1.0, "Solvent"),
    "ch2cl2": ("DCM", "CH2Cl2", 84.93, 1.326, None, 1.0, "Solvent"),
    "dce": ("DCE", "C2H4Cl2", 98.96, 1.253, None, 1.0, "Solvent"),
    "dmf": ("DMF", "C3H7NO", 73.09, 0.944, None, 1.0, "Solvent"),
    "dmac": ("DMAc", "C4H9NO", 87.12, 0.937, None, 1.0, "Solvent"),
    "dmso": ("DMSO", "C2H6OS", 78.13, 1.100, None, 1.0, "Solvent"),
    "mecn": ("MeCN", "C2H3N", 41.05, 0.786, None, 1.0, "Solvent"),
    "ch3cn": ("MeCN", "C2H3N", 41.05, 0.786, None, 1.0, "Solvent"),
    "toluene": ("Toluene", "C7H8", 92.14, 0.867, None, 1.0, "Solvent"),
    "phme": ("Toluene", "C7H8", 92.14, 0.867, None, 1.0, "Solvent"),
    "dioxane": ("1,4-Dioxane", "C4H8O2", 88.11, 1.033, None, 1.0, "Solvent"),
    "1,4-dioxane": ("1,4-Dioxane", "C4H8O2", 88.11, 1.033, None, 1.0, "Solvent"),
    "meoh": ("MeOH", "CH4O", 32.04, 0.792, None, 1.0, "Solvent"),
    "etoh": ("EtOH", "C2H6O", 46.07, 0.789, None, 1.0, "Solvent"),
    "etoac": ("EtOAc", "C4H8O2", 88.11, 0.902, None, 1.0, "Solvent"),
    "ea": ("EtOAc", "C4H8O2", 88.11, 0.902, None, 1.0, "Solvent"),
    "et2o": ("Et2O", "C4H10O", 74.12, 0.713, None, 1.0, "Solvent"),
    "chcl3": ("CHCl3", "CHCl3", 119.38, 1.489, None, 1.0, "Solvent"),
    "h2o": ("H2O", "H2O", 18.02, 1.000, None, 1.0, "Solvent"),
    "water": ("H2O", "H2O", 18.02, 1.000, None, 1.0, "Solvent"),
    "dme": ("DME", "C4H10O2", 90.12, 0.867, None, 1.0, "Solvent"),
    "nmp": ("NMP", "C5H9NO", 99.13, 1.028, None, 1.0, "Solvent"),
    "hfip": ("HFIP", "C3H2F6O", 168.04, 1.596, None, 1.0, "Solvent"),
    "tfe": ("TFE", "C2H3F3O", 100.04, 1.383, None, 1.0, "Solvent"),
}

# Common organic group formula expansions for our offline chemical formula MW parser
_FORMULA_GROUP_EXPANSIONS: Tuple[Tuple[str, str], ...] = (
    ("PPh3", "(C18H15P)"),
    ("OAc", "(C2H3O2)"),
    ("OTf", "(CF3O3S)"),
    ("OTs", "(C7H7O3S)"),
    ("OMs", "(CH3O3S)"),
    ("OEt2", "(C4H10O)"),
    ("OEt", "(C2H5O)"),
    ("OMe", "(CH3O)"),
    ("OtBu", "(C4H9O)"),
    ("tBu", "(C4H9)"),
    ("iPr", "(C3H7)"),
    ("nBu", "(C4H9)"),
    ("Ph", "(C6H5)"),
    ("Bn", "(C7H7)"),
    ("Cy", "(C6H11)"),
    ("Me", "(CH3)"),
    ("Et", "(C2H5)"),
    ("Pr", "(C3H7)"),
    ("Bu", "(C4H9)"),
    ("Ac", "(C2H3O)"),
    ("Tf", "(CF3O2S)"),
    ("Ts", "(C7H7O2S)"),
    ("Ms", "(CH3O2S)"),
    ("acac", "(C5H7O2)"),
    ("cod", "(C8H12)"),
    ("dba", "(C17H14O)"),
    ("dme", "(C4H10O2)"),
)

_FORMULA_TOKEN_RE = re.compile(r"([A-Z][a-z]?|\(|\)|\[|\]|\d+)")


def _parse_chemical_formula_mw(expr: str) -> Optional[Tuple[str, float]]:
    """Parse a chemical formula (supporting parentheses, dots/hydrates, and OAc/OTf/PPh3 groups) -> (formula, MW)."""
    s = str(expr or "").strip()
    if not s or len(s) > 48:
        return None
    # Split hydrate / adduct dots like `K3PO4·3H2O` or `BF3.OEt2`
    parts = [p.strip() for p in re.split(r"[·•.]", s) if p.strip()]
    if not parts:
        return None
    pt = Chem.GetPeriodicTable()
    total_counts: Counter = Counter()

    for part in parts:
        mult = 1
        m_lead = re.match(r"^(\d+)(.+)$", part)
        if m_lead:
            mult = int(m_lead.group(1))
            part = m_lead.group(2).strip()
        # Expand well-known organic abbreviations inside formulas
        expanded = part
        for grp, rep in _FORMULA_GROUP_EXPANSIONS:
            if grp in expanded:
                expanded = expanded.replace(grp, rep)
        tokens = _FORMULA_TOKEN_RE.findall(expanded)
        if "".join(tokens) != expanded:
            return None
        stack: List[Counter] = [Counter()]
        i = 0
        while i < len(tokens):
            tk = tokens[i]
            if tk in ("(", "["):
                stack.append(Counter())
                i += 1
            elif tk in (")", "]"):
                if len(stack) <= 1:
                    return None
                grp_cnt = stack.pop()
                n = 1
                if i + 1 < len(tokens) and tokens[i + 1].isdigit():
                    n = int(tokens[i + 1])
                    i += 1
                for el, c in grp_cnt.items():
                    stack[-1][el] += c * n
                i += 1
            elif tk.isdigit():
                return None
            else:
                # Validate real chemical element
                try:
                    z = pt.GetAtomicNumber(tk)
                except Exception:
                    return None
                if z <= 0:
                    return None
                n = 1
                if i + 1 < len(tokens) and tokens[i + 1].isdigit():
                    n = int(tokens[i + 1])
                    i += 1
                stack[-1][tk] += n
                i += 1
        if len(stack) != 1:
            return None
        for el, c in stack[0].items():
            total_counts[el] += c * mult

    if not total_counts:
        return None
    mw = 0.0
    for el, cnt in total_counts.items():
        aw = _ATOMIC_WEIGHTS.get(el)
        if aw is None:
            try:
                aw = float(pt.GetAtomicWeight(el))
            except Exception:
                return None
        mw += aw * cnt
    if mw <= 0.0:
        return None

    ordered = []
    if "C" in total_counts:
        ordered.append("C")
        if "H" in total_counts:
            ordered.append("H")
    for el in sorted(total_counts.keys()):
        if el not in ordered:
            ordered.append(el)
    hill = "".join(f"{el}{total_counts[el] if total_counts[el] > 1 else ''}" for el in ordered)
    return hill, round(mw, 2)


def _resolve_reagent_spec(
    raw_name: str,
) -> Dict[str, Any]:
    """Resolve a reagent/solvent/catalyst string to MW, formula, density, stock molarity, and purity."""
    clean = str(raw_name or "").strip()
    # Strip trailing parenthetical loading notes like "(5 mol%)", "(2.0 eq)", "(0.1 M)", "(60%)"
    core = re.sub(r"\([^)]*(?:eq|equiv|mol\s*%|M\b|mol/L|%|当量)[^)]*\)", "", clean, flags=re.IGNORECASE).strip()
    core = _MOLPCT_RE.sub("", core)
    core = _EQUIV_RE.sub("", core)
    core = _MOLARITY_RE.sub("", core)
    core = _PURITY_RE.sub("", core)
    core = core.strip(" ,;:/·•()[]")
    if not core:
        core = clean

    key = core.lower().replace(" ", "")
    # 1. Curated reagent / solvent / catalyst table
    if key in _REAGENT_CATALOG:
        cname, form, mw, dens, mol_m, pur, role = _REAGENT_CATALOG[key]
        return {
            "resolved": True,
            "source": "reagent_catalog",
            "name": cname,
            "formula": form,
            "mw": mw,
            "density": dens,
            "stock_molarity": mol_m,
            "purity": pur,
            "default_role": role,
        }

    # 2. Personal / lab custom nickname registry (~/.chemsmith/custom_nicknames.json)
    try:
        from .chem_polish import lookup_custom_nickname

        hit = lookup_custom_nickname(core)
        if hit is not None and hit[1]:
            cname, star_smi = hit
            # Strip [*] dummy to compute exact neutral fragment/reagent MW
            rm = Chem.MolFromSmiles(star_smi)
            if rm is not None:
                rw = Chem.RWMol(rm)
                for idx in reversed([a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0]):
                    rw.RemoveAtom(idx)
                pm = rw.GetMol()
                Chem.SanitizeMol(pm)
                ea = compute_elemental_analysis(pm)
                return {
                    "resolved": True,
                    "source": "custom_nickname",
                    "name": cname,
                    "formula": ea["formula"],
                    "mw": ea["molecular_weight"],
                    "density": None,
                    "stock_molarity": None,
                    "purity": 1.0,
                    "default_role": "Custom Reagent",
                }
    except Exception:
        pass

    # 3. Direct offline chemical formula parser (e.g., Cs2CO3, Cu(OTf)2, K3PO4·3H2O, AgBF4)
    form_hit = _parse_chemical_formula_mw(core)
    if form_hit is not None:
        return {
            "resolved": True,
            "source": "formula_parser",
            "name": core,
            "formula": form_hit[0],
            "mw": form_hit[1],
            "density": None,
            "stock_molarity": None,
            "purity": 1.0,
            "default_role": "Reagent",
        }

    # 4. Offline chemical name -> SMILES engine (260+ universal drugs/reagents/ligands + IUPAC)
    try:
        from .chem_name import name_to_structure

        nres = name_to_structure(core, allow_online=False)
        if nres.get("ok") and nres.get("smiles"):
            ea = compute_elemental_analysis(nres["smiles"])
            return {
                "resolved": True,
                "source": "chem_name",
                "name": core,
                "formula": ea["formula"],
                "mw": ea["molecular_weight"],
                "density": None,
                "stock_molarity": None,
                "purity": 1.0,
                "default_role": "Reagent",
            }
    except Exception:
        pass

    return {
        "resolved": False,
        "source": "unresolved",
        "name": core,
        "formula": "-",
        "mw": None,
        "density": None,
        "stock_molarity": None,
        "purity": 1.0,
        "default_role": "Reagent",
    }


def _calc_reagent_amounts(
    mmol: Optional[float],
    mw: Optional[float],
    *,
    density: Optional[float] = None,
    stock_molarity: Optional[float] = None,
    purity: float = 1.0,
) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    """Compute (mass_mg, volume_ml, volume_ul) cleanly given mmol, MW, density, stock molarity, & purity."""
    if mmol is None or mmol <= 0:
        return None, None, None
    eff_purity = max(0.01, min(1.0, float(purity or 1.0)))
    mass_mg: Optional[float] = None
    vol_ml: Optional[float] = None
    vol_ul: Optional[float] = None

    if stock_molarity is not None and float(stock_molarity) > 0:
        vol_ml = round(mmol / float(stock_molarity), 3)
        vol_ul = round(vol_ml * 1000.0, 1)
    if mw is not None and float(mw) > 0:
        mass_mg = round((mmol * float(mw)) / eff_purity, 2)
        if vol_ml is None and density is not None and float(density) > 0:
            vol_ml = round((mass_mg / 1000.0) / float(density), 3)
            vol_ul = round(vol_ml * 1000.0, 1)
    return mass_mg, vol_ml, vol_ul


def _format_bound_stoich_label(stoich: Dict[str, Any]) -> str:
    """Format a concise canvas display string from a molecule's bound stoichiometry properties."""
    parts: List[str] = []
    if stoich.get("mmol") is not None:
        parts.append(f"{float(stoich['mmol']):.3f} mmol")
    elif stoich.get("equiv") is not None:
        eq_v = float(stoich["equiv"])
        eq_s = f"{eq_v:.2f}".rstrip("0").rstrip(".")
        if "." not in eq_s:
            eq_s = f"{eq_v:.1f}"
        parts.append(f"{eq_s} equiv.")
    if stoich.get("cas"):
        parts.append(f"CAS {stoich['cas']}")
    if stoich.get("location"):
        parts.append(str(stoich["location"]))
    return " · ".join(parts)


def set_mol_stoich(
    wb: Canvas,
    mol_name: str,
    *,
    equiv: Optional[float] = None,
    mmol: Optional[float] = None,
    density: Optional[float] = None,
    purity: Optional[float] = None,
    molarity: Optional[float] = None,
    role: Optional[str] = None,
    cas: Optional[str] = None,
    location: Optional[str] = None,
    show_label: bool = False,
    label_text: Optional[str] = None,
) -> Dict[str, Any]:
    """Bind editable stoichiometry properties directly onto a canvas molecule item.

    Optionally generates or updates a bound display caption below the molecule so visual text and
    stoichiometry calculations stay strictly synchronized without silent defaults or proximity guessing.
    """
    m_item, _ = _get_mol_item(wb, mol_name)
    st = dict(getattr(m_item, "stoich", None) or {})
    if equiv is not None:
        st["equiv"] = float(equiv)
    if mmol is not None:
        st["mmol"] = float(mmol)
    if density is not None:
        st["density"] = float(density)
    if purity is not None:
        st["purity"] = float(purity)
    if molarity is not None:
        st["molarity"] = float(molarity)
    if role is not None:
        st["role"] = str(role).strip()
    if cas is not None:
        st["cas"] = str(cas).strip()
    if location is not None:
        st["location"] = str(location).strip()

    bound_lbl_name: Optional[str] = None
    if show_label or label_text is not None:
        txt_val = str(label_text).strip() if label_text is not None else _format_bound_stoich_label(st)
        if txt_val:
            existing_id = st.get("label_item_id")
            existing_it = wb._by_id.get(existing_id) if existing_id else None
            if existing_it is not None and getattr(existing_it, "kind", "") == "text":
                from .workbench.rich import parse_workbench_text

                sz_e = float(getattr(existing_it, "size", 0.0) or wb._default_text_size())
                existing_it.spans = parse_workbench_text(
                    txt_val,
                    default_color=getattr(existing_it, "color", "#000000"),
                    default_size=sz_e,
                    auto_chem=False,
                    literal=True,
                )
                bound_lbl_name = existing_it.name or existing_it.item_id
            else:
                bl = max(1.0, float(wb.bond_length or 25.2))
                h_lbl = wb.text(
                    txt_val,
                    below=wb.get(m_item.name or m_item.item_id),
                    gap=0.45 * bl,
                    auto_chem=False,
                    literal=True,
                    name=f"{m_item.name or m_item.item_id}_stoich_lbl",
                )
                st["label_item_id"] = h_lbl._item.item_id
                bound_lbl_name = h_lbl.name

    m_item.stoich = st
    return {
        "ok": True,
        "mol": m_item.name or m_item.item_id,
        "stoich": dict(st),
        "label_item": bound_lbl_name,
    }


def _find_nearby_unbound_equiv_text(wb: Canvas, m_item: Any, bound_label_ids: set) -> Optional[str]:
    """Detect nearby unbound standalone equiv text ONLY for diagnostic hints (never auto-applied)."""
    mx0, my0, mx1, my1 = m_item.bbox()
    mcx = 0.5 * (mx0 + mx1)
    mcy = 0.5 * (my0 + my1)
    bl = max(1.0, float(wb.bond_length or 25.2))
    best_dist = 1e9
    best_txt: Optional[str] = None
    for it in wb._items:
        if getattr(it, "kind", "") != "text":
            continue
        if it.item_id in bound_label_ids:
            continue
        txt = it.plain_text().strip() if hasattr(it, "plain_text") else ""
        if not txt or not _EQUIV_RE.search(txt):
            continue
        tx0, ty0, tx1, ty1 = it.bbox()
        tcx = 0.5 * (tx0 + tx1)
        tcy = 0.5 * (ty0 + ty1)
        dx = abs(tcx - mcx)
        dy = abs(tcy - mcy)
        if dx <= max(4.5 * bl, 0.85 * (mx1 - mx0) + 2.5 * bl) and dy <= max(5.0 * bl, 0.9 * (my1 - my0) + 3.0 * bl):
            d = math.hypot(dx, dy)
            if d < best_dist:
                best_dist = d
                best_txt = txt
    return best_txt


def generate_reaction_stoich_table(
    wb: Canvas,
    *,
    limiting_mmol: Optional[float] = None,
    limiting_mass_mg: Optional[float] = None,
    limiting_mol: Optional[str] = None,
    equiv_overrides: Optional[Dict[str, float]] = None,
    reagent_overrides: Optional[Dict[str, Dict[str, Any]]] = None,
    extra_reagents: Optional[Sequence[Dict[str, Any]]] = None,
    expected_yield_pct: float = 100.0,
    actual_yield_mg: Optional[float] = None,
    place_on_canvas: bool = False,
) -> Dict[str, Any]:
    """Read reactants, products, and arrow conditions from a live Canvas and emit an audited lab stoichiometry table.

    Safety guarantees:
    - Never silently substitutes default 1.2 eq / 1.0 eq when a reactant or reagent lacks bound/explicit equivalents.
    - Never silently drops unresolved abbreviation/placeholder labels (e.g. unregistered `CF2CONHPh`): withholds
      MW, theoretical mass, and dependent yields while flagging the exact molecule and label name.
    - Reads bound stoichiometry attributes (`item.stoich`) first, then explicit overrides.
    """
    mols = [it for it in wb._items if it.kind == "mol"]
    arrows = [it for it in wb._items if it.kind == "arrow"]
    if not mols and not extra_reagents:
        raise ValueError("Canvas has no molecules to build a reaction stoichiometry table.")

    # Partition reactants (left of first arrow) vs products (right of first arrow)
    split_x = None
    cond_texts: List[str] = []
    if arrows:
        ab = arrows[0].bbox()
        split_x = 0.5 * (ab[0] + ab[2])
        for ar in arrows:
            for attr in ("above_text", "below_text"):
                val = getattr(ar, attr, None)
                if val:
                    cond_texts.append(str(val))
            for lb in getattr(ar, "labels", []) or []:
                pt = lb.plain_text() if hasattr(lb, "plain_text") else ""
                if pt:
                    cond_texts.append(pt)

    reactants: List[Any] = []
    products: List[Any] = []
    for m_it in sorted(mols, key=lambda x: x.bbox()[0]):
        cx = 0.5 * (m_it.bbox()[0] + m_it.bbox()[2])
        if split_x is not None and cx > split_x:
            products.append(m_it)
        else:
            reactants.append(m_it)
    if not reactants and mols:
        reactants = mols[:1]
        products = mols[1:]

    # Determine limiting reactant (explicit arg > molecule bound role='limiting'/mmol > first reactant)
    lim_item = None
    if limiting_mol:
        lim_item = next((m for m in reactants if m.name == limiting_mol), None)
    if lim_item is None:
        lim_item = next(
            (
                m
                for m in reactants
                if isinstance(getattr(m, "stoich", None), dict)
                and (str(m.stoich.get("role", "")).lower() in ("limiting", "limiting reactant") or m.stoich.get("mmol") is not None)
            ),
            reactants[0] if reactants else None,
        )
    lim_name = limiting_mol or (lim_item.name if lim_item is not None else "substrate")

    ov_eq = {str(k): float(v) for k, v in (equiv_overrides or {}).items()}
    ov_full = {str(k).lower(): dict(v) for k, v in (reagent_overrides or {}).items() if isinstance(v, dict)}
    bound_label_ids = {
        str(m.stoich.get("label_item_id"))
        for m in mols
        if isinstance(getattr(m, "stoich", None), dict) and m.stoich.get("label_item_id")
    }

    # Pre-compute reactant/product formulas & MWs with strict unresolved-label auditing!
    mol_ea_cache: Dict[str, Tuple[str, float]] = {}
    mol_unresolved_map: Dict[str, List[str]] = {}
    for m_it in reactants + products:
        try:
            ea = compute_elemental_analysis(m_it.name, wb=wb)
            mol_ea_cache[m_it.name] = (ea["formula"], ea["molecular_weight"])
        except UnresolvedAbbreviationError as uerr:
            mol_ea_cache[m_it.name] = ("-", 0.0)
            mol_unresolved_map[m_it.name] = list(uerr.unresolved_labels)
        except Exception:
            mol_ea_cache[m_it.name] = ("-", 0.0)

    # Support computing limiting_mmol from weighed limiting_mass_mg or bound limiting mmol
    lim_stoich = dict(getattr(lim_item, "stoich", None) or {}) if lim_item is not None else {}
    if limiting_mass_mg is not None and float(limiting_mass_mg) > 0:
        if lim_name in mol_unresolved_map:
            raise UnresolvedAbbreviationError(mol_unresolved_map[lim_name], target=lim_name)
        lim_mw = mol_ea_cache.get(lim_name, ("-", 0.0))[1]
        if lim_name.lower() in ov_full and ov_full[lim_name.lower()].get("mw"):
            lim_mw = float(ov_full[lim_name.lower()]["mw"])
        if lim_mw <= 0:
            raise ValueError(f"Cannot convert limiting_mass_mg to mmol: unknown MW for '{lim_name}'.")
        base_mmol = round(float(limiting_mass_mg) / lim_mw, 4)
    elif limiting_mmol is not None:
        base_mmol = max(1e-4, float(limiting_mmol))
    elif lim_stoich.get("mmol") is not None:
        base_mmol = max(1e-4, float(lim_stoich["mmol"]))
    else:
        base_mmol = 0.50

    rows: List[Dict[str, Any]] = []
    unresolved: List[Dict[str, Any]] = []
    unresolved_labels_report: List[Dict[str, Any]] = []
    missing_equiv_report: List[Dict[str, Any]] = []
    warnings: List[str] = []

    for m_it in reactants:
        is_lim = m_it.name == lim_name
        role = "Limiting Reactant" if is_lim else "Co-Reactant"
        o_cfg = ov_full.get(m_it.name.lower(), {})
        m_st = dict(getattr(m_it, "stoich", None) or {})
        unres_lbls = mol_unresolved_map.get(m_it.name, [])

        # Determine equivalents strictly from explicit override or bound molecule attribute (NEVER silent 1.2 eq!)
        eq: Optional[float] = None
        eq_source = "missing"
        if "equiv" in o_cfg and o_cfg["equiv"] is not None:
            eq = float(o_cfg["equiv"])
            eq_source = "override"
        elif m_it.name in ov_eq:
            eq = float(ov_eq[m_it.name])
            eq_source = "override"
        elif is_lim:
            eq = 1.0
            eq_source = "limiting"
        elif m_st.get("equiv") is not None:
            eq = float(m_st["equiv"])
            eq_source = "mol_attr"
        elif m_st.get("mmol") is not None and base_mmol > 0:
            eq = round(float(m_st["mmol"]) / base_mmol, 4)
            eq_source = "mol_attr"

        formula, mw = mol_ea_cache.get(m_it.name, ("-", 0.0))
        if o_cfg.get("mw"):
            mw = float(o_cfg["mw"])
            unres_lbls = []
        dens = float(o_cfg["density"]) if o_cfg.get("density") else (float(m_st["density"]) if m_st.get("density") else None)
        purity = float(o_cfg.get("purity", m_st.get("purity", 1.0)))
        stock_m = float(o_cfg["molarity"]) if o_cfg.get("molarity") else (float(m_st["molarity"]) if m_st.get("molarity") else None)

        mmol = round(base_mmol * eq, 4) if eq is not None else None
        mg, vol_ml, vol_ul = (
            _calc_reagent_amounts(mmol, mw if (mw > 0 and not unres_lbls) else None, density=dens, stock_molarity=stock_m, purity=purity)
            if mmol is not None
            else (None, None, None)
        )

        if unres_lbls:
            status = "unresolved_label"
            unresolved_labels_report.append({"mol": m_it.name, "role": role, "labels": list(unres_lbls)})
            unresolved.append({"name": m_it.name, "role": role, "reason": "unresolved_label", "unresolved_labels": list(unres_lbls), "equiv": round(eq, 4) if eq is not None else None})
            warnings.append(
                f"反应物 '{m_it.name}' 含未解析基团标签 {', '.join(unres_lbls)}，已暂停计算其分子量与称量质量。"
            )
            formula = "-"
            mw = 0.0
            mg = None
            vol_ml = None
            vol_ul = None
        elif eq is None:
            status = "needs_equiv"
            nearby_txt = _find_nearby_unbound_equiv_text(wb, m_it, bound_label_ids)
            miss_rec: Dict[str, Any] = {"name": m_it.name, "role": role}
            if nearby_txt:
                miss_rec["nearby_unbound_text"] = nearby_txt
                warnings.append(
                    f"反应物 '{m_it.name}' 未绑定当量（附近检测到独立文本 '{nearby_txt}'，但未自动套用，请用 set_stoich 绑定或传入 equiv_overrides），质量已留空。"
                )
            else:
                warnings.append(
                    f"反应物 '{m_it.name}' 未绑定当量，已拒绝静默使用默认值，请绑定当量或传入 equiv_overrides。"
                )
            missing_equiv_report.append(miss_rec)
            unresolved.append({"name": m_it.name, "role": role, "reason": "missing_equiv", "equiv": None})
        elif mw <= 0:
            status = "needs_mw"
            unresolved.append({"name": m_it.name, "role": role, "reason": "needs_mw", "equiv": round(eq, 4)})
        else:
            status = "ok"

        rows.append(
            {
                "name": m_it.name,
                "role": role,
                "formula": formula,
                "mw": mw if mw > 0 else None,
                "equiv": round(eq, 4) if eq is not None else None,
                "equiv_source": eq_source,
                "mmol": mmol,
                "mass_mg": mg,
                "volume_ml": vol_ml,
                "volume_ul": vol_ul,
                "density": dens,
                "purity": purity,
                "cas": m_st.get("cas"),
                "location": m_st.get("location"),
                "unresolved_labels": list(unres_lbls),
                "status": status,
            }
        )

    # Parse catalyst / reagent / base / solvent entries from reaction arrow condition text
    seen_cond: set = set()
    for raw_c in cond_texts:
        for seg in re.split(r"[,;\n]+", raw_c):
            seg_s = seg.strip()
            if not seg_s or seg_s.lower() in seen_cond or _TEMP_OR_TIME_RE.match(seg_s):
                continue

            m_mp = _MOLPCT_RE.search(seg_s)
            m_eq = _EQUIV_RE.search(seg_s)
            m_mol = _MOLARITY_RE.search(seg_s)
            m_pur = _PURITY_RE.search(seg_s)

            spec = _resolve_reagent_spec(seg_s)
            o_cfg = ov_full.get(spec["name"].lower()) or ov_full.get(seg_s.lower()) or {}

            # Skip pure temperature/text notes that neither specify loading/molarity nor match a known reagent/solvent
            if not (m_mp or m_eq or m_mol or spec["resolved"] or o_cfg):
                continue

            norm_key = spec["name"].lower()
            if norm_key in seen_cond:
                continue
            seen_cond.add(norm_key)
            seen_cond.add(seg_s.lower())

            mw = float(o_cfg["mw"]) if o_cfg.get("mw") else spec["mw"]
            dens = float(o_cfg["density"]) if o_cfg.get("density") else spec["density"]
            purity = float(o_cfg["purity"]) if o_cfg.get("purity") else (
                float(m_pur.group(1)) / 100.0 if m_pur else float(spec["purity"] or 1.0)
            )
            stock_m = float(o_cfg["molarity"]) if o_cfg.get("molarity") else spec["stock_molarity"]
            is_solvent = str(spec["default_role"]).lower() == "solvent" or (m_mol is not None and not m_mp and not m_eq and stock_m is None)

            if is_solvent:
                conc_m = float(o_cfg.get("concentration_M") or (float(m_mol.group(1)) if m_mol else 0.1))
                vol_ml = round(base_mmol / max(1e-4, conc_m), 2)
                rows.append(
                    {
                        "name": spec["name"],
                        "role": f"Solvent ({conc_m:g} M)",
                        "formula": spec["formula"],
                        "mw": mw,
                        "equiv": None,
                        "equiv_source": "solvent_conc",
                        "mmol": None,
                        "mass_mg": None,
                        "volume_ml": vol_ml,
                        "volume_ul": round(vol_ml * 1000.0, 1),
                        "density": dens,
                        "purity": 1.0,
                        "unresolved_labels": [],
                        "status": "ok",
                    }
                )
                continue

            eq_c: Optional[float] = None
            eq_src_c = "missing"
            if "equiv" in o_cfg and o_cfg["equiv"] is not None:
                eq_c = float(o_cfg["equiv"])
                eq_src_c = "override"
                role = str(o_cfg.get("role") or spec["default_role"])
            elif m_mp:
                eq_c = float(m_mp.group(1)) / 100.0
                eq_src_c = "arrow_mol_pct"
                role = "Catalyst / Additive"
            elif m_eq:
                eq_c = float(m_eq.group(1))
                eq_src_c = "arrow_equiv"
                role = str(spec["default_role"] or "Reagent / Base")
            else:
                role = str(spec["default_role"] or "Reagent")

            # If a stock solution molarity was explicitly written in parentheses (e.g. `n-BuLi (2.5 M, 1.2 eq)`), use it
            if m_mol and (m_eq or m_mp):
                stock_m = float(m_mol.group(1))

            mmol_c = round(base_mmol * eq_c, 4) if eq_c is not None else None
            mg_c, vol_ml_c, vol_ul_c = (
                _calc_reagent_amounts(mmol_c, mw, density=dens, stock_molarity=stock_m, purity=purity)
                if mmol_c is not None
                else (None, None, None)
            )
            if eq_c is None:
                status_c = "needs_equiv"
                missing_equiv_report.append({"name": spec["name"], "raw": seg_s, "role": role})
                unresolved.append({"name": spec["name"], "raw": seg_s, "role": role, "reason": "missing_equiv", "equiv": None})
                warnings.append(f"箭头试剂 '{spec['name']}' 未注明当量或 mol%，质量已留空待确认。")
            elif mw is None and stock_m is None:
                status_c = "needs_mw"
                unresolved.append({"name": spec["name"], "raw": seg_s, "role": role, "reason": "needs_mw", "equiv": round(eq_c, 4)})
            else:
                status_c = "ok"
            rows.append(
                {
                    "name": spec["name"],
                    "role": role,
                    "formula": spec["formula"],
                    "mw": mw,
                    "equiv": round(eq_c, 4) if eq_c is not None else None,
                    "equiv_source": eq_src_c,
                    "mmol": mmol_c,
                    "mass_mg": mg_c,
                    "volume_ml": vol_ml_c,
                    "volume_ul": vol_ul_c,
                    "density": dens,
                    "purity": purity,
                    "unresolved_labels": [],
                    "status": status_c,
                }
            )

    # Extra reagents / dictated ELN entries supplied directly by user or Agent (dedup/override by normalized name)
    def _upsert_row(new_row: Dict[str, Any], norm_keys: Sequence[str]) -> None:
        key_set = {k.strip().lower() for k in norm_keys if k and k.strip()}
        for idx_r, ex_r in enumerate(rows):
            if str(ex_r.get("name") or "").strip().lower() in key_set:
                rows[idx_r] = new_row
                return
        rows.append(new_row)

    for ex in extra_reagents or ():
        if not isinstance(ex, dict):
            continue
        rname = str(ex.get("name") or ex.get("reagent") or "").strip()
        if not rname:
            continue
        spec = _resolve_reagent_spec(rname)
        dedup_keys = [rname, spec["name"]]
        mw = float(ex["mw"]) if ex.get("mw") else spec["mw"]
        formula = str(ex.get("formula") or spec["formula"])
        if mw is None and ex.get("smiles"):
            try:
                ea = compute_elemental_analysis(str(ex["smiles"]))
                mw = ea["molecular_weight"]
                formula = ea["formula"]
            except Exception:
                pass
        dens = float(ex["density"]) if ex.get("density") else spec["density"]
        purity = float(ex.get("purity", spec["purity"] or 1.0))
        stock_m = float(ex["molarity"]) if ex.get("molarity") else spec["stock_molarity"]
        role = str(ex.get("role") or spec["default_role"] or "Reagent")

        explicit_vol = ex.get("volume_ml") if ex.get("volume_ml") is not None else ex.get("vol_ml")
        if ex.get("concentration_M") or explicit_vol is not None or role.lower() == "solvent":
            conc_m = float(ex.get("concentration_M") or 0.1)
            vol_ml = float(explicit_vol) if explicit_vol is not None else round(base_mmol / max(1e-4, conc_m), 2)
            _upsert_row(
                {
                    "name": rname,
                    "role": f"Solvent ({conc_m:g} M)" if explicit_vol is None else "Solvent",
                    "formula": formula,
                    "mw": mw,
                    "equiv": None,
                    "equiv_source": "explicit_solvent",
                    "mmol": None,
                    "mass_mg": None,
                    "volume_ml": vol_ml,
                    "volume_ul": round(vol_ml * 1000.0, 1),
                    "density": dens,
                    "purity": 1.0,
                    "unresolved_labels": [],
                    "status": "ok",
                },
                dedup_keys,
            )
            continue

        if ex.get("mol_pct") is not None:
            eq_e: Optional[float] = float(ex["mol_pct"]) / 100.0
            eq_src_e = "explicit_mol_pct"
        elif ex.get("equiv") is not None:
            eq_e = float(ex["equiv"])
            eq_src_e = "explicit"
        else:
            eq_e = None
            eq_src_e = "missing"
        mmol_e = round(base_mmol * eq_e, 4) if eq_e is not None else None
        mg_e, vol_ml_e, vol_ul_e = (
            _calc_reagent_amounts(mmol_e, mw, density=dens, stock_molarity=stock_m, purity=purity)
            if mmol_e is not None
            else (None, None, None)
        )
        if eq_e is None:
            status_e = "needs_equiv"
            missing_equiv_report.append({"name": rname, "role": role})
            unresolved.append({"name": rname, "role": role, "reason": "missing_equiv", "equiv": None})
            warnings.append(f"附加试剂 '{rname}' 未提供当量，质量已留空。")
        elif mw is None and stock_m is None:
            status_e = "needs_mw"
            unresolved.append({"name": rname, "role": role, "reason": "needs_mw", "equiv": round(eq_e, 4)})
        else:
            status_e = "ok"
        _upsert_row(
            {
                "name": rname,
                "role": role,
                "formula": formula,
                "mw": mw,
                "equiv": round(eq_e, 4) if eq_e is not None else None,
                "equiv_source": eq_src_e,
                "mmol": mmol_e,
                "mass_mg": mg_e,
                "volume_ml": vol_ml_e,
                "volume_ul": vol_ul_e,
                "density": dens,
                "purity": purity,
                "unresolved_labels": [],
                "status": status_e,
            },
            dedup_keys,
        )

    computed_actual_yield_pct: Optional[float] = None
    for idx_p, p_it in enumerate(products):
        formula, mw = mol_ea_cache.get(p_it.name, ("-", 0.0))
        unres_p = mol_unresolved_map.get(p_it.name, [])
        o_cfg = ov_full.get(p_it.name.lower(), {})
        if o_cfg.get("mw"):
            mw = float(o_cfg["mw"])
            unres_p = []
        if unres_p:
            unresolved_labels_report.append({"mol": p_it.name, "role": "Product", "labels": list(unres_p)})
            unresolved.append({"name": p_it.name, "role": "Product", "reason": "unresolved_label", "unresolved_labels": list(unres_p), "equiv": 1.0})
            warnings.append(
                f"产物 '{p_it.name}' 含未解析基团标签 {', '.join(unres_p)}，已暂停输出其分子量、理论质量与产率。"
            )
            rows.append(
                {
                    "name": p_it.name,
                    "role": "Product (MW withheld)",
                    "formula": "-",
                    "mw": None,
                    "equiv": 1.0,
                    "equiv_source": "product",
                    "mmol": None,
                    "mass_mg": None,
                    "volume_ml": None,
                    "volume_ul": None,
                    "density": None,
                    "purity": 1.0,
                    "actual_mass_mg": float(actual_yield_mg) if (idx_p == 0 and actual_yield_mg is not None) else None,
                    "actual_yield_pct": None,
                    "unresolved_labels": list(unres_p),
                    "status": "unresolved_label",
                }
            )
            continue

        theo_mmol = round(base_mmol * (float(expected_yield_pct) / 100.0), 4)
        theo_mg = round(theo_mmol * mw, 2) if mw > 0 else None
        p_role = f"Product (Theo. {expected_yield_pct:.0f}%)"
        if idx_p == 0 and actual_yield_mg is not None and mw > 0 and base_mmol > 0:
            full_theo_mg = base_mmol * mw
            computed_actual_yield_pct = round(float(actual_yield_mg) / full_theo_mg * 100.0, 1)
            p_role = f"Product (Actual {computed_actual_yield_pct:.1f}%)"
        p_status = "ok" if mw > 0 else "needs_mw"
        if p_status == "needs_mw":
            unresolved.append({"name": p_it.name, "role": p_role, "reason": "needs_mw", "equiv": 1.0})
        rows.append(
            {
                "name": p_it.name,
                "role": p_role,
                "formula": formula,
                "mw": mw if mw > 0 else None,
                "equiv": 1.0,
                "equiv_source": "product",
                "mmol": theo_mmol if mw > 0 else None,
                "mass_mg": theo_mg,
                "volume_ml": None,
                "volume_ul": None,
                "density": None,
                "purity": 1.0,
                "actual_mass_mg": float(actual_yield_mg) if (idx_p == 0 and actual_yield_mg is not None) else None,
                "actual_yield_pct": computed_actual_yield_pct if idx_p == 0 else None,
                "unresolved_labels": [],
                "status": p_status,
            }
        )

    def _fmt_vol(r: Dict[str, Any]) -> str:
        if r.get("volume_ml") is None:
            return "-"
        v_ml = float(r["volume_ml"])
        if v_ml < 1.0:
            return f"{v_ml * 1000.0:.0f} uL"
        return f"{v_ml:.2f} mL"

    def _fmt_mass(r: Dict[str, Any]) -> str:
        if r.get("mass_mg") is None:
            return "-"
        v = float(r["mass_mg"])
        return f"{v:.2f}" if v < 100.0 else f"{v:.1f}"

    headers = ["Component", "Role", "Formula", "MW (g/mol)", "Equiv", "mmol", "Mass (mg)", "Volume"]
    md_lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]
    tsv_lines = ["\t".join(headers)]
    table_rows: List[List[str]] = []
    for r in rows:
        if r.get("status") == "unresolved_label":
            mw_cell = f"未解析({','.join(r.get('unresolved_labels') or ['?'])})"
        elif r["mw"]:
            mw_cell = f"{r['mw']:.2f}"
        else:
            mw_cell = "TBD"
        if r.get("status") == "needs_equiv":
            eq_cell = "TBD(未绑定)"
        elif r["equiv"] is not None:
            eq_cell = f"{r['equiv']:g}"
        else:
            eq_cell = "-"
        vals = [
            str(r["name"]),
            str(r["role"]),
            str(r["formula"]),
            mw_cell,
            eq_cell,
            f"{r['mmol']:g}" if r["mmol"] is not None else "-",
            _fmt_mass(r),
            _fmt_vol(r),
        ]
        table_rows.append(vals)
        md_lines.append("| " + " | ".join(vals) + " |")
        tsv_lines.append("\t".join(vals))

    canvas_table_name: Optional[str] = None
    if place_on_canvas and table_rows:
        bl = max(1.0, float(wb.bond_length or 25.2))
        all_bbs = [it.bbox() for it in wb._items]
        tx = min(bb[0] for bb in all_bbs) if all_bbs else 0.0
        ty = (max(bb[3] for bb in all_bbs) + 1.4 * bl) if all_bbs else 0.0
        t_h = wb.table(
            headers=headers,
            rows=table_rows,
            at=(tx, ty),
            name="stoichiometry_table",
        )
        canvas_table_name = t_h.name

    is_complete = not missing_equiv_report and not unresolved_labels_report and not unresolved
    return {
        "ok": True,
        "complete": is_complete,
        "needs_confirmation": not is_complete,
        "limiting_mol": lim_name,
        "limiting_mmol": base_mmol,
        "actual_yield_pct": computed_actual_yield_pct,
        "missing_equiv": missing_equiv_report,
        "unresolved_labels": unresolved_labels_report,
        "unresolved_reagents": unresolved,
        "warnings": warnings,
        "canvas_table": canvas_table_name,
        "rows": rows,
        "markdown": "\n".join(md_lines),
        "tsv": "\n".join(tsv_lines),
    }


# ---------------------------------------------------------------------------
# Pure Native Vector PDF 1.4, Vector EPS 3.0 & 600 DPI TIFF Exporters
# ---------------------------------------------------------------------------

def _hex_to_rgb01(hex_c: Optional[str]) -> Tuple[float, float, float]:
    if not hex_c:
        return (0.0, 0.0, 0.0)
    s = str(hex_c).strip().lstrip("#")
    if len(s) == 3:
        s = "".join(ch * 2 for ch in s)
    if len(s) != 6:
        return (0.0, 0.0, 0.0)
    try:
        return (int(s[0:2], 16) / 255.0, int(s[2:4], 16) / 255.0, int(s[4:6], 16) / 255.0)
    except Exception:
        return (0.0, 0.0, 0.0)


def _ps_escape(txt: str) -> str:
    # Keep PDF/PostScript Type1 ASCII safe
    safe = txt.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
    return "".join(ch if 32 <= ord(ch) <= 126 else "?" for ch in safe)


def _vdoc_to_pdf_stream(vdoc: VectorDoc) -> str:
    """Emit crisp PDF 1.4 vector operators (Y-flipped to PDF bottom-left origin)."""
    from .render.svg_renderer import _arrow_head_polygons, _estimate_line_width, _estimate_run_width

    h = float(vdoc.height)
    cmds: List[str] = ["1 J 1 j"]
    if vdoc.bg:
        r, g, b = _hex_to_rgb01(vdoc.bg)
        cmds.append(f"{r:.4f} {g:.4f} {b:.4f} rg 0 0 {vdoc.width:.2f} {h:.2f} re f")

    def fy(y: float) -> float:
        return h - float(y)

    def _emit_poly(pts, fill_c=None, stroke_c=None, sw=1.0, closed=True):
        if len(pts) < 2:
            return
        ops = [f"{pts[0][0]:.2f} {fy(pts[0][1]):.2f} m"] + [f"{px:.2f} {fy(py):.2f} l" for px, py in pts[1:]]
        if closed:
            ops.append("h")
        cmds.append("q")
        if fill_c and stroke_c:
            rf, gf, bf = _hex_to_rgb01(fill_c)
            rs, gs, bs = _hex_to_rgb01(stroke_c)
            cmds.append(f"{rf:.4f} {gf:.4f} {bf:.4f} rg {rs:.4f} {gs:.4f} {bs:.4f} RG {sw:.2f} w " + " ".join(ops) + " B Q")
        elif fill_c:
            rf, gf, bf = _hex_to_rgb01(fill_c)
            cmds.append(f"{rf:.4f} {gf:.4f} {bf:.4f} rg " + " ".join(ops) + " f Q")
        elif stroke_c:
            rs, gs, bs = _hex_to_rgb01(stroke_c)
            cmds.append(f"{rs:.4f} {gs:.4f} {bs:.4f} RG {sw:.2f} w " + " ".join(ops) + " S Q")
        else:
            cmds.append("Q")

    for it in vdoc.sorted_items():
        if isinstance(it, VLine):
            r, g, b = _hex_to_rgb01(it.stroke)
            cmds.append("q")
            if it.dash:
                cmds.append(f"[{it.dash[0]:.2f} {it.dash[1]:.2f}] 0 d")
            cmds.append(f"{r:.4f} {g:.4f} {b:.4f} RG {it.width:.2f} w {it.x1:.2f} {fy(it.y1):.2f} m {it.x2:.2f} {fy(it.y2):.2f} l S Q")
        elif isinstance(it, VRect):
            x = min(it.x1, it.x2)
            y_top = min(it.y1, it.y2)
            rw, rh = abs(it.x2 - it.x1), abs(it.y2 - it.y1)
            y_pdf = h - (y_top + rh)
            sw = float(getattr(it, "stroke_width", getattr(it, "width", 1.0)) or 1.0)
            cmds.append("q")
            if it.dash:
                cmds.append(f"[{it.dash[0]:.2f} {it.dash[1]:.2f}] 0 d")
            if it.fill and it.stroke:
                rf, gf, bf = _hex_to_rgb01(it.fill)
                rs, gs, bs = _hex_to_rgb01(it.stroke)
                cmds.append(f"{rf:.4f} {gf:.4f} {bf:.4f} rg {rs:.4f} {gs:.4f} {bs:.4f} RG {sw:.2f} w {x:.2f} {y_pdf:.2f} {rw:.2f} {rh:.2f} re B Q")
            elif it.fill:
                rf, gf, bf = _hex_to_rgb01(it.fill)
                cmds.append(f"{rf:.4f} {gf:.4f} {bf:.4f} rg {x:.2f} {y_pdf:.2f} {rw:.2f} {rh:.2f} re f Q")
            elif it.stroke:
                rs, gs, bs = _hex_to_rgb01(it.stroke)
                cmds.append(f"{rs:.4f} {gs:.4f} {bs:.4f} RG {sw:.2f} w {x:.2f} {y_pdf:.2f} {rw:.2f} {rh:.2f} re S Q")
            else:
                cmds.append("Q")
        elif isinstance(it, VPolygon) and len(it.points) >= 2:
            sw = float(getattr(it, "stroke_width", getattr(it, "width", 1.0)) or 1.0)
            _emit_poly(it.points, fill_c=it.fill if it.closed else None, stroke_c=it.stroke, sw=sw, closed=bool(it.closed))
        elif isinstance(it, (VOval, VDot)):
            cx = it.cx
            cy = fy(it.cy)
            rx = getattr(it, "rx", getattr(it, "r", 2.0))
            ry = getattr(it, "ry", getattr(it, "r", 2.0))
            k = 0.55228475
            path = (
                f"{cx + rx:.2f} {cy:.2f} m "
                f"{cx + rx:.2f} {cy + ry * k:.2f} {cx + rx * k:.2f} {cy + ry:.2f} {cx:.2f} {cy + ry:.2f} c "
                f"{cx - rx * k:.2f} {cy + ry:.2f} {cx - rx:.2f} {cy + ry * k:.2f} {cx - rx:.2f} {cy:.2f} c "
                f"{cx - rx:.2f} {cy - ry * k:.2f} {cx - rx * k:.2f} {cy - ry:.2f} {cx:.2f} {cy - ry:.2f} c "
                f"{cx + rx * k:.2f} {cy - ry:.2f} {cx + rx:.2f} {cy - ry * k:.2f} {cx + rx:.2f} {cy:.2f} c h"
            )
            cmds.append("q")
            fill_c = getattr(it, "fill", None)
            stroke_c = getattr(it, "stroke", None)
            sw = float(getattr(it, "stroke_width", getattr(it, "width", 1.0)) or 1.0)
            if fill_c and stroke_c:
                rf, gf, bf = _hex_to_rgb01(fill_c)
                rs, gs, bs = _hex_to_rgb01(stroke_c)
                cmds.append(f"{rf:.4f} {gf:.4f} {bf:.4f} rg {rs:.4f} {gs:.4f} {bs:.4f} RG {sw:.2f} w {path} B Q")
            elif fill_c:
                rf, gf, bf = _hex_to_rgb01(fill_c)
                cmds.append(f"{rf:.4f} {gf:.4f} {bf:.4f} rg {path} f Q")
            elif stroke_c:
                rs, gs, bs = _hex_to_rgb01(stroke_c)
                cmds.append(f"{rs:.4f} {gs:.4f} {bs:.4f} RG {sw:.2f} w {path} S Q")
            else:
                cmds.append("Q")
        elif isinstance(it, VArrow):
            dx, dy = it.x2 - it.x1, it.y2 - it.y1
            L = math.hypot(dx, dy)
            if L > 1e-4:
                ux, uy = dx / L, dy / L
                nx, ny = uy, -ux
                r, g, b = _hex_to_rgb01(it.stroke)
                hcr_a = float(getattr(it, "head_center_ratio", 0.72) or 0.72)
                ast_l = (it.arrow_style or "").lower()
                if ast_l in ("angle", "hollow"):
                    sep = (0.5 * float(it.shaft_spacing)) if float(getattr(it, "shaft_spacing", 0.0)) > 0.5 else (2.4 if ast_l == "angle" else 3.0)
                    head_back = it.head_size * 0.95
                    if ast_l == "angle":
                        wing_back = head_back + 2.5
                        wing_half = sep + 4.0
                        hit_back = wing_back * (sep / max(0.1, wing_half))
                        ex, ey = it.x2 - ux * hit_back, it.y2 - uy * hit_back
                        cmds.append(
                            f"q {r:.4f} {g:.4f} {b:.4f} RG {it.width:.2f} w "
                            f"{it.x1 + nx * sep:.2f} {fy(it.y1 + ny * sep):.2f} m {ex + nx * sep:.2f} {fy(ey + ny * sep):.2f} l S "
                            f"{it.x1 - nx * sep:.2f} {fy(it.y1 - ny * sep):.2f} m {ex - nx * sep:.2f} {fy(ey - ny * sep):.2f} l S Q"
                        )
                        w1 = (it.x2 - ux * wing_back + nx * wing_half, it.y2 - uy * wing_back + ny * wing_half)
                        w2 = (it.x2 - ux * wing_back - nx * wing_half, it.y2 - uy * wing_back - ny * wing_half)
                        _emit_poly([w1, (it.x2, it.y2), w2], stroke_c=it.stroke, sw=it.width, closed=False)
                    else:
                        ex, ey = it.x2 - ux * head_back * 0.55, it.y2 - uy * head_back * 0.55
                        w1 = (ex + nx * (sep + 4.0), ey + ny * (sep + 4.0))
                        w2 = (ex - nx * (sep + 4.0), ey - ny * (sep + 4.0))
                        _emit_poly(
                            [
                                (it.x1 + nx * sep, it.y1 + ny * sep),
                                (ex + nx * sep, ey + ny * sep),
                                w1,
                                (it.x2, it.y2),
                                w2,
                                (ex - nx * sep, ey - ny * sep),
                                (it.x1 - nx * sep, it.y1 - ny * sep),
                            ],
                            stroke_c=it.stroke,
                            sw=it.width,
                            closed=True,
                        )
                else:
                    has_tail = (it.tail_style or "").strip().lower() not in ("", "none", "unspecified")
                    has_head = (it.head_style or "").strip().lower() not in ("", "none", "unspecified")
                    trim_f = min(0.85, max(0.32, hcr_a * 0.90))
                    s_x1 = it.x1 + (ux * it.head_size * trim_f if has_tail else 0.0)
                    s_y1 = it.y1 + (uy * it.head_size * trim_f if has_tail else 0.0)
                    s_x2 = it.x2 - (ux * it.head_size * trim_f if has_head else 0.0)
                    s_y2 = it.y2 - (uy * it.head_size * trim_f if has_head else 0.0)
                    cmds.append("q")
                    if it.dash:
                        cmds.append(f"[{it.dash[0]:.2f} {it.dash[1]:.2f}] 0 d")
                    cmds.append(f"{r:.4f} {g:.4f} {b:.4f} RG {it.width:.2f} w {s_x1:.2f} {fy(s_y1):.2f} m {s_x2:.2f} {fy(s_y2):.2f} l S Q")
                    for poly in _arrow_head_polygons(it.x1, it.y1, it.x2, it.y2, it.head_style, it.head_size, it.head_width, hcr_a):
                        _emit_poly(poly, fill_c=it.stroke, closed=True)
                    for poly in _arrow_head_polygons(it.x2, it.y2, it.x1, it.y1, it.tail_style, it.head_size, it.head_width, hcr_a):
                        _emit_poly(poly, fill_c=it.stroke, closed=True)
        elif isinstance(it, VArc) and len(getattr(it, "points", ()) or ()) >= 2:
            r, g, b = _hex_to_rgb01(it.stroke)
            pts = list(it.points)
            p_ops = [f"{pts[0][0]:.2f} {fy(pts[0][1]):.2f} m"] + [f"{px:.2f} {fy(py):.2f} l" for px, py in pts[1:]]
            cmds.append("q")
            if it.dash:
                cmds.append(f"[{it.dash[0]:.2f} {it.dash[1]:.2f}] 0 d")
            cmds.append(f"{r:.4f} {g:.4f} {b:.4f} RG {it.width:.2f} w " + " ".join(p_ops) + " S Q")
            if it.head_style:
                hcr_arc = float(getattr(it, "head_center_ratio", 0.72) or 0.72)
                for poly in _arrow_head_polygons(pts[-2][0], pts[-2][1], pts[-1][0], pts[-1][1], it.head_style, it.head_size, it.head_width, hcr_arc):
                    _emit_poly(poly, fill_c=it.stroke, closed=True)
        elif isinstance(it, VBracket):
            dx, dy = it.x2 - it.x1, it.y2 - it.y1
            L = math.hypot(dx, dy)
            if L > 1e-4:
                ux, uy = dx / L, dy / L
                nx, ny = -uy, ux
                p_a = (it.x1 + nx * it.lip, it.y1 + ny * it.lip)
                p_b = (it.x1, it.y1)
                p_c = (it.x2, it.y2)
                p_d = (it.x2 + nx * it.lip, it.y2 + ny * it.lip)
                _emit_poly([p_a, p_b, p_c, p_d], stroke_c=it.stroke, sw=it.width, closed=False)
        elif isinstance(it, VWavy):
            r, g, b = _hex_to_rgb01(it.stroke)
            dx, dy = it.x2 - it.x1, it.y2 - it.y1
            ln = max(math.hypot(dx, dy), 1e-4)
            nx, ny = -dy / ln, dx / ln
            amp = max(1.8, float(getattr(it, "amplitude", 2.5) or 2.5))
            hw = max(4, int(getattr(it, "half_waves", 6) or 6))
            steps = max(24, hw * 6)
            p_ops = [f"{it.x1:.2f} {fy(it.y1):.2f} m"]
            for k_i in range(1, steps + 1):
                t = k_i / steps
                off = math.sin(t * math.pi * hw) * amp
                p_ops.append(f"{it.x1 + dx * t + nx * off:.2f} {fy(it.y1 + dy * t + ny * off):.2f} l")
            cmds.append(f"q {r:.4f} {g:.4f} {b:.4f} RG {it.width:.2f} w " + " ".join(p_ops) + " S Q")
        elif isinstance(it, VText):
            lines_t = getattr(it, "lines", ()) or ()
            if not lines_t:
                continue
            max_sz = max((float(r.size or 10.0) for ln in lines_t for r in ln), default=10.0)
            lh_mult = float(getattr(it, "line_height", 1.2) or 1.2)
            line_step = max_sz * lh_mult if lh_mult < 4.0 else lh_mult
            align_l = str(getattr(it, "align", "left") or "left").strip().lower()
            if getattr(it, "halo_fill", None):
                max_w = max((_estimate_line_width(ln) for ln in lines_t), default=0.0)
                if max_w > 0.5:
                    pad_h = float(getattr(it, "halo_pad", 1.5) or 1.5)
                    hx0 = it.x if align_l == "left" else (it.x - 0.5 * max_w if align_l == "center" else it.x - max_w)
                    hy_top = it.y - 0.78 * max_sz
                    tot_h = max_sz * 0.96 + max(0, len(lines_t) - 1) * line_step
                    y_pdf_h = h - (hy_top + tot_h + pad_h)
                    rf, gf, bf = _hex_to_rgb01(it.halo_fill)
                    cmds.append(f"q {rf:.4f} {gf:.4f} {bf:.4f} rg {hx0 - pad_h:.2f} {y_pdf_h:.2f} {max_w + 2 * pad_h:.2f} {tot_h + 2 * pad_h:.2f} re f Q")
            for l_idx, line_runs in enumerate(lines_t):
                if not line_runs:
                    continue
                line_w = _estimate_line_width(line_runs)
                if align_l == "center":
                    cur_x = float(it.x) - 0.5 * line_w
                elif align_l == "right":
                    cur_x = float(it.x) - line_w
                else:
                    cur_x = float(it.x)
                base_y = fy(float(it.y) + l_idx * line_step)
                for run in line_runs:
                    txt = str(run.text or "")
                    if not txt:
                        continue
                    r, g, b = _hex_to_rgb01(run.color)
                    base_sz = max(4.0, float(run.size or 10.0))
                    sz = base_sz
                    if run.bold and run.italic:
                        font_key = "/F4"
                    elif run.bold:
                        font_key = "/F2"
                    elif run.italic:
                        font_key = "/F3"
                    else:
                        font_key = "/F1"
                    y_off = 0.0
                    if run.script == "super":
                        sz = base_sz * 0.72
                        y_off = base_sz * 0.34
                    elif run.script == "sub":
                        sz = base_sz * 0.72
                        y_off = -base_sz * 0.22
                    cmds.append(
                        f"q {r:.4f} {g:.4f} {b:.4f} rg BT {font_key} {sz:.2f} Tf "
                        f"{cur_x:.2f} {base_y + y_off:.2f} Td ({_ps_escape(txt)}) Tj ET Q"
                    )
                    cur_x += _estimate_run_width(run)
    return "\n".join(cmds) + "\n"


def _render_vector_docs_to_pdf_qt(vdocs: Sequence[VectorDoc], dst: Path) -> bool:
    """Render one or more VectorDocs into a true multi-page searchable Vector PDF 1.4 via Qt QPdfWriter + QPainter.

    Draws all geometric primitives as native PDF vector paths and all text runs (including CJK, Greek,
    chemical subscripts/superscripts, and plain inventory codes) using embedded TrueType font subsets
    so every page scales infinitely AND every character is 100% searchable/selectable in PDF viewers.
    """
    if not vdocs:
        return False
    import os as _os

    if _os.environ.get("QT_QPA_PLATFORM", "").strip().lower() == "offscreen":
        # Qt's offscreen QPA lacks system TrueType font backends on Windows/Linux and drops PDF glyphs;
        # fall back to the self-contained pure-Python multi-page Vector PDF 1.4 writer instead.
        return False
    try:
        from PySide6.QtCore import QMarginsF, QPointF, QRectF, QSizeF, Qt
        from PySide6.QtGui import (
            QBrush,
            QColor,
            QFont,
            QFontDatabase,
            QFontMetricsF,
            QGuiApplication,
            QImage,
            QLinearGradient,
            QPageLayout,
            QPageSize,
            QPainter,
            QPainterPath,
            QPdfWriter,
            QPen,
            QPolygonF,
            QRadialGradient,
        )
    except Exception:
        return False

    from .canvas.vector_doc import VImage
    from .render.svg_renderer import _arrow_head_polygons, _resolve_svg_font_family
    from .workbench.rich import has_cjk

    app = QGuiApplication.instance()
    if app is None:
        try:
            from PySide6.QtWidgets import QApplication

            app = QApplication([])
        except Exception:
            try:
                app = QGuiApplication([])
            except Exception:
                return False
    if not QFontDatabase.families():
        return False

    def _qcol(hx: Optional[str], opacity: float = 1.0) -> QColor:
        c = QColor(str(hx or "#000000"))
        if not c.isValid():
            c = QColor("#000000")
        op = max(0.0, min(1.0, float(opacity if opacity is not None else 1.0)))
        c.setAlphaF(op)
        return c

    def _make_pen(stroke: Optional[str], width: float, dash: Optional[Sequence[float]] = None, cap: str = "round", opacity: float = 1.0) -> QPen:
        if not stroke or float(width or 0.0) <= 0.0:
            return QPen(Qt.PenStyle.NoPen)
        pen = QPen(_qcol(stroke, opacity), max(0.2, float(width)))
        cap_l = str(cap or "round").lower()
        pen.setCapStyle(Qt.PenCapStyle.FlatCap if cap_l == "butt" else (Qt.PenCapStyle.SquareCap if cap_l == "square" else Qt.PenCapStyle.RoundCap))
        pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        if dash and len(dash) >= 2:
            sw = max(0.2, float(width))
            pen.setDashPattern([max(0.5, float(d) / sw) for d in dash])
        return pen

    def _make_font(run: Any, eff_size: float) -> QFont:
        txt = str(getattr(run, "text", "") or "")
        fam_raw = str(getattr(run, "font_family", "") or "Arial")
        fam = "Microsoft YaHei" if has_cjk(txt) else _resolve_svg_font_family(fam_raw, txt)
        qf = QFont(fam)
        qf.setPointSizeF(max(3.0, float(eff_size)))
        qf.setBold(bool(getattr(run, "bold", False)))
        qf.setItalic(bool(getattr(run, "italic", False)))
        qf.setUnderline(bool(getattr(run, "underline", False)))
        return qf

    def _layout_for_vdoc(vd: VectorDoc) -> QPageLayout:
        w_pt = max(10.0, float(vd.width))
        h_pt = max(10.0, float(vd.height))
        return QPageLayout(
            QPageSize(QSizeF(w_pt, h_pt), QPageSize.Unit.Point),
            QPageLayout.Orientation.Portrait,
            QMarginsF(0.0, 0.0, 0.0, 0.0),
        )

    dst.parent.mkdir(parents=True, exist_ok=True)
    writer = QPdfWriter(str(dst))
    writer.setResolution(72)
    writer.setCreator("ChemSmith")
    writer.setPageLayout(_layout_for_vdoc(vdocs[0]))

    painter = QPainter()
    if not painter.begin(writer):
        return False
    try:
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
        for p_idx, vdoc in enumerate(vdocs):
            if p_idx > 0:
                writer.setPageLayout(_layout_for_vdoc(vdoc))
                writer.newPage()
            w_pt = max(10.0, float(vdoc.width))
            h_pt = max(10.0, float(vdoc.height))
            if vdoc.bg:
                painter.fillRect(QRectF(0.0, 0.0, w_pt, h_pt), _qcol(vdoc.bg, 1.0))

            for it in vdoc.sorted_items():
                if isinstance(it, VLine):
                    painter.setPen(_make_pen(it.stroke, it.width, it.dash, it.cap, getattr(it, "stroke_opacity", 1.0)))
                    painter.setBrush(Qt.BrushStyle.NoBrush)
                    painter.drawLine(QPointF(it.x1, it.y1), QPointF(it.x2, it.y2))
                elif isinstance(it, VRect):
                    x = min(it.x1, it.x2)
                    y = min(it.y1, it.y2)
                    rw, rh = abs(it.x2 - it.x1), abs(it.y2 - it.y1)
                    rect = QRectF(x, y, rw, rh)
                    painter.setPen(_make_pen(it.stroke, it.stroke_width, it.dash, "round", getattr(it, "stroke_opacity", 1.0)))
                    grad_cols = getattr(it, "fill_gradient", None)
                    if grad_cols and len(grad_cols) >= 2:
                        if getattr(it, "gradient_orient", "v") == "h":
                            lg = QLinearGradient(x, y, x + rw, y)
                        else:
                            lg = QLinearGradient(x, y, x, y + rh)
                        for gi, gc in enumerate(grad_cols):
                            lg.setColorAt(gi / max(1, len(grad_cols) - 1), _qcol(gc, getattr(it, "fill_opacity", 1.0)))
                        painter.setBrush(QBrush(lg))
                    elif it.fill:
                        painter.setBrush(QBrush(_qcol(it.fill, getattr(it, "fill_opacity", 1.0))))
                    else:
                        painter.setBrush(Qt.BrushStyle.NoBrush)
                    rx = float(getattr(it, "rx", 0.0) or 0.0)
                    ry = float(getattr(it, "ry", 0.0) or rx)
                    if rx > 0.1 or ry > 0.1:
                        painter.drawRoundedRect(rect, rx, ry)
                    else:
                        painter.drawRect(rect)
                elif isinstance(it, VPolygon) and len(it.points) >= 2:
                    poly = QPolygonF([QPointF(px, py) for px, py in it.points])
                    sw = float(getattr(it, "stroke_width", 0.0) or 0.0)
                    painter.setPen(_make_pen(it.stroke, sw, getattr(it, "dash", None), "round", getattr(it, "stroke_opacity", 1.0)))
                    if it.closed and it.fill:
                        painter.setBrush(QBrush(_qcol(it.fill, getattr(it, "fill_opacity", 1.0))))
                        painter.drawPolygon(poly)
                    elif it.closed:
                        painter.setBrush(Qt.BrushStyle.NoBrush)
                        painter.drawPolygon(poly)
                    else:
                        painter.setBrush(Qt.BrushStyle.NoBrush)
                        painter.drawPolyline(poly)
                elif isinstance(it, (VOval, VDot)):
                    cx, cy = float(it.cx), float(it.cy)
                    rx = float(getattr(it, "rx", getattr(it, "r", 2.0)))
                    ry = float(getattr(it, "ry", getattr(it, "r", 2.0)))
                    fill_c = getattr(it, "fill", None)
                    stroke_c = getattr(it, "stroke", None)
                    sw = float(getattr(it, "stroke_width", 1.0) or 1.0)
                    painter.setPen(_make_pen(stroke_c, sw, getattr(it, "dash", None), "round", getattr(it, "stroke_opacity", 1.0)))
                    if getattr(it, "gradient_sphere", False) and fill_c:
                        rg = QRadialGradient(QPointF(cx - 0.30 * rx, cy - 0.30 * ry), max(rx, ry) * 1.15)
                        base_c = _qcol(fill_c, getattr(it, "fill_opacity", 1.0))
                        rg.setColorAt(0.0, base_c.lighter(175))
                        rg.setColorAt(0.55, base_c)
                        rg.setColorAt(1.0, base_c.darker(155))
                        painter.setBrush(QBrush(rg))
                    elif fill_c:
                        painter.setBrush(QBrush(_qcol(fill_c, getattr(it, "fill_opacity", 1.0))))
                    else:
                        painter.setBrush(Qt.BrushStyle.NoBrush)
                    painter.drawEllipse(QPointF(cx, cy), rx, ry)
                elif isinstance(it, VArrow):
                    dx, dy = it.x2 - it.x1, it.y2 - it.y1
                    L = math.hypot(dx, dy)
                    if L > 1e-4:
                        ux, uy = dx / L, dy / L
                        nx, ny = uy, -ux
                        hcr_a = float(getattr(it, "head_center_ratio", 0.72) or 0.72)
                        ast_l = (it.arrow_style or "").lower()
                        op_a = getattr(it, "stroke_opacity", 1.0)
                        if ast_l in ("angle", "hollow"):
                            sep = (0.5 * float(it.shaft_spacing)) if float(getattr(it, "shaft_spacing", 0.0)) > 0.5 else (2.4 if ast_l == "angle" else 3.0)
                            head_back = it.head_size * 0.95
                            painter.setPen(_make_pen(it.stroke, it.width, None, "round", op_a))
                            painter.setBrush(Qt.BrushStyle.NoBrush)
                            if ast_l == "angle":
                                wing_back = head_back + 2.5
                                wing_half = sep + 4.0
                                hit_back = wing_back * (sep / max(0.1, wing_half))
                                ex, ey = it.x2 - ux * hit_back, it.y2 - uy * hit_back
                                painter.drawLine(QPointF(it.x1 + nx * sep, it.y1 + ny * sep), QPointF(ex + nx * sep, ey + ny * sep))
                                painter.drawLine(QPointF(it.x1 - nx * sep, it.y1 - ny * sep), QPointF(ex - nx * sep, ey - ny * sep))
                                w1 = QPointF(it.x2 - ux * wing_back + nx * wing_half, it.y2 - uy * wing_back + ny * wing_half)
                                w2 = QPointF(it.x2 - ux * wing_back - nx * wing_half, it.y2 - uy * wing_back - ny * wing_half)
                                painter.drawPolyline(QPolygonF([w1, QPointF(it.x2, it.y2), w2]))
                            else:
                                ex, ey = it.x2 - ux * head_back * 0.55, it.y2 - uy * head_back * 0.55
                                w1 = QPointF(ex + nx * (sep + 4.0), ey + ny * (sep + 4.0))
                                w2 = QPointF(ex - nx * (sep + 4.0), ey - ny * (sep + 4.0))
                                painter.drawPolygon(
                                    QPolygonF([
                                        QPointF(it.x1 + nx * sep, it.y1 + ny * sep),
                                        QPointF(ex + nx * sep, ey + ny * sep),
                                        w1,
                                        QPointF(it.x2, it.y2),
                                        w2,
                                        QPointF(ex - nx * sep, ey - ny * sep),
                                        QPointF(it.x1 - nx * sep, it.y1 - ny * sep),
                                    ])
                                )
                        else:
                            has_tail = (it.tail_style or "").strip().lower() not in ("", "none", "unspecified")
                            has_head = (it.head_style or "").strip().lower() not in ("", "none", "unspecified")
                            trim_f = min(0.85, max(0.32, hcr_a * 0.90))
                            s_x1 = it.x1 + (ux * it.head_size * trim_f if has_tail else 0.0)
                            s_y1 = it.y1 + (uy * it.head_size * trim_f if has_tail else 0.0)
                            s_x2 = it.x2 - (ux * it.head_size * trim_f if has_head else 0.0)
                            s_y2 = it.y2 - (uy * it.head_size * trim_f if has_head else 0.0)
                            painter.setPen(_make_pen(it.stroke, it.width, it.dash, "round", op_a))
                            painter.setBrush(Qt.BrushStyle.NoBrush)
                            painter.drawLine(QPointF(s_x1, s_y1), QPointF(s_x2, s_y2))
                            painter.setPen(Qt.PenStyle.NoPen)
                            painter.setBrush(QBrush(_qcol(it.stroke, op_a)))
                            for poly_pts in _arrow_head_polygons(it.x1, it.y1, it.x2, it.y2, it.head_style, it.head_size, it.head_width, hcr_a):
                                painter.drawPolygon(QPolygonF([QPointF(px, py) for px, py in poly_pts]))
                            for poly_pts in _arrow_head_polygons(it.x2, it.y2, it.x1, it.y1, it.tail_style, it.head_size, it.head_width, hcr_a):
                                painter.drawPolygon(QPolygonF([QPointF(px, py) for px, py in poly_pts]))
                elif isinstance(it, VArc) and len(getattr(it, "points", ()) or ()) >= 2:
                    pts = list(it.points)
                    op_arc = getattr(it, "stroke_opacity", 1.0)
                    painter.setPen(_make_pen(it.stroke, it.width, it.dash, "round", op_arc))
                    painter.setBrush(Qt.BrushStyle.NoBrush)
                    painter.drawPolyline(QPolygonF([QPointF(px, py) for px, py in pts]))
                    if it.head_style:
                        hcr_arc = float(getattr(it, "head_center_ratio", 0.72) or 0.72)
                        painter.setPen(Qt.PenStyle.NoPen)
                        painter.setBrush(QBrush(_qcol(it.stroke, op_arc)))
                        for poly_pts in _arrow_head_polygons(pts[-2][0], pts[-2][1], pts[-1][0], pts[-1][1], it.head_style, it.head_size, it.head_width, hcr_arc):
                            painter.drawPolygon(QPolygonF([QPointF(px, py) for px, py in poly_pts]))
                elif isinstance(it, VBracket):
                    dx, dy = it.x2 - it.x1, it.y2 - it.y1
                    L = math.hypot(dx, dy)
                    if L > 1e-4:
                        ux, uy = dx / L, dy / L
                        nx, ny = -uy, ux
                        painter.setPen(_make_pen(it.stroke, it.width, None, "round", 1.0))
                        painter.setBrush(Qt.BrushStyle.NoBrush)
                        painter.drawPolyline(
                            QPolygonF([
                                QPointF(it.x1 + nx * it.lip, it.y1 + ny * it.lip),
                                QPointF(it.x1, it.y1),
                                QPointF(it.x2, it.y2),
                                QPointF(it.x2 + nx * it.lip, it.y2 + ny * it.lip),
                            ])
                        )
                elif isinstance(it, VWavy):
                    dx, dy = it.x2 - it.x1, it.y2 - it.y1
                    ln = max(math.hypot(dx, dy), 1e-4)
                    nx, ny = -dy / ln, dx / ln
                    amp = max(1.8, float(getattr(it, "amplitude", 2.5) or 2.5))
                    hw = max(4, int(getattr(it, "half_waves", 6) or 6))
                    steps = max(24, hw * 6)
                    wpts = []
                    for k_i in range(steps + 1):
                        t = k_i / steps
                        off = math.sin(t * math.pi * hw) * amp
                        wpts.append(QPointF(it.x1 + dx * t + nx * off, it.y1 + dy * t + ny * off))
                    painter.setPen(_make_pen(it.stroke, it.width, None, "round", 1.0))
                    painter.setBrush(Qt.BrushStyle.NoBrush)
                    painter.drawPolyline(QPolygonF(wpts))
                elif isinstance(it, VOrbital):
                    dx, dy = it.tip_x - it.cx, it.tip_y - it.cy
                    L = math.hypot(dx, dy)
                    if L > 1e-3:
                        ux, uy = dx / L, dy / L
                        nx, ny = -uy, ux
                        lw = max(0.18, float(getattr(it, "lobe_width", 0.38) or 0.38)) * L

                        def _draw_lobe(sign: float, fill_col: Optional[str]) -> None:
                            tx = it.cx + sign * ux * L
                            ty = it.cy + sign * uy * L
                            path = QPainterPath(QPointF(it.cx, it.cy))
                            c1x = it.cx + sign * ux * (0.65 * L) + nx * lw
                            c1y = it.cy + sign * uy * (0.65 * L) + ny * lw
                            c2x = tx + nx * (0.55 * lw)
                            c2y = ty + ny * (0.55 * lw)
                            c3x = tx - nx * (0.55 * lw)
                            c3y = ty - ny * (0.55 * lw)
                            c4x = it.cx + sign * ux * (0.65 * L) - nx * lw
                            c4y = it.cy + sign * uy * (0.65 * L) - ny * lw
                            path.cubicTo(QPointF(c1x, c1y), QPointF(c2x, c2y), QPointF(tx, ty))
                            path.cubicTo(QPointF(c3x, c3y), QPointF(c4x, c4y), QPointF(it.cx, it.cy))
                            painter.setPen(_make_pen(it.stroke, it.stroke_width, it.dash, "round", 1.0))
                            painter.setBrush(QBrush(_qcol(fill_col, getattr(it, "fill_opacity", 0.28))) if fill_col else Qt.BrushStyle.NoBrush)
                            painter.drawPath(path)

                        _draw_lobe(1.0, it.fill)
                        if getattr(it, "double_lobe", False):
                            _draw_lobe(-1.0, None)
                elif isinstance(it, VImage):
                    img_p = Path(str(it.path or ""))
                    if img_p.is_file():
                        qimg = QImage(str(img_p))
                        if not qimg.isNull():
                            rect = QRectF(min(it.x1, it.x2), min(it.y1, it.y2), abs(it.x2 - it.x1), abs(it.y2 - it.y1))
                            painter.save()
                            painter.setOpacity(max(0.0, min(1.0, float(getattr(it, "opacity", 1.0)))))
                            painter.drawImage(rect, qimg)
                            painter.restore()
                elif isinstance(it, VText):
                    lines_t = getattr(it, "lines", ()) or ()
                    if not lines_t:
                        continue
                    max_sz = max((float(r.size or 10.0) for ln in lines_t for r in ln), default=10.0)
                    lh_mult = float(getattr(it, "line_height", 1.2) or 1.2)
                    line_step = max_sz * lh_mult if lh_mult < 4.0 else lh_mult
                    align_l = str(getattr(it, "align", "left") or "left").strip().lower()
                    rot_deg = float(getattr(it, "rotation", 0.0) or 0.0)
                    op_t = max(0.0, min(1.0, float(getattr(it, "opacity", 1.0))))

                    # Pre-measure each line with exact Qt font metrics so split runs align seamlessly
                    measured_lines: List[Tuple[float, List[Tuple[Any, QFont, float, float, float]]]] = []
                    max_w = 0.0
                    for line_runs in lines_t:
                        line_items: List[Tuple[Any, QFont, float, float, float]] = []
                        lw = 0.0
                        for run in line_runs:
                            txt = str(run.text or "")
                            if not txt:
                                continue
                            base_sz = max(4.0, float(run.size or 10.0))
                            sz = base_sz
                            y_off = 0.0
                            if run.script == "super":
                                sz = base_sz * 0.72
                                y_off = -base_sz * 0.34
                            elif run.script == "sub":
                                sz = base_sz * 0.72
                                y_off = base_sz * 0.22
                            qf = _make_font(run, sz)
                            adv = QFontMetricsF(qf, writer).horizontalAdvance(txt)
                            line_items.append((run, qf, adv, y_off, base_sz))
                            lw += adv
                        measured_lines.append((lw, line_items))
                        if lw > max_w:
                            max_w = lw

                    painter.save()
                    if op_t < 0.999:
                        painter.setOpacity(op_t)
                    if abs(rot_deg) > 1e-3:
                        painter.translate(QPointF(it.x, it.y))
                        painter.rotate(rot_deg)
                        painter.translate(QPointF(-it.x, -it.y))

                    if getattr(it, "halo_fill", None) and max_w > 0.5:
                        pad_h = float(getattr(it, "halo_pad", 1.5) or 1.5)
                        hx0 = it.x if align_l == "left" else (it.x - 0.5 * max_w if align_l == "center" else it.x - max_w)
                        hy_top = it.y - 0.80 * max_sz
                        tot_h = max_sz * 1.02 + max(0, len(lines_t) - 1) * line_step
                        painter.fillRect(QRectF(hx0 - pad_h, hy_top - pad_h, max_w + 2 * pad_h, tot_h + 2 * pad_h), _qcol(it.halo_fill, 1.0))

                    for l_idx, (lw, line_items) in enumerate(measured_lines):
                        if not line_items:
                            continue
                        if align_l == "center":
                            cur_x = float(it.x) - 0.5 * lw
                        elif align_l == "right":
                            cur_x = float(it.x) - lw
                        else:
                            cur_x = float(it.x)
                        base_y = float(it.y) + l_idx * line_step
                        for run, qf, adv, y_off, _ in line_items:
                            painter.setFont(qf)
                            painter.setPen(QPen(_qcol(run.color, 1.0)))
                            painter.drawText(QPointF(cur_x, base_y + y_off), str(run.text))
                            cur_x += adv
                    painter.restore()
    finally:
        painter.end()
    return dst.is_file() and dst.stat().st_size > 100


def _render_vector_docs_to_pdf_pure(vdocs: Sequence[VectorDoc], dst: Path) -> Path:
    """Pure-Python zero-dependency multi-page Vector PDF 1.4 fallback when Qt is unavailable."""
    # Object layout:
    # 1: Catalog, 2: Pages, 3..6: Helvetica Type1 fonts, then pairs of (Page, ContentStream) per page
    page_ids: List[int] = []
    objs: List[bytes] = []
    # Reserve placeholders for 1..2
    objs.append(b"")
    objs.append(b"")
    objs.append(b"3 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>\nendobj\n")
    objs.append(b"4 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >>\nendobj\n")
    objs.append(b"5 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Oblique >>\nendobj\n")
    objs.append(b"6 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-BoldOblique >>\nendobj\n")

    next_id = 7
    for vdoc in vdocs:
        stream_bytes = _vdoc_to_pdf_stream(vdoc).encode("latin-1", errors="replace")
        w_pt, h_pt = max(10.0, float(vdoc.width)), max(10.0, float(vdoc.height))
        pg_id = next_id
        st_id = next_id + 1
        next_id += 2
        page_ids.append(pg_id)
        objs.append(
            (
                f"{pg_id} 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {w_pt:.2f} {h_pt:.2f}] "
                f"/Resources << /Font << /F1 3 0 R /F2 4 0 R /F3 5 0 R /F4 6 0 R >> >> /Contents {st_id} 0 R >>\nendobj\n"
            ).encode("ascii")
        )
        objs.append(
            f"{st_id} 0 obj\n<< /Length {len(stream_bytes)} >>\nstream\n".encode("ascii")
            + stream_bytes
            + b"endstream\nendobj\n"
        )

    kids_str = " ".join(f"{pid} 0 R" for pid in page_ids)
    objs[0] = b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n"
    objs[1] = f"2 0 obj\n<< /Type /Pages /Kids [{kids_str}] /Count {len(page_ids)} >>\nendobj\n".encode("ascii")

    buf = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
    offsets: List[int] = [0]
    for obj in objs:
        offsets.append(len(buf))
        buf.extend(obj)
    xref_pos = len(buf)
    buf.extend(f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n".encode("ascii"))
    for off in offsets[1:]:
        buf.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    buf.extend(
        f"trailer\n<< /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
    )

    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_bytes(bytes(buf))
    return dst


def render_vector_docs_to_pdf(
    vdocs: Sequence[VectorDoc],
    out_pdf: Union[str, Path],
    *,
    prefer_qt: bool = True,
) -> Path:
    """Write a true multi-page searchable Vector PDF 1.4 from one or more VectorDocs."""
    if not vdocs:
        raise ValueError("render_vector_docs_to_pdf requires at least one VectorDoc.")
    dst = Path(out_pdf).expanduser().resolve()
    dst.parent.mkdir(parents=True, exist_ok=True)
    if prefer_qt:
        try:
            if _render_vector_docs_to_pdf_qt(vdocs, dst):
                return dst
        except Exception:
            pass
    return _render_vector_docs_to_pdf_pure(vdocs, dst)


def render_vector_doc_to_pdf(vdoc: VectorDoc, out_pdf: Union[str, Path]) -> Path:
    """Write a true searchable Vector PDF 1.4 directly from a VectorDoc."""
    return render_vector_docs_to_pdf([vdoc], out_pdf)


def render_vector_doc_to_eps(vdoc: VectorDoc, out_eps: Union[str, Path]) -> Path:
    """Write a pure self-contained Vector EPS 3.0 (`%!PS-Adobe-3.0 EPSF-3.0`) directly from a VectorDoc."""
    from .render.svg_renderer import _arrow_head_polygons, _estimate_line_width, _estimate_run_width

    w_pt, h_pt = max(10.0, float(vdoc.width)), max(10.0, float(vdoc.height))
    h = float(vdoc.height)

    def fy(y: float) -> float:
        return h - float(y)

    lines: List[str] = [
        "%!PS-Adobe-3.0 EPSF-3.0",
        f"%%BoundingBox: 0 0 {int(math.ceil(w_pt))} {int(math.ceil(h_pt))}",
        f"%%HiResBoundingBox: 0 0 {w_pt:.2f} {h_pt:.2f}",
        "%%Creator: ChemSmith",
        "%%LanguageLevel: 2",
        "%%EndComments",
        "1 setlinecap 1 setlinejoin",
    ]
    if vdoc.bg:
        r, g, b = _hex_to_rgb01(vdoc.bg)
        lines.append(f"{r:.4f} {g:.4f} {b:.4f} setrgbcolor 0 0 {w_pt:.2f} {h_pt:.2f} rectfill")

    def _eps_poly(pts, fill_c=None, stroke_c=None, sw=1.0, closed=True):
        if len(pts) < 2:
            return
        pts_ps = [f"{pts[0][0]:.2f} {fy(pts[0][1]):.2f} moveto"] + [f"{px:.2f} {fy(py):.2f} lineto" for px, py in pts[1:]]
        cl = " closepath" if closed else ""
        if fill_c:
            r, g, b = _hex_to_rgb01(fill_c)
            lines.append(f"gsave {r:.4f} {g:.4f} {b:.4f} setrgbcolor newpath " + " ".join(pts_ps) + f"{cl} fill grestore")
        if stroke_c:
            r, g, b = _hex_to_rgb01(stroke_c)
            lines.append(f"gsave {r:.4f} {g:.4f} {b:.4f} setrgbcolor {sw:.2f} setlinewidth newpath " + " ".join(pts_ps) + f"{cl} stroke grestore")

    for it in vdoc.sorted_items():
        if isinstance(it, VLine):
            r, g, b = _hex_to_rgb01(it.stroke)
            dash = f"[{it.dash[0]:.2f} {it.dash[1]:.2f}] 0 setdash" if it.dash else "[] 0 setdash"
            lines.append(
                f"gsave {r:.4f} {g:.4f} {b:.4f} setrgbcolor {it.width:.2f} setlinewidth {dash} "
                f"newpath {it.x1:.2f} {fy(it.y1):.2f} moveto {it.x2:.2f} {fy(it.y2):.2f} lineto stroke grestore"
            )
        elif isinstance(it, VRect):
            x, y_top = min(it.x1, it.x2), min(it.y1, it.y2)
            rw, rh = abs(it.x2 - it.x1), abs(it.y2 - it.y1)
            y_ps = h - (y_top + rh)
            sw = float(getattr(it, "stroke_width", getattr(it, "width", 1.0)) or 1.0)
            if it.fill:
                r, g, b = _hex_to_rgb01(it.fill)
                lines.append(f"gsave {r:.4f} {g:.4f} {b:.4f} setrgbcolor {x:.2f} {y_ps:.2f} {rw:.2f} {rh:.2f} rectfill grestore")
            if it.stroke:
                r, g, b = _hex_to_rgb01(it.stroke)
                lines.append(f"gsave {r:.4f} {g:.4f} {b:.4f} setrgbcolor {sw:.2f} setlinewidth {x:.2f} {y_ps:.2f} {rw:.2f} {rh:.2f} rectstroke grestore")
        elif isinstance(it, VPolygon) and len(it.points) >= 2:
            sw = float(getattr(it, "stroke_width", getattr(it, "width", 1.0)) or 1.0)
            _eps_poly(it.points, fill_c=it.fill if it.closed else None, stroke_c=it.stroke, sw=sw, closed=bool(it.closed))
        elif isinstance(it, VArrow):
            dx, dy = it.x2 - it.x1, it.y2 - it.y1
            L = math.hypot(dx, dy)
            if L > 1e-4:
                ux, uy = dx / L, dy / L
                r, g, b = _hex_to_rgb01(it.stroke)
                hcr_a = float(getattr(it, "head_center_ratio", 0.72) or 0.72)
                has_tail = (it.tail_style or "").strip().lower() not in ("", "none", "unspecified")
                has_head = (it.head_style or "").strip().lower() not in ("", "none", "unspecified")
                trim_f = min(0.85, max(0.32, hcr_a * 0.90))
                s_x1 = it.x1 + (ux * it.head_size * trim_f if has_tail else 0.0)
                s_y1 = it.y1 + (uy * it.head_size * trim_f if has_tail else 0.0)
                s_x2 = it.x2 - (ux * it.head_size * trim_f if has_head else 0.0)
                s_y2 = it.y2 - (uy * it.head_size * trim_f if has_head else 0.0)
                dash = f"[{it.dash[0]:.2f} {it.dash[1]:.2f}] 0 setdash" if it.dash else "[] 0 setdash"
                lines.append(
                    f"gsave {r:.4f} {g:.4f} {b:.4f} setrgbcolor {it.width:.2f} setlinewidth {dash} "
                    f"newpath {s_x1:.2f} {fy(s_y1):.2f} moveto {s_x2:.2f} {fy(s_y2):.2f} lineto stroke grestore"
                )
                for poly in _arrow_head_polygons(it.x1, it.y1, it.x2, it.y2, it.head_style, it.head_size, it.head_width, hcr_a):
                    _eps_poly(poly, fill_c=it.stroke, closed=True)
                for poly in _arrow_head_polygons(it.x2, it.y2, it.x1, it.y1, it.tail_style, it.head_size, it.head_width, hcr_a):
                    _eps_poly(poly, fill_c=it.stroke, closed=True)
        elif isinstance(it, VArc) and len(getattr(it, "points", ()) or ()) >= 2:
            pts = list(it.points)
            _eps_poly(pts, stroke_c=it.stroke, sw=it.width, closed=False)
            if it.head_style:
                hcr_arc = float(getattr(it, "head_center_ratio", 0.72) or 0.72)
                for poly in _arrow_head_polygons(pts[-2][0], pts[-2][1], pts[-1][0], pts[-1][1], it.head_style, it.head_size, it.head_width, hcr_arc):
                    _eps_poly(poly, fill_c=it.stroke, closed=True)
        elif isinstance(it, VBracket):
            dx, dy = it.x2 - it.x1, it.y2 - it.y1
            L = math.hypot(dx, dy)
            if L > 1e-4:
                ux, uy = dx / L, dy / L
                nx, ny = -uy, ux
                _eps_poly(
                    [(it.x1 + nx * it.lip, it.y1 + ny * it.lip), (it.x1, it.y1), (it.x2, it.y2), (it.x2 + nx * it.lip, it.y2 + ny * it.lip)],
                    stroke_c=it.stroke,
                    sw=it.width,
                    closed=False,
                )
        elif isinstance(it, VText):
            lines_t = getattr(it, "lines", ()) or ()
            if not lines_t:
                continue
            max_sz = max((float(r.size or 10.0) for ln in lines_t for r in ln), default=10.0)
            lh_mult = float(getattr(it, "line_height", 1.2) or 1.2)
            line_step = max_sz * lh_mult if lh_mult < 4.0 else lh_mult
            align_l = str(getattr(it, "align", "left") or "left").strip().lower()
            for l_idx, line_runs in enumerate(lines_t):
                if not line_runs:
                    continue
                line_w = _estimate_line_width(line_runs)
                if align_l == "center":
                    cur_x = float(it.x) - 0.5 * line_w
                elif align_l == "right":
                    cur_x = float(it.x) - line_w
                else:
                    cur_x = float(it.x)
                base_y = fy(float(it.y) + l_idx * line_step)
                for run in line_runs:
                    txt = str(run.text or "")
                    if not txt:
                        continue
                    r, g, b = _hex_to_rgb01(run.color)
                    base_sz = max(4.0, float(run.size or 10.0))
                    sz = base_sz
                    y_off = 0.0
                    if run.script == "super":
                        sz = base_sz * 0.72
                        y_off = base_sz * 0.34
                    elif run.script == "sub":
                        sz = base_sz * 0.72
                        y_off = -base_sz * 0.22
                    if run.bold and run.italic:
                        fname = "/Helvetica-BoldOblique"
                    elif run.bold:
                        fname = "/Helvetica-Bold"
                    elif run.italic:
                        fname = "/Helvetica-Oblique"
                    else:
                        fname = "/Helvetica"
                    lines.append(
                        f"gsave {r:.4f} {g:.4f} {b:.4f} setrgbcolor {fname} findfont {sz:.2f} scalefont setfont "
                        f"{cur_x:.2f} {base_y + y_off:.2f} moveto ({_ps_escape(txt)}) show grestore"
                    )
                    cur_x += _estimate_run_width(run)

    lines.append("showpage")
    lines.append("%%EOF")
    dst = Path(out_eps).expanduser().resolve()
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text("\n".join(lines) + "\n", encoding="latin-1", errors="replace")
    return dst


def render_vector_doc_to_tiff600(
    vdoc: VectorDoc,
    out_tiff: Union[str, Path],
    *,
    dpi: int = 600,
    column_width_mm: Optional[float] = None,
) -> Path:
    """Render a 600 dpi lossless LZW-compressed TIFF ready for ACS/RSC/Nature/Angewandte journal submission."""
    target_dpi = max(300, int(dpi))
    if column_width_mm is not None:
        width_px = max(600, int(round((float(column_width_mm) / 25.4) * target_dpi)))
    else:
        # Derive exact pixel width from VectorDoc points (72 pt = 1 inch) at 600 dpi
        width_px = max(800, min(6400, int(round((float(vdoc.width) / 72.0) * target_dpi))))

    with tempfile.NamedTemporaryFile(suffix=".png", delete=False) as tf:
        tmp_png = Path(tf.name)
    try:
        render_png(vdoc, tmp_png, width_px=width_px, pad_px=16, dpi=target_dpi)
        img = Image.open(tmp_png).convert("RGB")
        dst = Path(out_tiff).expanduser().resolve()
        dst.parent.mkdir(parents=True, exist_ok=True)
        img.save(dst, format="TIFF", compression="tiff_lzw", dpi=(target_dpi, target_dpi))
        return dst
    finally:
        tmp_png.unlink(missing_ok=True)


def export_publication_formats(
    wb: Canvas,
    out_base: Union[str, Path],
    *,
    formats: Sequence[str] = ("tiff", "pdf", "eps"),
    dpi: int = 600,
    column_width_mm: Optional[float] = None,
) -> Dict[str, Any]:
    """Export a live Canvas directly into journal-ready 600 dpi TIFF, Vector PDF, and/or Vector EPS."""
    out_xml = wb.to_cdxml_text()
    xml_txt = out_xml[0] if isinstance(out_xml, tuple) else str(out_xml)
    vdoc = cdxml_text_to_vector_doc(xml_txt, pad=12.0)

    base = Path(out_base).expanduser().resolve()
    fmts = {str(f).strip().lower().lstrip(".") for f in formats}
    emitted: Dict[str, str] = {}

    if "tiff" in fmts or "tif" in fmts:
        p = render_vector_doc_to_tiff600(vdoc, base.with_suffix(".tiff"), dpi=dpi, column_width_mm=column_width_mm)
        emitted["tiff"] = str(p)
    if "pdf" in fmts:
        p = render_vector_doc_to_pdf(vdoc, base.with_suffix(".pdf"))
        emitted["pdf"] = str(p)
    if "eps" in fmts:
        p = render_vector_doc_to_eps(vdoc, base.with_suffix(".eps"))
        emitted["eps"] = str(p)
    if "svg" in fmts:
        from .render.svg_renderer import render_svg_text

        p = base.with_suffix(".svg")
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(render_svg_text(vdoc), encoding="utf-8")
        emitted["svg"] = str(p)
    if "png" in fmts:
        from .render.png_renderer import render_png

        p = base.with_suffix(".png")
        p.parent.mkdir(parents=True, exist_ok=True)
        px_w = max(800, int(round((float(column_width_mm) / 25.4) * float(dpi)))) if column_width_mm else max(1200, int(round(max(vdoc.width, 60.0) * float(dpi) / 72.0)))
        render_png(vdoc, p, width_px=min(px_w, 4800))
        emitted["png"] = str(p)
    if "cdxml" in fmts:
        p = base.with_suffix(".cdxml")
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(xml_txt, encoding="utf-8")
        emitted["cdxml"] = str(p)
    if "cdx" in fmts:
        from .io.normalizer import cdxml_to_cdx

        p = base.with_suffix(".cdx")
        p.parent.mkdir(parents=True, exist_ok=True)
        cdxml_tmp = base.with_suffix(".cdxml")
        had_cdxml = cdxml_tmp.is_file()
        if not had_cdxml:
            cdxml_tmp.write_text(xml_txt, encoding="utf-8")
        try:
            cdxml_to_cdx(cdxml_tmp, p)
        finally:
            if not had_cdxml and "cdxml" not in fmts:
                cdxml_tmp.unlink(missing_ok=True)
        emitted["cdx"] = str(p)

    return {"ok": True, "dpi": dpi, "files": emitted}
