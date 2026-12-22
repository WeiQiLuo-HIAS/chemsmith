"""ChemSmith Pro v0.8.8 Core 2: Reaction Mass-Balance, Atom Economy & Byproduct Inference Auditor.

Agent-First Quality Gate (catches missing carbons, wrong halogens, and unstated byproducts automatically):
- Reads reactants (left of arrow) and products (right of arrow) directly from a live Canvas (auto-expanding
  ALL built-in and personal custom abbreviations like `STol` and `ABz`!).
- Computes exact per-element balance (`reactant_counts - product_counts`).
- Infers likely small-molecule byproducts or missing co-reactants (`H2O`, `HBr`, `HCl`, `HI`, `CO2`, `N2`,
  `MeOH`, `EtOH`, `AcOH`, `H2`, `O2`, `NH3`, `B(OH)2Br`, `B(OH)3`, etc.).
- Computes green-chemistry Atom Economy (AE %) and mass delta.
"""

from __future__ import annotations

from collections import Counter
from typing import Any, Dict, List, Optional, Sequence, Tuple

from rdkit import Chem
from rdkit.Chem import Descriptors

from .surgical import _build_expanded_rdkit_from_mol, _get_mol_item
from .workbench.canvas import Canvas

__all__ = [
    "audit_reaction_balance",
]

# Common organic reaction small-molecule byproducts / reagents mapped by exact element counters
_KNOWN_SPECIES: Tuple[Tuple[str, Dict[str, int]], ...] = (
    ("H2O", {"H": 2, "O": 1}),
    ("HBr", {"H": 1, "Br": 1}),
    ("HCl", {"H": 1, "Cl": 1}),
    ("HI", {"H": 1, "I": 1}),
    ("HF", {"H": 1, "F": 1}),
    ("CO2", {"C": 1, "O": 2}),
    ("CO", {"C": 1, "O": 1}),
    ("N2", {"N": 2}),
    ("H2", {"H": 2}),
    ("O2", {"O": 2}),
    ("NH3", {"N": 1, "H": 3}),
    ("MeOH", {"C": 1, "H": 4, "O": 1}),
    ("EtOH", {"C": 2, "H": 6, "O": 1}),
    ("AcOH", {"C": 2, "H": 4, "O": 2}),
    ("SO2", {"S": 1, "O": 2}),
    ("H2S", {"H": 2, "S": 1}),
    ("B(OH)2Br", {"B": 1, "O": 2, "H": 2, "Br": 1}),
    ("B(OH)2Cl", {"B": 1, "O": 2, "H": 2, "Cl": 1}),
    ("B(OH)3", {"B": 1, "O": 3, "H": 3}),
    ("Ph3PO", {"C": 18, "H": 15, "O": 1, "P": 1}),
)


def _count_elements(rmol: Chem.Mol) -> Tuple[Counter, float]:
    mh = Chem.AddHs(rmol)
    cnt: Counter = Counter()
    for a in mh.GetAtoms():
        if a.GetAtomicNum() > 0:
            cnt[a.GetSymbol()] += 1
    return cnt, float(Descriptors.MolWt(rmol))


def _format_formula(cnt: Dict[str, int]) -> str:
    pos = {k: v for k, v in cnt.items() if v > 0}
    if not pos:
        return ""
    ordered = []
    if "C" in pos:
        ordered.append("C")
        if "H" in pos:
            ordered.append("H")
    for k in sorted(pos.keys()):
        if k not in ordered:
            ordered.append(k)
    return "".join(f"{k}{pos[k] if pos[k] > 1 else ''}" for k in ordered)


def _match_known_species(delta_pos: Dict[str, int]) -> List[str]:
    """Identify whether a positive atom excess/deficit matches 1 or 2 common small molecules."""
    if not delta_pos:
        return []
    for name, spec in _KNOWN_SPECIES:
        if spec == delta_pos:
            return [name]
    # Try pairwise combination (e.g., H2O + HCl, or CO2 + H2O)
    for i in range(len(_KNOWN_SPECIES)):
        n1, s1 = _KNOWN_SPECIES[i]
        for j in range(i, len(_KNOWN_SPECIES)):
            n2, s2 = _KNOWN_SPECIES[j]
            comb = Counter(s1) + Counter(s2)
            if dict(comb) == delta_pos:
                return [n1, n2] if n1 != n2 else [f"2 {n1}"]
    return []


def audit_reaction_balance(
    wb: Canvas,
    *,
    reactant_names: Optional[Sequence[str]] = None,
    product_names: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Audit atom-by-atom mass balance, atom economy (%), and likely unstated byproducts on a live reaction Canvas."""
    mols = [it for it in wb._items if it.kind == "mol"]
    arrows = [it for it in wb._items if it.kind == "arrow"]
    if not mols:
        raise ValueError("Canvas has no molecules to audit reaction balance.")

    if reactant_names is not None or product_names is not None:
        r_items = [_get_mol_item(wb, n)[0] for n in (reactant_names or ())]
        p_items = [_get_mol_item(wb, n)[0] for n in (product_names or ())]
    else:
        split_x = None
        if arrows:
            ab = arrows[0].bbox()
            split_x = 0.5 * (ab[0] + ab[2])
        r_items, p_items = [], []
        for m_it in sorted(mols, key=lambda x: x.bbox()[0]):
            cx = 0.5 * (m_it.bbox()[0] + m_it.bbox()[2])
            if split_x is not None and cx > split_x:
                p_items.append(m_it)
            else:
                r_items.append(m_it)
        if not r_items or not p_items:
            r_items = mols[:-1] if len(mols) >= 2 else mols
            p_items = mols[-1:] if len(mols) >= 2 else []

    if not r_items or not p_items:
        raise ValueError("Need at least one reactant and one product to audit reaction balance.")

    r_total: Counter = Counter()
    p_total: Counter = Counter()
    r_mw = 0.0
    p_mw = 0.0
    r_details: List[Dict[str, Any]] = []
    p_details: List[Dict[str, Any]] = []

    for it in r_items:
        rm = _build_expanded_rdkit_from_mol(it.mol)
        if rm is None:
            continue
        cnt, mw = _count_elements(rm)
        r_total.update(cnt)
        r_mw += mw
        r_details.append({"name": it.name, "formula": _format_formula(cnt), "mw": round(mw, 2)})

    for it in p_items:
        rm = _build_expanded_rdkit_from_mol(it.mol)
        if rm is None:
            continue
        cnt, mw = _count_elements(rm)
        p_total.update(cnt)
        p_mw += mw
        p_details.append({"name": it.name, "formula": _format_formula(cnt), "mw": round(mw, 2)})

    all_elems = sorted(set(r_total.keys()) | set(p_total.keys()))
    delta: Dict[str, int] = {}
    excess_on_reactant: Dict[str, int] = {}
    missing_from_reactant: Dict[str, int] = {}

    for el in all_elems:
        diff = int(r_total.get(el, 0)) - int(p_total.get(el, 0))
        if diff != 0:
            delta[el] = diff
            if diff > 0:
                excess_on_reactant[el] = diff
            else:
                missing_from_reactant[el] = -diff

    balanced = len(delta) == 0
    inferred_byproducts = _match_known_species(excess_on_reactant) if (excess_on_reactant and not missing_from_reactant) else []
    inferred_missing_reagents = _match_known_species(missing_from_reactant) if (missing_from_reactant and not excess_on_reactant) else []

    atom_economy_pct = round((p_mw / r_mw) * 100.0, 2) if r_mw > 0.0 else None

    if balanced:
        summary = f"反应完全满足质量守恒（原子经济性 AE = {atom_economy_pct}%）。"
    elif inferred_byproducts:
        summary = f"产物侧少计了小分子副产物：{' + '.join(inferred_byproducts)}（按当前原料计 AE = {atom_economy_pct}%）。"
    elif inferred_missing_reagents:
        summary = f"原料侧可能漏画了共反应试剂：{' + '.join(inferred_missing_reagents)}。"
    else:
        ex_f = _format_formula(excess_on_reactant)
        mi_f = _format_formula(missing_from_reactant)
        parts = []
        if ex_f:
            parts.append(f"原料侧多出 {ex_f}")
        if mi_f:
            parts.append(f"产物侧多出 {mi_f}")
        summary = "反应两侧元素尚未配平：" + "，".join(parts) + "。"

    return {
        "ok": True,
        "balanced": balanced,
        "reactants": r_details,
        "products": p_details,
        "reactant_formula_sum": _format_formula(r_total),
        "product_formula_sum": _format_formula(p_total),
        "reactant_mw_sum": round(r_mw, 2),
        "product_mw_sum": round(p_mw, 2),
        "mw_delta": round(r_mw - p_mw, 2),
        "atom_economy_pct": atom_economy_pct,
        "element_delta": delta,
        "inferred_byproducts": inferred_byproducts,
        "inferred_missing_reagents": inferred_missing_reagents,
        "summary": summary,
    }
