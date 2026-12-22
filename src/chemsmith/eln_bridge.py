"""ChemSmith Pro v0.9.0 Core 3: ELN Reverse Bridge (Lab Notes -> Reaction Scheme + Audit + Stoich Table + JACS/OL Experimental SI Draft).

Closes the full lab-notebook loop:
Given structured or dictated reaction details (reactants, products, reagents/catalysts, solvent,
temperature, time, limiting scale in mmol, actual isolated yield in mg or %, physical appearance),
`build_eln_record`:
1. Draws a clean, baseline-aligned reaction scheme on the live Canvas (`cleanup_reaction`).
2. Audits atom-by-atom mass balance & atom economy (`audit_reaction_balance`).
3. Computes exact reagent masses/volumes & isolated yield (`generate_reaction_stoich_table`),
   optionally placing the live editable stoichiometry table right beneath the scheme.
4. Generates a deterministic, zero-hallucination JACS / Organic Letters English Experimental
   Section draft pre-filled with exact mg, mmol, equiv, yield %, formula, 4-decimal HRMS Calcd,
   and Anal. Calcd characterization text!
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .chem_grounding import ground_molecule_facts
from .chem_name import name_to_structure
from .publishing import generate_reaction_stoich_table
from .reaction_audit import audit_reaction_balance
from .reaction_workflow import _unique_name, cleanup_reaction
from .top_journal_primitives import make_vector_text, register_canvas_item
from .workbench.canvas import Canvas
from .workbench.mol import Mol, _DEFAULT_BL

__all__ = [
    "build_eln_record",
]


def _resolve_smiles(spec: Union[str, Dict[str, Any]]) -> Tuple[str, str, Optional[float]]:
    if isinstance(spec, dict):
        raw = str(spec.get("smiles") or spec.get("name") or spec.get("structure") or "").strip()
        lbl = str(spec.get("label") or spec.get("name") or "").strip()
        eq = float(spec["equiv"]) if spec.get("equiv") is not None else None
    else:
        raw = str(spec or "").strip()
        lbl = ""
        eq = None
    smi = raw
    try:
        nres = name_to_structure(raw, allow_online=False)
        if nres.get("ok") and nres.get("smiles"):
            smi = str(nres["smiles"])
            if not lbl:
                lbl = raw
    except Exception:
        pass
    return smi, lbl, eq


def build_eln_record(
    wb: Canvas,
    *,
    reactants: Sequence[Union[str, Dict[str, Any]]],
    products: Sequence[Union[str, Dict[str, Any]]],
    reagents: Optional[Sequence[str]] = None,
    solvent: str = "THF (0.1 M)",
    temp: str = "r.t.",
    time_str: str = "12 h",
    scale_mmol: float = 0.5,
    yield_pct: Optional[float] = None,
    yield_mg: Optional[float] = None,
    appearance: str = "white solid",
    compound_id: str = "2a",
    journal_style: str = "jacs",
    place_stoich_table: bool = True,
) -> Dict[str, Any]:
    """One-shot ELN workflow: draw scheme + align + mass-balance audit + stoich table + JACS/OL SI draft."""
    if not reactants or not products:
        raise ValueError("build_eln_record requires at least one reactant and one product.")

    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    lsz = float(wb.label_size or 11.0)

    r_names: List[str] = []
    r_labels: List[str] = []
    r_equivs: List[float] = []
    r_handles: List[Any] = []
    cur_x = 0.0

    for idx, rspec in enumerate(reactants):
        smi, lbl, eq_v = _resolve_smiles(rspec)
        m = Mol.stamp(smi, bond_length=bl, label_size=lsz)
        rname = _unique_name(wb, f"eln_sm{idx + 1}")
        h = wb.place(m, x=cur_x, align_y=0.0, name=rname)
        r_names.append(rname)
        r_labels.append(lbl or f"1{chr(ord('a') + idx)}")
        r_equivs.append(float(eq_v) if eq_v is not None else 1.0)
        r_handles.append(h)
        cur_x = float(h.bbox[2]) + 1.8 * bl
        if idx < len(reactants) - 1:
            plus_t = make_vector_text("+", cur_x - 0.9 * bl, 0.0, size=lsz * 1.1, bold=True)
            plus_t.name = _unique_name(wb, f"eln_plus_{idx + 1}")
            register_canvas_item(wb, plus_t)

    # Place products to the right with clean space for reaction arrow
    arr_start_x = cur_x + 0.3 * bl
    prod_x = arr_start_x + 5.2 * bl
    p_names: List[str] = []
    p_handles: List[Any] = []
    for idx, pspec in enumerate(products):
        smi, lbl, _eq = _resolve_smiles(pspec)
        if idx == 0 and isinstance(pspec, dict):
            if yield_pct is None and pspec.get("yield_pct") is not None:
                yield_pct = float(pspec["yield_pct"])
            if yield_mg is None and pspec.get("yield_mg") is not None:
                yield_mg = float(pspec["yield_mg"])
        m = Mol.stamp(smi, bond_length=bl, label_size=lsz)
        pname = _unique_name(wb, f"eln_prod{idx + 1}")
        h = wb.place(m, x=prod_x, align_y=0.0, name=pname)
        p_names.append(pname)
        p_handles.append(h)
        prod_x = float(h.bbox[2]) + 1.8 * bl

    def _fmt_reagent_entry(item_r: Any) -> str:
        if isinstance(item_r, dict):
            rn = str(item_r.get("name") or item_r.get("reagent") or "").strip()
            if not rn:
                return ""
            if item_r.get("mol_pct") is not None:
                mp = float(item_r["mol_pct"])
                return f"{rn} ({mp:g} mol %)"
            if item_r.get("equiv") is not None:
                eq_r = float(item_r["equiv"])
                return f"{rn} ({eq_r:g} equiv)"
            if item_r.get("vol_ml") is not None or item_r.get("volume_ml") is not None:
                vm = float(item_r.get("volume_ml") if item_r.get("volume_ml") is not None else item_r.get("vol_ml"))
                return f"{rn} ({vm:g} mL)"
            return rn
        return str(item_r or "").strip()

    above_txt = ", ".join(s for s in (_fmt_reagent_entry(x) for x in (reagents or ())) if s) or "conditions"
    below_parts = [p for p in (str(solvent or "").strip(), str(temp or "").strip(), str(time_str or "").strip()) if p]
    below_txt = ", ".join(below_parts)
    wb.arrow(r_handles[-1], p_handles[0], above=above_txt, below=below_txt, name=_unique_name(wb, "eln_arr"))

    # Align & polish entire reaction row
    try:
        cleanup_reaction(wb)
    except Exception:
        pass

    # Deterministic chemical grounding on reactants & primary product
    primary_prod = p_names[0]
    prod_facts = ground_molecule_facts(wb, primary_prod)
    sm_facts = [ground_molecule_facts(wb, rn) for rn in r_names]

    # Mass balance audit & stoichiometry table (propagating exact reactant equivs!)
    balance = audit_reaction_balance(wb, reactant_names=r_names, product_names=p_names)
    eq_ov = {rn: eq_v for rn, eq_v in zip(r_names, r_equivs)}
    stoich = generate_reaction_stoich_table(
        wb,
        limiting_mmol=float(scale_mmol),
        equiv_overrides=eq_ov,
        expected_yield_pct=float(yield_pct) if yield_pct is not None else 100.0,
        actual_yield_mg=float(yield_mg) if yield_mg is not None else None,
        place_on_canvas=bool(place_stoich_table),
    )

    # Resolve isolated yield mg <-> % accurately using deterministic product MW
    prod_mw = float(prod_facts.get("molecular_weight") or 0.0)
    theo_mg = round(float(scale_mmol) * prod_mw, 1) if prod_mw > 0 else 0.0
    eff_yield_mg = float(yield_mg) if yield_mg is not None else (round(theo_mg * float(yield_pct) / 100.0, 1) if (yield_pct is not None and theo_mg > 0) else None)
    eff_yield_pct = float(yield_pct) if yield_pct is not None else (round((float(yield_mg) / theo_mg) * 100.0, 1) if (yield_mg is not None and theo_mg > 0) else None)

    # Caption product ID & yield directly below product on canvas
    p_bb = p_handles[0].bbox
    cap_txt = f"{compound_id}" + (f" ({eff_yield_pct:.0f}%)" if eff_yield_pct is not None else "")
    cap_it = make_vector_text(cap_txt, 0.5 * (p_bb[0] + p_bb[2]), p_bb[3] + 0.55 * bl, size=lsz * 0.92, bold=True)
    cap_it.name = _unique_name(wb, f"{primary_prod}_cap")
    register_canvas_item(wb, cap_it)

    # Compose deterministic JACS / Organic Letters English Experimental Section draft
    sm_phrases: List[str] = []
    for idx, sf in enumerate(sm_facts):
        mw_i = float(sf.get("molecular_weight") or 0.0)
        eq_i = r_equivs[idx] if idx < len(r_equivs) else 1.0
        mmol_i = float(scale_mmol) * eq_i
        mg_i = round(mmol_i * mw_i, 1) if mw_i > 0 else 0.0
        nm_i = r_labels[idx] if (idx < len(r_labels) and r_labels[idx] and not r_labels[idx].startswith("1")) else (sf.get("iupac_or_common_name") or r_labels[idx])
        sm_phrases.append(f"{nm_i} ({mg_i:.1f} mg, {mmol_i:.2f} mmol, {eq_i:g} equiv)")
    reag_phrase = f", {above_txt}," if above_txt and above_txt != "conditions" else ""
    yield_phrase = ""
    if eff_yield_mg is not None and eff_yield_pct is not None:
        yield_phrase = f" to afford {compound_id} ({eff_yield_mg:.1f} mg, {eff_yield_pct:.0f}% yield) as a {appearance}."
    elif eff_yield_pct is not None:
        yield_phrase = f" to afford {compound_id} ({eff_yield_pct:.0f}% yield) as a {appearance}."
    else:
        yield_phrase = f" to afford {compound_id} as a {appearance}."

    hr = prod_facts.get("hrms") or {}
    hrms_line = (
        f"HRMS (ESI) m/z: {hr.get('primary_adduct', '[M+H]+')} Calcd for {prod_facts.get('formula', '')} "
        f"{hr.get('primary_calcd_mz', 0.0):.4f}; Found [TBD]."
    )
    si_en = (
        f"Preparation of {compound_id}: To an oven-dried Schlenk tube equipped with a magnetic stir bar were added "
        f"{' and '.join(sm_phrases)}{reag_phrase} and {solvent}. "
        f"The resulting mixture was stirred at {temp} for {time_str}. "
        f"Upon completion, the reaction mixture was purified by silica gel flash column chromatography{yield_phrase}\n"
        f"{hrms_line}\n"
        f"{prod_facts.get('elemental_analysis_si', '')}"
    ).strip()

    return {
        "ok": True,
        "reactants": r_names,
        "products": p_names,
        "compound_id": compound_id,
        "scale_mmol": float(scale_mmol),
        "theoretical_yield_mg": theo_mg,
        "isolated_yield_mg": eff_yield_mg,
        "isolated_yield_pct": eff_yield_pct,
        "reaction_audit": balance,
        "stoich_table": stoich,
        "product_facts": prod_facts,
        "si_experimental_en": si_en,
        "journal_style": journal_style,
    }
