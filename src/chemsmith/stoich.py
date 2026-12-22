"""Pure-local deterministic RDKit stoichiometry and yield calculator."""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

VALID_ROLES = frozenset({
    "reactant",
    "limiting",
    "reagent",
    "catalyst",
    "solvent",
    "product",
})

# Monoisotopic HRMS adduct mass shifts (Da), accounting for electron mass (0.00054858 Da)
_ELECTRON_MASS = 0.00054858
_HRMS_ADDUCT_SHIFTS: Tuple[Tuple[str, float], ...] = (
    ("[M+H]+", 1.007825032 - _ELECTRON_MASS),
    ("[M+Na]+", 22.98976928 - _ELECTRON_MASS),
    ("[M+NH4]+", 14.003074005 + 4.0 * 1.007825032 - _ELECTRON_MASS),
    ("[M-H]-", -(1.007825032 - _ELECTRON_MASS)),
    ("[M+Cl]-", 34.96885268 + _ELECTRON_MASS),
)


def _compute_hrms_ions(exact_mass_raw: float) -> Dict[str, float]:
    """Return standard ESI/HRMS calculated adduct m/z values rounded to 4 decimal places."""
    return {
        adduct: round(exact_mass_raw + shift, 4)
        for adduct, shift in _HRMS_ADDUCT_SHIFTS
    }


def _to_pos_float(val: Any, field: str, idx: int, name: str, *, allow_zero: bool = False) -> Tuple[Optional[float], Optional[str]]:
    if val is None or val == "":
        return None, None
    if isinstance(val, bool):
        return None, f"Entry #{idx} ({name}): '{field}' must be numeric, got bool."
    try:
        num = float(val)
    except (TypeError, ValueError):
        return None, f"Entry #{idx} ({name}): '{field}' must be numeric, got {val!r}."
    if not math.isfinite(num):
        return None, f"Entry #{idx} ({name}): '{field}' must be finite."
    if allow_zero:
        if num < 0:
            return None, f"Entry #{idx} ({name}): '{field}' must be >= 0, got {num}."
    elif num <= 0:
        return None, f"Entry #{idx} ({name}): '{field}' must be > 0, got {num}."
    return num, None


def _resolve_mol_props(
    entry: Dict[str, Any],
    idx: int,
    name: str,
) -> Tuple[Optional[Dict[str, Any]], Optional[str]]:
    raw_smiles = entry.get("smiles")
    smiles_str = str(raw_smiles).strip() if raw_smiles is not None else ""
    mw_override, err = _to_pos_float(entry.get("mw"), "mw", idx, name)
    if err:
        return None, err

    if smiles_str:
        mol = Chem.MolFromSmiles(smiles_str)
        if mol is None:
            return None, f"Entry #{idx} ({name}): invalid SMILES {smiles_str!r}."
        has_dummy = any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms())
        if has_dummy and mw_override is None:
            return None, (
                f"Entry #{idx} ({name}): SMILES {smiles_str!r} contains dummy atom '*'; "
                "provide a closed-shell SMILES or numeric 'mw' override."
            )
        formula = rdMolDescriptors.CalcMolFormula(mol)
        calc_mw = round(float(Descriptors.MolWt(mol)), 2)
        exact_mass_raw = float(rdMolDescriptors.CalcExactMolWt(mol))
        exact_mass = round(exact_mass_raw, 4)
        hrms = _compute_hrms_ions(exact_mass_raw) if (not has_dummy and exact_mass_raw > 0.0) else None
        canon_smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
        mw_final = round(mw_override, 2) if mw_override is not None else calc_mw
        return {
            "smiles": canon_smiles,
            "formula": formula,
            "mw": mw_final,
            "exact_mass": exact_mass,
            "hrms": hrms,
        }, None

    if mw_override is not None:
        return {
            "smiles": None,
            "formula": str(entry.get("formula") or "").strip(),
            "mw": round(mw_override, 2),
            "exact_mass": None,
            "hrms": None,
        }, None

    return None, (
        f"Entry #{idx} ({name}): must supply either a valid 'smiles' string or a numeric 'mw' override."
    )


def _explicit_mmol(
    mmol_in: Optional[float],
    mass_mg_in: Optional[float],
    vol_ml_in: Optional[float],
    density: Optional[float],
    molarity: Optional[float],
    mw: Optional[float],
    purity: float,
) -> Optional[float]:
    if mmol_in is not None:
        return mmol_in
    if mass_mg_in is not None and mw is not None and mw > 0:
        return (mass_mg_in * purity) / mw
    if vol_ml_in is not None:
        if density is not None and mw is not None and mw > 0:
            return (vol_ml_in * density * 1000.0 * purity) / mw
        if molarity is not None:
            return vol_ml_in * molarity
    return None


def _fmt_num(val: Optional[float], decimals: int = 2) -> str:
    if val is None:
        return "-"
    txt = f"{val:.{decimals}f}"
    if "." in txt:
        txt = txt.rstrip("0").rstrip(".")
    return txt


def _build_markdown_table(rows: Sequence[Dict[str, Any]]) -> str:
    header = "| Name | Role | Formula | MW (g/mol) | Equiv | mmol | Mass (mg) | Vol (mL) | Notes / Yield |"
    sep = "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |"
    lines = [header, sep]
    for r in rows:
        name_safe = str(r.get("name") or "-").replace("|", "/")
        role = str(r.get("role") or "-")
        formula = str(r.get("formula") or "-")
        mw_s = _fmt_num(r.get("mw"), 2)
        equiv_s = _fmt_num(r.get("equiv"), 3) if r.get("role") != "solvent" else (
            f"{_fmt_num(r.get('molarity_m'), 3)} M" if r.get("molarity_m") is not None else "-"
        )
        if r.get("role") == "product":
            mmol_s = _fmt_num(r.get("theoretical_mmol"), 4)
            mass_s = _fmt_num(r.get("theoretical_mg"), 2)
            vol_s = "-"
            notes_parts: List[str] = [f"theor. {mass_s} mg"]
            if r.get("actual_mass_mg") is not None:
                notes_parts.append(f"actual {_fmt_num(r.get('actual_mass_mg'), 2)} mg")
            if r.get("yield_pct") is not None:
                notes_parts.append(f"yield {_fmt_num(r.get('yield_pct'), 1)}%")
            notes = "; ".join(notes_parts)
        else:
            mmol_s = _fmt_num(r.get("mmol"), 4)
            mass_s = _fmt_num(r.get("mass_mg"), 2)
            vol_s = _fmt_num(r.get("volume_ml"), 4)
            notes_parts = []
            if r.get("mol_pct") is not None:
                notes_parts.append(f"{_fmt_num(r.get('mol_pct'), 2)} mol%")
            if r.get("purity", 1.0) < 1.0:
                notes_parts.append(f"purity {_fmt_num(r['purity'] * 100.0, 1)}%")
            if r.get("volume_ul") is not None:
                notes_parts.append(f"{_fmt_num(r.get('volume_ul'), 1)} uL")
            notes = "; ".join(notes_parts) if notes_parts else "-"
        lines.append(
            f"| {name_safe} | {role} | {formula} | {mw_s} | {equiv_s} | {mmol_s} | {mass_s} | {vol_s} | {notes} |"
        )
    return "\n".join(lines)


def compute_stoichiometry(
    entries: Sequence[Dict[str, Any]],
    target_scale_mmol: Optional[float] = None,
) -> Dict[str, Any]:
    """Compute deterministic reaction stoichiometry, reagent masses/volumes, and yields via RDKit."""
    if not isinstance(entries, (list, tuple)) or not entries:
        return {"ok": False, "error": "'entries' must be a non-empty list of component dicts."}

    target_scale: Optional[float] = None
    if target_scale_mmol is not None:
        target_scale, err = _to_pos_float(target_scale_mmol, "target_scale_mmol", 0, "scale")
        if err:
            return {"ok": False, "error": err}

    parsed: List[Dict[str, Any]] = []
    for idx, raw in enumerate(entries, start=1):
        if not isinstance(raw, dict):
            return {"ok": False, "error": f"Entry #{idx} must be an object/dict."}

        role = str(raw.get("role") or "reactant").strip().lower()
        if role not in VALID_ROLES:
            return {
                "ok": False,
                "error": f"Entry #{idx}: invalid role {role!r}. Allowed: {', '.join(sorted(VALID_ROLES))}.",
            }
        name = str(raw.get("name") or raw.get("smiles") or f"entry_{idx}").strip()

        mol_props, err = _resolve_mol_props(raw, idx, name)
        if err:
            return {"ok": False, "error": err}
        assert mol_props is not None

        purity_val, err = _to_pos_float(raw.get("purity", 1.0), "purity", idx, name)
        if err:
            return {"ok": False, "error": err}
        purity = purity_val if purity_val is not None else 1.0
        if purity > 1.0:
            return {
                "ok": False,
                "error": f"Entry #{idx} ({name}): 'purity' must be in (0, 1.0], got {purity}.",
            }

        mmol_in, err = _to_pos_float(raw.get("mmol"), "mmol", idx, name, allow_zero=True)
        if err:
            return {"ok": False, "error": err}
        mass_mg_in, err = _to_pos_float(raw.get("mass_mg"), "mass_mg", idx, name, allow_zero=True)
        if err:
            return {"ok": False, "error": err}
        equiv_in, err = _to_pos_float(raw.get("equiv"), "equiv", idx, name, allow_zero=True)
        if err:
            return {"ok": False, "error": err}
        mol_pct_in, err = _to_pos_float(raw.get("mol_pct"), "mol_pct", idx, name, allow_zero=True)
        if err:
            return {"ok": False, "error": err}
        dens_raw = raw.get("density_g_ml") if raw.get("density_g_ml") is not None else raw.get("density")
        density, err = _to_pos_float(dens_raw, "density_g_ml", idx, name)
        if err:
            return {"ok": False, "error": err}
        mol_raw = raw.get("molarity_m") if raw.get("molarity_m") is not None else raw.get("molarity")
        molarity, err = _to_pos_float(mol_raw, "molarity_m", idx, name)
        if err:
            return {"ok": False, "error": err}
        vol_ml_in, err = _to_pos_float(raw.get("volume_ml"), "volume_ml", idx, name, allow_zero=True)
        if err:
            return {"ok": False, "error": err}
        actual_mass_in, err = _to_pos_float(raw.get("actual_mass_mg"), "actual_mass_mg", idx, name, allow_zero=True)
        if err:
            return {"ok": False, "error": err}

        in_mmol = _explicit_mmol(
            mmol_in, mass_mg_in, vol_ml_in, density, molarity, mol_props["mw"], purity
        )
        parsed.append({
            "name": name,
            "role": role,
            "mol_props": mol_props,
            "purity": purity,
            "equiv_in": equiv_in,
            "mol_pct_in": mol_pct_in,
            "density": density,
            "molarity": molarity,
            "vol_ml_in": vol_ml_in,
            "actual_mass_in": actual_mass_in,
            "in_mmol": in_mmol,
        })

    # Determine limiting entry index & base limiting scale
    limiting_idx: Optional[int] = None
    for i, item in enumerate(parsed):
        if item["role"] == "limiting":
            limiting_idx = i
            break
    if limiting_idx is None:
        for i, item in enumerate(parsed):
            if item["role"] == "reactant":
                limiting_idx = i
                break

    in_limiting_mmol: Optional[float] = None
    for item in parsed:
        if item["role"] == "limiting" and item["in_mmol"] is not None and item["in_mmol"] > 0:
            in_limiting_mmol = item["in_mmol"]
            break
    if in_limiting_mmol is None:
        for item in parsed:
            if item["role"] == "reactant" and item["in_mmol"] is not None and item["in_mmol"] > 0:
                in_limiting_mmol = item["in_mmol"]
                break

    if target_scale is not None:
        limiting_mmol = target_scale
        assumed_default_scale = False
    elif in_limiting_mmol is not None:
        limiting_mmol = in_limiting_mmol
        assumed_default_scale = False
    else:
        limiting_mmol = 1.0
        assumed_default_scale = True

    ref_scale = in_limiting_mmol if in_limiting_mmol is not None else limiting_mmol

    computed: List[Dict[str, Any]] = []
    for i, item in enumerate(parsed):
        mp = item["mol_props"]
        mw = mp["mw"]
        purity = item["purity"]
        role = item["role"]
        out_row: Dict[str, Any] = {
            "name": item["name"],
            "role": role,
            "smiles": mp["smiles"],
            "formula": mp["formula"],
            "mw": mw,
            "exact_mass": mp["exact_mass"],
            "hrms": mp["hrms"],
            "purity": purity,
        }

        if role == "solvent":
            vol_ml: Optional[float] = None
            molarity_out = item["molarity"]
            if item["vol_ml_in"] is not None:
                vol_ml = round(item["vol_ml_in"], 3)
                if molarity_out is None and vol_ml > 0:
                    molarity_out = round(limiting_mmol / vol_ml, 3)
            elif molarity_out is not None:
                vol_ml = round(limiting_mmol / molarity_out, 3)
            mass_mg = (
                round(vol_ml * item["density"] * 1000.0, 2)
                if vol_ml is not None and item["density"] is not None
                else None
            )
            mmol_val = (
                round((mass_mg * purity) / mw, 4)
                if mass_mg is not None and mw is not None and mw > 0
                else None
            )
            out_row.update({
                "molarity_m": molarity_out,
                "volume_ml": vol_ml,
                "volume_ul": round(vol_ml * 1000.0, 1) if vol_ml is not None else None,
                "density_g_ml": item["density"],
                "mass_mg": mass_mg,
                "mmol": mmol_val,
            })
            computed.append(out_row)
            continue

        if role == "product":
            equiv = item["equiv_in"] if item["equiv_in"] is not None else (
                item["mol_pct_in"] / 100.0 if item["mol_pct_in"] is not None else 1.0
            )
            theor_mmol_exact = limiting_mmol * equiv
            theor_mg = round(theor_mmol_exact * mw, 2)
            out_row.update({
                "equiv": round(equiv, 4),
                "theoretical_mmol": round(theor_mmol_exact, 4),
                "theoretical_mg": theor_mg,
            })
            if item["actual_mass_in"] is not None:
                actual_mg = round(item["actual_mass_in"], 2)
                actual_mmol_exact = (item["actual_mass_in"] * purity) / mw
                yield_pct = round(100.0 * actual_mmol_exact / theor_mmol_exact, 1) if theor_mmol_exact > 0 else 0.0
                out_row.update({
                    "actual_mass_mg": actual_mg,
                    "actual_mmol": round(actual_mmol_exact, 4),
                    "yield_pct": yield_pct,
                })
            computed.append(out_row)
            continue

        # reactant | limiting | reagent | catalyst
        if item["equiv_in"] is not None:
            equiv = item["equiv_in"]
        elif item["mol_pct_in"] is not None:
            equiv = item["mol_pct_in"] / 100.0
        elif i == limiting_idx:
            equiv = 1.0
        elif item["in_mmol"] is not None and ref_scale > 0:
            equiv = item["in_mmol"] / ref_scale
        else:
            equiv = 1.0

        mmol_exact = limiting_mmol * equiv
        mmol_val = round(mmol_exact, 4)
        mass_mg = round((mmol_exact * mw) / purity, 2)

        vol_ml_out: Optional[float] = None
        vol_ul_out: Optional[float] = None
        if item["molarity"] is not None:
            vol_ml_exact = mmol_exact / item["molarity"]
            vol_ml_out = round(vol_ml_exact, 4)
            vol_ul_out = round(vol_ml_exact * 1000.0, 1)
        elif item["density"] is not None:
            vol_ml_exact = (mass_mg / 1000.0) / item["density"]
            vol_ml_out = round(vol_ml_exact, 4)
            vol_ul_out = round(vol_ml_exact * 1000.0, 1)

        out_row.update({
            "equiv": round(equiv, 4),
            "mol_pct": round(item["mol_pct_in"], 4) if item["mol_pct_in"] is not None else (
                round(equiv * 100.0, 4) if role == "catalyst" else None
            ),
            "mmol": mmol_val,
            "mass_mg": mass_mg,
            "density_g_ml": item["density"],
            "molarity_m": item["molarity"],
            "volume_ml": vol_ml_out,
            "volume_ul": vol_ul_out,
        })
        computed.append(out_row)

    return {
        "ok": True,
        "limiting_mmol": round(limiting_mmol, 4),
        "assumed_default_scale": assumed_default_scale,
        "entries": computed,
        "markdown_table": _build_markdown_table(computed),
    }
