"""ChemSmith Pro v0.9.0 Core 1: Deterministic Chemistry Grounding Engine (Zero-Hallucination Knowledge Brain for Weak Models).

Product Philosophy:
Lightweight / flash models easily hallucinate molecular weights, 4-decimal HRMS values, halogen
isotope doublets, (R)/(S) stereocenters, elemental analysis percentages, and reaction stoichiometry.
Instead of forcing an Agent to guess chemistry in its head, ChemSmith acts as a deterministic
offline chemical ground-truth engine: once an Agent draws or inspects a canvas, `ground_canvas_knowledge`
computes verified, RDKit-backed chemistry facts and returns:
- Per-molecule deterministic facts (formula, MW, exact mass, `[M+H]+`/`[M+Na]+`/`[M-H]-` HRMS +
  characteristic Cl/Br/Pd/Pt/Ru isotope signatures, JACS-format elemental analysis SI sentence,
  CIP `(R)/(S)` & `(E)/(Z)` assignments, Lipinski/cLogP/tPSA, and structure quality warnings).
- Reaction-level facts when arrows exist (mass balance audit, atom economy %, inferred byproducts,
  and optional stoichiometry weights/volumes).
- `hallucination_guards`: Explicit red-line reminders preventing weak models from making common errors.
- `ready_to_cite_zh` & `ready_to_cite_en`: Copy-ready, zero-hallucination factual summaries.
"""

from __future__ import annotations

from collections import Counter
from typing import Any, Dict, List, Optional, Sequence

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

from .chem_intel import check_structure_full
from .chem_name import structure_to_name
from .publishing import compute_elemental_analysis, generate_reaction_stoich_table
from .reaction_audit import audit_reaction_balance
from .spectra_and_chrom import simulate_hrms_isotope_cluster
from .surgical import _build_expanded_rdkit_from_mol, _get_mol_item
from .workbench.canvas import Canvas

__all__ = [
    "ground_molecule_facts",
    "ground_canvas_knowledge",
]


def _detect_isotope_signature(counts: Counter) -> Optional[str]:
    notes: List[str] = []
    n_br = int(counts.get("Br", 0))
    n_cl = int(counts.get("Cl", 0))
    if n_br == 1:
        notes.append("1 Br: characteristic ~1:1 M / M+2 doublet (79Br/81Br)")
    elif n_br == 2:
        notes.append("2 Br: characteristic ~1:2:1 M / M+2 / M+4 triplet")
    elif n_br > 2:
        notes.append(f"{n_br} Br: multi-peak Br isotope cluster")
    if n_cl == 1:
        notes.append("1 Cl: characteristic ~3:1 M / M+2 doublet (35Cl/37Cl)")
    elif n_cl == 2:
        notes.append("2 Cl: characteristic ~9:6:1 M / M+2 / M+4 triplet")
    elif n_cl > 2:
        notes.append(f"{n_cl} Cl: multi-peak Cl isotope cluster")
    for metal in ("Pd", "Pt", "Ru", "Fe", "Cu"):
        if counts.get(metal, 0) > 0:
            notes.append(f"Contains {metal}: diagnostic multi-isotope metal envelope")
    return "; ".join(notes) if notes else None


def ground_molecule_facts(
    wb: Canvas,
    mol_name: str,
    *,
    adduct: str = "M+H",
) -> Dict[str, Any]:
    """Extract a complete verified zero-hallucination fact card for one canvas molecule."""
    _item, live_mol = _get_mol_item(wb, mol_name)
    rmol = _build_expanded_rdkit_from_mol(live_mol)
    if rmol is None:
        return {
            "ok": False,
            "name": mol_name,
            "error": "Could not build sanitized RDKit graph (check valence or custom abbreviations).",
        }

    # Canonical SMILES & formula counts
    can_smi = Chem.MolToSmiles(rmol, isomericSmiles=True)
    mh = Chem.AddHs(rmol)
    counts: Counter = Counter()
    for a in mh.GetAtoms():
        if a.GetAtomicNum() > 0:
            counts[a.GetSymbol()] += 1
    formula = rdMolDescriptors.CalcMolFormula(rmol)
    mw = round(float(Descriptors.MolWt(rmol)), 2)
    exact_m = round(float(Descriptors.ExactMolWt(rmol)), 4)

    # Exact HRMS for common adducts + isotope signature
    hrms_main = simulate_hrms_isotope_cluster(can_smi, adduct=adduct)
    hrms_mh = hrms_main if str(adduct).strip().upper() == "M+H" else simulate_hrms_isotope_cluster(can_smi, adduct="M+H")
    hrms_na = simulate_hrms_isotope_cluster(can_smi, adduct="M+Na")
    hrms_neg = simulate_hrms_isotope_cluster(can_smi, adduct="M-H")
    iso_sig = _detect_isotope_signature(counts)

    # Elemental analysis SI sentence (graceful fallback on transition-state / hypervalent structures)
    ea_si = ""
    try:
        ea = compute_elemental_analysis(can_smi)
        ea_si = ea.get("si_text") or ""
    except Exception:
        ea_si = ""

    # CIP stereocenters & E/Z double bonds (include unassigned centers as explicit guard!)
    Chem.AssignStereochemistry(rmol, cleanIt=True, force=True, flagPossibleStereoCenters=True)
    chiral_raw = Chem.FindMolChiralCenters(rmol, includeUnassigned=True)
    stereocenters = [{"atom_idx": idx + 1, "config": cfg} for idx, cfg in chiral_raw]
    unassigned_chiral = [c["atom_idx"] for c in stereocenters if c["config"] == "?"]

    ez_bonds: List[Dict[str, Any]] = []
    for b in rmol.GetBonds():
        if b.GetBondType() == Chem.BondType.DOUBLE:
            st = b.GetStereo()
            if st == Chem.BondStereo.STEREOE:
                ez_bonds.append({"bond": [b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1], "config": "E"})
            elif st == Chem.BondStereo.STEREOZ:
                ez_bonds.append({"bond": [b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1], "config": "Z"})

    # Offline IUPAC / common name lookup
    iupac_name = ""
    try:
        nm_res = structure_to_name(can_smi, allow_online=False)
        if nm_res.get("ok"):
            iupac_name = str(nm_res.get("name") or nm_res.get("iupac_name") or "")
    except Exception:
        pass

    # MedChem descriptors
    clogp = round(float(Crippen.MolLogP(rmol)), 2)
    tpsa = round(float(rdMolDescriptors.CalcTPSA(rmol)), 2)
    hbd = int(Lipinski.NumHDonors(rmol))
    hba = int(Lipinski.NumHAcceptors(rmol))
    rot = int(Lipinski.NumRotatableBonds(rmol))
    lipinski_viol = sum([mw > 500.0, clogp > 5.0, hbd > 5, hba > 10])

    # Structure sanity warnings
    audit_issues: List[str] = []
    try:
        chk = check_structure_full(wb, mol_name=mol_name)
        for iss in chk.get("issues") or []:
            audit_issues.append(str(iss.get("message") or iss.get("kind") or iss))
    except Exception:
        pass

    guards: List[str] = []
    if iso_sig:
        guards.append(f"[{mol_name}] {iso_sig} — report diagnostic isotope peaks accurately.")
    if unassigned_chiral:
        guards.append(f"[{mol_name}] {len(unassigned_chiral)} stereocenter(s) have unspecified wedging/configuration — do NOT invent (R)/(S).")
    if audit_issues:
        guards.append(f"[{mol_name}] Structure check flagged {len(audit_issues)} issue(s): {audit_issues[0]}")

    return {
        "ok": True,
        "name": mol_name,
        "smiles": can_smi,
        "iupac_or_common_name": iupac_name,
        "formula": formula,
        "molecular_weight": mw,
        "exact_mass": exact_m,
        "hrms": {
            "primary_adduct": hrms_main["adduct"],
            "primary_calcd_mz": hrms_main["monoisotopic_mz"],
            "base_peak_mz": hrms_main["base_peak_mz"],
            "m_plus_h_mz": hrms_mh["monoisotopic_mz"],
            "m_plus_na_mz": hrms_na["monoisotopic_mz"],
            "m_minus_h_mz": hrms_neg["monoisotopic_mz"],
            "top_peaks": hrms_main["peaks"][:5],
            "isotope_signature": iso_sig,
        },
        "elemental_analysis_si": ea_si,
        "stereocenters": stereocenters,
        "double_bonds_ez": ez_bonds,
        "medchem": {
            "cLogP": clogp,
            "tPSA": tpsa,
            "HBD": hbd,
            "HBA": hba,
            "rotatable_bonds": rot,
            "lipinski_pass": lipinski_viol <= 1,
        },
        "audit_issues": audit_issues,
        "hallucination_guards": guards,
    }


def ground_canvas_knowledge(
    wb: Canvas,
    *,
    mol_names: Optional[Sequence[str]] = None,
    include_stoich_mmol: Optional[float] = None,
    adduct: str = "M+H",
) -> Dict[str, Any]:
    """Generate a complete, zero-hallucination verified chemistry knowledge pack for the live Canvas.

    Designed specifically so lightweight/flash LLMs can rely on deterministic offline ground truth
    instead of guessing formulas, HRMS, stereochemistry, atom economy, or reaction stoichiometry.
    """
    all_mols = [it.name for it in wb._items if it.kind == "mol" and it.name]
    targets = list(mol_names) if mol_names else all_mols
    if not targets:
        raise ValueError("Canvas contains no molecules to ground chemical knowledge.")

    mol_facts: List[Dict[str, Any]] = []
    all_guards: List[str] = []
    for mn in targets:
        try:
            f = ground_molecule_facts(wb, mn, adduct=adduct)
        except Exception as exc:
            f = {
                "ok": False,
                "name": mn,
                "note": f"Skipped non-standard/TS structure ({exc})",
                "hallucination_guards": [f"{mn} 为过渡态、R基或非常规价态结构，已跳过精确质谱计算。"],
            }
        mol_facts.append(f)
        all_guards.extend(f.get("hallucination_guards") or [])

    # Reaction-level deterministic audit (when >= 2 molecules + reaction arrow present)
    reaction_audit: Optional[Dict[str, Any]] = None
    stoich_table: Optional[Dict[str, Any]] = None
    has_arrow = any(it.kind == "arrow" for it in wb._items)
    if has_arrow and len(all_mols) >= 2:
        try:
            reaction_audit = audit_reaction_balance(wb)
            if not reaction_audit.get("balanced"):
                byp = reaction_audit.get("inferred_byproducts") or []
                if byp:
                    all_guards.append(f"Reaction omits small-molecule byproduct(s): {', '.join(byp)} (AE = {reaction_audit.get('atom_economy_pct')}%).")
                else:
                    all_guards.append(f"Reaction is NOT atom-balanced ({reaction_audit.get('summary')}). Check structure before quoting mass balance.")
        except Exception:
            reaction_audit = None

        if include_stoich_mmol is not None:
            try:
                stoich_table = generate_reaction_stoich_table(wb, limiting_mmol=float(include_stoich_mmol), place_on_canvas=False)
            except Exception:
                stoich_table = None

    # Build copy-ready zero-hallucination summaries (Chinese & English)
    zh_lines: List[str] = []
    en_lines: List[str] = []
    for f in mol_facts:
        if not f.get("ok"):
            continue
        hr = f["hrms"]
        nm_tag = f"（{f['iupac_or_common_name']}）" if f.get("iupac_or_common_name") else ""
        zh_lines.append(
            f"{f['name']}{nm_tag}：分子式 {f['formula']}，分子量 {f['molecular_weight']}，"
            f"HRMS {hr['primary_adduct']} 理论值 {hr['primary_calcd_mz']:.4f}（[M+Na]+ {hr['m_plus_na_mz']:.4f}）。"
        )
        en_lines.append(
            f"{f['name']}: formula {f['formula']}, MW {f['molecular_weight']}, "
            f"HRMS (ESI) m/z: {hr['primary_adduct']} Calcd for {f['formula']} {hr['primary_calcd_mz']:.4f}. {f['elemental_analysis_si']}"
        )

    if reaction_audit is not None:
        zh_lines.append(f"反应核验：{reaction_audit.get('summary')}")
        en_lines.append(
            f"Reaction audit: balanced={reaction_audit.get('balanced')}, "
            f"AE={reaction_audit.get('atom_economy_pct')}%, inferred_byproducts={reaction_audit.get('inferred_byproducts')}."
        )

    # Plain-language context-aware next steps so weak/Flash models naturally guide users
    next_actions: List[Dict[str, str]] = []
    if has_arrow:
        next_actions.append({"op": "reaction_table", "hint": "画布上有反应式，可一键算含缩写和试剂的实验投料表"})
        next_actions.append({"op": "cleanup_reaction", "hint": "可自动按条件文字宽度拉伸箭头并把整行反应式对齐"})
    if any(f.get("stereocenters") for f in mol_facts if f.get("ok")):
        next_actions.append({"op": "cip", "hint": "分子含手性中心，可自动标出 (R)/(S) 构型"})
    if len(mol_facts) >= 3:
        next_actions.append({"op": "renumber", "hint": "画布上有多个分子，可按顺序自动重排 1, 2, 3… 编号"})
    elif len(mol_facts) == 1:
        next_actions.append({"op": "hrms_plot", "hint": "可为当前分子直接画出高分辨质谱同位素分布峰图"})
    next_actions.append({"op": "ui_layout", "hint": "如果用户经常用某个功能，可直接把它加到桌面「常用工具」面板里"})

    return {
        "ok": True,
        "grounding_mode": "deterministic_offline_rdkit",
        "molecule_count": len(mol_facts),
        "molecules": mol_facts,
        "reaction_audit": reaction_audit,
        "stoichiometry": stoich_table,
        "hallucination_guards": all_guards,
        "next_actions": next_actions,
        "ready_to_cite_zh": "\n".join(zh_lines),
        "ready_to_cite_en": "\n".join(en_lines),
    }
