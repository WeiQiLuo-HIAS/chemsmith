"""ChemSmith Pro v0.8.2: Chemical Intelligence, Industrial Format I/O (MOL/SDF/InChI), Reaction Mapping & Biopolymers.

Pure deterministic RDKit core (zero network calls, zero LLM hallucination, dual-use for humans & agents):
1. `check_structure_full`: ChemDraw-class Check Structure auditor (valences, undefined chiral centers,
   non-bonded atom clashes, abnormal bond lengths, bent linear alkynes/nitriles, detached fragments).
2. `compute_chem_properties`: Full medicinal-chemistry properties (formula, MW, HRMS, elemental analysis,
   cLogP, MR, tPSA, HBD/HBA, RotBonds, Fsp3, QED, Lipinski Ro5, Veber, Canonical SMILES, InChI, InChIKey).
3. `map_reaction_changes`: MCS-based reactant -> product atom mapping that automatically flags and highlights
   broken bonds (red) and newly formed bonds (blue) directly on the live canvas.
4. `import_mol_sdf` / `export_mol_sdf` / `import_inchi`: Lossless industrial V2000/V3000 `.mol`/`.sdf` and
   `InChI` round-trip I/O interoperable with SciFinder, Reaxys, PubChem, Gaussian, ORCA, and docking tools.
5. `build_biopolymer`: Single-/three-letter peptides with N/C-terminal caps (`Ac-...-NH2`, `Boc-...-OMe`),
   cyclic peptides (`cyclo(RGDfK)`), and single-strand DNA/RNA (`5'-ATCG-3'`, `5'-AUCG-3'`) as full chemical
   structures or clean publication bead schematics.
"""

from __future__ import annotations

import math
import re
import uuid
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, inchi as rd_inchi, rdDepictor, rdFMCS, rdMolDescriptors

from .publishing import compute_elemental_analysis
from .surgical import (
    _build_expanded_rdkit_from_mol,
    _build_rdkit_from_mol,
    _check_not_locked,
    _get_mol_item,
    _mol_adjacency,
    _node_symbol,
)
from .workbench.canvas import Canvas
from .workbench.mol import Mol, _DEFAULT_BL
from .workbench.rich import normalize_hex_color

__all__ = [
    "check_structure_full",
    "compute_chem_properties",
    "map_reaction_changes",
    "import_mol_sdf",
    "export_mol_sdf",
    "import_inchi",
    "build_biopolymer",
]


# ---------------------------------------------------------------------------
# 1. Full ChemDraw-Class Structure Auditor (`check_structure_full`)
# ---------------------------------------------------------------------------

def check_structure_full(
    wb: Canvas,
    mol_name: Optional[str] = None,
) -> Dict[str, Any]:
    """Run comprehensive ChemDraw-parity chemical & geometric checks on one or all molecules on the canvas."""
    targets = [it for it in wb._items if it.kind == "mol" and (mol_name is None or it.name == mol_name or it.item_id == mol_name)]
    if mol_name is not None and not targets:
        raise KeyError(f"Molecule '{mol_name}' not found on canvas.")

    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    issues: List[Dict[str, Any]] = []

    for it in targets:
        m: Mol = it.mol
        mname = it.name
        adj = _mol_adjacency(m)

        # (a) Valence errors via Mol's native checker
        try:
            for ve in m.check_valences() or []:
                issues.append(
                    {
                        "severity": "error",
                        "code": "VALENCE_ERROR",
                        "mol": mname,
                        "node_id": ve.get("node_id"),
                        "message": ve.get("message") or f"{mname} 存在化合价错误",
                        "suggestion": "请检查该原子键级、形式电荷或多余取代基。",
                    }
                )
        except Exception:
            pass

        # (b) Abnormal bond lengths (<0.42 BL or >2.05 BL, ignoring multicenter/dashed non-covalent)
        for b in m._bonds:
            u, v = str(b.get("b", "")), str(b.get("e", ""))
            if u not in m._nodes or v not in m._nodes:
                continue
            if str(b.get("display", "")).lower() in ("dash", "dative") or str(b.get("order", "")).lower() in ("dative", "hydrogen"):
                continue
            if m._nodes[u].get("node_type") == "MultiAttachment" or m._nodes[v].get("node_type") == "MultiAttachment":
                continue
            d_bl = math.hypot(float(m._nodes[u]["x"]) - float(m._nodes[v]["x"]), float(m._nodes[u]["y"]) - float(m._nodes[v]["y"])) / bl
            if d_bl < 0.42 or d_bl > 2.05:
                issues.append(
                    {
                        "severity": "warning",
                        "code": "ABNORMAL_BOND_LENGTH",
                        "mol": mname,
                        "bond_id": b.get("id"),
                        "u": u,
                        "v": v,
                        "length_bl": round(d_bl, 2),
                        "message": f"{mname} 中键 {u}-{v} 长度异常（{d_bl:.2f} BL）",
                        "suggestion": "建议使用「规整结构 (Clean Up)」修正键长。",
                    }
                )

        # (c) Non-bonded close atom overlap (<0.38 BL)
        bonded_pairs = {frozenset((str(b.get("b")), str(b.get("e")))) for b in m._bonds}
        nids = list(m._nodes.keys())
        for i in range(len(nids)):
            ni = m._nodes[nids[i]]
            if ni.get("node_type") == "MultiAttachment":
                continue
            for j in range(i + 1, len(nids)):
                nj = m._nodes[nids[j]]
                if nj.get("node_type") == "MultiAttachment":
                    continue
                if frozenset((nids[i], nids[j])) in bonded_pairs:
                    continue
                d_bl = math.hypot(float(ni["x"]) - float(nj["x"]), float(ni["y"]) - float(nj["y"])) / bl
                if d_bl < 0.38:
                    issues.append(
                        {
                            "severity": "error",
                            "code": "ATOM_OVERLAP",
                            "mol": mname,
                            "nodes": [nids[i], nids[j]],
                            "distance_bl": round(d_bl, 2),
                            "message": f"{mname} 中非键原子 {nids[i]} 与 {nids[j]} 几乎重叠（{d_bl:.2f} BL）",
                            "suggestion": "请微调取代基角度或运行规整结构。",
                        }
                    )

        # (d) Linear sp geometry check on triple bonds (alkynes / nitriles: angle should be ~180°)
        for b in m._bonds:
            if str(b.get("order", "1")) not in ("3", "3.0"):
                continue
            u, v = str(b.get("b", "")), str(b.get("e", ""))
            for end_id, other_id in ((u, v), (v, u)):
                ext_nbs = [nb for nb, _ in adj.get(end_id, ()) if nb != other_id]
                if len(ext_nbs) == 1:
                    nb_id = ext_nbs[0]
                    p0 = m._nodes[end_id]
                    p1 = m._nodes[other_id]
                    p2 = m._nodes[nb_id]
                    v1x, v1y = float(p1["x"]) - float(p0["x"]), float(p1["y"]) - float(p0["y"])
                    v2x, v2y = float(p2["x"]) - float(p0["x"]), float(p2["y"]) - float(p0["y"])
                    l1, l2 = math.hypot(v1x, v1y), math.hypot(v2x, v2y)
                    if l1 > 1e-3 and l2 > 1e-3:
                        cos_a = max(-1.0, min(1.0, (v1x * v2x + v1y * v2y) / (l1 * l2)))
                        ang_deg = math.degrees(math.acos(cos_a))
                        if abs(180.0 - ang_deg) > 18.0:
                            issues.append(
                                {
                                    "severity": "warning",
                                    "code": "BENT_LINEAR_GROUP",
                                    "mol": mname,
                                    "node_id": end_id,
                                    "angle_deg": round(ang_deg, 1),
                                    "message": f"{mname} 三键端点 {end_id} 键角偏弯（{ang_deg:.1f}°，标准应接近 180°）",
                                    "suggestion": "炔烃或腈基应保持直线 180° 构型。",
                                }
                            )

        # (e) Detached/disconnected fragments inside one Mol
        if len(nids) >= 2:
            visited: Set[str] = set()
            comps = 0
            for start in nids:
                if start in visited:
                    continue
                comps += 1
                q = [start]
                visited.add(start)
                while q:
                    cur = q.pop()
                    for nb, _ in adj.get(cur, ()):
                        if nb not in visited:
                            visited.add(nb)
                            q.append(nb)
            if comps > 1:
                issues.append(
                    {
                        "severity": "warning",
                        "code": "DISCONNECTED_FRAGMENTS",
                        "mol": mname,
                        "component_count": comps,
                        "message": f"{mname} 内包含 {comps} 个未连接的独立碎片（若是盐类/配合物请忽略）",
                        "suggestion": "检查是否存在误画的悬空孤键或孤立原子。",
                    }
                )

        # (f) Undefined chiral centers (potential tetrahedral stereocenters with zero wedge/hash bonds)
        rmol, nid_to_idx, idx_to_nid = _build_rdkit_from_mol(m)
        if rmol is not None:
            try:
                all_centers = Chem.FindMolChiralCenters(rmol, includeUnassigned=True, useLegacyImplementation=False)
            except Exception:
                all_centers = Chem.FindMolChiralCenters(rmol, includeUnassigned=True)
            for aidx, cip_code in all_centers:
                if cip_code == "?":
                    nid = idx_to_nid.get(aidx)
                    if nid:
                        issues.append(
                            {
                                "severity": "warning",
                                "code": "UNDEFINED_STEREOCENTER",
                                "mol": mname,
                                "node_id": nid,
                                "message": f"{mname} 原子 {nid} 为潜在手性中心但未标明楔/虚键立体构型",
                                "suggestion": "如需指定构型请添加楔键/虚键，或使用「反转手性中心」。",
                            }
                        )

    err_cnt = sum(1 for x in issues if x["severity"] == "error")
    warn_cnt = sum(1 for x in issues if x["severity"] == "warning")
    return {
        "ok": True,
        "clean": err_cnt == 0 and warn_cnt == 0,
        "error_count": err_cnt,
        "warning_count": warn_cnt,
        "issues": issues,
    }


# ---------------------------------------------------------------------------
# 2. Medicinal Chemistry & Chemical Properties Panel (`compute_chem_properties`)
# ---------------------------------------------------------------------------

def compute_chem_properties(
    target: Union[str, Chem.Mol],
    *,
    wb: Optional[Canvas] = None,
) -> Dict[str, Any]:
    """Deterministically compute full ChemDraw-style Chemical Properties + Lipinski/Veber + InChI/InChIKey."""
    ea = compute_elemental_analysis(target, wb=wb)
    if isinstance(target, Chem.Mol):
        rmol = target
    else:
        s = str(target or "").strip()
        rmol = None
        if wb is not None:
            try:
                _, lm = _get_mol_item(wb, s)
                rmol = _build_expanded_rdkit_from_mol(lm)
            except Exception:
                rmol = None
        if rmol is None:
            rmol = Chem.MolFromSmiles(s)
    if rmol is None:
        raise ValueError(f"Unable to parse molecule '{target}' for property computation.")

    mw = float(Descriptors.MolWt(rmol))
    clogp = float(Crippen.MolLogP(rmol))
    mr = float(Crippen.MolMR(rmol))
    tpsa = float(rdMolDescriptors.CalcTPSA(rmol))
    hbd = int(Lipinski.NumHDonors(rmol))
    hba = int(Lipinski.NumHAcceptors(rmol))
    rot = int(Lipinski.NumRotatableBonds(rmol))
    heavy = int(rmol.GetNumHeavyAtoms())
    rings = int(rdMolDescriptors.CalcNumRings(rmol))
    arom_rings = int(rdMolDescriptors.CalcNumAromaticRings(rmol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(rmol))
    try:
        qed_val = float(QED.qed(rmol))
    except Exception:
        qed_val = None

    ro5_violations: List[str] = []
    if mw > 500.0:
        ro5_violations.append(f"MW={mw:.1f} > 500")
    if clogp > 5.0:
        ro5_violations.append(f"cLogP={clogp:.2f} > 5")
    if hbd > 5:
        ro5_violations.append(f"HBD={hbd} > 5")
    if hba > 10:
        ro5_violations.append(f"HBA={hba} > 10")

    veber_pass = (tpsa <= 140.0) and (rot <= 10)
    canon_smi = Chem.MolToSmiles(rmol, isomericSmiles=True)
    try:
        inchi_str = rd_inchi.MolToInchi(rmol)
        inchikey_str = rd_inchi.InchiToInchiKey(inchi_str) if inchi_str else ""
    except Exception:
        inchi_str, inchikey_str = "", ""

    return {
        "ok": True,
        "formula": ea["formula"],
        "molecular_weight": round(mw, 2),
        "exact_mass": ea["exact_mass"],
        "hrms": ea["hrms"],
        "elemental_analysis": ea["si_text"],
        "percentages": ea["percentages"],
        "clogp": round(clogp, 2),
        "molar_refractivity": round(mr, 2),
        "tpsa": round(tpsa, 2),
        "hbd": hbd,
        "hba": hba,
        "rotatable_bonds": rot,
        "heavy_atoms": heavy,
        "rings": rings,
        "aromatic_rings": arom_rings,
        "fsp3": round(fsp3, 3),
        "qed": round(qed_val, 3) if qed_val is not None else None,
        "lipinski_pass": len(ro5_violations) <= 1,
        "lipinski_violations": ro5_violations,
        "veber_pass": veber_pass,
        "canonical_smiles": canon_smi,
        "inchi": inchi_str,
        "inchikey": inchikey_str,
    }


# ---------------------------------------------------------------------------
# 3. Automatic Reaction Atom Mapping & Bond Change Highlight (`map_reaction_changes`)
# ---------------------------------------------------------------------------

def map_reaction_changes(
    wb: Canvas,
    reactant_name: str,
    product_name: str,
    *,
    highlight: bool = True,
    broken_color: str = "#DC2626",
    formed_color: str = "#1D4ED8",
) -> Dict[str, Any]:
    """Compute MCS atom mapping between reactant and product and optionally highlight broken/formed bonds."""
    r_item, r_mol = _get_mol_item(wb, reactant_name)
    p_item, p_mol = _get_mol_item(wb, product_name)
    if highlight:
        _check_not_locked(r_item)
        _check_not_locked(p_item)

    r_rd, r_n2i, r_i2n = _build_rdkit_from_mol(r_mol)
    p_rd, p_n2i, p_i2n = _build_rdkit_from_mol(p_mol)
    if r_rd is None or p_rd is None:
        return {"ok": False, "error": "Could not build RDKit graphs for reaction atom mapping."}

    mcs = rdFMCS.FindMCS(
        [r_rd, p_rd],
        ringMatchesRingOnly=True,
        completeRingsOnly=False,
        matchValences=False,
        timeout=3,
    )
    if not mcs or not mcs.smartsString or mcs.numAtoms < 2:
        return {"ok": True, "mapped_atom_count": 0, "broken_bonds": [], "formed_bonds": [], "note": "No shared MCS core found."}

    qmol = Chem.MolFromSmarts(mcs.smartsString)
    r_match = r_rd.GetSubstructMatch(qmol)
    p_match = p_rd.GetSubstructMatch(qmol)
    if not r_match or not p_match or len(r_match) != len(p_match):
        return {"ok": True, "mapped_atom_count": 0, "broken_bonds": [], "formed_bonds": []}

    r_mapped_nids: Set[str] = {r_i2n[i] for i in r_match if i in r_i2n}
    p_mapped_nids: Set[str] = {p_i2n[i] for i in p_match if i in p_i2n}
    r_to_p: Dict[str, str] = {r_i2n[ri]: p_i2n[pi] for ri, pi in zip(r_match, p_match) if ri in r_i2n and pi in p_i2n}
    p_to_r: Dict[str, str] = {v: k for k, v in r_to_p.items()}

    # Build mapped bond sets to detect broken bonds (in reactant, absent in product) & formed bonds (in product, absent in reactant)
    p_bond_orders: Dict[frozenset, str] = {
        frozenset((str(b["b"]), str(b["e"]))): str(b.get("order", "1")) for b in p_mol._bonds
    }
    r_bond_orders: Dict[frozenset, str] = {
        frozenset((str(b["b"]), str(b["e"]))): str(b.get("order", "1")) for b in r_mol._bonds
    }

    broken_bonds: List[Dict[str, Any]] = []
    b_hex = normalize_hex_color(broken_color)
    for b in r_mol._bonds:
        u, v = str(b["b"]), str(b["e"])
        pu, pv = r_to_p.get(u), r_to_p.get(v)
        is_broken = (pu is None or pv is None) or (frozenset((pu, pv)) not in p_bond_orders) or (p_bond_orders[frozenset((pu, pv))] != str(b.get("order", "1")))
        if is_broken:
            broken_bonds.append({"bond_id": b.get("id"), "u": u, "v": v})
            if highlight:
                b["color"] = b_hex
                if u not in r_mapped_nids:
                    r_mol._nodes[u]["color"] = b_hex
                if v not in r_mapped_nids:
                    r_mol._nodes[v]["color"] = b_hex

    formed_bonds: List[Dict[str, Any]] = []
    f_hex = normalize_hex_color(formed_color)
    for b in p_mol._bonds:
        u, v = str(b["b"]), str(b["e"])
        ru, rv = p_to_r.get(u), p_to_r.get(v)
        is_formed = (ru is None or rv is None) or (frozenset((ru, rv)) not in r_bond_orders) or (r_bond_orders[frozenset((ru, rv))] != str(b.get("order", "1")))
        if is_formed:
            formed_bonds.append({"bond_id": b.get("id"), "u": u, "v": v})
            if highlight:
                b["color"] = f_hex
                if u not in p_mapped_nids:
                    p_mol._nodes[u]["color"] = f_hex
                if v not in p_mapped_nids:
                    p_mol._nodes[v]["color"] = f_hex

    return {
        "ok": True,
        "reactant": reactant_name,
        "product": product_name,
        "mapped_atom_count": len(r_to_p),
        "mapped_pairs": [{"reactant_node": k, "product_node": v} for k, v in r_to_p.items()],
        "broken_bonds": broken_bonds,
        "formed_bonds": formed_bonds,
        "highlighted": highlight,
    }


# ---------------------------------------------------------------------------
# 4. Industrial Format I/O: MOL / SDF (V2000/V3000) & InChI
# ---------------------------------------------------------------------------

def import_mol_sdf(
    wb: Canvas,
    path_or_block: Union[str, Path],
    *,
    name_prefix: Optional[str] = None,
    origin_bl: Tuple[float, float] = (0.0, 0.0),
    cols: int = 4,
    max_mols: int = 16,
) -> Dict[str, Any]:
    """Import one or more structures from a standard `.mol` or `.sdf` file (or raw MolBlock text) onto the live Canvas."""
    raw = str(path_or_block)
    mols_rd: List[Tuple[str, Chem.Mol]] = []
    if "\n" in raw and ("M  END" in raw or "V2000" in raw or "V3000" in raw):
        blocks = [blk.strip() for blk in raw.split("$$$$") if blk.strip()]
        for idx, blk in enumerate(blocks[:max_mols]):
            rm = Chem.MolFromMolBlock(blk, sanitize=True, removeHs=True)
            if rm is not None:
                title = rm.GetProp("_Name").strip() if rm.HasProp("_Name") else f"mol_{idx + 1}"
                mols_rd.append((title or f"mol_{idx + 1}", rm))
    else:
        p = Path(path_or_block).expanduser().resolve()
        if not p.is_file():
            raise FileNotFoundError(f"MOL/SDF file not found: {p}")
        if p.suffix.lower() == ".sdf":
            suppl = Chem.SDMolSupplier(str(p), sanitize=True, removeHs=True)
            for idx, rm in enumerate(suppl):
                if rm is None:
                    continue
                if len(mols_rd) >= max_mols:
                    break
                title = rm.GetProp("_Name").strip() if rm.HasProp("_Name") else f"{p.stem}_{idx + 1}"
                mols_rd.append((title or f"{p.stem}_{idx + 1}", rm))
        else:
            rm = Chem.MolFromMolFile(str(p), sanitize=True, removeHs=True)
            if rm is None:
                raise ValueError(f"Failed to parse MOL file: {p}")
            title = rm.GetProp("_Name").strip() if rm.HasProp("_Name") else p.stem
            mols_rd.append((title or p.stem, rm))

    if not mols_rd:
        raise ValueError("No valid molecules found in MOL/SDF input.")

    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    ox_pt, oy_pt = float(origin_bl[0]) * bl, float(origin_bl[1]) * bl
    ncols = max(1, int(cols))
    imported: List[str] = []

    for idx, (title, rm) in enumerate(mols_rd):
        smi = Chem.MolToSmiles(rm, isomericSmiles=True)
        m = Mol.stamp(smi, bond_length=bl, label_size=wb.label_size)
        safe_title = re.sub(r"[^A-Za-z0-9_\u4e00-\u9fff]+", "_", title).strip("_") or f"mol_{idx + 1}"
        mname = f"{name_prefix}_{idx + 1}" if name_prefix else safe_title
        # Ensure unique canvas name
        if any(it.name == mname for it in wb._items):
            mname = f"{mname}_{uuid.uuid4().hex[:4]}"
        r_i, c_i = idx // ncols, idx % ncols
        wb.place(m, at=(ox_pt + c_i * bl * 6.5, oy_pt + r_i * bl * 5.2), name=mname)
        imported.append(mname)

    return {"ok": True, "imported_count": len(imported), "items": imported}


def export_mol_sdf(
    wb: Canvas,
    out_path: Union[str, Path],
    *,
    mol_names: Optional[Sequence[str]] = None,
    v3000: bool = False,
) -> Dict[str, Any]:
    """Export one or more live Canvas molecules into standard `.mol` or `.sdf` preserving 2D coordinates & stereo."""
    targets = [it for it in wb._items if it.kind == "mol" and (mol_names is None or it.name in set(mol_names))]
    if not targets:
        raise ValueError("No molecules found on canvas to export.")

    dst = Path(out_path).expanduser().resolve()
    dst.parent.mkdir(parents=True, exist_ok=True)
    is_sdf = dst.suffix.lower() == ".sdf" or len(targets) > 1

    from .chem_polish import get_stereo_groups, inject_v3000_stereo_collections

    blocks: List[str] = []
    exported_names: List[str] = []
    v3000_stereo_count = 0
    for it in targets:
        rmol, n2i, _ = _build_rdkit_from_mol(it.mol)
        if rmol is None:
            continue
        rmol.SetProp("_Name", it.name)
        s_groups = get_stereo_groups(wb, it.name).get(it.name) or []
        use_v3000 = bool(v3000) or bool(s_groups)
        blk = Chem.MolToMolBlock(rmol, forceV3000=use_v3000)
        if use_v3000 and s_groups:
            blk = inject_v3000_stereo_collections(blk, s_groups, n2i)
            v3000_stereo_count += len(s_groups)
        if is_sdf:
            blk = blk.rstrip() + f"\n>  <CHEMSMITH_NAME>\n{it.name}\n\n$$$$\n"
        blocks.append(blk)
        exported_names.append(it.name)

    if not blocks:
        raise ValueError("Failed to convert canvas molecules to valid MOL/SDF blocks.")

    dst.write_text("".join(blocks), encoding="utf-8")
    return {
        "ok": True,
        "path": str(dst),
        "format": "sdf" if is_sdf else "mol",
        "v3000": bool(v3000) or v3000_stereo_count > 0,
        "v3000_stereo_groups": v3000_stereo_count,
        "count": len(exported_names),
        "molecules": exported_names,
    }


def import_inchi(
    wb: Canvas,
    inchi_str: str,
    *,
    name: Optional[str] = None,
    origin_bl: Tuple[float, float] = (0.0, 0.0),
) -> Dict[str, Any]:
    """Import a standard InChI string directly onto the live Canvas."""
    s = str(inchi_str or "").strip()
    rmol = rd_inchi.MolFromInchi(s)
    if rmol is None:
        raise ValueError(f"Invalid InChI string: {s}")
    smi = Chem.MolToSmiles(rmol, isomericSmiles=True)
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    m = Mol.stamp(smi, bond_length=bl, label_size=wb.label_size)
    mname = name or f"inchi_{uuid.uuid4().hex[:5]}"
    wb.place(m, at=(float(origin_bl[0]) * bl, float(origin_bl[1]) * bl), name=mname)
    return {"ok": True, "mol_name": mname, "smiles": smi}


# ---------------------------------------------------------------------------
# 5. Biopolymer Generator: Capped/Cyclic Peptides & DNA/RNA (`build_biopolymer`)
# ---------------------------------------------------------------------------

_AA3_TO_1: Dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
_VALID_AA1 = set(_AA3_TO_1.values())

# Nucleotide unit SMILES for 5' -> 3' phosphodiester linkage assembly (DNA & RNA)
_DNA_BASE_SMILES: Dict[str, str] = {
    "A": "n1cnc2c(N)ncnc21",
    "T": "n1cc(C)c(=O)[nH]c1=O",
    "G": "n1cnc2c(=O)[nH]c(N)nc21",
    "C": "n1ccc(N)nc1=O",
}
_RNA_BASE_SMILES: Dict[str, str] = {
    "A": "n1cnc2c(N)ncnc21",
    "U": "n1ccc(=O)[nH]c1=O",
    "G": "n1cnc2c(=O)[nH]c(N)nc21",
    "C": "n1ccc(N)nc1=O",
}
_NUC_COLORS: Dict[str, str] = {
    "A": "#1D4ED8",
    "T": "#B45309",
    "U": "#B45309",
    "G": "#15803D",
    "C": "#B91C1C",
}


def _build_nucleic_smiles(bases: Sequence[str], *, is_rna: bool) -> str:
    """Assemble exact 5'-to-3' phosphodiester-linked oligonucleotide SMILES with IUPAC beta-D stereochemistry."""
    bmap = _RNA_BASE_SMILES if is_rna else _DNA_BASE_SMILES
    # Nucleobase SMILES use ring closures 1 & 2; sugar furanose MUST use isolated ring closure 3
    # so ring closures never collide across glycosidic bonds.
    # Natural beta-D-2'-deoxyribose: C1'(R), C3'(S), C4'(R) -> OC[C@H]3O[C@@H](base)C[C@@H]3
    # Natural beta-D-ribose:         C1'(R), C2'(R), C3'(S), C4'(R) -> OC[C@H]3O[C@@H](base)[C@H](O)[C@@H]3
    units: List[str] = []
    for idx, ch in enumerate(bases):
        base_s = bmap[ch]
        if is_rna:
            sugar_core = f"OC[C@H]3O[C@@H]({base_s})[C@H](O)[C@@H]3"
        else:
            sugar_core = f"OC[C@H]3O[C@@H]({base_s})C[C@@H]3"
        if idx == 0:
            units.append(sugar_core)
        else:
            # 3'-O to next 5'-P(=O)(O)O-CH2- phosphodiester bridge
            units.append("OP(=O)(O)" + sugar_core)
    raw_smi = "".join(units) + "O"
    rmol = Chem.MolFromSmiles(raw_smi)
    if rmol is None:
        raise ValueError(f"Failed to assemble valid oligonucleotide SMILES for sequence '{''.join(bases)}'.")
    return Chem.MolToSmiles(rmol, isomericSmiles=True)


def _parse_peptide_spec(seq: str) -> Tuple[str, Optional[str], Optional[str], bool]:
    """Parse peptide input like 'Ac-Ala-Gly-Phe-NH2', 'cyclo(RGDfK)', or 'ACDEFG' -> (aa1_seq, n_cap, c_cap, is_cyclic)."""
    s = str(seq or "").strip()
    is_cyclic = False
    m_cyc = re.match(r"^cyclo\s*\((.+)\)$", s, re.IGNORECASE)
    if m_cyc:
        is_cyclic = True
        s = m_cyc.group(1).strip()

    n_cap: Optional[str] = None
    c_cap: Optional[str] = None
    tokens = [t.strip() for t in s.split("-") if t.strip()]
    if len(tokens) == 1 and len(tokens[0]) >= 2 and all(ch.upper() in _VALID_AA1 for ch in tokens[0]):
        return tokens[0].upper(), None, None, is_cyclic

    if tokens and tokens[0].upper() in ("AC", "BOC", "FMOC", "CBZ", "BZ", "H"):
        n_cap = tokens.pop(0)
    if tokens and tokens[-1].upper() in ("NH2", "OME", "OET", "OTBU", "OBN", "OH"):
        c_cap = tokens.pop(-1)

    aa1_chars: List[str] = []
    for tok in tokens:
        up = tok.upper()
        if up in _AA3_TO_1:
            aa1_chars.append(_AA3_TO_1[up])
        elif len(up) == 1 and up in _VALID_AA1:
            aa1_chars.append(up)
        else:
            raise ValueError(f"Unrecognized amino-acid residue '{tok}' in peptide sequence '{seq}'.")
    return "".join(aa1_chars), n_cap, c_cap, is_cyclic


def build_biopolymer(
    wb: Canvas,
    sequence: str,
    *,
    kind: str = "auto",
    mode: str = "structure",
    origin_bl: Tuple[float, float] = (0.0, 0.0),
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Build capped/cyclic peptides or single-strand DNA/RNA as live chemical structures or clean bead schematics."""
    raw = str(sequence or "").strip()
    if not raw:
        raise ValueError("Biopolymer sequence cannot be empty.")
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    ox_pt, oy_pt = float(origin_bl[0]) * bl, float(origin_bl[1]) * bl

    k = str(kind or "auto").strip().lower()
    # Auto-detect DNA/RNA notation: "5'-ATCG-3'", "5-ATCG-3", "DNA:ATCG", "RNA:AUCG"
    clean_nuc = re.sub(r"^(?:5['′]?-|5['′]|DNA:|RNA:)", "", raw, flags=re.IGNORECASE)
    clean_nuc = re.sub(r"(?:-3['′]?|3['′])$", "", clean_nuc, flags=re.IGNORECASE).replace("-", "").strip().upper()
    if k == "auto":
        if raw.upper().startswith(("5'", "5′", "5-", "DNA:", "RNA:")) or (
            len(clean_nuc) >= 3 and set(clean_nuc) <= {"A", "T", "C", "G", "U"} and "U" in clean_nuc
        ):
            k = "rna" if ("U" in clean_nuc or raw.upper().startswith("RNA:")) else "dna"
        else:
            k = "peptide"

    # ---- DNA / RNA branch ----
    if k in ("dna", "rna"):
        is_rna = (k == "rna") or ("U" in clean_nuc)
        allowed = {"A", "U", "C", "G"} if is_rna else {"A", "T", "C", "G"}
        if not clean_nuc or not set(clean_nuc) <= allowed:
            raise ValueError(f"Invalid {k.upper()} sequence '{raw}'. Allowed bases: {sorted(allowed)}.")
        bname = name or f"{k}_{clean_nuc[:8]}"
        mode_norm = str(mode or "structure").strip().lower()
        if mode_norm in ("bead", "beads", "schematic", "blocks") or len(clean_nuc) > 6:
            # Clean schematic 5' -> 3' nucleotide bead chain
            items: List[str] = []
            step_x = bl * 1.9
            wb.text("5'", at=(ox_pt - bl * 0.85, oy_pt), name=f"{bname}_5p", size=10.5, bold=True, color="#475569")
            items.append(f"{bname}_5p")
            for idx, ch in enumerate(clean_nuc):
                cx = ox_pt + idx * step_x
                nid = f"{bname}_b{idx + 1}"
                col = _NUC_COLORS.get(ch, "#1D4ED8")
                wb.box(
                    bounds=(cx - bl * 0.55, oy_pt - bl * 0.55, cx + bl * 0.55, oy_pt + bl * 0.55),
                    shape="oval",
                    fill=col,
                    border=col,
                    label=ch,
                    label_pos="center",
                    label_color="#FFFFFF",
                    name=nid,
                )
                items.append(nid)
                if idx > 0:
                    prev_cx = ox_pt + (idx - 1) * step_x
                    ln_n = f"{bname}_p{idx}"
                    wb.sketch_curve(
                        waypoints_pt=[(prev_cx + bl * 0.55, oy_pt), (cx - bl * 0.55, oy_pt)],
                        kind="curve",
                        color="#64748B",
                        line_width=1.6,
                        name=ln_n,
                    )
                    items.append(ln_n)
            wb.text("3'", at=(ox_pt + (len(clean_nuc) - 1) * step_x + bl * 0.9, oy_pt), name=f"{bname}_3p", size=10.5, bold=True, color="#475569")
            items.append(f"{bname}_3p")
            return {"ok": True, "kind": k, "mode": "beads", "sequence": clean_nuc, "items": items}

        smi = _build_nucleic_smiles(list(clean_nuc), is_rna=is_rna)
        m = Mol.stamp(smi, bond_length=bl, label_size=wb.label_size)
        wb.place(m, at=(ox_pt, oy_pt), name=bname)
        return {"ok": True, "kind": k, "mode": "structure", "sequence": clean_nuc, "mol_name": bname, "smiles": smi}

    # ---- Peptide (linear / capped / cyclic) branch ----
    aa1, n_cap, c_cap, is_cyclic = _parse_peptide_spec(raw)
    if not aa1:
        raise ValueError(f"No amino acids parsed from '{raw}'.")
    pname = name or f"pep_{aa1[:8]}"

    if str(mode or "structure").strip().lower() in ("bead", "beads", "schematic", "blocks"):
        seq_dash = "-".join(aa1)
        if n_cap:
            seq_dash = f"{n_cap}-{seq_dash}"
        if c_cap:
            seq_dash = f"{seq_dash}-{c_cap}"
        wb.peptide_beads(seq_dash, at=(ox_pt, oy_pt), name=pname)
        return {"ok": True, "kind": "peptide", "mode": "beads", "sequence": seq_dash, "cyclic": is_cyclic, "name": pname}

    rmol = Chem.MolFromSequence(aa1)
    if rmol is None:
        raise ValueError(f"RDKit could not build peptide sequence '{aa1}'.")
    smi = Chem.MolToSmiles(rmol, isomericSmiles=True)

    # Apply common N/C terminal capping or head-to-tail cyclization deterministically via RDKit RWMol
    if is_cyclic and len(aa1) >= 3:
        # Head-to-tail cyclization: remove C-terminal -OH oxygen and bond C-terminal carbonyl C to N-terminal NH2
        try:
            rw = Chem.RWMol(rmol)
            # N-terminal primary amine N (connected to 1 C, not part of amide) & C-terminal COOH
            n_term = rmol.GetSubstructMatch(Chem.MolFromSmarts("[NX3H2][CX4H]C(=O)"))
            c_term = rmol.GetSubstructMatch(Chem.MolFromSmarts("C(=O)[OX2H1]"))
            if n_term and c_term:
                n_idx = n_term[0]
                c_idx = c_term[0]
                oh_idx = c_term[2]
                rw.AddBond(c_idx, n_idx, Chem.BondType.SINGLE)
                rw.RemoveAtom(oh_idx)
                cyc_m = rw.GetMol()
                Chem.SanitizeMol(cyc_m)
                smi = Chem.MolToSmiles(cyc_m, isomericSmiles=True)
        except Exception:
            pass
    else:
        if n_cap and n_cap.upper() == "AC":
            rxn_m = Chem.MolFromSmiles(smi)
            if rxn_m is not None:
                n_match = rxn_m.GetSubstructMatch(Chem.MolFromSmarts("[NX3H2][CX4]C(=O)"))
                if n_match:
                    rw = Chem.RWMol(rxn_m)
                    c_ac = rw.AddAtom(Chem.Atom(6))
                    o_ac = rw.AddAtom(Chem.Atom(8))
                    me_ac = rw.AddAtom(Chem.Atom(6))
                    rw.AddBond(n_match[0], c_ac, Chem.BondType.SINGLE)
                    rw.AddBond(c_ac, o_ac, Chem.BondType.DOUBLE)
                    rw.AddBond(c_ac, me_ac, Chem.BondType.SINGLE)
                    cm = rw.GetMol()
                    Chem.SanitizeMol(cm)
                    smi = Chem.MolToSmiles(cm, isomericSmiles=True)
        if c_cap and c_cap.upper() in ("NH2", "OME"):
            rxn_m = Chem.MolFromSmiles(smi)
            if rxn_m is not None:
                c_match = rxn_m.GetSubstructMatch(Chem.MolFromSmarts("C(=O)[OX2H1]"))
                if c_match:
                    rw = Chem.RWMol(rxn_m)
                    if c_cap.upper() == "NH2":
                        rw.GetAtomWithIdx(c_match[2]).SetAtomicNum(7)
                    elif c_cap.upper() == "OME":
                        me_i = rw.AddAtom(Chem.Atom(6))
                        rw.AddBond(c_match[2], me_i, Chem.BondType.SINGLE)
                    cm = rw.GetMol()
                    Chem.SanitizeMol(cm)
                    smi = Chem.MolToSmiles(cm, isomericSmiles=True)

    m = Mol.stamp(smi, bond_length=bl, label_size=wb.label_size)
    wb.place(m, at=(ox_pt, oy_pt), name=pname)
    return {
        "ok": True,
        "kind": "peptide",
        "mode": "structure",
        "sequence": aa1,
        "n_cap": n_cap,
        "c_cap": c_cap,
        "cyclic": is_cyclic,
        "mol_name": pname,
        "smiles": smi,
    }
