"""High-level ChemSmith end-to-end compile -> assemble -> write -> verify -> render pipeline."""

from __future__ import annotations

import tempfile
from dataclasses import replace as _dc_replace
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Union

from rdkit import Chem

from .core.ir import AtomIR, BondIR, ChemIR, DisplayIntent, GroupBoxIR, MotifTagIR, StereoIR, ir_from_smiles, verify_ir
from .core.sugar_truth import compile_sugar_spec
from .gates import run_geometry_gate, run_identity_gate
from .io import read_cdxml, write_cdxml
from .layout import AssembledMolecule, AssembledScene, assemble_scene
from .layout.models import summarize_molecule_scaffolds
from .render import render_preview, run_external_cdx


def ir_from_dict(data: Dict[str, Any]) -> ChemIR:
    return ChemIR(
        atoms=[AtomIR(**a) for a in data.get("atoms", [])],
        bonds=[BondIR(**b) for b in data.get("bonds", [])],
        stereo=[StereoIR(**s) for s in data.get("stereo", [])],
        groups=[GroupBoxIR(**g) for g in data.get("groups", [])],
        motifs=[MotifTagIR(**m) for m in data.get("motifs", [])],
        identity=dict(data.get("identity", {})),
        issues=list(data.get("issues", [])),
        provenance=dict(data.get("provenance", {})),
    )


def _mol_with_temp_legends(m_asm: AssembledMolecule) -> AssembledMolecule:
    """Attach hidden shared-legend balls onto a verification copy for Gate 1."""
    bsi = m_asm.ball_stitch_info
    if not bsi:
        return m_asm
    hidden = bsi.get("hidden_legends") or {}
    missing_balls = [
        b
        for b in bsi.get("balls", [])
        if not b.get("has_inline_legend", True) and b.get("label") in hidden
    ]
    if not missing_balls:
        return m_asm
    nodes_copy = {k: dict(v) for k, v in m_asm.nodes.items()}
    bonds_copy = [dict(b) for b in m_asm.bonds]
    for idx_hb, rec in enumerate(missing_balls):
        d_asm: AssembledMolecule = hidden[rec["label"]]
        mb = m_asm.bbox(pad=0.0)
        db = d_asm.bbox(pad=0.0)
        dx_h = mb[0] - db[0]
        dy_h = (mb[1] - 40.0) - db[3]
        for nid, nd in d_asm.nodes.items():
            nd_c = dict(nd)
            nd_c["x"] = nd["x"] + dx_h
            nd_c["y"] = nd["y"] + dy_h
            if nd_c.get("fragment_data"):
                fd = dict(nd_c["fragment_data"])
                fd["text_layout"] = {
                    **fd["text_layout"],
                    "x": fd["text_layout"]["x"] + dx_h,
                    "y": fd["text_layout"]["y"] + dy_h,
                }
                fd["inner_nodes"] = [
                    {**inn, "x": inn["x"] + dx_h, "y": inn["y"] + dy_h}
                    for inn in fd["inner_nodes"]
                ]
                nd_c["fragment_data"] = fd
            nodes_copy[f"__hl_{idx_hb}_{nid}"] = nd_c
        for bd in d_asm.bonds:
            bd_c = dict(bd)
            bd_c["b"] = f"__hl_{idx_hb}_{bd['b']}"
            bd_c["e"] = f"__hl_{idx_hb}_{bd['e']}"
            bonds_copy.append(bd_c)
    return _dc_replace(m_asm, nodes=nodes_copy, bonds=bonds_copy)


def draw_from_ir(
    irs: Union[ChemIR, Sequence[ChemIR]],
    out_cdxml: Union[str, Path],
    intent: Optional[Union[DisplayIntent, Dict[str, Any]]] = None,
    emit_svg: bool = True,
    emit_png: bool = True,
    emit_cdx: bool = False,
    exact_preview: bool = False,
    width_px: Optional[int] = None,
) -> Dict[str, Any]:
    """Assemble ChemIR(s) -> write CDXML -> Gate 1 & Gate 2 -> clean-room SVG & PNG."""
    if not str(out_cdxml).lower().endswith(".cdxml"):
        return {
            "ok": False,
            "error": f"Invalid out_cdxml '{out_cdxml}': output path must end with '.cdxml'.",
        }

    ir_list: List[ChemIR] = list(irs) if isinstance(irs, (list, tuple)) else [irs]
    for item in ir_list:
        v = verify_ir(item)
        if not v["ok"]:
            return {"ok": False, "stage": "verify_ir", "errors": v["issues"], "verify": v}

    di = intent if isinstance(intent, DisplayIntent) else DisplayIntent.from_dict(intent)
    scene: AssembledScene = assemble_scene(ir_list, intent=di)
    has_content = bool(
        scene.molecules
        or scene.arrows
        or scene.captions
        or scene.frames
        or scene.dividers
        or getattr(scene, "graphics", None)
    )
    if not has_content:
        return {
            "ok": False,
            "stage": "assemble_scene",
            "error": "Refusing to write blank CDXML: scene has 0 molecules and 0 primitives.",
        }
    cdxml_path = write_cdxml(scene, out_cdxml)

    gate1_results: List[Dict[str, Any]] = []
    verifiable_mols = [m for m in scene.molecules if not getattr(m, "skip_identity_gate", False)]
    if len(verifiable_mols) == 0:
        gate1_results = []
    elif len(verifiable_mols) == 1 and len(scene.molecules) == 1:
        m0 = verifiable_mols[0]
        bsi0 = m0.ball_stitch_info or {}
        has_hidden = bool(bsi0.get("hidden_legends")) and any(
            not b.get("has_inline_legend", True) for b in bsi0.get("balls", [])
        )
        if not has_hidden:
            gate1_results.append(run_identity_gate(cdxml_path, m0.ir, ball_stitch_info=bsi0 or None))
        else:
            sub_scene = AssembledScene(style=scene.style, molecules=[_mol_with_temp_legends(m0)])
            with tempfile.NamedTemporaryFile(suffix=".cdxml", delete=False) as tf:
                tmp_p = Path(tf.name)
            try:
                write_cdxml(sub_scene, tmp_p)
                gate1_results.append(run_identity_gate(tmp_p, m0.ir, ball_stitch_info=m0.ball_stitch_info))
            finally:
                tmp_p.unlink(missing_ok=True)
    else:
        for m_asm in verifiable_mols:
            sub_scene = AssembledScene(style=scene.style, molecules=[_mol_with_temp_legends(m_asm)])
            with tempfile.NamedTemporaryFile(suffix=".cdxml", delete=False) as tf:
                tmp_p = Path(tf.name)
            try:
                write_cdxml(sub_scene, tmp_p)
                gate1_results.append(run_identity_gate(tmp_p, m_asm.ir, ball_stitch_info=m_asm.ball_stitch_info))
            finally:
                tmp_p.unlink(missing_ok=True)

    gate2 = run_geometry_gate(cdxml_path)
    all_g1_ok = all(g["ok"] for g in gate1_results)

    diagnostics = [d for m in scene.molecules for d in m.diagnostics]
    mol_energies = [m.energy_report for m in scene.molecules if m.energy_report is not None]
    all_hotspots = [h for er in mol_energies for h in er.get("hotspots", [])]
    energy_summary = {
        "total": round(sum(float(er.get("total", 0.0)) for er in mol_energies), 2),
        "molecules": mol_energies,
        "hotspots": all_hotspots,
    }

    prev = render_preview(
        scene,
        base_path=cdxml_path,
        emit_svg=emit_svg,
        emit_png=emit_png,
        width_px=width_px,
        exact=exact_preview,
    )

    cdx_path: Optional[str] = None
    cdx_warning: Optional[str] = None
    if emit_cdx:
        cdx_res = run_external_cdx(cdxml_path)
        if cdx_res.get("ok"):
            cdx_path = cdx_res["path"]
        else:
            cdx_warning = str(cdx_res.get("error", ""))

    structure_summary = [
        item
        for m in scene.molecules
        for item in summarize_molecule_scaffolds(m)
    ]

    out: Dict[str, Any] = {
        "ok": bool(all_g1_ok and gate2["ok"]),
        "cdxml": str(cdxml_path),
        "svg": prev.get("svg"),
        "png": prev.get("png"),
        "cdx": cdx_path,
        "gate1": gate1_results,
        "gate2": gate2,
        "diagnostics": diagnostics,
        "energy": energy_summary,
    }
    if structure_summary:
        out["structure_summary"] = structure_summary
    if prev.get("warnings"):
        out["preview_warnings"] = prev["warnings"]
    if cdx_warning:
        out["cdx_warning"] = cdx_warning
    return out


draw = draw_from_ir


def verify_file(
    cdxml_path: Union[str, Path],
    expected_smiles: Optional[str] = None,
    expected_sugar_spec: Optional[Dict[str, Any]] = None,
    expected_ir: Optional[Union[ChemIR, Dict[str, Any]]] = None,
    expected_inchikey: Optional[str] = None,
) -> Dict[str, Any]:
    """Run Gate 2 geometry/hygiene checks and optional Gate 1 identity checks on a CDXML file."""
    p = Path(cdxml_path)
    gate2 = run_geometry_gate(p)
    read_res = read_cdxml(p)
    parsed_mols = read_res.get("molecules", [])
    page_mol_count = len(parsed_mols)

    gate1: Optional[Dict[str, Any]] = None
    exp_ir_obj: Optional[ChemIR] = None
    if expected_ir is not None:
        exp_ir_obj = expected_ir if isinstance(expected_ir, ChemIR) else ir_from_dict(expected_ir)
        gate1 = run_identity_gate(p, exp_ir_obj)
    elif expected_sugar_spec is not None:
        exp_ir_obj = compile_sugar_spec(expected_sugar_spec)
        gate1 = run_identity_gate(p, exp_ir_obj)
    elif expected_smiles:
        exp_ir_obj = ir_from_smiles(str(expected_smiles))
        gate1 = run_identity_gate(p, exp_ir_obj)
    elif expected_inchikey:
        found_iks = [m.get("inchikey") for m in parsed_mols if m.get("inchikey")]
        gate1 = {
            "ok": str(expected_inchikey) in found_iks,
            "expected_inchikey": str(expected_inchikey),
            "found_inchikeys": found_iks,
        }

    per_molecule_matches: Optional[List[Dict[str, Any]]] = None
    scope_note: Optional[str] = None
    if gate1 is not None and not gate1.get("ok") and page_mol_count > 1:
        exp_iks: Set[str] = set()
        if expected_inchikey:
            exp_iks.add(str(expected_inchikey))
        if exp_ir_obj is not None and exp_ir_obj.identity.get("inchikey"):
            exp_iks.add(str(exp_ir_obj.identity["inchikey"]))
        if expected_smiles and "." in str(expected_smiles):
            for comp_smi in str(expected_smiles).split("."):
                comp_smi = comp_smi.strip()
                if comp_smi:
                    try:
                        cm = Chem.MolFromSmiles(comp_smi)
                        if cm is not None:
                            exp_iks.add(Chem.MolToInchiKey(cm))
                    except Exception:
                        pass
        per_molecule_matches = [
            {
                "fragment_id": m.get("fragment_id"),
                "smiles": m.get("smiles"),
                "inchikey": m.get("inchikey"),
                "matches_expected": bool(m.get("inchikey") and m.get("inchikey") in exp_iks),
            }
            for m in parsed_mols
        ]
        scope_note = (
            f"Full-page identity comparison checked all {page_mol_count} parsed molecules against the expected "
            f"target and failed; see per_molecule_matches for fragment-level results."
        )
        gate1 = {
            **gate1,
            "page_molecule_count": page_mol_count,
            "per_molecule_matches": per_molecule_matches,
            "scope_note": scope_note,
        }

    overall_ok = bool(gate2.get("ok")) and (gate1["ok"] if gate1 is not None else True)
    res: Dict[str, Any] = {
        "ok": overall_ok,
        "cdxml": str(p),
        "gate1": gate1,
        "gate2": gate2,
        "page_molecule_count": page_mol_count,
        "molecules": [{k: v for k, v in m.items() if k != "ir"} for m in parsed_mols],
        "skipped_fragments": read_res.get("skipped_fragments", []),
    }
    if per_molecule_matches is not None:
        res["per_molecule_matches"] = per_molecule_matches
        res["scope_note"] = scope_note
    return res


def preview_file(
    cdxml_path: Union[str, Path],
    out_svg: Optional[Union[str, Path]] = None,
    out_png: Optional[Union[str, Path]] = None,
    emit_svg: bool = True,
    emit_png: bool = True,
    width_px: Optional[int] = None,
) -> Dict[str, Any]:
    """Render SVG and/or PNG preview directly from an existing CDXML file."""
    return render_preview(
        Path(cdxml_path),
        out_svg=out_svg,
        out_png=out_png,
        emit_svg=emit_svg,
        emit_png=emit_png,
        width_px=width_px,
    )


__all__ = [
    "draw",
    "draw_from_ir",
    "verify_file",
    "preview_file",
    "ir_from_dict",
    "compile_sugar_spec",
    "ir_from_smiles",
    "verify_ir",
    "DisplayIntent",
]
