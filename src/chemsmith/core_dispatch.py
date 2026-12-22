"""Unified Zero-Glue Core Dispatcher for ChemSmith v0.8.0 + v0.9.0 Capabilities.

Exposes every pure-core engine operation through one clean, host-agnostic JSON contract shared by:
- CLI (`cs som`, `cs gesture`, `cs book`, `cs vault`, `cs office`)
- MCP App & Thin Host Shells (`cs app-rpc` / `chem_app_rpc`)
- Native Qt6 Desktop Workstation

Automatically writes a pre-edit checkpoint before mutating a `.csmith.json` document and saves
cleanly so live desktop/side-pane viewers refresh immediately.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Union

from .advanced_chem import (
    add_eta_coordination,
    add_variable_attachment,
    enumerate_r_groups,
    get_item_group,
    group_items,
    invert_enantiomer,
    reorder_z,
    toggle_atom_numbers,
    ungroup_items,
)
from .book import (
    apply_book_style_to_doc,
    audit_book_consistency,
    bind_book_style_from_file,
    export_frame_sequence,
    mark_doc_style_override,
    replace_book_term,
    scan_book_terms,
)
from .canvas_relations import (
    clear_overlap,
    draw_reaction_row,
    match_width,
    nudge_items,
    set_demo_step,
    wrap_box,
)
from .canvas_sense import (
    format_perception_text,
    perceive_canvas,
)
from .catalytic_and_pericyclic import (
    add_pericyclic_arrows,
    build_catalytic_cycle,
)
from .cdx_stress_and_batch import (
    batch_layout_and_audit,
    verify_cdx_roundtrip,
)
from .chem3d_bridge import (
    export_xyz_3d,
    generate_3d_projection,
)
from .chem_grounding import (
    ground_canvas_knowledge,
)
from .chem_intel import (
    build_biopolymer,
    check_structure_full,
    compute_chem_properties,
    export_mol_sdf,
    import_inchi,
    import_mol_sdf,
    map_reaction_changes,
)
from .chem_name import (
    list_known_chemical_names,
    name_to_structure,
    place_named_structure,
    structure_to_name,
)
from .chem_polish import (
    apply_depth_fade,
    delete_custom_nickname,
    list_custom_nicknames,
    register_custom_nickname,
    register_selection_as_nickname,
    set_stereo_group,
)
from .chemdraw_tools import (
    add_bezier_curve,
    add_delocalized_ring,
    add_orbital,
    add_polymer_repeat,
    flip_double_bond,
    grow_acyclic_chain,
    invert_stereocenter,
    resolve_bond_crossings,
)
from .conformation_and_mech import (
    add_homolysis_arrows,
    flip_fragment_around_bond,
    measure_geometry,
)
from .container_bridge import (
    add_asset_to_vault,
    delete_vault_asset,
    export_editable_docx,
    export_editable_pptx,
    export_safe_cropped_figure,
    extract_chemdraw_from_container,
    import_to_asset_vault,
    list_vault_assets,
    place_vault_asset,
    rename_vault_asset,
    save_canvas_selection_to_vault,
)
from .coordination_complex import (
    build_coordination_complex,
)
from .copresence import (
    apply_demonstration_to_peers,
    capture_canvas_geometry,
    enter_focus_scope,
    exit_focus_scope,
    get_copresence_state,
    get_recent_demonstrations,
    interrupt_ai_by_human,
    record_human_demonstration,
    resume_ai_activity,
    set_ai_activity,
)
from .crystal_and_pdb import (
    import_cif_structure,
    import_pdb_ligand,
)
from .discover import discover_capabilities, suggest_for_unknown_op
from .electrochem_and_thermo import (
    add_cv_curve,
    add_gcd_curve,
    add_thermo_cycle,
)
from .eln_bridge import (
    build_eln_record,
)
from .image_matte import (
    remove_image_background,
)
from .labware_and_tlc import (
    add_labware,
    add_tlc_plate,
)
from .mass_and_isotope import (
    add_mass_fragmentation,
    set_isotope_label,
)
from .materials_motifs import (
    MATERIALS_MOTIF_CATALOG,
    MATERIALS_MOTIF_KINDS,
    add_materials_motif,
    delete_custom_motif,
    list_custom_motifs,
    register_custom_motif,
)
from .medchem_bio import (
    add_ligand_interaction_2d,
    build_cyclic_or_helm_peptide,
)
from .pages_and_layers import (
    manage_layers,
    manage_pages,
)
from .periodic_table import get_periodic_table, lookup_element
from .physics_layout import (
    accept_proposal,
    add_ts_partial_bond,
    attach_curved_arrow,
    auto_reflow_overlaps,
    build_route_flow,
    build_scope_grid,
    list_proposals,
    propose_overlay,
    reject_proposal,
    ripple_shift,
    sync_attached_arrows,
)
from .publishing import (
    compute_elemental_analysis,
    export_publication_formats,
    generate_reaction_stoich_table,
    set_mol_stoich,
)
from .query_and_polymer import (
    add_copolymer_brackets,
    set_query_atom,
    set_query_bond,
)
from .reaction_audit import (
    audit_reaction_balance,
)
from .reaction_workflow import (
    align_substructure,
    cleanup_reaction,
    derive_reaction_step,
)
from .snap_align import (
    ALIGN_MODES,
    DISTRIBUTE_MODES,
    align_grid,
    align_items,
    distribute_items,
    get_object_anchors,
    snap_attach,
)
from .spectra_and_chrom import (
    add_chiral_hplc_trace,
    add_hrms_isotope_plot,
    add_spectrum_plot,
)
from .stereo_projections import (
    add_fischer_projection,
    add_haworth_projection,
    add_newman_projection,
    add_zimmerman_traxler_ts,
    chair_flip,
)
from .object_freedom import (
    copy_style,
    doc_settings,
    draw_primitive,
    edit_atom,
    edit_bond,
    edit_part,
    edit_vertices,
    explode_item,
    inspect_parts,
    style_item,
    transform_item,
)
from .structure_fusion import (
    batch_replace_on_canvas,
    fuse_ring,
    join_molecules,
    spiro_ring,
)
from .stylesheets import (
    apply_stylesheet,
    list_stylesheets,
    renumber_compounds,
)
from .team_pack import (
    export_team_pack,
    import_team_pack,
)
from .synthesis_scheme import (
    add_chem_arrow,
    add_mech_symbol,
    build_synthesis_scheme,
)
from .surgical import (
    add_electronic_feature,
    batch_modify_sites,
    compute_and_annotate_cip,
    contract_group,
    expand_abbreviation,
    extract_mol_anchors,
    grow_substituent,
    list_expandable_abbreviations,
    render_canvas_som,
    render_mol_som,
    set_special_bond,
    snap_point,
)
from .top_journal_primitives import (
    BIOMED_MOTIF_KINDS,
    SPATIAL_SHAPE_KINDS,
    add_atom_dot,
    add_atom_highlight,
    add_biomed_motif,
    add_block_arrow,
    add_bond_cut,
    add_cycle_badge,
    add_spatial_shape,
    add_wave_bundle,
    attach_sphere_cap,
    set_journal_palette,
    style_substructure,
)
from .ui_workbench import manage_ui_layout
from .visual_diff import record_pre_ai_checkpoint
from .workbench.canvas import Canvas

__all__ = ["dispatch_core_gesture", "SUPPORTED_GESTURE_OPS"]

SUPPORTED_GESTURE_OPS: Tuple[str, ...] = (
    # Core 1: Visual Snap, Chem-SoM & Surgical Chemistry
    "som",
    "anchors",
    "snap",
    "list_abbreviations",
    "grow",
    "batch_modify",
    "expand",
    "contract",
    "electronic",
    "special_bond",
    "cip",
    # Core 2: Live Physics, Grids, Routes, Attached Push Arrows & Ghost Proposals
    "reflow",
    "ripple",
    "scope_grid",
    "route_flow",
    "push_arrow",
    "sync_arrows",
    "ts_bond",
    "propose",
    "list_proposals",
    "accept_proposal",
    "reject_proposal",
    # Core 3: Co-Presence Takeover, Focus Fence & Demonstration Stream
    "copresence_state",
    "ai_activity",
    "interrupt",
    "resume",
    "focus_enter",
    "focus_exit",
    "list_demos",
    "apply_demo",
    # Core 4: Analytical Chemistry, Publication Export, Book, Vault & Office Bridge
    "elemental_analysis",
    "set_stoich",
    "set_mol_stoich",
    "reaction_table",
    "inventory",
    "export_pub",
    "book_bind_style",
    "book_apply_style",
    "book_mark_override",
    "book_scan_terms",
    "book_replace_term",
    "book_audit",
    "export_frames",
    "vault_list",
    "vault_import",
    "vault_add",
    "vault_save_selection",
    "vault_place",
    "vault_rename",
    "vault_delete",
    "office_extract",
    "office_export_pptx",
    "office_export_docx",
    "safe_crop",
    # v0.8.2 ChemDraw Full-Parity Dual-Use Core
    "chain",
    "invert_stereo",
    "flip_ez",
    "resolve_crossings",
    "orbital",
    "delocalized_ring",
    "bezier",
    "polymer",
    "check_structure",
    "chem_properties",
    "map_reaction",
    "import_mol",
    "export_mol",
    "import_inchi",
    "biopolymer",
    "list_stylesheets",
    "apply_stylesheet",
    "renumber",
    # v0.8.4 Top-Journal Visuals, Biomed Motifs, Name<->Structure, Markush & Layer Control
    "name_to_structure",
    "place_named",
    "structure_to_name",
    "list_chemical_names",
    "style_substructure",
    "bond_cut",
    "spatial_shape",
    "biomed_motif",
    "sphere_cap",
    "enumerate_r_groups",
    "variable_attach",
    "eta_coord",
    "enantiomer",
    "atom_numbers",
    "group",
    "ungroup",
    "reorder_z",
    # Universal Magnetic Vertex Snapping & ChemDraw-Grade Alignment/Distribution
    "object_anchors",
    "snap_attach",
    "align_items",
    "distribute_items",
    "align_grid",
    # Previously buried native Workbench top-journal primitives exposed uniformly
    "energy_profile",
    "scale_axis",
    "screening_table",
    "scientific_icon",
    "divider",
    "noncovalent",
    "fork_arrow",
    # v0.8.5 Reaction Workflow, Custom Nicknames, 3D Depth Fading & Enhanced Stereochemistry
    "derive_step",
    "cleanup_reaction",
    "align_substructure",
    "nickname_register",
    "nickname_list",
    "nickname_delete",
    "depth_fade",
    "stereo_group",
    "periodic_table",
    "materials_motif",
    "motif_register",
    "motif_list",
    "motif_delete",
    "discover",
    # v0.8.6 Ring Fusion, Spiro, Fragment Join, Canvas Batch Replace, Mass Frag, Isotope & Multi-Step Schemes
    "fuse_ring",
    "spiro_ring",
    "join_molecules",
    "batch_replace",
    "mass_fragment",
    "isotope",
    "chem_arrow",
    "mech_symbol",
    "synthesis_scheme",
    # v0.8.7 Stereo Projections, Offline Chem3D, TLC Plate, Labware, Fragment Flip, Homolysis & Measure
    "chair_flip",
    "newman",
    "fischer",
    "haworth",
    "zt_ts",
    "project_3d",
    "export_xyz",
    "tlc_plate",
    "labware",
    "flip_fragment",
    "homolysis",
    "measure",
    # v0.8.8 Catalytic Cycle, Pericyclic Arrows, Reaction Audit, Query Atom/Bond, Copolymer & Electrochem/Thermo
    "catalytic_cycle",
    "pericyclic_arrows",
    "audit_reaction",
    "query_atom",
    "query_bond",
    "copolymer_brackets",
    "cv_curve",
    "gcd_curve",
    "thermo_cycle",
    # v0.8.9 Single-Crystal CIF/PDB, HRMS Isotope, Chiral HPLC, UV-Vis/IR Spectra, LigPlot & Cyclic/HELM Peptides
    "import_cif",
    "import_pdb",
    "hrms_plot",
    "chiral_hplc",
    "spectrum_plot",
    "ligand_interaction",
    "cyclic_peptide",
    # v0.9.0 Deterministic Chemistry Grounding (Anti-Hallucination Brain), Lab Team Pack, ELN Reverse Bridge & CDX/Batch Audit
    "ground_knowledge",
    "export_team_pack",
    "import_team_pack",
    "eln_record",
    "verify_cdx_roundtrip",
    "batch_audit",
    # v0.9.1 Multi-Page Documents, Semantic Layers & Offline Edge-Safe Background Cutout
    "pages",
    "layers",
    "remove_bg",
    # Direct canvas primitives & journal atom tracking dots
    "add_mol",
    "add_text",
    "add_box",
    "add_arrow",
    "branch_arrow",
    "set_label",
    "atom_dot",
    # General coordination complex & top-journal TOC primitives
    "coord_complex",
    "cycle_badge",
    "block_arrow",
    "wave_bundle",
    "dual_cycle",
    "cycle",
    "sphere_node",
    "branch_at",
    "arc_arrow",
    "spline_arrow",
    "reaction_junction",
    "swap_substituents",
    "atom_highlight",
    "set_palette",
    # Interactive live-canvas perception & relation-driven drawing gestures
    "look",
    "reaction_row",
    "wrap_box",
    "clear_overlap",
    "nudge",
    "match_width",
    "rotate",
    "flip_h",
    "flip_v",
    "orient",
    "delete",
    "demo_step",
    # Universal ChemDraw-level + Beyond-ChemDraw element freedom
    "transform_item",
    "style_item",
    "edit_bond",
    "edit_atom",
    "doc_settings",
    "copy_style",
    "draw_primitive",
    "edit_vertices",
    "inspect_parts",
    "edit_part",
    "explode_item",
    # Shared Human x Agent desktop toolbar & detachable floating panels
    "ui_layout",
)


def _load_or_new_canvas(doc_path: Optional[Union[str, Path]], preset: str = "paper") -> Tuple[Canvas, Optional[Path]]:
    if doc_path is None or not str(doc_path).strip():
        return Canvas(preset=preset), None
    p = Path(doc_path).expanduser().resolve()
    if p.suffix.lower() in (".cdx", ".cdxml"):
        sidecar = p.with_name(f"{p.stem}.csmith.json")
        if sidecar.is_file():
            return Canvas.load_doc(sidecar), sidecar
        if p.is_file():
            return Canvas.from_cdxml(p, preset=preset), sidecar
        return Canvas(preset=preset), sidecar
    if p.is_file():
        return Canvas.load_doc(p), p
    return Canvas(preset=preset), p


def _extract_touched_names(payload: Dict[str, Any], res: Dict[str, Any]) -> List[str]:
    names: List[str] = []
    for k in ("placed_name", "box_name", "name", "item_name", "target", "mol", "mol_name", "as"):
        v = res.get(k) if k in res else payload.get(k)
        if isinstance(v, str) and v.strip():
            names.append(v.strip())
    for k in ("created", "moved", "wrapped", "aligned", "targets"):
        v = res.get(k) if k in res else payload.get(k)
        if isinstance(v, list):
            for el in v:
                if isinstance(el, str) and el.strip():
                    names.append(el.strip())
    return list(dict.fromkeys(names))


def _render_live_preview_png(wb: Canvas, doc_p: Optional[Path], width_px: int = 1200) -> Optional[str]:
    try:
        if not getattr(wb, "_items", None):
            return None
        import tempfile
        from .canvas.vector_doc import cdxml_to_vector_doc
        from .render.png_renderer import render_png

        if doc_p is not None:
            stem = doc_p.name.replace(".csmith.json", "") if doc_p.name.endswith(".csmith.json") else doc_p.stem
            out_png = doc_p.parent / f"{stem}._live_preview.png"
            tmp_cdxml = doc_p.parent / f".{stem}._live_preview.cdxml"
        else:
            out_png = Path(tempfile.gettempdir()) / "chemsmith_live_preview.png"
            tmp_cdxml = Path(tempfile.gettempdir()) / ".chemsmith_live_preview.cdxml"
        xml_res = wb.to_cdxml_text()
        xml_txt = xml_res[0] if isinstance(xml_res, tuple) else str(xml_res)
        tmp_cdxml.write_text(xml_txt, encoding="utf-8")
        try:
            vdoc = cdxml_to_vector_doc(tmp_cdxml)
            render_png(vdoc, out_png, width_px=max(600, int(width_px)))
        finally:
            try:
                if tmp_cdxml.is_file():
                    tmp_cdxml.unlink()
            except OSError:
                pass
        return str(out_png) if out_png.is_file() else None
    except Exception:
        return None


def _attach_live_perception(
    wb: Canvas,
    doc_p: Optional[Path],
    res: Dict[str, Any],
    payload: Dict[str, Any],
    touched: Sequence[str],
    *,
    force: bool = False,
) -> None:
    mode_raw = payload.get("perceive")
    if mode_raw is False or str(mode_raw or "").strip().lower() in ("off", "none", "false", "0"):
        return
    mode = str(mode_raw or "auto").strip().lower()
    if mode not in ("vision", "text", "blind", "auto"):
        mode = "auto"
    if not force and not getattr(wb, "_items", None):
        return
    perc = perceive_canvas(wb, touched=touched, mode=mode)
    res["perception"] = perc
    res["perception_text"] = format_perception_text(perc)
    want_png = bool(payload.get("render_preview")) or mode == "vision"
    if want_png:
        png_p = _render_live_preview_png(wb, doc_p, width_px=int(payload.get("preview_width_px", 1200)))
        if png_p:
            res["preview_png"] = png_p


def _save_if_needed(wb: Canvas, doc_p: Optional[Path], *, actor: str = "ai") -> None:
    if doc_p is None:
        return
    if doc_p.is_file():
        try:
            record_pre_ai_checkpoint(doc_p, actor=actor, note=f"pre_{actor}_gesture")
        except Exception:
            pass
    wb.save_doc(doc_p)


def dispatch_core_gesture(
    payload: Dict[str, Any],
    *,
    doc_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Execute one core gesture / engine op (or a batch `ops=[...]` transaction) on a live document."""
    if home is None:
        return _dispatch_core_gesture_impl(payload, doc_path=doc_path, home=None)
    prev_home = os.environ.get("CHEMSMITH_HOME")
    os.environ["CHEMSMITH_HOME"] = str(Path(home).expanduser().resolve())
    try:
        return _dispatch_core_gesture_impl(payload, doc_path=doc_path, home=home)
    finally:
        if prev_home is None:
            os.environ.pop("CHEMSMITH_HOME", None)
        else:
            os.environ["CHEMSMITH_HOME"] = prev_home


def _gesture_step_label(step_d: Dict[str, Any]) -> str:
    op = str(step_d.get("op") or step_d.get("action") or "").strip().lower()
    mapping = {
        "place_named": "正在绘制标准化学结构",
        "add_text": "正在添加标注文字",
        "chem_arrow": "正在绘制反应箭头与条件",
        "fork_arrow": "正在绘制分叉反应路径",
        "spline_arrow": "正在绘制光滑样条曲线箭头",
        "reaction_junction": "正在构建多路无交叉反应汇合/分叉枢纽",
        "merge_fork": "正在构建多路无交叉反应汇合/分叉枢纽",
        "swap_substituents": "正在互换取代基构象方向",
        "push_arrow": "正在绘制电子推动弯箭头",
        "derive_step": "正在沿反应方向派生下一步产物",
        "synthesis_scheme": "正在排布多步合成路线",
        "catalytic_cycle": "正在构建催化循环",
        "scope_grid": "正在排布底物拓展表",
        "style_substructure": "正在高亮局部基团与化学键",
        "sphere_cap": "正在挂接 3D 球体占位标",
        "spatial_shape": "正在绘制空间口袋/云团",
        "biomed_motif": "正在放置药化/生化矢量图示",
        "ligand_interaction": "正在绘制蛋白-配体作用图",
        "biopolymer": "正在构建多肽/生物大分子",
        "stoich_table": "正在计算并生成实验投料表",
        "reaction_table": "正在计算并生成实验投料表",
        "materials_motif": "正在放置电池/无机材料图示",
        "copolymer_brackets": "正在绘制高分子重复单元括号",
    }
    return mapping.get(op, f"AI 正在画布上执行：{op or '绘制'}")


def _push_gesture_live_frame(
    wb: Canvas,
    doc_p: Optional[Path],
    step_d: Dict[str, Any],
    res: Dict[str, Any],
    *,
    home: Optional[Union[str, Path]] = None,
) -> None:
    if os.environ.get("CHEMSMITH_DISABLE_IPC") == "1" or os.environ.get("CHEMSMITH_NO_LIVE_PUSH") in ("1", "true", "yes"):
        return
    try:
        from .desktop_ipc import is_desktop_running
        from .studio import push_live_step_if_running

        if not is_desktop_running(home=home):
            return
        bl = max(1.0, float(getattr(wb, "bond_length", 25.2) or 25.2))
        bb_bl = None
        touched = _extract_touched_names(step_d, res if isinstance(res, dict) else {})
        if touched:
            for nm in reversed(touched):
                try:
                    bb = wb.get(nm).bbox
                    bb_bl = [bb[0] / bl, bb[1] / bl, bb[2] / bl, bb[3] / bl]
                    break
                except Exception:
                    pass
        if bb_bl is None and getattr(wb, "_items", None):
            bb = wb._items[-1].bbox()
            bb_bl = [bb[0] / bl, bb[1] / bl, bb[2] / bl, bb[3] / bl]
        push_live_step_if_running(
            wb,
            _gesture_step_label(step_d),
            target_bbox_bl=bb_bl,
            doc_path=doc_p,
            home=home,
        )
    except Exception:
        pass


def _dispatch_core_gesture_impl(
    payload: Dict[str, Any],
    *,
    doc_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Execute one core gesture / engine op (or a batch `ops=[...]` transaction) on a live document."""
    if not isinstance(payload, dict):
        raise ValueError("Payload must be a JSON object.")

    # Batch transaction mode: execute multiple gestures atomically on one loaded Canvas and save once
    if isinstance(payload.get("ops"), list):
        target_doc = payload.get("doc") or doc_path
        wb, doc_p = _load_or_new_canvas(target_doc, preset=str(payload.get("preset") or "paper"))
        if doc_p is not None and doc_p.is_file():
            try:
                record_pre_ai_checkpoint(doc_p, actor="ai", note="pre_batch_gesture")
            except Exception:
                pass
        results: List[Dict[str, Any]] = []
        touched_all: List[str] = []
        mutated = False
        ops_list = payload["ops"]
        # Throttle live animation streaming cleanly for huge batches (at most ~10 frames per batch, always including final step)
        step_stride = max(1, len(ops_list) // 10)
        for idx_op, step in enumerate(ops_list):
            step_d = dict(step)
            r, did_mut = _run_single_op(wb, doc_p, step_d, home=home)
            results.append(r)
            touched_all.extend(_extract_touched_names(step_d, r))
            mutated = mutated or did_mut
            if did_mut and (idx_op % step_stride == 0 or idx_op == len(ops_list) - 1):
                _push_gesture_live_frame(wb, doc_p, step_d, r, home=home)
        if mutated and doc_p is not None:
            wb.save_doc(doc_p)
        out_batch: Dict[str, Any] = {
            "ok": all(r.get("ok", True) for r in results),
            "doc": str(doc_p) if doc_p else None,
            "results": results,
        }
        if mutated or any(str(s.get("op") or "").lower() == "look" for s in payload["ops"]):
            _attach_live_perception(wb, doc_p, out_batch, payload, touched_all)
        return out_batch

    target_doc = payload.get("doc") or doc_path
    op = str(payload.get("op") or payload.get("action") or "").strip().lower()

    # Stateless / folder-level / home-level ops that don't require loading a Canvas
    if op == "list_abbreviations":
        return {"ok": True, "abbreviations": list_expandable_abbreviations()}
    if op == "list_stylesheets":
        return {"ok": True, "stylesheets": list_stylesheets()}
    if op == "list_chemical_names":
        return {
            "ok": True,
            "names": list_known_chemical_names(str(payload.get("prefix", "")), limit=int(payload.get("limit", 40))),
            "spatial_shapes": list(SPATIAL_SHAPE_KINDS),
            "biomed_motifs": list(BIOMED_MOTIF_KINDS),
        }
    if op == "name_to_structure":
        return name_to_structure(
            str(payload.get("name") or payload.get("query") or ""),
            allow_online=bool(payload.get("allow_online", False)),
            home=home,
        )
    if op == "structure_to_name" and payload.get("smiles") and not target_doc:
        return structure_to_name(
            smiles=str(payload["smiles"]),
            allow_online=bool(payload.get("allow_online", False)),
            home=home,
        )
    if op == "chem_properties" and payload.get("smiles") and not target_doc:
        return compute_chem_properties(str(payload["smiles"]))
    if op == "copresence_state":
        return {"ok": True, **get_copresence_state(doc_path=target_doc, home=home)}
    if op == "ai_activity":
        return {
            "ok": True,
            **set_ai_activity(
                str(payload.get("status", "working")),
                label=str(payload.get("label", "")),
                actor=str(payload.get("actor", "ai")),
                doc_path=target_doc,
                home=home,
            ),
        }
    if op == "interrupt":
        return {
            "ok": True,
            **interrupt_ai_by_human(str(payload.get("reason", "human_takeover")), doc_path=target_doc, home=home),
        }
    if op == "resume":
        return {"ok": True, **resume_ai_activity(doc_path=target_doc, home=home)}
    if op == "vault_list":
        return {
            "ok": True,
            "assets": list_vault_assets(
                query=str(payload.get("query", "")),
                kind=payload.get("kind"),
                category=payload.get("category"),
                home=home,
            ),
        }
    if op == "vault_import":
        return import_to_asset_vault(
            payload["path"],
            alias=payload.get("alias"),
            category=str(payload.get("category", "化学结构")),
            tags=payload.get("tags"),
            dedup=bool(payload.get("dedup", True)),
            home=home,
        )
    if op == "vault_add":
        return add_asset_to_vault(
            payload.get("source") or payload.get("path") or payload.get("smiles") or "",
            alias=str(payload.get("alias", "")),
            category=str(payload.get("category", "自定义素材")),
            tags=payload.get("tags"),
            remove_white_bg=bool(payload.get("remove_white_bg", False)),
            default_width_bl=float(payload.get("default_width_bl", 3.4)),
            home=home,
        )
    if op == "vault_rename":
        return rename_vault_asset(str(payload["asset_id"]), str(payload["alias"]), home=home)
    if op == "vault_delete":
        ok_del = bool(delete_vault_asset(str(payload.get("asset_id") or payload.get("id") or ""), home=home))
        return {"ok": ok_del, "deleted": ok_del}
    if op == "nickname_list":
        return list_custom_nicknames(
            query=str(payload.get("query", "")),
            category=str(payload.get("category", "")),
            home=home,
        )
    if op == "nickname_delete":
        return delete_custom_nickname(str(payload.get("abbr") or payload.get("name") or ""), home=home)
    if op == "periodic_table":
        q = payload.get("element") or payload.get("symbol") or payload.get("number")
        if q is not None and str(q).strip() != "":
            return lookup_element(q)
        return get_periodic_table(
            category=payload.get("category"),
            query=str(payload.get("query", "")),
        )
    if op == "discover":
        return discover_capabilities(
            query=str(payload.get("query") or payload.get("intent") or ""),
            domain=str(payload.get("domain") or ""),
            limit=int(payload.get("limit", 8)),
            home=home,
        )
    if op == "motif_register":
        return register_custom_motif(
            str(payload.get("kind") or payload.get("name") or ""),
            dict(payload.get("spec") or {}),
            domain=str(payload.get("domain", "custom")),
            summary=str(payload.get("summary", "")),
            anchors=payload.get("anchors"),
            home=home,
        )
    if op == "motif_list":
        return {
            "ok": True,
            "builtin": MATERIALS_MOTIF_CATALOG,
            "custom": list_custom_motifs(
                domain=str(payload.get("domain", "")),
                query=str(payload.get("query", "")),
                home=home,
            ),
        }
    if op == "motif_delete":
        return delete_custom_motif(str(payload.get("kind") or payload.get("name") or ""), home=home)
    if op == "export_xyz" and not target_doc:
        return export_xyz_3d(
            str(payload.get("smiles") or payload.get("mol") or payload.get("target") or ""),
            payload["out_path"],
            force_field=str(payload.get("force_field", "MMFF94")),
            seed=int(payload.get("seed", 42)),
        )
    if op == "nickname_register" and payload.get("smiles") and not payload.get("mol"):
        return register_custom_nickname(
            str(payload.get("abbr") or payload.get("name") or ""),
            str(payload["smiles"]),
            category=str(payload.get("category", "custom")),
            note=str(payload.get("note", "")),
            density=float(payload["density"]) if payload.get("density") is not None else None,
            home=home,
        )
    if op == "office_extract":
        extracted = extract_chemdraw_from_container(payload["path"])
        return {"ok": True, "count": len(extracted), "extracted": extracted}
    if op == "book_bind_style":
        book_dir = Path(payload.get("book_dir") or (Path(target_doc).parent if target_doc else "."))
        return {"ok": True, "book": bind_book_style_from_file(book_dir, payload["sample_path"])}
    if op == "book_apply_style":
        return apply_book_style_to_doc(
            payload.get("doc") or target_doc,
            reset_overrides=bool(payload.get("reset_overrides", False)),
        )
    if op == "book_mark_override":
        return mark_doc_style_override(
            payload.get("doc") or target_doc,
            list(payload.get("fields") or ["palette", "scale"]),
            note=str(payload.get("note", "")),
        )
    if op == "book_scan_terms":
        book_dir = Path(payload.get("book_dir") or (Path(target_doc).parent if target_doc else "."))
        return {"ok": True, "matches": scan_book_terms(book_dir, str(payload["query"]))}
    if op == "book_replace_term":
        book_dir = Path(payload.get("book_dir") or (Path(target_doc).parent if target_doc else "."))
        return replace_book_term(book_dir, str(payload["old"]), str(payload["new"]))
    if op == "book_audit":
        book_dir = Path(payload.get("book_dir") or (Path(target_doc).parent if target_doc else "."))
        return audit_book_consistency(book_dir)
    if op == "elemental_analysis" and payload.get("smiles") and not target_doc:
        return compute_elemental_analysis(str(payload["smiles"]))

    wb, doc_p = _load_or_new_canvas(target_doc, preset=str(payload.get("preset") or "paper"))
    res, mutated = _run_single_op(wb, doc_p, payload, home=home)
    if mutated:
        _push_gesture_live_frame(wb, doc_p, payload, res, home=home)
    if mutated and doc_p is not None:
        _save_if_needed(wb, doc_p)
        res.setdefault("doc", str(doc_p))
    if mutated or op == "look":
        touched = _extract_touched_names(payload, res)
        _attach_live_perception(wb, doc_p, res, payload, touched, force=(op == "look"))
    return res


def _run_single_op(
    wb: Canvas,
    doc_p: Optional[Path],
    payload: Dict[str, Any],
    *,
    home: Optional[Union[str, Path]] = None,
) -> Tuple[Dict[str, Any], bool]:
    op = str(payload.get("op") or payload.get("action") or "").strip().lower()
    if not op:
        raise ValueError("Missing 'op' field.")

    # Read-only inspection / magnifier / snap ops
    if op == "som":
        mol_name = payload.get("mol") or payload.get("mol_name")
        if mol_name:
            return (
                render_mol_som(
                    wb,
                    str(mol_name),
                    out_png=payload.get("out_png"),
                    width_px=int(payload.get("width_px", 960)),
                    include_bonds=bool(payload.get("include_bonds", False)),
                ),
                False,
            )
        return (
            render_canvas_som(
                wb,
                out_png=payload.get("out_png"),
                width_px=int(payload.get("width_px", 1600)),
            ),
            False,
        )
    if op == "anchors":
        return {"ok": True, **extract_mol_anchors(wb, str(payload["mol"]))}, False
    if op == "snap":
        return (
            {
                "ok": True,
                **snap_point(
                    wb,
                    float(payload["x_bl"]),
                    float(payload["y_bl"]),
                    radius_bl=float(payload.get("radius_bl", 0.65)),
                    mol_name=payload.get("mol"),
                    prefer=payload.get("prefer"),
                ),
            },
            False,
        )
    if op == "list_proposals":
        return {"ok": True, "proposals": list_proposals(wb, pending_only=bool(payload.get("pending_only", True)))}, False
    if op == "list_demos":
        return {"ok": True, "demonstrations": get_recent_demonstrations(wb, limit=int(payload.get("limit", 5)))}, False
    if op == "elemental_analysis":
        target = payload.get("mol") or payload.get("smiles")
        return compute_elemental_analysis(str(target), wb=wb), False
    if op in ("set_stoich", "set_mol_stoich"):
        target_mol = str(payload.get("mol") or payload.get("target") or payload.get("name") or "")
        if not target_mol:
            raise ValueError("set_stoich requires 'mol' (molecule name on canvas).")
        res_st = set_mol_stoich(
            wb,
            target_mol,
            equiv=payload.get("equiv"),
            mmol=payload.get("mmol"),
            density=payload.get("density"),
            purity=payload.get("purity"),
            molarity=payload.get("molarity"),
            role=payload.get("role"),
            cas=payload.get("cas"),
            location=payload.get("location"),
            show_label=bool(payload.get("show_label", payload.get("show_equiv_label", False))),
            label_text=payload.get("label_text"),
        )
        return res_st, True
    if op == "inventory":
        from .inventory import (
            check_canvas_inventory,
            check_reagents,
            clear_inventory,
            import_inventory,
            inventory_status,
            search_inventory,
        )

        act = str(payload.get("action") or ("check_canvas" if not (payload.get("query") or payload.get("reagents") or payload.get("file_path")) else "search")).strip().lower()
        if act == "status":
            return inventory_status(home=home), False
        if act == "import":
            return import_inventory(str(payload.get("file_path") or payload.get("path") or ""), mode=str(payload.get("mode") or "replace"), home=home), False
        if act == "search":
            return (
                search_inventory(
                    str(payload.get("query") or ""),
                    cas=payload.get("cas"),
                    location=payload.get("location"),
                    in_stock_only=bool(payload.get("in_stock_only", False)),
                    limit=int(payload.get("limit", 12)),
                    group_by_cas=bool(payload.get("group_by_cas", True)),
                    home=home,
                ),
                False,
            )
        if act == "check":
            return check_reagents(list(payload.get("reagents") or []), home=home), False
        if act == "check_canvas":
            ann = bool(payload.get("annotate_mols", False))
            return check_canvas_inventory(wb, annotate_mols=ann, home=home), ann
        if act == "clear":
            return clear_inventory(home=home), False
        raise ValueError(f"Unknown inventory action {act!r}.")
    if op == "reaction_table":
        place_flag = bool(payload.get("place_on_canvas", False))
        lim_mmol = float(payload["limiting_mmol"]) if payload.get("limiting_mmol") is not None else None
        lim_mg = float(payload["limiting_mass_mg"]) if payload.get("limiting_mass_mg") is not None else None
        act_mg = float(payload["actual_yield_mg"]) if payload.get("actual_yield_mg") is not None else None
        return (
            generate_reaction_stoich_table(
                wb,
                limiting_mmol=lim_mmol,
                limiting_mass_mg=lim_mg,
                limiting_mol=payload.get("limiting_mol"),
                equiv_overrides=payload.get("equiv_overrides"),
                reagent_overrides=payload.get("reagent_overrides"),
                extra_reagents=payload.get("extra_reagents"),
                expected_yield_pct=float(payload.get("expected_yield_pct", 100.0)),
                actual_yield_mg=act_mg,
                place_on_canvas=place_flag,
            ),
            place_flag,
        )
    if op == "export_pub":
        out_base = (
            payload.get("out")
            or payload.get("out_base")
            or payload.get("out_path")
            or payload.get("path")
            or (doc_p.with_suffix("") if doc_p else Path("chemsmith_pub"))
        )
        return (
            export_publication_formats(
                wb,
                out_base,
                formats=payload.get("formats") or ("tiff", "pdf", "eps"),
                dpi=int(payload.get("dpi", 600)),
                column_width_mm=payload.get("column_width_mm"),
            ),
            False,
        )
    if op == "export_frames":
        out_dir = Path(payload.get("out_dir") or (doc_p.parent / f"{doc_p.stem}_frames" if doc_p else Path("frames")))
        stem = str(payload.get("stem") or (doc_p.stem.replace(".csmith", "") if doc_p else "figure"))
        return export_frame_sequence(wb, out_dir, stem=stem, emit_png=True, emit_pptx=True), False
    if op == "office_export_pptx":
        out_p = Path(payload.get("out") or payload.get("out_path") or payload.get("path") or (doc_p.with_suffix(".pptx") if doc_p else Path("figure.pptx")))
        return export_editable_pptx([wb], out_p, crop_vertical_white=bool(payload.get("crop_vertical_white", False))), False
    if op == "office_export_docx":
        out_p = Path(payload.get("out") or payload.get("out_path") or payload.get("path") or (doc_p.with_suffix(".docx") if doc_p else Path("figure.docx")))
        return export_editable_docx([wb], out_p, crop_vertical_white=bool(payload.get("crop_vertical_white", True))), False
    if op == "safe_crop":
        out_base = Path(payload.get("out") or payload.get("out_path") or payload.get("path") or (doc_p.with_name(f"{doc_p.stem}_cropped") if doc_p else Path("cropped")))
        return (
            export_safe_cropped_figure(
                wb,
                out_base,
                emit_cdx=bool(payload.get("emit_cdx", True)),
                emit_png=bool(payload.get("emit_png", True)),
            ),
            False,
        )

    # Mutating Core 1 / Core 2 / Core 3 surgical & physics ops
    if op == "grow":
        return (
            grow_substituent(
                wb,
                str(payload["mol"]),
                payload["atom_ref"],
                str(payload["group"]),
                bond_type=str(payload.get("bond_type", "single")),
                angle_deg=payload.get("angle_deg"),
                color=payload.get("color"),
                expand=bool(payload.get("expand", False)),
            ),
            True,
        )
    if op == "batch_modify":
        return (
            batch_modify_sites(
                wb,
                str(payload["mol"]),
                default_group=payload.get("default_group"),
                target_pattern=str(payload.get("target_pattern", "OH")),
                exceptions=payload.get("exceptions"),
                replacements=payload.get("replacements"),
                color=payload.get("color"),
            ),
            True,
        )
    if op == "expand":
        return expand_abbreviation(wb, str(payload["mol"]), payload["atom_ref"]), True
    if op == "contract":
        raw_refs = payload.get("atom_refs", payload.get("atom_ref", payload.get("atoms")))
        if raw_refs is None and payload.get("target"):
            from .top_journal_primitives import _get_mol_item, _match_nodes_by_semantic_query

            it_c, mol_c = _get_mol_item(wb, str(payload["mol"]))
            raw_refs = list(_match_nodes_by_semantic_query(wb, it_c, mol_c, str(payload["target"])))
        if raw_refs is None:
            raise ValueError("contract requires 'atom_refs' (list of atom indices/IDs) or 'target' (group name/SMARTS).")
        return (
            contract_group(
                wb,
                str(payload["mol"]),
                raw_refs,
                alias=payload.get("alias"),
            ),
            True,
        )
    if op == "electronic":
        feat = payload.get("feature")
        if feat is None:
            if payload.get("lone_pairs") or payload.get("lone_pair"):
                feat = "lone_pair"
            elif payload.get("radical"):
                feat = "radical"
            elif payload.get("charge") is not None:
                raw_c = payload["charge"]
                if isinstance(raw_c, str) and raw_c.strip() in ("+", "-", "2+", "2-"):
                    feat = raw_c.strip()
                else:
                    chg = int(raw_c)
                    feat = "+" if chg > 0 else ("-" if chg < 0 else "neutral")
            else:
                feat = "lone_pair"
        a_ref_e = payload.get("atom_ref")
        if a_ref_e is None:
            a_ref_e = payload.get("atom", payload.get("target"))
        return (
            add_electronic_feature(
                wb,
                str(payload["mol"]),
                a_ref_e,
                str(feat),
                pos=payload.get("pos", "auto"),
                color=str(payload.get("color", "black")),
            ),
            True,
        )
    if op == "special_bond":
        return (
            set_special_bond(
                wb,
                str(payload["mol"]),
                payload.get("u_ref", payload.get("u")),
                payload.get("v_ref", payload.get("v")),
                kind=str(payload.get("kind", "dative")),
                color=payload.get("color"),
            ),
            True,
        )
    if op == "cip":
        annotate = bool(payload.get("annotate", True))
        return compute_and_annotate_cip(wb, str(payload["mol"]), annotate=annotate, color=str(payload.get("color", "#1D4ED8"))), annotate
    if op == "reflow":
        return (
            auto_reflow_overlaps(
                wb,
                respect_locked=bool(payload.get("respect_locked", True)),
                min_gap_bl=float(payload.get("min_gap_bl", 0.35)),
                max_passes=int(payload.get("max_passes", 8)),
                target_names=payload.get("target_names"),
            ),
            True,
        )
    if op == "ripple":
        return (
            ripple_shift(
                wb,
                str(payload["anchor"]),
                dx_bl=payload.get("dx_bl"),
                min_gap_bl=float(payload.get("min_gap_bl", 0.65)),
                stretch_arrows=bool(payload.get("stretch_arrows", True)),
                respect_locked=bool(payload.get("respect_locked", True)),
                direction=str(payload.get("direction", "right")),
            ),
            True,
        )
    if op == "scope_grid":
        return (
            build_scope_grid(
                wb,
                list(payload["entries"]),
                core_smiles=payload.get("core_smiles"),
                cols=int(payload.get("cols", 4)),
                col_gap_bl=float(payload.get("col_gap_bl", 1.8)),
                row_gap_bl=float(payload.get("row_gap_bl", 2.0)),
                origin_bl=tuple(payload.get("origin_bl", (0.0, 0.0))),
                grid_name=str(payload.get("grid_name", "scope")),
                group_title=payload.get("group_title"),
                label_size=payload.get("label_size"),
            ),
            True,
        )
    if op == "route_flow":
        raw_steps = payload.get("steps")
        if raw_steps is None and payload.get("source") and payload.get("target"):
            raw_steps = [
                {"name": str(payload["source"])},
                {"name": str(payload["target"]), "above": payload.get("above") or payload.get("label") or "", "below": payload.get("below") or ""},
            ]
        return (
            build_route_flow(
                wb,
                list(raw_steps or []),
                max_width_bl=payload.get("max_width_bl"),
                style=str(payload.get("style", "snake")),
                arrow_len_bl=float(payload.get("arrow_len_bl", 2.6)),
                gap_bl=float(payload.get("gap_bl", 0.75)),
                row_gap_bl=float(payload.get("row_gap_bl", 2.4)),
                origin_bl=tuple(payload.get("origin_bl", (0.0, 0.0))),
                route_name=str(payload.get("route_name", "route")),
            ),
            True,
        )
    if op == "push_arrow":
        src_ref = payload.get("source", payload.get("from"))
        dst_ref = payload.get("target", payload.get("to"))
        mol_ctx = payload.get("mol")
        if mol_ctx:
            if isinstance(src_ref, int) or (isinstance(src_ref, str) and ":" not in src_ref):
                src_ref = f"{mol_ctx}:{src_ref}"
            if isinstance(dst_ref, int) or (isinstance(dst_ref, str) and ":" not in dst_ref):
                dst_ref = f"{mol_ctx}:{dst_ref}"
        elec = payload.get("electrons")
        if elec is None:
            st_s = str(payload.get("style") or "").strip().lower()
            elec = 1 if st_s in ("fishhook", "single", "half", "radical") else 2
        return (
            attach_curved_arrow(
                wb,
                src_ref,
                dst_ref,
                electrons=int(elec),
                bend_bl=payload.get("bend_bl"),
                auto_detour=bool(payload.get("auto_detour", True)),
                color=str(payload.get("color", "#1D4ED8")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "sync_arrows":
        n = sync_attached_arrows(wb)
        return {"ok": True, "synced": n}, n > 0
    if op == "ts_bond":
        return (
            add_ts_partial_bond(
                wb,
                str(payload["mol"]),
                payload.get("u_ref", payload.get("u")),
                payload.get("v_ref", payload.get("v")),
                add_dagger=bool(payload.get("add_dagger", True)),
                add_brackets=bool(payload.get("add_brackets", False)),
                color=str(payload.get("color", "#000000")),
            ),
            True,
        )
    if op == "propose":
        return propose_overlay(wb, list(payload["proposals"]), replace=bool(payload.get("replace", False))), True
    if op == "accept_proposal":
        return accept_proposal(wb, str(payload["proposal_id"])), True
    if op == "reject_proposal":
        return reject_proposal(wb, payload.get("proposal_id")), True
    if op == "focus_enter":
        sel_f = payload.get("selected_names") or payload.get("targets") or payload.get("names") or ([payload["target"]] if payload.get("target") else [])
        return enter_focus_scope(wb, list(sel_f)), True
    if op == "focus_exit":
        return exit_focus_scope(wb), True
    if op == "apply_demo":
        tgts_d = payload.get("target_names") or payload.get("targets") or payload.get("names") or ([payload["target"]] if payload.get("target") else [])
        return (
            apply_demonstration_to_peers(
                wb,
                list(tgts_d),
                demo_id=payload.get("demo_id"),
                respect_locked=bool(payload.get("respect_locked", True)),
            ),
            True,
        )
    # v1.0.0 ChemDraw Full-Parity Dual-Use Ops
    if op == "check_structure":
        return check_structure_full(wb, mol_name=payload.get("mol")), False
    if op == "chem_properties":
        target = payload.get("mol") or payload.get("smiles")
        return compute_chem_properties(str(target), wb=wb), False
    if op == "export_mol":
        out_p = Path(payload.get("out") or payload.get("out_path") or payload.get("path") or (doc_p.with_suffix(".sdf") if doc_p else Path("export.sdf")))
        mnames = payload.get("mol_names") or ([str(payload["mol"])] if payload.get("mol") else None)
        return export_mol_sdf(wb, out_p, mol_names=mnames, v3000=bool(payload.get("v3000", False))), False
    if op == "chain":
        return (
            grow_acyclic_chain(
                wb,
                length=int(payload.get("length", 6)),
                mol_name=payload.get("mol"),
                atom_ref=payload.get("atom_ref") if payload.get("atom_ref") is not None else payload.get("atom"),
                origin_bl=tuple(payload.get("origin_bl", (0.0, 0.0))),
                direction_deg=payload.get("direction_deg"),
                terminal_group=payload.get("terminal_group"),
                color=str(payload.get("color", "#000000")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "invert_stereo":
        a_ref_s = payload.get("atom_ref") if payload.get("atom_ref") is not None else payload.get("atom")
        return invert_stereocenter(wb, str(payload["mol"]), a_ref_s), True
    if op == "flip_ez":
        return flip_double_bond(wb, str(payload["mol"]), payload.get("bond_ref") or payload.get("bond")), True
    if op == "resolve_crossings":
        fp = tuple(payload["flip_pair"]) if payload.get("flip_pair") else None
        return resolve_bond_crossings(wb, str(payload["mol"]), flip_pair=fp), True
    if op == "orbital":
        return (
            add_orbital(
                wb,
                str(payload["mol"]),
                payload["atom_ref"],
                kind=str(payload.get("kind", "p")),
                angle_deg=payload.get("angle_deg"),
                shaded=bool(payload.get("shaded", True)),
                color=str(payload.get("color", "#1D4ED8")),
                phase2_color=str(payload.get("phase2_color", "#DC2626")),
                length_bl=float(payload.get("length_bl", 0.88)),
            ),
            True,
        )
    if op == "delocalized_ring":
        return (
            add_delocalized_ring(
                wb,
                str(payload["mol"]),
                ring_id=str(payload.get("ring_id", "R1")),
                style=str(payload.get("style", "circle")),
                atom_refs=payload.get("atom_refs"),
                strip_kekule=bool(payload.get("strip_kekule", False)),
                color=str(payload.get("color", "#000000")),
            ),
            True,
        )
    if op == "bezier":
        return (
            add_bezier_curve(
                wb,
                [tuple(p) for p in payload["points_bl"]],
                closed=bool(payload.get("closed", False)),
                color=str(payload.get("color", "#334155")),
                fill=payload.get("fill"),
                dashed=bool(payload.get("dashed", False)),
                arrow_head=bool(payload.get("arrow_head", False)),
                line_width=float(payload.get("line_width", 1.4)),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "polymer":
        return (
            add_polymer_repeat(
                wb,
                str(payload["mol"]),
                repeat_label=str(payload.get("repeat_label", "n")),
                n_value=payload.get("n_value"),
                color=str(payload.get("color", "#000000")),
            ),
            True,
        )
    if op == "map_reaction":
        return (
            map_reaction_changes(
                wb,
                str(payload["reactant"]),
                str(payload["product"]),
                highlight=bool(payload.get("highlight", True)),
                broken_color=str(payload.get("broken_color", "#DC2626")),
                formed_color=str(payload.get("formed_color", "#1D4ED8")),
            ),
            bool(payload.get("highlight", True)),
        )
    if op == "import_mol":
        return (
            import_mol_sdf(
                wb,
                payload.get("path") or payload.get("molblock"),
                name_prefix=payload.get("name_prefix"),
                origin_bl=tuple(payload.get("origin_bl", (0.0, 0.0))),
                cols=int(payload.get("cols", 4)),
            ),
            True,
        )
    if op == "import_inchi":
        return (
            import_inchi(
                wb,
                str(payload["inchi"]),
                name=payload.get("name"),
                origin_bl=tuple(payload.get("origin_bl", (0.0, 0.0))),
            ),
            True,
        )
    if op == "biopolymer":
        orig_bp = payload.get("origin_bl")
        if orig_bp is None:
            orig_bp = payload.get("at_bl") or (0.0, 0.0)
        return (
            build_biopolymer(
                wb,
                str(payload["sequence"]),
                kind=str(payload.get("kind", "auto")),
                mode=str(payload.get("mode", "structure")),
                origin_bl=tuple(orig_bp),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "apply_stylesheet":
        style_key = str(payload.get("style_id") or payload.get("style") or payload.get("name") or "").strip()
        if not style_key:
            raise ValueError("apply_stylesheet requires 'style' (or 'style_id'), e.g. 'acs_1996', 'angew', 'nature', 'ppt_16_9'.")
        return (
            apply_stylesheet(
                wb,
                style_key,
                rescale_geometry=bool(payload.get("rescale_geometry", True)),
                monochrome=payload.get("monochrome"),
            ),
            True,
        )
    if op == "renumber":
        return (
            renumber_compounds(
                wb,
                start=int(payload.get("start", 1)),
                series_prefix=str(payload.get("series_prefix", "")),
                style=str(payload.get("style", "numeric")),
                create_missing=bool(payload.get("create_missing", False)),
                update_text_refs=bool(payload.get("update_text_refs", True)),
            ),
            True,
        )

    # v1.1.0 Top-Journal Visuals, Biomed Motifs, Name<->Structure, Markush & Layer Control
    if op in ("place_named", "add_mol", "place_mol"):
        has_explicit_query = bool(payload.get("smiles") or payload.get("query") or payload.get("structure"))
        mol_source = str(
            payload.get("smiles")
            or payload.get("query")
            or payload.get("structure")
            or payload.get("name")
            or ""
        )
        item_alias = (
            payload.get("as")
            or payload.get("item_name")
            or payload.get("mol_name")
            or (payload.get("name") if has_explicit_query else None)
        )
        res_pn = place_named_structure(
            wb,
            mol_source,
            item_name=item_alias,
            at_bl=payload.get("at_bl"),
            right_of=payload.get("right_of"),
            left_of=payload.get("left_of"),
            below=payload.get("below"),
            above=payload.get("above"),
            align_cx=payload.get("align_cx"),
            align_y=payload.get("align_y"),
            gap_bl=float(payload.get("gap_bl", 1.6)),
            orient=payload.get("orient"),
            align_pose_to=payload.get("align_pose_to"),
            rotate_deg=float(payload.get("rotate_deg", 0.0)),
            flip_h=bool(payload.get("flip_h", False)),
            flip_v=bool(payload.get("flip_v", False)),
            explicit_me=bool(payload.get("explicit_me", False)),
            abbreviate=payload.get("abbreviate"),
            counterion=payload.get("counterion"),
            color=payload.get("color") or payload.get("skeleton_color"),
            view_3d=payload.get("view_3d"),
            azimuth_deg=payload.get("azimuth_deg"),
            elevation_deg=payload.get("elevation_deg"),
            roll_deg=payload.get("roll_deg"),
            perspective=payload.get("perspective"),
            allow_online=bool(payload.get("allow_online", False)),
            home=home,
        )
        if res_pn.get("ok") and any(
            payload.get(k) is not None
            for k in ("equiv", "mmol", "density", "purity", "molarity", "role", "cas", "location", "show_equiv_label")
        ):
            placed_name = str(res_pn.get("item") or res_pn.get("name") or item_alias or "")
            if placed_name:
                st_res = set_mol_stoich(
                    wb,
                    placed_name,
                    equiv=payload.get("equiv"),
                    mmol=payload.get("mmol"),
                    density=payload.get("density"),
                    purity=payload.get("purity"),
                    molarity=payload.get("molarity"),
                    role=payload.get("role"),
                    cas=payload.get("cas"),
                    location=payload.get("location"),
                    show_label=bool(payload.get("show_equiv_label", payload.get("show_label", False))),
                    label_text=payload.get("stoich_label"),
                )
                res_pn["stoich"] = st_res["stoich"]
        return res_pn, bool(res_pn.get("ok"))
    if op == "structure_to_name":
        return (
            structure_to_name(
                wb=wb,
                mol_name=payload.get("mol"),
                smiles=payload.get("smiles"),
                allow_online=bool(payload.get("allow_online", False)),
                home=home,
            ),
            False,
        )
    if op == "style_substructure":
        return (
            style_substructure(
                wb,
                str(payload["mol"]),
                match=payload.get("match"),
                atoms=payload.get("atoms"),
                bonds=payload.get("bonds"),
                ring=payload.get("ring"),
                color=payload.get("color"),
                bold=bool(payload.get("bold", False)),
                bold_label=bool(payload.get("bold_label", False)),
                bond_style=payload.get("bond_style"),
                include_connecting_bond=bool(payload.get("include_connecting_bond", True)),
                bond_color_mode=str(payload.get("bond_color_mode", "full")),
                glow_color=payload.get("glow_color") or payload.get("glow"),
                glow_mode=str(payload.get("glow_mode", "auto")),
                glow_opacity=float(payload.get("glow_opacity", 0.28)),
                glow_width_bl=float(payload.get("glow_width_bl", 0.36)),
                glow_label=payload.get("glow_label"),
            ),
            True,
        )
    if op == "bond_cut":
        return (
            add_bond_cut(
                wb,
                str(payload["mol"]),
                payload["bond_ref"],
                style=str(payload.get("style", "wavy")),
                color=str(payload.get("color", "#DC2626")),
                label=payload.get("label"),
                length_bl=float(payload.get("length_bl", 0.92)),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "spatial_shape":
        return (
            add_spatial_shape(
                wb,
                str(payload.get("kind", "pocket")),
                target=payload.get("target"),
                at_bl=payload.get("at_bl"),
                side=str(payload.get("side", "behind")),
                width_bl=float(payload.get("width_bl", 3.8)),
                height_bl=float(payload.get("height_bl", 2.6)),
                angle_deg=float(payload.get("angle_deg", 0.0)),
                color=str(payload.get("color", "#3B82F6")),
                fill_opacity=float(payload.get("fill_opacity", 0.16)),
                stroke=payload.get("stroke"),
                dashed=bool(payload.get("dashed", False)),
                label=payload.get("label"),
                layer=str(payload.get("layer", "bg")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "biomed_motif":
        return (
            add_biomed_motif(
                wb,
                str(payload.get("kind", "pill")),
                target=payload.get("target"),
                at_bl=payload.get("at_bl"),
                side=str(payload.get("side", "right")),
                size_bl=float(payload.get("size_bl", 2.6)),
                width_bl=float(payload["width_bl"]) if payload.get("width_bl") is not None else None,
                height_bl=float(payload["height_bl"]) if payload.get("height_bl") is not None else None,
                angle_deg=float(payload["angle_deg"]) if payload.get("angle_deg") is not None else None,
                color=payload.get("color"),
                accent=payload.get("accent"),
                label=payload.get("label"),
                layer=payload.get("layer"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "sphere_cap":
        a_ref_sc = payload.get("atom_ref") if payload.get("atom_ref") is not None else payload.get("atom")
        return (
            attach_sphere_cap(
                wb,
                str(payload["mol"]),
                a_ref_sc,
                str(payload["label"]) if ("label" in payload and payload["label"] is not None) else None,
                shape=str(payload.get("shape", "sphere")),
                color=str(payload.get("color", "#2563EB")),
                border_color=payload.get("border_color"),
                bond_color=payload.get("bond_color"),
                bond_style=str(payload.get("bond_style", "")),
                radius_bl=float(payload["radius_bl"]) if payload.get("radius_bl") is not None else None,
                stem_length_bl=float(payload["stem_length_bl"]) if payload.get("stem_length_bl") is not None else None,
                dir_hint=payload.get("dir", "auto"),
                label_color=str(payload.get("label_color", "#FFFFFF")),
                label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
                label_bold=bool(payload.get("label_bold", True)),
                line_width=float(payload.get("line_width", 1.15)),
                flip_c6=bool(payload.get("flip_c6", False)),
                replace=payload.get("replace") if "replace" in payload else None,
            ),
            True,
        )
    if op == "enumerate_r_groups":
        return (
            enumerate_r_groups(
                wb,
                str(payload["template_mol"]),
                list(payload["variants"]),
                cols=int(payload.get("cols", 3)),
                col_gap_bl=float(payload.get("col_gap_bl", 2.4)),
                row_gap_bl=float(payload.get("row_gap_bl", 2.4)),
                origin_bl=payload.get("origin_bl"),
                highlight_color=payload.get("highlight_color"),
                glow_color=payload.get("glow_color"),
                group_title=payload.get("group_title"),
                remove_template=bool(payload.get("remove_template", False)),
            ),
            True,
        )
    if op == "variable_attach":
        return (
            add_variable_attachment(
                wb,
                str(payload["mol"]),
                str(payload.get("group", "R")),
                ring_id=str(payload.get("ring_id", "R1")),
                angle_deg=float(payload.get("angle_deg", 0.0)),
                length_bl=float(payload.get("length_bl", 1.55)),
                color=str(payload.get("color", "#000000")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "eta_coord":
        return (
            add_eta_coordination(
                wb,
                str(payload["mol"]),
                str(payload.get("metal", "Pd")),
                ring_id=str(payload.get("ring_id", "R1")),
                angle_deg=float(payload.get("angle_deg", 90.0)),
                distance_bl=float(payload.get("distance_bl", 1.65)),
                dashed=bool(payload.get("dashed", False)),
                color=str(payload.get("color", "#000000")),
                add_ring_circle=bool(payload.get("add_ring_circle", True)),
                hapticity=payload.get("hapticity"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "enantiomer":
        return (
            invert_enantiomer(
                wb,
                str(payload["mol"]),
                mode=str(payload.get("mode", "invert")),
                clone_name=payload.get("clone_name") or payload.get("as"),
                gap_bl=float(payload.get("gap_bl", 2.2)),
                label=payload.get("label"),
            ),
            True,
        )
    if op == "atom_numbers":
        return (
            toggle_atom_numbers(
                wb,
                str(payload["mol"]),
                show=bool(payload.get("show", True)),
                prefix=str(payload.get("prefix", "")),
                start=int(payload.get("start", 1)),
                color=str(payload.get("color", "#2563EB")),
                carbons_only=bool(payload.get("carbons_only", False)),
            ),
            True,
        )
    if op == "group":
        g_names = payload.get("names") or payload.get("targets") or []
        return group_items(wb, list(g_names), group_name=payload.get("group_name") or payload.get("name")), True
    if op == "ungroup":
        return ungroup_items(wb, str(payload.get("target") or payload.get("group_name") or payload.get("name") or "")), True
    if op == "reorder_z":
        rz_tgts = payload.get("targets")
        if rz_tgts is None and payload.get("target"):
            rz_tgts = [str(payload["target"])]
        rz_act = str(payload.get("action") or payload.get("position") or "front")
        return reorder_z(wb, rz_tgts or [], action=rz_act), True
    if op == "object_anchors":
        return get_object_anchors(wb, str(payload.get("target") or payload.get("item") or payload.get("mol") or "")), False
    if op == "snap_attach":
        sa_mode = str(payload.get("mode", "move_to_anchor")).strip().lower()
        if sa_mode in ("touch", "snap", "move", "align"):
            sa_mode = "move_to_anchor"
        return (
            snap_attach(
                wb,
                payload["source"],
                payload["target"],
                mode=sa_mode,
                gap_bl=float(payload.get("gap_bl", 0.0)),
                offset_bl=tuple(payload.get("offset_bl", (0.0, 0.0))),
                bond_style=str(payload.get("bond_style", "solid")),
                color=str(payload.get("color", "#000000")),
                label=payload.get("label"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "align_items":
        return (
            align_items(
                wb,
                list(payload["names"]),
                mode=str(payload.get("mode", "center_y")),
                reference=str(payload.get("reference", "first")),
            ),
            True,
        )
    if op == "distribute_items":
        return (
            distribute_items(
                wb,
                list(payload["names"]),
                mode=str(payload.get("mode", "horiz_gaps")),
                gap_bl=float(payload["gap_bl"]) if payload.get("gap_bl") is not None else None,
            ),
            True,
        )
    if op == "align_grid":
        return (
            align_grid(
                wb,
                list(payload["names"]),
                cols=int(payload.get("cols", 3)),
                col_gap_bl=float(payload.get("col_gap_bl", 1.8)),
                row_gap_bl=float(payload.get("row_gap_bl", 1.6)),
                row_align=str(payload.get("row_align", "ring_center_y")),
            ),
            True,
        )
    if op == "vault_save_selection":
        vs_names = payload.get("names") or payload.get("targets") or ([payload["target"]] if payload.get("target") else [])
        return (
            save_canvas_selection_to_vault(
                wb,
                list(vs_names),
                alias=str(payload.get("alias", "")),
                category=str(payload.get("category", "我的画布组件")),
                tags=payload.get("tags"),
                home=home,
            ),
            False,
        )
    if op == "vault_place":
        res_vp = place_vault_asset(
            wb,
            str(payload.get("asset") or payload.get("alias") or payload.get("id") or ""),
            target=payload.get("target"),
            side=str(payload.get("side", "right")),
            at_bl=payload.get("at_bl"),
            width_bl=float(payload["width_bl"]) if payload.get("width_bl") is not None else None,
            name=payload.get("name"),
            home=home,
        )
        return res_vp, bool(res_vp.get("ok"))

    # Native Workbench top-journal primitives exposed directly in unified dispatch
    if op == "energy_profile":
        bl = max(1.0, float(wb.bond_length or 25.2))
        at_pt = tuple(float(v) * bl for v in payload["at_bl"][:2]) if payload.get("at_bl") else None
        raw_paths = payload.get("paths") or payload.get("pathways") or payload.get("states") or payload.get("steps") or []
        ep_kw: Dict[str, Any] = {}
        for rk in ("below", "above", "right_of", "left_of"):
            if payload.get(rk):
                ep_kw[rk] = wb.get(str(payload[rk]))
        if ep_kw:
            ep_kw["gap"] = float(payload.get("gap_bl", 1.2)) * bl
        h = wb.energy_profile(
            raw_paths,
            at=at_pt,
            width=float(payload.get("width_bl", 12.0)) * bl,
            height=float(payload.get("height_bl", 6.5)) * bl,
            title=payload.get("title"),
            y_label=str(payload.get("y_label", "Δ*G* (kcal/mol)")),
            x_label=str(payload.get("x_label", "Reaction Coordinate")),
            style=str(payload.get("style", "step")),
            show_zero_line=bool(payload.get("show_zero_line", True)),
            font_size=float(payload.get("font_size", 9.5)),
            name=payload.get("name"),
            **ep_kw,
        )
        return {"ok": True, "name": h.name}, True
    if op == "scale_axis":
        bl = max(1.0, float(wb.bond_length or 25.2))
        at_pt = tuple(float(v) * bl for v in payload["at_bl"][:2]) if payload.get("at_bl") else None
        norm_entries = []
        for ent in list(payload.get("entries") or []):
            if isinstance(ent, dict):
                e_copy = dict(ent)
                if "value" not in e_copy:
                    e_copy["value"] = e_copy.get("pos", e_copy.get("x", 0.0))
                norm_entries.append(e_copy)
        h = wb.scale_axis(
            norm_entries,
            at=at_pt,
            length=float(payload.get("length_bl", 12.0)) * bl,
            unit=str(payload.get("unit", "")),
            title=payload.get("title"),
            name=payload.get("name"),
        )
        return {"ok": True, "name": h.name}, True
    if op == "screening_table":
        bl = max(1.0, float(wb.bond_length or 25.2))
        at_pt = tuple(float(v) * bl for v in payload["at_bl"][:2]) if payload.get("at_bl") else None
        default_rw = max(0.75, float(wb.line_width or 1.0) * 1.1)
        h = wb.table(
            list(payload["headers"]),
            list(payload["rows"]),
            at=at_pt,
            below=wb.get(str(payload["below"])) if payload.get("below") else None,
            above=wb.get(str(payload["above"])) if payload.get("above") else None,
            right_of=wb.get(str(payload["right_of"])) if payload.get("right_of") else None,
            gap=float(payload.get("gap_bl", 0.8)) * bl,
            two_column=payload.get("two_column", False),
            title=payload.get("title"),
            footnotes=payload.get("footnotes"),
            col_aligns=payload.get("col_aligns"),
            highlight_rows=payload.get("highlight_rows"),
            header_bg=str(payload.get("header_bg", "#EDEDED")),
            highlight_bg=str(payload.get("highlight_bg", "#EFF5FB")),
            zebra=bool(payload.get("zebra", False)),
            min_width=float(payload["min_width_bl"]) * bl if payload.get("min_width_bl") is not None else None,
            size=float(payload["size"]) if payload.get("size") is not None else None,
            header_size=float(payload["header_size"]) if payload.get("header_size") is not None else None,
            footnote_size=float(payload["footnote_size"]) if payload.get("footnote_size") is not None else None,
            font_family=payload.get("font_family") or payload.get("font"),
            rule_width=float(payload.get("rule_width", default_rw)),
            mid_rule_width=float(payload.get("mid_rule_width", max(0.55, default_rw * 0.72))),
            col_pad_x=float(payload.get("col_pad_x", 10.0)),
            row_pad_y=float(payload.get("row_pad_y", 4.5)),
            name=payload.get("name"),
        )
        return {"ok": True, "name": h.name}, True
    if op == "scientific_icon":
        bl = max(1.0, float(wb.bond_length or 25.2))
        at_pt = tuple(float(v) * bl for v in payload["at_bl"][:2]) if payload.get("at_bl") else None
        h = wb.icon(
            str(payload.get("icon") or payload.get("kind") or "led"),
            at=at_pt if (at_pt is not None or not any(payload.get(k) for k in ("above", "below", "right_of", "left_of"))) else None,
            above=wb.get(str(payload["above"])) if payload.get("above") else None,
            below=wb.get(str(payload["below"])) if payload.get("below") else None,
            right_of=wb.get(str(payload["right_of"])) if payload.get("right_of") else None,
            left_of=wb.get(str(payload["left_of"])) if payload.get("left_of") else None,
            gap=float(payload.get("gap_bl", 0.35)) * bl,
            size=float(payload.get("size_bl", 1.35)) * bl,
            color=payload.get("color"),
            accent=payload.get("accent"),
            label=payload.get("label"),
            name=payload.get("name"),
        )
        if payload.get("align_y"):
            b_ay = wb.get(str(payload["align_y"])).bbox
            b_cur = h.bbox
            dy_ic = 0.5 * (b_ay[1] + b_ay[3]) - 0.5 * (b_cur[1] + b_cur[3])
            h._item.translate(0.0, dy_ic)
        bb_ic = h.bbox
        return {
            "ok": True,
            "name": h.name,
            "bbox_bl": [round(bb_ic[0] / bl, 2), round(bb_ic[1] / bl, 2), round(bb_ic[2] / bl, 2), round(bb_ic[3] / bl, 2)],
        }, True
    if op == "divider":
        bl = max(1.0, float(wb.bond_length or 25.2))
        btw = None
        if payload.get("between") and len(payload["between"]) == 2:
            btw = (wb.get(str(payload["between"][0])), wb.get(str(payload["between"][1])))
        elif payload.get("targets") and len(payload["targets"]) >= 2:
            btw = (wb.get(str(payload["targets"][0])), wb.get(str(payload["targets"][1])))
        x0_pt = float(payload["x0_bl"]) * bl if payload.get("x0_bl") is not None else None
        x1_pt = float(payload["x1_bl"]) * bl if payload.get("x1_bl") is not None else None
        y_pt = float(payload["y_bl"]) * bl if payload.get("y_bl") is not None else None
        if payload.get("match_width_of"):
            m_it = wb.get(str(payload["match_width_of"]))
            mbb = m_it.bbox() if callable(getattr(m_it, "bbox", None)) else m_it.bbox
            x0_pt, x1_pt = float(mbb[0]), float(mbb[2])
            if y_pt is None and payload.get("above"):
                a_it = wb.get(str(payload["above"]))
                abb = a_it.bbox() if callable(getattr(a_it, "bbox", None)) else a_it.bbox
                y_pt = float(abb[1]) - float(payload.get("gap_bl", 0.5)) * bl
        eff_dlw = float(payload["line_width"]) if payload.get("line_width") is not None else max(0.60, float(wb.line_width or 0.9))
        h = wb.divider(
            between=btw,
            orient=str(payload.get("orient", "h")),
            x=float(payload["x_bl"]) * bl if payload.get("x_bl") is not None else None,
            y=y_pt,
            x0=x0_pt,
            x1=x1_pt,
            y0=float(payload["y0_bl"]) * bl if payload.get("y0_bl") is not None else None,
            y1=float(payload["y1_bl"]) * bl if payload.get("y1_bl") is not None else None,
            dashed=bool(payload.get("dashed", False)),
            label=payload.get("label") or payload.get("title"),
            label_pos=str(payload.get("label_pos", "center")),
            label_color=payload.get("label_color"),
            color=str(payload.get("color", "#64748B")),
            line_width=eff_dlw,
            name=payload.get("name"),
        )
        return {"ok": True, "name": h.name}, True
    if op == "add_text":
        bl = max(1.0, float(wb.bond_length or 25.2))
        at_pt = tuple(float(v) * bl for v in payload["at_bl"][:2]) if payload.get("at_bl") else None
        btw_raw = payload.get("between")
        btw_pair = (
            (wb.get(str(btw_raw[0])), wb.get(str(btw_raw[1])))
            if isinstance(btw_raw, (list, tuple)) and len(btw_raw) >= 2
            else None
        )
        tgt_h = wb.get(str(payload["target"])) if payload.get("target") else None
        side_s = str(payload.get("side") or "").strip().lower()
        below_h = wb.get(str(payload["below"])) if payload.get("below") else (tgt_h if tgt_h and side_s in ("bottom", "below", "down", "") else None)
        above_h = wb.get(str(payload["above"])) if payload.get("above") else (tgt_h if tgt_h and side_s in ("top", "above", "up") else None)
        right_h = wb.get(str(payload["right_of"])) if payload.get("right_of") else (tgt_h if tgt_h and side_s in ("right", "right_of") else None)
        left_h = wb.get(str(payload["left_of"])) if payload.get("left_of") else (tgt_h if tgt_h and side_s in ("left", "left_of") else None)
        is_plain = bool(payload.get("plain_text", False) or payload.get("literal", False))
        eff_auto_chem = False if is_plain else bool(payload.get("auto_chem", True))
        h = wb.text(
            str(payload.get("content") or payload.get("text") or ""),
            at=at_pt,
            below=below_h,
            above=above_h,
            between=btw_pair,
            right_of=right_h,
            left_of=left_h,
            align_left=wb.get(str(payload["align_left"])) if payload.get("align_left") else None,
            align_right=wb.get(str(payload["align_right"])) if payload.get("align_right") else None,
            align_cx=wb.get(str(payload["align_cx"])) if payload.get("align_cx") else None,
            align_y=wb.get(str(payload["align_y"])) if payload.get("align_y") else None,
            gap=float(payload.get("gap_bl", 0.5)) * bl,
            size=float(payload["size"]) if payload.get("size") is not None else None,
            bold=bool(payload.get("bold", False)),
            italic=bool(payload.get("italic", False)),
            color=str(payload.get("color", "#000000")),
            font_family=payload.get("font_family") or payload.get("font"),
            just=payload.get("just") or payload.get("align"),
            auto_chem=eff_auto_chem,
            literal=is_plain,
            name=payload.get("name") or payload.get("as"),
        )
        return {"ok": True, "name": h.name}, True
    if op == "add_box":
        bl = max(1.0, float(wb.bond_length or 25.2))
        tgts = [wb.get(str(t)) for t in (payload.get("targets") or [])] or None
        at_pt = tuple(float(v) * bl for v in payload["at_bl"][:2]) if payload.get("at_bl") else None
        h = wb.box(
            tgts,
            at=at_pt,
            width=float(payload["width_bl"]) * bl if payload.get("width_bl") is not None else None,
            height=float(payload["height_bl"]) * bl if payload.get("height_bl") is not None else None,
            padding=float(payload.get("padding_bl", 0.45)) * bl,
            fill=payload.get("fill"),
            fill_opacity=float(payload.get("fill_opacity", 1.0)),
            border=payload.get("border", "#334155"),
            line_width=float(payload["line_width"]) if payload.get("line_width") is not None else None,
            dashed=bool(payload.get("dashed", False)),
            rounded=bool(payload.get("rounded", True)),
            shape=str(payload.get("shape", "rect")),
            label=payload.get("label"),
            label_pos=str(payload.get("label_pos", "auto")),
            label_color=str(payload.get("label_color", "#0F172A")),
            label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
            name=payload.get("name"),
        )
        return {"ok": True, "name": h.name}, True
    if op == "add_arrow":
        bl = max(1.0, float(wb.bond_length or 25.2))
        def _arr_ep(v):
            if isinstance(v, (list, tuple)) and len(v) >= 2:
                return (float(v[0]) * bl, float(v[1]) * bl)
            return wb.get(str(v))
        eff_lw = float(payload["line_width"]) if payload.get("line_width") is not None else None
        eff_hs = int(payload["head_size"]) if payload.get("head_size") is not None else None
        h = wb.arrow(
            _arr_ep(payload.get("source", payload.get("from"))),
            _arr_ep(payload.get("target", payload.get("to"))),
            above=payload.get("above"),
            below=payload.get("below"),
            style=str(payload.get("style", "solid")),
            color=str(payload.get("color", "#000000")),
            gap=float(payload.get("gap_bl", 0.55)) * bl,
            line_width=eff_lw,
            head_size=eff_hs,
            label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
            name=payload.get("name"),
        )
        return {"ok": True, "name": h.name}, True
    if op == "branch_arrow":
        if payload.get("arrow"):
            h = wb.branch_at(
                wb.get(str(payload["arrow"])),
                t=float(payload.get("t", 0.5)),
                direction=str(payload.get("direction", "enter")),
                from_pt=payload.get("from_label") or payload.get("from"),
                to=payload.get("to_label") or payload.get("to"),
                side=str(payload.get("side", "outside")),
                label=payload.get("label"),
                color=payload.get("color"),
                name=payload.get("name"),
            )
            return {"ok": True, "name": h.name}, True
        h = wb.arrow(
            wb.get(str(payload["source"])),
            wb.get(str(payload["target"])),
            above=payload.get("above") or payload.get("label"),
            below=payload.get("below"),
            color=str(payload.get("color", "#000000")),
            name=payload.get("name"),
        )
        return {"ok": True, "name": h.name}, True
    if op == "set_label":
        from .surgical import _resolve_atom_ref

        item_sl = wb.get(str(payload["mol"]))
        raw_item = getattr(item_sl, "_item", item_sl)
        mol_sl = getattr(item_sl, "mol", None)
        if mol_sl is None:
            raise ValueError(f"Item '{payload['mol']}' is not a molecule.")
        tgt_raw = (
            payload.get("target")
            if payload.get("target") is not None
            else (
                payload.get("atom_ref")
                if payload.get("atom_ref") is not None
                else (
                    payload.get("atom")
                    if payload.get("atom") is not None
                    else (payload.get("site") if payload.get("site") is not None else payload.get("old", ""))
                )
            )
        )
        resolved_tgt = tgt_raw
        if isinstance(tgt_raw, int) or (isinstance(tgt_raw, str) and tgt_raw.strip().isdigit()):
            resolved_tgt = _resolve_atom_ref(wb, raw_item, mol_sl, int(tgt_raw))
        else:
            try:
                resolved_tgt = _resolve_atom_ref(wb, raw_item, mol_sl, tgt_raw)
            except Exception:
                resolved_tgt = str(tgt_raw)
        mol_sl.set_label(
            str(resolved_tgt),
            str(payload.get("label") or payload.get("new") or ""),
            color=payload.get("color"),
            all_matches=bool(payload.get("all_matches", False)),
        )
        mol_sl._stamp_recipe = None
        return {"ok": True, "mol": str(payload["mol"]), "node": str(resolved_tgt)}, True
    if op == "atom_dot":
        return (
            add_atom_dot(
                wb,
                str(payload["mol"]),
                payload.get("atoms", payload.get("atom_ref")),
                color=str(payload.get("color", "#DC2626")),
                radius_bl=float(payload.get("radius_bl", 0.14)),
                hollow=bool(payload.get("hollow", False)),
                border_color=str(payload.get("border_color", "#FFFFFF")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "noncovalent":
        from .physics_layout import _resolve_chemical_anchor_pt

        def _nc_endpoint(ep):
            if isinstance(ep, str) and ":" in ep:
                pt_xy, _ = _resolve_chemical_anchor_pt(wb, ep)
                return pt_xy
            if isinstance(ep, (list, tuple)) and len(ep) == 2:
                bl_nc = max(1.0, float(wb.bond_length or 25.2))
                return (float(ep[0]) * bl_nc, float(ep[1]) * bl_nc)
            return ep

        h = wb.noncovalent(
            _nc_endpoint(payload.get("source", payload.get("from"))),
            _nc_endpoint(payload.get("target", payload.get("to"))),
            kind=str(payload.get("kind", "hbond")),
            label=payload.get("label"),
            color=str(payload.get("color", "#2563EB")),
            name=payload.get("name"),
        )
        return {"ok": True, "name": h.name}, True
    if op == "fork_arrow":
        src_h = wb.get(str(payload["source"]))
        dst_hs = [wb.get(str(t)) for t in list(payload["targets"])]
        h = wb.fork(
            src_h,
            dst_hs,
            labels=payload.get("labels"),
            color=str(payload.get("color", "#000000")),
            name=payload.get("name"),
        )
        return {"ok": True, "name": h.name}, True

    # v0.8.5 Reaction Workflow, Custom Nicknames, 3D Depth Fading & Enhanced Stereochemistry
    if op == "derive_step":
        return (
            derive_reaction_step(
                wb,
                str(payload.get("source") or payload.get("mol") or ""),
                product_name=payload.get("product_name") or payload.get("as"),
                above=payload.get("above"),
                below=payload.get("below"),
                arrow_kind=str(payload.get("arrow_kind") or payload.get("style") or "solid"),
                gap_bl=float(payload.get("gap_bl", 0.75)),
                min_arrow_bl=float(payload.get("min_arrow_bl", 2.8)),
                replace=payload.get("replace"),
                grow=payload.get("grow"),
                invert_sites=payload.get("invert_sites"),
                highlight_color=payload.get("highlight_color") or payload.get("color"),
                bold_new=bool(payload.get("bold_new", False)),
                product_label=payload.get("product_label") or payload.get("label"),
                yield_note=payload.get("yield_note") or payload.get("yield"),
                arrow_color=str(payload.get("arrow_color", "#000000")),
            ),
            True,
        )
    if op == "cleanup_reaction":
        return (
            cleanup_reaction(
                wb,
                item_names=payload.get("names") or payload.get("items"),
                gap_bl=float(payload.get("gap_bl", 0.75)),
                plus_gap_bl=float(payload.get("plus_gap_bl", 0.45)),
                min_arrow_bl=float(payload.get("min_arrow_bl", 2.6)),
                arrow_pad_bl=float(payload.get("arrow_pad_bl", 0.8)),
                align_mode=str(payload.get("align_mode", "ring_center_y")),
            ),
            True,
        )
    if op == "align_substructure":
        return (
            align_substructure(
                wb,
                list(payload.get("targets") or payload.get("names") or []),
                anchor=str(payload.get("anchor", "mcs")),
                axis=str(payload.get("axis", "y")),
                reference=str(payload.get("reference", "first")),
                follow_captions=bool(payload.get("follow_captions", True)),
            ),
            True,
        )
    if op == "nickname_register":
        if payload.get("smiles"):
            return (
                register_custom_nickname(
                    str(payload.get("abbr") or payload.get("name") or ""),
                    str(payload["smiles"]),
                    category=str(payload.get("category", "custom")),
                    note=str(payload.get("note", "")),
                    density=float(payload["density"]) if payload.get("density") is not None else None,
                    home=home,
                ),
                False,
            )
        return (
            register_selection_as_nickname(
                wb,
                str(payload.get("mol") or payload.get("source") or ""),
                str(payload.get("abbr") or payload.get("name") or ""),
                atom_refs=payload.get("atoms"),
                category=str(payload.get("category", "custom")),
                note=str(payload.get("note", "")),
                home=home,
            ),
            False,
        )
    if op == "depth_fade":
        df_tgts = payload.get("targets")
        df_mol = str(
            payload.get("mol")
            or payload.get("target")
            or (df_tgts[0] if isinstance(df_tgts, list) and df_tgts else "")
        )
        return (
            apply_depth_fade(
                wb,
                df_mol,
                mode=str(payload.get("mode", "auto")),
                back_atoms=payload.get("back_atoms"),
                back_ring=payload.get("back_ring"),
                fade_color=str(payload.get("fade_color", "#94A3B8")),
                mid_color=str(payload.get("mid_color", "#475569")),
                front_color=str(payload.get("front_color", "#000000")),
                reset=bool(payload.get("reset", False)),
            ),
            True,
        )
    if op == "stereo_group":
        return (
            set_stereo_group(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                group_type=str(payload.get("group_type") or payload.get("type") or "rac"),
                atoms=payload.get("atoms"),
                group_id=int(payload.get("group_id", 1)),
                annotate=bool(payload.get("annotate", True)),
                color=str(payload.get("color", "#1D4ED8")),
            ),
            True,
        )
    if op == "materials_motif":
        return (
            add_materials_motif(
                wb,
                str(payload.get("kind", "battery_cell")),
                target=payload.get("target"),
                at_bl=payload.get("at_bl"),
                side=str(payload.get("side", "right")),
                size_bl=float(payload.get("size_bl", 3.6)),
                width_bl=float(payload["width_bl"]) if payload.get("width_bl") is not None else None,
                height_bl=float(payload["height_bl"]) if payload.get("height_bl") is not None else None,
                color=payload.get("color"),
                accent=payload.get("accent"),
                label=payload.get("label"),
                layer=payload.get("layer"),
                name=payload.get("name"),
                home=home,
            ),
            True,
        )

    # v0.8.6 Ring Fusion, Spiro, Fragment Join, Canvas Batch Replace, Mass Fragmentation, Isotope & Multi-Step Schemes
    if op == "fuse_ring":
        return (
            fuse_ring(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                payload["bond_ref"],
                ring_kind=str(payload.get("ring_kind") or payload.get("ring") or "benzene"),
                side=str(payload.get("side", "auto")),
                color=payload.get("color"),
            ),
            True,
        )
    if op == "spiro_ring":
        return (
            spiro_ring(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                payload["atom_ref"],
                ring_kind=str(payload.get("ring_kind") or payload.get("ring") or "cyclopentane"),
                angle_deg=float(payload["angle_deg"]) if payload.get("angle_deg") is not None else None,
                color=payload.get("color"),
            ),
            True,
        )
    if op == "join_molecules":
        return (
            join_molecules(
                wb,
                str(payload["mol_a"]),
                payload["atom_a"],
                str(payload["mol_b"]),
                payload["atom_b"],
                bond_type=str(payload.get("bond_type", "single")),
                replace_leaving=bool(payload.get("replace_leaving", False)),
                new_name=payload.get("new_name") or payload.get("as"),
                color=payload.get("color"),
            ),
            True,
        )
    if op == "batch_replace":
        return (
            batch_replace_on_canvas(
                wb,
                str(payload["old"]),
                str(payload["new"]),
                scope=str(payload.get("scope", "all")),
                targets=payload.get("targets"),
                recolor=payload.get("recolor") or payload.get("color"),
                bold=bool(payload.get("bold", False)),
            ),
            True,
        )
    if op == "mass_fragment":
        return (
            add_mass_fragmentation(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                payload["bond_ref"],
                decimals=int(payload.get("decimals", 2)),
                color=str(payload.get("color", "#DC2626")),
                show_formula=bool(payload.get("show_formula", True)),
                show_mw=bool(payload.get("show_mw", False)),
                label_size=float(payload.get("label_size", 8.2)),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "isotope":
        iso_spec = payload.get("isotope")
        if iso_spec is None:
            iso_spec = payload.get("mass", payload.get("mass_number", payload.get("label", "13C")))
        return (
            set_isotope_label(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                payload.get("atom_ref") if payload.get("atom_ref") is not None else payload.get("atom"),
                iso_spec,
                color=payload.get("color"),
                clear=bool(payload.get("clear", False)),
            ),
            True,
        )
    if op == "chem_arrow":
        return (
            add_chem_arrow(
                wb,
                payload["source"],
                payload.get("target"),
                kind=str(payload.get("kind", "solid")),
                above=payload.get("above"),
                below=payload.get("below"),
                length_bl=float(payload.get("length_bl", 3.2)),
                gap_bl=float(payload.get("gap_bl", 0.65)),
                color=str(payload.get("color", "#000000")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "mech_symbol":
        return (
            add_mech_symbol(
                wb,
                str(payload.get("kind", "hv")),
                target=payload.get("target"),
                at_bl=payload.get("at_bl"),
                side=str(payload.get("side", "top")),
                color=str(payload.get("color", "#0F172A")),
                size=float(payload.get("size", 11.0)),
                bold=bool(payload.get("bold", False)),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "synthesis_scheme":
        return (
            build_synthesis_scheme(
                wb,
                list(payload["steps"]),
                layout=str(payload.get("layout", "snake")),
                max_per_row=int(payload.get("max_per_row", 3)),
                row_gap_bl=float(payload.get("row_gap_bl", 4.4)),
                gap_bl=float(payload.get("gap_bl", 0.72)),
                min_arrow_bl=float(payload.get("min_arrow_bl", 2.6)),
                compact_legend=bool(payload.get("compact_legend", False)),
                legend_title=str(payload.get("legend_title", "Reagents and conditions:")),
                start_letter=str(payload.get("start_letter", "a")),
                origin_bl=payload.get("origin_bl") or (0.0, 0.0),
            ),
            True,
        )

    # v0.8.7 Stereo Projections, Offline Chem3D, TLC Plate, Labware, Fragment Flip, Homolysis & Measure
    if op == "chair_flip":
        return (
            chair_flip(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                ring_id=str(payload.get("ring_id", "R1")),
                clone_name=payload.get("clone_name") or payload.get("as"),
                gap_bl=float(payload.get("gap_bl", 3.2)),
                add_equilibrium=bool(payload.get("add_equilibrium", False)),
                above=payload.get("above"),
                below=payload.get("below"),
            ),
            True,
        )
    if op == "newman":
        return (
            add_newman_projection(
                wb,
                front=payload.get("front") or ("Me", "H", "H"),
                back=payload.get("back") or ("OH", "H", "H"),
                conformation=str(payload.get("conformation", "staggered")),
                dihedral_deg=float(payload["dihedral_deg"]) if payload.get("dihedral_deg") is not None else None,
                front_inverted=bool(payload.get("front_inverted", False)),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl") or (0.0, 0.0),
                radius_bl=float(payload.get("radius_bl", 0.92)),
                front_color=str(payload.get("front_color", "#000000")),
                back_color=str(payload.get("back_color", "#334155")),
                label=payload.get("label"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "fischer":
        return (
            add_fischer_projection(
                wb,
                preset=payload.get("preset"),
                smiles=payload.get("smiles"),
                top=str(payload.get("top", "CHO")),
                bottom=str(payload.get("bottom", "CH2OH")),
                centers=payload.get("centers"),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl") or (0.0, 0.0),
                color=str(payload.get("color", "#000000")),
                label=payload.get("label"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "haworth":
        return (
            add_haworth_projection(
                wb,
                ring_size=int(payload.get("ring_size", 6)),
                heteroatom=str(payload.get("heteroatom", "O")),
                up=payload.get("up"),
                down=payload.get("down"),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl") or (0.0, 0.0),
                color=str(payload.get("color", "#000000")),
                label=payload.get("label"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "zt_ts":
        return (
            add_zimmerman_traxler_ts(
                wb,
                metal=str(payload.get("metal", "MLn")),
                r_enol=str(payload.get("r_enol", "R1")),
                r_alpha=str(payload.get("r_alpha", "Me")),
                r_ald=str(payload.get("r_ald", "R2")),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl") or (0.0, 0.0),
                color=str(payload.get("color", "#000000")),
                partial_color=str(payload.get("partial_color", "#DC2626")),
                brackets=bool(payload.get("brackets", True)),
                label=payload.get("label"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "project_3d":
        return (
            generate_3d_projection(
                wb,
                str(payload.get("target") or payload.get("smiles") or payload.get("mol") or ""),
                view=str(payload.get("view", "auto")),
                rot_deg=payload.get("rot_deg"),
                depth_fade=bool(payload.get("depth_fade", True)),
                fade_color=str(payload.get("fade_color", "#94A3B8")),
                include_explicit_h=bool(payload.get("include_explicit_h", False)),
                target_anchor=payload.get("target_anchor"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl"),
                force_field=str(payload.get("force_field", "MMFF94")),
                export_xyz_path=payload.get("export_xyz_path"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "export_xyz":
        return (
            export_xyz_3d(
                str(payload.get("mol") or payload.get("smiles") or payload.get("target") or ""),
                payload["out_path"],
                wb=wb,
                force_field=str(payload.get("force_field", "MMFF94")),
                seed=int(payload.get("seed", 42)),
            ),
            False,
        )
    if op == "tlc_plate":
        return (
            add_tlc_plate(
                wb,
                list(payload.get("lanes") or []),
                title=payload.get("title"),
                eluent=payload.get("eluent"),
                show_rf=bool(payload.get("show_rf", True)),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl"),
                width_bl=float(payload["width_bl"]) if payload.get("width_bl") is not None else None,
                height_bl=float(payload.get("height_bl", 4.4)),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "labware":
        lw_tgt = payload.get("target")
        lw_side = str(payload.get("side", "right"))
        for rk, sd in (("right_of", "right"), ("left_of", "left"), ("below", "bottom"), ("above", "top")):
            if payload.get(rk):
                lw_tgt = payload[rk]
                lw_side = sd
                break
        return (
            add_labware(
                wb,
                str(payload.get("kind", "rbf")),
                target=lw_tgt,
                side=lw_side,
                at_bl=payload.get("at_bl"),
                size_bl=float(payload.get("size_bl", 3.2)),
                color=payload.get("color"),
                liquid_color=payload.get("liquid_color"),
                label=payload.get("label"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "flip_fragment":
        return (
            flip_fragment_around_bond(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                payload["bond_ref"],
                side=str(payload.get("side", "smaller")),
            ),
            True,
        )
    if op == "homolysis":
        b_ref_h = payload.get("bond_ref")
        if b_ref_h is None and (payload.get("u_ref") is not None or payload.get("u") is not None):
            u_h = payload.get("u_ref", payload.get("u"))
            v_h = payload.get("v_ref", payload.get("v"))
            b_ref_h = f"{u_h}-{v_h}"
        return (
            add_homolysis_arrows(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                b_ref_h,
                color=str(payload.get("color", "#DC2626")),
                side=str(payload.get("side", "auto")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "measure":
        return (
            measure_geometry(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                list(payload["atoms"]),
                annotate=bool(payload.get("annotate", True)),
                color=str(payload.get("color", "#0284C7")),
                name=payload.get("name"),
            ),
            bool(payload.get("annotate", True)),
        )
    if op == "catalytic_cycle":
        return (
            build_catalytic_cycle(
                wb,
                list(payload.get("intermediates") or payload.get("nodes") or []),
                steps=payload.get("steps") if payload.get("steps") is not None else payload.get("step_labels"),
                radius_bl=float(payload.get("radius_bl", 4.2)),
                clockwise=bool(payload.get("clockwise", True)),
                start_angle_deg=float(payload.get("start_angle_deg", -90.0)),
                title=payload.get("title"),
                center_label=payload.get("center_label"),
                at_bl=payload.get("at_bl") or (0.0, 0.0),
                color=str(payload.get("color", "#0F172A")),
                branch_color=str(payload.get("branch_color", "#1D4ED8")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "pericyclic_arrows":
        return (
            add_pericyclic_arrows(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                ring_id=payload.get("ring_id"),
                atoms=payload.get("atoms"),
                clockwise=bool(payload.get("clockwise", True)),
                color=str(payload.get("color", "#1D4ED8")),
                side=str(payload.get("side", "outside")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "audit_reaction":
        return (
            audit_reaction_balance(
                wb,
                reactant_names=payload.get("reactants"),
                product_names=payload.get("products"),
            ),
            False,
        )
    if op == "query_atom":
        return (
            set_query_atom(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                payload["atom_ref"],
                str(payload.get("query_kind") or payload.get("kind") or "A"),
                color=str(payload.get("color", "#7C3AED")),
                clear=bool(payload.get("clear", False)),
            ),
            True,
        )
    if op == "query_bond":
        return (
            set_query_bond(
                wb,
                str(payload.get("mol") or payload.get("target") or ""),
                payload["bond_ref"],
                str(payload.get("query_kind") or payload.get("kind") or "single_or_double"),
                color=str(payload.get("color", "#7C3AED")),
                show_badge=bool(payload.get("show_badge", True)),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "copolymer_brackets":
        cop_mol = str(payload.get("mol") or payload.get("target") or "")
        cop_sec = payload.get("second_mol")
        mons = payload.get("monomers")
        if not cop_mol and isinstance(mons, (list, tuple)) and len(mons) >= 1:
            r_m1 = place_named_structure(wb, str(mons[0]), item_name="copoly_a", at_bl=payload.get("at_bl") or [0.0, 0.0], home=home)
            if r_m1.get("ok"):
                cop_mol = r_m1["placed_name"]
            if len(mons) >= 2 and not cop_sec:
                r_m2 = place_named_structure(wb, str(mons[1]), item_name="copoly_b", right_of=cop_mol, align_y=cop_mol, gap_bl=1.8, home=home)
                if r_m2.get("ok"):
                    cop_sec = r_m2["placed_name"]
        subs = payload.get("subscripts")
        rep_a = str(payload.get("repeat_a") or (subs[0] if isinstance(subs, (list, tuple)) and len(subs) >= 1 else "m"))
        rep_b = str(payload.get("repeat_b") or (subs[1] if isinstance(subs, (list, tuple)) and len(subs) >= 2 else "n"))
        return (
            add_copolymer_brackets(
                wb,
                cop_mol,
                style=str(payload.get("style") or payload.get("kind") or "block"),
                repeat_a=rep_a,
                repeat_b=rep_b,
                second_mol=cop_sec,
                split_ratio=float(payload.get("split_ratio", 0.5)),
                head=payload.get("head"),
                tail=payload.get("tail"),
                graft_label=payload.get("graft_label"),
                color=str(payload.get("color", "#0F172A")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "cv_curve":
        e_ox_v = payload.get("e_ox") if payload.get("e_ox") is not None else payload.get("e_pa", 0.45)
        e_red_v = payload.get("e_red") if payload.get("e_red") is not None else payload.get("e_pc", 0.35)
        return (
            add_cv_curve(
                wb,
                e_ox=float(e_ox_v),
                e_red=float(e_red_v),
                reversible=bool(payload.get("reversible", True)),
                scan_dir=str(payload.get("scan_dir", "anodic")),
                e_min=float(payload.get("e_min", -0.2)),
                e_max=float(payload.get("e_max", 1.0)),
                x_label=str(payload.get("x_label", "E (V vs Fc+/Fc)")),
                y_label=str(payload.get("y_label", "Current (uA)")),
                title=payload.get("title"),
                color=str(payload.get("color", "#1D4ED8")),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl"),
                width_bl=float(payload.get("width_bl", 6.8)),
                height_bl=float(payload.get("height_bl", 4.8)),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "gcd_curve":
        chg_p = payload.get("charge_plateau") if payload.get("charge_plateau") is not None else payload.get("plateau_v", 3.80)
        dis_p = payload.get("discharge_plateau") if payload.get("discharge_plateau") is not None else (float(chg_p) - 0.18)
        cap_m = payload.get("capacity_max") if payload.get("capacity_max") is not None else payload.get("capacity", 180.0)
        ce_v = payload.get("coulombic_eff") if payload.get("coulombic_eff") is not None else payload.get("ce_pct", 98.5)
        return (
            add_gcd_curve(
                wb,
                charge_plateau=float(chg_p),
                discharge_plateau=float(dis_p),
                capacity_max=float(cap_m),
                v_min=float(payload.get("v_min", 2.5)),
                v_max=float(payload.get("v_max", 4.3)),
                coulombic_eff=float(ce_v),
                x_label=str(payload.get("x_label", "Specific Capacity (mAh/g)")),
                y_label=str(payload.get("y_label", "Voltage (V vs Li/Li+)")),
                title=payload.get("title"),
                charge_color=str(payload.get("charge_color", "#DC2626")),
                discharge_color=str(payload.get("discharge_color", "#2563EB")),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl"),
                width_bl=float(payload.get("width_bl", 6.8)),
                height_bl=float(payload.get("height_bl", 4.8)),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "thermo_cycle":
        corners = payload.get("corners")
        edges = payload.get("edges")
        tl = payload.get("top_left") or (corners[0] if isinstance(corners, (list, tuple)) and len(corners) >= 4 else "")
        tr = payload.get("top_right") or (corners[1] if isinstance(corners, (list, tuple)) and len(corners) >= 4 else "")
        bl_c = payload.get("bottom_left") or (corners[2] if isinstance(corners, (list, tuple)) and len(corners) >= 4 else "")
        br = payload.get("bottom_right") or (corners[3] if isinstance(corners, (list, tuple)) and len(corners) >= 4 else "")
        t_lbl = payload.get("top_label") if payload.get("top_label") is not None else (edges[0] if isinstance(edges, (list, tuple)) and len(edges) >= 1 else "")
        r_lbl = payload.get("right_label") if payload.get("right_label") is not None else (edges[1] if isinstance(edges, (list, tuple)) and len(edges) >= 2 else "")
        b_lbl = payload.get("bottom_label") if payload.get("bottom_label") is not None else (edges[2] if isinstance(edges, (list, tuple)) and len(edges) >= 3 else "")
        l_lbl = payload.get("left_label") if payload.get("left_label") is not None else (edges[3] if isinstance(edges, (list, tuple)) and len(edges) >= 4 else "")
        return (
            add_thermo_cycle(
                wb,
                tl,
                tr,
                bl_c,
                br,
                top_label=str(t_lbl),
                right_label=str(r_lbl),
                bottom_label=str(b_lbl),
                left_label=str(l_lbl),
                diag_label=payload.get("diag_label"),
                title=payload.get("title"),
                at_bl=payload.get("at_bl") or (0.0, 0.0),
                width_bl=float(payload.get("width_bl", 8.4)),
                height_bl=float(payload.get("height_bl", 5.4)),
                color=str(payload.get("color", "#0F172A")),
                accent_color=str(payload.get("accent_color", "#1D4ED8")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "import_cif":
        return (
            import_cif_structure(
                wb,
                payload.get("path") or payload.get("cif") or payload.get("source") or "",
                style=str(payload.get("style", "ortep")),
                view=str(payload.get("view", "auto")),
                rot_deg=payload.get("rot_deg"),
                include_h=bool(payload.get("include_h", False)),
                depth_fade=bool(payload.get("depth_fade", True)),
                annotate_bonds=bool(payload.get("annotate_bonds", True)),
                show_cell_caption=bool(payload.get("show_cell_caption", True)),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "import_pdb":
        return (
            import_pdb_ligand(
                wb,
                payload.get("path") or payload.get("pdb") or payload.get("source") or "",
                resname=payload.get("resname"),
                style=str(payload.get("style", "ball_stick")),
                view=str(payload.get("view", "auto")),
                rot_deg=payload.get("rot_deg"),
                include_h=bool(payload.get("include_h", False)),
                depth_fade=bool(payload.get("depth_fade", True)),
                annotate_bonds=bool(payload.get("annotate_bonds", False)),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "hrms_plot":
        return (
            add_hrms_isotope_plot(
                wb,
                str(payload.get("mol") or payload.get("smiles") or payload.get("formula") or payload.get("target") or ""),
                adduct=str(payload.get("adduct", "M+H")),
                measured_mz=float(payload["measured_mz"]) if payload.get("measured_mz") is not None else None,
                title=payload.get("title"),
                color=str(payload.get("color", "#1D4ED8")),
                target_anchor=payload.get("target_anchor"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl"),
                width_bl=float(payload.get("width_bl", 6.8)),
                height_bl=float(payload.get("height_bl", 4.6)),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "chiral_hplc":
        rt_maj = payload.get("rt_major", 12.4)
        rt_min = payload.get("rt_minor", 15.8)
        ee_val = payload.get("ee_pct", 94.0)
        pks_in = payload.get("peaks")
        if isinstance(pks_in, list) and len(pks_in) >= 2 and isinstance(pks_in[0], dict):
            s_pks = sorted(pks_in, key=lambda d: float(d.get("area", d.get("height", 50.0))), reverse=True)
            rt_maj = float(s_pks[0].get("rt", rt_maj))
            rt_min = float(s_pks[1].get("rt", rt_min))
            a1 = float(s_pks[0].get("area", 95.0))
            a2 = float(s_pks[1].get("area", 5.0))
            if (a1 + a2) > 1e-6 and payload.get("ee_pct") is None:
                ee_val = round(abs(a1 - a2) / (a1 + a2) * 100.0, 1)
        return (
            add_chiral_hplc_trace(
                wb,
                rt_major=float(rt_maj),
                rt_minor=float(rt_min),
                ee_pct=float(ee_val),
                racemic=bool(payload.get("racemic", False)),
                peak_width=float(payload.get("peak_width", 0.42)),
                t_min=float(payload["t_min"]) if payload.get("t_min") is not None else None,
                t_max=float(payload["t_max"]) if payload.get("t_max") is not None else None,
                data_path=payload.get("data_path"),
                points=payload.get("points"),
                title=payload.get("title"),
                x_label=str(payload.get("x_label", "Retention Time (min)")),
                y_label=str(payload.get("y_label", "UV (mAU)")),
                color=str(payload.get("color", "#1D4ED8")),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl"),
                width_bl=float(payload.get("width_bl", 7.2)),
                height_bl=float(payload.get("height_bl", 4.4)),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "spectrum_plot":
        return (
            add_spectrum_plot(
                wb,
                kind=str(payload.get("kind", "uv_vis")),
                peaks=payload.get("peaks"),
                data_path=payload.get("data_path"),
                points=payload.get("points"),
                x_min=float(payload["x_min"]) if payload.get("x_min") is not None else None,
                x_max=float(payload["x_max"]) if payload.get("x_max") is not None else None,
                x_label=payload.get("x_label"),
                y_label=payload.get("y_label"),
                title=payload.get("title"),
                color=payload.get("color"),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl"),
                width_bl=float(payload.get("width_bl", 7.2)),
                height_bl=float(payload.get("height_bl", 4.6)),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "ligand_interaction":
        raw_inter = payload.get("interactions") or payload.get("contacts") or []
        norm_inter: List[Dict[str, Any]] = []
        for entry in list(raw_inter):
            if isinstance(entry, dict):
                ed = dict(entry)
                if "atom_ref" not in ed and "atom" in ed:
                    ed["atom_ref"] = ed["atom"]
                if "distance" not in ed and "dist" in ed:
                    ed["distance"] = ed["dist"]
                norm_inter.append(ed)
        return (
            add_ligand_interaction_2d(
                wb,
                str(payload.get("mol") or payload.get("smiles") or payload.get("target") or ""),
                norm_inter,
                title=payload.get("title"),
                ring_pad_bl=float(payload.get("ring_pad_bl", 2.6)),
                show_legend=bool(payload.get("show_legend", True)),
                at_bl=payload.get("at_bl"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "cyclic_peptide":
        seq_raw = payload.get("sequence") or payload.get("helm")
        is_cyc_def = False
        if not seq_raw and isinstance(payload.get("residues"), (list, tuple)):
            seq_raw = "-".join(str(r) for r in payload["residues"])
            is_cyc_def = True
        return (
            build_cyclic_or_helm_peptide(
                wb,
                seq_raw or "",
                cyclic=bool(payload.get("cyclic", is_cyc_def)),
                disulfides=payload.get("disulfides"),
                title=payload.get("title"),
                target=payload.get("target"),
                side=str(payload.get("side", "right")),
                at_bl=payload.get("at_bl"),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "ground_knowledge":
        return (
            ground_canvas_knowledge(
                wb,
                mol_names=payload.get("mol_names") or ([payload["mol"]] if payload.get("mol") else None),
                include_stoich_mmol=float(payload["scale_mmol"]) if payload.get("scale_mmol") is not None else None,
                adduct=str(payload.get("adduct", "M+H")),
            ),
            False,
        )
    if op == "export_team_pack":
        return (
            export_team_pack(
                payload["out_path"],
                home=home,
                pack_name=str(payload.get("pack_name", "ChemSmith Lab Pack")),
                description=str(payload.get("description", "")),
            ),
            False,
        )
    if op == "import_team_pack":
        return (
            import_team_pack(
                payload["pack_path"],
                home=home,
                overwrite=bool(payload.get("overwrite", False)),
            ),
            False,
        )
    if op == "eln_record":
        return (
            build_eln_record(
                wb,
                reactants=list(payload.get("reactants") or []),
                products=list(payload.get("products") or []),
                reagents=payload.get("reagents"),
                solvent=str(payload.get("solvent", "THF (0.1 M)")),
                temp=str(payload.get("temp", "r.t.")),
                time_str=str(payload.get("time_str") or payload.get("time") or "12 h"),
                scale_mmol=float(payload.get("scale_mmol", 0.5)),
                yield_pct=float(payload["yield_pct"]) if payload.get("yield_pct") is not None else None,
                yield_mg=float(payload["yield_mg"]) if payload.get("yield_mg") is not None else None,
                appearance=str(payload.get("appearance", "white solid")),
                compound_id=str(payload.get("compound_id", "2a")),
                journal_style=str(payload.get("journal_style", "jacs")),
                place_stoich_table=bool(payload.get("place_stoich_table", True)),
            ),
            True,
        )
    if op == "verify_cdx_roundtrip":
        return verify_cdx_roundtrip(wb), False
    if op == "batch_audit":
        return (
            batch_layout_and_audit(
                wb,
                list(payload.get("entries") or []),
                cols=int(payload.get("cols", 4)),
                col_gap_bl=float(payload.get("col_gap_bl", 2.4)),
                row_gap_bl=float(payload.get("row_gap_bl", 2.6)),
                origin_bl=payload.get("origin_bl") or (0.0, 0.0),
                title=payload.get("title"),
                highlight_flagged=bool(payload.get("highlight_flagged", True)),
            ),
            True,
        )
    if op == "pages":
        act = str(payload.get("action", "list"))
        res = manage_pages(
            wb,
            action=act,
            page_index=int(payload["page_index"]) if payload.get("page_index") is not None else None,
            title=payload.get("title"),
            page_size=payload.get("page_size"),
            duplicate_current=bool(payload.get("duplicate_current", False)),
            out_pdf_path=payload.get("out_pdf_path") or payload.get("out_path"),
            width_px=int(payload.get("width_px", 1800)),
        )
        return res, act in ("add", "switch", "rename", "delete")
    if op == "layers":
        act = str(payload.get("action", "list"))
        raw_items = payload.get("item_names") or payload.get("targets")
        if raw_items is None and payload.get("target"):
            raw_items = [str(payload["target"])]
        res = manage_layers(
            wb,
            action=act,
            layer=payload.get("layer"),
            item_names=raw_items,
            visible=payload.get("visible"),
            locked=payload.get("locked"),
        )
        return res, act in ("create", "add", "assign", "set_visible", "set_visibility", "set_locked")
    if op == "remove_bg":
        return (
            remove_image_background(
                payload["image_path"],
                out_path=payload.get("out_path"),
                tolerance=int(payload.get("tolerance", 24)),
                feather=int(payload.get("feather", 16)),
                autocrop=bool(payload.get("autocrop", True)),
                save_to_vault_alias=payload.get("vault_alias") or payload.get("alias"),
                home=home,
            ),
            False,
        )
    if op == "look":
        return {"ok": True, "item_count": len(getattr(wb, "_items", []) or [])}, False
    if op == "reaction_row":
        return (
            draw_reaction_row(
                wb,
                reactants=payload.get("reactants") or [],
                products=payload.get("products") or [],
                arrow=payload.get("arrow"),
                row_label=payload.get("row_label"),
                row_label_name=payload.get("row_label_name"),
                below=payload.get("below") or payload.get("below_of"),
                align_left_to=payload.get("align_left_to"),
                at_bl=payload.get("at_bl"),
                row_gap_bl=float(payload.get("row_gap_bl", 2.0)),
                mol_gap_bl=float(payload.get("mol_gap_bl", 1.4)),
                notes_right=payload.get("notes_right"),
                notes_name=payload.get("notes_name"),
                notes_italic=bool(payload.get("notes_italic", False)),
                notes_color=str(payload.get("notes_color", "#334155")),
                notes_size=float(payload["notes_size"]) if payload.get("notes_size") is not None else None,
                box=payload.get("box"),
                home=home,
            ),
            True,
        )
    if op == "wrap_box":
        return (
            wrap_box(
                wb,
                payload.get("targets") or payload.get("target") or [],
                name=payload.get("name"),
                label=payload.get("label") or payload.get("title"),
                style=str(payload.get("style", "dashed")),
                border=str(payload.get("border", "#64748B")),
                fill=payload.get("fill"),
                fill_opacity=float(payload.get("fill_opacity", 0.08)),
                dashed=payload.get("dashed"),
                pad_bl=float(payload.get("pad_bl", 0.55)),
                pad_x_bl=float(payload["pad_x_bl"]) if payload.get("pad_x_bl") is not None else None,
                pad_y_bl=float(payload["pad_y_bl"]) if payload.get("pad_y_bl") is not None else None,
                label_color=payload.get("label_color"),
                label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
                avoid_overlap=bool(payload.get("avoid_overlap", False)),
                clear_gap_bl=float(payload.get("clear_gap_bl", 0.7)),
            ),
            True,
        )
    if op == "clear_overlap":
        return (
            clear_overlap(
                wb,
                payload.get("targets") or payload.get("target"),
                payload.get("from") or payload.get("from_obj") or payload.get("clear_of"),
                side=str(payload.get("side", "auto")),
                gap_bl=float(payload.get("gap_bl", 0.7)),
            ),
            True,
        )
    if op == "nudge":
        return (
            nudge_items(
                wb,
                payload.get("targets") or payload.get("target"),
                direction=payload.get("direction"),
                distance_bl=float(payload.get("distance_bl", 0.8)),
                dx_bl=float(payload["dx_bl"]) if payload.get("dx_bl") is not None else None,
                dy_bl=float(payload["dy_bl"]) if payload.get("dy_bl") is not None else None,
            ),
            True,
        )
    if op == "match_width":
        return (
            match_width(
                wb,
                str(payload["target"]),
                payload.get("to") or payload.get("to_items") or payload.get("match_to"),
                pad_bl=float(payload.get("pad_bl", 0.0)),
                align=str(payload.get("align", "center")),
            ),
            True,
        )
    if op == "rotate":
        m_name = str(payload.get("mol") or payload.get("target") or payload.get("name") or "")
        deg = float(payload.get("deg") if payload.get("deg") is not None else payload.get("angle", 90.0))
        it_r = wb.get(m_name)
        it_r.mol.rotate(deg)
        it_r.mol._stamp_recipe = None
        return {"ok": True, "mol": m_name, "rotated_deg": deg}, True
    if op == "flip_h":
        m_name = str(payload.get("mol") or payload.get("target") or payload.get("name") or "")
        it_r = wb.get(m_name)
        it_r.mol.flip_h(preserve_stereo=bool(payload.get("preserve_stereo", True)))
        it_r.mol._stamp_recipe = None
        return {"ok": True, "mol": m_name, "flipped": "h"}, True
    if op == "flip_v":
        m_name = str(payload.get("mol") or payload.get("target") or payload.get("name") or "")
        it_r = wb.get(m_name)
        it_r.mol.flip_v(preserve_stereo=bool(payload.get("preserve_stereo", True)))
        it_r.mol._stamp_recipe = None
        return {"ok": True, "mol": m_name, "flipped": "v"}, True
    if op == "orient":
        from .chem_orient import align_mol_pose_to_reference, orient_mol_semantic

        m_name = str(payload.get("mol") or payload.get("target") or payload.get("name") or "")
        it_r = wb.get(m_name)
        out_o: Dict[str, Any] = {"ok": True, "mol": m_name}
        if payload.get("align_pose_to"):
            out_o["pose_alignment"] = align_mol_pose_to_reference(wb, it_r.mol, str(payload["align_pose_to"]))
        mode_o = payload.get("mode") or payload.get("orient")
        if mode_o:
            out_o["oriented"] = orient_mol_semantic(it_r.mol, str(mode_o))
        it_r.mol._stamp_recipe = None
        return out_o, True
    if op == "delete":
        raw_t = payload.get("targets") or payload.get("target") or payload.get("name")
        names_del = [raw_t] if isinstance(raw_t, str) else [str(x) for x in (raw_t or [])]
        removed: List[str] = []
        for idx in range(len(wb._items) - 1, -1, -1):
            nm = getattr(wb._items[idx], "name", None)
            if nm in names_del:
                wb._items.pop(idx)
                removed.append(str(nm))
        return {"ok": True, "deleted": removed}, bool(removed)
    if op == "demo_step":
        return (
            set_demo_step(
                wb,
                step=int(payload["step"]) if payload.get("step") is not None else None,
                targets=payload.get("targets") or payload.get("target"),
                title=payload.get("title"),
                explanation=payload.get("explanation") if payload.get("explanation") is not None else payload.get("note"),
                steps=payload.get("steps"),
                active_step=int(payload["active_step"]) if payload.get("active_step") is not None else None,
                focus=bool(payload.get("focus", False)),
                clear=bool(payload.get("clear", False)),
            ),
            True,
        )
    if op in ("transform_item", "resize_item", "scale_item"):
        tgt_t = payload.get("targets") or payload.get("target") or payload.get("name") or payload.get("mol")
        return (
            transform_item(
                wb,
                tgt_t,
                scale=float(payload["scale"]) if payload.get("scale") is not None else None,
                scale_x=float(payload["scale_x"]) if payload.get("scale_x") is not None else None,
                scale_y=float(payload["scale_y"]) if payload.get("scale_y") is not None else None,
                width_bl=float(payload["width_bl"]) if payload.get("width_bl") is not None else None,
                height_bl=float(payload["height_bl"]) if payload.get("height_bl") is not None else None,
                rotate_deg=float(payload.get("rotate_deg", payload.get("angle_deg", 0.0))),
                skew_x_deg=float(payload.get("skew_x_deg", 0.0)),
                skew_y_deg=float(payload.get("skew_y_deg", 0.0)),
                flip_h=bool(payload.get("flip_h", False)),
                flip_v=bool(payload.get("flip_v", False)),
                anchor=str(payload.get("anchor", "center")),
                scale_stroke=bool(payload.get("scale_stroke", False)),
                scale_text=payload.get("scale_text"),
            ),
            True,
        )
    if op in ("style_item", "tune_style", "monochrome", "to_bw"):
        tgt_s = payload.get("targets") or payload.get("target") or payload.get("name") or payload.get("mol") or "all"
        is_mono_alias = op in ("monochrome", "to_bw")
        return (
            style_item(
                wb,
                tgt_s,
                color=payload.get("color"),
                stroke=payload.get("stroke"),
                fill=payload.get("fill"),
                fill_opacity=float(payload["fill_opacity"]) if payload.get("fill_opacity") is not None else None,
                stroke_opacity=float(payload["stroke_opacity"]) if payload.get("stroke_opacity") is not None else None,
                opacity=float(payload["opacity"]) if payload.get("opacity") is not None else None,
                line_width=float(payload["line_width"]) if payload.get("line_width") is not None else None,
                line_width_scale=float(payload["line_width_scale"]) if payload.get("line_width_scale") is not None else None,
                bold_width=float(payload["bold_width"]) if payload.get("bold_width") is not None else None,
                dashed=payload.get("dashed"),
                dash_pattern=payload.get("dash_pattern"),
                line_cap=payload.get("line_cap"),
                corner_radius=float(payload["corner_radius"]) if payload.get("corner_radius") is not None else None,
                shadow=payload.get("shadow"),
                fill_gradient=payload.get("fill_gradient"),
                gradient_orient=payload.get("gradient_orient"),
                bracket_style=payload.get("bracket_style"),
                lip_length=float(payload["lip_length"]) if payload.get("lip_length") is not None else None,
                monochrome=bool(payload.get("monochrome", is_mono_alias)),
                grayscale=bool(payload.get("grayscale", False)),
                palette=payload.get("palette"),
                head_size=int(payload["head_size"]) if payload.get("head_size") is not None else None,
                head_width=int(payload["head_width"]) if payload.get("head_width") is not None else None,
                head_center_size=int(payload["head_center_size"]) if payload.get("head_center_size") is not None else None,
                head_type=payload.get("head_type"),
                tail_type=payload.get("tail_type"),
                arrow_style=payload.get("arrow_style"),
                shaft_spacing=float(payload["shaft_spacing"]) if payload.get("shaft_spacing") is not None else None,
                length_bl=float(payload["length_bl"]) if payload.get("length_bl") is not None else None,
                length_scale=float(payload["length_scale"]) if payload.get("length_scale") is not None else None,
                tail_dx_bl=float(payload.get("tail_dx_bl", 0.0)),
                tail_dy_bl=float(payload.get("tail_dy_bl", 0.0)),
                head_dx_bl=float(payload.get("head_dx_bl", 0.0)),
                head_dy_bl=float(payload.get("head_dy_bl", 0.0)),
                bend_bl=float(payload["bend_bl"]) if payload.get("bend_bl") is not None else None,
                bend_scale=float(payload["bend_scale"]) if payload.get("bend_scale") is not None else None,
                angular_size=float(payload["angular_size"]) if payload.get("angular_size") is not None else None,
                flip_bend=bool(payload.get("flip_bend", False)),
                font_size=float(payload["font_size"]) if payload.get("font_size") is not None else None,
                size=float(payload["size"]) if payload.get("size") is not None else None,
                font_family=payload.get("font_family"),
                bold=payload.get("bold"),
                italic=payload.get("italic"),
                underline=payload.get("underline"),
                just=payload.get("just"),
                line_height=float(payload["line_height"]) if payload.get("line_height") is not None else None,
                rotation=float(payload["rotation"]) if payload.get("rotation") is not None else None,
                bg_color=payload.get("bg_color"),
                bg_border=payload.get("bg_border"),
                text_color=payload.get("text_color"),
                bond_length=float(payload["bond_length"]) if payload.get("bond_length") is not None else None,
                label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
            ),
            True,
        )
    if op == "edit_bond":
        return (
            edit_bond(
                wb,
                str(payload.get("mol") or payload.get("target") or payload.get("name") or ""),
                payload.get("bond") if payload.get("bond") is not None else (payload.get("bond_ref") or payload.get("bonds") or ""),
                order=payload.get("order"),
                display=payload.get("display"),
                double_position=payload.get("double_position"),
                color=payload.get("color"),
                line_width=float(payload["line_width"]) if payload.get("line_width") is not None else None,
                bold_width=float(payload["bold_width"]) if payload.get("bold_width") is not None else None,
                bond_spacing=float(payload["bond_spacing"]) if payload.get("bond_spacing") is not None else None,
                hash_spacing=float(payload["hash_spacing"]) if payload.get("hash_spacing") is not None else None,
                dash_pattern=payload.get("dash_pattern"),
                stroke_opacity=float(payload["stroke_opacity"]) if payload.get("stroke_opacity") is not None else None,
                swap_direction=bool(payload.get("swap_direction", False)),
                length_bl=float(payload["length_bl"]) if payload.get("length_bl") is not None else None,
                length_scale=float(payload["length_scale"]) if payload.get("length_scale") is not None else None,
                angle_deg=float(payload["angle_deg"]) if payload.get("angle_deg") is not None else None,
            ),
            True,
        )
    if op == "edit_atom":
        return (
            edit_atom(
                wb,
                str(payload.get("mol") or payload.get("target") or payload.get("name") or ""),
                payload.get("atom") if payload.get("atom") is not None else (payload.get("atom_ref") or 1),
                dx_bl=float(payload.get("dx_bl", 0.0)),
                dy_bl=float(payload.get("dy_bl", 0.0)),
                label_dx_bl=float(payload.get("label_dx_bl", 0.0)),
                label_dy_bl=float(payload.get("label_dy_bl", 0.0)),
                label=payload.get("label"),
                color=payload.get("color"),
                label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
                font_family=payload.get("font_family"),
                bold=payload.get("bold"),
                italic=payload.get("italic"),
                just=payload.get("just"),
                show_h=payload.get("show_h"),
                charge=int(payload["charge"]) if payload.get("charge") is not None else None,
                radical=int(payload["radical"]) if payload.get("radical") is not None else None,
                isotope=int(payload["isotope"]) if payload.get("isotope") is not None else None,
            ),
            True,
        )
    if op == "doc_settings":
        return (
            doc_settings(
                wb,
                bond_length=float(payload["bond_length"]) if payload.get("bond_length") is not None else None,
                line_width=float(payload["line_width"]) if payload.get("line_width") is not None else None,
                bold_width=float(payload["bold_width"]) if payload.get("bold_width") is not None else None,
                bond_spacing=float(payload["bond_spacing"]) if payload.get("bond_spacing") is not None else None,
                hash_spacing=float(payload["hash_spacing"]) if payload.get("hash_spacing") is not None else None,
                label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
                caption_size=float(payload["caption_size"]) if payload.get("caption_size") is not None else None,
                font_family=payload.get("font_family"),
                apply_to_existing=bool(payload.get("apply_to_existing", True)),
            ),
            True,
        )
    if op == "copy_style":
        return (
            copy_style(
                wb,
                str(payload.get("source") or payload.get("from") or ""),
                payload.get("targets") or payload.get("target") or payload.get("to") or "",
            ),
            True,
        )
    if op == "draw_primitive":
        return (
            draw_primitive(
                wb,
                str(payload.get("kind") or "line"),
                points_bl=payload.get("points_bl") or payload.get("points"),
                at_bl=payload.get("at_bl"),
                width_bl=float(payload.get("width_bl", 2.5)),
                height_bl=float(payload.get("height_bl", 1.6)),
                color=str(payload.get("color", "#0F172A")),
                stroke=payload.get("stroke"),
                fill=payload.get("fill"),
                fill_gradient=payload.get("fill_gradient"),
                gradient_orient=str(payload.get("gradient_orient", "v")),
                fill_opacity=float(payload.get("fill_opacity", 1.0)),
                stroke_opacity=float(payload.get("stroke_opacity", 1.0)),
                line_width=float(payload["line_width"]) if payload.get("line_width") is not None else None,
                dashed=bool(payload.get("dashed", False)),
                dash_pattern=payload.get("dash_pattern"),
                wavy=bool(payload.get("wavy", False)),
                closed=bool(payload.get("closed", True)),
                corner_radius=float(payload.get("corner_radius", 0.0)),
                gradient_sphere=bool(payload.get("gradient_sphere", False)),
                head_size=int(payload.get("head_size", 800)),
                head_width=int(payload.get("head_width", 300)),
                head_center_size=int(payload.get("head_center_size", 750)),
                head_type=str(payload.get("head_type", "Full")),
                bend_bl=float(payload.get("bend_bl", 0.6)),
                label=payload.get("label"),
                layer=str(payload.get("layer", "foreground")),
                name=payload.get("name"),
            ),
            True,
        )
    if op == "edit_vertices":
        return (
            edit_vertices(
                wb,
                str(payload.get("target") or payload.get("name") or ""),
                part=payload.get("part"),
                move=payload.get("move"),
                set_points=payload.get("set_points") or payload.get("set"),
                insert=payload.get("insert"),
                delete_indices=payload.get("delete_indices") or payload.get("delete"),
                closed=payload.get("closed"),
            ),
            True,
        )
    if op == "inspect_parts":
        tgt_p = payload.get("target") or payload.get("name") or ""
        return inspect_parts(wb, str(tgt_p)), False
    if op == "edit_part":
        tgt_ep = payload.get("target") or payload.get("name") or ""
        return (
            edit_part(
                wb,
                str(tgt_ep),
                payload.get("part") or payload.get("parts") or "",
                color=payload.get("color"),
                stroke=payload.get("stroke"),
                fill=payload.get("fill"),
                fill_opacity=float(payload["fill_opacity"]) if payload.get("fill_opacity") is not None else None,
                line_width=float(payload["line_width"]) if payload.get("line_width") is not None else None,
                line_width_scale=float(payload["line_width_scale"]) if payload.get("line_width_scale") is not None else None,
                dashed=payload.get("dashed"),
                dx_bl=float(payload.get("dx_bl", 0.0)),
                dy_bl=float(payload.get("dy_bl", 0.0)),
                scale=float(payload["scale"]) if payload.get("scale") is not None else None,
                scale_x=float(payload["scale_x"]) if payload.get("scale_x") is not None else None,
                scale_y=float(payload["scale_y"]) if payload.get("scale_y") is not None else None,
                text=payload.get("text"),
                font_size=float(payload["font_size"]) if payload.get("font_size") is not None else None,
                bold=payload.get("bold"),
                head_size=int(payload["head_size"]) if payload.get("head_size") is not None else None,
                head_width=int(payload["head_width"]) if payload.get("head_width") is not None else None,
                delete=bool(payload.get("delete", False)),
            ),
            True,
        )
    if op in ("explode_item", "break_apart", "ungroup_parts"):
        tgt_ex = payload.get("target") or payload.get("name") or ""
        return explode_item(wb, str(tgt_ex)), True
    if op in ("coord_complex", "metal_complex"):
        return (
            build_coordination_complex(
                wb,
                str(payload.get("center") or payload.get("metal") or "M"),
                list(payload.get("ligands") or []),
                geometry=str(payload.get("geometry", "custom")),
                at_bl=tuple(float(v) for v in payload["at_bl"][:2]) if payload.get("at_bl") else None,
                right_of=payload.get("right_of"),
                left_of=payload.get("left_of"),
                below=payload.get("below"),
                above=payload.get("above"),
                align_y=payload.get("align_y"),
                gap_bl=float(payload.get("gap_bl", 1.8)),
                skeleton_color=payload.get("skeleton_color") or payload.get("color"),
                center_color=payload.get("center_color"),
                center_bold=bool(payload.get("center_bold", False)),
                label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
                extra_bonds=payload.get("extra_bonds"),
                bridges=payload.get("bridges"),
                bracket=payload.get("bracket"),
                caption=payload.get("caption"),
                caption_color=payload.get("caption_color"),
                caption_size=float(payload["caption_size"]) if payload.get("caption_size") is not None else None,
                caption_bold=bool(payload.get("caption_bold", True)),
                name=payload.get("name") or payload.get("as"),
            ),
            True,
        )
    if op == "cycle_badge":
        return (
            add_cycle_badge(
                wb,
                str(payload.get("label") or payload.get("text") or "Catalysis"),
                radius_bl=float(payload.get("radius_bl", 1.65)),
                color=payload.get("color"),
                text_color=payload.get("text_color"),
                fill=payload.get("fill"),
                fill_opacity=float(payload.get("fill_opacity", 0.0)),
                line_width=float(payload["line_width"]) if payload.get("line_width") is not None else None,
                gap_deg=float(payload.get("gap_deg", 38.0)),
                gap_center_deg=float(payload.get("gap_center_deg", -42.0)),
                clockwise=bool(payload.get("clockwise", True)),
                head_scale=float(payload.get("head_scale", 1.0)),
                segments=int(payload.get("segments", 1)),
                font_size=float(payload["font_size"]) if payload.get("font_size") is not None else None,
                bold=bool(payload.get("bold", True)),
                at_bl=tuple(float(v) for v in payload["at_bl"][:2]) if payload.get("at_bl") else None,
                right_of=payload.get("right_of"),
                left_of=payload.get("left_of"),
                below=payload.get("below"),
                above=payload.get("above"),
                between=payload.get("between"),
                align_y=payload.get("align_y"),
                gap_bl=float(payload.get("gap_bl", 0.85)),
                name=payload.get("name") or payload.get("as"),
            ),
            True,
        )
    if op == "block_arrow":
        return (
            add_block_arrow(
                wb,
                length_bl=float(payload.get("length_bl", 1.65)),
                shaft_height_bl=float(payload.get("shaft_height_bl", 0.24)),
                head_length_bl=float(payload.get("head_length_bl", 0.52)),
                head_height_bl=float(payload.get("head_height_bl", 0.58)),
                angle_deg=float(payload.get("angle_deg", 0.0)),
                rounded_tail=bool(payload.get("rounded_tail", True)),
                headless=bool(payload.get("headless", False)),
                chevron_notch=float(payload["chevron_notch"]) if payload.get("chevron_notch") is not None else None,
                color=payload.get("color"),
                above=payload.get("above"),
                below=payload.get("below"),
                label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
                label_color=payload.get("label_color"),
                at_bl=tuple(float(v) for v in payload["at_bl"][:2]) if payload.get("at_bl") else None,
                right_of=payload.get("right_of"),
                left_of=payload.get("left_of"),
                below_item=payload.get("below_item"),
                above_item=payload.get("above_item"),
                between=payload.get("between"),
                align_y=payload.get("align_y"),
                gap_bl=float(payload.get("gap_bl", 0.65)),
                name=payload.get("name") or payload.get("as"),
            ),
            True,
        )
    if op in ("wave_bundle", "add_wave_bundle"):
        return (
            add_wave_bundle(
                wb,
                count=int(payload.get("count", 6)),
                width_bl=float(payload.get("width_bl", 1.40)),
                height_bl=float(payload.get("height_bl", 1.95)),
                cycles=float(payload.get("cycles", 5.0)),
                amplitude_bl=float(payload.get("amplitude_bl", 0.075)),
                line_width=float(payload["line_width"]) if payload.get("line_width") is not None else None,
                color=payload.get("color"),
                angle_deg=float(payload.get("angle_deg", 0.0)),
                arrow_head=bool(payload.get("arrow_head", False)),
                head_length=float(payload["head_length"]) if payload.get("head_length") is not None else None,
                head_width=float(payload["head_width"]) if payload.get("head_width") is not None else None,
                label=payload.get("label"),
                label_side=str(payload.get("label_side", "left")),
                label_color=payload.get("label_color"),
                label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
                label_bold=bool(payload.get("label_bold", False)),
                at_bl=tuple(float(v) for v in payload["at_bl"][:2]) if payload.get("at_bl") else None,
                right_of=payload.get("right_of"),
                left_of=payload.get("left_of"),
                below=payload.get("below"),
                above=payload.get("above"),
                between=payload.get("between"),
                align_y=payload.get("align_y"),
                gap_bl=float(payload.get("gap_bl", 0.45)),
                name=payload.get("name") or payload.get("as"),
            ),
            True,
        )
    if op == "atom_highlight":
        return (
            add_atom_highlight(
                wb,
                str(payload["mol"]),
                atoms=payload.get("atoms"),
                match=payload.get("match"),
                bonds=payload.get("bonds"),
                ring=payload.get("ring"),
                mode=str(payload.get("mode", "halo")),
                color=str(payload.get("color", "#93C5FD")),
                opacity=float(payload.get("opacity", 0.30)),
                radius_bl=float(payload.get("radius_bl", 0.44)),
                width_bl=float(payload.get("width_bl", 0.48)),
                stroke=payload.get("stroke"),
                line_width=float(payload.get("line_width", 1.15)),
                dashed=bool(payload.get("dashed", False)),
                label=payload.get("label"),
                label_color=payload.get("label_color"),
                label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
            ),
            True,
        )
    if op == "sphere_node":
        bl_sn = max(8.0, float(wb.bond_length or 25.2))
        at_bl_sn = payload.get("at_bl")
        at_pt_sn = (float(at_bl_sn[0]) * bl_sn, float(at_bl_sn[1]) * bl_sn) if isinstance(at_bl_sn, (list, tuple)) and len(at_bl_sn) >= 2 else None
        sp_h = wb.sphere(
            at=at_pt_sn,
            label=payload.get("label") or payload.get("text"),
            radius=float(payload["radius_bl"]) * bl_sn if payload.get("radius_bl") is not None else (float(payload["radius"]) if payload.get("radius") is not None else None),
            color=str(payload.get("color") or payload.get("fill") or "#B91C1C"),
            border=payload.get("border"),
            line_width=float(payload.get("line_width", 0.0 if payload.get("flat") else 1.0)),
            orbital_type=str(payload.get("orbital_type") or ("flat" if payload.get("flat") else "sShaded")),
            flat=bool(payload.get("flat", False)),
            label_color=str(payload.get("label_color", "#FFFFFF")),
            label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
            label_bold=bool(payload.get("label_bold", True)),
            right_of=payload.get("right_of"),
            left_of=payload.get("left_of"),
            below=payload.get("below"),
            above=payload.get("above"),
            gap=float(payload.get("gap_bl", 0.8)) * bl_sn,
            layer=str(payload.get("layer", "foreground")),
            name=payload.get("name") or payload.get("as"),
        )
        if payload.get("align_y"):
            ref_y = wb.resolve(payload["align_y"])
            wb.move(sp_h, dx=0.0, dy=float(ref_y.cy) - float(sp_h.cy))
        return {"ok": True, "name": sp_h.name, "bbox": list(sp_h.bbox)}, True
    if op in ("cycle", "dual_cycle"):
        bl_cy = max(8.0, float(wb.bond_length or 25.2))

        def _prep_cycle_cfg(raw_cfg: Dict[str, Any]) -> Dict[str, Any]:
            cfg = dict(raw_cfg)
            if "radius_bl" in cfg and "radius" not in cfg:
                cfg["radius"] = float(cfg.pop("radius_bl")) * bl_cy
            if "rx_bl" in cfg and "rx" not in cfg:
                cfg["rx"] = float(cfg.pop("rx_bl")) * bl_cy
            if "ry_bl" in cfg and "ry" not in cfg:
                cfg["ry"] = float(cfg.pop("ry_bl")) * bl_cy
            if "center_bl" in cfg and "center" not in cfg:
                cb = cfg.pop("center_bl")
                cfg["center"] = (float(cb[0]) * bl_cy, float(cb[1]) * bl_cy)
            if "pad_bl" in cfg and "pad" not in cfg:
                cfg["pad"] = float(cfg.pop("pad_bl")) * bl_cy
            # Convert radius_bl inside sphere nodes and mol SMILES specs cleanly
            norm_nodes: List[Any] = []
            for nd_s in cfg.get("nodes") or ():
                if isinstance(nd_s, dict):
                    nd_c = dict(nd_s)
                    if nd_c.get("radius_bl") is not None and nd_c.get("radius") is None:
                        nd_c["radius"] = float(nd_c.pop("radius_bl")) * bl_cy
                    if nd_c.get("smiles") and nd_c.get("mol") is None:
                        from .workbench.mol import Mol as _MolCy
                        nd_c["mol"] = _MolCy.stamp(str(nd_c.pop("smiles")), bond_length=bl_cy, label_size=float(wb.label_size or 14.0))
                    norm_nodes.append(nd_c)
                else:
                    norm_nodes.append(nd_s)
            cfg["nodes"] = norm_nodes
            return cfg

        if op == "cycle":
            c_cfg = _prep_cycle_cfg({k: v for k, v in payload.items() if k not in ("op", "doc", "as")})
            c_nodes = c_cfg.pop("nodes", [])
            if payload.get("as") and "name" not in c_cfg:
                c_cfg["name"] = payload["as"]
            gh_c = wb.cycle(c_nodes, **c_cfg)
            return {
                "ok": True,
                "name": gh_c.name,
                "nodes": [h.name for h in getattr(gh_c, "nodes", ())],
                "arcs": [h.name for h in getattr(gh_c, "arcs", ())],
                "bbox": list(gh_c.bbox),
            }, True
        else:
            l_cfg = _prep_cycle_cfg(dict(payload.get("left") or {}))
            r_cfg = _prep_cycle_cfg(dict(payload.get("right") or {}))
            c_bl = payload.get("center_bl") or payload.get("at_bl") or (0.0, 0.0)
            center_pt = (float(c_bl[0]) * bl_cy, float(c_bl[1]) * bl_cy)
            gap_pt = float(payload["gap_bl"]) * bl_cy if payload.get("gap_bl") is not None else float(payload.get("gap", 52.0))
            gh_d = wb.dual_cycle(
                l_cfg,
                r_cfg,
                shared=payload.get("shared"),
                mode=str(payload.get("mode", "auto")),
                center=center_pt,
                gap=gap_pt,
                bridge=payload.get("bridge"),
                font=payload.get("font"),
                name=payload.get("name") or payload.get("as"),
            )
            return {
                "ok": True,
                "name": gh_d.name,
                "left_arcs": [h.name for h in getattr(getattr(gh_d, "left_cycle", None), "arcs", ())],
                "right_arcs": [h.name for h in getattr(getattr(gh_d, "right_cycle", None), "arcs", ())],
                "shared_node": getattr(getattr(gh_d, "shared_node", None), "name", None),
                "bbox": list(gh_d.bbox),
            }, True
    if op == "branch_at":
        bl_br = max(8.0, float(wb.bond_length or 25.2))

        def _res_pt_or_ref(val: Any) -> Any:
            if isinstance(val, (list, tuple)) and len(val) == 2 and all(isinstance(v, (int, float)) for v in val):
                return (float(val[0]) * bl_br, float(val[1]) * bl_br)
            return val

        to_v = _res_pt_or_ref(payload.get("to") if payload.get("to") is not None else payload.get("dst"))
        from_v = _res_pt_or_ref(payload.get("from") if payload.get("from") is not None else (payload.get("from_pt") if payload.get("from_pt") is not None else payload.get("src")))
        br_h = wb.branch_at(
            str(payload["arc"]),
            float(payload.get("t", 0.5)),
            to=to_v,
            from_pt=from_v,
            direction=str(payload.get("direction", "auto")),
            sagitta=float(payload["sagitta_bl"]) * bl_br if payload.get("sagitta_bl") is not None else (float(payload["sagitta"]) if payload.get("sagitta") is not None else None),
            bulge=float(payload["bulge"]) if payload.get("bulge") is not None else None,
            cw=bool(payload["cw"]) if payload.get("cw") is not None else None,
            strict_tangent=bool(payload.get("strict_tangent", True)),
            max_bulge=float(payload.get("max_bulge", 0.38)),
            arm_len=float(payload["arm_len_bl"]) * bl_br if payload.get("arm_len_bl") is not None else None,
            side=str(payload.get("side", "outside")),
            style=str(payload.get("style", "full")),
            arrowhead=payload.get("arrowhead"),
            dashed=bool(payload.get("dashed", False)),
            color=payload.get("color"),
            line_width=float(payload["line_width"]) if payload.get("line_width") is not None else None,
            head_size=int(payload["head_size"]) if payload.get("head_size") is not None else None,
            head_width=int(payload["head_width"]) if payload.get("head_width") is not None else None,
            head_center_size=int(payload["head_center_size"]) if payload.get("head_center_size") is not None else None,
            curve_mode=str(payload.get("curve_mode", "auto")),
            tangent_scale=float(payload.get("tangent_scale", 0.42)),
            pad=float(payload.get("pad_bl", 0.32)) * bl_br if payload.get("pad_bl") is not None else float(payload.get("pad", 8.0)),
            label=payload.get("label"),
            label_t=float(payload.get("label_t", 0.5)),
            label_offset=float(payload.get("label_offset", 12.0)),
            label_side=str(payload.get("label_side", "outside")),
            label_color=payload.get("label_color"),
            label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
            label_bold=bool(payload.get("label_bold", False)),
            badge=payload.get("badge"),
            badge_t=float(payload.get("badge_t", 0.5)),
            badge_style=str(payload.get("badge_style", "circle")),
            badge_fill=str(payload.get("badge_fill", "#111827")),
            badge_color=str(payload.get("badge_color", "#FFFFFF")),
            badge_border=payload.get("badge_border"),
            badge_size=float(payload.get("badge_size", 9.5)),
            name=payload.get("name") or payload.get("as"),
        )
        return {"ok": True, "name": br_h.name, "bbox": list(br_h.bbox)}, True
    if op == "arc_arrow":
        bl_aa = max(8.0, float(wb.bond_length or 25.2))

        def _res_aa_ep(val: Any) -> Any:
            if isinstance(val, (list, tuple)) and len(val) == 2 and all(isinstance(v, (int, float)) for v in val):
                return (float(val[0]) * bl_aa, float(val[1]) * bl_aa)
            return val

        src_aa = _res_aa_ep(payload.get("src") if payload.get("src") is not None else payload.get("from"))
        dst_aa = _res_aa_ep(payload.get("dst") if payload.get("dst") is not None else payload.get("to"))
        aa_h = wb.arc_arrow(
            src_aa,
            dst_aa,
            sagitta=float(payload["sagitta_bl"]) * bl_aa if payload.get("sagitta_bl") is not None else (float(payload["sagitta"]) if payload.get("sagitta") is not None else None),
            bulge=float(payload["bulge"]) if payload.get("bulge") is not None else None,
            cw=bool(payload.get("cw", True)),
            style=str(payload.get("style", "full")),
            arrowhead=payload.get("arrowhead"),
            tail_head=str(payload.get("tail_head", "")),
            dashed=bool(payload.get("dashed", False)),
            color=str(payload.get("color", "#000000")),
            line_width=float(payload.get("line_width", float(wb.line_width or 1.25))),
            head_size=int(payload.get("head_size", 680)),
            head_width=int(payload.get("head_width", 300)),
            head_center_size=int(payload.get("head_center_size", 750)),
            pad=float(payload["pad_bl"]) * bl_aa if payload.get("pad_bl") is not None else float(payload.get("pad", 6.0)),
            pad_start=(
                float(payload["pad_start_bl"]) * bl_aa
                if payload.get("pad_start_bl") is not None
                else (float(payload["pad_start"]) if payload.get("pad_start") is not None else None)
            ),
            pad_end=(
                float(payload["pad_end_bl"]) * bl_aa
                if payload.get("pad_end_bl") is not None
                else (float(payload["pad_end"]) if payload.get("pad_end") is not None else None)
            ),
            label=payload.get("label"),
            label_t=float(payload.get("label_t", 0.5)),
            label_offset=float(payload.get("label_offset", 12.0)),
            label_side=str(payload.get("label_side", "outside")),
            label_color=payload.get("label_color"),
            label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
            label_bold=bool(payload.get("label_bold", False)),
            badge=payload.get("badge"),
            badge_t=float(payload.get("badge_t", 0.5)),
            badge_style=str(payload.get("badge_style", "circle")),
            badge_fill=str(payload.get("badge_fill", "#111827")),
            badge_color=str(payload.get("badge_color", "#FFFFFF")),
            badge_border=payload.get("badge_border"),
            badge_size=float(payload.get("badge_size", 9.5)),
            name=payload.get("name") or payload.get("as"),
        )
        return {"ok": True, "name": aa_h.name, "bbox": list(aa_h.bbox)}, True
    if op == "spline_arrow":
        bl_sp = max(8.0, float(wb.bond_length or 25.2))
        raw_wps = payload.get("waypoints") or payload.get("points") or []
        norm_wps: List[Any] = []
        for wp in raw_wps:
            if isinstance(wp, (list, tuple)) and len(wp) == 2 and all(isinstance(v, (int, float)) for v in wp):
                norm_wps.append((float(wp[0]) * bl_sp, float(wp[1]) * bl_sp))
            else:
                norm_wps.append(wp)
        st_tan = tuple(float(v) for v in payload["start_tangent"][:2]) if payload.get("start_tangent") else None
        et_tan = tuple(float(v) for v in payload["end_tangent"][:2]) if payload.get("end_tangent") else None
        sp_h = wb.spline_arrow(
            norm_wps,
            start_tangent=st_tan,
            end_tangent=et_tan,
            match_start_tangent=bool(payload.get("match_start_tangent", True)),
            match_end_tangent=bool(payload.get("match_end_tangent", True)),
            tangent_scale=float(payload.get("tangent_scale", 0.42)),
            tension=float(payload.get("tension", 0.5)),
            style=str(payload.get("style", "full")),
            arrowhead=payload.get("arrowhead"),
            dashed=bool(payload.get("dashed", False)),
            color=str(payload.get("color", "#000000")),
            line_width=float(payload.get("line_width", float(wb.line_width or 1.15))),
            head_size=int(payload.get("head_size", 780)),
            head_width=int(payload.get("head_width", 240)),
            head_center_size=int(payload.get("head_center_size", 560)),
            pad=float(payload["pad_bl"]) * bl_sp if payload.get("pad_bl") is not None else float(payload.get("pad", 6.0)),
            pad_start=(
                float(payload["pad_start_bl"]) * bl_sp
                if payload.get("pad_start_bl") is not None
                else (float(payload["pad_start"]) if payload.get("pad_start") is not None else None)
            ),
            pad_end=(
                float(payload["pad_end_bl"]) * bl_sp
                if payload.get("pad_end_bl") is not None
                else (float(payload["pad_end"]) if payload.get("pad_end") is not None else None)
            ),
            label=payload.get("label"),
            label_t=float(payload.get("label_t", 0.5)),
            label_offset=float(payload.get("label_offset", 12.0)),
            label_side=str(payload.get("label_side", "outside")),
            label_color=payload.get("label_color"),
            label_size=float(payload["label_size"]) if payload.get("label_size") is not None else None,
            label_bold=bool(payload.get("label_bold", False)),
            badge=payload.get("badge"),
            badge_t=float(payload.get("badge_t", 0.5)),
            badge_style=str(payload.get("badge_style", "round_square")),
            badge_fill=str(payload.get("badge_fill", "#111827")),
            badge_color=str(payload.get("badge_color", "#FFFFFF")),
            badge_border=payload.get("badge_border"),
            badge_size=float(payload.get("badge_size", 11.0)),
            name=payload.get("name") or payload.get("as"),
        )
        return {"ok": True, "name": sp_h.name, "bbox": list(sp_h.bbox)}, True
    if op in ("reaction_junction", "merge_fork", "pathway_junction", "divergent_fork"):
        bl_rj = max(8.0, float(wb.bond_length or 25.2))

        def _norm_rj_pt(v: Any) -> Any:
            if isinstance(v, (list, tuple)) and len(v) == 2 and all(isinstance(x, (int, float)) for x in v):
                return (float(v[0]) * bl_rj, float(v[1]) * bl_rj)
            return v

        def _norm_rj_arm(arm: Any) -> Any:
            if isinstance(arm, dict):
                d = dict(arm)
                for k in ("from", "src", "to", "dst", "item", "target"):
                    if k in d:
                        d[k] = _norm_rj_pt(d[k])
                if isinstance(d.get("via"), list):
                    d["via"] = [_norm_rj_pt(vp) for vp in d["via"]]
                if isinstance(d.get("waypoints"), list):
                    d["waypoints"] = [_norm_rj_pt(vp) for vp in d["waypoints"]]
                return d
            return _norm_rj_pt(arm)

        rj_inputs = [_norm_rj_arm(a) for a in (payload.get("inputs") or payload.get("from") or [])]
        rj_outputs = [_norm_rj_arm(a) for a in (payload.get("outputs") or payload.get("to") or [])]
        rj_hub = _norm_rj_pt(payload.get("hub")) if payload.get("hub") is not None else None
        if rj_hub is None and payload.get("hub_bl") is not None:
            rj_hub = _norm_rj_pt(payload["hub_bl"])
        res_rj = wb.reaction_junction(
            rj_inputs,
            rj_outputs,
            hub=rj_hub,
            flow_dir=payload.get("flow_dir"),
            hub_ratio=float(payload.get("hub_ratio", 0.46)),
            stem_len=float(payload["stem_len_bl"]) * bl_rj if payload.get("stem_len_bl") is not None else float(payload.get("stem_len", 0.0)),
            end_style=str(payload.get("end_style", "fan")),
            tangent_scale=float(payload["tangent_scale"]) if payload.get("tangent_scale") is not None else None,
            tension=float(payload.get("tension", 0.5)),
            color=str(payload.get("color", "#000000")),
            line_width=float(payload["line_width"]) if payload.get("line_width") is not None else None,
            head_size=int(payload.get("head_size", 780)),
            head_width=int(payload.get("head_width", 240)),
            head_center_size=int(payload.get("head_center_size", 560)),
            pad=float(payload["pad_bl"]) * bl_rj if payload.get("pad_bl") is not None else float(payload.get("pad", 7.0)),
            in_arrowhead=str(payload.get("in_arrowhead", "None")),
            out_arrowhead=str(payload.get("out_arrowhead", "Full")),
            dashed=bool(payload.get("dashed", False)),
            name=payload.get("name") or payload.get("as"),
        )
        return {"ok": True, **res_rj}, True
    if op == "swap_substituents":
        from .surgical import _resolve_atom_ref

        item_sw = wb.get(str(payload["mol"]))
        raw_sw = getattr(item_sw, "_item", item_sw)
        mol_sw = getattr(item_sw, "mol", None)
        if mol_sw is None:
            raise ValueError(f"Item '{payload['mol']}' is not a molecule.")
        ref_a = payload.get("a") if payload.get("a") is not None else payload.get("sub_a")
        ref_b = payload.get("b") if payload.get("b") is not None else payload.get("sub_b")
        ref_c = payload.get("center")
        nid_a = _resolve_atom_ref(wb, raw_sw, mol_sw, ref_a)
        nid_b = _resolve_atom_ref(wb, raw_sw, mol_sw, ref_b)
        nid_c = _resolve_atom_ref(wb, raw_sw, mol_sw, ref_c) if ref_c is not None else None
        mol_sw.swap_substituents(nid_a, nid_b, center=nid_c)
        return {"ok": True, "mol": str(payload["mol"]), "swapped": [nid_a, nid_b]}, True
    if op == "set_palette":
        return (
            set_journal_palette(
                wb,
                str(payload.get("palette") or "navy_plum"),
                primary=payload.get("primary"),
                accent=payload.get("accent"),
                secondary=payload.get("secondary"),
                apply_existing=bool(payload.get("apply_existing", False)),
            ),
            True,
        )
    if op == "ui_layout":
        return (
            manage_ui_layout(
                str(payload.get("action", "get")),
                tool=payload.get("tool") or payload.get("tools"),
                panel=payload.get("panel"),
                visible=payload.get("visible"),
                floating=payload.get("floating"),
                area=payload.get("area"),
                actor=str(payload.get("actor", "ai")),
                min_uses=int(payload.get("min_uses", 3)),
                home=home,
            ),
            False,
        )

    raise ValueError(suggest_for_unknown_op(op))
