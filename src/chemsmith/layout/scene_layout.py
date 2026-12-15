"""Unified scene assembler supporting all 10 semantic layouts plus composable row/col/grid boxes."""

from __future__ import annotations

import inspect
import math
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ..core.ir import (
    AtomIR,
    BondIR,
    ChemIR,
    DisplayIntent,
    GroupBoxIR,
    MotifTagIR,
    StereoIR,
    ZERO_MOLECULE_SCENE_KINDS,
    ir_from_dict,
    ir_from_generic_haworth,
    ir_from_smiles,
    normalize_and_validate_scene,
    validate_generic_haworth_spec,
    verify_ir,
)
from ..core.label_truth import compute_visual_frame
from ..core.rich_text import estimate_spans_bbox, estimate_spans_width_height, parse_rich_text
from ..core.sugar_truth import compile_sugar_spec
from ..packs import PackBundle, load_packs
from ..scaffolds import default_scaffold_registry
from .balls import add_wavy_scission_bar
from .core_align import align_common_cores_across_molecules
from .models import AssembledMolecule, AssembledScene, _resolve_color_idx, ensure_builtin_colors
from .mol_assembler import assemble_molecule
from .scene_graph import (
    Box,
    build_arrow_dicts,
    layout_col,
    layout_grid,
    layout_row,
    merge_boxes,
)
from .scene_primitives import (
    _is_minimal_thesis,
    _is_thesis_style,
    _mol_visual_bbox,
    _preattach_markush_pg,
    _resolve_suppress_decorations,
    apply_annotations as _apply_annotations,
    apply_flip_label_overrides as _apply_flip_label_overrides,
    apply_hero_bond_highlights as _apply_hero_bond_highlights,
    apply_molecule_bracket as _apply_molecule_bracket,
    apply_molecule_highlights as _apply_molecule_highlights,
    apply_slide_frame as _apply_slide_frame,
    apply_slide_header as _apply_slide_header,
    apply_substituent_spheres as _apply_substituent_spheres,
    attach_substituent_legend_to_scene as _attach_substituent_legend_to_scene,
    build_curved_arrow_spec as _build_curved_arrow_spec,
    build_generic_haworth_molecule as _build_generic_haworth_molecule,
    build_optimization_table as _build_optimization_table,
    build_reaction_arrow_dicts as _build_reaction_arrow_dicts,
    build_substituent_legend_box as _build_substituent_legend_box,
    build_text_card as _build_text_card,
    layout_catalytic_cycle as _layout_catalytic_cycle,
    layout_three_line_scope as _layout_three_line_scope,
    markush_protect_to_annotation as _markush_protect_to_annotation,
    resolve_bracket_spec as _resolve_bracket_spec,
    scene_bbox as _scene_bbox,
    scene_heteroatom_label_bounds as _scene_heteroatom_label_bounds,
    translate_scene as _translate_scene,
    wrap_card_around_scene as _wrap_card_around_scene,
    wrap_rich_text as _wrap_rich_text,
)


def _mol_has_ring(mol: AssembledMolecule) -> bool:
    """Return True if the assembled molecule contains any cycle of size >= 3."""
    nodes = mol.nodes
    if not nodes:
        return False
    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    for bd in mol.bonds:
        u, v = bd["b"], bd["e"]
        if u in adj and v in adj:
            adj[u].append(v)
            adj[v].append(u)
    visited: set = set()
    for nid in nodes:
        if nid in visited:
            continue
        stack = [nid]
        v_cnt = 0
        e_deg = 0
        visited.add(nid)
        while stack:
            cur = stack.pop()
            v_cnt += 1
            e_deg += len(adj[cur])
            for nb in adj[cur]:
                if nb not in visited:
                    visited.add(nb)
                    stack.append(nb)
        if (e_deg // 2) >= v_cnt and v_cnt >= 3:
            return True
    return False


def _resolve_scope_item_ir(spec: Any, prefix: str = "sc") -> ChemIR:
    """Resolve a nested SMILES, sugar_spec, generic_haworth, or IR dict into a verified ChemIR."""
    if isinstance(spec, ChemIR):
        ir = spec
    elif isinstance(spec, str):
        ir = ir_from_smiles(spec, prefix=prefix)
    elif isinstance(spec, dict):
        if spec.get("generic_haworth") is not None:
            ir = ir_from_generic_haworth(spec["generic_haworth"], prefix=prefix)
        elif spec.get("ir") is not None:
            raw = spec["ir"]
            ir = raw if isinstance(raw, ChemIR) else ir_from_dict(raw)
        elif spec.get("sugar_spec") is not None:
            ir = compile_sugar_spec(spec["sugar_spec"])
        elif spec.get("smiles"):
            ir = ir_from_smiles(str(spec["smiles"]), prefix=prefix)
        else:
            raise ValueError("Nested item must specify 'smiles', 'sugar_spec', 'generic_haworth', or 'ir'.")
    else:
        raise ValueError(f"Unsupported nested item type: {type(spec).__name__}")
    verify_ir(ir)
    return ir


def _is_generic_haworth_ir(ir: Optional[ChemIR]) -> bool:
    return bool(ir is not None and isinstance(getattr(ir, "provenance", None), dict) and ir.provenance.get("source") == "generic_haworth")


_ASSEMBLE_MOL_ACCEPTS_POSE_SEED: Optional[bool] = None


def _assemble_molecule_accepts_pose_seed() -> bool:
    global _ASSEMBLE_MOL_ACCEPTS_POSE_SEED
    if _ASSEMBLE_MOL_ACCEPTS_POSE_SEED is None:
        try:
            params = inspect.signature(assemble_molecule).parameters
            _ASSEMBLE_MOL_ACCEPTS_POSE_SEED = "pose_seed" in params
        except Exception:
            _ASSEMBLE_MOL_ACCEPTS_POSE_SEED = False
    return bool(_ASSEMBLE_MOL_ACCEPTS_POSE_SEED)


def _load_pose_seed_api() -> Optional[Tuple[Any, Any, Any]]:
    """Defensively import M2-A PoseSeed helpers so scene_layout stays resilient across parallel builds."""
    try:
        from .pose_seed import (
            apply_pose_seed_to_intent,
            extract_pose_seed,
            seeds_match_core,
        )
        return (extract_pose_seed, seeds_match_core, apply_pose_seed_to_intent)
    except ImportError:
        return None


_RING_FLIP_CONFORMERS = frozenset({
    "1c4",
    "chair_1c4",
    "b25",
    "b2,5",
    "2,5b",
    "25b",
    "3h4",
    "3h4_generic",
    "3h4_sideon",
    "4h3_sideon",
    "2c5",
    "5c2",
    "5h4",
    "2t3",
    "3t2",
    "1s3",
    "3s1",
    "os2",
    "2so",
    "boat",
    "haworth",
})


def _collect_explicit_conformers(mol_intent: Optional[DisplayIntent]) -> List[str]:
    """Collect explicit non-auto conformer strings declared on mol_intent or its orientations."""
    if mol_intent is None:
        return []
    found: List[str] = []
    for raw_c in (
        getattr(mol_intent, "conformer", None),
        getattr(mol_intent, "oxocarbenium_conformer", None),
    ):
        if isinstance(raw_c, str) and raw_c.strip():
            s = raw_c.strip().lower()
            if s != "auto":
                found.append(s)
    for ov in (getattr(mol_intent, "orientations", None) or {}).values():
        if isinstance(ov, dict):
            for ck in ("conformer", "oxocarbenium_conformer"):
                raw_c = ov.get(ck)
                if isinstance(raw_c, str) and raw_c.strip():
                    s = raw_c.strip().lower()
                    if s != "auto":
                        found.append(s)
    return found


def _has_ring_flip_conformer(mol_intent: Optional[DisplayIntent]) -> bool:
    """Return True when target explicitly specifies a ring-flipping conformer (e.g. B25, 3H4_sideon, 1C4)."""
    return any(c in _RING_FLIP_CONFORMERS for c in _collect_explicit_conformers(mol_intent))


def _seed_conflicts_with_explicit_conformer(seed: Any, mol_intent: Optional[DisplayIntent]) -> bool:
    """Return True when target explicitly selects a conformer incompatible with an upstream ring-flip seed."""
    explicit_cs = _collect_explicit_conformers(mol_intent)
    if not explicit_cs or seed is None:
        return False
    if any(c in _RING_FLIP_CONFORMERS for c in explicit_cs):
        return True
    seed_confs: List[str] = []
    for attr in ("scaffold_template", "conformer", "oxocarbenium_conformer", "scaffold_conformer"):
        sv = getattr(seed, attr, None)
        if isinstance(sv, str) and sv.strip():
            seed_confs.append(sv.strip().lower())
    for map_attr in ("scaffold_conformers", "orientations", "scaffolds"):
        mv = getattr(seed, map_attr, None)
        if isinstance(mv, dict):
            for entry in mv.values():
                if isinstance(entry, str) and entry.strip():
                    seed_confs.append(entry.strip().lower())
                elif isinstance(entry, dict):
                    for ck in ("conformer", "oxocarbenium_conformer"):
                        ev = entry.get(ck)
                        if isinstance(ev, str) and ev.strip():
                            seed_confs.append(ev.strip().lower())
    if any(sc in _RING_FLIP_CONFORMERS for sc in seed_confs) and any(
        ec in ("4c1", "chair_4c1", "chair") for ec in explicit_cs
    ):
        return True
    return False


def _mol_explicit_id(
    item_ir: Optional[ChemIR],
    item_spec: Optional[Any] = None,
    pmi: Optional[Dict[str, Any]] = None,
) -> Optional[str]:
    if isinstance(item_spec, dict) and item_spec.get("id"):
        return str(item_spec["id"]).strip() or None
    if isinstance(pmi, dict) and pmi.get("id"):
        return str(pmi["id"]).strip() or None
    if item_ir is not None:
        for src in (getattr(item_ir, "identity", None), getattr(item_ir, "provenance", None)):
            if isinstance(src, dict) and src.get("id"):
                return str(src["id"]).strip() or None
    return None


def _mol_explicit_clone_source(
    mol_intent: Optional[DisplayIntent],
    item_ir: Optional[ChemIR],
    item_ov: Optional[Dict[str, Any]] = None,
    pmi: Optional[Dict[str, Any]] = None,
) -> Optional[str]:
    for src in (item_ov, pmi):
        if isinstance(src, dict):
            for ck in ("_cloned_from_id", "cloned_from_id", "cloned_from", "clone"):
                val = src.get(ck)
                if isinstance(val, str) and val.strip():
                    return val.strip()
    if mol_intent is not None:
        for ck in ("_cloned_from_id", "cloned_from_id", "cloned_from", "clone"):
            val = getattr(mol_intent, ck, None)
            if isinstance(val, str) and val.strip():
                return val.strip()
    if item_ir is not None and isinstance(getattr(item_ir, "provenance", None), dict):
        for ck in ("_cloned_from_id", "cloned_from_id", "cloned_from", "clone"):
            val = item_ir.provenance.get(ck)
            if isinstance(val, str) and val.strip():
                return val.strip()
    return None


def _mol_explicit_pose_seed(
    mol_intent: Optional[DisplayIntent],
    item_ir: Optional[ChemIR],
    item_ov: Optional[Dict[str, Any]] = None,
    pmi: Optional[Dict[str, Any]] = None,
) -> Optional[Any]:
    for src in (item_ov, pmi):
        if isinstance(src, dict):
            for pk in ("_pose_seed", "pose_seed"):
                if src.get(pk) is not None:
                    return src[pk]
    if mol_intent is not None:
        for pk in ("_pose_seed", "pose_seed"):
            val = getattr(mol_intent, pk, None)
            if val is not None:
                return val
    if item_ir is not None and isinstance(getattr(item_ir, "provenance", None), dict):
        for pk in ("_pose_seed", "pose_seed"):
            if item_ir.provenance.get(pk) is not None:
                return item_ir.provenance[pk]
    return None


def _resolve_inherit_pose(
    scene_spec: Optional[Dict[str, Any]],
    parent_intent: Optional[DisplayIntent],
    mol_intent: Optional[DisplayIntent],
    item_ir: Optional[ChemIR],
    item_ov: Optional[Dict[str, Any]] = None,
    pmi: Optional[Dict[str, Any]] = None,
) -> Tuple[bool, bool]:
    """Return (inherit_enabled, explicitly_forced_true) honoring target > scene > default=True."""
    target_val: Optional[bool] = None
    for cand in (
        item_ov.get("inherit_pose") if isinstance(item_ov, dict) else None,
        pmi.get("inherit_pose") if isinstance(pmi, dict) else None,
        getattr(mol_intent, "inherit_pose", None) if mol_intent is not None else None,
        item_ir.provenance.get("inherit_pose") if (item_ir is not None and isinstance(item_ir.provenance, dict)) else None,
    ):
        if isinstance(cand, bool):
            target_val = cand
            break
    if target_val is not None:
        if target_val is False:
            return (False, False)
        return (True, True)

    scene_val: Optional[bool] = None
    for cand in (
        scene_spec.get("inherit_pose") if isinstance(scene_spec, dict) else None,
        getattr(parent_intent, "inherit_pose", None) if parent_intent is not None else None,
    ):
        if isinstance(cand, bool):
            scene_val = cand
            break
    if scene_val is False:
        return (False, False)
    if _has_ring_flip_conformer(mol_intent):
        exp_s = _mol_explicit_pose_seed(mol_intent, item_ir, item_ov, pmi)
        exp_tpl = str(getattr(exp_s, "scaffold_template", "") or "").strip().lower() if exp_s is not None else ""
        mol_cs = _collect_explicit_conformers(mol_intent)
        if not (exp_s is not None and bool(getattr(exp_s, "from_clone", False)) and exp_tpl and all(c == exp_tpl for c in mol_cs)):
            return (False, False)
    return (True, False)


def _reaction_step_mol_groups(n_mols: int, scene_spec: Dict[str, Any]) -> List[List[int]]:
    """Partition reaction molecules into ordered step blocks separated by arrows (co-reactants share a block)."""
    raw_items = list(scene_spec.get("items") or [])
    if not raw_items:
        raw_items = [{"mol": i} for i in range(n_mols)]
    if not raw_items:
        return []
    connectors = list(scene_spec.get("connectors") or [])
    blocks_slots: List[List[Tuple[int, Any]]] = [[(0, raw_items[0])]]
    for idx in range(len(raw_items) - 1):
        conn = connectors[idx] if (connectors and idx < len(connectors)) else {"kind": "arrow"}
        if isinstance(conn, dict) and conn.get("kind") == "plus":
            blocks_slots[-1].append((idx + 1, raw_items[idx + 1]))
        else:
            blocks_slots.append([(idx + 1, raw_items[idx + 1])])

    mol_groups: List[List[int]] = []
    for blk in blocks_slots:
        grp: List[int] = []
        for slot_i, it_sp in blk:
            if isinstance(it_sp, dict) and "text" in it_sp:
                continue
            mi = int(it_sp.get("mol", slot_i)) if isinstance(it_sp, dict) else int(it_sp)
            if 0 <= mi < n_mols and mi not in grp:
                grp.append(mi)
        if grp:
            mol_groups.append(grp)
    return mol_groups


def _catalytic_cycle_assembly_plan(
    n_mols: int,
    scene_spec: Dict[str, Any],
) -> Tuple[List[int], Dict[int, List[int]]]:
    """Compute directional (assembly_order, upstream_mol_indices_by_target) for a catalytic cycle.

    Entering substrates (in_mol) are assembled first without cross-inheriting sideways; cycle nodes
    propagate forward node[i] -> node[i+1] (receiving in_mol from the incoming step arc); leaving
    out_mols and side_branches inherit strictly from their producing upstream node(s).
    """
    raw_nodes = list(scene_spec.get("cycle_nodes", scene_spec.get("cycle_mols", list(range(n_mols)))))
    n_cyc = len(raw_nodes)
    node_mol_by_pos: List[Optional[int]] = []
    for item in raw_nodes:
        mi: Optional[int] = None
        if isinstance(item, int) and not isinstance(item, bool) and 0 <= item < n_mols:
            mi = item
        elif isinstance(item, dict) and item.get("mol") is not None and "text" not in item:
            cand = int(item["mol"])
            if 0 <= cand < n_mols:
                mi = cand
        node_mol_by_pos.append(mi)

    steps = list(scene_spec.get("steps") or [])
    in_mols_by_step: Dict[int, List[int]] = {}
    out_mols_by_step: Dict[int, List[int]] = {}
    for sk, st_sp in enumerate(steps):
        if not isinstance(st_sp, dict):
            continue
        if st_sp.get("in_mol") is not None:
            mi = int(st_sp["in_mol"])
            if 0 <= mi < n_mols and mi not in in_mols_by_step.get(sk, []):
                in_mols_by_step.setdefault(sk, []).append(mi)
        if st_sp.get("out_mol") is not None:
            mi = int(st_sp["out_mol"])
            if 0 <= mi < n_mols and mi not in out_mols_by_step.get(sk, []):
                out_mols_by_step.setdefault(sk, []).append(mi)
    for tio in scene_spec.get("tangential_io") or ():
        if not isinstance(tio, dict) or tio.get("mol") is None:
            continue
        sk = int(tio.get("step", 0))
        mi = int(tio["mol"])
        if not (0 <= mi < n_mols):
            continue
        if str(tio.get("kind", "in")).lower() == "in":
            if mi not in in_mols_by_step.get(sk, []):
                in_mols_by_step.setdefault(sk, []).append(mi)
        else:
            if mi not in out_mols_by_step.get(sk, []):
                out_mols_by_step.setdefault(sk, []).append(mi)

    assembly_order: List[int] = []
    seen: set = set()
    upstream_by_target: Dict[int, List[int]] = {}

    def _add(mi: int, ups: List[int]) -> None:
        if mi in seen or not (0 <= mi < n_mols):
            return
        seen.add(mi)
        assembly_order.append(mi)
        upstream_by_target[mi] = [u for u in dict.fromkeys(ups) if u != mi]

    # Phase 1: entering substrates (feedstocks never inherit sideways from each other)
    all_in_mols: List[int] = []
    for sk in sorted(in_mols_by_step):
        for mi in in_mols_by_step[sk]:
            _add(mi, [])
            if mi not in all_in_mols:
                all_in_mols.append(mi)

    # Phase 2: cycle intermediates forward around the ring (node[i] -> node[i+1])
    placed_cycle_mols: List[int] = []
    for pos_i, mi in enumerate(node_mol_by_pos):
        if mi is None:
            continue
        incoming_step = (pos_i - 1) % n_cyc if n_cyc > 0 else 0
        ups: List[int] = []
        if placed_cycle_mols:
            ups.append(placed_cycle_mols[-1])
        ups.extend(in_mols_by_step.get(incoming_step, []))
        ups.extend(reversed(placed_cycle_mols[:-1]))
        ups.extend(all_in_mols)
        _add(mi, ups)
        placed_cycle_mols.append(mi)

    # Phase 3: leaving products (inherit from producing cycle node + entering step substrates, never sideways)
    for sk in sorted(out_mols_by_step):
        src_node = node_mol_by_pos[sk] if (0 <= sk < n_cyc) else None
        ups_out: List[int] = []
        if src_node is not None:
            ups_out.append(src_node)
        ups_out.extend(in_mols_by_step.get(sk, []))
        ups_out.extend(reversed(placed_cycle_mols))
        ups_out.extend(all_in_mols)
        for mi in out_mols_by_step[sk]:
            _add(mi, ups_out)

    # Phase 4: side_branches (from_mol -> to_mol)
    for sb in scene_spec.get("side_branches") or ():
        if not isinstance(sb, dict):
            continue
        to_i = int(sb.get("to_mol", -1))
        from_i = int(sb.get("from_mol", -1))
        if 0 <= to_i < n_mols:
            ups_sb: List[int] = []
            if 0 <= from_i < n_mols:
                ups_sb.append(from_i)
            ups_sb.extend(reversed(placed_cycle_mols))
            _add(to_i, ups_sb)

    # Phase 5: any remaining molecules in index order
    for mi in range(n_mols):
        _add(mi, [])

    return assembly_order, upstream_by_target


def _order_with_clone_deps(
    base_order: Sequence[int],
    clone_src_by_idx: Dict[int, str],
    id_to_idx: Dict[str, int],
) -> List[int]:
    """Ensure explicit clone source molecules are assembled before any molecule cloning them."""
    out: List[int] = []
    visited: set = set()
    in_stack: set = set()

    def _visit(mi: int) -> None:
        if mi in visited or mi in in_stack:
            return
        in_stack.add(mi)
        src_id = clone_src_by_idx.get(mi)
        if src_id and src_id in id_to_idx:
            src_idx = id_to_idx[src_id]
            if src_idx != mi:
                _visit(src_idx)
        in_stack.discard(mi)
        if mi not in visited:
            visited.add(mi)
            out.append(mi)

    for mi in base_order:
        _visit(mi)
    return out


def _find_best_matching_seed(
    candidate_seeds: Sequence[Any],
    target_ir: ChemIR,
    seeds_match_core_fn: Any,
) -> Optional[Any]:
    """Pick the best matching upstream PoseSeed (most recent first) where seeds_match_core returns True."""
    for cand_seed in candidate_seeds:
        if cand_seed is None:
            continue
        try:
            if seeds_match_core_fn(cand_seed, target_ir):
                return cand_seed
        except Exception:
            continue
    return None


def _clone_face_toward(val: Any) -> Any:
    """Safely copy face_toward whether it is a list, dict, directional str, or None."""
    if val is None:
        return []
    if isinstance(val, list):
        return list(val)
    if isinstance(val, tuple):
        return list(val)
    if isinstance(val, dict):
        return dict(val)
    return val


def _preserve_extra_intent_attrs(dst: DisplayIntent, src: DisplayIntent) -> DisplayIntent:
    """Keep dynamic M2/M3 attributes intact if apply_pose_seed_to_intent constructs a fresh DisplayIntent."""
    for attr in (
        "hero_bond",
        "inherit_pose",
        "flip_label",
        "edits",
        "transform",
        "fold_hint",
        "highlight_atoms",
        "highlight_rings",
        "_pose_seed",
        "pose_seed",
        "_cloned_from_id",
        "cloned_from_id",
    ):
        if getattr(dst, attr, None) is None and getattr(src, attr, None) is not None:
            try:
                setattr(dst, attr, getattr(src, attr))
            except Exception:
                pass
    return dst


def _assemble_ir_or_generic_haworth(
    item_ir: ChemIR,
    *,
    intent: DisplayIntent,
    style: Dict[str, Any],
    bundle: PackBundle,
    tag: str,
    pose_seed: Optional[Any] = None,
) -> AssembledMolecule:
    if _is_generic_haworth_ir(item_ir):
        gh_spec = dict(item_ir.provenance.get("generic_haworth") or {})
        eff_col = getattr(intent, "color", None)
        cidx = _resolve_color_idx(eff_col, style, default=3) if eff_col is not None else None
        return _build_generic_haworth_molecule(gh_spec, style=style, color_idx=cidx, tag=tag)
    if pose_seed is not None and _assemble_molecule_accepts_pose_seed():
        return assemble_molecule(item_ir, intent=intent, style_override=style, bundle=bundle, pose_seed=pose_seed)
    return assemble_molecule(item_ir, intent=intent, style_override=style, bundle=bundle)


def _mol_sugar_rings(
    mol: AssembledMolecule,
    scaffold_registry: Any = None,
) -> List[Tuple[str, List[str]]]:
    """Return ordered list of (plugin_name, ring_atom_ids) for drawn pyranose/furanose rings in mol."""
    nodes = mol.nodes
    if not nodes or mol.ir is None:
        return []
    found: List[Tuple[str, List[str]]] = []
    seen: set = set()

    if _is_generic_haworth_ir(mol.ir):
        gh_ring = [
            nid for nid in nodes
            if nid.endswith(("_top_l", "_o5", "_c1", "_bot_r", "_bot_l"))
        ]
        if len(gh_ring) >= 4:
            found.append(("generic_haworth", gh_ring))
            return found

    def _roles_for(kind: str) -> Tuple[str, ...]:
        if kind == "pyranose":
            return ("O5", "C1", "C2", "C3", "C4", "C5")
        return ("O4", "C1", "C2", "C3", "C4")

    for mt in getattr(mol.ir, "motifs", ()) or ():
        mk = str(getattr(mt, "kind", "") or "").lower()
        if mk not in ("pyranose", "furanose"):
            continue
        roles = _roles_for(mk)
        amap = getattr(mt, "atom_map", {}) or {}
        rids = [amap[r] for r in roles if r in amap and amap[r] in nodes]
        if len(rids) == len(roles):
            key = frozenset(rids)
            if key not in seen:
                seen.add(key)
                found.append((mk, rids))

    for sm in getattr(mol, "scaffold_matches", ()) or ():
        pk = str(getattr(sm, "plugin_name", "") or "").lower()
        if pk not in ("pyranose", "furanose"):
            continue
        roles = _roles_for(pk)
        amap = getattr(sm, "atom_map", {}) or {}
        rids = [amap[r] for r in roles if r in amap and amap[r] in nodes]
        if len(rids) < len(roles):
            rids = [aid for aid in getattr(sm, "core_atom_ids", ()) if aid in nodes]
        if len(rids) >= 5:
            key = frozenset(rids)
            if key not in seen:
                seen.add(key)
                found.append((pk, rids))

    reg = scaffold_registry if scaffold_registry is not None else default_scaffold_registry()
    for _, sm in reg.match_all(mol.ir):
        pk = str(getattr(sm, "plugin_name", "") or "").lower()
        if pk not in ("pyranose", "furanose"):
            continue
        roles = _roles_for(pk)
        amap = getattr(sm, "atom_map", {}) or {}
        rids = [amap[r] for r in roles if r in amap and amap[r] in nodes]
        if len(rids) < len(roles):
            rids = [aid for aid in getattr(sm, "core_atom_ids", ()) if aid in nodes]
        if len(rids) >= 5:
            key = frozenset(rids)
            if key not in seen:
                seen.add(key)
                found.append((pk, rids))
    return found


def _mol_primary_sugar_ring_atoms(
    mol: AssembledMolecule,
    preferred_kind: Optional[str] = None,
    scaffold_registry: Any = None,
) -> Optional[List[str]]:
    """Return atom IDs of the primary drawn pyranose/furanose ring (preferring preferred_kind if set)."""
    rings = _mol_sugar_rings(mol, scaffold_registry=scaffold_registry)
    if not rings:
        return None
    if preferred_kind:
        for pk, rids in rings:
            if pk == preferred_kind:
                return rids
    return rings[0][1]


def _mol_sugar_ring_center_xy(
    mol: AssembledMolecule,
    *,
    scaffold_registry: Any = None,
) -> Optional[Tuple[float, float]]:
    """Return (cx, cy) of sugar ring(s): exact center for 1 ring, combined multi-ring centroid for >=2 rings."""
    nodes = mol.nodes
    if not nodes:
        return None
    reg = scaffold_registry if scaffold_registry is not None else default_scaffold_registry()
    rings = _mol_sugar_rings(mol, scaffold_registry=reg)
    if not rings:
        return None
    if len(rings) == 1:
        rids = rings[0][1]
        n_r = float(len(rids))
        return (
            sum(float(nodes[a]["x"]) for a in rids) / n_r,
            sum(float(nodes[a]["y"]) for a in rids) / n_r,
        )
    cxs = [sum(float(nodes[a]["x"]) for a in rids) / float(len(rids)) for _, rids in rings]
    cys = [sum(float(nodes[a]["y"]) for a in rids) / float(len(rids)) for _, rids in rings]
    n_rings = float(len(rings))
    return (sum(cxs) / n_rings, sum(cys) / n_rings)


def _mol_ring_center_y(mol: AssembledMolecule, *, scaffold_registry: Any = None) -> float:
    """Compute vertical center of the molecule's sugar ring(s) (combined centroid if >=2 rings; fallback to scaffold/6/5-ring or bbox center)."""
    nodes = mol.nodes
    if not nodes:
        return 0.0
    reg = scaffold_registry if scaffold_registry is not None else default_scaffold_registry()
    sugar_xy = _mol_sugar_ring_center_xy(mol, scaffold_registry=reg)
    if sugar_xy is not None:
        return sugar_xy[1]

    if mol.ir is not None:
        for _, sm in reg.match_all(mol.ir):
            pk = str(getattr(sm, "plugin_name", "") or "").lower()
            if pk == "adamantane":
                b = mol.bbox(pad=0.0)
                return 0.5 * (b[1] + b[3])
            core_in = [aid for aid in getattr(sm, "core_atom_ids", ()) if aid in nodes]
            if len(core_in) >= 5:
                return sum(float(nodes[a]["y"]) for a in core_in) / float(len(core_in))

    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    for bd in mol.bonds:
        u, v = bd["b"], bd["e"]
        if u in adj and v in adj:
            adj[u].append(v)
            adj[v].append(u)
    ring_atoms: List[str] = []
    for target_len in (6, 5):
        for nid in sorted(nodes):
            stack: List[List[str]] = [[nid]]
            while stack:
                path = stack.pop()
                if len(path) == target_len:
                    if nid in adj[path[-1]]:
                        ring_atoms = path
                        break
                    continue
                for nxt in adj[path[-1]]:
                    if nxt not in path and nxt >= nid:
                        stack.append(path + [nxt])
            if ring_atoms:
                break
        if ring_atoms:
            break
    if ring_atoms:
        return sum(float(nodes[a]["y"]) for a in ring_atoms) / float(len(ring_atoms))
    b = mol.bbox(pad=0.0)
    return 0.5 * (b[1] + b[3])


_AUTO_SCAFFOLD_ID_RE = re.compile(r"^(?:fur|pyr)_\d+$")
_SCAFFOLD_OPT_KEYS = (
    "view", "conformer", "oxocarbenium_conformer", "anomeric_bond_style", "projection",
    "rotate_deg", "auto_rotate", "c6_rotamer",
)


def _merge_orientations(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    out = {k: (dict(v) if isinstance(v, dict) else v) for k, v in (base or {}).items()}
    for k, v in (override or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = {**out[k], **v}
        else:
            out[k] = dict(v) if isinstance(v, dict) else v
    return out


def _slice_orientations_for_subset(
    parent_orients: Dict[str, Any],
    irs_sub: Sequence[ChemIR],
    orig_indices: Sequence[int],
    fur_offset: int,
    pyr_offset: int,
    scaffold_registry,
) -> Tuple[Dict[str, Any], int, int]:
    """Map scene-level sequential scaffold & molecule-prefixed orientations into a subset's local namespace."""
    if not parent_orients:
        return {}, fur_offset, pyr_offset

    sliced: Dict[str, Any] = {}
    if isinstance(parent_orients.get("__molecule__"), dict):
        sliced["__molecule__"] = dict(parent_orients["__molecule__"])
    if "align_core" in parent_orients:
        sliced["align_core"] = parent_orients["align_core"]

    local_fur = 0
    local_pyr = 0
    g_fur = fur_offset
    g_pyr = pyr_offset

    for (sub_i, orig_i), ir_i in zip(enumerate(orig_indices), irs_sub):
        mol_id = ir_i.identity.get("id") or ir_i.provenance.get("id")
        prefixes = [p for p in (str(mol_id) if mol_id else "", f"mol_{orig_i}", f"m{orig_i}", str(orig_i)) if p]
        mol_lvl_spec: Dict[str, Any] = {}
        for pref in reversed(prefixes):
            pv = parent_orients.get(pref)
            if isinstance(pv, dict):
                mol_lvl_spec.update(pv)
        if mol_lvl_spec:
            sliced[f"mol_{sub_i}"] = dict(mol_lvl_spec)
            if mol_id:
                sliced[str(mol_id)] = dict(mol_lvl_spec)
            if len(irs_sub) == 1:
                mol_meta = dict(sliced.get("__molecule__", {}))
                for mk in ("color", "rotate_deg", "align_core"):
                    if mk in mol_lvl_spec:
                        mol_meta[mk] = mol_lvl_spec[mk]
                if mol_meta:
                    sliced["__molecule__"] = mol_meta

        hits = scaffold_registry.match_all(ir_i)
        for _, m in hits:
            if m.plugin_name == "furanose":
                g_fur += 1
                local_fur += 1
                global_key = f"fur_{g_fur}"
                local_key = f"fur_{local_fur}"
            elif m.plugin_name == "pyranose":
                g_pyr += 1
                local_pyr += 1
                global_key = f"pyr_{g_pyr}"
                local_key = f"pyr_{local_pyr}"
            else:
                global_key = m.match_id
                local_key = m.match_id

            is_auto = bool(_AUTO_SCAFFOLD_ID_RE.match(m.match_id))
            spec: Dict[str, Any] = {}
            if isinstance(parent_orients.get(global_key), dict):
                spec.update(parent_orients[global_key])
            if (not is_auto) and isinstance(parent_orients.get(m.match_id), dict):
                spec.update(parent_orients[m.match_id])
            for mk in _SCAFFOLD_OPT_KEYS:
                if mk in mol_lvl_spec:
                    spec[mk] = mol_lvl_spec[mk]
            for pref in reversed(prefixes):
                for sc_k in (global_key, m.match_id):
                    if not sc_k:
                        continue
                    pk = f"{pref}.{sc_k}"
                    if isinstance(parent_orients.get(pk), dict):
                        spec.update(parent_orients[pk])
            if spec:
                target_k = local_key if is_auto else m.match_id
                sliced[target_k] = spec

    return sliced, g_fur, g_pyr


def _merge_style_overrides(
    base: Optional[Dict[str, Any]],
    override: Optional[Dict[str, Any]],
) -> Optional[Dict[str, Any]]:
    if not base and not override:
        return None
    out: Dict[str, Any] = dict(base or {})
    if isinstance(out.get("colors"), dict):
        out["colors"] = dict(out["colors"])
    for k, v in (override or {}).items():
        if v is None:
            continue
        if k == "colors" and isinstance(v, dict):
            merged_cols = dict(out.get("colors") or {})
            merged_cols.update(v)
            out["colors"] = merged_cols
        else:
            out[k] = v
    return out or None


def _apply_style_overrides(style: Dict[str, Any], overrides: Optional[Dict[str, Any]]) -> None:
    """Apply per-figure inline style_overrides cleanly onto a shallow copy of the loaded style dict."""
    if not isinstance(overrides, dict) or not overrides:
        return
    colors_dict = dict(style.get("colors") or {"bg": "#FFFFFF", "fg": "#000000"})
    cidx_map = {str(k): int(v) for k, v in (style.get("color_indices") or {"bg": 2, "fg": 3}).items()}
    for k, v in overrides.items():
        if v is None:
            continue
        if k == "colors" and isinstance(v, dict):
            next_idx = max(cidx_map.values(), default=25) + 1
            for cname, chex in v.items():
                cs = str(cname)
                colors_dict[cs] = str(chex)
                if cs not in cidx_map:
                    cidx_map[cs] = next_idx
                    next_idx += 1
        else:
            style[k] = v
    style["colors"] = colors_dict
    style["color_indices"] = cidx_map


def _extract_item_style_overrides(item: Any, *, allow_direct_color: bool = True) -> Dict[str, Any]:
    """Extract DisplayIntent style_role/color/balls/substituent_spheres/conformer/escape-hatch overrides."""
    if not isinstance(item, dict):
        return {}
    out: Dict[str, Any] = {}
    for nested_k in ("intent", "display_intent"):
        sub = item.get(nested_k)
        if isinstance(sub, dict):
            out.update(sub)
    if item.get("style_role") is not None and "style_role" not in out:
        out["style_role"] = item["style_role"]
    if item.get("style_overrides") is not None:
        out["style_overrides"] = _merge_style_overrides(out.get("style_overrides"), item["style_overrides"])
    if item.get("scaffolds") is not None and "scaffolds" not in out:
        out["scaffolds"] = item["scaffolds"]
    if item.get("alkyne_dir") is not None and "alkyne_dir" not in out:
        out["alkyne_dir"] = item["alkyne_dir"]
    if allow_direct_color and item.get("color") is not None and "color" not in out:
        out["color"] = item["color"]
    if item.get("balls") is not None and "balls" not in out:
        out["balls"] = list(item["balls"])
    if item.get("substituent_spheres") is not None and "substituent_spheres" not in out:
        raw_ss = item["substituent_spheres"]
        out["substituent_spheres"] = [raw_ss] if isinstance(raw_ss, dict) else list(raw_ss)
    if item.get("markush_protect") is not None and "markush_protect" not in out:
        out["markush_protect"] = item["markush_protect"]
    for bk in ("bracketed", "bracket", "bracket_charge", "bracket_style"):
        if item.get(bk) is not None and bk not in out:
            out[bk] = item[bk]
    if item.get("oxocarbenium_conformer") is not None and "oxocarbenium_conformer" not in out:
        out["oxocarbenium_conformer"] = item["oxocarbenium_conformer"]
    if item.get("conformer") is not None and "conformer" not in out:
        out["conformer"] = item["conformer"]
    if out.get("conformer") is None and out.get("oxocarbenium_conformer") is not None:
        out["conformer"] = out["oxocarbenium_conformer"]
    for extra_k in (
        "hero_bond",
        "inherit_pose",
        "flip_label",
        "edits",
        "transform",
        "fold_hint",
        "face_toward",
        "highlight_atoms",
        "highlight_rings",
        "_pose_seed",
        "pose_seed",
        "_cloned_from_id",
        "cloned_from_id",
        "clone",
    ):
        if item.get(extra_k) is not None and extra_k not in out:
            out[extra_k] = item[extra_k]
    return out


def _build_display_intent(
    *,
    style_pack: str,
    abbreviate: Dict[str, Any],
    balls: List[Dict[str, Any]],
    orientations: Dict[str, Any],
    layout_policy: Optional[str],
    highlights: List[Dict[str, Any]],
    annotations: List[Dict[str, Any]],
    face_toward: Any,
    align_core: Optional[bool],
    scene: Dict[str, Any],
    style_overrides: Optional[Dict[str, Any]] = None,
    style_role: Optional[str] = None,
    color: Optional[Any] = None,
    substituent_spheres: Optional[List[Dict[str, Any]]] = None,
    markush_protect: Optional[Any] = None,
    bracketed: Optional[bool] = None,
    bracket: Optional[Any] = None,
    bracket_charge: Optional[str] = None,
    bracket_style: Optional[str] = None,
    oxocarbenium_conformer: Optional[str] = None,
    conformer: Optional[str] = None,
    scaffolds: Optional[Any] = None,
    alkyne_dir: Optional[str] = None,
    transform: Optional[str] = None,
    fold_hint: Optional[str] = None,
    highlight_atoms: Optional[Any] = None,
    highlight_rings: Optional[Any] = None,
    hero_bond: Optional[Any] = None,
    inherit_pose: Optional[bool] = None,
    flip_label: Optional[Any] = None,
    explicit_heteroatom_me: Optional[bool] = None,
    explicit_methyl: Optional[bool] = None,
    terminal_carbons: Optional[str] = None,
    label_bond_compensation: Optional[float] = None,
    abbreviate_exclude: Optional[List[str]] = None,
    bond_styles: Optional[Dict[str, str]] = None,
    wavy_anomeric: Optional[bool] = None,
    edits: Optional[Any] = None,
    pose_seed: Optional[Any] = None,
    cloned_from_id: Optional[str] = None,
) -> DisplayIntent:
    eff_conf = conformer if conformer is not None else oxocarbenium_conformer
    di_fields = getattr(DisplayIntent, "__dataclass_fields__", {})
    kwargs: Dict[str, Any] = {
        "style_pack": style_pack,
        "style_overrides": dict(style_overrides) if isinstance(style_overrides, dict) else None,
        "style_role": style_role,
        "color": color,
        "abbreviate": abbreviate,
        "balls": balls,
        "substituent_spheres": list(substituent_spheres or []),
        "markush_protect": markush_protect,
        "bracketed": bracketed,
        "bracket": bracket,
        "bracket_charge": bracket_charge,
        "bracket_style": bracket_style,
        "orientations": orientations,
        "oxocarbenium_conformer": oxocarbenium_conformer,
        "conformer": eff_conf,
        "scaffolds": scaffolds,
        "alkyne_dir": alkyne_dir,
        "layout_policy": layout_policy,
        "highlights": highlights,
        "annotations": annotations,
        "face_toward": _clone_face_toward(face_toward),
        "align_core": align_core,
        "scene": scene,
    }
    optional_extras: Dict[str, Any] = {
        "transform": transform,
        "fold_hint": fold_hint,
        "highlight_atoms": highlight_atoms,
        "highlight_rings": highlight_rings,
        "hero_bond": hero_bond,
        "inherit_pose": inherit_pose,
        "flip_label": flip_label,
        "explicit_heteroatom_me": explicit_heteroatom_me,
        "explicit_methyl": explicit_methyl,
        "terminal_carbons": terminal_carbons,
        "label_bond_compensation": label_bond_compensation,
        "abbreviate_exclude": abbreviate_exclude,
        "bond_styles": bond_styles,
        "wavy_anomeric": wavy_anomeric,
        "edits": edits,
        "pose_seed": pose_seed,
        "_pose_seed": pose_seed,
        "cloned_from_id": cloned_from_id,
        "_cloned_from_id": cloned_from_id,
    }
    post_attach: Dict[str, Any] = {}
    for k_ex, v_ex in optional_extras.items():
        if v_ex is None:
            continue
        if k_ex in di_fields:
            kwargs[k_ex] = v_ex
        else:
            post_attach[k_ex] = v_ex
    di = DisplayIntent(**kwargs)
    for k_ex, v_ex in post_attach.items():
        setattr(di, k_ex, v_ex)
    return di


def _sub_intent(
    parent: DisplayIntent,
    override: Dict[str, Any],
    scene_dict: Dict[str, Any],
    per_mol_balls: Optional[List[Dict[str, Any]]] = None,
) -> DisplayIntent:
    eff_orients = _merge_orientations(parent.orientations, override.get("orientations", {}))
    eff_style_role = override.get("style_role", getattr(parent, "style_role", None))
    eff_style_ov = _merge_style_overrides(getattr(parent, "style_overrides", None), override.get("style_overrides"))
    eff_color = override.get("color", getattr(parent, "color", None))
    eff_oxo_conf = override.get("oxocarbenium_conformer", getattr(parent, "oxocarbenium_conformer", None))
    eff_conf = override.get("conformer", getattr(parent, "conformer", None))
    if eff_conf is None and eff_oxo_conf is not None:
        eff_conf = eff_oxo_conf
    eff_scaffolds = override.get("scaffolds", getattr(parent, "scaffolds", None))
    eff_alkyne_dir = override.get("alkyne_dir", getattr(parent, "alkyne_dir", None))
    eff_transform = override.get("transform", getattr(parent, "transform", None))
    eff_fold_hint = override.get("fold_hint", getattr(parent, "fold_hint", None))
    eff_hl_atoms = override.get("highlight_atoms", getattr(parent, "highlight_atoms", None))
    eff_hl_rings = override.get("highlight_rings", getattr(parent, "highlight_rings", None))
    eff_markush = override.get("markush_protect", getattr(parent, "markush_protect", None))
    eff_bracketed = override.get("bracketed", getattr(parent, "bracketed", None))
    eff_bracket = override.get("bracket", getattr(parent, "bracket", None))
    eff_bracket_charge = override.get("bracket_charge", getattr(parent, "bracket_charge", None))
    eff_bracket_style = override.get("bracket_style", getattr(parent, "bracket_style", None))
    eff_hero_bond = override.get("hero_bond", getattr(parent, "hero_bond", None))
    eff_inherit_pose = override.get("inherit_pose", getattr(parent, "inherit_pose", None))
    eff_flip_label = override.get("flip_label", getattr(parent, "flip_label", None))
    eff_exp_het_me = override.get("explicit_heteroatom_me", getattr(parent, "explicit_heteroatom_me", None))
    eff_exp_me = override.get("explicit_methyl", getattr(parent, "explicit_methyl", None))
    eff_term_c = override.get("terminal_carbons", getattr(parent, "terminal_carbons", None))
    eff_lbc = override.get("label_bond_compensation", getattr(parent, "label_bond_compensation", None))
    if isinstance(eff_lbc, bool):
        eff_lbc = 0.12 if eff_lbc else 0.0
    eff_abbr_ex = list(getattr(parent, "abbreviate_exclude", None) or [])
    for _ex_o in (override.get("abbreviate_exclude") or ()):
        if _ex_o not in eff_abbr_ex:
            eff_abbr_ex.append(_ex_o)
    eff_bond_styles = dict(getattr(parent, "bond_styles", None) or {})
    if isinstance(override.get("bond_styles"), dict):
        eff_bond_styles.update(override["bond_styles"])
    eff_wavy_anom = override.get("wavy_anomeric", getattr(parent, "wavy_anomeric", None))
    eff_edits = override.get("edits", getattr(parent, "edits", None))
    eff_pose_seed = (
        override.get("_pose_seed")
        if override.get("_pose_seed") is not None
        else override.get("pose_seed", getattr(parent, "_pose_seed", getattr(parent, "pose_seed", None)))
    )
    eff_cloned_from = (
        override.get("_cloned_from_id")
        if override.get("_cloned_from_id") is not None
        else override.get(
            "cloned_from_id",
            override.get(
                "clone",
                getattr(parent, "_cloned_from_id", getattr(parent, "cloned_from_id", None)),
            ),
        )
    )
    raw_sp = override.get("substituent_spheres")
    if raw_sp is not None:
        eff_spheres = [raw_sp] if isinstance(raw_sp, dict) else list(raw_sp)
    else:
        eff_spheres = list(getattr(parent, "substituent_spheres", []) or [])
    return _build_display_intent(
        style_pack=str(override.get("style_pack", parent.style_pack)),
        style_overrides=eff_style_ov,
        abbreviate={**parent.abbreviate, **override.get("abbreviate", {})},
        balls=list(override.get("balls", per_mol_balls if per_mol_balls is not None else parent.balls)),
        orientations=eff_orients,
        layout_policy=override.get("layout_policy", parent.layout_policy),
        highlights=list(parent.highlights) + list(override.get("highlights", [])),
        annotations=list(override.get("annotations", [])),
        face_toward=_clone_face_toward(override.get("face_toward", parent.face_toward)),
        align_core=override.get("align_core", parent.align_core),
        scene=scene_dict,
        style_role=eff_style_role,
        color=eff_color,
        substituent_spheres=eff_spheres,
        markush_protect=eff_markush,
        bracketed=eff_bracketed,
        bracket=eff_bracket,
        bracket_charge=eff_bracket_charge,
        bracket_style=eff_bracket_style,
        oxocarbenium_conformer=eff_oxo_conf,
        conformer=eff_conf,
        scaffolds=eff_scaffolds,
        alkyne_dir=eff_alkyne_dir,
        transform=eff_transform,
        fold_hint=eff_fold_hint,
        highlight_atoms=eff_hl_atoms,
        highlight_rings=eff_hl_rings,
        hero_bond=eff_hero_bond,
        inherit_pose=eff_inherit_pose,
        flip_label=eff_flip_label,
        explicit_heteroatom_me=eff_exp_het_me,
        explicit_methyl=eff_exp_me,
        terminal_carbons=eff_term_c,
        label_bond_compensation=eff_lbc,
        abbreviate_exclude=eff_abbr_ex or None,
        bond_styles=eff_bond_styles or None,
        wavy_anomeric=eff_wavy_anom,
        edits=eff_edits,
        pose_seed=eff_pose_seed,
        cloned_from_id=eff_cloned_from,
    )


def _flatten_affiliated_molecules(scene: AssembledScene) -> None:
    """Append deduplicated affiliated_assemblies (e.g. markush_pg) onto scene.molecules."""
    seen: set = {id(m) for m in scene.molecules}
    extra: List[AssembledMolecule] = []
    for m in scene.molecules:
        for child in getattr(m, "affiliated_assemblies", ()):
            if id(child) not in seen:
                seen.add(id(child))
                extra.append(child)
    if extra:
        scene.molecules.extend(extra)


def _subblock_scene_dict(blk: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    if "children" in blk and "scene" not in blk:
        return blk
    sc = blk.get("scene")
    return sc if isinstance(sc, dict) else None


def _is_card_block(blk: Dict[str, Any]) -> bool:
    if blk.get("card"):
        return True
    sc = _subblock_scene_dict(blk)
    return bool(sc and str(sc.get("kind", "")).lower() == "text_card")


def _is_nested_row_of_cards(blk: Dict[str, Any]) -> bool:
    if blk.get("card"):
        return False
    sc = _subblock_scene_dict(blk)
    if not sc:
        return False
    sk = str(sc.get("kind", "")).lower()
    sl = str(sc.get("layout", "")).lower()
    sd = str(sc.get("direction", "")).lower()
    is_row = (
        (sk == "row")
        or (sk == "composite" and (sl == "row" or (not sl and sd == "row")))
        or ("children" in blk and "scene" not in blk and (sl == "row" or sd == "row"))
    )
    if not is_row:
        return False
    ch_list = list(sc.get("blocks", sc.get("children", [])))
    return bool(ch_list) and all(_is_card_block(ch) for ch in ch_list)


def _measure_card_nat_dims(
    bx: Box,
    csp: Optional[Dict[str, Any]],
    bond_len: float,
) -> Tuple[float, float]:
    sb = bx.full_bbox(pad=0.0)
    w_in, h_in = sb[2] - sb[0], sb[3] - sb[1]
    if csp:
        px_c = float(csp.get("pad_x_bl", 0.9)) * bond_len
        pt_c = float(csp.get("pad_top_bl", 1.1)) * bond_len
        pb_c = float(csp.get("pad_bot_bl", 0.65)) * bond_len
        nat_w = max(w_in + 2.0 * px_c, float(csp.get("min_width_bl", 0.0)) * bond_len, float(csp.get("fixed_width", 0.0)))
        nat_h = max(h_in + pt_c + pb_c, float(csp.get("min_height_bl", 0.0)) * bond_len, float(csp.get("fixed_height", 0.0)))
        return nat_w, nat_h
    cb = bx.card_bbox()
    return max(w_in, cb[2] - cb[0]), max(h_in, cb[3] - cb[1])


def _is_no_go_conn(conn: Dict[str, Any]) -> bool:
    a_style = str(conn.get("style", conn.get("arrow_style", conn.get("arrow_type", "solid")))).lower()
    return a_style in ("no_go", "no_go_cross", "failed") or bool(conn.get("failed")) or bool(conn.get("cross"))


def _layout_reaction_row(
    asms: List[AssembledMolecule],
    scene_spec: Dict[str, Any],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    *,
    intent: Optional[DisplayIntent] = None,
    bundle: Optional[PackBundle] = None,
    all_annotations: Optional[List[Dict[str, Any]]] = None,
    column_spec: Optional[Dict[str, Any]] = None,
    defer_citation: bool = False,
    no_auto_wrap: bool = False,
) -> Dict[str, Any]:
    """Place molecules/text-slots left-to-right (with optional multi-row wrapping) and connectors/captions."""
    connectors = list(scene_spec.get("connectors", []))
    arrow_specs = list(scene_spec.get("arrows", [{}]))
    steps_specs = list(scene_spec.get("steps", []))
    subtitles = list(scene_spec.get("subtitles", []))
    titles = list(scene_spec.get("titles", []))
    raw_yield_notes = list(scene_spec.get("yield_notes", []))

    raw_items = list(scene_spec.get("items", []))
    if not raw_items:
        raw_items = [{"mol": i} for i in range(len(asms))]

    if not raw_items:
        return {
            "arrows": [],
            "captions": [],
            "dividers": [],
            "extra_molecules": [],
            "last_item_cx": 0.0,
            "min_row_x": None,
            "min_row_y": 0.0,
            "max_row_x": 0.0,
            "max_row_y": 0.0,
            "reaction_metrics": None,
        }

    # Resolve per-item yield_notes (supporting scene.yield_notes[], item.yield_note/product_note, and scene.yield_note/product_note)
    yield_notes: List[str] = [
        str(raw_yield_notes[i]).strip() if i < len(raw_yield_notes) and raw_yield_notes[i] is not None else ""
        for i in range(len(raw_items))
    ]
    for idx_yn, it_sp_yn in enumerate(raw_items):
        if isinstance(it_sp_yn, dict) and not yield_notes[idx_yn]:
            yn_it = it_sp_yn.get("yield_note") if it_sp_yn.get("yield_note") is not None else it_sp_yn.get("product_note")
            if yn_it is not None and str(yn_it).strip():
                yield_notes[idx_yn] = str(yn_it).strip()
    sc_yn = scene_spec.get("yield_note") if scene_spec.get("yield_note") is not None else scene_spec.get("product_note")
    if sc_yn is not None and str(sc_yn).strip() and not yield_notes[-1]:
        yield_notes[-1] = str(sc_yn).strip()

    # Resolve connector specs between adjacent items
    conn_between: List[Dict[str, Any]] = []
    arrow_idx = 0
    for idx in range(len(raw_items) - 1):
        if connectors and idx < len(connectors):
            conn = dict(connectors[idx])
        else:
            base_arr = dict(arrow_specs[min(arrow_idx, len(arrow_specs) - 1)]) if arrow_specs else {}
            if arrow_idx >= len(arrow_specs):
                base_arr.pop("convergent_branch", None)
            if steps_specs and arrow_idx < len(steps_specs) and isinstance(steps_specs[arrow_idx], dict):
                base_arr = {**base_arr, **steps_specs[arrow_idx]}
            if "failed" not in base_arr and scene_spec.get("failed"):
                base_arr["failed"] = bool(scene_spec["failed"])
            if "cross" not in base_arr and scene_spec.get("cross"):
                base_arr["cross"] = bool(scene_spec["cross"])
            conn = {"kind": "arrow", **base_arr}
            arrow_idx += 1
        conn_between.append(conn)

    # Group items connected by '+' into reactant/product blocks separated by reaction arrows
    blocks: List[List[Tuple[int, Any]]] = [[(0, raw_items[0])]]
    step_arrows: List[Dict[str, Any]] = []
    for idx, conn in enumerate(conn_between):
        if conn.get("kind") == "plus":
            blocks[-1].append((idx + 1, raw_items[idx + 1]))
        else:
            step_arrows.append(conn)
            blocks.append([(idx + 1, raw_items[idx + 1])])

    num_steps = len(step_arrows)
    default_gap_bl = 0.85 if (no_auto_wrap and num_steps >= 2) else 1.25
    gap = float(scene_spec.get("gap_bl", default_gap_bl)) * bond_len
    if column_spec is not None and column_spec.get("arrow_gap") is not None:
        gap = float(column_spec["arrow_gap"])
    min_ink_gap = 16.5

    # Precompute molecule-attached bracket / circled_charge annotation padding so arrows never collide with them
    eff_anns = list(all_annotations or [])
    if not eff_anns:
        if intent is not None and getattr(intent, "annotations", None):
            eff_anns.extend(intent.annotations)
        if scene_spec.get("annotations"):
            eff_anns.extend(scene_spec["annotations"])
    mol_bracket_pad: Dict[int, float] = {}
    mol_cc_anns: Dict[int, List[Dict[str, Any]]] = {}
    for ann in eff_anns:
        if not isinstance(ann, dict):
            continue
        ak = ann.get("kind", "")
        if ak in ("bracket", "pair_bracket") and "bbox" not in ann:
            bpad = float(ann.get("pad_pt", 10.0)) + 2.0
            if "mols" in ann and isinstance(ann["mols"], (list, tuple)):
                for m_bi in ann["mols"]:
                    mi_b = int(m_bi)
                    mol_bracket_pad[mi_b] = max(mol_bracket_pad.get(mi_b, 0.0), bpad)
            else:
                mi_b = int(ann.get("mol", 0))
                mol_bracket_pad[mi_b] = max(mol_bracket_pad.get(mi_b, 0.0), bpad)
        elif ak == "circled_charge":
            mi_c = int(ann.get("mol", 0))
            mol_cc_anns.setdefault(mi_c, []).append(ann)

    def _mol_full_vis_bbox(mi_r: int, mol_asm: AssembledMolecule) -> Tuple[float, float, float, float]:
        vf = compute_visual_frame(mol_asm, style, include_implicit_h=True)
        ax, ay = vf.core_anchor
        el_v, er_v, et_v, eb_v = vf.ink_extents
        vx0, vy0, vx1, vy1 = (ax - el_v, ay - et_v, ax + er_v, ay + eb_v)
        for cc_ann in mol_cc_anns.get(mi_r, ()):
            from .scene_primitives import _find_atom_id as _find_aid_sp
            aid_c = _find_aid_sp(mol_asm, str(cc_ann.get("atom", "O5")))
            if aid_c and aid_c in mol_asm.nodes:
                nd_c = mol_asm.nodes[aid_c]
                cx_c = float(nd_c["x"]) + float(cc_ann.get("dx_bl", 0.45)) * bond_len
                cy_c = float(nd_c["y"]) + float(cc_ann.get("dy_bl", -0.45)) * bond_len
                rad_c = float(cc_ann.get("radius", 10.5))
                vx0 = min(vx0, cx_c - rad_c)
                vx1 = max(vx1, cx_c + rad_c)
                vy0 = min(vy0, cy_c - rad_c)
                vy1 = max(vy1, cy_c + rad_c)
        bpad = mol_bracket_pad.get(mi_r, 0.0)
        if bpad > 0.0:
            vx0 -= bpad
            vx1 += bpad
            vy0 -= bpad
            vy1 += bpad
        return (vx0, vy0, vx1, vy1)

    def _mol_layout_hbounds(mi_r: int, mol_asm: AssembledMolecule) -> Tuple[float, float, Tuple[float, float, float, float]]:
        """Return (lay_x0, lay_x1, full_vis_bbox) via VisualFrame guaranteeing >= min_ink_gap true ink clearance."""
        vf = compute_visual_frame(mol_asm, style, include_implicit_h=True)
        core_pad = 0.35 * bond_len
        vb = _mol_full_vis_bbox(mi_r, mol_asm)
        lay_x0 = min(vf.core_bbox[0] - core_pad, vb[0] + gap - min_ink_gap)
        lay_x1 = max(vf.core_bbox[2] + core_pad, vb[2] - gap + min_ink_gap)
        return (lay_x0, lay_x1, vb)

    # Detect shared sugar scaffold across reactant/product blocks so sugar chairs stay level on arrow_y
    # while non-sugar co-reactants (e.g. 1-Adamantanol, Ph2P(O)H) align by their VisualFrame core_anchor.
    scaffold_registry = default_scaffold_registry()
    sugar_rings_by_mol: Dict[int, List[Tuple[str, List[str]]]] = {
        i: _mol_sugar_rings(m, scaffold_registry=scaffold_registry) for i, m in enumerate(asms)
    }
    block_sugar_kinds: List[set] = []
    n_sugar_mols = 0
    for blk in blocks:
        kinds_b: set = set()
        for i_idx, it_sp in blk:
            if not (isinstance(it_sp, dict) and "text" in it_sp):
                mi_r = int(it_sp.get("mol", i_idx)) if isinstance(it_sp, dict) else int(it_sp)
                sr = sugar_rings_by_mol.get(mi_r, [])
                if sr:
                    n_sugar_mols += 1
                    for sk_name, _ in sr:
                        kinds_b.add(sk_name)
        block_sugar_kinds.append(kinds_b)
    sugar_blocks = [ks for ks in block_sugar_kinds if ks]
    has_shared_sugar = (len(sugar_blocks) >= 2) or (len(blocks) == 1 and n_sugar_mols >= 2)
    preferred_sugar_kind: Optional[str] = None
    if sugar_blocks:
        common_kinds = set.intersection(*sugar_blocks)
        if "pyranose" in common_kinds:
            preferred_sugar_kind = "pyranose"
        elif "furanose" in common_kinds:
            preferred_sugar_kind = "furanose"

    sugar_atoms_by_mol: Dict[int, Optional[List[str]]] = {}
    for i, rings in sugar_rings_by_mol.items():
        if not rings:
            sugar_atoms_by_mol[i] = None
        elif preferred_sugar_kind:
            matched_pref = next((rids for pk, rids in rings if pk == preferred_sugar_kind), None)
            sugar_atoms_by_mol[i] = matched_pref if matched_pref is not None else rings[0][1]
        else:
            sugar_atoms_by_mol[i] = rings[0][1]

    if "align" in scene_spec and scene_spec["align"] is not None:
        align_mode = str(scene_spec["align"]).lower()
    elif has_shared_sugar:
        align_mode = "sugar_center"
    elif _is_thesis_style(style) and any(_mol_has_ring(m) for m in asms):
        align_mode = "ring_center"
    else:
        align_mode = "bbox_center"

    def _item_align_cy(mi_r: int, mol_asm: AssembledMolecule) -> float:
        vf_a = compute_visual_frame(mol_asm, style, include_implicit_h=True)
        rings_i = sugar_rings_by_mol.get(mi_r) or []
        sr_atoms = sugar_atoms_by_mol.get(mi_r)
        if align_mode in ("sugar_center", "ring_center"):
            if len(rings_i) >= 2:
                return vf_a.core_anchor[1]
            if sr_atoms:
                return sum(float(mol_asm.nodes[a]["y"]) for a in sr_atoms) / float(len(sr_atoms))
            if align_mode == "sugar_center" or has_shared_sugar:
                return vf_a.core_anchor[1]
            return _mol_ring_center_y(mol_asm, scaffold_registry=scaffold_registry)
        return vf_a.core_anchor[1]

    plus_gap = 1.35 * bond_len

    # Collect & pre-assemble any convergent vertical T-branches keyed by 0-based step index
    raw_branches_by_step: Dict[int, Dict[str, Any]] = {}
    cb_single = scene_spec.get("convergent_branch")
    if isinstance(cb_single, dict):
        sk = int(cb_single.get("step", cb_single.get("arrow_index", 0)))
        raw_branches_by_step[sk] = cb_single
    elif isinstance(cb_single, list):
        for cb_it in cb_single:
            if isinstance(cb_it, dict):
                sk = int(cb_it.get("step", cb_it.get("arrow_index", 0)))
                raw_branches_by_step[sk] = cb_it
    cb_multi = scene_spec.get("convergent_branches")
    if isinstance(cb_multi, list):
        for cb_it in cb_multi:
            if isinstance(cb_it, dict):
                sk = int(cb_it.get("step", cb_it.get("arrow_index", 0)))
                raw_branches_by_step[sk] = cb_it
    for k_s, s_conn in enumerate(step_arrows):
        if isinstance(s_conn.get("convergent_branch"), dict):
            raw_branches_by_step[k_s] = s_conn["convergent_branch"]

    preassembled_branches: Dict[int, Dict[str, Any]] = {}
    if raw_branches_by_step and num_steps > 0:
        eff_intent = (
            intent
            if intent is not None
            else DisplayIntent(style_pack=str(style.get("name", "standard_acs")))
        )
        eff_bundle = bundle if bundle is not None else load_packs()
        for sk in sorted(raw_branches_by_step):
            if 0 <= sk < num_steps:
                br_info = _preassemble_convergent_branch(
                    raw_branches_by_step[sk],
                    sk,
                    intent=eff_intent,
                    style=style,
                    bundle=eff_bundle,
                    bond_len=bond_len,
                    label_size=label_size,
                    default_gap_bl=float(scene_spec.get("gap_bl", 1.1)),
                )
                if br_info is not None:
                    preassembled_branches[sk] = br_info

    def _measure_item(idx: int, it_spec: Any) -> Dict[str, Any]:
        if isinstance(it_spec, dict) and "text" in it_spec:
            txt_slot = str(it_spec["text"])
            tsz_s = float(it_spec.get("size", label_size))
            tfc_s = int(it_spec.get("face", 1))
            sp_sl = parse_rich_text(txt_slot, default_size=tsz_s, default_face=tfc_s, style=style)
            tw_sl, th_sl = estimate_spans_width_height(sp_sl, default_size=tsz_s)
            w = tw_sl
            rel_min_y = -0.5 * th_sl - 0.15 * bond_len
            rel_max_y = +0.5 * th_sl + 0.15 * bond_len
            cy_ref = 0.0
        else:
            mi_r = int(it_spec.get("mol", idx)) if isinstance(it_spec, dict) else int(it_spec)
            mol_asm = asms[mi_r]
            vf_m = compute_visual_frame(mol_asm, style, include_implicit_h=True)
            lx0, lx1, vb = _mol_layout_hbounds(mi_r, mol_asm)
            core_pad = 0.35 * bond_len
            cy_ref = _item_align_cy(mi_r, mol_asm)
            w = lx1 - lx0
            rel_min_y = min(vf_m.core_bbox[1] - core_pad, vb[1]) - cy_ref
            rel_max_y = max(vf_m.core_bbox[3] + core_pad, vb[3]) - cy_ref
        title_txt = titles[idx] if (idx < len(titles) and titles[idx]) else ""
        sub_txt = subtitles[idx] if (idx < len(subtitles) and subtitles[idx]) else ""
        yn_txt = yield_notes[idx] if (idx < len(yield_notes) and yield_notes[idx]) else ""
        title_w = title_h = 0.0
        sub_w = sub_h = 0.0
        yn_w = yn_h = 0.0
        cap_bot = rel_max_y
        next_y_rel = rel_max_y + 1.15 * label_size
        if title_txt:
            sp_t = parse_rich_text(title_txt, default_size=label_size, default_face=1, style=style)
            title_w, title_h = estimate_spans_width_height(sp_t, default_size=label_size)
            next_y_rel += title_h + 0.35 * label_size
            cap_bot = max(cap_bot, next_y_rel)
        if sub_txt:
            sp_s = parse_rich_text(sub_txt, default_size=label_size, style=style)
            sub_w, sub_h = estimate_spans_width_height(sp_s, default_size=label_size)
            next_y_rel += sub_h + 0.30 * label_size
            cap_bot = max(cap_bot, next_y_rel)
        if yn_txt:
            sp_yn = parse_rich_text(yn_txt, default_size=label_size, default_face=0, style=style)
            yn_w, yn_h = estimate_spans_width_height(sp_yn, default_size=label_size)
            cap_bot = max(cap_bot, next_y_rel + yn_h)
        cap_max_w = max(title_w, sub_w, yn_w)
        return {
            "idx": idx,
            "spec": it_spec,
            "w": w,
            "cap_max_w": cap_max_w,
            "rel_min_y": rel_min_y,
            "rel_max_y": rel_max_y,
            "cap_bot": cap_bot,
            "cy_ref": cy_ref,
            "title": title_txt,
            "title_w": title_w,
            "title_h": title_h,
            "subtitle": sub_txt,
            "sub_w": sub_w,
            "sub_h": sub_h,
            "yield_note": yn_txt,
            "yn_w": yn_w,
            "yn_h": yn_h,
        }

    def _measure_block(blk: List[Tuple[int, Any]]) -> Tuple[float, float, float, List[Dict[str, Any]]]:
        items_m = [_measure_item(i_idx, i_sp) for i_idx, i_sp in blk]
        total_w = sum(m["w"] for m in items_m) + max(0, len(items_m) - 1) * plus_gap
        min_y_b = min(m["rel_min_y"] for m in items_m)
        max_y_b = max(m["cap_bot"] for m in items_m)
        return total_w, min_y_b, max_y_b, items_m

    def _measure_arrow(step_k: int, conn: Dict[str, Any]) -> Dict[str, Any]:
        reag = conn.get("reagent", "")
        cond = conn.get("condition", "")
        if conn.get("flip_label"):
            reag, cond = cond, reag
        rw = estimate_spans_width_height(parse_rich_text(reag, default_size=label_size, style=style), label_size)[0] if reag else 0.0
        cw = estimate_spans_width_height(parse_rich_text(cond, default_size=label_size, style=style), label_size)[0] if cond else 0.0
        a_style = str(conn.get("style", conn.get("arrow_style", conn.get("arrow_type", "solid")))).lower()
        if a_style in ("retro", "retrosynthesis"):
            a_style = "retrosynthetic"
        is_no_go = _is_no_go_conn(conn)
        default_arr_bl = 2.6 if (no_auto_wrap and num_steps >= 2) else 3.2
        min_arrow_len = float(conn.get("length_bl", default_arr_bl)) * bond_len + (16.0 if is_no_go else 0.0)
        lbl_pad_x = 40.0 if is_no_go else 16.0
        arrow_len = max(min_arrow_len, rw + lbl_pad_x, cw + lbl_pad_x)
        if column_spec is not None and num_steps == 1 and step_k == 0:
            arrow_len = max(arrow_len, float(column_spec["arrow_x1"]) - float(column_spec["arrow_x0"]))

        br = preassembled_branches.get(step_k)
        stem_x_frac: Optional[float] = None
        reag_zone_side = "center"
        if br is not None:
            cb = br["spec"]
            label_side = str(cb.get("label_side", "auto") or "auto").lower()
            stem_x_frac_raw = cb.get("stem_x_frac")
            stem_gap = max(24.0, 1.0 * bond_len)
            if reag:
                if label_side == "left":
                    stem_x_frac = float(stem_x_frac_raw) if stem_x_frac_raw is not None else 0.74
                    arrow_len = max(
                        arrow_len,
                        rw + 48.0 + stem_gap,
                        (rw + 34.0) / max(0.15, stem_x_frac),
                        28.0 / max(0.15, 1.0 - stem_x_frac),
                    )
                    reag_zone_side = "left"
                else:
                    stem_x_frac = float(stem_x_frac_raw) if stem_x_frac_raw is not None else 0.24
                    arrow_len = max(
                        arrow_len,
                        rw + 48.0 + stem_gap,
                        (rw + 34.0) / max(0.15, 1.0 - stem_x_frac),
                        28.0 / max(0.15, stem_x_frac),
                    )
                    reag_zone_side = "right"
            else:
                stem_x_frac = float(stem_x_frac_raw) if stem_x_frac_raw is not None else 0.5
                reag_zone_side = "center"
            if br["stem_lbl_w"] > 0.0:
                arrow_len = max(
                    arrow_len,
                    (0.40 * bond_len + br["stem_lbl_w"] + 10.0) / max(0.15, 1.0 - stem_x_frac),
                )

        extra_no_go = 7.0 if is_no_go else 0.0
        rel_min_y = -extra_no_go if is_no_go else 0.0
        rel_max_y = extra_no_go if is_no_go else 0.0
        reag_y_rel = None
        cond_y_rel = None
        if reag:
            sp_r = parse_rich_text(reag, default_size=label_size, style=style)
            _, rh_r = estimate_spans_width_height(sp_r, label_size)
            extra_h = max(0.0, rh_r - 0.86 * label_size)
            reag_pad = 0.85 if a_style in ("retrosynthetic", "hollow") else 0.65
            reag_y_rel = -reag_pad * label_size - extra_h - extra_no_go
            rel_min_y = min(rel_min_y, reag_y_rel - 0.72 * label_size)
        if cond:
            sp_c = parse_rich_text(cond, default_size=label_size, style=style)
            _, ch_c = estimate_spans_width_height(sp_c, label_size)
            cond_pad = 1.50 if a_style in ("retrosynthetic", "hollow") else 1.35
            cond_y_rel = +cond_pad * label_size + extra_no_go
            rel_max_y = max(rel_max_y, cond_y_rel - 0.72 * label_size + ch_c)
        return {
            "step_k": step_k,
            "conn": conn,
            "arrow_len": arrow_len,
            "rel_min_y": rel_min_y,
            "rel_max_y": rel_max_y,
            "reag": reag,
            "cond": cond,
            "reag_y_rel": reag_y_rel,
            "cond_y_rel": cond_y_rel,
            "stem_x_frac": stem_x_frac,
            "reag_zone_side": reag_zone_side,
        }

    wrap_after_raw = scene_spec.get("wrap_after")
    wrap_after = int(wrap_after_raw) if wrap_after_raw is not None else None
    if scene_spec.get("max_width_pt") is not None:
        max_width_pt: Optional[float] = float(scene_spec["max_width_pt"])
    elif no_auto_wrap or column_spec is not None:
        max_width_pt = None
    elif _is_thesis_style(style) and num_steps >= 2:
        max_width_pt = float(style.get("max_content_width_pt", 520.0))
    else:
        max_width_pt = None
    cont_arrow = bool(scene_spec.get("continuation_arrow", True))

    blk0_w, _, _, _ = _measure_block(blocks[0])
    rows_plan: List[List[Tuple[str, Any]]] = [[("block", blocks[0])]]
    cur_row_w = blk0_w
    blocks_in_row = 1

    for k, arr_conn in enumerate(step_arrows):
        nxt_blk = blocks[k + 1]
        arr_m = _measure_arrow(k, arr_conn)
        nxt_w, _, _, _ = _measure_block(nxt_blk)
        added_w = gap + arr_m["arrow_len"] + gap + nxt_w
        should_wrap = False
        if wrap_after is not None and blocks_in_row >= wrap_after:
            should_wrap = True
        elif max_width_pt is not None and (cur_row_w + added_w) > max_width_pt and blocks_in_row >= 1:
            should_wrap = True
        if should_wrap:
            if cont_arrow:
                rows_plan.append([("arrow", (k, arr_conn)), ("block", nxt_blk)])
                cur_row_w = arr_m["arrow_len"] + gap + nxt_w
            else:
                rows_plan[-1].append(("arrow", (k, arr_conn)))
                rows_plan.append([("block", nxt_blk)])
                cur_row_w = nxt_w
            blocks_in_row = 1
        else:
            rows_plan[-1].extend([("arrow", (k, arr_conn)), ("block", nxt_blk)])
            cur_row_w += added_w
            blocks_in_row += 1

    use_col_spec = (
        column_spec is not None
        and len(rows_plan) == 1
        and num_steps == 1
        and len(blocks) == 2
    )

    min_row_x: Optional[float] = None
    min_row_y = 0.0
    max_row_x = 0.0
    max_row_y = 0.0
    content_x0: Optional[float] = None
    content_x1 = 0.0
    row0_arrow_y = 0.0
    arrows: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []
    dividers: List[Dict[str, Any]] = []
    extra_molecules: List[AssembledMolecule] = []
    last_item_cx = 0.0
    row_gap_y = float(scene_spec.get("row_gap_bl", 1.15)) * bond_len
    prev_row_bot = 0.0

    for r_idx, row_ops in enumerate(rows_plan):
        rel_min_r = 0.0
        rel_max_r = 0.0
        row_elems: List[Tuple[float, float, float]] = []
        row_arrow_x: Dict[int, Tuple[float, Dict[str, Any]]] = {}
        row_items_all: List[Dict[str, Any]] = []
        sim_x = 0.0
        for op_i, (op_kind, op_val) in enumerate(row_ops):
            if op_kind == "block":
                w_b, b_min_y, _, items_m = _measure_block(op_val)
                rel_min_r = min(rel_min_r, b_min_y)
                row_items_all.extend(items_m)
                ix = sim_x
                for sub_j, m in enumerate(items_m):
                    row_elems.append((ix, ix + m["w"], m["rel_min_y"]))
                    ix += m["w"] + (plus_gap if sub_j < len(items_m) - 1 else 0.0)
                sim_x += w_b + gap
            else:
                step_k, arr_conn = op_val
                am = _measure_arrow(step_k, arr_conn)
                rel_min_r = min(rel_min_r, am["rel_min_y"])
                rel_max_r = max(rel_max_r, am["rel_max_y"])
                a_sim_x = float(column_spec["arrow_x0"]) if (use_col_spec and column_spec is not None) else sim_x
                row_elems.append((a_sim_x, a_sim_x + am["arrow_len"], am["rel_min_y"]))
                row_arrow_x[op_i] = (a_sim_x, am)
                sim_x = a_sim_x + am["arrow_len"] + gap

        # Shared horizontal title/subtitle/yield_note baseline metrics for this row (zero wasted space if untitled)
        row_max_mol_rel_y = max((m["rel_max_y"] for m in row_items_all), default=0.0)
        row_has_title = any(bool(m["title"]) for m in row_items_all)
        row_has_sub = any(bool(m["subtitle"]) for m in row_items_all)
        row_has_yn = any(bool(m["yield_note"]) for m in row_items_all)
        row_max_title_h = max((m["title_h"] for m in row_items_all if m["title"]), default=0.0)
        row_max_sub_h = max((m["sub_h"] for m in row_items_all if m["subtitle"]), default=0.0)
        row_max_yn_h = max((m["yn_h"] for m in row_items_all if m["yield_note"]), default=0.0)
        row_title_y_rel = row_max_mol_rel_y + 1.15 * label_size
        row_sub_y_rel = (
            row_title_y_rel + row_max_title_h + 0.35 * label_size
            if row_has_title
            else row_title_y_rel
        )
        if row_has_sub:
            row_yn_y_rel = row_sub_y_rel + row_max_sub_h + 0.30 * label_size
        elif row_has_title:
            row_yn_y_rel = row_title_y_rel + row_max_title_h + 0.35 * label_size
        else:
            row_yn_y_rel = row_title_y_rel
        if row_has_yn:
            row_cap_bot_rel = max(
                row_max_mol_rel_y,
                row_yn_y_rel - 0.72 * label_size + row_max_yn_h + 0.35 * label_size,
            )
        elif row_has_sub:
            row_cap_bot_rel = max(
                row_max_mol_rel_y,
                row_sub_y_rel - 0.72 * label_size + row_max_sub_h + 0.35 * label_size,
            )
        elif row_has_title:
            row_cap_bot_rel = max(
                row_max_mol_rel_y,
                row_title_y_rel - 0.72 * label_size + row_max_title_h + 0.35 * label_size,
            )
        else:
            row_cap_bot_rel = row_max_mol_rel_y
        rel_max_r = max(rel_max_r, row_cap_bot_rel)

        # Plan vertical clearance for any convergent branches mounted on this row
        row_branch_plans: Dict[int, Dict[str, Any]] = {}
        placed_br_boxes: List[Tuple[float, float, float]] = []
        for op_i, (op_kind, op_val) in enumerate(row_ops):
            if op_kind != "arrow":
                continue
            step_k, arr_conn = op_val
            br = preassembled_branches.get(step_k)
            if br is None:
                continue
            x_tail_sim, am = row_arrow_x[op_i]
            cb = br["spec"]
            s_frac = am["stem_x_frac"] if am["stem_x_frac"] is not None else 0.5
            stem_x = x_tail_sim + s_frac * am["arrow_len"]
            br_x0 = stem_x - br["left_ext"]
            br_x1 = stem_x + br["right_ext"]

            stem_len_bl = float(cb.get("stem_length_bl", 1.85))
            y_br_bot_rel = -(stem_len_bl + 0.22) * bond_len

            if am["reag"]:
                y_br_bot_rel = min(y_br_bot_rel, am["rel_min_y"] - 0.55 * bond_len)

            if br["stem_lbl_h"] > 0.0:
                label_side = str(cb.get("label_side", "auto") or "auto").lower()
                if am["reag"] and label_side != "left":
                    stem_lbl_floor_rel = am["rel_min_y"] - 0.35 * bond_len
                else:
                    stem_lbl_floor_rel = -0.35 * bond_len
                y_br_bot_rel = min(
                    y_br_bot_rel,
                    stem_lbl_floor_rel - br["stem_lbl_h"] - 0.40 * bond_len - 0.22 * bond_len,
                )

            horiz_pad = 0.55 * bond_len
            overlapping_tops = [
                e_min_y
                for (ex0, ex1, e_min_y) in row_elems
                if ex1 >= (br_x0 - horiz_pad) and ex0 <= (br_x1 + horiz_pad)
            ]
            if overlapping_tops:
                y_br_bot_rel = min(y_br_bot_rel, min(overlapping_tops) - 0.85 * bond_len)

            for prev_x0, prev_x1, prev_top_rel in placed_br_boxes:
                if prev_x1 >= (br_x0 - horiz_pad) and prev_x0 <= (br_x1 + horiz_pad):
                    y_br_bot_rel = min(y_br_bot_rel, prev_top_rel - 0.65 * bond_len)

            br_top_rel = y_br_bot_rel - br["height"]
            rel_min_r = min(rel_min_r, br_top_rel)
            placed_br_boxes.append((br_x0, br_x1, br_top_rel))
            row_branch_plans[op_i] = {
                "step_k": step_k,
                "br": br,
                "y_br_bot_rel": y_br_bot_rel,
            }

        row_cy = 0.0 if r_idx == 0 else (prev_row_bot + row_gap_y - rel_min_r)
        if r_idx == 0:
            row0_arrow_y = row_cy
        cur_x = 0.0
        row_max_y_actual = row_cy
        row_actual_mol_bottom: Optional[float] = None
        row_placed_slots: List[Tuple[int, float, str, str, str, float, float, float]] = []
        block_op_counter = 0

        for op_i, (op_kind, op_val) in enumerate(row_ops):
            if op_kind == "block":
                w_b_act, _, _, items_m = _measure_block(op_val)
                is_reactant_blk = (block_op_counter == 0)
                is_product_blk = (block_op_counter == 1)
                block_op_counter += 1

                # Precompute explicit target x positions when aligned under column_spec
                slot_x_targets: Optional[List[float]] = None
                explicit_plus_x: Optional[float] = None
                if use_col_spec and column_spec is not None:
                    if is_reactant_blk:
                        if len(items_m) == 2 and column_spec.get("has_plus"):
                            d_x0 = float(column_spec["col_donor_x0"])
                            d_w = float(column_spec["col_donor_w"])
                            a_x0 = float(column_spec["col_acc_x0"])
                            a_w = float(column_spec["col_acc_w"])
                            slot_x_targets = [
                                d_x0 + 0.5 * (d_w - items_m[0]["w"]),
                                a_x0 + 0.5 * (a_w - items_m[1]["w"]),
                            ]
                            explicit_plus_x = float(column_spec["plus_x"])
                        elif len(items_m) == 1:
                            d_x0 = float(column_spec["col_donor_x0"])
                            left_end = float(column_spec["arrow_x0"]) - gap
                            slot_x_targets = [d_x0 + 0.5 * ((left_end - d_x0) - items_m[0]["w"])]
                        else:
                            # >= 3 reactants: right-align block cleanly before arrow_x0 - gap
                            start_x = float(column_spec["arrow_x0"]) - gap - w_b_act
                            slot_x_targets = []
                            tx_acc = start_x
                            for m_it in items_m:
                                slot_x_targets.append(tx_acc)
                                tx_acc += m_it["w"] + plus_gap
                    elif is_product_blk:
                        p_x0 = float(column_spec["prod_x0"])
                        p_w = float(column_spec["col_prod_w"])
                        if len(items_m) == 1:
                            slot_x_targets = [p_x0 + 0.5 * (p_w - items_m[0]["w"])]
                        else:
                            start_p = p_x0 + 0.5 * (p_w - w_b_act)
                            slot_x_targets = []
                            tx_acc = start_p
                            for m_it in items_m:
                                slot_x_targets.append(tx_acc)
                                tx_acc += m_it["w"] + plus_gap

                for sub_j, m in enumerate(items_m):
                    idx = m["idx"]
                    it_spec = m["spec"]
                    place_x = slot_x_targets[sub_j] if slot_x_targets is not None else cur_x
                    if isinstance(it_spec, dict) and "text" in it_spec:
                        txt_slot = str(it_spec["text"])
                        tsz_s = float(it_spec.get("size", label_size))
                        tfc_s = int(it_spec.get("face", 1))
                        tcol_s = _resolve_color_idx(it_spec.get("color", "fg"), style, default=3)
                        sp_sl = parse_rich_text(txt_slot, default_size=tsz_s, default_face=tfc_s, style=style)
                        tw_sl, th_sl = estimate_spans_width_height(sp_sl, default_size=tsz_s)
                        nb = (place_x, row_cy - 0.5 * th_sl - 0.15 * bond_len, place_x + tw_sl, row_cy + 0.5 * th_sl + 0.15 * bond_len)
                        item_top_y = nb[1]
                        item_bot_y = nb[3]
                        captions.append({
                            "text": txt_slot,
                            "x": 0.5 * (nb[0] + nb[2]),
                            "y": row_cy - 0.5 * th_sl + 0.72 * tsz_s,
                            "justification": "Center",
                            "color_idx": tcol_s,
                            "face": tfc_s,
                            "size": tsz_s,
                        })
                    else:
                        mi_r = int(it_spec.get("mol", idx)) if isinstance(it_spec, dict) else int(it_spec)
                        mol_asm = asms[mi_r]
                        lx0, _, _ = _mol_layout_hbounds(mi_r, mol_asm)
                        cy = _item_align_cy(mi_r, mol_asm)
                        mol_asm.translate(place_x - lx0, row_cy - cy)
                        nlx0, nlx1, nvb = _mol_layout_hbounds(mi_r, mol_asm)
                        vf_n = compute_visual_frame(mol_asm, style, include_implicit_h=True)
                        core_pad = 0.35 * bond_len
                        nb = (
                            nlx0,
                            min(vf_n.core_bbox[1] - core_pad, nvb[1]),
                            nlx1,
                            max(vf_n.core_bbox[3] + core_pad, nvb[3]),
                        )
                        item_top_y = nb[1]
                        item_bot_y = nb[3]

                    item_cx = (
                        0.5 * (nvb[0] + nvb[2])
                        if not (isinstance(it_spec, dict) and "text" in it_spec)
                        else 0.5 * (nb[0] + nb[2])
                    )
                    last_item_cx = item_cx
                    vis_l_x = min(nb[0], nvb[0]) if not (isinstance(it_spec, dict) and "text" in it_spec) else nb[0]
                    vis_r_x = max(nb[2], nvb[2]) if not (isinstance(it_spec, dict) and "text" in it_spec) else nb[2]
                    min_row_x = nb[0] if min_row_x is None else min(min_row_x, nb[0])
                    content_x0 = vis_l_x if content_x0 is None else min(content_x0, vis_l_x)
                    min_row_y = min(min_row_y, item_top_y)
                    max_row_x = max(max_row_x, nb[2])
                    content_x1 = max(content_x1, vis_r_x)
                    max_row_y = max(max_row_y, item_bot_y)
                    row_max_y_actual = max(row_max_y_actual, item_bot_y)
                    row_actual_mol_bottom = (
                        item_bot_y if row_actual_mol_bottom is None else max(row_actual_mol_bottom, item_bot_y)
                    )
                    row_placed_slots.append((
                        idx, item_cx, m["title"], m["subtitle"], m["yield_note"],
                        m["title_w"], m["sub_w"], m["yn_w"],
                    ))

                    if sub_j < len(items_m) - 1:
                        # Plus connector between items inside same block
                        p_conn = conn_between[idx]
                        px_pos = explicit_plus_x if explicit_plus_x is not None else (nb[2] + 0.5 * plus_gap)
                        captions.append({
                            "text": "+",
                            "x": px_pos,
                            "y": row_cy + 0.35 * label_size,
                            "justification": "Center",
                            "color_idx": _resolve_color_idx(p_conn.get("color", "fg"), style, default=3),
                            "face": 1,
                            "size": label_size + 2.0,
                        })
                        cur_x = nb[2] + plus_gap
                    else:
                        cur_x = nb[2] + gap
            else:
                step_k, arr_conn = op_val
                am = _measure_arrow(step_k, arr_conn)
                if use_col_spec and column_spec is not None:
                    x_tail = float(column_spec["arrow_x0"])
                    x_head = float(column_spec["arrow_x1"])
                else:
                    x_tail = cur_x
                    x_head = x_tail + am["arrow_len"]
                min_row_x = x_tail if min_row_x is None else min(min_row_x, x_tail)
                content_x0 = x_tail if content_x0 is None else min(content_x0, x_tail)
                arrs_d = _build_reaction_arrow_dicts(arr_conn, (x_tail, row_cy), (x_head, row_cy), style)
                arrows.extend(arrs_d)

                plan_br = row_branch_plans.get(op_i)
                stem_x_act = (
                    x_tail + (am["stem_x_frac"] if am["stem_x_frac"] is not None else 0.5) * (x_head - x_tail)
                    if plan_br is not None
                    else 0.5 * (x_tail + x_head)
                )

                if am["reag"] and am["reag_y_rel"] is not None:
                    reag_y = row_cy + am["reag_y_rel"]
                    if plan_br is not None and am["reag_zone_side"] == "right":
                        reag_x = 0.5 * ((stem_x_act + 14.0) + x_head)
                    elif plan_br is not None and am["reag_zone_side"] == "left":
                        reag_x = 0.5 * (x_tail + (stem_x_act - 14.0))
                    else:
                        reag_x = 0.5 * (x_tail + x_head)
                    captions.append({
                        "text": am["reag"],
                        "x": reag_x,
                        "y": reag_y,
                        "justification": "Center",
                        "color_idx": 3,
                    })
                    min_row_y = min(min_row_y, reag_y - 0.72 * label_size)
                if am["cond"] and am["cond_y_rel"] is not None:
                    cond_y = row_cy + am["cond_y_rel"]
                    captions.append({
                        "text": am["cond"],
                        "x": 0.5 * (x_tail + x_head),
                        "y": cond_y,
                        "justification": "Center",
                        "color_idx": 3,
                    })
                    sp_c = parse_rich_text(am["cond"], default_size=label_size, style=style)
                    _, ch_c = estimate_spans_width_height(sp_c, label_size)
                    max_row_y = max(max_row_y, cond_y - 0.72 * label_size + ch_c)
                    row_max_y_actual = max(row_max_y_actual, cond_y - 0.72 * label_size + ch_c)

                if plan_br is not None:
                    br = plan_br["br"]
                    cb = br["spec"]
                    y_br_bot = row_cy + plan_br["y_br_bot_rel"]
                    bx0, by0, bx1, by1 = br["bbox"]
                    dx_br = stem_x_act - br["anchor_x"]
                    dy_br = y_br_bot - by1
                    _translate_scene(br["scene"], dx_br, dy_br)

                    extra_molecules.extend(br["scene"].molecules)
                    arrows.extend(br["scene"].arrows)
                    captions.extend(br["scene"].captions)
                    dividers.extend(br["scene"].dividers)

                    y_stem_top = y_br_bot + 0.22 * bond_len
                    stem_col = _resolve_color_idx(cb.get("stem_color", arr_conn.get("color", "fg")), style, default=3)
                    stem_lw = float(cb.get("line_width", arr_conn.get("line_width", 1.5)))
                    stem_ht = str(cb.get("stem_head_type") or "")
                    if stem_ht == "":
                        dividers.append({
                            "p1": (stem_x_act, y_stem_top),
                            "p2": (stem_x_act, row_cy),
                            "color_idx": stem_col,
                            "line_width": stem_lw,
                        })
                    else:
                        arrows.append({
                            "tail": (stem_x_act, y_stem_top),
                            "head": (stem_x_act, row_cy - 1.5),
                            "head_type": stem_ht,
                            "color_idx": stem_col,
                            "line_width": stem_lw,
                        })

                    if br["stem_txt"]:
                        label_side = str(cb.get("label_side", "auto") or "auto").lower()
                        if am["reag"] and label_side != "left":
                            floor_y = row_cy + am["rel_min_y"] - 0.35 * bond_len
                        else:
                            floor_y = row_cy - 0.35 * bond_len
                        ceil_y = y_stem_top + 0.25 * bond_len
                        y_center_st = 0.5 * (ceil_y + floor_y)
                        y_st_base = y_center_st - 0.5 * br["stem_lbl_h"] + 0.72 * label_size
                        stem_side_req = str(cb.get("stem_label_side") or "").strip().lower()
                        stem_on_left = (stem_side_req == "left") ^ bool(cb.get("flip_label"))
                        if stem_on_left:
                            st_x = stem_x_act - 0.40 * bond_len
                            captions.append({
                                "text": br["stem_txt"],
                                "x": st_x,
                                "y": y_st_base,
                                "justification": "Right",
                                "color_idx": stem_col,
                            })
                            st_l = st_x - br["stem_lbl_w"]
                            min_row_x = min(min_row_x, st_l) if min_row_x is not None else st_l
                            content_x0 = min(content_x0, st_l) if content_x0 is not None else st_l
                        else:
                            st_x = stem_x_act + 0.40 * bond_len
                            captions.append({
                                "text": br["stem_txt"],
                                "x": st_x,
                                "y": y_st_base,
                                "justification": "Left",
                                "color_idx": stem_col,
                            })
                            max_row_x = max(max_row_x, st_x + br["stem_lbl_w"])
                            content_x1 = max(content_x1, st_x + br["stem_lbl_w"])

                    br_tx0 = bx0 + dx_br
                    br_ty0 = by0 + dy_br
                    br_tx1 = bx1 + dx_br
                    br_ty1 = by1 + dy_br
                    min_row_x = min(min_row_x, br_tx0) if min_row_x is not None else br_tx0
                    content_x0 = min(content_x0, br_tx0) if content_x0 is not None else br_tx0
                    max_row_x = max(max_row_x, br_tx1)
                    content_x1 = max(content_x1, br_tx1)
                    min_row_y = min(min_row_y, br_ty0)
                    max_row_y = max(max_row_y, br_ty1)

                cur_x = x_head + gap
                max_row_x = max(max_row_x, x_head)
                content_x1 = max(content_x1, x_head)

        # Emit all row titles, subtitles & yield_notes on shared horizontal baselines below the lowest molecule
        if (row_has_title or row_has_sub or row_has_yn) and row_placed_slots:
            base_mol_bot = row_actual_mol_bottom if row_actual_mol_bottom is not None else row_cy
            y_title_shared = base_mol_bot + 1.15 * label_size
            y_sub_shared = (
                y_title_shared + row_max_title_h + 0.35 * label_size
                if row_has_title
                else y_title_shared
            )
            if row_has_sub:
                y_yn_shared = y_sub_shared + row_max_sub_h + 0.30 * label_size
            elif row_has_title:
                y_yn_shared = y_title_shared + row_max_title_h + 0.35 * label_size
            else:
                y_yn_shared = y_title_shared
            for _, item_cx, t_txt, s_txt, yn_txt, t_w, s_w, yn_w in row_placed_slots:
                if t_txt:
                    captions.append({
                        "text": t_txt,
                        "x": item_cx,
                        "y": y_title_shared,
                        "justification": "Center",
                        "color_idx": 3,
                        "face": 1,
                    })
                    sp_t = parse_rich_text(t_txt, default_size=label_size, default_face=1, style=style)
                    _, th_t = estimate_spans_width_height(sp_t, default_size=label_size)
                    t_bot = y_title_shared - 0.72 * label_size + th_t + 0.35 * label_size
                    max_row_y = max(max_row_y, t_bot)
                    row_max_y_actual = max(row_max_y_actual, t_bot)
                    content_x0 = min(content_x0, item_cx - 0.5 * t_w) if content_x0 is not None else (item_cx - 0.5 * t_w)
                    content_x1 = max(content_x1, item_cx + 0.5 * t_w)
                if s_txt:
                    captions.append({
                        "text": s_txt,
                        "x": item_cx,
                        "y": y_sub_shared,
                        "justification": "Center",
                        "color_idx": 3,
                    })
                    sp_s = parse_rich_text(s_txt, default_size=label_size, style=style)
                    _, sh_s = estimate_spans_width_height(sp_s, default_size=label_size)
                    s_bot = y_sub_shared - 0.72 * label_size + sh_s + 0.35 * label_size
                    max_row_y = max(max_row_y, s_bot)
                    row_max_y_actual = max(row_max_y_actual, s_bot)
                    content_x0 = min(content_x0, item_cx - 0.5 * s_w) if content_x0 is not None else (item_cx - 0.5 * s_w)
                    content_x1 = max(content_x1, item_cx + 0.5 * s_w)
                if yn_txt:
                    captions.append({
                        "text": yn_txt,
                        "x": item_cx,
                        "y": y_yn_shared,
                        "justification": "Center",
                        "color_idx": 3,
                        "face": 0,
                        "size": label_size,
                        "_caption_role": "yield_note",
                    })
                    sp_yn = parse_rich_text(yn_txt, default_size=label_size, default_face=0, style=style)
                    _, ynh_s = estimate_spans_width_height(sp_yn, default_size=label_size)
                    yn_bot = y_yn_shared - 0.72 * label_size + ynh_s + 0.35 * label_size
                    max_row_y = max(max_row_y, yn_bot)
                    row_max_y_actual = max(row_max_y_actual, yn_bot)
                    content_x0 = min(content_x0, item_cx - 0.5 * yn_w) if content_x0 is not None else (item_cx - 0.5 * yn_w)
                    content_x1 = max(content_x1, item_cx + 0.5 * yn_w)

        prev_row_bot = max(row_max_y_actual, row_cy + rel_max_r)

    # Emit standalone right-hand citation when not deferred to an align_columns=True parent
    cit_txt = str(scene_spec.get("citation") or "").strip()
    if cit_txt and not defer_citation:
        sp_cit = parse_rich_text(cit_txt, default_size=label_size, default_face=0, style=style)
        cit_w, cit_h = estimate_spans_width_height(sp_cit, default_size=label_size)
        cit_x = max(max_row_x, content_x1) + max(20.0, 0.90 * bond_len)
        cit_y = row0_arrow_y - 0.5 * cit_h + 0.72 * label_size
        captions.append({
            "text": cit_txt,
            "x": cit_x,
            "y": cit_y,
            "justification": "Left",
            "color_idx": 3,
            "face": 0,
            "size": label_size,
            "_caption_role": "citation",
        })
        max_row_x = max(max_row_x, cit_x + cit_w)
        min_row_y = min(min_row_y, cit_y - 0.72 * label_size)
        max_row_y = max(max_row_y, cit_y - 0.72 * label_size + cit_h)

    # Structured metrics for parent align_columns / align_row_arrows coordination
    _, _, _, blk0_ms = _measure_block(blocks[0])
    prod_blk_w, _, _, blkl_ms = _measure_block(blocks[-1])
    if len(blkl_ms) == 1:
        prod_slot_w = max(blkl_ms[0]["w"], blkl_ms[0]["cap_max_w"])
    else:
        prod_slot_w = prod_blk_w
    arr0_len = _measure_arrow(0, step_arrows[0])["arrow_len"] if step_arrows else 0.0
    reaction_metrics = {
        "is_single_step": (len(rows_plan) == 1 and num_steps == 1 and len(blocks) == 2),
        "num_steps": num_steps,
        "row_arrow_y": row0_arrow_y,
        "arrow_gap": gap,
        "plus_gap": plus_gap,
        "arrow_len": arr0_len,
        "reactants": [
            {"w": m["w"], "cap_w": m["cap_max_w"], "slot_w": max(m["w"], m["cap_max_w"])}
            for m in blk0_ms
        ],
        "products": [
            {"w": m["w"], "cap_w": m["cap_max_w"], "slot_w": max(m["w"], m["cap_max_w"])}
            for m in blkl_ms
        ],
        "prod_block_w": prod_slot_w,
        "content_x0": content_x0 if content_x0 is not None else 0.0,
        "content_x1": content_x1,
    }

    return {
        "arrows": arrows,
        "captions": captions,
        "dividers": dividers,
        "extra_molecules": extra_molecules,
        "last_item_cx": last_item_cx,
        "min_row_x": min_row_x,
        "min_row_y": min_row_y,
        "max_row_x": max_row_x,
        "max_row_y": max_row_y,
        "reaction_metrics": reaction_metrics,
    }


def _extract_nested_captions(items: Sequence[Any], titles: List[str], subs: List[str]) -> Tuple[List[str], List[str]]:
    out_t = list(titles)
    out_s = list(subs)
    for idx, it in enumerate(items):
        t_val = ""
        s_val = ""
        if isinstance(it, dict):
            t_val = str(it.get("title") or "")
            sub_v = it.get("subtitle")
            yld_v = it.get("yield")
            if sub_v is not None and str(sub_v) and yld_v is not None and str(yld_v):
                s_val = f"{sub_v} ({yld_v})"
            elif sub_v is not None and str(sub_v):
                s_val = str(sub_v)
            elif yld_v is not None and str(yld_v):
                s_val = str(yld_v)
        if idx >= len(out_t):
            out_t.append(t_val)
        elif not out_t[idx] and t_val:
            out_t[idx] = t_val
        if idx >= len(out_s):
            out_s.append(s_val)
        elif not out_s[idx] and s_val:
            out_s[idx] = s_val
    return out_t, out_s


def _assemble_nested_mol_list(
    raw_specs: Sequence[Any],
    *,
    intent: DisplayIntent,
    style: Dict[str, Any],
    bundle: PackBundle,
    prefix: str,
    per_mol_intents: Optional[List[Any]] = None,
    reaction_scene_spec: Optional[Dict[str, Any]] = None,
) -> Tuple[List[ChemIR], List[AssembledMolecule]]:
    n_raw = len(raw_specs)
    irs_out: List[ChemIR] = [
        _resolve_scope_item_ir(sp, prefix=f"{prefix}{idx + 1}_")
        for idx, sp in enumerate(raw_specs)
    ]
    pmis = list(per_mol_intents or [])
    pose_api = _load_pose_seed_api()

    base_intents: List[DisplayIntent] = []
    item_ovs: List[Dict[str, Any]] = []
    pmi_by_idx: List[Optional[Dict[str, Any]]] = []
    clone_src_by_idx: Dict[int, str] = {}
    id_to_idx: Dict[str, int] = {}
    for idx, (sp, ir_i) in enumerate(zip(raw_specs, irs_out)):
        mi = _build_display_intent(
            style_pack=intent.style_pack,
            style_overrides=getattr(intent, "style_overrides", None),
            abbreviate=intent.abbreviate,
            balls=[],
            orientations={},
            layout_policy=intent.layout_policy,
            highlights=[],
            annotations=[],
            face_toward=[],
            align_core=intent.align_core,
            scene=intent.scene,
            style_role=getattr(intent, "style_role", None),
            color=getattr(intent, "color", None),
            markush_protect=getattr(intent, "markush_protect", None),
            bracketed=getattr(intent, "bracketed", None),
            bracket=getattr(intent, "bracket", None),
            bracket_charge=getattr(intent, "bracket_charge", None),
            bracket_style=getattr(intent, "bracket_style", None),
            conformer=getattr(intent, "conformer", None),
            oxocarbenium_conformer=getattr(intent, "oxocarbenium_conformer", None),
            scaffolds=getattr(intent, "scaffolds", None),
            alkyne_dir=getattr(intent, "alkyne_dir", None),
            transform=getattr(intent, "transform", None),
            fold_hint=getattr(intent, "fold_hint", None),
            highlight_atoms=getattr(intent, "highlight_atoms", None),
            highlight_rings=getattr(intent, "highlight_rings", None),
            hero_bond=getattr(intent, "hero_bond", None),
            inherit_pose=getattr(intent, "inherit_pose", None),
            flip_label=getattr(intent, "flip_label", None),
            explicit_heteroatom_me=getattr(intent, "explicit_heteroatom_me", None),
            explicit_methyl=getattr(intent, "explicit_methyl", None),
            terminal_carbons=getattr(intent, "terminal_carbons", None),
            label_bond_compensation=getattr(intent, "label_bond_compensation", None),
            abbreviate_exclude=getattr(intent, "abbreviate_exclude", None),
            bond_styles=getattr(intent, "bond_styles", None),
            wavy_anomeric=getattr(intent, "wavy_anomeric", None),
            edits=getattr(intent, "edits", None),
        )
        item_ov = _extract_item_style_overrides(sp)
        if item_ov:
            mi = _sub_intent(mi, item_ov, intent.scene)
        pmi_i = pmis[idx] if (idx < len(pmis) and isinstance(pmis[idx], dict) and pmis[idx]) else None
        if pmi_i:
            mi = _sub_intent(mi, pmi_i, intent.scene)
        base_intents.append(mi)
        item_ovs.append(item_ov)
        pmi_by_idx.append(pmi_i)
        mid = _mol_explicit_id(ir_i, sp, pmi_i)
        if mid:
            id_to_idx[mid] = idx
        csrc = _mol_explicit_clone_source(mi, ir_i, item_ov, pmi_i)
        if csrc:
            clone_src_by_idx[idx] = csrc

    upstream_by_idx: Dict[int, List[int]] = {i: [] for i in range(n_raw)}
    base_order: List[int] = list(range(n_raw))
    if isinstance(reaction_scene_spec, dict) and n_raw >= 2:
        step_groups = _reaction_step_mol_groups(n_raw, reaction_scene_spec)
        if step_groups:
            base_order = []
            seen_b: set = set()
            prior_groups: List[List[int]] = []
            for grp in step_groups:
                # Strictly upstream steps only (never sideways between co-reactants in grp!)
                ups_grp = [u for pgrp in reversed(prior_groups) for u in pgrp]
                for mi_g in grp:
                    if mi_g not in seen_b:
                        seen_b.add(mi_g)
                        base_order.append(mi_g)
                        upstream_by_idx[mi_g] = list(ups_grp)
                prior_groups.append(grp)
            for mi_r in range(n_raw):
                if mi_r not in seen_b:
                    seen_b.add(mi_r)
                    base_order.append(mi_r)

    assembly_order = _order_with_clone_deps(base_order, clone_src_by_idx, id_to_idx)
    asms_slots: List[Optional[AssembledMolecule]] = [None] * n_raw
    seeds_by_idx: Dict[int, Any] = {}
    seeds_by_id: Dict[str, Any] = {}

    for idx in assembly_order:
        ir_i = irs_out[idx]
        mi = base_intents[idx]
        item_ov = item_ovs[idx]
        pmi_i = pmi_by_idx[idx]
        eff_hero = getattr(mi, "hero_bond", None)
        eff_flip = getattr(mi, "flip_label", None)
        eff_edits = getattr(mi, "edits", None)

        chosen_seed: Optional[Any] = None
        if pose_api is not None and not _is_generic_haworth_ir(ir_i):
            extract_seed_fn, match_core_fn, apply_seed_fn = pose_api
            inh_ok, inh_forced = _resolve_inherit_pose(
                reaction_scene_spec, intent, mi, ir_i, item_ov=item_ov, pmi=pmi_i
            )
            exp_seed = _mol_explicit_pose_seed(mi, ir_i, item_ov, pmi_i)
            if not inh_ok:
                try:
                    mi.inherit_pose = False
                except Exception:
                    pass
            elif exp_seed is not None:
                chosen_seed = exp_seed
            elif idx in clone_src_by_idx and clone_src_by_idx[idx] in seeds_by_id:
                chosen_seed = seeds_by_id[clone_src_by_idx[idx]]
            elif upstream_by_idx.get(idx):
                cand_seeds = [seeds_by_idx[u] for u in upstream_by_idx[idx] if u in seeds_by_idx]
                chosen_seed = _find_best_matching_seed(cand_seeds, ir_i, match_core_fn)
            if chosen_seed is not None and inh_ok:
                if inh_forced or not _seed_conflicts_with_explicit_conformer(chosen_seed, mi):
                    mi = _preserve_extra_intent_attrs(apply_seed_fn(chosen_seed, ir_i, mi), mi)
                else:
                    chosen_seed = None

        eff_col = getattr(mi, "color", None)
        if eff_col is not None and "color" not in mi.orientations.get("__molecule__", {}):
            mi.orientations = _merge_orientations(mi.orientations, {"__molecule__": {"color": eff_col}})
        mol_i = _assemble_ir_or_generic_haworth(
            ir_i, intent=mi, style=style, bundle=bundle, tag=f"{prefix}{idx}", pose_seed=chosen_seed
        )
        if eff_hero is not None and (
            _is_generic_haworth_ir(ir_i) or "hero_bond" not in getattr(DisplayIntent, "__dataclass_fields__", {})
        ):
            _apply_hero_bond_highlights(mol_i, eff_hero, style)
        if eff_flip is not None or eff_edits is not None:
            _apply_flip_label_overrides(mol_i, eff_flip, style, edits=eff_edits)
        if getattr(mi, "highlight_atoms", None) is not None or getattr(mi, "highlight_rings", None) is not None:
            _apply_molecule_highlights(
                mol_i,
                getattr(mi, "highlight_atoms", None),
                getattr(mi, "highlight_rings", None),
                style,
                float(style.get("bond_length", 25.2)),
            )
        sp_list_i = [
            s for s in (getattr(mi, "substituent_spheres", None) or [])
            if isinstance(s, dict) and (s.get("mol") is None or int(s["mol"]) == idx)
        ]
        if sp_list_i:
            _apply_substituent_spheres(
                mol_i,
                sp_list_i,
                style,
                float(style.get("bond_length", 25.2)),
                float(style.get("label_size", 14.0)),
            )
        mp_ann = _markush_protect_to_annotation(getattr(mi, "markush_protect", None), mol_idx=0)
        if mp_ann is not None:
            _preattach_markush_pg([mol_i], [mp_ann], style)
        b_spec_i = _resolve_bracket_spec(mi)
        if b_spec_i is not None:
            _apply_molecule_bracket(mol_i, b_spec_i, style)
        asms_slots[idx] = mol_i
        if pose_api is not None and not _is_generic_haworth_ir(ir_i):
            try:
                seed_i = pose_api[0](mol_i, ir_i)
                seeds_by_idx[idx] = seed_i
                mid = _mol_explicit_id(ir_i, raw_specs[idx], pmi_i)
                if mid:
                    seeds_by_id[mid] = seed_i
            except Exception:
                pass

    asms_out: List[AssembledMolecule] = [m for m in asms_slots if m is not None]
    return irs_out, asms_out


def _preassemble_convergent_branch(
    cb: Dict[str, Any],
    step_k: int,
    *,
    intent: DisplayIntent,
    style: Dict[str, Any],
    bundle: PackBundle,
    bond_len: float,
    label_size: float,
    default_gap_bl: float = 1.1,
) -> Optional[Dict[str, Any]]:
    """Pre-assemble a convergent branch (1-species reagent or full horizontal reaction) in local coordinates."""
    cb_eff = dict(cb)
    cb_eff.pop("convergent_branch", None)
    cb_eff.pop("convergent_branches", None)
    cb_eff.pop("steps", None)
    if "gap_bl" not in cb_eff or cb_eff["gap_bl"] is None:
        cb_eff["gap_bl"] = default_gap_bl

    raw_br_items = list(cb_eff.get("items") or [])
    reac_l: List[Any] = []
    prod_l: List[Any] = []
    used_reac_prod = False

    if not raw_br_items:
        smi_raw = cb_eff.get("smiles")
        if smi_raw is not None:
            if isinstance(smi_raw, str):
                raw_br_items = [{"smiles": smi_raw}]
            else:
                raw_br_items = [
                    {"smiles": it} if isinstance(it, str) else dict(it)
                    for it in smi_raw
                ]
        elif cb_eff.get("reactants") or cb_eff.get("products"):
            used_reac_prod = True
            reac_l = list(cb_eff.get("reactants") or [])
            prod_l = list(cb_eff.get("products") or [])
            raw_br_items = [
                {"smiles": it} if isinstance(it, str) else dict(it)
                for it in reac_l + prod_l
            ]
            if "connectors" not in cb_eff and reac_l and prod_l:
                conns: List[Dict[str, Any]] = [{"kind": "plus"} for _ in range(max(0, len(reac_l) - 1))]
                arr_base = dict((cb_eff.get("arrows") or [{}])[0]) if cb_eff.get("arrows") else {}
                for k_a in ("reagent", "condition"):
                    if k_a in cb_eff and cb_eff[k_a] and k_a not in arr_base:
                        arr_base[k_a] = cb_eff[k_a]
                conns.append({"kind": "arrow", **arr_base})
                conns.extend({"kind": "plus"} for _ in range(max(0, len(prod_l) - 1)))
                cb_eff["connectors"] = conns

    if not raw_br_items:
        return None

    if "connectors" not in cb_eff and len(raw_br_items) >= 2 and (cb_eff.get("reagent") or cb_eff.get("condition")):
        arr_list = [dict(a) for a in (cb_eff.get("arrows") or [{}])]
        for k_a in ("reagent", "condition"):
            if k_a in cb_eff and cb_eff[k_a] and k_a not in arr_list[0]:
                arr_list[0][k_a] = cb_eff[k_a]
        cb_eff["arrows"] = arr_list

    def _as_str_list(v: Any) -> List[str]:
        if v is None:
            return []
        if isinstance(v, str):
            return [v]
        return [str(x) if x is not None else "" for x in v]

    r_lbls = _as_str_list(cb_eff.get("reactant_labels"))
    p_lbls = _as_str_list(cb_eff.get("product_labels"))
    lbl_titles = [""] * len(raw_br_items)
    if used_reac_prod:
        for i in range(min(len(r_lbls), len(reac_l))):
            lbl_titles[i] = r_lbls[i]
        for j in range(min(len(p_lbls), len(prod_l))):
            lbl_titles[len(reac_l) + j] = p_lbls[j]
    else:
        for i in range(min(len(r_lbls), len(raw_br_items))):
            lbl_titles[i] = r_lbls[i]
        if p_lbls:
            start_p = max(0, len(raw_br_items) - len(p_lbls))
            for j, pl in enumerate(p_lbls):
                if start_p + j < len(lbl_titles) and pl:
                    lbl_titles[start_p + j] = pl

    base_titles = _as_str_list(cb_eff.get("titles"))
    merged_titles: List[str] = []
    for idx in range(len(raw_br_items)):
        t_val = base_titles[idx] if idx < len(base_titles) and base_titles[idx] else lbl_titles[idx]
        merged_titles.append(t_val)
    if len(base_titles) > len(merged_titles):
        merged_titles.extend(base_titles[len(merged_titles):])

    br_titles, br_subs = _extract_nested_captions(
        raw_br_items,
        merged_titles,
        _as_str_list(cb_eff.get("subtitles")),
    )
    cb_eff["titles"] = br_titles
    cb_eff["subtitles"] = br_subs

    mol_seq = 0
    remapped_items: List[Any] = []
    for it in raw_br_items:
        if isinstance(it, dict) and "text" in it:
            remapped_items.append(it)
        else:
            remapped_items.append({"mol": mol_seq})
            mol_seq += 1
    cb_eff["items"] = remapped_items
    cb_eff["max_width_pt"] = 1e9

    mol_item_specs = [it for it in raw_br_items if not (isinstance(it, dict) and "text" in it)]
    _, br_asms = _assemble_nested_mol_list(
        mol_item_specs,
        intent=intent,
        style=style,
        bundle=bundle,
        prefix=f"cb{step_k}_",
        per_mol_intents=cb_eff.get("per_molecule_intents"),
        reaction_scene_spec=cb_eff,
    )

    br_res = _layout_reaction_row(br_asms, cb_eff, style, bond_len, label_size)
    br_arrows = list(br_res["arrows"])
    br_captions = list(br_res["captions"])
    br_dividers = list(br_res.get("dividers", []))

    tmp_br = AssembledScene(
        style=style,
        molecules=br_asms,
        arrows=br_arrows,
        captions=br_captions,
        dividers=br_dividers,
    )
    bx0, by0, bx1, by1 = _scene_bbox(tmp_br, style, pad=0.0)

    has_multi = bool(br_arrows) or len(br_asms) >= 2 or len(remapped_items) >= 2
    if has_multi:
        last_it = remapped_items[-1]
        if isinstance(last_it, dict) and "mol" in last_it:
            lb = br_asms[int(last_it["mol"])].bbox(pad=0.0)
            br_anchor_x = 0.5 * (lb[0] + lb[2])
        else:
            br_anchor_x = float(br_res.get("last_item_cx", 0.5 * (bx0 + bx1)))
    else:
        if len(br_asms) == 1:
            b0 = br_asms[0].bbox(pad=0.0)
            br_anchor_x = 0.5 * (b0[0] + b0[2])
        else:
            br_anchor_x = 0.5 * (bx0 + bx1)

    stem_reag = str(cb.get("stem_reagent") or "")
    stem_cond = str(cb.get("stem_condition") or "")
    stem_parts = [p for p in (stem_reag, stem_cond) if p]
    stem_txt = "\n".join(stem_parts)
    if stem_txt:
        sp_st = parse_rich_text(stem_txt, default_size=label_size, style=style)
        stem_lbl_w, stem_lbl_h = estimate_spans_width_height(sp_st, default_size=label_size)
    else:
        stem_lbl_w, stem_lbl_h = 0.0, 0.0

    return {
        "spec": cb,
        "scene": tmp_br,
        "bbox": (bx0, by0, bx1, by1),
        "anchor_x": br_anchor_x,
        "width": bx1 - bx0,
        "height": by1 - by0,
        "left_ext": br_anchor_x - bx0,
        "right_ext": bx1 - br_anchor_x,
        "stem_txt": stem_txt,
        "stem_lbl_w": stem_lbl_w,
        "stem_lbl_h": stem_lbl_h,
    }


def _place_borderless_mol_grid(
    mols: List[AssembledMolecule],
    titles: List[str],
    subtitles: List[str],
    *,
    per_row: int,
    start_y: float,
    col_gap: float,
    row_gap: float,
    style: Dict[str, Any],
    bond_len: float,
    cap_sz: float,
    captions_out: List[Dict[str, Any]],
    col_spans: Optional[Sequence[int]] = None,
    extra_slot_dims: Optional[Tuple[float, float]] = None,
) -> Dict[str, Any]:
    """Place a centered borderless molecule grid returning width, bottom_y, and optional trailing slot center."""
    if not mols:
        if extra_slot_dims is None:
            return {"width": 0.0, "bottom_y": start_y, "trailing_slot": None}
        return {
            "width": extra_slot_dims[0],
            "bottom_y": start_y + extra_slot_dims[1],
            "trailing_slot": (0.0, start_y + 0.5 * extra_slot_dims[1]),
        }

    bboxes = [m.bbox(pad=0.35 * bond_len) for m in mols]
    mol_widths = [b[2] - b[0] for b in bboxes]
    sorted_mw = sorted(mol_widths)
    n_mw = len(sorted_mw)
    med_w = (
        0.5 * (sorted_mw[n_mw // 2 - 1] + sorted_mw[n_mw // 2])
        if n_mw % 2 == 0
        else sorted_mw[n_mw // 2]
    )

    item_ws: List[float] = []
    spans: List[int] = []
    for idx in range(len(mols)):
        lbl_w = 0.0
        if idx < len(titles) and titles[idx]:
            sp_t = parse_rich_text(titles[idx], default_size=cap_sz, default_face=1, style=style)
            lbl_w = max(lbl_w, estimate_spans_width_height(sp_t, default_size=cap_sz)[0])
        if idx < len(subtitles) and subtitles[idx]:
            sp_s = parse_rich_text(subtitles[idx], default_size=cap_sz, style=style)
            lbl_w = max(lbl_w, estimate_spans_width_height(sp_s, default_size=cap_sz)[0])
        item_ws.append(max(mol_widths[idx], lbl_w + 8.0))

        if col_spans is not None and idx < len(col_spans) and col_spans[idx] is not None:
            sp_i = max(1, min(per_row, int(col_spans[idx])))
        elif per_row >= 3 and med_w > 1e-6 and mol_widths[idx] > 1.35 * med_w:
            sp_i = min(per_row, 2)
        else:
            sp_i = 1
        spans.append(sp_i)

    # Pack rows sequentially left-to-right wrapping whenever col_cursor + span > per_row
    rows_packed: List[List[Tuple[int, int, int]]] = []
    cur_row_items: List[Tuple[int, int, int]] = []
    col_cursor = 0
    for idx, sp_i in enumerate(spans):
        if cur_row_items and col_cursor + sp_i > per_row:
            rows_packed.append(cur_row_items)
            cur_row_items = []
            col_cursor = 0
        cur_row_items.append((idx, col_cursor, sp_i))
        col_cursor += sp_i
    if cur_row_items:
        rows_packed.append(cur_row_items)

    n_cols_mols = max((cs + sp for row in rows_packed for _, cs, sp in row), default=1)
    fallback_col_w = max(med_w, 3.2 * bond_len)
    col_ws: List[float] = []
    for c in range(per_row):
        w1 = max(
            (item_ws[idx_m] for row in rows_packed for idx_m, cs, sp in row if sp == 1 and cs == c),
            default=0.0,
        )
        col_ws.append(w1 if w1 > 0.0 else fallback_col_w)

    # Proportionally widen spanned columns only if item_w exceeds spanned width
    for row in rows_packed:
        for idx_m, cs, sp in row:
            if sp >= 2:
                spanned_w = sum(col_ws[c] for c in range(cs, cs + sp)) + (sp - 1) * col_gap
                if item_ws[idx_m] > spanned_w:
                    deficit = item_ws[idx_m] - spanned_w
                    base_sum = sum(col_ws[c] for c in range(cs, cs + sp))
                    for c in range(cs, cs + sp):
                        share = (col_ws[c] / base_sum) if base_sum > 1e-6 else (1.0 / sp)
                        col_ws[c] += deficit * share

    last_row = rows_packed[-1]
    last_used_cols = last_row[-1][1] + last_row[-1][2]
    rem_cols = per_row - last_used_cols
    avail_rem_w = (
        sum(col_ws[c] for c in range(last_used_cols, per_row)) + max(0, rem_cols - 1) * col_gap
        if rem_cols >= 1
        else 0.0
    )
    fits_inline = (
        extra_slot_dims is not None
        and rem_cols >= 1
        and extra_slot_dims[0] <= avail_rem_w + 0.35 * col_gap
    )

    active_cols = per_row if fits_inline else n_cols_mols
    total_grid_w = sum(col_ws[:active_cols]) + max(0, active_cols - 1) * col_gap
    col_x0: List[float] = []
    col_x1: List[float] = []
    acc_x = -0.5 * total_grid_w
    for c in range(active_cols):
        col_x0.append(acc_x)
        col_x1.append(acc_x + col_ws[c])
        acc_x += col_ws[c] + col_gap

    cur_y = start_y
    trailing_slot: Optional[Tuple[float, float]] = None
    min_x_used = col_x0[0] if col_x0 else 0.0
    max_x_used = col_x1[-1] if col_x1 else 0.0
    for r_idx, row_items in enumerate(rows_packed):
        has_extra_here = fits_inline and (r_idx == len(rows_packed) - 1)
        row_mols_only_h = max((bboxes[idx_m][3] - bboxes[idx_m][1] for idx_m, _, _ in row_items), default=0.0)
        row_mol_h = max(row_mols_only_h, extra_slot_dims[1]) if (has_extra_here and extra_slot_dims is not None) else row_mols_only_h

        cy_row = cur_y + 0.5 * row_mol_h
        row_bot = cy_row + 0.5 * row_mol_h

        row_placed_grid: List[Tuple[int, float, float]] = []
        row_max_nb3 = cy_row + 0.5 * row_mols_only_h
        row_has_grid_title = False
        row_max_grid_th = 0.0
        for idx_m, cs, sp in row_items:
            mol_asm = mols[idx_m]
            b = bboxes[idx_m]
            cx_cell = 0.5 * (col_x0[cs] + col_x1[cs + sp - 1])
            mol_asm.translate(cx_cell - 0.5 * (b[0] + b[2]), cy_row - 0.5 * (b[1] + b[3]))
            nb = mol_asm.bbox(pad=0.35 * bond_len)
            nvb = _mol_visual_bbox(mol_asm, 0.35 * bond_len, cap_sz)
            bot_m = max(nb[3], nvb[3])
            min_x_used = min(min_x_used, nb[0])
            max_x_used = max(max_x_used, nb[2])
            row_max_nb3 = max(row_max_nb3, bot_m)
            row_bot = max(row_bot, bot_m)
            if idx_m < len(titles) and titles[idx_m]:
                row_has_grid_title = True
                sp_t = parse_rich_text(titles[idx_m], default_size=cap_sz, default_face=1, style=style)
                _, th = estimate_spans_width_height(sp_t, default_size=cap_sz)
                row_max_grid_th = max(row_max_grid_th, th)
            row_placed_grid.append((idx_m, cx_cell, bot_m))

        y_grid_title = row_max_nb3 + 1.05 * cap_sz
        y_grid_sub = (y_grid_title + row_max_grid_th + 0.25 * cap_sz) if row_has_grid_title else y_grid_title
        for idx_m, cx_cell, _ in row_placed_grid:
            if idx_m < len(titles) and titles[idx_m]:
                captions_out.append({
                    "text": titles[idx_m],
                    "x": cx_cell,
                    "y": y_grid_title,
                    "justification": "Center",
                    "color_idx": 3,
                    "face": 1,
                    "size": cap_sz,
                })
                sp_t = parse_rich_text(titles[idx_m], default_size=cap_sz, default_face=1, style=style)
                _, th = estimate_spans_width_height(sp_t, default_size=cap_sz)
                row_bot = max(row_bot, y_grid_title + th + 0.25 * cap_sz)
            if idx_m < len(subtitles) and subtitles[idx_m]:
                captions_out.append({
                    "text": subtitles[idx_m],
                    "x": cx_cell,
                    "y": y_grid_sub,
                    "justification": "Center",
                    "color_idx": 3,
                    "size": cap_sz,
                })
                sp_s = parse_rich_text(subtitles[idx_m], default_size=cap_sz, style=style)
                _, sh = estimate_spans_width_height(sp_s, default_size=cap_sz)
                row_bot = max(row_bot, y_grid_sub + sh)

        if has_extra_here and extra_slot_dims is not None:
            cx_slot = 0.5 * (col_x0[last_used_cols] + col_x1[per_row - 1])
            trailing_slot = (cx_slot, cy_row)
            min_x_used = min(min_x_used, cx_slot - 0.5 * extra_slot_dims[0])
            max_x_used = max(max_x_used, cx_slot + 0.5 * extra_slot_dims[0])
            row_bot = max(row_bot, cy_row + 0.5 * extra_slot_dims[1])

        cur_y = row_bot + (row_gap if r_idx < len(rows_packed) - 1 else 0.0)

    grid_w = max(total_grid_w, max_x_used - min_x_used)
    return {"width": grid_w, "bottom_y": cur_y, "trailing_slot": trailing_slot}


_SPHERE_LEGEND_HINT_KEYS = frozenset({
    "fill", "sphere_fill", "sphere_color", "radius_bl", "text_color", "label_size",
    "border_color", "frame_color", "corner_radius", "border_width",
    "bond_color", "bond_style", "cut_length_bl", "symbol", "symbol_color",
    "attach_atom", "orbital_type", "sphere_style", "stroke",
})


def _is_sphere_legend_spec(leg_spec: Any, *, key_name: str, scene_kind: str) -> bool:
    """Return True when a legend spec requests a native sShaded sphere substituent legend box."""
    if not isinstance(leg_spec, dict):
        return False
    explicit_kind = str(leg_spec.get("kind") or "").strip().lower()
    if explicit_kind == "sphere_def":
        return True
    if explicit_kind == "text_def":
        return False
    if key_name == "substituent_legend":
        return True
    if str(leg_spec.get("style") or "").strip().lower() in ("sphere", "sshaded", "orbital", "substituent"):
        return True
    if any(k in leg_spec for k in _SPHERE_LEGEND_HINT_KEYS):
        return True
    if scene_kind != "scope_grid":
        return True
    lbl = str(leg_spec.get("label", leg_spec.get("prefix", "")) or "").strip()
    if lbl and "=" not in lbl:
        return True
    pos = str(leg_spec.get("position") or "").strip().lower()
    if pos in ("top_right", "top_left", "bottom_right", "bottom_left", "above_right", "above_left", "right", "left"):
        return True
    return False


def _layout_minimal_scope_grid(
    asms: List[AssembledMolecule],
    *,
    scene_spec: Dict[str, Any],
    intent: DisplayIntent,
    style: Dict[str, Any],
    bundle: PackBundle,
    bond_len: float,
    label_size: float,
) -> AssembledScene:
    """Minimalist pure B&W borderless substrate scope with top scheme, legend, and unsuccessful substrates."""
    all_mols: List[AssembledMolecule] = []
    arrows: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []
    frames: List[Dict[str, Any]] = []
    dividers: List[Dict[str, Any]] = []

    cap_sz = float(style.get("caption_size", max(12.0, label_size - 1.5)))
    per_row = max(1, int(scene_spec.get("per_row", 3 if _is_thesis_style(style) else 4)))
    col_gap = float(scene_spec.get("col_gap_bl", 1.7)) * bond_len
    row_gap = float(scene_spec.get("row_gap_bl", 1.25)) * bond_len

    # 1. Optional top_reaction / header_reaction
    top_spec_raw = scene_spec.get("top_reaction") or scene_spec.get("header_reaction")
    top_asms: List[AssembledMolecule] = []
    top_arrows: List[Dict[str, Any]] = []
    top_captions: List[Dict[str, Any]] = []
    top_w = 0.0
    top_min_y = 0.0
    top_max_y = 0.0
    if isinstance(top_spec_raw, dict):
        top_eff = dict(top_spec_raw)
        raw_top_items = list(top_eff.get("items", []))
        if not raw_top_items and (top_eff.get("reactants") or top_eff.get("products") or top_eff.get("smiles")):
            if top_eff.get("smiles"):
                raw_top_items = [
                    {"smiles": it} if isinstance(it, str) else dict(it)
                    for it in top_eff["smiles"]
                ]
            else:
                reac_l = list(top_eff.get("reactants", []))
                prod_l = list(top_eff.get("products", []))
                raw_top_items = [{"smiles": it} if isinstance(it, str) else dict(it) for it in reac_l + prod_l]
                if "connectors" not in top_eff and reac_l and prod_l:
                    conns: List[Dict[str, Any]] = [{"kind": "plus"} for _ in range(max(0, len(reac_l) - 1))]
                    arr_base = dict((top_eff.get("arrows") or [{}])[0]) if top_eff.get("arrows") else {}
                    for k_a in ("reagent", "condition", "failed", "cross"):
                        if k_a in top_eff and k_a not in arr_base:
                            arr_base[k_a] = top_eff[k_a]
                    conns.append({"kind": "arrow", **arr_base})
                    conns.extend({"kind": "plus"} for _ in range(max(0, len(prod_l) - 1)))
                    top_eff["connectors"] = conns

        # Remap item indices if text slots were mixed in
        mol_seq = 0
        remapped_items: List[Any] = []
        for it in raw_top_items:
            if isinstance(it, dict) and "text" in it:
                remapped_items.append(it)
            else:
                remapped_items.append({"mol": mol_seq})
                mol_seq += 1
        top_eff["items"] = remapped_items

        mol_item_specs = [it for it in raw_top_items if not (isinstance(it, dict) and "text" in it)]
        _, top_asms = _assemble_nested_mol_list(
            mol_item_specs,
            intent=intent,
            style=style,
            bundle=bundle,
            prefix="top_",
            per_mol_intents=top_eff.get("per_molecule_intents"),
            reaction_scene_spec=top_eff,
        )
        t_titles, t_subs = _extract_nested_captions(
            raw_top_items,
            list(top_eff.get("titles", [])),
            list(top_eff.get("subtitles", [])),
        )
        top_eff["titles"] = t_titles
        top_eff["subtitles"] = t_subs
        if top_asms or remapped_items:
            row_res = _layout_reaction_row(top_asms, top_eff, style, bond_len, label_size)
            top_arrows = row_res["arrows"]
            top_captions = row_res["captions"]
            tmp_top = AssembledScene(style=style, molecules=top_asms, arrows=top_arrows, captions=top_captions)
            tb = _scene_bbox(tmp_top, style, pad=0.0)
            cx_top = 0.5 * (tb[0] + tb[2])
            _translate_scene(tmp_top, -cx_top, -tb[1])
            tb2 = _scene_bbox(tmp_top, style, pad=0.0)
            top_w = tb2[2] - tb2[0]
            top_min_y = tb2[1]
            top_max_y = tb2[3]
            all_mols.extend(top_asms)

    # 2. Optional legend box (e.g. G = [*]-substituent with suppressed '*' and perpendicular Wavy bar)
    leg_spec_raw_k = "legend" if scene_spec.get("legend") is not None else "legend_box"
    leg_spec = scene_spec.get("legend") or scene_spec.get("legend_box")
    if _is_sphere_legend_spec(leg_spec, key_name=leg_spec_raw_k, scene_kind="scope_grid"):
        leg_spec = None
    leg_asm: Optional[AssembledMolecule] = None
    leg_label = ""
    leg_box_w = 0.0
    leg_box_h = 0.0
    leg_lw = 0.9
    leg_lbl_w = 0.0
    if isinstance(leg_spec, dict):
        leg_src = leg_spec if any(k in leg_spec for k in ("smiles", "ir", "sugar_spec")) else (
            (leg_spec.get("items") or [None])[0]
        )
        if leg_src is not None:
            leg_ir = _resolve_scope_item_ir(leg_src, prefix="leg_")
            leg_intent = DisplayIntent(
                style_pack=intent.style_pack,
                abbreviate=intent.abbreviate,
                scene=intent.scene,
            )
            leg_asm = assemble_molecule(leg_ir, intent=leg_intent, style_override=style, bundle=bundle)
            if leg_ir.has_non_closed_shell_features():
                leg_asm.skip_identity_gate = True
            cut_col = _resolve_color_idx(leg_spec.get("cut_color", "fg"), style, default=3)
            for nid, nd in list(leg_asm.nodes.items()):
                is_true_wildcard = (
                    nd.get("symbol") == "*"
                    or (
                        int(nd.get("element", 6)) == 0
                        and nd.get("node_type") not in ("Fragment", "Nickname")
                        and not str(nd.get("custom_text") or "").strip("* ")
                    )
                )
                if is_true_wildcard:
                    nd["node_type"] = "GenericNickname"
                    nd["element"] = 0
                    nd["suppress_label"] = True
                    nd["custom_text"] = None
                    inc_bds = [bd for bd in leg_asm.bonds if nid in (bd["b"], bd["e"])]
                    nbrs = [(bd["e"] if bd["b"] == nid else bd["b"]) for bd in inc_bds]
                    if len(nbrs) == 1:
                        root_id = nbrs[0]
                        if root_id in leg_asm.nodes:
                            p_rt = leg_asm.nodes[root_id]
                            dx_s = float(nd["x"]) - float(p_rt["x"])
                            dy_s = float(nd["y"]) - float(p_rt["y"])
                            ln_s = math.hypot(dx_s, dy_s)
                            if ln_s > 1e-6:
                                tgt_len = 0.75 * bond_len
                                nd["x"] = float(p_rt["x"]) + (dx_s / ln_s) * tgt_len
                                nd["y"] = float(p_rt["y"]) + (dy_s / ln_s) * tgt_len
                        is_stereo_root = any(
                            st.kind == "tetrahedral"
                            and st.atoms
                            and st.atoms[0] == root_id
                            and (st.value in ("R", "S") or st.params.get("parity") in ("CW", "CCW"))
                            for st in leg_ir.stereo
                        )
                        if not is_stereo_root:
                            inc_bds[0]["display"] = ""
                        add_wavy_scission_bar(
                            leg_asm, root_id, nid, bond_len,
                            color_idx=cut_col, line_width=1.4, at_tip=True, w_half_bl=0.32,
                        )
                    elif nbrs:
                        add_wavy_scission_bar(
                            leg_asm, nbrs[0], nid, bond_len,
                            color_idx=cut_col, line_width=1.4, at_tip=True, w_half_bl=0.32,
                        )
            lb = leg_asm.bbox(pad=0.20 * bond_len)
            leg_label = str(leg_spec.get("label", leg_spec.get("prefix", "G =")))
            sp_leg = parse_rich_text(leg_label, default_size=cap_sz, default_face=1, style=style)
            leg_lbl_w, leg_lbl_h = estimate_spans_width_height(sp_leg, default_size=cap_sz)
            leg_box_w = 10.0 + (leg_lbl_w + 8.0 if leg_label else 0.0) + (lb[2] - lb[0]) + 10.0
            leg_box_h = max(lb[3] - lb[1], leg_lbl_h) + 16.0
            leg_lw = float(leg_spec.get("line_width", 0.9))

    # 3. Optional unsuccessful_items
    uns_raw = scene_spec.get("unsuccessful_items") or scene_spec.get("unsuccessful")
    uns_asms: List[AssembledMolecule] = []
    uns_titles: List[str] = []
    uns_subs: List[str] = []
    uns_per_row = per_row
    uns_hdr_lbl: Optional[str] = None
    if uns_raw:
        if isinstance(uns_raw, dict):
            u_items = list(uns_raw.get("items", []))
            uns_titles, uns_subs = _extract_nested_captions(
                u_items,
                list(uns_raw.get("titles", scene_spec.get("unsuccessful_titles", []))),
                list(uns_raw.get("subtitles", scene_spec.get("unsuccessful_subtitles", []))),
            )
            uns_per_row = max(1, int(uns_raw.get("per_row", per_row)))
            uns_hdr_lbl = uns_raw.get("label") or uns_raw.get("title")
        else:
            u_items = list(uns_raw)
            uns_titles, uns_subs = _extract_nested_captions(
                u_items,
                list(scene_spec.get("unsuccessful_titles", [])),
                list(scene_spec.get("unsuccessful_subtitles", [])),
            )
        if u_items:
            _, uns_asms = _assemble_nested_mol_list(
                u_items,
                intent=intent,
                style=style,
                bundle=bundle,
                prefix="uns_",
            )
            all_mols.extend(uns_asms)

    # 4. Layout vertical flow
    cur_y = top_max_y if top_asms or top_arrows or top_captions else 0.0
    arrows.extend(top_arrows)
    captions.extend(top_captions)

    show_div = bool(scene_spec.get("show_divider", bool(top_spec_raw)))
    div_idx_top: Optional[int] = None
    if show_div:
        cur_y += 0.55 * bond_len
        div_lbl = scene_spec.get("divider_label")
        if div_lbl:
            captions.append({
                "text": str(div_lbl),
                "x": 0.0,
                "y": cur_y + 0.65 * cap_sz,
                "justification": "Center",
                "color_idx": 3,
                "face": 1,
                "size": cap_sz,
            })
            cur_y += 1.15 * cap_sz
        div_idx_top = len(dividers)
        dividers.append({"p1": (-100.0, cur_y), "p2": (100.0, cur_y), "color_idx": 3, "line_width": 1.4})
        cur_y += 0.65 * bond_len

    # Main scope grid
    all_mols.extend(asms)
    titles = list(scene_spec.get("titles", []))
    subtitles = list(scene_spec.get("subtitles", []))

    leg_pos = str(leg_spec.get("position") or "").strip().lower() if isinstance(leg_spec, dict) else ""
    can_inline_legend = (
        leg_asm is not None
        and isinstance(leg_spec, dict)
        and leg_pos in ("", "auto", "inline")
        and (leg_spec.get("inline") is not False)
    )
    grid_res = _place_borderless_mol_grid(
        asms,
        titles,
        subtitles,
        per_row=per_row,
        start_y=cur_y,
        col_gap=col_gap,
        row_gap=row_gap,
        style=style,
        bond_len=bond_len,
        cap_sz=cap_sz,
        captions_out=captions,
        col_spans=scene_spec.get("col_spans"),
        extra_slot_dims=(leg_box_w, leg_box_h) if can_inline_legend else None,
    )
    grid_w = grid_res["width"]
    cur_y = grid_res["bottom_y"]

    if leg_asm is not None:
        all_mols.append(leg_asm)
        slot_pt = grid_res.get("trailing_slot") if can_inline_legend else None
        if slot_pt is not None:
            bx0 = slot_pt[0] - 0.5 * leg_box_w
            by0 = slot_pt[1] - 0.5 * leg_box_h
        else:
            cur_y += 0.45 * bond_len
            bx0 = -0.5 * leg_box_w
            by0 = cur_y
            cur_y += leg_box_h
        bx1 = bx0 + leg_box_w
        by1 = by0 + leg_box_h
        frames.append({
            "kind": "rect",
            "x0": bx0,
            "y0": by0,
            "x1": bx1,
            "y1": by1,
            "color_idx": 3,
            "line_width": leg_lw,
            "rect_type": "RoundEdge",
            "corner_radius": 450,
            "z_layer": 0,
        })
        if leg_label:
            captions.append({
                "text": leg_label,
                "x": bx0 + 10.0,
                "y": 0.5 * (by0 + by1) + 0.34 * cap_sz,
                "justification": "Left",
                "color_idx": 3,
                "face": 1,
                "size": cap_sz,
            })
        lb_now = leg_asm.bbox(pad=0.20 * bond_len)
        mol_left = bx0 + 10.0 + (leg_lbl_w + 8.0 if leg_label else 0.0)
        leg_asm.translate(mol_left - lb_now[0], 0.5 * (by0 + by1) - 0.5 * (lb_now[1] + lb_now[3]))

    # Unsuccessful items section
    uns_w = 0.0
    div_idx_uns: Optional[int] = None
    if uns_asms:
        cur_y += 0.55 * bond_len
        div_idx_uns = len(dividers)
        dividers.append({
            "p1": (-100.0, cur_y),
            "p2": (100.0, cur_y),
            "color_idx": 3,
            "line_width": 1.0,
            "line_type": "Dashed",
        })
        cur_y += 0.60 * bond_len
        if uns_hdr_lbl:
            captions.append({
                "text": str(uns_hdr_lbl),
                "x": 0.0,
                "y": cur_y + 0.65 * cap_sz,
                "justification": "Center",
                "color_idx": 3,
                "face": 1,
                "size": cap_sz,
            })
            cur_y += 1.25 * cap_sz
        uns_res = _place_borderless_mol_grid(
            uns_asms,
            uns_titles,
            uns_subs,
            per_row=uns_per_row,
            start_y=cur_y,
            col_gap=col_gap,
            row_gap=row_gap,
            style=style,
            bond_len=bond_len,
            cap_sz=cap_sz,
            captions_out=captions,
        )
        uns_w = uns_res["width"]
        cur_y = uns_res["bottom_y"]

    # Bottom rule
    show_bot = bool(scene_spec.get("show_bottom_rule", bool(top_spec_raw or uns_asms)))
    div_idx_bot: Optional[int] = None
    if show_bot:
        cur_y += 0.45 * bond_len
        div_idx_bot = len(dividers)
        dividers.append({"p1": (-100.0, cur_y), "p2": (100.0, cur_y), "color_idx": 3, "line_width": 1.4})

    # Stretch all full-width horizontal rules uniformly to actual content span
    rule_w = max(top_w, grid_w, uns_w, leg_box_w, 240.0) + 16.0
    x_left = -0.5 * rule_w
    x_right = +0.5 * rule_w
    for d_i in (div_idx_top, div_idx_uns, div_idx_bot):
        if d_i is not None:
            y_d = dividers[d_i]["p1"][1]
            dividers[d_i]["p1"] = (x_left, y_d)
            dividers[d_i]["p2"] = (x_right, y_d)

    footnote = scene_spec.get("footnote")
    if footnote:
        fn_sz = max(10.0, cap_sz - 1.5)
        fn_max_w = max(80.0, (x_right - x_left) - 8.0)
        fn_wrapped = _wrap_rich_text(str(footnote), fn_max_w, size=fn_sz, face=0, style=style)
        captions.append({
            "text": fn_wrapped,
            "x": x_left + 4.0,
            "y": cur_y + 1.25 * fn_sz,
            "justification": "Left",
            "color_idx": 3,
            "size": fn_sz,
        })

    return AssembledScene(
        style=style,
        molecules=all_mols,
        arrows=arrows,
        captions=captions,
        frames=frames,
        dividers=dividers,
    )


_PANEL_LABEL_RE = re.compile(r"^\s*(?:\*\*|\*)?\s*(?:\([a-zA-Z0-9]+\)|[a-zA-Z]\))\s*")
_PANEL_LETTER_PAREN_RE = re.compile(
    r"^\s*\(([a-zA-Z])\)(?:\s+.*|\s*[:.\u2013\u2014]\s*.*|\s+-\s*.*)?$"
)
_PANEL_LETTER_RPAREN_RE = re.compile(r"^\s*([a-zA-Z])\)(?:\s*.*)?$")
_PANEL_LETTER_PUNCT_RE = re.compile(r"^\s*([a-zA-Z])[\.:\-\u2013\u2014]\s*.*$")
_PANEL_WORD_LETTER_RE = re.compile(
    r"^\s*(?:panel|part)\s+\(?([a-zA-Z])\)?(?:[\).:\-\u2013\u2014\s].*)?$",
    re.IGNORECASE,
)


def _strip_outer_md(text: str) -> str:
    s = str(text or "").strip()
    while len(s) >= 4 and s.startswith("**") and s.endswith("**") and "**" not in s[2:-2]:
        s = s[2:-2].strip()
    while len(s) >= 2 and s.startswith("*") and s.endswith("*") and "*" not in s[1:-1]:
        s = s[1:-1].strip()
    return s


def _extract_panel_letter_token(raw_label: str) -> Optional[str]:
    """Extract a leading panel letter token (e.g. '(a) ...', 'a) ...', 'A. ...', '(B) ...') as lowercase."""
    s = _strip_outer_md(raw_label)
    if not s:
        return None
    s_clean = re.sub(
        r"^\s*(?:\*\*|\*)\s*([\(\)a-zA-Z\.:\-\u2013\u2014]+)\s*(?:\*\*|\*)",
        r"\1",
        s,
    )
    for pat in (
        _PANEL_LETTER_PAREN_RE,
        _PANEL_LETTER_RPAREN_RE,
        _PANEL_LETTER_PUNCT_RE,
        _PANEL_WORD_LETTER_RE,
    ):
        m = pat.match(s_clean)
        if m:
            return m.group(1).lower()
    return None


def _format_panel_label(raw_label: str, style_mode: str = "default") -> str:
    """Format a panel label; under 'letter_paren'/'minimal', normalize verbose headers to crisp 'a)', 'b)', 'c)'."""
    s_raw = str(raw_label or "").strip()
    if not s_raw:
        return ""
    mode = str(style_mode or "default").strip().lower()
    if mode not in ("letter_paren", "minimal"):
        return s_raw
    letter = _extract_panel_letter_token(s_raw)
    if letter is not None:
        return f"{letter})"
    s_compact = _strip_outer_md(s_raw)
    for sep in (": ", " \u2014 ", " \u2013 ", " - "):
        if sep in s_compact:
            head = s_compact.split(sep, 1)[0].strip()
            if head and len(head) <= 12:
                return head
    return s_compact


def _resolve_panel_label_style(
    scene_spec: Optional[Dict[str, Any]],
    style: Optional[Dict[str, Any]],
    blk: Optional[Dict[str, Any]] = None,
) -> str:
    if isinstance(blk, dict) and blk.get("panel_label_style") is not None:
        return str(blk["panel_label_style"]).strip().lower()
    if isinstance(scene_spec, dict) and scene_spec.get("panel_label_style") is not None:
        return str(scene_spec["panel_label_style"]).strip().lower()
    return str((style or {}).get("panel_label_style", "default")).strip().lower()


def _is_block_suppress_decorations(
    blk: Dict[str, Any],
    parent_suppress: bool,
    style: Dict[str, Any],
) -> bool:
    if blk.get("suppress_decorations") is not None:
        return bool(blk["suppress_decorations"])
    sc_blk = _subblock_scene_dict(blk)
    if isinstance(sc_blk, dict) and sc_blk.get("suppress_decorations") is not None:
        return bool(sc_blk["suppress_decorations"])
    return bool(parent_suppress)


def _is_commentary_block(blk: Dict[str, Any]) -> bool:
    sc_blk = _subblock_scene_dict(blk)
    if isinstance(sc_blk, dict) and str(sc_blk.get("kind", "")).lower() == "text_card":
        return True
    if blk.get("commentary") and not blk.get("mol_indices") and not sc_blk:
        return True
    return False


def _extract_block_panel_label(blk: Dict[str, Any], *, suppress_card: bool) -> Optional[str]:
    sc_blk = _subblock_scene_dict(blk)
    sub_kind = str((sc_blk or {}).get("kind", "")).lower()
    keys = ("panel_label", "label") if sub_kind == "text_card" else ("panel_label", "label", "title")
    for k in keys:
        v = blk.get(k)
        if v is not None and str(v).strip():
            return str(v).strip()
    if isinstance(sc_blk, dict):
        for k in ("panel_label", "label"):
            v = sc_blk.get(k)
            if v is not None and str(v).strip():
                return str(v).strip()
    if suppress_card and isinstance(blk.get("card"), dict):
        for ck in ("header", "capsule_title"):
            v = blk["card"].get(ck)
            if v is not None and str(v).strip() and _extract_panel_letter_token(str(v)) is not None:
                return str(v).strip()
    return None


def _box_visual_top_left(
    bx: Box,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> Tuple[float, float]:
    sb = bx.full_bbox(pad=0.0)
    bb = _box_body_bbox(bx, style, bond_len, label_size)
    hb = _scene_heteroatom_label_bounds(bx.scene, style)
    vx0 = min(sb[0], bb[0], hb[0] if hb is not None else sb[0])
    vy0 = min(sb[1], bb[1], hb[1] if hb is not None else sb[1])
    return (vx0, vy0)


_PANEL_HEADER_SPLIT_RE = re.compile(
    r"^\s*(?:\*\*|\*)?\s*(\([a-zA-Z0-9]{1,4}\)|[a-zA-Z0-9]{1,4}\))\s*(?:\*\*|\*)?\s*(.*)$"
)


def _format_panel_header(
    raw_header: Any,
    style: Dict[str, Any],
    default_size: float,
) -> Optional[Tuple[str, int, float, int]]:
    """Format explicit panel_header into (rich_text, base_face, size, color_idx) with bold tag + regular title.

    Honored cleanly even under thesis_minimal (never stripped to bare 'a)').
    """
    if raw_header is None:
        return None
    sz = default_size
    cidx = _resolve_color_idx("fg", style, default=3)
    tag = ""
    title = ""
    if isinstance(raw_header, dict):
        tag = str(raw_header.get("tag", raw_header.get("label", "")) or "").strip()
        title = str(raw_header.get("title", raw_header.get("text", "")) or "").strip()
        if raw_header.get("size") is not None:
            sz = float(raw_header["size"])
        if raw_header.get("color") is not None:
            cidx = _resolve_color_idx(raw_header["color"], style, default=3)
    elif isinstance(raw_header, str):
        s_raw = raw_header.strip()
        if not s_raw:
            return None
        m = _PANEL_HEADER_SPLIT_RE.match(s_raw)
        if m:
            tag = m.group(1).strip()
            title = m.group(2).strip()
        else:
            title = s_raw
    else:
        return None
    if not tag and not title:
        return None
    if tag and title:
        txt = f"**{tag}** {title}"
    elif tag:
        txt = f"**{tag}**"
    else:
        txt = title
    return (txt, 0, sz, cidx)


def _extract_block_panel_header(blk: Dict[str, Any]) -> Optional[Any]:
    if blk.get("panel_header") is not None:
        return blk["panel_header"]
    sc_blk = _subblock_scene_dict(blk)
    if isinstance(sc_blk, dict) and sc_blk.get("panel_header") is not None:
        return sc_blk["panel_header"]
    return None


def _box_primary_arrow_y(bx: Box) -> Optional[float]:
    """Return the live y-coordinate of a Box's primary horizontal reaction arrow, or None."""
    horiz: List[Dict[str, Any]] = []
    for arr in bx.scene.arrows:
        if arr.get("angular_size") is not None:
            continue
        t = arr.get("tail")
        h = arr.get("head")
        if not t or not h:
            continue
        if abs(float(h[1]) - float(t[1])) < 1.0 and abs(float(h[0]) - float(t[0])) > 1.0:
            horiz.append(arr)
    if not horiz:
        return None
    # Prefer single-headed reaction arrows over double-headed top_continuum arrows when both exist
    rxn_arrs = [
        a for a in horiz
        if not (str(a.get("head_type", "")) == "Full" and str(a.get("tail_type", "")) == "Full")
    ]
    cands = rxn_arrs if rxn_arrs else horiz
    first = cands[0]
    y0 = 0.5 * (float(first["tail"][1]) + float(first["head"][1]))
    # If first two arrows form a parallel opposing equilibrium pair (equal or unequal), return their exact midline
    if (
        len(cands) >= 2
        and str(first.get("head_type", "")) == "HalfLeft"
        and str(cands[1].get("head_type", "")) == "HalfLeft"
    ):
        dx0 = float(first["head"][0]) - float(first["tail"][0])
        dx1 = float(cands[1]["head"][0]) - float(cands[1]["tail"][0])
        y1 = 0.5 * (float(cands[1]["tail"][1]) + float(cands[1]["head"][1]))
        mid_x0 = 0.5 * (float(first["tail"][0]) + float(first["head"][0]))
        mid_x1 = 0.5 * (float(cands[1]["tail"][0]) + float(cands[1]["head"][0]))
        if dx0 * dx1 < 0.0 and abs(mid_x0 - mid_x1) <= 2.5 and abs(y1 - y0) <= 10.0:
            return 0.5 * (y0 + y1)
    return y0


def _box_ink_bbox(bx: Box, style: Dict[str, Any]) -> Tuple[float, float, float, float]:
    """Compute exact visual ink bounding box of a Box using VisualFrame.ink_bbox for molecules."""
    sc = bx.scene
    label_size = float(style.get("label_size", 14.0))
    xs: List[float] = []
    ys: List[float] = []
    for m in sc.molecules:
        vf = compute_visual_frame(m, style, include_implicit_h=True)
        ib = vf.ink_bbox
        xs.extend([float(ib[0]), float(ib[2])])
        ys.extend([float(ib[1]), float(ib[3])])
    for arr in sc.arrows:
        xs.extend([float(arr["tail"][0]), float(arr["head"][0])])
        ys.extend([float(arr["tail"][1]), float(arr["head"][1])])
        if arr.get("center") is not None and arr.get("major_end") is not None and arr.get("angular_size") is not None:
            cx, cy = arr["center"]
            mx, my = arr["major_end"]
            nx_a, ny_a = arr["minor_end"]
            ax, ay = mx - cx, my - cy
            bx_v, by_v = nx_a - cx, ny_a - cy
            det = ax * by_v - ay * bx_v
            if abs(det) > 1e-6:
                t0 = math.atan2(
                    (-(arr["tail"][0] - cx) * ay + (arr["tail"][1] - cy) * ax) / det,
                    ((arr["tail"][0] - cx) * by_v - (arr["tail"][1] - cy) * bx_v) / det,
                )
                t1 = math.atan2(
                    (-(arr["head"][0] - cx) * ay + (arr["head"][1] - cy) * ax) / det,
                    ((arr["head"][0] - cx) * by_v - (arr["head"][1] - cy) * bx_v) / det,
                )
                ang_val = float(arr["angular_size"])
                want_signed = math.radians(-ang_val if det > 0 else ang_val)
                d_pos = (t1 - t0) % (2.0 * math.pi)
                d_neg = d_pos - 2.0 * math.pi
                dt = d_pos if abs(d_pos - want_signed) <= abs(d_neg - want_signed) else d_neg
                for k_s in range(1, 8):
                    t_s = t0 + dt * (k_s / 8.0)
                    xs.append(cx + ax * math.cos(t_s) + bx_v * math.sin(t_s))
                    ys.append(cy + ay * math.cos(t_s) + by_v * math.sin(t_s))
        for p1, p2 in arr.get("slash_lines", []):
            xs.extend([float(p1[0]), float(p2[0])])
            ys.extend([float(p1[1]), float(p2[1])])
    for fr in sc.frames:
        xs.extend([float(fr["x0"]), float(fr["x1"])])
        ys.extend([float(fr["y0"]), float(fr["y1"])])
    for dv in sc.dividers:
        xs.extend([float(dv["p1"][0]), float(dv["p2"][0])])
        ys.extend([float(dv["p1"][1]), float(dv["p2"][1])])
    for gr in getattr(sc, "graphics", []):
        if "center" in gr:
            r_g = float(gr.get("radius", 0.0) or 0.0)
            xs.extend([float(gr["center"][0]) - r_g, float(gr["center"][0]) + r_g])
            ys.extend([float(gr["center"][1]) - r_g, float(gr["center"][1]) + r_g])
        if "tip" in gr:
            xs.append(float(gr["tip"][0]))
            ys.append(float(gr["tip"][1]))
        if "p1" in gr and "p2" in gr:
            xs.extend([float(gr["p1"][0]), float(gr["p2"][0])])
            ys.extend([float(gr["p1"][1]), float(gr["p2"][1])])
    for cap in sc.captions:
        sz = float(cap.get("size", label_size))
        fc = int(cap.get("face", 0))
        cidx = int(cap.get("color_idx", 3))
        spans = parse_rich_text(
            cap["text"],
            default_color_idx=cidx,
            default_size=sz,
            default_face=fc,
            style=style,
        )
        cb = estimate_spans_bbox(spans, cap["x"], cap["y"], cap.get("justification", "Center"), sz)
        xs.extend([float(cb[0]), float(cb[2])])
        ys.extend([float(cb[1]), float(cb[3])])
    if not xs:
        return bx.full_bbox(pad=0.0)
    return (min(xs), min(ys), max(xs), max(ys))


def _box_core_anchor(bx: Box, style: Dict[str, Any]) -> Tuple[float, float]:
    """Return VisualFrame core_anchor averaged over molecules in a Box (fallback: ink_bbox center)."""
    if bx.scene.molecules:
        anchors = [compute_visual_frame(m, style, include_implicit_h=True).core_anchor for m in bx.scene.molecules]
        cx = sum(float(a[0]) for a in anchors) / float(len(anchors))
        cy = sum(float(a[1]) for a in anchors) / float(len(anchors))
        return (cx, cy)
    ib = _box_ink_bbox(bx, style)
    return (0.5 * (ib[0] + ib[2]), 0.5 * (ib[1] + ib[3]))


def _box_title_baseline_y(bx: Box, style: Dict[str, Any]) -> float:
    """Return the primary bottom title baseline y of a Box (fallback: ink_bbox bottom)."""
    caps = bx.scene.captions
    for cap in caps:
        if cap.get("_caption_role") == "mol_title":
            return float(cap["y"])
    if caps:
        if bx.scene.molecules:
            m_ys = [compute_visual_frame(m, style, include_implicit_h=True).core_anchor[1] for m in bx.scene.molecules]
            mol_cy = sum(m_ys) / float(len(m_ys))
            bot_caps = [c for c in caps if float(c["y"]) >= mol_cy]
            if bot_caps:
                return min(float(c["y"]) for c in bot_caps)
        return float(caps[0]["y"])
    return _box_ink_bbox(bx, style)[3]


def _build_block_id_map(placed_boxes: Sequence[Box]) -> Dict[str, int]:
    """Map block id / label / panel_label / title strings to their index in placed_boxes."""
    id_map: Dict[str, int] = {}
    for idx, bx in enumerate(placed_boxes):
        meta = bx.meta if isinstance(bx.meta, dict) else {}
        sc_m = meta.get("scene") if isinstance(meta.get("scene"), dict) else {}
        for key in ("id", "panel_label", "label", "title"):
            raw = meta.get(key)
            if raw is None and key in sc_m:
                raw = sc_m.get(key)
            if raw is not None and not isinstance(raw, (dict, list)):
                s = str(raw).strip()
                if s and s not in id_map:
                    id_map[s] = idx
    return id_map


def _resolve_single_block_ref(ref: Any, placed_boxes: Sequence[Box], id_map: Optional[Dict[str, int]] = None) -> Optional[int]:
    n = len(placed_boxes)
    if isinstance(ref, int) and not isinstance(ref, bool):
        return ref if 0 <= ref < n else None
    if isinstance(ref, str):
        s = ref.strip()
        if not s:
            return None
        lookup = id_map if id_map is not None else _build_block_id_map(placed_boxes)
        if s in lookup:
            return lookup[s]
        if s.isdigit():
            iv = int(s)
            return iv if 0 <= iv < n else None
    return None


def _resolve_block_target_indices(targets: Any, placed_boxes: Sequence[Box], id_map: Dict[str, int]) -> List[int]:
    n = len(placed_boxes)
    if targets is None or targets == "all" or targets == ["all"]:
        return list(range(n))
    if not isinstance(targets, (list, tuple)):
        idx_one = _resolve_single_block_ref(targets, placed_boxes, id_map)
        return [idx_one] if idx_one is not None else []
    out: List[int] = []
    seen: set = set()
    for t in targets:
        iv = _resolve_single_block_ref(t, placed_boxes, id_map)
        if iv is not None and iv not in seen:
            seen.add(iv)
            out.append(iv)
    return out


def _apply_canvas_align_and_distribute(
    placed_boxes: List[Box],
    align_rules: Sequence[Dict[str, Any]],
    distribute_rules: Sequence[Dict[str, Any]],
    style: Dict[str, Any],
) -> None:
    """Apply ChemDraw 6-mode Align (+ chemistry anchors) and 2-mode Distribute using VisualFrame ink_bbox."""
    if not placed_boxes:
        return
    id_map = _build_block_id_map(placed_boxes)
    bond_len = float(style.get("bond_length", 25.2))

    _ALIGN_MODE_ALIASES = {
        "l_r_centers": "center_x",
        "lr_centers": "center_x",
        "h_center": "center_x",
        "x_center": "center_x",
        "t_b_centers": "center_y",
        "tb_centers": "center_y",
        "v_center": "center_y",
        "y_center": "center_y",
        "ring_center": "ring_center_y",
        "baseline": "title_baseline",
    }

    def _align_metric(bx: Box, mode_n: str) -> Tuple[str, float]:
        if mode_n == "left":
            return ("x", _box_ink_bbox(bx, style)[0])
        if mode_n == "right":
            return ("x", _box_ink_bbox(bx, style)[2])
        if mode_n == "center_x":
            ib = _box_ink_bbox(bx, style)
            return ("x", 0.5 * (ib[0] + ib[2]))
        if mode_n == "top":
            return ("y", _box_ink_bbox(bx, style)[1])
        if mode_n == "bottom":
            return ("y", _box_ink_bbox(bx, style)[3])
        if mode_n == "center_y":
            ib = _box_ink_bbox(bx, style)
            return ("y", 0.5 * (ib[1] + ib[3]))
        if mode_n == "ring_center_x":
            return ("x", _box_core_anchor(bx, style)[0])
        if mode_n == "ring_center_y":
            return ("y", _box_core_anchor(bx, style)[1])
        if mode_n == "arrow_y":
            ay = _box_primary_arrow_y(bx)
            return ("y", float(ay) if ay is not None else _box_core_anchor(bx, style)[1])
        if mode_n == "title_baseline":
            return ("y", _box_title_baseline_y(bx, style))
        ib = _box_ink_bbox(bx, style)
        return ("y", 0.5 * (ib[1] + ib[3]))

    for rule in align_rules or ():
        if not isinstance(rule, dict):
            continue
        idxs = _resolve_block_target_indices(rule.get("targets"), placed_boxes, id_map)
        raw_anc = rule.get("anchor_id", rule.get("anchor"))
        anchor_idx = _resolve_single_block_ref(raw_anc, placed_boxes, id_map) if raw_anc is not None else None
        if anchor_idx is None:
            if len(idxs) < 2:
                continue
            anchor_idx = idxs[0]
        elif not idxs:
            continue
        raw_mode = str(rule.get("mode", "center_y") or "center_y").strip().lower().replace("-", "_").replace(" ", "_")
        mode_n = _ALIGN_MODE_ALIASES.get(raw_mode, raw_mode)
        axis_a, anchor_val = _align_metric(placed_boxes[anchor_idx], mode_n)
        for ti in idxs:
            if ti == anchor_idx:
                continue
            _, cur_val = _align_metric(placed_boxes[ti], mode_n)
            delta = anchor_val - cur_val
            if abs(delta) > 1e-9:
                if axis_a == "x":
                    placed_boxes[ti].translate(delta, 0.0)
                else:
                    placed_boxes[ti].translate(0.0, delta)

    for rule in distribute_rules or ():
        if not isinstance(rule, dict):
            continue
        idxs = _resolve_block_target_indices(rule.get("targets"), placed_boxes, id_map)
        raw_axis = str(rule.get("axis", "horizontal") or "horizontal").strip().lower()
        axis_d = "vertical" if raw_axis in ("vertical", "v", "vert", "y") else "horizontal"
        gap_pt_raw = rule.get("gap_pt")
        gap_bl_raw = rule.get("gap_bl")
        explicit_gap: Optional[float] = None
        if gap_pt_raw is not None:
            explicit_gap = float(gap_pt_raw)
        elif gap_bl_raw is not None:
            explicit_gap = float(gap_bl_raw) * bond_len

        if explicit_gap is not None:
            if len(idxs) < 2:
                continue
            for k in range(1, len(idxs)):
                prev_bb = _box_ink_bbox(placed_boxes[idxs[k - 1]], style)
                cur_bb = _box_ink_bbox(placed_boxes[idxs[k]], style)
                if axis_d == "horizontal":
                    dx = (prev_bb[2] + explicit_gap) - cur_bb[0]
                    if abs(dx) > 1e-9:
                        placed_boxes[idxs[k]].translate(dx, 0.0)
                else:
                    dy = (prev_bb[3] + explicit_gap) - cur_bb[1]
                    if abs(dy) > 1e-9:
                        placed_boxes[idxs[k]].translate(0.0, dy)
            continue

        if len(idxs) < 3:
            continue
        bbs = [_box_ink_bbox(placed_boxes[i], style) for i in idxs]
        k_gaps = len(idxs) - 1
        if axis_d == "horizontal":
            first_end = bbs[0][2]
            last_start = bbs[-1][0]
            mid_spans = sum(bb[2] - bb[0] for bb in bbs[1:-1])
            avail = last_start - first_end - mid_spans
            if avail >= -1e-6:
                eq_gap = max(0.0, avail / float(k_gaps))
                cursor = first_end + eq_gap
                for j in range(1, len(idxs) - 1):
                    dx = cursor - bbs[j][0]
                    if abs(dx) > 1e-9:
                        placed_boxes[idxs[j]].translate(dx, 0.0)
                    cursor += (bbs[j][2] - bbs[j][0]) + eq_gap
            else:
                fallback_gap = max(1.2 * bond_len, 24.0)
                cursor = first_end + fallback_gap
                for j in range(1, len(idxs)):
                    dx = cursor - bbs[j][0]
                    if abs(dx) > 1e-9:
                        placed_boxes[idxs[j]].translate(dx, 0.0)
                    cursor += (bbs[j][2] - bbs[j][0]) + fallback_gap
        else:
            first_end = bbs[0][3]
            last_start = bbs[-1][1]
            mid_spans = sum(bb[3] - bb[1] for bb in bbs[1:-1])
            avail = last_start - first_end - mid_spans
            if avail >= -1e-6:
                eq_gap = max(0.0, avail / float(k_gaps))
                cursor = first_end + eq_gap
                for j in range(1, len(idxs) - 1):
                    dy = cursor - bbs[j][1]
                    if abs(dy) > 1e-9:
                        placed_boxes[idxs[j]].translate(0.0, dy)
                    cursor += (bbs[j][3] - bbs[j][1]) + eq_gap
            else:
                fallback_gap = max(1.2 * bond_len, 24.0)
                cursor = first_end + fallback_gap
                for j in range(1, len(idxs)):
                    dy = cursor - bbs[j][1]
                    if abs(dy) > 1e-9:
                        placed_boxes[idxs[j]].translate(0.0, dy)
                    cursor += (bbs[j][3] - bbs[j][1]) + fallback_gap


def _attach_panel_label_caption(
    bx: Box,
    pl_txt: str,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    *,
    x_override: Optional[float] = None,
    y_override: Optional[float] = None,
    face: int = 1,
    size: Optional[float] = None,
    color_idx: Optional[int] = None,
) -> Dict[str, Any]:
    vx0, vy0 = _box_visual_top_left(bx, style, bond_len, label_size)
    eff_sz = float(size) if size is not None else label_size
    eff_col = int(color_idx) if color_idx is not None else _resolve_color_idx("fg", style, default=3)
    pl_gap = max(0.55 * bond_len, 0.95 * eff_sz)
    cap_pl = {
        "text": pl_txt,
        "x": float(x_override) if x_override is not None else vx0,
        "y": float(y_override) if y_override is not None else (vy0 - pl_gap),
        "justification": "Left",
        "color_idx": eff_col,
        "face": int(face),
        "size": eff_sz,
        "_caption_role": "panel_label",
    }
    bx.scene.captions.append(cap_pl)
    return cap_pl


def _box_body_bbox(
    bx: Box,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> Tuple[float, float, float, float]:
    """Bounding box of a Box excluding single-molecule title/subtitle captions (covering visual atom labels)."""
    sc = bx.scene
    xs: List[float] = []
    ys: List[float] = []
    for m in sc.molecules:
        vf_b = compute_visual_frame(m, style, include_implicit_h=True)
        core_pad_b = 0.35 * bond_len
        xs.extend([min(vf_b.core_bbox[0] - core_pad_b, vf_b.ink_bbox[0]), max(vf_b.core_bbox[2] + core_pad_b, vf_b.ink_bbox[2])])
        ys.extend([min(vf_b.core_bbox[1] - core_pad_b, vf_b.ink_bbox[1]), max(vf_b.core_bbox[3] + core_pad_b, vf_b.ink_bbox[3])])
    for arr in sc.arrows:
        xs.extend([arr["tail"][0], arr["head"][0]])
        ys.extend([arr["tail"][1], arr["head"][1]])
    for fr in sc.frames:
        xs.extend([fr["x0"], fr["x1"]])
        ys.extend([fr["y0"], fr["y1"]])
    for dv in sc.dividers:
        xs.extend([dv["p1"][0], dv["p2"][0]])
        ys.extend([dv["p1"][1], dv["p2"][1]])
    for gr in getattr(sc, "graphics", []):
        if "center" in gr:
            r_g = float(gr.get("radius", 0.0) or 0.0)
            xs.extend([gr["center"][0] - r_g, gr["center"][0] + r_g])
            ys.extend([gr["center"][1] - r_g, gr["center"][1] + r_g])
        if "tip" in gr:
            xs.append(gr["tip"][0])
            ys.append(gr["tip"][1])
        if "p1" in gr and "p2" in gr:
            xs.extend([gr["p1"][0], gr["p2"][0]])
            ys.extend([gr["p1"][1], gr["p2"][1]])
    for cap in sc.captions:
        if cap.get("_caption_role") in ("mol_title", "mol_subtitle", "panel_label"):
            continue
        sz = float(cap.get("size", label_size))
        fc = int(cap.get("face", 0))
        cidx = int(cap.get("color_idx", 3))
        spans = parse_rich_text(cap["text"], default_color_idx=cidx, default_size=sz, default_face=fc, style=style)
        from ..core.rich_text import estimate_spans_bbox
        cb = estimate_spans_bbox(spans, cap["x"], cap["y"], cap.get("justification", "Center"), sz)
        xs.extend([cb[0], cb[2]])
        ys.extend([cb[1], cb[3]])
    if not xs:
        return bx.full_bbox(pad=0.0)
    return (min(xs), min(ys), max(xs), max(ys))


def _measure_box_cell(
    bx: Box,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    scaffold_registry: Any,
) -> Dict[str, Any]:
    body_b = _box_body_bbox(bx, style, bond_len, label_size)
    t_caps = [c for c in bx.scene.captions if c.get("_caption_role") == "mol_title"]
    s_caps = [c for c in bx.scene.captions if c.get("_caption_role") == "mol_subtitle"]
    t_w, t_h = 0.0, 0.0
    for tc in t_caps:
        sz = float(tc.get("size", label_size))
        sp = parse_rich_text(tc["text"], default_size=sz, default_face=int(tc.get("face", 1)), style=style)
        w, h = estimate_spans_width_height(sp, default_size=sz)
        t_w = max(t_w, w)
        t_h = max(t_h, h)
    s_w, s_h = 0.0, 0.0
    for sc_c in s_caps:
        sz = float(sc_c.get("size", label_size))
        sp = parse_rich_text(sc_c["text"], default_size=sz, default_face=int(sc_c.get("face", 0)), style=style)
        w, h = estimate_spans_width_height(sp, default_size=sz)
        s_w = max(s_w, w)
        s_h = max(s_h, h)

    body_cx = 0.5 * (body_b[0] + body_b[2])
    cap_half_w = 0.5 * max(t_w, s_w)
    full_x0 = min(body_b[0], body_cx - cap_half_w)
    full_x1 = max(body_b[2], body_cx + cap_half_w)
    sugar_xy = (
        _mol_sugar_ring_center_xy(bx.scene.molecules[0], scaffold_registry=scaffold_registry)
        if len(bx.scene.molecules) == 1
        else None
    )
    return {
        "box": bx,
        "body_b": body_b,
        "full_x0": full_x0,
        "full_x1": full_x1,
        "t_caps": t_caps,
        "s_caps": s_caps,
        "t_w": t_w,
        "t_h": t_h,
        "s_w": s_w,
        "s_h": s_h,
        "sugar_xy": sugar_xy,
    }


def _unify_row_captions_in_cells(
    cells: Sequence[Dict[str, Any]],
    *,
    label_size: float,
    row_mol_bottom: float,
    max_y_clamp: Optional[float] = None,
) -> None:
    """Snap all mol_title and mol_subtitle captions in one horizontal row onto exact shared baselines."""
    row_has_t = any(bool(c["t_caps"]) for c in cells)
    row_has_s = any(bool(c["s_caps"]) for c in cells)
    if not (row_has_t or row_has_s):
        return
    row_max_th = max((c["t_h"] for c in cells if c["t_caps"]), default=0.0)
    row_max_sh = max((c["s_h"] for c in cells if c["s_caps"]), default=0.0)
    y_title = row_mol_bottom + 1.10 * label_size
    y_sub = (y_title + row_max_th + 0.35 * label_size) if row_has_t else y_title
    if max_y_clamp is not None:
        bot_need = (y_sub - 0.72 * label_size + row_max_sh) if row_has_s else (y_title - 0.72 * label_size + row_max_th)
        if bot_need > max_y_clamp:
            shift_up = bot_need - max_y_clamp
            y_title -= shift_up
            y_sub -= shift_up
    for c in cells:
        for tc in c["t_caps"]:
            tc["y"] = y_title
        for sc_c in c["s_caps"]:
            sc_c["y"] = y_sub


def _layout_unframed_row(
    boxes: Sequence[Box],
    *,
    gap: float,
    align: str,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    scaffold_registry: Any,
    panel_labels: Optional[Sequence[Optional[Any]]] = None,
) -> List[Tuple[float, float, float, float]]:
    """Lay out card-less row with sugar-ring vertical alignment, shared title/subtitle baselines, and horizontal panel_header offsets."""
    cells = [_measure_box_cell(bx, style, bond_len, label_size, scaffold_registry) for bx in boxes]
    al = (align or "center").lower()
    sugar_cnt = sum(1 for c in cells if c["sugar_xy"] is not None)
    use_sugar_y = (sugar_cnt >= 2) and (al in ("center", "sugar_center", "ring_center"))

    fg_cidx = _resolve_color_idx("fg", style, default=3)
    norm_pl: List[Optional[Tuple[str, int, float, int]]] = []
    hdr_ws: List[float] = [0.0] * len(boxes)
    for i in range(len(boxes)):
        raw_pl = panel_labels[i] if (panel_labels and i < len(panel_labels)) else None
        if raw_pl is None:
            norm_pl.append(None)
        elif isinstance(raw_pl, tuple) and len(raw_pl) == 4:
            norm_pl.append(raw_pl)
            sp_h = parse_rich_text(raw_pl[0], default_size=float(raw_pl[2]), default_face=int(raw_pl[1]), style=style)
            hdr_ws[i] = estimate_spans_width_height(sp_h, default_size=float(raw_pl[2]))[0]
        elif str(raw_pl).strip():
            pl_s = str(raw_pl).strip()
            norm_pl.append((pl_s, 1, label_size, fg_cidx))
            sp_h = parse_rich_text(pl_s, default_size=label_size, default_face=1, style=style)
            hdr_ws[i] = estimate_spans_width_height(sp_h, default_size=label_size)[0]
        else:
            norm_pl.append(None)

    cur_x = 0.0
    slot_x0s: List[float] = []
    row_mol_bottom: Optional[float] = None
    for i, c in enumerate(cells):
        bb = c["body_b"]
        if al == "top":
            ref_y = bb[1]
        elif al == "bottom":
            ref_y = bb[3]
        elif use_sugar_y and c["sugar_xy"] is not None:
            ref_y = c["sugar_xy"][1]
        else:
            ref_y = 0.5 * (bb[1] + bb[3])
        dx = cur_x - c["full_x0"]
        dy = -ref_y
        c["box"].translate(dx, dy)
        slot_x0s.append(cur_x)
        mol_bot = bb[3] + dy
        row_mol_bottom = mol_bot if row_mol_bottom is None else max(row_mol_bottom, mol_bot)
        cell_span = max(c["full_x1"] - c["full_x0"], hdr_ws[i])
        cur_x += cell_span + gap

    if row_mol_bottom is not None:
        _unify_row_captions_in_cells(cells, label_size=label_size, row_mol_bottom=row_mol_bottom)

    if any(norm_pl):
        row_vis_top = min(_box_visual_top_left(bx, style, bond_len, label_size)[1] for bx in boxes)
        row_pl_sz = max((p[2] for p in norm_pl if p is not None), default=label_size)
        y_pl_row = row_vis_top - max(0.55 * bond_len, 0.95 * row_pl_sz)
        for i, (bx, pl_spec) in enumerate(zip(boxes, norm_pl)):
            if pl_spec is not None:
                pl_txt, pl_face, pl_sz, pl_col = pl_spec
                vx0_i, _ = _box_visual_top_left(bx, style, bond_len, label_size)
                _attach_panel_label_caption(
                    bx,
                    pl_txt,
                    style,
                    bond_len,
                    label_size,
                    x_override=min(vx0_i, slot_x0s[i]),
                    y_override=y_pl_row,
                    face=pl_face,
                    size=pl_sz,
                    color_idx=pl_col,
                )

    return [bx.full_bbox(pad=0.0) for bx in boxes]


def _layout_unframed_grid(
    boxes: Sequence[Box],
    *,
    cols: int,
    col_gap: float,
    row_gap: float,
    equal_size: Any,
    center_last_row: bool,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    scaffold_registry: Any,
    panel_labels: Optional[Sequence[Optional[Any]]] = None,
    align_row_arrows: bool = True,
) -> List[Tuple[float, float, float, float]]:
    """Lay out card-less grid with row-collinear reaction arrows, sugar ring alignment, shared baselines, and clean panel headers."""
    n = len(boxes)
    if n == 0:
        return []
    n_cols = max(1, int(cols))
    n_rows = math.ceil(n / float(n_cols))
    rows_idx = [list(range(r * n_cols, min(n, (r + 1) * n_cols))) for r in range(n_rows)]
    last_row_partial = (n_rows >= 2) and (len(rows_idx[-1]) < n_cols)
    do_center_last = bool(center_last_row) and last_row_partial

    cells = [_measure_box_cell(bx, style, bond_len, label_size, scaffold_registry) for bx in boxes]

    # Normalize panel label / panel_header specs into (txt, face, size, color_idx) tuples
    norm_pl: List[Optional[Tuple[str, int, float, int]]] = []
    hdr_ws: List[float] = [0.0] * n
    fg_cidx = _resolve_color_idx("fg", style, default=3)
    for i in range(n):
        raw_pl = panel_labels[i] if (panel_labels and i < len(panel_labels)) else None
        if raw_pl is None:
            norm_pl.append(None)
        elif isinstance(raw_pl, tuple) and len(raw_pl) == 4:
            norm_pl.append(raw_pl)
            sp_h = parse_rich_text(raw_pl[0], default_size=float(raw_pl[2]), default_face=int(raw_pl[1]), style=style)
            hdr_ws[i] = estimate_spans_width_height(sp_h, default_size=float(raw_pl[2]))[0]
        elif str(raw_pl).strip():
            pl_s = str(raw_pl).strip()
            norm_pl.append((pl_s, 1, label_size, fg_cidx))
            sp_h = parse_rich_text(pl_s, default_size=label_size, default_face=1, style=style)
            hdr_ws[i] = estimate_spans_width_height(sp_h, default_size=label_size)[0]
        else:
            norm_pl.append(None)

    # Include header text width so long panel_header strings never collide across columns
    cell_eff_ws = [
        max(cells[i]["full_x1"] - cells[i]["full_x0"], hdr_ws[i])
        for i in range(n)
    ]

    # Compute column widths and shared sugar ring x-axes BEFORE placing columns
    # so wide right-hand substituents (e.g. TCAI/PTFAI) never shift a column's sugar rings or collide with neighbors.
    col_rows = list(range(n_rows - 1)) if do_center_last else list(range(n_rows))
    col_ws: List[float] = []
    col_ring_off: List[float] = []
    for c_i in range(n_cols):
        c_idxs = [rows_idx[r][c_i] for r in col_rows if c_i < len(rows_idx[r])]
        sugar_idxs = [i for i in c_idxs if cells[i]["sugar_xy"] is not None]
        nonsugar_idxs = [i for i in c_idxs if cells[i]["sugar_xy"] is None]
        if sugar_idxs:
            left_ext = max(cells[i]["sugar_xy"][0] - cells[i]["full_x0"] for i in sugar_idxs)
            right_ext = max(cells[i]["full_x1"] - cells[i]["sugar_xy"][0] for i in sugar_idxs)
            sugar_span = left_ext + right_ext
            ns_max_w = max((cell_eff_ws[i] for i in nonsugar_idxs), default=0.0)
            hdr_max_w = max((hdr_ws[i] for i in c_idxs), default=0.0)
            cw = max(sugar_span, ns_max_w, hdr_max_w)
            col_ws.append(cw)
            col_ring_off.append(left_ext + 0.5 * (cw - sugar_span))
        else:
            cw = max((cell_eff_ws[i] for i in c_idxs), default=0.0)
            col_ws.append(cw)
            col_ring_off.append(0.5 * cw)

    eq_force = (equal_size is True)
    if eq_force and col_ws:
        max_cw = max(col_ws)
        for c_i in range(n_cols):
            col_ring_off[c_i] += 0.5 * (max_cw - col_ws[c_i])
            col_ws[c_i] = max_cw

    col_x0s: List[float] = [0.0]
    for c_i in range(n_cols - 1):
        col_x0s.append(col_x0s[-1] + col_ws[c_i] + col_gap)
    grid_x1 = (col_x0s[-1] + col_ws[-1]) if col_ws else 0.0
    grid_cx = 0.5 * grid_x1

    any_pl_in_grid = any(norm_pl)
    cur_y = 0.0
    out_bboxes: List[Tuple[float, float, float, float]] = [(0.0, 0.0, 0.0, 0.0)] * n

    for r_i, idxs in enumerate(rows_idx):
        row_cells = [cells[i] for i in idxs]
        sugar_in_row = [i for i in idxs if cells[i]["sugar_xy"] is not None]
        arrow_ys = {i: _box_primary_arrow_y(boxes[i]) for i in idxs}
        use_arrow_y = bool(align_row_arrows) and sum(1 for v in arrow_ys.values() if v is not None) >= 2
        use_sugar_y = (not use_arrow_y) and len(sugar_in_row) >= 2

        ref_ys: Dict[int, float] = {}
        up_exts: List[float] = []
        dn_exts: List[float] = []
        for i in idxs:
            bb = cells[i]["body_b"]
            fb_i = boxes[i].full_bbox(pad=0.0)
            vis_top_i = min(bb[1], _box_visual_top_left(boxes[i], style, bond_len, label_size)[1])
            vis_bot_i = max(bb[3], fb_i[3])
            if use_arrow_y and arrow_ys[i] is not None:
                ry = float(arrow_ys[i])
            elif use_sugar_y and cells[i]["sugar_xy"] is not None:
                ry = cells[i]["sugar_xy"][1]
            else:
                ry = 0.5 * (bb[1] + bb[3])
            ref_ys[i] = ry
            up_exts.append(ry - vis_top_i)
            dn_exts.append(vis_bot_i - ry)

        row_up = max(up_exts, default=0.0)
        row_dn = max(dn_exts, default=0.0)
        row_has_pl = any(norm_pl[i] is not None for i in idxs)
        row_pl_sz = max((norm_pl[i][2] for i in idxs if norm_pl[i] is not None), default=label_size)
        pl_gap_g = max(0.55 * bond_len, 0.95 * row_pl_sz)
        pl_headroom_g = (pl_gap_g + 0.85 * row_pl_sz) if row_has_pl else 0.0
        row_cy = cur_y + pl_headroom_g + row_up
        row_mol_bottom = row_cy + row_dn

        is_centered_last = do_center_last and (r_i == n_rows - 1)
        if is_centered_last:
            row_item_ws = [
                max(col_ws) if eq_force else cell_eff_ws[i]
                for i in idxs
            ]
            last_total_w = sum(row_item_ws) + max(0, len(idxs) - 1) * col_gap
            slot_x = grid_cx - 0.5 * last_total_w
            for i, sw in zip(idxs, row_item_ws):
                c = cells[i]
                cell_w = c["full_x1"] - c["full_x0"]
                dx = (slot_x + 0.5 * (sw - cell_w)) - c["full_x0"]
                dy = row_cy - ref_ys[i]
                c["box"].translate(dx, dy)
                slot_x += sw + col_gap
        else:
            for c_pos, i in enumerate(idxs):
                c = cells[i]
                if c["sugar_xy"] is not None:
                    dx = (col_x0s[c_pos] + col_ring_off[c_pos]) - c["sugar_xy"][0]
                elif any_pl_in_grid:
                    # Flush-left multi-panel reaction/sub-scene blocks align cleanly beneath panel_header
                    dx = col_x0s[c_pos] - c["full_x0"]
                else:
                    dx = (col_x0s[c_pos] + 0.5 * col_ws[c_pos]) - 0.5 * (c["full_x0"] + c["full_x1"])
                dy = row_cy - ref_ys[i]
                c["box"].translate(dx, dy)

        _unify_row_captions_in_cells(row_cells, label_size=label_size, row_mol_bottom=row_mol_bottom)

        if row_has_pl:
            row_vis_top = min(_box_visual_top_left(boxes[i], style, bond_len, label_size)[1] for i in idxs)
            y_pl_row = row_vis_top - pl_gap_g
            for c_pos, i in enumerate(idxs):
                pl_spec = norm_pl[i]
                if pl_spec is not None:
                    pl_txt, pl_face, pl_sz, pl_col = pl_spec
                    vx0_i, _ = _box_visual_top_left(boxes[i], style, bond_len, label_size)
                    x_pl_i = col_x0s[c_pos] if (not is_centered_last and cells[i]["sugar_xy"] is None) else vx0_i
                    _attach_panel_label_caption(
                        boxes[i],
                        pl_txt,
                        style,
                        bond_len,
                        label_size,
                        x_override=x_pl_i,
                        y_override=y_pl_row,
                        face=pl_face,
                        size=pl_sz,
                        color_idx=pl_col,
                    )

        row_bot = row_mol_bottom
        for i in idxs:
            fb = boxes[i].full_bbox(pad=0.0)
            out_bboxes[i] = fb
            row_bot = max(row_bot, fb[3])
        cur_y = row_bot + row_gap

    return out_bboxes


def _child_has_panel_label(blk: Dict[str, Any], bx: Box) -> bool:
    """Return True if a vertical composite child carries a panel label/title/header."""
    for k in ("panel_header", "panel_label", "label", "title"):
        if blk.get(k):
            return True
    card = blk.get("card")
    if isinstance(card, dict) and (card.get("header") or card.get("capsule_title")):
        return True
    sc_blk = _subblock_scene_dict(blk)
    if isinstance(sc_blk, dict):
        for k in ("panel_header", "panel_label", "label", "title", "banner_title", "top_banner", "slide_header"):
            if sc_blk.get(k):
                return True
        for t in (sc_blk.get("titles") or ()):
            if t and _PANEL_LABEL_RE.match(str(t)):
                return True
        for it in (sc_blk.get("items") or ()):
            if isinstance(it, dict) and it.get("text") and _PANEL_LABEL_RE.match(str(it["text"])):
                return True
    for cap in bx.scene.captions:
        txt = str(cap.get("text", ""))
        if txt and _PANEL_LABEL_RE.match(txt):
            return True
    return False


def assemble_scene(
    irs: List[ChemIR],
    intent: Optional[DisplayIntent] = None,
    bundle: Optional[PackBundle] = None,
) -> AssembledScene:
    """Arrange single molecules, reaction schemes, optimization tables, cycles, grids, or nested scenes."""
    return _assemble_scene_impl(irs, intent=intent, bundle=bundle, flatten_affiliated=True, target_row_w=None)


def _assemble_scene_impl(
    irs: List[ChemIR],
    intent: Optional[DisplayIntent] = None,
    bundle: Optional[PackBundle] = None,
    *,
    flatten_affiliated: bool = True,
    target_row_w: Optional[float] = None,
    _align_ctx: Optional[Dict[str, Any]] = None,
    _pose_ctx: Optional[Dict[str, Any]] = None,
) -> AssembledScene:
    if intent is None:
        intent = DisplayIntent()
    if bundle is None:
        bundle = load_packs()
    style = dict(bundle.styles.get(intent.style_pack, bundle.styles["standard_acs"]))
    if isinstance(style.get("colors"), dict):
        style["colors"] = dict(style["colors"])
    if isinstance(style.get("color_indices"), dict):
        style["color_indices"] = dict(style["color_indices"])
    _apply_style_overrides(style, getattr(intent, "style_overrides", None))
    c_dict_init, c_idx_init = ensure_builtin_colors(style)
    style["colors"] = c_dict_init
    style["color_indices"] = c_idx_init
    bond_len = float(style["bond_length"])
    label_size = float(style["label_size"])

    scene_spec = normalize_and_validate_scene(intent.scene)
    if "kind" not in scene_spec and ("children" in scene_spec or "blocks" in scene_spec or "layout" in scene_spec):
        scene_spec["kind"] = "composite"
    kind = str(scene_spec.get("kind", "single")).lower()
    per_mol_intents = list(scene_spec.get("per_molecule_intents", []))
    suppress_decor = _resolve_suppress_decorations(scene_spec, style)
    panel_label_style = _resolve_panel_label_style(scene_spec, style)
    all_annotations: List[Dict[str, Any]] = list(intent.annotations or []) + list(scene_spec.get("annotations") or [])

    scaffold_registry = default_scaffold_registry()
    pose_api = _load_pose_seed_api()
    shared_seeds_by_id: Dict[str, Any] = (
        _pose_ctx["seeds_by_id"]
        if isinstance(_pose_ctx, dict) and isinstance(_pose_ctx.get("seeds_by_id"), dict)
        else {}
    )
    inherited_upstream_seeds: List[Any] = (
        list(_pose_ctx.get("upstream_seeds") or [])
        if isinstance(_pose_ctx, dict)
        else []
    )

    def _resolve_legend_donor(leg_sp: Dict[str, Any]) -> AssembledMolecule:
        donor_ir: Optional[ChemIR] = None
        nested_donor = leg_sp.get("donor") if leg_sp.get("donor") is not None else leg_sp.get("motif")
        nested_ov: Dict[str, Any] = {}
        if isinstance(nested_donor, dict):
            nested_ov = dict(nested_donor.get("intent") or {}) if isinstance(nested_donor.get("intent"), dict) else {}
            if any(k in nested_donor and nested_donor[k] is not None for k in ("smiles", "sugar_spec", "ir")):
                donor_ir = _resolve_scope_item_ir(nested_donor, prefix="sleg_")
            elif nested_donor.get("mol") is not None:
                mi_l = int(nested_donor["mol"])
                if 0 <= mi_l < len(irs):
                    donor_ir = irs[mi_l]
        elif isinstance(nested_donor, str) and nested_donor.strip():
            donor_ir = _resolve_scope_item_ir(nested_donor, prefix="sleg_")
        elif isinstance(nested_donor, int) and 0 <= nested_donor < len(irs):
            donor_ir = irs[nested_donor]
        if donor_ir is None and any(k in leg_sp and leg_sp[k] is not None for k in ("smiles", "sugar_spec", "ir")):
            donor_ir = _resolve_scope_item_ir(leg_sp, prefix="sleg_")
        elif donor_ir is None and leg_sp.get("mol") is not None:
            mi_l = int(leg_sp["mol"])
            if 0 <= mi_l < len(irs):
                donor_ir = irs[mi_l]
        elif donor_ir is None and leg_sp.get("items"):
            donor_ir = _resolve_scope_item_ir(leg_sp["items"][0], prefix="sleg_")
        elif donor_ir is None and len(irs) >= 1:
            donor_ir = irs[0]
        if donor_ir is None:
            raise ValueError("substituent_legend requires 'smiles', 'sugar_spec', 'ir', 'mol', or 'donor'.")
        leg_ov = {**nested_ov, **(dict(leg_sp.get("intent") or {}) if isinstance(leg_sp.get("intent"), dict) else {})}
        leg_orients = _merge_orientations(
            _merge_orientations(
                leg_ov.get("orientations") or {},
                (nested_donor.get("orientations") if isinstance(nested_donor, dict) else None) or {},
            ),
            leg_sp.get("orientations") or {},
        )
        leg_abbr = {
            **intent.abbreviate,
            **(leg_ov.get("abbreviate") or {}),
            **((nested_donor.get("abbreviate") if isinstance(nested_donor, dict) else None) or {}),
            **(leg_sp.get("abbreviate") or {}),
        }
        leg_intent = _build_display_intent(
            style_pack=str(leg_ov.get("style_pack", intent.style_pack)),
            style_overrides=_merge_style_overrides(getattr(intent, "style_overrides", None), leg_ov.get("style_overrides")),
            abbreviate=leg_abbr,
            balls=[],
            orientations=leg_orients,
            layout_policy=leg_ov.get("layout_policy", intent.layout_policy),
            highlights=list(leg_ov.get("highlights") or []),
            annotations=[],
            face_toward=list(leg_ov.get("face_toward") or []),
            align_core=leg_ov.get("align_core"),
            scene={"kind": "single"},
            style_role=leg_ov.get("style_role"),
            color=leg_ov.get("color"),
            scaffolds=leg_ov.get("scaffolds", getattr(intent, "scaffolds", None)),
            alkyne_dir=leg_ov.get("alkyne_dir", getattr(intent, "alkyne_dir", None)),
        )
        return assemble_molecule(donor_ir, intent=leg_intent, style_override=style, bundle=bundle)

    def _maybe_attach_substituent_legend(sc: AssembledScene) -> None:
        raw_sl = scene_spec.get("substituent_legend")
        raw_leg = scene_spec.get("legend")
        raw_lb = scene_spec.get("legend_box")
        chosen_spec: Optional[Dict[str, Any]] = None
        if isinstance(raw_sl, dict) and _is_sphere_legend_spec(raw_sl, key_name="substituent_legend", scene_kind=kind):
            chosen_spec = raw_sl
        elif _is_sphere_legend_spec(raw_leg, key_name="legend", scene_kind=kind):
            chosen_spec = raw_leg
        elif _is_sphere_legend_spec(raw_lb, key_name="legend_box", scene_kind=kind):
            chosen_spec = raw_lb
        if chosen_spec is None:
            return
        leg_sc = _build_substituent_legend_box(
            chosen_spec,
            style=style,
            bond_len=bond_len,
            label_size=label_size,
            scene_cls=AssembledScene,
            resolve_donor_fn=_resolve_legend_donor,
        )
        _attach_substituent_legend_to_scene(
            sc,
            leg_sc,
            position=str(chosen_spec.get("position", "top_right")),
            style=style,
            bond_len=bond_len,
            label_size=label_size,
        )

    def _assemble_subblock(
        bdict: Dict[str, Any],
        *,
        row_target_w: Optional[float] = None,
        fur_offset: int = 0,
        pyr_offset: int = 0,
        align_ctx: Optional[Dict[str, Any]] = None,
        upstream_seeds: Optional[List[Any]] = None,
    ) -> Tuple[AssembledScene, int, int]:
        if "children" in bdict and "scene" not in bdict:
            s_sc = dict(bdict)
        else:
            s_sc = dict(bdict.get("scene", {"kind": "single"}))
        for inherit_k in (
            "suppress_decorations",
            "panel_label_style",
            "boxed_nodes",
            "cycle_box_nodes",
            "show_center_title",
            "inherit_pose",
        ):
            if bdict.get(inherit_k) is not None and inherit_k not in s_sc:
                s_sc[inherit_k] = bdict[inherit_k]
            elif scene_spec.get(inherit_k) is not None and inherit_k not in s_sc:
                s_sc[inherit_k] = scene_spec[inherit_k]
        for blk_only_k in ("citation", "yield_note", "product_note", "align_columns", "align_row_arrows"):
            if bdict.get(blk_only_k) is not None and blk_only_k not in s_sc:
                s_sc[blk_only_k] = bdict[blk_only_k]
        has_mol_idxs_key = "mol_indices" in bdict
        m_idxs = [int(i) for i in bdict.get("mol_indices", []) if 0 <= int(i) < len(irs)]
        sub_kind = str(s_sc.get("kind", "")).lower()
        parent_yns = list(scene_spec.get("yield_notes") or [])
        is_text_blk = sub_kind in ZERO_MOLECULE_SCENE_KINDS and not m_idxs
        if is_text_blk:
            s_irs: List[ChemIR] = [] if sub_kind in ("text_card", "generic_haworth", "canvas") else list(irs)
            orig_indices: List[int] = []
            s_pmis: List[Dict[str, Any]] = []
            s_yns: List[str] = []
        elif m_idxs:
            s_irs = [irs[i] for i in m_idxs]
            orig_indices = m_idxs
            s_pmis = [per_mol_intents[i] if i < len(per_mol_intents) else {} for i in m_idxs]
            s_yns = [str(parent_yns[i]) if i < len(parent_yns) and parent_yns[i] is not None else "" for i in m_idxs]
        else:
            s_irs = list(irs)
            orig_indices = list(range(len(irs)))
            s_pmis = list(per_mol_intents)
            s_yns = [str(y) if y is not None else "" for y in parent_yns]
        if s_pmis and "per_molecule_intents" not in s_sc:
            s_sc["per_molecule_intents"] = s_pmis
        if any(s_yns) and "yield_notes" not in s_sc:
            s_sc["yield_notes"] = s_yns

        sliced_orients, next_fur, next_pyr = _slice_orientations_for_subset(
            intent.orientations,
            s_irs if sub_kind != "substituent_legend" else [],
            orig_indices,
            fur_offset,
            pyr_offset,
            scaffold_registry,
        )
        sub_orients = _merge_orientations(sliced_orients, bdict.get("orientations") or {})

        sub_anns = list(bdict.get("annotations", []))
        for ann in all_annotations:
            if ann.get("kind") != "markush_pg":
                continue
            mi_ann = int(ann.get("mol", 0))
            if m_idxs:
                if mi_ann in m_idxs:
                    remapped = {**ann, "mol": m_idxs.index(mi_ann)}
                    if remapped not in sub_anns:
                        sub_anns.append(remapped)
            elif not has_mol_idxs_key:
                if ann not in sub_anns:
                    sub_anns.append(dict(ann))

        blk_ov = _extract_item_style_overrides(bdict, allow_direct_color=not is_text_blk)
        blk_spheres_raw = bdict.get("substituent_spheres", blk_ov.get("substituent_spheres"))
        if blk_spheres_raw is not None:
            blk_spheres = [blk_spheres_raw] if isinstance(blk_spheres_raw, dict) else list(blk_spheres_raw)
        else:
            blk_spheres = list(getattr(intent, "substituent_spheres", []) or [])
        b_in = _build_display_intent(
            style_pack=str(blk_ov.get("style_pack", intent.style_pack)),
            style_overrides=_merge_style_overrides(getattr(intent, "style_overrides", None), blk_ov.get("style_overrides")),
            abbreviate={**intent.abbreviate, **blk_ov.get("abbreviate", {})},
            balls=list(bdict.get("balls", blk_ov.get("balls", intent.balls if not s_pmis else []))),
            orientations=_merge_orientations(sub_orients, blk_ov.get("orientations", {})),
            layout_policy=blk_ov.get("layout_policy", intent.layout_policy),
            highlights=list(intent.highlights) + list(bdict.get("highlights", [])) + list(blk_ov.get("highlights", [])),
            annotations=sub_anns,
            face_toward=_clone_face_toward(bdict.get("face_toward", blk_ov.get("face_toward", intent.face_toward))),
            align_core=blk_ov.get("align_core", intent.align_core),
            scene=s_sc,
            style_role=blk_ov.get("style_role", getattr(intent, "style_role", None)),
            color=blk_ov.get("color", getattr(intent, "color", None)),
            substituent_spheres=blk_spheres,
            markush_protect=blk_ov.get("markush_protect", getattr(intent, "markush_protect", None)),
            bracketed=blk_ov.get("bracketed", getattr(intent, "bracketed", None)),
            bracket=blk_ov.get("bracket", getattr(intent, "bracket", None)),
            bracket_charge=blk_ov.get("bracket_charge", getattr(intent, "bracket_charge", None)),
            bracket_style=blk_ov.get("bracket_style", getattr(intent, "bracket_style", None)),
            oxocarbenium_conformer=blk_ov.get("oxocarbenium_conformer", getattr(intent, "oxocarbenium_conformer", None)),
            conformer=blk_ov.get("conformer", getattr(intent, "conformer", None)),
            scaffolds=blk_ov.get("scaffolds", getattr(intent, "scaffolds", None)),
            alkyne_dir=blk_ov.get("alkyne_dir", getattr(intent, "alkyne_dir", None)),
            transform=blk_ov.get("transform", getattr(intent, "transform", None)),
            fold_hint=blk_ov.get("fold_hint", getattr(intent, "fold_hint", None)),
            highlight_atoms=blk_ov.get("highlight_atoms", getattr(intent, "highlight_atoms", None)),
            highlight_rings=blk_ov.get("highlight_rings", getattr(intent, "highlight_rings", None)),
            hero_bond=blk_ov.get("hero_bond", getattr(intent, "hero_bond", None)),
            inherit_pose=blk_ov.get("inherit_pose", getattr(intent, "inherit_pose", None)),
            flip_label=blk_ov.get("flip_label", getattr(intent, "flip_label", None)),
            explicit_heteroatom_me=blk_ov.get("explicit_heteroatom_me", getattr(intent, "explicit_heteroatom_me", None)),
            explicit_methyl=blk_ov.get("explicit_methyl", getattr(intent, "explicit_methyl", None)),
            terminal_carbons=blk_ov.get("terminal_carbons", getattr(intent, "terminal_carbons", None)),
            label_bond_compensation=blk_ov.get("label_bond_compensation", getattr(intent, "label_bond_compensation", None)),
            abbreviate_exclude=blk_ov.get("abbreviate_exclude", getattr(intent, "abbreviate_exclude", None)),
            bond_styles=blk_ov.get("bond_styles", getattr(intent, "bond_styles", None)),
            wavy_anomeric=blk_ov.get("wavy_anomeric", getattr(intent, "wavy_anomeric", None)),
            edits=blk_ov.get("edits", getattr(intent, "edits", None)),
            pose_seed=(
                blk_ov.get("_pose_seed")
                if blk_ov.get("_pose_seed") is not None
                else blk_ov.get("pose_seed", getattr(intent, "_pose_seed", getattr(intent, "pose_seed", None)))
            ),
            cloned_from_id=(
                blk_ov.get("_cloned_from_id")
                if blk_ov.get("_cloned_from_id") is not None
                else blk_ov.get(
                    "cloned_from_id",
                    blk_ov.get("clone", getattr(intent, "_cloned_from_id", getattr(intent, "cloned_from_id", None))),
                )
            ),
        )
        sub_pose_ctx: Dict[str, Any] = {"seeds_by_id": shared_seeds_by_id}
        if upstream_seeds:
            sub_pose_ctx["upstream_seeds"] = list(upstream_seeds)
        sc_res = _assemble_scene_impl(
            s_irs,
            intent=b_in,
            bundle=bundle,
            flatten_affiliated=False,
            target_row_w=row_target_w,
            _align_ctx=align_ctx,
            _pose_ctx=sub_pose_ctx,
        )
        return sc_res, next_fur, next_pyr

    def _apply_scene_decorations(sc: AssembledScene, *, allow_card: bool = True) -> None:
        if suppress_decor:
            return
        if allow_card and scene_spec.get("card"):
            _wrap_card_around_scene(sc, scene_spec["card"], style, bond_len, label_size)
        _apply_slide_header(sc, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(sc, scene_spec.get("slide_frame"), style, bond_len, label_size)

    def _finalize_scene(sc: AssembledScene, *, default_tight: Optional[bool] = None) -> AssembledScene:
        tight_fallback = default_tight if default_tight is not None else style.get("tight_canvas", False)
        sc.meta["tight_canvas"] = bool(scene_spec.get("tight_canvas", tight_fallback))
        sc.meta["canvas_pad_pt"] = float(scene_spec.get("canvas_pad_pt", style.get("canvas_pad_pt", 14.0)))
        sc.meta["has_slide_frame"] = bool(scene_spec.get("slide_frame")) and not suppress_decor
        if flatten_affiliated:
            _flatten_affiliated_molecules(sc)
            for cap in sc.captions:
                cap.pop("_caption_role", None)
        return sc

    if kind == "canvas":
        canvas_blocks = list(scene_spec.get("blocks", []))
        canvas_boxes: List[Box] = []
        canvas_bboxes: List[Tuple[float, float, float, float]] = []
        canvas_item_registry: Dict[str, Tuple[ChemIR, Dict[str, Any]]] = {}
        cur_fur_c, cur_pyr_c = 0, 0
        for idx_cb, blk in enumerate(canvas_blocks):
            blk_title = blk.get("title")
            blk_sub = blk.get("subtitle")
            blk_yld = blk.get("yield")
            sub_txt = ""
            if blk_sub is not None and str(blk_sub) and blk_yld is not None and str(blk_yld):
                sub_txt = f"{blk_sub} ({blk_yld})"
            elif blk_sub is not None and str(blk_sub):
                sub_txt = str(blk_sub)
            elif blk_yld is not None and str(blk_yld):
                sub_txt = str(blk_yld)

            has_inline_mol = any(
                blk.get(k) is not None for k in ("smiles", "sugar_spec", "ir", "generic_haworth", "clone")
            )
            if has_inline_mol:
                if blk.get("clone") is not None and not any(blk.get(k) is not None for k in ("smiles", "sugar_spec", "ir", "generic_haworth")):
                    src_cid = str(blk["clone"]).strip()
                    if src_cid not in canvas_item_registry:
                        raise ValueError(
                            f"Unknown canvas clone source id {src_cid!r}; must match an earlier canvas block's 'id'."
                        )
                    from .pose_seed import apply_clone_edits as _apply_clone_edits
                    src_ir_c, src_spec_c = canvas_item_registry[src_cid]
                    src_seed_c = shared_seeds_by_id.get(src_cid) if blk.get("inherit_pose") is not False else None
                    ir_cb, _ = _apply_clone_edits(src_ir_c, src_spec_c, blk.get("edits") or [], source_seed=src_seed_c)
                else:
                    ir_cb = _resolve_scope_item_ir(blk, prefix=f"cv{idx_cb}_")
                if blk.get("id") is not None:
                    cid_str = str(blk["id"]).strip()
                    if cid_str:
                        ir_cb.provenance["id"] = cid_str
                        canvas_item_registry[cid_str] = (ir_cb, dict(blk))
                sub_sc_cb = dict(blk.get("scene")) if isinstance(blk.get("scene"), dict) else {"kind": "single"}
                if blk.get("titles") and "titles" not in sub_sc_cb:
                    sub_sc_cb["titles"] = list(blk["titles"])
                elif blk_title is not None and str(blk_title) and not sub_sc_cb.get("titles"):
                    sub_sc_cb["titles"] = [str(blk_title)]
                if blk.get("subtitles") and "subtitles" not in sub_sc_cb:
                    sub_sc_cb["subtitles"] = list(blk["subtitles"])
                elif sub_txt and not sub_sc_cb.get("subtitles"):
                    sub_sc_cb["subtitles"] = [sub_txt]
                blk_ov_c = _extract_item_style_overrides(blk, allow_direct_color=True)
                sp_cb_raw = blk.get("substituent_spheres", blk_ov_c.get("substituent_spheres"))
                sp_cb = ([sp_cb_raw] if isinstance(sp_cb_raw, dict) else list(sp_cb_raw)) if sp_cb_raw is not None else list(getattr(intent, "substituent_spheres", []) or [])
                cb_in = _build_display_intent(
                    style_pack=str(blk_ov_c.get("style_pack", intent.style_pack)),
                    style_overrides=_merge_style_overrides(getattr(intent, "style_overrides", None), blk_ov_c.get("style_overrides")),
                    abbreviate={**intent.abbreviate, **blk_ov_c.get("abbreviate", {})},
                    balls=list(blk.get("balls", blk_ov_c.get("balls", intent.balls))),
                    orientations=_merge_orientations(blk.get("orientations") or {}, blk_ov_c.get("orientations") or {}),
                    layout_policy=blk_ov_c.get("layout_policy", intent.layout_policy),
                    highlights=list(intent.highlights) + list(blk.get("highlights", [])) + list(blk_ov_c.get("highlights", [])),
                    annotations=list(blk.get("annotations", [])),
                    face_toward=_clone_face_toward(blk.get("face_toward", blk_ov_c.get("face_toward", intent.face_toward))),
                    align_core=blk_ov_c.get("align_core", intent.align_core),
                    scene=sub_sc_cb,
                    style_role=blk_ov_c.get("style_role", getattr(intent, "style_role", None)),
                    color=blk_ov_c.get("color", getattr(intent, "color", None)),
                    substituent_spheres=sp_cb,
                    markush_protect=blk_ov_c.get("markush_protect", getattr(intent, "markush_protect", None)),
                    bracketed=blk_ov_c.get("bracketed", getattr(intent, "bracketed", None)),
                    bracket=blk_ov_c.get("bracket", getattr(intent, "bracket", None)),
                    bracket_charge=blk_ov_c.get("bracket_charge", getattr(intent, "bracket_charge", None)),
                    bracket_style=blk_ov_c.get("bracket_style", getattr(intent, "bracket_style", None)),
                    oxocarbenium_conformer=blk_ov_c.get("oxocarbenium_conformer", getattr(intent, "oxocarbenium_conformer", None)),
                    conformer=blk_ov_c.get("conformer", getattr(intent, "conformer", None)),
                    scaffolds=blk_ov_c.get("scaffolds", getattr(intent, "scaffolds", None)),
                    alkyne_dir=blk_ov_c.get("alkyne_dir", getattr(intent, "alkyne_dir", None)),
                    transform=blk_ov_c.get("transform", getattr(intent, "transform", None)),
                    fold_hint=blk_ov_c.get("fold_hint", getattr(intent, "fold_hint", None)),
                    highlight_atoms=blk_ov_c.get("highlight_atoms", getattr(intent, "highlight_atoms", None)),
                    highlight_rings=blk_ov_c.get("highlight_rings", getattr(intent, "highlight_rings", None)),
                    hero_bond=blk_ov_c.get("hero_bond", getattr(intent, "hero_bond", None)),
                    inherit_pose=blk_ov_c.get("inherit_pose", getattr(intent, "inherit_pose", None)),
                    flip_label=blk_ov_c.get("flip_label", getattr(intent, "flip_label", None)),
                    explicit_heteroatom_me=blk_ov_c.get("explicit_heteroatom_me", getattr(intent, "explicit_heteroatom_me", None)),
                    explicit_methyl=blk_ov_c.get("explicit_methyl", getattr(intent, "explicit_methyl", None)),
                    terminal_carbons=blk_ov_c.get("terminal_carbons", getattr(intent, "terminal_carbons", None)),
                    label_bond_compensation=blk_ov_c.get("label_bond_compensation", getattr(intent, "label_bond_compensation", None)),
                    abbreviate_exclude=blk_ov_c.get("abbreviate_exclude", getattr(intent, "abbreviate_exclude", None)),
                    bond_styles=blk_ov_c.get("bond_styles", getattr(intent, "bond_styles", None)),
                    wavy_anomeric=blk_ov_c.get("wavy_anomeric", getattr(intent, "wavy_anomeric", None)),
                    edits=blk_ov_c.get("edits", getattr(intent, "edits", None)),
                    pose_seed=(
                        blk_ov_c.get("_pose_seed")
                        if blk_ov_c.get("_pose_seed") is not None
                        else blk_ov_c.get("pose_seed", getattr(intent, "_pose_seed", getattr(intent, "pose_seed", None)))
                    ),
                    cloned_from_id=(
                        blk_ov_c.get("_cloned_from_id")
                        if blk_ov_c.get("_cloned_from_id") is not None
                        else blk_ov_c.get(
                            "cloned_from_id",
                            blk_ov_c.get("clone", getattr(intent, "_cloned_from_id", getattr(intent, "cloned_from_id", None))),
                        )
                    ),
                )
                sc_cb = _assemble_scene_impl(
                    [ir_cb],
                    intent=cb_in,
                    bundle=bundle,
                    flatten_affiliated=False,
                    _pose_ctx={"seeds_by_id": shared_seeds_by_id},
                )
            elif blk.get("text") is not None and blk.get("mol") is None and not blk.get("mol_indices") and not blk.get("scene"):
                t_sz_cb = float(blk.get("size", label_size))
                t_fc_cb = int(blk.get("face", 0))
                t_col_cb = _resolve_color_idx(blk.get("color", "fg"), style, default=3)
                sc_cb = AssembledScene(
                    style=style,
                    captions=[{
                        "text": str(blk["text"]),
                        "x": 0.0,
                        "y": 0.0,
                        "justification": "Center",
                        "color_idx": t_col_cb,
                        "face": t_fc_cb,
                        "size": t_sz_cb,
                    }],
                )
            else:
                b_copy = {
                    k: v for k, v in blk.items()
                    if k not in ("x_bl", "y_bl", "anchor", "mol", "subtitle", "yield", "titles", "subtitles")
                }
                if blk.get("mol") is not None and "mol_indices" not in b_copy:
                    b_copy["mol_indices"] = [int(blk["mol"])]
                if "children" not in b_copy:
                    sub_sc_b = dict(b_copy.get("scene") or {"kind": "single"})
                    if blk.get("titles") and "titles" not in sub_sc_b:
                        sub_sc_b["titles"] = list(blk["titles"])
                    elif blk_title is not None and str(blk_title) and not sub_sc_b.get("titles"):
                        sub_sc_b["titles"] = [str(blk_title)]
                    if blk.get("subtitles") and "subtitles" not in sub_sc_b:
                        sub_sc_b["subtitles"] = list(blk["subtitles"])
                    elif sub_txt and not sub_sc_b.get("subtitles"):
                        sub_sc_b["subtitles"] = [sub_txt]
                    b_copy["scene"] = sub_sc_b
                sc_cb, cur_fur_c, cur_pyr_c = _assemble_subblock(b_copy, fur_offset=cur_fur_c, pyr_offset=cur_pyr_c)

            if blk.get("card") and not _is_block_suppress_decorations(blk, suppress_decor, style):
                _wrap_card_around_scene(sc_cb, blk["card"], style, bond_len, label_size)

            bx_cb = Box(sc_cb, style, meta=blk)
            sb_cb = bx_cb.full_bbox(pad=0.0)
            tx_cb = float(blk.get("x_bl", 0.0)) * bond_len
            ty_cb = float(blk.get("y_bl", 0.0)) * bond_len
            anc_cb = str(blk.get("anchor", "center") or "center").strip().lower().replace("-", "_")
            if anc_cb == "top_left":
                bx_cb.translate(tx_cb - sb_cb[0], ty_cb - sb_cb[1])
            else:
                bx_cb.translate(tx_cb - 0.5 * (sb_cb[0] + sb_cb[2]), ty_cb - 0.5 * (sb_cb[1] + sb_cb[3]))
            canvas_boxes.append(bx_cb)
            canvas_bboxes.append(bx_cb.full_bbox(pad=0.0))

        cv_align_rules = list(scene_spec.get("align_rules") or []) + list(scene_spec.get("align_groups") or [])
        cv_dist_rules = list(scene_spec.get("distribute_rules") or []) + list(scene_spec.get("distribute_groups") or [])
        if canvas_boxes and (cv_align_rules or cv_dist_rules):
            _apply_canvas_align_and_distribute(canvas_boxes, cv_align_rules, cv_dist_rules, style)
            canvas_bboxes = [bx.full_bbox(pad=0.0) for bx in canvas_boxes]

        canvas_id_map = _build_block_id_map(canvas_boxes)
        merged_cv = merge_boxes(canvas_boxes, style) if canvas_boxes else AssembledScene(style=style)

        for carr in scene_spec.get("arrows") or []:
            p0_cv: Optional[Tuple[float, float]] = None
            p1_cv: Optional[Tuple[float, float]] = None
            raw_from_bl = carr.get("from_bl") if carr.get("from_bl") is not None else carr.get("p1_bl")
            raw_to_bl = carr.get("to_bl") if carr.get("to_bl") is not None else carr.get("p2_bl")
            if isinstance(raw_from_bl, (list, tuple)) and len(raw_from_bl) >= 2:
                p0_cv = (float(raw_from_bl[0]) * bond_len, float(raw_from_bl[1]) * bond_len)
            elif "x0_bl" in carr or "y0_bl" in carr:
                p0_cv = (float(carr.get("x0_bl", 0.0)) * bond_len, float(carr.get("y0_bl", 0.0)) * bond_len)
            if isinstance(raw_to_bl, (list, tuple)) and len(raw_to_bl) >= 2:
                p1_cv = (float(raw_to_bl[0]) * bond_len, float(raw_to_bl[1]) * bond_len)
            elif "x1_bl" in carr or "y1_bl" in carr:
                p1_cv = (float(carr.get("x1_bl", 0.0)) * bond_len, float(carr.get("y1_bl", 0.0)) * bond_len)

            if p0_cv is None or p1_cv is None:
                fi_raw_c = carr.get("from_block", carr.get("from"))
                ti_raw_c = carr.get("to_block", carr.get("to"))
                fi_c = _resolve_single_block_ref(fi_raw_c, canvas_boxes, canvas_id_map)
                ti_c = _resolve_single_block_ref(ti_raw_c, canvas_boxes, canvas_id_map)
                if fi_c is not None and ti_c is not None:
                    bf_c, bt_c = canvas_bboxes[fi_c], canvas_bboxes[ti_c]
                    cf_c = (0.5 * (bf_c[0] + bf_c[2]), 0.5 * (bf_c[1] + bf_c[3]))
                    ct_c = (0.5 * (bt_c[0] + bt_c[2]), 0.5 * (bt_c[1] + bt_c[3]))
                    pad_a = 0.30 * bond_len
                    if abs(ct_c[0] - cf_c[0]) >= abs(ct_c[1] - cf_c[1]):
                        ym_c = 0.5 * (cf_c[1] + ct_c[1])
                        if ct_c[0] >= cf_c[0]:
                            p0_cv = p0_cv or (bf_c[2] + pad_a, ym_c)
                            p1_cv = p1_cv or (bt_c[0] - pad_a, ym_c)
                        else:
                            p0_cv = p0_cv or (bf_c[0] - pad_a, ym_c)
                            p1_cv = p1_cv or (bt_c[2] + pad_a, ym_c)
                    else:
                        xm_c = 0.5 * (cf_c[0] + ct_c[0])
                        if ct_c[1] >= cf_c[1]:
                            p0_cv = p0_cv or (xm_c, bf_c[3] + pad_a)
                            p1_cv = p1_cv or (xm_c, bt_c[1] - pad_a)
                        else:
                            p0_cv = p0_cv or (xm_c, bf_c[1] - pad_a)
                            p1_cv = p1_cv or (xm_c, bt_c[3] + pad_a)
                else:
                    if p0_cv is None and fi_c is not None:
                        bf_c = canvas_bboxes[fi_c]
                        p0_cv = (0.5 * (bf_c[0] + bf_c[2]), 0.5 * (bf_c[1] + bf_c[3]))
                    if p1_cv is None and ti_c is not None:
                        bt_c = canvas_bboxes[ti_c]
                        p1_cv = (0.5 * (bt_c[0] + bt_c[2]), 0.5 * (bt_c[1] + bt_c[3]))
            if p0_cv is None or p1_cv is None:
                continue

            curv_c = float(carr.get("curvature", 0.0) or 0.0)
            col_c = _resolve_color_idx(carr.get("color", "fg"), style, default=3)
            lw_c = float(carr.get("line_width", 1.5))
            if abs(curv_c) > 1e-3:
                arr_c_d, apex_c, out_dir_c = _build_curved_arrow_spec(
                    p0_cv,
                    p1_cv,
                    curvature=curv_c,
                    color_idx=col_c,
                    double_headed=bool(carr.get("double_headed", False)),
                    head_type=str(carr.get("head_type", "Full")),
                    line_type="Dashed" if carr.get("dashed") else "",
                    line_width=lw_c,
                    head_size=int(carr.get("head_size", 1000)),
                )
                merged_cv.arrows.append(arr_c_d)
                mid_c = apex_c
                nx_c, ny_c = out_dir_c
            else:
                arrs_cv = _build_reaction_arrow_dicts(carr, p0_cv, p1_cv, style)
                for ad in arrs_cv:
                    if carr.get("dashed"):
                        ad["line_type"] = "Dashed"
                    if carr.get("double_headed"):
                        ad["tail_type"] = ad.get("head_type") or "Full"
                    if carr.get("head_type") is not None:
                        ad["head_type"] = str(carr["head_type"])
                    if carr.get("tail_type") is not None:
                        ad["tail_type"] = str(carr["tail_type"])
                    if carr.get("head_size") is not None:
                        ad["head_size"] = int(carr["head_size"])
                merged_cv.arrows.extend(arrs_cv)
                mid_c = (0.5 * (p0_cv[0] + p1_cv[0]), 0.5 * (p0_cv[1] + p1_cv[1]))
                dx_c, dy_c = p1_cv[0] - p0_cv[0], p1_cv[1] - p0_cv[1]
                ln_c = math.hypot(dx_c, dy_c) or 1.0
                if abs(dx_c) >= abs(dy_c):
                    nx_c, ny_c = 0.0, -1.0
                else:
                    nx_c, ny_c = 1.0, 0.0

            lbl_sz_c = float(carr.get("label_size", max(11.0, label_size - 0.5)))
            top_lbl_c = carr.get("reagent") or carr.get("label")
            bot_lbl_c = carr.get("condition")
            if top_lbl_c:
                just_tc = "Left" if nx_c > 0.5 else ("Right" if nx_c < -0.5 else "Center")
                off_tc = 0.65 * lbl_sz_c if abs(ny_c) >= abs(nx_c) else 0.40 * bond_len
                merged_cv.captions.append({
                    "text": str(top_lbl_c),
                    "x": mid_c[0] + nx_c * off_tc,
                    "y": mid_c[1] + ny_c * off_tc + (0.34 * lbl_sz_c if abs(nx_c) > abs(ny_c) else 0.0),
                    "justification": just_tc,
                    "color_idx": col_c,
                    "size": lbl_sz_c,
                })
            if bot_lbl_c:
                just_bc = "Right" if nx_c > 0.5 else ("Left" if nx_c < -0.5 else "Center")
                off_bc = 1.35 * lbl_sz_c if abs(ny_c) >= abs(nx_c) else 0.40 * bond_len
                merged_cv.captions.append({
                    "text": str(bot_lbl_c),
                    "x": mid_c[0] - nx_c * off_bc,
                    "y": mid_c[1] - ny_c * off_bc + (0.34 * lbl_sz_c if abs(nx_c) > abs(ny_c) else 0.0),
                    "justification": just_bc,
                    "color_idx": 3,
                    "size": lbl_sz_c,
                })

        _apply_annotations(merged_cv, all_annotations, style, bond_len, label_size)
        _maybe_attach_substituent_legend(merged_cv)
        _apply_scene_decorations(merged_cv, allow_card=True)
        return _finalize_scene(merged_cv, default_tight=True)

    if kind == "text_card":
        sc_tc = _build_text_card(scene_spec, style, bond_len, label_size, AssembledScene)
        _apply_annotations(sc_tc, all_annotations, style, bond_len, label_size)
        _apply_scene_decorations(sc_tc, allow_card=False)
        return _finalize_scene(sc_tc)

    if kind == "substituent_legend":
        sc_sl = _build_substituent_legend_box(
            scene_spec,
            style=style,
            bond_len=bond_len,
            label_size=label_size,
            scene_cls=AssembledScene,
            resolve_donor_fn=_resolve_legend_donor,
        )
        _apply_annotations(sc_sl, all_annotations, style, bond_len, label_size)
        _apply_scene_decorations(sc_sl, allow_card=True)
        return _finalize_scene(sc_sl)

    if kind == "generic_haworth":
        gh_nested = scene_spec.get("generic_haworth")
        if isinstance(gh_nested, dict):
            gh_spec = validate_generic_haworth_spec(gh_nested, path="scene.generic_haworth")
        else:
            gh_spec = validate_generic_haworth_spec(
                {
                    k: scene_spec[k]
                    for k in ("variant", "pg_label", "anomeric_group", "anomeric_bond", "counterion", "circled_charge", "color", "title", "subtitle")
                    if k in scene_spec
                },
                path="scene",
            )
        eff_col_gh = scene_spec.get("color", gh_spec.get("color", getattr(intent, "color", None)))
        cidx_gh = _resolve_color_idx(eff_col_gh, style, default=3) if eff_col_gh is not None else None
        gh_mol = _build_generic_haworth_molecule(gh_spec, style=style, color_idx=cidx_gh, tag="scene")
        gh_b_spec = _resolve_bracket_spec(intent)
        if gh_b_spec is not None:
            _apply_molecule_bracket(gh_mol, gh_b_spec, style)
        gh_caps: List[Dict[str, Any]] = []
        b_gh = gh_mol.bbox(pad=0.3 * bond_len)
        vb_gh = _mol_visual_bbox(gh_mol, 0.3 * bond_len, label_size)
        next_y_gh = max(b_gh[3], vb_gh[3]) + 1.0 * label_size
        gh_titles = list(scene_spec.get("titles") or [])
        if not gh_titles and gh_spec.get("title"):
            gh_titles = [str(gh_spec["title"])]
        gh_subs = list(scene_spec.get("subtitles") or [])
        if not gh_subs and gh_spec.get("subtitle"):
            gh_subs = [str(gh_spec["subtitle"])]
        if gh_titles and gh_titles[0]:
            t_txt_gh = str(gh_titles[0])
            gh_caps.append({
                "text": t_txt_gh,
                "x": 0.5 * (b_gh[0] + b_gh[2]),
                "y": next_y_gh,
                "justification": "Center",
                "color_idx": 3,
                "face": 1,
                "_caption_role": "mol_title",
            })
            sp_t_gh = parse_rich_text(t_txt_gh, default_size=label_size, default_face=1, style=style)
            _, th_t_gh = estimate_spans_width_height(sp_t_gh, default_size=label_size)
            next_y_gh += th_t_gh + 0.45 * label_size
        if gh_subs and gh_subs[0]:
            gh_caps.append({
                "text": str(gh_subs[0]),
                "x": 0.5 * (b_gh[0] + b_gh[2]),
                "y": next_y_gh,
                "justification": "Center",
                "color_idx": 3,
                "_caption_role": "mol_subtitle",
            })
        sc_gh = AssembledScene(style=style, molecules=[gh_mol], captions=gh_caps)
        _apply_annotations(sc_gh, all_annotations, style, bond_len, label_size)
        _maybe_attach_substituent_legend(sc_gh)
        _apply_scene_decorations(sc_gh, allow_card=True)
        return _finalize_scene(sc_gh)

    if kind == "divergent":
        stem_spec = dict(scene_spec.get("stem", {}))
        if "stem_mols" in scene_spec and "mol_indices" not in stem_spec:
            stem_spec["mol_indices"] = scene_spec["stem_mols"]
        if not stem_spec and len(irs) >= 1:
            stem_spec = {"mol_indices": [0]}

        div_fur, div_pyr = 0, 0

        def _build_div_block(bdict: Dict[str, Any], *, upstream_seeds: Optional[List[Any]] = None) -> AssembledScene:
            nonlocal div_fur, div_pyr
            sc_sub, div_fur, div_pyr = _assemble_subblock(
                bdict,
                fur_offset=div_fur,
                pyr_offset=div_pyr,
                upstream_seeds=upstream_seeds,
            )
            if bdict.get("card") and not _is_block_suppress_decorations(bdict, suppress_decor, style):
                _wrap_card_around_scene(sc_sub, bdict["card"], style, bond_len, label_size)
            return sc_sub

        align_mode = str(scene_spec.get("align", "bbox_center")).lower()
        stem_box = Box(_build_div_block(stem_spec), style)
        sb_st = stem_box.full_bbox(pad=0.0)
        stem_cy = (
            _mol_ring_center_y(stem_box.scene.molecules[0])
            if align_mode == "ring_center" and stem_box.scene.molecules
            else 0.5 * (sb_st[1] + sb_st[3])
        )
        stem_box.translate(-sb_st[2], -stem_cy)

        stem_pose_seeds: List[Any] = []
        if pose_api is not None and scene_spec.get("inherit_pose") is not False and getattr(intent, "inherit_pose", None) is not False:
            extract_seed_fn = pose_api[0]
            for stm_m in stem_box.scene.molecules:
                if stm_m.ir is not None and not _is_generic_haworth_ir(stm_m.ir):
                    try:
                        stem_pose_seeds.append(extract_seed_fn(stm_m, stm_m.ir))
                    except Exception:
                        pass

        branches_spec = list(scene_spec.get("branches", []))
        br_boxes = [Box(_build_div_block(br, upstream_seeds=stem_pose_seeds or None), style) for br in branches_spec]
        br_gap = float(scene_spec.get("branch_gap_bl", 1.5)) * bond_len
        br_style = str(scene_spec.get("branch_style", "fork")).lower()
        is_ortho_bus = br_style in ("bracket", "y_fork", "orthogonal")

        max_lbl_w = 0.0
        any_no_go = False
        for br in branches_spec:
            arr_sp = {**br, **(br.get("arrow") or {})} if isinstance(br.get("arrow"), dict) else br
            if _is_no_go_conn(arr_sp):
                any_no_go = True
            for k_l in ("reagent", "condition"):
                if arr_sp.get(k_l):
                    sp_l = parse_rich_text(str(arr_sp[k_l]), default_size=label_size, style=style)
                    max_lbl_w = max(max_lbl_w, estimate_spans_width_height(sp_l, label_size)[0])
        arrow_span_x = max(
            float(scene_spec.get("arrow_span_bl", 4.6)) * bond_len + (16.0 if any_no_go else 0.0),
            max_lbl_w + 1.8 * bond_len + (16.0 if any_no_go else 0.0),
        )

        br_boxes_raw = [bx.full_bbox(pad=0.0) for bx in br_boxes]
        br_x_start = arrow_span_x + (1.2 * bond_len if is_ortho_bus else 0.6 * bond_len)
        br_centers_y: List[float] = []
        placed_br_boxes: List[Tuple[float, float, float, float]] = []
        if br_style in ("y_fork", "orthogonal") and len(br_boxes) == 2:
            h0 = br_boxes_raw[0][3] - br_boxes_raw[0][1]
            h1 = br_boxes_raw[1][3] - br_boxes_raw[1][1]
            half_sep = 0.5 * (max(h0, h1) + br_gap)
            for bx, brb, tgt_cy in zip(br_boxes, br_boxes_raw, (-half_sep, +half_sep)):
                cur_cy = (
                    _mol_ring_center_y(bx.scene.molecules[0])
                    if align_mode == "ring_center" and bx.scene.molecules
                    else 0.5 * (brb[1] + brb[3])
                )
                bx.translate(br_x_start - brb[0], tgt_cy - cur_cy)
                nb_b = bx.full_bbox(pad=0.0)
                br_centers_y.append(tgt_cy if (align_mode == "ring_center" and bx.scene.molecules) else 0.5 * (nb_b[1] + nb_b[3]))
                placed_br_boxes.append(nb_b)
        else:
            total_br_h = sum((b[3] - b[1]) for b in br_boxes_raw) + max(0, len(br_boxes) - 1) * br_gap
            cur_by = -0.5 * total_br_h
            for bx, brb in zip(br_boxes, br_boxes_raw):
                bh = brb[3] - brb[1]
                bx.translate(br_x_start - brb[0], cur_by - brb[1])
                nb_b = bx.full_bbox(pad=0.0)
                br_centers_y.append(
                    _mol_ring_center_y(bx.scene.molecules[0])
                    if align_mode == "ring_center" and bx.scene.molecules
                    else 0.5 * (nb_b[1] + nb_b[3])
                )
                placed_br_boxes.append(nb_b)
                cur_by += bh + br_gap

        merged_div = merge_boxes([stem_box, *br_boxes], style)

        hub_x = 0.55 * bond_len
        spine_x = 1.45 * bond_len
        if is_ortho_bus and br_boxes:
            merged_div.dividers.append({"p1": (hub_x, 0.0), "p2": (spine_x, 0.0), "color_idx": 3, "line_width": 1.6})
            merged_div.dividers.append({"p1": (spine_x, min(br_centers_y)), "p2": (spine_x, max(br_centers_y)), "color_idx": 3, "line_width": 1.6})

        for br, cy_b, bb_b in zip(branches_spec, br_centers_y, placed_br_boxes):
            arr_sp = {**br, **(br.get("arrow") or {})} if isinstance(br.get("arrow"), dict) else br
            head_pt = (bb_b[0] - 0.35 * bond_len, cy_b)
            tail_pt = (spine_x, cy_b) if is_ortho_bus else (hub_x, 0.0)
            arrs_b = _build_reaction_arrow_dicts(arr_sp, tail_pt, head_pt, style)
            merged_div.arrows.extend(arrs_b)
            arr_b = arrs_b[0]
            a_style_b = str(arr_sp.get("style", arr_sp.get("arrow_style", "solid"))).lower()
            extra_no_go_b = 7.0 if a_style_b == "no_go" else 0.0
            reag = arr_sp.get("reagent", "")
            cond = arr_sp.get("condition", "")
            mx_a = 0.5 * (tail_pt[0] + head_pt[0])
            my_a = 0.5 * (tail_pt[1] + head_pt[1])
            dx_a = max(1.0, head_pt[0] - tail_pt[0])
            dy_a = head_pt[1] - tail_pt[1]
            slope_a = abs(dy_a) / dx_a
            is_upper_fork = (br_style == "fork" and dy_a < -2.0)
            is_lower_fork = (br_style == "fork" and dy_a > 2.0)
            rw_r, rh_r = 0.0, 0.0
            rx_pos = mx_a
            ry_pos = my_a
            if reag:
                sp_r = parse_rich_text(str(reag), default_size=label_size, style=style)
                rw_r, rh_r = estimate_spans_width_height(sp_r, label_size)
                if is_upper_fork:
                    rx_pos = mx_a - 0.08 * dx_a
                    y_line_r = tail_pt[1] + ((rx_pos - tail_pt[0]) / dx_a) * dy_a
                    ry_pos = y_line_r - slope_a * 0.48 * rw_r - 0.55 * label_size - max(0.0, rh_r - 0.86 * label_size) - extra_no_go_b
                elif is_lower_fork:
                    rx_pos = mx_a - 0.08 * dx_a
                    y_line_r = tail_pt[1] + ((rx_pos - tail_pt[0]) / dx_a) * dy_a
                    ry_pos = y_line_r + slope_a * 0.48 * rw_r + 1.45 * label_size + extra_no_go_b
                else:
                    ry_pos = my_a - 0.70 * label_size - max(0.0, rh_r - 0.86 * label_size) - extra_no_go_b
                merged_div.captions.append({
                    "text": str(reag),
                    "x": rx_pos,
                    "y": ry_pos,
                    "justification": "Center",
                    "color_idx": arr_b["color_idx"],
                    "size": max(11.0, label_size - 0.5),
                })
            if cond:
                sp_c = parse_rich_text(str(cond), default_size=label_size, style=style)
                rw_c, _ = estimate_spans_width_height(sp_c, label_size)
                if is_upper_fork:
                    cx_pos = mx_a + 0.10 * dx_a
                    y_line_c = tail_pt[1] + ((cx_pos - tail_pt[0]) / dx_a) * dy_a
                    cy_pos = y_line_c + slope_a * 0.48 * rw_c + 1.45 * label_size + extra_no_go_b
                elif is_lower_fork:
                    cx_pos = rx_pos if reag else (mx_a - 0.08 * dx_a)
                    y_line_c = tail_pt[1] + ((cx_pos - tail_pt[0]) / dx_a) * dy_a
                    cy_pos = (ry_pos + rh_r + 0.50 * label_size) if reag else (y_line_c + slope_a * 0.48 * rw_c + 1.45 * label_size + extra_no_go_b)
                else:
                    cx_pos = mx_a
                    cy_pos = my_a + 1.55 * label_size + extra_no_go_b
                merged_div.captions.append({
                    "text": str(cond),
                    "x": cx_pos,
                    "y": cy_pos,
                    "justification": "Center",
                    "color_idx": 3,
                    "size": max(11.0, label_size - 0.5),
                })

        _apply_annotations(merged_div, all_annotations, style, bond_len, label_size)
        _maybe_attach_substituent_legend(merged_div)
        _apply_scene_decorations(merged_div, allow_card=True)
        return _finalize_scene(merged_div)

    if kind in ("composite", "row", "col", "grid"):
        blocks = list(scene_spec.get("blocks", scene_spec.get("children", [])))
        if not blocks:
            if len(irs) == 0:
                raise ValueError(f"Scene kind '{kind}' requires non-empty 'items' or 'children'/'blocks'.")
            titles = list(scene_spec.get("titles", []))
            subtitles = list(scene_spec.get("subtitles", []))
            raw_items_blk = list(scene_spec.get("items") or [])
            if raw_items_blk:
                it_titles, it_subs = _extract_nested_captions(raw_items_blk, titles, subtitles)
                blocks = []
                for idx_it, it in enumerate(raw_items_blk):
                    mi = int(it.get("mol", idx_it)) if isinstance(it, dict) else int(it)
                    if not (0 <= mi < len(irs)):
                        continue
                    blk_d: Dict[str, Any] = {
                        "mol_indices": [mi],
                        "scene": {
                            "kind": "single",
                            "titles": [it_titles[idx_it]] if idx_it < len(it_titles) and it_titles[idx_it] else [],
                            "subtitles": [it_subs[idx_it]] if idx_it < len(it_subs) and it_subs[idx_it] else [],
                        },
                    }
                    it_ov = _extract_item_style_overrides(it)
                    if it_ov:
                        blk_d["intent"] = it_ov
                    blocks.append(blk_d)
            else:
                blocks = [
                    {
                        "mol_indices": [i],
                        "scene": {
                            "kind": "single",
                            "titles": [titles[i]] if i < len(titles) and titles[i] else [],
                            "subtitles": [subtitles[i]] if i < len(subtitles) and subtitles[i] else [],
                        },
                    }
                    for i in range(len(irs))
                ]
        if kind in ("row", "col", "grid"):
            comp_layout = kind
            direction = kind
        else:
            comp_layout = str(scene_spec.get("layout", "")).lower()
            direction = str(scene_spec.get("direction", "col")).lower()
            if not comp_layout:
                comp_layout = "grid" if "rows" in scene_spec or "cols" in scene_spec else direction
        gap = float(scene_spec.get("gap_bl", 2.4)) * bond_len
        col_gap = float(scene_spec.get("col_gap_bl", scene_spec.get("gap_bl", 2.0))) * bond_len
        row_gap = float(scene_spec.get("row_gap_bl", scene_spec.get("gap_bl", 2.2))) * bond_len

        # Under suppress_decorations=True (default in thesis_minimal), drop standalone prose commentary /
        # summary callout cards (kind='text_card') when real chemistry panels are present, unless opted in.
        orig_to_kept: Dict[int, int] = {}
        has_non_commentary = any(not _is_commentary_block(b) for b in blocks)
        filtered_blocks: List[Dict[str, Any]] = []
        for orig_idx, blk in enumerate(blocks):
            blk_sup = _is_block_suppress_decorations(blk, suppress_decor, style)
            if blk_sup and has_non_commentary and _is_commentary_block(blk):
                continue
            orig_to_kept[orig_idx] = len(filtered_blocks)
            filtered_blocks.append(blk)
        blocks = filtered_blocks

        blk_suppress_flags: List[bool] = [
            _is_block_suppress_decorations(blk, suppress_decor, style) for blk in blocks
        ]
        fg_cidx_comp = _resolve_color_idx("fg", style, default=3)
        blk_panel_labels: List[Optional[Tuple[str, int, float, int]]] = []
        for blk, blk_sup in zip(blocks, blk_suppress_flags):
            raw_ph = _extract_block_panel_header(blk)
            if raw_ph is not None:
                fmt_ph = _format_panel_header(raw_ph, style, label_size)
                blk_panel_labels.append(fmt_ph)
                continue
            raw_pl = _extract_block_panel_label(blk, suppress_card=blk_sup)
            if raw_pl:
                eff_pl_style = _resolve_panel_label_style(scene_spec, style, blk=blk)
                fmt_pl = _format_panel_label(raw_pl, eff_pl_style)
                blk_panel_labels.append((fmt_pl, 1, label_size, fg_cidx_comp) if fmt_pl else None)
            else:
                blk_panel_labels.append(None)

        def _attach_pl_spec(
            bx_t: Box,
            pl_spec: Tuple[str, int, float, int],
            *,
            x_override: Optional[float] = None,
            y_override: Optional[float] = None,
        ) -> Dict[str, Any]:
            pl_txt, pl_face, pl_sz, pl_col = pl_spec
            return _attach_panel_label_caption(
                bx_t,
                pl_txt,
                style,
                bond_len,
                label_size,
                x_override=x_override,
                y_override=y_override,
                face=pl_face,
                size=pl_sz,
                color_idx=pl_col,
            )

        def _blk_has_active_card(blk: Dict[str, Any], blk_sup: bool) -> bool:
            return (not blk_sup) and _is_card_block(blk)

        def _blk_has_active_nested_card_row(blk: Dict[str, Any], blk_sup: bool) -> bool:
            return (not blk_sup) and _is_nested_row_of_cards(blk)

        is_align_cols = (comp_layout not in ("grid", "row")) and bool(scene_spec.get("align_columns", False))
        pass1_ctx = {"defer_citation": True, "no_auto_wrap": True} if is_align_cols else None

        raw_boxes: List[Box] = []
        blk_offsets: List[Tuple[int, int]] = []
        cur_fur, cur_pyr = 0, 0
        for blk in blocks:
            blk_offsets.append((cur_fur, cur_pyr))
            sc_blk, cur_fur, cur_pyr = _assemble_subblock(
                blk,
                fur_offset=cur_fur,
                pyr_offset=cur_pyr,
                align_ctx=pass1_ctx,
            )
            raw_boxes.append(Box(sc_blk, style, meta=blk))
        block_bboxes: List[Tuple[float, float, float, float]] = []

        if raw_boxes and comp_layout == "grid":
            n_cols_g = max(1, int(scene_spec.get("cols", 2)))
            center_last_g = bool(scene_spec.get("center_last_row", True))
            align_row_arrows_g = (
                bool(scene_spec["align_row_arrows"])
                if scene_spec.get("align_row_arrows") is not None
                else True
            )
            has_grid_cards = any(_blk_has_active_card(blk, bsup) for blk, bsup in zip(blocks, blk_suppress_flags))
            if not has_grid_cards:
                block_bboxes = _layout_unframed_grid(
                    raw_boxes,
                    cols=n_cols_g,
                    col_gap=col_gap,
                    row_gap=row_gap,
                    equal_size=scene_spec.get("equal_size", None),
                    center_last_row=center_last_g,
                    style=style,
                    bond_len=bond_len,
                    label_size=label_size,
                    scaffold_registry=scaffold_registry,
                    panel_labels=blk_panel_labels if any(blk_panel_labels) else None,
                    align_row_arrows=align_row_arrows_g,
                )
            else:
                eff_row_gap_g = max(row_gap, max(0.55 * bond_len, 0.95 * label_size) + 1.35 * label_size) if any(blk_panel_labels) else row_gap
                block_bboxes = layout_grid(
                    raw_boxes,
                    cols=n_cols_g,
                    col_gap=col_gap,
                    row_gap=eff_row_gap_g,
                    equal_size=scene_spec.get("equal_size", True),
                    card_specs=[None if bsup else blk.get("card") for blk, bsup in zip(blocks, blk_suppress_flags)],
                    wrap_card_fn=_wrap_card_around_scene,
                )
                n_rows_g = math.ceil(len(raw_boxes) / float(n_cols_g))
                # Center partial last row when center_last_row=True
                if center_last_g and n_rows_g >= 2:
                    last_start = (n_rows_g - 1) * n_cols_g
                    last_cnt = len(raw_boxes) - last_start
                    if 0 < last_cnt < n_cols_g:
                        full_x0 = min(b[0] for b in block_bboxes[:last_start])
                        full_x1 = max(b[2] for b in block_bboxes[:last_start])
                        row_x0 = min(b[0] for b in block_bboxes[last_start:])
                        row_x1 = max(b[2] for b in block_bboxes[last_start:])
                        dx_c = 0.5 * ((full_x0 + full_x1) - (row_x0 + row_x1))
                        if abs(dx_c) > 1e-6:
                            for idx_l in range(last_start, len(raw_boxes)):
                                raw_boxes[idx_l].translate(dx_c, 0.0)
                                lb = block_bboxes[idx_l]
                                block_bboxes[idx_l] = (lb[0] + dx_c, lb[1], lb[2] + dx_c, lb[3])
                # Align row reaction arrows inside equal-height cards when align_row_arrows=True
                if align_row_arrows_g:
                    for r_i in range(n_rows_g):
                        r_idxs = list(range(r_i * n_cols_g, min(len(raw_boxes), (r_i + 1) * n_cols_g)))
                        arr_ys_r = {i: _box_primary_arrow_y(raw_boxes[i]) for i in r_idxs}
                        valid_ys = [v for v in arr_ys_r.values() if v is not None]
                        if len(valid_ys) >= 2:
                            tgt_ay = sum(valid_ys) / float(len(valid_ys))
                            for i in r_idxs:
                                ay_i = arr_ys_r[i]
                                if ay_i is None or abs(tgt_ay - ay_i) < 1e-6:
                                    continue
                                dy_a = tgt_ay - ay_i
                                sc_i = raw_boxes[i].scene
                                cb_i = raw_boxes[i].card_bbox()
                                saved_frames = list(sc_i.frames)
                                sc_i.frames = []
                                inner_b = _scene_bbox(sc_i, style, pad=0.0)
                                if (inner_b[1] + dy_a) >= (cb_i[1] + 4.0) and (inner_b[3] + dy_a) <= (cb_i[3] - 4.0):
                                    _translate_scene(sc_i, 0.0, dy_a)
                                sc_i.frames = saved_frames
                # Unify single-molecule title/subtitle baselines across each horizontal row inside cards
                for r_i in range(n_rows_g):
                    r_idxs = list(range(r_i * n_cols_g, min(len(raw_boxes), (r_i + 1) * n_cols_g)))
                    row_cells = [
                        _measure_box_cell(raw_boxes[i], style, bond_len, label_size, scaffold_registry)
                        for i in r_idxs
                    ]
                    titled_cells = [c for c in row_cells if c["t_caps"] or c["s_caps"]]
                    if len(titled_cells) >= 2:
                        row_mol_bot = max(
                            max(
                                raw_boxes[i].scene.molecules[0].bbox(pad=0.3 * bond_len)[3],
                                _mol_visual_bbox(raw_boxes[i].scene.molecules[0], 0.3 * bond_len, label_size, bond_len=bond_len)[3],
                            )
                            for i in r_idxs
                            if len(raw_boxes[i].scene.molecules) == 1
                        )
                        card_bot_lim = min(raw_boxes[i].card_bbox()[3] - 0.25 * bond_len for i in r_idxs)
                        _unify_row_captions_in_cells(
                            titled_cells,
                            label_size=label_size,
                            row_mol_bottom=row_mol_bot,
                            max_y_clamp=card_bot_lim,
                        )
                    if any(blk_panel_labels[i] for i in r_idxs):
                        row_vis_top = min(_box_visual_top_left(raw_boxes[i], style, bond_len, label_size)[1] for i in r_idxs)
                        y_pl_r = row_vis_top - max(0.55 * bond_len, 0.95 * label_size)
                        for i in r_idxs:
                            if blk_panel_labels[i] is not None:
                                vx0_i, _ = _box_visual_top_left(raw_boxes[i], style, bond_len, label_size)
                                _attach_pl_spec(
                                    raw_boxes[i],
                                    blk_panel_labels[i],
                                    x_override=vx0_i,
                                    y_override=y_pl_r,
                                )
                                block_bboxes[i] = raw_boxes[i].full_bbox(pad=0.0)
        elif raw_boxes and (direction == "row" or comp_layout == "row"):
            has_row_cards = any(_blk_has_active_card(blk, bsup) for blk, bsup in zip(blocks, blk_suppress_flags))
            if not has_row_cards:
                block_bboxes = _layout_unframed_row(
                    raw_boxes,
                    gap=gap,
                    align=str(scene_spec.get("align", "center")),
                    style=style,
                    bond_len=bond_len,
                    label_size=label_size,
                    scaffold_registry=scaffold_registry,
                    panel_labels=blk_panel_labels if any(blk_panel_labels) else None,
                )
            else:
                eq_h = bool(scene_spec["equal_height"]) if "equal_height" in scene_spec else has_row_cards
                eq_w_row = bool(scene_spec.get("equal_width", False))
                nat_dims = [
                    _measure_card_nat_dims(bx, None if bsup else blk.get("card"), bond_len)
                    for blk, bx, bsup in zip(blocks, raw_boxes, blk_suppress_flags)
                ]
                target_row_h = max((h for _, h in nat_dims), default=0.0) if eq_h else 0.0
                fixed_ws: List[Optional[float]] = [None] * len(blocks)
                if target_row_w is not None and all(_blk_has_active_card(blk, bsup) for blk, bsup in zip(blocks, blk_suppress_flags)):
                    cur_total_w = sum(w for w, _ in nat_dims) + max(0, len(blocks) - 1) * gap
                    excess_w = max(0.0, target_row_w - cur_total_w)
                    add_each = excess_w / float(len(blocks))
                    fixed_ws = [w + add_each for w, _ in nat_dims]
                elif eq_w_row and has_row_cards:
                    max_rw = max((w for w, _ in nat_dims), default=0.0)
                    fixed_ws = [max_rw] * len(blocks)
                for idx_b, (blk, bx, bsup) in enumerate(zip(blocks, raw_boxes, blk_suppress_flags)):
                    if (not bsup) and blk.get("card"):
                        c_opt = dict(blk["card"])
                        if eq_h and target_row_h > 0.0:
                            c_opt["fixed_height"] = target_row_h
                        if fixed_ws[idx_b] is not None:
                            c_opt["fixed_width"] = fixed_ws[idx_b]
                        _wrap_card_around_scene(bx.scene, c_opt, style, bond_len, label_size)
                    elif (not bsup) and str((_subblock_scene_dict(blk) or {}).get("kind", "")).lower() == "text_card":
                        tw_tc = fixed_ws[idx_b] if fixed_ws[idx_b] is not None else bx.width
                        th_tc = target_row_h if (eq_h and target_row_h > 0.0) else bx.height
                        bx.expand_base_frames(tw_tc, th_tc)
                block_bboxes = layout_row(raw_boxes, gap=gap, align=str(scene_spec.get("align", "center")))
                row_cells = [
                    _measure_box_cell(bx, style, bond_len, label_size, scaffold_registry)
                    for bx in raw_boxes
                ]
                titled_cells = [c for c in row_cells if c["t_caps"] or c["s_caps"]]
                if len(titled_cells) >= 2:
                    mol_bots = [
                        max(
                            bx.scene.molecules[0].bbox(pad=0.3 * bond_len)[3],
                            _mol_visual_bbox(bx.scene.molecules[0], 0.3 * bond_len, label_size, bond_len=bond_len)[3],
                        )
                        for bx in raw_boxes
                        if len(bx.scene.molecules) == 1
                    ]
                    if mol_bots:
                        card_bot_lim = min(bx.card_bbox()[3] - 0.25 * bond_len for bx in raw_boxes)
                        _unify_row_captions_in_cells(
                            titled_cells,
                            label_size=label_size,
                            row_mol_bottom=max(mol_bots),
                            max_y_clamp=card_bot_lim,
                        )
                if any(blk_panel_labels):
                    row_vis_top = min(_box_visual_top_left(bx, style, bond_len, label_size)[1] for bx in raw_boxes)
                    y_pl_row = row_vis_top - max(0.55 * bond_len, 0.95 * label_size)
                    for idx_b, (bx, pl_spec) in enumerate(zip(raw_boxes, blk_panel_labels)):
                        if pl_spec is not None:
                            vx0_b, _ = _box_visual_top_left(bx, style, bond_len, label_size)
                            _attach_pl_spec(
                                bx,
                                pl_spec,
                                x_override=vx0_b,
                                y_override=y_pl_row,
                            )
                            block_bboxes[idx_b] = bx.full_bbox(pad=0.0)
        elif raw_boxes and is_align_cols:
            # Two-pass column-aligned literature review layout:
            # 1) Measure single-step rows (donor, '+', acceptor, arrow, product) -> lock shared columns
            # 2) Re-layout single-step rows with exact locked columns; flush-left cascades to col 1
            # 3) Stack vertically preserving exact x, and align right-hand citations on exact citation_x!
            rms = [bx.scene.meta.get("reaction_metrics") for bx in raw_boxes]
            single_step_idxs = [
                i for i, rm in enumerate(rms)
                if isinstance(rm, dict) and rm.get("is_single_step")
            ]
            if single_step_idxs:
                two_r_idxs = [i for i in single_step_idxs if len(rms[i]["reactants"]) == 2]
                one_r_idxs = [i for i in single_step_idxs if len(rms[i]["reactants"]) == 1]
                has_plus_ac = bool(two_r_idxs)
                arrow_gap_sh = max(max(float(rms[i]["arrow_gap"]) for i in single_step_idxs), 16.0)
                plus_gap_sh = max((float(rms[i]["plus_gap"]) for i in two_r_idxs), default=1.35 * bond_len)
                if has_plus_ac:
                    col_donor_w = max(float(rms[i]["reactants"][0]["slot_w"]) for i in two_r_idxs)
                    col_acc_w = max(float(rms[i]["reactants"][1]["slot_w"]) for i in two_r_idxs)
                    plus_x_sh = col_donor_w + 0.5 * plus_gap_sh
                    col_acc_x0 = col_donor_w + plus_gap_sh
                    left_span = col_acc_x0 + col_acc_w
                    if one_r_idxs:
                        max_1r = max(float(rms[i]["reactants"][0]["slot_w"]) for i in one_r_idxs)
                        if max_1r > left_span:
                            col_acc_w += max_1r - left_span
                            left_span = max_1r
                    arrow_x0_sh = left_span + arrow_gap_sh
                else:
                    col_donor_w = max(float(rms[i]["reactants"][0]["slot_w"]) for i in single_step_idxs)
                    plus_x_sh = 0.0
                    col_acc_x0 = 0.0
                    col_acc_w = 0.0
                    arrow_x0_sh = col_donor_w + arrow_gap_sh
                arrow_w_sh = max(float(rms[i]["arrow_len"]) for i in single_step_idxs)
                arrow_x1_sh = arrow_x0_sh + arrow_w_sh
                prod_x0_sh = arrow_x1_sh + arrow_gap_sh
                col_prod_w = max(float(rms[i]["prod_block_w"]) for i in single_step_idxs)
                col_spec = {
                    "has_plus": has_plus_ac,
                    "col_donor_x0": 0.0,
                    "col_donor_w": col_donor_w,
                    "plus_x": plus_x_sh,
                    "col_acc_x0": col_acc_x0,
                    "col_acc_w": col_acc_w,
                    "arrow_x0": arrow_x0_sh,
                    "arrow_x1": arrow_x1_sh,
                    "prod_x0": prod_x0_sh,
                    "col_prod_w": col_prod_w,
                    "arrow_gap": arrow_gap_sh,
                }
                pass2_ctx = {"column_spec": col_spec, "defer_citation": True, "no_auto_wrap": True}
                for idx_s in single_step_idxs:
                    f_off, p_off = blk_offsets[idx_s]
                    sc_re, _, _ = _assemble_subblock(
                        blocks[idx_s],
                        fur_offset=f_off,
                        pyr_offset=p_off,
                        align_ctx=pass2_ctx,
                    )
                    raw_boxes[idx_s] = Box(sc_re, style, meta=blocks[idx_s])

            # Align non-single-step rows (e.g. multi-step cascades) flush-left with column 1 (x = 0.0)
            single_set = set(single_step_idxs)
            for idx_r, bx in enumerate(raw_boxes):
                if idx_r in single_set:
                    continue
                rm_r = bx.scene.meta.get("reaction_metrics")
                x0_cur = float(rm_r["content_x0"]) if isinstance(rm_r, dict) else bx.full_bbox(pad=0.0)[0]
                if abs(x0_cur) > 1e-6:
                    bx.translate(-x0_cur, 0.0)

            for blk, bx, bsup in zip(blocks, raw_boxes, blk_suppress_flags):
                if (not bsup) and blk.get("card"):
                    _wrap_card_around_scene(bx.scene, blk["card"], style, bond_len, label_size)

            min_x_all = min((_box_visual_top_left(bx, style, bond_len, label_size)[0] for bx in raw_boxes), default=0.0)
            for bx, pl_spec in zip(raw_boxes, blk_panel_labels):
                if pl_spec is not None:
                    _attach_pl_spec(bx, pl_spec, x_override=min_x_all)

            # Compute global right-hand citation_x strictly past every row's full VisualFrame ink right edge
            row_right_xs: List[float] = []
            for bx in raw_boxes:
                fb = bx.full_bbox(pad=0.0)
                hb = _scene_heteroatom_label_bounds(bx.scene, style)
                rm_b = bx.scene.meta.get("reaction_metrics")
                rx1 = max(fb[2], hb[2] if hb is not None else fb[2])
                for m_row in bx.scene.molecules:
                    vf_r = compute_visual_frame(m_row, style, include_implicit_h=True)
                    rx1 = max(rx1, vf_r.ink_bbox[2])
                if isinstance(rm_b, dict):
                    rx1 = max(rx1, float(rm_b.get("content_x1", rx1)))
                row_right_xs.append(rx1)
            cit_gap = max(20.0, 0.90 * bond_len)
            citation_x = (max(row_right_xs) if row_right_xs else 0.0) + cit_gap

            # Stack vertically preserving exact column x coordinates!
            cur_y_ac = 0.0
            block_bboxes = []
            for idx_r, (blk, bx) in enumerate(zip(blocks, raw_boxes)):
                sb = bx.full_bbox(pad=0.0)
                dy_ac = cur_y_ac - sb[1]
                bx.translate(0.0, dy_ac)
                sc_blk_d = _subblock_scene_dict(blk) or {}
                cit_txt = str(blk.get("citation") or sc_blk_d.get("citation") or "").strip()
                if cit_txt:
                    sp_cit = parse_rich_text(cit_txt, default_size=label_size, default_face=0, style=style)
                    _, cit_h = estimate_spans_width_height(sp_cit, default_size=label_size)
                    arr_y_live = _box_primary_arrow_y(bx)
                    if arr_y_live is None:
                        nb_tmp = bx.full_bbox(pad=0.0)
                        arr_y_live = 0.5 * (nb_tmp[1] + nb_tmp[3])
                    bx.scene.captions.append({
                        "text": cit_txt,
                        "x": citation_x,
                        "y": arr_y_live - 0.5 * cit_h + 0.72 * label_size,
                        "justification": "Left",
                        "color_idx": fg_cidx_comp,
                        "face": 0,
                        "size": label_size,
                        "_caption_role": "citation",
                    })
                nb = bx.full_bbox(pad=0.0)
                block_bboxes.append(nb)
                cur_y_ac = nb[3] + gap
        elif raw_boxes:
            has_col_cards = any(
                _blk_has_active_card(blk, bsup) or _blk_has_active_nested_card_row(blk, bsup)
                for blk, bsup in zip(blocks, blk_suppress_flags)
            )
            eq_w_col = bool(scene_spec["equal_width"]) if "equal_width" in scene_spec else has_col_cards
            if eq_w_col:
                nat_ws: List[float] = []
                for blk, bx, bsup in zip(blocks, raw_boxes, blk_suppress_flags):
                    if _blk_has_active_nested_card_row(blk, bsup):
                        cb_r = bx.card_bbox()
                        nat_ws.append(cb_r[2] - cb_r[0])
                    else:
                        nat_ws.append(_measure_card_nat_dims(bx, None if bsup else blk.get("card"), bond_len)[0])
                target_col_w = max(nat_ws, default=0.0)
                for idx_b, (blk, bx, bsup) in enumerate(zip(blocks, raw_boxes, blk_suppress_flags)):
                    if (not bsup) and blk.get("card"):
                        c_opt = dict(blk["card"])
                        c_opt["fixed_width"] = target_col_w
                        _wrap_card_around_scene(bx.scene, c_opt, style, bond_len, label_size)
                    elif (not bsup) and str((_subblock_scene_dict(blk) or {}).get("kind", "")).lower() == "text_card":
                        bx.expand_base_frames(target_col_w, bx.height)
                    elif _blk_has_active_nested_card_row(blk, bsup) and nat_ws[idx_b] < target_col_w - 1e-3:
                        f_off, p_off = blk_offsets[idx_b]
                        sc_re, _, _ = _assemble_subblock(blk, row_target_w=target_col_w, fur_offset=f_off, pyr_offset=p_off)
                        raw_boxes[idx_b] = Box(sc_re, style, meta=blk)
            else:
                for blk, bx, bsup in zip(blocks, raw_boxes, blk_suppress_flags):
                    if (not bsup) and blk.get("card"):
                        _wrap_card_around_scene(bx.scene, blk["card"], style, bond_len, label_size)
            direct_pl_caps: List[Dict[str, Any]] = []
            for bx, pl_spec in zip(raw_boxes, blk_panel_labels):
                if pl_spec is not None:
                    direct_pl_caps.append(_attach_pl_spec(bx, pl_spec))
            if scene_spec.get("align") is not None:
                col_align = str(scene_spec["align"])
            elif any(blk_panel_labels) or any(_child_has_panel_label(blk, bx) for blk, bx in zip(blocks, raw_boxes)):
                col_align = "left"
            else:
                col_align = "center"
            block_bboxes = layout_col(raw_boxes, gap=gap, align=col_align)
            if direct_pl_caps and col_align == "left" and block_bboxes:
                flush_x = min(b[0] for b in block_bboxes)
                for cap in direct_pl_caps:
                    cap["x"] = flush_x

        comp_align_rules = list(scene_spec.get("align_rules") or []) + list(scene_spec.get("align_groups") or [])
        comp_dist_rules = list(scene_spec.get("distribute_rules") or []) + list(scene_spec.get("distribute_groups") or [])
        if raw_boxes and (comp_align_rules or comp_dist_rules):
            _apply_canvas_align_and_distribute(raw_boxes, comp_align_rules, comp_dist_rules, style)
            block_bboxes = [bx.full_bbox(pad=0.0) for bx in raw_boxes]

        comp_id_map = _build_block_id_map(raw_boxes)
        merged = merge_boxes(raw_boxes, style)

        # Explicitly requested show_divider=True is ALWAYS honored (even under thesis_minimal / suppress_decorations=True)
        # using crisp thin pure-black lines cleanly bisecting the gap between adjacent children.
        if bool(scene_spec.get("show_divider", False)) and len(block_bboxes) >= 2:
            div_col = _resolve_color_idx(scene_spec.get("rule_color", "fg"), style, default=3)
            div_lw = 0.9
            if comp_layout == "row" or direction == "row":
                y0_d = min(b[1] for b in block_bboxes)
                y1_d = max(b[3] for b in block_bboxes)
                for idx_d in range(len(block_bboxes) - 1):
                    mid_x = 0.5 * (block_bboxes[idx_d][2] + block_bboxes[idx_d + 1][0])
                    merged.dividers.append({
                        "p1": (mid_x, y0_d),
                        "p2": (mid_x, y1_d),
                        "color_idx": div_col,
                        "line_width": div_lw,
                    })
            elif comp_layout == "grid":
                n_cols_d = max(1, int(scene_spec.get("cols", 2)))
                n_rows_d = math.ceil(len(block_bboxes) / float(n_cols_d))
                x0_d = min(b[0] for b in block_bboxes)
                x1_d = max(b[2] for b in block_bboxes)
                y0_d = min(b[1] for b in block_bboxes)
                y1_d = max(b[3] for b in block_bboxes)
                for r_i in range(n_rows_d - 1):
                    r_cur = block_bboxes[r_i * n_cols_d : (r_i + 1) * n_cols_d]
                    r_nxt = block_bboxes[(r_i + 1) * n_cols_d : (r_i + 2) * n_cols_d]
                    if r_cur and r_nxt:
                        mid_y = 0.5 * (max(b[3] for b in r_cur) + min(b[1] for b in r_nxt))
                        merged.dividers.append({
                            "p1": (x0_d, mid_y),
                            "p2": (x1_d, mid_y),
                            "color_idx": div_col,
                            "line_width": div_lw,
                        })
                for c_i in range(n_cols_d - 1):
                    c_cur = [block_bboxes[r * n_cols_d + c_i] for r in range(n_rows_d) if (r * n_cols_d + c_i) < len(block_bboxes)]
                    c_nxt = [block_bboxes[r * n_cols_d + c_i + 1] for r in range(n_rows_d) if (r * n_cols_d + c_i + 1) < len(block_bboxes)]
                    if c_cur and c_nxt:
                        mid_x = 0.5 * (max(b[2] for b in c_cur) + min(b[0] for b in c_nxt))
                        merged.dividers.append({
                            "p1": (mid_x, y0_d),
                            "p2": (mid_x, y1_d),
                            "color_idx": div_col,
                            "line_width": div_lw,
                        })
            else:
                x0_d = min(b[0] for b in block_bboxes)
                x1_d = max(b[2] for b in block_bboxes)
                for idx_d in range(len(block_bboxes) - 1):
                    mid_y = 0.5 * (block_bboxes[idx_d][3] + block_bboxes[idx_d + 1][1])
                    merged.dividers.append({
                        "p1": (x0_d, mid_y),
                        "p2": (x1_d, mid_y),
                        "color_idx": div_col,
                        "line_width": div_lw,
                    })

        for ba in scene_spec.get("block_arrows", []):
            raw_fi = ba.get("from_block", ba.get("from", 0))
            raw_ti = ba.get("to_block", ba.get("to", 1))
            if isinstance(raw_fi, int) and not isinstance(raw_fi, bool):
                if raw_fi not in orig_to_kept:
                    continue
                fi = orig_to_kept[raw_fi]
            else:
                fi_res = _resolve_single_block_ref(raw_fi, raw_boxes, comp_id_map)
                if fi_res is None:
                    continue
                fi = fi_res
            if isinstance(raw_ti, int) and not isinstance(raw_ti, bool):
                if raw_ti not in orig_to_kept:
                    continue
                ti = orig_to_kept[raw_ti]
            else:
                ti_res = _resolve_single_block_ref(raw_ti, raw_boxes, comp_id_map)
                if ti_res is None:
                    continue
                ti = ti_res
            if not (0 <= fi < len(block_bboxes) and 0 <= ti < len(block_bboxes)):
                continue
            bf, bt = block_bboxes[fi], block_bboxes[ti]
            cf = (0.5 * (bf[0] + bf[2]), 0.5 * (bf[1] + bf[3]))
            ct_b = (0.5 * (bt[0] + bt[2]), 0.5 * (bt[1] + bt[3]))
            if abs(ct_b[0] - cf[0]) >= abs(ct_b[1] - cf[1]):
                if ct_b[0] >= cf[0]:
                    p0 = (bf[2] + 0.25 * bond_len, 0.5 * (cf[1] + ct_b[1]))
                    p1 = (bt[0] - 0.25 * bond_len, 0.5 * (cf[1] + ct_b[1]))
                else:
                    p0 = (bf[0] - 0.25 * bond_len, 0.5 * (cf[1] + ct_b[1]))
                    p1 = (bt[2] + 0.25 * bond_len, 0.5 * (cf[1] + ct_b[1]))
            else:
                if ct_b[1] >= cf[1]:
                    p0 = (0.5 * (cf[0] + ct_b[0]), bf[3] + 0.25 * bond_len)
                    p1 = (0.5 * (cf[0] + ct_b[0]), bt[1] - 0.25 * bond_len)
                else:
                    p0 = (0.5 * (cf[0] + ct_b[0]), bf[1] - 0.25 * bond_len)
                    p1 = (0.5 * (cf[0] + ct_b[0]), bt[3] + 0.25 * bond_len)
            arrs_ba = _build_reaction_arrow_dicts(ba, p0, p1, style)
            merged.arrows.extend(arrs_ba)
            arr_ba = arrs_ba[0]
            if ba.get("label"):
                merged.captions.append({
                    "text": str(ba["label"]),
                    "x": 0.5 * (p0[0] + p1[0]),
                    "y": 0.5 * (p0[1] + p1[1]) - 0.65 * label_size,
                    "justification": "Center",
                    "color_idx": arr_ba["color_idx"],
                    "size": max(11.0, label_size - 0.5),
                })

        banner_sp = scene_spec.get("top_banner")
        if banner_sp and (not suppress_decor) and (merged.molecules or merged.frames or merged.captions):
            mb = _scene_bbox(merged, style, pad=0.0)
            if isinstance(banner_sp, str):
                b_txt, b_sty, b_col, b_sz = banner_sp, "bar", _resolve_color_idx("section_navy", style, 13), label_size + 2.0
            else:
                b_txt = str(banner_sp.get("text", ""))
                b_sty = str(banner_sp.get("style", "bar")).lower()
                b_col = _resolve_color_idx(banner_sp.get("color", "section_navy"), style, 13)
                b_sz = float(banner_sp.get("size", label_size + 2.0))
            if b_txt:
                cx_m = 0.5 * (mb[0] + mb[2])
                if b_sty == "underline":
                    rule_y = mb[1] - 0.65 * bond_len
                    merged.dividers.append({"p1": (mb[0], rule_y), "p2": (mb[2], rule_y), "color_idx": b_col, "line_width": 2.0})
                    merged.captions.append({
                        "text": b_txt, "x": cx_m, "y": rule_y - 0.55 * b_sz,
                        "justification": "Center", "color_idx": b_col, "face": 1, "size": b_sz,
                    })
                else:
                    bh_bar = 1.75 * b_sz
                    by1_bar = mb[1] - 0.70 * bond_len
                    by0_bar = by1_bar - bh_bar
                    merged.frames.append({
                        "kind": "rect", "x0": mb[0], "y0": by0_bar, "x1": mb[2], "y1": by1_bar,
                        "color_idx": b_col, "line_width": 0.0, "fill_solid": True, "z_layer": 1,
                        "rect_type": "RoundEdge Filled", "corner_radius": 500,
                    })
                    merged.captions.append({
                        "text": b_txt, "x": cx_m, "y": 0.5 * (by0_bar + by1_bar) + 0.34 * b_sz,
                        "justification": "Center", "color_idx": 2, "face": 1, "size": b_sz,
                    })

        _apply_annotations(merged, all_annotations, style, bond_len, label_size)
        _maybe_attach_substituent_legend(merged)
        _apply_scene_decorations(merged, allow_card=True)
        return _finalize_scene(merged)

    item_style_overrides_by_mol: Dict[int, Dict[str, Any]] = {}
    item_specs_by_mol: Dict[int, Dict[str, Any]] = {}
    for seq_i, it_sp in enumerate(scene_spec.get("items") or ()):
        if isinstance(it_sp, dict) and "text" not in it_sp:
            mi_ov = int(it_sp.get("mol", seq_i))
            item_specs_by_mol[mi_ov] = it_sp
            ov = _extract_item_style_overrides(it_sp, allow_direct_color=True)
            if ov:
                item_style_overrides_by_mol[mi_ov] = {**item_style_overrides_by_mol.get(mi_ov, {}), **ov}
    for cn_sp in scene_spec.get("cycle_nodes") or ():
        if isinstance(cn_sp, dict) and cn_sp.get("mol") is not None:
            mi_ov = int(cn_sp["mol"])
            item_specs_by_mol.setdefault(mi_ov, cn_sp)
            ov = _extract_item_style_overrides(cn_sp, allow_direct_color=True)
            if ov:
                item_style_overrides_by_mol[mi_ov] = {**item_style_overrides_by_mol.get(mi_ov, {}), **ov}
    for tio_sp in scene_spec.get("tangential_io") or ():
        if isinstance(tio_sp, dict) and tio_sp.get("mol") is not None:
            mi_ov = int(tio_sp["mol"])
            item_specs_by_mol.setdefault(mi_ov, tio_sp)
            ov = _extract_item_style_overrides(tio_sp, allow_direct_color=False)
            if tio_sp.get("mol_color") is not None:
                ov.setdefault("color", tio_sp["mol_color"])
            if ov:
                item_style_overrides_by_mol[mi_ov] = {**item_style_overrides_by_mol.get(mi_ov, {}), **ov}

    # Precompute index-ordered orientation slices and base DisplayIntents (preserving fur_1/pyr_1 offsets)
    n_irs = len(irs)
    base_mol_intents: List[DisplayIntent] = []
    pmi_by_mol: List[Optional[Dict[str, Any]]] = []
    clone_src_by_idx: Dict[int, str] = {}
    id_to_idx: Dict[str, int] = {}
    cur_fur_m, cur_pyr_m = 0, 0
    for idx_m, item_ir in enumerate(irs):
        sliced_m, cur_fur_m, cur_pyr_m = _slice_orientations_for_subset(
            intent.orientations,
            [item_ir],
            [idx_m],
            cur_fur_m,
            cur_pyr_m,
            scaffold_registry,
        )
        mol_intent = _build_display_intent(
            style_pack=intent.style_pack,
            style_overrides=getattr(intent, "style_overrides", None),
            abbreviate=intent.abbreviate,
            balls=list(intent.balls),
            orientations=sliced_m,
            layout_policy=intent.layout_policy,
            highlights=list(intent.highlights),
            annotations=list(intent.annotations),
            face_toward=_clone_face_toward(intent.face_toward),
            align_core=intent.align_core,
            scene=intent.scene,
            style_role=getattr(intent, "style_role", None),
            color=getattr(intent, "color", None),
            substituent_spheres=list(getattr(intent, "substituent_spheres", []) or []),
            markush_protect=getattr(intent, "markush_protect", None),
            bracketed=getattr(intent, "bracketed", None),
            bracket=getattr(intent, "bracket", None),
            bracket_charge=getattr(intent, "bracket_charge", None),
            bracket_style=getattr(intent, "bracket_style", None),
            oxocarbenium_conformer=getattr(intent, "oxocarbenium_conformer", None),
            conformer=getattr(intent, "conformer", None),
            scaffolds=getattr(intent, "scaffolds", None),
            alkyne_dir=getattr(intent, "alkyne_dir", None),
            transform=getattr(intent, "transform", None),
            fold_hint=getattr(intent, "fold_hint", None),
            highlight_atoms=getattr(intent, "highlight_atoms", None),
            highlight_rings=getattr(intent, "highlight_rings", None),
            hero_bond=getattr(intent, "hero_bond", None),
            inherit_pose=getattr(intent, "inherit_pose", None),
            flip_label=getattr(intent, "flip_label", None),
            explicit_heteroatom_me=getattr(intent, "explicit_heteroatom_me", None),
            explicit_methyl=getattr(intent, "explicit_methyl", None),
            terminal_carbons=getattr(intent, "terminal_carbons", None),
            label_bond_compensation=getattr(intent, "label_bond_compensation", None),
            abbreviate_exclude=getattr(intent, "abbreviate_exclude", None),
            bond_styles=getattr(intent, "bond_styles", None),
            wavy_anomeric=getattr(intent, "wavy_anomeric", None),
            edits=getattr(intent, "edits", None),
            pose_seed=getattr(intent, "_pose_seed", getattr(intent, "pose_seed", None)),
            cloned_from_id=getattr(intent, "_cloned_from_id", getattr(intent, "cloned_from_id", None)),
        )
        pmi_m = (
            per_mol_intents[idx_m]
            if (idx_m < len(per_mol_intents) and isinstance(per_mol_intents[idx_m], dict) and per_mol_intents[idx_m])
            else None
        )
        if pmi_m:
            mol_intent = _sub_intent(mol_intent, pmi_m, intent.scene)
        item_ov_m = item_style_overrides_by_mol.get(idx_m)
        if item_ov_m:
            mol_intent = _sub_intent(mol_intent, item_ov_m, intent.scene)
        base_mol_intents.append(mol_intent)
        pmi_by_mol.append(pmi_m)

        mid = _mol_explicit_id(item_ir, item_specs_by_mol.get(idx_m), pmi_m)
        if mid:
            id_to_idx[mid] = idx_m
        csrc = _mol_explicit_clone_source(mol_intent, item_ir, item_ov_m, pmi_m)
        if csrc:
            clone_src_by_idx[idx_m] = csrc

    # Build strict directional upstream PoseSeed map:
    # - reaction / condition_optimization: strictly forward across arrows (NEVER sideways between co-reactants!)
    # - catalytic_cycle: entering substrates -> cycle nodes node[i] -> node[i+1] -> leaving out_mols / side_branches
    # - explicit clone (_cloned_from_id / _pose_seed): honored across ALL scene kinds
    upstream_indices_by_mol: Dict[int, List[int]] = {i: [] for i in range(n_irs)}
    base_order: List[int] = list(range(n_irs))
    if kind in ("reaction", "condition_optimization") and n_irs >= 2:
        step_groups = _reaction_step_mol_groups(n_irs, scene_spec)
        if step_groups:
            base_order = []
            seen_r: set = set()
            prior_groups: List[List[int]] = []
            for grp in step_groups:
                ups_grp = [u for pgrp in reversed(prior_groups) for u in pgrp]
                for mi_g in grp:
                    if mi_g not in seen_r:
                        seen_r.add(mi_g)
                        base_order.append(mi_g)
                        upstream_indices_by_mol[mi_g] = list(ups_grp)
                prior_groups.append(grp)
            for mi_r in range(n_irs):
                if mi_r not in seen_r:
                    seen_r.add(mi_r)
                    base_order.append(mi_r)
    elif kind == "catalytic_cycle" and n_irs >= 2:
        base_order, upstream_indices_by_mol = _catalytic_cycle_assembly_plan(n_irs, scene_spec)

    assembly_order = _order_with_clone_deps(base_order, clone_src_by_idx, id_to_idx)

    asms_slots: List[Optional[AssembledMolecule]] = [None] * n_irs
    mol_markush_specs: List[Optional[Any]] = [None] * n_irs
    mol_bracket_specs: List[Optional[Dict[str, Any]]] = [None] * n_irs
    seeds_by_mol_idx: Dict[int, Any] = {}

    for idx_m in assembly_order:
        item_ir = irs[idx_m]
        mol_intent = base_mol_intents[idx_m]
        pmi_m = pmi_by_mol[idx_m]
        item_ov_m = item_style_overrides_by_mol.get(idx_m)

        eff_hero_m = getattr(mol_intent, "hero_bond", None)
        eff_flip_m = getattr(mol_intent, "flip_label", None)
        eff_edits_m = getattr(mol_intent, "edits", None)

        chosen_seed: Optional[Any] = None
        if pose_api is not None and not _is_generic_haworth_ir(item_ir):
            extract_seed_fn, match_core_fn, apply_seed_fn = pose_api
            inh_ok, inh_forced = _resolve_inherit_pose(
                scene_spec, intent, mol_intent, item_ir, item_ov=item_ov_m, pmi=pmi_m
            )
            exp_seed = _mol_explicit_pose_seed(mol_intent, item_ir, item_ov_m, pmi_m)
            if not inh_ok:
                try:
                    mol_intent.inherit_pose = False
                except Exception:
                    pass
            elif exp_seed is not None:
                chosen_seed = exp_seed
            elif idx_m in clone_src_by_idx and clone_src_by_idx[idx_m] in shared_seeds_by_id:
                chosen_seed = shared_seeds_by_id[clone_src_by_idx[idx_m]]
            else:
                cand_seeds: List[Any] = [
                    seeds_by_mol_idx[u]
                    for u in upstream_indices_by_mol.get(idx_m, ())
                    if u in seeds_by_mol_idx
                ]
                if inherited_upstream_seeds:
                    cand_seeds.extend(inherited_upstream_seeds)
                if cand_seeds:
                    chosen_seed = _find_best_matching_seed(cand_seeds, item_ir, match_core_fn)
            if chosen_seed is not None and inh_ok:
                if inh_forced or not _seed_conflicts_with_explicit_conformer(chosen_seed, mol_intent):
                    mol_intent = _preserve_extra_intent_attrs(
                        apply_seed_fn(chosen_seed, item_ir, mol_intent),
                        mol_intent,
                    )
                else:
                    chosen_seed = None

        mol_markush_specs[idx_m] = getattr(mol_intent, "markush_protect", None)
        mol_bracket_specs[idx_m] = _resolve_bracket_spec(mol_intent)
        eff_col_m = getattr(mol_intent, "color", None)
        if eff_col_m is not None and "color" not in mol_intent.orientations.get("__molecule__", {}):
            mol_intent.orientations = _merge_orientations(mol_intent.orientations, {"__molecule__": {"color": eff_col_m}})
        eff_oxo_m = getattr(mol_intent, "oxocarbenium_conformer", None)
        eff_conf_m = getattr(mol_intent, "conformer", None)
        if (eff_oxo_m is not None or eff_conf_m is not None) and not _is_generic_haworth_ir(item_ir):
            or_patch: Dict[str, Any] = {}
            loc_f, loc_p = 0, 0
            for _, sm_m in scaffold_registry.match_all(item_ir, intent=mol_intent):
                if sm_m.plugin_name == "furanose":
                    loc_f += 1
                    sk_m = f"fur_{loc_f}" if _AUTO_SCAFFOLD_ID_RE.match(sm_m.match_id) else sm_m.match_id
                elif sm_m.plugin_name == "pyranose":
                    loc_p += 1
                    sk_m = f"pyr_{loc_p}" if _AUTO_SCAFFOLD_ID_RE.match(sm_m.match_id) else sm_m.match_id
                else:
                    sk_m = sm_m.match_id
                cur_sk = dict(mol_intent.orientations.get(sk_m) or {})
                if eff_oxo_m is not None and "oxocarbenium_conformer" not in cur_sk:
                    cur_sk["oxocarbenium_conformer"] = eff_oxo_m
                if eff_conf_m is not None and "conformer" not in cur_sk:
                    cur_sk["conformer"] = eff_conf_m
                if cur_sk:
                    or_patch[sk_m] = cur_sk
            if or_patch:
                mol_intent.orientations = _merge_orientations(mol_intent.orientations, or_patch)
        mol_asm_m = _assemble_ir_or_generic_haworth(
            item_ir, intent=mol_intent, style=style, bundle=bundle, tag=f"m{idx_m}", pose_seed=chosen_seed
        )
        if eff_hero_m is not None and (
            _is_generic_haworth_ir(item_ir) or "hero_bond" not in getattr(DisplayIntent, "__dataclass_fields__", {})
        ):
            _apply_hero_bond_highlights(mol_asm_m, eff_hero_m, style)
        if eff_flip_m is not None or eff_edits_m is not None:
            _apply_flip_label_overrides(mol_asm_m, eff_flip_m, style, edits=eff_edits_m)
        if getattr(mol_intent, "highlight_atoms", None) is not None or getattr(mol_intent, "highlight_rings", None) is not None:
            _apply_molecule_highlights(
                mol_asm_m,
                getattr(mol_intent, "highlight_atoms", None),
                getattr(mol_intent, "highlight_rings", None),
                style,
                bond_len,
            )
        mol_spheres_m = [
            s for s in (getattr(mol_intent, "substituent_spheres", None) or [])
            if isinstance(s, dict) and (s.get("mol") is None or int(s["mol"]) == idx_m)
        ]
        if mol_spheres_m:
            _apply_substituent_spheres(mol_asm_m, mol_spheres_m, style, bond_len, label_size)
        asms_slots[idx_m] = mol_asm_m

        if pose_api is not None and not _is_generic_haworth_ir(item_ir):
            try:
                seed_m = pose_api[0](mol_asm_m, item_ir)
                seeds_by_mol_idx[idx_m] = seed_m
                mid_m = _mol_explicit_id(item_ir, item_specs_by_mol.get(idx_m), pmi_m)
                if mid_m:
                    shared_seeds_by_id[mid_m] = seed_m
            except Exception:
                pass

    asms: List[AssembledMolecule] = [m for m in asms_slots if m is not None]

    align_common_cores_across_molecules(irs, asms, scene_spec, intent, bond_len=bond_len)

    pg_anns: List[Dict[str, Any]] = [a for a in all_annotations if a.get("kind") == "markush_pg"]
    for idx_m, pmi in enumerate(per_mol_intents):
        if isinstance(pmi, dict):
            for ann in pmi.get("annotations", []) or ():
                if ann.get("kind") == "markush_pg":
                    cand = {**ann, "mol": ann.get("mol", idx_m)}
                    if cand not in pg_anns:
                        pg_anns.append(cand)
    existing_pg_mols = {int(a.get("mol", 0)) for a in pg_anns}
    for idx_m, mp_spec in enumerate(mol_markush_specs):
        if mp_spec is not None and idx_m not in existing_pg_mols:
            mp_ann = _markush_protect_to_annotation(mp_spec, mol_idx=idx_m)
            if mp_ann is not None:
                pg_anns.append(mp_ann)
                existing_pg_mols.add(int(mp_ann.get("mol", idx_m)))
    _preattach_markush_pg(asms, pg_anns, style)

    if any(mol_bracket_specs):
        from .scene_primitives import _find_atom_id as _find_aid_br
        for ann in all_annotations:
            if isinstance(ann, dict) and ann.get("kind") == "circled_charge":
                mi_cc = int(ann.get("mol", 0))
                if 0 <= mi_cc < len(asms):
                    aid_cc = _find_aid_br(asms[mi_cc], str(ann.get("atom", "O5")))
                    if aid_cc and aid_cc in asms[mi_cc].nodes:
                        nd_cc = asms[mi_cc].nodes[aid_cc]
                        entry_cc = (
                            float(ann.get("dx_bl", 0.45)) * bond_len,
                            float(ann.get("dy_bl", -0.45)) * bond_len,
                            float(ann.get("radius", 10.5)),
                        )
                        cc_list = nd_cc.setdefault("_circled_charges", [])
                        if entry_cc not in cc_list:
                            cc_list.append(entry_cc)
        for idx_m, b_spec_m in enumerate(mol_bracket_specs):
            if b_spec_m is not None and 0 <= idx_m < len(asms):
                _apply_molecule_bracket(asms[idx_m], b_spec_m, style)

    arrows: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []
    frames: List[Dict[str, Any]] = []
    dividers: List[Dict[str, Any]] = []
    graphics: List[Dict[str, Any]] = []

    if kind == "condition_optimization":
        tbl_cx = 0.0
        tbl_top_y = 0.0
        rxn_w = 0.0
        eff_table_spec = {**scene_spec, **(scene_spec.get("optimization_table") or {})}
        is_three_line = str(eff_table_spec.get("table_style", style.get("default_table_style", "card"))).lower() == "three_line"
        if len(asms) > 0:
            row_res = _layout_reaction_row(
                asms,
                scene_spec,
                style,
                bond_len,
                label_size,
                intent=intent,
                bundle=bundle,
            )
            arrows.extend(row_res["arrows"])
            captions.extend(row_res["captions"])
            dividers.extend(row_res.get("dividers", []))
            if row_res.get("extra_molecules"):
                asms = list(asms) + list(row_res["extra_molecules"])
            min_rx = row_res["min_row_x"]
            rxn_w = row_res["max_row_x"] - (min_rx if min_rx is not None else 0.0)
            tbl_cx = 0.5 * ((min_rx if min_rx is not None else 0.0) + row_res["max_row_x"])
            tbl_top_y = row_res["max_row_y"] + (0.90 if is_three_line else 1.35) * bond_len
        if rxn_w > 0.0:
            eff_table_spec["_reaction_width_pt"] = rxn_w
        tbl = _build_optimization_table(
            eff_table_spec,
            style=style,
            bond_len=bond_len,
            label_size=label_size,
            center_x=tbl_cx,
            top_y=tbl_top_y,
        )
        captions.extend(tbl["captions"])
        scene = AssembledScene(
            style=style,
            molecules=asms,
            arrows=arrows,
            captions=captions,
            frames=tbl["frames"],
            dividers=dividers + tbl["dividers"],
            graphics=graphics,
        )
        _apply_annotations(scene, all_annotations, style, bond_len, label_size)
        _maybe_attach_substituent_legend(scene)
        _apply_scene_decorations(scene, allow_card=False)
        return _finalize_scene(scene)

    if kind == "three_line_scope":
        scene = _layout_three_line_scope(asms, scene_spec, style, bond_len, label_size, AssembledScene)
        _apply_annotations(scene, all_annotations, style, bond_len, label_size)
        _maybe_attach_substituent_legend(scene)
        _apply_scene_decorations(scene, allow_card=True)
        return _finalize_scene(scene)

    if kind == "catalytic_cycle":
        cyc = _layout_catalytic_cycle(asms, scene_spec, style, bond_len, label_size)
        scene = AssembledScene(
            style=style,
            molecules=asms,
            arrows=cyc["arrows"],
            captions=cyc["captions"],
            frames=cyc["frames"],
            dividers=cyc["dividers"],
            graphics=graphics,
        )
        _apply_annotations(scene, all_annotations, style, bond_len, label_size)
        _maybe_attach_substituent_legend(scene)
        _apply_scene_decorations(scene, allow_card=True)
        return _finalize_scene(scene)

    has_rxn_items = (kind == "reaction" and bool(scene_spec.get("items")))
    has_scope_extras = (
        kind == "scope_grid"
        and any(
            scene_spec.get(k)
            for k in (
                "top_reaction",
                "header_reaction",
                "legend",
                "legend_box",
                "unsuccessful_items",
                "unsuccessful",
                "show_divider",
                "show_bottom_rule",
            )
        )
    )
    is_minimal_scope = (
        kind == "scope_grid"
        and (
            str(scene_spec.get("scope_style", "")).lower() == "minimal_rule"
            or (
                scene_spec.get("scope_style") is None
                and (
                    str(style.get("default_scope_style", "")).lower() == "minimal_rule"
                    or has_scope_extras
                )
            )
        )
    )
    if (
        kind == "single"
        or (kind == "scope_grid" and len(asms) <= 1 and not has_scope_extras and not is_minimal_scope)
        or (kind not in ("reaction", "panel_grid", "scope_grid", "three_line_scope", "text_card", "divergent") and len(asms) <= 1 and not has_rxn_items)
    ):
        if len(asms) == 1:
            b = asms[0].bbox(pad=0.3 * bond_len)
            vb_s = _mol_visual_bbox(asms[0], 0.3 * bond_len, label_size, bond_len=bond_len)
            next_y_s = max(b[3], vb_s[3]) + 1.0 * label_size
            cx_s = 0.5 * (min(b[0], vb_s[0]) + max(b[2], vb_s[2]))
            if scene_spec.get("titles"):
                t_txt = scene_spec["titles"][0]
                captions.append({
                    "text": t_txt,
                    "x": cx_s,
                    "y": next_y_s,
                    "justification": "Center",
                    "color_idx": 3,
                    "face": 1,
                    "_caption_role": "mol_title",
                })
                sp_t = parse_rich_text(t_txt, default_size=label_size, default_face=1, style=style)
                _, th_t = estimate_spans_width_height(sp_t, default_size=label_size)
                next_y_s += th_t + 0.45 * label_size
            if scene_spec.get("subtitles"):
                s_txt = scene_spec["subtitles"][0]
                captions.append({
                    "text": s_txt,
                    "x": cx_s,
                    "y": next_y_s,
                    "justification": "Center",
                    "color_idx": 3,
                    "_caption_role": "mol_subtitle",
                })
                sp_s = parse_rich_text(s_txt, default_size=label_size, style=style)
                _, sh_s = estimate_spans_width_height(sp_s, default_size=label_size)
                next_y_s += sh_s + 0.35 * label_size
            yn_single = ""
            if scene_spec.get("yield_notes") and scene_spec["yield_notes"][0]:
                yn_single = str(scene_spec["yield_notes"][0]).strip()
            elif scene_spec.get("yield_note") or scene_spec.get("product_note"):
                yn_single = str(scene_spec.get("yield_note") or scene_spec.get("product_note") or "").strip()
            if yn_single:
                captions.append({
                    "text": yn_single,
                    "x": cx_s,
                    "y": next_y_s,
                    "justification": "Center",
                    "color_idx": 3,
                    "face": 0,
                    "size": label_size,
                    "_caption_role": "mol_subtitle",
                })
        scene = AssembledScene(style=style, molecules=asms, arrows=arrows, captions=captions, frames=frames, dividers=dividers, graphics=graphics)
        _apply_annotations(scene, all_annotations, style, bond_len, label_size)
        _maybe_attach_substituent_legend(scene)
        _apply_scene_decorations(scene, allow_card=True)
        return _finalize_scene(scene)

    if kind == "reaction":
        actx = _align_ctx or {}
        row_res = _layout_reaction_row(
            asms,
            scene_spec,
            style,
            bond_len,
            label_size,
            intent=intent,
            bundle=bundle,
            all_annotations=all_annotations,
            column_spec=actx.get("column_spec"),
            defer_citation=bool(actx.get("defer_citation", False)),
            no_auto_wrap=bool(actx.get("no_auto_wrap", False)),
        )
        arrows.extend(row_res["arrows"])
        captions.extend(row_res["captions"])
        dividers.extend(row_res.get("dividers", []))
        if row_res.get("extra_molecules"):
            asms = list(asms) + list(row_res["extra_molecules"])
        min_row_x = row_res["min_row_x"]
        min_row_y = row_res["min_row_y"]
        max_row_x = row_res["max_row_x"]
        max_row_y = row_res["max_row_y"]

        tc = scene_spec.get("top_continuum")
        if tc and min_row_x is not None:
            tc_col = _resolve_color_idx(tc.get("color", "section_navy"), style, default=13)
            tc_y = min_row_y - 1.35 * bond_len
            tc_x0, tc_x1 = min_row_x, max_row_x
            arrows.append({
                "tail": (tc_x0, tc_y),
                "head": (tc_x1, tc_y),
                "color_idx": tc_col,
                "head_type": "Full",
                "tail_type": "Full",
                "line_width": 1.8,
            })
            if tc.get("left_label"):
                captions.append({
                    "text": str(tc["left_label"]), "x": tc_x0, "y": tc_y - 0.65 * label_size,
                    "justification": "Left", "color_idx": tc_col, "face": 1, "size": max(11.5, label_size - 0.5),
                })
            if tc.get("center_label"):
                captions.append({
                    "text": str(tc["center_label"]), "x": 0.5 * (tc_x0 + tc_x1), "y": tc_y - 0.65 * label_size,
                    "justification": "Center", "color_idx": tc_col, "face": 1, "size": max(11.5, label_size - 0.5),
                })
            if tc.get("right_label"):
                captions.append({
                    "text": str(tc["right_label"]), "x": tc_x1, "y": tc_y - 0.65 * label_size,
                    "justification": "Right", "color_idx": tc_col, "face": 1, "size": max(11.5, label_size - 0.5),
                })
            if tc.get("note"):
                default_tc_note_col = "fg" if _is_minimal_thesis(style) else "optimal_red"
                captions.append({
                    "text": str(tc["note"]), "x": tc_x1, "y": tc_y + 1.25 * label_size,
                    "justification": "Right", "color_idx": _resolve_color_idx(tc.get("note_color", default_tc_note_col), style, 3 if _is_minimal_thesis(style) else 19),
                    "size": max(11.0, label_size - 1.5),
                })

        if scene_spec.get("optimization_table"):
            cx_tbl = 0.5 * ((min_row_x or 0.0) + max_row_x)
            tbl = _build_optimization_table(
                scene_spec["optimization_table"],
                style=style,
                bond_len=bond_len,
                label_size=label_size,
                center_x=cx_tbl,
                top_y=max_row_y + 1.35 * bond_len,
            )
            frames.extend(tbl["frames"])
            dividers.extend(tbl["dividers"])
            captions.extend(tbl["captions"])

        scene = AssembledScene(style=style, molecules=asms, arrows=arrows, captions=captions, frames=frames, dividers=dividers, graphics=graphics)
        if row_res.get("reaction_metrics") is not None:
            scene.meta["reaction_metrics"] = row_res["reaction_metrics"]
        _apply_annotations(scene, all_annotations, style, bond_len, label_size)
        _maybe_attach_substituent_legend(scene)
        _apply_scene_decorations(scene, allow_card=True)
        return _finalize_scene(scene)

    if kind == "panel_grid":
        rows_spec = list(scene_spec.get("rows", []))
        titles = list(scene_spec.get("titles", []))
        banner_title = "" if suppress_decor else scene_spec.get("banner_title", "")
        banner_col = _resolve_color_idx(scene_spec.get("banner_color", "fg" if _is_minimal_thesis(style) else "section_navy"), style, default=3 if _is_minimal_thesis(style) else 13)
        frame_col = _resolve_color_idx(scene_spec.get("frame_color", "fg" if _is_minimal_thesis(style) else "frame_slate"), style, default=3 if _is_minimal_thesis(style) else 14)

        bboxes = [m.bbox(pad=0.35 * bond_len) for m in asms]
        item_gap = 1.4 * bond_len
        panel_pad_x = 1.1 * bond_len
        header_h = 1.6 * label_size
        caption_h = 1.8 * label_size
        row_pad_y = 0.7 * bond_len

        row_metrics: List[Dict[str, Any]] = []
        for rspec in rows_spec:
            panels = list(rspec.get("panels", []))
            p_widths: List[float] = []
            max_mol_h = 0.0
            for pspec in panels:
                items = [int(i) for i in pspec.get("items", []) if 0 <= int(i) < len(asms)]
                mol_w_sum = sum((bboxes[i][2] - bboxes[i][0]) for i in items) + max(0, len(items) - 1) * item_gap
                pt_eff = _format_panel_label(pspec.get("title", ""), panel_label_style) if pspec.get("title") else ""
                hdr_w = max(80.0, len(pt_eff) * 0.62 * label_size)
                pw = max(mol_w_sum, hdr_w) + 2.0 * panel_pad_x
                p_widths.append(pw)
                for i in items:
                    max_mol_h = max(max_mol_h, bboxes[i][3] - bboxes[i][1])
            total_row_w = sum(p_widths)
            row_h = header_h + max_mol_h + caption_h + 2.0 * row_pad_y
            row_metrics.append({"panels": panels, "p_widths": p_widths, "total_w": total_row_w, "row_h": row_h, "max_mol_h": max_mol_h})

        outer_w = max((rm["total_w"] for rm in row_metrics), default=400.0)
        frame_x0, frame_x1 = 0.0, outer_w
        top_pad = 1.6 * label_size if banner_title else 0.4 * bond_len
        cur_y = top_pad

        for r_idx, rm in enumerate(row_metrics):
            panels = rm["panels"]
            scale_x = outer_w / rm["total_w"] if rm["total_w"] > 1e-3 else 1.0
            p_widths_scaled = [w * scale_x for w in rm["p_widths"]]
            row_y0 = cur_y
            mol_cy = row_y0 + row_pad_y + header_h + 0.5 * rm["max_mol_h"]
            max_bot_y = mol_cy
            item_positions: List[Tuple[int, float, float, Tuple[float, float, float, float]]] = []
            cur_px = frame_x0
            for pspec, pw in zip(panels, p_widths_scaled):
                items = [int(i) for i in pspec.get("items", []) if 0 <= int(i) < len(asms)]
                if items:
                    sum_w = sum((bboxes[i][2] - bboxes[i][0]) for i in items)
                    avail_w = pw - 2.0 * panel_pad_x
                    eff_gap = max(item_gap, (avail_w - sum_w) / max(1, len(items))) if len(items) > 1 else 0.0
                    block_w = sum_w + max(0, len(items) - 1) * eff_gap
                    item_x = cur_px + 0.5 * (pw - block_w)
                    for i in items:
                        b = bboxes[i]
                        bw = b[2] - b[0]
                        cx_item = item_x + 0.5 * bw
                        dy_tr = mol_cy - 0.5 * (b[1] + b[3])
                        item_positions.append((i, cx_item - 0.5 * (b[0] + b[2]), dy_tr, (b[0], b[1] + dy_tr, b[2], b[3] + dy_tr)))
                        max_bot_y = max(max_bot_y, b[3] + dy_tr)
                        item_x += bw + eff_gap
                cur_px += pw

            cap_y = max_bot_y + 1.25 * label_size
            row_y1 = max(row_y0 + rm["row_h"], cap_y + 0.65 * label_size)
            cur_px = frame_x0
            pos_by_i = {i: (dx_tr, dy_tr, nb) for i, dx_tr, dy_tr, nb in item_positions}
            for p_idx, (pspec, pw) in enumerate(zip(panels, p_widths_scaled)):
                ptitle_raw = pspec.get("title", "")
                ptitle = _format_panel_label(ptitle_raw, panel_label_style) if ptitle_raw else ""
                if ptitle:
                    captions.append({
                        "text": ptitle,
                        "x": cur_px + 0.75 * panel_pad_x,
                        "y": row_y0 + row_pad_y + 0.85 * label_size,
                        "justification": "Left",
                        "color_idx": 3 if _is_minimal_thesis(style) else banner_col,
                        "face": 1 if _is_minimal_thesis(style) else 3,
                        "size": label_size,
                    })
                items = [int(i) for i in pspec.get("items", []) if 0 <= int(i) < len(asms)]
                for i in items:
                    dx_tr, dy_tr, _ = pos_by_i[i]
                    asms[i].translate(dx_tr, dy_tr)
                    if i < len(titles) and titles[i]:
                        captions.append({
                            "text": titles[i],
                            "x": 0.5 * (bboxes[i][0] + bboxes[i][2]) + dx_tr,
                            "y": cap_y,
                            "justification": "Center",
                            "color_idx": 3,
                            "face": 1,
                            "size": max(12.0, label_size - 1.0),
                        })
                cur_px += pw
                if p_idx < len(panels) - 1:
                    dividers.append({
                        "p1": (cur_px, row_y0 + 0.25 * bond_len),
                        "p2": (cur_px, row_y1 - 0.25 * bond_len),
                        "color_idx": 3,
                        "line_width": 1.4,
                    })

            cur_y = row_y1
            if r_idx < len(row_metrics) - 1:
                dividers.append({
                    "p1": (frame_x0 + 0.35 * bond_len, cur_y),
                    "p2": (frame_x1 - 0.35 * bond_len, cur_y),
                    "color_idx": 3,
                    "line_width": 1.4,
                })

        frame_y0 = 0.0
        frame_y1 = cur_y + 0.3 * bond_len
        if banner_title:
            b_size = label_size + 2.0
            pill_w = max(180.0, len(banner_title) * 0.64 * b_size + 36.0)
            cx_f = 0.5 * (frame_x0 + frame_x1)
            gap_l = max(frame_x0, cx_f - 0.5 * pill_w)
            gap_r = min(frame_x1, cx_f + 0.5 * pill_w)
            for lp1, lp2 in [
                ((frame_x0, frame_y0), (gap_l, frame_y0)),
                ((gap_r, frame_y0), (frame_x1, frame_y0)),
                ((frame_x0, frame_y0), (frame_x0, frame_y1)),
                ((frame_x1, frame_y0), (frame_x1, frame_y1)),
                ((frame_x0, frame_y1), (frame_x1, frame_y1)),
            ]:
                dividers.append({"p1": lp1, "p2": lp2, "color_idx": frame_col, "line_width": 1.6})
            captions.append({
                "text": banner_title,
                "x": cx_f,
                "y": frame_y0 + 0.34 * b_size,
                "justification": "Center",
                "color_idx": banner_col,
                "face": 3,
                "size": b_size,
            })
        elif not suppress_decor:
            frames.append({
                "kind": "rect",
                "x0": frame_x0,
                "y0": frame_y0,
                "x1": frame_x1,
                "y1": frame_y1,
                "color_idx": frame_col,
                "line_width": 1.6,
                "rect_type": "",
            })
        sc_pg = AssembledScene(style=style, molecules=asms, arrows=arrows, captions=captions, frames=frames, dividers=dividers, graphics=graphics)
        _apply_annotations(sc_pg, all_annotations, style, bond_len, label_size)
        _maybe_attach_substituent_legend(sc_pg)
        _apply_scene_decorations(sc_pg, allow_card=False)
        return _finalize_scene(sc_pg)

    if is_minimal_scope:
        sc_sg = _layout_minimal_scope_grid(
            asms,
            scene_spec=scene_spec,
            intent=intent,
            style=style,
            bundle=bundle,
            bond_len=bond_len,
            label_size=label_size,
        )
        _apply_annotations(sc_sg, all_annotations, style, bond_len, label_size)
        _maybe_attach_substituent_legend(sc_sg)
        _apply_scene_decorations(sc_sg, allow_card=True)
        return _finalize_scene(sc_sg)

    per_row = max(1, int(scene_spec.get("per_row", 4)))
    col_gap = 2.4 * bond_len
    row_gap = 2.8 * bond_len
    titles = list(scene_spec.get("titles", []))
    subtitles = list(scene_spec.get("subtitles", []))
    bboxes = [m.bbox(pad=0.4 * bond_len) for m in asms]
    max_cap_h = 0.0
    for idx_c in range(len(asms)):
        cap_h_i = 0.0
        if idx_c < len(titles) and titles[idx_c]:
            sp_tc = parse_rich_text(titles[idx_c], default_size=label_size, default_face=1, style=style)
            cap_h_i += estimate_spans_width_height(sp_tc, default_size=label_size)[1] + 0.35 * label_size
        if idx_c < len(subtitles) and subtitles[idx_c]:
            sp_sc = parse_rich_text(subtitles[idx_c], default_size=label_size, style=style)
            cap_h_i += estimate_spans_width_height(sp_sc, default_size=label_size)[1] + 0.35 * label_size
        max_cap_h = max(max_cap_h, cap_h_i)
    cell_w = max(b[2] - b[0] for b in bboxes) + col_gap
    cell_h = max(b[3] - b[1] for b in bboxes) + max(row_gap, max_cap_h + 1.8 * label_size)
    n_rows_sg = math.ceil(len(asms) / float(per_row)) if asms else 0
    for row in range(n_rows_sg):
        row_start = row * per_row
        row_end = min(len(asms), row_start + per_row)
        cy_cell = row * cell_h
        row_max_bot = cy_cell
        row_has_t = False
        row_max_th = 0.0
        row_cells: List[Tuple[int, float]] = []
        for idx in range(row_start, row_end):
            col = idx % per_row
            cx_cell = col * cell_w
            mol_asm = asms[idx]
            b = bboxes[idx]
            mol_asm.translate(cx_cell - 0.5 * (b[0] + b[2]), cy_cell - 0.5 * (b[1] + b[3]))
            nb = mol_asm.bbox(pad=0.35 * bond_len)
            nvb = _mol_visual_bbox(mol_asm, 0.35 * bond_len, label_size)
            row_max_bot = max(row_max_bot, nb[3], nvb[3])
            if idx < len(titles) and titles[idx]:
                row_has_t = True
                sp_t = parse_rich_text(titles[idx], default_size=label_size, default_face=1, style=style)
                _, th = estimate_spans_width_height(sp_t, default_size=label_size)
                row_max_th = max(row_max_th, th)
            row_cells.append((idx, cx_cell))
        y_title_sg = row_max_bot + 1.1 * label_size
        y_sub_sg = (y_title_sg + row_max_th + 0.35 * label_size) if row_has_t else y_title_sg
        for idx, cx_cell in row_cells:
            if idx < len(titles) and titles[idx]:
                captions.append({
                    "text": titles[idx],
                    "x": cx_cell,
                    "y": y_title_sg,
                    "justification": "Center",
                    "color_idx": 3,
                    "face": 1,
                })
            if idx < len(subtitles) and subtitles[idx]:
                captions.append({
                    "text": subtitles[idx],
                    "x": cx_cell,
                    "y": y_sub_sg,
                    "justification": "Center",
                    "color_idx": 3,
                })

    sc_sg = AssembledScene(style=style, molecules=asms, arrows=arrows, captions=captions, frames=frames, dividers=dividers, graphics=graphics)
    _apply_annotations(sc_sg, all_annotations, style, bond_len, label_size)
    _maybe_attach_substituent_legend(sc_sg)
    _apply_scene_decorations(sc_sg, allow_card=True)
    return _finalize_scene(sc_sg)
