"""Flat JSON / MCP command runner (run_workbench_ops) 1-to-1 with Mol and Canvas."""

from __future__ import annotations

import difflib
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .canvas import Canvas, GroupHandle, HandleLike, ItemHandle
from .mol import Mol

WORKBENCH_OP_GROUPS: Dict[str, Tuple[str, ...]] = {
    "mol_build": ("stamp", "clone"),
    "mol_edit": (
        "markush",
        "protect_oh",
        "swap_group",
        "clear_site",
        "clear_charge",
        "attach",
        "set_label",
        "set_label_just",
        "set_bond",
        "recolor",
        "dim",
        "show_terminal_me",
        "decorate",
        "truncate",
    ),
    "mol_pose": ("flip_h", "flip_v", "flip_chair", "rotate"),
    "canvas_layout": (
        "place",
        "move",
        "align",
        "distribute",
        "group",
        "set_text",
        "set_style",
        "set_role",
        "remove",
    ),
    "canvas_draw": (
        "step",
        "arrow",
        "curved_arrow",
        "arc_arrow",
        "branch_at",
        "branch_from",
        "bracket",
        "text",
        "divider",
        "box",
        "sphere",
        "fragment_badge",
        "table",
    ),
}

WORKBENCH_OPS: Tuple[str, ...] = tuple(
    op_name for group in WORKBENCH_OP_GROUPS.values() for op_name in group
)
_KNOWN_OPS: Tuple[str, ...] = WORKBENCH_OPS


def get_workbench_catalog() -> Dict[str, Any]:
    """Return on-demand catalog of Workbench ops and composable Python Canvas/Mol primitives."""
    return {
        "python_import": "from chemsmith.workbench import Canvas, Mol, get_builtin_gallery_paths",
        "presets": {
            "paper": "Default publication scale (bond_length=25.2 pt, no fixed width frame)",
            "thesis_a4": "Word/A4 manuscript preset with 1300 pt invisible white locking frame",
            "slide_16_9": "16:9 presentation slide preset (1056x594 pt, larger 17 pt captions)",
            "custom": "Custom canvas metrics and explicit frame_width_pt",
        },
        "ops": list(WORKBENCH_OPS),
        "ops_by_group": {k: list(v) for k, v in WORKBENCH_OP_GROUPS.items()},
        "python_primitives": {
            "Mol": [
                "Mol.stamp(source, *, subs=None, conformer=None, protect=None, terminal_carbons=None, label_bond_compensation=None, wavy_anomeric=False, bond_styles=None, abbreviate_exclude=None, ...)",
                "Mol.clone() / .inspect() / .sites() / .site(name)",
                "Mol.attach(site, group, dir='eq'|'ax_down'|'ax_up'|'wavy'|deg, ...) / .swap_group(old, new) / .clear_site(site) / .clear_charge(site)",
                "Mol.set_label(target, text) / .set_label_just(site, side) / .set_bond(site_or_pair, style)",
                "Mol.protect_oh(pg) / .markush(label) / .truncate(...) / .decorate(...) / .show_terminal_me(...)",
                "Mol.flip_h() / .flip_v() / .flip_chair(conformer=None) / .rotate(deg) / .recolor(color) / .dim()",
            ],
            "Canvas": [
                "Canvas(preset='paper'|'thesis_a4'|'slide_16_9', frame_width_pt=None, white_frame=True) / Canvas.for_slide(...) / Canvas.from_cdxml(path) / Canvas.from_doc(path)",
                "Canvas.place(mol, *, name=None, at=..., right_of=..., align_ring_y=..., ...) / .move(h, dx, dy) / .align(handles, mode) / .distribute(handles, axis) / .group(items)",
                "Canvas.step(src, next_mol, *, above=None, below=None, ...) / .arrow(src, dst, style=...) / .curved_arrow(...) / .arc_arrow(...) / .branch_at(arc, t, ...)",
                "Canvas.bracket(targets, ...) / .text(...) / .divider(...) / .box(...) / .sphere(...) / .fragment_badge(...) / .table(...)",
                "Canvas.save(out_cdxml, emit_cdx=True, emit_png=True, emit_svg=False, emit_doc=False)",
            ],
        },
        "minimal_ops_example": {
            "preset": "thesis_a4",
            "ops": [
                {"op": "stamp", "as": "m1", "template": "alpha-D-Glcp", "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"}},
                {"op": "clone", "from": "m1", "as": "m2"},
                {"op": "clear_site", "mol": "m2", "site": "C1"},
                {"op": "attach", "mol": "m2", "site": "C1", "group": "OEt", "dir": "eq"},
                {"op": "place", "mol": "m1", "as": "h1"},
                {"op": "step", "from": "h1", "mol": "m2", "as": "h2", "above": "Cat. (5 mol%)", "below": "CH2Cl2, rt"},
            ],
        },
    }


def _resolve_handle(ref: Any, handles: Dict[str, HandleLike]) -> HandleLike:
    if isinstance(ref, (ItemHandle, GroupHandle)):
        return ref
    key = str(ref)
    if key not in handles:
        known = sorted(handles.keys())
        close = difflib.get_close_matches(key, known, n=3, cutoff=0.45)
        hint = f" Did you mean {close}?" if close else ""
        raise KeyError(f"Unknown canvas handle {key!r}.{hint} Known handles: {known}")
    return handles[key]


def _resolve_xy_anchor(
    step: Dict[str, Any],
    handles: Dict[str, HandleLike],
) -> Optional[Tuple[float, float]]:
    """Unified anchor parser accepting at=[x,y], at='handle' (center), at=['handle','site'[,dx,dy]], or x/y."""
    raw_at = step.get("at")
    if raw_at is not None:
        if isinstance(raw_at, str):
            h = _resolve_handle(raw_at, handles)
            return (float(h.cx), float(h.cy))
        if isinstance(raw_at, (list, tuple)):
            return _resolve_point(raw_at, handles)
        raise ValueError(
            f"Unsupported 'at' value {raw_at!r}; pass [x, y], a handle name (center), or [handle, site]."
        )
    if step.get("x") is not None and step.get("y") is not None:
        return (float(step["x"]), float(step["y"]))
    return None


def _resolve_endpoints(
    step: Dict[str, Any],
    handles: Dict[str, HandleLike],
    *,
    op_name: str,
    as_points: bool = False,
) -> Tuple[Any, Any]:
    """Unified endpoint parser accepting from/src and to/dst with actionable error hints."""
    raw_src = step.get("src") if step.get("src") is not None else step.get("from")
    raw_dst = step.get("dst") if step.get("dst") is not None else step.get("to")
    if raw_src is None or raw_dst is None:
        raise ValueError(
            f"Op {op_name!r} requires both source ('from'/'src') and destination ('to'/'dst'); "
            f"got keys {sorted(step.keys())}."
        )
    if as_points:
        p_src = (
            (float(_resolve_handle(raw_src, handles).cx), float(_resolve_handle(raw_src, handles).cy))
            if isinstance(raw_src, str)
            else _resolve_point(raw_src, handles)
        )
        p_dst = (
            (float(_resolve_handle(raw_dst, handles).cx), float(_resolve_handle(raw_dst, handles).cy))
            if isinstance(raw_dst, str)
            else _resolve_point(raw_dst, handles)
        )
        return p_src, p_dst
    return _resolve_point_or_handle(raw_src, handles), _resolve_point_or_handle(raw_dst, handles)


def _resolve_targets(
    step: Dict[str, Any],
    handles: Dict[str, HandleLike],
    *,
    op_name: str,
    required: bool = True,
) -> List[HandleLike]:
    """Unified multi/single target resolver accepting target, targets, around, items, or members."""
    raw: Any = None
    for k in ("targets", "target", "around", "items", "members"):
        if step.get(k) is not None:
            raw = step[k]
            break
    if raw is None:
        if required:
            raise ValueError(
                f"Op {op_name!r} requires 'target'/'targets' (or 'items'/'around'); got keys {sorted(step.keys())}."
            )
        return []
    if isinstance(raw, (list, tuple)):
        return [_resolve_handle(t, handles) for t in raw]
    return [_resolve_handle(raw, handles)]


def _resolve_handle_or_float(
    val: Any,
    handles: Dict[str, HandleLike],
    *,
    attr: str = "ring_cy",
) -> Optional[Union[HandleLike, float]]:
    if val is None:
        return None
    if isinstance(val, (int, float)):
        return float(val)
    if isinstance(val, str):
        return _resolve_handle(val, handles)
    # Offset expression: ["handle_name", delta] -> getattr(handle, attr) + delta
    if isinstance(val, (list, tuple)) and len(val) == 2 and isinstance(val[0], str) and isinstance(val[1], (int, float)):
        h = _resolve_handle(val[0], handles)
        return float(getattr(h, attr)) + float(val[1])
    raise ValueError(f"Unsupported handle/number reference: {val!r}")


def _resolve_point_or_handle(
    val: Any,
    handles: Dict[str, HandleLike],
) -> Union[HandleLike, Tuple[float, float]]:
    if isinstance(val, str):
        return _resolve_handle(val, handles)
    if isinstance(val, (list, tuple)) and len(val) == 2:
        if isinstance(val[0], str) and isinstance(val[1], (int, float)):
            h = _resolve_handle(val[0], handles)
            if isinstance(h, ItemHandle) and h.kind == "curved_arrow":
                return h.point(float(val[1]))
        if isinstance(val[0], str) and isinstance(val[1], str):
            h = _resolve_handle(val[0], handles)
            if isinstance(h, ItemHandle):
                return h.site(val[1])
            raise ValueError(f"Cannot resolve site {val[1]!r} on group handle {val[0]!r}.")
        return (float(val[0]), float(val[1]))
    if isinstance(val, (list, tuple)) and len(val) == 4 and isinstance(val[0], str):
        h = _resolve_handle(val[0], handles)
        if isinstance(h, ItemHandle):
            if isinstance(val[1], (int, float)) and h.kind == "curved_arrow":
                px, py = h.point(float(val[1]))
                return (px + float(val[2]), py + float(val[3]))
            if isinstance(val[1], str):
                px, py = h.site(val[1])
                return (px + float(val[2]), py + float(val[3]))
    raise ValueError(f"Unsupported endpoint reference: {val!r}")


def _resolve_point(val: Any, handles: Dict[str, HandleLike]) -> Tuple[float, float]:
    if isinstance(val, (list, tuple)) and len(val) == 2:
        if isinstance(val[0], str) and isinstance(val[1], (int, float)):
            h = _resolve_handle(val[0], handles)
            if isinstance(h, ItemHandle) and h.kind == "curved_arrow":
                return h.point(float(val[1]))
        if isinstance(val[0], str) and isinstance(val[1], str):
            h = _resolve_handle(val[0], handles)
            if isinstance(h, ItemHandle):
                return h.site(val[1])
            raise ValueError(f"Cannot resolve site {val[1]!r} on group handle {val[0]!r}.")
        return (float(val[0]), float(val[1]))
    if isinstance(val, (list, tuple)) and len(val) == 4 and isinstance(val[0], str):
        # [handle, site_or_t, dx, dy]
        h = _resolve_handle(val[0], handles)
        if not isinstance(h, ItemHandle):
            raise ValueError(f"Cannot resolve site on group handle {val[0]!r}.")
        if isinstance(val[1], (int, float)) and h.kind == "curved_arrow":
            px, py = h.point(float(val[1]))
            return (px + float(val[2]), py + float(val[3]))
        if isinstance(val[1], str):
            px, py = h.site(val[1])
            return (px + float(val[2]), py + float(val[3]))
    raise ValueError(f"Unsupported point specification: {val!r}")


def run_workbench_ops(
    spec: Dict[str, Any],
    out_cdxml: Optional[Union[str, Path]] = None,
    *,
    emit_cdx: Optional[bool] = None,
    emit_png: Optional[bool] = None,
    emit_svg: Optional[bool] = None,
    emit_doc: Optional[bool] = None,
    load_doc: Optional[Union[str, Path, Dict[str, Any]]] = None,
    load_cdxml: Optional[Union[str, Path]] = None,
    use_local_prefs: Optional[bool] = None,
    width_px: Optional[int] = None,
    margin_pt: Optional[float] = None,
    margin_px: Optional[int] = None,
    preset: Optional[str] = None,
    frame_width_pt: Optional[float] = None,
    frame_height_pt: Optional[float] = None,
    white_frame: Optional[bool] = None,
    center_in_frame: Optional[bool] = None,
) -> Dict[str, Any]:
    """Execute a flat list of Workbench JSON ops (Mol + Canvas) and export CDXML/CDX/PNG/SVG/.csmith.json."""
    if not isinstance(spec, dict):
        raise ValueError("Workbench spec must be a dict with an 'ops' list.")
    ops = spec.get("ops")
    eff_load_doc = load_doc if load_doc is not None else spec.get("load_doc")
    eff_load_cdxml = load_cdxml if load_cdxml is not None else spec.get("load_cdxml")
    if ops is None:
        if eff_load_doc is not None or eff_load_cdxml is not None:
            ops = []
        else:
            raise ValueError("Workbench spec must provide a non-empty 'ops' list.")
    if not isinstance(ops, list) or (not ops and eff_load_doc is None and eff_load_cdxml is None):
        raise ValueError("Workbench spec must provide a non-empty 'ops' list.")

    cv_opts = spec.get("canvas") if isinstance(spec.get("canvas"), dict) else {}

    def _pick(arg_val: Any, *keys: str) -> Any:
        if arg_val is not None:
            return arg_val
        for k in keys:
            if k in cv_opts and cv_opts[k] is not None:
                return cv_opts[k]
            if k in spec and spec[k] is not None:
                return spec[k]
        return None

    eff_preset = str(_pick(preset, "preset") or "paper")
    eff_fw_raw = _pick(frame_width_pt, "frame_width_pt", "canvas_frame_width_pt")
    eff_fh_raw = _pick(frame_height_pt, "frame_height_pt", "canvas_frame_height_pt")
    eff_wf_raw = _pick(white_frame, "white_frame")
    eff_cf_raw = _pick(center_in_frame, "center_in_frame")
    eff_prefs_raw = _pick(use_local_prefs, "use_local_prefs")

    eff_fw = float(eff_fw_raw) if eff_fw_raw is not None else None
    eff_fh = float(eff_fh_raw) if eff_fh_raw is not None else None
    eff_wf = bool(eff_wf_raw) if eff_wf_raw is not None else None
    eff_cf = bool(eff_cf_raw) if eff_cf_raw is not None else None

    if eff_load_doc is not None:
        eff_use_prefs = bool(eff_prefs_raw) if eff_prefs_raw is not None else False
        cv = Canvas.from_doc(eff_load_doc, use_local_prefs=eff_use_prefs)
    elif eff_load_cdxml is not None:
        eff_use_prefs = bool(eff_prefs_raw) if eff_prefs_raw is not None else False
        cv = Canvas.from_cdxml(eff_load_cdxml, preset=eff_preset, use_local_prefs=eff_use_prefs)
    else:
        cv = None  # initialized below

    if cv is not None:
        if preset is not None:
            cv.preset = eff_preset
        if eff_fw is not None:
            cv.frame_width_pt = eff_fw
            cv._explicit_frame_width = True
        if eff_fh is not None:
            cv.frame_height_pt = eff_fh
            cv._explicit_frame_height = True
        if eff_wf is not None:
            cv.white_frame = eff_wf
            cv._explicit_white_frame = True
        if eff_cf is not None:
            cv.center_in_frame = eff_cf
            cv._explicit_center_in_frame = True
    else:
        eff_use_prefs = True if eff_prefs_raw is None else bool(eff_prefs_raw)
        slide_sec = cv_opts.get("section_title")
        slide_title = cv_opts.get("title")
        slide_sub = cv_opts.get("subtitle")
        if (
            eff_preset.strip().lower().replace("-", "_") in ("slide_16_9", "slide", "ppt", "ppt_16_9", "16_9")
            and any(v is not None and str(v).strip() for v in (slide_sec, slide_title, slide_sub))
        ):
            cv = Canvas.for_slide(
                str(slide_sec or ""),
                title=str(slide_title or ""),
                subtitle=str(slide_sub or ""),
                accent_color=str(cv_opts.get("accent_color", "#004080")),
                subtitle_color=str(cv_opts.get("subtitle_color", "#094AB4")),
                doc_id=spec.get("doc_id") or cv_opts.get("doc_id"),
                use_local_prefs=eff_use_prefs,
            )
            if cv_opts.get("bond_length") is not None:
                cv.bond_length = float(cv_opts["bond_length"])
            if cv_opts.get("label_size") is not None:
                cv.label_size = float(cv_opts["label_size"])
            if cv_opts.get("caption_size") is not None:
                cv.caption_size = float(cv_opts["caption_size"])
            if cv_opts.get("line_width") is not None:
                cv.line_width = float(cv_opts["line_width"])
            if cv_opts.get("bold_width") is not None:
                cv.bold_width = float(cv_opts["bold_width"])
            if eff_fw is not None:
                cv.frame_width_pt = eff_fw
                cv._explicit_frame_width = True
            if eff_fh is not None:
                cv.frame_height_pt = eff_fh
                cv._explicit_frame_height = True
            if eff_wf is not None:
                cv.white_frame = eff_wf
                cv._explicit_white_frame = True
            if eff_cf is not None:
                cv.center_in_frame = eff_cf
                cv._explicit_center_in_frame = True
        else:
            cv = Canvas(
                preset=eff_preset,
                bond_length=float(cv_opts.get("bond_length", 25.2)),
                label_size=float(cv_opts["label_size"]) if cv_opts.get("label_size") is not None else None,
                caption_size=float(cv_opts["caption_size"]) if cv_opts.get("caption_size") is not None else None,
                line_width=float(cv_opts.get("line_width", 1.59)),
                bold_width=float(cv_opts.get("bold_width", 3.66)),
                frame_width_pt=eff_fw,
                frame_height_pt=eff_fh,
                white_frame=eff_wf,
                center_in_frame=eff_cf,
                doc_id=spec.get("doc_id") or cv_opts.get("doc_id"),
                use_local_prefs=eff_use_prefs,
            )

    mols: Dict[str, Mol] = {}
    handles: Dict[str, HandleLike] = dict(cv._by_id)
    handles.update(cv._named)

    def get_mol(key: Any) -> Mol:
        k = str(key)
        if k in mols:
            return mols[k]
        if k in handles and isinstance(handles[k], ItemHandle):
            return handles[k].mol
        known_m = sorted(set(mols.keys()) | {hk for hk, hv in handles.items() if isinstance(hv, ItemHandle) and hv.kind == "mol"})
        close = difflib.get_close_matches(k, known_m, n=3, cutoff=0.45)
        hint = f" Did you mean {close}?" if close else ""
        raise KeyError(f"Unknown Mol name {k!r}.{hint} Known mols: {known_m}")

    for idx, step in enumerate(ops):
        if not isinstance(step, dict) or not step.get("op"):
            raise ValueError(f"ops[{idx}] must be a dict with an 'op' field.")
        op = str(step["op"]).strip().lower().replace("-", "_")

        if op == "stamp":
            alias = str(step.get("as") or step.get("name") or f"mol_{idx}")
            extra = {
                k: v
                for k, v in step.items()
                if k
                not in {
                    "op", "as", "name", "smiles_or_template", "smiles", "template",
                    "sugar_spec", "subs", "acetals", "anomeric_quat",
                    "conformer", "oxocarbenium_conformer", "dummy_labels", "scaffolds",
                    "protect", "pg", "c1", "c1_dir", "counterion",
                    "keep", "transform", "style_pack", "explicit_heteroatom_me",
                }
            }
            m = Mol.stamp(
                step.get("smiles_or_template"),
                smiles=step.get("smiles"),
                template=step.get("template"),
                sugar_spec=step.get("sugar_spec"),
                subs=step.get("subs"),
                acetals=step.get("acetals"),
                anomeric_quat=step.get("anomeric_quat"),
                conformer=str(step.get("conformer", "auto")),
                oxocarbenium_conformer=str(step.get("oxocarbenium_conformer", "auto")),
                dummy_labels=step.get("dummy_labels"),
                scaffolds=bool(step.get("scaffolds", True)),
                protect=step.get("protect"),
                pg=step.get("pg"),
                c1=step.get("c1"),
                c1_dir=str(step.get("c1_dir", "auto")),
                counterion=step.get("counterion"),
                keep=tuple(step.get("keep") or ("C1",)),
                transform=step.get("transform"),
                style_pack=str(step.get("style_pack", "thesis_minimal")),
                explicit_heteroatom_me=bool(step.get("explicit_heteroatom_me", False)),
                **extra,
            )
            mols[alias] = m

        elif op == "clone":
            src = get_mol(step.get("from") or step.get("src") or step.get("mol"))
            alias = str(step.get("as") or step.get("name") or f"mol_{idx}")
            mols[alias] = src.clone()

        elif op == "markush":
            m = get_mol(step.get("mol") or step.get("target"))
            m.markush(
                label=str(step.get("label", "(OPG)n")),
                keep=tuple(step.get("keep") or ("C1",)),
                color=str(step.get("color", "black")),
                size=float(step.get("size", 13.0)),
            )

        elif op == "protect_oh":
            m = get_mol(step.get("mol") or step.get("target"))
            m.protect_oh(
                str(step.get("pg") or step.get("group") or step.get("protect") or "Bn"),
                keep=tuple(step.get("keep") or ()),
                color=step.get("color"),
            )

        elif op == "swap_group":
            m = get_mol(step.get("mol") or step.get("target"))
            old_g = step.get("old") if step.get("old") is not None else step.get("from")
            new_g = step.get("new") if step.get("new") is not None else step.get("to")
            if not old_g or not new_g:
                raise ValueError("Op 'swap_group' requires 'old'/'from' and 'new'/'to' group labels (e.g. old='OBn', new='OAc').")
            m.swap_group(
                str(old_g),
                str(new_g),
                sites=step.get("sites"),
                color=step.get("color"),
            )

        elif op == "clear_site":
            m = get_mol(step["mol"])
            m.clear_site(str(step["site"]))

        elif op == "clear_charge":
            m = get_mol(step["mol"])
            m.clear_charge(str(step["site"]))

        elif op == "attach":
            m = get_mol(step["mol"])
            grp_val: Union[str, Mol] = (
                get_mol(step["group_mol"]) if step.get("group_mol") is not None else str(step.get("group", ""))
            )
            m.attach(
                str(step["site"]),
                grp_val,
                dir=step.get("dir", "eq"),
                order=step.get("order", 1),
                display=str(step.get("display", "")),
                color=str(step.get("color", "black")),
                length_bl=float(step["length_bl"]) if step.get("length_bl") is not None else None,
                label_size=float(step.get("label_size", 14.0)),
                just=str(step.get("just", "auto")),
                anchor_site=step.get("anchor_site"),
            )

        elif op == "set_label":
            m = get_mol(step["mol"])
            m.set_label(
                str(step.get("target") or step.get("site") or step.get("old_text")),
                str(step.get("text") or step.get("new_text")),
                color=step.get("color"),
                just=step.get("just"),
                size=float(step["size"]) if step.get("size") is not None else None,
                all_matches=bool(step.get("all_matches", False)),
            )

        elif op == "set_label_just":
            m = get_mol(step.get("mol") or step.get("target_mol"))
            m.set_label_just(
                str(step.get("target") or step.get("site") or ""),
                str(step.get("justification") or step.get("just") or "Auto"),
                auto_flip_text=bool(step.get("auto_flip_text", True)),
                all_matches=bool(step.get("all_matches", False)),
            )

        elif op == "set_bond":
            m = get_mol(step.get("mol") or step.get("target_mol"))
            m.set_bond(
                step.get("site") or step.get("bond") or step.get("pair") or "C1",
                str(step.get("style") or step.get("display") or "wavy"),
                target=step.get("target"),
            )

        elif op == "flip_chair":
            m = get_mol(step.get("mol") or step.get("target"))
            m.flip_chair(conformer=step.get("conformer"))

        elif op == "recolor":
            if step.get("target") is not None and str(step["target"]) in handles:
                cv.recolor(_resolve_handle(step["target"], handles), str(step["color"]), sites=step.get("sites"))
            elif step.get("mol") is not None and str(step["mol"]) in mols:
                get_mol(step["mol"]).recolor(str(step["color"]), sites=step.get("sites"))
            else:
                tgt = step.get("target") or step.get("mol")
                cv.recolor(_resolve_handle(tgt, handles), str(step["color"]), sites=step.get("sites"))

        elif op == "dim":
            col = str(step.get("color", "#808080"))
            if step.get("target") is not None and str(step["target"]) in handles:
                cv.dim(_resolve_handle(step["target"], handles), col)
            elif step.get("mol") is not None and str(step["mol"]) in mols:
                get_mol(step["mol"]).dim(col)
            else:
                tgt = step.get("target") or step.get("mol")
                cv.dim(_resolve_handle(tgt, handles), col)

        elif op == "show_terminal_me":
            m = get_mol(step.get("mol") or step.get("target"))
            m.show_terminal_me(
                include_alkene_ch2=bool(step.get("include_alkene_ch2", False)),
                label_size=float(step["label_size"]) if step.get("label_size") is not None else None,
            )

        elif op == "decorate":
            m = get_mol(step.get("mol") or step.get("target"))
            pos_v = step.get("pos", "auto")
            if isinstance(pos_v, list) and len(pos_v) == 2:
                pos_v = (float(pos_v[0]), float(pos_v[1]))
            m.decorate(
                str(step["site"]),
                str(step["kind"]),
                pos=pos_v,
                color=str(step.get("color", "black")),
                size=float(step["size"]) if step.get("size") is not None else None,
                radius=float(step["radius"]) if step.get("radius") is not None else None,
                length_bl=float(step["length_bl"]) if step.get("length_bl") is not None else None,
                orbital_type=step.get("orbital_type"),
            )

        elif op == "truncate":
            m = get_mol(step.get("mol") or step.get("target"))
            m.truncate(
                str(step["site"]),
                dir=step.get("dir", "auto"),
                replace=step.get("replace"),
                keep_atom=bool(step.get("keep_atom", False)),
                display=str(step.get("display", "")),
                length_bl=float(step.get("length_bl", 0.90)),
                wave_len_bl=float(step.get("wave_len_bl", 0.78)),
                color=step.get("color"),
                line_width=float(step["line_width"]) if step.get("line_width") is not None else None,
            )

        elif op == "flip_h":
            get_mol(step.get("mol") or step.get("target")).flip_h(preserve_stereo=bool(step.get("preserve_stereo", True)))

        elif op == "flip_v":
            get_mol(step.get("mol") or step.get("target")).flip_v(preserve_stereo=bool(step.get("preserve_stereo", True)))

        elif op == "rotate":
            get_mol(step.get("mol") or step.get("target")).rotate(float(step.get("deg", 0.0)))

        elif op == "place":
            m = get_mol(step.get("mol") or step.get("target"))
            alias = step.get("as") or step.get("name")
            at_p = _resolve_xy_anchor(step, handles) if step.get("at") is not None else None
            x_val = float(step["x"]) if step.get("x") is not None else (at_p[0] if at_p is not None else None)
            y_val = float(step["y"]) if step.get("y") is not None else (at_p[1] if at_p is not None else None)
            h = cv.place(
                m,
                name=str(alias) if alias else None,
                at=at_p if (step.get("x") is None and step.get("y") is None and isinstance(step.get("at"), str)) else None,
                x=x_val if not isinstance(step.get("at"), str) else None,
                y=y_val if not isinstance(step.get("at"), str) else None,
                right_of=_resolve_handle(step["right_of"], handles) if step.get("right_of") is not None else None,
                left_of=_resolve_handle(step["left_of"], handles) if step.get("left_of") is not None else None,
                below=_resolve_handle(step["below"], handles) if step.get("below") is not None else None,
                above=_resolve_handle(step["above"], handles) if step.get("above") is not None else None,
                align_ring_y=_resolve_handle_or_float(step.get("align_ring_y"), handles, attr="ring_cy"),
                align_y=_resolve_handle_or_float(step.get("align_y"), handles, attr="cy"),
                align_left=_resolve_handle_or_float(step.get("align_left"), handles, attr="left"),
                align_right=_resolve_handle_or_float(step.get("align_right"), handles, attr="right"),
                align_cx=_resolve_handle_or_float(step.get("align_cx"), handles, attr="cx"),
                gap=float(step.get("gap", 24.0)),
                semantic_role=step.get("semantic_role") or step.get("role"),
                tags=step.get("tags"),
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        elif op == "move":
            cv.move(
                _resolve_handle(step["target"], handles),
                dx=float(step.get("dx", 0.0)),
                dy=float(step.get("dy", 0.0)),
            )

        elif op == "set_text":
            cv.set_text(
                _resolve_handle(step["target"], handles),
                content=step.get("content") if "content" in step else step.get("text"),
                above=step.get("above"),
                below=step.get("below"),
                size=float(step["size"]) if step.get("size") is not None else None,
                bold=bool(step["bold"]) if step.get("bold") is not None else None,
                italic=bool(step["italic"]) if step.get("italic") is not None else None,
                color=step.get("color"),
                just=step.get("just"),
            )

        elif op == "set_style":
            cv.set_style(
                _resolve_handle(step["target"], handles),
                size=float(step["size"]) if step.get("size") is not None else None,
                label_size=float(step["label_size"]) if step.get("label_size") is not None else None,
                color=step.get("color"),
                line_width=float(step["line_width"]) if step.get("line_width") is not None else None,
                bold=bool(step["bold"]) if step.get("bold") is not None else None,
                italic=bool(step["italic"]) if step.get("italic") is not None else None,
                just=step.get("just"),
                semantic_role=step.get("semantic_role") if "semantic_role" in step else step.get("role"),
                tags=step.get("tags"),
            )

        elif op == "set_role":
            cv.set_role(
                _resolve_handle(step["target"], handles),
                step.get("semantic_role") if "semantic_role" in step else step.get("role"),
                tags=step.get("tags"),
            )

        elif op == "remove":
            removed = cv.remove(_resolve_handle(step["target"], handles))
            for rid in removed:
                handles.pop(rid, None)

        elif op == "align":
            tgts = _resolve_targets(step, handles, op_name="align")
            cv.align(tgts, mode=str(step.get("mode", "ring_y")))

        elif op == "distribute":
            tgts = _resolve_targets(step, handles, op_name="distribute")
            cv.distribute(tgts, axis=str(step.get("axis", "x")))

        elif op == "group":
            alias = str(step.get("as") or step.get("name") or f"group_{idx}")
            members = _resolve_targets(step, handles, op_name="group")
            handles[alias] = cv.group(members, name=alias)

        elif op == "bracket":
            tgts_b = _resolve_targets(step, handles, op_name="bracket")
            tgt = tgts_b[0] if len(tgts_b) == 1 else tgts_b
            alias = step.get("as") or step.get("name")
            h = cv.bracket(
                tgt,
                charge=str(step.get("charge", "")),
                pad_x=float(step.get("pad_x", 12.0)),
                pad_y=float(step.get("pad_y", 12.0)),
                pad_left=float(step["pad_left"]) if step.get("pad_left") is not None else None,
                pad_right=float(step["pad_right"]) if step.get("pad_right") is not None else None,
                pad_top=float(step["pad_top"]) if step.get("pad_top") is not None else None,
                pad_bottom=float(step["pad_bottom"]) if step.get("pad_bottom") is not None else None,
                lip=float(step.get("lip", 7.0)),
                color=str(step.get("color", "black")),
                line_width=float(step.get("line_width", 1.4)),
                name=str(alias) if alias else None,
                semantic_role=step.get("semantic_role") or step.get("role") or "bracket",
                tags=step.get("tags"),
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        elif op == "arrow":
            alias = step.get("as") or step.get("name")
            ep_src, ep_dst = _resolve_endpoints(step, handles, op_name="arrow", as_points=False)
            h = cv.arrow(
                ep_src,
                ep_dst,
                above=step.get("above"),
                below=step.get("below"),
                style=str(step.get("style", "solid")),
                paths=step.get("paths"),
                color=str(step.get("color", "black")),
                gap=float(step.get("gap", 16.0)),
                dy_src=float(step.get("dy_src", 0.0)),
                dy_dst=float(step.get("dy_dst", 0.0)),
                label_size=float(step["label_size"]) if step.get("label_size") is not None else None,
                label_dx=float(step.get("label_dx", 0.0)),
                label_dy_above=float(step.get("label_dy_above", 0.0)),
                label_dy_below=float(step.get("label_dy_below", 0.0)),
                line_width=float(step.get("line_width", 1.4)),
                head_size=int(step.get("head_size", 850)),
                line_gap=float(step["line_gap"]) if step.get("line_gap") is not None else None,
                parallel_sep=float(step.get("parallel_sep", 13.5)),
                name=str(alias) if alias else None,
                semantic_role=step.get("semantic_role") or step.get("role") or "reaction_arrow",
                tags=step.get("tags"),
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        elif op == "step":
            alias = step.get("as") or step.get("name")
            m = get_mol(step.get("mol") or step.get("next_mol"))
            h = cv.step(
                _resolve_handle(step.get("src") if step.get("src") is not None else step["from"], handles),
                m,
                name=str(alias) if alias else None,
                above=step.get("above"),
                below=step.get("below"),
                style=str(step.get("style", "solid")),
                paths=step.get("paths"),
                color=str(step.get("color", "black")),
                bracket=bool(step.get("bracket", False)),
                bracket_charge=str(step.get("bracket_charge", "")),
                pad_x=float(step.get("pad_x", 12.0)),
                pad_top=float(step["pad_top"]) if step.get("pad_top") is not None else None,
                pad_bottom=float(step["pad_bottom"]) if step.get("pad_bottom") is not None else None,
                min_arrow=float(step.get("min_arrow", 82.0)),
                gap=float(step.get("gap", 18.0)),
                label_size=float(step["label_size"]) if step.get("label_size") is not None else None,
                parallel_sep=float(step.get("parallel_sep", 13.5)),
                semantic_role=step.get("semantic_role") or step.get("role"),
                tags=step.get("tags"),
                arrow_name=step.get("arrow_name"),
                arrow_role=step.get("arrow_role") or "reaction_arrow",
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        elif op == "curved_arrow":
            alias = step.get("as") or step.get("name")
            p_src, p_dst = _resolve_endpoints(step, handles, op_name="curved_arrow", as_points=True)
            h = cv.curved_arrow(
                p_src,
                p_dst,
                style=str(step.get("style", "full")),
                bend=float(step.get("bend", 24.0)),
                color=str(step.get("color", "black")),
                line_width=float(step.get("line_width", 1.35)),
                head_size=int(step.get("head_size", 800)),
                name=str(alias) if alias else None,
                semantic_role=step.get("semantic_role") or step.get("role") or "curved_arrow",
                tags=step.get("tags"),
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        elif op == "arc_arrow":
            alias = step.get("as") or step.get("name")
            ep_src, ep_dst = _resolve_endpoints(step, handles, op_name="arc_arrow", as_points=False)
            h = cv.arc_arrow(
                ep_src,
                ep_dst,
                sagitta=float(step["sagitta"]) if step.get("sagitta") is not None else None,
                bulge=float(step["bulge"]) if step.get("bulge") is not None else None,
                cw=bool(step.get("cw", True)),
                style=str(step.get("style", "full")),
                arrowhead=step.get("arrowhead"),
                tail_head=str(step.get("tail_head", "")),
                dashed=bool(step.get("dashed", False)),
                color=str(step.get("color", "black")),
                line_width=float(step.get("line_width", 1.45)),
                head_size=int(step.get("head_size", 850)),
                pad=float(step.get("pad", 10.0)),
                label=step.get("label"),
                label_t=float(step.get("label_t", 0.5)),
                label_offset=float(step.get("label_offset", 14.0)),
                label_side=str(step.get("label_side", "outside")),
                label_color=step.get("label_color"),
                label_size=float(step["label_size"]) if step.get("label_size") is not None else None,
                label_bold=bool(step.get("label_bold", False)),
                name=str(alias) if alias else None,
                semantic_role=step.get("semantic_role") or step.get("role") or "cycle_arc",
                tags=step.get("tags"),
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        elif op in ("branch_at", "branch_from"):
            alias = step.get("as") or step.get("name")
            arc_ref = step.get("arc") or step.get("parent") or step.get("on")
            if arc_ref is None:
                raise ValueError(f"{op} requires 'arc' naming an existing arc_arrow handle.")
            arc_h = _resolve_handle(arc_ref, handles)
            raw_to = step["to"] if step.get("to") is not None else step.get("dst")
            raw_from = step["from"] if step.get("from") is not None else (step["from_pt"] if step.get("from_pt") is not None else step.get("src"))
            ep_to = _resolve_point_or_handle(raw_to, handles) if raw_to is not None else None
            ep_from = _resolve_point_or_handle(raw_from, handles) if raw_from is not None else None
            h = cv.branch_at(
                arc_h,
                float(step.get("t", 0.5)),
                to=ep_to,
                from_pt=ep_from,
                direction=str(step.get("direction", "auto")),
                sagitta=float(step["sagitta"]) if step.get("sagitta") is not None else None,
                bulge=float(step["bulge"]) if step.get("bulge") is not None else None,
                cw=bool(step["cw"]) if step.get("cw") is not None else None,
                style=str(step.get("style", "full")),
                arrowhead=step.get("arrowhead"),
                dashed=bool(step.get("dashed", False)),
                color=step.get("color"),
                line_width=float(step["line_width"]) if step.get("line_width") is not None else None,
                head_size=int(step["head_size"]) if step.get("head_size") is not None else None,
                pad=float(step.get("pad", 10.0)),
                label=step.get("label"),
                label_t=float(step.get("label_t", 0.5)),
                label_offset=float(step.get("label_offset", 14.0)),
                label_side=str(step.get("label_side", "outside")),
                label_color=step.get("label_color"),
                label_size=float(step["label_size"]) if step.get("label_size") is not None else None,
                label_bold=bool(step.get("label_bold", False)),
                name=str(alias) if alias else None,
                semantic_role=step.get("semantic_role") or step.get("role") or "cycle_branch",
                tags=step.get("tags"),
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        elif op == "text":
            alias = step.get("as") or step.get("name")
            at_val = _resolve_xy_anchor(step, handles)
            btw_val = None
            if step.get("between") is not None:
                b0, b1 = step["between"]
                btw_val = (_resolve_handle(b0, handles), _resolve_handle(b1, handles))
            h = cv.text(
                str(step.get("content") or step.get("text") or ""),
                at=at_val,
                below=_resolve_handle(step["below"], handles) if step.get("below") is not None else None,
                above=_resolve_handle(step["above"], handles) if step.get("above") is not None else None,
                between=btw_val,
                right_of=_resolve_handle(step["right_of"], handles) if step.get("right_of") is not None else None,
                left_of=_resolve_handle(step["left_of"], handles) if step.get("left_of") is not None else None,
                align_left=_resolve_handle_or_float(step.get("align_left"), handles, attr="left"),
                align_right=_resolve_handle_or_float(step.get("align_right"), handles, attr="right"),
                align_cx=_resolve_handle_or_float(step.get("align_cx"), handles, attr="cx"),
                align_y=_resolve_handle_or_float(step.get("align_y"), handles, attr="cy"),
                align_ring_y=_resolve_handle_or_float(step.get("align_ring_y"), handles, attr="ring_cy"),
                gap=float(step.get("gap", 14.0)),
                size=float(step["size"]) if step.get("size") is not None else None,
                bold=bool(step.get("bold", False)),
                italic=bool(step.get("italic", False)),
                color=str(step.get("color", "black")),
                just=step.get("just"),
                line_height=float(step["line_height"]) if step.get("line_height") is not None else None,
                dx=float(step.get("dx", 0.0)),
                dy=float(step.get("dy", 0.0)),
                name=str(alias) if alias else None,
                semantic_role=step.get("semantic_role") or step.get("role"),
                tags=step.get("tags"),
                auto_chem=bool(step.get("auto_chem", True)),
                literal=bool(step.get("literal", False)),
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        elif op == "divider":
            alias = step.get("as") or step.get("name")
            btw_val = None
            if step.get("between") is not None:
                b0, b1 = step["between"]
                btw_val = (_resolve_handle(b0, handles), _resolve_handle(b1, handles))
            h = cv.divider(
                between=btw_val,
                orient=str(step.get("orient", "h")),
                x=float(step["x"]) if step.get("x") is not None else None,
                y=float(step["y"]) if step.get("y") is not None else None,
                x0=float(step["x0"]) if step.get("x0") is not None else None,
                x1=float(step["x1"]) if step.get("x1") is not None else None,
                y0=float(step["y0"]) if step.get("y0") is not None else None,
                y1=float(step["y1"]) if step.get("y1") is not None else None,
                pad=float(step.get("pad", 0.0)),
                span=step.get("span"),
                color=str(step.get("color", "black")),
                line_width=float(step.get("line_width", 0.9)),
                dashed=bool(step.get("dashed", False)),
                name=str(alias) if alias else None,
                semantic_role=step.get("semantic_role") or step.get("role") or "divider",
                tags=step.get("tags"),
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        elif op == "box":
            alias = step.get("as") or step.get("name")
            resolved_targets = _resolve_targets(step, handles, op_name="box", required=False) or None
            bounds_val = tuple(float(v) for v in step["bounds"]) if step.get("bounds") is not None else None
            at_val = _resolve_xy_anchor(step, handles)
            h = cv.box(
                resolved_targets,
                bounds=bounds_val,
                at=at_val,
                width=float(step["width"]) if step.get("width") is not None else None,
                height=float(step["height"]) if step.get("height") is not None else None,
                padding=float(step.get("padding", 12.0)),
                pad_x=float(step["pad_x"]) if step.get("pad_x") is not None else None,
                pad_y=float(step["pad_y"]) if step.get("pad_y") is not None else None,
                fill=step.get("fill"),
                border=step.get("border", "#94A3B8"),
                line_width=float(step.get("line_width", 1.2)),
                dashed=bool(step.get("dashed", False)),
                rounded=bool(step.get("rounded", True)),
                corner_radius=float(step.get("corner_radius", 600.0)),
                shadow=bool(step.get("shadow", False)),
                layer=str(step.get("layer", "background")),
                label=step.get("label"),
                label_pos=str(step.get("label_pos", "auto")),
                label_color=str(step.get("label_color", "black")),
                label_size=float(step["label_size"]) if step.get("label_size") is not None else None,
                label_bold=bool(step.get("label_bold", True)),
                name=str(alias) if alias else None,
                semantic_role=step.get("semantic_role") or step.get("role"),
                tags=step.get("tags"),
                auto_chem=bool(step.get("auto_chem", True)),
                literal=bool(step.get("literal", False)),
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        elif op == "sphere":
            alias = step.get("as") or step.get("name")
            at_val = _resolve_xy_anchor(step, handles)
            h = cv.sphere(
                at=at_val,
                label=step.get("label"),
                radius=float(step["radius"]) if step.get("radius") is not None else None,
                color=str(step.get("color", "#F5E3E3")),
                border=step.get("border"),
                line_width=float(step.get("line_width", 1.0)),
                orbital_type=str(step.get("orbital_type", "sShaded")),
                label_color=str(step.get("label_color", "black")),
                label_size=float(step["label_size"]) if step.get("label_size") is not None else None,
                label_bold=bool(step.get("label_bold", True)),
                right_of=_resolve_handle(step["right_of"], handles) if step.get("right_of") is not None else None,
                left_of=_resolve_handle(step["left_of"], handles) if step.get("left_of") is not None else None,
                below=_resolve_handle(step["below"], handles) if step.get("below") is not None else None,
                above=_resolve_handle(step["above"], handles) if step.get("above") is not None else None,
                gap=float(step.get("gap", 12.0)),
                layer=str(step.get("layer", "foreground")),
                name=str(alias) if alias else None,
                semantic_role=step.get("semantic_role") or step.get("role") or "sphere",
                tags=step.get("tags"),
                auto_chem=bool(step.get("auto_chem", True)),
                literal=bool(step.get("literal", False)),
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        elif op == "fragment_badge":
            alias = step.get("as") or step.get("name")
            m_ref = get_mol(step.get("mol") or step.get("target"))
            at_val = _resolve_xy_anchor(step, handles)
            h = cv.fragment_badge(
                str(step.get("label", "")),
                m_ref,
                symbol=str(step.get("symbol", "≡")),
                at=at_val,
                right_of=_resolve_handle(step["right_of"], handles) if step.get("right_of") is not None else None,
                left_of=_resolve_handle(step["left_of"], handles) if step.get("left_of") is not None else None,
                below=_resolve_handle(step["below"], handles) if step.get("below") is not None else None,
                above=_resolve_handle(step["above"], handles) if step.get("above") is not None else None,
                align_cx=_resolve_handle_or_float(step.get("align_cx"), handles, attr="cx"),
                align_y=_resolve_handle_or_float(step.get("align_y"), handles, attr="cy"),
                align_x=str(step.get("align_x", "center")),
                gap=float(step.get("gap", 16.0)),
                inner_gap=float(step.get("inner_gap", 10.0)),
                label_size=float(step["label_size"]) if step.get("label_size") is not None else None,
                label_bold=bool(step.get("label_bold", True)),
                label_color=str(step.get("label_color", "black")),
                sphere=bool(step.get("sphere", False)),
                sphere_color=str(step.get("sphere_color", "#F5E3E3")),
                sphere_radius=float(step["sphere_radius"]) if step.get("sphere_radius") is not None else None,
                sphere_border=step.get("sphere_border"),
                box=bool(step.get("box", True)),
                box_padding=float(step.get("box_padding", 10.0)),
                box_pad_x=float(step["box_pad_x"]) if step.get("box_pad_x") is not None else None,
                box_pad_y=float(step["box_pad_y"]) if step.get("box_pad_y") is not None else None,
                box_fill=step.get("box_fill", "#FFFFFF"),
                box_border=step.get("box_border", "#CBD5E1"),
                box_line_width=float(step.get("box_line_width", 1.1)),
                box_dashed=bool(step.get("box_dashed", False)),
                box_rounded=bool(step.get("box_rounded", True)),
                truncate_site=step.get("truncate_site"),
                truncate_dir=step.get("truncate_dir", "auto"),
                truncate_replace=step.get("truncate_replace"),
                truncate_keep_atom=bool(step.get("truncate_keep_atom", False)),
                name=str(alias) if alias else None,
                semantic_role=step.get("semantic_role") or step.get("role") or "fragment_badge",
                tags=step.get("tags"),
                auto_chem=bool(step.get("auto_chem", True)),
                literal=bool(step.get("literal", False)),
            )
            badge_key = str(alias) if alias else f"fragment_badge_{idx}"
            handles[badge_key] = h
            if getattr(h, "id", None):
                handles[str(h.id)] = h

        elif op == "table":
            alias = step.get("as") or step.get("name")
            at_val = _resolve_xy_anchor(step, handles)
            h = cv.table(
                headers=step.get("headers") or [],
                rows=step.get("rows") or [],
                below=_resolve_handle(step["below"], handles) if step.get("below") is not None else None,
                above=_resolve_handle(step["above"], handles) if step.get("above") is not None else None,
                right_of=_resolve_handle(step["right_of"], handles) if step.get("right_of") is not None else None,
                left_of=_resolve_handle(step["left_of"], handles) if step.get("left_of") is not None else None,
                at=at_val,
                gap=float(step.get("gap", 20.0)),
                align_x=str(step.get("align_x", "center")),
                style=str(step.get("style", "three_line")),
                two_column=step.get("two_column", "auto"),
                split_after=int(step.get("split_after", 10)),
                col_aligns=step.get("col_aligns"),
                col_widths=step.get("col_widths"),
                title=step.get("title"),
                footnotes=step.get("footnotes"),
                highlight_rows=step.get("highlight_rows"),
                size=float(step["size"]) if step.get("size") is not None else None,
                header_size=float(step["header_size"]) if step.get("header_size") is not None else None,
                footnote_size=float(step["footnote_size"]) if step.get("footnote_size") is not None else None,
                header_bg=str(step.get("header_bg", "#EDEDED")),
                highlight_bg=str(step.get("highlight_bg", "#EFF5FB")),
                monochrome=bool(step.get("monochrome", False)),
                color=str(step.get("color", "black")),
                rule_width=float(step.get("rule_width", 1.25)),
                mid_rule_width=float(step.get("mid_rule_width", 0.85)),
                col_pad_x=float(step.get("col_pad_x", 14.0)),
                row_pad_y=float(step.get("row_pad_y", 5.5)),
                gutter_x=float(step.get("gutter_x", 24.0)),
                min_width=float(step["min_width"]) if step.get("min_width") is not None else None,
                name=str(alias) if alias else None,
                semantic_role=step.get("semantic_role") or step.get("role") or "screening_table",
                tags=step.get("tags"),
            )
            handles[h.id] = h
            if alias:
                handles[str(alias)] = h

        else:
            close_ops = difflib.get_close_matches(op, list(_KNOWN_OPS), n=3, cutoff=0.45)
            hint = f" Did you mean {close_ops}?" if close_ops else ""
            raise ValueError(
                f"Unknown Workbench op {op!r} at ops[{idx}].{hint} Supported ops: {', '.join(_KNOWN_OPS)}."
            )

    target_out = out_cdxml if out_cdxml is not None else (spec.get("output") or spec.get("out_cdxml"))
    if not target_out:
        raise ValueError("Output CDXML path must be provided via argument or spec['output'].")

    res = cv.save(
        target_out,
        emit_cdx=bool(spec.get("emit_cdx", True)) if emit_cdx is None else bool(emit_cdx),
        emit_png=bool(spec.get("emit_png", True)) if emit_png is None else bool(emit_png),
        emit_svg=bool(spec.get("emit_svg", False)) if emit_svg is None else bool(emit_svg),
        emit_doc=bool(spec.get("emit_doc", False)) if emit_doc is None else bool(emit_doc),
        width_px=int(width_px if width_px is not None else spec.get("width_px", 2400)),
        margin_pt=float(margin_pt if margin_pt is not None else spec.get("margin_pt", 24.0)),
        margin_px=int(margin_px if margin_px is not None else spec.get("margin_px", 42)),
        frame_width_pt=eff_fw,
        frame_height_pt=eff_fh,
        white_frame=eff_wf,
        center_in_frame=eff_cf,
    )
    mols_summary: Dict[str, str] = {}
    for alias, m_obj in mols.items():
        info = m_obj.inspect()
        if info.get("summary"):
            mols_summary[alias] = str(info["summary"])
    if mols_summary:
        res["molecules_summary"] = mols_summary
    return res


__all__ = ["run_workbench_ops"]
