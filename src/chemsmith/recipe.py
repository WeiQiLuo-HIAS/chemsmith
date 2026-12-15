"""Unified declarative YAML / JSON recipe loader & renderer shared by CLI and MCP."""

from __future__ import annotations

import json
import os
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

from .canvas.vector_doc import VRect, cdxml_to_vector_doc
from .core.ir import (
    ChemIR,
    DisplayIntent,
    INTENT_KEYS,
    SCENE_TOPLEVEL_OVERRIDE_KEYS,
    ZERO_MOLECULE_SCENE_KINDS,
    ir_apply_protect_oh,
    ir_clear_anomeric_stereo,
    ir_from_generic_haworth,
    ir_from_smiles,
    reject_unknown_keys,
)
from .core.sugar_truth import compile_sugar_spec
from .io.normalizer import (
    _element_visual_bbox,
    _parse_xy,
    _serialize_cdxml,
    _transform_coords_subtree,
    cdxml_to_cdx,
)
from .layout.mol_assembler import assemble_molecule
from .layout.pose_seed import PoseSeed, apply_clone_edits, extract_pose_seed
from .pipeline import draw_from_ir, ir_from_dict
from .render.external import run_external_cdx
from .render.png_renderer import render_png
from .render.preview import render_preview
from .render.svg_renderer import render_svg


_INTENT_KEYS = INTENT_KEYS

_SCENE_TOPLEVEL_OVERRIDE_KEYS = SCENE_TOPLEVEL_OVERRIDE_KEYS

_RECIPE_ALLOWED_KEYS = frozenset({
    "output",
    "out_cdxml",
    "items",
    "smiles",
    "sugar_spec",
    "ir",
    "generic_haworth",
    "clone",
    "edits",
    "intent",
    "style",
    "emit_svg",
    "emit_png",
    "emit_cdx",
    "width_px",
    "canvas_frame_width_pt",
    "frame_width_pt",
    "white_frame",
    "title",
    "subtitle",
    "yield_note",
    "product_note",
    "_base_dir",
    *_INTENT_KEYS,
    *_SCENE_TOPLEVEL_OVERRIDE_KEYS,
})

_ITEM_ALLOWED_KEYS = frozenset({
    "id",
    "clone",
    "edits",
    "smiles",
    "sugar_spec",
    "ir",
    "generic_haworth",
    "title",
    "subtitle",
    "yield",
    "yield_note",
    "product_note",
    "style_role",
    "style_overrides",
    "scaffolds",
    "alkyne_dir",
    "transform",
    "fold_hint",
    "explicit_heteroatom_me",
    "explicit_methyl",
    "terminal_carbons",
    "label_bond_compensation",
    "abbreviate",
    "abbreviate_exclude",
    "bond_styles",
    "wavy_anomeric",
    "protect",
    "face_toward",
    "highlight_atoms",
    "highlight_rings",
    "flip_label",
    "color",
    "balls",
    "substituent_spheres",
    "markush_protect",
    "bracketed",
    "bracket",
    "bracket_charge",
    "bracket_style",
    "oxocarbenium_conformer",
    "conformer",
    "inherit_pose",
    "hero_bond",
    "intent",
    "display_intent",
    "panel_label",
    "panel_header",
    "label",
    "max_box_width_bl",
})


def resolve_item_ir(
    spec: Union[Dict[str, Any], ChemIR],
    *,
    item_registry: Optional[Dict[str, Tuple[ChemIR, Dict[str, Any]]]] = None,
    seed_registry: Optional[Dict[str, PoseSeed]] = None,
) -> ChemIR:
    """Resolve one molecule item dict (smiles / sugar_spec / ir / generic_haworth / clone) into ChemIR."""
    if isinstance(spec, ChemIR):
        return spec
    if "clone" in spec and spec["clone"] is not None:
        src_id = str(spec["clone"]).strip()
        if not item_registry or src_id not in item_registry:
            raise ValueError(f"Unknown clone source id {src_id!r}; must match an earlier item's 'id'.")
        src_ir, src_spec = item_registry[src_id]
        src_seed = (seed_registry or {}).get(src_id) if spec.get("inherit_pose") is not False else None
        cloned_ir, _ = apply_clone_edits(src_ir, src_spec, spec.get("edits") or [], source_seed=src_seed)
        return cloned_ir
    if "generic_haworth" in spec and spec["generic_haworth"] is not None:
        return ir_from_generic_haworth(spec["generic_haworth"])
    if "ir" in spec and spec["ir"] is not None:
        raw = spec["ir"]
        return raw if isinstance(raw, ChemIR) else ir_from_dict(raw)
    if "sugar_spec" in spec and spec["sugar_spec"] is not None:
        out_ir = compile_sugar_spec(spec["sugar_spec"])
    elif "smiles" in spec and spec["smiles"]:
        out_ir = ir_from_smiles(str(spec["smiles"]))
    else:
        raise ValueError("Item must specify one of 'smiles', 'sugar_spec', 'ir', 'generic_haworth', or 'clone'.")
    prot_spec = spec.get("protect")
    if prot_spec is not None and str(prot_spec).strip():
        p_s = str(prot_spec).strip()
        # Only cap free -OH when not a Markush "(OPG)n" crossing pattern
        if "(" not in p_s and ")" not in p_s:
            out_ir = ir_apply_protect_oh(out_ir, p_s)
    bs_spec = spec.get("bond_styles") if isinstance(spec.get("bond_styles"), dict) else {}
    want_wavy_c1 = bool(spec.get("wavy_anomeric")) or any(
        str(k).strip().lower() in ("c1", "anomeric") and str(v).strip().lower() == "wavy"
        for k, v in bs_spec.items()
    )
    if want_wavy_c1:
        out_ir = ir_clear_anomeric_stereo(out_ir)
    return out_ir


def _parse_text_payload(raw_text: str) -> Dict[str, Any]:
    stripped = raw_text.lstrip()
    if stripped.startswith("{"):
        data = json.loads(raw_text)
    else:
        try:
            import yaml
        except ImportError as exc:
            raise ImportError("PyYAML is required for YAML recipes. Install with: pip install 'chemsmith[yaml]'") from exc
        data = yaml.safe_load(raw_text)
    if not isinstance(data, dict):
        raise ValueError("Recipe root must be a YAML/JSON mapping.")
    return data


def load_recipe(source: Union[str, Path, Dict[str, Any]]) -> Dict[str, Any]:
    """Load a recipe from a dict, YAML/JSON file path, or inline YAML/JSON string."""
    if isinstance(source, dict):
        return dict(source)
    if isinstance(source, Path):
        data = _parse_text_payload(source.read_text(encoding="utf-8"))
        data.setdefault("_base_dir", str(source.resolve().parent))
        return data
    if isinstance(source, str):
        p = Path(source)
        if "\n" not in source and p.is_file():
            data = _parse_text_payload(p.read_text(encoding="utf-8"))
            data.setdefault("_base_dir", str(p.resolve().parent))
            return data
        return _parse_text_payload(source)
    raise TypeError(f"Unsupported recipe source type: {type(source).__name__}")


def _extract_intent_dict(data: Dict[str, Any]) -> Dict[str, Any]:
    base = dict(data.get("intent") or {})
    for k in _INTENT_KEYS:
        if k in data and k not in base:
            base[k] = data[k]
    if "style" in data and data["style"] is not None and "style_pack" not in base:
        base["style_pack"] = data["style"]
    scene_overrides = {
        k: data[k]
        for k in _SCENE_TOPLEVEL_OVERRIDE_KEYS
        if k in data and data[k] is not None
    }
    if scene_overrides:
        sc_base = dict(base.get("scene") or {"kind": "single"})
        for k, v in scene_overrides.items():
            sc_base.setdefault(k, v)
        base["scene"] = sc_base
    return base


def normalize_item_captions(
    raw_items: List[Any],
    scene_dict: Dict[str, Any],
    *,
    top_title: Optional[str] = None,
    top_subtitle: Optional[str] = None,
    top_yield_note: Optional[str] = None,
) -> Dict[str, Any]:
    """Validate items[] keys and fold item/top-level title/subtitle/yield/yield_note into scene."""
    sc = dict(scene_dict or {})
    item_titles: List[str] = []
    item_subtitles: List[str] = []
    item_yield_notes: List[str] = []
    item_pmis: List[Dict[str, Any]] = []
    has_it = False
    has_is = False
    has_yn = False
    has_pmi = False
    for idx, it in enumerate(raw_items):
        if isinstance(it, dict):
            reject_unknown_keys(it, _ITEM_ALLOWED_KEYS, f"items[{idx}]")
            gh_d = it.get("generic_haworth") if isinstance(it.get("generic_haworth"), dict) else {}
            t = it.get("title") if it.get("title") is not None else gh_d.get("title")
            sub = it.get("subtitle") if it.get("subtitle") is not None else gh_d.get("subtitle")
            yld = it.get("yield")
            yn_raw = it.get("yield_note") if it.get("yield_note") is not None else it.get("product_note")
            yn_val = str(yn_raw).strip() if yn_raw is not None and str(yn_raw).strip() else ""
            if yn_val:
                has_yn = True
            item_yield_notes.append(yn_val)
            if t is not None and str(t):
                has_it = True
            if sub is not None and str(sub) and yld is not None and str(yld):
                s_val = f"{sub} ({yld})"
            elif sub is not None and str(sub):
                s_val = str(sub)
            elif yld is not None and str(yld):
                s_val = str(yld)
            else:
                s_val = ""
            if s_val:
                has_is = True
            item_titles.append(str(t) if t is not None else "")
            item_subtitles.append(s_val)
            pmi_d: Dict[str, Any] = {}
            for nested_ik in ("intent", "display_intent"):
                nested_val = it.get(nested_ik)
                if nested_val is not None:
                    if not isinstance(nested_val, dict):
                        raise ValueError(f"Field 'items[{idx}].{nested_ik}' must be a dict.")
                    pmi_d.update(nested_val)
            for item_ik in (
                "style_role",
                "style_overrides",
                "scaffolds",
                "alkyne_dir",
                "transform",
                "fold_hint",
                "explicit_heteroatom_me",
                "explicit_methyl",
                "terminal_carbons",
                "label_bond_compensation",
                "abbreviate",
                "abbreviate_exclude",
                "bond_styles",
                "wavy_anomeric",
                "face_toward",
                "highlight_atoms",
                "highlight_rings",
                "flip_label",
                "color",
                "balls",
                "substituent_spheres",
                "markush_protect",
                "bracketed",
                "bracket",
                "bracket_charge",
                "bracket_style",
                "oxocarbenium_conformer",
                "conformer",
                "inherit_pose",
                "hero_bond",
            ):
                if it.get(item_ik) is not None and item_ik not in pmi_d:
                    pmi_d[item_ik] = it[item_ik]
            if pmi_d.get("conformer") is None and pmi_d.get("oxocarbenium_conformer") is not None:
                pmi_d["conformer"] = pmi_d["oxocarbenium_conformer"]
            if pmi_d:
                has_pmi = True
            item_pmis.append(pmi_d)
        else:
            item_titles.append("")
            item_subtitles.append("")
            item_yield_notes.append("")
            item_pmis.append({})

    if has_pmi:
        existing_pmi = list(sc.get("per_molecule_intents") or [])
        merged_pmi: List[Dict[str, Any]] = []
        for idx_p in range(len(item_pmis)):
            base_p = dict(item_pmis[idx_p])
            if idx_p < len(existing_pmi) and isinstance(existing_pmi[idx_p], dict):
                base_p.update(existing_pmi[idx_p])
            merged_pmi.append(base_p)
        if len(existing_pmi) > len(merged_pmi):
            merged_pmi.extend(existing_pmi[len(merged_pmi):])
        sc["per_molecule_intents"] = merged_pmi

    if has_it:
        existing = list(sc.get("titles") or [])
        if not existing:
            sc["titles"] = item_titles
        else:
            merged_t = [existing[i] if i < len(existing) and existing[i] else item_titles[i] for i in range(len(item_titles))]
            if len(existing) > len(merged_t):
                merged_t.extend(existing[len(merged_t):])
            sc["titles"] = merged_t

    if has_is:
        existing_s = list(sc.get("subtitles") or [])
        if not existing_s:
            sc["subtitles"] = item_subtitles
        else:
            merged_s = [existing_s[i] if i < len(existing_s) and existing_s[i] else item_subtitles[i] for i in range(len(item_subtitles))]
            if len(existing_s) > len(merged_s):
                merged_s.extend(existing_s[len(merged_s):])
            sc["subtitles"] = merged_s

    if has_yn:
        existing_yn = list(sc.get("yield_notes") or [])
        if not existing_yn:
            sc["yield_notes"] = item_yield_notes
        else:
            merged_yn = [
                existing_yn[i] if i < len(existing_yn) and existing_yn[i] else item_yield_notes[i]
                for i in range(len(item_yield_notes))
            ]
            if len(existing_yn) > len(merged_yn):
                merged_yn.extend(existing_yn[len(merged_yn):])
            sc["yield_notes"] = merged_yn

    if top_title is not None and str(top_title):
        if str(sc.get("kind", "single")).lower() == "text_card":
            sc.setdefault("title", str(top_title))
        elif not sc.get("titles"):
            sc["titles"] = [str(top_title)]
    if top_subtitle is not None and str(top_subtitle):
        if not sc.get("subtitles"):
            sc["subtitles"] = [str(top_subtitle)]
    if top_yield_note is not None and str(top_yield_note).strip():
        if not sc.get("yield_notes") and not sc.get("yield_note") and not sc.get("product_note"):
            sc["yield_note"] = str(top_yield_note).strip()
    return sc


def _resolve_output_path(
    data: Dict[str, Any],
    out_cdxml: Optional[Union[str, Path]],
    source_path: Optional[Path] = None,
) -> Path:
    if out_cdxml is not None:
        p = Path(out_cdxml)
    else:
        raw_out = data.get("output") or data.get("out_cdxml")
        if not raw_out:
            raise ValueError("Output CDXML path must be provided via argument or recipe 'output' field.")
        p = Path(str(raw_out))
        if not p.is_absolute() and data.get("_base_dir"):
            p = Path(data["_base_dir"]) / p
    if source_path is not None and p.resolve() == source_path.resolve():
        raise ValueError(f"Refusing to overwrite input recipe file: {p}")
    return p


def _ensure_white_color_index(root: ET.Element) -> int:
    """Return 1-based CDXML colortable index (2+) of pure white #FFFFFF, adding it if missing."""
    ct_el = root.find("colortable")
    if ct_el is None:
        ct_el = ET.Element("colortable")
        ET.SubElement(ct_el, "color", {"r": "1.0000", "g": "1.0000", "b": "1.0000"})
        ET.SubElement(ct_el, "color", {"r": "0.0000", "g": "0.0000", "b": "0.0000"})
        root.insert(0, ct_el)
        return 2
    colors = ct_el.findall("color")
    for idx, c_el in enumerate(colors):
        try:
            r = float(c_el.attrib.get("r", "0"))
            g = float(c_el.attrib.get("g", "0"))
            b = float(c_el.attrib.get("b", "0"))
            if r >= 0.99 and g >= 0.99 and b >= 0.99:
                return 2 + idx
        except ValueError:
            continue
    ET.SubElement(ct_el, "color", {"r": "1.0000", "g": "1.0000", "b": "1.0000"})
    return 2 + len(colors)


def _measure_page_ink_bbox(page: ET.Element, default_size: float) -> Tuple[float, float, float, float]:
    """Compute true visual ink bounding box on a CDXML <page>, including implicit heteroatom labels."""
    base_bb = _element_visual_bbox(page, default_size)
    xs: List[float] = []
    ys: List[float] = []
    if base_bb is not None:
        xs.extend([base_bb[0], base_bb[2]])
        ys.extend([base_bb[1], base_bb[3]])
    # Account for implicit heteroatom text extent on unlabeled non-carbon atoms (e.g. O, OH, NH2)
    for n_el in page.iter("n"):
        if n_el.find("t") is not None or "p" not in n_el.attrib:
            continue
        el_s = str(n_el.attrib.get("Element", "6")).strip()
        if el_s not in ("6", "0", ""):
            nx, ny = _parse_xy(n_el.attrib["p"])
            xs.extend([nx - 0.70 * default_size, nx + 0.70 * default_size])
            ys.extend([ny - 0.50 * default_size, ny + 0.50 * default_size])
    if not xs or not ys:
        return (0.0, 0.0, 100.0, 100.0)
    return (min(xs), min(ys), max(xs), max(ys))


def _apply_canvas_frame_lock_to_cdxml(
    cdxml_path: Path,
    *,
    frame_width_pt: float,
    white_frame: bool = True,
    margin_pt: float = 24.0,
) -> Dict[str, Any]:
    """Center a rendered CDXML page horizontally inside [0, frame_width_pt] and inject an invisible white frame."""
    root = ET.parse(str(cdxml_path)).getroot()
    page = root.find("page")
    if page is None:
        return {
            "frame_width_pt": round(float(frame_width_pt), 2),
            "ink_width_pt": 0.0,
            "width_pt": round(float(frame_width_pt), 2),
            "height_pt": 0.0,
            "frame_overflow_warning": None,
        }

    default_size = float(root.attrib.get("LabelSize", "14.0"))
    min_x, min_y, max_x, max_y = _measure_page_ink_bbox(page, default_size)
    ink_w = max(0.0, max_x - min_x)
    ink_h = max(0.0, max_y - min_y)
    fw = float(frame_width_pt)
    frame_overflow_warning: Optional[str] = None

    if ink_w > fw:
        frame_overflow_warning = (
            f"Content width ({ink_w:.1f} pt) exceeds canvas_frame_width_pt ({fw:.1f} pt) "
            f"by {ink_w - fw:.1f} pt."
        )
        dx = float(margin_pt) - min_x
        page_w = max(fw, ink_w + 2.0 * float(margin_pt))
    else:
        dx = 0.5 * (fw - ink_w) - min_x
        page_w = fw

    dy = float(margin_pt) - min_y
    page_h = max(60.0, ink_h + 2.0 * float(margin_pt))

    for ch in list(page):
        _transform_coords_subtree(ch, scale=1.0, dx=dx, dy=dy)

    bb_str = f"0.00 0.00 {page_w:.2f} {page_h:.2f}"
    root.attrib["BoundingBox"] = bb_str
    page.attrib["BoundingBox"] = bb_str
    page.attrib["Width"] = f"{page_w:.2f}"
    page.attrib["Height"] = f"{page_h:.2f}"

    if white_frame:
        white_idx = _ensure_white_color_index(root)
        max_id = 100
        for el in root.iter():
            raw_id = el.attrib.get("id", "")
            if raw_id.isdigit():
                max_id = max(max_id, int(raw_id))
        frame_el = ET.Element(
            "graphic",
            {
                "id": str(max_id + 1),
                "Z": "1",
                "GraphicType": "Rectangle",
                "FillType": "None",
                "LineType": "Solid",
                "BoundingBox": bb_str,
                "color": str(white_idx),
                "LineWidth": "0.60",
            },
        )
        page.insert(0, frame_el)

    xml_text = _serialize_cdxml(root)
    ET.fromstring(xml_text)
    cdxml_path.write_text(xml_text, encoding="utf-8")
    return {
        "frame_width_pt": round(fw, 2),
        "ink_width_pt": round(ink_w, 2),
        "width_pt": round(page_w, 2),
        "height_pt": round(page_h, 2),
        "frame_overflow_warning": frame_overflow_warning,
    }


def render_recipe(
    recipe: Union[str, Path, Dict[str, Any]],
    out_cdxml: Optional[Union[str, Path]] = None,
    *,
    emit_svg: Optional[bool] = None,
    emit_png: Optional[bool] = None,
    emit_cdx: Optional[bool] = None,
    width_px: Optional[int] = None,
    canvas_frame_width_pt: Optional[float] = None,
    white_frame: Optional[bool] = None,
) -> Dict[str, Any]:
    """Compile and render a declarative YAML/JSON recipe into CDXML, SVG, and PNG."""
    source_p = Path(recipe) if isinstance(recipe, (str, Path)) and "\n" not in str(recipe) and Path(recipe).is_file() else None
    data = load_recipe(recipe)
    reject_unknown_keys(data, _RECIPE_ALLOWED_KEYS, "recipe")
    target_out = _resolve_output_path(data, out_cdxml, source_path=source_p)

    intent_dict = _extract_intent_dict(data)

    # Extract canvas_frame_width_pt / white_frame from kwargs, top-level recipe, or scene dict
    # (popping from scene before DisplayIntent.from_dict so strict scene key validation passes cleanly)
    scene_frame_w: Any = None
    scene_white_f: Any = None
    if isinstance(intent_dict.get("scene"), dict):
        sc_copy = dict(intent_dict["scene"])
        for fk in ("canvas_frame_width_pt", "frame_width_pt"):
            if fk in sc_copy:
                val = sc_copy.pop(fk)
                if scene_frame_w is None and val is not None:
                    scene_frame_w = val
        if "white_frame" in sc_copy:
            val = sc_copy.pop("white_frame")
            if val is not None:
                scene_white_f = val
        intent_dict["scene"] = sc_copy

    raw_fw = (
        canvas_frame_width_pt
        if canvas_frame_width_pt is not None
        else (
            data.get("canvas_frame_width_pt")
            if data.get("canvas_frame_width_pt") is not None
            else (data.get("frame_width_pt") if data.get("frame_width_pt") is not None else scene_frame_w)
        )
    )
    eff_frame_w: Optional[float] = float(raw_fw) if raw_fw is not None and float(raw_fw) > 0.0 else None

    raw_wf = (
        white_frame
        if white_frame is not None
        else (data.get("white_frame") if data.get("white_frame") is not None else scene_white_f)
    )
    eff_white_frame: bool = True if raw_wf is None else bool(raw_wf)

    top_yn = data.get("yield_note") if data.get("yield_note") is not None else data.get("product_note")
    raw_items = data.get("items")
    if isinstance(raw_items, list) and raw_items:
        scene_norm = normalize_item_captions(
            raw_items,
            dict(intent_dict.get("scene") or {"kind": "single"}),
            top_title=data.get("title"),
            top_subtitle=data.get("subtitle"),
            top_yield_note=top_yn,
        )
        pmis: List[Dict[str, Any]] = [
            dict(p) if isinstance(p, dict) else {}
            for p in list(scene_norm.get("per_molecule_intents") or [])
        ]
        while len(pmis) < len(raw_items):
            pmis.append({})

        id_to_entry: Dict[str, Tuple[ChemIR, Dict[str, Any], int]] = {}
        id_to_seed: Dict[str, PoseSeed] = {}
        irs: List[ChemIR] = []
        pmis_mutated = False
        base_mol_intent_dict = {k: v for k, v in intent_dict.items() if k != "scene"}

        for idx_it, it in enumerate(raw_items):
            if isinstance(it, dict) and it.get("clone") is not None:
                src_id = str(it["clone"]).strip()
                if src_id not in id_to_entry:
                    raise ValueError(
                        f"Unknown clone source id {src_id!r} in items[{idx_it}]; must match an earlier item's 'id'."
                    )
                src_ir, src_spec, src_idx = id_to_entry[src_id]
                want_inherit = (
                    it.get("inherit_pose") is not False
                    and pmis[idx_it].get("inherit_pose") is not False
                    and intent_dict.get("inherit_pose") is not False
                )
                src_seed: Optional[PoseSeed] = None
                if want_inherit:
                    if src_id not in id_to_seed:
                        src_in_d = dict(base_mol_intent_dict)
                        src_in_d.update(pmis[src_idx])
                        src_in_d["scene"] = {"kind": "single"}
                        src_asm = assemble_molecule(src_ir, intent=DisplayIntent.from_dict(src_in_d))
                        id_to_seed[src_id] = extract_pose_seed(src_asm, src_ir)
                    src_seed = id_to_seed[src_id]

                cloned_ir, edit_ov = apply_clone_edits(
                    src_ir,
                    src_spec,
                    it.get("edits") or [],
                    source_seed=src_seed,
                )
                if edit_ov:
                    cur_pmi = pmis[idx_it]
                    for ek, ev in edit_ov.items():
                        if ek == "highlights":
                            cur_pmi["highlights"] = list(ev) + list(cur_pmi.get("highlights") or [])
                        elif cur_pmi.get(ek) is None:
                            cur_pmi[ek] = ev
                    pmis_mutated = True
                irs.append(cloned_ir)
                if it.get("id") is not None and str(it["id"]).strip():
                    id_to_entry[str(it["id"]).strip()] = (cloned_ir, dict(it), idx_it)
            else:
                ir_i = resolve_item_ir(it)
                irs.append(ir_i)
                if isinstance(it, dict) and it.get("id") is not None and str(it["id"]).strip():
                    id_to_entry[str(it["id"]).strip()] = (ir_i, dict(it), idx_it)

        if pmis_mutated:
            scene_norm["per_molecule_intents"] = pmis
        intent_dict["scene"] = scene_norm
    else:
        if raw_items is not None and not isinstance(raw_items, list):
            raise ValueError("Field 'recipe.items' must be a list.")
        gh_top = data.get("generic_haworth") if isinstance(data.get("generic_haworth"), dict) else {}
        scene_norm = normalize_item_captions(
            [],
            dict(intent_dict.get("scene") or {"kind": "single"}),
            top_title=data.get("title") if data.get("title") is not None else gh_top.get("title"),
            top_subtitle=data.get("subtitle") if data.get("subtitle") is not None else gh_top.get("subtitle"),
            top_yield_note=top_yn,
        )
        if scene_norm:
            intent_dict["scene"] = scene_norm
        intent_obj_check = DisplayIntent.from_dict(intent_dict)
        if str(intent_obj_check.scene.get("kind", "single")).lower() in ZERO_MOLECULE_SCENE_KINDS and not any(
            k in data and data[k] is not None for k in ("smiles", "sugar_spec", "ir", "generic_haworth")
        ):
            irs = []
        else:
            irs = [resolve_item_ir(data)]

    intent = DisplayIntent.from_dict(intent_dict)
    svg_flag = bool(data.get("emit_svg", True)) if emit_svg is None else bool(emit_svg)
    png_flag = bool(data.get("emit_png", True)) if emit_png is None else bool(emit_png)
    cdx_flag = bool(data.get("emit_cdx", False)) if emit_cdx is None else bool(emit_cdx)
    eff_width_px = width_px if width_px is not None else data.get("width_px")

    if eff_frame_w is None:
        return draw_from_ir(
            irs=irs,
            out_cdxml=target_out,
            intent=intent,
            emit_svg=svg_flag,
            emit_png=png_flag,
            emit_cdx=cdx_flag,
            width_px=eff_width_px,
        )

    res = draw_from_ir(
        irs=irs,
        out_cdxml=target_out,
        intent=intent,
        emit_svg=False,
        emit_png=False,
        emit_cdx=False,
        width_px=eff_width_px,
    )
    cdxml_out = Path(res["cdxml"]) if res.get("cdxml") else Path(target_out)
    if not cdxml_out.is_file():
        return res

    lock_meta = _apply_canvas_frame_lock_to_cdxml(
        cdxml_out,
        frame_width_pt=eff_frame_w,
        white_frame=eff_white_frame,
    )
    res["frame_width_pt"] = lock_meta["frame_width_pt"]
    res["ink_width_pt"] = lock_meta["ink_width_pt"]
    res["width_pt"] = lock_meta["width_pt"]
    res["height_pt"] = lock_meta["height_pt"]
    res["frame_overflow_warning"] = lock_meta["frame_overflow_warning"]

    warnings: List[str] = list(res.get("warnings") or [])
    if lock_meta["frame_overflow_warning"]:
        warnings.append(str(lock_meta["frame_overflow_warning"]))

    if cdx_flag:
        if os.environ.get("CHEMSMITH_CDX_CMD", "").strip():
            cdx_res = run_external_cdx(cdxml_out)
            if cdx_res.get("ok"):
                res["cdx"] = cdx_res["path"]
            else:
                res["cdx"] = str(cdxml_to_cdx(cdxml_out))
        else:
            res["cdx"] = str(cdxml_to_cdx(cdxml_out))

    if svg_flag or png_flag:
        if eff_white_frame:
            vdoc = cdxml_to_vector_doc(cdxml_out, pad=0.0)
            if svg_flag:
                res["svg"] = str(render_svg(vdoc, cdxml_out.with_suffix(".svg")))
            if png_flag:
                try:
                    page_w_l = float(lock_meta["width_pt"])
                    page_h_l = float(lock_meta["height_pt"])
                    frame_vr = next(
                        (
                            it
                            for it in vdoc.items
                            if isinstance(it, VRect)
                            and it.fill is None
                            and (it.stroke or "").upper() == "#FFFFFF"
                            and abs((it.x2 - it.x1) - page_w_l) < 1.0
                            and abs((it.y2 - it.y1) - page_h_l) < 1.0
                        ),
                        None,
                    )
                    target_w_px = (
                        int(eff_width_px)
                        if (eff_width_px is not None and int(eff_width_px) > 0)
                        else (960 if page_w_l < 360 else 1800)
                    )
                    render_w_px = (
                        int(round(target_w_px * (vdoc.width / max(1.0, page_w_l))))
                        if frame_vr is not None
                        else target_w_px
                    )
                    png_out = render_png(
                        vdoc,
                        cdxml_out.with_suffix(".png"),
                        width_px=render_w_px,
                        pad_px=0,
                    )
                    png_p = str(png_out)
                    try:
                        from PIL import Image

                        im = Image.open(png_p).convert("RGB")
                        if frame_vr is not None and vdoc.width > 0 and vdoc.height > 0:
                            sx_p = im.width / float(vdoc.width)
                            sy_p = im.height / float(vdoc.height)
                            cx0 = max(0, int(round(frame_vr.x1 * sx_p)))
                            cy0 = max(0, int(round(frame_vr.y1 * sy_p)))
                            cx1 = min(im.width, int(round(frame_vr.x2 * sx_p)))
                            cy1 = min(im.height, int(round(frame_vr.y2 * sy_p)))
                            if cx1 > cx0 and cy1 > cy0:
                                im = im.crop((cx0, cy0, cx1, cy1))
                        exp_h_px = max(1, int(round(target_w_px * (page_h_l / max(1.0, page_w_l)))))
                        if im.width != target_w_px or abs(im.height - exp_h_px) > 1:
                            im = im.resize((target_w_px, exp_h_px), Image.Resampling.LANCZOS)
                        im.save(png_p, dpi=(300, 300))
                    except Exception as exc:
                        warnings.append(f"PNG frame finalize skipped: {exc}")
                    res["png"] = png_p
                except ImportError as exc:
                    warnings.append(str(exc))
        else:
            prev = render_preview(
                cdxml_out,
                emit_svg=svg_flag,
                emit_png=png_flag,
                width_px=eff_width_px,
            )
            res["svg"] = prev.get("svg")
            res["png"] = prev.get("png")
            warnings.extend(prev.get("warnings") or [])

    if warnings:
        res["warnings"] = warnings
    return res
