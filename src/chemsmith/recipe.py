"""Unified declarative YAML / JSON recipe loader & renderer shared by CLI and MCP."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

from .core.ir import (
    ChemIR,
    DisplayIntent,
    INTENT_KEYS,
    SCENE_TOPLEVEL_OVERRIDE_KEYS,
    ZERO_MOLECULE_SCENE_KINDS,
    ir_from_generic_haworth,
    ir_from_smiles,
    reject_unknown_keys,
)
from .core.sugar_truth import compile_sugar_spec
from .pipeline import draw_from_ir, ir_from_dict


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
    "intent",
    "style",
    "emit_svg",
    "emit_png",
    "emit_cdx",
    "width_px",
    "title",
    "subtitle",
    "yield_note",
    "product_note",
    "_base_dir",
    *_INTENT_KEYS,
    *_SCENE_TOPLEVEL_OVERRIDE_KEYS,
})

_ITEM_ALLOWED_KEYS = frozenset({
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
    "color",
    "balls",
    "substituent_spheres",
    "markush_protect",
    "oxocarbenium_conformer",
    "conformer",
    "intent",
    "display_intent",
    "panel_label",
    "panel_header",
    "label",
    "max_box_width_bl",
})


def resolve_item_ir(spec: Union[Dict[str, Any], ChemIR]) -> ChemIR:
    """Resolve one molecule item dict (smiles / sugar_spec / ir / generic_haworth) into ChemIR."""
    if isinstance(spec, ChemIR):
        return spec
    if "generic_haworth" in spec and spec["generic_haworth"] is not None:
        return ir_from_generic_haworth(spec["generic_haworth"])
    if "ir" in spec and spec["ir"] is not None:
        raw = spec["ir"]
        return raw if isinstance(raw, ChemIR) else ir_from_dict(raw)
    if "sugar_spec" in spec and spec["sugar_spec"] is not None:
        return compile_sugar_spec(spec["sugar_spec"])
    if "smiles" in spec and spec["smiles"]:
        return ir_from_smiles(str(spec["smiles"]))
    raise ValueError("Item must specify one of 'smiles', 'sugar_spec', 'ir', or 'generic_haworth'.")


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
                "color",
                "balls",
                "substituent_spheres",
                "markush_protect",
                "oxocarbenium_conformer",
                "conformer",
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


def render_recipe(
    recipe: Union[str, Path, Dict[str, Any]],
    out_cdxml: Optional[Union[str, Path]] = None,
    *,
    emit_svg: Optional[bool] = None,
    emit_png: Optional[bool] = None,
    emit_cdx: Optional[bool] = None,
    width_px: Optional[int] = None,
) -> Dict[str, Any]:
    """Compile and render a declarative YAML/JSON recipe into CDXML, SVG, and PNG."""
    source_p = Path(recipe) if isinstance(recipe, (str, Path)) and "\n" not in str(recipe) and Path(recipe).is_file() else None
    data = load_recipe(recipe)
    reject_unknown_keys(data, _RECIPE_ALLOWED_KEYS, "recipe")
    target_out = _resolve_output_path(data, out_cdxml, source_path=source_p)

    intent_dict = _extract_intent_dict(data)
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
        intent_dict["scene"] = scene_norm
        irs: List[ChemIR] = [resolve_item_ir(it) for it in raw_items]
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

    return draw_from_ir(
        irs=irs,
        out_cdxml=target_out,
        intent=intent,
        emit_svg=svg_flag,
        emit_png=png_flag,
        emit_cdx=cdx_flag,
        width_px=width_px if width_px is not None else data.get("width_px"),
    )
