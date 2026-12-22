"""Local learned preference pack loader, distiller, and cold-start applier (v0.5.1).

Bridges human rationale-annotated edits in `~/.chemsmith/corpus/edit_journal.jsonl`
into declarative, human-editable local preference rules stored at:
    `~/.chemsmith/packs/learned/preferences.json`

Two-layer cold-start adaptation:
1. Deterministic rule engine (`apply_preferences_to_canvas`): safely enforces
   pinned/recurring lab rules on newly created `Canvas` items when defaults are left unset.
2. Rationale-rich preference brief (`format_preference_brief`): supplies a compact,
   human-reasoned checklist to any AI agent via `chemsmith prefs brief` or MCP `chem_catalog`.
"""

from __future__ import annotations

import copy
import hashlib
import json
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .canvas import SCHEMA_VERSION, Canvas, _ArrowItem, _MolItem, _TextItem
from .journal import (
    FEEDBACK_SCOPES,
    _is_long_text,
    _is_neutral_gray,
    _nearby_labels_for_object,
    load_journal,
)
from .paths import get_learned_pack_dir, get_preferences_path
from .rich import normalize_hex_color

_ACTIONABLE_OPS = frozenset({"dim", "recolor", "show_terminal_me", "set_style", "set_frame"})


def _now_iso() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def _empty_preferences() -> Dict[str, Any]:
    return {
        "schema_version": SCHEMA_VERSION,
        "pack_name": "learned",
        "enabled": True,
        "updated_at": None,
        "rules": [],
        "guidance": [],
    }


def load_preferences(
    prefs_path: Optional[Union[str, Path]] = None,
    *,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Load `~/.chemsmith/packs/learned/preferences.json` (returns empty pack if absent)."""
    p = get_preferences_path(prefs_path, home=home)
    if not p.is_file():
        return _empty_preferences()
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return _empty_preferences()
    if not isinstance(data, dict):
        return _empty_preferences()
    out = _empty_preferences()
    out.update(data)
    if not isinstance(out.get("rules"), list):
        out["rules"] = []
    if not isinstance(out.get("guidance"), list):
        out["guidance"] = []
    return out


def save_preferences(
    prefs: Dict[str, Any],
    prefs_path: Optional[Union[str, Path]] = None,
    *,
    home: Optional[Union[str, Path]] = None,
) -> Path:
    """Persist `preferences.json` and ensure `packs/learned/pack.json` manifest exists."""
    p = get_preferences_path(prefs_path, home=home)
    p.parent.mkdir(parents=True, exist_ok=True)
    payload = _empty_preferences()
    payload.update(copy.deepcopy(prefs))
    payload["schema_version"] = SCHEMA_VERSION
    payload["updated_at"] = _now_iso()
    p.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    # Ensure sibling pack.json exists when saving inside packs/learned/
    manifest_p = p.parent / "pack.json"
    if not manifest_p.exists() and p.parent.name == "learned":
        manifest = {
            "name": "learned",
            "version": SCHEMA_VERSION,
            "enabled": True,
            "description": "Locally learned ChemSmith drawing preferences distilled from human edit rationales.",
        }
        manifest_p.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return p


def _stable_rule_id(when: Dict[str, Any], action: Dict[str, Any]) -> str:
    raw = json.dumps({"when": when, "action": action}, sort_keys=True, ensure_ascii=False)
    digest = hashlib.sha1(raw.encode("utf-8")).hexdigest()[:10]
    op = str(action.get("op", "rule")).replace("-", "_")
    return f"pref_{op}_{digest}"


def _event_to_rule_parts(ev: Dict[str, Any]) -> Optional[Tuple[Dict[str, Any], Dict[str, Any]]]:
    """Compile a single journal event into a declarative `(when, action)` pair if actionable."""
    ctx = ev.get("context") or {}
    delta = ev.get("delta") or {}
    op = str(delta.get("op") or "").strip().lower()
    if op not in _ACTIONABLE_OPS:
        return None

    preset = str(ctx.get("preset") or "*")
    target_type = str(ctx.get("target_type") or "")
    role = ctx.get("semantic_role")
    motifs = [str(m) for m in (ctx.get("motifs") or []) if m]
    field = str(delta.get("field") or "")
    after = delta.get("after")

    if op == "dim" and target_type == "mol":
        when: Dict[str, Any] = {"preset": preset, "target_type": "mol"}
        if role:
            when["semantic_role"] = str(role)
        else:
            # Fallback to nearby N.D./failed cues only when no explicit role was tagged
            nearby = " ".join(str(x) for x in (ctx.get("nearby_labels") or [])).lower()
            if "n.d." in nearby or "nd" in nearby.split() or "no signal" in nearby or "failed" in nearby:
                when["nearby_label_contains"] = ["N.D.", "no signal", "failed"]
            else:
                return None
        action = {"op": "dim", "color": normalize_hex_color(str(after or "#808080"))}
        return when, action

    if op == "show_terminal_me" and target_type == "mol":
        when = {"preset": "*", "target_type": "mol"}
        if "diacetonide_furanose" in motifs:
            when["motif"] = "diacetonide_furanose"
        elif "acetonide" in motifs:
            when["motif"] = "acetonide"
        elif "exo_glycal" in motifs:
            when["motif"] = "exo_glycal"
        elif motifs:
            when["motif"] = motifs[0]
        elif role:
            when["semantic_role"] = str(role)
        else:
            return None
        inc_ch2 = bool(after.get("include_alkene_ch2", False)) if isinstance(after, dict) else False
        action = {"op": "show_terminal_me", "include_alkene_ch2": inc_ch2}
        return when, action

    if op == "set_style" and target_type == "arrow" and field == "label_size" and isinstance(after, (int, float)):
        when = {"preset": preset, "target_type": "arrow"}
        if role:
            when["semantic_role"] = str(role)
        if ctx.get("is_long_text") is not None:
            when["is_long_text"] = bool(ctx["is_long_text"])
        action = {"op": "set_style", "label_size": float(after)}
        return when, action

    if op == "set_style" and target_type == "text" and field == "size" and isinstance(after, (int, float)):
        when = {"preset": preset, "target_type": "text"}
        if role:
            when["semantic_role"] = str(role)
        elif ctx.get("is_long_text") is not None:
            when["is_long_text"] = bool(ctx["is_long_text"])
        else:
            return None
        action = {"op": "set_style", "size": float(after)}
        return when, action

    if op == "recolor" and target_type in ("text", "arrow", "mol") and isinstance(after, str):
        if not role:
            return None
        when = {"preset": preset, "target_type": target_type, "semantic_role": str(role)}
        action = {"op": "recolor", "color": normalize_hex_color(after)}
        return when, action

    if op == "set_frame" and target_type == "canvas" and isinstance(after, dict):
        when = {"preset": preset, "target_type": "canvas"}
        action = {
            "op": "set_frame",
            "frame_width_pt": after.get("frame_width_pt"),
            "frame_height_pt": after.get("frame_height_pt"),
            "white_frame": after.get("white_frame"),
            "center_in_frame": after.get("center_in_frame"),
        }
        return when, action

    return None


def promote_preferences_from_journal(
    *,
    journal_path: Optional[Union[str, Path]] = None,
    prefs_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
    min_count: int = 2,
    pin: bool = False,
    scopes: Sequence[str] = ("local_lab_preference", "universal_chemistry_rule"),
) -> Dict[str, Any]:
    """Distill recurring (or pinned) rationale-annotated edits into `~/.chemsmith/packs/learned/preferences.json`."""
    allowed_scopes = set(scopes)
    events = load_journal(journal_path, home=home)
    existing = load_preferences(prefs_path, home=home)

    rules_by_id: Dict[str, Dict[str, Any]] = {
        str(r["rule_id"]): copy.deepcopy(r)
        for r in (existing.get("rules") or [])
        if isinstance(r, dict) and r.get("rule_id")
    }
    guidance_by_key: Dict[str, Dict[str, Any]] = {}
    for g in existing.get("guidance") or []:
        if isinstance(g, dict) and g.get("note"):
            gk = f"{g.get('preset', '*')}|{str(g['note']).strip().lower()}"
            guidance_by_key[gk] = copy.deepcopy(g)

    # Aggregate candidate rules & guidance from eligible journal entries (strictly skipping this_figure_only)
    grouped: Dict[str, Dict[str, Any]] = {}
    for ev in events:
        sc = str(ev.get("scope") or "")
        if sc not in allowed_scopes:
            continue
        rat = ev.get("rationale") or {}
        cats = [str(c) for c in (rat.get("categories") or []) if c]
        note = str(rat.get("note") or "").strip()
        preset = str((ev.get("context") or {}).get("preset") or "*")

        if note:
            gk = f"{preset}|{note.lower()}"
            if gk not in guidance_by_key:
                gid = "guid_" + hashlib.sha1(gk.encode("utf-8")).hexdigest()[:8]
                guidance_by_key[gk] = {
                    "id": gid,
                    "preset": preset,
                    "categories": list(cats),
                    "note": note,
                    "scope": sc,
                    "support_count": 0,
                }
            g_entry = guidance_by_key[gk]
            g_entry["support_count"] = int(g_entry.get("support_count", 0)) + 1
            for c in cats:
                if c not in g_entry["categories"]:
                    g_entry["categories"].append(c)

        compiled = _event_to_rule_parts(ev)
        if compiled is None:
            continue
        when, action = compiled
        rid = _stable_rule_id(when, action)
        if rid not in grouped:
            grouped[rid] = {
                "rule_id": rid,
                "when": when,
                "action": action,
                "scope": sc,
                "support_count": 0,
                "categories": [],
                "notes": [],
            }
        grp = grouped[rid]
        grp["support_count"] += 1
        for c in cats:
            if c not in grp["categories"]:
                grp["categories"].append(c)
        if note and note not in grp["notes"]:
            grp["notes"].append(note)

    eff_min = 1 if pin else max(1, int(min_count))
    promoted_ids: List[str] = []
    for rid, grp in grouped.items():
        if grp["support_count"] < eff_min:
            continue
        prev = rules_by_id.get(rid)
        rule_obj = {
            "rule_id": rid,
            "enabled": True if prev is None else bool(prev.get("enabled", True)),
            "pinned": bool(pin or (prev.get("pinned", False) if prev else False)),
            "support_count": int(grp["support_count"]),
            "scope": grp["scope"],
            "when": grp["when"],
            "action": grp["action"],
            "rationale": {
                "categories": list(grp["categories"]),
                "note": grp["notes"][-1] if grp["notes"] else (prev.get("rationale", {}).get("note", "") if prev else ""),
            },
        }
        rules_by_id[rid] = rule_obj
        promoted_ids.append(rid)

    existing["rules"] = sorted(
        rules_by_id.values(),
        key=lambda r: (not bool(r.get("pinned")), -int(r.get("support_count", 0)), str(r.get("rule_id"))),
    )
    existing["guidance"] = sorted(
        guidance_by_key.values(),
        key=lambda g: (-int(g.get("support_count", 0)), str(g.get("preset", "")), str(g.get("id", ""))),
    )

    saved = save_preferences(existing, prefs_path, home=home)
    return {
        "ok": True,
        "prefs_path": str(saved),
        "promoted_rule_ids": promoted_ids,
        "total_rules": len(existing["rules"]),
        "total_guidance": len(existing["guidance"]),
    }


def pin_preference_rule(
    when: Dict[str, Any],
    action: Dict[str, Any],
    *,
    rationale: Optional[Dict[str, Any]] = None,
    scope: str = "local_lab_preference",
    rule_id: Optional[str] = None,
    prefs_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Manually pin a declarative local preference rule into `preferences.json`."""
    if scope not in FEEDBACK_SCOPES:
        raise ValueError(f"Unknown scope {scope!r}.")
    prefs = load_preferences(prefs_path, home=home)
    rid = str(rule_id or _stable_rule_id(when, action))
    rules = [r for r in (prefs.get("rules") or []) if r.get("rule_id") != rid]
    rat = dict(rationale or {})
    rule_obj = {
        "rule_id": rid,
        "enabled": True,
        "pinned": True,
        "support_count": 1,
        "scope": scope,
        "when": copy.deepcopy(when),
        "action": copy.deepcopy(action),
        "rationale": {
            "categories": list(rat.get("categories") or []),
            "note": str(rat.get("note") or "").strip(),
        },
    }
    rules.append(rule_obj)
    prefs["rules"] = rules
    if rule_obj["rationale"]["note"]:
        note = rule_obj["rationale"]["note"]
        preset = str(when.get("preset") or "*")
        gk = f"{preset}|{note.lower()}"
        existing_g = list(prefs.get("guidance") or [])
        if not any(f"{g.get('preset', '*')}|{str(g.get('note', '')).strip().lower()}" == gk for g in existing_g):
            existing_g.append(
                {
                    "id": "guid_" + hashlib.sha1(gk.encode("utf-8")).hexdigest()[:8],
                    "preset": preset,
                    "categories": list(rule_obj["rationale"]["categories"]),
                    "note": note,
                    "scope": scope,
                    "support_count": 1,
                }
            )
            prefs["guidance"] = existing_g
    saved = save_preferences(prefs, prefs_path, home=home)
    return {"ok": True, "prefs_path": str(saved), "rule": rule_obj}


def _match_str_or_list(expected: Any, actual: Optional[str]) -> bool:
    if expected is None or expected == "*":
        return True
    if actual is None:
        return False
    act = str(actual).strip().lower()
    if isinstance(expected, (list, tuple, set)):
        return any(str(x).strip().lower() in ("*", act) for x in expected)
    return str(expected).strip().lower() == act


def _matches_rule_on_item(
    when: Dict[str, Any],
    *,
    preset: str,
    target_type: str,
    semantic_role: Optional[str],
    motifs: Sequence[str],
    is_long_text: Optional[bool],
    nearby_labels: Sequence[str],
) -> bool:
    if not _match_str_or_list(when.get("preset", "*"), preset):
        return False
    if not _match_str_or_list(when.get("target_type"), target_type):
        return False
    if "semantic_role" in when:
        if not _match_str_or_list(when["semantic_role"], semantic_role):
            return False
    if "motif" in when:
        exp_m = when["motif"]
        m_low = {str(m).strip().lower() for m in motifs}
        if isinstance(exp_m, (list, tuple, set)):
            if not any(str(x).strip().lower() in m_low for x in exp_m):
                return False
        elif str(exp_m).strip().lower() not in m_low:
            return False
    if "is_long_text" in when and when["is_long_text"] is not None:
        if is_long_text is None or bool(when["is_long_text"]) != bool(is_long_text):
            return False
    if "nearby_label_contains" in when:
        tokens = when["nearby_label_contains"]
        if isinstance(tokens, str):
            tokens = [tokens]
        haystack = " ".join(str(x) for x in nearby_labels).lower()
        if not any(str(tok).strip().lower() in haystack for tok in tokens if str(tok).strip()):
            return False
    return True


def apply_preferences_to_canvas(
    canvas: Canvas,
    *,
    prefs: Optional[Dict[str, Any]] = None,
    prefs_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
) -> List[Dict[str, Any]]:
    """Safely apply enabled local preference rules to a Canvas without clobbering explicit overrides."""
    eff_prefs = prefs if prefs is not None else load_preferences(prefs_path, home=home)
    if not eff_prefs or not eff_prefs.get("enabled", True):
        return []
    rules = [r for r in (eff_prefs.get("rules") or []) if isinstance(r, dict) and r.get("enabled", True)]
    if not rules:
        return []

    applied: List[Dict[str, Any]] = []
    # Precompute serialized-like lightweight view only if any rule uses nearby_label_contains
    need_nearby = any("nearby_label_contains" in (r.get("when") or {}) for r in rules)
    obj_views: Dict[str, Dict[str, Any]] = {}
    all_views: List[Dict[str, Any]] = []
    if need_nearby:
        doc_snap = canvas.to_doc()
        all_views = list(doc_snap.get("objects") or [])
        obj_views = {str(o.get("id")): o for o in all_views if o.get("id")}

    # 1. Canvas-level frame rules
    for rule in rules:
        when = rule.get("when") or {}
        action = rule.get("action") or {}
        if str(when.get("target_type", "")) != "canvas":
            continue
        if not _match_str_or_list(when.get("preset", "*"), canvas.preset):
            continue
        if action.get("op") == "set_frame":
            changed = False
            if action.get("frame_width_pt") is not None and not canvas._explicit_frame_width:
                canvas.frame_width_pt = float(action["frame_width_pt"])
                changed = True
            if action.get("frame_height_pt") is not None and not canvas._explicit_frame_height:
                canvas.frame_height_pt = float(action["frame_height_pt"])
                changed = True
            if action.get("white_frame") is not None and not canvas._explicit_white_frame:
                canvas.white_frame = bool(action["white_frame"])
                changed = True
            if action.get("center_in_frame") is not None and not canvas._explicit_center_in_frame:
                canvas.center_in_frame = bool(action["center_in_frame"])
                changed = True
            if changed:
                applied.append({"rule_id": rule["rule_id"], "target_id": "canvas", "op": "set_frame"})

    # 2. Item-level deterministic rules
    for item in canvas._items:
        nearby: List[str] = []
        if need_nearby and item.item_id in obj_views:
            nearby = _nearby_labels_for_object(obj_views[item.item_id], all_views)

        if isinstance(item, _MolItem):
            motifs = list(item.mol.detect_motifs())
            for t in item.tags:
                if t not in motifs:
                    motifs.append(t)
            for rule in rules:
                when = rule.get("when") or {}
                action = rule.get("action") or {}
                if not _matches_rule_on_item(
                    when,
                    preset=canvas.preset,
                    target_type="mol",
                    semantic_role=item.semantic_role,
                    motifs=motifs,
                    is_long_text=None,
                    nearby_labels=nearby,
                ):
                    continue
                op = str(action.get("op") or "")
                if op == "dim":
                    if item.mol.dominant_color() == "#000000":
                        col = normalize_hex_color(str(action.get("color", "#808080")))
                        item.mol.dim(col)
                        applied.append({"rule_id": rule["rule_id"], "target_id": item.item_id, "op": "dim", "color": col})
                elif op == "recolor":
                    if item.mol.dominant_color() == "#000000":
                        col = normalize_hex_color(str(action.get("color", "#000000")))
                        item.mol.recolor(col)
                        applied.append({"rule_id": rule["rule_id"], "target_id": item.item_id, "op": "recolor", "color": col})
                elif op == "show_terminal_me":
                    if not item.mol.has_explicit_terminal_me():
                        inc = bool(action.get("include_alkene_ch2", False))
                        item.mol.show_terminal_me(include_alkene_ch2=inc)
                        applied.append(
                            {
                                "rule_id": rule["rule_id"],
                                "target_id": item.item_id,
                                "op": "show_terminal_me",
                                "include_alkene_ch2": inc,
                            }
                        )

        elif isinstance(item, _ArrowItem):
            is_long = _is_long_text(item.combined_label_text())
            for rule in rules:
                when = rule.get("when") or {}
                action = rule.get("action") or {}
                if not _matches_rule_on_item(
                    when,
                    preset=canvas.preset,
                    target_type="arrow",
                    semantic_role=item.semantic_role,
                    motifs=item.tags,
                    is_long_text=is_long,
                    nearby_labels=nearby,
                ):
                    continue
                op = str(action.get("op") or "")
                if op == "set_style" and action.get("label_size") is not None:
                    override_exp = bool(action.get("override_explicit", False))
                    if (not item.explicit_label_size) or override_exp:
                        target_sz = float(action["label_size"])
                        if abs(item.label_size - target_sz) > 1e-4:
                            canvas.set_style(item.item_id, label_size=target_sz)
                            applied.append(
                                {
                                    "rule_id": rule["rule_id"],
                                    "target_id": item.item_id,
                                    "op": "set_style",
                                    "label_size": target_sz,
                                }
                            )
                elif op == "recolor" and action.get("color"):
                    if item.color == "#000000":
                        col = normalize_hex_color(str(action["color"]))
                        canvas.recolor(item.item_id, col)
                        applied.append({"rule_id": rule["rule_id"], "target_id": item.item_id, "op": "recolor", "color": col})

        elif isinstance(item, _TextItem):
            is_long = _is_long_text(item.plain_text())
            for rule in rules:
                when = rule.get("when") or {}
                action = rule.get("action") or {}
                if not _matches_rule_on_item(
                    when,
                    preset=canvas.preset,
                    target_type="text",
                    semantic_role=item.semantic_role,
                    motifs=item.tags,
                    is_long_text=is_long,
                    nearby_labels=nearby,
                ):
                    continue
                op = str(action.get("op") or "")
                if op == "set_style" and action.get("size") is not None:
                    override_exp = bool(action.get("override_explicit", False))
                    if (not item.explicit_size) or override_exp:
                        target_sz = float(action["size"])
                        if abs(item.size - target_sz) > 1e-4:
                            canvas.set_style(item.item_id, size=target_sz)
                            applied.append(
                                {
                                    "rule_id": rule["rule_id"],
                                    "target_id": item.item_id,
                                    "op": "set_style",
                                    "size": target_sz,
                                }
                            )
                elif op == "recolor" and action.get("color"):
                    if item.dominant_color() == "#000000":
                        col = normalize_hex_color(str(action["color"]))
                        canvas.recolor(item.item_id, col)
                        applied.append({"rule_id": rule["rule_id"], "target_id": item.item_id, "op": "recolor", "color": col})

    canvas.applied_preferences.extend(applied)
    return applied


def toggle_preference_item(
    item_id: str,
    *,
    enabled: Optional[bool] = None,
    prefs_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Enable/disable a learned rule or guidance item by ID."""
    iid = str(item_id).strip()
    prefs = load_preferences(prefs_path, home=home)
    for bucket, key in (("rules", "rule_id"), ("guidance", "id")):
        for entry in prefs.get(bucket) or []:
            if isinstance(entry, dict) and str(entry.get(key)) == iid:
                cur = bool(entry.get("enabled", True))
                entry["enabled"] = (not cur) if enabled is None else bool(enabled)
                saved = save_preferences(prefs, prefs_path, home=home)
                return {"ok": True, "prefs_path": str(saved), "bucket": bucket, "id": iid, "enabled": entry["enabled"]}
    return {"ok": False, "error": f"Preference item {iid!r} not found."}


def delete_preference_item(
    item_id: str,
    *,
    prefs_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Delete a learned rule or guidance item by ID."""
    iid = str(item_id).strip()
    prefs = load_preferences(prefs_path, home=home)
    removed = False
    for bucket, key in (("rules", "rule_id"), ("guidance", "id")):
        orig = list(prefs.get(bucket) or [])
        kept = [e for e in orig if not (isinstance(e, dict) and str(e.get(key)) == iid)]
        if len(kept) < len(orig):
            prefs[bucket] = kept
            removed = True
    if not removed:
        return {"ok": False, "error": f"Preference item {iid!r} not found."}
    saved = save_preferences(prefs, prefs_path, home=home)
    return {"ok": True, "prefs_path": str(saved), "deleted": iid}


def format_preference_brief(
    *,
    preset: Optional[str] = None,
    prefs: Optional[Dict[str, Any]] = None,
    prefs_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
    compact: bool = False,
    max_items: int = 8,
) -> str:
    """Render a compact, rationale-rich lab preference checklist for cold-start AI agents."""
    eff_prefs = prefs if prefs is not None else load_preferences(prefs_path, home=home)
    if not eff_prefs or not eff_prefs.get("enabled", True):
        return "" if compact else "No local learned ChemSmith preferences recorded yet."
    rules = [r for r in (eff_prefs.get("rules") or []) if isinstance(r, dict) and r.get("enabled", True)]
    guidance = [
        g
        for g in (eff_prefs.get("guidance") or [])
        if isinstance(g, dict) and g.get("note") and g.get("enabled", True)
    ]

    if preset:
        rules = [r for r in rules if _match_str_or_list((r.get("when") or {}).get("preset", "*"), preset)]
        guidance = [g for g in guidance if _match_str_or_list(g.get("preset", "*"), preset)]

    if not rules and not guidance:
        return "" if compact else "No local learned ChemSmith preferences recorded yet."

    if compact:
        compact_lines: List[str] = []
        seen_notes: set[str] = set()
        for r in rules:
            if len(compact_lines) >= max(1, int(max_items)):
                break
            when = r.get("when") or {}
            action = r.get("action") or {}
            rat = r.get("rationale") or {}
            note = str(rat.get("note") or "").strip()
            if note:
                seen_notes.add(note.lower())
            when_s = ", ".join(f"{k}={v}" for k, v in when.items())
            act_s = ", ".join(f"{k}={v}" for k, v in action.items())
            compact_lines.append(f"   - [auto] {when_s} -> {act_s}" + (f" ({note})" if note else ""))
        for g in guidance:
            if len(compact_lines) >= max(1, int(max_items)):
                break
            note = str(g.get("note") or "").strip()
            if not note or note.lower() in seen_notes:
                continue
            seen_notes.add(note.lower())
            sc = g.get("preset") or "*"
            compact_lines.append(f"   - [{sc}] {note}")
        return "\n".join(compact_lines)

    lines: List[str] = ["# Active Local ChemSmith Preferences (Learned from Human Edits)"]
    if preset:
        lines.append(f"Preset filter: `{preset}`")

    if rules:
        lines.append("")
        lines.append("## Automatic Rules (Engine-Enforced When Applicable)")
        for r in rules:
            when = r.get("when") or {}
            action = r.get("action") or {}
            rat = r.get("rationale") or {}
            when_s = ", ".join(f"{k}={v}" for k, v in when.items())
            act_s = ", ".join(f"{k}={v}" for k, v in action.items())
            note = str(rat.get("note") or "").strip()
            cats = ", ".join(rat.get("categories") or [])
            tail = f" — Why ({cats}): {note}" if note else ""
            lines.append(f"- When `{when_s}` -> `{act_s}`{tail}")

    if guidance:
        lines.append("")
        lines.append("## Human Style & Chemistry Guidance (Follow When Composing)")
        seen_notes = {str((r.get("rationale") or {}).get("note") or "").strip().lower() for r in rules}
        extra = [g for g in guidance if str(g.get("note", "")).strip().lower() not in seen_notes]
        for g in (extra or guidance):
            cats = ", ".join(g.get("categories") or []) or "general"
            sc = g.get("preset") or "*"
            lines.append(f"- [{sc} | {cats}] {g['note']}")

    return "\n".join(lines)


__all__ = [
    "load_preferences",
    "save_preferences",
    "promote_preferences_from_journal",
    "pin_preference_rule",
    "toggle_preference_item",
    "delete_preference_item",
    "apply_preferences_to_canvas",
    "format_preference_brief",
]
