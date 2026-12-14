"""Semantic Canvas diffing and rationale-annotated edit corpus journal (v0.5.1).

Computes clean, learnable semantic deltas between two `.csmith.json` drafts
(before -> after) and appends structured 4-tuple feedback records:
    (context, delta, rationale, scope)
to a strictly local JSONL journal (`~/.chemsmith/corpus/edit_journal.jsonl`).
"""

from __future__ import annotations

import copy
import json
import math
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union

from .canvas import SCHEMA_VERSION, Canvas
from .paths import get_journal_path, get_trajectories_dir

RATIONALE_CATEGORIES: Tuple[str, ...] = (
    "legibility",
    "visual_hierarchy",
    "chemical_convention",
    "chemistry_fix",
    "layout_balance",
    "group_house_style",
)

FEEDBACK_SCOPES: Tuple[str, ...] = (
    "this_figure_only",
    "local_lab_preference",
    "universal_chemistry_rule",
)

_LONG_TEXT_CHAR_THRESHOLD = 48
_LONG_TEXT_LINE_THRESHOLD = 3


def _now_iso() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def _coerce_doc(doc_or_canvas: Union[Canvas, Dict[str, Any], str, Path]) -> Dict[str, Any]:
    if isinstance(doc_or_canvas, Canvas):
        return doc_or_canvas.to_doc()
    if isinstance(doc_or_canvas, (str, Path)):
        p = Path(doc_or_canvas).expanduser()
        data = json.loads(p.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError(f"Expected JSON object in {p}")
        return data
    if isinstance(doc_or_canvas, dict):
        return doc_or_canvas
    raise TypeError(f"Expected Canvas, dict, or path to .csmith.json; got {type(doc_or_canvas).__name__}")


def _is_neutral_gray(hex_color: str) -> bool:
    c = str(hex_color or "").strip().upper()
    if len(c) == 7 and c.startswith("#"):
        try:
            r = int(c[1:3], 16)
            g = int(c[3:5], 16)
            b = int(c[5:7], 16)
            return max(r, g, b) - min(r, g, b) <= 12 and 80 <= r <= 205
        except ValueError:
            return False
    return False


def _is_long_text(text: Optional[str]) -> bool:
    s = str(text or "").strip()
    if not s:
        return False
    lines = [ln for ln in s.splitlines() if ln.strip()]
    return len(s) >= _LONG_TEXT_CHAR_THRESHOLD or len(lines) >= _LONG_TEXT_LINE_THRESHOLD


def _object_bbox(obj: Dict[str, Any]) -> Optional[Tuple[float, float, float, float]]:
    otype = str(obj.get("type", ""))
    if otype == "mol":
        bb = obj.get("bbox")
        if isinstance(bb, (list, tuple)) and len(bb) == 4:
            return (float(bb[0]), float(bb[1]), float(bb[2]), float(bb[3]))
        pos = obj.get("pos")
        if isinstance(pos, (list, tuple)) and len(pos) == 2:
            x, y = float(pos[0]), float(pos[1])
            return (x, y - 20.0, x + 60.0, y + 20.0)
        return None
    if otype == "text":
        x, y = float(obj.get("x", 0.0)), float(obj.get("y", 0.0))
        sz = float(obj.get("size", 12.0))
        txt = str(obj.get("plain_text") or obj.get("raw_content") or "")
        w = max(12.0, len(txt) * 0.55 * sz)
        just = str(obj.get("just", "Center")).lower()
        if just == "left":
            return (x, y - sz, x + w, y + 0.3 * sz)
        if just == "right":
            return (x - w, y - sz, x, y + 0.3 * sz)
        return (x - 0.5 * w, y - sz, x + 0.5 * w, y + 0.3 * sz)
    if otype == "bracket":
        return (float(obj["x0"]), float(obj["y0"]), float(obj["x1"]), float(obj["y1"]))
    if otype == "divider":
        return (
            min(float(obj["x0"]), float(obj["x1"])),
            min(float(obj["y0"]), float(obj["y1"])),
            max(float(obj["x0"]), float(obj["x1"])),
            max(float(obj["y0"]), float(obj["y1"])),
        )
    if otype == "arrow":
        xs: List[float] = []
        ys: List[float] = []
        for sh in obj.get("shafts") or []:
            xs.extend([float(sh["tail"][0]), float(sh["head"][0])])
            ys.extend([float(sh["tail"][1]), float(sh["head"][1])])
        if xs:
            return (min(xs), min(ys) - 8.0, max(xs), max(ys) + 8.0)
        return None
    if otype == "curved_arrow":
        xs = [float(obj["tail"][0]), float(obj["head"][0])]
        ys = [float(obj["tail"][1]), float(obj["head"][1])]
        return (min(xs), min(ys), max(xs), max(ys))
    return None


def _bbox_distance(a: Tuple[float, float, float, float], b: Tuple[float, float, float, float]) -> float:
    dx = max(0.0, max(a[0] - b[2], b[0] - a[2]))
    dy = max(0.0, max(a[1] - b[3], b[1] - a[3]))
    return math.hypot(dx, dy)


def _object_plain_text(obj: Dict[str, Any]) -> str:
    otype = str(obj.get("type", ""))
    if otype == "text":
        return str(obj.get("plain_text") or obj.get("raw_content") or "").strip()
    if otype == "arrow":
        parts: List[str] = []
        for lb in obj.get("labels") or []:
            pt = str(lb.get("plain_text") or lb.get("raw_content") or "").strip()
            if pt:
                parts.append(pt)
        if not parts:
            for k in ("above", "below"):
                v = str(obj.get(k) or "").strip()
                if v:
                    parts.append(v)
        return " | ".join(parts)
    return ""


def _nearby_labels_for_object(
    target_obj: Dict[str, Any],
    all_objects: Sequence[Dict[str, Any]],
    *,
    radius: float = 175.0,
    max_items: int = 6,
) -> List[str]:
    t_bb = _object_bbox(target_obj)
    if t_bb is None:
        return []
    tid = target_obj.get("id")
    scored: List[Tuple[float, str]] = []
    for other in all_objects:
        if other.get("id") == tid:
            continue
        if other.get("type") not in ("text", "arrow"):
            continue
        txt = _object_plain_text(other)
        if not txt:
            continue
        o_bb = _object_bbox(other)
        if o_bb is None:
            continue
        d = _bbox_distance(t_bb, o_bb)
        if d <= radius:
            scored.append((d, txt))
    scored.sort(key=lambda pair: pair[0])
    out: List[str] = []
    for _, txt in scored:
        if txt not in out:
            out.append(txt)
        if len(out) >= max_items:
            break
    return out


def _object_anchor_pos(obj: Dict[str, Any]) -> Optional[Tuple[float, float]]:
    otype = str(obj.get("type", ""))
    if otype == "mol":
        pos = obj.get("pos")
        if isinstance(pos, (list, tuple)) and len(pos) == 2:
            return (float(pos[0]), float(pos[1]))
    elif otype == "text":
        return (float(obj.get("x", 0.0)), float(obj.get("y", 0.0)))
    elif otype in ("bracket", "divider"):
        return (float(obj.get("x0", 0.0)), float(obj.get("y0", 0.0)))
    elif otype == "arrow":
        shs = obj.get("shafts") or []
        if shs:
            t = shs[0]["tail"]
            h = shs[0]["head"]
            return (0.5 * (float(t[0]) + float(h[0])), 0.5 * (float(t[1]) + float(h[1])))
    elif otype == "curved_arrow":
        t = obj.get("tail") or [0.0, 0.0]
        return (float(t[0]), float(t[1]))
    return None


def _arrow_span_length(obj: Dict[str, Any]) -> Optional[float]:
    shs = obj.get("shafts") or []
    if not shs:
        return None
    t = shs[0]["tail"]
    h = shs[0]["head"]
    return math.hypot(float(h[0]) - float(t[0]), float(h[1]) - float(t[1]))


def _mol_summary(doc: Dict[str, Any], obj: Dict[str, Any]) -> Dict[str, Any]:
    mid = str(obj.get("mol_id") or "")
    mdoc = (doc.get("mols") or {}).get(mid) or {}
    summary = dict(mdoc.get("summary") or {})
    if "dominant_color" not in summary:
        nodes = ((mdoc.get("graph") or {}).get("nodes") or {}).values()
        cols = [str(n.get("color", "#000000")).upper() for n in nodes]
        summary["dominant_color"] = max(set(cols), key=cols.count) if cols else "#000000"
    if "is_dimmed" not in summary:
        summary["is_dimmed"] = _is_neutral_gray(summary["dominant_color"])
    if "has_explicit_terminal_me" not in summary:
        summary["has_explicit_terminal_me"] = any(
            e.get("op") == "show_terminal_me" for e in (mdoc.get("edit_log") or []) if isinstance(e, dict)
        )
    if "motifs" not in summary:
        summary["motifs"] = []
    return summary


def diff_docs(
    before: Union[Canvas, Dict[str, Any], str, Path],
    after: Union[Canvas, Dict[str, Any], str, Path],
    *,
    move_threshold_pt: float = 0.5,
) -> List[Dict[str, Any]]:
    """Compute clean semantic edit events (context + delta) between two `.csmith.json` drafts."""
    b_doc = _coerce_doc(before)
    a_doc = _coerce_doc(after)
    preset = str(a_doc.get("preset") or b_doc.get("preset") or "paper")
    a_objs = list(a_doc.get("objects") or [])
    b_objs = list(b_doc.get("objects") or [])
    b_by_id = {str(o.get("id")): o for o in b_objs if o.get("id")}
    a_by_id = {str(o.get("id")): o for o in a_objs if o.get("id")}

    changes: List[Dict[str, Any]] = []

    def emit(context: Dict[str, Any], delta: Dict[str, Any]) -> None:
        changes.append({"context": context, "delta": delta})

    # 1. Canvas-level preset, frame, and metric changes
    if b_doc.get("preset") != a_doc.get("preset"):
        emit(
            {"preset": preset, "target_id": "canvas", "target_type": "canvas", "semantic_role": "canvas"},
            {"op": "set_preset", "field": "preset", "before": b_doc.get("preset"), "after": a_doc.get("preset")},
        )

    b_frame = b_doc.get("frame") or {}
    a_frame = a_doc.get("frame") or {}
    if b_frame != a_frame:
        emit(
            {"preset": preset, "target_id": "canvas", "target_type": "canvas", "semantic_role": "canvas"},
            {"op": "set_frame", "field": "frame", "before": copy.deepcopy(b_frame), "after": copy.deepcopy(a_frame)},
        )

    b_metrics = b_doc.get("metrics") or {}
    a_metrics = a_doc.get("metrics") or {}
    for mk in ("bond_length", "label_size", "caption_size", "line_width", "bold_width"):
        if b_metrics.get(mk) != a_metrics.get(mk):
            emit(
                {"preset": preset, "target_id": "canvas", "target_type": "canvas", "semantic_role": "canvas"},
                {"op": "set_metrics", "field": mk, "before": b_metrics.get(mk), "after": a_metrics.get(mk)},
            )

    # 2. Removed objects
    for oid, b_obj in b_by_id.items():
        if oid not in a_by_id:
            emit(
                {
                    "preset": preset,
                    "target_id": oid,
                    "target_type": str(b_obj.get("type", "")),
                    "semantic_role": b_obj.get("semantic_role"),
                    "nearby_labels": _nearby_labels_for_object(b_obj, b_objs),
                },
                {"op": "remove", "field": "object", "before": {"type": b_obj.get("type"), "id": oid}, "after": None},
            )

    # 3. Added objects
    for oid, a_obj in a_by_id.items():
        if oid not in b_by_id:
            ctx: Dict[str, Any] = {
                "preset": preset,
                "target_id": oid,
                "target_type": str(a_obj.get("type", "")),
                "semantic_role": a_obj.get("semantic_role"),
                "nearby_labels": _nearby_labels_for_object(a_obj, a_objs),
            }
            if a_obj.get("type") == "mol":
                ctx["motifs"] = list(_mol_summary(a_doc, a_obj).get("motifs") or [])
            emit(
                ctx,
                {
                    "op": "add",
                    "field": "object",
                    "before": None,
                    "after": {
                        "type": a_obj.get("type"),
                        "id": oid,
                        "semantic_role": a_obj.get("semantic_role"),
                        "text": _object_plain_text(a_obj) or None,
                    },
                },
            )

    # 4. Modified matched objects
    for oid, a_obj in a_by_id.items():
        if oid not in b_by_id:
            continue
        b_obj = b_by_id[oid]
        otype = str(a_obj.get("type", ""))
        eff_role = a_obj.get("semantic_role") or b_obj.get("semantic_role")
        base_ctx: Dict[str, Any] = {
            "preset": preset,
            "target_id": oid,
            "target_type": otype,
            "semantic_role": eff_role,
            "tags": list(a_obj.get("tags") or b_obj.get("tags") or []),
            "nearby_labels": _nearby_labels_for_object(a_obj, a_objs),
        }

        if b_obj.get("semantic_role") != a_obj.get("semantic_role"):
            emit(
                dict(base_ctx),
                {
                    "op": "set_role",
                    "field": "semantic_role",
                    "before": b_obj.get("semantic_role"),
                    "after": a_obj.get("semantic_role"),
                },
            )

        if otype == "mol":
            b_sum = _mol_summary(b_doc, b_obj)
            a_sum = _mol_summary(a_doc, a_obj)
            b_mdoc = (b_doc.get("mols") or {}).get(str(b_obj.get("mol_id") or "")) or {}
            a_mdoc = (a_doc.get("mols") or {}).get(str(a_obj.get("mol_id") or "")) or {}
            mol_ctx = dict(base_ctx)
            mol_ctx["motifs"] = list(a_sum.get("motifs") or b_sum.get("motifs") or [])

            b_edits = list(b_mdoc.get("edit_log") or [])
            a_edits = list(a_mdoc.get("edit_log") or [])
            new_edits = a_edits[len(b_edits):] if len(a_edits) >= len(b_edits) else a_edits

            # Color / dim change
            b_col = str(b_sum.get("dominant_color", "#000000")).upper()
            a_col = str(a_sum.get("dominant_color", "#000000")).upper()
            color_handled = False
            if b_col != a_col:
                used_dim = any(e.get("op") == "dim" for e in new_edits if isinstance(e, dict)) or _is_neutral_gray(a_col)
                emit(
                    dict(mol_ctx),
                    {
                        "op": "dim" if used_dim else "recolor",
                        "field": "color",
                        "before": b_col,
                        "after": a_col,
                    },
                )
                color_handled = True

            # Explicit terminal Me / alkene CH2 change
            b_me = bool(b_sum.get("has_explicit_terminal_me", False))
            a_me = bool(a_sum.get("has_explicit_terminal_me", False))
            me_edits = [e for e in new_edits if isinstance(e, dict) and e.get("op") == "show_terminal_me"]
            me_handled = False
            if (not b_me and a_me) or me_edits:
                inc_ch2 = bool(((me_edits[-1].get("kwargs") or {}).get("include_alkene_ch2", False)) if me_edits else False)
                emit(
                    dict(mol_ctx),
                    {
                        "op": "show_terminal_me",
                        "field": "explicit_terminal_me",
                        "before": b_me,
                        "after": {"enabled": True, "include_alkene_ch2": inc_ch2},
                    },
                )
                me_handled = True

            # Remaining chemical edit_log operations (attach, clear_site, set_label, markush, decorate, etc.)
            for ed in new_edits:
                if not isinstance(ed, dict):
                    continue
                eop = str(ed.get("op", ""))
                if color_handled and eop in ("dim", "recolor"):
                    continue
                if me_handled and eop == "show_terminal_me":
                    continue
                emit(
                    dict(mol_ctx),
                    {
                        "op": eop,
                        "field": "mol_graph",
                        "before": None,
                        "after": {
                            "args": copy.deepcopy(ed.get("args") or []),
                            "kwargs": copy.deepcopy(ed.get("kwargs") or {}),
                        },
                    },
                )

            # Transforms (flip_h, flip_v, rotate)
            b_trs = list(b_mdoc.get("transforms") or [])
            a_trs = list(a_mdoc.get("transforms") or [])
            new_trs = a_trs[len(b_trs):] if len(a_trs) >= len(b_trs) else a_trs
            for tr in new_trs:
                if isinstance(tr, dict) and tr.get("op"):
                    emit(
                        dict(mol_ctx),
                        {
                            "op": str(tr["op"]),
                            "field": "orientation",
                            "before": None,
                            "after": {k: v for k, v in tr.items() if k != "op"},
                        },
                    )

        elif otype == "arrow":
            combined = _object_plain_text(a_obj)
            arr_ctx = dict(base_ctx)
            arr_ctx["is_long_text"] = _is_long_text(combined)
            if abs(float(b_obj.get("label_size", 0.0)) - float(a_obj.get("label_size", 0.0))) > 1e-4:
                emit(
                    dict(arr_ctx),
                    {
                        "op": "set_style",
                        "field": "label_size",
                        "before": float(b_obj.get("label_size", 0.0)),
                        "after": float(a_obj.get("label_size", 0.0)),
                    },
                )
            if str(b_obj.get("color", "")).upper() != str(a_obj.get("color", "")).upper():
                emit(
                    dict(arr_ctx),
                    {
                        "op": "recolor",
                        "field": "color",
                        "before": str(b_obj.get("color", "")).upper(),
                        "after": str(a_obj.get("color", "")).upper(),
                    },
                )
            if str(b_obj.get("style", "")) != str(a_obj.get("style", "")):
                emit(
                    dict(arr_ctx),
                    {
                        "op": "set_style",
                        "field": "style",
                        "before": b_obj.get("style"),
                        "after": a_obj.get("style"),
                    },
                )
            if b_obj.get("above") != a_obj.get("above"):
                emit(
                    dict(arr_ctx),
                    {
                        "op": "set_text",
                        "field": "above",
                        "before": b_obj.get("above"),
                        "after": a_obj.get("above"),
                    },
                )
            if b_obj.get("below") != a_obj.get("below"):
                emit(
                    dict(arr_ctx),
                    {
                        "op": "set_text",
                        "field": "below",
                        "before": b_obj.get("below"),
                        "after": a_obj.get("below"),
                    },
                )
            b_len = _arrow_span_length(b_obj)
            a_len = _arrow_span_length(a_obj)
            if b_len is not None and a_len is not None and abs(a_len - b_len) > 1.0:
                emit(
                    dict(arr_ctx),
                    {
                        "op": "resize_arrow",
                        "field": "length_pt",
                        "before": round(b_len, 2),
                        "after": round(a_len, 2),
                    },
                )

        elif otype == "text":
            a_txt = str(a_obj.get("raw_content") if a_obj.get("raw_content") is not None else a_obj.get("plain_text", ""))
            b_txt = str(b_obj.get("raw_content") if b_obj.get("raw_content") is not None else b_obj.get("plain_text", ""))
            txt_ctx = dict(base_ctx)
            txt_ctx["is_long_text"] = _is_long_text(str(a_obj.get("plain_text") or a_txt))
            if abs(float(b_obj.get("size", 0.0)) - float(a_obj.get("size", 0.0))) > 1e-4:
                emit(
                    dict(txt_ctx),
                    {
                        "op": "set_style",
                        "field": "size",
                        "before": float(b_obj.get("size", 0.0)),
                        "after": float(a_obj.get("size", 0.0)),
                    },
                )
            if str(b_obj.get("color", "")).upper() != str(a_obj.get("color", "")).upper():
                emit(
                    dict(txt_ctx),
                    {
                        "op": "recolor",
                        "field": "color",
                        "before": str(b_obj.get("color", "")).upper(),
                        "after": str(a_obj.get("color", "")).upper(),
                    },
                )
            for sty_k in ("bold", "italic", "just"):
                if b_obj.get(sty_k) != a_obj.get(sty_k):
                    emit(
                        dict(txt_ctx),
                        {
                            "op": "set_style",
                            "field": sty_k,
                            "before": b_obj.get(sty_k),
                            "after": a_obj.get(sty_k),
                        },
                    )
            if b_txt != a_txt:
                emit(
                    dict(txt_ctx),
                    {
                        "op": "set_text",
                        "field": "text",
                        "before": b_txt,
                        "after": a_txt,
                    },
                )

        elif otype in ("bracket", "curved_arrow", "divider"):
            if str(b_obj.get("color", "")).upper() != str(a_obj.get("color", "")).upper():
                emit(
                    dict(base_ctx),
                    {
                        "op": "recolor",
                        "field": "color",
                        "before": str(b_obj.get("color", "")).upper(),
                        "after": str(a_obj.get("color", "")).upper(),
                    },
                )
            if abs(float(b_obj.get("line_width", 0.0)) - float(a_obj.get("line_width", 0.0))) > 1e-4:
                emit(
                    dict(base_ctx),
                    {
                        "op": "set_style",
                        "field": "line_width",
                        "before": float(b_obj.get("line_width", 0.0)),
                        "after": float(a_obj.get("line_width", 0.0)),
                    },
                )
            if otype == "bracket" and b_obj.get("charge") != a_obj.get("charge"):
                emit(
                    dict(base_ctx),
                    {
                        "op": "set_text",
                        "field": "charge",
                        "before": b_obj.get("charge"),
                        "after": a_obj.get("charge"),
                    },
                )

        # Position move check (for all object types)
        b_pos = _object_anchor_pos(b_obj)
        a_pos = _object_anchor_pos(a_obj)
        if b_pos is not None and a_pos is not None:
            dx = a_pos[0] - b_pos[0]
            dy = a_pos[1] - b_pos[1]
            if math.hypot(dx, dy) > float(move_threshold_pt):
                emit(
                    dict(base_ctx),
                    {
                        "op": "move",
                        "field": "pos",
                        "before": [round(b_pos[0], 2), round(b_pos[1], 2)],
                        "after": [round(a_pos[0], 2), round(a_pos[1], 2)],
                        "dx": round(dx, 2),
                        "dy": round(dy, 2),
                    },
                )

    return changes


def _validate_rationale(rationale: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    if rationale is None:
        return {"categories": [], "note": ""}
    if not isinstance(rationale, dict):
        raise ValueError("rationale must be a dict with 'categories' and/or 'note'.")
    raw_cats = rationale.get("categories") or []
    if isinstance(raw_cats, str):
        raw_cats = [raw_cats]
    cats: List[str] = []
    for c in raw_cats:
        cs = str(c).strip().lower().replace("-", "_")
        if not cs:
            continue
        if cs not in RATIONALE_CATEGORIES:
            raise ValueError(
                f"Unknown rationale category {c!r}; expected one of {list(RATIONALE_CATEGORIES)}."
            )
        if cs not in cats:
            cats.append(cs)
    note = str(rationale.get("note") or "").strip()
    return {"categories": cats, "note": note}


def _validate_scope(scope: str) -> str:
    sc = str(scope or "local_lab_preference").strip().lower().replace("-", "_")
    if sc not in FEEDBACK_SCOPES:
        raise ValueError(f"Unknown feedback scope {scope!r}; expected one of {list(FEEDBACK_SCOPES)}.")
    return sc


def record_edit_feedback(
    *,
    before_doc: Optional[Union[Canvas, Dict[str, Any], str, Path]] = None,
    after_doc: Optional[Union[Canvas, Dict[str, Any], str, Path]] = None,
    events: Optional[Sequence[Dict[str, Any]]] = None,
    rationale: Optional[Dict[str, Any]] = None,
    scope: str = "local_lab_preference",
    actor: str = "human",
    doc_id: Optional[str] = None,
    intent: Optional[str] = None,
    per_event_overrides: Optional[Dict[str, Dict[str, Any]]] = None,
    journal_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
    save_trajectory: bool = False,
    auto_promote: bool = False,
    promote_min_count: int = 2,
    pin_promoted: bool = False,
) -> Dict[str, Any]:
    """Diff before/after `.csmith.json` drafts (or accept explicit events) and append 4-tuple feedback to JSONL."""
    default_rat = _validate_rationale(rationale)
    default_scope = _validate_scope(scope)
    overrides = per_event_overrides or {}

    b_dict: Optional[Dict[str, Any]] = _coerce_doc(before_doc) if before_doc is not None else None
    a_dict: Optional[Dict[str, Any]] = _coerce_doc(after_doc) if after_doc is not None else None

    if events is not None:
        raw_items = [copy.deepcopy(e) for e in events]
    elif b_dict is not None and a_dict is not None:
        raw_items = diff_docs(b_dict, a_dict)
    else:
        raise ValueError("Provide either (before_doc and after_doc) or explicit events.")

    eff_doc_id = (
        doc_id
        or (a_dict.get("doc_id") if a_dict else None)
        or (b_dict.get("doc_id") if b_dict else None)
        or "untitled"
    )
    ts = _now_iso()
    date_tag = datetime.now().strftime("%Y%m%d")

    records: List[Dict[str, Any]] = []
    for idx, item in enumerate(raw_items, start=1):
        ctx = copy.deepcopy(item.get("context") or {})
        delta = copy.deepcopy(item.get("delta") or {})
        tid = str(ctx.get("target_id") or "")
        op = str(delta.get("op") or "")
        field = str(delta.get("field") or "")

        ov = (
            overrides.get(f"{tid}:{op}:{field}")
            or overrides.get(f"{tid}:{op}")
            or overrides.get(tid)
            or overrides.get(f"{op}:{field}")
            or overrides.get(op)
            or {}
        )
        ev_rat = _validate_rationale(
            ov.get("rationale") if "rationale" in ov else (item.get("rationale") or default_rat)
        )
        ev_scope = _validate_scope(
            ov.get("scope") if "scope" in ov else (item.get("scope") or default_scope)
        )
        records.append(
            {
                "schema_version": SCHEMA_VERSION,
                "event_id": str(item.get("event_id") or f"evt_{date_tag}_{uuid.uuid4().hex[:8]}_{idx:02d}"),
                "timestamp": str(item.get("timestamp") or ts),
                "actor": str(item.get("actor") or actor),
                "doc_id": str(eff_doc_id),
                "context": ctx,
                "delta": delta,
                "rationale": ev_rat,
                "scope": ev_scope,
            }
        )

    jpath = get_journal_path(journal_path, home=home)
    jpath.parent.mkdir(parents=True, exist_ok=True)
    with jpath.open("a", encoding="utf-8") as fh:
        for rec in records:
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n")

    traj_path: Optional[str] = None
    if save_trajectory and b_dict is not None and a_dict is not None:
        tdir = get_trajectories_dir(home)
        tdir.mkdir(parents=True, exist_ok=True)
        safe_doc = "".join(ch if ch.isalnum() or ch in ("-", "_") else "_" for ch in str(eff_doc_id))[:48]
        tfile = tdir / f"{safe_doc}_{date_tag}_{uuid.uuid4().hex[:6]}.json"
        traj_payload = {
            "schema_version": SCHEMA_VERSION,
            "timestamp": ts,
            "doc_id": str(eff_doc_id),
            "intent": intent,
            "before_doc": b_dict,
            "events": records,
            "after_doc": a_dict,
        }
        tfile.write_text(json.dumps(traj_payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        traj_path = str(tfile)

    promoted: Optional[Dict[str, Any]] = None
    if auto_promote and records:
        from .prefs import promote_preferences_from_journal

        promoted = promote_preferences_from_journal(
            journal_path=jpath,
            home=home,
            min_count=promote_min_count,
            pin=pin_promoted,
        )

    return {
        "ok": True,
        "journal_path": str(jpath),
        "recorded_count": len(records),
        "events": records,
        "trajectory_path": traj_path,
        "promoted": promoted,
    }


def load_journal(
    journal_path: Optional[Union[str, Path]] = None,
    *,
    home: Optional[Union[str, Path]] = None,
    limit: Optional[int] = None,
    scope: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """Read recorded 4-tuple feedback events from the local JSONL journal."""
    jpath = get_journal_path(journal_path, home=home)
    if not jpath.is_file():
        return []
    out: List[Dict[str, Any]] = []
    for raw_ln in jpath.read_text(encoding="utf-8").splitlines():
        ln = raw_ln.strip()
        if not ln:
            continue
        try:
            obj = json.loads(ln)
        except json.JSONDecodeError:
            continue
        if not isinstance(obj, dict):
            continue
        if scope and obj.get("scope") != scope:
            continue
        out.append(obj)
    if limit is not None and limit > 0:
        return out[-int(limit):]
    return out


def export_anonymized_corpus(
    out_path: Union[str, Path],
    *,
    journal_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
    scopes: Sequence[str] = ("universal_chemistry_rule",),
) -> Dict[str, Any]:
    """Export opt-in anonymized `(context, delta, rationale, scope)` rules stripping private identifiers."""
    allowed = {_validate_scope(s) for s in scopes}
    entries = load_journal(journal_path, home=home)
    exported: List[Dict[str, Any]] = []
    for ev in entries:
        if ev.get("scope") not in allowed:
            continue
        ctx = ev.get("context") or {}
        delta = ev.get("delta") or {}
        clean_ctx = {
            "preset": ctx.get("preset"),
            "target_type": ctx.get("target_type"),
            "semantic_role": ctx.get("semantic_role"),
            "motifs": list(ctx.get("motifs") or []),
            "is_long_text": ctx.get("is_long_text"),
        }
        clean_delta = {
            "op": delta.get("op"),
            "field": delta.get("field"),
            "before": delta.get("before") if delta.get("op") != "set_text" else "<redacted>",
            "after": delta.get("after") if delta.get("op") != "set_text" else "<redacted>",
        }
        exported.append(
            {
                "schema_version": SCHEMA_VERSION,
                "context": clean_ctx,
                "delta": clean_delta,
                "rationale": copy.deepcopy(ev.get("rationale") or {"categories": [], "note": ""}),
                "scope": ev.get("scope"),
            }
        )
    dst = Path(out_path).expanduser()
    dst.parent.mkdir(parents=True, exist_ok=True)
    with dst.open("w", encoding="utf-8") as fh:
        for rec in exported:
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
    return {
        "ok": True,
        "output": str(dst),
        "exported_count": len(exported),
        "scopes": sorted(allowed),
    }


__all__ = [
    "RATIONALE_CATEGORIES",
    "FEEDBACK_SCOPES",
    "diff_docs",
    "record_edit_feedback",
    "load_journal",
    "export_anonymized_corpus",
]
