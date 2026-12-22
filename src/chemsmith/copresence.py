"""ChemSmith v0.9.0 Core 3: Co-Presence Takeover, Focus Safety Fence & Human Demonstration Stream.

Pure host-agnostic core (zero glue for any specific AI harness):
1. Live Co-Presence State (`get_copresence_state`, `set_ai_activity`, `interrupt_ai_by_human`,
   `resume_ai_activity`):
   Tracks independent AI cursor activity (`idle | working | paused_by_human`) and atomic human
   interruption sequence numbers so the moment a human touches the canvas or hits Escape, any
   streaming AI workflow yields control immediately.
2. Focus Surgical Fence (`enter_focus_scope`, `exit_focus_scope`):
   Temporarily locks all non-selected items on the canvas without clobbering pre-existing manual
   locks, ensuring localized edits can never accidentally disturb finalized parts of the figure.
3. Human Demonstration Delta Stream (`capture_canvas_geometry`, `record_human_demonstration`,
   `get_recent_demonstrations`, `apply_demonstration_to_peers`):
   Turns a 1-second manual drag/recolor by the human into a clean structured demonstration event
   (e.g. "Human aligned M2 vertically with M1 center, gap=1.4 BL") that any external AI or
   one-click peer-apply command can immediately propagate to remaining items ("Show, Don't Tell").
"""

from __future__ import annotations

import json
import math
import time
import uuid
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from .physics_layout import sync_attached_arrows
from .workbench.canvas import Canvas, _CanvasItem
from .workbench.mol import _DEFAULT_BL
from .workbench.paths import get_chemsmith_home

__all__ = [
    "get_copresence_file",
    "get_copresence_state",
    "set_ai_activity",
    "interrupt_ai_by_human",
    "resume_ai_activity",
    "enter_focus_scope",
    "exit_focus_scope",
    "capture_canvas_geometry",
    "record_human_demonstration",
    "get_recent_demonstrations",
    "apply_demonstration_to_peers",
]


def get_copresence_file(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "copresence_state.json"


def _load_copresence_file(home: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    fp = get_copresence_file(home)
    if fp.is_file():
        try:
            data = json.loads(fp.read_text(encoding="utf-8"))
            if isinstance(data, dict):
                return data
        except Exception:
            pass
    return {
        "status": "idle",
        "actor": None,
        "label": "",
        "doc_path": "",
        "interrupt_seq": 0,
        "interrupted_reason": "",
        "updated_at": 0.0,
    }


def _save_copresence_file(data: Dict[str, Any], home: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    fp = get_copresence_file(home)
    fp.parent.mkdir(parents=True, exist_ok=True)
    data = dict(data)
    data["updated_at"] = round(time.time(), 3)
    fp.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    return data


def get_copresence_state(
    *,
    doc_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    st = _load_copresence_file(home)
    if doc_path is not None:
        st["requested_doc"] = str(Path(doc_path).expanduser().resolve())
    return st


def set_ai_activity(
    status: str,
    *,
    label: str = "",
    actor: str = "ai",
    doc_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Update live AI canvas activity status (`idle` | `working` | `paused_by_human`)."""
    st = _load_copresence_file(home)
    st["status"] = str(status or "idle")
    st["actor"] = actor
    st["label"] = str(label or "")
    if doc_path is not None:
        st["doc_path"] = str(Path(doc_path).expanduser().resolve())
    if st["status"] == "working":
        st["interrupted_reason"] = ""
    return _save_copresence_file(st, home)


def interrupt_ai_by_human(
    reason: str = "human_pointer_takeover",
    *,
    doc_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Immediately pause/yield AI canvas activity when the human touches the canvas or presses Escape."""
    st = _load_copresence_file(home)
    st["status"] = "paused_by_human"
    st["interrupt_seq"] = int(st.get("interrupt_seq", 0)) + 1
    st["interrupted_reason"] = str(reason or "human_pointer_takeover")
    if doc_path is not None:
        st["doc_path"] = str(Path(doc_path).expanduser().resolve())
    return _save_copresence_file(st, home)


def resume_ai_activity(
    *,
    doc_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Clear `paused_by_human` state so the AI may resume streaming edits."""
    st = _load_copresence_file(home)
    st["status"] = "idle"
    st["interrupted_reason"] = ""
    if doc_path is not None:
        st["doc_path"] = str(Path(doc_path).expanduser().resolve())
    return _save_copresence_file(st, home)


# ---------------------------------------------------------------------------
# Focus Surgical Fence (Temporary Lock on Non-Selected Objects)
# ---------------------------------------------------------------------------

def enter_focus_scope(wb: Canvas, selected_names: Sequence[str]) -> Dict[str, Any]:
    """Activate localized surgical focus: temporarily lock every non-selected item without losing manual locks."""
    sel_set = {str(n) for n in selected_names if str(n).strip()}
    if not sel_set:
        raise ValueError("enter_focus_scope requires at least one selected item name.")

    cp = wb.metadata.setdefault("copresence", {})
    # If already inside a focus scope, restore first so we never lose original manual lock state
    if cp.get("focus_active"):
        exit_focus_scope(wb)
        cp = wb.metadata.setdefault("copresence", {})

    temp_frozen: List[str] = []
    focused_found: List[str] = []
    for it in wb._items:
        if it.name in sel_set:
            focused_found.append(it.name)
            continue
        if not bool(getattr(it, "locked", False)):
            it.locked = True
            temp_frozen.append(it.name)

    cp["focus_active"] = True
    cp["focus_targets"] = focused_found
    cp["temp_frozen_names"] = temp_frozen
    return {
        "ok": True,
        "focus_active": True,
        "focus_targets": focused_found,
        "temp_frozen_count": len(temp_frozen),
        "temp_frozen_names": temp_frozen,
    }


def exit_focus_scope(wb: Canvas) -> Dict[str, Any]:
    """Release temporary focus locks while preserving every object the user had manually locked beforehand."""
    cp = wb.metadata.setdefault("copresence", {})
    temp_frozen = set(cp.get("temp_frozen_names") or [])
    restored: List[str] = []
    for it in wb._items:
        if it.name in temp_frozen:
            it.locked = False
            restored.append(it.name)
    cp["focus_active"] = False
    cp["focus_targets"] = []
    cp["temp_frozen_names"] = []
    return {
        "ok": True,
        "focus_active": False,
        "restored_count": len(restored),
        "restored_names": restored,
    }


# ---------------------------------------------------------------------------
# Human Demonstration Delta Stream ("Show, Don't Tell")
# ---------------------------------------------------------------------------

def capture_canvas_geometry(wb: Canvas) -> Dict[str, Dict[str, Any]]:
    """Capture a fast O(N) geometric & color snapshot of all canvas items for human-demonstration diffing."""
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    snap: Dict[str, Dict[str, Any]] = {}
    for it in wb._items:
        x0, y0, x1, y1 = it.bbox()
        col = None
        if it.kind == "mol":
            try:
                col = it.mol.dominant_color()
            except Exception:
                col = "#000000"
        elif hasattr(it, "color"):
            col = getattr(it, "color", None)
        snap[it.name] = {
            "kind": it.kind,
            "bbox_pt": [round(x0, 2), round(y0, 2), round(x1, 2), round(y1, 2)],
            "cx_bl": round(0.5 * (x0 + x1) / bl, 3),
            "cy_bl": round(0.5 * (y0 + y1) / bl, 3),
            "left_bl": round(x0 / bl, 3),
            "top_bl": round(y0 / bl, 3),
            "right_bl": round(x1 / bl, 3),
            "bottom_bl": round(y1 / bl, 3),
            "color": col,
        }
    return snap


def record_human_demonstration(
    wb: Canvas,
    before_geom: Dict[str, Dict[str, Any]],
    after_geom: Optional[Dict[str, Dict[str, Any]]] = None,
    *,
    hint: str = "",
) -> Dict[str, Any]:
    """Diff before/after snapshots of a manual edit and emit a structured human-demonstration event."""
    if after_geom is None:
        after_geom = capture_canvas_geometry(wb)

    moved: List[Dict[str, Any]] = []
    recolored: List[Dict[str, Any]] = []
    tol_bl = 0.04
    align_tol_bl = 0.16

    for name, aft in after_geom.items():
        bef = before_geom.get(name)
        if bef is None:
            continue
        dx = round(aft["cx_bl"] - bef["cx_bl"], 3)
        dy = round(aft["cy_bl"] - bef["cy_bl"], 3)
        if abs(dx) >= tol_bl or abs(dy) >= tol_bl:
            # Infer semantic alignment with any stationary peer of the same kind
            inferred_align: Optional[Dict[str, Any]] = None
            nearest_left_gap: Optional[Dict[str, Any]] = None
            best_gap = 1e9
            for pname, paft in after_geom.items():
                if pname == name or paft["kind"] != aft["kind"]:
                    continue
                if abs(aft["cy_bl"] - paft["cy_bl"]) <= align_tol_bl:
                    inferred_align = {"axis": "cy", "ref_item": pname, "ref_val_bl": paft["cy_bl"]}
                elif abs(aft["top_bl"] - paft["top_bl"]) <= align_tol_bl:
                    inferred_align = {"axis": "top", "ref_item": pname, "ref_val_bl": paft["top_bl"]}
                elif abs(aft["bottom_bl"] - paft["bottom_bl"]) <= align_tol_bl:
                    inferred_align = {"axis": "bottom", "ref_item": pname, "ref_val_bl": paft["bottom_bl"]}
                elif abs(aft["cx_bl"] - paft["cx_bl"]) <= align_tol_bl:
                    inferred_align = {"axis": "cx", "ref_item": pname, "ref_val_bl": paft["cx_bl"]}
                elif abs(aft["left_bl"] - paft["left_bl"]) <= align_tol_bl:
                    inferred_align = {"axis": "left", "ref_item": pname, "ref_val_bl": paft["left_bl"]}

                # Horizontal gap to immediate left peer on same row
                if abs(aft["cy_bl"] - paft["cy_bl"]) <= 1.2 and paft["right_bl"] <= aft["left_bl"] + 0.1:
                    g = round(aft["left_bl"] - paft["right_bl"], 3)
                    if 0.0 <= g < best_gap:
                        best_gap = g
                        nearest_left_gap = {"left_peer": pname, "gap_bl": g}

            moved.append(
                {
                    "name": name,
                    "kind": aft["kind"],
                    "dx_bl": dx,
                    "dy_bl": dy,
                    "alignment": inferred_align,
                    "horizontal_gap": nearest_left_gap,
                }
            )
        if bef.get("color") and aft.get("color") and str(bef["color"]).lower() != str(aft["color"]).lower():
            recolored.append({"name": name, "from": bef["color"], "to": aft["color"]})

    if not moved and not recolored and not hint:
        return {"ok": True, "recorded": False, "note": "No significant human geometric/color change detected."}

    # Build a crisp plain-language summary for both human & AI
    parts: List[str] = []
    for mv in moved[:3]:
        s = f"拖动 {mv['name']} ({mv['dx_bl']:+.2f}, {mv['dy_bl']:+.2f} BL)"
        if mv.get("alignment"):
            al = mv["alignment"]
            s += f"，与 {al['ref_item']} {al['axis']} 对齐"
        if mv.get("horizontal_gap"):
            s += f"，间距 {mv['horizontal_gap']['gap_bl']:.2f} BL"
        parts.append(s)
    for rc in recolored[:3]:
        parts.append(f"将 {rc['name']} 改色为 {rc['to']}")
    if hint:
        parts.append(hint)

    demo = {
        "id": f"demo_{uuid.uuid4().hex[:6]}",
        "ts": round(time.time(), 3),
        "moved": moved,
        "recolored": recolored,
        "hint": hint,
        "summary": "；".join(parts),
    }

    cp = wb.metadata.setdefault("copresence", {})
    demos = list(cp.get("demonstrations") or [])
    demos.append(demo)
    cp["demonstrations"] = demos[-20:]
    return {"ok": True, "recorded": True, "demonstration": demo}


def get_recent_demonstrations(wb: Canvas, *, limit: int = 5) -> List[Dict[str, Any]]:
    cp = wb.metadata.get("copresence") or {}
    demos = list(cp.get("demonstrations") or [])
    return demos[-max(1, int(limit)) :]


def apply_demonstration_to_peers(
    wb: Canvas,
    target_names: Sequence[str],
    *,
    demo_id: Optional[str] = None,
    respect_locked: bool = True,
) -> Dict[str, Any]:
    """Propagate the human's latest (or specified) demonstration (alignment, spacing, or color) onto peer items."""
    demos = get_recent_demonstrations(wb, limit=20)
    if not demos:
        raise ValueError("No recorded human demonstrations available to propagate.")
    if demo_id:
        demo = next((d for d in demos if d.get("id") == demo_id), None)
        if demo is None:
            raise KeyError(f"Demonstration '{demo_id}' not found.")
    else:
        demo = demos[-1]

    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    by_name = {it.name: it for it in wb._items}
    applied: List[str] = []

    # 1. Propagate alignment & optional spacing from first moved demonstration
    if demo.get("moved"):
        mv0 = demo["moved"][0]
        align_spec = mv0.get("alignment")
        gap_spec = mv0.get("horizontal_gap")
        prev_right_pt: Optional[float] = None
        if gap_spec and mv0["name"] in by_name:
            prev_right_pt = by_name[mv0["name"]].bbox()[2]

        for tname in target_names:
            it = by_name.get(tname)
            if it is None or (respect_locked and bool(getattr(it, "locked", False))):
                continue
            x0, y0, x1, y1 = it.bbox()
            dx_pt, dy_pt = 0.0, 0.0
            if align_spec:
                axis = align_spec["axis"]
                ref_pt = float(align_spec["ref_val_bl"]) * bl
                if axis == "cy":
                    dy_pt = ref_pt - 0.5 * (y0 + y1)
                elif axis == "top":
                    dy_pt = ref_pt - y0
                elif axis == "bottom":
                    dy_pt = ref_pt - y1
                elif axis == "cx":
                    dx_pt = ref_pt - 0.5 * (x0 + x1)
                elif axis == "left":
                    dx_pt = ref_pt - x0
            if gap_spec and prev_right_pt is not None and (not align_spec or align_spec["axis"] in ("cy", "top", "bottom")):
                target_left = prev_right_pt + float(gap_spec["gap_bl"]) * bl
                dx_pt = target_left - x0
            if abs(dx_pt) > 0.2 or abs(dy_pt) > 0.2:
                it.translate(dx_pt, dy_pt)
                applied.append(tname)
            prev_right_pt = it.bbox()[2]

    # 2. Propagate color demonstration if present
    if demo.get("recolored"):
        target_color = demo["recolored"][0]["to"]
        for tname in target_names:
            it = by_name.get(tname)
            if it is None or (respect_locked and bool(getattr(it, "locked", False))):
                continue
            wb.recolor(tname, target_color)
            if tname not in applied:
                applied.append(tname)

    sync_attached_arrows(wb)
    return {
        "ok": True,
        "demo_id": demo["id"],
        "summary": demo.get("summary", ""),
        "applied_items": applied,
    }
