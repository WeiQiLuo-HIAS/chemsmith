"""Execution Freeze Locks, Tracing-Paper Annotation Layer, AI Visual Diff & Context Badges.

Implements the Human-Centered AI safety & trust-calibration primitives:
1. Execution Freeze Locks (`locked: true` on any canvas item): enforced physically in mutation ops
   so AI edits can never accidentally disturb already-approved structures.
2. Tracing-paper Annotations (`kind: box | freehand | arrow`): strictly isolated from formal export
   and explicitly flagged so annotation ink colors are never mistaken for formal figure colors.
3. Pre-AI Checkpoints + Visual Diff (`compute_visual_diff`, `revert_last_ai_turn`,
   `revert_single_item`): one-click ghost overlay comparison & instant rollback.
4. Transparent Context Badges: minimal 1-3 live chips showing active book style, locks & notes.
"""

from __future__ import annotations

import copy
import json
import os
import time
import uuid
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union

__all__ = [
    "ANNOTATION_COLOR_ISOLATION_NOTICE",
    "get_history_dir",
    "record_pre_ai_checkpoint",
    "list_checkpoints",
    "get_latest_checkpoint",
    "compute_visual_diff",
    "revert_last_ai_turn",
    "revert_single_item",
    "guard_unlocked_targets",
    "build_context_badges",
]

ANNOTATION_COLOR_ISOLATION_NOTICE = (
    "硫酸纸批注层的红/彩色框线、自由涂鸦与草图箭头仅为人类空间修改意图，"
    "导出成品会自动揭除；严禁将批注墨水颜色用作正式化学画面配色。"
)

MAX_CHECKPOINTS_PER_DOC = 8


def _doc_stem(doc_path: Union[str, Path]) -> str:
    p = Path(doc_path)
    name = p.name
    if name.endswith(".csmith.json"):
        return name[: -len(".csmith.json")]
    return p.stem


def get_history_dir(doc_path: Union[str, Path]) -> Path:
    return Path(doc_path).expanduser().resolve().parent / ".csmith_history"


def _write_json_atomic(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".{os.getpid()}.{uuid.uuid4().hex[:6]}.tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    try:
        tmp.replace(path)
    except Exception:
        try:
            path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        finally:
            tmp.unlink(missing_ok=True)


def record_pre_ai_checkpoint(
    doc_path: Union[str, Path],
    *,
    actor: str = "ai",
    note: str = "",
) -> Optional[Path]:
    """Snapshot the existing `.csmith.json` before an AI mutation turn for Visual Diff & rollback."""
    p = Path(doc_path).expanduser().resolve()
    if not p.is_file():
        return None
    try:
        raw_doc = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None
    if not isinstance(raw_doc, dict):
        return None

    hdir = get_history_dir(p)
    hdir.mkdir(parents=True, exist_ok=True)
    stem = _doc_stem(p)
    ts_ms = int(time.time() * 1000)
    cp_path = hdir / f"{stem}__{ts_ms}__{uuid.uuid4().hex[:5]}.json"
    envelope = {
        "doc": str(p),
        "actor": str(actor or "ai"),
        "note": str(note or ""),
        "saved_ts": round(time.time(), 3),
        "snapshot": raw_doc,
    }
    _write_json_atomic(cp_path, envelope)

    # Prune old checkpoints beyond retention cap
    existing = sorted(hdir.glob(f"{stem}__*.json"), key=lambda x: x.name, reverse=True)
    for stale in existing[MAX_CHECKPOINTS_PER_DOC:]:
        stale.unlink(missing_ok=True)
    return cp_path


def list_checkpoints(doc_path: Union[str, Path], *, limit: int = 8) -> List[Dict[str, Any]]:
    p = Path(doc_path).expanduser().resolve()
    hdir = get_history_dir(p)
    if not hdir.is_dir():
        return []
    stem = _doc_stem(p)
    out: List[Dict[str, Any]] = []
    for fp in sorted(hdir.glob(f"{stem}__*.json"), key=lambda x: x.name, reverse=True):
        try:
            data = json.loads(fp.read_text(encoding="utf-8"))
        except Exception:
            continue
        if not isinstance(data, dict) or not isinstance(data.get("snapshot"), dict):
            continue
        out.append(
            {
                "path": str(fp),
                "actor": data.get("actor", "ai"),
                "note": data.get("note", ""),
                "saved_ts": float(data.get("saved_ts", 0.0)),
                "item_count": len((data["snapshot"].get("objects") or [])),
            }
        )
        if len(out) >= max(1, int(limit)):
            break
    return out


def get_latest_checkpoint(doc_path: Union[str, Path]) -> Optional[Dict[str, Any]]:
    cps = list_checkpoints(doc_path, limit=1)
    if not cps:
        return None
    fp = Path(cps[0]["path"])
    try:
        data = json.loads(fp.read_text(encoding="utf-8"))
        data["path"] = str(fp)
        return data
    except Exception:
        return None


def _obj_key(obj: Dict[str, Any]) -> str:
    return str(obj.get("name") or obj.get("id") or "")


def _obj_signature(obj: Dict[str, Any], mols_map: Dict[str, Any]) -> str:
    clean = {k: v for k, v in obj.items() if k not in ("locked",)}
    mid = obj.get("mol_id")
    extra = mols_map.get(mid) if (mid and isinstance(mols_map, dict)) else None
    return json.dumps({"o": clean, "m": extra}, sort_keys=True, ensure_ascii=False)


def _obj_bbox(obj: Dict[str, Any]) -> Optional[List[float]]:
    bb = obj.get("bbox")
    if isinstance(bb, (list, tuple)) and len(bb) == 4:
        return [round(float(v), 2) for v in bb]
    if all(k in obj for k in ("x0", "y0", "x1", "y1")):
        return [round(float(obj["x0"]), 2), round(float(obj["y0"]), 2), round(float(obj["x1"]), 2), round(float(obj["y1"]), 2)]
    return None


def compute_visual_diff(before_doc: Dict[str, Any], after_doc: Dict[str, Any]) -> Dict[str, Any]:
    """Deterministically compare before/after `.csmith.json` docs for canvas visual diff overlays."""
    b_objs = { _obj_key(o): o for o in (before_doc.get("objects") or []) if isinstance(o, dict) and _obj_key(o) }
    a_objs = { _obj_key(o): o for o in (after_doc.get("objects") or []) if isinstance(o, dict) and _obj_key(o) }
    b_mols = before_doc.get("mols") or {}
    a_mols = after_doc.get("mols") or {}

    added: List[Dict[str, Any]] = []
    removed: List[Dict[str, Any]] = []
    modified: List[Dict[str, Any]] = []
    unchanged: List[str] = []

    for k, a_obj in a_objs.items():
        if k not in b_objs:
            added.append({"name": k, "type": a_obj.get("type"), "after_bbox": _obj_bbox(a_obj)})
        else:
            b_obj = b_objs[k]
            if _obj_signature(b_obj, b_mols) == _obj_signature(a_obj, a_mols):
                unchanged.append(k)
            else:
                modified.append(
                    {
                        "name": k,
                        "type": a_obj.get("type"),
                        "before_bbox": _obj_bbox(b_obj),
                        "after_bbox": _obj_bbox(a_obj),
                    }
                )
    for k, b_obj in b_objs.items():
        if k not in a_objs:
            removed.append({"name": k, "type": b_obj.get("type"), "before_bbox": _obj_bbox(b_obj)})

    return {
        "changed_count": len(added) + len(removed) + len(modified),
        "added": added,
        "removed": removed,
        "modified": modified,
        "unchanged": unchanged,
    }


def revert_last_ai_turn(doc_path: Union[str, Path]) -> Dict[str, Any]:
    """Restore the full `.csmith.json` back to the latest pre-AI checkpoint."""
    p = Path(doc_path).expanduser().resolve()
    cp = get_latest_checkpoint(p)
    if not cp or not isinstance(cp.get("snapshot"), dict):
        return {"ok": False, "error": "没有可撤回的上一轮 AI 改动记录"}
    _write_json_atomic(p, cp["snapshot"])
    # Consume the checkpoint after reverting so repeated clicks walk backwards cleanly
    try:
        Path(cp["path"]).unlink(missing_ok=True)
    except Exception:
        pass
    return {"ok": True, "reverted_from": cp.get("path"), "note": cp.get("note", "")}


def revert_single_item(doc_path: Union[str, Path], item_name: str) -> Dict[str, Any]:
    """Restore only one specific item (e.g. a single disturbed molecule) from the latest pre-AI checkpoint."""
    p = Path(doc_path).expanduser().resolve()
    if not p.is_file():
        return {"ok": False, "error": "当前图纸文件不存在"}
    cp = get_latest_checkpoint(p)
    if not cp or not isinstance(cp.get("snapshot"), dict):
        return {"ok": False, "error": "没有可用的改前检查点"}

    before_doc = cp["snapshot"]
    cur_doc = json.loads(p.read_text(encoding="utf-8"))
    key = str(item_name or "").strip()
    before_obj = next((o for o in (before_doc.get("objects") or []) if _obj_key(o) == key), None)
    if before_obj is None:
        return {"ok": False, "error": f"改前记录中不存在对象 {key}"}

    new_objs = [o for o in (cur_doc.get("objects") or []) if _obj_key(o) != key]
    restored_obj = copy.deepcopy(before_obj)
    mid = restored_obj.get("mol_id")
    if mid and isinstance(before_doc.get("mols"), dict) and mid in before_doc["mols"]:
        cur_mols = cur_doc.setdefault("mols", {})
        cur_mols[mid] = copy.deepcopy(before_doc["mols"][mid])
    new_objs.append(restored_obj)
    cur_doc["objects"] = new_objs
    _write_json_atomic(p, cur_doc)
    return {"ok": True, "restored_item": key}


def guard_unlocked_targets(
    wb: Any,
    items: Iterable[Any],
    *,
    allow_locked: bool = False,
) -> Tuple[List[Any], List[str]]:
    """Filter items through physical execution freeze locks; returns (mutable_items, skipped_locked_names)."""
    if allow_locked:
        return list(items), []
    mutable: List[Any] = []
    skipped: List[str] = []
    for it in items:
        if bool(getattr(it, "locked", False)):
            skipped.append(str(getattr(it, "name", None) or getattr(it, "item_id", "item")))
        else:
            mutable.append(it)
    return mutable, skipped


def build_context_badges(
    wb: Any,
    *,
    doc_path: Optional[Union[str, Path]] = None,
    book_info: Optional[Dict[str, Any]] = None,
    issue_count: int = 0,
) -> List[Dict[str, str]]:
    """Build 0-3 quiet transparent Context Badges so the user always sees what AI holds in view."""
    badges: List[Dict[str, str]] = []
    if isinstance(book_info, dict) and book_info.get("has_style_lock"):
        bname = str(book_info.get("name") or "画册基准").strip()
        badges.append({"kind": "style", "label": f"画风：{bname}", "tone": "info"})
    locked_cnt = sum(1 for it in (getattr(wb, "_items", None) or []) if bool(getattr(it, "locked", False)))
    if locked_cnt > 0:
        badges.append({"kind": "lock", "label": f"已锁 {locked_cnt} 处", "tone": "lock"})
    open_notes = len(wb.list_review_notes(status="open")) if hasattr(wb, "list_review_notes") else 0
    if open_notes > 0:
        badges.append({"kind": "notes", "label": f"批注 {open_notes} 条", "tone": "warn"})
    if issue_count > 0:
        badges.append({"kind": "audit", "label": f"体检 {issue_count} 处", "tone": "danger"})
    return badges
