"""ChemSmith Studio: distraction-free native desktop canvas for chemists & live AI coaching.

Product principles:
- Standalone app-mode desktop window (no browser address bar, no tabs, single-instance live switching).
- Zero chat box, zero built-in LLM, zero Harness lock-in.
- Real-time bidirectional sync: auto-refreshes within ~0.5s whenever an external AI edits `.csmith.json`;
  every human drag, color/size tweak, or red-pen annotation writes straight back to `.csmith.json`.
- Zero engineering jargon in UI: full ChemDraw-style shortcuts (Ctrl+C/V/Z, Delete, arrow nudges,
  right-click context menu, double-click inline text edit, drag-and-drop `.cdx`/`.cdxml`), red-pen
  markup with one checkbox ("remember this habit"), and a quiet bottom toast to teach manual edits.
"""

from __future__ import annotations

import base64
import copy
import json
import math
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
import urllib.request
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union
from urllib.parse import urlparse

from .clipboard import copy_to_clipboard, read_cdx_from_clipboard
from .live import Canvas as LiveCanvas
from .workbench.journal import (
    FEEDBACK_SCOPES,
    RATIONALE_CATEGORIES,
    diff_docs,
    record_coaching_note,
    record_edit_feedback,
    summarize_diff_human,
)
from .workbench.paths import get_chemsmith_home
from .workbench.prefs import (
    delete_preference_item,
    load_preferences,
    toggle_preference_item,
)

__all__ = [
    "StudioState",
    "create_studio_server",
    "serve_studio",
    "launch_studio_background",
    "push_live_step_if_running",
]


def _infer_categories_from_text(text: str, edits: Optional[Sequence[Dict[str, Any]]] = None) -> List[str]:
    """Automatically infer structured rationale categories from plain Chinese/English chemist notes."""
    s = str(text or "").lower()
    cats: List[str] = []
    if any(k in s for k in ("字号", "字体", "看不清", "太小", "太大", "太挤", "挤", "pt", "size", "font", "clear")):
        cats.append("legibility")
    if any(k in s for k in ("灰", "置灰", "失败", "高亮", "颜色", "红色", "蓝色", "醒目", "突出", "dim", "gray", "color", "highlight")):
        cats.append("visual_hierarchy")
    if any(k in s for k in ("构象", "椅式", "立体", "手性", "楔", "虚键", "缩写", "母核", "骨架", "端甲基", "化学", "sugar", "chair", "stereo")):
        cats.append("chemical_convention")
    if any(k in s for k in ("画错", "错误", "少了个", "多了个", "价态", "双键", "结构不对", "fix", "wrong")):
        cats.append("chemistry_fix")
    if any(k in s for k in ("对齐", "间距", "居中", "太偏", "歪", "拉宽", "拉开", "空隙", "排版", "版面", "平衡", "align", "gap", "space")):
        cats.append("layout_balance")
    if any(k in s for k in ("组会", "答辩", "习惯", "一直", "以后", "统一", "规范", "模板", "ppt", "style")):
        cats.append("group_house_style")

    if not cats and edits:
        ops = {str(e.get("op") or "") for e in edits}
        if "dim" in ops or "recolor" in ops:
            cats.append("visual_hierarchy")
        if "set_style" in ops:
            cats.append("legibility")
        if "move" in ops:
            cats.append("layout_balance")
    return cats or ["group_house_style"]


def _extract_item_props(it: Any, *, off_x: float = 0.0, off_y: float = 0.0) -> Dict[str, Any]:
    props: Dict[str, Any] = {}
    if it.kind == "text":
        props["text"] = str(getattr(it, "raw_content", None) or it.plain_text() or "")
        props["size"] = round(float(getattr(it, "size", 12.0)), 1)
        props["color"] = str(getattr(it, "color", "#000000"))
        props["opacity"] = round(float(getattr(it, "opacity", 1.0)), 2)
    elif it.kind == "arrow":
        props["above"] = str(getattr(it, "above_text", "") or "")
        props["below"] = str(getattr(it, "below_text", "") or "")
        props["size"] = round(float(getattr(it, "label_size", 12.0)), 1)
        props["color"] = str(getattr(it, "color", "#000000"))
        props["line_width"] = round(float(getattr(it, "line_width", 1.4)), 2)
        props["head_size"] = int(getattr(it, "head_size", 850))
        props["head_width"] = int(getattr(it, "head_width", 300))
        props["head_center_size"] = int(getattr(it, "head_center_size", 750))
        props["style"] = str(getattr(it, "style", "solid"))
    elif it.kind == "curved_arrow":
        import math as _m

        props["color"] = str(getattr(it, "color", "#000000"))
        props["line_width"] = round(float(getattr(it, "line_width", 1.35)), 2)
        props["head_size"] = int(getattr(it, "head_size", 800))
        props["head_width"] = int(getattr(it, "head_width", 300))
        props["head_center_size"] = int(getattr(it, "head_center_size", 750))
        props["dashed"] = bool(getattr(it, "dashed", False))
        props["angular_size"] = round(float(getattr(it, "angular_size", 60.0)), 1)
        tx, ty = float(it.tail[0]), float(it.tail[1])
        hx, hy = float(it.head[0]), float(it.head[1])
        cx, cy = float(it.center[0]), float(it.center[1])
        rad = float(it.radius)
        t0, dt = it._arc_angles()
        t_mid = t0 + 0.5 * dt
        mx = cx + rad * _m.cos(t_mid)
        my = cy + rad * _m.sin(t_mid)
        dx, dy = hx - tx, hy - ty
        chord = _m.hypot(dx, dy)
        bend_pt = 0.0
        if chord > 1e-4:
            nx, ny = dy / chord, -dx / chord
            bend_pt = (mx - 0.5 * (tx + hx)) * nx + (my - 0.5 * (ty + hy)) * ny
        props["tail_pt"] = [round(tx + off_x, 2), round(ty + off_y, 2)]
        props["head_pt"] = [round(hx + off_x, 2), round(hy + off_y, 2)]
        props["arc_mid_pt"] = [round(mx + off_x, 2), round(my + off_y, 2)]
        props["bend_pt"] = round(bend_pt, 2)
    elif it.kind == "vector_drawing":
        buckets = ("rects", "ovals", "polygons", "curves", "lines", "arrows", "texts", "mols")
        props["part_count"] = sum(len(getattr(it, bk, None) or ()) for bk in buckets)
        props["color"] = str(getattr(it, "color", "#0F172A"))
        for bk in ("polygons", "curves", "lines", "rects", "ovals", "arrows"):
            lst = getattr(it, bk, None) or ()
            if lst and isinstance(lst[0], dict) and lst[0].get("line_width") is not None:
                props["line_width"] = round(float(lst[0]["line_width"]), 2)
                break
    elif it.kind == "mol":
        props["color"] = str(it.mol.dominant_color())
    elif hasattr(it, "color"):
        props["color"] = str(getattr(it, "color", "#000000"))
        if hasattr(it, "line_width"):
            props["line_width"] = round(float(getattr(it, "line_width", 1.2)), 2)
    return props


def _friendly_type(kind: str) -> str:
    return {
        "mol": "分子结构",
        "arrow": "反应箭头",
        "curved_arrow": "机理弧线",
        "text": "文字标注",
        "box": "分组外框",
        "bracket": "过渡态括号",
        "table": "筛选表格",
        "vector_drawing": "示意图元",
        "divider": "分隔线",
        "image": "插图",
    }.get(kind, "图形元素")


def _format_learned_prefs(home: Optional[Path]) -> List[Dict[str, Any]]:
    prefs = load_preferences(home=home)
    out: List[Dict[str, Any]] = []
    seen_notes: set[str] = set()
    for r in prefs.get("rules") or []:
        if not isinstance(r, dict) or not r.get("rule_id"):
            continue
        when = r.get("when") or {}
        action = r.get("action") or {}
        rat = r.get("rationale") or {}
        note = str(rat.get("note") or "").strip()
        if note:
            seen_notes.add(note.lower())
        op = str(action.get("op") or "")
        if note:
            label = note
        elif op == "dim":
            label = f"失败/特定结构自动置灰（{action.get('color', '#8A8F99')}）"
        elif op == "set_style" and action.get("label_size"):
            label = f"反应条件默认 {action['label_size']} 号字"
        elif op == "set_style" and action.get("size"):
            label = f"文字标注默认 {action['size']} 号字"
        elif op == "show_terminal_me":
            label = "末端甲基显式写出 Me"
        else:
            label = f"自动样式规则（{op}）"
        out.append(
            {
                "id": str(r["rule_id"]),
                "kind": "rule",
                "enabled": bool(r.get("enabled", True)),
                "pinned": bool(r.get("pinned", False)),
                "preset": str(when.get("preset", "*")),
                "summary": label,
                "note": "自动生效",
            }
        )
    for g in prefs.get("guidance") or []:
        if not isinstance(g, dict) or not g.get("note"):
            continue
        txt = str(g["note"]).strip()
        if txt.lower() in seen_notes:
            continue
        out.append(
            {
                "id": str(g.get("id") or ""),
                "kind": "guidance",
                "enabled": bool(g.get("enabled", True)),
                "pinned": True,
                "preset": str(g.get("preset", "*")),
                "summary": txt,
                "note": "AI 每次画图都会遵守",
            }
        )
    return out


class StudioState:
    """Thread-safe controller backing a live `.csmith.json` document in ChemSmith Studio."""

    def __init__(
        self,
        doc_path: Union[str, Path],
        *,
        preset: str = "paper",
        home: Optional[Union[str, Path]] = None,
    ) -> None:
        self.home: Optional[Path] = Path(home).expanduser().resolve() if home else None
        self._lock = threading.RLock()
        self._undo_stack: List[Dict[str, Any]] = []
        self._redo_stack: List[Dict[str, Any]] = []
        self._initial_doc: Dict[str, Any] = {}
        self._last_self_write_sig: Tuple[int, int] = (0, 0)
        self._ai_events: List[Dict[str, Any]] = []
        self._ai_seq: int = 0
        self._paper_box: Optional[Tuple[float, float, float, float]] = None
        self.doc_path: Path = Path(doc_path).expanduser().resolve()
        self.switch_doc(self.doc_path, preset=preset)

    def switch_doc(self, doc_path: Union[str, Path], *, preset: str = "paper") -> Dict[str, Any]:
        """Switch this live Studio window to another `.csmith.json` (or create it if missing)."""
        from .desktop_ipc import register_live_doc

        with self._lock:
            dp = Path(doc_path).expanduser().resolve()
            if not dp.is_file():
                dp.parent.mkdir(parents=True, exist_ok=True)
                cv_init = LiveCanvas(preset=preset, use_local_prefs=False)
                cv_init._wb.save_doc(dp, doc_id=dp.stem.replace(".csmith", ""), notify_live=False)
            self.doc_path = dp
            self._initial_doc = json.loads(dp.read_text(encoding="utf-8"))
            self._last_self_write_sig = self._record_disk_sig()
            self._undo_stack.clear()
            self._redo_stack.clear()
            self._paper_box = None
            open_n = sum(
                1 for n in (self._initial_doc.get("review_notes") or [])
                if isinstance(n, dict) and n.get("status", "open") == "open"
            )
            register_live_doc(dp, open_review_count=open_n, home=self.home)
            return self.version_info()

    def _record_disk_sig(self) -> Tuple[int, int]:
        try:
            st = self.doc_path.stat()
            return (int(st.st_mtime_ns), int(st.st_size))
        except OSError:
            return (0, 0)

    def is_external_change(self) -> bool:
        """Return True iff the file on disk changed from outside this StudioState (e.g. AI / CLI / MCP)."""
        with self._lock:
            sig = self._record_disk_sig()
            return sig[0] > 0 and sig != self._last_self_write_sig

    def sync_external_baseline(self, doc: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        """Reset human-edit diff baseline after an external AI/CLI write so AI edits are never counted as human tweaks."""
        with self._lock:
            if isinstance(doc, dict):
                self._initial_doc = copy.deepcopy(doc)
            elif self.doc_path.is_file():
                try:
                    self._initial_doc = json.loads(self.doc_path.read_text(encoding="utf-8"))
                except Exception:
                    pass
            self._last_self_write_sig = self._record_disk_sig()
            self._undo_stack.clear()
            self._redo_stack.clear()
            return self.version_info()

    def version_info(self) -> Dict[str, Any]:
        """Ultra-fast file fingerprint for real-time auto-sync without re-rendering PNG."""
        with self._lock:
            try:
                st = self.doc_path.stat()
                mtime_ns = int(st.st_mtime_ns)
                size = int(st.st_size)
            except OSError:
                mtime_ns = 0
                size = 0
            return {
                "ok": True,
                "doc": str(self.doc_path),
                "doc_name": self.doc_path.name.replace(".csmith.json", ""),
                "mtime_ns": mtime_ns,
                "size": size,
                "ai_seq": self._ai_seq,
            }

    def push_ai_step(
        self,
        *,
        doc: Dict[str, Any],
        label: str,
        target_bbox_bl: Optional[Sequence[float]] = None,
        doc_path: Optional[str] = None,
        width_px: int = 1200,
    ) -> Dict[str, Any]:
        """Render an incremental AI drawing step frame with exact virtual-cursor coordinates and enqueue it."""
        with self._lock:
            if doc_path:
                dp_new = Path(doc_path).expanduser().resolve()
                if dp_new != self.doc_path:
                    self.doc_path = dp_new
            # Every AI drawing step advances the baseline so AI edits are never attributed to manual human edits
            self._initial_doc = copy.deepcopy(doc)
            self._last_self_write_sig = self._record_disk_sig()
            self._undo_stack.clear()
            self._redo_stack.clear()
            cv = LiveCanvas(preset=str(doc.get("preset") or "paper"), _wb=LiveCanvas.open_from_dict(doc)) if hasattr(LiveCanvas, "open_from_dict") else None
            if cv is None:
                from .workbench.canvas import Canvas as WBCanvas

                wb = WBCanvas.from_doc(doc, use_local_prefs=False)
            else:
                wb = cv._wb
            bl = max(1.0, float(wb.metrics.bond_length))
            margin_pt = 24.0
            with tempfile.TemporaryDirectory() as td:
                td_p = Path(td)
                cdxml_p = td_p / "step.cdxml"
                png_p = td_p / "step.png"
                xml_txt, page_w_raw, page_h_raw, meta = wb._build_cdxml(
                    margin_pt=margin_pt,
                    frame_width_pt=wb.frame_width_pt,
                    frame_height_pt=wb.frame_height_pt,
                    white_frame=True,
                    center_in_frame=False,
                )
                cdxml_p.write_text(xml_txt, encoding="utf-8")
                from .render.preview import render_preview
                from PIL import Image

                render_preview(cdxml_p, out_svg=None, out_png=png_p, width_px=int(width_px))
                with Image.open(png_p) as im:
                    im_w, im_h = im.size
                png_b64 = base64.b64encode(png_p.read_bytes()).decode("ascii")

            page_w = max(1.0, float(page_w_raw))
            page_h = max(1.0, float(page_h_raw))
            off_dx = float(meta.get("offset_dx", 0.0))
            off_dy = float(meta.get("offset_dy", 0.0))
            sx = im_w / page_w
            sy = im_h / page_h

            focus_px: Optional[List[float]] = None
            cursor_px: List[float] = [round(im_w * 0.5, 1), round(im_h * 0.5, 1)]
            if target_bbox_bl is not None and len(target_bbox_bl) == 4:
                x0 = (float(target_bbox_bl[0]) * bl + off_dx) * sx
                y0 = (float(target_bbox_bl[1]) * bl + off_dy) * sy
                x1 = (float(target_bbox_bl[2]) * bl + off_dx) * sx
                y1 = (float(target_bbox_bl[3]) * bl + off_dy) * sy
                focus_px = [round(x0, 1), round(y0, 1), round(x1, 1), round(y1, 1)]
                cursor_px = [round(0.5 * (x0 + x1), 1), round(0.5 * (y0 + y1), 1)]
            elif wb._items:
                bx0, by0, bx1, by1 = wb._items[-1].bbox()
                x0 = (bx0 + off_dx) * sx
                y0 = (by0 + off_dy) * sy
                x1 = (bx1 + off_dx) * sx
                y1 = (by1 + off_dy) * sy
                focus_px = [round(x0, 1), round(y0, 1), round(x1, 1), round(y1, 1)]
                cursor_px = [round(0.5 * (x0 + x1), 1), round(0.5 * (y0 + y1), 1)]

            self._ai_seq += 1
            ev = {
                "seq": self._ai_seq,
                "label": str(label or "AI 正在绘制…"),
                "image_w": im_w,
                "image_h": im_h,
                "png_base64": png_b64,
                "cursor_px": cursor_px,
                "focus_bbox_px": focus_px,
                "doc_name": self.doc_path.name.replace(".csmith.json", ""),
            }
            self._ai_events.append(ev)
            if len(self._ai_events) > 60:
                self._ai_events.pop(0)
            return {"ok": True, "seq": self._ai_seq}

    def get_ai_events(self, since_seq: int = 0) -> Dict[str, Any]:
        with self._lock:
            evs = [e for e in self._ai_events if int(e["seq"]) > int(since_seq)]
            return {"ok": True, "latest_seq": self._ai_seq, "events": evs}

    def _load(self) -> LiveCanvas:
        return LiveCanvas.open(self.doc_path, use_local_prefs=False)

    def _push_undo(self) -> None:
        cur = json.loads(self.doc_path.read_text(encoding="utf-8"))
        self._undo_stack.append(cur)
        self._redo_stack.clear()
        if len(self._undo_stack) > 40:
            self._undo_stack.pop(0)

    def _save(self, cv: LiveCanvas) -> None:
        cv._wb.save_doc(
            self.doc_path,
            doc_id=cv._wb.doc_id or self.doc_path.stem.replace(".csmith", ""),
            notify_live=False,
        )
        self._last_self_write_sig = self._record_disk_sig()

    def snapshot(self, *, width_px: int = 1600, grid_bl: bool = False) -> Dict[str, Any]:
        """Return live rendered PNG, canvas transform, items, conflicts, red-pen notes, live diff, and learned habits."""
        with self._lock:
            cv = self._load()
            wb = cv._wb
            bl = max(1.0, float(wb.metrics.bond_length))
            margin_pt = 24.0
            with tempfile.TemporaryDirectory() as td:
                td_p = Path(td)
                cdxml_p = td_p / "proj.cdxml"
                png_p = td_p / "proj.png"
                xml_txt, page_w_raw, page_h_raw, meta = wb._build_cdxml(
                    margin_pt=margin_pt,
                    frame_width_pt=wb.frame_width_pt,
                    frame_height_pt=wb.frame_height_pt,
                    white_frame=True,
                    center_in_frame=False,
                )
                if grid_bl:
                    info_sg = wb.sight_overlay(png_p, width_px=int(width_px), margin_pt=margin_pt)
                    cfs = info_sg.get("conflicts", [])
                    from PIL import Image

                    with Image.open(png_p) as im:
                        im_w, im_h = im.size
                else:
                    cdxml_p.write_text(xml_txt, encoding="utf-8")
                    from .render.preview import render_preview
                    from PIL import Image

                    render_preview(cdxml_p, out_svg=None, out_png=png_p, width_px=int(width_px))
                    with Image.open(png_p) as im:
                        im_w, im_h = im.size
                    cfs = wb.conflicts()
                png_b64 = base64.b64encode(png_p.read_bytes()).decode("ascii")

            page_w = max(1.0, float(page_w_raw))
            page_h = max(1.0, float(page_h_raw))
            off_dx = float(meta.get("offset_dx", 0.0))
            off_dy = float(meta.get("offset_dy", 0.0))
            sx = im_w / page_w
            sy = im_h / page_h

            def _bl_to_px(x_bl: float, y_bl: float) -> Tuple[float, float]:
                return ((x_bl * bl + off_dx) * sx, (y_bl * bl + off_dy) * sy)

            items_out: List[Dict[str, Any]] = []
            for it in wb._items:
                bx0, by0, bx1, by1 = it.bbox()
                px0 = (bx0 + off_dx) * sx
                py0 = (by0 + off_dy) * sy
                px1 = (bx1 + off_dx) * sx
                py1 = (by1 + off_dy) * sy
                items_out.append(
                    {
                        "id": it.item_id,
                        "name": it.name or it.item_id,
                        "type": it.kind,
                        "label": _friendly_type(it.kind),
                        "bbox_px": [round(px0, 1), round(py0, 1), round(px1, 1), round(py1, 1)],
                        "bbox_bl": [round(bx0 / bl, 2), round(by0 / bl, 2), round(bx1 / bl, 2), round(by1 / bl, 2)],
                        "props": _extract_item_props(it),
                    }
                )

            conflicts_out: List[Dict[str, Any]] = []
            for cf in cfs:
                c_copy = dict(cf)
                cb = cf.get("bbox")
                if cb and len(cb) == 4:
                    c_copy["bbox_px"] = [
                        round((float(cb[0]) + off_dx) * sx, 1),
                        round((float(cb[1]) + off_dy) * sy, 1),
                        round((float(cb[2]) + off_dx) * sx, 1),
                        round((float(cb[3]) + off_dy) * sy, 1),
                    ]
                conflicts_out.append(c_copy)

            notes_out: List[Dict[str, Any]] = []
            for n in wb.list_review_notes():
                nc = dict(n)
                bb_bl = nc.get("bbox_bl")
                if isinstance(bb_bl, (list, tuple)) and len(bb_bl) == 4:
                    p0 = _bl_to_px(float(bb_bl[0]), float(bb_bl[1]))
                    p1 = _bl_to_px(float(bb_bl[2]), float(bb_bl[3]))
                    nc["bbox_px"] = [round(p0[0], 1), round(p0[1], 1), round(p1[0], 1), round(p1[1], 1)]
                notes_out.append(nc)

            cur_doc = wb.to_doc(doc_id=wb.doc_id)
            raw_diffs = diff_docs(self._initial_doc, cur_doc)
            live_edits = summarize_diff_human(raw_diffs, bond_length=bl)
            open_cnt = sum(1 for n in notes_out if n.get("status") == "open")
            ver = self.version_info()

            handoff_prompt = (
                f"我已在画板上标注了 {open_cnt} 处红笔修改意见，请运行 cs inspect 查看并按要求改好。"
                if open_cnt
                else "我已在画板上微调好这张图，请运行 cs inspect 查看最新状态并继续。"
            )

            return {
                "ok": True,
                "doc": str(self.doc_path),
                "doc_name": ver["doc_name"],
                "mtime_ns": ver["mtime_ns"],
                "ai_seq": self._ai_seq,
                "preset": cv.preset,
                "bond_length_pt": bl,
                "offset_dx_pt": round(off_dx, 3),
                "offset_dy_pt": round(off_dy, 3),
                "sx": round(sx, 5),
                "sy": round(sy, 5),
                "px_per_bl_x": round(bl * sx, 3),
                "px_per_bl_y": round(bl * sy, 3),
                "image_w": im_w,
                "image_h": im_h,
                "png_base64": png_b64,
                "items": items_out,
                "conflict_count": len(conflicts_out),
                "conflicts": conflicts_out,
                "review_notes": notes_out,
                "open_review_count": open_cnt,
                "live_edits": live_edits,
                "live_edit_count": len(live_edits),
                "learned_prefs": _format_learned_prefs(self.home),
                "handoff_prompt": handoff_prompt,
                "can_undo": bool(self._undo_stack),
                "categories": list(RATIONALE_CATEGORIES),
                "scopes": list(FEEDBACK_SCOPES),
            }

    def move(self, target: str, dx_bl: float, dy_bl: float) -> Dict[str, Any]:
        with self._lock:
            self._push_undo()
            cv = self._load()
            cv.move(target, dx=float(dx_bl), dy=float(dy_bl))
            self._save(cv)
            return self.snapshot()

    def move_items(self, targets: Sequence[str], dx_bl: float, dy_bl: float) -> Dict[str, Any]:
        """Translate multiple selected items together as one atomic undoable edit."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            for t in targets:
                cv.move(t, dx=float(dx_bl), dy=float(dy_bl))
            self._save(cv)
            return self.svg_snapshot()

    def layout(
        self,
        targets: List[str],
        *,
        refit: bool = False,
        align: Optional[str] = None,
        pack: Optional[str] = None,
        gap: Optional[float] = None,
    ) -> Dict[str, Any]:
        with self._lock:
            self._push_undo()
            cv = self._load()
            tgt_arg: Any = targets[0] if refit and len(targets) == 1 else targets
            cv.layout(tgt_arg, refit=refit, align=align, pack=pack, gap=gap)
            self._save(cv)
            return self.snapshot()

    def edit(
        self,
        target: str,
        *,
        text: Optional[str] = None,
        above: Optional[str] = None,
        below: Optional[str] = None,
        dim: Optional[bool] = None,
        color: Optional[str] = None,
        size: Optional[float] = None,
        rotate: Optional[float] = None,
        bend: Optional[float] = None,
        remove: bool = False,
        flip: bool = False,
    ) -> Dict[str, Any]:
        with self._lock:
            self._push_undo()
            cv = self._load()
            cv.edit(
                target,
                text=text,
                above=above,
                below=below,
                dim=dim,
                color=color,
                size=size,
                rotate=rotate,
                bend=bend,
                remove=remove,
                flip=flip,
            )
            self._save(cv)
            return self.snapshot()

    def add_note(
        self,
        *,
        instruction: str,
        target: Optional[str] = None,
        bbox_bl: Optional[Sequence[float]] = None,
        point_bl: Optional[Sequence[float]] = None,
        kind: str = "box",
        strokes_bl: Optional[Sequence[Sequence[Sequence[float]]]] = None,
        arrow_bl: Optional[Dict[str, Any]] = None,
        category: Optional[str] = None,
        scope: str = "this_figure_only",
        learn: bool = False,
    ) -> Dict[str, Any]:
        with self._lock:
            self._push_undo()
            cv = self._load()
            inferred_cat = str(category or _infer_categories_from_text(instruction)[0])
            eff_scope = "local_lab_preference" if (learn and scope == "this_figure_only") else scope
            entry = cv._wb.add_review_note(
                instruction,
                target=target,
                bbox_bl=bbox_bl,
                point_bl=point_bl,
                kind=kind,
                strokes_bl=strokes_bl,
                arrow_bl=arrow_bl,
                category=inferred_cat,
                scope=eff_scope,
            )
            self._save(cv)
            if learn:
                record_coaching_note(
                    instruction,
                    categories=(inferred_cat,),
                    scope=eff_scope,
                    preset=cv._wb.preset,
                    target=target,
                    bbox_bl=entry.get("bbox_bl"),
                    doc_id=cv._wb.doc_id,
                    home=self.home,
                )
            snap = self.snapshot()
            snap["added_note"] = entry
            return snap

    def set_locked(self, targets: Sequence[str], locked: bool) -> Dict[str, Any]:
        """Toggle physical execution freeze lock on one or more canvas items."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            for t in targets:
                try:
                    it = cv._wb.resolve(str(t))._item
                    it.locked = bool(locked)
                except Exception:
                    continue
            self._save(cv)
            return self.svg_snapshot()

    def set_frame_step(self, targets: Sequence[str], step: Optional[int]) -> Dict[str, Any]:
        """Assign presentation reveal step (1..N, or None/0 for always-visible base) to items."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            val = int(step) if (step is not None and int(step) > 0) else None
            for t in targets:
                try:
                    it = cv._wb.resolve(str(t))._item
                    it.frame_step = val
                except Exception:
                    continue
            self._save(cv)
            return self.svg_snapshot()

    def set_style_override(self, targets: Sequence[str], override: Optional[Dict[str, Any]]) -> Dict[str, Any]:
        """Mark or clear Figma-style local style override on specific items."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            for t in targets:
                try:
                    it = cv._wb.resolve(str(t))._item
                    it.style_override = dict(override) if override else {}
                except Exception:
                    continue
            self._save(cv)
            return self.svg_snapshot()

    def revert_last_ai(self) -> Dict[str, Any]:
        """One-click rollback of the latest AI edit turn using the automatic pre-AI checkpoint."""
        from .visual_diff import revert_last_ai_turn

        with self._lock:
            self._push_undo()
            res = revert_last_ai_turn(self.doc_path)
            if not res.get("ok"):
                return res
            self.sync_external_baseline()
            snap = self.svg_snapshot()
            snap["reverted"] = res
            return snap

    def revert_single_item(self, item_name: str) -> Dict[str, Any]:
        """Restore only one specific disturbed item from the latest pre-AI checkpoint."""
        from .visual_diff import revert_single_item as _revert_one

        with self._lock:
            self._push_undo()
            res = _revert_one(self.doc_path, item_name)
            if not res.get("ok"):
                return res
            self._last_self_write_sig = self._record_disk_sig()
            snap = self.svg_snapshot()
            snap["reverted_item"] = item_name
            return snap

    def resolve_note(self, note_id: str, *, resolution: str = "", learn: bool = False) -> Dict[str, Any]:
        with self._lock:
            self._push_undo()
            cv = self._load()
            entry = cv._wb.resolve_review_note(note_id, resolution=resolution)
            self._save(cv)
            if learn:
                record_coaching_note(
                    str(entry.get("instruction") or ""),
                    categories=(str(entry.get("category") or "layout_balance"),),
                    scope="local_lab_preference" if entry.get("scope") == "this_figure_only" else str(entry.get("scope")),
                    preset=cv._wb.preset,
                    target=entry.get("target"),
                    bbox_bl=entry.get("bbox_bl"),
                    doc_id=cv._wb.doc_id,
                    home=self.home,
                )
            return self.snapshot()

    def delete_note(self, note_id: str) -> Dict[str, Any]:
        with self._lock:
            self._push_undo()
            cv = self._load()
            cv._wb.delete_review_note(note_id)
            self._save(cv)
            return self.snapshot()

    def undo(self) -> Dict[str, Any]:
        with self._lock:
            if self._undo_stack:
                cur = json.loads(self.doc_path.read_text(encoding="utf-8"))
                self._redo_stack.append(cur)
                prev = self._undo_stack.pop()
                self.doc_path.write_text(json.dumps(prev, ensure_ascii=False, indent=2), encoding="utf-8")
                self._last_self_write_sig = self._record_disk_sig()
            return self.snapshot()

    def redo(self) -> Dict[str, Any]:
        with self._lock:
            if self._redo_stack:
                cur = json.loads(self.doc_path.read_text(encoding="utf-8"))
                self._undo_stack.append(cur)
                nxt = self._redo_stack.pop()
                self.doc_path.write_text(json.dumps(nxt, ensure_ascii=False, indent=2), encoding="utf-8")
                self._last_self_write_sig = self._record_disk_sig()
            return self.svg_snapshot()

    def duplicate_items(self, targets: Sequence[str], *, dx_bl: float = 1.4, dy_bl: float = 1.0) -> Dict[str, Any]:
        """Clone selected molecules/items with a clean offset (Ctrl+D)."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            for t in targets:
                it = cv._wb.resolve(t)._item
                base_n = str(it.name or it.item_id or "item")
                used_n = {str(x.name or x.item_id) for x in cv._wb._items}
                k_c = 1
                dup_n = f"{base_n}_copy"
                while dup_n in used_n:
                    k_c += 1
                    dup_n = f"{base_n}_copy{k_c}"
                if it.kind == "mol":
                    m_copy = it.mol.clone()
                    bx0, by0, _, _ = it.bbox()
                    bl = max(1.0, float(cv.bl))
                    cv.add(m_copy, at=(bx0 / bl + dx_bl, by0 / bl + dy_bl), name=dup_n)
                elif it.kind == "text":
                    bx0, by0, _, _ = it.bbox()
                    bl = max(1.0, float(cv.bl))
                    cv.text(it.plain_text(), at=(bx0 / bl + dx_bl, by0 / bl + dy_bl), color=getattr(it, "color", None), name=dup_n)
            self._save(cv)
            return self.svg_snapshot()

    def toggle_terminal_me(self, mol_name: str) -> Dict[str, Any]:
        """Explicitly label terminal methyl groups (`Me`) on the selected molecule."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            it = cv._wb.resolve(mol_name)._item
            if it.kind == "mol":
                it.mol.show_terminal_me()
            self._save(cv)
            return self.svg_snapshot()

    def flip_vertical(self, mol_name: str) -> Dict[str, Any]:
        """Vertically flip a selected molecule."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            it = cv._wb.resolve(mol_name)._item
            if it.kind == "mol":
                it.mol.flip_v()
            self._save(cv)
            return self.svg_snapshot()

    def add_polymer_bracket(self, mol_name: str, subscript: str = "n") -> Dict[str, Any]:
        """Attach native CDX polymer repeat brackets `[ ]n` across outer bonds of the selected molecule."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            it = cv._wb.resolve(mol_name)._item
            if it.kind == "mol" and len(it.mol._bonds) >= 2:
                b_first = it.mol._bonds[0]
                b_last = it.mol._bonds[-1]
                u1, v1 = b_first.get("b") or b_first.get("u"), b_first.get("e") or b_first.get("v")
                u2, v2 = b_last.get("b") or b_last.get("u"), b_last.get("e") or b_last.get("v")
                it.mol.repeat_bracket([(u1, v1), (u2, v2)], subscript=subscript or "n")
            self._save(cv)
            return self.svg_snapshot()

    def change_preset(self, preset: str) -> Dict[str, Any]:
        """Switch canvas publication style preset (acs / nature / paper / thesis / slide) cleanly."""
        from .live import PRESETS

        with self._lock:
            self._push_undo()
            spec = PRESETS.get(str(preset).strip().lower(), PRESETS["paper"])
            raw = json.loads(self.doc_path.read_text(encoding="utf-8"))
            raw["preset"] = spec["wb_preset"]
            m = raw.setdefault("metrics", {})
            m["bond_length"] = float(spec["bond_length"])
            m["label_size"] = float(spec["label_size"])
            m["caption_size"] = float(spec["caption_size"])
            for k in ("line_width", "bold_width", "bond_spacing", "margin_width"):
                if k in spec:
                    m[k] = float(spec[k])
            self.doc_path.write_text(json.dumps(raw, ensure_ascii=False, indent=2), encoding="utf-8")
            self._last_self_write_sig = self._record_disk_sig()
            return self.svg_snapshot()

    def analyze_molecule(self, mol_name: str) -> Dict[str, Any]:
        """Compute RDKit formula, MW, exact mass, and 4-decimal HRMS adducts via unified Mol.analyze()."""
        with self._lock:
            cv = self._load()
            it = cv._wb.resolve(mol_name)._item
            if it.kind != "mol":
                return {"ok": False, "error": "选中的对象不是分子结构"}
            res = it.mol.analyze()
            res["name"] = mol_name
            return res

    def generate_from_input(
        self,
        raw_input: str,
        *,
        mode: str = "auto",
        at_bl: Optional[Tuple[float, float]] = None,
    ) -> Dict[str, Any]:
        """Convert SMILES, 3-letter peptide sequence (Ala-Gly-Cys-Ser), or template spec directly to canvas."""
        from .live import Mol as LiveMol

        txt = str(raw_input or "").strip()
        if not txt:
            raise ValueError("请输入 SMILES、多肽序列或化学模板名")

        with self._lock:
            self._push_undo()
            cv = self._load()
            pos = at_bl
            if pos is None:
                if cv._wb._items:
                    max_x = max(it.bbox()[2] for it in cv._wb._items)
                    avg_y = sum(0.5 * (it.bbox()[1] + it.bbox()[3]) for it in cv._wb._items) / len(cv._wb._items)
                    pos = (max_x / max(1.0, cv.bl) + 2.5, avg_y / max(1.0, cv.bl))
                else:
                    pos = (2.0, 2.0)

            low_m = str(mode or "auto").strip().lower()
            if low_m == "peptide_bead":
                cv.widget("peptide", txt, at=pos)
            else:
                # Reject free-form natural language (e.g. Chinese prose or multi-word descriptions)
                # so it cleanly hands off to the user's AI session instead of being misread as SMILES.
                if any(ord(ch) > 127 for ch in txt) or (" " in txt and "-" not in txt):
                    raise ValueError("NATURAL_LANGUAGE_REQUEST")
                # Unified kernel: Mol.stamp natively handles SMILES, 3-letter peptide sequences, and built-in templates
                cv.add(LiveMol(txt), at=pos)
            self._save(cv)
            return self.svg_snapshot()

    def generate_or_handoff_ai(
        self,
        raw_input: str,
        *,
        mode: str = "auto",
        at_bl: Optional[Tuple[float, float]] = None,
    ) -> Dict[str, Any]:
        """Try instant deterministic generation first; seamlessly hand off free-form natural language to the user's AI session."""
        from .assistant_hub import add_inbox_task, build_inbox_handoff_prompt

        txt = str(raw_input or "").strip()
        if not txt:
            return {"ok": False, "route": "empty", "error": "请输入结构或自然语言描述"}
        try:
            snap = self.generate_from_input(txt, mode=mode, at_bl=at_bl)
            snap["route"] = "local"
            return snap
        except Exception:
            task = add_inbox_task(
                f"在当前画布中绘制：{txt}",
                kind="request",
                title=txt[:24],
                doc_path=self.doc_path,
                home=self.home,
            )
            prompt = build_inbox_handoff_prompt(single_task=task, home=self.home)
            return {
                "ok": True,
                "route": "ai_handoff",
                "task": task,
                "prompt": prompt,
                "query": txt,
            }

    def copy_clipboard(self) -> Dict[str, Any]:
        with self._lock:
            cv = self._load()
            return copy_to_clipboard(cv, include_png=True)

    def paste_clipboard(self) -> Dict[str, Any]:
        with self._lock:
            clip = read_cdx_from_clipboard()
            if not clip.get("ok"):
                return clip
            self._push_undo()
            cv = self._load()
            with tempfile.TemporaryDirectory() as td:
                tmp_xml = Path(td) / "pasted.cdxml"
                tmp_xml.write_text(str(clip["cdxml"]), encoding="utf-8")
                cv.import_from(tmp_xml)
            self._save(cv)
            snap = self.snapshot()
            snap["pasted_format"] = clip.get("format")
            return snap

    def import_uploaded_file(self, filename: str, content_b64: str) -> Dict[str, Any]:
        """Accept drag-and-drop `.cdx`, `.cdxml`, or `.csmith.json` directly into the live canvas."""
        with self._lock:
            raw = base64.b64decode(content_b64.encode("ascii"))
            fname = Path(filename or "dropped.cdxml").name
            low = fname.lower()
            self._push_undo()
            if low.endswith(".csmith.json") or low.endswith(".json"):
                parsed = json.loads(raw.decode("utf-8-sig"))
                self.doc_path.write_text(json.dumps(parsed, ensure_ascii=False, indent=2), encoding="utf-8")
                self._initial_doc = parsed
                self._last_self_write_sig = self._record_disk_sig()
                return self.snapshot()
            if low.endswith(".cdx") or low.endswith(".cdxml"):
                cv = self._load()
                with tempfile.TemporaryDirectory() as td:
                    tmp_p = Path(td) / fname
                    tmp_p.write_bytes(raw)
                    cv.import_from(tmp_p)
                self._save(cv)
                return self.snapshot()
            return {"ok": False, "error": f"暂不支持拖入该格式：{fname}（请拖入 .cdx、.cdxml 或 .csmith.json）"}

    def export_files(self, out_base: Optional[str] = None) -> Dict[str, Any]:
        with self._lock:
            cv = self._load()
            target = Path(out_base) if out_base else self.doc_path.with_name(self.doc_path.name.replace(".csmith.json", ""))
            return cv.export(target, formats=("json", "cdx", "cdxml", "png", "svg", "sight"))

    def export_single_file(
        self,
        kind: str,
        dest_path: Union[str, Path],
        *,
        dpi: int = 300,
        transparent: bool = False,
    ) -> Dict[str, Any]:
        """Export current figure directly to a chosen PNG (white/transparent, 300/600 DPI), JPG, SVG, CDX, or CDXML."""
        from .canvas.vector_doc import cdxml_text_to_vector_doc
        from .io.normalizer import cdxml_text_to_cdx_bytes
        from .render.png_renderer import render_png
        from .render.svg_renderer import render_svg_text

        with self._lock:
            cv = self._load()
            out_p = Path(dest_path).expanduser().resolve()
            out_p.parent.mkdir(parents=True, exist_ok=True)
            k = str(kind or "png").strip().lower()

            all_bbs = [it.bbox() for it in cv._wb._items]
            margin_pt = 16.0
            if all_bbs:
                fw = max(180.0, (max(b[2] for b in all_bbs) - min(b[0] for b in all_bbs)) + 2.0 * margin_pt)
                fh = max(120.0, (max(b[3] for b in all_bbs) - min(b[1] for b in all_bbs)) + 2.0 * margin_pt)
            else:
                fw, fh = 320.0, 200.0
            xml_txt, _, _, _ = cv._wb._build_cdxml(
                margin_pt=margin_pt,
                frame_width_pt=fw,
                frame_height_pt=fh,
                white_frame=not transparent,
                center_in_frame=False,
            )

            if k == "cdxml":
                out_p.write_text(xml_txt, encoding="utf-8")
            elif k == "cdx":
                out_p.write_bytes(cdxml_text_to_cdx_bytes(xml_txt))
            elif k == "svg":
                vdoc = cdxml_text_to_vector_doc(xml_txt, pad=4.0)
                out_p.write_text(render_svg_text(vdoc, transparent_bg=transparent), encoding="utf-8")
            elif k in ("png", "jpg", "jpeg"):
                vdoc = cdxml_text_to_vector_doc(xml_txt, pad=4.0)
                if k in ("jpg", "jpeg"):
                    from PIL import Image

                    with tempfile.TemporaryDirectory() as td:
                        tmp_png = Path(td) / "tmp.png"
                        render_png(vdoc, tmp_png, transparent=False, dpi=dpi)
                        with Image.open(tmp_png) as im:
                            im.convert("RGB").save(str(out_p), format="JPEG", quality=95, dpi=(dpi, dpi))
                else:
                    render_png(vdoc, out_p, transparent=transparent, dpi=dpi)
            else:
                return {"ok": False, "error": f"不支持的导出格式：{kind}"}
            return {"ok": True, "path": str(out_p), "kind": k}

    def prepare_chemdraw_open(self) -> Dict[str, Any]:
        """Write an up-to-date native `.cdx` file beside the current doc ready to open in ChemDraw."""
        base_stem = self.doc_path.name.replace(".csmith.json", "")
        cdx_p = self.doc_path.with_name(f"{base_stem}.cdx")
        return self.export_single_file("cdx", cdx_p)

    def insert_formal_image(
        self,
        image_path: Union[str, Path],
        *,
        crop_box: Optional[Sequence[float]] = None,
        flatten_white_bg: bool = True,
        width_bl: float = 8.0,
        at_bl: Optional[Tuple[float, float]] = None,
    ) -> Dict[str, Any]:
        """Insert a real experimental spectrum or photo as a first-class exportable canvas image."""
        from .container_bridge import prepare_formal_image

        with self._lock:
            self._push_undo()
            cv = self._load()
            clean_p = prepare_formal_image(
                image_path,
                out_dir=self.doc_path.parent / ".csmith_assets",
                crop_box=crop_box,
                flatten_white_bg=flatten_white_bg,
            )
            from PIL import Image

            with Image.open(clean_p) as im:
                iw, ih = im.size
            aspect = float(ih) / max(1.0, float(iw))
            bl = float(cv._wb.bond_length)
            w_pt = max(60.0, float(width_bl) * bl)
            h_pt = w_pt * aspect
            if at_bl is not None:
                x0, y0 = float(at_bl[0]) * bl, float(at_bl[1]) * bl
            else:
                all_bbs = [it.bbox() for it in cv._wb._items]
                x0 = (max(b[2] for b in all_bbs) + 1.5 * bl) if all_bbs else 0.0
                y0 = (min(b[1] for b in all_bbs)) if all_bbs else 0.0
            cv._wb.image(str(clean_p), at=(x0, y0), width=w_pt, height=h_pt, layer="background")
            self._save(cv)
            return self.svg_snapshot()

    def convert_reference_to_formal_image(self, *, flatten_white_bg: bool = True) -> Dict[str, Any]:
        """Promote the current temporary onion-skin reference image into a formal exportable spectrum/photo layer."""
        with self._lock:
            cv = self._load()
            ref = getattr(cv._wb, "reference_image", None)
            if not isinstance(ref, dict) or not ref.get("path"):
                return {"ok": False, "error": "当前画布没有参考底图"}
            img_p = Path(str(ref["path"]))
            if not img_p.is_file():
                return {"ok": False, "error": "参考底图文件已不存在"}
        snap = self.insert_formal_image(img_p, flatten_white_bg=flatten_white_bg)
        self.clear_reference_image()
        return self.svg_snapshot()

    def insert_vault_asset(self, id_or_alias: str) -> Dict[str, Any]:
        """Insert a reusable molecule, 3D sphere, or reaction scheme from the Personal Asset Vault."""
        from .container_bridge import load_vault_asset_doc

        doc = load_vault_asset_doc(id_or_alias, home=self.home)
        if doc is None:
            return {"ok": False, "error": f"未在素材夹中找到「{id_or_alias}」"}
        with self._lock:
            self._push_undo()
            cv = self._load()
            all_bbs = [it.bbox() for it in cv._wb._items]
            bl = float(cv._wb.bond_length)
            at_x = ((max(b[2] for b in all_bbs) / bl) + 1.8) if all_bbs else 0.0
            at_y = (min(b[1] for b in all_bbs) / bl) if all_bbs else 0.0
            cv.import_from(doc, at=(at_x, at_y))
            self._save(cv)
            return self.svg_snapshot()

    def insert_citation(
        self,
        journal: str,
        year: Union[int, str],
        volume: Union[int, str] = "",
        pages: Union[int, str] = "",
        *,
        authors: str = "",
    ) -> Dict[str, Any]:
        """Insert a publication-formatted literature citation badge onto the live canvas."""
        from .container_bridge import format_citation_rich

        rich_txt = format_citation_rich(journal, year, volume, pages, authors=authors)
        if not rich_txt:
            return {"ok": False, "error": "文献信息不能为空"}
        with self._lock:
            self._push_undo()
            cv = self._load()
            all_bbs = [it.bbox() for it in cv._wb._items]
            bl = float(cv._wb.bond_length)
            cx = (0.5 * (min(b[0] for b in all_bbs) + max(b[2] for b in all_bbs)) / bl) if all_bbs else 0.0
            by = ((max(b[3] for b in all_bbs) / bl) + 1.2) if all_bbs else 0.0
            cv.text(rich_txt, at=(cx, by))
            self._save(cv)
            return self.svg_snapshot()

    def export_office(
        self,
        kind: str,
        out_path: Union[str, Path],
        *,
        crop_vertical_white: bool = True,
        verify_with_chemdraw_com: bool = False,
    ) -> Dict[str, Any]:
        """Export current figure into a true double-click-editable `.pptx`, `.docx`, or safe-cropped A4 figure."""
        from .container_bridge import export_editable_docx, export_editable_pptx, export_safe_cropped_figure

        with self._lock:
            cv = self._load()
            k = str(kind or "pptx").strip().lower()
            if k == "pptx":
                return export_editable_pptx(
                    [cv._wb],
                    out_path,
                    crop_vertical_white=crop_vertical_white,
                    verify_with_chemdraw_com=verify_with_chemdraw_com,
                )
            if k == "docx":
                return export_editable_docx(
                    [cv._wb],
                    out_path,
                    crop_vertical_white=crop_vertical_white,
                    verify_with_chemdraw_com=verify_with_chemdraw_com,
                )
            if k == "safe_crop":
                return export_safe_cropped_figure(cv._wb, out_path, emit_cdx=True, emit_png=True)
            return {"ok": False, "error": f"不支持的交付格式：{kind}"}

    def record_feedback(
        self,
        *,
        categories: Optional[List[str]] = None,
        note: str = "",
        scope: str = "local_lab_preference",
        promote: bool = True,
        pin: bool = True,
        home: Optional[str] = None,
    ) -> Dict[str, Any]:
        """Diff session-start truth against current refined truth and save rationale into corpus & learned habits."""
        with self._lock:
            after_doc = json.loads(self.doc_path.read_text(encoding="utf-8"))
            eff_home = Path(home) if home else self.home
            bl = float((after_doc.get("metrics") or {}).get("bond_length", 25.2))
            raw_diffs = diff_docs(self._initial_doc, after_doc)
            eff_cats = list(categories) if categories else _infer_categories_from_text(note, summarize_diff_human(raw_diffs, bond_length=bl))
            res = record_edit_feedback(
                before_doc=copy.deepcopy(self._initial_doc),
                after_doc=after_doc,
                rationale={
                    "categories": eff_cats,
                    "note": note or "在画板中微调了样式与排版",
                },
                scope=scope,
                actor="human",
                doc_id=after_doc.get("doc_id") or self.doc_path.stem,
                save_trajectory=True,
                auto_promote=bool(promote),
                promote_min_count=1 if pin else 2,
                pin_promoted=bool(pin),
                record_note_if_unchanged=True,
                home=eff_home,
            )
            self._initial_doc = after_doc
            res["learned_prefs"] = _format_learned_prefs(eff_home)
            res["live_edits"] = []
            res["live_edit_count"] = 0
            return res

    def toggle_pref(self, item_id: str, enabled: Optional[bool] = None) -> Dict[str, Any]:
        with self._lock:
            res = toggle_preference_item(item_id, enabled=enabled, home=self.home)
            res["learned_prefs"] = _format_learned_prefs(self.home)
            return res

    def delete_pref(self, item_id: str) -> Dict[str, Any]:
        with self._lock:
            res = delete_preference_item(item_id, home=self.home)
            res["learned_prefs"] = _format_learned_prefs(self.home)
            return res

    # ------------------------------------------------------------------
    # Native Qt6 Vector Canvas API (lossless SVG + bond/atom/template ops)
    # ------------------------------------------------------------------

    @staticmethod
    def _wb_to_svg_geometry(
        wb: Any,
        *,
        margin_pt: float = 24.0,
        paper_box: Optional[Tuple[float, float, float, float]] = None,
        transparent_bg: bool = False,
    ) -> Tuple[str, float, float, float, float, float]:
        """Project a WBCanvas in pure memory (zero temp disk I/O) into lossless SVG + exact canvas->svg offset.

        When `paper_box=(px0, py0, px1, py1)` is given, the world origin stays locked at `(px0, py0)`
        so growing bonds, fusing rings, or deleting items never shifts or jumps the canvas!
        """
        from .canvas.vector_doc import VRect, cdxml_text_to_vector_doc
        from .render.svg_renderer import render_svg_text

        all_bbs = [
            b
            for b in (it.bbox() for it in wb._items)
            if len(b) == 4 and all(math.isfinite(float(v)) for v in b)
        ]
        if all_bbs:
            raw_w = (max(b[2] for b in all_bbs) - min(b[0] for b in all_bbs)) + 2.0 * margin_pt
            raw_h = (max(b[3] for b in all_bbs) - min(b[1] for b in all_bbs)) + 2.0 * margin_pt
            fw = max(240.0, min(12000.0, raw_w))
            fh = max(180.0, min(12000.0, raw_h))
        else:
            fw, fh = 420.0, 260.0

        xml_txt, page_w, page_h, meta = wb._build_cdxml(
            margin_pt=margin_pt,
            frame_width_pt=fw,
            frame_height_pt=fh,
            white_frame=True,
            center_in_frame=False,
        )
        vdoc = cdxml_text_to_vector_doc(xml_txt, pad=0.0)

        frame_vr = next(
            (
                it_v
                for it_v in vdoc.items
                if isinstance(it_v, VRect)
                and it_v.fill is None
                and (it_v.stroke or "").upper() == "#FFFFFF"
                and abs((it_v.x2 - it_v.x1) - page_w) < 2.5
                and abs((it_v.y2 - it_v.y1) - page_h) < 2.5
            ),
            None,
        )
        raw_off_x = float(meta.get("offset_dx", 0.0)) + (float(frame_vr.x1) if frame_vr is not None else 0.0)
        raw_off_y = float(meta.get("offset_dy", 0.0)) + (float(frame_vr.y1) if frame_vr is not None else 0.0)

        if paper_box is not None:
            px0, py0, px1, py1 = paper_box
            out_w = max(240.0, float(px1 - px0))
            out_h = max(180.0, float(py1 - py0))
            target_off_x = -float(px0)
            target_off_y = -float(py0)
            shift_x = target_off_x - raw_off_x
            shift_y = target_off_y - raw_off_y
            svg_txt = render_svg_text(
                vdoc,
                transparent_bg=transparent_bg,
                offset=(shift_x, shift_y),
                canvas_size=(out_w, out_h),
            )
            return svg_txt, out_w, out_h, target_off_x, target_off_y, float(wb.metrics.bond_length)

        svg_txt = render_svg_text(vdoc, transparent_bg=transparent_bg)
        return svg_txt, float(vdoc.width), float(vdoc.height), raw_off_x, raw_off_y, float(wb.metrics.bond_length)

    def _ensure_stable_paper_box(self, wb: Any) -> Tuple[float, float, float, float]:
        """Maintain a steady ChemDraw-like white paper sheet (with optional multi-page poster grid) that never jumps or shrinks."""
        bbs = [it.bbox() for it in wb._items]
        if bbs:
            cx0 = min(b[0] for b in bbs)
            cy0 = min(b[1] for b in bbs)
            cx1 = max(b[2] for b in bbs)
            cy1 = max(b[3] for b in bbs)
        else:
            cx0, cy0, cx1, cy1 = 0.0, 0.0, 260.0, 160.0

        pgrid = (wb.metadata or {}).get("canvas_page_grid") if isinstance(getattr(wb, "metadata", None), dict) else None
        req_cols = int(pgrid.get("cols", 0) or 0) if isinstance(pgrid, dict) else 0
        req_rows = int(pgrid.get("rows", 0) or 0) if isinstance(pgrid, dict) else 0
        page_w = max(240.0, float(pgrid.get("page_w", 595.0) or 595.0)) if isinstance(pgrid, dict) else 595.0
        page_h = max(240.0, float(pgrid.get("page_h", 842.0) or 842.0)) if isinstance(pgrid, dict) else 842.0
        min_w = max(840.0, req_cols * page_w) if req_cols >= 1 else 840.0
        min_h = max(540.0, req_rows * page_h) if req_rows >= 1 else 540.0

        if self._paper_box is None:
            pad_x = 180.0
            pad_y = 130.0
            px0 = cx0 - pad_x
            py0 = cy0 - pad_y
            px1 = cx1 + pad_x
            py1 = cy1 + pad_y
            if (px1 - px0) < min_w:
                if req_cols >= 1:
                    px1 = px0 + min_w
                else:
                    ex = 0.5 * (min_w - (px1 - px0))
                    px0 -= ex
                    px1 += ex
            if (py1 - py0) < min_h:
                if req_rows >= 1:
                    py1 = py0 + min_h
                else:
                    ey = 0.5 * (min_h - (py1 - py0))
                    py0 -= ey
                    py1 += ey
            self._paper_box = (round(px0, 2), round(py0, 2), round(px1, 2), round(py1, 2))
            return self._paper_box

        px0, py0, px1, py1 = self._paper_box
        guard = 48.0
        changed = False
        if (px1 - px0) < min_w:
            px1 = px0 + min_w
            changed = True
        if (py1 - py0) < min_h:
            py1 = py0 + min_h
            changed = True
        if cx0 - guard < px0:
            px0 = cx0 - 160.0
            changed = True
        if cy0 - guard < py0:
            py0 = cy0 - 120.0
            changed = True
        if cx1 + guard > px1:
            px1 = cx1 + 160.0
            changed = True
        if cy1 + guard > py1:
            py1 = cy1 + 120.0
            changed = True
        if changed:
            self._paper_box = (round(px0, 2), round(py0, 2), round(px1, 2), round(py1, 2))
        return self._paper_box

    def set_canvas_page_grid(
        self,
        cols: int = 0,
        rows: int = 0,
        *,
        page_w: float = 595.0,
        page_h: float = 842.0,
        label: str = "",
    ) -> Dict[str, Any]:
        """Configure ChemDraw-style multi-page poster canvas dimensions (cols x rows pages, or 0x0 auto)."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            wb = cv._wb
            if not isinstance(wb.metadata, dict):
                wb.metadata = {}
            c_n = max(0, min(12, int(cols)))
            r_n = max(0, min(20, int(rows)))
            if c_n == 0 and r_n == 0:
                wb.metadata.pop("canvas_page_grid", None)
            else:
                wb.metadata["canvas_page_grid"] = {
                    "cols": max(1, c_n),
                    "rows": max(1, r_n),
                    "page_w": max(240.0, float(page_w)),
                    "page_h": max(240.0, float(page_h)),
                    "label": str(label or f"{max(1, c_n)}×{max(1, r_n)} 页"),
                }
            self._paper_box = None
            self._save(cv)
            return self.svg_snapshot()

    @classmethod
    def render_doc_to_svg_frame(
        cls,
        doc: Dict[str, Any],
        *,
        label: str = "AI 正在绘制…",
        target_bbox_bl: Optional[Sequence[float]] = None,
    ) -> Dict[str, Any]:
        """Render an incremental `.csmith.json` dict into a lossless SVG step frame for the native AI ghost cursor."""
        from .workbench.canvas import Canvas as WBCanvas

        wb = WBCanvas.from_doc(doc, use_local_prefs=False)
        svg_txt, svg_w, svg_h, off_x, off_y, bl = cls._wb_to_svg_geometry(wb)
        focus_pt: Optional[List[float]] = None
        cursor_pt: List[float] = [round(svg_w * 0.5, 2), round(svg_h * 0.5, 2)]
        if target_bbox_bl is not None and len(target_bbox_bl) == 4:
            x0 = float(target_bbox_bl[0]) * bl + off_x
            y0 = float(target_bbox_bl[1]) * bl + off_y
            x1 = float(target_bbox_bl[2]) * bl + off_x
            y1 = float(target_bbox_bl[3]) * bl + off_y
            focus_pt = [round(x0, 2), round(y0, 2), round(x1, 2), round(y1, 2)]
            cursor_pt = [round(0.5 * (x0 + x1), 2), round(0.5 * (y0 + y1), 2)]
        elif wb._items:
            bx0, by0, bx1, by1 = wb._items[-1].bbox()
            x0, y0, x1, y1 = bx0 + off_x, by0 + off_y, bx1 + off_x, by1 + off_y
            focus_pt = [round(x0, 2), round(y0, 2), round(x1, 2), round(y1, 2)]
            cursor_pt = [round(0.5 * (x0 + x1), 2), round(0.5 * (y0 + y1), 2)]
        return {
            "ok": True,
            "label": str(label),
            "svg_text": svg_txt,
            "svg_w": svg_w,
            "svg_h": svg_h,
            "cursor_pt": cursor_pt,
            "focus_bbox_pt": focus_pt,
        }

    def svg_snapshot(self) -> Dict[str, Any]:
        """Return lossless SVG + exact scene coordinates on a steady fixed-origin paper sheet."""
        with self._lock:
            cv = self._load()
            wb = cv._wb
            pbox = self._ensure_stable_paper_box(wb)
            svg_txt, svg_w, svg_h, off_x, off_y, bl = self._wb_to_svg_geometry(
                wb,
                paper_box=pbox,
                transparent_bg=True,
            )

            items_out: List[Dict[str, Any]] = []
            atoms_out: List[Dict[str, Any]] = []
            bonds_out: List[Dict[str, Any]] = []
            valence_errors_out: List[Dict[str, Any]] = []

            for it in wb._items:
                bx0, by0, bx1, by1 = it.bbox()
                iname = it.name or it.item_id
                items_out.append(
                    {
                        "id": it.item_id,
                        "name": iname,
                        "type": it.kind,
                        "label": _friendly_type(it.kind),
                        "locked": bool(getattr(it, "locked", False)),
                        "frame_step": getattr(it, "frame_step", None),
                        "has_style_override": bool(getattr(it, "style_override", None)),
                        "bbox_pt": [round(bx0 + off_x, 2), round(by0 + off_y, 2), round(bx1 + off_x, 2), round(by1 + off_y, 2)],
                        "bbox_bl": [round(bx0 / bl, 2), round(by0 / bl, 2), round(bx1 / bl, 2), round(by1 / bl, 2)],
                        "props": _extract_item_props(it, off_x=off_x, off_y=off_y),
                    }
                )
                if it.kind == "mol":
                    mol = it.mol
                    role_by_nid = {nid: rname for rname, nid in (mol._role_ids or {}).items()}
                    for nid, nd in (mol._nodes or {}).items():
                        atoms_out.append(
                            {
                                "mol": iname,
                                "node_id": nid,
                                "site": role_by_nid.get(nid, nid),
                                "label": str(nd.get("label") or ""),
                                "element": nd.get("element", 6),
                                "x": round(float(nd["x"]) + off_x, 2),
                                "y": round(float(nd["y"]) + off_y, 2),
                            }
                        )
                    for bidx, bd in enumerate(mol._bonds or []):
                        u_id = bd.get("b") or bd.get("u")
                        v_id = bd.get("e") or bd.get("v")
                        nu = (mol._nodes or {}).get(u_id)
                        nv = (mol._nodes or {}).get(v_id)
                        if nu and nv:
                            bonds_out.append(
                                {
                                    "mol": iname,
                                    "bond_idx": bidx,
                                    "u": u_id,
                                    "v": v_id,
                                    "x1": round(float(nu["x"]) + off_x, 2),
                                    "y1": round(float(nu["y"]) + off_y, 2),
                                    "x2": round(float(nv["x"]) + off_x, 2),
                                    "y2": round(float(nv["y"]) + off_y, 2),
                                    "order": bd.get("order", 1),
                                    "display": str(bd.get("display") or ""),
                                }
                            )
                    for ve in mol.check_valences():
                        valence_errors_out.append(
                            {
                                "mol": iname,
                                "node_id": ve["node_id"],
                                "element": ve["element"],
                                "valence": ve["valence"],
                                "max_valence": ve["max_valence"],
                                "x": round(float(ve["x"]) + off_x, 2),
                                "y": round(float(ve["y"]) + off_y, 2),
                                "message": ve["message"],
                            }
                        )

            if items_out:
                content_bbox_pt = [
                    round(min(i["bbox_pt"][0] for i in items_out), 2),
                    round(min(i["bbox_pt"][1] for i in items_out), 2),
                    round(max(i["bbox_pt"][2] for i in items_out), 2),
                    round(max(i["bbox_pt"][3] for i in items_out), 2),
                ]
            else:
                content_bbox_pt = [round(svg_w * 0.25, 2), round(svg_h * 0.25, 2), round(svg_w * 0.75, 2), round(svg_h * 0.75, 2)]

            cfs = wb.conflicts()
            conflicts_out: List[Dict[str, Any]] = []
            for cf in cfs:
                names_in_cf = " ".join(str(cf.get(k) or "") for k in ("a", "b", "item_a", "item_b", "name", "message")).lower()
                if "_dot_" in names_in_cf or "atom_dot" in names_in_cf:
                    continue
                cc = dict(cf)
                cb = cf.get("bbox")
                if cb and len(cb) == 4:
                    cc["bbox_pt"] = [round(float(cb[0]) + off_x, 2), round(float(cb[1]) + off_y, 2), round(float(cb[2]) + off_x, 2), round(float(cb[3]) + off_y, 2)]
                conflicts_out.append(cc)

            notes_out: List[Dict[str, Any]] = []
            for n in wb.list_review_notes():
                nc = dict(n)
                bb_bl = nc.get("bbox_bl")
                if isinstance(bb_bl, (list, tuple)) and len(bb_bl) == 4:
                    nc["bbox_pt"] = [
                        round(float(bb_bl[0]) * bl + off_x, 2),
                        round(float(bb_bl[1]) * bl + off_y, 2),
                        round(float(bb_bl[2]) * bl + off_x, 2),
                        round(float(bb_bl[3]) * bl + off_y, 2),
                    ]
                st_bl = nc.get("strokes_bl")
                if isinstance(st_bl, list):
                    nc["strokes_pt"] = [
                        [[round(float(p[0]) * bl + off_x, 2), round(float(p[1]) * bl + off_y, 2)] for p in st if len(p) >= 2]
                        for st in st_bl
                        if isinstance(st, list)
                    ]
                arr_bl = nc.get("arrow_bl")
                if isinstance(arr_bl, dict) and arr_bl.get("from") and arr_bl.get("to"):
                    arr_pt = {
                        "from": [round(float(arr_bl["from"][0]) * bl + off_x, 2), round(float(arr_bl["from"][1]) * bl + off_y, 2)],
                        "to": [round(float(arr_bl["to"][0]) * bl + off_x, 2), round(float(arr_bl["to"][1]) * bl + off_y, 2)],
                    }
                    if arr_bl.get("via") and len(arr_bl["via"]) >= 2:
                        arr_pt["via"] = [round(float(arr_bl["via"][0]) * bl + off_x, 2), round(float(arr_bl["via"][1]) * bl + off_y, 2)]
                    nc["arrow_pt"] = arr_pt
                notes_out.append(nc)

            cur_doc = wb.to_doc(doc_id=wb.doc_id)
            raw_diffs = diff_docs(self._initial_doc, cur_doc)
            live_edits = summarize_diff_human(raw_diffs, bond_length=bl)

            from .invariants import measure_physical_facts
            from .visual_diff import build_context_badges, compute_visual_diff, get_latest_checkpoint

            book_style = None
            book_info = None
            try:
                from .book import load_book_for_doc

                bctx = load_book_for_doc(self.doc_path)
                if bctx:
                    book_info = bctx
                    book_style = bctx.get("style_lock")
            except Exception:
                pass

            phys_facts = measure_physical_facts(wb, book_style=book_style)
            ctx_badges = build_context_badges(wb, doc_path=self.doc_path, book_info=book_info, issue_count=int(phys_facts.get("issue_count", 0)))

            ai_cp = get_latest_checkpoint(self.doc_path)
            ai_diff_out: Optional[Dict[str, Any]] = None
            if ai_cp and isinstance(ai_cp.get("snapshot"), dict):
                try:
                    vd = compute_visual_diff(ai_cp["snapshot"], cur_doc)
                    if vd.get("changed_count", 0) > 0:
                        from .workbench.canvas import Canvas as WbCanvas

                        prev_wb = WbCanvas.from_doc(ai_cp["snapshot"], use_local_prefs=False)
                        ghost_svg, _, _, _, _, _ = self._wb_to_svg_geometry(
                            prev_wb,
                            paper_box=pbox,
                            transparent_bg=True,
                        )
                        vd["ghost_svg_text"] = ghost_svg
                        vd["saved_ts"] = ai_cp.get("saved_ts")
                        ai_diff_out = vd
                except Exception:
                    ai_diff_out = None

            ver = self.version_info()
            return {
                "ok": True,
                "doc": str(self.doc_path),
                "doc_name": ver["doc_name"],
                "mtime_ns": ver["mtime_ns"],
                "preset": cv.preset,
                "bond_length_pt": bl,
                "label_size_pt": float(wb.metrics.label_size),
                "caption_size_pt": float(wb.metrics.caption_size),
                "offset_x_pt": round(off_x, 3),
                "offset_y_pt": round(off_y, 3),
                "svg_text": svg_txt,
                "svg_w": svg_w,
                "svg_h": svg_h,
                "page_grid": copy.deepcopy((wb.metadata or {}).get("canvas_page_grid")) if isinstance(getattr(wb, "metadata", None), dict) else None,
                "content_bbox_pt": content_bbox_pt,
                "items": items_out,
                "atoms": atoms_out,
                "bonds": bonds_out,
                "valence_errors": valence_errors_out,
                "physical_facts": phys_facts,
                "context_badges": ctx_badges,
                "has_ai_checkpoint": bool(ai_diff_out is not None),
                "ai_diff": ai_diff_out,
                "reference_image": copy.deepcopy(getattr(wb, "reference_image", None)),
                "conflict_count": len(conflicts_out),
                "conflicts": conflicts_out,
                "review_notes": notes_out,
                "open_review_count": sum(1 for n in notes_out if n.get("status") == "open"),
                "live_edits": live_edits,
                "live_edit_count": len(live_edits),
                "learned_prefs": _format_learned_prefs(self.home),
                "can_undo": bool(self._undo_stack),
                "pending_proposals": list((wb.metadata or {}).get("pending_proposals") or []),
                "demo_story": copy.deepcopy((wb.metadata or {}).get("demo_story") or {}),
                "copresence": {
                    **(
                        (wb.metadata or {}).get("copresence")
                        if isinstance((wb.metadata or {}).get("copresence"), dict)
                        else {}
                    ),
                },
            }

    def core_gesture(self, payload: Dict[str, Any]) -> Dict[str, Any]:
        """Run any unified v0.8.0/v0.9.0 core gesture on this live document with undo protection."""
        from .core_dispatch import dispatch_core_gesture

        with self._lock:
            op = str(payload.get("op") or payload.get("action") or "").strip().lower()
            read_only = op in (
                "som", "anchors", "snap", "list_abbreviations", "list_proposals",
                "list_demos", "copresence_state", "elemental_analysis", "reaction_table",
                "export_pub", "vault_list", "book_scan_terms", "book_audit",
            )
            if not read_only:
                self._push_undo()
            res = dispatch_core_gesture(dict(payload), doc_path=self.doc_path, home=self.home)
            if not read_only and res.get("ok"):
                res["snapshot"] = self.svg_snapshot()
            return res

    def set_bond_style(self, mol_name: str, u_id: str, v_id: str, style: str) -> Dict[str, Any]:
        """Directly switch a clicked chemical bond to single/double/triple/wedge/hash/wavy/bold/dash."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            it = cv._wb.resolve(mol_name)._item
            it.mol.set_bond((u_id, v_id), style=style)
            self._save(cv)
            return self.svg_snapshot()

    def grow_bond_from_atom(
        self,
        mol_name: str,
        node_id: str,
        style: str = "single",
        *,
        angle_deg: Optional[float] = None,
    ) -> Dict[str, Any]:
        """Grow a new 1.0 BL bond from an existing atom vertex (auto open angle or dragged angle)."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            it = cv._wb.resolve(mol_name)._item
            it.mol.grow_bond(node_id, style=style, angle_deg=angle_deg)
            self._save(cv)
            return self.svg_snapshot()

    def connect_bond_between_atoms(
        self,
        mol_name: str,
        u_id: str,
        v_id: str,
        style: str = "single",
    ) -> Dict[str, Any]:
        """Connect two existing atoms in the same molecule (drag-snap ring closure)."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            it = cv._wb.resolve(mol_name)._item
            it.mol.connect_atoms(u_id, v_id, style=style)
            self._save(cv)
            return self.svg_snapshot()

    def hotkey_atom(self, mol_name: str, node_id: str, symbol_or_group: str) -> Dict[str, Any]:
        """ChemDraw-style instant hover hotkey atom/group swap."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            it = cv._wb.resolve(mol_name)._item
            it.mol.set_element_hotkey(node_id, symbol_or_group)
            self._save(cv)
            return self.svg_snapshot()

    def set_reference_image(
        self,
        image_path: Union[str, Path],
        *,
        opacity: float = 0.32,
        visible: bool = True,
        mode: str = "overlay",
        note: str = "",
    ) -> Dict[str, Any]:
        """Attach a source screenshot reference image onto live truth for overlay/side-by-side comparison."""
        with self._lock:
            cv = self._load()
            cv._wb.set_reference_image(image_path, opacity=opacity, visible=visible, mode=mode, note=note)
            self._save(cv)
            return self.svg_snapshot()

    def clear_reference_image(self) -> Dict[str, Any]:
        with self._lock:
            cv = self._load()
            cv._wb.clear_reference_image()
            self._save(cv)
            return self.svg_snapshot()

    def save_reference_image_bytes(self, raw_png_bytes: bytes, *, stem: str = "screenshot") -> Path:
        """Persist a pasted clipboard screenshot alongside the active `.csmith.json` document."""
        ref_dir = self.doc_path.parent / "_ref_images"
        ref_dir.mkdir(parents=True, exist_ok=True)
        ts = int(time.time())
        out_p = (ref_dir / f"{stem}_{ts}.png").resolve()
        out_p.write_bytes(raw_png_bytes)
        return out_p

    def fuse_or_attach_ring(
        self,
        mol_name: str,
        ring_kind: str,
        *,
        bond_uv: Optional[Tuple[str, str]] = None,
        node_id: Optional[str] = None,
    ) -> Dict[str, Any]:
        """Fuse benzene/cyclohexane/cyclopentane onto an existing bond or attach to an existing atom."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            it = cv._wb.resolve(mol_name)._item
            it.mol.fuse_or_attach_ring(ring_kind, bond_uv=bond_uv, node_id=node_id)
            self._save(cv)
            return self.svg_snapshot()

    def clean_structure(
        self,
        mol_names: Sequence[str],
        *,
        preserve_templates: bool = True,
        enforce_chair: bool = False,
    ) -> Dict[str, Any]:
        """Template-safe ChemDraw-style structure cleanup (never flattens 4C1/1C4 sugar chairs or 3D cages)."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            preserved_all: List[str] = []
            cleaned_cnt = 0
            for mn in mol_names:
                try:
                    it = cv._wb.resolve(mn)._item
                except Exception:
                    continue
                if hasattr(it, "mol") and it.mol is not None:
                    r = it.mol.clean_structure(
                        preserve_templates=preserve_templates,
                        enforce_chair=enforce_chair,
                    )
                    cleaned_cnt += 1
                    for pt in r.get("preserved_templates") or []:
                        if pt not in preserved_all:
                            preserved_all.append(str(pt))
            self._save(cv)
            snap = self.svg_snapshot()
            if preserved_all:
                summary = f"已规整 {cleaned_cnt} 个结构（已自动保护：{'、'.join(preserved_all)}）"
            else:
                summary = f"已规整 {cleaned_cnt} 个结构（键长与键角已恢复标准）"
            snap["preserved_templates"] = preserved_all
            snap["summary"] = summary
            return snap

    def edit_atom(
        self,
        mol_name: str,
        node_id: str,
        *,
        label: Optional[str] = None,
        badge: Optional[str] = None,
        color: Optional[str] = None,
        halo: bool = False,
    ) -> Dict[str, Any]:
        """Directly relabel, recolor, decorate (radical/charge), or highlight a clicked atom."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            it = cv._wb.resolve(mol_name)._item
            if halo:
                it.mol.highlight(sites=[node_id], mode="auto", color=color or "#1D4ED8")
            else:
                if label is not None:
                    if str(label).strip() == "":
                        it.mol.clear_site(node_id)
                    else:
                        it.mol.set_label(node_id, str(label).strip(), color=color)
                elif color is not None and not badge:
                    it.mol.recolor(color, sites=[node_id])
                if badge:
                    it.mol.decorate(node_id, str(badge), color=color or "#000000")
            self._save(cv)
            return self.svg_snapshot()

    def protect_mol(self, mol_name: str, pg: str) -> Dict[str, Any]:
        """Apply a protecting group (OBn/OAc/OBz/OTBS/OMe/(OPG)n) to a selected molecule."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            it = cv._wb.resolve(mol_name)._item
            pg_s = str(pg or "").strip()
            if pg_s.lower() in ("(opg)n", "opgn"):
                it.mol.markush(label="(OPG)n", keep=("C1",))
            else:
                short = pg_s[1:] if pg_s.upper().startswith("O") and len(pg_s) >= 2 else pg_s
                if it.mol.protect_oh(short) == 0:
                    for old_pg in ("OBn", "OAc", "OBz", "OTBS", "OMe", "OH"):
                        if old_pg.lower() != f"o{short}".lower():
                            it.mol.swap_group(old_pg, f"O{short}")
            self._save(cv)
            return self.svg_snapshot()

    def stamp_template(
        self,
        kind: str,
        spec: str,
        at_bl: Tuple[float, float],
        *,
        conformer: Optional[str] = None,
        protect: Optional[str] = None,
        c1: Optional[str] = None,
        title: Optional[str] = None,
    ) -> Dict[str, Any]:
        """Stamp any AI-shared chemical template, diagram, or text directly onto the canvas at `at_bl`."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            kd = str(kind or "mol").strip().lower()
            ax, ay = float(at_bl[0]), float(at_bl[1])
            if kd == "mol":
                from .live import Mol as LiveMol

                m = LiveMol(spec, conformer=conformer, protect=protect, c1=c1)
                cv.add(m, at=(ax, ay))
            elif kd == "text":
                cv.text(spec or "反应条件", at=(ax, ay), role="caption")
            elif kd == "cycle":
                cv.cycle(
                    ["Cat", "Int-A", "Int-B"],
                    steps=["Step 1", "Step 2", "Step 3"],
                    radius=4.5,
                    center=(ax, ay),
                    title=title or "Catalytic Cycle",
                )
            elif kd == "dual_cycle":
                cv.cycle(
                    ["Cat-A", "Int-A"],
                    dual_nodes=["Cat-B", "Int-B"],
                    shared="M",
                    shared_sphere=False,
                    radius=4.2,
                    center=(ax, ay),
                    left_title="Cycle A",
                    right_title="Cycle B",
                )
            elif kd == "table":
                cv.widget(
                    "table",
                    {"headers": ["Entry", "Cat.", "Solvent", "Yield"], "rows": [["1", "Pd(OAc)2", "THF", "92%"], ["2", "NiCl2", "DMF", "ND"]]},
                    at=(ax, ay),
                )
            elif kd == "energy":
                cv.widget(
                    "energy",
                    [{"name": "Path A", "color": "#1D4ED8", "states": [("SM", 0.0), ("TS", 12.4), ("Prod", -8.2)]}],
                    at=(ax, ay),
                )
            elif kd == "snfg":
                cv.widget("snfg", spec or "GlcNAc(b1-4)GlcNAc(b1-4)Man", at=(ax, ay))
            self._save(cv)
            return self.svg_snapshot()

    def connect_arrow(
        self,
        src_name: str,
        dst_name: str,
        *,
        kind: str = "rxn",
        above: str = "",
        below: str = "",
        color: Optional[str] = None,
    ) -> Dict[str, Any]:
        """Connect two canvas items with a reaction/equilibrium/retro/no-reaction arrow."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            cv.arrow(src_name, dst_name, kind=kind, above=above or None, below=below or None, color=color)
            self._save(cv)
            return self.svg_snapshot()

    def add_noe_link(
        self,
        src_name: str,
        dst_name: str,
        *,
        kind: str = "noe",
        label: str = "",
        color: Optional[str] = "#1D4ED8",
    ) -> Dict[str, Any]:
        """Draw an obstacle-aware curved mechanism / NOESY interaction arc between two items or sites."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            cv.link(src_name, dst_name, kind=kind, label=label or None, color=color)
            self._save(cv)
            return self.svg_snapshot()

    def add_container(
        self,
        targets: Sequence[str],
        *,
        style: str = "broken_frame",
        title: Optional[str] = None,
    ) -> Dict[str, Any]:
        """Wrap selected items in a broken-frame title card, clean frame, or TS bracket `[ ]‡`."""
        with self._lock:
            self._push_undo()
            cv = self._load()
            cv.box(list(targets), style=style, title=title or None)
            self._save(cv)
            return self.svg_snapshot()

    def import_local_file(self, file_path: Union[str, Path]) -> Dict[str, Any]:
        """Directly open `.csmith.json` or import `.cdx`/`.cdxml` from disk."""
        with self._lock:
            p = Path(file_path).expanduser().resolve()
            low = p.name.lower()
            if low.endswith(".csmith.json") or low.endswith(".json"):
                self.switch_doc(p)
                return self.svg_snapshot()
            if low.endswith(".cdx") or low.endswith(".cdxml"):
                self._push_undo()
                cv = self._load()
                cv.import_from(p)
                self._save(cv)
                return self.svg_snapshot()
            raise ValueError(f"暂不支持该文件格式：{p.name}")


_STUDIO_HTML = r"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>ChemSmith</title>
<style>
  :root { --bg:#f1f5f9; --bar:#ffffff; --line:#e2e8f0; --ink:#0f172a; --muted:#64748b; --accent:#1d4ed8; --red:#dc2626; --green:#15803d; }
  * { box-sizing:border-box; }
  body { margin:0; font-family:"Microsoft YaHei","PingFang SC",system-ui,sans-serif; background:var(--bg); color:var(--ink); display:flex; flex-direction:column; height:100vh; overflow:hidden; }
  header { display:flex; align-items:center; gap:6px; padding:8px 14px; background:var(--bar); border-bottom:1px solid var(--line); flex-wrap:wrap; box-shadow:0 1px 3px rgba(15,23,42,.04); z-index:10; }
  .brand { font-size:14px; font-weight:700; color:#0f172a; margin-right:6px; display:flex; align-items:center; gap:6px; }
  .dot-live { width:8px; height:8px; border-radius:50%; background:#22c55e; display:inline-block; }
  .doc-title { font-size:12px; color:var(--muted); max-width:160px; overflow:hidden; text-overflow:ellipsis; white-space:nowrap; margin-right:6px; }
  .seg { display:inline-flex; background:#f1f5f9; border-radius:8px; padding:2px; gap:2px; }
  .btn { font-size:12px; padding:5px 11px; border:1px solid transparent; border-radius:6px; background:transparent; color:var(--ink); cursor:pointer; transition:all .12s; white-space:nowrap; }
  .btn:hover { background:#f1f5f9; }
  .btn.outline { border-color:var(--line); background:#fff; }
  .btn.outline:hover { background:#f8fafc; border-color:#cbd5e1; }
  .btn.active { background:#fff; color:var(--accent); font-weight:600; box-shadow:0 1px 2px rgba(15,23,42,.08); }
  .btn.red-active { background:#fef2f2; color:var(--red); border-color:#fecaca; font-weight:600; }
  .btn.primary { background:var(--accent); color:#fff; }
  .btn.primary:hover { background:#1e40af; }
  .btn.red { background:var(--red); color:#fff; }
  .btn.red:hover { background:#b91c1c; }
  .divider-v { width:1px; height:20px; background:var(--line); margin:0 3px; }
  .spacer { flex:1; }
  .badge-cnt { background:#dc2626; color:#fff; border-radius:10px; padding:1px 6px; font-size:11px; margin-left:3px; }
  .badge-cnt.gray { background:#e2e8f0; color:#475569; }

  #workspace { flex:1; position:relative; overflow:auto; display:flex; align-items:center; justify-content:center; padding:28px; }
  #workspace.drop-over { background:#eff6ff; outline:3px dashed #3b82f6; outline-offset:-10px; }
  #stage { position:relative; background:#fff; border-radius:10px; box-shadow:0 8px 30px rgba(15,23,42,.08); user-select:none; transition:box-shadow .15s; }
  #stage.redpen { cursor:crosshair; }
  #canvasImg { display:block; max-width:none; pointer-events:none; border-radius:10px; }
  #overlaySvg { position:absolute; inset:0; width:100%; height:100%; border-radius:10px; }
  .item-box { fill:transparent; stroke:transparent; stroke-width:1.5; cursor:grab; }
  #stage.redpen .item-box { cursor:crosshair; }
  .item-box:hover { stroke:rgba(59,130,246,.55); fill:rgba(59,130,246,.04); }
  .item-box.sel { stroke:#1d4ed8; stroke-width:2; fill:rgba(29,78,216,.07); }
  .conflict-box { fill:rgba(245,158,11,.08); stroke:#d97706; stroke-width:1.6; stroke-dasharray:4 3; pointer-events:none; }
  .red-note-box { fill:rgba(220,38,38,.07); stroke:#dc2626; stroke-width:2.2; stroke-dasharray:6 3; rx:6; pointer-events:none; }
  .draft-box { fill:rgba(220,38,38,.12); stroke:#dc2626; stroke-width:2.2; pointer-events:none; }

  /* Floating bottom teach toast */
  #teachBar { display:none; position:fixed; bottom:18px; left:50%; transform:translateX(-50%); background:#0f172a; color:#fff; padding:9px 14px; border-radius:999px; box-shadow:0 10px 28px rgba(15,23,42,.24); font-size:13px; align-items:center; gap:10px; z-index:30; }
  #teachBar.show { display:flex; }
  #teachBar button { border:none; border-radius:999px; padding:5px 12px; font-size:12px; cursor:pointer; }
  .teach-go { background:#3b82f6; color:#fff; font-weight:600; }
  .teach-close { background:transparent; color:#94a3b8; padding:2px 6px !important; font-size:15px !important; }

  /* AI Ghost Cursor & live step replay overlay */
  #aiCursorLayer { position:absolute; inset:0; pointer-events:none; overflow:visible; z-index:20; }
  #aiCursor { position:absolute; top:0; left:0; transform:translate(-120px, -120px); opacity:0; transition:transform 460ms cubic-bezier(.22,1,.36,1), opacity 220ms ease; will-change:transform; }
  #aiCursor.active { opacity:1; }
  .ai-tag { position:absolute; left:18px; top:16px; background:linear-gradient(135deg,#1d4ed8,#2563eb); color:#fff; font-size:12px; font-weight:600; padding:4px 10px; border-radius:999px; white-space:nowrap; box-shadow:0 6px 16px rgba(29,78,216,.32); }
  #aiRipple { position:absolute; width:36px; height:36px; margin-left:-18px; margin-top:-18px; border-radius:50%; border:2.5px solid #2563eb; background:rgba(37,99,235,.16); opacity:0; transform:scale(.3); pointer-events:none; }
  #aiRipple.pulse { animation:aiPulse 560ms ease-out; }
  @keyframes aiPulse { 0% { opacity:.95; transform:scale(.35); } 100% { opacity:0; transform:scale(1.85); } }
  .ai-focus-box { fill:rgba(37,99,235,.07); stroke:#2563eb; stroke-width:2; stroke-dasharray:5 3; rx:6; pointer-events:none; }
  #aiBanner { display:none; position:fixed; top:56px; left:50%; transform:translateX(-50%); background:#1d4ed8; color:#fff; padding:6px 14px; border-radius:999px; font-size:12px; align-items:center; gap:10px; box-shadow:0 8px 22px rgba(29,78,216,.28); z-index:45; }
  #aiBanner.show { display:flex; }
  #aiBanner button { background:rgba(255,255,255,.2); color:#fff; border:none; border-radius:999px; padding:3px 9px; font-size:11px; cursor:pointer; }
  #aiBanner button:hover { background:rgba(255,255,255,.32); }

  /* Subtle toast top center */
  #toast { position:fixed; top:58px; left:50%; transform:translateX(-50%); background:rgba(15,23,42,.86); color:#fff; padding:6px 14px; border-radius:999px; font-size:12px; opacity:0; pointer-events:none; transition:opacity .2s; z-index:40; }
  #toast.show { opacity:1; }

  /* Right-click context menu */
  #ctxMenu { display:none; position:fixed; background:#fff; border:1px solid var(--line); border-radius:10px; box-shadow:0 12px 32px rgba(15,23,42,.16); padding:6px; min-width:190px; z-index:55; font-size:13px; }
  #ctxMenu.open { display:block; }
  .ctx-item { padding:7px 10px; border-radius:6px; cursor:pointer; display:flex; align-items:center; justify-content:space-between; }
  .ctx-item:hover { background:#f1f5f9; }
  .ctx-item.danger { color:var(--red); }
  .ctx-sep { height:1px; background:var(--line); margin:4px 0; }
  .ctx-colors { display:flex; gap:7px; padding:6px 10px; align-items:center; }
  .swatch { width:18px; height:18px; border-radius:50%; border:1.5px solid #cbd5e1; cursor:pointer; transition:transform .1s; }
  .swatch:hover { transform:scale(1.18); }

  /* Slide-out drawer (collapsed by default so canvas stays pure white paper) */
  #drawer { position:fixed; top:48px; right:0; bottom:0; width:320px; background:#fff; border-left:1px solid var(--line); box-shadow:-8px 0 24px rgba(15,23,42,.08); transform:translateX(100%); transition:transform .18s ease; z-index:35; display:flex; flex-direction:column; padding:14px; gap:12px; overflow:auto; }
  #drawer.open { transform:translateX(0); }
  .drawer-head { display:flex; justify-content:space-between; align-items:center; font-size:14px; font-weight:700; }
  .card-item { border:1px solid var(--line); border-radius:8px; padding:9px 10px; background:#f8fafc; font-size:12px; }
  .card-item.red { background:#fef2f2; border-color:#fecaca; }
  .card-item.off { opacity:.5; }
  .mini { font-size:11px; padding:3px 7px; border:1px solid var(--line); border-radius:5px; background:#fff; cursor:pointer; }
  .mini:hover { background:#f1f5f9; }

  /* Modals */
  .modal-bg { display:none; position:fixed; inset:0; background:rgba(15,23,42,.32); align-items:center; justify-content:center; z-index:60; }
  .modal-bg.open { display:flex; }
  .modal-box { width:400px; max-width:92vw; background:#fff; border-radius:12px; padding:16px 18px; box-shadow:0 18px 42px rgba(15,23,42,.22); display:flex; flex-direction:column; gap:10px; }
  .modal-box textarea, .modal-box input[type="text"], .modal-box input[type="number"] { width:100%; font-size:13px; padding:8px 10px; border:1px solid #cbd5e1; border-radius:8px; font-family:inherit; outline:none; }
  .modal-box textarea:focus, .modal-box input:focus { border-color:var(--accent); }
  .hint-bar { position:fixed; bottom:10px; left:14px; font-size:11px; color:#94a3b8; pointer-events:none; }
</style>
</head>
<body>
<header>
  <span class="brand"><span class="dot-live" title="已与图纸实时同步"></span>ChemSmith</span>
  <span class="doc-title" id="docTitle"></span>

  <div class="seg">
    <button class="btn active" id="btnModeEdit" title="点击拖动微调，右键可换色、置灰、旋转、改字">选择与微调</button>
    <button class="btn" id="btnModeRed" title="像拿红笔改论文稿一样，在图上画个圈写修改意见给 AI">红笔圈改</button>
  </div>

  <div class="divider-v"></div>
  <button class="btn outline" id="btnUndo" title="撤销上一步 (Ctrl+Z)">撤销</button>
  <button class="btn outline" id="btnGrid" title="显示或隐藏对齐参考线">参考线</button>
  <button class="btn outline" id="btnAlignCore" style="display:none" title="把选中的多个同族分子自动朝向对齐">对齐母核</button>
  <button class="btn outline" id="btnRefit" style="display:none" title="让方框自动贴合里面的内容">贴合外框</button>

  <span class="spacer"></span>
  <button class="btn primary" id="btnCopy" title="可直接 Ctrl+V 粘进 ChemDraw 继续编辑，或粘进 PPT">复制进 ChemDraw / PPT</button>
  <button class="btn outline" id="btnPaste" title="把在 ChemDraw 里 Ctrl+C 复制的结构直接粘进来">从 ChemDraw 粘贴</button>
  <button class="btn outline" id="btnExport" title="导出高清 PNG、SVG 和 ChemDraw 文件">导出</button>
  <button class="btn outline" id="btnDrawerNotes">红笔批注<span class="badge-cnt" id="noteBadge" style="display:none">0</span></button>
  <button class="btn outline" id="btnDrawerPrefs">我的画风<span class="badge-cnt gray" id="prefBadge">0</span></button>
</header>

<div id="workspace">
  <div id="stage">
    <img id="canvasImg" alt="ChemSmith 画布" />
    <svg id="overlaySvg"></svg>
    <div id="aiCursorLayer">
      <div id="aiRipple"></div>
      <div id="aiCursor">
        <svg width="24" height="24" viewBox="0 0 24 24" fill="none">
          <path d="M4 3L19 10.5L12.2 12.6L9.5 19.5L4 3Z" fill="#1d4ed8" stroke="#ffffff" stroke-width="1.8" stroke-linejoin="round"/>
        </svg>
        <div class="ai-tag" id="aiCursorTag">AI 正在作画…</div>
      </div>
    </div>
  </div>
</div>

<div id="aiBanner">
  <span id="aiBannerText">AI 正在画布上绘制…</span>
  <button id="btnSkipReplay">直接看成品</button>
</div>

<div class="hint-bar">拖动微调 · 右键改色/置灰/旋转 · 双击改文字 · Ctrl+C 粘进 ChemDraw/PPT · 可直接拖入 .cdx 文件</div>

<div id="toast"></div>

<div id="teachBar">
  <span id="teachText">你刚才微调了 1 处，要让 AI 以后都按这个习惯画吗？</span>
  <button class="teach-go" id="btnOpenTeach">教给 AI</button>
  <button class="teach-close" id="btnDismissTeach" title="暂不提醒">×</button>
</div>

<!-- Right-click context menu -->
<div id="ctxMenu">
  <div class="ctx-colors">
    <span style="font-size:12px;color:#64748b">颜色</span>
    <span class="swatch" style="background:#000000" data-col="#000000" title="黑色"></span>
    <span class="swatch" style="background:#8A8F99" data-col="#8A8F99" title="灰色（失败结构）"></span>
    <span class="swatch" style="background:#1D4ED8" data-col="#1D4ED8" title="蓝色"></span>
    <span class="swatch" style="background:#B91C1C" data-col="#B91C1C" title="红色"></span>
    <span class="swatch" style="background:#15803D" data-col="#15803D" title="绿色"></span>
    <span class="swatch" style="background:#6D28D9" data-col="#6D28D9" title="紫色"></span>
  </div>
  <div class="ctx-sep"></div>
  <div class="ctx-item" id="ctxDim">标为失败（置灰）</div>
  <div class="ctx-item" id="ctxEditText">修改文字 / 字号…</div>
  <div class="ctx-item" id="ctxRotL">向左转 15°</div>
  <div class="ctx-item" id="ctxRotR">向右转 15°</div>
  <div class="ctx-item" id="ctxFlip">水平翻转</div>
  <div class="ctx-item" id="ctxRefit">重新贴合外框</div>
  <div class="ctx-sep"></div>
  <div class="ctx-item" id="ctxRedPin" style="color:#dc2626">红笔圈这里，教 AI 改…</div>
  <div class="ctx-item danger" id="ctxDelete">删除</div>
</div>

<!-- Slide-out drawer (notes or habits) -->
<div id="drawer">
  <div class="drawer-head">
    <span id="drawerTitle">红笔批注</span>
    <button class="mini" id="btnCloseDrawer">收起</button>
  </div>
  <div id="drawerBody" style="display:flex;flex-direction:column;gap:8px"></div>
</div>

<!-- Red-pen annotation modal -->
<div class="modal-bg" id="redModal">
  <div class="modal-box">
    <strong style="font-size:15px;color:#dc2626">红笔圈改给 AI</strong>
    <div id="redModalHint" style="font-size:12px;color:#64748b"></div>
    <textarea id="redModalTxt" rows="3" placeholder="直接写大白话，例如：这里条件文字太挤了，拉开一点并调成 17 号字"></textarea>
    <label style="font-size:13px;display:flex;align-items:center;gap:7px;cursor:pointer;color:#334155">
      <input type="checkbox" id="redModalRemember" /> 记住这个习惯，以后画图都照这样做
    </label>
    <div style="display:flex;gap:8px;justify-content:flex-end;margin-top:2px">
      <button class="btn outline" id="btnRedCancel">取消</button>
      <button class="btn red" id="btnRedSave">标好了</button>
    </div>
  </div>
</div>

<!-- Inline text & font-size modal -->
<div class="modal-bg" id="textModal">
  <div class="modal-box">
    <strong style="font-size:15px">修改文字与字号</strong>
    <input type="text" id="textModalVal" placeholder="输入文字或反应条件" />
    <div style="display:flex;align-items:center;gap:6px">
      <span style="font-size:12px;color:#64748b">字号：</span>
      <input type="number" id="textModalSize" min="6" max="36" step="1" style="width:72px" />
      <button class="btn outline" id="btnQuick14">14 号（长文/图注）</button>
      <button class="btn outline" id="btnQuick17">17 号（条件）</button>
    </div>
    <div style="display:flex;gap:8px;justify-content:flex-end;margin-top:2px">
      <button class="btn outline" id="btnTextCancel">取消</button>
      <button class="btn primary" id="btnTextSave">保存</button>
    </div>
  </div>
</div>

<!-- Quiet teach-AI modal -->
<div class="modal-bg" id="teachModal">
  <div class="modal-box">
    <strong style="font-size:15px">把刚才的微调教给 AI</strong>
    <div id="teachDiffList" style="display:flex;flex-direction:column;gap:4px;max-height:110px;overflow:auto"></div>
    <textarea id="teachReason" rows="2" placeholder="选填一句原因（大白话即可），例如：失败的结构统一画灰色，反应条件用 17 号字"></textarea>
    <div style="display:flex;gap:8px;justify-content:flex-end;margin-top:2px">
      <button class="btn outline" id="btnTeachCancel">取消</button>
      <button class="btn primary" id="btnTeachConfirm">记住这个习惯</button>
    </div>
  </div>
</div>

<script>
let state = null;
let selected = new Set();
let mode = "edit"; // 'edit' | 'redpen'
let showGrid = false;
let drag = null;
let boxDraft = null;
let pendingPin = null;
let editingTextTarget = null;
let ctxTarget = null;
let drawerTab = null; // null | 'notes' | 'prefs'
let teachDismissedCount = 0;
let lastMtime = 0;
let lastDoc = "";
let lastAiSeq = 0;
let aiQueue = [];
let aiPlaying = false;
let skipReplay = false;
let curDisplayScale = 1.0;
let toastTimer = null;

const $ = (id) => document.getElementById(id);

function showToast(msg) {
  const el = $("toast");
  el.textContent = msg;
  el.classList.add("show");
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => el.classList.remove("show"), 2400);
}

async function api(path, body) {
  const opts = body ? { method: "POST", headers: {"Content-Type":"application/json"}, body: JSON.stringify(body) } : {};
  const r = await fetch(path, opts);
  return await r.json();
}

function svgPoint(ev) {
  const svg = $("overlaySvg");
  const pt = svg.createSVGPoint();
  pt.x = ev.clientX; pt.y = ev.clientY;
  return pt.matrixTransform(svg.getScreenCTM().inverse());
}

function pxToBl(px, py) {
  const xPt = px / Math.max(1e-4, state.sx) - state.offset_dx_pt;
  const yPt = py / Math.max(1e-4, state.sy) - state.offset_dy_pt;
  return [xPt / state.bond_length_pt, yPt / state.bond_length_pt];
}

function updateContextualButtons() {
  const names = [...selected];
  const items = names.map(n => state.items.find(i => i.name === n)).filter(Boolean);
  const molCount = items.filter(i => i.type === "mol").length;
  $("btnAlignCore").style.display = molCount >= 2 ? "inline-block" : "none";
  $("btnRefit").style.display = (items.length === 1 && items[0].type === "box") ? "inline-block" : "none";
}

function render(s) {
  state = s;
  lastMtime = s.mtime_ns || 0;
  lastDoc = s.doc || "";
  if (typeof s.ai_seq === "number" && s.ai_seq > lastAiSeq) lastAiSeq = s.ai_seq;
  document.title = `ChemSmith — ${s.doc_name || "画布"}`;
  $("docTitle").textContent = s.doc_name || "";

  const img = $("canvasImg");
  img.src = "data:image/png;base64," + s.png_base64;
  const maxW = Math.max(480, window.innerWidth - 72);
  const maxH = Math.max(360, window.innerHeight - 120);
  const scale = Math.min(1.0, maxW / Math.max(1, s.image_w), maxH / Math.max(1, s.image_h));
  curDisplayScale = scale;
  img.style.width = Math.round(s.image_w * scale) + "px";
  img.style.height = Math.round(s.image_h * scale) + "px";

  const svg = $("overlaySvg");
  svg.setAttribute("viewBox", `0 0 ${s.image_w} ${s.image_h}`);
  svg.innerHTML = "";

  for (const it of s.items) {
    const [x0, y0, x1, y1] = it.bbox_px;
    const rect = document.createElementNS("http://www.w3.org/2000/svg", "rect");
    rect.setAttribute("x", x0); rect.setAttribute("y", y0);
    rect.setAttribute("width", Math.max(10, x1 - x0)); rect.setAttribute("height", Math.max(10, y1 - y0));
    rect.setAttribute("class", "item-box" + (selected.has(it.name) ? " sel" : ""));
    rect.dataset.name = it.name;

    rect.addEventListener("mousedown", (ev) => {
      if (ev.button === 2) return;
      if (mode === "redpen") return;
      ev.stopPropagation();
      closeCtxMenu();
      if (!ev.shiftKey) selected.clear();
      selected.add(it.name);
      const loc = svgPoint(ev);
      drag = { name: it.name, startX: loc.x, startY: loc.y, rect, origX: x0, origY: y0 };
      svg.querySelectorAll(".item-box").forEach(el => el.classList.toggle("sel", selected.has(el.dataset.name)));
      updateContextualButtons();
    });

    rect.addEventListener("dblclick", (ev) => {
      if (mode === "redpen") return;
      ev.stopPropagation();
      if (it.type === "text" || it.type === "arrow") openTextEditor(it);
    });

    rect.addEventListener("contextmenu", (ev) => {
      ev.preventDefault();
      ev.stopPropagation();
      selected.clear();
      selected.add(it.name);
      svg.querySelectorAll(".item-box").forEach(el => el.classList.toggle("sel", selected.has(el.dataset.name)));
      openCtxMenu(ev.clientX, ev.clientY, it);
    });

    svg.appendChild(rect);
  }

  for (const cf of s.conflicts || []) {
    if (!cf.bbox_px) continue;
    const [x0, y0, x1, y1] = cf.bbox_px;
    const r = document.createElementNS("http://www.w3.org/2000/svg", "rect");
    r.setAttribute("x", x0); r.setAttribute("y", y0);
    r.setAttribute("width", Math.max(6, x1 - x0)); r.setAttribute("height", Math.max(6, y1 - y0));
    r.setAttribute("class", "conflict-box");
    svg.appendChild(r);
  }

  for (const n of s.review_notes || []) {
    if (n.status !== "open" || !n.bbox_px) continue;
    const [x0, y0, x1, y1] = n.bbox_px;
    const r = document.createElementNS("http://www.w3.org/2000/svg", "rect");
    r.setAttribute("x", x0 - 4); r.setAttribute("y", y0 - 4);
    r.setAttribute("width", Math.max(14, x1 - x0 + 8)); r.setAttribute("height", Math.max(14, y1 - y0 + 8));
    r.setAttribute("class", "red-note-box");
    svg.appendChild(r);
    const lbl = document.createElementNS("http://www.w3.org/2000/svg", "text");
    lbl.setAttribute("x", x0); lbl.setAttribute("y", Math.max(16, y0 - 7));
    lbl.setAttribute("fill", "#dc2626"); lbl.setAttribute("font-size", "15"); lbl.setAttribute("font-weight", "700");
    lbl.textContent = `红笔 #${n.id.replace(/^n/, '')}`;
    svg.appendChild(lbl);
  }

  // Badges
  const openN = s.open_review_count || 0;
  $("noteBadge").textContent = openN;
  $("noteBadge").style.display = openN > 0 ? "inline" : "none";
  $("prefBadge").textContent = (s.learned_prefs || []).length;

  // Quiet bottom teach bar when user made manual edits
  const editCnt = s.live_edit_count || 0;
  if (editCnt > 0 && editCnt !== teachDismissedCount) {
    $("teachText").textContent = `你刚才手动微调了 ${editCnt} 处，要让 AI 以后都按这个习惯画吗？`;
    $("teachBar").classList.add("show");
  } else if (editCnt === 0) {
    $("teachBar").classList.remove("show");
    teachDismissedCount = 0;
  }

  updateContextualButtons();
  if (drawerTab) renderDrawer();
}

function renderDrawer() {
  if (!state || !drawerTab) return;
  const body = $("drawerBody");
  if (drawerTab === "notes") {
    $("drawerTitle").textContent = `红笔批注（${state.open_review_count || 0} 条待 AI 改）`;
    const list = state.review_notes || [];
    body.innerHTML = list.length
      ? list.map(n => `
        <div class="card-item ${n.status === 'open' ? 'red' : 'off'}">
          <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:4px">
            <strong>#${n.id.replace(/^n/, '')} ${n.status === 'open' ? '待修改' : '已解决'}</strong>
            <span style="display:flex;gap:4px">
              ${n.status === 'open' ? `<button class="mini" onclick="resolveNote('${n.id}')">标为已改</button>` : ''}
              <button class="mini" onclick="deleteNote('${n.id}')">删除</button>
            </span>
          </div>
          <div style="line-height:1.5">${n.instruction}</div>
        </div>`).join("")
      : `<div style="color:#94a3b8;font-size:13px;line-height:1.6">还没有红笔批注。<br/><br/>点顶部「红笔圈改」，在图上画个圈写一句大白话，回到聊天窗口告诉 AI“按我圈的改一下”就行。</div>`;
  } else {
    $("drawerTitle").textContent = `AI 已记住的画风（${(state.learned_prefs || []).length} 条）`;
    const list = state.learned_prefs || [];
    body.innerHTML = list.length
      ? list.map(p => `
        <div class="card-item ${p.enabled ? '' : 'off'}">
          <div style="display:flex;justify-content:space-between;gap:6px;align-items:flex-start">
            <span style="flex:1;line-height:1.5">${p.summary}</span>
            <span style="display:flex;gap:4px">
              <button class="mini" onclick="togglePref('${p.id}')">${p.enabled ? '停用' : '启用'}</button>
              <button class="mini" onclick="deletePref('${p.id}')">删</button>
            </span>
          </div>
          <div style="color:#64748b;font-size:11px;margin-top:3px">${p.note}</div>
        </div>`).join("")
      : `<div style="color:#94a3b8;font-size:13px;line-height:1.6">还没有记住任何个人画风。<br/><br/>你在图上手动调完点底部「教给 AI」，或者红笔圈改时勾选「记住这个习惯」，AI 以后新开对话也会一直照做。</div>`;
  }
}

function openDrawer(tab) {
  if (drawerTab === tab) { closeDrawer(); return; }
  drawerTab = tab;
  renderDrawer();
  $("drawer").classList.add("open");
}
function closeDrawer() { drawerTab = null; $("drawer").classList.remove("open"); }
$("btnDrawerNotes").onclick = () => openDrawer("notes");
$("btnDrawerPrefs").onclick = () => openDrawer("prefs");
$("btnCloseDrawer").onclick = closeDrawer;

window.resolveNote = async (id) => { render(await api("/api/notes/resolve", { id })); showToast("已标为解决"); };
window.deleteNote = async (id) => { render(await api("/api/notes/delete", { id })); showToast("已删除批注"); };
window.togglePref = async (id) => { const r = await api("/api/prefs/toggle", { id }); if (r.learned_prefs) { state.learned_prefs = r.learned_prefs; renderDrawer(); $("prefBadge").textContent = r.learned_prefs.length; } showToast("已更新画风状态"); };
window.deletePref = async (id) => { const r = await api("/api/prefs/delete", { id }); if (r.learned_prefs) { state.learned_prefs = r.learned_prefs; renderDrawer(); $("prefBadge").textContent = r.learned_prefs.length; } showToast("已移除该习惯"); };

function setMode(m) {
  mode = m;
  $("stage").classList.toggle("redpen", m === "redpen");
  $("btnModeEdit").classList.toggle("active", m === "edit");
  $("btnModeRed").classList.toggle("red-active", m === "redpen");
  if (m === "redpen") showToast("红笔已拿起：在图上点一下或画个圈留意见");
}
$("btnModeEdit").onclick = () => setMode("edit");
$("btnModeRed").onclick = () => setMode("redpen");

// Right-click menu
function openCtxMenu(x, y, item) {
  ctxTarget = item;
  const menu = $("ctxMenu");
  const isMol = item.type === "mol";
  const isText = item.type === "text" || item.type === "arrow";
  $("ctxRotL").style.display = isMol ? "flex" : "none";
  $("ctxRotR").style.display = isMol ? "flex" : "none";
  $("ctxFlip").style.display = isMol ? "flex" : "none";
  $("ctxEditText").style.display = isText ? "flex" : "none";
  $("ctxRefit").style.display = item.type === "box" ? "flex" : "none";
  menu.style.left = Math.min(window.innerWidth - 210, x) + "px";
  menu.style.top = Math.min(window.innerHeight - 280, y) + "px";
  menu.classList.add("open");
}
function closeCtxMenu() { $("ctxMenu").classList.remove("open"); }
window.addEventListener("click", closeCtxMenu);

document.querySelectorAll("#ctxMenu .swatch").forEach(el => {
  el.onclick = async () => {
    if (!ctxTarget) return;
    closeCtxMenu();
    render(await api("/api/edit", { target: ctxTarget.name, color: el.dataset.col }));
    showToast("已更换颜色");
  };
});
$("ctxDim").onclick = async () => { if (!ctxTarget) return; render(await api("/api/edit", { target: ctxTarget.name, dim: true })); showToast("已标为失败置灰"); };
$("ctxRotL").onclick = async () => { if (!ctxTarget) return; render(await api("/api/edit", { target: ctxTarget.name, rotate: -15 })); };
$("ctxRotR").onclick = async () => { if (!ctxTarget) return; render(await api("/api/edit", { target: ctxTarget.name, rotate: 15 })); };
$("ctxFlip").onclick = async () => { if (!ctxTarget) return; render(await api("/api/edit", { target: ctxTarget.name, flip: true })); };
$("ctxRefit").onclick = async () => { if (!ctxTarget) return; render(await api("/api/layout", { targets: [ctxTarget.name], refit: true })); showToast("外框已重新贴合"); };
$("ctxEditText").onclick = () => { if (ctxTarget) openTextEditor(ctxTarget); };
$("ctxRedPin").onclick = () => {
  if (!ctxTarget) return;
  pendingPin = { target: ctxTarget.name, bbox_bl: null };
  $("redModalHint").textContent = `针对选中的${ctxTarget.label}留一条修改意见`;
  $("redModalTxt").value = "";
  $("redModalRemember").checked = false;
  $("redModal").classList.add("open");
  $("redModalTxt").focus();
};
$("ctxDelete").onclick = async () => {
  if (!ctxTarget) return;
  selected.delete(ctxTarget.name);
  render(await api("/api/edit", { target: ctxTarget.name, remove: true }));
  showToast("已删除");
};

// Text & size editor
function openTextEditor(item) {
  editingTextTarget = item;
  $("textModalVal").value = (item.props && (item.props.text ?? item.props.above)) || "";
  $("textModalSize").value = (item.props && item.props.size) || 14;
  $("textModal").classList.add("open");
  $("textModalVal").focus();
}
$("btnQuick14").onclick = () => { $("textModalSize").value = 14; };
$("btnQuick17").onclick = () => { $("textModalSize").value = 17; };
$("btnTextCancel").onclick = () => { $("textModal").classList.remove("open"); editingTextTarget = null; };
$("btnTextSave").onclick = async () => {
  if (!editingTextTarget) return;
  const body = { target: editingTextTarget.name };
  const val = $("textModalVal").value;
  if (editingTextTarget.type === "arrow") body.above = val; else body.text = val;
  if ($("textModalSize").value) body.size = parseFloat($("textModalSize").value);
  $("textModal").classList.remove("open");
  editingTextTarget = null;
  render(await api("/api/edit", body));
  showToast("文字与字号已更新");
};

// Drag & red-pen box drawing
$("overlaySvg").addEventListener("mousedown", (ev) => {
  if (ev.button === 2) return;
  closeCtxMenu();
  if (mode !== "redpen" || !state) {
    selected.clear();
    $("overlaySvg").querySelectorAll(".item-box").forEach(el => el.classList.remove("sel"));
    updateContextualButtons();
    return;
  }
  const loc = svgPoint(ev);
  const rect = document.createElementNS("http://www.w3.org/2000/svg", "rect");
  rect.setAttribute("class", "draft-box");
  rect.setAttribute("x", loc.x); rect.setAttribute("y", loc.y);
  rect.setAttribute("width", 1); rect.setAttribute("height", 1);
  $("overlaySvg").appendChild(rect);
  const hitTarget = ev.target && ev.target.dataset ? ev.target.dataset.name : null;
  boxDraft = { startX: loc.x, startY: loc.y, rect, hitTarget };
});

window.addEventListener("mousemove", (ev) => {
  if (drag) {
    const loc = svgPoint(ev);
    drag.rect.setAttribute("x", drag.origX + (loc.x - drag.startX));
    drag.rect.setAttribute("y", drag.origY + (loc.y - drag.startY));
  } else if (boxDraft) {
    const loc = svgPoint(ev);
    boxDraft.rect.setAttribute("x", Math.min(boxDraft.startX, loc.x));
    boxDraft.rect.setAttribute("y", Math.min(boxDraft.startY, loc.y));
    boxDraft.rect.setAttribute("width", Math.abs(loc.x - boxDraft.startX));
    boxDraft.rect.setAttribute("height", Math.abs(loc.y - boxDraft.startY));
  }
});

window.addEventListener("mouseup", async (ev) => {
  if (drag && state) {
    const loc = svgPoint(ev);
    const dxBl = (loc.x - drag.startX) / Math.max(1, state.px_per_bl_x);
    const dyBl = (loc.y - drag.startY) / Math.max(1, state.px_per_bl_y);
    const name = drag.name;
    drag = null;
    if (Math.hypot(dxBl, dyBl) < 0.04) return;
    render(await api("/api/move", { target: name, dx_bl: dxBl, dy_bl: dyBl }));
    return;
  }
  if (boxDraft && state) {
    const loc = svgPoint(ev);
    const w = Math.abs(loc.x - boxDraft.startX);
    const h = Math.abs(loc.y - boxDraft.startY);
    const hitTarget = boxDraft.hitTarget;
    boxDraft.rect.remove();
    const x0 = Math.min(boxDraft.startX, loc.x), y0 = Math.min(boxDraft.startY, loc.y);
    const x1 = Math.max(boxDraft.startX, loc.x), y1 = Math.max(boxDraft.startY, loc.y);
    boxDraft = null;
    if (w < 12 && h < 12 && hitTarget) {
      pendingPin = { target: hitTarget, bbox_bl: null };
      $("redModalHint").textContent = "已选中该处元素，直接写修改意见就行";
    } else {
      const p0 = pxToBl(x0, y0), p1 = pxToBl(x1, y1);
      pendingPin = { target: hitTarget || null, bbox_bl: [p0[0], p0[1], p1[0], p1[1]] };
      $("redModalHint").textContent = "已用红笔圈出这片区域，回到聊天框让 AI 按红笔改就行";
    }
    $("redModalTxt").value = "";
    $("redModalRemember").checked = false;
    $("redModal").classList.add("open");
    $("redModalTxt").focus();
  }
});

$("btnRedCancel").onclick = () => { $("redModal").classList.remove("open"); pendingPin = null; };
$("btnRedSave").onclick = async () => {
  const txt = $("redModalTxt").value.trim();
  if (!txt || !pendingPin) return;
  const remember = $("redModalRemember").checked;
  $("redModal").classList.remove("open");
  const r = await api("/api/notes/add", {
    instruction: txt,
    target: pendingPin.target,
    bbox_bl: pendingPin.bbox_bl,
    scope: remember ? "local_lab_preference" : "this_figure_only",
    learn: remember,
  });
  pendingPin = null;
  if (r.ok) {
    render(r);
    showToast(remember ? "已标好红笔并记住这个习惯，回聊天框让 AI 改就行" : "红笔已标好，回聊天框说一句“按我圈的改”就行");
  }
};

// Quiet teach-AI modal
$("btnDismissTeach").onclick = () => { teachDismissedCount = state ? state.live_edit_count : 0; $("teachBar").classList.remove("show"); };
$("btnOpenTeach").onclick = () => {
  if (!state) return;
  $("teachDiffList").innerHTML = (state.live_edits || []).map(d => `<div class="card-item">${d.summary}</div>`).join("");
  $("teachReason").value = "";
  $("teachModal").classList.add("open");
  $("teachReason").focus();
};
$("btnTeachCancel").onclick = () => { $("teachModal").classList.remove("open"); };
$("btnTeachConfirm").onclick = async () => {
  const note = $("teachReason").value.trim();
  $("teachModal").classList.remove("open");
  const r = await api("/api/feedback", { note, scope: "local_lab_preference", promote: true, pin: true });
  if (r.ok) {
    $("teachBar").classList.remove("show");
    await refresh();
    showToast("AI 已记住这个习惯，以后画新图会自动照做");
  }
};

// Drag-and-drop .cdx / .cdxml / .csmith.json files directly onto the canvas
const ws = $("workspace");
ws.addEventListener("dragover", (ev) => { ev.preventDefault(); ws.classList.add("drop-over"); });
ws.addEventListener("dragleave", () => { ws.classList.remove("drop-over"); });
ws.addEventListener("drop", async (ev) => {
  ev.preventDefault();
  ws.classList.remove("drop-over");
  const f = ev.dataTransfer && ev.dataTransfer.files && ev.dataTransfer.files[0];
  if (!f) return;
  const buf = await f.arrayBuffer();
  const bytes = new Uint8Array(buf);
  let bin = "";
  for (let i = 0; i < bytes.length; i++) bin += String.fromCharCode(bytes[i]);
  showToast(`正在导入 ${f.name}…`);
  const r = await api("/api/import_file", { filename: f.name, content_b64: btoa(bin) });
  if (r.ok) { render(r); showToast(`已打开 ${f.name}`); } else showToast(r.error || "导入失败");
});

// Full ChemDraw-style keyboard shortcuts
window.addEventListener("keydown", async (ev) => {
  const inInput = ["INPUT", "TEXTAREA", "SELECT"].includes(document.activeElement.tagName);
  if (ev.key === "Escape") {
    closeCtxMenu();
    $("redModal").classList.remove("open");
    $("textModal").classList.remove("open");
    $("teachModal").classList.remove("open");
    if (mode === "redpen") setMode("edit");
    return;
  }
  if (inInput) return;

  if ((ev.ctrlKey || ev.metaKey) && ev.key.toLowerCase() === "z") {
    ev.preventDefault();
    render(await api("/api/undo", {}));
    showToast("已撤销");
    return;
  }
  if ((ev.ctrlKey || ev.metaKey) && ev.key.toLowerCase() === "c") {
    ev.preventDefault();
    const r = await api("/api/copy", {});
    showToast(r.ok ? "已复制，直接去 ChemDraw 或 PPT 按 Ctrl+V 即可" : (r.error || "复制失败"));
    return;
  }
  if ((ev.ctrlKey || ev.metaKey) && ev.key.toLowerCase() === "v") {
    ev.preventDefault();
    const r = await api("/api/paste", {});
    if (r.ok) { render(r); showToast("已从 ChemDraw 粘入画布"); } else showToast(r.error || "剪贴板里没有 ChemDraw 结构");
    return;
  }
  if ((ev.key === "Delete" || ev.key === "Backspace") && selected.size) {
    ev.preventDefault();
    const t = [...selected][0];
    selected.delete(t);
    render(await api("/api/edit", { target: t, remove: true }));
    showToast("已删除");
    return;
  }
  if (selected.size) {
    const step = ev.shiftKey ? 0.5 : 0.1;
    const map = { ArrowLeft: [-step, 0], ArrowRight: [step, 0], ArrowUp: [0, -step], ArrowDown: [0, step] };
    if (map[ev.key]) {
      ev.preventDefault();
      const [dx, dy] = map[ev.key];
      render(await api("/api/move", { target: [...selected][0], dx_bl: dx, dy_bl: dy }));
    }
  }
});

async function refresh() { render(await api(`/api/state?grid=${showGrid ? 1 : 0}`)); }
$("btnGrid").onclick = () => { showGrid = !showGrid; $("btnGrid").classList.toggle("active", showGrid); refresh(); };
$("btnUndo").onclick = async () => { render(await api("/api/undo", {})); showToast("已撤销"); };
$("btnRefit").onclick = async () => { const t = [...selected]; if (!t.length) return; render(await api("/api/layout", { targets: t, refit: true })); showToast("外框已重新贴合"); };
$("btnAlignCore").onclick = async () => { const t = [...selected]; if (t.length < 2) return; render(await api("/api/layout", { targets: t, align: "scaffold" })); showToast("已自动对齐同族母核"); };
$("btnCopy").onclick = async () => { const r = await api("/api/copy", {}); showToast(r.ok ? "已复制，直接去 ChemDraw 或 PPT 按 Ctrl+V 即可" : (r.error || "复制失败")); };
$("btnPaste").onclick = async () => { const r = await api("/api/paste", {}); if (r.ok) { render(r); showToast("已从 ChemDraw 粘入"); } else showToast(r.error || "剪贴板里没有 ChemDraw 结构"); };
$("btnExport").onclick = async () => { const r = await api("/api/export", {}); showToast(r.ok ? "已导出 CDX / 高清 PNG / SVG" : (r.error || "导出失败")); };

// Smooth AI Virtual Cursor step-by-step live playback
const sleep = (ms) => new Promise(r => setTimeout(r, ms));

$("btnSkipReplay").onclick = () => { skipReplay = true; aiQueue = []; };

function moveAiCursorTo(px, py, label, imgW, imgH) {
  const maxW = Math.max(480, window.innerWidth - 72);
  const maxH = Math.max(360, window.innerHeight - 120);
  const sc = Math.min(1.0, maxW / Math.max(1, imgW), maxH / Math.max(1, imgH));
  const dx = Math.round(px * sc);
  const dy = Math.round(py * sc);
  const cur = $("aiCursor");
  $("aiCursorTag").textContent = label || "AI 正在绘制…";
  cur.classList.add("active");
  cur.style.transform = `translate(${dx}px, ${dy}px)`;
  return { dx, dy, sc };
}

function triggerAiRipple(dx, dy) {
  const rip = $("aiRipple");
  rip.style.left = dx + "px";
  rip.style.top = dy + "px";
  rip.classList.remove("pulse");
  void rip.offsetWidth;
  rip.classList.add("pulse");
}

async function playAiQueue() {
  if (aiPlaying) return;
  aiPlaying = true;
  skipReplay = false;
  $("aiBanner").classList.add("show");
  try {
    while (aiQueue.length > 0) {
      if (skipReplay) { aiQueue = []; break; }
      const ev = aiQueue.shift();
      const totalLeft = aiQueue.length + 1;
      $("aiBannerText").textContent = `${ev.label}（剩余 ${totalLeft} 步）`;
      const img = $("canvasImg");
      const svg = $("overlaySvg");

      // 1. Glide AI virtual cursor to target location first
      const pos = moveAiCursorTo(ev.cursor_px[0], ev.cursor_px[1], ev.label, ev.image_w, ev.image_h);
      await sleep(460);
      if (skipReplay) break;

      // 2. Ripple click & reveal the newly drawn incremental frame
      triggerAiRipple(pos.dx, pos.dy);
      img.src = "data:image/png;base64," + ev.png_base64;
      img.style.width = Math.round(ev.image_w * pos.sc) + "px";
      img.style.height = Math.round(ev.image_h * pos.sc) + "px";
      svg.setAttribute("viewBox", `0 0 ${ev.image_w} ${ev.image_h}`);
      svg.innerHTML = "";
      if (ev.focus_bbox_px) {
        const [x0, y0, x1, y1] = ev.focus_bbox_px;
        const fr = document.createElementNS("http://www.w3.org/2000/svg", "rect");
        fr.setAttribute("x", x0 - 4); fr.setAttribute("y", y0 - 4);
        fr.setAttribute("width", Math.max(12, x1 - x0 + 8)); fr.setAttribute("height", Math.max(12, y1 - y0 + 8));
        fr.setAttribute("class", "ai-focus-box");
        svg.appendChild(fr);
      }
      await sleep(520);
    }
  } finally {
    $("aiBanner").classList.remove("show");
    $("aiCursor").classList.remove("active");
    aiPlaying = false;
    await refresh();
    showToast("AI 已画完，你现在可以直接拖移微调或拿红笔圈改");
  }
}

// Real-time auto-sync + AI step event polling
setInterval(async () => {
  if (drag || boxDraft) return;
  if ($("redModal").classList.contains("open") || $("textModal").classList.contains("open") || $("teachModal").classList.contains("open")) return;
  try {
    const evResp = await api(`/api/events?since=${lastAiSeq}`);
    if (evResp && evResp.ok && evResp.events && evResp.events.length > 0) {
      for (const e of evResp.events) {
        if (e.seq > lastAiSeq) lastAiSeq = e.seq;
        aiQueue.push(e);
      }
      playAiQueue();
      return;
    }
    if (aiPlaying) return;
    const v = await api("/api/version");
    if (v && v.ok && (v.mtime_ns !== lastMtime || v.doc !== lastDoc)) {
      await refresh();
      showToast("图已自动同步更新");
    }
  } catch (e) {}
}, 350);

refresh();
</script>
</body>
</html>
"""


def _session_file(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "studio_session.json"


def _open_standalone_desktop_window(url: str) -> str:
    """Open URL as a clean frameless app-mode desktop window (no browser address bar or tabs)."""
    if os.name == "nt":
        candidates = [
            shutil.which("msedge"),
            r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
            r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
            shutil.which("chrome"),
            r"C:\Program Files\Google\Chrome\Application\chrome.exe",
            r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
        ]
        for exe in candidates:
            if exe and Path(exe).is_file():
                try:
                    subprocess.Popen(
                        [
                            str(exe),
                            f"--app={url}",
                            "--window-size=1180,760",
                            "--disable-extensions",
                        ],
                        stdin=subprocess.DEVNULL,
                        stdout=subprocess.DEVNULL,
                        stderr=subprocess.DEVNULL,
                        close_fds=True,
                    )
                    return Path(exe).name
                except Exception:
                    pass
    elif sys.platform == "darwin":
        for app_bin in (
            "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
            "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        ):
            if Path(app_bin).is_file():
                try:
                    subprocess.Popen([app_bin, f"--app={url}", "--window-size=1180,760"])
                    return Path(app_bin).name
                except Exception:
                    pass
    try:
        webbrowser.open(url)
        return "default_browser"
    except Exception:
        return "none"


def create_studio_server(
    doc_path: Union[str, Path],
    *,
    host: str = "127.0.0.1",
    port: int = 0,
    preset: str = "paper",
    home: Optional[Union[str, Path]] = None,
) -> Tuple[ThreadingHTTPServer, StudioState]:
    """Create a local-only ChemSmith Studio HTTP server bound to `127.0.0.1`."""
    st = StudioState(doc_path, preset=preset, home=home)

    class _Handler(BaseHTTPRequestHandler):
        def log_message(self, format: str, *args: Any) -> None:
            return

        def _send_json(self, payload: Dict[str, Any], code: int = HTTPStatus.OK) -> None:
            raw = json.dumps(payload, ensure_ascii=False).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(raw)))
            self.end_headers()
            self.wfile.write(raw)

        def _read_json(self) -> Dict[str, Any]:
            n = int(self.headers.get("Content-Length", "0") or 0)
            if n <= 0:
                return {}
            return json.loads(self.rfile.read(n).decode("utf-8"))

        def do_GET(self) -> None:
            parsed = urlparse(self.path)
            if parsed.path in ("/", "/index.html"):
                body = _STUDIO_HTML.encode("utf-8")
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)
                return
            if parsed.path == "/api/version":
                self._send_json(st.version_info())
                return
            if parsed.path == "/api/events":
                q = parsed.query or ""
                since_val = 0
                for seg in q.split("&"):
                    if seg.startswith("since="):
                        try:
                            since_val = int(seg.split("=", 1)[1])
                        except ValueError:
                            since_val = 0
                self._send_json(st.get_ai_events(since_seq=since_val))
                return
            if parsed.path == "/api/state":
                grid = "grid=1" in (parsed.query or "")
                self._send_json(st.snapshot(grid_bl=grid))
                return
            self._send_json({"ok": False, "error": f"Not found: {parsed.path}"}, HTTPStatus.NOT_FOUND)

        def do_POST(self) -> None:
            parsed = urlparse(self.path)
            try:
                body = self._read_json()
                if parsed.path == "/api/switch_doc":
                    self._send_json(st.switch_doc(str(body["doc_path"]), preset=str(body.get("preset", "paper"))))
                elif parsed.path == "/api/ai_step":
                    self._send_json(
                        st.push_ai_step(
                            doc=dict(body.get("doc") or {}),
                            label=str(body.get("label") or "AI 正在绘制…"),
                            target_bbox_bl=body.get("target_bbox_bl"),
                            doc_path=body.get("doc_path"),
                        )
                    )
                elif parsed.path == "/api/move":
                    self._send_json(st.move(str(body["target"]), float(body.get("dx_bl", 0.0)), float(body.get("dy_bl", 0.0))))
                elif parsed.path == "/api/layout":
                    self._send_json(
                        st.layout(
                            list(body.get("targets") or ()),
                            refit=bool(body.get("refit", False)),
                            align=body.get("align"),
                            pack=body.get("pack"),
                            gap=float(body["gap"]) if body.get("gap") is not None else None,
                        )
                    )
                elif parsed.path == "/api/edit":
                    self._send_json(
                        st.edit(
                            str(body["target"]),
                            text=body.get("text"),
                            above=body.get("above"),
                            below=body.get("below"),
                            dim=body.get("dim"),
                            color=body.get("color"),
                            size=float(body["size"]) if body.get("size") is not None else None,
                            rotate=float(body["rotate"]) if body.get("rotate") is not None else None,
                            bend=float(body["bend"]) if body.get("bend") is not None else None,
                            remove=bool(body.get("remove", False)),
                            flip=bool(body.get("flip", False)),
                        )
                    )
                elif parsed.path == "/api/notes/add":
                    self._send_json(
                        st.add_note(
                            instruction=str(body.get("instruction", "")),
                            target=body.get("target"),
                            bbox_bl=body.get("bbox_bl"),
                            point_bl=body.get("point_bl"),
                            category=body.get("category"),
                            scope=str(body.get("scope", "this_figure_only")),
                            learn=bool(body.get("learn", False)),
                        )
                    )
                elif parsed.path == "/api/notes/resolve":
                    self._send_json(
                        st.resolve_note(
                            str(body["id"]),
                            resolution=str(body.get("resolution", "")),
                            learn=bool(body.get("learn", False)),
                        )
                    )
                elif parsed.path == "/api/notes/delete":
                    self._send_json(st.delete_note(str(body["id"])))
                elif parsed.path == "/api/undo":
                    self._send_json(st.undo())
                elif parsed.path == "/api/copy":
                    self._send_json(st.copy_clipboard())
                elif parsed.path == "/api/paste":
                    self._send_json(st.paste_clipboard())
                elif parsed.path == "/api/import_file":
                    self._send_json(st.import_uploaded_file(str(body.get("filename", "")), str(body.get("content_b64", ""))))
                elif parsed.path == "/api/export":
                    self._send_json(st.export_files(body.get("out_base")))
                elif parsed.path == "/api/feedback":
                    self._send_json(
                        st.record_feedback(
                            categories=list(body["categories"]) if body.get("categories") else None,
                            note=str(body.get("note", "")),
                            scope=str(body.get("scope", "local_lab_preference")),
                            promote=bool(body.get("promote", True)),
                            pin=bool(body.get("pin", True)),
                            home=body.get("home"),
                        )
                    )
                elif parsed.path == "/api/prefs/toggle":
                    self._send_json(st.toggle_pref(str(body["id"]), enabled=body.get("enabled")))
                elif parsed.path == "/api/prefs/delete":
                    self._send_json(st.delete_pref(str(body["id"])))
                elif parsed.path == "/api/shutdown":
                    self._send_json({"ok": True, "message": "Shutting down ChemSmith Studio"})
                    threading.Thread(target=srv.shutdown, daemon=True).start()
                else:
                    self._send_json({"ok": False, "error": f"Unknown endpoint: {parsed.path}"}, HTTPStatus.NOT_FOUND)
            except Exception as exc:
                self._send_json({"ok": False, "error": f"{type(exc).__name__}: {exc}"}, HTTPStatus.BAD_REQUEST)

    srv = ThreadingHTTPServer((host, int(port)), _Handler)
    return srv, st


def _find_bundled_gui_exe() -> Optional[Path]:
    """Locate sibling standalone ChemSmith.exe even when running inside PySide6-excluded `cs.exe`."""
    exe_name = "ChemSmith.exe" if os.name == "nt" else "ChemSmith"
    if getattr(sys, "frozen", False):
        cand = Path(sys.executable).resolve().with_name(exe_name)
        if cand.is_file():
            return cand
    if os.name == "nt":
        local_app = Path(os.environ.get("LOCALAPPDATA", str(Path.home() / "AppData" / "Local")))
        cand_inst = local_app / "Programs" / "ChemSmith Pro" / exe_name
        if cand_inst.is_file():
            return cand_inst
    return None


def _has_native_qt() -> bool:
    if _find_bundled_gui_exe() is not None:
        return True
    try:
        import PySide6  # noqa: F401
        return True
    except Exception:
        return False


def launch_studio_background(
    doc_path: Union[str, Path],
    *,
    host: str = "127.0.0.1",
    port: int = 8765,
    open_browser: bool = True,
    preset: str = "paper",
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Open (or reuse single-instance) native ChemSmith desktop software for `doc_path`."""
    from .desktop_ipc import is_desktop_running, send_ipc_command

    dp = Path(doc_path).expanduser().resolve()
    if not dp.is_file():
        dp.parent.mkdir(parents=True, exist_ok=True)
        cv_init = LiveCanvas(preset=preset, use_local_prefs=False)
        cv_init._wb.save_doc(dp, doc_id=dp.stem.replace(".csmith", ""))

    # 1. Preferred: Pure Native Qt6 Desktop App (zero browser, zero web page, zero HTTP port)
    gui_exe = _find_bundled_gui_exe()
    if open_browser and (_has_native_qt() or is_desktop_running(home=home)):
        reused = send_ipc_command("switch_doc", {"doc_path": str(dp), "preset": preset}, home=home, timeout=0.8)
        if reused and reused.get("ok"):
            return {
                "ok": True,
                "mode": "native_desktop",
                "reused": True,
                "doc": str(dp),
            }
        if gui_exe is not None:
            cmd = [str(gui_exe), str(dp), "--preset", str(preset)]
        elif getattr(sys, "frozen", False):
            # Never recursively spawn cs.exe studio without --no-browser
            return {
                "ok": False,
                "mode": "native_desktop",
                "error": "ChemSmith.exe not found next to cs.exe.",
                "doc": str(dp),
            }
        else:
            py_exe = Path(sys.executable)
            if os.name == "nt":
                pyw = py_exe.with_name("pythonw.exe")
                if pyw.is_file():
                    py_exe = pyw
            cmd = [
                str(py_exe),
                "-X",
                "utf8",
                "-m",
                "chemsmith.desktop_app",
                str(dp),
                "--preset",
                str(preset),
            ]
        if home:
            cmd.extend(["--home", str(home)])
        popen_kw: Dict[str, Any] = {
            "stdin": subprocess.DEVNULL,
            "stdout": subprocess.DEVNULL,
            "stderr": subprocess.DEVNULL,
            "close_fds": True,
        }
        if os.name == "nt":
            base_flags = (
                getattr(subprocess, "DETACHED_PROCESS", 0x00000008)
                | getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0x00000200)
                | getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000)
            )
            breakaway = getattr(subprocess, "CREATE_BREAKAWAY_FROM_JOB", 0x01000000)
            try:
                proc = subprocess.Popen(cmd, creationflags=base_flags | breakaway, **popen_kw)
            except OSError:
                proc = subprocess.Popen(cmd, creationflags=base_flags, **popen_kw)
        else:
            popen_kw["start_new_session"] = True
            proc = subprocess.Popen(cmd, **popen_kw)
        ready = False
        for _ in range(45):
            if is_desktop_running(home=home):
                ready = True
                break
            time.sleep(0.15)
        return {
            "ok": ready,
            "mode": "native_desktop",
            "reused": False,
            "pid": proc.pid,
            "doc": str(dp),
        }

    # 2. Fallback when PySide6 is not installed (headless servers): local HTTP projection
    sess_p = _session_file(home)
    if sess_p.is_file():
        try:
            sess = json.loads(sess_p.read_text(encoding="utf-8"))
            old_port = int(sess.get("port", 0))
            if old_port > 0:
                sw_url = f"http://{host}:{old_port}/api/switch_doc"
                req = urllib.request.Request(
                    sw_url,
                    data=json.dumps({"doc_path": str(dp), "preset": preset}, ensure_ascii=False).encode("utf-8"),
                    headers={"Content-Type": "application/json"},
                    method="POST",
                )
                with urllib.request.urlopen(req, timeout=1.5) as resp:
                    res_sw = json.loads(resp.read().decode("utf-8"))
                if res_sw.get("ok"):
                    return {
                        "ok": True,
                        "mode": "web_fallback",
                        "reused": True,
                        "url": f"http://{host}:{old_port}/",
                        "port": old_port,
                        "doc": str(dp),
                    }
        except Exception:
            pass

    chosen_port = int(port)
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s_chk:
        if s_chk.connect_ex((host, chosen_port)) == 0:
            with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s_free:
                s_free.bind((host, 0))
                chosen_port = int(s_free.getsockname()[1])

    if getattr(sys, "frozen", False):
        cmd = [
            sys.executable,
            "studio",
            str(dp),
            "--port",
            str(chosen_port),
            "--preset",
            str(preset),
            "--no-browser",
        ]
    else:
        cmd = [
            sys.executable,
            "-X",
            "utf8",
            "-m",
            "chemsmith.cli",
            "studio",
            str(dp),
            "--port",
            str(chosen_port),
            "--preset",
            str(preset),
            "--no-browser",
        ]
    popen_kw = {
        "stdin": subprocess.DEVNULL,
        "stdout": subprocess.DEVNULL,
        "stderr": subprocess.DEVNULL,
        "close_fds": True,
    }
    if os.name == "nt":
        popen_kw["creationflags"] = (
            getattr(subprocess, "DETACHED_PROCESS", 0x00000008)
            | getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0x00000200)
            | getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000)
        )
    else:
        popen_kw["start_new_session"] = True

    proc = subprocess.Popen(cmd, **popen_kw)
    url = f"http://{host}:{chosen_port}/"

    ready = False
    for _ in range(30):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s_wait:
            if s_wait.connect_ex((host, chosen_port)) == 0:
                ready = True
                break
        time.sleep(0.15)

    window_host = "none"
    if ready:
        try:
            sess_p.parent.mkdir(parents=True, exist_ok=True)
            sess_p.write_text(
                json.dumps({"port": chosen_port, "pid": proc.pid, "doc": str(dp)}, ensure_ascii=False, indent=2),
                encoding="utf-8",
            )
        except Exception:
            pass
        if open_browser:
            window_host = _open_standalone_desktop_window(url)

    return {
        "ok": ready,
        "mode": "web_fallback",
        "reused": False,
        "window_host": window_host,
        "url": url,
        "port": chosen_port,
        "pid": proc.pid,
        "doc": str(dp),
    }


def push_live_step_if_running(
    wb_canvas: Any,
    label: str,
    *,
    target_bbox_bl: Optional[Sequence[float]] = None,
    doc_path: Optional[Union[str, Path]] = None,
    home: Optional[Union[str, Path]] = None,
    host: str = "127.0.0.1",
) -> bool:
    """Push an incremental AI drawing step to the running native ChemSmith desktop window (or fallback)."""
    if os.environ.get("CHEMSMITH_NO_LIVE_PUSH", "").strip() in ("1", "true", "yes"):
        return False

    # 1. Native Qt6 Desktop IPC channel (zero HTTP)
    from .desktop_ipc import register_live_doc, send_ipc_command

    doc_dict = wb_canvas.to_doc(doc_id=getattr(wb_canvas, "doc_id", None))
    bb_list = [round(float(v), 2) for v in target_bbox_bl] if target_bbox_bl and len(target_bbox_bl) == 4 else None
    dp_str = str(Path(doc_path).resolve()) if doc_path else None
    if dp_str and Path(dp_str).is_file():
        open_cnt = sum(1 for n in (getattr(wb_canvas, "review_notes", None) or []) if isinstance(n, dict) and n.get("status", "open") == "open")
        register_live_doc(dp_str, source="AI 实时绘制", open_review_count=open_cnt, home=home)
    ipc_res = send_ipc_command(
        "ai_step",
        {"doc": doc_dict, "label": str(label), "target_bbox_bl": bb_list, "doc_path": dp_str},
        home=home,
        timeout=0.50,
    )
    if ipc_res and ipc_res.get("ok"):
        return True

    # 2. Fallback HTTP studio session if active
    sess_p = _session_file(home)
    if not sess_p.is_file():
        return False
    try:
        sess = json.loads(sess_p.read_text(encoding="utf-8"))
        port = int(sess.get("port", 0))
        if port <= 0:
            return False
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s_chk:
            s_chk.settimeout(0.12)
            if s_chk.connect_ex((host, port)) != 0:
                return False
        payload = {"doc": doc_dict, "label": str(label), "target_bbox_bl": bb_list, "doc_path": dp_str}
        req = urllib.request.Request(
            f"http://{host}:{port}/api/ai_step",
            data=json.dumps(payload, ensure_ascii=False).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=2.5) as resp:
            return resp.status == 200
    except Exception:
        return False


def serve_studio(
    doc_path: Union[str, Path],
    *,
    host: str = "127.0.0.1",
    port: int = 8765,
    open_browser: bool = True,
    preset: str = "paper",
    home: Optional[Union[str, Path]] = None,
) -> None:
    """Launch ChemSmith Native Desktop App directly (or fallback HTTP server when `--no-browser`/headless)."""
    if _has_native_qt() and open_browser:
        from .desktop_app import run_desktop_app

        run_desktop_app(doc_path, preset=preset, home=home)
        return
    srv, st = create_studio_server(doc_path, host=host, port=port, preset=preset, home=home)
    actual_port = srv.server_address[1]
    url = f"http://{host}:{actual_port}/"
    print(f"ChemSmith Studio serving {st.doc_path} at {url}")
    if open_browser:
        _open_standalone_desktop_window(url)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()
