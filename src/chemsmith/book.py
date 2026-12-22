"""Folder-as-Book Shared Truth, Eyedropper Style Lock, Elastic Overrides,
Cross-Book Term Sync, Zero-Jitter Presentation Frame Sequence & Consistency Audit Wall.

Design principles:
- Folder-as-Book: any ordinary folder holding `.csmith.json` figures becomes a managed Book simply
  by storing a lightweight `chemsmith_book.json` alongside them. Individual figures stay plain,
  independently shareable files.
- Figma-style Elastic Inheritance: book style locks govern defaults across 20-30 figures while
  allowing explicit per-figure / per-item overrides (`style_override`) without false alarms, plus
  one-click reset back to book baseline.
- Zero-Jitter Reveal Frames (PDF-style pseudo-animation): projects visibility subsets (`frame_step`)
  of a single canvas truth using a locked full-figure coordinate bounding frame so every exported
  slide/PNG aligns pixel-for-pixel.
"""

from __future__ import annotations

import copy
import json
import os
import statistics
import time
import uuid
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

__all__ = [
    "BOOK_FILENAME",
    "get_book_file",
    "load_book",
    "load_book_for_doc",
    "save_book",
    "list_book_docs",
    "sample_style_from_file",
    "bind_book_style_from_file",
    "apply_book_style_to_doc",
    "mark_doc_style_override",
    "scan_book_terms",
    "replace_book_term",
    "list_frame_steps",
    "build_frame_canvas",
    "export_frame_sequence",
    "audit_book_consistency",
]

BOOK_FILENAME = "chemsmith_book.json"


def get_book_file(book_dir: Union[str, Path]) -> Path:
    return Path(book_dir).expanduser().resolve() / BOOK_FILENAME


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


def load_book(book_dir: Union[str, Path]) -> Optional[Dict[str, Any]]:
    bf = get_book_file(book_dir)
    if not bf.is_file():
        return None
    try:
        raw = json.loads(bf.read_text(encoding="utf-8"))
        if isinstance(raw, dict):
            raw["book_dir"] = str(bf.parent)
            raw["has_style_lock"] = bool(isinstance(raw.get("style_lock"), dict) and raw["style_lock"])
            return raw
    except Exception:
        pass
    return None


def load_book_for_doc(doc_path: Union[str, Path]) -> Optional[Dict[str, Any]]:
    p = Path(doc_path).expanduser().resolve()
    parent = p if p.is_dir() else p.parent
    return load_book(parent)


def save_book(book_dir: Union[str, Path], data: Dict[str, Any]) -> Dict[str, Any]:
    bd = Path(book_dir).expanduser().resolve()
    bd.mkdir(parents=True, exist_ok=True)
    clean = {k: v for k, v in data.items() if k not in ("book_dir", "has_style_lock")}
    clean.setdefault("name", bd.name)
    clean.setdefault("glossary_data", [])
    clean.setdefault("figure_order", [])
    clean["updated_ts"] = round(time.time(), 2)
    _write_json_atomic(get_book_file(bd), clean)
    clean["book_dir"] = str(bd)
    clean["has_style_lock"] = bool(isinstance(clean.get("style_lock"), dict) and clean["style_lock"])
    return clean


def list_book_docs(book_dir: Union[str, Path]) -> List[Path]:
    bd = Path(book_dir).expanduser().resolve()
    if not bd.is_dir():
        return []
    docs = sorted(
        [p for p in bd.glob("*.csmith.json") if p.is_file() and not p.name.startswith(".")],
        key=lambda x: x.name.lower(),
    )
    book = load_book(bd)
    if book and isinstance(book.get("figure_order"), list) and book["figure_order"]:
        order_idx = {str(n): i for i, n in enumerate(book["figure_order"])}
        docs.sort(key=lambda p: (order_idx.get(p.name, 99999), p.name.lower()))
    return docs


# ---------------------------------------------------------------------------
# 1. Eyedropper Style Sampling (from any .cdx / .cdxml / .csmith.json / .pptx)
# ---------------------------------------------------------------------------

def sample_style_from_file(sample_path: Union[str, Path]) -> Dict[str, Any]:
    """Extract a lab-group style baseline (BL, line width, fonts, frame width, restrained palette, Me habit) in 1 step."""
    from .container_bridge import extract_chemdraw_from_container
    from .workbench.canvas import Canvas as WbCanvas

    sp = Path(sample_path).expanduser().resolve()
    extracted = extract_chemdraw_from_container(sp)
    if not extracted:
        raise ValueError(f"未在 {sp.name} 中找到可提取风格的化学图纸对象")

    bls: List[float] = []
    lws: List[float] = []
    bws: List[float] = []
    lszs: List[float] = []
    cszs: List[float] = []
    fws: List[float] = []
    colors: List[str] = []
    explicit_me_hits = 0
    total_mols = 0
    preset_guess = "paper"

    for pack in extracted:
        doc = pack["doc"]
        wb = WbCanvas.from_doc(doc, use_local_prefs=False)
        preset_guess = str(wb.preset or preset_guess)
        bls.append(float(wb.bond_length))
        lws.append(float(wb.line_width))
        bws.append(float(wb.bold_width))
        lszs.append(float(wb.label_size))
        cszs.append(float(wb.caption_size))
        if getattr(wb, "frame_width_pt", None):
            fws.append(float(wb.frame_width_pt))
        elif wb._items:
            bbs = [it.bbox() for it in wb._items]
            fws.append(round((max(b[2] for b in bbs) - min(b[0] for b in bbs)) + 24.0, 1))

        for it in wb._items:
            for attr in ("color", "fill", "border", "stroke"):
                c = getattr(it, attr, None)
                if isinstance(c, str) and c.startswith("#") and len(c) in (4, 7):
                    colors.append(c.upper())
            if it.kind == "mol":
                total_mols += 1
                for nd in (it.mol._nodes or {}).values():
                    lbl = str(nd.get("label") or "").strip()
                    if lbl in ("Me", "CH3", "H3C"):
                        explicit_me_hits += 1
                    c = nd.get("color")
                    if isinstance(c, str) and c.startswith("#"):
                        colors.append(c.upper())
                for bd in (it.mol._bonds or []):
                    c = bd.get("color")
                    if isinstance(c, str) and c.startswith("#"):
                        colors.append(c.upper())

    uniq_colors = list(dict.fromkeys(["#000000", "#FFFFFF", *colors]))[:12]
    med_fw = round(statistics.median(fws), 1) if fws else 425.2
    if med_fw > 560.0:
        preset_guess = "slide_16_9"

    return {
        "preset": preset_guess,
        "bond_length": round(statistics.median(bls), 2) if bls else 14.4,
        "line_width": round(statistics.median(lws), 2) if lws else 0.6,
        "bold_width": round(statistics.median(bws), 2) if bws else 2.0,
        "label_size": round(statistics.median(lszs), 1) if lszs else 10.0,
        "caption_size": round(statistics.median(cszs), 1) if cszs else 10.0,
        "frame_width_pt": med_fw,
        "allowed_palette": uniq_colors,
        "explicit_terminal_me": bool(explicit_me_hits > 0 and total_mols > 0),
        "source_sample": sp.name,
    }


def bind_book_style_from_file(
    book_dir: Union[str, Path],
    sample_path: Union[str, Path],
    *,
    book_name: Optional[str] = None,
) -> Dict[str, Any]:
    """Sample style from a reference `.cdx`/`.pptx`/`.csmith.json` and save it as the Book's shared style lock."""
    bd = Path(book_dir).expanduser().resolve()
    style = sample_style_from_file(sample_path)
    book = load_book(bd) or {"name": book_name or bd.name, "glossary_data": [], "figure_order": []}
    if book_name:
        book["name"] = book_name
    book["style_lock"] = style
    return save_book(bd, book)


def mark_doc_style_override(
    doc_path: Union[str, Path],
    override_fields: Sequence[str],
    *,
    note: str = "",
) -> Dict[str, Any]:
    """Mark Figma-style local exceptions (e.g. ['palette'] or ['scale']) on a single figure so audit wall respects it."""
    p = Path(doc_path).expanduser().resolve()
    raw = json.loads(p.read_text(encoding="utf-8"))
    meta = raw.setdefault("metadata", {})
    meta["style_override_fields"] = sorted({str(f).strip() for f in override_fields if str(f).strip()})
    if note:
        meta["style_override_note"] = str(note).strip()
    _write_json_atomic(p, raw)
    return {"ok": True, "doc": str(p), "style_override_fields": meta["style_override_fields"]}


def apply_book_style_to_doc(
    doc_path: Union[str, Path],
    *,
    reset_overrides: bool = False,
) -> Dict[str, Any]:
    """Apply (or reset to) the owning folder Book's shared style lock onto a figure `.csmith.json`."""
    from .visual_diff import record_pre_ai_checkpoint

    p = Path(doc_path).expanduser().resolve()
    book = load_book_for_doc(p)
    if not book or not isinstance(book.get("style_lock"), dict):
        return {"ok": False, "error": "当前文件夹尚未设置画册画风基准"}

    sl = book["style_lock"]
    raw = json.loads(p.read_text(encoding="utf-8"))
    meta = raw.setdefault("metadata", {})
    overrides = set(meta.get("style_override_fields") or [])
    if reset_overrides:
        meta.pop("style_override_fields", None)
        meta.pop("style_override_note", None)
        for obj in raw.get("objects") or []:
            if isinstance(obj, dict):
                obj.pop("style_override", None)
        overrides.clear()

    record_pre_ai_checkpoint(p, actor="book_style", note="应用画册画风锁")

    if "scale" not in overrides:
        metrics = raw.setdefault("metrics", {})
        for k in ("bond_length", "line_width", "bold_width", "label_size", "caption_size"):
            if sl.get(k) is not None:
                metrics[k] = float(sl[k])
        frame = raw.setdefault("frame", {})
        if sl.get("frame_width_pt"):
            frame["frame_width_pt"] = float(sl["frame_width_pt"])
            frame["white_frame"] = True
        if sl.get("preset"):
            raw["preset"] = str(sl["preset"])

    _write_json_atomic(p, raw)
    return {"ok": True, "doc": str(p), "reset_overrides": reset_overrides}


# ---------------------------------------------------------------------------
# 2. Cross-Book Terminology & Experimental Data Sync
# ---------------------------------------------------------------------------

def _walk_replace_strings(obj: Any, old_s: str, new_s: Optional[str]) -> int:
    """Count or replace occurrences of `old_s` inside user-facing text fields of a `.csmith.json` doc."""
    text_keys = {"text", "raw_content", "content", "above", "below", "label", "label_text", "title", "subtitle", "header"}
    hits = 0

    def _visit(node: Any, key_hint: str = "") -> Any:
        nonlocal hits
        if isinstance(node, dict):
            out = {}
            for k, v in node.items():
                out[k] = _visit(v, str(k))
            return out
        if isinstance(node, list):
            return [_visit(x, key_hint) for x in node]
        if isinstance(node, str) and old_s in node and (key_hint in text_keys or key_hint == "cells" or key_hint == "rows"):
            cnt = node.count(old_s)
            hits += cnt
            if new_s is not None:
                return node.replace(old_s, new_s)
        return node

    replaced = _visit(obj)
    if new_s is not None and isinstance(obj, dict) and isinstance(replaced, dict):
        obj.clear()
        obj.update(replaced)
    return hits


def scan_book_terms(book_dir: Union[str, Path], query: str) -> List[Dict[str, Any]]:
    """Find every `.csmith.json` figure in a Book folder containing `query`."""
    q = str(query or "")
    if not q:
        return []
    matches: List[Dict[str, Any]] = []
    for p in list_book_docs(book_dir):
        try:
            raw = json.loads(p.read_text(encoding="utf-8"))
        except Exception:
            continue
        cnt = _walk_replace_strings(raw, q, None)
        if cnt > 0:
            matches.append({"doc": str(p), "name": p.name, "hits": cnt})
    return matches


def replace_book_term(
    book_dir: Union[str, Path],
    old_text: str,
    new_text: str,
    *,
    target_docs: Optional[Sequence[Union[str, Path]]] = None,
) -> Dict[str, Any]:
    """Synchronize terminology, compound numbers, or experimental values across all figures in a Book."""
    from .visual_diff import record_pre_ai_checkpoint

    old_s = str(old_text or "")
    new_s = str(new_text or "")
    if not old_s:
        return {"ok": False, "error": "查找词不能为空"}
    allowed = {str(Path(t).expanduser().resolve()) for t in target_docs} if target_docs else None

    updated_files: List[Dict[str, Any]] = []
    total_hits = 0
    for p in list_book_docs(book_dir):
        if allowed is not None and str(p.resolve()) not in allowed:
            continue
        try:
            raw = json.loads(p.read_text(encoding="utf-8"))
        except Exception:
            continue
        cnt = _walk_replace_strings(raw, old_s, new_s)
        if cnt > 0:
            record_pre_ai_checkpoint(p, actor="book_sync", note=f"{old_s} -> {new_s}")
            _write_json_atomic(p, raw)
            updated_files.append({"doc": str(p), "name": p.name, "hits": cnt})
            total_hits += cnt

    # Also update book glossary if present
    book = load_book(book_dir)
    if book is not None:
        g_list = book.setdefault("glossary_data", [])
        g_list.append({"old": old_s, "new": new_s, "ts": round(time.time(), 2)})
        book["glossary_data"] = g_list[-50:]
        save_book(book_dir, book)

    return {
        "ok": True,
        "updated_file_count": len(updated_files),
        "total_replacements": total_hits,
        "files": updated_files,
    }


# ---------------------------------------------------------------------------
# 3. Zero-Jitter Same-Canvas Presentation Frame Sequence (PDF Pseudo-Animation)
# ---------------------------------------------------------------------------

def list_frame_steps(wb: Any) -> List[int]:
    """Return sorted positive reveal step numbers present on the canvas."""
    steps = sorted(
        {
            int(getattr(it, "frame_step"))
            for it in (wb._items or [])
            if getattr(it, "frame_step", None) is not None and int(getattr(it, "frame_step")) > 0
        }
    )
    return steps


def build_frame_canvas(wb: Any, step_k: int) -> Any:
    """Create a visibility-projected canvas clone for reveal frame `step_k` with locked full-figure bounds (zero jitter!)."""
    from .workbench.canvas import Canvas as WbCanvas, _BoxItem

    full_doc = wb.to_doc(doc_id=f"{wb.doc_id or 'slide'}_f{step_k}")
    full_bbs = [it.bbox() for it in (wb._items or [])]
    if full_bbs:
        min_x = min(b[0] for b in full_bbs)
        min_y = min(b[1] for b in full_bbs)
        max_x = max(b[2] for b in full_bbs)
        max_y = max(b[3] for b in full_bbs)
    else:
        min_x, min_y, max_x, max_y = 0.0, 0.0, 300.0, 180.0

    kept_objs = []
    for obj in full_doc.get("objects") or []:
        fs = obj.get("frame_step")
        if fs is None or int(fs) <= 0 or int(fs) <= int(step_k):
            kept_objs.append(obj)
    full_doc["objects"] = kept_objs
    frame_wb = WbCanvas.from_doc(full_doc, use_local_prefs=False)

    # Anchor an invisible full-bounds white frame box so every frame shares identical coordinate origin & pixel dimensions!
    anchor = _BoxItem(
        min_x,
        min_y,
        max_x,
        max_y,
        fill=None,
        border="#FFFFFF",
        line_width=0.05,
        dashed=False,
        corner_radius=0.0,
        name="__frame_anchor__",
        item_id="__frame_anchor__",
    )
    frame_wb._items.insert(0, anchor)
    frame_wb.frame_width_pt = getattr(wb, "frame_width_pt", None) or max(180.0, (max_x - min_x) + 24.0)
    frame_wb.frame_height_pt = getattr(wb, "frame_height_pt", None) or max(120.0, (max_y - min_y) + 24.0)
    frame_wb.white_frame = True
    frame_wb.center_in_frame = False
    return frame_wb


def export_frame_sequence(
    wb: Any,
    out_dir: Union[str, Path],
    *,
    stem: str = "slide_frame",
    emit_png: bool = True,
    emit_pptx: bool = True,
    dpi: int = 300,
) -> Dict[str, Any]:
    """Export pixel-locked progressive reveal frames as aligned PNGs and/or a multi-slide editable `.pptx`."""
    from .container_bridge import _wb_to_artifacts, export_editable_pptx

    steps = list_frame_steps(wb)
    if not steps:
        steps = [1]

    od = Path(out_dir).expanduser().resolve()
    od.mkdir(parents=True, exist_ok=True)

    frame_wbs: List[Any] = []
    png_paths: List[str] = []
    dims: List[Tuple[int, int]] = []

    for k in steps:
        fwb = build_frame_canvas(wb, k)
        frame_wbs.append(fwb)
        if emit_png:
            art = _wb_to_artifacts(
                fwb,
                target_width_pt=fwb.frame_width_pt,
                crop_vertical_white=False,
                dpi=dpi,
            )
            p_png = od / f"{stem}_{k:02d}.png"
            p_png.write_bytes(art["png_bytes"])
            png_paths.append(str(p_png))
            dims.append((art["px_w"], art["px_h"]))

    pptx_path: Optional[str] = None
    if emit_pptx:
        p_pptx = od / f"{stem}_frames.pptx"
        rp = export_editable_pptx(frame_wbs, p_pptx, crop_vertical_white=False, dpi=dpi)
        if rp.get("ok"):
            pptx_path = rp["path"]

    return {
        "ok": True,
        "steps": steps,
        "frame_count": len(steps),
        "png_files": png_paths,
        "pixel_dimensions": dims,
        "zero_jitter": len(set(dims)) <= 1 if dims else True,
        "pptx": pptx_path,
    }


# ---------------------------------------------------------------------------
# 4. Book-Wide Multi-Figure Consistency Audit Wall
# ---------------------------------------------------------------------------

def audit_book_consistency(book_dir: Union[str, Path]) -> Dict[str, Any]:
    """Audit every `.csmith.json` figure in a Book folder for scale drift, print legibility, palette & invariants."""
    from .invariants import measure_physical_facts
    from .workbench.canvas import Canvas as WbCanvas

    bd = Path(book_dir).expanduser().resolve()
    book = load_book(bd) or {"name": bd.name}
    style_lock = book.get("style_lock") if isinstance(book.get("style_lock"), dict) else None

    rows: List[Dict[str, Any]] = []
    flagged_count = 0
    for p in list_book_docs(bd):
        try:
            raw = json.loads(p.read_text(encoding="utf-8"))
            wb = WbCanvas.from_doc(raw, use_local_prefs=False)
            phys = measure_physical_facts(wb, book_style=style_lock)
            ov_fields = list((raw.get("metadata") or {}).get("style_override_fields") or [])
            icnt = int(phys.get("issue_count", 0))
            if icnt > 0:
                flagged_count += 1
            rows.append(
                {
                    "doc": str(p),
                    "name": p.name.replace(".csmith.json", ""),
                    "preset": wb.preset,
                    "item_count": len(wb._items),
                    "min_print_font_pt": phys.get("min_print_font_pt"),
                    "scale_ratio_vs_book": phys.get("scale_ratio_vs_book"),
                    "out_of_palette_count": len(phys.get("out_of_palette") or []),
                    "issue_count": icnt,
                    "issues": phys.get("issues") or [],
                    "style_override_fields": ov_fields,
                }
            )
        except Exception as exc:
            flagged_count += 1
            rows.append({"doc": str(p), "name": p.name, "error": str(exc), "issue_count": 1})

    return {
        "ok": True,
        "book_name": str(book.get("name") or bd.name),
        "book_dir": str(bd),
        "has_style_lock": bool(style_lock),
        "style_lock": style_lock,
        "figure_count": len(rows),
        "flagged_figure_count": flagged_count,
        "figures": rows,
    }
