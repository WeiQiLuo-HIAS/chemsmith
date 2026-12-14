"""Live ChemDraw Canvas (Canvas, ItemHandle, GroupHandle) for ChemSmith Workbench."""

from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple, Union

from ..canvas.vector_doc import VRect, cdxml_to_vector_doc
from ..io.normalizer import cdxml_to_cdx
from ..render.png_renderer import render_png
from ..render.preview import render_preview
from ..render.svg_renderer import render_svg
from .mol import Mol
from .rich import (
    ColorTable,
    RichSpan,
    measure_rich_bbox,
    measure_rich_spans,
    normalize_hex_color,
    parse_workbench_text,
    split_rich_lines,
    spans_to_s_elements,
)

_CDXML_HEADER = (
    '<?xml version="1.0" encoding="UTF-8" ?>\n'
    '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >\n'
)


def _is_handle(obj: Any) -> bool:
    return isinstance(obj, (ItemHandle, GroupHandle))


class _CanvasItem:
    """Base internal drawable item hosted on a Canvas."""

    def __init__(self, kind: str, name: Optional[str] = None) -> None:
        self.kind = kind
        self.name = name

    def bbox(self) -> Tuple[float, float, float, float]:
        raise NotImplementedError

    def ring_cy(self) -> float:
        _, y0, _, y1 = self.bbox()
        return 0.5 * (y0 + y1)

    def translate(self, dx: float, dy: float) -> None:
        raise NotImplementedError


class _MolItem(_CanvasItem):
    def __init__(self, mol: Mol, name: Optional[str] = None) -> None:
        super().__init__("mol", name=name)
        self.mol = mol

    def bbox(self) -> Tuple[float, float, float, float]:
        return self.mol.visual_bbox()

    def ring_cy(self) -> float:
        return self.mol.ring_cy

    def translate(self, dx: float, dy: float) -> None:
        self.mol._translate(dx, dy)


class _TextItem(_CanvasItem):
    def __init__(
        self,
        spans: List[RichSpan],
        x: float,
        y: float,
        *,
        just: str = "Center",
        size: float = 11.0,
        line_height: Optional[float] = None,
        name: Optional[str] = None,
    ) -> None:
        super().__init__("text", name=name)
        self.spans = spans
        self.x = float(x)
        self.y = float(y)
        self.just = str(just or "Center").strip().capitalize()
        self.size = float(size)
        self.line_height = float(line_height) if line_height is not None else None

    def _lh_ratio(self) -> float:
        if self.line_height is not None and self.size > 0.1:
            return self.line_height / self.size
        return 1.28

    def bbox(self) -> Tuple[float, float, float, float]:
        return measure_rich_bbox(
            self.spans,
            self.x,
            self.y,
            just=self.just,
            default_size=self.size,
            line_height_ratio=self._lh_ratio(),
        )

    def translate(self, dx: float, dy: float) -> None:
        self.x += dx
        self.y += dy


class _BracketItem(_CanvasItem):
    def __init__(
        self,
        x0: float,
        y0: float,
        x1: float,
        y1: float,
        *,
        lip: float = 7.0,
        color: str = "#000000",
        line_width: float = 1.4,
        charge: str = "",
        charge_size: float = 12.0,
        ring_cy_val: Optional[float] = None,
        wrapped_mol: Optional[_MolItem] = None,
        name: Optional[str] = None,
    ) -> None:
        super().__init__("bracket", name=name)
        self.x0 = float(x0)
        self.y0 = float(y0)
        self.x1 = float(x1)
        self.y1 = float(y1)
        self.lip = float(lip)
        self.color = normalize_hex_color(color)
        self.line_width = float(line_width)
        self.charge = str(charge or "").strip()
        self.charge_size = float(charge_size)
        self._ring_cy = float(ring_cy_val) if ring_cy_val is not None else 0.5 * (self.y0 + self.y1)
        self._wrapped_mol = wrapped_mol

    def bbox(self) -> Tuple[float, float, float, float]:
        rx1 = self.x1
        ry0 = self.y0
        if self.charge:
            ch_spans = parse_workbench_text(self.charge, default_color=self.color, default_size=self.charge_size)
            cw, ch = measure_rich_spans(ch_spans, default_size=self.charge_size)
            rx1 = max(rx1, self.x1 + 4.0 + cw)
            ry0 = min(ry0, self.y0 - 0.35 * ch)
        return (self.x0, ry0, rx1, self.y1)

    def ring_cy(self) -> float:
        if self._wrapped_mol is not None:
            return self._wrapped_mol.ring_cy()
        return self._ring_cy

    def translate(self, dx: float, dy: float) -> None:
        self.x0 += dx
        self.x1 += dx
        self.y0 += dy
        self.y1 += dy
        self._ring_cy += dy


class _ArrowItem(_CanvasItem):
    """One or more arrow shafts (solid/dashed/no_go/eq/retro/parallel_2) plus optional label text items."""

    def __init__(
        self,
        shafts: List[Dict[str, Any]],
        labels: List[_TextItem],
        cross_lines: Optional[List[Tuple[float, float, float, float, str, float]]] = None,
        name: Optional[str] = None,
    ) -> None:
        super().__init__("arrow", name=name)
        self.shafts = shafts
        self.labels = labels
        self.cross_lines = list(cross_lines or [])

    def bbox(self) -> Tuple[float, float, float, float]:
        xs: List[float] = []
        ys: List[float] = []
        for sh in self.shafts:
            x1, y1 = sh["tail"]
            x2, y2 = sh["head"]
            xs.extend([x1, x2])
            ys.extend([y1 - 4.0, y1 + 4.0, y2 - 4.0, y2 + 4.0])
        for x1, y1, x2, y2, _, _ in self.cross_lines:
            xs.extend([x1, x2])
            ys.extend([y1, y2])
        for lb in self.labels:
            bx0, by0, bx1, by1 = lb.bbox()
            xs.extend([bx0, bx1])
            ys.extend([by0, by1])
        if not xs:
            return (0.0, 0.0, 10.0, 10.0)
        return (min(xs), min(ys), max(xs), max(ys))

    def translate(self, dx: float, dy: float) -> None:
        for sh in self.shafts:
            sh["tail"] = (sh["tail"][0] + dx, sh["tail"][1] + dy)
            sh["head"] = (sh["head"][0] + dx, sh["head"][1] + dy)
        self.cross_lines = [
            (x1 + dx, y1 + dy, x2 + dx, y2 + dy, col, lw)
            for x1, y1, x2, y2, col, lw in self.cross_lines
        ]
        for lb in self.labels:
            lb.translate(dx, dy)


class _CurvedArrowItem(_CanvasItem):
    def __init__(
        self,
        tail: Tuple[float, float],
        head: Tuple[float, float],
        center: Tuple[float, float],
        radius: float,
        angular_size: float,
        *,
        head_type: str = "Full",
        color: str = "#000000",
        line_width: float = 1.35,
        head_size: int = 800,
        name: Optional[str] = None,
    ) -> None:
        super().__init__("curved_arrow", name=name)
        self.tail = tail
        self.head = head
        self.center = center
        self.radius = float(radius)
        self.angular_size = float(angular_size)
        self.head_type = head_type
        self.color = normalize_hex_color(color)
        self.line_width = float(line_width)
        self.head_size = int(head_size)

    def _sample_points(self, n_pts: int = 24) -> List[Tuple[float, float]]:
        cx, cy = self.center
        tx, ty = self.tail
        hx, hy = self.head
        t0 = math.atan2(ty - cy, tx - cx)
        t1 = math.atan2(hy - cy, hx - cx)
        is_cw = self.angular_size < 0.0
        sweep = ((t1 - t0) % (2.0 * math.pi)) if is_cw else ((t0 - t1) % (2.0 * math.pi))
        signed = sweep if is_cw else -sweep
        return [
            (cx + self.radius * math.cos(t0 + signed * (k / float(n_pts))), cy + self.radius * math.sin(t0 + signed * (k / float(n_pts))))
            for k in range(n_pts + 1)
        ]

    def bbox(self) -> Tuple[float, float, float, float]:
        pts = self._sample_points(20)
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        return (min(xs) - 3.0, min(ys) - 3.0, max(xs) + 3.0, max(ys) + 3.0)

    def translate(self, dx: float, dy: float) -> None:
        self.tail = (self.tail[0] + dx, self.tail[1] + dy)
        self.head = (self.head[0] + dx, self.head[1] + dy)
        self.center = (self.center[0] + dx, self.center[1] + dy)


class _DividerItem(_CanvasItem):
    def __init__(
        self,
        x0: float,
        y0: float,
        x1: float,
        y1: float,
        *,
        orient: str = "h",
        color: str = "#000000",
        line_width: float = 0.9,
        dashed: bool = False,
        span_canvas: bool = False,
        span_pad: float = 0.0,
        name: Optional[str] = None,
    ) -> None:
        super().__init__("divider", name=name)
        self.x0 = float(x0)
        self.y0 = float(y0)
        self.x1 = float(x1)
        self.y1 = float(y1)
        self.orient = orient
        self.color = normalize_hex_color(color)
        self.line_width = float(line_width)
        self.dashed = bool(dashed)
        self.span_canvas = bool(span_canvas)
        self.span_pad = float(span_pad)

    def bbox(self) -> Tuple[float, float, float, float]:
        return (min(self.x0, self.x1), min(self.y0, self.y1), max(self.x0, self.x1), max(self.y0, self.y1))

    def translate(self, dx: float, dy: float) -> None:
        self.x0 += dx
        self.x1 += dx
        self.y0 += dy
        self.y1 += dy


class ItemHandle:
    """Live reference to a single item placed on a Canvas."""

    def __init__(self, item: _CanvasItem, canvas: "Canvas") -> None:
        self._item = item
        self._canvas = canvas

    @property
    def name(self) -> Optional[str]:
        return self._item.name

    @property
    def bbox(self) -> Tuple[float, float, float, float]:
        return self._item.bbox()

    @property
    def left(self) -> float:
        return self.bbox[0]

    @property
    def top(self) -> float:
        return self.bbox[1]

    @property
    def right(self) -> float:
        return self.bbox[2]

    @property
    def bottom(self) -> float:
        return self.bbox[3]

    @property
    def width(self) -> float:
        b = self.bbox
        return b[2] - b[0]

    @property
    def height(self) -> float:
        b = self.bbox
        return b[3] - b[1]

    @property
    def cx(self) -> float:
        b = self.bbox
        return 0.5 * (b[0] + b[2])

    @property
    def cy(self) -> float:
        b = self.bbox
        return 0.5 * (b[1] + b[3])

    @property
    def ring_cy(self) -> float:
        return self._item.ring_cy()

    def site(self, name: str) -> Tuple[float, float]:
        """Return live canvas (x, y) coordinates of a chemical site on this molecule."""
        if isinstance(self._item, _MolItem):
            return self._item.mol.site(name)
        if isinstance(self._item, _BracketItem) and self._item._wrapped_mol is not None:
            return self._item._wrapped_mol.mol.site(name)
        raise TypeError(f"Item of kind {self._item.kind!r} does not have molecular sites.")

    def _collect_items(self) -> List[_CanvasItem]:
        return [self._item]


class GroupHandle:
    """Live composite bounding box over multiple ItemHandles / GroupHandles."""

    def __init__(self, members: Sequence[Union[ItemHandle, "GroupHandle"]], canvas: "Canvas", name: Optional[str] = None) -> None:
        self._members = list(members)
        self._canvas = canvas
        self.name = name

    def _collect_items(self) -> List[_CanvasItem]:
        seen: set[int] = set()
        out: List[_CanvasItem] = []
        for m in self._members:
            for it in m._collect_items():
                if id(it) not in seen:
                    seen.add(id(it))
                    out.append(it)
        return out

    @property
    def bbox(self) -> Tuple[float, float, float, float]:
        items = self._collect_items()
        if not items:
            return (0.0, 0.0, 0.0, 0.0)
        bbs = [it.bbox() for it in items]
        return (
            min(b[0] for b in bbs),
            min(b[1] for b in bbs),
            max(b[2] for b in bbs),
            max(b[3] for b in bbs),
        )

    @property
    def left(self) -> float:
        return self.bbox[0]

    @property
    def top(self) -> float:
        return self.bbox[1]

    @property
    def right(self) -> float:
        return self.bbox[2]

    @property
    def bottom(self) -> float:
        return self.bbox[3]

    @property
    def width(self) -> float:
        b = self.bbox
        return b[2] - b[0]

    @property
    def height(self) -> float:
        b = self.bbox
        return b[3] - b[1]

    @property
    def cx(self) -> float:
        b = self.bbox
        return 0.5 * (b[0] + b[2])

    @property
    def cy(self) -> float:
        b = self.bbox
        return 0.5 * (b[1] + b[3])

    @property
    def ring_cy(self) -> float:
        mols = [it for it in self._collect_items() if isinstance(it, _MolItem)]
        if mols:
            return sum(m.ring_cy() for m in mols) / float(len(mols))
        return self.cy


HandleLike = Union[ItemHandle, GroupHandle]

_CANVAS_PRESETS: Dict[str, Dict[str, Any]] = {
    "paper": {
        "label_size": 14.0,
        "caption_size": 11.5,
        "frame_width_pt": None,
        "frame_height_pt": None,
        "white_frame": True,
        "center_in_frame": True,
    },
    "thesis_a4": {
        "label_size": 14.0,
        "caption_size": 11.5,
        "frame_width_pt": 1300.0,
        "frame_height_pt": None,
        "white_frame": True,
        "center_in_frame": True,
    },
    "slide_16_9": {
        "label_size": 14.0,
        "caption_size": 17.0,
        "frame_width_pt": 1056.0,
        "frame_height_pt": 594.0,
        "white_frame": True,
        "center_in_frame": False,
    },
}

_CANVAS_PRESET_ALIASES: Dict[str, str] = {
    "default": "paper",
    "journal": "paper",
    "manuscript": "paper",
    "a4": "thesis_a4",
    "thesis": "thesis_a4",
    "slide": "slide_16_9",
    "ppt": "slide_16_9",
    "ppt_16_9": "slide_16_9",
    "16_9": "slide_16_9",
}


def _resolve_canvas_preset(preset: str) -> Tuple[str, Dict[str, Any]]:
    key = str(preset or "paper").strip().lower().replace("-", "_")
    canon = _CANVAS_PRESET_ALIASES.get(key, key)
    cfg = _CANVAS_PRESETS.get(canon)
    if cfg is None:
        raise ValueError(
            f"Unknown Canvas preset {preset!r}; expected one of {sorted(_CANVAS_PRESETS.keys())}."
        )
    return canon, cfg


class Canvas:
    """Live ChemDraw page supporting orthogonal relative placement, brackets, arrows, dividers, and export."""

    def __init__(
        self,
        *,
        preset: str = "paper",
        bond_length: float = 25.2,
        label_size: Optional[float] = None,
        caption_size: Optional[float] = None,
        line_width: float = 1.59,
        bold_width: float = 3.66,
        bond_spacing: float = 16.0,
        hash_spacing: float = 5.05,
        margin_width: float = 2.01,
        frame_width_pt: Optional[float] = None,
        frame_height_pt: Optional[float] = None,
        white_frame: Optional[bool] = None,
        center_in_frame: Optional[bool] = None,
    ) -> None:
        canon_preset, cfg = _resolve_canvas_preset(preset)
        self.preset: str = canon_preset
        self.bond_length = float(bond_length)
        self.label_size = float(cfg["label_size"] if label_size is None else label_size)
        self.caption_size = float(cfg["caption_size"] if caption_size is None else caption_size)
        self.line_width = float(line_width)
        self.bold_width = float(bold_width)
        self.bond_spacing = float(bond_spacing)
        self.hash_spacing = float(hash_spacing)
        self.margin_width = float(margin_width)
        self.frame_width_pt: Optional[float] = (
            float(frame_width_pt)
            if frame_width_pt is not None
            else (float(cfg["frame_width_pt"]) if cfg["frame_width_pt"] is not None else None)
        )
        self.frame_height_pt: Optional[float] = (
            float(frame_height_pt)
            if frame_height_pt is not None
            else (float(cfg["frame_height_pt"]) if cfg["frame_height_pt"] is not None else None)
        )
        self.white_frame: bool = bool(cfg["white_frame"] if white_frame is None else white_frame)
        self.center_in_frame: bool = bool(cfg["center_in_frame"] if center_in_frame is None else center_in_frame)
        self._items: List[_CanvasItem] = []
        self._named: Dict[str, HandleLike] = {}

    def _default_text_size(self) -> float:
        if self.preset == "slide_16_9" or abs(self.caption_size - 11.5) > 1e-6:
            return self.caption_size
        return 11.0

    @classmethod
    def for_slide(
        cls,
        section_title: str = "",
        *,
        title: str = "",
        subtitle: str = "",
        accent_color: str = "#004080",
        subtitle_color: str = "#094AB4",
    ) -> "Canvas":
        """Create a 16:9 presentation Canvas (1056x594 pt) with optional title, subtitle, and section banner."""
        cv = cls(preset="slide_16_9")
        y_cur = 36.0
        title_s = str(title or "").strip()
        subtitle_s = str(subtitle or "").strip()
        section_s = str(section_title or "").strip()

        if title_s:
            cv.text(
                title_s,
                at=(528.0, y_cur),
                size=23.0,
                italic=True,
                color="#000000",
                just="Center",
                name="slide_title",
            )
            y_cur += 28.0

        if subtitle_s:
            cv.text(
                subtitle_s,
                at=(528.0, y_cur),
                size=14.5,
                italic=True,
                color=subtitle_color,
                just="Center",
                name="slide_subtitle",
            )
            y_cur += 30.0

        if section_s:
            sec_txt = section_s if section_s.startswith("\u25a0") else f"\u25a0 {section_s}"
            y_sec = y_cur + (4.0 if (title_s and not subtitle_s) else 0.0)
            cv.text(
                sec_txt,
                at=(36.0, y_sec),
                size=17.5,
                bold=True,
                color=accent_color,
                just="Left",
                name="slide_section",
            )

        return cv

    def get(self, name: str) -> HandleLike:
        return self._named[name]

    def _register_handle(self, handle: HandleLike, name: Optional[str]) -> HandleLike:
        if name:
            self._named[name] = handle
        return handle

    # ------------------------------------------------------------------
    # 1. Molecule Placement
    # ------------------------------------------------------------------

    def place(
        self,
        mol: Mol,
        *,
        name: Optional[str] = None,
        x: Optional[float] = None,
        y: Optional[float] = None,
        right_of: Optional[HandleLike] = None,
        left_of: Optional[HandleLike] = None,
        below: Optional[HandleLike] = None,
        above: Optional[HandleLike] = None,
        align_ring_y: Optional[Union[HandleLike, float, int]] = None,
        align_y: Optional[Union[HandleLike, float, int]] = None,
        align_left: Optional[Union[HandleLike, float, int]] = None,
        align_right: Optional[Union[HandleLike, float, int]] = None,
        align_cx: Optional[Union[HandleLike, float, int]] = None,
        gap: float = 24.0,
    ) -> ItemHandle:
        """Place a clone of `mol` onto the canvas using exact visual edges or `ring_cy` alignment."""
        m = mol.clone()
        x0, y0, x1, y1 = m.visual_bbox()
        cur_cx = 0.5 * (x0 + x1)
        cur_cy = 0.5 * (y0 + y1)
        cur_rcy = m.ring_cy

        # Horizontal target
        dx = 0.0
        if right_of is not None:
            dx = (right_of.right + float(gap)) - x0
        elif left_of is not None:
            dx = (left_of.left - float(gap)) - x1
        elif align_left is not None:
            tgt = align_left.left if _is_handle(align_left) else float(align_left)
            dx = tgt - x0
        elif align_right is not None:
            tgt = align_right.right if _is_handle(align_right) else float(align_right)
            dx = tgt - x1
        elif align_cx is not None:
            tgt = align_cx.cx if _is_handle(align_cx) else float(align_cx)
            dx = tgt - cur_cx
        elif x is not None:
            dx = float(x) - x0
        else:
            dx = -x0

        # Vertical target
        dy = 0.0
        if align_ring_y is not None:
            tgt_y = align_ring_y.ring_cy if _is_handle(align_ring_y) else float(align_ring_y)
            dy = tgt_y - cur_rcy
        elif align_y is not None:
            tgt_y = align_y.cy if _is_handle(align_y) else float(align_y)
            dy = tgt_y - cur_cy
        elif below is not None:
            dy = (below.bottom + float(gap)) - y0
        elif above is not None:
            dy = (above.top - float(gap)) - y1
        elif y is not None:
            dy = float(y) - cur_rcy
        elif right_of is not None and align_ring_y is None and align_y is None:
            dy = right_of.ring_cy - cur_rcy
        elif left_of is not None and align_ring_y is None and align_y is None:
            dy = left_of.ring_cy - cur_rcy
        else:
            dy = -cur_rcy

        m._translate(dx, dy)
        item = _MolItem(m, name=name)
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    # ------------------------------------------------------------------
    # 2. Live Arrange Tools (Move, Align, Distribute, Group)
    # ------------------------------------------------------------------

    def move(self, handle: HandleLike, dx: float = 0.0, dy: float = 0.0) -> HandleLike:
        for it in handle._collect_items():
            it.translate(float(dx), float(dy))
        return handle

    def align(self, handles: Sequence[HandleLike], mode: str = "ring_y") -> None:
        if len(handles) < 2:
            return
        m = str(mode or "ring_y").strip().lower().replace("-", "_")
        ref = handles[0]
        for h in handles[1:]:
            if m in ("ring_y", "ring_cy", "ring_center_y"):
                self.move(h, dy=ref.ring_cy - h.ring_cy)
            elif m == "left":
                self.move(h, dx=ref.left - h.left)
            elif m == "right":
                self.move(h, dx=ref.right - h.right)
            elif m in ("cx", "center_x"):
                self.move(h, dx=ref.cx - h.cx)
            elif m == "top":
                self.move(h, dy=ref.top - h.top)
            elif m == "bottom":
                self.move(h, dy=ref.bottom - h.bottom)
            elif m in ("cy", "center_y"):
                self.move(h, dy=ref.cy - h.cy)
            else:
                raise ValueError(f"Unknown align mode {mode!r}.")

    def distribute(self, handles: Sequence[HandleLike], axis: str = "x") -> None:
        if len(handles) < 3:
            return
        ax = str(axis or "x").strip().lower()
        if ax in ("x", "h", "horizontal"):
            ordered = sorted(handles, key=lambda h: h.left)
            span_total = ordered[-1].left - ordered[0].right
            mid_widths = sum(h.width for h in ordered[1:-1])
            gap = (span_total - mid_widths) / float(len(ordered) - 1)
            cursor = ordered[0].right + gap
            for h in ordered[1:-1]:
                self.move(h, dx=cursor - h.left)
                cursor += h.width + gap
        elif ax in ("y", "v", "vertical"):
            ordered = sorted(handles, key=lambda h: h.top)
            span_total = ordered[-1].top - ordered[0].bottom
            mid_heights = sum(h.height for h in ordered[1:-1])
            gap = (span_total - mid_heights) / float(len(ordered) - 1)
            cursor = ordered[0].bottom + gap
            for h in ordered[1:-1]:
                self.move(h, dy=cursor - h.top)
                cursor += h.height + gap
        else:
            raise ValueError(f"Unknown distribute axis {axis!r}.")

    def group(self, items: Sequence[HandleLike], *, name: Optional[str] = None) -> GroupHandle:
        gh = GroupHandle(items, self, name=name)
        self._register_handle(gh, name)
        return gh

    # ------------------------------------------------------------------
    # 3. Brackets
    # ------------------------------------------------------------------

    def bracket(
        self,
        target: Union[HandleLike, Sequence[HandleLike]],
        *,
        charge: str = "",
        pad_x: float = 12.0,
        pad_y: float = 12.0,
        pad_left: Optional[float] = None,
        pad_right: Optional[float] = None,
        pad_top: Optional[float] = None,
        pad_bottom: Optional[float] = None,
        lip: float = 7.0,
        color: str = "black",
        line_width: float = 1.4,
        name: Optional[str] = None,
    ) -> ItemHandle:
        """Draw crisp square brackets `[ ... ]` around one or more handles, returning outer bracket handle."""
        targets = [target] if _is_handle(target) else list(target)
        if not targets:
            raise ValueError("bracket() requires at least one target handle.")
        bbs = [t.bbox for t in targets]
        tx0 = min(b[0] for b in bbs)
        ty0 = min(b[1] for b in bbs)
        tx1 = max(b[2] for b in bbs)
        ty1 = max(b[3] for b in bbs)

        pl = float(pad_left if pad_left is not None else pad_x)
        pr = float(pad_right if pad_right is not None else pad_x)
        pt = float(pad_top if pad_top is not None else pad_y)
        pb = float(pad_bottom if pad_bottom is not None else pad_y)

        wrapped_mol: Optional[_MolItem] = None
        if len(targets) == 1 and isinstance(targets[0], ItemHandle) and isinstance(targets[0]._item, _MolItem):
            wrapped_mol = targets[0]._item
            rcy = wrapped_mol.ring_cy()
        else:
            rcy = sum(t.ring_cy for t in targets) / float(len(targets))

        item = _BracketItem(
            tx0 - pl,
            ty0 - pt,
            tx1 + pr,
            ty1 + pb,
            lip=lip,
            color=color,
            line_width=line_width,
            charge=charge,
            ring_cy_val=rcy,
            wrapped_mol=wrapped_mol,
            name=name,
        )
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    # ------------------------------------------------------------------
    # 4. Reaction Arrows (Solid, Dashed, No-Go, Equilibrium, Retro, Parallel-2, Fork)
    # ------------------------------------------------------------------

    def _build_arrow_label_items(
        self,
        text: Optional[str],
        *,
        mx: float,
        my: float,
        side: str,  # "above" | "below"
        is_diagonal: bool,
        slope_dy: float,
        dx_span: float,
        default_color: str,
        label_size: float,
        line_gap: float,
        label_dx: float,
        label_dy: float,
    ) -> List[_TextItem]:
        if not text or not str(text).strip():
            return []
        spans_all = parse_workbench_text(
            str(text),
            default_color=default_color,
            default_size=label_size,
        )
        raw_lines = split_rich_lines(spans_all)
        lines = [ln for ln in raw_lines if ln]
        if not lines:
            return []

        out: List[_TextItem] = []
        n = len(lines)
        if is_diagonal:
            # Offset cleanly outside the diagonal shaft so text never intersects the arrow line
            shift_x = -max(16.0, min(28.0, 0.18 * abs(dx_span))) + label_dx
            if side == "above":
                base_bottom = my - 15.0 + label_dy
                for i, ln in enumerate(lines):
                    ly = base_bottom - (n - 1 - i) * line_gap
                    out.append(_TextItem(ln, mx + shift_x, ly, just="Center", size=label_size))
            else:
                base_top = my + 18.0 + label_dy
                for i, ln in enumerate(lines):
                    ly = base_top + i * line_gap
                    out.append(_TextItem(ln, mx + shift_x, ly, just="Center", size=label_size))
        else:
            if side == "above":
                base_bottom = my - 10.5 + label_dy
                for i, ln in enumerate(lines):
                    ly = base_bottom - (n - 1 - i) * line_gap
                    out.append(_TextItem(ln, mx + label_dx, ly, just="Center", size=label_size))
            else:
                base_top = my + 16.5 + label_dy
                for i, ln in enumerate(lines):
                    ly = base_top + i * line_gap
                    out.append(_TextItem(ln, mx + label_dx, ly, just="Center", size=label_size))
        return out

    def arrow(
        self,
        src: Union[HandleLike, Tuple[float, float]],
        dst: Union[HandleLike, Tuple[float, float]],
        *,
        above: Optional[str] = None,
        below: Optional[str] = None,
        style: str = "solid",
        paths: Optional[Sequence[Dict[str, Any]]] = None,
        color: str = "black",
        gap: float = 16.0,
        dy_src: float = 0.0,
        dy_dst: float = 0.0,
        label_size: Optional[float] = None,
        label_dx: float = 0.0,
        label_dy_above: float = 0.0,
        label_dy_below: float = 0.0,
        line_width: float = 1.4,
        head_size: int = 850,
        line_gap: Optional[float] = None,
        parallel_sep: float = 13.5,
        name: Optional[str] = None,
    ) -> ItemHandle:
        """Draw a reaction arrow snapped cleanly between two handles or coordinate points."""
        label_size = float(self._default_text_size() if label_size is None else label_size)
        line_gap = float(line_gap) if line_gap is not None else (14.5 if label_size <= 12.0 else round(label_size * 1.32, 1))
        if _is_handle(src) and _is_handle(dst):
            if dst.left >= src.right - 2.0:
                x1, x2 = src.right + float(gap), dst.left - float(gap)
                y1, y2 = src.ring_cy + float(dy_src), dst.ring_cy + float(dy_dst)
            elif src.left >= dst.right - 2.0:
                x1, x2 = src.left - float(gap), dst.right + float(gap)
                y1, y2 = src.ring_cy + float(dy_src), dst.ring_cy + float(dy_dst)
            elif dst.top >= src.bottom - 2.0:
                x1, y1 = src.cx, src.bottom + float(gap)
                x2, y2 = dst.cx, dst.top - float(gap)
            else:
                x1, y1 = src.cx, src.top - float(gap)
                x2, y2 = dst.cx, dst.bottom + float(gap)
        elif _is_handle(src):
            x2, y2 = float(dst[0]), float(dst[1])
            x1 = (src.right + float(gap)) if x2 >= src.cx else (src.left - float(gap))
            y1 = src.ring_cy + float(dy_src)
        elif _is_handle(dst):
            x1, y1 = float(src[0]), float(src[1])
            x2 = (dst.left - float(gap)) if x1 <= dst.cx else (dst.right + float(gap))
            y2 = dst.ring_cy + float(dy_dst)
        else:
            x1, y1 = float(src[0]), float(src[1])
            x2, y2 = float(dst[0]), float(dst[1])

        st = str(style or "solid").strip().lower().replace("-", "_")
        col_hex = normalize_hex_color(color)
        shafts: List[Dict[str, Any]] = []
        labels: List[_TextItem] = []
        cross_lines: List[Tuple[float, float, float, float, str, float]] = []

        if st == "parallel_2" or (paths is not None and len(paths) >= 2):
            p_list = list(paths or [{"above": above}, {"below": below}])
            ymid = 0.5 * (y1 + y2)
            y_top = ymid - float(parallel_sep)
            y_bot = ymid + float(parallel_sep)
            mx = 0.5 * (x1 + x2)

            p0 = p_list[0] if len(p_list) > 0 else {}
            p1 = p_list[1] if len(p_list) > 1 else {}
            c0 = normalize_hex_color(p0.get("color", col_hex))
            c1 = normalize_hex_color(p1.get("color", col_hex))
            s0 = str(p0.get("style", "solid")).strip().lower()
            s1 = str(p1.get("style", "solid")).strip().lower()
            sz0 = float(p0.get("label_size", label_size))
            sz1 = float(p1.get("label_size", label_size))

            shafts.append(
                {
                    "tail": (x1, y_top),
                    "head": (x2, y_top),
                    "head_type": "Full",
                    "tail_type": "",
                    "arrow_style": "Solid",
                    "line_type": "Dashed" if s0 == "dashed" else "",
                    "color": c0,
                    "line_width": line_width,
                    "head_size": head_size,
                }
            )
            shafts.append(
                {
                    "tail": (x1, y_bot),
                    "head": (x2, y_bot),
                    "head_type": "Full",
                    "tail_type": "",
                    "arrow_style": "Solid",
                    "line_type": "Dashed" if s1 == "dashed" else "",
                    "color": c1,
                    "line_width": line_width,
                    "head_size": head_size,
                }
            )
            top_txt = p0.get("above") or p0.get("text")
            bot_txt = p1.get("below") or p1.get("text")
            labels.extend(
                self._build_arrow_label_items(
                    top_txt,
                    mx=mx,
                    my=y_top,
                    side="above",
                    is_diagonal=False,
                    slope_dy=0.0,
                    dx_span=x2 - x1,
                    default_color=c0,
                    label_size=sz0,
                    line_gap=line_gap,
                    label_dx=label_dx,
                    label_dy=label_dy_above,
                )
            )
            labels.extend(
                self._build_arrow_label_items(
                    bot_txt,
                    mx=mx,
                    my=y_bot,
                    side="below",
                    is_diagonal=False,
                    slope_dy=0.0,
                    dx_span=x2 - x1,
                    default_color=c1,
                    label_size=sz1,
                    line_gap=line_gap,
                    label_dx=label_dx,
                    label_dy=label_dy_below,
                )
            )
        elif st in ("eq", "equilibrium", "eq_right", "eq_left"):
            dx_a, dy_a = x2 - x1, y2 - y1
            L = math.hypot(dx_a, dy_a) or 1.0
            ux, uy = dx_a / L, dy_a / L
            nx, ny = uy, -ux
            sep = 1.9
            trim = 0.22 * L
            if st == "eq_right":
                t1, h1 = (x1 + nx * sep, y1 + ny * sep), (x2 + nx * sep, y2 + ny * sep)
                t2, h2 = (x2 - ux * trim - nx * sep, y2 - uy * trim - ny * sep), (x1 + ux * trim - nx * sep, y1 + uy * trim - ny * sep)
            elif st == "eq_left":
                t1, h1 = (x1 + ux * trim + nx * sep, y1 + uy * trim + ny * sep), (x2 - ux * trim + nx * sep, y2 - uy * trim + ny * sep)
                t2, h2 = (x2 - nx * sep, y2 - ny * sep), (x1 - nx * sep, y1 - ny * sep)
            else:
                t1, h1 = (x1 + nx * sep, y1 + ny * sep), (x2 + nx * sep, y2 + ny * sep)
                t2, h2 = (x2 - nx * sep, y2 - ny * sep), (x1 - nx * sep, y1 - ny * sep)
            for t_pt, h_pt in ((t1, h1), (t2, h2)):
                shafts.append(
                    {
                        "tail": t_pt,
                        "head": h_pt,
                        "head_type": "HalfLeft",
                        "tail_type": "",
                        "arrow_style": "Solid",
                        "line_type": "",
                        "color": col_hex,
                        "line_width": line_width,
                        "head_size": head_size,
                    }
                )
        elif st in ("retro", "retrosynthetic"):
            shafts.append(
                {
                    "tail": (x1, y1),
                    "head": (x2, y2),
                    "head_type": "Full",
                    "tail_type": "",
                    "arrow_style": "Angle",
                    "line_type": "",
                    "shaft_spacing": 260,
                    "color": col_hex,
                    "line_width": line_width,
                    "head_size": head_size,
                }
            )
        else:
            shafts.append(
                {
                    "tail": (x1, y1),
                    "head": (x2, y2),
                    "head_type": "Full",
                    "tail_type": "",
                    "arrow_style": "Solid",
                    "line_type": "Dashed" if st == "dashed" else "",
                    "color": col_hex,
                    "line_width": line_width,
                    "head_size": head_size,
                }
            )
            if st in ("no_go", "nogo", "crossed", "fail"):
                mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
                d = 6.5
                cross_lines.append((mx - d, my - d, mx + d, my + d, col_hex, max(1.5, line_width)))
                cross_lines.append((mx - d, my + d, mx + d, my - d, col_hex, max(1.5, line_width)))

        if st != "parallel_2" and not (paths is not None and len(paths) >= 2):
            mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
            is_diag = abs(y2 - y1) > 12.0 and abs(x2 - x1) > 12.0
            nogo_extra = 4.5 if cross_lines else 0.0
            labels.extend(
                self._build_arrow_label_items(
                    above,
                    mx=mx,
                    my=my,
                    side="above",
                    is_diagonal=is_diag,
                    slope_dy=y2 - y1,
                    dx_span=x2 - x1,
                    default_color=col_hex,
                    label_size=label_size,
                    line_gap=line_gap,
                    label_dx=label_dx,
                    label_dy=label_dy_above - nogo_extra,
                )
            )
            labels.extend(
                self._build_arrow_label_items(
                    below,
                    mx=mx,
                    my=my,
                    side="below",
                    is_diagonal=is_diag,
                    slope_dy=y2 - y1,
                    dx_span=x2 - x1,
                    default_color=col_hex,
                    label_size=label_size,
                    line_gap=line_gap,
                    label_dx=label_dx,
                    label_dy=label_dy_below + nogo_extra,
                )
            )

        item = _ArrowItem(shafts, labels, cross_lines=cross_lines, name=name)
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    def step(
        self,
        src: HandleLike,
        next_mol: Mol,
        *,
        name: Optional[str] = None,
        above: Optional[str] = None,
        below: Optional[str] = None,
        style: str = "solid",
        paths: Optional[Sequence[Dict[str, Any]]] = None,
        color: str = "black",
        bracket: bool = False,
        bracket_charge: str = "",
        pad_x: float = 12.0,
        pad_top: Optional[float] = None,
        pad_bottom: Optional[float] = None,
        min_arrow: float = 82.0,
        gap: float = 18.0,
        label_size: Optional[float] = None,
        parallel_sep: float = 13.5,
    ) -> ItemHandle:
        """Auto-measure arrow condition text, place `next_mol` aligned on `src.ring_cy`, optionally bracket, and draw arrow."""
        label_size = float(self._default_text_size() if label_size is None else label_size)
        text_w = 0.0
        for raw_txt, sz in ((above, label_size), (below, label_size)):
            if raw_txt and str(raw_txt).strip():
                w_t, _ = measure_rich_spans(
                    parse_workbench_text(str(raw_txt), default_size=float(sz)),
                    default_size=float(sz),
                )
                text_w = max(text_w, w_t)
        if paths:
            for p_entry in paths:
                if not isinstance(p_entry, dict):
                    continue
                p_sz = float(p_entry.get("label_size", label_size))
                for pk in ("above", "below", "text"):
                    ptxt = p_entry.get(pk)
                    if ptxt and str(ptxt).strip():
                        w_t, _ = measure_rich_spans(
                            parse_workbench_text(str(ptxt), default_size=p_sz),
                            default_size=p_sz,
                        )
                        text_w = max(text_w, w_t)

        arrow_len = max(float(min_arrow), text_w + 32.0)
        place_gap = arrow_len + 2.0 * float(gap) + (float(pad_x) if bracket else 0.0)
        mol_h = self.place(
            next_mol,
            name=None if bracket else name,
            right_of=src,
            gap=place_gap,
            align_ring_y=src,
        )
        dst_h: ItemHandle = mol_h
        if bracket:
            dst_h = self.bracket(
                mol_h,
                charge=bracket_charge,
                pad_x=pad_x,
                pad_top=pad_top,
                pad_bottom=pad_bottom,
                name=name,
            )
        self.arrow(
            src,
            dst_h,
            above=above,
            below=below,
            style=style,
            paths=paths,
            color=color,
            gap=gap,
            label_size=label_size,
            parallel_sep=parallel_sep,
        )
        return dst_h

    # ------------------------------------------------------------------
    # 5. Curved Electron-Pushing Arrows (Full & Fishhook)
    # ------------------------------------------------------------------

    def curved_arrow(
        self,
        src_pt: Tuple[float, float],
        dst_pt: Tuple[float, float],
        *,
        style: str = "full",
        bend: float = 24.0,
        color: str = "black",
        line_width: float = 1.35,
        head_size: int = 800,
        name: Optional[str] = None,
    ) -> ItemHandle:
        """Draw a circular curved arrow ('full' 2e- or 'fishhook' 1e-) from src_pt to dst_pt."""
        x1, y1 = float(src_pt[0]), float(src_pt[1])
        x2, y2 = float(dst_pt[0]), float(dst_pt[1])
        dx, dy = x2 - x1, y2 - y1
        L = math.hypot(dx, dy)
        if L < 1e-4:
            raise ValueError("curved_arrow endpoints must be distinct.")
        mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
        # Screen-left normal (points UP on a rightward chord)
        nx, ny = dy / L, -dx / L
        h = max(2.0, abs(float(bend)))
        sgn = 1.0 if float(bend) >= 0.0 else -1.0
        R = (L * L) / (8.0 * h) + 0.5 * h
        d = R - h
        cx = mx - sgn * d * nx
        cy = my - sgn * d * ny

        t0 = math.atan2(y1 - cy, x1 - cx)
        t1 = math.atan2(y2 - cy, x2 - cx)
        # Positive bend (screen-left bulge) sweeps clockwise on screen -> negative AngularSize in CDXML/VectorDoc
        if sgn >= 0.0:
            sweep_deg = math.degrees((t1 - t0) % (2.0 * math.pi))
            ang_deg = -sweep_deg
        else:
            sweep_deg = math.degrees((t0 - t1) % (2.0 * math.pi))
            ang_deg = sweep_deg

        st = str(style or "full").strip().lower()
        if st in ("fishhook", "half", "1e"):
            htype = "HalfLeft" if ang_deg < 0.0 else "HalfRight"
        elif st in ("fishhook_left", "half_left", "halfleft"):
            htype = "HalfLeft"
        elif st in ("fishhook_right", "half_right", "halfright"):
            htype = "HalfRight"
        else:
            htype = "Full"

        item = _CurvedArrowItem(
            tail=(x1, y1),
            head=(x2, y2),
            center=(cx, cy),
            radius=R,
            angular_size=ang_deg,
            head_type=htype,
            color=color,
            line_width=line_width,
            head_size=head_size,
            name=name,
        )
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    # ------------------------------------------------------------------
    # 6. Rich Chemistry Text & Captions
    # ------------------------------------------------------------------

    def text(
        self,
        content: str,
        *,
        at: Optional[Tuple[float, float]] = None,
        below: Optional[HandleLike] = None,
        above: Optional[HandleLike] = None,
        between: Optional[Tuple[HandleLike, HandleLike]] = None,
        right_of: Optional[HandleLike] = None,
        left_of: Optional[HandleLike] = None,
        align_left: Optional[Union[HandleLike, float, int]] = None,
        align_right: Optional[Union[HandleLike, float, int]] = None,
        align_cx: Optional[Union[HandleLike, float, int]] = None,
        align_y: Optional[Union[HandleLike, float, int]] = None,
        align_ring_y: Optional[Union[HandleLike, float, int]] = None,
        gap: float = 14.0,
        size: Optional[float] = None,
        bold: bool = False,
        italic: bool = False,
        color: str = "black",
        just: Optional[str] = None,
        line_height: Optional[float] = None,
        dx: float = 0.0,
        dy: float = 0.0,
        name: Optional[str] = None,
    ) -> ItemHandle:
        """Place formatted chemistry rich text using relative handles or explicit coordinates."""
        size = float(self._default_text_size() if size is None else size)
        spans = parse_workbench_text(
            content,
            default_color=color,
            default_bold=bold,
            default_italic=italic,
            default_size=float(size),
        )
        lines = split_rich_lines(spans)
        n_lines = max(1, len(lines))
        lh_ratio = (float(line_height) / float(size)) if (line_height is not None and size > 0.1) else 1.28
        line_step = lh_ratio * float(size)

        # Infer smart default justification when omitted
        if just is not None:
            eff_just = str(just).strip().capitalize()
        elif right_of is not None or align_left is not None:
            eff_just = "Left"
        elif left_of is not None or align_right is not None:
            eff_just = "Right"
        else:
            eff_just = "Center"

        # Compute anchor (x, y) where y is baseline of first line
        if at is not None:
            tx, ty = float(at[0]), float(at[1])
        else:
            # Horizontal
            if between is not None:
                h1, h2 = between
                tx = 0.5 * (h1.right + h2.left)
            elif right_of is not None:
                tx = right_of.right + float(gap)
            elif left_of is not None:
                tx = left_of.left - float(gap)
            elif align_left is not None:
                tx = align_left.left if _is_handle(align_left) else float(align_left)
            elif align_right is not None:
                tx = align_right.right if _is_handle(align_right) else float(align_right)
            elif align_cx is not None:
                tx = align_cx.cx if _is_handle(align_cx) else float(align_cx)
            elif below is not None:
                tx = below.cx
            elif above is not None:
                tx = above.cx
            else:
                tx = 0.0

            # Vertical (baseline of first line)
            if below is not None:
                ty = below.bottom + float(gap) + 0.74 * float(size)
            elif above is not None:
                ty = above.top - float(gap) - 0.20 * float(size) - (n_lines - 1) * line_step
            elif align_ring_y is not None:
                rcy = align_ring_y.ring_cy if _is_handle(align_ring_y) else float(align_ring_y)
                ty = rcy + 0.35 * float(size) - 0.5 * (n_lines - 1) * line_step
            elif align_y is not None:
                cy_v = align_y.cy if _is_handle(align_y) else float(align_y)
                ty = cy_v + 0.35 * float(size) - 0.5 * (n_lines - 1) * line_step
            elif between is not None:
                rcy = 0.5 * (between[0].ring_cy + between[1].ring_cy)
                ty = rcy + 0.35 * float(size) - 0.5 * (n_lines - 1) * line_step
            elif right_of is not None:
                ty = right_of.ring_cy + 0.35 * float(size) - 0.5 * (n_lines - 1) * line_step
            elif left_of is not None:
                ty = left_of.ring_cy + 0.35 * float(size) - 0.5 * (n_lines - 1) * line_step
            else:
                ty = 0.0

        item = _TextItem(
            spans,
            tx + float(dx),
            ty + float(dy),
            just=eff_just,
            size=float(size),
            line_height=line_height,
            name=name,
        )
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    # ------------------------------------------------------------------
    # 7. Hairline Panel Dividers
    # ------------------------------------------------------------------

    def divider(
        self,
        *,
        between: Optional[Tuple[HandleLike, HandleLike]] = None,
        orient: str = "h",
        x: Optional[float] = None,
        y: Optional[float] = None,
        x0: Optional[float] = None,
        x1: Optional[float] = None,
        y0: Optional[float] = None,
        y1: Optional[float] = None,
        pad: float = 0.0,
        span: Optional[str] = None,
        color: str = "black",
        line_width: float = 0.9,
        dashed: bool = False,
        name: Optional[str] = None,
    ) -> ItemHandle:
        """Draw a horizontal or vertical hairline divider between panels or at explicit coordinates."""
        ori = str(orient or "h").strip().lower()
        span_canvas = str(span or "").strip().lower() in ("canvas", "full", "page")

        if ori.startswith("h"):
            if between is not None:
                g1, g2 = between
                yy = float(y) if y is not None else 0.5 * (g1.bottom + g2.top)
                lx0 = float(x0) if x0 is not None else (min(g1.left, g2.left) - float(pad))
                lx1 = float(x1) if x1 is not None else (max(g1.right, g2.right) + float(pad))
            else:
                yy = float(y if y is not None else (y0 if y0 is not None else 0.0))
                lx0 = float(x0 if x0 is not None else 0.0)
                lx1 = float(x1 if x1 is not None else 100.0)
            ly0, ly1 = yy, yy
        else:
            if between is not None:
                g1, g2 = between
                xx = float(x) if x is not None else 0.5 * (g1.right + g2.left)
                ly0 = float(y0) if y0 is not None else (min(g1.top, g2.top) - float(pad))
                ly1 = float(y1) if y1 is not None else (max(g1.bottom, g2.bottom) + float(pad))
            else:
                xx = float(x if x is not None else (x0 if x0 is not None else 0.0))
                ly0 = float(y0 if y0 is not None else 0.0)
                ly1 = float(y1 if y1 is not None else 100.0)
            lx0, lx1 = xx, xx

        item = _DividerItem(
            lx0,
            ly0,
            lx1,
            ly1,
            orient="h" if ori.startswith("h") else "v",
            color=color,
            line_width=line_width,
            dashed=dashed,
            span_canvas=span_canvas,
            span_pad=float(pad),
            name=name,
        )
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    # ------------------------------------------------------------------
    # 8. Pure DTD-Valid CDXML Assembly + Native CDX / PNG / SVG Export
    # ------------------------------------------------------------------

    def _build_cdxml(
        self,
        *,
        margin_pt: float = 24.0,
        frame_width_pt: Optional[float] = None,
        frame_height_pt: Optional[float] = None,
        white_frame: Optional[bool] = None,
        center_in_frame: Optional[bool] = None,
    ) -> Tuple[str, float, float, Dict[str, Any]]:
        """Serialize entire Canvas into strict DTD-valid CDXML with optional fixed-width pure-white frame."""
        eff_frame_w: Optional[float] = (
            float(frame_width_pt)
            if frame_width_pt is not None
            else self.frame_width_pt
        )
        if eff_frame_w is not None and eff_frame_w <= 0.0:
            eff_frame_w = None

        eff_frame_h: Optional[float] = (
            float(frame_height_pt)
            if frame_height_pt is not None
            else self.frame_height_pt
        )
        if eff_frame_h is not None and eff_frame_h <= 0.0:
            eff_frame_h = None

        eff_white_frame: bool = self.white_frame if white_frame is None else bool(white_frame)
        eff_center: bool = self.center_in_frame if center_in_frame is None else bool(center_in_frame)

        # Compute true visual ink bounds excluding span_canvas dividers first
        non_span = [it for it in self._items if not (isinstance(it, _DividerItem) and it.span_canvas)]
        if non_span:
            bbs = [it.bbox() for it in non_span]
            min_x = min(b[0] for b in bbs)
            min_y = min(b[1] for b in bbs)
            max_x = max(b[2] for b in bbs)
            max_y = max(b[3] for b in bbs)
        else:
            min_x, min_y, max_x, max_y = (0.0, 0.0, 100.0, 100.0)

        # Stretch any span="canvas" horizontal/vertical dividers across full content bounds
        for it in self._items:
            if isinstance(it, _DividerItem) and it.span_canvas:
                if it.orient == "h":
                    it.x0 = min_x - it.span_pad
                    it.x1 = max_x + it.span_pad
                    min_y = min(min_y, it.y0)
                    max_y = max(max_y, it.y1)
                else:
                    it.y0 = min_y - it.span_pad
                    it.y1 = max_y + it.span_pad
                    min_x = min(min_x, it.x0)
                    max_x = max(max_x, it.x1)

        ink_w = max(0.0, max_x - min_x)
        ink_h = max(0.0, max_y - min_y)
        frame_overflow_warning: Optional[str] = None

        if eff_frame_w is not None:
            if ink_w > eff_frame_w:
                frame_overflow_warning = (
                    f"Content width ({ink_w:.1f} pt) exceeds frame_width_pt ({eff_frame_w:.1f} pt) "
                    f"by {ink_w - eff_frame_w:.1f} pt."
                )
                dx = float(margin_pt) - min_x
                page_w = max(eff_frame_w, ink_w + 2.0 * float(margin_pt))
            else:
                page_w = eff_frame_w
                if eff_center:
                    dx = 0.5 * (eff_frame_w - ink_w) - min_x
                else:
                    if min_x < 0.0:
                        dx = min(float(margin_pt), max(0.0, 0.5 * (eff_frame_w - ink_w))) - min_x
                    elif max_x > eff_frame_w:
                        dx = eff_frame_w - max_x - min(float(margin_pt), max(0.0, 0.5 * (eff_frame_w - ink_w)))
                    else:
                        dx = 0.0

            if eff_frame_h is not None:
                if eff_center:
                    if ink_h + 2.0 * float(margin_pt) <= eff_frame_h:
                        dy = 0.5 * (eff_frame_h - ink_h) - min_y
                        page_h = eff_frame_h
                    else:
                        dy = float(margin_pt) - min_y
                        page_h = ink_h + 2.0 * float(margin_pt)
                else:
                    dy = (float(margin_pt) - min_y) if min_y < 0.0 else 0.0
                    page_h = max(eff_frame_h, max_y + dy + float(margin_pt))
            else:
                dy = float(margin_pt) - min_y
                page_h = max(60.0, ink_h + 2.0 * float(margin_pt))
        else:
            dx = float(margin_pt) - min_x
            dy = float(margin_pt) - min_y
            page_w = max(80.0, ink_w + 2.0 * float(margin_pt))
            page_h = max(60.0, ink_h + 2.0 * float(margin_pt))
            if eff_frame_h is not None:
                page_h = max(eff_frame_h, page_h)

        color_table = ColorTable()
        id_ctr = [100]
        z_ctr = [1]

        def alloc_id() -> str:
            v = id_ctr[0]
            id_ctr[0] += 1
            return str(v)

        def alloc_z() -> str:
            v = z_ctr[0]
            z_ctr[0] += 1
            return str(v)

        page_bg: List[ET.Element] = []
        page_mid: List[ET.Element] = []
        page_fg: List[ET.Element] = []

        # Pure-white unfilled invisible outer frame locking exact ChemDraw OLE / Word / PPT width
        if eff_frame_w is not None and eff_white_frame:
            page_bg.append(
                ET.Element(
                    "graphic",
                    {
                        "id": alloc_id(),
                        "Z": alloc_z(),
                        "GraphicType": "Rectangle",
                        "FillType": "None",
                        "LineType": "Solid",
                        "BoundingBox": f"0.00 0.00 {page_w:.2f} {page_h:.2f}",
                        "color": "2",
                        "LineWidth": "0.60",
                    },
                )
            )

        def emit_text_elem(ti: _TextItem) -> ET.Element:
            attrs: Dict[str, str] = {
                "id": alloc_id(),
                "Z": alloc_z(),
                "p": f"{ti.x + dx:.2f} {ti.y + dy:.2f}",
                "Justification": ti.just,
                "CaptionJustification": ti.just,
                "LabelJustification": ti.just,
            }
            if ti.line_height is not None:
                attrs["LineHeight"] = f"{ti.line_height:.1f}"
            elif any("\n" in sp.text for sp in ti.spans):
                attrs["LineHeight"] = "auto"
            t_el = ET.Element("t", attrs)
            spans_to_s_elements(t_el, ti.spans, color_table, default_size=ti.size)
            return t_el

        def emit_line_elem(
            x1: float,
            y1: float,
            x2: float,
            y2: float,
            *,
            color_hex: str,
            line_width: float,
            dashed: bool = False,
        ) -> ET.Element:
            cidx = color_table.register(color_hex)
            attrs: Dict[str, str] = {
                "id": alloc_id(),
                "Z": alloc_z(),
                "GraphicType": "Line",
                "BoundingBox": f"{x1 + dx:.2f} {y1 + dy:.2f} {x2 + dx:.2f} {y2 + dy:.2f}",
                "color": str(cidx),
                "LineWidth": f"{line_width:.2f}",
            }
            if dashed:
                attrs["LineType"] = "Dashed"
            return ET.Element("graphic", attrs)

        for it in self._items:
            if isinstance(it, _DividerItem):
                page_bg.append(
                    emit_line_elem(
                        it.x0,
                        it.y0,
                        it.x1,
                        it.y1,
                        color_hex=it.color,
                        line_width=it.line_width,
                        dashed=it.dashed,
                    )
                )
            elif isinstance(it, _MolItem):
                bgs, frag, fgs = it.mol.to_xml_elements(alloc_id, alloc_z, color_table, dx=dx, dy=dy)
                page_bg.extend(bgs)
                page_mid.append(frag)
                page_fg.extend(fgs)
            elif isinstance(it, _BracketItem):
                x0, y0, x1, y1, lip = it.x0, it.y0, it.x1, it.y1, it.lip
                for seg in (
                    (x0, y0, x0, y1),
                    (x0, y0, x0 + lip, y0),
                    (x0, y1, x0 + lip, y1),
                    (x1, y0, x1, y1),
                    (x1, y0, x1 - lip, y0),
                    (x1, y1, x1 - lip, y1),
                ):
                    page_mid.append(
                        emit_line_elem(
                            seg[0], seg[1], seg[2], seg[3], color_hex=it.color, line_width=it.line_width
                        )
                    )
                if it.charge:
                    ch_spans = parse_workbench_text(
                        it.charge,
                        default_color=it.color,
                        default_size=it.charge_size,
                    )
                    ch_ti = _TextItem(ch_spans, x1 + 4.0, y0 + 5.0, just="Left", size=it.charge_size)
                    page_fg.append(emit_text_elem(ch_ti))
            elif isinstance(it, _ArrowItem):
                for sh in it.shafts:
                    cidx = color_table.register(sh["color"])
                    tx, ty = sh["tail"]
                    hx, hy = sh["head"]
                    a_attr: Dict[str, str] = {
                        "id": alloc_id(),
                        "Z": alloc_z(),
                        "Tail3D": f"{tx + dx:.2f} {ty + dy:.2f} 0",
                        "Head3D": f"{hx + dx:.2f} {hy + dy:.2f} 0",
                        "ArrowheadHead": sh["head_type"],
                        "ArrowheadType": sh["arrow_style"],
                        "HeadSize": str(int(sh.get("head_size", 850))),
                        "HeadCenterSize": "750",
                        "HeadWidth": "300",
                        "LineWidth": f"{float(sh.get('line_width', 1.4)):.2f}",
                        "color": str(cidx),
                    }
                    if sh.get("tail_type"):
                        a_attr["ArrowheadTail"] = sh["tail_type"]
                    if sh.get("line_type"):
                        a_attr["LineType"] = sh["line_type"]
                    if sh.get("shaft_spacing"):
                        a_attr["ArrowShaftSpacing"] = str(int(sh["shaft_spacing"]))
                    page_mid.append(ET.Element("arrow", a_attr))
                for cx1, cy1, cx2, cy2, c_hex, c_lw in it.cross_lines:
                    page_mid.append(
                        emit_line_elem(cx1, cy1, cx2, cy2, color_hex=c_hex, line_width=c_lw)
                    )
                for lb in it.labels:
                    page_fg.append(emit_text_elem(lb))
            elif isinstance(it, _CurvedArrowItem):
                cidx = color_table.register(it.color)
                tx, ty = it.tail
                hx, hy = it.head
                cx, cy = it.center
                r = it.radius
                a_attr = {
                    "id": alloc_id(),
                    "Z": alloc_z(),
                    "Tail3D": f"{tx + dx:.2f} {ty + dy:.2f} 0",
                    "Head3D": f"{hx + dx:.2f} {hy + dy:.2f} 0",
                    "Center3D": f"{cx + dx:.2f} {cy + dy:.2f} 0",
                    "MajorAxisEnd3D": f"{cx + dx + r:.2f} {cy + dy:.2f} 0",
                    "MinorAxisEnd3D": f"{cx + dx:.2f} {cy + dy + r:.2f} 0",
                    "AngularSize": f"{it.angular_size:.2f}",
                    "ArrowheadHead": it.head_type,
                    "ArrowheadType": "Solid",
                    "HeadSize": str(it.head_size),
                    "LineWidth": f"{it.line_width:.2f}",
                    "color": str(cidx),
                }
                page_mid.append(ET.Element("arrow", a_attr))
            elif isinstance(it, _TextItem):
                page_fg.append(emit_text_elem(it))

        root = ET.Element(
            "CDXML",
            {
                "CreationProgram": "chemsmith",
                "BondLength": f"{self.bond_length:.2f}",
                "LabelFont": "3",
                "LabelSize": f"{self.label_size:.1f}",
                "LabelFace": "96",
                "CaptionFont": "3",
                "CaptionSize": f"{self.caption_size:.1f}",
                "LineWidth": f"{self.line_width:.2f}",
                "BoldWidth": f"{self.bold_width:.2f}",
                "BondSpacing": f"{self.bond_spacing:g}",
                "HashSpacing": f"{self.hash_spacing:.2f}",
                "MarginWidth": f"{self.margin_width:.2f}",
                "ChainAngle": "120",
                "color": "3",
                "bgcolor": "2",
                "BoundingBox": f"0.00 0.00 {page_w:.2f} {page_h:.2f}",
            },
        )
        root.append(color_table.to_xml_element())

        ft = ET.SubElement(root, "fonttable")
        ET.SubElement(ft, "font", {"id": "3", "charset": "iso-8859-1", "name": "Arial"})
        ET.SubElement(ft, "font", {"id": "7", "charset": "x-mac-roman", "name": "Symbol"})

        page = ET.SubElement(
            root,
            "page",
            {
                "id": alloc_id(),
                "BoundingBox": f"0.00 0.00 {page_w:.2f} {page_h:.2f}",
                "Width": f"{page_w:.2f}",
                "Height": f"{page_h:.2f}",
                "HeaderPosition": "36",
                "FooterPosition": "36",
                "DrawingSpace": "pages",
            },
        )
        for el in page_bg:
            page.append(el)
        for el in page_mid:
            page.append(el)
        for el in page_fg:
            page.append(el)

        xml_body = ET.tostring(root, encoding="unicode")
        full_xml = _CDXML_HEADER + xml_body + "\n"
        # Guarantee strict XML well-formedness
        ET.fromstring(full_xml)
        meta: Dict[str, Any] = {
            "frame_width_pt": round(eff_frame_w, 2) if eff_frame_w is not None else None,
            "frame_height_pt": (
                round(eff_frame_h, 2)
                if eff_frame_h is not None
                else (round(page_h, 2) if eff_frame_w is not None else None)
            ),
            "white_frame": eff_white_frame,
            "center_in_frame": eff_center,
            "ink_width_pt": round(ink_w, 2),
            "ink_height_pt": round(ink_h, 2),
            "frame_overflow_warning": frame_overflow_warning,
        }
        return full_xml, page_w, page_h, meta

    def to_cdxml_text(
        self,
        *,
        margin_pt: float = 24.0,
        frame_width_pt: Optional[float] = None,
        frame_height_pt: Optional[float] = None,
        white_frame: Optional[bool] = None,
        center_in_frame: Optional[bool] = None,
    ) -> Tuple[str, float, float]:
        """Serialize entire Canvas into strict DTD-valid CDXML with zero clipping."""
        full_xml, page_w, page_h, _ = self._build_cdxml(
            margin_pt=margin_pt,
            frame_width_pt=frame_width_pt,
            frame_height_pt=frame_height_pt,
            white_frame=white_frame,
            center_in_frame=center_in_frame,
        )
        return full_xml, page_w, page_h

    def save(
        self,
        out_cdxml: Union[str, Path],
        *,
        emit_cdx: bool = True,
        emit_png: bool = True,
        emit_svg: bool = False,
        width_px: int = 2400,
        margin_pt: float = 24.0,
        margin_px: int = 42,
        frame_width_pt: Optional[float] = None,
        frame_height_pt: Optional[float] = None,
        white_frame: Optional[bool] = None,
        center_in_frame: Optional[bool] = None,
    ) -> Dict[str, Any]:
        """Export CDXML + native binary CDX + crisp PNG (and optional SVG) with optional fixed-width white frame."""
        dst = Path(out_cdxml)
        if dst.suffix.lower() != ".cdxml":
            dst = dst.with_suffix(".cdxml")
        dst.parent.mkdir(parents=True, exist_ok=True)

        xml_text, page_w, page_h, meta = self._build_cdxml(
            margin_pt=margin_pt,
            frame_width_pt=frame_width_pt,
            frame_height_pt=frame_height_pt,
            white_frame=white_frame,
            center_in_frame=center_in_frame,
        )
        dst.write_text(xml_text, encoding="utf-8")

        cdx_path: Optional[str] = None
        if emit_cdx:
            cdx_dst = cdxml_to_cdx(dst)
            cdx_path = str(cdx_dst)

        png_path: Optional[str] = None
        svg_path: Optional[str] = None
        warnings: List[str] = []
        if meta["frame_overflow_warning"]:
            warnings.append(str(meta["frame_overflow_warning"]))

        locked_frame = bool(meta["frame_width_pt"] is not None and meta["white_frame"])
        if emit_png or emit_svg:
            if locked_frame:
                vdoc = cdxml_to_vector_doc(dst, pad=0.0)
                if emit_svg:
                    svg_path = str(render_svg(vdoc, dst.with_suffix(".svg")))
                if emit_png:
                    try:
                        frame_vr = next(
                            (
                                it
                                for it in vdoc.items
                                if isinstance(it, VRect)
                                and it.fill is None
                                and (it.stroke or "").upper() == "#FFFFFF"
                                and abs((it.x2 - it.x1) - page_w) < 1.0
                                and abs((it.y2 - it.y1) - page_h) < 1.0
                            ),
                            None,
                        )
                        target_w_px = int(width_px) if (width_px is not None and int(width_px) > 0) else (960 if page_w < 360 else 1800)
                        render_w_px = (
                            int(round(target_w_px * (vdoc.width / max(1.0, page_w))))
                            if frame_vr is not None
                            else target_w_px
                        )
                        png_out = render_png(
                            vdoc,
                            dst.with_suffix(".png"),
                            width_px=render_w_px,
                            pad_px=0,
                        )
                        png_path = str(png_out)
                        try:
                            from PIL import Image

                            im = Image.open(png_path).convert("RGB")
                            if frame_vr is not None and vdoc.width > 0 and vdoc.height > 0:
                                sx_p = im.width / float(vdoc.width)
                                sy_p = im.height / float(vdoc.height)
                                cx0 = max(0, int(round(frame_vr.x1 * sx_p)))
                                cy0 = max(0, int(round(frame_vr.y1 * sy_p)))
                                cx1 = min(im.width, int(round(frame_vr.x2 * sx_p)))
                                cy1 = min(im.height, int(round(frame_vr.y2 * sy_p)))
                                if cx1 > cx0 and cy1 > cy0:
                                    im = im.crop((cx0, cy0, cx1, cy1))
                            exp_h_px = max(1, int(round(target_w_px * (page_h / max(1.0, page_w)))))
                            if im.width != target_w_px or abs(im.height - exp_h_px) > 1:
                                im = im.resize((target_w_px, exp_h_px), Image.Resampling.LANCZOS)
                            im.save(png_path, dpi=(300, 300))
                        except Exception as exc:
                            warnings.append(f"PNG frame finalize skipped: {exc}")
                    except ImportError as exc:
                        warnings.append(str(exc))
            else:
                prev = render_preview(
                    dst,
                    emit_svg=emit_svg,
                    emit_png=emit_png,
                    width_px=width_px,
                )
                svg_path = prev.get("svg")
                png_path = prev.get("png")
                warnings.extend(prev.get("warnings") or [])

                # Tight auto-crop with clean uniform white margin_px
                if emit_png and png_path and Path(png_path).is_file() and margin_px >= 0:
                    try:
                        from PIL import Image, ImageChops

                        im = Image.open(png_path).convert("RGB")
                        bg = Image.new("RGB", im.size, (255, 255, 255))
                        bb = ImageChops.difference(im, bg).getbbox()
                        if bb:
                            cropped = im.crop(bb)
                            pad = int(margin_px)
                            out_im = Image.new(
                                "RGB",
                                (cropped.width + 2 * pad, cropped.height + 2 * pad),
                                (255, 255, 255),
                            )
                            out_im.paste(cropped, (pad, pad))
                            out_im.save(png_path, dpi=(300, 300))
                    except Exception as exc:
                        warnings.append(f"PNG auto-crop skipped: {exc}")

        out: Dict[str, Any] = {
            "ok": True,
            "cdxml": str(dst),
            "cdx": cdx_path,
            "png": png_path,
            "svg": svg_path,
            "width_pt": round(page_w, 2),
            "height_pt": round(page_h, 2),
            "frame_width_pt": meta["frame_width_pt"],
            "frame_height_pt": meta["frame_height_pt"],
            "ink_width_pt": meta["ink_width_pt"],
            "frame_overflow_warning": meta["frame_overflow_warning"],
        }
        if warnings:
            out["warnings"] = warnings
        return out


__all__ = [
    "Canvas",
    "ItemHandle",
    "GroupHandle",
]
