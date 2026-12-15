"""Live ChemDraw Canvas (Canvas, ItemHandle, GroupHandle) for ChemSmith Workbench."""

from __future__ import annotations

import copy
import difflib
import json
import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple, Union

from ..canvas.vector_doc import VRect, cdxml_to_vector_doc
from ..gates.geometry_gate import run_geometry_gate
from ..io.normalizer import cdxml_to_cdx
from ..render.png_renderer import render_png
from ..render.preview import render_preview
from ..render.svg_renderer import render_svg
from .mol import Mol
from .rich import (
    PALETTE,
    ColorTable,
    FontTable,
    RichSpan,
    has_cjk,
    measure_rich_bbox,
    measure_rich_spans,
    normalize_font_name,
    normalize_hex_color,
    parse_workbench_text,
    split_rich_lines,
    spans_to_s_elements,
)

SCHEMA_VERSION = "0.5.1"

_CDXML_HEADER = (
    '<?xml version="1.0" encoding="UTF-8" ?>\n'
    '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >\n'
)


def _is_handle(obj: Any) -> bool:
    return isinstance(obj, (ItemHandle, GroupHandle))


class _CanvasItem:
    """Base internal drawable item hosted on a Canvas."""

    def __init__(
        self,
        kind: str,
        name: Optional[str] = None,
        *,
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> None:
        self.kind = kind
        self.name = name
        self.item_id: str = str(item_id or name or "")
        self.semantic_role: Optional[str] = str(semantic_role).strip() if semantic_role else None
        self.tags: List[str] = [str(t).strip() for t in (tags or ()) if str(t).strip()]

    def bbox(self) -> Tuple[float, float, float, float]:
        raise NotImplementedError

    def ring_cy(self) -> float:
        _, y0, _, y1 = self.bbox()
        return 0.5 * (y0 + y1)

    def translate(self, dx: float, dy: float) -> None:
        raise NotImplementedError


class _MolItem(_CanvasItem):
    def __init__(
        self,
        mol: Mol,
        name: Optional[str] = None,
        *,
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> None:
        super().__init__("mol", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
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
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
        raw_content: Optional[str] = None,
        default_color: str = "#000000",
        default_bold: bool = False,
        default_italic: bool = False,
        explicit_size: bool = False,
        font_family: Optional[str] = None,
    ) -> None:
        super().__init__("text", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
        self.spans = spans
        self.x = float(x)
        self.y = float(y)
        self.just = str(just or "Center").strip().capitalize()
        self.size = float(size)
        self.line_height = float(line_height) if line_height is not None else None
        self.raw_content: Optional[str] = raw_content
        self.default_color: str = normalize_hex_color(default_color)
        self.default_bold: bool = bool(default_bold)
        self.default_italic: bool = bool(default_italic)
        self.explicit_size: bool = bool(explicit_size)
        self.font_family: Optional[str] = normalize_font_name(font_family)

    def plain_text(self) -> str:
        return "".join(sp.text for sp in self.spans)

    def dominant_color(self) -> str:
        if self.spans:
            return normalize_hex_color(self.spans[0].color)
        return self.default_color

    def recolor(self, color: str) -> None:
        col_hex = normalize_hex_color(color)
        self.default_color = col_hex
        self.spans = [sp.with_color(col_hex) for sp in self.spans]

    def set_size(self, new_size: float) -> None:
        sz = float(new_size)
        self.size = sz
        self.explicit_size = True
        self.spans = [sp.with_size(sz) for sp in self.spans]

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

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.item_id,
            "type": "text",
            "name": self.name,
            "semantic_role": self.semantic_role,
            "tags": list(self.tags),
            "x": float(self.x),
            "y": float(self.y),
            "just": self.just,
            "size": float(self.size),
            "explicit_size": bool(self.explicit_size),
            "line_height": float(self.line_height) if self.line_height is not None else None,
            "raw_content": self.raw_content,
            "plain_text": self.plain_text(),
            "color": self.dominant_color(),
            "bold": bool(self.default_bold),
            "italic": bool(self.default_italic),
            "font_family": self.font_family,
            "spans": [sp.to_dict() for sp in self.spans],
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "_TextItem":
        spans = [RichSpan.from_dict(sp) for sp in (data.get("spans") or [])]
        return cls(
            spans=spans,
            x=float(data["x"]),
            y=float(data["y"]),
            just=str(data.get("just", "Center")),
            size=float(data.get("size", 11.0)),
            line_height=float(data["line_height"]) if data.get("line_height") is not None else None,
            name=data.get("name"),
            item_id=data.get("id"),
            semantic_role=data.get("semantic_role"),
            tags=data.get("tags"),
            raw_content=data.get("raw_content"),
            default_color=str(data.get("color", "#000000")),
            default_bold=bool(data.get("bold", False)),
            default_italic=bool(data.get("italic", False)),
            explicit_size=bool(data.get("explicit_size", True)),
            font_family=data.get("font_family"),
        )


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
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> None:
        super().__init__("bracket", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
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


def _make_badge_specs(
    badge: Any,
    *,
    default_t: float = 0.5,
    default_style: str = "circle",
    default_fill: str = "#111827",
    default_color: str = "#FFFFFF",
    default_border: Optional[str] = None,
    default_size: float = 9.5,
    default_offset: float = 0.0,
    point_fn: Callable[[float], Tuple[float, float]],
    normal_fn: Callable[[float], Tuple[float, float]],
) -> List[Dict[str, Any]]:
    """Build normalized path-mounted badge dicts (circle or pill) positioned along an arrow or arc."""
    if badge is None:
        return []
    raw_list: List[Dict[str, Any]] = []
    if isinstance(badge, str):
        if badge.strip():
            raw_list.append({"text": badge.strip()})
    elif isinstance(badge, dict):
        raw_list.append(dict(badge))
    elif isinstance(badge, (list, tuple)):
        for b_el in badge:
            if isinstance(b_el, str) and b_el.strip():
                raw_list.append({"text": b_el.strip()})
            elif isinstance(b_el, dict):
                raw_list.append(dict(b_el))
    out: List[Dict[str, Any]] = []
    for bd in raw_list:
        txt = str(bd.get("text") or bd.get("label") or "").strip()
        if not txt:
            continue
        t_val = float(bd.get("t", default_t))
        st_b = str(bd.get("style", default_style) or "circle").strip().lower()
        if st_b in ("capsule", "rounded", "rect"):
            st_b = "pill"
        elif st_b not in ("circle", "pill"):
            st_b = "circle"
        fill_b = normalize_hex_color(str(bd.get("fill", default_fill)))
        col_b = normalize_hex_color(str(bd.get("color", default_color)))
        bdr_raw = bd.get("border", default_border)
        bdr_b = normalize_hex_color(str(bdr_raw)) if bdr_raw else None
        sz_b = float(bd.get("size", default_size))
        bold_b = bool(bd.get("bold", True))
        off_b = float(bd.get("offset", default_offset))
        px, py = point_fn(t_val)
        nx, ny = normal_fn(t_val)
        bx, by = px + nx * off_b, py + ny * off_b
        sp_b = parse_workbench_text(txt, default_color=col_b, default_bold=bold_b, default_size=sz_b, auto_chem=True)
        tw, th = measure_rich_spans(sp_b, default_size=sz_b)
        if st_b == "pill":
            rx = float(bd["rx"]) if bd.get("rx") is not None else max(11.0, 0.5 * tw + 6.0)
            ry = float(bd["ry"]) if bd.get("ry") is not None else max(7.5, 0.5 * th + 2.8)
        else:
            r_c = float(bd["radius"]) if bd.get("radius") is not None else max(7.6, 0.5 * max(tw, th) + 3.2)
            rx, ry = r_c, r_c
        out.append(
            {
                "x": float(bx),
                "y": float(by),
                "rx": float(rx),
                "ry": float(ry),
                "style": st_b,
                "fill": fill_b,
                "color": col_b,
                "border": bdr_b,
                "line_width": float(bd.get("line_width", 1.0)),
                "text": txt,
                "size": sz_b,
                "bold": bold_b,
            }
        )
    return out


class _ArrowItem(_CanvasItem):
    """One or more arrow shafts (solid/dashed/no_go/eq/retro/parallel_2/wavy) plus optional label texts and badges."""

    def __init__(
        self,
        shafts: List[Dict[str, Any]],
        labels: List[_TextItem],
        cross_lines: Optional[List[Tuple[float, float, float, float, str, float]]] = None,
        badges: Optional[List[Dict[str, Any]]] = None,
        name: Optional[str] = None,
        *,
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = "reaction_arrow",
        tags: Optional[Sequence[str]] = None,
        style: str = "solid",
        color: str = "#000000",
        label_size: float = 11.0,
        explicit_label_size: bool = False,
        line_width: float = 1.4,
        head_size: int = 850,
        line_gap: float = 14.5,
        parallel_sep: float = 13.5,
        above_text: Optional[str] = None,
        below_text: Optional[str] = None,
        paths: Optional[List[Dict[str, Any]]] = None,
        src_id: Optional[str] = None,
        dst_id: Optional[str] = None,
        label_dx: float = 0.0,
        label_dy_above: float = 0.0,
        label_dy_below: float = 0.0,
    ) -> None:
        super().__init__("arrow", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
        self.shafts = shafts
        self.labels = labels
        self.cross_lines = list(cross_lines or [])
        self.badges: List[Dict[str, Any]] = [dict(b) for b in (badges or [])]
        self.style = str(style or "solid")
        self.color = normalize_hex_color(color)
        self.label_size = float(label_size)
        self.explicit_label_size = bool(explicit_label_size)
        self.line_width = float(line_width)
        self.head_size = int(head_size)
        self.line_gap = float(line_gap)
        self.parallel_sep = float(parallel_sep)
        self.above_text = above_text
        self.below_text = below_text
        self.paths = copy.deepcopy(paths) if paths is not None else None
        self.src_id = src_id
        self.dst_id = dst_id
        self.label_dx = float(label_dx)
        self.label_dy_above = float(label_dy_above)
        self.label_dy_below = float(label_dy_below)

    def combined_label_text(self) -> str:
        parts = [lb.plain_text().strip() for lb in self.labels if lb.plain_text().strip()]
        return "\n".join(parts)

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
        for bd in self.badges:
            xs.extend([float(bd["x"]) - float(bd["rx"]), float(bd["x"]) + float(bd["rx"])])
            ys.extend([float(bd["y"]) - float(bd["ry"]), float(bd["y"]) + float(bd["ry"])])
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
        for bd in self.badges:
            bd["x"] = float(bd["x"]) + dx
            bd["y"] = float(bd["y"]) + dy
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
        tail_type: str = "",
        dashed: bool = False,
        labels: Optional[List[_TextItem]] = None,
        badges: Optional[List[Dict[str, Any]]] = None,
        color: str = "#000000",
        line_width: float = 1.35,
        head_size: int = 800,
        name: Optional[str] = None,
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = "curved_arrow",
        tags: Optional[Sequence[str]] = None,
    ) -> None:
        super().__init__("curved_arrow", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
        self.tail = tail
        self.head = head
        self.center = center
        self.radius = float(radius)
        self.angular_size = float(angular_size)
        self.head_type = head_type
        self.tail_type = str(tail_type or "")
        self.dashed = bool(dashed)
        self.labels: List[_TextItem] = list(labels or [])
        self.badges: List[Dict[str, Any]] = [dict(b) for b in (badges or [])]
        self.color = normalize_hex_color(color)
        self.line_width = float(line_width)
        self.head_size = int(head_size)

    def _arc_angles(self) -> Tuple[float, float]:
        """Return (t0_rad, signed_sweep_rad) matching ChemDraw/VectorDoc exact screen y-down convention."""
        cx, cy = self.center
        tx, ty = self.tail
        hx, hy = self.head
        t0 = math.atan2(ty - cy, tx - cx)
        t1 = math.atan2(hy - cy, hx - cx)
        want_signed = math.radians(-self.angular_size)
        d_pos = (t1 - t0) % (2.0 * math.pi)
        d_neg = d_pos - 2.0 * math.pi
        dt = d_pos if abs(d_pos - want_signed) <= abs(d_neg - want_signed) else d_neg
        return t0, dt

    def point(self, t: float) -> Tuple[float, float]:
        """Exact point along the circular arc at parameter t in [0, 1] (0=tail, 1=head)."""
        tf = float(t)
        cx, cy = self.center
        t0, dt = self._arc_angles()
        a = t0 + tf * dt
        return (cx + self.radius * math.cos(a), cy + self.radius * math.sin(a))

    def tangent(self, t: float) -> Tuple[float, float]:
        """Unit forward tangent vector (dx, dy) along the arc at parameter t in [0, 1]."""
        tf = float(t)
        t0, dt = self._arc_angles()
        a = t0 + tf * dt
        if dt >= 0.0:
            return (-math.sin(a), math.cos(a))
        return (math.sin(a), -math.cos(a))

    def normal(self, t: float) -> Tuple[float, float]:
        """Unit outward normal vector (pointing radially away from circle center) at parameter t."""
        tf = float(t)
        t0, dt = self._arc_angles()
        a = t0 + tf * dt
        return (math.cos(a), math.sin(a))

    def offset_point(self, t: float, dist: float = 14.0, *, side: str = "outside") -> Tuple[float, float]:
        """Point offset by `dist` pt along the arc's outward (or inward) normal at parameter t."""
        px, py = self.point(t)
        nx, ny = self.normal(t)
        sgn = -1.0 if str(side or "outside").strip().lower() in ("inside", "in", "inner") else 1.0
        return (px + sgn * float(dist) * nx, py + sgn * float(dist) * ny)

    def _sample_points(self, n_pts: int = 24) -> List[Tuple[float, float]]:
        return [self.point(k / float(n_pts)) for k in range(n_pts + 1)]

    def bbox(self) -> Tuple[float, float, float, float]:
        pts = self._sample_points(24)
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        x0, y0, x1, y1 = min(xs) - 3.0, min(ys) - 3.0, max(xs) + 3.0, max(ys) + 3.0
        for bd in self.badges:
            x0 = min(x0, float(bd["x"]) - float(bd["rx"]))
            y0 = min(y0, float(bd["y"]) - float(bd["ry"]))
            x1 = max(x1, float(bd["x"]) + float(bd["rx"]))
            y1 = max(y1, float(bd["y"]) + float(bd["ry"]))
        for lb in self.labels:
            bx0, by0, bx1, by1 = lb.bbox()
            x0, y0 = min(x0, bx0), min(y0, by0)
            x1, y1 = max(x1, bx1), max(y1, by1)
        return (x0, y0, x1, y1)

    def translate(self, dx: float, dy: float) -> None:
        self.tail = (self.tail[0] + dx, self.tail[1] + dy)
        self.head = (self.head[0] + dx, self.head[1] + dy)
        self.center = (self.center[0] + dx, self.center[1] + dy)
        for bd in self.badges:
            bd["x"] = float(bd["x"]) + dx
            bd["y"] = float(bd["y"]) + dy
        for lb in self.labels:
            lb.translate(dx, dy)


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
        label_text: Optional[str] = None,
        label_pos: str = "center",
        label_color: Optional[str] = None,
        label_size: float = 11.0,
        label_bold: bool = True,
        label_pad: float = 5.0,
        pill: bool = False,
        pill_fill: Optional[str] = None,
        pill_border: Optional[str] = None,
        font_family: Optional[str] = None,
        name: Optional[str] = None,
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = "divider",
        tags: Optional[Sequence[str]] = None,
    ) -> None:
        super().__init__("divider", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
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
        self.label_text: Optional[str] = str(label_text).strip() if label_text and str(label_text).strip() else None
        self.label_pos: str = str(label_pos or "center").strip().lower()
        self.label_color: str = normalize_hex_color(label_color) if label_color else self.color
        self.label_size: float = float(label_size)
        self.label_bold: bool = bool(label_bold)
        self.label_pad: float = float(label_pad)
        self.pill: bool = bool(pill)
        self.pill_fill: Optional[str] = normalize_hex_color(pill_fill) if pill_fill else ("#F1F5F9" if self.pill else None)
        self.pill_border: Optional[str] = normalize_hex_color(pill_border) if pill_border else (self.color if self.pill else None)
        self.font_family: Optional[str] = normalize_font_name(font_family)

    def _compute_label_layout(self) -> Optional[Dict[str, Any]]:
        if not self.label_text or self.orient != "h":
            return None
        spans = parse_workbench_text(
            self.label_text,
            default_color=self.label_color,
            default_bold=self.label_bold,
            default_size=self.label_size,
            default_font=self.font_family,
            auto_chem=True,
        )
        tw, th = measure_rich_spans(spans, default_size=self.label_size)
        if not has_cjk(self.label_text):
            tw *= 0.92
        lx0, lx1 = min(self.x0, self.x1), max(self.x0, self.x1)
        ym = 0.5 * (self.y0 + self.y1)
        pad_x = self.label_pad + (4.0 if self.pill else 0.0)
        if self.label_pos in ("left", "start"):
            lead = min(22.0, max(10.0, 0.06 * (lx1 - lx0)))
            cx = lx0 + lead + pad_x + 0.5 * tw
        elif self.label_pos in ("right", "end"):
            trail = min(22.0, max(10.0, 0.06 * (lx1 - lx0)))
            cx = lx1 - trail - pad_x - 0.5 * tw
        else:
            cx = 0.5 * (lx0 + lx1)
        gap_l = cx - 0.5 * tw - pad_x
        gap_r = cx + 0.5 * tw + pad_x
        pill_box = None
        if self.pill:
            ph = max(th + 5.0, self.label_size * 1.48)
            pw = tw + 14.0
            pill_box = (cx - 0.5 * pw, ym - 0.5 * ph, cx + 0.5 * pw, ym + 0.5 * ph)
            gap_l = pill_box[0] - 4.0
            gap_r = pill_box[2] + 4.0
        ti = _TextItem(
            spans,
            cx,
            ym + 0.34 * self.label_size,
            just="Center",
            size=self.label_size,
            raw_content=self.label_text,
            default_color=self.label_color,
            default_bold=self.label_bold,
            font_family=self.font_family,
        )
        segs: List[Tuple[float, float, float, float]] = []
        if gap_l > lx0 + 4.0:
            segs.append((lx0, ym, gap_l, ym))
        if lx1 > gap_r + 4.0:
            segs.append((gap_r, ym, lx1, ym))
        return {"text_item": ti, "pill_box": pill_box, "segments": segs}

    def bbox(self) -> Tuple[float, float, float, float]:
        x0, y0, x1, y1 = min(self.x0, self.x1), min(self.y0, self.y1), max(self.x0, self.x1), max(self.y0, self.y1)
        lay = self._compute_label_layout()
        if lay is not None:
            tb = lay["text_item"].bbox()
            x0, y0, x1, y1 = min(x0, tb[0]), min(y0, tb[1]), max(x1, tb[2]), max(y1, tb[3])
            if lay["pill_box"] is not None:
                pb = lay["pill_box"]
                x0, y0, x1, y1 = min(x0, pb[0]), min(y0, pb[1]), max(x1, pb[2]), max(y1, pb[3])
        return (x0, y0, x1, y1)

    def translate(self, dx: float, dy: float) -> None:
        self.x0 += dx
        self.x1 += dx
        self.y0 += dy
        self.y1 += dy


class _ImageItem(_CanvasItem):
    """External raster/3D/chart asset slot (ORTEP crystal, DFT surface, spectrum, photo) laid out on Canvas."""

    def __init__(
        self,
        path: str,
        x0: float,
        y0: float,
        x1: float,
        y1: float,
        *,
        clip: str = "none",
        corner_radius: float = 8.0,
        border: Optional[str] = None,
        border_width: float = 1.0,
        opacity: float = 1.0,
        layer: str = "foreground",
        caption_item: Optional[_TextItem] = None,
        symbol_item: Optional[_TextItem] = None,
        name: Optional[str] = None,
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = "image",
        tags: Optional[Sequence[str]] = None,
    ) -> None:
        super().__init__("image", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
        self.path = str(path)
        self.x0 = float(min(x0, x1))
        self.y0 = float(min(y0, y1))
        self.x1 = float(max(x0, x1))
        self.y1 = float(max(y0, y1))
        cm = str(clip or "none").strip().lower()
        self.clip = cm if cm in ("none", "rounded", "circle") else "none"
        self.corner_radius = float(corner_radius)
        self.border: Optional[str] = normalize_hex_color(border) if border else None
        self.border_width = float(border_width) if self.border else 0.0
        self.opacity = max(0.0, min(1.0, float(opacity)))
        norm_l = str(layer or "foreground").strip().lower()
        self.layer = "background" if norm_l in ("bg", "back", "background") else "foreground"
        self.caption_item = caption_item
        self.symbol_item = symbol_item

    def bbox(self) -> Tuple[float, float, float, float]:
        x0, y0, x1, y1 = self.x0, self.y0, self.x1, self.y1
        for sub in (self.caption_item, self.symbol_item):
            if sub is not None:
                sb = sub.bbox()
                x0, y0, x1, y1 = min(x0, sb[0]), min(y0, sb[1]), max(x1, sb[2]), max(y1, sb[3])
        return (x0, y0, x1, y1)

    def translate(self, dx: float, dy: float) -> None:
        self.x0 += dx
        self.x1 += dx
        self.y0 += dy
        self.y1 += dy
        if self.caption_item is not None:
            self.caption_item.translate(dx, dy)
        if self.symbol_item is not None:
            self.symbol_item.translate(dx, dy)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.item_id,
            "type": "image",
            "name": self.name,
            "semantic_role": self.semantic_role,
            "tags": list(self.tags),
            "path": self.path,
            "x0": round(float(self.x0), 4),
            "y0": round(float(self.y0), 4),
            "x1": round(float(self.x1), 4),
            "y1": round(float(self.y1), 4),
            "clip": self.clip,
            "corner_radius": float(self.corner_radius),
            "border": self.border,
            "border_width": float(self.border_width),
            "opacity": float(self.opacity),
            "layer": self.layer,
            "caption": self.caption_item.to_dict() if self.caption_item is not None else None,
            "symbol": self.symbol_item.to_dict() if self.symbol_item is not None else None,
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any], *, item_id: Optional[str] = None) -> "_ImageItem":
        cap_d = data.get("caption")
        sym_d = data.get("symbol")
        return cls(
            path=str(data.get("path", "")),
            x0=float(data["x0"]),
            y0=float(data["y0"]),
            x1=float(data["x1"]),
            y1=float(data["y1"]),
            clip=str(data.get("clip", "none")),
            corner_radius=float(data.get("corner_radius", 8.0)),
            border=data.get("border"),
            border_width=float(data.get("border_width", 1.0)),
            opacity=float(data.get("opacity", 1.0)),
            layer=str(data.get("layer", "foreground")),
            caption_item=_TextItem.from_dict(cap_d) if isinstance(cap_d, dict) else None,
            symbol_item=_TextItem.from_dict(sym_d) if isinstance(sym_d, dict) else None,
            name=data.get("name"),
            item_id=item_id or data.get("id"),
            semantic_role=data.get("semantic_role") or "image",
            tags=data.get("tags"),
        )


class _BoxItem(_CanvasItem):
    """Native ChemDraw vector rounded/plain box, oval backdrop, gradient card, or header-bar card."""

    def __init__(
        self,
        x0: float,
        y0: float,
        x1: float,
        y1: float,
        *,
        fill: Optional[str] = None,
        fill_opacity: float = 1.0,
        fill_gradient: Optional[Sequence[str]] = None,
        gradient_orient: str = "v",
        border: Optional[str] = "#94A3B8",
        line_width: float = 1.2,
        dashed: bool = False,
        rounded: bool = True,
        corner_radius: float = 600.0,
        shadow: bool = False,
        shape: str = "rect",
        layer: str = "background",
        label_item: Optional[_TextItem] = None,
        header_bar: Optional[Dict[str, Any]] = None,
        name: Optional[str] = None,
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> None:
        norm_layer = str(layer or "background").strip().lower()
        if norm_layer in ("bg", "back", "card"):
            norm_layer = "background"
        elif norm_layer in ("fg", "front"):
            norm_layer = "foreground"
        elif norm_layer not in ("background", "foreground", "mask"):
            raise ValueError(f"Unsupported box layer {layer!r}; expected 'background', 'foreground', or 'mask'.")
        eff_role = semantic_role or ("mask_pill" if norm_layer == "mask" else "group_box")
        super().__init__("box", name=name, item_id=item_id, semantic_role=eff_role, tags=tags)
        self.x0 = float(min(x0, x1))
        self.y0 = float(min(y0, y1))
        self.x1 = float(max(x0, x1))
        self.y1 = float(max(y0, y1))
        self.fill: Optional[str] = normalize_hex_color(fill) if fill else None
        self.fill_opacity: float = max(0.02, min(1.0, float(fill_opacity)))
        self.fill_gradient: Optional[Tuple[str, ...]] = (
            tuple(normalize_hex_color(str(c)) for c in fill_gradient if str(c).strip())
            if fill_gradient
            else None
        )
        if self.fill_gradient and len(self.fill_gradient) < 2:
            self.fill_gradient = None
        self.gradient_orient: str = "h" if str(gradient_orient or "v").strip().lower().startswith("h") else "v"
        self.border: Optional[str] = normalize_hex_color(border) if border else None
        self.line_width: float = float(line_width)
        self.dashed: bool = bool(dashed)
        self.rounded: bool = bool(rounded)
        self.corner_radius: float = float(corner_radius)
        self.shadow: bool = bool(shadow)
        sh_norm = str(shape or "rect").strip().lower()
        self.shape: str = "oval" if sh_norm in ("oval", "circle", "ellipse") else "rect"
        self.layer: str = norm_layer
        self.label_item: Optional[_TextItem] = label_item
        self.header_bar: Optional[Dict[str, Any]] = header_bar

    def bbox(self) -> Tuple[float, float, float, float]:
        x0, y0, x1, y1 = self.x0, self.y0, self.x1, self.y1
        if self.label_item is not None:
            lx0, ly0, lx1, ly1 = self.label_item.bbox()
            x0, y0, x1, y1 = min(x0, lx0), min(y0, ly0), max(x1, lx1), max(y1, ly1)
        if self.header_bar is not None and isinstance(self.header_bar.get("text_item"), _TextItem):
            hx0, hy0, hx1, hy1 = self.header_bar["text_item"].bbox()
            x0, y0, x1, y1 = min(x0, hx0), min(y0, hy0), max(x1, hx1), max(y1, hy1)
        return (x0, y0, x1, y1)

    def translate(self, dx: float, dy: float) -> None:
        self.x0 += dx
        self.x1 += dx
        self.y0 += dy
        self.y1 += dy
        if self.label_item is not None:
            self.label_item.translate(dx, dy)
        if self.header_bar is not None:
            self.header_bar["y1"] = float(self.header_bar["y1"]) + dy
            if isinstance(self.header_bar.get("text_item"), _TextItem):
                self.header_bar["text_item"].translate(dx, dy)

    def to_dict(self) -> Dict[str, Any]:
        hb_ser = None
        if self.header_bar is not None:
            hb_ser = {
                "y1": float(self.header_bar["y1"]),
                "bg": self.header_bar["bg"],
                "text": self.header_bar["text_item"].to_dict() if isinstance(self.header_bar.get("text_item"), _TextItem) else None,
            }
        return {
            "id": self.item_id,
            "type": "box",
            "name": self.name,
            "semantic_role": self.semantic_role,
            "tags": list(self.tags),
            "x0": float(self.x0),
            "y0": float(self.y0),
            "x1": float(self.x1),
            "y1": float(self.y1),
            "fill": self.fill,
            "fill_opacity": float(self.fill_opacity),
            "fill_gradient": list(self.fill_gradient) if self.fill_gradient else None,
            "gradient_orient": self.gradient_orient,
            "border": self.border,
            "line_width": float(self.line_width),
            "dashed": bool(self.dashed),
            "rounded": bool(self.rounded),
            "corner_radius": float(self.corner_radius),
            "shadow": bool(self.shadow),
            "shape": self.shape,
            "layer": self.layer,
            "label": self.label_item.to_dict() if self.label_item is not None else None,
            "header_bar": hb_ser,
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any], *, item_id: Optional[str] = None) -> "_BoxItem":
        raw_lbl = data.get("label")
        lbl_it = _TextItem.from_dict(raw_lbl) if isinstance(raw_lbl, dict) else None
        raw_hb = data.get("header_bar")
        hb_obj = None
        if isinstance(raw_hb, dict):
            hb_obj = {
                "y1": float(raw_hb["y1"]),
                "bg": str(raw_hb["bg"]),
                "text_item": _TextItem.from_dict(raw_hb["text"]) if isinstance(raw_hb.get("text"), dict) else None,
            }
        return cls(
            float(data["x0"]),
            float(data["y0"]),
            float(data["x1"]),
            float(data["y1"]),
            fill=data.get("fill"),
            fill_opacity=float(data.get("fill_opacity", 1.0)),
            fill_gradient=data.get("fill_gradient"),
            gradient_orient=str(data.get("gradient_orient", "v")),
            border=data.get("border"),
            line_width=float(data.get("line_width", 1.2)),
            dashed=bool(data.get("dashed", False)),
            rounded=bool(data.get("rounded", True)),
            corner_radius=float(data.get("corner_radius", 600.0)),
            shadow=bool(data.get("shadow", False)),
            shape=str(data.get("shape", "rect")),
            layer=str(data.get("layer", "background")),
            label_item=lbl_it,
            header_bar=hb_obj,
            name=data.get("name"),
            item_id=item_id or data.get("id"),
            semantic_role=data.get("semantic_role"),
            tags=data.get("tags"),
        )


class _SphereItem(_CanvasItem):
    """Native ChemDraw 3D shaded orbital sphere (`OrbitalType='sShaded'`) with optional border and centered label."""

    def __init__(
        self,
        cx: float,
        cy: float,
        radius: float,
        *,
        color: str = "#F5E3E3",
        border: Optional[str] = None,
        line_width: float = 1.0,
        orbital_type: str = "sShaded",
        layer: str = "foreground",
        label_item: Optional[_TextItem] = None,
        name: Optional[str] = None,
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = "sphere",
        tags: Optional[Sequence[str]] = None,
    ) -> None:
        super().__init__("sphere", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
        self.cx = float(cx)
        self.cy = float(cy)
        self.radius = max(4.0, float(radius))
        self.color = normalize_hex_color(color)
        self.border: Optional[str] = normalize_hex_color(border) if border else None
        self.line_width = float(line_width)
        self.orbital_type = str(orbital_type or "sShaded")
        norm_layer = str(layer or "foreground").strip().lower()
        self.layer = "background" if norm_layer in ("bg", "back", "background") else "foreground"
        self.label_item = label_item

    def bbox(self) -> Tuple[float, float, float, float]:
        x0, y0 = self.cx - self.radius, self.cy - self.radius
        x1, y1 = self.cx + self.radius, self.cy + self.radius
        if self.label_item is not None:
            lx0, ly0, lx1, ly1 = self.label_item.bbox()
            x0, y0 = min(x0, lx0), min(y0, ly0)
            x1, y1 = max(x1, lx1), max(y1, ly1)
        return (x0, y0, x1, y1)

    def translate(self, dx: float, dy: float) -> None:
        self.cx += dx
        self.cy += dy
        if self.label_item is not None:
            self.label_item.translate(dx, dy)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.item_id,
            "type": "sphere",
            "name": self.name,
            "semantic_role": self.semantic_role,
            "tags": list(self.tags),
            "cx": round(float(self.cx), 4),
            "cy": round(float(self.cy), 4),
            "radius": round(float(self.radius), 4),
            "color": self.color,
            "border": self.border,
            "line_width": float(self.line_width),
            "orbital_type": self.orbital_type,
            "layer": self.layer,
            "label": self.label_item.to_dict() if self.label_item is not None else None,
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any], *, item_id: Optional[str] = None) -> "_SphereItem":
        lbl_d = data.get("label")
        lbl_it = _TextItem.from_dict(lbl_d) if isinstance(lbl_d, dict) else None
        return cls(
            float(data["cx"]),
            float(data["cy"]),
            float(data.get("radius", 16.0)),
            color=str(data.get("color", "#F5E3E3")),
            border=data.get("border"),
            line_width=float(data.get("line_width", 1.0)),
            orbital_type=str(data.get("orbital_type", "sShaded")),
            layer=str(data.get("layer", "foreground")),
            label_item=lbl_it,
            name=data.get("name"),
            item_id=item_id or data.get("id"),
            semantic_role=data.get("semantic_role") or "sphere",
            tags=data.get("tags"),
        )


class _TableItem(_CanvasItem):
    """Native ChemDraw vector reaction/condition screening table (rules, shading, rich text, embedded Mol cells, sections, footnotes)."""

    def __init__(
        self,
        x0: float,
        y0: float,
        x1: float,
        y1: float,
        *,
        rects: Sequence[Dict[str, Any]],
        lines: Sequence[Dict[str, Any]],
        texts: Sequence[_TextItem],
        mols: Optional[Sequence[Mol]] = None,
        spec: Optional[Dict[str, Any]] = None,
        name: Optional[str] = None,
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = "screening_table",
        tags: Optional[Sequence[str]] = None,
    ) -> None:
        super().__init__("table", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
        self.x0 = float(x0)
        self.y0 = float(y0)
        self.x1 = float(x1)
        self.y1 = float(y1)
        self.rects: List[Dict[str, Any]] = [dict(r) for r in rects]
        self.lines: List[Dict[str, Any]] = [dict(ln) for ln in lines]
        self.texts: List[_TextItem] = list(texts)
        self.mols: List[Mol] = list(mols or [])
        self.spec: Dict[str, Any] = copy.deepcopy(spec) if isinstance(spec, dict) else {}

    def bbox(self) -> Tuple[float, float, float, float]:
        xs = [self.x0, self.x1]
        ys = [self.y0, self.y1]
        for r in self.rects:
            xs.extend([float(r["x0"]), float(r["x1"])])
            ys.extend([float(r["y0"]), float(r["y1"])])
        for ln in self.lines:
            xs.extend([float(ln["x0"]), float(ln["x1"])])
            ys.extend([float(ln["y0"]), float(ln["y1"])])
        for t in self.texts:
            tb = t.bbox()
            xs.extend([tb[0], tb[2]])
            ys.extend([tb[1], tb[3]])
        for m in self.mols:
            mb = m.visual_bbox()
            xs.extend([mb[0], mb[2]])
            ys.extend([mb[1], mb[3]])
        return (min(xs), min(ys), max(xs), max(ys))

    def translate(self, dx: float, dy: float) -> None:
        self.x0 += dx
        self.x1 += dx
        self.y0 += dy
        self.y1 += dy
        for r in self.rects:
            r["x0"] = float(r["x0"]) + dx
            r["x1"] = float(r["x1"]) + dx
            r["y0"] = float(r["y0"]) + dy
            r["y1"] = float(r["y1"]) + dy
        for ln in self.lines:
            ln["x0"] = float(ln["x0"]) + dx
            ln["x1"] = float(ln["x1"]) + dx
            ln["y0"] = float(ln["y0"]) + dy
            ln["y1"] = float(ln["y1"]) + dy
        for t in self.texts:
            t.translate(dx, dy)
        for m in self.mols:
            m._translate(dx, dy)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.item_id,
            "type": "table",
            "name": self.name,
            "semantic_role": self.semantic_role,
            "tags": list(self.tags),
            "x0": float(self.x0),
            "y0": float(self.y0),
            "x1": float(self.x1),
            "y1": float(self.y1),
            "rects": [copy.deepcopy(r) for r in self.rects],
            "lines": [copy.deepcopy(ln) for ln in self.lines],
            "texts": [t.to_dict() for t in self.texts],
            "mols": [m.to_doc() for m in self.mols],
            "spec": copy.deepcopy(self.spec),
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any], *, item_id: Optional[str] = None) -> "_TableItem":
        return cls(
            float(data["x0"]),
            float(data["y0"]),
            float(data["x1"]),
            float(data["y1"]),
            rects=data.get("rects") or [],
            lines=data.get("lines") or [],
            texts=[_TextItem.from_dict(t) for t in (data.get("texts") or [])],
            mols=[Mol.from_doc(md) for md in (data.get("mols") or [])],
            spec=data.get("spec"),
            name=data.get("name"),
            item_id=item_id or data.get("id"),
            semantic_role=data.get("semantic_role") or "screening_table",
            tags=data.get("tags"),
        )


class _VectorDrawingItem(_CanvasItem):
    """Unified pure-vector composite canvas item hosting icons, non-covalent arcs, PES profiles, scales, and bio-cartoons."""

    def __init__(
        self,
        *,
        rects: Optional[Sequence[Dict[str, Any]]] = None,
        ovals: Optional[Sequence[Dict[str, Any]]] = None,
        polygons: Optional[Sequence[Dict[str, Any]]] = None,
        curves: Optional[Sequence[Dict[str, Any]]] = None,
        lines: Optional[Sequence[Dict[str, Any]]] = None,
        arrows: Optional[Sequence[Dict[str, Any]]] = None,
        texts: Optional[Sequence[_TextItem]] = None,
        mols: Optional[Sequence[Mol]] = None,
        name: Optional[str] = None,
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = "vector_drawing",
        tags: Optional[Sequence[str]] = None,
    ) -> None:
        super().__init__("vector_drawing", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
        self.rects: List[Dict[str, Any]] = [copy.deepcopy(r) for r in (rects or ())]
        self.ovals: List[Dict[str, Any]] = [copy.deepcopy(o) for o in (ovals or ())]
        self.polygons: List[Dict[str, Any]] = [copy.deepcopy(p) for p in (polygons or ())]
        self.curves: List[Dict[str, Any]] = [copy.deepcopy(c) for c in (curves or ())]
        self.lines: List[Dict[str, Any]] = [copy.deepcopy(ln) for ln in (lines or ())]
        self.arrows: List[Dict[str, Any]] = [copy.deepcopy(a) for a in (arrows or ())]
        self.texts: List[_TextItem] = list(texts or ())
        self.mols: List[Mol] = list(mols or ())

    def bbox(self) -> Tuple[float, float, float, float]:
        xs: List[float] = []
        ys: List[float] = []
        for r in self.rects:
            xs.extend([float(r["x0"]), float(r["x1"])])
            ys.extend([float(r["y0"]), float(r["y1"])])
        for o in self.ovals:
            cx, cy, rx, ry = float(o["cx"]), float(o["cy"]), float(o["rx"]), float(o["ry"])
            xs.extend([cx - rx, cx + rx])
            ys.extend([cy - ry, cy + ry])
        for p in self.polygons:
            for px_p, py_p in p.get("points") or ():
                xs.append(float(px_p))
                ys.append(float(py_p))
        for c in self.curves:
            for px_c, py_c in c.get("points") or ():
                xs.append(float(px_c))
                ys.append(float(py_c))
        for ln in self.lines:
            xs.extend([float(ln["x0"]), float(ln["x1"])])
            ys.extend([float(ln["y0"]), float(ln["y1"])])
        for a in self.arrows:
            xs.extend([float(a["tail"][0]), float(a["head"][0])])
            ys.extend([float(a["tail"][1]), float(a["head"][1])])
        for t in self.texts:
            tb = t.bbox()
            xs.extend([tb[0], tb[2]])
            ys.extend([tb[1], tb[3]])
        for m in self.mols:
            mb = m.visual_bbox()
            xs.extend([mb[0], mb[2]])
            ys.extend([mb[1], mb[3]])
        if not xs:
            return (0.0, 0.0, 10.0, 10.0)
        return (min(xs), min(ys), max(xs), max(ys))

    def translate(self, dx: float, dy: float) -> None:
        for r in self.rects:
            r["x0"] = float(r["x0"]) + dx
            r["x1"] = float(r["x1"]) + dx
            r["y0"] = float(r["y0"]) + dy
            r["y1"] = float(r["y1"]) + dy
        for o in self.ovals:
            o["cx"] = float(o["cx"]) + dx
            o["cy"] = float(o["cy"]) + dy
        for p in self.polygons:
            p["points"] = [(float(px_p) + dx, float(py_p) + dy) for px_p, py_p in (p.get("points") or ())]
        for c in self.curves:
            c["points"] = [(float(px_c) + dx, float(py_c) + dy) for px_c, py_c in (c.get("points") or ())]
        for ln in self.lines:
            ln["x0"] = float(ln["x0"]) + dx
            ln["x1"] = float(ln["x1"]) + dx
            ln["y0"] = float(ln["y0"]) + dy
            ln["y1"] = float(ln["y1"]) + dy
        for a in self.arrows:
            a["tail"] = (float(a["tail"][0]) + dx, float(a["tail"][1]) + dy)
            a["head"] = (float(a["head"][0]) + dx, float(a["head"][1]) + dy)
        for t in self.texts:
            t.translate(dx, dy)
        for m in self.mols:
            m._translate(dx, dy)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.item_id,
            "type": "vector_drawing",
            "name": self.name,
            "semantic_role": self.semantic_role,
            "tags": list(self.tags),
            "rects": copy.deepcopy(self.rects),
            "ovals": copy.deepcopy(self.ovals),
            "polygons": [
                {**p, "points": [[float(x), float(y)] for x, y in (p.get("points") or ())]}
                for p in self.polygons
            ],
            "curves": [
                {**c, "points": [[float(x), float(y)] for x, y in (c.get("points") or ())]}
                for c in self.curves
            ],
            "lines": copy.deepcopy(self.lines),
            "arrows": [
                {**a, "tail": [float(a["tail"][0]), float(a["tail"][1])], "head": [float(a["head"][0]), float(a["head"][1])]}
                for a in self.arrows
            ],
            "texts": [t.to_dict() for t in self.texts],
            "mols": [m.to_doc() for m in self.mols],
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any], *, item_id: Optional[str] = None) -> "_VectorDrawingItem":
        polys = [
            {**p, "points": [(float(pt[0]), float(pt[1])) for pt in (p.get("points") or ())]}
            for p in (data.get("polygons") or ())
        ]
        crvs = [
            {**c, "points": [(float(pt[0]), float(pt[1])) for pt in (c.get("points") or ())]}
            for c in (data.get("curves") or ())
        ]
        arrs = [
            {**a, "tail": (float(a["tail"][0]), float(a["tail"][1])), "head": (float(a["head"][0]), float(a["head"][1]))}
            for a in (data.get("arrows") or ())
        ]
        return cls(
            rects=data.get("rects") or [],
            ovals=data.get("ovals") or [],
            polygons=polys,
            curves=crvs,
            lines=data.get("lines") or [],
            arrows=arrs,
            texts=[_TextItem.from_dict(t) for t in (data.get("texts") or [])],
            mols=[Mol.from_doc(md) for md in (data.get("mols") or [])],
            name=data.get("name"),
            item_id=item_id or data.get("id"),
            semantic_role=data.get("semantic_role") or "vector_drawing",
            tags=data.get("tags"),
        )


class ItemHandle:
    """Live reference to a single item placed on a Canvas."""

    def __init__(self, item: _CanvasItem, canvas: "Canvas") -> None:
        self._item = item
        self._canvas = canvas

    @property
    def id(self) -> str:
        return self._item.item_id

    @property
    def kind(self) -> str:
        return self._item.kind

    @property
    def name(self) -> Optional[str]:
        return self._item.name

    @property
    def semantic_role(self) -> Optional[str]:
        return self._item.semantic_role

    @semantic_role.setter
    def semantic_role(self, value: Optional[str]) -> None:
        self._item.semantic_role = str(value).strip() if value else None

    @property
    def tags(self) -> List[str]:
        return self._item.tags

    @property
    def mol(self) -> Mol:
        """Access the underlying live Mol for in-place chemical edits."""
        if isinstance(self._item, _MolItem):
            return self._item.mol
        if isinstance(self._item, _BracketItem) and self._item._wrapped_mol is not None:
            return self._item._wrapped_mol.mol
        raise TypeError(f"Item {self.id!r} of kind {self._item.kind!r} does not host a Mol.")

    def set_role(self, semantic_role: Optional[str], *, tags: Optional[Sequence[str]] = None) -> "ItemHandle":
        self._item.semantic_role = str(semantic_role).strip() if semantic_role else None
        if tags is not None:
            self._item.tags = [str(t).strip() for t in tags if str(t).strip()]
        return self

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

    def point(self, t: float) -> Tuple[float, float]:
        """Exact point on an arc/curved arrow at parameter t in [0, 1] (0=tail, 1=head)."""
        if isinstance(self._item, _CurvedArrowItem):
            return self._item.point(t)
        raise TypeError(f"Item {self.id!r} of kind {self._item.kind!r} does not support arc sampling .point(t).")

    def tangent(self, t: float) -> Tuple[float, float]:
        """Unit forward tangent vector (dx, dy) on an arc/curved arrow at parameter t in [0, 1]."""
        if isinstance(self._item, _CurvedArrowItem):
            return self._item.tangent(t)
        raise TypeError(f"Item {self.id!r} of kind {self._item.kind!r} does not support .tangent(t).")

    def normal(self, t: float) -> Tuple[float, float]:
        """Unit outward normal vector on an arc/curved arrow at parameter t in [0, 1]."""
        if isinstance(self._item, _CurvedArrowItem):
            return self._item.normal(t)
        raise TypeError(f"Item {self.id!r} of kind {self._item.kind!r} does not support .normal(t).")

    def offset_point(self, t: float, dist: float = 14.0, *, side: str = "outside") -> Tuple[float, float]:
        """Point offset by `dist` pt along the arc's outward/inward normal at parameter t."""
        if isinstance(self._item, _CurvedArrowItem):
            return self._item.offset_point(t, dist=dist, side=side)
        raise TypeError(f"Item {self.id!r} of kind {self._item.kind!r} does not support .offset_point(t, dist).")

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
    def kind(self) -> str:
        return "group"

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
        doc_id: Optional[str] = None,
        use_local_prefs: bool = True,
        prefs_path: Optional[Union[str, Path]] = None,
        metadata: Optional[Dict[str, Any]] = None,
    ) -> None:
        canon_preset, cfg = _resolve_canvas_preset(preset)
        self.preset: str = canon_preset
        self.doc_id: Optional[str] = str(doc_id).strip() if doc_id else None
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
        self._explicit_frame_width: bool = frame_width_pt is not None
        self._explicit_frame_height: bool = frame_height_pt is not None
        self._explicit_white_frame: bool = white_frame is not None
        self._explicit_center_in_frame: bool = center_in_frame is not None
        self.use_local_prefs: bool = bool(use_local_prefs)
        self._prefs_path: Optional[Union[str, Path]] = prefs_path
        self.applied_preferences: List[Dict[str, Any]] = []
        self._prefs_applied: bool = False
        self.metadata: Dict[str, Any] = dict(metadata or {})
        self._items: List[_CanvasItem] = []
        self._named: Dict[str, HandleLike] = {}
        self._by_id: Dict[str, ItemHandle] = {}
        self._id_counters: Dict[str, int] = {}

    def _alloc_item_id(self, kind: str, name: Optional[str] = None) -> str:
        if name:
            cand = str(name).strip()
            if cand and cand not in self._by_id:
                return cand
        prefix = str(kind or "item")
        n = self._id_counters.get(prefix, 0) + 1
        while f"{prefix}_{n}" in self._by_id:
            n += 1
        self._id_counters[prefix] = n
        return f"{prefix}_{n}"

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
        doc_id: Optional[str] = None,
        use_local_prefs: bool = True,
        prefs_path: Optional[Union[str, Path]] = None,
    ) -> "Canvas":
        """Create a 16:9 presentation Canvas (1056x594 pt) with optional title, subtitle, and section banner."""
        cv = cls(
            preset="slide_16_9",
            doc_id=doc_id,
            use_local_prefs=use_local_prefs,
            prefs_path=prefs_path,
        )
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
                semantic_role="title",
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
                semantic_role="subtitle",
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
                semantic_role="section_header",
            )

        return cv

    def get(self, name_or_id: str) -> HandleLike:
        key = str(name_or_id)
        if key in self._named:
            return self._named[key]
        if key in self._by_id:
            return self._by_id[key]
        known = sorted(set(self._by_id.keys()) | set(self._named.keys()))
        close = difflib.get_close_matches(key, known, n=3, cutoff=0.45)
        hint = f" Did you mean {close}?" if close else ""
        raise KeyError(f"Unknown canvas object {key!r}.{hint} Known IDs/names: {known}")

    def _resolve_anchor_xy(
        self,
        at: Union[Tuple[float, float], Sequence[Any], HandleLike, str],
    ) -> Tuple[float, float]:
        """Resolve a unified canvas anchor: (x, y), HandleLike/name (center), or (handle, site[, dx, dy])."""
        if _is_handle(at):
            return (float(at.cx), float(at.cy))
        if isinstance(at, str):
            h = self.resolve(at)
            return (float(h.cx), float(h.cy))
        if isinstance(at, (list, tuple)):
            if len(at) == 2:
                if isinstance(at[0], (str, ItemHandle)) and isinstance(at[1], (int, float)):
                    h = self.resolve(at[0])
                    if isinstance(h, ItemHandle) and isinstance(h._item, _CurvedArrowItem):
                        return h.point(float(at[1]))
                if isinstance(at[0], (str, ItemHandle)) and isinstance(at[1], str):
                    h = self.resolve(at[0])
                    if isinstance(h, ItemHandle):
                        return h.site(at[1])
                    raise ValueError(f"Cannot resolve site {at[1]!r} on group handle {at[0]!r}.")
                return (float(at[0]), float(at[1]))
            if len(at) == 4 and isinstance(at[0], (str, ItemHandle)):
                if isinstance(at[1], (int, float)):
                    h = self.resolve(at[0])
                    if isinstance(h, ItemHandle) and isinstance(h._item, _CurvedArrowItem):
                        px, py = h.point(float(at[1]))
                        return (px + float(at[2]), py + float(at[3]))
                if isinstance(at[1], str):
                    h = self.resolve(at[0])
                    if isinstance(h, ItemHandle):
                        px, py = h.site(at[1])
                        return (px + float(at[2]), py + float(at[3]))
                    raise ValueError(f"Cannot resolve site {at[1]!r} on group handle {at[0]!r}.")
        raise ValueError(
            f"Unsupported anchor {at!r}; pass (x, y), a handle/name (anchors to center), or (handle, site)."
        )

    def resolve(self, target: Union[str, HandleLike]) -> HandleLike:
        if _is_handle(target):
            return target  # type: ignore[return-value]
        return self.get(str(target))

    def items(self) -> List[ItemHandle]:
        """Return live handles for all drawable items on this canvas in draw order."""
        return [self._by_id[it.item_id] for it in self._items if it.item_id in self._by_id]

    def _register_handle(self, handle: HandleLike, name: Optional[str]) -> HandleLike:
        if isinstance(handle, ItemHandle):
            if not handle._item.item_id:
                handle._item.item_id = self._alloc_item_id(handle._item.kind, name)
            self._by_id[handle._item.item_id] = handle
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
        at: Optional[Union[Tuple[float, float], Sequence[Any], HandleLike, str]] = None,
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
        semantic_role: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Place a clone of `mol` onto the canvas using exact visual edges, `at=(x,y)|handle`, or `ring_cy` alignment."""
        if at is not None:
            ax, ay = self._resolve_anchor_xy(at)
            if _is_handle(at) or isinstance(at, str):
                if align_cx is None and x is None:
                    align_cx = ax
                if align_y is None and align_ring_y is None and y is None:
                    align_y = ay
            else:
                if x is None:
                    x = ax
                if y is None:
                    y = ay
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
        item_id = self._alloc_item_id("mol", name)
        item = _MolItem(m, name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    # ------------------------------------------------------------------
    # 2. Live Arrange & Edit Tools (Move, Align, Distribute, Group, Recolor, Dim, Set Text/Style)
    # ------------------------------------------------------------------

    def move(self, handle: Union[str, HandleLike], dx: float = 0.0, dy: float = 0.0) -> HandleLike:
        h = self.resolve(handle)
        for it in h._collect_items():
            it.translate(float(dx), float(dy))
        return h

    def align(self, handles: Sequence[Union[str, HandleLike]], mode: str = "ring_y") -> None:
        resolved = [self.resolve(h) for h in handles]
        if len(resolved) < 2:
            return
        m = str(mode or "ring_y").strip().lower().replace("-", "_")
        ref = resolved[0]
        for h in resolved[1:]:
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

    def distribute(self, handles: Sequence[Union[str, HandleLike]], axis: str = "x") -> None:
        resolved = [self.resolve(h) for h in handles]
        if len(resolved) < 3:
            return
        ax = str(axis or "x").strip().lower()
        if ax in ("x", "h", "horizontal"):
            ordered = sorted(resolved, key=lambda h: h.left)
            span_total = ordered[-1].left - ordered[0].right
            mid_widths = sum(h.width for h in ordered[1:-1])
            gap = (span_total - mid_widths) / float(len(ordered) - 1)
            cursor = ordered[0].right + gap
            for h in ordered[1:-1]:
                self.move(h, dx=cursor - h.left)
                cursor += h.width + gap
        elif ax in ("y", "v", "vertical"):
            ordered = sorted(resolved, key=lambda h: h.top)
            span_total = ordered[-1].top - ordered[0].bottom
            mid_heights = sum(h.height for h in ordered[1:-1])
            gap = (span_total - mid_heights) / float(len(ordered) - 1)
            cursor = ordered[0].bottom + gap
            for h in ordered[1:-1]:
                self.move(h, dy=cursor - h.top)
                cursor += h.height + gap
        else:
            raise ValueError(f"Unknown distribute axis {axis!r}.")

    def group(self, items: Sequence[Union[str, HandleLike]], *, name: Optional[str] = None) -> GroupHandle:
        resolved = [self.resolve(it) for it in items]
        gh = GroupHandle(resolved, self, name=name)
        self._register_handle(gh, name)
        return gh

    def _rebuild_arrow_labels(self, item: _ArrowItem) -> None:
        """Regenerate arrow label _TextItems from item.above_text / below_text / paths and current label_size."""
        if not item.shafts:
            return
        st = str(item.style or "solid").strip().lower().replace("-", "_")
        labels: List[_TextItem] = []
        if st == "parallel_2" or (item.paths is not None and len(item.paths) >= 2):
            p_list = list(item.paths or [{"above": item.above_text}, {"below": item.below_text}])
            sh0 = item.shafts[0]
            sh1 = item.shafts[1] if len(item.shafts) > 1 else sh0
            x1, y_top = sh0["tail"]
            x2, _ = sh0["head"]
            _, y_bot = sh1["tail"]
            mx = 0.5 * (x1 + x2)
            p0 = p_list[0] if len(p_list) > 0 else {}
            p1 = p_list[1] if len(p_list) > 1 else {}
            c0 = normalize_hex_color(p0.get("color", item.color))
            c1 = normalize_hex_color(p1.get("color", item.color))
            sz0 = float(p0.get("label_size", item.label_size))
            sz1 = float(p1.get("label_size", item.label_size))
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
                    line_gap=item.line_gap,
                    label_dx=item.label_dx,
                    label_dy=item.label_dy_above,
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
                    line_gap=item.line_gap,
                    label_dx=item.label_dx,
                    label_dy=item.label_dy_below,
                )
            )
        else:
            x1, y1 = item.shafts[0]["tail"]
            x2, y2 = item.shafts[0]["head"]
            mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
            is_diag = abs(y2 - y1) > 12.0 and abs(x2 - x1) > 12.0
            nogo_extra = 4.5 if item.cross_lines else 0.0
            labels.extend(
                self._build_arrow_label_items(
                    item.above_text,
                    mx=mx,
                    my=my,
                    side="above",
                    is_diagonal=is_diag,
                    slope_dy=y2 - y1,
                    dx_span=x2 - x1,
                    default_color=item.color,
                    label_size=item.label_size,
                    line_gap=item.line_gap,
                    label_dx=item.label_dx,
                    label_dy=item.label_dy_above - nogo_extra,
                )
            )
            labels.extend(
                self._build_arrow_label_items(
                    item.below_text,
                    mx=mx,
                    my=my,
                    side="below",
                    is_diagonal=is_diag,
                    slope_dy=y2 - y1,
                    dx_span=x2 - x1,
                    default_color=item.color,
                    label_size=item.label_size,
                    line_gap=item.line_gap,
                    label_dx=item.label_dx,
                    label_dy=item.label_dy_below + nogo_extra,
                )
            )
        item.labels = labels

    def recolor(
        self,
        target: Union[str, HandleLike],
        color: str,
        *,
        sites: Optional[Sequence[str]] = None,
    ) -> HandleLike:
        """Recolor any placed item (mol, text, arrow, bracket, curved_arrow, divider) or group."""
        h = self.resolve(target)
        col_hex = normalize_hex_color(color)
        for it in h._collect_items():
            if isinstance(it, _MolItem):
                it.mol.recolor(col_hex, sites=sites)
            elif isinstance(it, _TextItem):
                it.recolor(col_hex)
            elif isinstance(it, _ArrowItem):
                it.color = col_hex
                for sh in it.shafts:
                    sh["color"] = col_hex
                it.cross_lines = [
                    (x1, y1, x2, y2, col_hex, lw)
                    for x1, y1, x2, y2, _, lw in it.cross_lines
                ]
                for lb in it.labels:
                    lb.recolor(col_hex)
            elif isinstance(it, (_BracketItem, _CurvedArrowItem, _DividerItem)):
                it.color = col_hex
        return h

    def dim(self, target: Union[str, HandleLike], color: str = "#808080") -> HandleLike:
        """Dim a placed failed / N.D. molecule (or any placed item/group) to gray."""
        h = self.resolve(target)
        col_hex = normalize_hex_color(color)
        for it in h._collect_items():
            if isinstance(it, _MolItem):
                it.mol.dim(col_hex)
            elif isinstance(it, _TextItem):
                it.recolor(col_hex)
            elif isinstance(it, _ArrowItem):
                it.color = col_hex
                for sh in it.shafts:
                    sh["color"] = col_hex
                it.cross_lines = [
                    (x1, y1, x2, y2, col_hex, lw)
                    for x1, y1, x2, y2, _, lw in it.cross_lines
                ]
                for lb in it.labels:
                    lb.recolor(col_hex)
            elif isinstance(it, (_BracketItem, _CurvedArrowItem, _DividerItem)):
                it.color = col_hex
        return h

    def set_role(
        self,
        target: Union[str, HandleLike],
        semantic_role: Optional[str],
        *,
        tags: Optional[Sequence[str]] = None,
    ) -> HandleLike:
        """Assign or update semantic_role and optional tags on a placed object."""
        h = self.resolve(target)
        for it in h._collect_items():
            it.semantic_role = str(semantic_role).strip() if semantic_role else None
            if tags is not None:
                it.tags = [str(t).strip() for t in tags if str(t).strip()]
        return h

    def set_text(
        self,
        target: Union[str, HandleLike],
        content: Optional[str] = None,
        *,
        above: Optional[str] = None,
        below: Optional[str] = None,
        size: Optional[float] = None,
        bold: Optional[bool] = None,
        italic: Optional[bool] = None,
        color: Optional[str] = None,
        just: Optional[str] = None,
    ) -> HandleLike:
        """Update text content and/or styling on a placed _TextItem or _ArrowItem."""
        h = self.resolve(target)
        for it in h._collect_items():
            if isinstance(it, _TextItem):
                new_content = content if content is not None else (it.raw_content if it.raw_content is not None else it.plain_text())
                new_size = float(size) if size is not None else it.size
                new_bold = bool(bold) if bold is not None else it.default_bold
                new_italic = bool(italic) if italic is not None else it.default_italic
                new_color = normalize_hex_color(color) if color is not None else it.dominant_color()
                it.raw_content = str(new_content)
                it.size = new_size
                if size is not None:
                    it.explicit_size = True
                it.default_bold = new_bold
                it.default_italic = new_italic
                it.default_color = new_color
                if just is not None:
                    it.just = str(just).strip().capitalize()
                it.spans = parse_workbench_text(
                    str(new_content),
                    default_color=new_color,
                    default_bold=new_bold,
                    default_italic=new_italic,
                    default_size=new_size,
                )
            elif isinstance(it, _ArrowItem):
                if above is not None:
                    it.above_text = str(above)
                elif content is not None and below is None:
                    it.above_text = str(content)
                if below is not None:
                    it.below_text = str(below)
                if size is not None:
                    it.label_size = float(size)
                    it.explicit_label_size = True
                    it.line_gap = 14.5 if it.label_size <= 12.0 else round(it.label_size * 1.32, 1)
                if color is not None:
                    it.color = normalize_hex_color(color)
                    for sh in it.shafts:
                        sh["color"] = it.color
                self._rebuild_arrow_labels(it)
        return h

    def set_style(
        self,
        target: Union[str, HandleLike],
        *,
        size: Optional[float] = None,
        label_size: Optional[float] = None,
        color: Optional[str] = None,
        line_width: Optional[float] = None,
        bold: Optional[bool] = None,
        italic: Optional[bool] = None,
        just: Optional[str] = None,
        semantic_role: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> HandleLike:
        """Update visual style attributes (size, label_size, color, line_width, bold, italic, just, role)."""
        h = self.resolve(target)
        for it in h._collect_items():
            if semantic_role is not None:
                it.semantic_role = str(semantic_role).strip() if semantic_role else None
            if tags is not None:
                it.tags = [str(t).strip() for t in tags if str(t).strip()]
            if isinstance(it, _TextItem):
                if size is not None or bold is not None or italic is not None or just is not None or color is not None:
                    eff_sz = float(size if size is not None else (label_size if label_size is not None else it.size))
                    if it.raw_content is not None and (bold is not None or italic is not None):
                        self.set_text(
                            ItemHandle(it, self),
                            it.raw_content,
                            size=eff_sz,
                            bold=bold,
                            italic=italic,
                            color=color,
                            just=just,
                        )
                    else:
                        if size is not None or label_size is not None:
                            it.set_size(eff_sz)
                        if color is not None:
                            it.recolor(color)
                        if just is not None:
                            it.just = str(just).strip().capitalize()
                        if bold is not None:
                            it.default_bold = bool(bold)
                            it.spans = [
                                RichSpan(sp.text, sp.color, bool(bold), sp.italic, sp.script, sp.is_symbol, sp.size)
                                for sp in it.spans
                            ]
                        if italic is not None:
                            it.default_italic = bool(italic)
                            it.spans = [
                                RichSpan(sp.text, sp.color, sp.bold, bool(italic), sp.script, sp.is_symbol, sp.size)
                                for sp in it.spans
                            ]
            elif isinstance(it, _ArrowItem):
                need_rebuild = False
                eff_lsz = label_size if label_size is not None else size
                if eff_lsz is not None:
                    it.label_size = float(eff_lsz)
                    it.explicit_label_size = True
                    it.line_gap = 14.5 if it.label_size <= 12.0 else round(it.label_size * 1.32, 1)
                    if it.paths:
                        for p in it.paths:
                            if isinstance(p, dict):
                                p["label_size"] = it.label_size
                    need_rebuild = True
                if color is not None:
                    col_hex = normalize_hex_color(color)
                    it.color = col_hex
                    for sh in it.shafts:
                        sh["color"] = col_hex
                    it.cross_lines = [
                        (x1, y1, x2, y2, col_hex, lw)
                        for x1, y1, x2, y2, _, lw in it.cross_lines
                    ]
                    need_rebuild = True
                if line_width is not None:
                    lw = float(line_width)
                    it.line_width = lw
                    for sh in it.shafts:
                        sh["line_width"] = lw
                if need_rebuild:
                    if it.above_text is not None or it.below_text is not None or it.paths is not None:
                        self._rebuild_arrow_labels(it)
                    else:
                        for lb in it.labels:
                            if eff_lsz is not None:
                                lb.set_size(float(eff_lsz))
                            if color is not None:
                                lb.recolor(color)
            elif isinstance(it, _MolItem):
                if color is not None:
                    it.mol.recolor(color)
            elif isinstance(it, (_BracketItem, _CurvedArrowItem, _DividerItem)):
                if color is not None:
                    it.color = normalize_hex_color(color)
                if line_width is not None:
                    it.line_width = float(line_width)
        return h

    def remove(self, target: Union[str, HandleLike]) -> List[str]:
        """Remove one or more placed items from the canvas by handle or ID."""
        h = self.resolve(target)
        to_remove = set(id(it) for it in h._collect_items())
        removed_ids: List[str] = []
        kept: List[_CanvasItem] = []
        for it in self._items:
            if id(it) in to_remove:
                removed_ids.append(it.item_id)
                self._by_id.pop(it.item_id, None)
            else:
                kept.append(it)
        self._items = kept
        for k, v in list(self._named.items()):
            if isinstance(v, ItemHandle) and id(v._item) in to_remove:
                self._named.pop(k, None)
        return removed_ids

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
        semantic_role: Optional[str] = "bracket",
        tags: Optional[Sequence[str]] = None,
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

        item_id = self._alloc_item_id("bracket", name)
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
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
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
        is_vertical = (not is_diagonal) and abs(slope_dy) > max(12.0, 1.5 * abs(dx_span))
        if is_vertical:
            # Place labels cleanly beside a vertical arrow shaft (right for 'above', left for 'below')
            start_y = my + 0.35 * label_size - 0.5 * (n - 1) * line_gap + label_dy
            if side == "above":
                for i, ln in enumerate(lines):
                    out.append(_TextItem(ln, mx + 12.0 + label_dx, start_y + i * line_gap, just="Left", size=label_size))
            else:
                for i, ln in enumerate(lines):
                    out.append(_TextItem(ln, mx - 12.0 + label_dx, start_y + i * line_gap, just="Right", size=label_size))
        elif is_diagonal:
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
        parallel_waves: int = 1,
        badge: Optional[Union[str, Dict[str, Any], Sequence[Any]]] = None,
        badge_t: float = 0.5,
        badge_style: str = "circle",
        badge_fill: str = "#111827",
        badge_color: str = "#FFFFFF",
        badge_border: Optional[str] = None,
        badge_size: float = 9.5,
        badge_offset: float = 0.0,
        name: Optional[str] = None,
        semantic_role: Optional[str] = "reaction_arrow",
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Draw a reaction arrow snapped cleanly between two handles or coordinate points."""
        explicit_lsz = label_size is not None
        label_size = float(self._default_text_size() if label_size is None else label_size)
        line_gap = float(line_gap) if line_gap is not None else (14.5 if label_size <= 12.0 else round(label_size * 1.32, 1))
        src_id = src.id if isinstance(src, ItemHandle) else (src.name if isinstance(src, GroupHandle) else None)
        dst_id = dst.id if isinstance(dst, ItemHandle) else (dst.name if isinstance(dst, GroupHandle) else None)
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
        elif st in ("wavy", "hv", "photon", "light", "wave"):
            dx_a, dy_a = x2 - x1, y2 - y1
            L_a = math.hypot(dx_a, dy_a) or 1.0
            nx_a, ny_a = dy_a / L_a, -dx_a / L_a
            n_beams = max(1, min(4, int(parallel_waves or 1)))
            beam_sep = 6.0
            for bi in range(n_beams):
                off_b = (bi - 0.5 * (n_beams - 1)) * beam_sep
                shafts.append(
                    {
                        "tail": (x1 + nx_a * off_b, y1 + ny_a * off_b),
                        "head": (x2 + nx_a * off_b, y2 + ny_a * off_b),
                        "head_type": "Full",
                        "tail_type": "",
                        "arrow_style": "Solid",
                        "line_type": "Wavy",
                        "wavy": True,
                        "color": col_hex,
                        "line_width": line_width,
                        "head_size": head_size,
                    }
                )
        elif st in ("triple_step", "steps", "multi_arrow", "multistep_3"):
            dx_a, dy_a = x2 - x1, y2 - y1
            L_a = math.hypot(dx_a, dy_a) or 1.0
            ux_a, uy_a = dx_a / L_a, dy_a / L_a
            n_seg = 3
            seg_gap = min(6.0, 0.08 * L_a)
            seg_len = max(8.0, (L_a - (n_seg - 1) * seg_gap) / float(n_seg))
            for si_a in range(n_seg):
                p_start = si_a * (seg_len + seg_gap)
                p_end = min(L_a, p_start + seg_len)
                shafts.append(
                    {
                        "tail": (x1 + ux_a * p_start, y1 + uy_a * p_start),
                        "head": (x1 + ux_a * p_end, y1 + uy_a * p_end),
                        "head_type": "Full",
                        "tail_type": "",
                        "arrow_style": "Solid",
                        "line_type": "",
                        "color": col_hex,
                        "line_width": line_width,
                        "head_size": min(head_size, 750),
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
            if st in ("no_go", "nogo", "crossed", "fail", "blocked", "no_reaction", "nr"):
                mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
                d = 6.5
                cross_lines.append((mx - d, my - d, mx + d, my + d, col_hex, max(1.5, line_width)))
                cross_lines.append((mx - d, my + d, mx + d, my - d, col_hex, max(1.5, line_width)))
            elif st in ("double_slash", "multistep", "omitted", "broken"):
                mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
                dx_a, dy_a = x2 - x1, y2 - y1
                L_a = math.hypot(dx_a, dy_a) or 1.0
                ux_a, uy_a = dx_a / L_a, dy_a / L_a
                nx_a, ny_a = -uy_a, ux_a
                # Two parallel slanted slashes (—//—>) centered on the shaft
                sl_dx = ux_a * 2.8 + nx_a * 6.0
                sl_dy = uy_a * 2.8 + ny_a * 6.0
                for sgn in (-1.0, 1.0):
                    cx_s = mx + sgn * ux_a * 2.6
                    cy_s = my + sgn * uy_a * 2.6
                    cross_lines.append((cx_s - sl_dx, cy_s - sl_dy, cx_s + sl_dx, cy_s + sl_dy, col_hex, max(1.4, line_width)))

        badges_out: List[Dict[str, Any]] = []
        if badge is not None and shafts:
            sh0_b = shafts[0]
            bx1, by1 = sh0_b["tail"]
            bx2, by2 = sh0_b["head"]
            dx_b, dy_b = bx2 - bx1, by2 - by1
            L_b = math.hypot(dx_b, dy_b) or 1.0
            nx_b, ny_b = dy_b / L_b, -dx_b / L_b
            badges_out = _make_badge_specs(
                badge,
                default_t=badge_t,
                default_style=badge_style,
                default_fill=badge_fill,
                default_color=badge_color,
                default_border=badge_border,
                default_size=badge_size,
                default_offset=badge_offset,
                point_fn=lambda tv: (bx1 + tv * dx_b, by1 + tv * dy_b),
                normal_fn=lambda _tv: (nx_b, ny_b),
            )

        if st != "parallel_2" and not (paths is not None and len(paths) >= 2):
            mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
            is_diag = abs(y2 - y1) > 12.0 and abs(x2 - x1) > 12.0
            nogo_extra = 4.5 if cross_lines else 0.0
            if badges_out:
                nogo_extra = max(nogo_extra, max(float(b["ry"]) for b in badges_out) + 1.5)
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

        item_id = self._alloc_item_id("arrow", name)
        item = _ArrowItem(
            shafts,
            labels,
            cross_lines=cross_lines,
            badges=badges_out,
            name=name,
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
            style=st,
            color=col_hex,
            label_size=label_size,
            explicit_label_size=explicit_lsz,
            line_width=line_width,
            head_size=head_size,
            line_gap=line_gap,
            parallel_sep=parallel_sep,
            above_text=above,
            below_text=below,
            paths=[dict(p) for p in paths] if paths is not None else None,
            src_id=src_id,
            dst_id=dst_id,
            label_dx=label_dx,
            label_dy_above=label_dy_above,
            label_dy_below=label_dy_below,
        )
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
        semantic_role: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
        arrow_name: Optional[str] = None,
        arrow_role: Optional[str] = "reaction_arrow",
    ) -> ItemHandle:
        """Auto-measure arrow condition text, place `next_mol` aligned on `src.ring_cy`, optionally bracket, and draw arrow."""
        eff_lsz = float(self._default_text_size() if label_size is None else label_size)
        text_w = 0.0
        for raw_txt, sz in ((above, eff_lsz), (below, eff_lsz)):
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
                p_sz = float(p_entry.get("label_size", eff_lsz))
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
            semantic_role=semantic_role,
            tags=tags,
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
                semantic_role=semantic_role or "bracket",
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
            name=arrow_name,
            semantic_role=arrow_role,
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
        semantic_role: Optional[str] = "curved_arrow",
        tags: Optional[Sequence[str]] = None,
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

        item_id = self._alloc_item_id("curved_arrow", name)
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
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
        )
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    def _resolve_arc_endpoint(
        self,
        ep: Any,
        other_xy: Tuple[float, float],
        pad: float,
    ) -> Tuple[float, float]:
        """Resolve an arc_arrow endpoint: exact (x, y), (arc, t), (mol, site), or handle bbox boundary + pad."""
        if _is_handle(ep) or isinstance(ep, str):
            h = self.resolve(ep)
            bx0, by0, bx1, by1 = h.bbox
            cx, cy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
            dx, dy = other_xy[0] - cx, other_xy[1] - cy
            ln = math.hypot(dx, dy)
            if ln < 1e-4:
                return (cx, cy)
            ux, uy = dx / ln, dy / ln
            hw = max(4.0, 0.5 * (bx1 - bx0)) + float(pad)
            hh = max(4.0, 0.5 * (by1 - by0)) + float(pad)
            tx = hw / abs(ux) if abs(ux) > 1e-6 else 1e9
            ty = hh / abs(uy) if abs(uy) > 1e-6 else 1e9
            t_hit = min(tx, ty)
            return (cx + ux * t_hit, cy + uy * t_hit)
        return self._resolve_anchor_xy(ep)

    def arc_arrow(
        self,
        src: Any,
        dst: Any,
        *,
        sagitta: Optional[float] = None,
        bulge: Optional[float] = None,
        cw: bool = True,
        style: str = "full",
        arrowhead: Optional[str] = None,
        tail_head: str = "",
        dashed: bool = False,
        color: str = "black",
        line_width: float = 1.45,
        head_size: int = 850,
        pad: float = 10.0,
        label: Optional[str] = None,
        label_t: float = 0.5,
        label_offset: float = 14.0,
        label_side: str = "outside",
        label_color: Optional[str] = None,
        label_size: Optional[float] = None,
        label_bold: bool = False,
        badge: Optional[Union[str, Dict[str, Any], Sequence[Any]]] = None,
        badge_t: float = 0.5,
        badge_style: str = "circle",
        badge_fill: str = "#111827",
        badge_color: str = "#FFFFFF",
        badge_border: Optional[str] = None,
        badge_size: float = 9.5,
        badge_offset: float = 0.0,
        name: Optional[str] = None,
        semantic_role: Optional[str] = "cycle_arc",
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Draw an exact analytic circular catalytic-cycle arc arrow from `src` to `dst`.

        Returns an ItemHandle supporting `.point(t)`, `.tangent(t)`, `.normal(t)`,
        and `.offset_point(t, dist)` for 0.00 pt seamless branching via `Canvas.branch_at(...)`.
        """
        raw_src_xy = self._resolve_anchor_xy(src)
        raw_dst_xy = self._resolve_anchor_xy(dst)
        x1, y1 = self._resolve_arc_endpoint(src, raw_dst_xy, pad)
        x2, y2 = self._resolve_arc_endpoint(dst, raw_src_xy, pad)

        dx, dy = x2 - x1, y2 - y1
        L = math.hypot(dx, dy)
        if L < 1e-4:
            raise ValueError("arc_arrow endpoints must be distinct.")

        eff_cw = bool(cw)
        if sagitta is not None:
            s_val = float(sagitta)
            if s_val < 0.0:
                eff_cw = not eff_cw
            h = max(1.0, abs(s_val))
        elif bulge is not None:
            b_val = float(bulge)
            if b_val < 0.0:
                eff_cw = not eff_cw
            h = max(1.0, abs(b_val) * L)
        else:
            h = max(4.0, 0.18 * L)

        mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
        R = (L * L / 4.0 + h * h) / (2.0 * h)
        d = R - h
        if eff_cw:
            cx, cy = mx + (-dy / L) * d, my + (dx / L) * d
        else:
            cx, cy = mx + (dy / L) * d, my + (-dx / L) * d

        ang1 = math.atan2(y1 - cy, x1 - cx)
        ang2 = math.atan2(y2 - cy, x2 - cx)
        if eff_cw:
            sweep = (ang2 - ang1) % (2.0 * math.pi)
            if sweep < 1e-6:
                sweep = 2.0 * math.pi
            cd_ang = -math.degrees(sweep)
        else:
            sweep = (ang1 - ang2) % (2.0 * math.pi)
            if sweep < 1e-6:
                sweep = 2.0 * math.pi
            cd_ang = math.degrees(sweep)

        st = str(style or "full").strip().lower()
        if arrowhead is not None:
            ah_low = str(arrowhead).strip().lower()
            if ah_low in ("", "none", "off", "false"):
                htype = "None"
            elif ah_low in ("halfleft", "half_left", "fishhook_left"):
                htype = "HalfLeft"
            elif ah_low in ("halfright", "half_right", "fishhook_right"):
                htype = "HalfRight"
            else:
                htype = "Full"
        elif st in ("none", "plain", "no_head"):
            htype = "None"
        elif st in ("fishhook", "half", "1e"):
            htype = "HalfLeft" if cd_ang < 0.0 else "HalfRight"
        elif st in ("fishhook_left", "half_left", "halfleft"):
            htype = "HalfLeft"
        elif st in ("fishhook_right", "half_right", "halfright"):
            htype = "HalfRight"
        else:
            htype = "Full"

        eff_dashed = bool(dashed) or ("dash" in st)
        item_id = self._alloc_item_id("arc_arrow", name)
        item = _CurvedArrowItem(
            tail=(x1, y1),
            head=(x2, y2),
            center=(cx, cy),
            radius=R,
            angular_size=cd_ang,
            head_type=htype,
            tail_type=str(tail_head or ""),
            dashed=eff_dashed,
            color=color,
            line_width=line_width,
            head_size=head_size,
            name=name,
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
        )

        if badge is not None:
            item.badges = _make_badge_specs(
                badge,
                default_t=badge_t,
                default_style=badge_style,
                default_fill=badge_fill,
                default_color=badge_color,
                default_border=badge_border,
                default_size=badge_size,
                default_offset=badge_offset,
                point_fn=item.point,
                normal_fn=item.normal,
            )

        if label is not None and str(label).strip():
            lsz = float(label_size if label_size is not None else self._default_text_size())
            lcol = normalize_hex_color(label_color if label_color is not None else color)
            lspans = parse_workbench_text(
                str(label),
                default_color=lcol,
                default_bold=bool(label_bold),
                default_size=lsz,
            )
            eff_loff = float(label_offset)
            if item.badges and abs(float(label_t) - float(badge_t)) < 0.22:
                eff_loff = max(eff_loff, max(float(b["ry"]) for b in item.badges) + 8.0)
            lx, ly = item.offset_point(label_t, dist=eff_loff, side=label_side)
            nx, ny = item.normal(label_t)
            sgn_n = -1.0 if str(label_side or "outside").strip().lower() in ("inside", "in", "inner") else 1.0
            nx, ny = sgn_n * nx, sgn_n * ny
            if nx > 0.35:
                l_just = "Left"
            elif nx < -0.35:
                l_just = "Right"
            else:
                l_just = "Center"
            ly_adj = ly + (0.34 * lsz if abs(ny) < 0.55 else (0.72 * lsz if ny > 0.0 else -0.10 * lsz))
            item.labels.append(_TextItem(lspans, lx, ly_adj, just=l_just, size=lsz))

        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    def branch_at(
        self,
        arc: Union[ItemHandle, str],
        t: float = 0.5,
        *,
        to: Any = None,
        dst: Any = None,
        from_pt: Any = None,
        src: Any = None,
        direction: str = "auto",
        sagitta: Optional[float] = None,
        bulge: Optional[float] = None,
        cw: Optional[bool] = None,
        style: str = "full",
        arrowhead: Optional[str] = None,
        dashed: bool = False,
        color: Optional[str] = None,
        line_width: Optional[float] = None,
        head_size: Optional[int] = None,
        pad: float = 10.0,
        label: Optional[str] = None,
        label_t: float = 0.5,
        label_offset: float = 14.0,
        label_side: str = "outside",
        label_color: Optional[str] = None,
        label_size: Optional[float] = None,
        label_bold: bool = False,
        badge: Optional[Union[str, Dict[str, Any]]] = None,
        badge_t: float = 0.5,
        badge_style: str = "circle",
        badge_fill: str = "#111827",
        badge_color: str = "#FFFFFF",
        badge_border: Optional[str] = None,
        badge_size: float = 9.5,
        badge_offset: float = 0.0,
        name: Optional[str] = None,
        semantic_role: Optional[str] = "cycle_branch",
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Create a 0.00 pt coincident circular branch exiting from or entering `arc` at parameter `t` in [0, 1].

        When `cw` is omitted, automatically picks the tangent-aligned curvature side so the branch peels
        off or merges smoothly with the parent arc's tangent vector at `arc.point(t)`.
        """
        arc_h = self.resolve(arc)
        if not isinstance(arc_h, ItemHandle) or not isinstance(arc_h._item, _CurvedArrowItem):
            raise TypeError(f"Canvas.branch_at expects an arc_arrow/curved_arrow handle, got {arc!r}.")
        parent_it: _CurvedArrowItem = arc_h._item
        p_junc = parent_it.point(float(t))
        tx, ty = parent_it.tangent(float(t))

        eff_to = to if to is not None else dst
        eff_from = from_pt if from_pt is not None else src
        dir_low = str(direction or "auto").strip().lower()
        if dir_low == "auto":
            if eff_to is not None and eff_from is None:
                is_exit = True
            elif eff_from is not None and eff_to is None:
                is_exit = False
            else:
                raise ValueError("Canvas.branch_at requires either `to`/`dst` (exit branch) or `from_pt`/`src` (enter branch).")
        elif dir_low in ("exit", "out", "leave", "product"):
            if eff_to is None:
                raise ValueError("Canvas.branch_at(..., direction='exit') requires `to`/`dst`.")
            is_exit = True
        elif dir_low in ("enter", "in", "merge", "reactant", "substrate"):
            if eff_from is None:
                raise ValueError("Canvas.branch_at(..., direction='enter') requires `from_pt`/`src`.")
            is_exit = False
        else:
            raise ValueError(f"Unsupported branch direction {direction!r}; use 'exit', 'enter', or 'auto'.")

        eff_col = color if color is not None else parent_it.color
        eff_lw = float(line_width if line_width is not None else parent_it.line_width)
        eff_hs = int(head_size if head_size is not None else parent_it.head_size)

        if is_exit:
            target_xy = self._resolve_arc_endpoint(eff_to, p_junc, pad)
            if cw is None:
                dx, dy = target_xy[0] - p_junc[0], target_xy[1] - p_junc[1]
                eff_cw = (tx * dy - ty * dx) >= 0.0
            else:
                eff_cw = bool(cw)
            eff_ah = arrowhead if arrowhead is not None else "Full"
            return self.arc_arrow(
                p_junc,
                target_xy,
                sagitta=sagitta,
                bulge=bulge,
                cw=eff_cw,
                style=style,
                arrowhead=eff_ah,
                dashed=dashed,
                color=eff_col,
                line_width=eff_lw,
                head_size=eff_hs,
                pad=0.0,
                label=label,
                label_t=label_t,
                label_offset=label_offset,
                label_side=label_side,
                label_color=label_color,
                label_size=label_size,
                label_bold=label_bold,
                badge=badge,
                badge_t=badge_t,
                badge_style=badge_style,
                badge_fill=badge_fill,
                badge_color=badge_color,
                badge_border=badge_border,
                badge_size=badge_size,
                badge_offset=badge_offset,
                name=name,
                semantic_role=semantic_role,
                tags=tags,
            )

        start_xy = self._resolve_arc_endpoint(eff_from, p_junc, pad)
        if cw is None:
            dx, dy = p_junc[0] - start_xy[0], p_junc[1] - start_xy[1]
            eff_cw = (dx * ty - dy * tx) >= 0.0
        else:
            eff_cw = bool(cw)
        eff_ah = arrowhead if arrowhead is not None else "None"
        return self.arc_arrow(
            start_xy,
            p_junc,
            sagitta=sagitta,
            bulge=bulge,
            cw=eff_cw,
            style=style,
            arrowhead=eff_ah,
            dashed=dashed,
            color=eff_col,
            line_width=eff_lw,
            head_size=eff_hs,
            pad=0.0,
            label=label,
            label_t=label_t,
            label_offset=label_offset,
            label_side=label_side,
            label_color=label_color,
            label_size=label_size,
            label_bold=label_bold,
            badge=badge,
            badge_t=badge_t,
            badge_style=badge_style,
            badge_fill=badge_fill,
            badge_color=badge_color,
            badge_border=badge_border,
            badge_size=badge_size,
            badge_offset=badge_offset,
            name=name,
            semantic_role=semantic_role,
            tags=tags,
        )

    branch_from = branch_at

    # ------------------------------------------------------------------
    # 5b. High-Level Catalytic Cycles (Single, Dual Figure-8, Tangent, Relay)
    # ------------------------------------------------------------------

    def _place_cycle_node(
        self,
        spec: Any,
        xy: Tuple[float, float],
        *,
        default_color: str = "black",
        font: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> HandleLike:
        """Resolve or create a catalytic cycle node centered cleanly at `xy`."""
        px, py = float(xy[0]), float(xy[1])
        if _is_handle(spec):
            return spec
        if isinstance(spec, Mol):
            return self.place(spec, align_cx=px, align_y=py, semantic_role="cycle_node", tags=tags)
        if isinstance(spec, str):
            s_val = spec.strip()
            if s_val in self._named:
                return self._named[s_val]
            if s_val in self._by_id:
                return self._by_id[s_val]
            sz = self._default_text_size()
            return self.text(
                s_val,
                at=(px, py + 0.34 * sz),
                just="Center",
                size=sz,
                bold=True,
                color=default_color,
                font=font,
                semantic_role="cycle_node",
                tags=tags,
            )
        if isinstance(spec, dict):
            if spec.get("handle") is not None:
                return self.resolve(spec["handle"])
            n_name = spec.get("name") or spec.get("as")
            n_col = str(spec.get("color", default_color))
            n_font = spec.get("font") or font
            n_sz = float(spec["size"]) if spec.get("size") is not None else self._default_text_size()
            n_bold = bool(spec.get("bold", True))
            if spec.get("mol") is not None and isinstance(spec["mol"], Mol):
                hm = self.place(
                    spec["mol"],
                    name=str(n_name) if (n_name and not spec.get("caption") and not spec.get("box")) else None,
                    align_cx=px,
                    align_y=py,
                    semantic_role="cycle_node",
                    tags=tags,
                )
                parts: List[HandleLike] = [hm]
                if spec.get("caption"):
                    hc = self.text(
                        str(spec["caption"]),
                        below=hm,
                        gap=float(spec.get("caption_gap", 5.0)),
                        size=float(spec.get("caption_size", max(9.5, n_sz - 1.0))),
                        bold=bool(spec.get("caption_bold", True)),
                        color=str(spec.get("caption_color", n_col)),
                        font=n_font,
                    )
                    parts.append(hc)
                if spec.get("box"):
                    hb = self.box(
                        parts,
                        padding=float(spec.get("padding", 8.0)),
                        fill=spec.get("fill", "#FFFFFF"),
                        border=spec.get("border", "#94A3B8"),
                        rounded=bool(spec.get("rounded", True)),
                        layer="background",
                    )
                    parts = [hb, *parts]
                return parts[0] if len(parts) == 1 else self.group(parts, name=str(n_name) if n_name else None)
            lbl = str(spec.get("text") or spec.get("label") or "").strip()
            if spec.get("sphere"):
                return self.sphere(
                    at=(px, py),
                    label=lbl or None,
                    radius=float(spec["radius"]) if spec.get("radius") is not None else None,
                    color=str(spec.get("fill") or spec.get("sphere_color") or "#E6D5F7"),
                    border=spec.get("border"),
                    label_color=str(spec.get("label_color", n_col)),
                    label_size=n_sz,
                    label_bold=n_bold,
                    name=str(n_name) if n_name else None,
                    semantic_role="cycle_node",
                    tags=tags,
                )
            if spec.get("box") or spec.get("fill") is not None or spec.get("border") is not None:
                return self.box(
                    at=(px, py),
                    width=float(spec["width"]) if spec.get("width") is not None else None,
                    height=float(spec["height"]) if spec.get("height") is not None else None,
                    pad_x=float(spec.get("pad_x", 10.0)),
                    pad_y=float(spec.get("pad_y", 6.0)),
                    fill=spec.get("fill", "#FFFFFF"),
                    border=spec.get("border", "#334155"),
                    line_width=float(spec.get("line_width", 1.25)),
                    rounded=bool(spec.get("rounded", True)),
                    layer="foreground",
                    label=lbl or None,
                    label_pos="center",
                    label_color=str(spec.get("label_color", n_col)),
                    label_size=n_sz,
                    label_bold=n_bold,
                    font=n_font,
                    name=str(n_name) if n_name else None,
                    semantic_role="cycle_node",
                    tags=tags,
                )
            return self.text(
                lbl,
                at=(px, py + 0.34 * n_sz),
                just="Center",
                size=n_sz,
                bold=n_bold,
                color=n_col,
                font=n_font,
                name=str(n_name) if n_name else None,
                semantic_role="cycle_node",
                tags=tags,
            )
        raise ValueError(f"Unsupported catalytic cycle node spec: {spec!r}")

    def cycle(
        self,
        nodes: Sequence[Any],
        *,
        center: Tuple[float, float] = (0.0, 0.0),
        radius: float = 108.0,
        rx: Optional[float] = None,
        ry: Optional[float] = None,
        start_angle: float = -90.0,
        cw: bool = True,
        steps: Optional[Sequence[Optional[Dict[str, Any]]]] = None,
        title: Optional[str] = None,
        title_color: str = "black",
        title_size: Optional[float] = None,
        title_bold: bool = True,
        bg_fill: Optional[str] = None,
        bg_opacity: float = 0.14,
        bg_border: Optional[str] = None,
        bg_dashed: bool = False,
        bg_scale: float = 0.90,
        color: str = "black",
        line_width: float = 1.55,
        head_size: int = 850,
        pad: float = 10.0,
        font: Optional[str] = None,
        name: Optional[str] = None,
        semantic_role: Optional[str] = "catalytic_cycle",
        tags: Optional[Sequence[str]] = None,
    ) -> GroupHandle:
        """Build a publication-grade circular/elliptical catalytic cycle with exact arc alignment, badges, and branches."""
        if len(nodes) < 2:
            raise ValueError("Canvas.cycle requires at least 2 nodes.")
        cx, cy = float(center[0]), float(center[1])
        r_x = float(rx if rx is not None else radius)
        r_y = float(ry if ry is not None else radius)
        n_nodes = len(nodes)
        step_deg = (360.0 / float(n_nodes)) * (1.0 if cw else -1.0)

        members: List[HandleLike] = []
        if bg_fill or bg_border:
            bg_h = self.box(
                at=(cx, cy),
                width=2.0 * r_x * float(bg_scale),
                height=2.0 * r_y * float(bg_scale),
                shape="oval",
                fill=bg_fill,
                fill_opacity=bg_opacity,
                border=bg_border,
                line_width=1.0 if bg_border else 0.0,
                dashed=bg_dashed,
                layer="background",
                semantic_role="cycle_backdrop",
                tags=tags,
            )
            members.append(bg_h)

        node_handles: List[HandleLike] = []
        node_angles: List[float] = []
        for i, n_spec in enumerate(nodes):
            if isinstance(n_spec, dict) and n_spec.get("angle") is not None:
                ang_d = float(n_spec["angle"])
            else:
                ang_d = float(start_angle) + i * step_deg
            rad = math.radians(ang_d)
            px, py = cx + r_x * math.cos(rad), cy + r_y * math.sin(rad)
            is_existing = _is_handle(n_spec) or (isinstance(n_spec, str) and (n_spec.strip() in self._named or n_spec.strip() in self._by_id)) or (isinstance(n_spec, dict) and n_spec.get("handle") is not None)
            nh = self._place_cycle_node(n_spec, (px, py), default_color=color, font=font, tags=tags)
            if is_existing:
                ang_d = math.degrees(math.atan2((nh.cy - cy) / max(1.0, r_y), (nh.cx - cx) / max(1.0, r_x)))
            node_handles.append(nh)
            node_angles.append(ang_d)
            if not is_existing:
                members.append(nh)

        arc_handles: List[ItemHandle] = []
        branch_handles: List[HandleLike] = []
        steps_list = list(steps or [])
        for i in range(n_nodes):
            h_src = node_handles[i]
            h_dst = node_handles[(i + 1) % n_nodes]
            st_cfg = dict(steps_list[i]) if (i < len(steps_list) and isinstance(steps_list[i], dict)) else {}

            a1 = node_angles[i]
            a2 = node_angles[(i + 1) % n_nodes]
            if cw:
                sweep_d = (a2 - a1) % 360.0
                if sweep_d < 1.0:
                    sweep_d = 360.0 / float(n_nodes)
                mid_a = math.radians(a1 + 0.5 * sweep_d)
            else:
                sweep_d = (a1 - a2) % 360.0
                if sweep_d < 1.0:
                    sweep_d = 360.0 / float(n_nodes)
                mid_a = math.radians(a1 - 0.5 * sweep_d)
            p_mid = (cx + r_x * math.cos(mid_a), cy + r_y * math.sin(mid_a))

            # Trim source/destination endpoints along the outward chord toward orbital midpoint p_mid
            ep_pad = float(st_cfg.get("pad", pad))
            p1 = self._resolve_arc_endpoint(h_src, p_mid, ep_pad)
            p2 = self._resolve_arc_endpoint(h_dst, p_mid, ep_pad)
            chord_dx, chord_dy = p2[0] - p1[0], p2[1] - p1[1]
            chord_L = math.hypot(chord_dx, chord_dy)
            if chord_L < 4.0:
                continue
            mx_c, my_c = 0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1])
            # Outward unit normal for screen y-down arc sweeping cw vs ccw
            if cw:
                onx, ony = chord_dy / chord_L, -chord_dx / chord_L
            else:
                onx, ony = -chord_dy / chord_L, chord_dx / chord_L
            proj_sag = (p_mid[0] - mx_c) * onx + (p_mid[1] - my_c) * ony
            eff_sag = float(st_cfg["sagitta"]) if st_cfg.get("sagitta") is not None else max(6.0, proj_sag)
            eff_bulge = float(st_cfg["bulge"]) if st_cfg.get("bulge") is not None else None
            if eff_bulge is not None:
                eff_sag = None  # let explicit bulge win

            arc_h = self.arc_arrow(
                p1,
                p2,
                sagitta=eff_sag,
                bulge=eff_bulge,
                cw=bool(st_cfg.get("cw", cw)),
                style=str(st_cfg.get("style", "full")),
                arrowhead=st_cfg.get("arrowhead"),
                tail_head=str(st_cfg.get("tail_head", "")),
                dashed=bool(st_cfg.get("dashed", False)),
                color=str(st_cfg.get("color", color)),
                line_width=float(st_cfg.get("line_width", line_width)),
                head_size=int(st_cfg.get("head_size", head_size)),
                pad=0.0,
                label=st_cfg.get("label"),
                label_t=float(st_cfg.get("label_t", 0.5)),
                label_offset=float(st_cfg.get("label_offset", 14.0)),
                label_side=str(st_cfg.get("label_side", "outside")),
                label_color=st_cfg.get("label_color"),
                label_size=float(st_cfg["label_size"]) if st_cfg.get("label_size") is not None else None,
                label_bold=bool(st_cfg.get("label_bold", False)),
                badge=st_cfg.get("badge"),
                badge_t=float(st_cfg.get("badge_t", 0.5)),
                badge_style=str(st_cfg.get("badge_style", "circle")),
                badge_fill=str(st_cfg.get("badge_fill", "#111827")),
                badge_color=str(st_cfg.get("badge_color", "#FFFFFF")),
                badge_border=st_cfg.get("badge_border"),
                badge_size=float(st_cfg.get("badge_size", 9.5)),
                badge_offset=float(st_cfg.get("badge_offset", 0.0)),
                name=st_cfg.get("name"),
                semantic_role="cycle_arc",
                tags=tags,
            )
            arc_handles.append(arc_h)
            members.append(arc_h)

            # Optional entering / exiting branches attached seamlessly to this arc
            br_specs: List[Tuple[str, Dict[str, Any]]] = []
            if isinstance(st_cfg.get("in_branch"), dict):
                br_specs.append(("enter", st_cfg["in_branch"]))
            elif isinstance(st_cfg.get("in_branch"), str):
                br_specs.append(("enter", {"label": st_cfg["in_branch"]}))
            if isinstance(st_cfg.get("out_branch"), dict):
                br_specs.append(("exit", st_cfg["out_branch"]))
            elif isinstance(st_cfg.get("out_branch"), str):
                br_specs.append(("exit", {"label": st_cfg["out_branch"]}))
            for extra_br in st_cfg.get("branches") or ():
                if isinstance(extra_br, dict):
                    br_specs.append((str(extra_br.get("direction", "exit")), extra_br))

            for br_dir, br_cfg in br_specs:
                t_b = float(br_cfg.get("t", 0.38 if br_dir == "enter" else 0.62))
                dist_b = float(br_cfg.get("dist", 42.0))
                tx_b, ty_b = arc_h.tangent(t_b)
                tang_shift = float(br_cfg.get("tang_shift", -18.0 if br_dir == "enter" else 18.0))
                bx_p, by_p = arc_h.offset_point(t_b, dist=dist_b, side=str(br_cfg.get("side", "outside")))
                bx_p += tx_b * tang_shift
                by_p += ty_b * tang_shift
                if br_cfg.get("target") is not None:
                    sp_h = self.resolve(br_cfg["target"])
                elif br_cfg.get("mol") is not None:
                    sp_h = self._place_cycle_node(br_cfg, (bx_p, by_p), default_color=str(br_cfg.get("color", color)), font=font, tags=tags)
                    members.append(sp_h)
                else:
                    br_lbl = str(br_cfg.get("text") or br_cfg.get("label") or "").strip()
                    sp_h = self._place_cycle_node(
                        {"text": br_lbl, "color": br_cfg.get("text_color") or br_cfg.get("color") or color, "size": br_cfg.get("size"), "bold": br_cfg.get("bold", False), "box": br_cfg.get("box", False), "sphere": br_cfg.get("sphere", False), "fill": br_cfg.get("fill")},
                        (bx_p, by_p),
                        default_color=color,
                        font=font,
                        tags=tags,
                    )
                    members.append(sp_h)
                br_arc = self.branch_at(
                    arc_h,
                    t_b,
                    to=sp_h if br_dir in ("exit", "out") else None,
                    from_pt=sp_h if br_dir in ("enter", "in") else None,
                    direction="exit" if br_dir in ("exit", "out") else "enter",
                    bulge=float(br_cfg["bulge"]) if br_cfg.get("bulge") is not None else 0.22,
                    color=br_cfg.get("arrow_color") or br_cfg.get("color"),
                    dashed=bool(br_cfg.get("dashed", False)),
                    pad=float(br_cfg.get("pad", 8.0)),
                    label=br_cfg.get("arc_label"),
                    tags=tags,
                )
                branch_handles.append(br_arc)
                members.append(br_arc)

        if title and str(title).strip():
            tsz = float(title_size if title_size is not None else max(11.0, self._default_text_size()))
            h_t = self.text(
                str(title).strip(),
                at=(cx, cy + 0.34 * tsz),
                just="Center",
                size=tsz,
                bold=title_bold,
                color=title_color,
                font=font,
                semantic_role="cycle_title",
                tags=tags,
            )
            members.append(h_t)

        gh = self.group(members, name=name)
        gh.nodes = node_handles  # type: ignore[attr-defined]
        gh.arcs = arc_handles  # type: ignore[attr-defined]
        gh.branches = branch_handles  # type: ignore[attr-defined]
        gh.center = (cx, cy)  # type: ignore[attr-defined]
        return gh

    def dual_cycle(
        self,
        left: Dict[str, Any],
        right: Dict[str, Any],
        *,
        shared: Optional[Any] = None,
        mode: str = "auto",
        center: Tuple[float, float] = (0.0, 0.0),
        gap: float = 52.0,
        bridge: Optional[Union[Dict[str, Any], Sequence[Dict[str, Any]]]] = None,
        font: Optional[str] = None,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> GroupHandle:
        """Build interlocking figure-8 (shared-node) or tangent SET/HAT-bridged dual catalytic cycles."""
        cx, cy = float(center[0]), float(center[1])
        m_k = str(mode or "auto").strip().lower()
        if m_k == "auto":
            m_k = "shared" if shared is not None else "tangent"

        r_l = float(left.get("rx", left.get("radius", 96.0)))
        r_r = float(right.get("rx", right.get("radius", 96.0)))
        members: List[HandleLike] = []
        shared_h: Optional[HandleLike] = None
        bridge_handles: List[ItemHandle] = []

        if m_k == "shared":
            if shared is None:
                raise ValueError("Canvas.dual_cycle(mode='shared') requires `shared` node.")
            shared_h = self._place_cycle_node(shared, (cx, cy), font=font, tags=tags)
            members.append(shared_h)
            c_l = (cx - r_l, cy)
            c_r = (cx + r_r, cy)
            l_cfg = dict(left)
            r_cfg = dict(right)
            l_nodes = [shared_h, *list(l_cfg.pop("nodes", []))]
            r_nodes = [shared_h, *list(r_cfg.pop("nodes", []))]
            l_cfg.setdefault("center", c_l)
            l_cfg.setdefault("start_angle", 0.0)
            l_cfg.setdefault("cw", True)
            r_cfg.setdefault("center", c_r)
            r_cfg.setdefault("start_angle", 180.0)
            r_cfg.setdefault("cw", False)
            if font and "font" not in l_cfg:
                l_cfg["font"] = font
            if font and "font" not in r_cfg:
                r_cfg["font"] = font
            gh_l = self.cycle(l_nodes, tags=tags, **l_cfg)
            gh_r = self.cycle(r_nodes, tags=tags, **r_cfg)
            members.extend([gh_l, gh_r])
        else:
            c_l = (cx - r_l - 0.5 * float(gap), cy)
            c_r = (cx + r_r + 0.5 * float(gap), cy)
            l_cfg = dict(left)
            r_cfg = dict(right)
            l_nodes = list(l_cfg.pop("nodes", []))
            r_nodes = list(r_cfg.pop("nodes", []))
            l_cfg.setdefault("center", c_l)
            l_cfg.setdefault("start_angle", -90.0)
            l_cfg.setdefault("cw", True)
            r_cfg.setdefault("center", c_r)
            r_cfg.setdefault("start_angle", -90.0)
            r_cfg.setdefault("cw", True)
            if font and "font" not in l_cfg:
                l_cfg["font"] = font
            if font and "font" not in r_cfg:
                r_cfg["font"] = font
            gh_l = self.cycle(l_nodes, tags=tags, **l_cfg)
            gh_r = self.cycle(r_nodes, tags=tags, **r_cfg)

            # Enforce true visual clearance >= gap between left and right cycle bounding boxes
            cur_gap = gh_r.left - gh_l.right
            req_gap = max(float(gap), 72.0 if bridge else float(gap))
            if cur_gap < req_gap:
                shift_x = req_gap - cur_gap
                self.move(gh_r, dx=shift_x, dy=0.0)
                if hasattr(gh_r, "center"):
                    gh_r.center = (gh_r.center[0] + shift_x, gh_r.center[1])  # type: ignore[attr-defined]
            members.extend([gh_l, gh_r])

            br_list: List[Dict[str, Any]] = []
            if isinstance(bridge, dict):
                br_list = [bridge]
            elif isinstance(bridge, (list, tuple)):
                br_list = [dict(b) for b in bridge if isinstance(b, dict)]
            elif bridge is None:
                br_list = []

            x_l_edge = gh_l.right
            x_r_edge = gh_r.left
            mid_cy = 0.5 * (gh_l.cy + gh_r.cy)
            for bi, bcfg in enumerate(br_list):
                dy_b = float(bcfg.get("dy", (bi - 0.5 * (len(br_list) - 1)) * 28.0 if len(br_list) > 1 else 0.0))
                x_left = x_l_edge + float(bcfg.get("pad_left", 10.0))
                x_right = x_r_edge - float(bcfg.get("pad_right", 10.0))
                if x_right <= x_left + 16.0:
                    xm = 0.5 * (x_l_edge + x_r_edge)
                    x_left, x_right = xm - 22.0, xm + 22.0
                b_dir = str(bcfg.get("direction", "right")).strip().lower()
                p_s = (x_left, mid_cy + dy_b) if b_dir != "left" else (x_right, mid_cy + dy_b)
                p_d = (x_right, mid_cy + dy_b) if b_dir != "left" else (x_left, mid_cy + dy_b)
                raw_badge = bcfg.get("badge")
                raw_above = bcfg.get("above") if bcfg.get("above") is not None else bcfg.get("label")
                if raw_badge and raw_above and str(raw_badge).strip() == str(raw_above).strip():
                    raw_above = None
                bh = self.arrow(
                    p_s,
                    p_d,
                    above=raw_above,
                    below=bcfg.get("below"),
                    style=str(bcfg.get("style", "eq" if b_dir == "both" else "solid")),
                    color=str(bcfg.get("color", "#000000")),
                    line_width=float(bcfg.get("line_width", 1.45)),
                    badge=raw_badge,
                    badge_style=str(bcfg.get("badge_style", "pill")),
                    badge_fill=str(bcfg.get("badge_fill", "#111827")),
                    badge_color=str(bcfg.get("badge_color", "#FFFFFF")),
                    tags=tags,
                )
                bridge_handles.append(bh)
                members.append(bh)

        gh = self.group(members, name=name)
        gh.left_cycle = gh_l  # type: ignore[attr-defined]
        gh.right_cycle = gh_r  # type: ignore[attr-defined]
        gh.shared_node = shared_h  # type: ignore[attr-defined]
        gh.bridges = bridge_handles  # type: ignore[attr-defined]
        return gh

    # ------------------------------------------------------------------
    # 5c. Non-Covalent / NMR Arcs, Multi-Branch & Radial Topologies, Icons, PES & Scale Axis, Bio-Cartoons
    # ------------------------------------------------------------------

    def _spec_to_vector_drawing(
        self,
        spec: Dict[str, Any],
        *,
        at: Optional[Any] = None,
        right_of: Optional[HandleLike] = None,
        left_of: Optional[HandleLike] = None,
        below: Optional[HandleLike] = None,
        above: Optional[HandleLike] = None,
        align_cx: Optional[Union[HandleLike, float, int]] = None,
        align_y: Optional[Union[HandleLike, float, int]] = None,
        align_left: Optional[Union[HandleLike, float, int]] = None,
        align_x: str = "center",
        gap: float = 16.0,
        center_at: bool = False,
        name: Optional[str] = None,
        semantic_role: str = "vector_drawing",
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Instantiate and position a `_VectorDrawingItem` from a pure-vector builder spec dict."""
        text_items: List[_TextItem] = []
        for ts in spec.get("texts") or ():
            if isinstance(ts, _TextItem):
                text_items.append(ts)
            elif isinstance(ts, dict):
                t_sz = float(ts.get("size", 9.5))
                t_col = normalize_hex_color(str(ts.get("color", "#000000")))
                t_bold = bool(ts.get("bold", False))
                t_it = bool(ts.get("italic", False))
                t_ff = normalize_font_name(ts.get("font_family"))
                t_raw = str(ts.get("content", ""))
                spans = parse_workbench_text(
                    t_raw,
                    default_color=t_col,
                    default_bold=t_bold,
                    default_italic=t_it,
                    default_size=t_sz,
                    default_font=t_ff,
                    auto_chem=bool(ts.get("auto_chem", True)),
                )
                text_items.append(
                    _TextItem(
                        spans,
                        float(ts["x"]),
                        float(ts["y"]),
                        just=str(ts.get("just", "Center")),
                        size=t_sz,
                        raw_content=t_raw,
                        default_color=t_col,
                        default_bold=t_bold,
                        default_italic=t_it,
                        font_family=t_ff,
                    )
                )
        item_id = self._alloc_item_id(semantic_role, name)
        item = _VectorDrawingItem(
            rects=spec.get("rects") or [],
            ovals=spec.get("ovals") or [],
            polygons=spec.get("polygons") or [],
            curves=spec.get("curves") or [],
            lines=spec.get("lines") or [],
            arrows=spec.get("arrows") or [],
            texts=text_items,
            mols=spec.get("mols") or [],
            name=name,
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
        )

        x0, y0, x1, y1 = item.bbox()
        cur_cx, cur_cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        dx_m, dy_m = 0.0, 0.0
        if at is not None:
            ax, ay = self._resolve_anchor_xy(at)
            if center_at:
                dx_m, dy_m = ax - cur_cx, ay - cur_cy
            else:
                dx_m, dy_m = ax - x0, ay - y0
        elif right_of is not None:
            ref = self.resolve(right_of)
            dx_m = (ref.right + float(gap)) - x0
            dy_m = ref.cy - cur_cy
        elif left_of is not None:
            ref = self.resolve(left_of)
            dx_m = (ref.left - float(gap)) - x1
            dy_m = ref.cy - cur_cy
        elif below is not None:
            ref = self.resolve(below)
            dy_m = (ref.bottom + float(gap)) - y0
            ax_l = str(align_x or "center").strip().lower()
            if ax_l == "left":
                dx_m = ref.left - x0
            elif ax_l == "right":
                dx_m = ref.right - x1
            else:
                dx_m = ref.cx - cur_cx
        elif above is not None:
            ref = self.resolve(above)
            dy_m = (ref.top - float(gap)) - y1
            ax_l = str(align_x or "center").strip().lower()
            if ax_l == "left":
                dx_m = ref.left - x0
            elif ax_l == "right":
                dx_m = ref.right - x1
            else:
                dx_m = ref.cx - cur_cx

        if align_left is not None:
            tx = float(align_left) if isinstance(align_left, (int, float)) else self.resolve(align_left).left
            dx_m = tx - x0
        if align_cx is not None:
            tx = float(align_cx) if isinstance(align_cx, (int, float)) else self.resolve(align_cx).cx
            dx_m = tx - cur_cx
        if align_y is not None:
            ty = float(align_y) if isinstance(align_y, (int, float)) else self.resolve(align_y).cy
            dy_m = ty - cur_cy

        if abs(dx_m) > 1e-6 or abs(dy_m) > 1e-6:
            item.translate(dx_m, dy_m)

        self._items.append(item)
        h = ItemHandle(item, self)
        self._register_handle(h, name)
        return h

    def noncovalent(
        self,
        src: Any,
        dst: Any,
        *,
        kind: str = "hbond",
        color: Optional[str] = None,
        line_width: Optional[float] = None,
        bend: Optional[float] = None,
        bow: Optional[float] = None,
        dashed: Optional[bool] = None,
        double_headed: Optional[bool] = None,
        head_size: int = 620,
        trim: float = 4.0,
        label: Optional[str] = None,
        label_offset: float = 9.0,
        label_size: float = 9.0,
        label_color: Optional[str] = None,
        font: Optional[str] = None,
        name: Optional[str] = None,
        semantic_role: Optional[str] = "noncovalent",
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Draw H-bond/halogen/TS dashed interaction, red steric-clash zigzag, or ChemDraw-safe cubic-Bezier NOESY/HMBC arc."""
        from .diagrams import build_noncovalent_spec

        p1 = self._resolve_anchor_xy(src)
        p2 = self._resolve_anchor_xy(dst)
        eff_bend = bend if bend is not None else bow
        spec = build_noncovalent_spec(
            p1,
            p2,
            kind=kind,
            color=color,
            line_width=line_width,
            bend=eff_bend,
            dashed=dashed,
            double_headed=double_headed,
            head_size=head_size,
            trim=trim,
            label=label,
            label_offset=label_offset,
            label_size=label_size,
            label_color=label_color,
            font_family=font,
        )
        return self._spec_to_vector_drawing(
            spec,
            name=name,
            semantic_role=semantic_role or "noncovalent",
            tags=tags,
        )

    def noe_arc(
        self,
        src: Any,
        dst: Any,
        *,
        bow: Optional[float] = None,
        bend: Optional[float] = None,
        color: str = "#2563EB",
        dashed: bool = True,
        double_headed: bool = True,
        line_width: float = 1.25,
        head_size: int = 620,
        trim: float = 3.5,
        label: Optional[str] = None,
        label_offset: float = 9.0,
        label_size: float = 9.0,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """ChemDraw 19/22-safe double-headed curved NOESY/ROESY arc (cubic <curve> + straight tangent arrowheads)."""
        return self.noncovalent(
            src,
            dst,
            kind="noe",
            color=color,
            line_width=line_width,
            bend=bend if bend is not None else bow,
            dashed=dashed,
            double_headed=double_headed,
            head_size=head_size,
            trim=trim,
            label=label,
            label_offset=label_offset,
            label_size=label_size,
            name=name,
            semantic_role="noe_arc",
            tags=tags,
        )

    double_curved_arrow = noe_arc

    def fork(
        self,
        src: Union[HandleLike, str],
        targets: Sequence[Union[HandleLike, str]],
        *,
        labels: Optional[Sequence[Optional[Union[str, Dict[str, Any]]]]] = None,
        style: str = "elbow",
        color: str = "black",
        line_width: float = 1.4,
        gap: float = 16.0,
        stub_ratio: float = 0.35,
        label_size: Optional[float] = None,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> GroupHandle:
        """Draw a 1-to-N divergent reaction fork (elbow orthogonal bus or straight Y-rays)."""
        h_src = self.resolve(src)
        h_tgts = [self.resolve(t) for t in targets]
        if not h_tgts:
            raise ValueError("Canvas.fork requires at least one target handle.")
        st_k = str(style or "elbow").strip().lower()
        lbl_list = list(labels or [])
        members: List[HandleLike] = []

        def _parse_lbl(idx_l: int) -> Dict[str, Any]:
            if idx_l >= len(lbl_list) or lbl_list[idx_l] is None:
                return {}
            val = lbl_list[idx_l]
            return dict(val) if isinstance(val, dict) else {"above": str(val)}

        if st_k in ("straight", "y", "rays"):
            for i, ht in enumerate(h_tgts):
                lc = _parse_lbl(i)
                members.append(
                    self.arrow(
                        h_src,
                        ht,
                        above=lc.get("above"),
                        below=lc.get("below"),
                        style=str(lc.get("style", "solid")),
                        color=str(lc.get("color", color)),
                        line_width=float(lc.get("line_width", line_width)),
                        gap=gap,
                        label_size=label_size,
                        badge=lc.get("badge"),
                        tags=tags,
                    )
                )
            return self.group(members, name=name)

        # Orthogonal elbow bus: detect horizontal (targets right/left) vs vertical (targets below)
        avg_cx = sum(t.cx for t in h_tgts) / float(len(h_tgts))
        avg_cy = sum(t.cy for t in h_tgts) / float(len(h_tgts))
        if abs(avg_cx - h_src.cx) >= abs(avg_cy - h_src.cy):
            going_right = avg_cx >= h_src.cx
            x_start = (h_src.right + float(gap)) if going_right else (h_src.left - float(gap))
            x_edge = (min(t.left for t in h_tgts) - float(gap)) if going_right else (max(t.right for t in h_tgts) + float(gap))
            x_bus = x_start + float(stub_ratio) * (x_edge - x_start)
            ys = [t.ring_cy for t in h_tgts]
            y_src = h_src.ring_cy
            y_min, y_max = min(min(ys), y_src), max(max(ys), y_src)
            members.append(self.divider(x0=x_start, x1=x_bus, y=y_src, orient="h", color=color, line_width=line_width, tags=tags))
            members.append(self.divider(x=x_bus, y0=y_min, y1=y_max, orient="v", color=color, line_width=line_width, tags=tags))
            for i, ht in enumerate(h_tgts):
                lc = _parse_lbl(i)
                x_tip = (ht.left - float(gap)) if going_right else (ht.right + float(gap))
                members.append(
                    self.arrow(
                        (x_bus, ht.ring_cy),
                        (x_tip, ht.ring_cy),
                        above=lc.get("above"),
                        below=lc.get("below"),
                        style=str(lc.get("style", "solid")),
                        color=str(lc.get("color", color)),
                        line_width=float(lc.get("line_width", line_width)),
                        label_size=label_size,
                        badge=lc.get("badge"),
                        tags=tags,
                    )
                )
        else:
            going_down = avg_cy >= h_src.cy
            y_start = (h_src.bottom + float(gap)) if going_down else (h_src.top - float(gap))
            y_edge = (min(t.top for t in h_tgts) - float(gap)) if going_down else (max(t.bottom for t in h_tgts) + float(gap))
            y_bus = y_start + float(stub_ratio) * (y_edge - y_start)
            xs = [t.cx for t in h_tgts]
            x_src = h_src.cx
            x_min, x_max = min(min(xs), x_src), max(max(xs), x_src)
            members.append(self.divider(x=x_src, y0=y_start, y1=y_bus, orient="v", color=color, line_width=line_width, tags=tags))
            members.append(self.divider(x0=x_min, x1=x_max, y=y_bus, orient="h", color=color, line_width=line_width, tags=tags))
            for i, ht in enumerate(h_tgts):
                lc = _parse_lbl(i)
                y_tip = (ht.top - float(gap)) if going_down else (ht.bottom + float(gap))
                members.append(
                    self.arrow(
                        (ht.cx, y_bus),
                        (ht.cx, y_tip),
                        above=lc.get("above"),
                        below=lc.get("below"),
                        style=str(lc.get("style", "solid")),
                        color=str(lc.get("color", color)),
                        line_width=float(lc.get("line_width", line_width)),
                        label_size=label_size,
                        badge=lc.get("badge"),
                        tags=tags,
                    )
                )
        return self.group(members, name=name)

    def converge(
        self,
        sources: Sequence[Union[HandleLike, str]],
        dst: Union[HandleLike, str],
        *,
        above: Optional[str] = None,
        below: Optional[str] = None,
        style: str = "elbow",
        color: str = "black",
        line_width: float = 1.4,
        gap: float = 16.0,
        stub_ratio: float = 0.38,
        label_size: Optional[float] = None,
        badge: Optional[Any] = None,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> GroupHandle:
        """Draw an N-to-1 convergent reaction bus (orthogonal elbow or straight rays) into `dst`."""
        h_srcs = [self.resolve(s) for s in sources]
        h_dst = self.resolve(dst)
        if not h_srcs:
            raise ValueError("Canvas.converge requires at least one source handle.")
        st_k = str(style or "elbow").strip().lower()
        members: List[HandleLike] = []

        if st_k in ("straight", "y", "rays"):
            for i, hs in enumerate(h_srcs):
                members.append(
                    self.arrow(
                        hs,
                        h_dst,
                        above=above if i == 0 else None,
                        below=below if i == 0 else None,
                        color=color,
                        line_width=line_width,
                        gap=gap,
                        label_size=label_size,
                        badge=badge if i == 0 else None,
                        tags=tags,
                    )
                )
            return self.group(members, name=name)

        x_edge = max(s.right for s in h_srcs) + float(gap)
        x_end = h_dst.left - float(gap)
        x_bus = x_edge + float(stub_ratio) * max(18.0, x_end - x_edge)
        ys = [s.ring_cy for s in h_srcs]
        y_dst = h_dst.ring_cy
        y_min, y_max = min(min(ys), y_dst), max(max(ys), y_dst)
        for hs in h_srcs:
            members.append(self.divider(x0=hs.right + float(gap), x1=x_bus, y=hs.ring_cy, orient="h", color=color, line_width=line_width, tags=tags))
        members.append(self.divider(x=x_bus, y0=y_min, y1=y_max, orient="v", color=color, line_width=line_width, tags=tags))
        members.append(
            self.arrow(
                (x_bus, y_dst),
                (x_end, y_dst),
                above=above,
                below=below,
                color=color,
                line_width=line_width,
                label_size=label_size,
                badge=badge,
                tags=tags,
            )
        )
        return self.group(members, name=name)

    def radial(
        self,
        center_item: Any,
        items: Sequence[Any],
        *,
        center: Tuple[float, float] = (0.0, 0.0),
        radius: float = 148.0,
        rx: Optional[float] = None,
        ry: Optional[float] = None,
        start_angle: float = -90.0,
        cw: bool = True,
        arrow_mode: str = "out",
        color: str = "black",
        line_width: float = 1.4,
        pad: float = 12.0,
        orbit_border: Optional[str] = None,
        orbit_fill: Optional[str] = None,
        orbit_opacity: float = 0.08,
        orbit_dashed: bool = True,
        font: Optional[str] = None,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> GroupHandle:
        """Build a starburst / radial wheel divergent reaction scope around a central hub."""
        if not items:
            raise ValueError("Canvas.radial requires at least one outer item.")
        is_existing_hub = _is_handle(center_item) or (isinstance(center_item, str) and (center_item.strip() in self._named or center_item.strip() in self._by_id))
        hub_h = self._place_cycle_node(center_item, center, default_color=color, font=font, tags=tags)
        cx, cy = (hub_h.cx, hub_h.cy) if is_existing_hub else (float(center[0]), float(center[1]))
        r_x = float(rx if rx is not None else radius)
        r_y = float(ry if ry is not None else radius)

        members: List[HandleLike] = []
        if not is_existing_hub:
            members.append(hub_h)

        if orbit_border or orbit_fill:
            members.append(
                self.box(
                    at=(cx, cy),
                    width=2.0 * r_x * 0.62,
                    height=2.0 * r_y * 0.62,
                    shape="oval",
                    fill=orbit_fill,
                    fill_opacity=orbit_opacity,
                    border=orbit_border,
                    line_width=1.0 if orbit_border else 0.0,
                    dashed=orbit_dashed,
                    layer="background",
                    tags=tags,
                )
            )

        n_it = len(items)
        step_deg = (360.0 / float(n_it)) * (1.0 if cw else -1.0)
        mode_k = str(arrow_mode or "out").strip().lower()
        spoke_handles: List[HandleLike] = []
        arrow_handles: List[ItemHandle] = []

        # First place outer spokes at candidate radius, then auto-push outward if any spoke
        # leaves less than min_arrow_len (46 pt) clear shaft between hub and spoke boxes!
        min_arrow_len = 46.0
        spoke_angles: List[float] = []
        for i, raw_it in enumerate(items):
            ang_d = float(raw_it["angle"]) if (isinstance(raw_it, dict) and raw_it.get("angle") is not None) else (float(start_angle) + i * step_deg)
            spoke_angles.append(ang_d)
            rad = math.radians(ang_d)
            px, py = cx + r_x * math.cos(rad), cy + r_y * math.sin(rad)
            sp_h = self._place_cycle_node(raw_it, (px, py), default_color=color, font=font, tags=tags)
            spoke_handles.append(sp_h)

        # Compute uniform radial expansion factor so every ray has clean >= min_arrow_len shaft
        scale_push = 1.0
        if mode_k != "none":
            for sp_h, ang_d in zip(spoke_handles, spoke_angles):
                rad = math.radians(ang_d)
                ux_r, uy_r = math.cos(rad), math.sin(rad)
                p_hub_t = self._resolve_arc_endpoint(hub_h, (cx + ux_r * 500.0, cy + uy_r * 500.0), pad)
                p_sp_t = self._resolve_arc_endpoint(sp_h, (cx, cy), pad)
                d_hub = math.hypot(p_hub_t[0] - cx, p_hub_t[1] - cy)
                d_sp_half = math.hypot(p_sp_t[0] - sp_h.cx, p_sp_t[1] - sp_h.cy)
                cur_dist = math.hypot(sp_h.cx - cx, sp_h.cy - cy)
                req_dist = d_hub + d_sp_half + min_arrow_len
                if cur_dist > 1e-3 and req_dist > cur_dist:
                    scale_push = max(scale_push, req_dist / cur_dist)
        if scale_push > 1.01:
            r_x *= scale_push
            r_y *= scale_push
            for sp_h, ang_d in zip(spoke_handles, spoke_angles):
                rad = math.radians(ang_d)
                tx_n, ty_n = cx + r_x * math.cos(rad), cy + r_y * math.sin(rad)
                self.move(sp_h, dx=tx_n - sp_h.cx, dy=ty_n - sp_h.cy)

        for sp_h in spoke_handles:
            members.append(sp_h)

        for i, (raw_it, sp_h) in enumerate(zip(items, spoke_handles)):
            if mode_k != "none":
                p_hub = self._resolve_arc_endpoint(hub_h, (sp_h.cx, sp_h.cy), pad)
                p_out = self._resolve_arc_endpoint(sp_h, (hub_h.cx, hub_h.cy), pad)
                a_src, a_dst = (p_out, p_hub) if mode_k == "in" else (p_hub, p_out)
                a_col = str(raw_it.get("arrow_color") or raw_it.get("color") or color) if isinstance(raw_it, dict) else color
                a_above = raw_it.get("arrow_label") or raw_it.get("above") if isinstance(raw_it, dict) else None
                a_below = raw_it.get("below") if isinstance(raw_it, dict) else None
                a_style = str(raw_it.get("arrow_style", "eq" if mode_k == "both" else "solid")) if isinstance(raw_it, dict) else ("eq" if mode_k == "both" else "solid")
                a_badge = raw_it.get("badge") if isinstance(raw_it, dict) else None
                ah = self.arrow(
                    a_src,
                    a_dst,
                    above=a_above,
                    below=a_below,
                    style=a_style,
                    color=a_col,
                    line_width=line_width,
                    label_size=9.5,
                    badge=a_badge,
                    tags=tags,
                )
                arrow_handles.append(ah)
                members.append(ah)

        gh = self.group(members, name=name)
        gh.hub = hub_h  # type: ignore[attr-defined]
        gh.spokes = spoke_handles  # type: ignore[attr-defined]
        gh.arrows = arrow_handles  # type: ignore[attr-defined]
        return gh

    def icon(
        self,
        icon_name: str,
        *,
        at: Optional[Any] = None,
        right_of: Optional[HandleLike] = None,
        left_of: Optional[HandleLike] = None,
        below: Optional[HandleLike] = None,
        above: Optional[HandleLike] = None,
        align_cx: Optional[Union[HandleLike, float, int]] = None,
        align_y: Optional[Union[HandleLike, float, int]] = None,
        gap: float = 12.0,
        size: float = 28.0,
        color: Optional[str] = None,
        accent: Optional[str] = None,
        label: Optional[str] = None,
        label_size: float = 9.0,
        label_color: Optional[str] = None,
        font: Optional[str] = None,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Place a pure-vector CDXML-exportable scientific mini-icon (led, sun, electrodes, battery, flow_coil, flask, etc.)."""
        from .diagrams import build_icon_spec

        spec = build_icon_spec(
            icon_name,
            cx=0.0,
            cy=0.0,
            size=size,
            color=color,
            accent=accent,
            label=label,
            label_size=label_size,
            label_color=label_color,
            font_family=font,
        )
        return self._spec_to_vector_drawing(
            spec,
            at=at,
            right_of=right_of,
            left_of=left_of,
            below=below,
            above=above,
            align_cx=align_cx,
            align_y=align_y,
            gap=gap,
            center_at=True,
            name=name,
            semantic_role="icon",
            tags=tags,
        )

    def energy_profile(
        self,
        paths: Sequence[Any],
        *,
        at: Optional[Any] = None,
        right_of: Optional[HandleLike] = None,
        left_of: Optional[HandleLike] = None,
        below: Optional[HandleLike] = None,
        above: Optional[HandleLike] = None,
        align_left: Optional[Union[HandleLike, float, int]] = None,
        align_cx: Optional[Union[HandleLike, float, int]] = None,
        align_x: str = "left",
        gap: float = 24.0,
        width: float = 420.0,
        height: float = 210.0,
        y_label: str = "ΔG (kcal/mol)",
        x_label: str = "Reaction Coordinate",
        title: Optional[str] = None,
        y_min: Optional[float] = None,
        y_max: Optional[float] = None,
        show_values: bool = True,
        value_fmt: str = "{:.1f}",
        show_zero_line: bool = True,
        step_width: Optional[float] = None,
        callouts: Optional[Sequence[Dict[str, Any]]] = None,
        font_size: float = 9.5,
        font: Optional[str] = None,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Draw a DFT free-energy step profile (PES) with direct Mol anchoring and ΔG‡ callouts."""
        from .diagrams import build_energy_profile_spec

        spec = build_energy_profile_spec(
            paths,
            width=width,
            height=height,
            y_label=y_label,
            x_label=x_label,
            title=title,
            y_min=y_min,
            y_max=y_max,
            show_values=show_values,
            value_fmt=value_fmt,
            show_zero_line=show_zero_line,
            step_width=step_width,
            callouts=callouts,
            font_size=font_size,
            font_family=font,
        )
        return self._spec_to_vector_drawing(
            spec,
            at=at,
            right_of=right_of,
            left_of=left_of,
            below=below,
            above=above,
            align_left=align_left,
            align_cx=align_cx,
            align_x=align_x,
            gap=gap,
            name=name,
            semantic_role="energy_profile",
            tags=tags,
        )

    def scale_axis(
        self,
        entries: Sequence[Dict[str, Any]],
        *,
        at: Optional[Any] = None,
        right_of: Optional[HandleLike] = None,
        left_of: Optional[HandleLike] = None,
        below: Optional[HandleLike] = None,
        above: Optional[HandleLike] = None,
        align_left: Optional[Union[HandleLike, float, int]] = None,
        align_cx: Optional[Union[HandleLike, float, int]] = None,
        align_x: str = "left",
        gap: float = 24.0,
        orient: str = "h",
        length: float = 480.0,
        vmin: Optional[float] = None,
        vmax: Optional[float] = None,
        ticks: Optional[Sequence[float]] = None,
        unit: str = "",
        title: Optional[str] = None,
        gradient: Optional[Sequence[str]] = None,
        bar_thickness: float = 9.0,
        axis_color: str = "#1E293B",
        arrow_ends: str = "end",
        stem_len: float = 20.0,
        font_size: float = 9.5,
        font: Optional[str] = None,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Draw a 1D graduated/gradient scale axis anchoring Mols & labels at exact coordinates (Redox/BDE/pKa/RRV/Timeline)."""
        from .diagrams import build_scale_axis_spec

        spec = build_scale_axis_spec(
            entries,
            orient=orient,
            length=length,
            vmin=vmin,
            vmax=vmax,
            ticks=ticks,
            unit=unit,
            title=title,
            gradient=gradient,
            bar_thickness=bar_thickness,
            axis_color=axis_color,
            arrow_ends=arrow_ends,
            stem_len=stem_len,
            font_size=font_size,
            font_family=font,
        )
        return self._spec_to_vector_drawing(
            spec,
            at=at,
            right_of=right_of,
            left_of=left_of,
            below=below,
            above=above,
            align_left=align_left,
            align_cx=align_cx,
            align_x=align_x,
            gap=gap,
            name=name,
            semantic_role="scale_axis",
            tags=tags,
        )

    def snfg_chain(
        self,
        chain: Union[Sequence[Any], Dict[str, Any]],
        *,
        at: Optional[Any] = None,
        right_of: Optional[HandleLike] = None,
        left_of: Optional[HandleLike] = None,
        below: Optional[HandleLike] = None,
        above: Optional[HandleLike] = None,
        align_left: Optional[Union[HandleLike, float, int]] = None,
        align_cx: Optional[Union[HandleLike, float, int]] = None,
        align_y: Optional[Union[HandleLike, float, int]] = None,
        align_x: str = "left",
        gap: float = 20.0,
        direction: str = "rtl",
        step_x: float = 44.0,
        step_y: float = 38.0,
        symbol_radius: float = 10.5,
        show_labels: bool = False,
        reducing_end_label: Optional[str] = None,
        reducing_end_mol: Optional[Mol] = None,
        link_size: float = 8.5,
        font: Optional[str] = None,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Draw an official NCBI/SNFG glycan cartoon (linear or branched tree, with optional reducing-end Mol)."""
        from .packs_3d import build_snfg_chain_spec

        spec = build_snfg_chain_spec(
            chain,
            direction=direction,
            step_x=step_x,
            step_y=step_y,
            symbol_radius=symbol_radius,
            show_labels=show_labels,
            reducing_end_label=reducing_end_label,
            reducing_end_mol=reducing_end_mol,
            link_size=link_size,
            font_family=font,
        )
        return self._spec_to_vector_drawing(
            spec,
            at=at,
            right_of=right_of,
            left_of=left_of,
            below=below,
            above=above,
            align_left=align_left,
            align_cx=align_cx,
            align_y=align_y,
            align_x=align_x,
            gap=gap,
            name=name,
            semantic_role="snfg_chain",
            tags=tags,
        )

    def peptide_beads(
        self,
        sequence: Union[str, Sequence[Any]],
        *,
        at: Optional[Any] = None,
        right_of: Optional[HandleLike] = None,
        left_of: Optional[HandleLike] = None,
        below: Optional[HandleLike] = None,
        above: Optional[HandleLike] = None,
        align_left: Optional[Union[HandleLike, float, int]] = None,
        align_cx: Optional[Union[HandleLike, float, int]] = None,
        align_y: Optional[Union[HandleLike, float, int]] = None,
        align_x: str = "left",
        gap: float = 20.0,
        spacing: float = 34.0,
        radius: float = 12.0,
        shape: str = "sphere",
        n_term: Optional[str] = "H2N",
        c_term: Optional[str] = "CO2H",
        disulfides: Optional[Sequence[Tuple[int, int]]] = None,
        font_size: float = 10.0,
        font: Optional[str] = None,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Draw a peptide bead-on-a-string cartoon with optional disulfide bridges and side-chain Mol attachments."""
        from .packs_3d import build_peptide_beads_spec

        spec = build_peptide_beads_spec(
            sequence,
            spacing=spacing,
            radius=radius,
            shape=shape,
            n_term=n_term,
            c_term=c_term,
            disulfides=disulfides,
            font_size=font_size,
            font_family=font,
        )
        return self._spec_to_vector_drawing(
            spec,
            at=at,
            right_of=right_of,
            left_of=left_of,
            below=below,
            above=above,
            align_left=align_left,
            align_cx=align_cx,
            align_y=align_y,
            align_x=align_x,
            gap=gap,
            name=name,
            semantic_role="peptide_beads",
            tags=tags,
        )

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
        font: Optional[str] = None,
        font_family: Optional[str] = None,
        just: Optional[str] = None,
        line_height: Optional[float] = None,
        dx: float = 0.0,
        dy: float = 0.0,
        name: Optional[str] = None,
        semantic_role: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
        auto_chem: bool = True,
        literal: bool = False,
    ) -> ItemHandle:
        """Place formatted chemistry rich text using relative handles or explicit coordinates."""
        explicit_sz = size is not None
        size = float(self._default_text_size() if size is None else size)
        eff_font = normalize_font_name(font_family if font_family is not None else font)
        spans = parse_workbench_text(
            content,
            default_color=color,
            default_bold=bold,
            default_italic=italic,
            default_size=float(size),
            default_font=eff_font,
            auto_chem=auto_chem,
            literal=literal,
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
        elif at is not None and str(semantic_role or "").strip().lower() in (
            "footnote",
            "long_note",
            "citation",
            "section_header",
            "note",
        ):
            eff_just = "Left"
        else:
            eff_just = "Center"

        # Compute anchor (x, y) where y is baseline of first line
        if at is not None:
            tx, ty = self._resolve_anchor_xy(at)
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

        item_id = self._alloc_item_id("text", name)
        item = _TextItem(
            spans,
            tx + float(dx),
            ty + float(dy),
            just=eff_just,
            size=float(size),
            line_height=line_height,
            name=name,
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
            raw_content=str(content),
            default_color=color,
            default_bold=bold,
            default_italic=italic,
            explicit_size=explicit_sz,
            font_family=eff_font,
        )
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    # ------------------------------------------------------------------
    # 7. Hairline & Labeled Section Dividers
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
        label: Optional[str] = None,
        label_pos: str = "center",
        label_color: Optional[str] = None,
        label_size: Optional[float] = None,
        label_bold: bool = True,
        label_pad: float = 5.0,
        pill: bool = False,
        pill_fill: Optional[str] = None,
        pill_border: Optional[str] = None,
        font: Optional[str] = None,
        font_family: Optional[str] = None,
        name: Optional[str] = None,
        semantic_role: Optional[str] = "divider",
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Draw a horizontal/vertical hairline or centered/left text-interrupted section divider (——— Title ———)."""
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

        eff_lsz = float(label_size if label_size is not None else max(10.0, self._default_text_size() - 1.0))
        eff_font = normalize_font_name(font_family if font_family is not None else font)
        item_id = self._alloc_item_id("divider", name)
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
            label_text=label,
            label_pos=label_pos,
            label_color=label_color,
            label_size=eff_lsz,
            label_bold=label_bold,
            label_pad=label_pad,
            pill=pill,
            pill_fill=pill_fill,
            pill_border=pill_border,
            font_family=eff_font,
            name=name,
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
        )
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    # ------------------------------------------------------------------
    # 7a. External Raster / 3D / Chart Image Slot
    # ------------------------------------------------------------------

    def image(
        self,
        path: Union[str, Path],
        *,
        at: Optional[Tuple[float, float]] = None,
        right_of: Optional[HandleLike] = None,
        left_of: Optional[HandleLike] = None,
        below: Optional[HandleLike] = None,
        above: Optional[HandleLike] = None,
        align_cx: Optional[Union[HandleLike, float, int]] = None,
        align_y: Optional[Union[HandleLike, float, int]] = None,
        align_ring_y: Optional[Union[HandleLike, float, int]] = None,
        width: Optional[float] = None,
        height: Optional[float] = None,
        gap: float = 16.0,
        clip: str = "none",
        corner_radius: float = 8.0,
        border: Optional[str] = None,
        border_width: float = 1.0,
        opacity: float = 1.0,
        caption: Optional[str] = None,
        caption_size: Optional[float] = None,
        caption_color: str = "black",
        caption_gap: float = 6.0,
        symbol: Optional[str] = None,
        symbol_size: Optional[float] = None,
        symbol_color: str = "black",
        font: Optional[str] = None,
        font_family: Optional[str] = None,
        layer: str = "foreground",
        name: Optional[str] = None,
        semantic_role: Optional[str] = "image",
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Embed an external raster/3D/chart image (ORTEP crystal, DFT surface, spectrum, photo) on Canvas."""
        p_str = str(Path(path).expanduser())
        nat_w, nat_h = 120.0, 90.0
        try:
            from PIL import Image as _PILImage

            if Path(p_str).is_file():
                with _PILImage.open(p_str) as _im:
                    iw_px, ih_px = _im.size
                    if iw_px > 0 and ih_px > 0:
                        nat_w, nat_h = float(iw_px), float(ih_px)
        except Exception:
            pass
        aspect = nat_w / max(1.0, nat_h)
        if width is not None and height is not None:
            w_pt, h_pt = float(width), float(height)
        elif width is not None:
            w_pt = float(width)
            h_pt = w_pt / max(0.05, aspect)
        elif height is not None:
            h_pt = float(height)
            w_pt = h_pt * aspect
        else:
            w_pt = 120.0
            h_pt = w_pt / max(0.05, aspect)
        if str(clip or "").strip().lower() == "circle" and height is None and width is not None:
            h_pt = w_pt

        eff_font = normalize_font_name(font_family if font_family is not None else font)
        sym_str = str(symbol).strip() if symbol and str(symbol).strip() else None
        sym_extra_gap = 18.0 if sym_str else 0.0
        eff_gap = float(gap) + sym_extra_gap

        if at is not None:
            cx, cy = self._resolve_anchor_xy(at)
            x0, y0 = cx - 0.5 * w_pt, cy - 0.5 * h_pt
        elif right_of is not None:
            x0 = right_of.right + eff_gap
            cy_ref = right_of.ring_cy if align_ring_y is None else (align_ring_y.ring_cy if _is_handle(align_ring_y) else float(align_ring_y))
            if align_y is not None:
                cy_ref = align_y.cy if _is_handle(align_y) else float(align_y)
            y0 = cy_ref - 0.5 * h_pt
        elif left_of is not None:
            x0 = left_of.left - eff_gap - w_pt
            cy_ref = left_of.ring_cy if align_ring_y is None else (align_ring_y.ring_cy if _is_handle(align_ring_y) else float(align_ring_y))
            if align_y is not None:
                cy_ref = align_y.cy if _is_handle(align_y) else float(align_y)
            y0 = cy_ref - 0.5 * h_pt
        elif below is not None:
            cx_ref = below.cx if align_cx is None else (align_cx.cx if _is_handle(align_cx) else float(align_cx))
            x0 = cx_ref - 0.5 * w_pt
            y0 = below.bottom + float(gap)
        elif above is not None:
            cx_ref = above.cx if align_cx is None else (align_cx.cx if _is_handle(align_cx) else float(align_cx))
            x0 = cx_ref - 0.5 * w_pt
            y0 = above.top - float(gap) - h_pt
        else:
            x0, y0 = 0.0, 0.0
        x1, y1 = x0 + w_pt, y0 + h_pt

        cap_item: Optional[_TextItem] = None
        if caption and str(caption).strip():
            csz = float(caption_size if caption_size is not None else max(9.5, self._default_text_size() - 1.5))
            cspans = parse_workbench_text(
                str(caption).strip(),
                default_color=caption_color,
                default_size=csz,
                default_font=eff_font,
                auto_chem=True,
            )
            cap_item = _TextItem(
                cspans,
                0.5 * (x0 + x1),
                y1 + float(caption_gap) + 0.74 * csz,
                just="Center",
                size=csz,
                raw_content=str(caption).strip(),
                default_color=caption_color,
                font_family=eff_font,
            )

        sym_item: Optional[_TextItem] = None
        if sym_str and (right_of is not None or left_of is not None):
            ssz = float(symbol_size if symbol_size is not None else max(13.0, self._default_text_size()))
            sspans = parse_workbench_text(
                sym_str,
                default_color=symbol_color,
                default_bold=True,
                default_size=ssz,
                default_font=eff_font,
                auto_chem=False,
            )
            if right_of is not None:
                sx_m = 0.5 * (right_of.right + x0)
            else:
                sx_m = 0.5 * (x1 + left_of.left)
            sym_item = _TextItem(
                sspans,
                sx_m,
                0.5 * (y0 + y1) + 0.34 * ssz,
                just="Center",
                size=ssz,
                raw_content=sym_str,
                default_color=symbol_color,
                default_bold=True,
                font_family=eff_font,
            )

        item_id = self._alloc_item_id("image", name)
        item = _ImageItem(
            p_str,
            x0,
            y0,
            x1,
            y1,
            clip=clip,
            corner_radius=corner_radius,
            border=border,
            border_width=border_width,
            opacity=opacity,
            layer=layer,
            caption_item=cap_item,
            symbol_item=sym_item,
            name=name,
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
        )
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    # ------------------------------------------------------------------
    # 7b. Native Vector Screening / Optimization Table
    # ------------------------------------------------------------------

    @staticmethod
    def _wrap_table_footnote(text: str, max_width: float, font_size: float) -> List[str]:
        """Word-wrap a single footnote paragraph (handling both Latin words and CJK) to fit `max_width`."""
        from .rich import estimate_char_width

        limit = max(60.0, float(max_width) - 4.0)
        raw_lines = str(text or "").splitlines()
        out_lines: List[str] = []
        for para in raw_lines:
            p = para.strip()
            if not p:
                continue
            tokens: List[str] = []
            buf = ""
            for ch in p:
                if ord(ch) > 0x2E80:
                    if buf:
                        tokens.append(buf)
                        buf = ""
                    tokens.append(ch)
                elif ch.isspace():
                    if buf:
                        tokens.append(buf)
                        buf = ""
                    tokens.append(" ")
                else:
                    buf += ch
            if buf:
                tokens.append(buf)

            cur = ""
            cur_w = 0.0
            for tok in tokens:
                tw = sum(estimate_char_width(c, font_size) for c in tok)
                if cur and cur_w + tw > limit:
                    out_lines.append(cur.rstrip())
                    if tok == " ":
                        cur = ""
                        cur_w = 0.0
                    else:
                        cur = tok
                        cur_w = tw
                else:
                    if not cur and tok == " ":
                        continue
                    cur += tok
                    cur_w += tw
            if cur.strip():
                out_lines.append(cur.rstrip())
        return out_lines

    def table(
        self,
        headers: Sequence[Any],
        rows: Sequence[Union[Sequence[Any], Dict[str, Any]]],
        *,
        below: Optional[HandleLike] = None,
        above: Optional[HandleLike] = None,
        right_of: Optional[HandleLike] = None,
        left_of: Optional[HandleLike] = None,
        at: Optional[Tuple[float, float]] = None,
        gap: float = 20.0,
        align_x: str = "center",
        style: str = "three_line",
        two_column: Union[bool, str] = "auto",
        split_after: int = 10,
        col_aligns: Optional[Sequence[str]] = None,
        col_widths: Optional[Sequence[float]] = None,
        title: Optional[str] = None,
        footnotes: Optional[Union[str, Sequence[str]]] = None,
        highlight_rows: Optional[Sequence[int]] = None,
        size: Optional[float] = None,
        header_size: Optional[float] = None,
        footnote_size: Optional[float] = None,
        header_bg: str = "#EDEDED",
        highlight_bg: str = "#EFF5FB",
        zebra: bool = False,
        zebra_bg: str = "#F8FAFC",
        monochrome: bool = False,
        color: str = "black",
        font: Optional[str] = None,
        font_family: Optional[str] = None,
        rule_width: float = 1.25,
        mid_rule_width: float = 0.85,
        col_pad_x: float = 14.0,
        row_pad_y: float = 5.5,
        gutter_x: float = 24.0,
        min_width: Optional[float] = None,
        name: Optional[str] = None,
        semantic_role: Optional[str] = "screening_table",
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Render a publication-grade ChemDraw vector screening/optimization table (supports text, embedded Mol cells, cell shading, and section rows)."""
        raw_hdrs = list(headers)
        if not raw_hdrs:
            raise ValueError("Canvas.table requires at least one header column.")
        n_cols = len(raw_hdrs)

        base_sz = float(size if size is not None else (13.0 if self.preset == "slide_16_9" else 11.0))
        hdr_sz = float(header_size if header_size is not None else base_sz)
        fn_sz = float(footnote_size if footnote_size is not None else max(9.5, base_sz - 1.0))
        col_hex = normalize_hex_color(color)
        eff_font = normalize_font_name(font_family if font_family is not None else font)
        hl_set = {int(i) for i in (highlight_rows or ())}
        style_k = str(style or "three_line").strip().lower().replace("-", "_")
        zebra_hex = normalize_hex_color(zebra_bg) if (zebra and not monochrome and zebra_bg) else ""

        def _parse_cell(
            raw_c: Any,
            *,
            def_color: str,
            def_bold: bool,
            def_size: float,
        ) -> Dict[str, Any]:
            c_mol: Optional[Mol] = None
            c_txt = ""
            c_lpos = "below"
            c_bg = ""
            c_col = def_color
            c_bold = def_bold
            c_align: Optional[str] = None
            if isinstance(raw_c, Mol):
                c_mol = raw_c.clone()
            elif isinstance(raw_c, dict):
                if isinstance(raw_c.get("mol"), Mol):
                    c_mol = raw_c["mol"].clone()
                c_txt = str(raw_c.get("text") if raw_c.get("text") is not None else (raw_c.get("label") if raw_c.get("label") is not None else (raw_c.get("value") or "")))
                c_lpos = str(raw_c.get("label_pos", "below") or "below").strip().lower()
                if raw_c.get("bg") and not monochrome:
                    c_bg = normalize_hex_color(str(raw_c["bg"]))
                if raw_c.get("color"):
                    c_col = normalize_hex_color(str(raw_c["color"]))
                if raw_c.get("bold") is not None:
                    c_bold = bool(raw_c["bold"])
                if raw_c.get("align"):
                    c_align = str(raw_c["align"]).strip().capitalize()
            else:
                c_txt = str(raw_c)
            spans = (
                parse_workbench_text(c_txt, default_color=c_col, default_bold=c_bold, default_size=def_size, default_font=eff_font)
                if c_txt
                else []
            )
            tw, th = measure_rich_spans(spans, default_size=def_size) if spans else (0.0, 0.0)
            if c_mol is not None:
                mb = c_mol.visual_bbox()
                mw, mh = max(1.0, mb[2] - mb[0]), max(1.0, mb[3] - mb[1])
                if spans:
                    if c_lpos == "right":
                        cw_t, ch_t = mw + 7.0 + tw, max(mh, th)
                    else:
                        cw_t, ch_t = max(mw, tw), mh + 4.5 + th
                else:
                    cw_t, ch_t = mw, mh
            else:
                cw_t, ch_t = tw, th
            return {
                "mol": c_mol,
                "text": c_txt,
                "spans": spans,
                "label_pos": c_lpos,
                "bg": c_bg,
                "color": c_col,
                "bold": c_bold,
                "align": c_align,
                "size": def_size,
                "w": float(cw_t),
                "h": float(ch_t),
                "tw": float(tw),
                "th": float(th),
            }

        hdr_cells = [_parse_cell(h, def_color=col_hex, def_bold=True, def_size=hdr_sz) for h in raw_hdrs]
        hdr_list = [hc["text"] for hc in hdr_cells]
        has_mol_cells = any(hc["mol"] is not None for hc in hdr_cells)
        has_section_rows = False

        norm_rows: List[Dict[str, Any]] = []
        data_row_seq = 0
        for idx_r, raw_r in enumerate(rows):
            if isinstance(raw_r, dict) and raw_r.get("section") is not None:
                has_section_rows = True
                sec_txt = str(raw_r["section"]).strip()
                sec_col = normalize_hex_color(str(raw_r.get("color", col_hex)))
                sec_bg = normalize_hex_color(str(raw_r.get("bg", "#F1F5F9"))) if (not monochrome and raw_r.get("bg", "#F1F5F9")) else ""
                sec_bold = bool(raw_r.get("bold", True))
                sec_align = str(raw_r.get("align", "Left")).strip().capitalize()
                sec_spans = parse_workbench_text(sec_txt, default_color=sec_col, default_bold=sec_bold, default_size=base_sz, default_font=eff_font)
                sw, sh = measure_rich_spans(sec_spans, default_size=base_sz)
                norm_rows.append(
                    {
                        "is_section": True,
                        "section_text": sec_txt,
                        "section_spans": sec_spans,
                        "section_w": sw,
                        "section_h": sh,
                        "align": sec_align,
                        "bold": sec_bold,
                        "color": sec_col,
                        "bg": sec_bg,
                        "cells": [],
                    }
                )
                continue

            if isinstance(raw_r, dict):
                cells_raw = list(raw_r.get("cells") or raw_r.get("values") or [])
                r_bold = bool(raw_r.get("bold", idx_r in hl_set))
                r_col = normalize_hex_color(str(raw_r.get("color", col_hex)))
                r_bg_raw = raw_r.get("bg")
                if r_bg_raw is None and idx_r in hl_set and not monochrome and highlight_bg:
                    r_bg = normalize_hex_color(highlight_bg)
                elif r_bg_raw and not monochrome:
                    r_bg = normalize_hex_color(str(r_bg_raw))
                elif zebra_hex and (data_row_seq % 2 == 1):
                    r_bg = zebra_hex
                else:
                    r_bg = ""
            else:
                cells_raw = list(raw_r)
                r_bold = idx_r in hl_set
                r_col = col_hex
                if idx_r in hl_set and not monochrome and highlight_bg:
                    r_bg = normalize_hex_color(highlight_bg)
                elif zebra_hex and (data_row_seq % 2 == 1):
                    r_bg = zebra_hex
                else:
                    r_bg = ""
            data_row_seq += 1
            if len(cells_raw) < n_cols:
                cells_raw.extend([""] * (n_cols - len(cells_raw)))
            elif len(cells_raw) > n_cols:
                cells_raw = cells_raw[:n_cols]
            parsed_cells = [_parse_cell(c, def_color=r_col, def_bold=r_bold, def_size=base_sz) for c in cells_raw]
            if any(pc["mol"] is not None for pc in parsed_cells):
                has_mol_cells = True
            norm_rows.append(
                {
                    "is_section": False,
                    "cells": parsed_cells,
                    "bold": r_bold,
                    "color": r_col,
                    "bg": r_bg,
                }
            )

        data_rows_only = [rd for rd in norm_rows if not rd["is_section"]]
        aligns: List[str] = []
        for ci in range(n_cols):
            if col_aligns is not None and ci < len(col_aligns) and col_aligns[ci]:
                aligns.append(str(col_aligns[ci]).strip().capitalize())
                continue
            if hdr_cells[ci]["mol"] is not None or any(rd["cells"][ci]["mol"] is not None for rd in data_rows_only):
                aligns.append("Center")
                continue
            h_low = hdr_list[ci].strip().lower()
            if ci == 0 and re.search(r"^(entry|#|no\.?|run|序号)$", h_low):
                aligns.append("Center")
            elif re.search(r"(yield|conv|dr|er|ee|α:β|a:b|ratio|temp|time|equiv|mol%|产率|收率|温度|时间|当量|选择性)", h_low):
                aligns.append("Center")
            elif re.search(r"(cat|ligand|cond|var|dev|solv|base|add|reag|sub|条件|催化|溶剂|变化|底物)", h_low):
                aligns.append("Left")
            else:
                avg_w = (
                    sum(rd["cells"][ci]["w"] for rd in data_rows_only) / max(1, len(data_rows_only))
                    if data_rows_only
                    else hdr_cells[ci]["w"]
                )
                aligns.append("Center" if avg_w < 54.0 else "Left")

        if isinstance(two_column, str):
            tc_s = two_column.strip().lower()
            if tc_s == "auto":
                use_two_col = (len(norm_rows) > int(split_after)) and (not has_mol_cells) and (not has_section_rows)
            else:
                use_two_col = tc_s in ("true", "yes", "1")
        else:
            use_two_col = bool(two_column)
        if len(norm_rows) < 2:
            use_two_col = False

        if use_two_col:
            mid = (len(norm_rows) + 1) // 2
            panel_indices = [list(range(0, mid)), list(range(mid, len(norm_rows)))]
        else:
            panel_indices = [list(range(len(norm_rows)))]

        col_w: List[float] = []
        for ci in range(n_cols):
            w_max = hdr_cells[ci]["w"]
            for rd in data_rows_only:
                w_max = max(w_max, rd["cells"][ci]["w"])
            w_eff = w_max + float(col_pad_x)
            if col_widths is not None and ci < len(col_widths) and col_widths[ci] is not None:
                w_eff = max(w_eff, float(col_widths[ci]))
            col_w.append(max(24.0, w_eff))

        half_w = sum(col_w)
        for rd in norm_rows:
            if rd["is_section"] and rd["section_w"] + float(col_pad_x) > half_w:
                extra_s = (rd["section_w"] + float(col_pad_x) - half_w) / float(n_cols)
                col_w = [w + extra_s for w in col_w]
                half_w = sum(col_w)
        n_panels = len(panel_indices)
        total_w = half_w if n_panels == 1 else (2.0 * half_w + float(gutter_x))
        if min_width is not None and float(min_width) > total_w:
            extra_w = (float(min_width) - total_w) / float(n_panels * n_cols)
            col_w = [w + extra_w for w in col_w]
            half_w = sum(col_w)
            total_w = half_w if n_panels == 1 else (2.0 * half_w + float(gutter_x))

        rects: List[Dict[str, Any]] = []
        lines: List[Dict[str, Any]] = []
        texts: List[_TextItem] = []
        table_mols: List[Mol] = []

        y_cur = 0.0
        if title:
            t_spans = parse_workbench_text(str(title), default_color=col_hex, default_bold=True, default_size=hdr_sz + 0.5, default_font=eff_font)
            _, th = measure_rich_spans(t_spans, default_size=hdr_sz + 0.5)
            texts.append(
                _TextItem(
                    t_spans,
                    0.0,
                    y_cur + 0.78 * (hdr_sz + 0.5),
                    just="Left",
                    size=hdr_sz + 0.5,
                    raw_content=str(title),
                    default_color=col_hex,
                    default_bold=True,
                    font_family=eff_font,
                )
            )
            y_cur += th + 7.0

        y_top_rule = y_cur
        hdr_h_text = max((hc["h"] for hc in hdr_cells), default=hdr_sz * 1.15)
        hdr_row_h = max(hdr_sz * 1.65, hdr_h_text + 2.0 * float(row_pad_y))

        if style_k == "shaded_header" and header_bg and not monochrome:
            rects.append(
                {
                    "x0": 0.0,
                    "y0": y_top_rule,
                    "x1": total_w,
                    "y1": y_top_rule + hdr_row_h,
                    "color": normalize_hex_color(header_bg),
                }
            )

        if style_k != "plain":
            lines.append(
                {
                    "x0": 0.0,
                    "y0": y_top_rule,
                    "x1": total_w,
                    "y1": y_top_rule,
                    "color": col_hex,
                    "line_width": float(rule_width),
                    "dashed": False,
                }
            )

        def _cell_x_for_just(cx0: float, cw: float, just_c: str) -> float:
            hp = 0.5 * float(col_pad_x)
            if just_c == "Left":
                return cx0 + hp
            if just_c == "Right":
                return cx0 + cw - hp
            return cx0 + 0.5 * cw

        def _cell_baseline_y(ry0: float, rh: float, sp_list: List[RichSpan], sz_c: float) -> float:
            n_ln = max(1, len(split_rich_lines(sp_list)))
            lh = 1.24 * sz_c
            text_span_h = (n_ln - 1) * lh + 0.90 * sz_c
            return ry0 + 0.5 * (rh - text_span_h) + 0.72 * sz_c

        def _emit_cell(cell: Dict[str, Any], cx0: float, ry0: float, cw: float, rh: float, default_just: str) -> None:
            just_c = cell["align"] or default_just
            if cell["bg"]:
                rects.append({"x0": cx0, "y0": ry0, "x1": cx0 + cw, "y1": ry0 + rh, "color": cell["bg"]})
            if cell["mol"] is not None:
                m_c: Mol = cell["mol"].clone()
                mb = m_c.visual_bbox()
                mw, mh = max(1.0, mb[2] - mb[0]), max(1.0, mb[3] - mb[1])
                hp = 0.5 * float(col_pad_x)
                if just_c == "Left":
                    bx0 = cx0 + hp
                elif just_c == "Right":
                    bx0 = cx0 + cw - hp - cell["w"]
                else:
                    bx0 = cx0 + 0.5 * (cw - cell["w"])
                by0 = ry0 + 0.5 * (rh - cell["h"])
                if cell["spans"] and cell["label_pos"] == "right":
                    mx_t = bx0
                    my_t = by0 + 0.5 * (cell["h"] - mh)
                    m_c._translate(mx_t - mb[0], my_t - mb[1])
                    table_mols.append(m_c)
                    lx = bx0 + mw + 7.0
                    ly = _cell_baseline_y(ry0, rh, cell["spans"], cell["size"])
                    texts.append(
                        _TextItem(
                            cell["spans"], lx, ly, just="Left", size=cell["size"],
                            raw_content=cell["text"], default_color=cell["color"],
                            default_bold=cell["bold"], font_family=eff_font,
                        )
                    )
                else:
                    mx_t = bx0 + 0.5 * (cell["w"] - mw)
                    my_t = by0
                    m_c._translate(mx_t - mb[0], my_t - mb[1])
                    table_mols.append(m_c)
                    if cell["spans"]:
                        lx = bx0 + 0.5 * cell["w"]
                        ly = by0 + mh + 4.5 + 0.72 * cell["size"]
                        texts.append(
                            _TextItem(
                                cell["spans"], lx, ly, just="Center", size=cell["size"],
                                raw_content=cell["text"], default_color=cell["color"],
                                default_bold=cell["bold"], font_family=eff_font,
                            )
                        )
            elif cell["spans"]:
                tx = _cell_x_for_just(cx0, cw, just_c)
                ty = _cell_baseline_y(ry0, rh, cell["spans"], cell["size"])
                texts.append(
                    _TextItem(
                        cell["spans"],
                        tx,
                        ty,
                        just=just_c,
                        size=cell["size"],
                        raw_content=cell["text"],
                        default_color=cell["color"],
                        default_bold=cell["bold"],
                        font_family=eff_font,
                    )
                )

        for pi in range(n_panels):
            px0 = 0.0 if pi == 0 else (half_w + float(gutter_x))
            cx = px0
            for ci in range(n_cols):
                _emit_cell(hdr_cells[ci], cx, y_top_rule, col_w[ci], hdr_row_h, aligns[ci])
                cx += col_w[ci]

        y_mid_rule = y_top_rule + hdr_row_h
        if style_k != "plain":
            lines.append(
                {
                    "x0": 0.0,
                    "y0": y_mid_rule,
                    "x1": total_w,
                    "y1": y_mid_rule,
                    "color": col_hex,
                    "line_width": float(mid_rule_width),
                    "dashed": False,
                }
            )

        n_slots = max((len(idxs) for idxs in panel_indices), default=0)
        slot_heights: List[float] = []
        for si in range(n_slots):
            h_max = base_sz * 1.15
            for idxs in panel_indices:
                if si < len(idxs):
                    ri = idxs[si]
                    rd = norm_rows[ri]
                    if rd["is_section"]:
                        h_max = max(h_max, rd["section_h"])
                    else:
                        for ci in range(n_cols):
                            h_max = max(h_max, rd["cells"][ci]["h"])
            slot_heights.append(max(base_sz * 1.55, h_max + 2.0 * float(row_pad_y)))

        y_row = y_mid_rule + 1.5
        for si, rh in enumerate(slot_heights):
            for pi, idxs in enumerate(panel_indices):
                if si >= len(idxs):
                    continue
                ri = idxs[si]
                rd = norm_rows[ri]
                px0 = 0.0 if pi == 0 else (half_w + float(gutter_x))
                if rd["bg"]:
                    rects.append(
                        {
                            "x0": px0,
                            "y0": y_row,
                            "x1": px0 + half_w,
                            "y1": y_row + rh,
                            "color": rd["bg"],
                        }
                    )
                if rd["is_section"]:
                    if si > 0 and style_k != "plain":
                        lines.append(
                            {
                                "x0": px0,
                                "y0": y_row,
                                "x1": px0 + half_w,
                                "y1": y_row,
                                "color": "#CBD5E1" if not monochrome else col_hex,
                                "line_width": max(0.6, float(mid_rule_width) * 0.8),
                                "dashed": False,
                            }
                        )
                    sx_t = _cell_x_for_just(px0, half_w, rd["align"])
                    sy_t = _cell_baseline_y(y_row, rh, rd["section_spans"], base_sz)
                    texts.append(
                        _TextItem(
                            rd["section_spans"],
                            sx_t,
                            sy_t,
                            just=rd["align"],
                            size=base_sz,
                            raw_content=rd["section_text"],
                            default_color=rd["color"],
                            default_bold=rd["bold"],
                            font_family=eff_font,
                        )
                    )
                else:
                    cx = px0
                    for ci in range(n_cols):
                        _emit_cell(rd["cells"][ci], cx, y_row, col_w[ci], rh, aligns[ci])
                        cx += col_w[ci]
            y_row += rh

        y_bot_rule = y_row + 1.5
        if style_k != "plain":
            lines.append(
                {
                    "x0": 0.0,
                    "y0": y_bot_rule,
                    "x1": total_w,
                    "y1": y_bot_rule,
                    "color": col_hex,
                    "line_width": float(rule_width),
                    "dashed": False,
                }
            )

        if n_panels == 2:
            vx = half_w + 0.5 * float(gutter_x)
            lines.append(
                {
                    "x0": vx,
                    "y0": y_top_rule + 2.0,
                    "x1": vx,
                    "y1": y_bot_rule - 2.0,
                    "color": "#555555" if not monochrome else col_hex,
                    "line_width": float(mid_rule_width),
                    "dashed": True,
                }
            )

        y_end = y_bot_rule
        fn_list: List[str] = []
        if isinstance(footnotes, str) and footnotes.strip():
            fn_list = [footnotes]
        elif footnotes:
            fn_list = [str(f) for f in footnotes if str(f).strip()]
        if fn_list:
            wrapped_all: List[str] = []
            for f_raw in fn_list:
                wrapped_all.extend(self._wrap_table_footnote(f_raw, total_w, fn_sz))
            if wrapped_all:
                fn_joined = "\n".join(wrapped_all)
                fn_spans = parse_workbench_text(fn_joined, default_color=col_hex, default_size=fn_sz, default_font=eff_font)
                fn_y = y_bot_rule + 5.5 + 0.78 * fn_sz
                fn_ti = _TextItem(
                    fn_spans,
                    0.0,
                    fn_y,
                    just="Left",
                    font_family=eff_font,
                    size=fn_sz,
                    raw_content=fn_joined,
                    default_color=col_hex,
                )
                texts.append(fn_ti)
                y_end = max(y_end, fn_ti.bbox()[3])

        ax_norm = str(align_x or "center").strip().lower()
        if at is not None:
            dx_off, dy_off = float(at[0]), float(at[1])
        elif below is not None:
            if ax_norm == "left":
                dx_off = below.left
            elif ax_norm == "right":
                dx_off = below.right - total_w
            else:
                dx_off = below.cx - 0.5 * total_w
            dy_off = below.bottom + float(gap)
        elif above is not None:
            if ax_norm == "left":
                dx_off = above.left
            elif ax_norm == "right":
                dx_off = above.right - total_w
            else:
                dx_off = above.cx - 0.5 * total_w
            dy_off = above.top - float(gap) - y_end
        elif right_of is not None:
            dx_off = right_of.right + float(gap)
            dy_off = right_of.cy - 0.5 * y_end
        elif left_of is not None:
            dx_off = left_of.left - float(gap) - total_w
            dy_off = left_of.cy - 0.5 * y_end
        else:
            dx_off, dy_off = 0.0, 0.0

        item_id = self._alloc_item_id("table", name)
        item = _TableItem(
            0.0,
            0.0,
            total_w,
            y_end,
            rects=rects,
            lines=lines,
            texts=texts,
            mols=table_mols,
            spec={
                "headers": hdr_list,
                "row_count": len(norm_rows),
                "style": style_k,
                "two_column": use_two_col,
                "col_aligns": aligns,
                "title": title,
                "footnotes": fn_list,
                "highlight_rows": sorted(hl_set),
                "has_mol_cells": has_mol_cells,
            },
            name=name,
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
        )
        if abs(dx_off) > 1e-9 or abs(dy_off) > 1e-9:
            item.translate(dx_off, dy_off)
        self._items.append(item)
        handle = ItemHandle(item, self)
        self._register_handle(handle, name)
        return handle

    # ------------------------------------------------------------------
    # 8. Reversible Live Project Document (.csmith.json) & Local Preferences
    # ------------------------------------------------------------------

    def apply_local_preferences(
        self,
        prefs: Optional[Dict[str, Any]] = None,
    ) -> List[Dict[str, Any]]:
        """Apply deterministic rules from ~/.chemsmith/packs/learned/preferences.json (if present)."""
        from .prefs import apply_preferences_to_canvas

        applied = apply_preferences_to_canvas(self, prefs=prefs, prefs_path=self._prefs_path)
        self._prefs_applied = True
        return applied

    def box(
        self,
        targets: Optional[Union[HandleLike, str, Sequence[Union[HandleLike, str]]]] = None,
        *,
        bounds: Optional[Tuple[float, float, float, float]] = None,
        at: Optional[Tuple[float, float]] = None,
        width: Optional[float] = None,
        height: Optional[float] = None,
        padding: float = 12.0,
        pad_x: Optional[float] = None,
        pad_y: Optional[float] = None,
        fill: Optional[str] = None,
        fill_opacity: float = 1.0,
        fill_gradient: Optional[Sequence[str]] = None,
        gradient_orient: str = "v",
        border: Optional[str] = "#94A3B8",
        line_width: float = 1.2,
        dashed: bool = False,
        rounded: bool = True,
        corner_radius: float = 600.0,
        shadow: bool = False,
        shape: str = "rect",
        layer: str = "background",
        label: Optional[str] = None,
        label_pos: str = "auto",
        label_color: str = "black",
        label_size: Optional[float] = None,
        label_bold: bool = True,
        header_bar: Optional[str] = None,
        header_bg: str = "#1E3A8A",
        header_color: str = "#FFFFFF",
        header_size: Optional[float] = None,
        header_bold: bool = True,
        header_align: str = "left",
        font: Optional[str] = None,
        font_family: Optional[str] = None,
        name: Optional[str] = None,
        semantic_role: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
        auto_chem: bool = True,
        literal: bool = False,
    ) -> ItemHandle:
        """Draw a rounded/plain card, oval backdrop, gradient panel, or header-bar card."""
        px = float(padding if pad_x is None else pad_x)
        py = float(padding if pad_y is None else pad_y)
        norm_layer = str(layer or "background").strip().lower()
        if norm_layer in ("bg", "back", "card"):
            norm_layer = "background"
        elif norm_layer in ("fg", "front"):
            norm_layer = "foreground"

        eff_font = normalize_font_name(font_family if font_family is not None else font)
        lbl_sz = float(label_size if label_size is not None else (self.caption_size if norm_layer == "mask" else max(11.0, self.caption_size - 1.0)))
        lbl_col = normalize_hex_color(label_color)
        lbl_spans = (
            parse_workbench_text(
                str(label),
                default_color=lbl_col,
                default_size=lbl_sz,
                default_bold=label_bold,
                default_font=eff_font,
                auto_chem=auto_chem,
                literal=literal,
            )
            if (label is not None and str(label).strip())
            else None
        )

        hb_text = str(header_bar).strip() if (header_bar is not None and str(header_bar).strip()) else None
        hb_sz = float(header_size if header_size is not None else max(10.5, lbl_sz))
        hb_col = normalize_hex_color(header_color)
        hb_spans = (
            parse_workbench_text(
                hb_text,
                default_color=hb_col,
                default_size=hb_sz,
                default_bold=header_bold,
                default_font=eff_font,
                auto_chem=auto_chem,
                literal=literal,
            )
            if hb_text
            else None
        )
        hb_tw, hb_th, hb_bar_h = 0.0, 0.0, 0.0
        if hb_spans is not None:
            hb_tw, hb_th = measure_rich_spans(hb_spans, default_size=hb_sz)
            hb_bar_h = max(21.0, hb_th + 10.0)

        eff_lpos = str(label_pos or "auto").strip().lower()
        if eff_lpos == "auto":
            eff_lpos = "center" if (norm_layer == "mask" or (targets is None and at is not None)) else "top_left"

        lbl_tw, lbl_th = 0.0, 0.0
        if lbl_spans is not None:
            bx0, by0, bx1, by1 = measure_rich_bbox(lbl_spans, 0.0, 0.0, just="Left", default_size=lbl_sz)
            lbl_tw, lbl_th = bx1 - bx0, by1 - by0

        if bounds is not None:
            x0, y0, x1, y1 = float(bounds[0]), float(bounds[1]), float(bounds[2]), float(bounds[3])
        elif targets is not None:
            t_list = [targets] if isinstance(targets, (ItemHandle, GroupHandle, str)) else list(targets)
            if not t_list:
                raise ValueError("Canvas.box(targets=...) requires at least one handle.")
            bbs = [self.resolve(t).bbox for t in t_list]
            header_extra = hb_bar_h if hb_spans is not None else ((lbl_th + 10.0) if (lbl_spans is not None and eff_lpos in ("top_left", "top_center")) else 0.0)
            x0 = min(b[0] for b in bbs) - px
            y0 = min(b[1] for b in bbs) - py - header_extra
            x1 = max(b[2] for b in bbs) + px
            y1 = max(b[3] for b in bbs) + py
            if hb_spans is not None:
                x1 = max(x1, x0 + hb_tw + 22.0)
            if lbl_spans is not None and eff_lpos in ("top_left", "top_center"):
                x1 = max(x1, x0 + lbl_tw + 18.0)
        elif at is not None:
            cx, cy = self._resolve_anchor_xy(at)
            if width is not None and height is not None:
                bw, bh = float(width), float(height)
            elif lbl_spans is not None:
                bw = float(width) if width is not None else max(48.0, lbl_tw + 2.0 * px)
                bh = float(height) if height is not None else max(22.0, lbl_th + 1.4 * py + hb_bar_h)
            else:
                bw = float(width) if width is not None else max(96.0, hb_tw + 24.0)
                bh = float(height) if height is not None else max(36.0, 28.0 + hb_bar_h)
            x0, y0, x1, y1 = cx - 0.5 * bw, cy - 0.5 * bh, cx + 0.5 * bw, cy + 0.5 * bh
        else:
            raise ValueError("Canvas.box requires targets=..., bounds=(x0,y0,x1,y1), or at=(cx,cy).")

        lbl_item: Optional[_TextItem] = None
        if lbl_spans is not None:
            y_body0 = y0 + hb_bar_h
            if eff_lpos == "center":
                lx = 0.5 * (x0 + x1)
                ly = 0.5 * (y_body0 + y1) + 0.34 * lbl_sz
                lbl_item = _TextItem(lbl_spans, lx, ly, just="Center", size=lbl_sz, font_family=eff_font)
            elif eff_lpos == "top_center":
                lx = 0.5 * (x0 + x1)
                ly = y_body0 + lbl_th + 5.0
                lbl_item = _TextItem(lbl_spans, lx, ly, just="Center", size=lbl_sz, font_family=eff_font)
            else:
                lx = x0 + 9.0
                ly = y_body0 + lbl_th + 5.0
                lbl_item = _TextItem(lbl_spans, lx, ly, just="Left", size=lbl_sz, font_family=eff_font)

        hb_obj: Optional[Dict[str, Any]] = None
        if hb_spans is not None:
            h_al = str(header_align or "left").strip().lower()
            if h_al == "center":
                hx = 0.5 * (x0 + x1)
                h_just = "Center"
            else:
                hx = x0 + 10.0
                h_just = "Left"
            hy_mid = y0 + 0.5 * hb_bar_h + 0.34 * hb_sz
            hb_obj = {
                "y1": y0 + hb_bar_h,
                "bg": normalize_hex_color(header_bg),
                "text_item": _TextItem(
                    hb_spans,
                    hx,
                    hy_mid,
                    just=h_just,
                    size=hb_sz,
                    raw_content=hb_text,
                    default_color=hb_col,
                    default_bold=header_bold,
                    font_family=eff_font,
                ),
            }

        fill_hex = normalize_hex_color(fill) if fill else (normalize_hex_color(fill_gradient[0]) if fill_gradient else None)
        border_hex = normalize_hex_color(border) if border else None
        item_id = self._alloc_item_id("box", name)
        item = _BoxItem(
            x0,
            y0,
            x1,
            y1,
            fill=fill_hex,
            fill_opacity=fill_opacity,
            fill_gradient=fill_gradient,
            gradient_orient=gradient_orient,
            border=border_hex,
            line_width=line_width,
            dashed=dashed,
            rounded=rounded,
            corner_radius=corner_radius,
            shadow=shadow,
            shape=shape,
            layer=norm_layer,
            label_item=lbl_item,
            header_bar=hb_obj,
            name=name,
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
        )
        self._items.append(item)
        h = ItemHandle(item, self)
        self._register_handle(h, name)
        return h

    def sphere(
        self,
        at: Optional[Any] = None,
        *,
        label: Optional[str] = None,
        radius: Optional[float] = None,
        color: str = "#F5E3E3",
        border: Optional[str] = None,
        line_width: float = 1.0,
        orbital_type: str = "sShaded",
        label_color: str = "black",
        label_size: Optional[float] = None,
        label_bold: bool = True,
        right_of: Optional[Any] = None,
        left_of: Optional[Any] = None,
        below: Optional[Any] = None,
        above: Optional[Any] = None,
        gap: float = 12.0,
        layer: str = "foreground",
        name: Optional[str] = None,
        semantic_role: Optional[str] = "sphere",
        tags: Optional[Sequence[str]] = None,
        auto_chem: bool = True,
        literal: bool = False,
    ) -> ItemHandle:
        """Draw a native ChemDraw 3D shaded orbital sphere (`OrbitalType='sShaded'`) with optional centered label."""
        lbl_sz = float(label_size if label_size is not None else max(11.0, self.caption_size))
        lbl_col = normalize_hex_color(label_color)
        lbl_spans = (
            parse_workbench_text(
                str(label),
                default_color=lbl_col,
                default_size=lbl_sz,
                default_bold=label_bold,
                auto_chem=auto_chem,
                literal=literal,
            )
            if (label is not None and str(label).strip())
            else None
        )
        if radius is not None:
            r_val = max(4.0, float(radius))
        elif lbl_spans is not None:
            bx0, by0, bx1, by1 = measure_rich_bbox(lbl_spans, 0.0, 0.0, just="Center", default_size=lbl_sz)
            r_val = max(14.0, 0.5 * math.hypot(bx1 - bx0, by1 - by0) + 5.0)
        else:
            r_val = 15.0

        cx, cy = 0.0, 0.0
        if at is not None:
            cx, cy = self._resolve_anchor_xy(at)
        elif right_of is not None:
            ref = self.resolve(right_of)
            cx, cy = ref.right + float(gap) + r_val, ref.cy
        elif left_of is not None:
            ref = self.resolve(left_of)
            cx, cy = ref.left - float(gap) - r_val, ref.cy
        elif below is not None:
            ref = self.resolve(below)
            cx, cy = ref.cx, ref.bottom + float(gap) + r_val
        elif above is not None:
            ref = self.resolve(above)
            cx, cy = ref.cx, ref.top - float(gap) - r_val

        lbl_item: Optional[_TextItem] = None
        if lbl_spans is not None:
            lbl_item = _TextItem(lbl_spans, cx, cy + 0.34 * lbl_sz, just="Center", size=lbl_sz)

        item_id = self._alloc_item_id("sphere", name)
        item = _SphereItem(
            cx,
            cy,
            r_val,
            color=color,
            border=border,
            line_width=line_width,
            orbital_type=orbital_type,
            layer=layer,
            label_item=lbl_item,
            name=name,
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
        )
        self._items.append(item)
        h = ItemHandle(item, self)
        self._register_handle(h, name)
        return h

    def fragment_badge(
        self,
        label: str,
        mol: Mol,
        *,
        symbol: str = "≡",
        at: Optional[Any] = None,
        right_of: Optional[Any] = None,
        left_of: Optional[Any] = None,
        below: Optional[Any] = None,
        above: Optional[Any] = None,
        align_cx: Optional[Union[HandleLike, str, float]] = None,
        align_y: Optional[Union[HandleLike, str, float]] = None,
        align_x: str = "center",
        gap: float = 16.0,
        inner_gap: float = 10.0,
        label_size: Optional[float] = None,
        label_bold: bool = True,
        label_color: str = "black",
        sphere: bool = False,
        sphere_color: str = "#F5E3E3",
        sphere_radius: Optional[float] = None,
        sphere_border: Optional[str] = None,
        box: bool = True,
        box_padding: float = 10.0,
        box_pad_x: Optional[float] = None,
        box_pad_y: Optional[float] = None,
        box_fill: Optional[str] = "#FFFFFF",
        box_border: Optional[str] = "#CBD5E1",
        box_line_width: float = 1.1,
        box_dashed: bool = False,
        box_rounded: bool = True,
        truncate_site: Optional[str] = None,
        truncate_dir: Union[str, float, int] = "auto",
        truncate_replace: Optional[str] = None,
        truncate_keep_atom: bool = False,
        name: Optional[str] = None,
        semantic_role: Optional[str] = "fragment_badge",
        tags: Optional[Sequence[str]] = None,
        auto_chem: bool = True,
        literal: bool = False,
    ) -> GroupHandle:
        """Render a publication-grade fragment legend badge (e.g. `Man ≡ [structure + wavy cut]`).

        Vertically centers `label + symbol` (or a 3D shaded sphere + `symbol` when `sphere=True`)
        against the visual center of `mol`, wraps them in an optional rounded background card, and
        returns a movable `GroupHandle` supporting standard canvas anchoring.
        """
        m_use = mol.clone()
        if truncate_site is not None and str(truncate_site).strip():
            m_use.truncate(
                str(truncate_site),
                dir=truncate_dir,
                replace=truncate_replace,
                keep_atom=truncate_keep_atom,
            )

        raw_lbl = str(label or "").strip()
        sym_str = str(symbol or "").strip()
        lbl_sz = float(label_size if label_size is not None else max(13.0, self.caption_size))
        left_members: List[HandleLike] = []

        if sphere:
            h_sp = self.sphere(
                at=(0.0, 0.0),
                label=raw_lbl or None,
                radius=sphere_radius,
                color=sphere_color,
                border=sphere_border,
                label_color=label_color,
                label_size=lbl_sz,
                label_bold=label_bold,
                semantic_role="fragment_badge_sphere",
                tags=tags,
                auto_chem=auto_chem,
                literal=literal,
            )
            left_members.append(h_sp)
            sx0, sy0, sx1, sy1 = h_sp.bbox
            l_cy = 0.5 * (sy0 + sy1)
            right_edge = sx1
            if sym_str:
                h_sym = self.text(
                    sym_str,
                    at=(sx1 + 6.0, l_cy + 0.34 * lbl_sz),
                    just="Left",
                    size=lbl_sz,
                    bold=False,
                    color=label_color,
                    literal=True,
                    semantic_role="fragment_badge_symbol",
                    tags=tags,
                )
                left_members.append(h_sym)
                right_edge = h_sym.right
        else:
            if sym_str and raw_lbl and not raw_lbl.endswith(("≡", "=", ":")):
                disp_lbl = f"{raw_lbl} {sym_str}"
            elif sym_str and not raw_lbl:
                disp_lbl = sym_str
            else:
                disp_lbl = raw_lbl
            h_lbl = self.text(
                disp_lbl,
                at=(0.0, 0.0),
                just="Left",
                size=lbl_sz,
                bold=label_bold,
                color=label_color,
                auto_chem=auto_chem,
                literal=literal,
                semantic_role="fragment_badge_label",
                tags=tags,
            )
            left_members.append(h_lbl)
            _, ly0, lx1, ly1 = h_lbl.bbox
            l_cy = 0.5 * (ly0 + ly1)
            right_edge = lx1

        h_mol = self.place(
            m_use,
            at=(right_edge + float(inner_gap), 0.0),
            semantic_role="fragment_badge_mol",
            tags=tags,
        )
        _, my0, _, my1 = h_mol.bbox
        self.move(h_mol, 0.0, l_cy - 0.5 * (my0 + my1))

        members: List[HandleLike] = [*left_members, h_mol]
        if box:
            h_box = self.box(
                members,
                padding=box_padding,
                pad_x=box_pad_x,
                pad_y=box_pad_y,
                fill=box_fill,
                border=box_border,
                line_width=box_line_width,
                dashed=box_dashed,
                rounded=box_rounded,
                layer="background",
                semantic_role="fragment_badge_box",
                tags=tags,
            )
            members = [h_box, *members]

        gh = GroupHandle(members, self, name=name)
        gx0, gy0, gx1, gy1 = gh.bbox
        gcx, gcy = 0.5 * (gx0 + gx1), 0.5 * (gy0 + gy1)
        dx, dy = 0.0, 0.0

        if at is not None:
            tx, ty = self._resolve_anchor_xy(at)
            dx, dy = tx - gx0, ty - gy0
        elif right_of is not None:
            ref = self.resolve(right_of)
            dx = (ref.right + float(gap)) - gx0
            dy = ref.cy - gcy
        elif left_of is not None:
            ref = self.resolve(left_of)
            dx = (ref.left - float(gap)) - gx1
            dy = ref.cy - gcy
        elif below is not None:
            ref = self.resolve(below)
            dy = (ref.bottom + float(gap)) - gy0
            ax_l = str(align_x or "center").strip().lower()
            if ax_l == "left":
                dx = ref.left - gx0
            elif ax_l == "right":
                dx = ref.right - gx1
            else:
                dx = ref.cx - gcx
        elif above is not None:
            ref = self.resolve(above)
            dy = (ref.top - float(gap)) - gy1
            ax_l = str(align_x or "center").strip().lower()
            if ax_l == "left":
                dx = ref.left - gx0
            elif ax_l == "right":
                dx = ref.right - gx1
            else:
                dx = ref.cx - gcx

        if align_cx is not None:
            tcx = float(align_cx) if isinstance(align_cx, (int, float)) else self.resolve(align_cx).cx
            dx = tcx - gcx
        if align_y is not None:
            tcy = float(align_y) if isinstance(align_y, (int, float)) else self.resolve(align_y).cy
            dy = tcy - gcy

        if abs(dx) > 1e-6 or abs(dy) > 1e-6:
            self.move(gh, dx, dy)

        self._register_handle(gh, name)
        return gh

    def to_doc(self, *, doc_id: Optional[str] = None) -> Dict[str, Any]:
        """Serialize the entire live Canvas losslessly into a reversible `.csmith.json` dict."""
        mols_out: Dict[str, Dict[str, Any]] = {}
        objects_out: List[Dict[str, Any]] = []
        mol_seq = 0

        for it in self._items:
            if isinstance(it, _MolItem):
                mol_seq += 1
                mid = f"mol_data_{it.item_id}" if it.item_id else f"mol_data_{mol_seq}"
                while mid in mols_out:
                    mol_seq += 1
                    mid = f"mol_data_{mol_seq}"
                mols_out[mid] = it.mol.to_doc()
                bx0, by0, bx1, by1 = it.bbox()
                objects_out.append(
                    {
                        "id": it.item_id,
                        "type": "mol",
                        "name": it.name,
                        "mol_id": mid,
                        "semantic_role": it.semantic_role,
                        "tags": list(it.tags),
                        "pos": [round(float(bx0), 4), round(float(it.ring_cy()), 4)],
                        "bbox": [round(float(bx0), 4), round(float(by0), 4), round(float(bx1), 4), round(float(by1), 4)],
                    }
                )
            elif isinstance(it, _TextItem):
                objects_out.append(it.to_dict())
            elif isinstance(it, _BracketItem):
                objects_out.append(
                    {
                        "id": it.item_id,
                        "type": "bracket",
                        "name": it.name,
                        "semantic_role": it.semantic_role,
                        "tags": list(it.tags),
                        "x0": float(it.x0),
                        "y0": float(it.y0),
                        "x1": float(it.x1),
                        "y1": float(it.y1),
                        "lip": float(it.lip),
                        "color": it.color,
                        "line_width": float(it.line_width),
                        "charge": it.charge,
                        "charge_size": float(it.charge_size),
                        "ring_cy": float(it._ring_cy),
                        "wrapped_mol_id": it._wrapped_mol.item_id if it._wrapped_mol is not None else None,
                    }
                )
            elif isinstance(it, _ArrowItem):
                shafts_ser: List[Dict[str, Any]] = []
                for sh in it.shafts:
                    sh_c = dict(sh)
                    sh_c["tail"] = [float(sh["tail"][0]), float(sh["tail"][1])]
                    sh_c["head"] = [float(sh["head"][0]), float(sh["head"][1])]
                    shafts_ser.append(sh_c)
                objects_out.append(
                    {
                        "id": it.item_id,
                        "type": "arrow",
                        "name": it.name,
                        "semantic_role": it.semantic_role,
                        "tags": list(it.tags),
                        "src": it.src_id,
                        "dst": it.dst_id,
                        "style": it.style,
                        "color": it.color,
                        "label_size": float(it.label_size),
                        "explicit_label_size": bool(it.explicit_label_size),
                        "line_width": float(it.line_width),
                        "head_size": int(it.head_size),
                        "line_gap": float(it.line_gap),
                        "parallel_sep": float(it.parallel_sep),
                        "above": it.above_text,
                        "below": it.below_text,
                        "paths": copy.deepcopy(it.paths) if it.paths is not None else None,
                        "label_dx": float(it.label_dx),
                        "label_dy_above": float(it.label_dy_above),
                        "label_dy_below": float(it.label_dy_below),
                        "shafts": shafts_ser,
                        "labels": [lb.to_dict() for lb in it.labels],
                        "badges": [copy.deepcopy(bd) for bd in it.badges],
                        "cross_lines": [
                            [float(x1), float(y1), float(x2), float(y2), str(col), float(lw)]
                            for x1, y1, x2, y2, col, lw in it.cross_lines
                        ],
                    }
                )
            elif isinstance(it, _CurvedArrowItem):
                objects_out.append(
                    {
                        "id": it.item_id,
                        "type": "curved_arrow",
                        "name": it.name,
                        "semantic_role": it.semantic_role,
                        "tags": list(it.tags),
                        "tail": [float(it.tail[0]), float(it.tail[1])],
                        "head": [float(it.head[0]), float(it.head[1])],
                        "center": [float(it.center[0]), float(it.center[1])],
                        "radius": float(it.radius),
                        "angular_size": float(it.angular_size),
                        "head_type": it.head_type,
                        "tail_type": it.tail_type,
                        "dashed": bool(it.dashed),
                        "labels": [lb.to_dict() for lb in it.labels],
                        "badges": [copy.deepcopy(bd) for bd in it.badges],
                        "color": it.color,
                        "line_width": float(it.line_width),
                        "head_size": int(it.head_size),
                    }
                )
            elif isinstance(it, _DividerItem):
                objects_out.append(
                    {
                        "id": it.item_id,
                        "type": "divider",
                        "name": it.name,
                        "semantic_role": it.semantic_role,
                        "tags": list(it.tags),
                        "x0": float(it.x0),
                        "y0": float(it.y0),
                        "x1": float(it.x1),
                        "y1": float(it.y1),
                        "orient": it.orient,
                        "color": it.color,
                        "line_width": float(it.line_width),
                        "dashed": bool(it.dashed),
                        "span_canvas": bool(it.span_canvas),
                        "span_pad": float(it.span_pad),
                        "label_text": it.label_text,
                        "label_pos": it.label_pos,
                        "label_color": it.label_color,
                        "label_size": float(it.label_size),
                        "label_bold": bool(it.label_bold),
                        "label_pad": float(it.label_pad),
                        "pill": bool(it.pill),
                        "pill_fill": it.pill_fill,
                        "pill_border": it.pill_border,
                        "font_family": it.font_family,
                    }
                )
            elif isinstance(it, _ImageItem):
                objects_out.append(it.to_dict())
            elif isinstance(it, _BoxItem):
                objects_out.append(it.to_dict())
            elif isinstance(it, _SphereItem):
                objects_out.append(it.to_dict())
            elif isinstance(it, _TableItem):
                objects_out.append(it.to_dict())
            elif isinstance(it, _VectorDrawingItem):
                objects_out.append(it.to_dict())

        groups_out: List[Dict[str, Any]] = []
        for gname, h in self._named.items():
            if isinstance(h, GroupHandle):
                groups_out.append(
                    {
                        "id": gname,
                        "members": [it.item_id for it in h._collect_items() if it.item_id],
                    }
                )

        return {
            "schema_version": SCHEMA_VERSION,
            "doc_id": doc_id if doc_id is not None else self.doc_id,
            "preset": self.preset,
            "metrics": {
                "bond_length": float(self.bond_length),
                "label_size": float(self.label_size),
                "caption_size": float(self.caption_size),
                "line_width": float(self.line_width),
                "bold_width": float(self.bold_width),
                "bond_spacing": float(self.bond_spacing),
                "hash_spacing": float(self.hash_spacing),
                "margin_width": float(self.margin_width),
            },
            "frame": {
                "frame_width_pt": float(self.frame_width_pt) if self.frame_width_pt is not None else None,
                "frame_height_pt": float(self.frame_height_pt) if self.frame_height_pt is not None else None,
                "white_frame": bool(self.white_frame),
                "center_in_frame": bool(self.center_in_frame),
            },
            "palette": dict(PALETTE),
            "mols": mols_out,
            "objects": objects_out,
            "groups": groups_out,
            "metadata": copy.deepcopy(self.metadata),
        }

    @classmethod
    def from_doc(
        cls,
        doc_or_path: Union[Dict[str, Any], str, Path],
        *,
        use_local_prefs: bool = False,
        prefs_path: Optional[Union[str, Path]] = None,
    ) -> "Canvas":
        """Losslessly rehydrate a live editable Canvas from a `.csmith.json` dict or file path."""
        if isinstance(doc_or_path, (str, Path)):
            p = Path(doc_or_path).expanduser()
            doc = json.loads(p.read_text(encoding="utf-8"))
        elif isinstance(doc_or_path, dict):
            doc = doc_or_path
        else:
            raise ValueError("Canvas.from_doc expects a dict or path to a .csmith.json file.")

        metrics = doc.get("metrics") or {}
        frame = doc.get("frame") or {}
        cv = cls(
            preset=str(doc.get("preset") or "paper"),
            bond_length=float(metrics.get("bond_length", 25.2)),
            label_size=float(metrics["label_size"]) if metrics.get("label_size") is not None else None,
            caption_size=float(metrics["caption_size"]) if metrics.get("caption_size") is not None else None,
            line_width=float(metrics.get("line_width", 1.59)),
            bold_width=float(metrics.get("bold_width", 3.66)),
            bond_spacing=float(metrics.get("bond_spacing", 16.0)),
            hash_spacing=float(metrics.get("hash_spacing", 5.05)),
            margin_width=float(metrics.get("margin_width", 2.01)),
            frame_width_pt=float(frame["frame_width_pt"]) if frame.get("frame_width_pt") is not None else None,
            frame_height_pt=float(frame["frame_height_pt"]) if frame.get("frame_height_pt") is not None else None,
            white_frame=bool(frame["white_frame"]) if frame.get("white_frame") is not None else None,
            center_in_frame=bool(frame["center_in_frame"]) if frame.get("center_in_frame") is not None else None,
            doc_id=doc.get("doc_id"),
            use_local_prefs=use_local_prefs,
            prefs_path=prefs_path,
            metadata=doc.get("metadata") if isinstance(doc.get("metadata"), dict) else None,
        )
        # Preserve explicit None for frame dimensions when saved with None on a preset
        if "frame_width_pt" in frame and frame["frame_width_pt"] is None:
            cv.frame_width_pt = None
        if "frame_height_pt" in frame and frame["frame_height_pt"] is None:
            cv.frame_height_pt = None

        raw_mols = doc.get("mols") or {}
        mol_items_by_id: Dict[str, _MolItem] = {}
        pending_brackets: List[Tuple[_BracketItem, str]] = []

        for obj in doc.get("objects") or []:
            otype = str(obj.get("type", "")).strip().lower()
            oid = str(obj.get("id") or "")
            oname = obj.get("name")
            orole = obj.get("semantic_role")
            otags = obj.get("tags")

            item: Optional[_CanvasItem] = None
            if otype == "mol":
                mid = str(obj["mol_id"])
                if mid not in raw_mols:
                    raise KeyError(f"Object {oid!r} references missing mol_id {mid!r}.")
                mol = Mol.from_doc(raw_mols[mid])
                item_id = oid or cv._alloc_item_id("mol", oname)
                m_item = _MolItem(mol, name=oname, item_id=item_id, semantic_role=orole, tags=otags)
                mol_items_by_id[item_id] = m_item
                item = m_item
            elif otype == "text":
                t_item = _TextItem.from_dict(obj)
                if not t_item.item_id:
                    t_item.item_id = cv._alloc_item_id("text", oname)
                item = t_item
            elif otype == "bracket":
                item_id = oid or cv._alloc_item_id("bracket", oname)
                b_item = _BracketItem(
                    float(obj["x0"]),
                    float(obj["y0"]),
                    float(obj["x1"]),
                    float(obj["y1"]),
                    lip=float(obj.get("lip", 7.0)),
                    color=str(obj.get("color", "#000000")),
                    line_width=float(obj.get("line_width", 1.4)),
                    charge=str(obj.get("charge", "")),
                    charge_size=float(obj.get("charge_size", 12.0)),
                    ring_cy_val=float(obj["ring_cy"]) if obj.get("ring_cy") is not None else None,
                    wrapped_mol=None,
                    name=oname,
                    item_id=item_id,
                    semantic_role=orole,
                    tags=otags,
                )
                if obj.get("wrapped_mol_id"):
                    pending_brackets.append((b_item, str(obj["wrapped_mol_id"])))
                item = b_item
            elif otype == "arrow":
                item_id = oid or cv._alloc_item_id("arrow", oname)
                shafts: List[Dict[str, Any]] = []
                for sh in obj.get("shafts") or []:
                    sh_c = dict(sh)
                    sh_c["tail"] = (float(sh["tail"][0]), float(sh["tail"][1]))
                    sh_c["head"] = (float(sh["head"][0]), float(sh["head"][1]))
                    shafts.append(sh_c)
                labels = [_TextItem.from_dict(lb) for lb in (obj.get("labels") or [])]
                cross = [
                    (float(cl[0]), float(cl[1]), float(cl[2]), float(cl[3]), str(cl[4]), float(cl[5]))
                    for cl in (obj.get("cross_lines") or [])
                ]
                item = _ArrowItem(
                    shafts=shafts,
                    labels=labels,
                    cross_lines=cross,
                    badges=obj.get("badges"),
                    name=oname,
                    item_id=item_id,
                    semantic_role=orole,
                    tags=otags,
                    style=str(obj.get("style", "solid")),
                    color=str(obj.get("color", "#000000")),
                    label_size=float(obj.get("label_size", cv._default_text_size())),
                    explicit_label_size=bool(obj.get("explicit_label_size", True)),
                    line_width=float(obj.get("line_width", 1.4)),
                    head_size=int(obj.get("head_size", 850)),
                    line_gap=float(obj.get("line_gap", 14.5)),
                    parallel_sep=float(obj.get("parallel_sep", 13.5)),
                    above_text=obj.get("above"),
                    below_text=obj.get("below"),
                    paths=copy.deepcopy(obj.get("paths")) if obj.get("paths") is not None else None,
                    src_id=obj.get("src"),
                    dst_id=obj.get("dst"),
                    label_dx=float(obj.get("label_dx", 0.0)),
                    label_dy_above=float(obj.get("label_dy_above", 0.0)),
                    label_dy_below=float(obj.get("label_dy_below", 0.0)),
                )
            elif otype == "curved_arrow":
                item_id = oid or cv._alloc_item_id("curved_arrow", oname)
                item = _CurvedArrowItem(
                    tail=(float(obj["tail"][0]), float(obj["tail"][1])),
                    head=(float(obj["head"][0]), float(obj["head"][1])),
                    center=(float(obj["center"][0]), float(obj["center"][1])),
                    radius=float(obj["radius"]),
                    angular_size=float(obj["angular_size"]),
                    head_type=str(obj.get("head_type", "Full")),
                    tail_type=str(obj.get("tail_type", "")),
                    dashed=bool(obj.get("dashed", False)),
                    labels=[_TextItem.from_dict(ld) for ld in (obj.get("labels") or [])],
                    badges=obj.get("badges"),
                    color=str(obj.get("color", "#000000")),
                    line_width=float(obj.get("line_width", 1.35)),
                    head_size=int(obj.get("head_size", 800)),
                    name=oname,
                    item_id=item_id,
                    semantic_role=orole,
                    tags=otags,
                )
            elif otype == "divider":
                item_id = oid or cv._alloc_item_id("divider", oname)
                item = _DividerItem(
                    float(obj["x0"]),
                    float(obj["y0"]),
                    float(obj["x1"]),
                    float(obj["y1"]),
                    orient=str(obj.get("orient", "h")),
                    color=str(obj.get("color", "#000000")),
                    line_width=float(obj.get("line_width", 0.9)),
                    dashed=bool(obj.get("dashed", False)),
                    span_canvas=bool(obj.get("span_canvas", False)),
                    span_pad=float(obj.get("span_pad", 0.0)),
                    label_text=obj.get("label_text"),
                    label_pos=str(obj.get("label_pos", "center")),
                    label_color=obj.get("label_color"),
                    label_size=float(obj.get("label_size", 11.0)),
                    label_bold=bool(obj.get("label_bold", True)),
                    label_pad=float(obj.get("label_pad", 8.0)),
                    pill=bool(obj.get("pill", False)),
                    pill_fill=obj.get("pill_fill"),
                    pill_border=obj.get("pill_border"),
                    font_family=obj.get("font_family"),
                    name=oname,
                    item_id=item_id,
                    semantic_role=orole,
                    tags=otags,
                )
            elif otype == "image":
                item_id = oid or cv._alloc_item_id("image", oname)
                item = _ImageItem.from_dict(obj, item_id=item_id)
            elif otype == "box":
                item_id = oid or cv._alloc_item_id("box", oname)
                item = _BoxItem.from_dict(obj, item_id=item_id)
            elif otype == "sphere":
                item_id = oid or cv._alloc_item_id("sphere", oname)
                item = _SphereItem.from_dict(obj, item_id=item_id)
            elif otype == "table":
                item_id = oid or cv._alloc_item_id("table", oname)
                item = _TableItem.from_dict(obj, item_id=item_id)
            elif otype == "vector_drawing":
                item_id = oid or cv._alloc_item_id("vector_drawing", oname)
                item = _VectorDrawingItem.from_dict(obj, item_id=item_id)
            else:
                raise ValueError(f"Unsupported canvas document object type {otype!r}.")

            cv._items.append(item)
            handle = ItemHandle(item, cv)
            cv._register_handle(handle, oname)

        for b_item, wrapped_id in pending_brackets:
            if wrapped_id in mol_items_by_id:
                b_item._wrapped_mol = mol_items_by_id[wrapped_id]

        for grp in doc.get("groups") or []:
            gid = str(grp.get("id") or "").strip()
            m_ids = [str(mid) for mid in (grp.get("members") or []) if str(mid) in cv._by_id]
            if gid and m_ids:
                cv.group([cv._by_id[mid] for mid in m_ids], name=gid)

        return cv

    @classmethod
    def from_cdxml(
        cls,
        cdxml_path_or_text: Union[str, Path],
        *,
        preset: str = "paper",
        use_local_prefs: bool = False,
        prefs_path: Optional[Union[str, Path]] = None,
    ) -> "Canvas":
        """Import any standard CDXML file (from chem_draw or desktop ChemDraw) into a live editable Canvas."""
        raw_str = str(cdxml_path_or_text)
        doc_id_default: Optional[str] = None
        if "<CDXML" in raw_str:
            xml_text = raw_str
        else:
            p = Path(cdxml_path_or_text).expanduser()
            xml_text = p.read_text(encoding="utf-8")
            doc_id_default = p.stem

        root = ET.fromstring(xml_text)
        ct: Dict[int, str] = {2: "#FFFFFF", 3: "#000000"}
        ct_el = root.find("colortable")
        if ct_el is not None:
            for i_c, c_el in enumerate(ct_el.findall("color")):
                r_c = max(0, min(255, int(round(float(c_el.attrib.get("r", "0")) * 255.0))))
                g_c = max(0, min(255, int(round(float(c_el.attrib.get("g", "0")) * 255.0))))
                b_c = max(0, min(255, int(round(float(c_el.attrib.get("b", "0")) * 255.0))))
                ct[2 + i_c] = f"#{r_c:02X}{g_c:02X}{b_c:02X}"

        bl = float(root.attrib.get("BondLength", "25.2"))
        lsz = float(root.attrib.get("LabelSize", "14.0"))
        csz = float(root.attrib.get("CaptionSize", "12.0"))
        lw = float(root.attrib.get("LineWidth", "1.59"))
        bw = float(root.attrib.get("BoldWidth", "3.66"))

        cv = cls(
            preset=preset,
            bond_length=bl,
            label_size=lsz,
            caption_size=csz,
            line_width=lw,
            bold_width=bw,
            doc_id=doc_id_default,
            use_local_prefs=use_local_prefs,
            prefs_path=prefs_path,
        )

        page = root.find("page")
        if page is None:
            return cv

        page_w_in = float(page.attrib.get("Width", "0") or "0")
        page_h_in = float(page.attrib.get("Height", "0") or "0")

        # Flatten top-level <group> containers so grouped molecules/arrows/labels are directly editable
        elems: List[ET.Element] = []
        def _collect_page_els(parent: ET.Element) -> None:
            for ch in parent:
                if ch.tag == "group":
                    _collect_page_els(ch)
                else:
                    elems.append(ch)
        _collect_page_els(page)

        arrow_zs = [float(el.attrib.get("Z", "1") or "1") for el in elems if el.tag == "arrow"]
        max_arrow_z: Optional[float] = max(arrow_zs) if arrow_zs else None

        def _xy(attr: Optional[str]) -> Tuple[float, float]:
            pts = [float(v) for v in (attr or "").split()]
            return (pts[0], pts[1]) if len(pts) >= 2 else (0.0, 0.0)

        def _bb(attr: Optional[str]) -> Tuple[float, float, float, float]:
            pts = [float(v) for v in (attr or "").split()]
            return (pts[0], pts[1], pts[2], pts[3]) if len(pts) >= 4 else (0.0, 0.0, 0.0, 0.0)

        for el in elems:
            z_v = float(el.attrib.get("Z", "1") or "1")
            c_hex = ct.get(int(el.attrib.get("color", "3") or "3"), "#000000")
            if el.tag == "fragment":
                mol = Mol.from_cdxml_fragment(el, colortable=ct, bond_length=bl, label_size=lsz)
                iid = cv._alloc_item_id("mol", None)
                item = _MolItem(mol, name=iid, item_id=iid)
                cv._items.append(item)
                cv._register_handle(ItemHandle(item, cv), iid)
            elif el.tag == "arrow":
                tx, ty = _xy(el.attrib.get("Tail3D"))
                hx, hy = _xy(el.attrib.get("Head3D"))
                lw_a = float(el.attrib.get("LineWidth", str(lw)) or lw)
                hsz_a = int(float(el.attrib.get("HeadSize", "850") or "850"))
                if "Center3D" in el.attrib and "AngularSize" in el.attrib:
                    cx_a, cy_a = _xy(el.attrib.get("Center3D"))
                    maj_x, maj_y = _xy(el.attrib.get("MajorAxisEnd3D"))
                    rad_a = math.hypot(maj_x - cx_a, maj_y - cy_a) or math.hypot(tx - cx_a, ty - cy_a) or 20.0
                    iid = cv._alloc_item_id("curved_arrow", None)
                    item = _CurvedArrowItem(
                        tail=(tx, ty),
                        head=(hx, hy),
                        center=(cx_a, cy_a),
                        radius=rad_a,
                        angular_size=float(el.attrib.get("AngularSize", "90.0") or "90.0"),
                        head_type=str(el.attrib.get("ArrowheadHead", "Full") or "Full"),
                        color=c_hex,
                        line_width=lw_a,
                        head_size=hsz_a,
                        name=iid,
                        item_id=iid,
                    )
                else:
                    iid = cv._alloc_item_id("arrow", None)
                    sh = {
                        "tail": (tx, ty),
                        "head": (hx, hy),
                        "head_type": str(el.attrib.get("ArrowheadHead", "Full") or "Full"),
                        "tail_type": str(el.attrib.get("ArrowheadTail", "") or ""),
                        "arrow_style": str(el.attrib.get("ArrowheadType", "Solid") or "Solid"),
                        "line_type": str(el.attrib.get("LineType", "") or ""),
                        "shaft_spacing": int(float(el.attrib.get("ArrowShaftSpacing", "0") or "0")),
                        "color": c_hex,
                        "line_width": lw_a,
                        "head_size": hsz_a,
                    }
                    item = _ArrowItem(shafts=[sh], labels=[], name=iid, item_id=iid)
                cv._items.append(item)
                cv._register_handle(ItemHandle(item, cv), iid)
            elif el.tag == "t":
                tx, ty = _xy(el.attrib.get("p"))
                just = str(
                    el.attrib.get("CaptionJustification")
                    or el.attrib.get("Justification")
                    or "Left"
                )
                spans: List[RichSpan] = []
                sz_last = csz
                for s_el in el.findall("s"):
                    stxt = s_el.text or ""
                    if not stxt:
                        continue
                    fc = int(s_el.attrib.get("face", "0") or "0")
                    scol = ct.get(int(s_el.attrib.get("color", "3") or "3"), c_hex)
                    ssz = float(s_el.attrib.get("size", str(csz)) or csz)
                    sz_last = ssz
                    fid = int(s_el.attrib.get("font", "3") or "3")
                    is_formula = (fc & 96) == 96
                    scr = "normal" if is_formula else ("super" if (fc & 64) else ("sub" if (fc & 32) else "normal"))
                    spans.append(
                        RichSpan(
                            text=stxt,
                            color=scol,
                            bold=bool(fc & 1),
                            italic=bool(fc & 2),
                            script=scr,
                            is_symbol=(fid == 7),
                            size=ssz,
                        )
                    )
                if spans:
                    iid = cv._alloc_item_id("text", None)
                    item = _TextItem(spans, tx, ty, just=just, size=sz_last, name=iid, item_id=iid)
                    cv._items.append(item)
                    cv._register_handle(ItemHandle(item, cv), iid)
            elif el.tag == "graphic":
                gtype = el.attrib.get("GraphicType", "")
                x0, y0, x1, y1 = _bb(el.attrib.get("BoundingBox"))
                lw_g = float(el.attrib.get("LineWidth", str(lw)) or lw)
                dashed_g = "dashed" in str(el.attrib.get("LineType", "")).lower()
                if gtype == "Rectangle":
                    rt = str(el.attrib.get("RectangleType", "")).lower()
                    ft = str(el.attrib.get("FillType", "")).lower()
                    fill_s = ("solid" in ft) or ("filled" in rt)
                    # Skip invisible white page-frame border emitted by locked-frame presets
                    if (
                        not fill_s
                        and c_hex.upper() == "#FFFFFF"
                        and page_w_in > 0
                        and abs(abs(x1 - x0) - page_w_in) < 2.0
                        and abs(abs(y1 - y0) - page_h_in) < 2.0
                    ):
                        continue
                    is_white_pill = fill_s and ("roundedge" in rt) and c_hex.upper() in ("#FFFFFF", "#FFF")
                    layer_g = "mask" if (is_white_pill or (max_arrow_z is not None and z_v > max_arrow_z)) else "background"
                    iid = cv._alloc_item_id("box", None)
                    item = _BoxItem(
                        x0,
                        y0,
                        x1,
                        y1,
                        fill=c_hex if fill_s else None,
                        border=c_hex if (not fill_s and lw_g > 0) else None,
                        line_width=lw_g,
                        dashed=dashed_g,
                        rounded=("roundedge" in rt) or ("CornerRadius" in el.attrib),
                        corner_radius=float(el.attrib.get("CornerRadius", "600") or "600"),
                        shadow=("shadow" in rt) or ("ShadowSize" in el.attrib),
                        layer=layer_g,
                        name=iid,
                        item_id=iid,
                    )
                    cv._items.append(item)
                    cv._register_handle(ItemHandle(item, cv), iid)
                elif gtype == "Line":
                    orient_g = "v" if abs(x1 - x0) < abs(y1 - y0) else "h"
                    iid = cv._alloc_item_id("divider", None)
                    item = _DividerItem(
                        x0,
                        y0,
                        x1,
                        y1,
                        orient=orient_g,
                        color=c_hex,
                        line_width=lw_g,
                        dashed=dashed_g,
                        name=iid,
                        item_id=iid,
                    )
                    cv._items.append(item)
                    cv._register_handle(ItemHandle(item, cv), iid)

        return cv

    def save_doc(self, out_path: Union[str, Path], *, doc_id: Optional[str] = None) -> Path:
        """Write reversible `.csmith.json` document to disk."""
        dst = Path(out_path).expanduser()
        if not dst.name.lower().endswith(".csmith.json") and dst.suffix.lower() != ".json":
            dst = dst.with_name(f"{dst.stem}.csmith.json")
        dst.parent.mkdir(parents=True, exist_ok=True)
        eff_id = doc_id if doc_id is not None else (self.doc_id or dst.name.replace(".csmith.json", "").replace(".json", ""))
        payload = self.to_doc(doc_id=eff_id)
        dst.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return dst

    @classmethod
    def load_doc(
        cls,
        path: Union[str, Path],
        *,
        use_local_prefs: bool = False,
        prefs_path: Optional[Union[str, Path]] = None,
    ) -> "Canvas":
        """Load a live editable Canvas directly from a `.csmith.json` file."""
        return cls.from_doc(path, use_local_prefs=use_local_prefs, prefs_path=prefs_path)

    # ------------------------------------------------------------------
    # 9. Pure DTD-Valid CDXML Assembly + Native CDX / PNG / SVG Export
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
        if self.use_local_prefs and not self._prefs_applied:
            self.apply_local_preferences()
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
        font_table = FontTable()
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
            spans_to_s_elements(t_el, ti.spans, color_table, default_size=ti.size, font_table=font_table)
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
            wavy: bool = False,
            layer: Optional[str] = None,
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
            if wavy:
                attrs["LineType"] = "Wavy"
            elif dashed:
                attrs["LineType"] = "Dashed"
            if layer:
                attrs["ChemSmithLayer"] = str(layer)
            return ET.Element("graphic", attrs)

        def emit_badge_elems(badges: Sequence[Dict[str, Any]]) -> None:
            for bd in badges:
                bx, by = float(bd["x"]) + dx, float(bd["y"]) + dy
                rx_b, ry_b = float(bd["rx"]), float(bd["ry"])
                f_idx = color_table.register(str(bd.get("fill", "#111827")))
                if str(bd.get("style", "circle")) == "pill":
                    bb_b = f"{bx - rx_b:.2f} {by - ry_b:.2f} {bx + rx_b:.2f} {by + ry_b:.2f}"
                    page_fg.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Rectangle",
                                "RectangleType": "RoundEdge Filled",
                                "FillType": "Solid",
                                "CornerRadius": "900",
                                "BoundingBox": bb_b,
                                "color": str(f_idx),
                                "LineWidth": "0.00",
                                "ChemSmithLayer": "badge",
                            },
                        )
                    )
                    if bd.get("border"):
                        b_idx = color_table.register(str(bd["border"]))
                        page_fg.append(
                            ET.Element(
                                "graphic",
                                {
                                    "id": alloc_id(),
                                    "Z": alloc_z(),
                                    "GraphicType": "Rectangle",
                                    "RectangleType": "RoundEdge",
                                    "CornerRadius": "900",
                                    "BoundingBox": bb_b,
                                    "color": str(b_idx),
                                    "LineWidth": f"{float(bd.get('line_width', 1.0)):.2f}",
                                    "ChemSmithLayer": "badge",
                                },
                            )
                        )
                else:
                    bb_b = f"{bx - rx_b:.2f} {by - ry_b:.2f} {bx + rx_b:.2f} {by + ry_b:.2f}"
                    page_fg.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Oval",
                                "OvalType": "Circle Filled",
                                "FillType": "Solid",
                                "FillOpacity": "1.0",
                                "Center3D": f"{bx:.2f} {by:.2f} 0",
                                "MajorAxisEnd3D": f"{bx + rx_b:.2f} {by:.2f} 0",
                                "MinorAxisEnd3D": f"{bx:.2f} {by + ry_b:.2f} 0",
                                "BoundingBox": bb_b,
                                "color": str(f_idx),
                                "LineWidth": "0.00",
                                "ChemSmithLayer": "badge",
                            },
                        )
                    )
                    if bd.get("border"):
                        b_idx = color_table.register(str(bd["border"]))
                        page_fg.append(
                            ET.Element(
                                "graphic",
                                {
                                    "id": alloc_id(),
                                    "Z": alloc_z(),
                                    "GraphicType": "Oval",
                                    "OvalType": "Circle",
                                    "Center3D": f"{bx:.2f} {by:.2f} 0",
                                    "MajorAxisEnd3D": f"{bx + rx_b:.2f} {by:.2f} 0",
                                    "MinorAxisEnd3D": f"{bx:.2f} {by + ry_b:.2f} 0",
                                    "BoundingBox": bb_b,
                                    "color": str(b_idx),
                                    "LineWidth": f"{float(bd.get('line_width', 1.0)):.2f}",
                                    "ChemSmithLayer": "badge",
                                },
                            )
                        )
                b_sz = float(bd.get("size", 9.5))
                b_col = str(bd.get("color", "#FFFFFF"))
                b_sp = parse_workbench_text(str(bd.get("text", "")), default_color=b_col, default_bold=bool(bd.get("bold", True)), default_size=b_sz, auto_chem=True)
                b_ti = _TextItem(b_sp, float(bd["x"]), float(bd["y"]) + 0.34 * b_sz, just="Center", size=b_sz)
                page_fg.append(emit_text_elem(b_ti))

        for it in self._items:
            if isinstance(it, _DividerItem):
                lay_dv = it._compute_label_layout()
                if lay_dv is not None:
                    for seg in lay_dv["segments"]:
                        page_bg.append(
                            emit_line_elem(
                                seg[0],
                                seg[1],
                                seg[2],
                                seg[3],
                                color_hex=it.color,
                                line_width=it.line_width,
                                dashed=it.dashed,
                            )
                        )
                    if lay_dv["pill_box"] is not None:
                        px0, py0, px1, py1 = lay_dv["pill_box"]
                        bb_p = f"{px0 + dx:.2f} {py0 + dy:.2f} {px1 + dx:.2f} {py1 + dy:.2f}"
                        if it.pill_fill:
                            pfc = color_table.register(it.pill_fill)
                            page_bg.append(
                                ET.Element(
                                    "graphic",
                                    {
                                        "id": alloc_id(),
                                        "Z": alloc_z(),
                                        "GraphicType": "Rectangle",
                                        "RectangleType": "RoundEdge Filled",
                                        "FillType": "Solid",
                                        "CornerRadius": "900",
                                        "BoundingBox": bb_p,
                                        "color": str(pfc),
                                        "LineWidth": "0.00",
                                    },
                                )
                            )
                        if it.pill_border:
                            pbc = color_table.register(it.pill_border)
                            page_mid.append(
                                ET.Element(
                                    "graphic",
                                    {
                                        "id": alloc_id(),
                                        "Z": alloc_z(),
                                        "GraphicType": "Rectangle",
                                        "RectangleType": "RoundEdge",
                                        "CornerRadius": "900",
                                        "BoundingBox": bb_p,
                                        "color": str(pbc),
                                        "LineWidth": f"{max(0.85, it.line_width):.2f}",
                                    },
                                )
                            )
                    page_fg.append(emit_text_elem(lay_dv["text_item"]))
                else:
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
            elif isinstance(it, _ImageItem):
                img_bucket = page_bg if it.layer == "background" else page_mid
                bc_hex = it.border or "#CBD5E1"
                bc_idx = color_table.register(bc_hex)
                img_attrs: Dict[str, str] = {
                    "id": alloc_id(),
                    "Z": alloc_z(),
                    "GraphicType": "Rectangle",
                    "FillType": "None",
                    "BoundingBox": f"{it.x0 + dx:.2f} {it.y0 + dy:.2f} {it.x1 + dx:.2f} {it.y1 + dy:.2f}",
                    "color": str(bc_idx),
                    "LineWidth": f"{it.border_width:.2f}" if it.border else "0.00",
                    "ChemSmithImagePath": it.path,
                    "ChemSmithImageClip": it.clip,
                    "ChemSmithImageRx": f"{it.corner_radius:.2f}",
                    "ChemSmithImageOpacity": f"{it.opacity:.3f}",
                    "ChemSmithImageLayer": it.layer,
                }
                if it.border:
                    img_attrs["ChemSmithImageBorder"] = it.border
                    img_attrs["ChemSmithImageBorderWidth"] = f"{it.border_width:.2f}"
                img_bucket.append(ET.Element("graphic", img_attrs))
                if it.caption_item is not None:
                    page_fg.append(emit_text_elem(it.caption_item))
                if it.symbol_item is not None:
                    page_fg.append(emit_text_elem(it.symbol_item))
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
                    if sh.get("wavy") or str(sh.get("line_type", "")).lower() == "wavy":
                        dx_w, dy_w = hx - tx, hy - ty
                        L_w = math.hypot(dx_w, dy_w) or 1.0
                        ux_w, uy_w = dx_w / L_w, dy_w / L_w
                        head_trim = min(7.0, 0.35 * L_w)
                        wx2, wy2 = hx - ux_w * head_trim, hy - uy_w * head_trim
                        page_mid.append(
                            emit_line_elem(
                                tx,
                                ty,
                                wx2,
                                wy2,
                                color_hex=sh["color"],
                                line_width=float(sh.get("line_width", 1.4)),
                                wavy=True,
                            )
                        )
                        a_attr_w: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "Tail3D": f"{wx2 + dx:.2f} {wy2 + dy:.2f} 0",
                            "Head3D": f"{hx + dx:.2f} {hy + dy:.2f} 0",
                            "ArrowheadHead": sh.get("head_type", "Full"),
                            "ArrowheadType": "Solid",
                            "HeadSize": str(int(sh.get("head_size", 850))),
                            "HeadCenterSize": "750",
                            "HeadWidth": "300",
                            "LineWidth": f"{float(sh.get('line_width', 1.4)):.2f}",
                            "color": str(cidx),
                        }
                        page_mid.append(ET.Element("arrow", a_attr_w))
                        continue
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
                if it.badges:
                    emit_badge_elems(it.badges)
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
                if it.tail_type:
                    a_attr["ArrowheadTail"] = it.tail_type
                if it.dashed:
                    a_attr["LineType"] = "Dashed"
                page_mid.append(ET.Element("arrow", a_attr))
                if it.badges:
                    emit_badge_elems(it.badges)
                for lb in it.labels:
                    page_fg.append(emit_text_elem(lb))
            elif isinstance(it, _TextItem):
                page_fg.append(emit_text_elem(it))
            elif isinstance(it, _BoxItem):
                target_bucket = page_bg if it.layer == "background" else page_fg
                layer_tag = "bg" if it.layer == "background" else ("badge" if it.layer == "mask" else "foreground")
                bb_str = (
                    f"{it.x0 + dx:.2f} {it.y0 + dy:.2f} "
                    f"{it.x1 + dx:.2f} {it.y1 + dy:.2f}"
                )
                if it.shape == "oval":
                    ocx = 0.5 * (it.x0 + it.x1) + dx
                    ocy = 0.5 * (it.y0 + it.y1) + dy
                    orx = 0.5 * (it.x1 - it.x0)
                    ory = 0.5 * (it.y1 - it.y0)
                    if it.fill:
                        fcidx = color_table.register(it.fill)
                        target_bucket.append(
                            ET.Element(
                                "graphic",
                                {
                                    "id": alloc_id(),
                                    "Z": alloc_z(),
                                    "GraphicType": "Oval",
                                    "OvalType": "Circle Filled",
                                    "FillType": "Solid",
                                    "FillOpacity": f"{it.fill_opacity:.3f}",
                                    "Center3D": f"{ocx:.2f} {ocy:.2f} 0",
                                    "MajorAxisEnd3D": f"{ocx + orx:.2f} {ocy:.2f} 0",
                                    "MinorAxisEnd3D": f"{ocx:.2f} {ocy + ory:.2f} 0",
                                    "BoundingBox": bb_str,
                                    "color": str(fcidx),
                                    "LineWidth": "0.00",
                                    "ChemSmithLayer": layer_tag,
                                },
                            )
                        )
                    if it.border and it.line_width > 0.0:
                        bcidx = color_table.register(it.border)
                        ov_b_attr: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "GraphicType": "Oval",
                            "OvalType": "Circle",
                            "Center3D": f"{ocx:.2f} {ocy:.2f} 0",
                            "MajorAxisEnd3D": f"{ocx + orx:.2f} {ocy:.2f} 0",
                            "MinorAxisEnd3D": f"{ocx:.2f} {ocy + ory:.2f} 0",
                            "BoundingBox": bb_str,
                            "color": str(bcidx),
                            "LineWidth": f"{it.line_width:.2f}",
                            "ChemSmithLayer": layer_tag,
                        }
                        if it.dashed:
                            ov_b_attr["LineType"] = "Dashed"
                        target_bucket.append(ET.Element("graphic", ov_b_attr))
                else:
                    if it.fill or it.fill_gradient:
                        fcidx = color_table.register(it.fill or it.fill_gradient[0])
                        f_attr: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "GraphicType": "Rectangle",
                            "FillType": "Solid",
                            "BoundingBox": bb_str,
                            "color": str(fcidx),
                            "LineWidth": "0.00",
                            "ChemSmithLayer": layer_tag,
                        }
                        if it.fill_opacity < 0.999:
                            f_attr["FillOpacity"] = f"{it.fill_opacity:.3f}"
                        if it.fill_gradient:
                            f_attr["ChemSmithGradient"] = ",".join(it.fill_gradient)
                            f_attr["ChemSmithGradientOrient"] = it.gradient_orient
                        if it.rounded:
                            f_attr["RectangleType"] = "RoundEdge Filled"
                            f_attr["CornerRadius"] = f"{int(round(it.corner_radius))}"
                        elif it.shadow:
                            f_attr["RectangleType"] = "Shadow Filled"
                        target_bucket.append(ET.Element("graphic", f_attr))
                    if it.header_bar is not None:
                        hy1_abs = float(it.header_bar["y1"]) + dy
                        hbc_idx = color_table.register(str(it.header_bar["bg"]))
                        hb_top_attr: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "GraphicType": "Rectangle",
                            "FillType": "Solid",
                            "BoundingBox": f"{it.x0 + dx:.2f} {it.y0 + dy:.2f} {it.x1 + dx:.2f} {hy1_abs:.2f}",
                            "color": str(hbc_idx),
                            "LineWidth": "0.00",
                            "ChemSmithLayer": layer_tag,
                        }
                        if it.rounded:
                            hb_top_attr["RectangleType"] = "RoundEdge Filled"
                            hb_top_attr["CornerRadius"] = f"{int(round(it.corner_radius))}"
                        target_bucket.append(ET.Element("graphic", hb_top_attr))
                        if it.rounded and (hy1_abs - (it.y0 + dy)) > 8.0:
                            # Square off only the lower seam of the top header bar
                            sq_y0 = max(it.y0 + dy + 4.0, hy1_abs - 6.0)
                            target_bucket.append(
                                ET.Element(
                                    "graphic",
                                    {
                                        "id": alloc_id(),
                                        "Z": alloc_z(),
                                        "GraphicType": "Rectangle",
                                        "FillType": "Solid",
                                        "BoundingBox": f"{it.x0 + dx:.2f} {sq_y0:.2f} {it.x1 + dx:.2f} {hy1_abs:.2f}",
                                        "color": str(hbc_idx),
                                        "LineWidth": "0.00",
                                        "ChemSmithLayer": layer_tag,
                                    },
                                )
                            )
                        if isinstance(it.header_bar.get("text_item"), _TextItem):
                            page_fg.append(emit_text_elem(it.header_bar["text_item"]))
                    if it.border and it.line_width > 0.0:
                        bcidx = color_table.register(it.border)
                        b_attr: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "GraphicType": "Rectangle",
                            "BoundingBox": bb_str,
                            "color": str(bcidx),
                            "LineWidth": f"{it.line_width:.2f}",
                            "ChemSmithLayer": layer_tag,
                        }
                        if it.rounded:
                            b_attr["RectangleType"] = "RoundEdge"
                            b_attr["CornerRadius"] = f"{int(round(it.corner_radius))}"
                        elif it.shadow:
                            b_attr["RectangleType"] = "Shadow"
                        if it.dashed:
                            b_attr["LineType"] = "Dashed"
                        target_bucket.append(ET.Element("graphic", b_attr))
                if it.label_item is not None:
                    page_fg.append(emit_text_elem(it.label_item))
            elif isinstance(it, _SphereItem):
                sp_bucket = page_bg if it.layer == "background" else page_fg
                cx_s, cy_s, r_s = it.cx + dx, it.cy + dy, it.radius
                scidx = color_table.register(it.color)
                ot_s = it.orbital_type
                ot_s_low = ot_s.lower()
                sp_bucket.append(
                    ET.Element(
                        "graphic",
                        {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "GraphicType": "Orbital",
                            "OvalType": "Circle Shaded" if "shaded" in ot_s_low else "Circle Filled",
                            "OrbitalType": ot_s,
                            "Center3D": f"{cx_s:.2f} {cy_s:.2f} 0",
                            "MajorAxisEnd3D": f"{cx_s + r_s:.2f} {cy_s:.2f} 0",
                            "MinorAxisEnd3D": f"{cx_s:.2f} {cy_s + r_s:.2f} 0",
                            "BoundingBox": f"{cx_s - r_s:.2f} {cy_s - r_s:.2f} {cx_s + r_s:.2f} {cy_s + r_s:.2f}",
                            "LineWidth": f"{it.line_width:.2f}",
                            "color": str(scidx),
                        },
                    )
                )
                if it.border:
                    bcidx_s = color_table.register(it.border)
                    sp_bucket.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Oval",
                                "OvalType": "Circle",
                                "Center3D": f"{cx_s:.2f} {cy_s:.2f} 0",
                                "MajorAxisEnd3D": f"{cx_s + r_s:.2f} {cy_s:.2f} 0",
                                "MinorAxisEnd3D": f"{cx_s:.2f} {cy_s + r_s:.2f} 0",
                                "BoundingBox": f"{cx_s - r_s:.2f} {cy_s - r_s:.2f} {cx_s + r_s:.2f} {cy_s + r_s:.2f}",
                                "LineWidth": f"{it.line_width:.2f}",
                                "color": str(bcidx_s),
                            },
                        )
                    )
                if it.label_item is not None:
                    page_fg.append(emit_text_elem(it.label_item))
            elif isinstance(it, _TableItem):
                for r in it.rects:
                    rcidx = color_table.register(str(r["color"]))
                    page_bg.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Rectangle",
                                "FillType": "Solid",
                                "BoundingBox": (
                                    f"{float(r['x0']) + dx:.2f} {float(r['y0']) + dy:.2f} "
                                    f"{float(r['x1']) + dx:.2f} {float(r['y1']) + dy:.2f}"
                                ),
                                "color": str(rcidx),
                                "LineWidth": "0.00",
                            },
                        )
                    )
                for ln in it.lines:
                    page_mid.append(
                        emit_line_elem(
                            float(ln["x0"]),
                            float(ln["y0"]),
                            float(ln["x1"]),
                            float(ln["y1"]),
                            color_hex=str(ln.get("color", "#000000")),
                            line_width=float(ln.get("line_width", 1.0)),
                            dashed=bool(ln.get("dashed", False)),
                        )
                    )
                for t_cell in it.texts:
                    page_fg.append(emit_text_elem(t_cell))
                for m_cell in it.mols:
                    mbgs, mfrag, mfgs = m_cell.to_xml_elements(alloc_id, alloc_z, color_table, dx=dx, dy=dy)
                    page_bg.extend(mbgs)
                    page_mid.append(mfrag)
                    page_fg.extend(mfgs)
            elif isinstance(it, _VectorDrawingItem):
                def _poly_to_cdx_curve_pts_str(pts_list: Sequence[Tuple[float, float]]) -> str:
                    """Encode a closed polygon in native ChemDraw 3*N node-triplet format (in, anchor, out)."""
                    out_pts: List[Tuple[float, float]] = []
                    for pt_v in pts_list:
                        vx, vy = float(pt_v[0]) + dx, float(pt_v[1]) + dy
                        out_pts.extend([(vx, vy), (vx, vy), (vx, vy)])
                    return " ".join(f"{px_v:.2f} {py_v:.2f}" for px_v, py_v in out_pts)

                def _cubic_to_cdx_curve_pts_str(pts_list: Sequence[Tuple[float, float]]) -> str:
                    """Convert cubic Bezier control points (3*k+1) or existing 3*N triplets to native ChemDraw 3*N triplets."""
                    shifted = [(float(px_c) + dx, float(py_c) + dy) for px_c, py_c in pts_list]
                    n_in = len(shifted)
                    if n_in >= 6 and n_in % 3 == 0:
                        triplets = shifted
                    elif n_in >= 4 and (n_in - 1) % 3 == 0:
                        k_segs = (n_in - 1) // 3
                        triplets = [shifted[0], shifted[0], shifted[1]]
                        for seg_i in range(1, k_segs):
                            base_i = 3 * seg_i
                            triplets.extend([shifted[base_i - 1], shifted[base_i], shifted[base_i + 1]])
                        triplets.extend([shifted[-2], shifted[-1], shifted[-1]])
                    else:
                        triplets = []
                        for vx, vy in shifted:
                            triplets.extend([(vx, vy), (vx, vy), (vx, vy)])
                    return " ".join(f"{px_v:.2f} {py_v:.2f}" for px_v, py_v in triplets)

                for r in it.rects:
                    rx0, ry0, rx1, ry1 = float(r["x0"]) + dx, float(r["y0"]) + dy, float(r["x1"]) + dx, float(r["y1"]) + dy
                    bb_r = f"{min(rx0, rx1):.2f} {min(ry0, ry1):.2f} {max(rx0, rx1):.2f} {max(ry0, ry1):.2f}"
                    rlay = str(r.get("layer", "mid") or "mid").strip().lower()
                    rbucket = page_fg if rlay == "foreground" else (page_bg if rlay == "bg" else page_mid)
                    cl_r = rlay if rlay in ("bg", "mid", "foreground", "badge") else "mid"
                    if r.get("fill") or r.get("fill_gradient"):
                        fc_r = color_table.register(str(r.get("fill") or r["fill_gradient"][0]))
                        ra: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "GraphicType": "Rectangle",
                            "FillType": "Solid",
                            "BoundingBox": bb_r,
                            "color": str(fc_r),
                            "LineWidth": "0.00",
                            "ChemSmithLayer": cl_r,
                        }
                        if float(r.get("fill_opacity", 1.0)) < 0.999:
                            ra["FillOpacity"] = f"{float(r['fill_opacity']):.3f}"
                        if r.get("fill_gradient"):
                            ra["ChemSmithGradient"] = ",".join(str(c) for c in r["fill_gradient"])
                            ra["ChemSmithGradientOrient"] = str(r.get("gradient_orient", "h"))
                        if r.get("rounded"):
                            ra["RectangleType"] = "RoundEdge Filled"
                            ra["CornerRadius"] = str(int(round(float(r.get("corner_radius", 400)))))
                        rbucket.append(ET.Element("graphic", ra))
                    if r.get("stroke") and float(r.get("line_width", 1.0)) > 0.0:
                        sc_r = color_table.register(str(r["stroke"]))
                        sa: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "GraphicType": "Rectangle",
                            "BoundingBox": bb_r,
                            "color": str(sc_r),
                            "LineWidth": f"{float(r.get('line_width', 1.0)):.2f}",
                            "ChemSmithLayer": cl_r,
                        }
                        if r.get("rounded"):
                            sa["RectangleType"] = "RoundEdge"
                            sa["CornerRadius"] = str(int(round(float(r.get("corner_radius", 400)))))
                        if r.get("dashed"):
                            sa["LineType"] = "Dashed"
                        rbucket.append(ET.Element("graphic", sa))
                for o in it.ovals:
                    ocx, ocy = float(o["cx"]) + dx, float(o["cy"]) + dy
                    orx, ory = float(o["rx"]), float(o["ry"])
                    bb_o = f"{ocx - orx:.2f} {ocy - ory:.2f} {ocx + orx:.2f} {ocy + ory:.2f}"
                    olay = str(o.get("layer", "foreground") or "foreground").strip().lower()
                    obucket = page_bg if olay == "bg" else (page_mid if olay == "mid" else page_fg)
                    cl_o = olay if olay in ("bg", "mid", "foreground", "badge") else "foreground"
                    if o.get("fill"):
                        fc_o = color_table.register(str(o["fill"]))
                        is_sh_o = bool(o.get("gradient_sphere", False))
                        oa: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "GraphicType": "Orbital" if is_sh_o else "Oval",
                            "OvalType": "Circle Shaded" if is_sh_o else "Circle Filled",
                            "FillType": "Shaded" if is_sh_o else "Solid",
                            "Center3D": f"{ocx:.2f} {ocy:.2f} 0",
                            "MajorAxisEnd3D": f"{ocx + orx:.2f} {ocy:.2f} 0",
                            "MinorAxisEnd3D": f"{ocx:.2f} {ocy + ory:.2f} 0",
                            "BoundingBox": bb_o,
                            "color": str(fc_o),
                            "LineWidth": "0.00",
                            "ChemSmithLayer": cl_o,
                        }
                        if is_sh_o:
                            oa["OrbitalType"] = "sShaded"
                        if float(o.get("fill_opacity", 1.0)) < 0.999:
                            oa["FillOpacity"] = f"{float(o['fill_opacity']):.3f}"
                        obucket.append(ET.Element("graphic", oa))
                    if o.get("stroke") and float(o.get("line_width", 1.0)) > 0.0:
                        sc_o = color_table.register(str(o["stroke"]))
                        osa: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "GraphicType": "Oval",
                            "OvalType": "Circle",
                            "Center3D": f"{ocx:.2f} {ocy:.2f} 0",
                            "MajorAxisEnd3D": f"{ocx + orx:.2f} {ocy:.2f} 0",
                            "MinorAxisEnd3D": f"{ocx:.2f} {ocy + ory:.2f} 0",
                            "BoundingBox": bb_o,
                            "color": str(sc_o),
                            "LineWidth": f"{float(o.get('line_width', 1.0)):.2f}",
                            "ChemSmithLayer": cl_o,
                        }
                        if o.get("dashed"):
                            osa["LineType"] = "Dashed"
                        obucket.append(ET.Element("graphic", osa))
                for p in it.polygons:
                    pts_p = p.get("points") or ()
                    if len(pts_p) < 2:
                        continue
                    closed_p = bool(p.get("closed", True))
                    play = str(p.get("layer", "foreground") or "foreground").strip().lower()
                    pbucket = page_bg if play == "bg" else (page_mid if play == "mid" else page_fg)
                    if not closed_p or len(pts_p) == 2:
                        sc_p = str(p.get("stroke") or p.get("color") or "#000000")
                        lw_p = float(p.get("line_width", 1.3))
                        ln_lay = "foreground" if play == "foreground" else None
                        for pi_l in range(len(pts_p) - 1):
                            pbucket.append(
                                emit_line_elem(
                                    float(pts_p[pi_l][0]), float(pts_p[pi_l][1]),
                                    float(pts_p[pi_l + 1][0]), float(pts_p[pi_l + 1][1]),
                                    color_hex=sc_p, line_width=lw_p, layer=ln_lay,
                                )
                            )
                        continue
                    cpts_str = _poly_to_cdx_curve_pts_str(pts_p)
                    xs_p = [float(px_p) + dx for px_p, _ in pts_p]
                    ys_p = [float(py_p) + dy for _, py_p in pts_p]
                    bb_p = f"{min(xs_p):.2f} {min(ys_p):.2f} {max(xs_p):.2f} {max(ys_p):.2f}"
                    cl_p = play if play in ("bg", "mid", "foreground", "arrow", "badge") else "foreground"
                    if p.get("fill"):
                        fc_p = color_table.register(str(p["fill"]))
                        pa: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "Closed": "yes",
                            "CurveType": "129",
                            "FillType": "Solid",
                            "ArrowheadType": "Solid",
                            "FillOpacity": f"{float(p.get('fill_opacity', 1.0)):.3f}",
                            "CurvePoints": cpts_str,
                            "BoundingBox": bb_p,
                            "color": str(fc_p),
                            "LineWidth": "0.00",
                            "ChemSmithLayer": cl_p,
                        }
                        pbucket.append(ET.Element("curve", pa))
                    if p.get("stroke") and float(p.get("line_width", 1.0)) > 0.0:
                        sc_p = color_table.register(str(p["stroke"]))
                        pbucket.append(
                            ET.Element(
                                "curve",
                                {
                                    "id": alloc_id(),
                                    "Z": alloc_z(),
                                    "Closed": "yes",
                                    "CurveType": "1",
                                    "FillType": "None",
                                    "ArrowheadType": "Solid",
                                    "CurvePoints": cpts_str,
                                    "BoundingBox": bb_p,
                                    "color": str(sc_p),
                                    "LineWidth": f"{float(p.get('line_width', 1.0)):.2f}",
                                    "ChemSmithLayer": cl_p,
                                },
                            )
                        )
                for c in it.curves:
                    pts_c = c.get("points") or ()
                    if len(pts_c) >= 4:
                        cc_idx = color_table.register(str(c.get("color", "#000000")))
                        cpts_c = _cubic_to_cdx_curve_pts_str(pts_c)
                        xs_c = [float(px_c) + dx for px_c, _ in pts_c]
                        ys_c = [float(py_c) + dy for _, py_c in pts_c]
                        c_attr: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "FillType": "None",
                            "ArrowheadType": "Solid",
                            "CurvePoints": cpts_c,
                            "BoundingBox": f"{min(xs_c):.2f} {min(ys_c):.2f} {max(xs_c):.2f} {max(ys_c):.2f}",
                            "color": str(cc_idx),
                            "LineWidth": f"{float(c.get('line_width', 1.25)):.2f}",
                            "ChemSmithLayer": "arrow",
                        }
                        if c.get("dashed"):
                            c_attr["CurveType"] = "2"
                            c_attr["LineType"] = "Dashed"
                        page_mid.append(ET.Element("curve", c_attr))
                for ln in it.lines:
                    ln_l = str(ln.get("layer", "") or "").strip().lower()
                    ln_b = page_fg if ln_l == "foreground" else page_mid
                    ln_b.append(
                        emit_line_elem(
                            float(ln["x0"]),
                            float(ln["y0"]),
                            float(ln["x1"]),
                            float(ln["y1"]),
                            color_hex=str(ln.get("color", "#000000")),
                            line_width=float(ln.get("line_width", 1.3)),
                            dashed=bool(ln.get("dashed", False)),
                            wavy=bool(ln.get("wavy", False)),
                            layer=ln_l or None,
                        )
                    )
                for ar in it.arrows:
                    ac_idx = color_table.register(str(ar.get("color", "#000000")))
                    tx_a, ty_a = float(ar["tail"][0]), float(ar["tail"][1])
                    hx_a, hy_a = float(ar["head"][0]), float(ar["head"][1])
                    ar_attr: Dict[str, str] = {
                        "id": alloc_id(),
                        "Z": alloc_z(),
                        "Tail3D": f"{tx_a + dx:.2f} {ty_a + dy:.2f} 0",
                        "Head3D": f"{hx_a + dx:.2f} {hy_a + dy:.2f} 0",
                        "ArrowheadHead": str(ar.get("head_type", "Full")),
                        "ArrowheadType": "Solid",
                        "HeadSize": str(int(ar.get("head_size", 650))),
                        "HeadCenterSize": "750",
                        "HeadWidth": "300",
                        "LineWidth": f"{float(ar.get('line_width', 1.3)):.2f}",
                        "color": str(ac_idx),
                    }
                    if ar.get("tail_type"):
                        ar_attr["ArrowheadTail"] = str(ar["tail_type"])
                    page_mid.append(ET.Element("arrow", ar_attr))
                for m_v in it.mols:
                    vbgs, vfrag, vfgs = m_v.to_xml_elements(alloc_id, alloc_z, color_table, dx=dx, dy=dy)
                    page_bg.extend(vbgs)
                    page_mid.append(vfrag)
                    page_fg.extend(vfgs)
                for t_v in it.texts:
                    page_fg.append(emit_text_elem(t_v))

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
        root.append(font_table.to_xml_element())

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
        # Assign strictly monotonic page-level Z values in layer order (page_bg < page_mid < page_fg).
        # Shift inner <fragment> child Z values by a constant offset per fragment so internal
        # CrossingBonds relative layering stays 100% intact while every molecule sits strictly above
        # all background cards (including fill="#FFFFFF" boxes) and strictly below foreground/mask items.
        z_layer_seq = 1
        for el in (*page_bg, *page_mid, *page_fg):
            if el.tag == "fragment":
                frag_base = z_layer_seq
                max_inner_z = 0
                for sub_el in el.iter():
                    if sub_el is el:
                        continue
                    if "Z" in sub_el.attrib:
                        try:
                            cur_iz = int(float(sub_el.attrib["Z"]))
                        except (TypeError, ValueError):
                            cur_iz = 1
                        new_iz = frag_base + max(1, cur_iz)
                        sub_el.attrib["Z"] = str(new_iz)
                        if new_iz > max_inner_z:
                            max_inner_z = new_iz
                el.attrib["Z"] = str(frag_base)
                z_layer_seq = max(frag_base + 1, max_inner_z + 1)
            else:
                el.attrib["Z"] = str(z_layer_seq)
                z_layer_seq += 1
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
            "offset_dx": float(dx),
            "offset_dy": float(dy),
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
        emit_doc: bool = False,
        run_verify: bool = True,
        width_px: int = 2400,
        margin_pt: float = 24.0,
        margin_px: int = 42,
        frame_width_pt: Optional[float] = None,
        frame_height_pt: Optional[float] = None,
        white_frame: Optional[bool] = None,
        center_in_frame: Optional[bool] = None,
    ) -> Dict[str, Any]:
        """Export CDXML + native binary CDX + crisp PNG (and optional SVG / reversible .csmith.json)."""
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

        doc_path: Optional[str] = None
        if emit_doc:
            saved_doc = self.save_doc(dst.with_name(f"{dst.stem}.csmith.json"), doc_id=self.doc_id or dst.stem)
            doc_path = str(saved_doc)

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

        off_dx = float(meta.get("offset_dx", 0.0))
        off_dy = float(meta.get("offset_dy", 0.0))
        layout_map: Dict[str, Dict[str, Any]] = {}
        map_entries = list(self._named.items()) if self._named else list(self._by_id.items())
        for h_key, h_obj in map_entries:
            bx0, by0, bx1, by1 = h_obj.bbox
            layout_map[str(h_key)] = {
                "kind": str(getattr(h_obj, "kind", "group")),
                "bbox": [
                    round(bx0 + off_dx, 1),
                    round(by0 + off_dy, 1),
                    round(bx1 + off_dx, 1),
                    round(by1 + off_dy, 1),
                ],
                "cx": round(0.5 * (bx0 + bx1) + off_dx, 1),
                "cy": round(0.5 * (by0 + by1) + off_dy, 1),
            }

        gate2_summary: Optional[Dict[str, Any]] = None
        if run_verify:
            try:
                g2 = run_geometry_gate(dst)
                gate2_summary = {
                    "ok": bool(g2.get("ok")),
                    "error_count": len(g2.get("errors") or []),
                    "warning_count": len(g2.get("warnings") or []),
                    "errors": list(g2.get("errors") or []),
                    "warnings": list(g2.get("warnings") or []),
                }
            except Exception as exc:
                warnings.append(f"Gate 2 geometry check skipped: {exc}")

        out: Dict[str, Any] = {
            "ok": True,
            "cdxml": str(dst),
            "cdx": cdx_path,
            "png": png_path,
            "svg": svg_path,
            "doc": doc_path,
            "width_pt": round(page_w, 2),
            "height_pt": round(page_h, 2),
            "frame_width_pt": meta["frame_width_pt"],
            "frame_height_pt": meta["frame_height_pt"],
            "ink_width_pt": meta["ink_width_pt"],
            "frame_overflow_warning": meta["frame_overflow_warning"],
            "applied_preferences": list(self.applied_preferences),
            "layout_map": layout_map,
        }
        if gate2_summary is not None:
            out["gate2"] = gate2_summary
        if warnings:
            out["warnings"] = warnings
        return out


__all__ = [
    "Canvas",
    "ItemHandle",
    "GroupHandle",
]
