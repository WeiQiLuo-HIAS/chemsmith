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
from .kernel import (
    MetricContext,
    SemanticZStack,
    catmull_rom_to_cdx_triplets,
    choose_obstacle_free_bend,
    detect_canvas_conflicts,
)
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


def _point_to_box_dist(px: float, py: float, x0: float, y0: float, x1: float, y1: float) -> float:
    dx = max(x0 - px, 0.0, px - x1)
    dy = max(y0 - py, 0.0, py - y1)
    return math.hypot(dx, dy)


def _box_to_box_dist(a: Tuple[float, float, float, float], b: Tuple[float, float, float, float]) -> float:
    dx = max(b[0] - a[2], a[0] - b[2], 0.0)
    dy = max(b[1] - a[3], a[1] - b[3], 0.0)
    return math.hypot(dx, dy)


def _point_to_segment_dist(px: float, py: float, x1: float, y1: float, x2: float, y2: float) -> float:
    vx, vy = x2 - x1, y2 - y1
    l2 = vx * vx + vy * vy
    if l2 < 1e-8:
        return math.hypot(px - x1, py - y1)
    t = max(0.0, min(1.0, ((px - x1) * vx + (py - y1) * vy) / l2))
    return math.hypot(px - (x1 + t * vx), py - (y1 + t * vy))


def _segment_intersects_box(x1: float, y1: float, x2: float, y2: float, bx0: float, by0: float, bx1: float, by1: float) -> bool:
    """Liang-Barsky exact segment-AABB intersection test."""
    dx, dy = x2 - x1, y2 - y1
    t0, t1 = 0.0, 1.0
    for p, q in ((-dx, x1 - bx0), (dx, bx1 - x1), (-dy, y1 - by0), (dy, by1 - y1)):
        if abs(p) < 1e-12:
            if q < 0.0:
                return False
        else:
            r = q / p
            if p < 0.0:
                if r > t1:
                    return False
                if r > t0:
                    t0 = r
            else:
                if r < t0:
                    return False
                if r < t1:
                    t1 = r
    return t0 <= t1


def _segment_to_box_dist(x1: float, y1: float, x2: float, y2: float, bx0: float, by0: float, bx1: float, by1: float) -> float:
    if _segment_intersects_box(x1, y1, x2, y2, bx0, by0, bx1, by1):
        return 0.0
    return min(
        _point_to_box_dist(x1, y1, bx0, by0, bx1, by1),
        _point_to_box_dist(x2, y2, bx0, by0, bx1, by1),
        _point_to_segment_dist(bx0, by0, x1, y1, x2, y2),
        _point_to_segment_dist(bx1, by0, x1, y1, x2, y2),
        _point_to_segment_dist(bx0, by1, x1, y1, x2, y2),
        _point_to_segment_dist(bx1, by1, x1, y1, x2, y2),
    )


def _segment_to_segment_dist(
    a1x: float, a1y: float, a2x: float, a2y: float,
    b1x: float, b1y: float, b2x: float, b2y: float,
) -> float:
    # Fast orientation check for proper segment intersection
    def _ccw(px: float, py: float, qx: float, qy: float, rx: float, ry: float) -> float:
        return (qy - py) * (rx - qx) - (qx - px) * (ry - qy)
    d1 = _ccw(a1x, a1y, a2x, a2y, b1x, b1y)
    d2 = _ccw(a1x, a1y, a2x, a2y, b2x, b2y)
    d3 = _ccw(b1x, b1y, b2x, b2y, a1x, a1y)
    d4 = _ccw(b1x, b1y, b2x, b2y, a2x, a2y)
    if ((d1 > 0.0 and d2 < 0.0) or (d1 < 0.0 and d2 > 0.0)) and ((d3 > 0.0 and d4 < 0.0) or (d3 < 0.0 and d4 > 0.0)):
        return 0.0
    return min(
        _point_to_segment_dist(a1x, a1y, b1x, b1y, b2x, b2y),
        _point_to_segment_dist(a2x, a2y, b1x, b1y, b2x, b2y),
        _point_to_segment_dist(b1x, b1y, a1x, a1y, a2x, a2y),
        _point_to_segment_dist(b2x, b2y, a1x, a1y, a2x, a2y),
    )


def _convex_hull_2d(points: Sequence[Tuple[float, float]]) -> List[Tuple[float, float]]:
    """Andrew's monotone chain 2D convex hull (CCW order, zero external deps)."""
    pts = sorted(set((round(float(x), 4), round(float(y), 4)) for x, y in points))
    if len(pts) <= 2:
        return list(pts)

    def _cross(o: Tuple[float, float], a: Tuple[float, float], b: Tuple[float, float]) -> float:
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower: List[Tuple[float, float]] = []
    for p in pts:
        while len(lower) >= 2 and _cross(lower[-2], lower[-1], p) <= 0.0:
            lower.pop()
        lower.append(p)
    upper: List[Tuple[float, float]] = []
    for p in reversed(pts):
        while len(upper) >= 2 and _cross(upper[-2], upper[-1], p) <= 0.0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def _point_to_convex_polygon_dist(px: float, py: float, hull: Sequence[Tuple[float, float]]) -> float:
    """0.0 if (px, py) lies inside or on the convex polygon `hull`, else exact Euclidean distance to boundary."""
    n = len(hull)
    if n == 0:
        return 1e9
    if n == 1:
        return math.hypot(px - hull[0][0], py - hull[0][1])
    if n == 2:
        return _point_to_segment_dist(px, py, hull[0][0], hull[0][1], hull[1][0], hull[1][1])
    inside = True
    best = 1e9
    for i in range(n):
        ax, ay = hull[i]
        bx, by = hull[(i + 1) % n]
        # Hull is CCW in standard Cartesian coords -> cross >= 0 means left/inside
        if (bx - ax) * (py - ay) - (by - ay) * (px - ax) < -1e-6:
            inside = False
        d = _point_to_segment_dist(px, py, ax, ay, bx, by)
        if d < best:
            best = d
    return 0.0 if inside else best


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
        self.locked: bool = False
        self.frame_step: Optional[int] = None
        self.style_override: Dict[str, Any] = {}

    def bbox(self) -> Tuple[float, float, float, float]:
        raise NotImplementedError

    def distance_to_point(self, px: float, py: float) -> float:
        """Signed/unsigned Euclidean clearance from (px, py) to this item's true visual silhouette."""
        x0, y0, x1, y1 = self.bbox()
        return _point_to_box_dist(px, py, x0, y0, x1, y1)

    def distance_to_box(self, bx0: float, by0: float, bx1: float, by1: float) -> float:
        """True Euclidean clearance from an axis-aligned rectangle to this item's visual silhouette."""
        return _box_to_box_dist(self.bbox(), (bx0, by0, bx1, by1))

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
        stoich: Optional[Dict[str, Any]] = None,
    ) -> None:
        super().__init__("mol", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
        self.mol = mol
        self.stoich: Dict[str, Any] = dict(stoich) if isinstance(stoich, dict) else {}

    def bbox(self) -> Tuple[float, float, float, float]:
        return self.mol.visual_bbox()

    def _geom_primitives(
        self,
    ) -> Tuple[
        List[Tuple[float, float, float, float]],
        List[Tuple[float, float, float]],
        List[Tuple[float, float, float, float]],
    ]:
        """Extract exact (label_boxes, atom_and_cap_circles, bond_segments) for real geometry queries."""
        nodes = getattr(self.mol, "_nodes", None) or {}
        bonds = getattr(self.mol, "_bonds", None) or ()
        decs = getattr(self.mol, "_decorations", None) or ()
        lsz_def = max(6.0, float(getattr(self.mol, "label_size", 11.0) or 11.0))
        boxes: List[Tuple[float, float, float, float]] = []
        circles: List[Tuple[float, float, float]] = []
        segments: List[Tuple[float, float, float, float]] = []
        for nd in nodes.values():
            ax, ay = float(nd.get("x", 0.0)), float(nd.get("y", 0.0))
            spans = nd.get("label_spans")
            el = int(nd.get("element", 6) or 6)
            if spans:
                nsz = max(6.0, float(nd.get("label_size", lsz_def) or lsz_def))
                just = str(nd.get("label_just") or "Center")
                off = nd.get("label_offset")
                ox_l = float(off[0]) if isinstance(off, (list, tuple)) and len(off) >= 2 else 0.0
                oy_l = float(off[1]) if isinstance(off, (list, tuple)) and len(off) >= 2 else 0.0
                lx0, ly0, lx1, ly1 = measure_rich_bbox(spans, ax + ox_l, ay + oy_l, just=just, default_size=nsz)
                boxes.append((lx0, ly0, lx1, ly1))
            elif el != 6:
                nh = int(nd.get("num_h") or 0)
                if nh <= 0 and nd.get("num_h") is None:
                    # Estimate implicit hydrogens for standard organic heteroatoms (O->OH, N->NH2, S->SH, B->BH2)
                    deg = sum(1 for bd in bonds if str(bd.get("b") or bd.get("begin") or "") == str(nd.get("id", "")) or str(bd.get("e") or bd.get("end") or "") == str(nd.get("id", "")))
                    val_map = {7: 3, 8: 2, 16: 2, 5: 3, 15: 3}
                    nh = max(0, val_map.get(el, 0) - deg)
                # Determine which side the hydrogen label extends (away from attached neighbor bond)
                nbr_dx = 0.0
                for bd in bonds:
                    bu, bv = str(bd.get("b") or bd.get("begin") or ""), str(bd.get("e") or bd.get("end") or "")
                    oid = bv if bu == str(nd.get("id", "")) else (bu if bv == str(nd.get("id", "")) else "")
                    if oid and oid in nodes:
                        nbr_dx += float(nodes[oid]["x"]) - ax
                half_y = 0.50 * lsz_def
                base_w = 0.48 * lsz_def
                extra_w = (0.62 * lsz_def if nh == 1 else (0.95 * lsz_def if nh >= 2 else 0.0))
                if extra_w > 0.0 and nbr_dx > 1.0:
                    # Neighbor is to the right -> H extends left (HO-)
                    boxes.append((ax - base_w - extra_w, ay - half_y, ax + base_w, ay + half_y))
                elif extra_w > 0.0:
                    # Neighbor is to the left/vertical -> H extends right (-OH)
                    boxes.append((ax - base_w, ay - half_y, ax + base_w + extra_w, ay + half_y))
                else:
                    boxes.append((ax - base_w, ay - half_y, ax + base_w, ay + half_y))
            else:
                circles.append((ax, ay, 2.2))
        for dec in decs:
            if not isinstance(dec, dict):
                continue
            dk = str(dec.get("kind") or "").lower()
            if dk in ("cap_shape", "atom_dot", "sphere"):
                cx_d = float(dec.get("cx", dec.get("x", 0.0)))
                cy_d = float(dec.get("cy", dec.get("y", 0.0)))
                r_d = float(dec.get("radius", dec.get("r", 5.5)))
                circles.append((cx_d, cy_d, max(2.0, r_d)))
        for bd in bonds:
            u = nodes.get(str(bd.get("b") or bd.get("begin") or ""))
            v = nodes.get(str(bd.get("e") or bd.get("end") or ""))
            if u is not None and v is not None:
                segments.append((float(u["x"]), float(u["y"]), float(v["x"]), float(v["y"])))
        return boxes, circles, segments

    def distance_to_point(self, px: float, py: float) -> float:
        boxes, circles, segments = self._geom_primitives()
        if not (boxes or circles or segments):
            return super().distance_to_point(px, py)
        best = 1e9
        for bx0, by0, bx1, by1 in boxes:
            d = _point_to_box_dist(px, py, bx0, by0, bx1, by1)
            if d < best:
                best = d
        for cx, cy, r in circles:
            d = math.hypot(px - cx, py - cy) - r
            if d < best:
                best = d
        for x1, y1, x2, y2 in segments:
            d = _point_to_segment_dist(px, py, x1, y1, x2, y2) - 2.0
            if d < best:
                best = d
        return best

    def convex_hull(self) -> List[Tuple[float, float]]:
        """Whole-compound outer convex hull enclosing all atoms, labels, bonds, and cap spheres."""
        boxes, circles, segments = self._geom_primitives()
        pts: List[Tuple[float, float]] = []
        for x0, y0, x1, y1 in boxes:
            pts.extend(((x0, y0), (x1, y0), (x1, y1), (x0, y1)))
        for cx, cy, r in circles:
            rr = max(2.0, r)
            for k in range(8):
                ang = k * (math.pi / 4.0)
                pts.append((cx + rr * math.cos(ang), cy + rr * math.sin(ang)))
        for x1, y1, x2, y2 in segments:
            pts.append((x1, y1))
            pts.append((x2, y2))
        return _convex_hull_2d(pts)

    def hull_distance_to_point(self, px: float, py: float) -> float:
        """Distance from (px, py) to the whole-compound outer convex hull (0.0 inside)."""
        hull = self.convex_hull()
        if not hull:
            return super().distance_to_point(px, py)
        return _point_to_convex_polygon_dist(px, py, hull)

    def distance_to_box(self, bx0: float, by0: float, bx1: float, by1: float) -> float:
        # Fast coarse AABB rejection
        coarse = _box_to_box_dist(self.bbox(), (bx0, by0, bx1, by1))
        if coarse > 24.0:
            return coarse
        boxes, circles, segments = self._geom_primitives()
        if not (boxes or circles or segments):
            return coarse
        best = 1e9
        qbox = (bx0, by0, bx1, by1)
        for lb in boxes:
            d = _box_to_box_dist(lb, qbox)
            if d < best:
                best = d
        for cx, cy, r in circles:
            d = _point_to_box_dist(cx, cy, bx0, by0, bx1, by1) - r
            if d < best:
                best = d
        for x1, y1, x2, y2 in segments:
            d = _segment_to_box_dist(x1, y1, x2, y2, bx0, by0, bx1, by1) - 2.0
            if d < best:
                best = d
        return best

    def distance_to_mol(self, other: "_MolItem") -> float:
        """Exact minimum Euclidean clearance between two molecules' real atom/bond/label silhouettes."""
        coarse = _box_to_box_dist(self.bbox(), other.bbox())
        if coarse > 16.0:
            return coarse
        b1, c1, s1 = self._geom_primitives()
        b2, c2, s2 = other._geom_primitives()
        best = 1e9
        for lb1 in b1:
            for lb2 in b2:
                d = _box_to_box_dist(lb1, lb2)
                if d < best:
                    best = d
            for cx2, cy2, r2 in c2:
                d = _point_to_box_dist(cx2, cy2, *lb1) - r2
                if d < best:
                    best = d
            for x1, y1, x2, y2 in s2:
                d = _segment_to_box_dist(x1, y1, x2, y2, *lb1) - 1.8
                if d < best:
                    best = d
        for cx1, cy1, r1 in c1:
            for lb2 in b2:
                d = _point_to_box_dist(cx1, cy1, *lb2) - r1
                if d < best:
                    best = d
            for cx2, cy2, r2 in c2:
                d = math.hypot(cx1 - cx2, cy1 - cy2) - (r1 + r2)
                if d < best:
                    best = d
            for x1, y1, x2, y2 in s2:
                d = _point_to_segment_dist(cx1, cy1, x1, y1, x2, y2) - (r1 + 1.8)
                if d < best:
                    best = d
        for ax1, ay1, ax2, ay2 in s1:
            for lb2 in b2:
                d = _segment_to_box_dist(ax1, ay1, ax2, ay2, *lb2) - 1.8
                if d < best:
                    best = d
            for cx2, cy2, r2 in c2:
                d = _point_to_segment_dist(cx2, cy2, ax1, ay1, ax2, ay2) - (r2 + 1.8)
                if d < best:
                    best = d
            for bx1, by1, bx2, by2 in s2:
                d = _segment_to_segment_dist(ax1, ay1, ax2, ay2, bx1, by1, bx2, by2) - 3.2
                if d < best:
                    best = d
        return best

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
        rotation: float = 0.0,
        opacity: float = 1.0,
        bg_color: Optional[str] = None,
        bg_border: Optional[str] = None,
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
        self.rotation: float = float(rotation or 0.0)
        self.opacity: float = max(0.0, min(1.0, float(opacity if opacity is not None else 1.0)))
        self.bg_color: Optional[str] = normalize_hex_color(bg_color) if bg_color else None
        self.bg_border: Optional[str] = normalize_hex_color(bg_border) if bg_border else None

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
            "rotation": float(getattr(self, "rotation", 0.0) or 0.0),
            "opacity": float(getattr(self, "opacity", 1.0)),
            "bg_color": getattr(self, "bg_color", None),
            "bg_border": getattr(self, "bg_border", None),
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
            rotation=float(data.get("rotation", 0.0) or 0.0),
            opacity=float(data.get("opacity", 1.0)),
            bg_color=data.get("bg_color"),
            bg_border=data.get("bg_border"),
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
        elif st_b in ("round_square", "rounded_square", "square", "box"):
            st_b = "round_square"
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
        elif st_b == "round_square":
            r_sq = float(bd["radius"]) if bd.get("radius") is not None else max(8.5, 0.5 * max(tw, th) + 4.2)
            rx = float(bd["rx"]) if bd.get("rx") is not None else r_sq
            ry = float(bd["ry"]) if bd.get("ry") is not None else r_sq
        else:
            r_c = float(bd["radius"]) if bd.get("radius") is not None else max(7.6, 0.5 * max(tw, th) + 3.2)
            rx, ry = r_c, r_c
        out.append(
            {
                "name": str(bd.get("name") or "").strip() or None,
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
        head_width: int = 300,
        head_center_size: int = 750,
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
        self.head_width = int(head_width)
        self.head_center_size = int(head_center_size)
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

    def point(self, t: float) -> Tuple[float, float]:
        """Exact point along the primary straight arrow shaft at parameter t in [0, 1]."""
        if not self.shafts:
            return (0.0, 0.0)
        x1, y1 = self.shafts[0]["tail"]
        x2, y2 = self.shafts[0]["head"]
        tf = float(t)
        return (x1 + (x2 - x1) * tf, y1 + (y2 - y1) * tf)

    def tangent(self, t: float = 0.5) -> Tuple[float, float]:
        """Unit forward tangent vector (dx, dy) along the primary straight arrow shaft."""
        if not self.shafts:
            return (1.0, 0.0)
        x1, y1 = self.shafts[0]["tail"]
        x2, y2 = self.shafts[0]["head"]
        dx, dy = x2 - x1, y2 - y1
        L = math.hypot(dx, dy)
        return (dx / L, dy / L) if L > 1e-6 else (1.0, 0.0)

    def normal(self, t: float = 0.5) -> Tuple[float, float]:
        """Unit normal pointing above a rightward shaft (dy/L, -dx/L) in y-down screen coords."""
        tx, ty = self.tangent(t)
        return (ty, -tx)

    def distance_to_point(self, px: float, py: float) -> float:
        if not self.shafts:
            return super().distance_to_point(px, py)
        half_w = 0.5 * max(0.8, float(self.line_width))
        best = 1e9
        for sh in self.shafts:
            x1, y1 = sh["tail"]
            x2, y2 = sh["head"]
            d = _point_to_segment_dist(px, py, float(x1), float(y1), float(x2), float(y2)) - half_w
            if d < best:
                best = d
        return best

    def distance_to_box(self, bx0: float, by0: float, bx1: float, by1: float) -> float:
        if not self.shafts:
            return super().distance_to_box(bx0, by0, bx1, by1)
        half_w = 0.5 * max(0.8, float(self.line_width))
        best = 1e9
        for sh in self.shafts:
            x1, y1 = sh["tail"]
            x2, y2 = sh["head"]
            d = _segment_to_box_dist(float(x1), float(y1), float(x2), float(y2), bx0, by0, bx1, by1) - half_w
            if d < best:
                best = d
        return best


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
        head_width: int = 300,
        head_center_size: int = 750,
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
        self.head_width = int(head_width)
        self.head_center_size = int(head_center_size)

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

    def distance_to_point(self, px: float, py: float) -> float:
        pts = self._sample_points(28)
        half_w = 0.5 * max(0.8, float(self.line_width))
        best = 1e9
        for i in range(len(pts) - 1):
            d = _point_to_segment_dist(px, py, pts[i][0], pts[i][1], pts[i + 1][0], pts[i + 1][1]) - half_w
            if d < best:
                best = d
        return best

    def distance_to_box(self, bx0: float, by0: float, bx1: float, by1: float) -> float:
        pts = self._sample_points(28)
        half_w = 0.5 * max(0.8, float(self.line_width))
        best = 1e9
        for i in range(len(pts) - 1):
            d = _segment_to_box_dist(pts[i][0], pts[i][1], pts[i + 1][0], pts[i + 1][1], bx0, by0, bx1, by1) - half_w
            if d < best:
                best = d
        return best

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


class _SplineArrowItem(_CanvasItem):
    """First-class native cubic-Bezier spline arrow supporting arc-length .point(t)/.tangent(t)/.normal(t)
    sampling, 0.00 deg C1 tangent branching/merging with any other curve, and native ChemDraw <curve> export."""

    def __init__(
        self,
        segments: Sequence[Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float], Tuple[float, float]]],
        *,
        head_type: str = "Full",
        tail_type: str = "",
        dashed: bool = False,
        labels: Optional[List[_TextItem]] = None,
        badges: Optional[List[Dict[str, Any]]] = None,
        color: str = "#000000",
        line_width: float = 1.25,
        head_size: int = 800,
        head_width: int = 300,
        head_center_size: int = 750,
        name: Optional[str] = None,
        item_id: Optional[str] = None,
        semantic_role: Optional[str] = "spline_arrow",
        tags: Optional[Sequence[str]] = None,
    ) -> None:
        super().__init__("spline_arrow", name=name, item_id=item_id, semantic_role=semantic_role, tags=tags)
        self.segments: List[Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float], Tuple[float, float]]] = [
            ((float(p0[0]), float(p0[1])), (float(c1[0]), float(c1[1])), (float(c2[0]), float(c2[1])), (float(p3[0]), float(p3[1])))
            for p0, c1, c2, p3 in segments
        ]
        self.head_type = str(head_type or "")
        self.tail_type = str(tail_type or "")
        self.dashed = bool(dashed)
        self.labels: List[_TextItem] = list(labels or [])
        self.badges: List[Dict[str, Any]] = [dict(b) for b in (badges or [])]
        self.color = normalize_hex_color(color)
        self.line_width = float(line_width)
        self.head_size = int(head_size)
        self.head_width = int(head_width)
        self.head_center_size = int(head_center_size)
        self._sampled: List[Tuple[float, float]] = []
        self._cum_s: List[float] = [0.0]
        self._total_len: float = 1e-4
        self._rebuild_arc_table()

    def _rebuild_arc_table(self, n_per_seg: int = 36) -> None:
        pts: List[Tuple[float, float]] = []
        for s_idx, (p0, c1, c2, p3) in enumerate(self.segments):
            k_start = 0 if s_idx == 0 else 1
            for k in range(k_start, n_per_seg + 1):
                u = k / float(n_per_seg)
                mu = 1.0 - u
                px_u = (mu**3) * p0[0] + 3.0 * (mu**2) * u * c1[0] + 3.0 * mu * (u**2) * c2[0] + (u**3) * p3[0]
                py_u = (mu**3) * p0[1] + 3.0 * (mu**2) * u * c1[1] + 3.0 * mu * (u**2) * c2[1] + (u**3) * p3[1]
                pts.append((px_u, py_u))
        self._sampled = pts
        cum = [0.0]
        for i in range(1, len(pts)):
            cum.append(cum[-1] + math.hypot(pts[i][0] - pts[i - 1][0], pts[i][1] - pts[i - 1][1]))
        self._cum_s = cum
        self._total_len = max(1e-4, cum[-1] if cum else 1e-4)

    def _query(self, t: float) -> Tuple[Tuple[float, float], Tuple[float, float]]:
        if len(self._sampled) < 2:
            return ((0.0, 0.0), (1.0, 0.0))
        t_clamped = max(0.0, min(1.0, float(t)))
        target_s = t_clamped * self._total_len
        lo = 0
        hi = len(self._cum_s) - 1
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if self._cum_s[mid] <= target_s:
                lo = mid
            else:
                hi = mid
        ds = max(1e-6, self._cum_s[hi] - self._cum_s[lo])
        f = (target_s - self._cum_s[lo]) / ds
        x_i = self._sampled[lo][0] + f * (self._sampled[hi][0] - self._sampled[lo][0])
        y_i = self._sampled[lo][1] + f * (self._sampled[hi][1] - self._sampled[lo][1])
        # Exact analytic Bezier endpoint derivatives eliminate chord-sampling error at t=0 and t=1
        if self.segments:
            if t_clamped <= 1e-6:
                p0_s, c1_s, c2_s, p3_s = self.segments[0]
                vx, vy = c1_s[0] - p0_s[0], c1_s[1] - p0_s[1]
                vl = math.hypot(vx, vy)
                if vl < 1e-6:
                    vx, vy = c2_s[0] - p0_s[0], c2_s[1] - p0_s[1]
                    vl = math.hypot(vx, vy)
                if vl < 1e-6:
                    vx, vy = p3_s[0] - p0_s[0], p3_s[1] - p0_s[1]
                    vl = math.hypot(vx, vy)
                if vl >= 1e-6:
                    return (p0_s, (vx / vl, vy / vl))
            elif t_clamped >= 1.0 - 1e-6:
                p0_e, c1_e, c2_e, p3_e = self.segments[-1]
                vx, vy = p3_e[0] - c2_e[0], p3_e[1] - c2_e[1]
                vl = math.hypot(vx, vy)
                if vl < 1e-6:
                    vx, vy = p3_e[0] - c1_e[0], p3_e[1] - c1_e[1]
                    vl = math.hypot(vx, vy)
                if vl < 1e-6:
                    vx, vy = p3_e[0] - p0_e[0], p3_e[1] - p0_e[1]
                    vl = math.hypot(vx, vy)
                if vl >= 1e-6:
                    return (p3_e, (vx / vl, vy / vl))
        # Use a slightly wider central difference for rock-solid tangent direction in interior
        i_prev = max(0, lo - 1) if lo == hi else lo
        i_next = min(len(self._sampled) - 1, hi + 1) if lo == hi else hi
        tx_i = self._sampled[i_next][0] - self._sampled[i_prev][0]
        ty_i = self._sampled[i_next][1] - self._sampled[i_prev][1]
        tl_i = math.hypot(tx_i, ty_i)
        if tl_i < 1e-6:
            return ((x_i, y_i), (1.0, 0.0))
        return ((x_i, y_i), (tx_i / tl_i, ty_i / tl_i))

    def point(self, t: float) -> Tuple[float, float]:
        return self._query(t)[0]

    def tangent(self, t: float) -> Tuple[float, float]:
        return self._query(t)[1]

    def normal(self, t: float) -> Tuple[float, float]:
        tx, ty = self.tangent(t)
        return (ty, -tx)

    def offset_point(self, t: float, dist: float = 14.0, *, side: str = "outside") -> Tuple[float, float]:
        px, py = self.point(t)
        nx, ny = self.normal(t)
        sgn = -1.0 if str(side or "outside").strip().lower() in ("inside", "in", "inner") else 1.0
        return (px + sgn * float(dist) * nx, py + sgn * float(dist) * ny)

    def distance_to_point(self, px: float, py: float) -> float:
        pts = self._sampled
        if len(pts) < 2:
            return super().distance_to_point(px, py)
        half_w = 0.5 * max(0.8, float(self.line_width))
        best = 1e9
        for i in range(len(pts) - 1):
            d = _point_to_segment_dist(px, py, pts[i][0], pts[i][1], pts[i + 1][0], pts[i + 1][1]) - half_w
            if d < best:
                best = d
        return best

    def distance_to_box(self, bx0: float, by0: float, bx1: float, by1: float) -> float:
        pts = self._sampled
        if len(pts) < 2:
            return super().distance_to_box(bx0, by0, bx1, by1)
        half_w = 0.5 * max(0.8, float(self.line_width))
        best = 1e9
        for i in range(len(pts) - 1):
            d = _segment_to_box_dist(pts[i][0], pts[i][1], pts[i + 1][0], pts[i + 1][1], bx0, by0, bx1, by1) - half_w
            if d < best:
                best = d
        return best

    def bbox(self) -> Tuple[float, float, float, float]:
        pts = self._sampled or [(0.0, 0.0)]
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
        self.segments = [
            ((p0[0] + dx, p0[1] + dy), (c1[0] + dx, c1[1] + dy), (c2[0] + dx, c2[1] + dy), (p3[0] + dx, p3[1] + dy))
            for p0, c1, c2, p3 in self.segments
        ]
        self._rebuild_arc_table()
        for bd in self.badges:
            bd["x"] = float(bd["x"]) + dx
            bd["y"] = float(bd["y"]) + dy
        for lb in self.labels:
            lb.translate(dx, dy)

    def to_cdx_curve_points_str(self, dx: float = 0.0, dy: float = 0.0) -> str:
        """Encode cubic segments into native ChemDraw 3*N node-triplet format (in_handle, anchor, out_handle)."""
        if not self.segments:
            return ""
        n_seg = len(self.segments)
        triplets: List[Tuple[float, float]] = []
        # Node 0
        p0_0, c1_0, _, _ = self.segments[0]
        triplets.extend([p0_0, p0_0, c1_0])
        # Interior nodes 1..n_seg-1
        for i in range(1, n_seg):
            _, _, c2_prev, p3_prev = self.segments[i - 1]
            _, c1_cur, _, _ = self.segments[i]
            triplets.extend([c2_prev, p3_prev, c1_cur])
        # Final node n_seg
        _, _, c2_last, p3_last = self.segments[-1]
        triplets.extend([c2_last, p3_last, p3_last])
        return " ".join(f"{x + dx:.2f} {y + dy:.2f}" for x, y in triplets)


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
        line_width: Optional[float] = None,
        dashed: bool = False,
        rounded: bool = True,
        corner_radius: float = 600.0,
        shadow: bool = False,
        shape: str = "rect",
        layer: str = "background",
        label_item: Optional[_TextItem] = None,
        header_bar: Optional[Dict[str, Any]] = None,
        target_ids: Optional[Sequence[str]] = None,
        pad_x: float = 12.0,
        pad_y: float = 12.0,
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
        self.line_width: float = float(line_width if line_width is not None else 1.2)
        self.dashed: bool = bool(dashed)
        self.rounded: bool = bool(rounded)
        self.corner_radius: float = float(corner_radius)
        self.shadow: bool = bool(shadow)
        sh_norm = str(shape or "rect").strip().lower()
        if sh_norm in ("oval", "circle", "ellipse"):
            self.shape: str = "oval"
        elif sh_norm in ("broken_frame", "broken", "inline_title"):
            self.shape = "broken_frame"
        else:
            self.shape = "rect"
        self.layer: str = norm_layer
        self.label_item: Optional[_TextItem] = label_item
        self.header_bar: Optional[Dict[str, Any]] = header_bar
        self.target_ids: List[str] = [str(t) for t in (target_ids or ()) if str(t).strip()]
        self.pad_x: float = float(pad_x)
        self.pad_y: float = float(pad_y)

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
            "target_ids": list(self.target_ids),
            "pad_x": float(self.pad_x),
            "pad_y": float(self.pad_y),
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
            target_ids=data.get("target_ids"),
            pad_x=float(data.get("pad_x", 12.0)),
            pad_y=float(data.get("pad_y", 12.0)),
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

    def distance_to_point(self, px: float, py: float) -> float:
        return math.hypot(px - self.cx, py - self.cy) - self.radius

    def distance_to_box(self, bx0: float, by0: float, bx1: float, by1: float) -> float:
        return _point_to_box_dist(self.cx, self.cy, bx0, by0, bx1, by1) - self.radius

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
        meta: Optional[Dict[str, Any]] = None,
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
        self.meta: Dict[str, Any] = copy.deepcopy(meta) if isinstance(meta, dict) else {}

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
        nc_m = self.meta.get("noncovalent")
        if isinstance(nc_m, dict):
            if "p1" in nc_m:
                nc_m["p1"] = [float(nc_m["p1"][0]) + dx, float(nc_m["p1"][1]) + dy]
            if "p2" in nc_m:
                nc_m["p2"] = [float(nc_m["p2"][0]) + dx, float(nc_m["p2"][1]) + dy]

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
            "meta": copy.deepcopy(self.meta),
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
            meta=data.get("meta") if isinstance(data.get("meta"), dict) else None,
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
        """Exact point on an arc/spline/straight arrow at parameter t in [0, 1] (0=tail, 1=head)."""
        if isinstance(self._item, (_CurvedArrowItem, _SplineArrowItem, _ArrowItem)):
            return self._item.point(t)
        raise TypeError(f"Item {self.id!r} of kind {self._item.kind!r} does not support arc sampling .point(t).")

    def tangent(self, t: float) -> Tuple[float, float]:
        """Unit forward tangent vector (dx, dy) on an arc/spline/straight arrow at parameter t in [0, 1]."""
        if isinstance(self._item, (_CurvedArrowItem, _SplineArrowItem, _ArrowItem)):
            return self._item.tangent(t)
        raise TypeError(f"Item {self.id!r} of kind {self._item.kind!r} does not support .tangent(t).")

    def normal(self, t: float) -> Tuple[float, float]:
        """Unit outward normal vector on an arc/spline/straight arrow at parameter t in [0, 1]."""
        if isinstance(self._item, (_CurvedArrowItem, _SplineArrowItem, _ArrowItem)):
            return self._item.normal(t)
        raise TypeError(f"Item {self.id!r} of kind {self._item.kind!r} does not support .normal(t).")

    def offset_point(self, t: float, dist: float = 14.0, *, side: str = "outside") -> Tuple[float, float]:
        """Point offset by `dist` pt along the curve's outward/inward normal at parameter t."""
        if isinstance(self._item, (_CurvedArrowItem, _SplineArrowItem)):
            return self._item.offset_point(t, dist=dist, side=side)
        if isinstance(self._item, _ArrowItem):
            px, py = self._item.point(t)
            nx, ny = self._item.normal(t)
            sgn = -1.0 if str(side or "outside").strip().lower() in ("inside", "in", "inner") else 1.0
            return (px + sgn * float(dist) * nx, py + sgn * float(dist) * ny)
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

    def leaf_items(self) -> List[ItemHandle]:
        """Flatten nested GroupHandles into unique leaf ItemHandles."""
        seen: set[int] = set()
        out: List[ItemHandle] = []
        for m in self._members:
            if isinstance(m, GroupHandle):
                for leaf in m.leaf_items():
                    if id(leaf._item) not in seen:
                        seen.add(id(leaf._item))
                        out.append(leaf)
            elif isinstance(m, ItemHandle):
                if id(m._item) not in seen:
                    seen.add(id(m._item))
                    out.append(m)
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
        line_width: Optional[float] = None,
        bold_width: Optional[float] = None,
        bond_spacing: float = 18.0,
        hash_spacing: Optional[float] = None,
        margin_width: Optional[float] = None,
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
        bl_scale = max(0.35, self.bond_length / 25.2)
        self.label_size = float(cfg["label_size"] * (bl_scale if abs(bl_scale - 1.0) > 0.05 else 1.0) if label_size is None else label_size)
        self.caption_size = float(cfg["caption_size"] * (bl_scale if abs(bl_scale - 1.0) > 0.05 else 1.0) if caption_size is None else caption_size)
        # Bond-length dimensionless scaling law: when bond_length changes (e.g. ACS 14.4pt), stroke widths scale
        # proportionally instead of sticking to 25.2pt's thick 1.59pt; explicit overrides are always respected.
        self.line_width = float(round(max(0.55, 1.59 * bl_scale), 2) if line_width is None else line_width)
        self.bold_width = float(round(max(1.40, 3.66 * bl_scale), 2) if bold_width is None else bold_width)
        self.bond_spacing = float(bond_spacing)
        self.hash_spacing = float(round(max(1.80, 5.05 * bl_scale), 2) if hash_spacing is None else hash_spacing)
        self.margin_width = float(round(max(0.85, 2.01 * bl_scale), 2) if margin_width is None else margin_width)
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
        self.review_notes: List[Dict[str, Any]] = []
        self.reference_image: Optional[Dict[str, Any]] = None
        self._items: List[_CanvasItem] = []
        self._named: Dict[str, HandleLike] = {}
        self._by_id: Dict[str, ItemHandle] = {}
        self._id_counters: Dict[str, int] = {}
        self.metrics: MetricContext = MetricContext(
            bond_length=self.bond_length,
            line_width=self.line_width,
            bold_width=self.bold_width,
            bond_spacing=self.bond_spacing,
            hash_spacing=self.hash_spacing,
            margin_width=self.margin_width,
            label_size=self.label_size,
            caption_size=self.caption_size,
        )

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
        # Keep every placed molecule matched to the active Canvas stylesheet bond_length & label_size
        # without disturbing legitimate terminal bond-length compensation or 3D chair/furanose foreshortening.
        target_bl = max(1.0, float(self.bond_length or 25.2))
        if len(m._bonds) >= 1:
            from dataclasses import replace as _dc_replace

            nom_bl = max(1.0, float(m.bond_length or 25.2))
            is_3d_tpl = bool(
                (m._stamp_recipe and (m._stamp_recipe.get("sugar_spec") or m._stamp_recipe.get("conformer") or m._stamp_recipe.get("oxocarbenium_conformer") or m._stamp_recipe.get("template")))
                or (getattr(m, "_scaffold_summary", None) and any(s.get("conformer") for s in m._scaffold_summary))
            )
            b_lens = []
            for bd_p in m._bonds:
                nu_p = m._nodes.get(str(bd_p.get("b", "")))
                nv_p = m._nodes.get(str(bd_p.get("e", "")))
                if nu_p is not None and nv_p is not None:
                    dl_p = math.hypot(float(nv_p["x"]) - float(nu_p["x"]), float(nv_p["y"]) - float(nu_p["y"]))
                    if dl_p > 1e-3:
                        b_lens.append(dl_p)
            cur_bl = sorted(b_lens)[len(b_lens) // 2] if b_lens else nom_bl
            needs_meta_sync = abs(nom_bl - target_bl) > 0.05
            sc_p: Optional[float] = None
            if needs_meta_sync:
                # Molecule was stamped at a different nominal stylesheet bond_length (e.g. 25.2 -> 14.4)
                base_bl = nom_bl if is_3d_tpl else cur_bl
                if base_bl > 1e-3 and abs(base_bl - target_bl) / target_bl > 0.04:
                    sc_p = target_bl / base_bl
            elif (not is_3d_tpl) and cur_bl > 1e-3 and (cur_bl > target_bl * 1.25 or cur_bl < target_bl * 0.70):
                # Same nominal bond_length but extreme coordinate scale mismatch (e.g. unscaled 25.2 coords in 14.4 doc)
                sc_p = target_bl / cur_bl

            if sc_p is not None:
                cx_p = sum(float(n["x"]) for n in m._nodes.values()) / float(len(m._nodes))
                cy_p = sum(float(n["y"]) for n in m._nodes.values()) / float(len(m._nodes))
                for nd_p in m._nodes.values():
                    nd_p["x"] = cx_p + (float(nd_p["x"]) - cx_p) * sc_p
                    nd_p["y"] = cy_p + (float(nd_p["y"]) - cy_p) * sc_p
                for dec_p in m._decorations:
                    if "x" in dec_p:
                        dec_p["x"] = cx_p + (float(dec_p["x"]) - cx_p) * sc_p
                    if "y" in dec_p:
                        dec_p["y"] = cy_p + (float(dec_p["y"]) - cy_p) * sc_p
                    if "points" in dec_p and isinstance(dec_p["points"], list):
                        dec_p["points"] = [
                            (cx_p + (float(px) - cx_p) * sc_p, cy_p + (float(py) - cy_p) * sc_p)
                            for px, py in dec_p["points"]
                        ]
            if sc_p is not None or needs_meta_sync:
                m.bond_length = target_bl
                eff_ls = float(self.label_size or max(8.0, round(target_bl * 0.56, 1)))
                m.label_size = eff_ls
                for nd_p in m._nodes.values():
                    nd_p["label_size"] = eff_ls
                    if nd_p.get("label_spans"):
                        nd_p["label_spans"] = [
                            _dc_replace(sp, size=eff_ls) if isinstance(sp, RichSpan) else sp
                            for sp in nd_p["label_spans"]
                        ]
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
        skipped: List[str] = []
        for it in h._collect_items():
            if getattr(it, "locked", False):
                skipped.append(str(it.name or it.item_id))
                continue
            it.translate(float(dx), float(dy))
        if skipped:
            self._last_skipped_locked = list(dict.fromkeys(list(getattr(self, "_last_skipped_locked", [])) + skipped))
        return h

    def align(self, handles: Sequence[Union[str, HandleLike]], mode: str = "ring_y") -> None:
        """Align a set of handles along ring_y, cy, top, bottom, left, right, cx, or 'scaffold' (MCS orientation lock)."""
        if str(mode or "").strip().lower() in ("scaffold", "mcs", "core"):
            self.align_scaffold(handles)
            return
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

    def align_scaffold(
        self,
        targets: Sequence[Union[str, HandleLike]],
        *,
        ref: Optional[Union[str, HandleLike]] = None,
        allow_flip: bool = False,
    ) -> List[Dict[str, Any]]:
        """Lock a family of molecules to the same 2D MCS core orientation (Clark 2010 JCIM)."""
        from .kernel import align_molecules_to_scaffold

        ordered_handles: List[ItemHandle] = []
        seen_ids: Set[str] = set()
        if ref is not None:
            rh = self.resolve(ref)
            if isinstance(rh, ItemHandle) and isinstance(rh._item, _MolItem):
                ordered_handles.append(rh)
                seen_ids.add(rh._item.item_id)
        for t in targets:
            th = self.resolve(t)
            if isinstance(th, ItemHandle) and isinstance(th._item, _MolItem) and th._item.item_id not in seen_ids:
                ordered_handles.append(th)
                seen_ids.add(th._item.item_id)
        if len(ordered_handles) < 2:
            return []
        mols = [h._item.mol for h in ordered_handles]
        return align_molecules_to_scaffold(mols, ref_index=0, allow_flip=allow_flip)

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
            if getattr(it, "locked", False):
                self._last_skipped_locked = list(dict.fromkeys(list(getattr(self, "_last_skipped_locked", [])) + [str(it.name or it.item_id)]))
                continue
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
            elif isinstance(it, (_BracketItem, _CurvedArrowItem, _SplineArrowItem, _DividerItem)):
                it.color = col_hex
            elif isinstance(it, _BoxItem):
                it.border = col_hex
                if it.label_item is not None:
                    it.label_item.recolor(col_hex)
            elif isinstance(it, _SphereItem):
                it.color = col_hex
                if it.border:
                    it.border = col_hex
            elif isinstance(it, _VectorDrawingItem):
                for ln in it.lines:
                    ln["color"] = col_hex
                for r in it.rects:
                    if str(r.get("stroke") or "").lower() not in ("", "none", "transparent"):
                        r["stroke"] = col_hex
                for o in it.ovals:
                    if str(o.get("stroke") or "").lower() not in ("", "none", "transparent"):
                        o["stroke"] = col_hex
                for p in it.polygons:
                    if str(p.get("stroke") or "").lower() not in ("", "none", "transparent"):
                        p["stroke"] = col_hex
                    elif str(p.get("fill") or "").lower() not in ("", "none", "transparent", "#ffffff"):
                        p["fill"] = col_hex
                for c in it.curves:
                    c["color"] = col_hex
                for a in it.arrows:
                    a["color"] = col_hex
                for t in it.texts:
                    t.recolor(col_hex)
                for m in it.mols:
                    m.recolor(col_hex)
            elif isinstance(it, _TableItem):
                for ln in it.lines:
                    ln["color"] = col_hex
                for t in it.texts:
                    t.recolor(col_hex)
                for m in it.mols:
                    m.recolor(col_hex)
        return h

    def dim(self, target: Union[str, HandleLike], color: str = "#808080") -> HandleLike:
        """Dim a placed failed / N.D. molecule (or any placed item/group) to gray."""
        h = self.resolve(target)
        col_hex = normalize_hex_color(color)
        for it in h._collect_items():
            if getattr(it, "locked", False):
                self._last_skipped_locked = list(dict.fromkeys(list(getattr(self, "_last_skipped_locked", [])) + [str(it.name or it.item_id)]))
                continue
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
            elif isinstance(it, (_BracketItem, _CurvedArrowItem, _SplineArrowItem, _DividerItem)):
                it.color = col_hex
            elif isinstance(it, _BoxItem):
                it.border = col_hex
                if it.label_item is not None:
                    it.label_item.recolor(col_hex)
            elif isinstance(it, _SphereItem):
                it.color = col_hex
                if it.border:
                    it.border = col_hex
            elif isinstance(it, _VectorDrawingItem):
                for ln in it.lines:
                    ln["color"] = col_hex
                for r in it.rects:
                    if str(r.get("stroke") or "").lower() not in ("", "none", "transparent"):
                        r["stroke"] = col_hex
                for o in it.ovals:
                    if str(o.get("stroke") or "").lower() not in ("", "none", "transparent"):
                        o["stroke"] = col_hex
                for p in it.polygons:
                    if str(p.get("stroke") or "").lower() not in ("", "none", "transparent"):
                        p["stroke"] = col_hex
                    elif str(p.get("fill") or "").lower() not in ("", "none", "transparent", "#ffffff"):
                        p["fill"] = col_hex
                for c in it.curves:
                    c["color"] = col_hex
                for a in it.arrows:
                    a["color"] = col_hex
                for t in it.texts:
                    t.recolor(col_hex)
                for m in it.mols:
                    m.recolor(col_hex)
            elif isinstance(it, _TableItem):
                for ln in it.lines:
                    ln["color"] = col_hex
                for t in it.texts:
                    t.recolor(col_hex)
                for m in it.mols:
                    m.recolor(col_hex)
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
            if getattr(it, "locked", False):
                self._last_skipped_locked = list(dict.fromkeys(list(getattr(self, "_last_skipped_locked", [])) + [str(it.name or it.item_id)]))
                continue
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
        """Remove one or more placed items from the canvas by handle or ID (respects physical freeze lock)."""
        h = self.resolve(target)
        mutable = []
        skipped: List[str] = []
        for it in h._collect_items():
            if getattr(it, "locked", False):
                skipped.append(str(it.name or it.item_id))
            else:
                mutable.append(it)
        if skipped:
            self._last_skipped_locked = list(dict.fromkeys(list(getattr(self, "_last_skipped_locked", [])) + skipped))
        to_remove = set(id(it) for it in mutable)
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
            auto_chem=True,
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
            # Right-align on the left side and left-align on the right side so labels never cross the diagonal shaft
            L_d = math.hypot(dx_span, slope_dy) or 1.0
            nx_d, ny_d = slope_dy / L_d, -dx_span / L_d
            if side == "below":
                nx_d, ny_d = -nx_d, -ny_d
            off_d = 12.0
            ax = mx + nx_d * off_d + label_dx
            ay = my + ny_d * off_d + label_dy
            d_just = "Right" if nx_d < -0.15 else ("Left" if nx_d > 0.15 else "Center")
            start_y = ay + 0.34 * label_size - 0.5 * (n - 1) * line_gap
            for i, ln in enumerate(lines):
                out.append(_TextItem(ln, ax, start_y + i * line_gap, just=d_just, size=label_size))
        else:
            bl_r = min(1.0, max(0.55, float(self.bond_length or 25.2) / 25.2))
            if side == "above":
                base_bottom = my - (10.5 * bl_r if bl_r < 0.92 else 10.5) + label_dy
                for i, ln in enumerate(lines):
                    ly = base_bottom - (n - 1 - i) * line_gap
                    out.append(_TextItem(ln, mx + label_dx, ly, just="Center", size=label_size))
            else:
                base_top = my + (16.5 * bl_r if bl_r < 0.92 else 16.5) + label_dy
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
        gap: Optional[float] = None,
        auto_fit_flow: bool = True,
        dy_src: float = 0.0,
        dy_dst: float = 0.0,
        label_size: Optional[float] = None,
        label_dx: float = 0.0,
        label_dy_above: float = 0.0,
        label_dy_below: float = 0.0,
        line_width: Optional[float] = None,
        head_size: Optional[int] = None,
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
        """Draw a reaction arrow snapped cleanly between two handles or coordinate points.

        Default chemical-flow behavior (`auto_fit_flow=True`): when connecting two horizontal handles,
        measures the actual width of reagent/condition text above/below and advances the unlocked downstream
        product if needed so condition text never collides with reactants or products. Set `auto_fit_flow=False`
        or pass explicit coordinates/locked handles to override freely.
        """
        explicit_lsz = label_size is not None
        label_size = float(self._default_text_size() if label_size is None else label_size)
        bl_cur = max(6.0, float(self.bond_length or 25.2))
        bl_ratio_g = min(1.0, max(0.50, bl_cur / 25.2))
        eff_gap = float(gap) if gap is not None else (16.0 if bl_ratio_g >= 0.92 else round(16.0 * bl_ratio_g, 1))
        if line_width is None:
            line_width = 1.4 if float(self.line_width or 1.59) >= 1.3 else max(0.65, round(float(self.line_width or 0.8) * 1.1, 2))
        if head_size is None:
            bl_ratio = max(0.55, min(1.0, bl_cur / 25.2))
            head_size = 850 if bl_ratio >= 0.92 else max(520, int(round(850 * bl_ratio)))
        line_gap = float(line_gap) if line_gap is not None else (round(label_size * 1.28, 1) if label_size < 10.0 else (14.5 if label_size <= 12.0 else round(label_size * 1.32, 1)))
        src_id = src.id if isinstance(src, ItemHandle) else (src.name if isinstance(src, GroupHandle) else None)
        dst_id = dst.id if isinstance(dst, ItemHandle) else (dst.name if isinstance(dst, GroupHandle) else None)

        # Reaction-flow causal spacing: arrow length is naturally governed by its reagent/condition text width
        if auto_fit_flow and _is_handle(src) and _is_handle(dst):
            cond_w = 0.0
            for raw_txt in (above, below):
                if raw_txt and str(raw_txt).strip():
                    for ln_s in str(raw_txt).splitlines():
                        if ln_s.strip():
                            w_l, _ = measure_rich_spans(
                                parse_workbench_text(ln_s, default_size=label_size, auto_chem=True),
                                default_size=label_size,
                            )
                            cond_w = max(cond_w, w_l)
            if paths:
                for p_ent in paths:
                    if isinstance(p_ent, dict):
                        psz = float(p_ent.get("label_size", label_size))
                        for pk in ("above", "below", "text"):
                            ptx = p_ent.get(pk)
                            if ptx and str(ptx).strip():
                                for ln_s in str(ptx).splitlines():
                                    if ln_s.strip():
                                        w_l, _ = measure_rich_spans(
                                            parse_workbench_text(ln_s, default_size=psz, auto_chem=True),
                                            default_size=psz,
                                        )
                                        cond_w = max(cond_w, w_l)
            if cond_w > 1.0:
                cond_pad = max(8.0, 0.55 * bl_cur)
                need_shaft = cond_w + 2.0 * cond_pad
                dst_item = getattr(dst, "_item", None)
                dst_locked = bool(getattr(dst_item, "locked", False)) if dst_item is not None else False
                if not dst_locked and dst.left >= src.right - 2.0:
                    cur_shaft = (dst.left - eff_gap) - (src.right + eff_gap)
                    if cur_shaft < need_shaft - 0.5:
                        delta_x = need_shaft - cur_shaft
                        if isinstance(dst, ItemHandle):
                            dst._item.translate(delta_x, 0.0)
                        elif isinstance(dst, GroupHandle):
                            dst.translate(delta_x, 0.0)
                elif not dst_locked and src.left >= dst.right - 2.0:
                    cur_shaft = (src.left - eff_gap) - (dst.right + eff_gap)
                    if cur_shaft < need_shaft - 0.5:
                        delta_x = need_shaft - cur_shaft
                        if isinstance(dst, ItemHandle):
                            dst._item.translate(-delta_x, 0.0)
                        elif isinstance(dst, GroupHandle):
                            dst.translate(-delta_x, 0.0)

        if _is_handle(src) and _is_handle(dst):
            if dst.left >= src.right - 2.0:
                x1, x2 = src.right + eff_gap, dst.left - eff_gap
                y1, y2 = src.ring_cy + float(dy_src), dst.ring_cy + float(dy_dst)
            elif src.left >= dst.right - 2.0:
                x1, x2 = src.left - eff_gap, dst.right + eff_gap
                y1, y2 = src.ring_cy + float(dy_src), dst.ring_cy + float(dy_dst)
            elif dst.top >= src.bottom - 2.0:
                x1, y1 = src.cx, src.bottom + eff_gap
                x2, y2 = dst.cx, dst.top - eff_gap
            else:
                x1, y1 = src.cx, src.top - eff_gap
                x2, y2 = dst.cx, dst.bottom + eff_gap
        elif _is_handle(src):
            x2, y2 = float(dst[0]), float(dst[1])
            x1 = (src.right + eff_gap) if x2 >= src.cx else (src.left - eff_gap)
            y1 = src.ring_cy + float(dy_src)
        elif _is_handle(dst):
            x1, y1 = float(src[0]), float(src[1])
            x2 = (dst.left - eff_gap) if x1 <= dst.cx else (dst.right + eff_gap)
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
        elif st in ("resonance", "res", "double_headed", "double_head"):
            shafts.append(
                {
                    "tail": (x1, y1),
                    "head": (x2, y2),
                    "head_type": "Full",
                    "tail_type": "Full",
                    "arrow_style": "Solid",
                    "line_type": "",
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
        min_arrow: Optional[float] = None,
        gap: Optional[float] = None,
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

        bl_s = min(1.0, max(0.50, float(self.bond_length or 25.2) / 25.2))
        eff_min_arr = float(min_arrow) if min_arrow is not None else (82.0 if bl_s >= 0.92 else round(82.0 * bl_s, 1))
        eff_gap_s = float(gap) if gap is not None else (18.0 if bl_s >= 0.92 else round(18.0 * bl_s, 1))
        arrow_len = max(eff_min_arr, text_w + (32.0 if bl_s >= 0.92 else round(24.0 * bl_s, 1)))
        place_gap = arrow_len + 2.0 * eff_gap_s + (float(pad_x) if bracket else 0.0)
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
            gap=eff_gap_s,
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
        line_width: Optional[float] = None,
        head_size: Optional[int] = None,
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
        eff_lw = float(line_width) if line_width is not None else max(0.58, float(self.line_width or 0.60))
        if head_size is None:
            bl_ratio = float(self.bond_length or 25.2) / 25.2
            eff_hs = 720 if bl_ratio >= 0.92 else max(460, int(round(720 * bl_ratio)))
        else:
            eff_hs = int(head_size)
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
            line_width=eff_lw,
            head_size=eff_hs,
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
        """Resolve an arc/spline endpoint against true whole-compound geometry while preserving full Agent override freedom.

        - Default Mol reference: outer whole-compound convex hull aimed at visual center (never pokes into a
          compound's interior concavity like a mechanism arrow, and never stops at empty diagonal bbox air).
        - Agent override dicts:
            * `{"item": name, "side": "left|right|top|bottom", "offset_bl": ..., "dx_bl": ..., "dy_bl": ...}`
            * `{"mol": name, "site": ":4"}` (point directly at a specific atom/site)
            * `{"item": name, "mode": "hull" | "atom" | "bbox"}`
        """
        bl = max(8.0, float(self.bond_length or 25.2))
        ep_mode = "hull"
        if isinstance(ep, dict):
            if ep.get("curve") is not None or ep.get("arc") is not None:
                cname = ep.get("curve") if ep.get("curve") is not None else ep.get("arc")
                ch = self.resolve(cname)
                tv = float(ep.get("t", 0.5))
                pt_c = ch.point(tv)
                if ep.get("offset_bl") or ep.get("offset"):
                    off_c = float(ep.get("offset_bl", 0.0)) * bl + float(ep.get("offset", 0.0))
                    nx_c, ny_c = ch.normal(tv)
                    pt_c = (pt_c[0] + off_c * nx_c, pt_c[1] + off_c * ny_c)
                return pt_c
            if ep.get("site") is not None and (ep.get("mol") is not None or ep.get("item") is not None):
                mref = ep.get("mol") if ep.get("mol") is not None else ep.get("item")
                mh = self.resolve(mref)
                mol_o = getattr(mh, "mol", None)
                if mol_o is not None:
                    from ..surgical import _resolve_atom_ref

                    nid = _resolve_atom_ref(self, mh._item, mol_o, ep["site"])
                    nd = mol_o._nodes[nid]
                    ax, ay = float(nd["x"]), float(nd["y"])
                    dx, dy = float(other_xy[0]) - ax, float(other_xy[1]) - ay
                    ln = math.hypot(dx, dy)
                    eff_p = float(ep["pad_bl"]) * bl if ep.get("pad_bl") is not None else float(ep.get("pad", pad))
                    if ln > 1e-4:
                        return (ax + (dx / ln) * eff_p, ay + (dy / ln) * eff_p)
                    return (ax, ay)
            if ep.get("item") is not None or ep.get("mol") is not None:
                t_ref = ep.get("item") if ep.get("item") is not None else ep.get("mol")
                if ep.get("side") is not None or ep.get("dx_bl") or ep.get("dy_bl") or ep.get("dx") or ep.get("dy"):
                    rh = self.resolve(t_ref)
                    bx0, by0, bx1, by1 = rh.bbox
                    rcx, rcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
                    side_k = str(ep.get("side") or "").strip().lower()
                    off_pt = float(ep.get("offset_bl", 0.0)) * bl + float(ep.get("offset", 0.0))
                    if side_k and ep.get("offset_bl") is None and ep.get("offset") is None:
                        off_pt = float(ep["pad_bl"]) * bl if ep.get("pad_bl") is not None else float(ep.get("pad", pad))
                    dx_w = float(ep.get("dx_bl", 0.0)) * bl + float(ep.get("dx", 0.0))
                    dy_w = float(ep.get("dy_bl", 0.0)) * bl + float(ep.get("dy", 0.0))
                    if side_k in ("right", "e"):
                        return (bx1 + off_pt + dx_w, rcy + dy_w)
                    if side_k in ("left", "w"):
                        return (bx0 - off_pt + dx_w, rcy + dy_w)
                    if side_k in ("top", "above", "up", "n"):
                        return (rcx + dx_w, by0 - off_pt + dy_w)
                    if side_k in ("bottom", "below", "down", "s"):
                        return (rcx + dx_w, by1 + off_pt + dy_w)
                    return (rcx + dx_w, rcy + dy_w)
                ep_mode = str(ep.get("mode") or "hull").strip().lower()
                ep = t_ref

        if _is_handle(ep) or isinstance(ep, str):
            h = self.resolve(ep)
            raw_it = getattr(h, "_item", None)
            # 1. Exact circle circumference for sphere nodes
            if isinstance(raw_it, _SphereItem):
                cx, cy = float(raw_it.cx), float(raw_it.cy)
                dx, dy = other_xy[0] - cx, other_xy[1] - cy
                ln = math.hypot(dx, dy)
                if ln < 1e-4:
                    return (cx, cy)
                rr = float(raw_it.radius) + float(pad)
                return (cx + (dx / ln) * rr, cy + (dy / ln) * rr)
            # 2. Whole-compound outer convex hull (default) or explicit atom-silhouette mode aimed at visual center
            if isinstance(raw_it, _MolItem) and ep_mode != "bbox" and getattr(raw_it.mol, "_nodes", None):
                bx0, by0, bx1, by1 = h.bbox
                vcx, vcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
                ox, oy = float(other_xy[0]), float(other_xy[1])
                rx, ry = vcx - ox, vcy - oy
                if math.hypot(rx, ry) > 1e-4:
                    eff_pad = max(1.5, float(pad))
                    dist_fn = raw_it.distance_to_point if ep_mode in ("atom", "sdf", "concave") else raw_it.hull_distance_to_point
                    if dist_fn(ox, oy) > eff_pad:
                        steps = 28
                        prev_s = 0.0
                        for k in range(1, steps + 1):
                            sk = k / steps
                            if dist_fn(ox + rx * sk, oy + ry * sk) <= eff_pad:
                                lo_s, hi_s = prev_s, sk
                                for _ in range(14):
                                    mid_s = 0.5 * (lo_s + hi_s)
                                    if dist_fn(ox + rx * mid_s, oy + ry * mid_s) <= eff_pad:
                                        hi_s = mid_s
                                    else:
                                        lo_s = mid_s
                                return (ox + rx * lo_s, oy + ry * lo_s)
                            prev_s = sk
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

    def _place_clear_curve_label(
        self,
        curve_item: Union[_SplineArrowItem, _CurvedArrowItem],
        label: str,
        *,
        label_t: float = 0.5,
        label_offset: float = 12.0,
        label_side: str = "outside",
        label_color: Optional[str] = None,
        label_size: Optional[float] = None,
        label_bold: bool = False,
        fallback_color: str = "#000000",
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Place a label beside any curve using the unified real-geometry clearance model so it never slices through curves or molecules."""
        l_sz = float(label_size if label_size is not None else self.label_size)
        l_col = str(label_color if label_color is not None else fallback_color)
        l_spans = parse_workbench_text(str(label), default_size=l_sz, default_color=l_col, default_bold=bool(label_bold))
        lbx0, lby0, lbx1, lby1 = measure_rich_bbox(l_spans, 0.0, 0.0, just="Center", default_size=l_sz)
        hw = 0.5 * max(4.0, lbx1 - lbx0)
        hh = 0.5 * max(4.0, lby1 - lby0)
        base_sgn = -1.0 if str(label_side or "outside").strip().lower() in ("inside", "in", "below", "bottom", "right") else 1.0

        # Collect foreground obstacles across the entire canvas
        obstacles: List[_CanvasItem] = []
        for it in self._items:
            role_l = str(getattr(it, "semantic_role", "") or "").lower()
            if role_l in ("highlight", "glow", "bg", "background", "backdrop", "atom_dot", "marker", "dot"):
                continue
            if it.kind == "box" and getattr(it, "layer", "background") == "background":
                continue
            obstacles.append(it)

        def _clearance(cx_c: float, cy_c: float) -> float:
            q = (cx_c - hw, cy_c - hh, cx_c + hw, cy_c + hh)
            best_d = 1e9
            for ob in obstacles:
                d = float(ob.distance_to_box(*q))
                if d < best_d:
                    best_d = d
                    if best_d <= 0.0:
                        return 0.0
            return best_d

        def _cand_xy(t_c: float, sgn_c: float, extra_off: float) -> Tuple[float, float]:
            pt = curve_item.point(t_c)
            nx, ny = curve_item.normal(t_c)
            nx *= sgn_c
            ny *= sgn_c
            proj_half = abs(nx) * hw + abs(ny) * hh
            dist = max(float(label_offset), proj_half + 4.0) + extra_off
            return (pt[0] + nx * dist, pt[1] + ny * dist)

        base_t = max(0.12, min(0.88, float(label_t)))
        def_xy = _cand_xy(base_t, base_sgn, 0.0)
        if _clearance(*def_xy) >= 2.8:
            chosen_xy = def_xy
        else:
            t_cands: List[float] = [base_t]
            for dt in (0.12, -0.12, 0.22, -0.22, 0.30, -0.30):
                tc = max(0.14, min(0.86, base_t + dt))
                if all(abs(tc - prev) > 0.03 for prev in t_cands):
                    t_cands.append(tc)
            best_xy = def_xy
            best_score = -1e9
            found_clear = False
            for sgn_c in (base_sgn, -base_sgn):
                side_pen = 0.0 if sgn_c == base_sgn else 14.0
                for extra_off in (0.0, 5.0, 10.0):
                    for tc in t_cands:
                        cxy = _cand_xy(tc, sgn_c, extra_off)
                        cl = _clearance(*cxy)
                        move_dist = math.hypot(cxy[0] - def_xy[0], cxy[1] - def_xy[1])
                        if cl >= 2.8:
                            score = 1000.0 - move_dist - side_pen * 3.0 - extra_off * 1.5
                            if score > best_score:
                                best_score = score
                                best_xy = cxy
                                found_clear = True
                        elif not found_clear:
                            score = cl * 20.0 - 0.35 * move_dist - side_pen
                            if score > best_score:
                                best_score = score
                                best_xy = cxy
                if found_clear:
                    break
            chosen_xy = best_xy

        return self.text(
            str(label),
            at=chosen_xy,
            size=l_sz,
            color=l_col,
            bold=bool(label_bold),
            just="Center",
            name=name,
            semantic_role="arrow_label",
            tags=tags,
        )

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
        head_width: int = 300,
        head_center_size: int = 750,
        pad: float = 10.0,
        pad_start: Optional[float] = None,
        pad_end: Optional[float] = None,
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
        p_start = float(pad if pad_start is None else pad_start)
        p_end = float(pad if pad_end is None else pad_end)
        x1, y1 = self._resolve_arc_endpoint(src, raw_dst_xy, p_start)
        x2, y2 = self._resolve_arc_endpoint(dst, raw_src_xy, p_end)

        dx, dy = x2 - x1, y2 - y1
        L = math.hypot(dx, dy)
        if L < 1e-4:
            raise ValueError("arc_arrow endpoints must be distinct.")

        eff_cw = bool(cw)
        if sagitta is not None:
            s_val = float(sagitta)
            if abs(s_val) < 0.05:
                return self.arrow(
                    (x1, y1),
                    (x2, y2),
                    above=label if str(label_side or "outside").lower() != "inside" else None,
                    below=label if str(label_side or "outside").lower() == "inside" else None,
                    style="dashed" if bool(dashed) else "solid",
                    color=color,
                    gap=0.0,
                    line_width=line_width,
                    head_size=head_size,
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
            if s_val < 0.0:
                eff_cw = not eff_cw
            h = abs(s_val)
        elif bulge is not None:
            b_val = float(bulge)
            if abs(b_val) < 1e-4:
                return self.arrow(
                    (x1, y1),
                    (x2, y2),
                    above=label if str(label_side or "outside").lower() != "inside" else None,
                    below=label if str(label_side or "outside").lower() == "inside" else None,
                    style="dashed" if bool(dashed) else "solid",
                    color=color,
                    gap=0.0,
                    line_width=line_width,
                    head_size=head_size,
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
            if b_val < 0.0:
                eff_cw = not eff_cw
            h = abs(b_val) * L
        else:
            h = max(4.0, 0.18 * L)

        mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
        R = (L * L / 4.0 + h * h) / (2.0 * h)
        # Guard binary CDX 32-bit fixed-point Center3D against near-straight astronomical radii
        if R > 3500.0:
            return self.arrow(
                (x1, y1),
                (x2, y2),
                above=label if str(label_side or "outside").lower() != "inside" else None,
                below=label if str(label_side or "outside").lower() == "inside" else None,
                style="dashed" if bool(dashed) else "solid",
                color=color,
                gap=0.0,
                line_width=line_width,
                head_size=head_size,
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
            head_width=head_width,
            head_center_size=head_center_size,
            name=name,
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
        )

        named_badge_specs: List[Dict[str, Any]] = []
        if badge is not None:
            built_badges = _make_badge_specs(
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
            inline_badges: List[Dict[str, Any]] = []
            for bd_s in built_badges:
                if bd_s.get("name"):
                    named_badge_specs.append(bd_s)
                else:
                    inline_badges.append(bd_s)
            item.badges = inline_badges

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
            nx, ny = item.normal(label_t)
            sgn_n = -1.0 if str(label_side or "outside").strip().lower() in ("inside", "in", "inner") else 1.0
            nx, ny = sgn_n * nx, sgn_n * ny
            if item.badges and abs(float(label_t) - float(badge_t)) < 0.22:
                b_proj = max(abs(nx) * float(b["rx"]) + abs(ny) * float(b["ry"]) for b in item.badges)
                eff_loff = max(eff_loff, b_proj + 7.5)
            lx, ly = item.offset_point(label_t, dist=eff_loff, side=label_side)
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
        # Promote named arc badges to first-class addressable canvas items (zero double-draw!)
        for nbd in named_badge_specs:
            st_nb = str(nbd.get("style") or "circle")
            if st_nb == "circle":
                self.sphere(
                    at=(nbd["x"], nbd["y"]),
                    label=nbd["text"],
                    radius=max(nbd["rx"], nbd["ry"]),
                    color=nbd["fill"],
                    border=nbd.get("border"),
                    line_width=float(nbd.get("line_width", 0.0 if not nbd.get("border") else 1.0)),
                    flat=True,
                    label_color=nbd["color"],
                    label_size=float(nbd["size"]),
                    label_bold=bool(nbd.get("bold", True)),
                    layer="foreground",
                    name=nbd["name"],
                    semantic_role="arc_badge",
                    tags=tags,
                )
            else:
                self.box(
                    at=(nbd["x"], nbd["y"]),
                    width=2.0 * float(nbd["rx"]),
                    height=2.0 * float(nbd["ry"]),
                    fill=nbd["fill"],
                    border=nbd.get("border"),
                    line_width=float(nbd.get("line_width", 0.0 if not nbd.get("border") else 1.0)),
                    rounded=True,
                    corner_radius=280 if st_nb == "round_square" else 900,
                    layer="foreground",
                    label=nbd["text"],
                    label_pos="center",
                    label_color=nbd["color"],
                    label_size=float(nbd["size"]),
                    label_bold=bool(nbd.get("bold", True)),
                    name=nbd["name"],
                    semantic_role="arc_badge",
                    tags=tags,
                )
        return handle

    def _place_outer_species_at_tip(
        self,
        spec: Any,
        tip_xy: Tuple[float, float],
        out_dir: Tuple[float, float],
        *,
        pad: float = 7.5,
        color: str = "black",
        font: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Auto-dock a text label or Mol neatly just outside an arc tip along `out_dir`."""
        ox, oy = float(out_dir[0]), float(out_dir[1])
        olen = math.hypot(ox, oy)
        ux, uy = (ox / olen, oy / olen) if olen > 1e-6 else (1.0, 0.0)
        if isinstance(spec, Mol):
            bb = spec.visual_bbox()
            mw, mh = bb[2] - bb[0], bb[3] - bb[1]
            cx = tip_xy[0] + ux * (pad + 0.5 * mw)
            cy = tip_xy[1] + uy * (pad + 0.5 * mh)
            return self.place(spec, at=(cx, cy), tags=tags)
        txt = str(spec).strip()
        sz = max(10.0, self._default_text_size() * 0.96)
        sp = parse_workbench_text(txt, default_color=normalize_hex_color(color), default_size=sz)
        tbb = measure_rich_bbox(sp, 0.0, 0.0, default_size=sz)
        tw, th = tbb[2] - tbb[0], tbb[3] - tbb[1]
        cx = tip_xy[0] + ux * (pad + 0.5 * tw)
        cy = tip_xy[1] + uy * (pad + 0.5 * th)
        return self.text(
            txt,
            at=(cx, cy + 0.32 * sz),
            just="Center",
            size=sz,
            color=color,
            font=font,
            semantic_role="cycle_branch_species",
            tags=tags,
        )

    def _is_existing_endpoint(self, ref: Any) -> bool:
        if _is_handle(ref):
            return True
        if isinstance(ref, (tuple, list)) and len(ref) == 2 and all(isinstance(v, (int, float)) for v in ref):
            return True
        if isinstance(ref, str) and (ref.strip() in self._named or ref.strip() in self._by_id):
            return True
        if isinstance(ref, dict) and any(ref.get(k) is not None for k in ("item", "mol", "curve", "arc")):
            return True
        return False

    def spline_arrow(
        self,
        waypoints: Sequence[Any],
        *,
        start_tangent: Optional[Tuple[float, float]] = None,
        end_tangent: Optional[Tuple[float, float]] = None,
        match_start_tangent: bool = True,
        match_end_tangent: bool = True,
        tangent_scale: float = 0.42,
        tension: float = 0.5,
        style: str = "full",
        arrowhead: Optional[str] = None,
        tail_head: str = "",
        dashed: bool = False,
        color: str = "black",
        line_width: float = 1.25,
        head_size: int = 800,
        head_width: int = 300,
        head_center_size: int = 750,
        pad: float = 8.0,
        pad_start: Optional[float] = None,
        pad_end: Optional[float] = None,
        label: Optional[str] = None,
        label_t: float = 0.5,
        label_offset: float = 12.0,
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
        semantic_role: Optional[str] = "spline_arrow",
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Draw a first-class native cubic-Bezier / centripetal Catmull-Rom arrow (_SplineArrowItem).

        Supports:
          - Semantic waypoints: canvas item names, `(x, y)` coordinates, item-relative dicts
            `{"item": "badge_B", "side": "right", "offset_bl": 0.25}`, OR curve-anchor dicts
            `{"curve": "sp_main", "t": 0.35}` (automatically snapping point + tangent for 0.00 deg merge/fork!).
          - Full `.point(t)`, `.tangent(t)`, `.normal(t)` queries so `Canvas.branch_at` or another
            `spline_arrow` can branch from or merge seamlessly into this spline!
          - Native ChemDraw `<curve CurvePoints="..." ArrowheadHead="..."/>` export in CDXML & CDX.
        """
        if len(waypoints) < 2:
            raise ValueError("Canvas.spline_arrow requires at least 2 waypoints.")
        bl = max(8.0, float(self.bond_length or 25.2))

        def _resolve_wp(wp: Any) -> Tuple[Tuple[float, float], Optional[Tuple[float, float]]]:
            if isinstance(wp, dict) and (wp.get("curve") is not None or wp.get("arc") is not None):
                cname = wp.get("curve") if wp.get("curve") is not None else wp.get("arc")
                ch = self.resolve(cname)
                t_val = float(wp.get("t", 0.5))
                pt_c = ch.point(t_val)
                tan_c = ch.tangent(t_val)
                if wp.get("offset_bl") or wp.get("offset"):
                    off_c = float(wp.get("offset_bl", 0.0)) * bl + float(wp.get("offset", 0.0))
                    nx_c, ny_c = ch.normal(t_val)
                    pt_c = (pt_c[0] + off_c * nx_c, pt_c[1] + off_c * ny_c)
                if wp.get("reverse_tangent"):
                    tan_c = (-tan_c[0], -tan_c[1])
                return pt_c, tan_c
            if isinstance(wp, dict) and wp.get("item") is not None:
                ref_h = self.resolve(wp["item"])
                bx0, by0, bx1, by1 = ref_h.bbox
                rcx, rcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
                side_k = str(wp.get("side") or "").strip().lower()
                off_pt = float(wp.get("offset_bl", 0.0)) * bl + float(wp.get("offset", 0.0))
                if side_k and wp.get("offset_bl") is None and wp.get("offset") is None:
                    if wp.get("pad_bl") is not None:
                        off_pt = float(wp["pad_bl"]) * bl
                    elif wp.get("pad") is not None:
                        off_pt = float(wp["pad"])
                dx_w = float(wp.get("dx_bl", 0.0)) * bl + float(wp.get("dx", 0.0))
                dy_w = float(wp.get("dy_bl", 0.0)) * bl + float(wp.get("dy", 0.0))
                if side_k in ("right", "e"):
                    return (bx1 + off_pt + dx_w, rcy + dy_w), None
                if side_k in ("left", "w"):
                    return (bx0 - off_pt + dx_w, rcy + dy_w), None
                if side_k in ("top", "above", "up", "n"):
                    return (rcx + dx_w, by0 - off_pt + dy_w), None
                if side_k in ("bottom", "below", "down", "s"):
                    return (rcx + dx_w, by1 + off_pt + dy_w), None
                return (rcx + dx_w, rcy + dy_w), None
            return self._resolve_anchor_xy(wp), None

        resolved_wps = [_resolve_wp(w) for w in waypoints]
        raw_pts = [p for p, _ in resolved_wps]
        wp_tans = [tn for _, tn in resolved_wps]
        p_s = float(pad if pad_start is None else pad_start)
        p_e = float(pad if pad_end is None else pad_end)
        pts = list(raw_pts)
        if not isinstance(waypoints[0], (tuple, list, dict)):
            pts[0] = self._resolve_arc_endpoint(waypoints[0], raw_pts[1], p_s)
        if not isinstance(waypoints[-1], (tuple, list, dict)):
            pts[-1] = self._resolve_arc_endpoint(waypoints[-1], raw_pts[-2], p_e)

        # Auto-inherit curve tangents when start/end waypoint anchors onto another curve (prevent foldback)
        eff_st_tan = start_tangent
        if eff_st_tan is None and match_start_tangent and wp_tans[0] is not None:
            st0 = wp_tans[0]
            d0x, d0y = pts[1][0] - pts[0][0], pts[1][1] - pts[0][1]
            eff_st_tan = st0 if (st0[0] * d0x + st0[1] * d0y) >= -1e-4 else (-st0[0], -st0[1])
        eff_et_tan = end_tangent
        if eff_et_tan is None and match_end_tangent and wp_tans[-1] is not None:
            et0 = wp_tans[-1]
            dnx, dny = pts[-1][0] - pts[-2][0], pts[-1][1] - pts[-2][1]
            eff_et_tan = et0 if (et0[0] * dnx + et0[1] * dny) >= -1e-4 else (-et0[0], -et0[1])

        segs: List[Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float], Tuple[float, float]]] = []
        if len(pts) == 2:
            p0, p3 = pts[0], pts[1]
            dx_s, dy_s = p3[0] - p0[0], p3[1] - p0[1]
            L_s = max(1e-4, math.hypot(dx_s, dy_s))
            ux_s, uy_s = dx_s / L_s, dy_s / L_s
            k_t = max(0.15, min(0.75, float(tangent_scale))) * L_s
            if eff_st_tan is not None and eff_et_tan is not None:
                st_l0 = max(1e-6, math.hypot(eff_st_tan[0], eff_st_tan[1]))
                et_l0 = max(1e-6, math.hypot(eff_et_tan[0], eff_et_tan[1]))
                stx0, sty0 = eff_st_tan[0] / st_l0, eff_st_tan[1] / st_l0
                etx0, ety0 = eff_et_tan[0] / et_l0, eff_et_tan[1] / et_l0
                # For parallel S-curves, clamp handle length to projected axial span so handles never cross into a vertical Z-kink
                if (stx0 * etx0 + sty0 * ety0) > 0.85:
                    axial_proj = dx_s * stx0 + dy_s * sty0
                    if axial_proj > 4.0:
                        k_t = min(k_t, 0.56 * axial_proj)
            if eff_st_tan is not None:
                st_l = max(1e-6, math.hypot(eff_st_tan[0], eff_st_tan[1]))
                stx, sty = eff_st_tan[0] / st_l, eff_st_tan[1] / st_l
                c1 = (p0[0] + stx * k_t, p0[1] + sty * k_t)
            else:
                c1 = None  # fill after c2 if end_tangent is locked
            if eff_et_tan is not None:
                et_l = max(1e-6, math.hypot(eff_et_tan[0], eff_et_tan[1]))
                etx, ety = eff_et_tan[0] / et_l, eff_et_tan[1] / et_l
                c2 = (p3[0] - etx * k_t, p3[1] - ety * k_t)
            else:
                c2 = None
            if c1 is None and c2 is None:
                c1 = (p0[0] + ux_s * (0.33 * L_s), p0[1] + uy_s * (0.33 * L_s))
                c2 = (p3[0] - ux_s * (0.33 * L_s), p3[1] - uy_s * (0.33 * L_s))
            elif c1 is None and c2 is not None:
                vx1, vy1 = c2[0] - p0[0], c2[1] - p0[1]
                v1_l = max(1e-6, math.hypot(vx1, vy1))
                c1 = (p0[0] + (vx1 / v1_l) * (0.36 * L_s), p0[1] + (vy1 / v1_l) * (0.36 * L_s))
            elif c2 is None and c1 is not None:
                vx2, vy2 = p3[0] - c1[0], p3[1] - c1[1]
                v2_l = max(1e-6, math.hypot(vx2, vy2))
                c2 = (p3[0] - (vx2 / v2_l) * (0.36 * L_s), p3[1] - (vy2 / v2_l) * (0.36 * L_s))
            segs.append((p0, c1, c2, p3))
        else:
            # Global C2 minimum-bending-energy Natural/Clamped Cubic Spline (chord-length parameterized)
            # Eliminates Catmull-Rom S-wiggles on uneven waypoints and reproduces physical draftsman spline fairness!
            alpha_cr = max(0.25, min(1.0, float(tension)))
            n_w = len(pts)
            h_seg: List[float] = []
            for i in range(n_w - 1):
                dist_i = max(1e-3, math.hypot(pts[i + 1][0] - pts[i][0], pts[i + 1][1] - pts[i][1]))
                h_seg.append(dist_i ** alpha_cr)

            def _solve_c2_derivatives(vals: List[float], d0_lock: Optional[float], dn_lock: Optional[float]) -> List[float]:
                # Solve tridiagonal system A * m = rhs for C2-continuous first derivatives m[0..n_w-1]
                a_sub = [0.0] * n_w
                b_diag = [0.0] * n_w
                c_sup = [0.0] * n_w
                rhs = [0.0] * n_w
                if d0_lock is not None:
                    b_diag[0] = 1.0
                    rhs[0] = d0_lock
                else:
                    # Natural boundary (second derivative = 0 at start)
                    b_diag[0] = 2.0
                    c_sup[0] = 1.0
                    rhs[0] = 3.0 * (vals[1] - vals[0]) / h_seg[0]
                for i in range(1, n_w - 1):
                    h0, h1 = h_seg[i - 1], h_seg[i]
                    a_sub[i] = 1.0 / h0
                    b_diag[i] = 2.0 * (1.0 / h0 + 1.0 / h1)
                    c_sup[i] = 1.0 / h1
                    rhs[i] = 3.0 * ((vals[i] - vals[i - 1]) / (h0 * h0) + (vals[i + 1] - vals[i]) / (h1 * h1))
                if dn_lock is not None:
                    b_diag[-1] = 1.0
                    rhs[-1] = dn_lock
                else:
                    # Natural boundary (second derivative = 0 at end)
                    a_sub[-1] = 1.0
                    b_diag[-1] = 2.0
                    rhs[-1] = 3.0 * (vals[-1] - vals[-2]) / h_seg[-1]
                # Thomas algorithm forward sweep + back substitution
                for i in range(1, n_w):
                    w_t = a_sub[i] / max(1e-12, b_diag[i - 1])
                    b_diag[i] -= w_t * c_sup[i - 1]
                    rhs[i] -= w_t * rhs[i - 1]
                m_sol = [0.0] * n_w
                m_sol[-1] = rhs[-1] / max(1e-12, b_diag[-1])
                for i in range(n_w - 2, -1, -1):
                    m_sol[i] = (rhs[i] - c_sup[i] * m_sol[i + 1]) / max(1e-12, b_diag[i])
                return m_sol

            d0x_l: Optional[float] = None
            d0y_l: Optional[float] = None
            if eff_st_tan is not None:
                stl = max(1e-6, math.hypot(eff_st_tan[0], eff_st_tan[1]))
                sec0 = math.hypot(pts[1][0] - pts[0][0], pts[1][1] - pts[0][1]) / h_seg[0]
                d0x_l, d0y_l = eff_st_tan[0] / stl * sec0, eff_st_tan[1] / stl * sec0
            dnx_l: Optional[float] = None
            dny_l: Optional[float] = None
            if eff_et_tan is not None:
                etl = max(1e-6, math.hypot(eff_et_tan[0], eff_et_tan[1]))
                secn = math.hypot(pts[-1][0] - pts[-2][0], pts[-1][1] - pts[-2][1]) / h_seg[-1]
                dnx_l, dny_l = eff_et_tan[0] / etl * secn, eff_et_tan[1] / etl * secn

            mx_sol = _solve_c2_derivatives([p[0] for p in pts], d0x_l, dnx_l)
            my_sol = _solve_c2_derivatives([p[1] for p in pts], d0y_l, dny_l)
            m_tan = list(zip(mx_sol, my_sol))
            for i in range(1, n_w - 1):
                wp_i = waypoints[i]
                if isinstance(wp_i, dict) and bool(wp_i.get("match_tangent", False)) and wp_tans[i] is not None:
                    wt = wp_tans[i]
                    ch_dx, ch_dy = pts[i + 1][0] - pts[i - 1][0], pts[i + 1][1] - pts[i - 1][1]
                    if (wt[0] * ch_dx + wt[1] * ch_dy) < 0.0:
                        wt = (-wt[0], -wt[1])
                    spd = math.hypot(m_tan[i][0], m_tan[i][1])
                    m_tan[i] = (wt[0] * spd, wt[1] * spd)
            for i in range(n_w - 1):
                dti = h_seg[i]
                p0, p3 = pts[i], pts[i + 1]
                c1 = (p0[0] + m_tan[i][0] * (dti / 3.0), p0[1] + m_tan[i][1] * (dti / 3.0))
                c2 = (p3[0] - m_tan[i + 1][0] * (dti / 3.0), p3[1] - m_tan[i + 1][1] * (dti / 3.0))
                segs.append((p0, c1, c2, p3))

        st_l = str(style or "full").strip().lower()
        if arrowhead is not None:
            ah_l = str(arrowhead).strip().lower()
            if ah_l in ("", "none", "off", "false"):
                htype = "None"
            elif ah_l in ("halfleft", "half_left", "fishhook_left"):
                htype = "HalfLeft"
            elif ah_l in ("halfright", "half_right", "fishhook_right"):
                htype = "HalfRight"
            else:
                htype = "Full"
        elif st_l in ("none", "plain", "no_head"):
            htype = "None"
        elif st_l in ("fishhook_left", "half_left", "halfleft"):
            htype = "HalfLeft"
        elif st_l in ("fishhook_right", "half_right", "halfright"):
            htype = "HalfRight"
        else:
            htype = "Full"

        eff_dashed = bool(dashed) or ("dash" in st_l)
        sp_name = name or f"spline_arrow_{len(self._items) + 1}"
        item_id = self._alloc_item_id("spline_arrow", sp_name)
        item = _SplineArrowItem(
            segs,
            head_type=htype,
            tail_type=str(tail_head or ""),
            dashed=eff_dashed,
            color=color,
            line_width=line_width,
            head_size=head_size,
            head_width=head_width,
            head_center_size=head_center_size,
            name=sp_name,
            item_id=item_id,
            semantic_role=semantic_role,
            tags=tags,
        )
        self._items.append(item)
        h = ItemHandle(item, self)
        self._register_handle(h, sp_name)

        if label:
            self._place_clear_curve_label(
                item,
                str(label),
                label_t=label_t,
                label_offset=label_offset,
                label_side=label_side,
                label_color=label_color,
                label_size=label_size,
                label_bold=label_bold,
                fallback_color=color,
                name=f"{sp_name}_label",
                tags=tags,
            )

        if badge is not None:
            built_badges = _make_badge_specs(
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
            for bsp in built_badges:
                b_st = str(bsp.get("style", "round_square")).lower()
                b_is_circle = b_st == "circle"
                b_rx = float(bsp.get("rx", 9.5))
                b_ry = float(bsp.get("ry", 10.5))
                b_cr = 280 if b_st in ("round_square", "round_rect", "square_round") else (420 if b_st == "pill" else 0)
                self.box(
                    at=(float(bsp["x"]), float(bsp["y"])),
                    width=2.0 * b_rx,
                    height=2.0 * b_ry,
                    shape="oval" if b_is_circle else "rect",
                    fill=str(bsp.get("fill", "#111827")),
                    border=bsp.get("border"),
                    line_width=1.0 if bsp.get("border") else 0.0,
                    rounded=b_cr > 0,
                    corner_radius=b_cr,
                    layer="foreground",
                    label=str(bsp.get("text", "")),
                    label_pos="center",
                    label_color=str(bsp.get("color", "#FFFFFF")),
                    label_size=float(bsp.get("size", 11.0)),
                    label_bold=bool(bsp.get("bold", False)),
                    name=str(bsp["name"]) if bsp.get("name") else f"{sp_name}_badge",
                    semantic_role="cycle_badge",
                    tags=tags,
                )
        return h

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
        strict_tangent: bool = True,
        max_bulge: float = 0.38,
        arm_len: Optional[float] = None,
        side: str = "outside",
        style: str = "full",
        arrowhead: Optional[str] = None,
        dashed: bool = False,
        color: Optional[str] = None,
        line_width: Optional[float] = None,
        head_size: Optional[int] = None,
        head_width: Optional[int] = None,
        head_center_size: Optional[int] = None,
        curve_mode: str = "auto",
        tangent_scale: float = 0.42,
        pad: float = 8.0,
        label: Optional[str] = None,
        label_t: float = 0.5,
        label_offset: float = 12.0,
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
        """Create a 0.00 pt coincident, G1 tangent-continuous circular branch exiting or entering an arc or straight arrow.

        Solves the exact tangent-matched circle (`h = (L / 2) * tan(|alpha| / 2)`) so the branch peels off
        or merges with 0.00 deg kink against the parent tangent vector at `arc.point(t)`.
        """
        arc_h = self.resolve(arc)
        if not isinstance(arc_h, ItemHandle) or not isinstance(arc_h._item, (_CurvedArrowItem, _SplineArrowItem, _ArrowItem)):
            raise TypeError(f"Canvas.branch_at expects an arc_arrow, spline_arrow, or arrow handle, got {arc!r}.")
        parent_it = arc_h._item
        p_junc = parent_it.point(float(t))
        tx, ty = parent_it.tangent(float(t))
        nx, ny = parent_it.normal(float(t))
        if str(side or "outside").strip().lower() in ("inside", "in", "below", "bottom"):
            nx, ny = -nx, -ny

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
        eff_hw = int(head_width if head_width is not None else getattr(parent_it, "head_width", 300))
        eff_hcs = int(head_center_size if head_center_size is not None else getattr(parent_it, "head_center_size", 750))
        eff_arm = float(arm_len if arm_len is not None else self.metrics.pt(1.95))
        cmode_l = str(curve_mode or "auto").strip().lower()

        if is_exit:
            if self._is_existing_endpoint(eff_to):
                # Aim from the tangent-evolved control point so curved exits land on the facing side
                # of a whole compound rather than diving down onto its top edge from above.
                raw_t = self._resolve_arc_endpoint(eff_to, p_junc, 0.0)
                dx0, dy0 = raw_t[0] - p_junc[0], raw_t[1] - p_junc[1]
                L0 = math.hypot(dx0, dy0)
                etx, ety = (tx, ty) if (tx * dx0 + ty * dy0) >= -0.15 * max(L0, 1e-4) else (-tx, -ty)
                k_app = max(0.25, min(0.55, float(tangent_scale))) * L0
                app_ref = (p_junc[0] + etx * k_app, p_junc[1] + ety * k_app) if L0 > 4.0 else p_junc
                target_xy = self._resolve_arc_endpoint(eff_to, app_ref, pad)
            else:
                # Auto-dock unplaced label/Mol at golden 41 deg peel-off point outside the arc
                target_xy = (
                    p_junc[0] + 0.80 * eff_arm * tx + 0.72 * eff_arm * nx,
                    p_junc[1] + 0.80 * eff_arm * ty + 0.72 * eff_arm * ny,
                )
                self._place_outer_species_at_tip(
                    eff_to,
                    target_xy,
                    (0.55 * tx + 0.84 * nx, 0.55 * ty + 0.84 * ny),
                    pad=pad,
                    color=eff_col,
                    tags=tags,
                )
            dx, dy = target_xy[0] - p_junc[0], target_xy[1] - p_junc[1]
            L = math.hypot(dx, dy)
            ux, uy = (dx / L, dy / L) if L > 1e-6 else (tx, ty)
            dot_exit = tx * ux + ty * uy
            # Signed angle from parent tangent T to chord u (y-down: >0 means CW)
            alpha = math.atan2(tx * uy - ty * ux, dot_exit)
            eff_cw = (alpha >= 0.0) if cw is None else bool(cw)
            user_shape_exit = (sagitta is not None or bulge is not None)
            eff_sag = sagitta
            eff_bulge = bulge
            if eff_bulge is not None and float(eff_bulge) < 0.0 and cw is None:
                eff_cw = not eff_cw
                eff_bulge = abs(float(eff_bulge))
            if not user_shape_exit:
                a_abs = abs(alpha)
                if a_abs < math.radians(3.0):
                    eff_sag = 0.0
                elif not strict_tangent:
                    eff_sag = min(0.20 * L, float(max_bulge) * L)
                else:
                    eff_sag = min(0.5 * L * math.tan(0.5 * min(a_abs, math.radians(102.0))), float(max_bulge) * L)
            eff_ah = arrowhead if arrowhead is not None else "Full"
            use_bezier_exit = (
                cmode_l in ("bezier", "cubic", "spline", "smooth")
                or (
                    cmode_l == "auto"
                    and strict_tangent
                    and not user_shape_exit
                    and (abs(alpha) > math.radians(52.0) or dot_exit < -0.15)
                )
            )
            if use_bezier_exit:
                # Choose the tangent sign along the parent arc that aligns with the exit chord
                # so reverse-flow junctions (e.g. exiting downward from an upward arc) stay 0.00 deg tangent without folding back.
                exit_tan = (tx, ty) if dot_exit >= -0.15 else (-tx, -ty)
                return self.spline_arrow(
                    [p_junc, target_xy],
                    start_tangent=exit_tan,
                    tangent_scale=tangent_scale,
                    style=style,
                    arrowhead=eff_ah,
                    dashed=dashed,
                    color=eff_col,
                    line_width=eff_lw,
                    head_size=eff_hs,
                    head_width=eff_hw,
                    head_center_size=eff_hcs,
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
            return self.arc_arrow(
                p_junc,
                target_xy,
                sagitta=eff_sag,
                bulge=eff_bulge,
                cw=eff_cw,
                style=style,
                arrowhead=eff_ah,
                dashed=dashed,
                color=eff_col,
                line_width=eff_lw,
                head_size=eff_hs,
                head_width=eff_hw,
                head_center_size=eff_hcs,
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

        if self._is_existing_endpoint(eff_from):
            raw_s = self._resolve_arc_endpoint(eff_from, p_junc, 0.0)
            dx0, dy0 = p_junc[0] - raw_s[0], p_junc[1] - raw_s[1]
            L0 = math.hypot(dx0, dy0)
            ntx, nty = (tx, ty) if (tx * dx0 + ty * dy0) >= -0.15 * max(L0, 1e-4) else (-tx, -ty)
            k_app = max(0.25, min(0.55, float(tangent_scale))) * L0
            dep_ref = (p_junc[0] - ntx * k_app, p_junc[1] - nty * k_app) if L0 > 4.0 else p_junc
            start_xy = self._resolve_arc_endpoint(eff_from, dep_ref, pad)
        else:
            start_xy = (
                p_junc[0] - 0.80 * eff_arm * tx + 0.72 * eff_arm * nx,
                p_junc[1] - 0.80 * eff_arm * ty + 0.72 * eff_arm * ny,
            )
            self._place_outer_species_at_tip(
                eff_from,
                start_xy,
                (-0.55 * tx + 0.84 * nx, -0.55 * ty + 0.84 * ny),
                pad=pad,
                color=eff_col,
                tags=tags,
            )
        dx, dy = p_junc[0] - start_xy[0], p_junc[1] - start_xy[1]
        L = math.hypot(dx, dy)
        ux, uy = (dx / L, dy / L) if L > 1e-6 else (tx, ty)
        dot_enter = ux * tx + uy * ty
        # Signed angle from chord u to target end-tangent T (y-down: >0 means CW)
        beta = math.atan2(ux * ty - uy * tx, dot_enter)
        eff_cw = (beta >= 0.0) if cw is None else bool(cw)
        user_shape_enter = (sagitta is not None or bulge is not None)
        eff_sag = sagitta
        eff_bulge = bulge
        if not user_shape_enter:
            b_abs = abs(beta)
            if b_abs < math.radians(3.0):
                eff_sag = 0.0
            elif not strict_tangent:
                eff_sag = min(0.20 * L, float(max_bulge) * L)
            else:
                eff_sag = min(0.5 * L * math.tan(0.5 * min(b_abs, math.radians(102.0))), float(max_bulge) * L)
        eff_ah = arrowhead if arrowhead is not None else "None"
        use_bezier_enter = (
            cmode_l in ("bezier", "cubic", "spline", "smooth")
            or (
                cmode_l == "auto"
                and strict_tangent
                and not user_shape_enter
                and (abs(beta) > math.radians(52.0) or dot_enter < -0.15)
            )
        )
        if use_bezier_enter:
            enter_tan = (tx, ty) if dot_enter >= -0.15 else (-tx, -ty)
            return self.spline_arrow(
                [start_xy, p_junc],
                end_tangent=enter_tan,
                tangent_scale=tangent_scale,
                style=style,
                arrowhead=eff_ah,
                dashed=dashed,
                color=eff_col,
                line_width=eff_lw,
                head_size=eff_hs,
                head_width=eff_hw,
                head_center_size=eff_hcs,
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
        return self.arc_arrow(
            start_xy,
            p_junc,
            sagitta=eff_sag,
            bulge=eff_bulge,
            cw=eff_cw,
            style=style,
            arrowhead=eff_ah,
            dashed=dashed,
            color=eff_col,
            line_width=eff_lw,
            head_size=eff_hs,
            head_width=eff_hw,
            head_center_size=eff_hcs,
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

    def reaction_junction(
        self,
        inputs: Sequence[Any],
        outputs: Sequence[Any],
        *,
        hub: Any = None,
        flow_dir: Optional[Union[str, float, Tuple[float, float]]] = None,
        hub_ratio: float = 0.46,
        stem_len: float = 0.0,
        end_style: str = "fan",
        tangent_scale: Optional[float] = None,
        tension: float = 0.5,
        color: str = "#000000",
        line_width: Optional[float] = None,
        head_size: int = 780,
        head_width: int = 240,
        head_center_size: int = 560,
        pad: float = 7.0,
        in_arrowhead: str = "None",
        out_arrowhead: str = "Full",
        dashed: bool = False,
        name: Optional[str] = None,
        semantic_role: Optional[str] = "reaction_junction",
        tags: Optional[Sequence[str]] = None,
    ) -> Dict[str, Any]:
        """Build a zero-crossing, G1 tangent-continuous N-in -> M-out reaction merge/fork junction.

        Covers convergent merges (N-in -> 1-out), divergent forks (1-in -> M-out), and
        dual-substrate competitive pathways (N-in -> M-out) with a single shared tangent vector
        at the merge/split hub so every incoming and outgoing curve flows smoothly without kinks,
        loops, or scissor crossings. Every generated arm is a first-class `_SplineArrowItem`.
        """
        if not inputs or not outputs:
            raise ValueError("Canvas.reaction_junction requires at least 1 input and 1 output.")
        bl = max(8.0, float(self.bond_length or 25.2))
        eff_lw = float(line_width if line_width is not None else float(self.line_width or 1.15))
        jname = str(name or f"junction_{len(self._items) + 1}")
        base_tags = list(tags or ())

        def _parse_dir(fd: Any) -> Optional[Tuple[float, float]]:
            if fd is None:
                return None
            if isinstance(fd, (int, float)):
                rad = math.radians(float(fd))
                return (math.cos(rad), math.sin(rad))
            if isinstance(fd, (list, tuple)) and len(fd) >= 2:
                vx, vy = float(fd[0]), float(fd[1])
                vl = math.hypot(vx, vy)
                if vl > 1e-6:
                    return (vx / vl, vy / vl)
                return None
            s = str(fd).strip().lower()
            lut = {
                "right": (1.0, 0.0), "e": (1.0, 0.0),
                "left": (-1.0, 0.0), "w": (-1.0, 0.0),
                "down": (0.0, 1.0), "s": (0.0, 1.0),
                "up": (0.0, -1.0), "n": (0.0, -1.0),
                "se": (0.70710678, 0.70710678), "down_right": (0.70710678, 0.70710678),
                "sw": (-0.70710678, 0.70710678), "down_left": (-0.70710678, 0.70710678),
                "ne": (0.70710678, -0.70710678), "up_right": (0.70710678, -0.70710678),
                "nw": (-0.70710678, -0.70710678), "up_left": (-0.70710678, -0.70710678),
            }
            return lut.get(s)

        def _resolve_raw_anchor(spec: Any, role_keys: Tuple[str, ...]) -> Tuple[Tuple[float, float], Optional[Tuple[float, float]], Any]:
            if isinstance(spec, dict):
                if spec.get("curve") is not None or spec.get("arc") is not None:
                    cname = spec.get("curve") if spec.get("curve") is not None else spec.get("arc")
                    ch = self.resolve(cname)
                    tv = float(spec.get("t", 0.5))
                    pt = ch.point(tv)
                    tn = ch.tangent(tv)
                    if spec.get("offset_bl") or spec.get("offset"):
                        off = float(spec.get("offset_bl", 0.0)) * bl + float(spec.get("offset", 0.0))
                        nx_c, ny_c = ch.normal(tv)
                        pt = (pt[0] + off * nx_c, pt[1] + off * ny_c)
                    if spec.get("reverse_tangent"):
                        tn = (-tn[0], -tn[1])
                    return pt, tn, None
                target = None
                for k in role_keys:
                    if spec.get(k) is not None:
                        target = spec[k]
                        break
                if target is None:
                    raise ValueError(f"reaction_junction arm spec missing endpoint key ({role_keys}): {spec!r}")
                if isinstance(target, (list, tuple)) and len(target) == 2 and all(isinstance(v, (int, float)) for v in target):
                    pt = (float(target[0]), float(target[1]))
                    dx_w = float(spec.get("dx_bl", 0.0)) * bl + float(spec.get("dx", 0.0))
                    dy_w = float(spec.get("dy_bl", 0.0)) * bl + float(spec.get("dy", 0.0))
                    return (pt[0] + dx_w, pt[1] + dy_w), None, None
                if spec.get("side") is not None or spec.get("dx_bl") or spec.get("dy_bl") or spec.get("dx") or spec.get("dy"):
                    ref_h = self.resolve(target)
                    bx0, by0, bx1, by1 = ref_h.bbox
                    rcx, rcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
                    side_k = str(spec.get("side") or "").strip().lower()
                    off_pt = float(spec.get("offset_bl", 0.0)) * bl + float(spec.get("offset", 0.0))
                    if side_k and spec.get("offset_bl") is None and spec.get("offset") is None:
                        off_pt = float(spec["pad_bl"]) * bl if spec.get("pad_bl") is not None else float(spec.get("pad", pad))
                    dx_w = float(spec.get("dx_bl", 0.0)) * bl + float(spec.get("dx", 0.0))
                    dy_w = float(spec.get("dy_bl", 0.0)) * bl + float(spec.get("dy", 0.0))
                    if side_k in ("right", "e"):
                        return (bx1 + off_pt + dx_w, rcy + dy_w), None, None
                    if side_k in ("left", "w"):
                        return (bx0 - off_pt + dx_w, rcy + dy_w), None, None
                    if side_k in ("top", "above", "up", "n"):
                        return (rcx + dx_w, by0 - off_pt + dy_w), None, None
                    if side_k in ("bottom", "below", "down", "s"):
                        return (rcx + dx_w, by1 + off_pt + dy_w), None, None
                    return (rcx + dx_w, rcy + dy_w), None, None
                return self._resolve_anchor_xy(target), None, target
            if isinstance(spec, (list, tuple)) and len(spec) == 2 and all(isinstance(v, (int, float)) for v in spec):
                return (float(spec[0]), float(spec[1])), None, None
            return self._resolve_anchor_xy(spec), None, spec

        in_parsed = [_resolve_raw_anchor(sp, ("from", "src", "item", "target")) for sp in inputs]
        out_parsed = [_resolve_raw_anchor(sp, ("to", "dst", "item", "target")) for sp in outputs]
        c_in = (
            sum(p[0] for p, _, _ in in_parsed) / len(in_parsed),
            sum(p[1] for p, _, _ in in_parsed) / len(in_parsed),
        )
        c_out = (
            sum(p[0] for p, _, _ in out_parsed) / len(out_parsed),
            sum(p[1] for p, _, _ in out_parsed) / len(out_parsed),
        )

        # Compute cleared net-gap frontiers along the primary flow axis (extremal frontiers, never averaging wide & narrow mols)
        parsed_fd = _parse_dir(flow_dir)
        vx0, vy0 = c_out[0] - c_in[0], c_out[1] - c_in[1]
        vl0 = math.hypot(vx0, vy0)
        f0x, f0y = parsed_fd if parsed_fd is not None else ((vx0 / vl0, vy0 / vl0) if vl0 > 1e-4 else (1.0, 0.0))
        n0x, n0y = -f0y, f0x

        in_edges: List[Tuple[float, float]] = []
        for sp, (rp, _, ep_o) in zip(inputs, in_parsed):
            sp_d = sp if isinstance(sp, dict) else {}
            ep_pad = float(sp_d["pad_bl"]) * bl if sp_d.get("pad_bl") is not None else float(sp_d.get("pad", pad))
            in_edges.append(self._resolve_arc_endpoint(ep_o, (rp[0] + f0x * 500.0, rp[1] + f0y * 500.0), ep_pad) if ep_o is not None else rp)
        out_edges: List[Tuple[float, float]] = []
        for sp, (rp, _, ep_o) in zip(outputs, out_parsed):
            sp_d = sp if isinstance(sp, dict) else {}
            ep_pad = float(sp_d["pad_bl"]) * bl if sp_d.get("pad_bl") is not None else float(sp_d.get("pad", pad))
            out_edges.append(self._resolve_arc_endpoint(ep_o, (rp[0] - f0x * 500.0, rp[1] - f0y * 500.0), ep_pad) if ep_o is not None else rp)

        proj_in_max = max(p[0] * f0x + p[1] * f0y for p in in_edges)
        proj_out_min = min(p[0] * f0x + p[1] * f0y for p in out_edges)
        lat_in = sum(p[0] * n0x + p[1] * n0y for p in in_edges) / len(in_edges)
        lat_out = sum(p[0] * n0x + p[1] * n0y for p in out_edges) / len(out_edges)
        e_in = (proj_in_max * f0x + lat_in * n0x, proj_in_max * f0y + lat_in * n0y)
        e_out = (proj_out_min * f0x + lat_out * n0x, proj_out_min * f0y + lat_out * n0y)
        net_span = max(0.0, proj_out_min - proj_in_max)

        hub_curve_tan: Optional[Tuple[float, float]] = None
        auto_hub = hub is None
        if auto_hub:
            if len(in_parsed) == 1 and in_parsed[0][1] is not None and float(stem_len) <= 0.5:
                hub_pt = in_parsed[0][0]
                hub_curve_tan = in_parsed[0][1]
            else:
                hr = max(0.12, min(0.88, float(hub_ratio)))
                if net_span >= 8.0:
                    hub_pt = (e_in[0] + hr * (e_out[0] - e_in[0]), e_in[1] + hr * (e_out[1] - e_in[1]))
                else:
                    hub_pt = (c_in[0] + hr * (c_out[0] - c_in[0]), c_in[1] + hr * (c_out[1] - c_in[1]))
        else:
            hub_pt, hub_curve_tan, _ = _resolve_raw_anchor(hub, ("item", "at", "target", "from", "to"))

        if parsed_fd is not None:
            fx, fy = parsed_fd
        elif hub_curve_tan is not None:
            vx, vy = e_out[0] - e_in[0], e_out[1] - e_in[1]
            fx, fy = hub_curve_tan if (hub_curve_tan[0] * vx + hub_curve_tan[1] * vy) >= -1e-4 else (-hub_curve_tan[0], -hub_curve_tan[1])
        else:
            fx, fy = f0x, f0y

        s_len = max(0.0, float(stem_len))
        if auto_hub and s_len > 0.5 and net_span > 12.0:
            hr = max(0.12, min(0.88, float(hub_ratio)))
            s_len = min(s_len, 0.42 * max(8.0, net_span * (1.0 - hr)))
        split_pt = (hub_pt[0] + fx * s_len, hub_pt[1] + fy * s_len) if s_len > 0.5 else hub_pt
        est_l = str(end_style or "fan").strip().lower()
        is_parallel_ends = est_l in ("parallel", "s", "s_curve", "tree", "horizontal", "aligned")

        def _parallel_face_point(ep_obj: Any, entering: bool, eff_pad: float) -> Tuple[float, float]:
            rh = self.resolve(ep_obj)
            bx0, by0, bx1, by1 = rh.bbox
            rcx, rcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
            # Use true silhouette ray along flow_dir from outside the bbox so diagonal molecules never leave air gaps
            sign_ray = -1.0 if entering else 1.0
            far = max(bx1 - bx0, by1 - by0, 40.0) + eff_pad + 20.0
            raw_it = getattr(rh, "_item", None)
            if isinstance(raw_it, (_MolItem, _SphereItem)):
                ox_r = rcx + sign_ray * fx * far
                oy_r = rcy + sign_ray * fy * far
                return self._resolve_arc_endpoint(ep_obj, (ox_r, oy_r), eff_pad)
            if abs(fx) >= abs(fy):
                if (fx >= 0.0 and entering) or (fx < 0.0 and not entering):
                    return (bx0 - eff_pad, rcy)
                return (bx1 + eff_pad, rcy)
            if (fy >= 0.0 and entering) or (fy < 0.0 and not entering):
                return (rcx, by0 - eff_pad)
            return (rcx, by1 + eff_pad)

        def _auto_ts(p_a: Tuple[float, float], p_b: Tuple[float, float], override_ts: Optional[float]) -> float:
            if override_ts is not None:
                return float(override_ts)
            if tangent_scale is not None:
                return float(tangent_scale)
            dx_a, dy_a = p_b[0] - p_a[0], p_b[1] - p_a[1]
            la = max(1e-4, math.hypot(dx_a, dy_a))
            cos_th = max(-1.0, min(1.0, (dx_a * fx + dy_a * fy) / la))
            th = math.acos(cos_th)
            return min(0.50, max(0.32, 0.34 + 0.16 * (th / (0.5 * math.pi))))

        def _resolve_via_list(spec: Any) -> List[Any]:
            if not isinstance(spec, dict):
                return []
            raw_v = spec.get("via") or spec.get("waypoints") or []
            out_v: List[Any] = []
            for vp in raw_v:
                if isinstance(vp, (list, tuple)) and len(vp) == 2 and all(isinstance(x, (int, float)) for x in vp):
                    out_v.append((float(vp[0]), float(vp[1])))
                else:
                    out_v.append(vp)
            return out_v

        in_handles: List[ItemHandle] = []
        pending_labels: List[Tuple[ItemHandle, Dict[str, Any], str, List[str]]] = []
        for idx, (sp, (raw_pt, raw_tan, ep_obj)) in enumerate(zip(inputs, in_parsed), start=1):
            sp_d = sp if isinstance(sp, dict) else {}
            via_pts = _resolve_via_list(sp_d)
            if math.hypot(raw_pt[0] - hub_pt[0], raw_pt[1] - hub_pt[1]) < 1.0 and not via_pts:
                continue
            eff_pad = float(sp_d["pad_bl"]) * bl if sp_d.get("pad_bl") is not None else float(sp_d.get("pad", pad))
            first_ref = via_pts[0] if (via_pts and isinstance(via_pts[0], tuple)) else hub_pt
            p_start = (
                (_parallel_face_point(ep_obj, entering=False, eff_pad=eff_pad) if is_parallel_ends else self._resolve_arc_endpoint(ep_obj, first_ref, eff_pad))
                if ep_obj is not None
                else raw_pt
            )
            arm_ts = _auto_ts(p_start, hub_pt, float(sp_d["tangent_scale"]) if sp_d.get("tangent_scale") is not None else None)
            arm_st = _parse_dir(sp_d.get("start_tangent")) or raw_tan or ((fx, fy) if is_parallel_ends else None)
            arm_name = str(sp_d.get("name") or f"{jname}_in_{idx}")
            arm_tags = list(base_tags) + [f"junction:{jname}:in"]
            arm_col = str(sp_d.get("color", color))
            h_in = self.spline_arrow(
                [p_start, *via_pts, hub_pt],
                start_tangent=arm_st,
                end_tangent=(fx, fy),
                match_start_tangent=bool(sp_d.get("match_start_tangent", True)),
                match_end_tangent=True,
                tangent_scale=arm_ts,
                tension=float(sp_d.get("tension", tension)),
                arrowhead=str(sp_d.get("arrowhead", in_arrowhead)),
                dashed=bool(sp_d.get("dashed", dashed)),
                color=arm_col,
                line_width=float(sp_d.get("line_width", eff_lw)),
                head_size=int(sp_d.get("head_size", head_size)),
                head_width=int(sp_d.get("head_width", head_width)),
                head_center_size=int(sp_d.get("head_center_size", head_center_size)),
                pad=0.0,
                badge=sp_d.get("badge"),
                badge_t=float(sp_d.get("badge_t", 0.5)),
                badge_style=str(sp_d.get("badge_style", "round_square")),
                badge_fill=str(sp_d.get("badge_fill", "#111827")),
                badge_color=str(sp_d.get("badge_color", "#FFFFFF")),
                badge_border=sp_d.get("badge_border"),
                badge_size=float(sp_d.get("badge_size", 11.0)),
                name=arm_name,
                semantic_role=f"{semantic_role}_in",
                tags=arm_tags,
            )
            in_handles.append(h_in)
            if sp_d.get("label"):
                pending_labels.append((h_in, sp_d, arm_col, arm_tags))

        stem_handle: Optional[ItemHandle] = None
        if s_len > 0.5:
            stem_handle = self.spline_arrow(
                [hub_pt, split_pt],
                start_tangent=(fx, fy),
                end_tangent=(fx, fy),
                arrowhead="None",
                dashed=bool(dashed),
                color=color,
                line_width=eff_lw,
                pad=0.0,
                name=f"{jname}_stem",
                semantic_role=f"{semantic_role}_stem",
                tags=list(base_tags) + [f"junction:{jname}:stem"],
            )

        out_handles: List[ItemHandle] = []
        for idx, (sp, (raw_pt, raw_tan, ep_obj)) in enumerate(zip(outputs, out_parsed), start=1):
            sp_d = sp if isinstance(sp, dict) else {}
            via_pts = _resolve_via_list(sp_d)
            eff_pad = float(sp_d["pad_bl"]) * bl if sp_d.get("pad_bl") is not None else float(sp_d.get("pad", pad))
            prev_ref = split_pt
            if via_pts:
                last_v = via_pts[-1]
                if isinstance(last_v, tuple):
                    prev_ref = last_v
                elif isinstance(last_v, dict) and last_v.get("item") is not None:
                    prev_ref = _resolve_raw_anchor(last_v, ("item",))[0]
                else:
                    prev_ref = self._resolve_anchor_xy(last_v)
            p_end = (
                (_parallel_face_point(ep_obj, entering=True, eff_pad=eff_pad) if (is_parallel_ends and not via_pts) else self._resolve_arc_endpoint(ep_obj, prev_ref, eff_pad))
                if ep_obj is not None
                else raw_pt
            )
            arm_ts = _auto_ts(split_pt, p_end, float(sp_d["tangent_scale"]) if sp_d.get("tangent_scale") is not None else None)
            arm_et = _parse_dir(sp_d.get("end_tangent")) or raw_tan or ((fx, fy) if is_parallel_ends else None)
            arm_name = str(sp_d.get("name") or f"{jname}_out_{idx}")
            arm_tags = list(base_tags) + [f"junction:{jname}:out"]
            arm_col = str(sp_d.get("color", color))
            h_out = self.spline_arrow(
                [split_pt, *via_pts, p_end],
                start_tangent=(fx, fy),
                end_tangent=arm_et,
                match_start_tangent=True,
                match_end_tangent=bool(sp_d.get("match_end_tangent", True)),
                tangent_scale=arm_ts,
                tension=float(sp_d.get("tension", tension)),
                arrowhead=str(sp_d.get("arrowhead", out_arrowhead)),
                dashed=bool(sp_d.get("dashed", dashed)),
                color=arm_col,
                line_width=float(sp_d.get("line_width", eff_lw)),
                head_size=int(sp_d.get("head_size", head_size)),
                head_width=int(sp_d.get("head_width", head_width)),
                head_center_size=int(sp_d.get("head_center_size", head_center_size)),
                pad=0.0,
                badge=sp_d.get("badge"),
                badge_t=float(sp_d.get("badge_t", 0.5)),
                badge_style=str(sp_d.get("badge_style", "round_square")),
                badge_fill=str(sp_d.get("badge_fill", "#111827")),
                badge_color=str(sp_d.get("badge_color", "#FFFFFF")),
                badge_border=sp_d.get("badge_border"),
                badge_size=float(sp_d.get("badge_size", 11.0)),
                name=arm_name,
                semantic_role=f"{semantic_role}_out",
                tags=arm_tags,
            )
            out_handles.append(h_out)
            if sp_d.get("label"):
                pending_labels.append((h_out, sp_d, arm_col, arm_tags))

        # Place labels AFTER all arms exist on canvas so unified real-geometry clearance sees every sibling curve
        for h_arm, sp_d, arm_col, arm_tags in pending_labels:
            self._place_clear_curve_label(
                h_arm._item,
                str(sp_d["label"]),
                label_t=float(sp_d.get("label_t", 0.5)),
                label_offset=float(sp_d.get("label_offset", 12.0)),
                label_side=str(sp_d.get("label_side", "outside")),
                label_color=sp_d.get("label_color"),
                label_size=float(sp_d["label_size"]) if sp_d.get("label_size") is not None else None,
                label_bold=bool(sp_d.get("label_bold", False)),
                fallback_color=arm_col,
                name=f"{h_arm.name}_label",
                tags=arm_tags,
            )

        return {
            "name": jname,
            "hub": [round(hub_pt[0], 3), round(hub_pt[1], 3)],
            "split": [round(split_pt[0], 3), round(split_pt[1], 3)],
            "flow_dir": [round(fx, 4), round(fy, 4)],
            "inputs": [h.name for h in in_handles],
            "stem": stem_handle.name if stem_handle is not None else None,
            "outputs": [h.name for h in out_handles],
        }

    def couple_arc(
        self,
        parent: Union[ItemHandle, str],
        t: float = 0.5,
        *,
        src: Optional[Any] = None,
        dst: Optional[Any] = None,
        radius: Optional[float] = None,
        sweep_deg: float = 112.0,
        side: str = "outside",
        color: Optional[str] = None,
        line_width: Optional[float] = None,
        head_size: Optional[int] = None,
        dashed: bool = False,
        label: Optional[str] = None,
        badge: Optional[Union[str, Dict[str, Any]]] = None,
        pad: float = 7.5,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> GroupHandle:
        """Draw a publication-grade back-to-back tangent-kissing `) (` coupling arc at `parent.point(t)`.

        Guarantees 0.00 pt gap, 0.00 deg tangent alignment, and zero crossing through the parent cycle:
        the coupling circle center lies strictly on the outward normal `C_c = P + R_c * N`, sweeping in the
        opposite sense so flow aligns seamlessly with the parent tangent at `P`.
        """
        par_h = self.resolve(parent)
        if not isinstance(par_h, ItemHandle) or not isinstance(par_h._item, (_CurvedArrowItem, _ArrowItem)):
            raise TypeError(f"Canvas.couple_arc expects an arc_arrow or arrow handle, got {parent!r}.")
        par_it = par_h._item
        px, py = par_it.point(float(t))
        tx, ty = par_it.tangent(float(t))
        nx, ny = par_it.normal(float(t))
        if str(side or "outside").strip().lower() in ("inside", "in", "below", "bottom"):
            nx, ny = -nx, -ny

        if radius is not None:
            Rc = max(self.metrics.pt(1.1), float(radius))
        elif isinstance(par_it, _CurvedArrowItem):
            Rc = max(self.metrics.pt(1.5), min(self.metrics.pt(2.6), 0.68 * float(par_it.radius)))
        else:
            Rc = self.metrics.pt(1.9)

        # Center on outward normal -> exact external tangency at P
        ccx = px + Rc * nx
        ccy = py + Rc * ny
        # Angle of P from coupling circle center C_c is opposite to N
        ang_p = math.atan2(py - ccy, px - ccx)
        # Unit CCW/CW tangent at P on coupling circle:
        # Increasing angle (+dtheta) has tangent (-sin(ang_p), cos(ang_p)) = (ny, -nx)
        t_pos_dot = (-math.sin(ang_p)) * tx + math.cos(ang_p) * ty
        # If increasing angle aligns with parent tangent T, coupling arc sweeps CW (+dtheta in y-down)
        couple_cw = t_pos_dot >= 0.0
        half_rad = math.radians(max(24.0, min(80.0, 0.5 * float(sweep_deg))))
        sgn = 1.0 if couple_cw else -1.0
        a_start = ang_p - sgn * half_rad
        a_end = ang_p + sgn * half_rad

        q_in = (ccx + Rc * math.cos(a_start), ccy + Rc * math.sin(a_start))
        q_out = (ccx + Rc * math.cos(a_end), ccy + Rc * math.sin(a_end))
        sag_c = Rc * (1.0 - math.cos(half_rad))

        eff_col = color if color is not None else par_it.color
        eff_lw = float(line_width if line_width is not None else par_it.line_width)
        eff_hs = int(head_size if head_size is not None else par_it.head_size)

        arc_h = self.arc_arrow(
            q_in,
            q_out,
            sagitta=sag_c,
            cw=couple_cw,
            arrowhead="Full",
            dashed=dashed,
            color=eff_col,
            line_width=eff_lw,
            head_size=eff_hs,
            pad=0.0,
            label=label,
            label_t=0.5,
            label_offset=11.0,
            label_side="inside",
            badge=badge,
            badge_t=0.5,
            name=f"{name}_arc" if name else None,
            semantic_role="cycle_couple",
            tags=tags,
        )
        members: List[HandleLike] = [arc_h]

        if src is not None:
            if self._is_existing_endpoint(src):
                src_h = self.resolve(src)
                members.append(src_h)
            else:
                # Outward tip direction at q_in is backward tangent + slight outward radial
                tan_in_x = -sgn * (-math.sin(a_start))
                tan_in_y = -sgn * math.cos(a_start)
                rad_in_x, rad_in_y = math.cos(a_start), math.sin(a_start)
                src_h = self._place_outer_species_at_tip(
                    src,
                    q_in,
                    (0.72 * tan_in_x + 0.28 * rad_in_x, 0.72 * tan_in_y + 0.28 * rad_in_y),
                    pad=pad,
                    color=eff_col,
                    tags=tags,
                )
                members.append(src_h)

        if dst is not None:
            if self._is_existing_endpoint(dst):
                dst_h = self.resolve(dst)
                members.append(dst_h)
            else:
                tan_out_x = sgn * (-math.sin(a_end))
                tan_out_y = sgn * math.cos(a_end)
                rad_out_x, rad_out_y = math.cos(a_end), math.sin(a_end)
                dst_h = self._place_outer_species_at_tip(
                    dst,
                    q_out,
                    (0.75 * tan_out_x + 0.25 * rad_out_x, 0.75 * tan_out_y + 0.25 * rad_out_y),
                    pad=pad,
                    color=eff_col,
                    tags=tags,
                )
                members.append(dst_h)

        gh = self.group(members, name=name)
        gh.arc = arc_h  # type: ignore[attr-defined]
        gh.src_handle = src_h if src is not None else None  # type: ignore[attr-defined]
        gh.dst_handle = dst_h if dst is not None else None  # type: ignore[attr-defined]
        gh.in_pt = q_in  # type: ignore[attr-defined]
        gh.out_pt = q_out  # type: ignore[attr-defined]
        gh.kiss_pt = (px, py)  # type: ignore[attr-defined]
        if name:
            self._named[f"{name}.arc"] = arc_h
            if src is not None:
                self._named[f"{name}.src"] = src_h
            if dst is not None:
                self._named[f"{name}.dst"] = dst_h
        return gh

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
            sz = max(10.0, self._default_text_size() * 0.94)
            return self.text(
                s_val,
                at=(px, py + 0.34 * sz),
                just="Center",
                size=sz,
                bold=False,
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
            n_sz = float(spec["size"]) if spec.get("size") is not None else max(10.0, self._default_text_size() * 0.94)
            n_bold = bool(spec.get("bold", False))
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
                sp_h = self.sphere(
                    at=(px, py),
                    label=lbl or None,
                    radius=float(spec["radius"]) if spec.get("radius") is not None else None,
                    color=str(spec.get("fill") or spec.get("sphere_color") or "#E6D5F7"),
                    border=spec.get("border"),
                    line_width=float(spec.get("line_width", 0.0 if spec.get("flat") else 1.0)),
                    orbital_type=str(spec.get("orbital_type") or ("flat" if spec.get("flat") else "sShaded")),
                    label_color=str(spec.get("label_color", n_col)),
                    label_size=n_sz,
                    label_bold=n_bold,
                    name=str(n_name) if n_name else None,
                    semantic_role="cycle_node",
                    tags=tags,
                )
                # Native sphere-node ligands (e.g. N3—Fe^III*, S—(H)): anchored cleanly to sphere rim
                # while returning the sphere itself as the cycle node so cycle arcs stay strictly concentric!
                lig_specs = spec.get("ligands") or ()
                if isinstance(lig_specs, dict):
                    lig_specs = [lig_specs]
                bl_l = max(8.0, float(self.bond_length or 25.2))
                r_sp_n = float(sp_h._item.radius)
                dir_vec_map = {
                    "left": (-1.0, 0.0), "w": (-1.0, 0.0),
                    "right": (1.0, 0.0), "e": (1.0, 0.0),
                    "up": (0.0, -1.0), "top": (0.0, -1.0), "n": (0.0, -1.0),
                    "down": (0.0, 1.0), "bottom": (0.0, 1.0), "s": (0.0, 1.0),
                }
                for l_idx, lg in enumerate(lig_specs):
                    if not isinstance(lg, dict):
                        continue
                    d_raw = lg.get("dir", "left")
                    if isinstance(d_raw, (int, float)):
                        ang_l = math.radians(float(d_raw))
                        ux_l, uy_l = math.cos(ang_l), math.sin(ang_l)
                    else:
                        ux_l, uy_l = dir_vec_map.get(str(d_raw).strip().lower(), (-1.0, 0.0))
                    stem_pt = float(lg.get("bond_len_bl", 0.44)) * bl_l
                    b_col_l = normalize_hex_color(str(lg.get("bond_color") or "#000000"))
                    b_lw_l = float(lg.get("line_width", max(1.15, float(self.line_width or 1.25) * 0.85)))
                    x0_b = px + ux_l * (r_sp_n - 0.5)
                    y0_b = py + uy_l * (r_sp_n - 0.5)
                    x1_b = px + ux_l * (r_sp_n + stem_pt)
                    y1_b = py + uy_l * (r_sp_n + stem_pt)
                    lg_txt = str(lg.get("text") or lg.get("label") or "").strip()
                    lg_sz = float(lg.get("size") or lg.get("label_size") or max(10.0, n_sz * 0.92))
                    lg_col = normalize_hex_color(str(lg.get("color") or lg.get("label_color") or "#000000"))
                    lg_bold = bool(lg.get("bold", False))
                    b_item_l = _VectorDrawingItem(
                        lines=[{"x0": x0_b, "y0": y0_b, "x1": x1_b, "y1": y1_b, "color": b_col_l, "line_width": b_lw_l}],
                        name=f"{sp_h.name}_ligb_{l_idx + 1}",
                        semantic_role="cycle_node_ligand_bond",
                        tags=tags,
                    )
                    self._items.append(b_item_l)
                    self._register_handle(ItemHandle(b_item_l, self), b_item_l.name)
                    if lg.get("halo") or lg.get("sphere"):
                        r_h = float(lg.get("radius_bl", 0.42)) * bl_l
                        hx_l = x1_b + ux_l * r_h
                        hy_l = y1_b + uy_l * r_h
                        self.sphere(
                            at=(hx_l, hy_l),
                            label=lg_txt or None,
                            radius=r_h,
                            color=str(lg.get("fill") or "#DCE3FF"),
                            border=lg.get("border"),
                            line_width=float(lg.get("border_width", 1.0)),
                            flat=bool(lg.get("flat", True)),
                            label_color=lg_col,
                            label_size=lg_sz,
                            label_bold=lg_bold,
                            name=str(lg.get("name") or f"{sp_h.name}_lig_{l_idx + 1}"),
                            semantic_role="cycle_node_ligand",
                            tags=tags,
                        )
                    elif lg_txt:
                        just_l = "Right" if ux_l < -0.4 else ("Left" if ux_l > 0.4 else "Center")
                        gap_t = 2.4 if abs(ux_l) > 0.4 else (0.55 * lg_sz + 2.2)
                        tx_l = x1_b + ux_l * gap_t
                        has_sub_l = any(ch.isdigit() for ch in lg_txt) or ("_" in lg_txt)
                        v_off_l = (0.26 if has_sub_l else 0.33) * lg_sz
                        ty_l = y1_b + uy_l * gap_t + (v_off_l if abs(ux_l) > 0.4 else (0.34 * lg_sz if uy_l > 0 else 0.0))
                        t_lg_h = self.text(
                            lg_txt,
                            at=(tx_l, ty_l),
                            just=just_l,
                            size=lg_sz,
                            bold=lg_bold,
                            color=lg_col,
                            font=n_font,
                            name=str(lg.get("name") or f"{sp_h.name}_lig_{l_idx + 1}"),
                            semantic_role="cycle_node_ligand",
                            tags=tags,
                        )
                        lig_recs = getattr(sp_h._item, "_ligand_records", None)
                        if lig_recs is None:
                            lig_recs = []
                            setattr(sp_h._item, "_ligand_records", lig_recs)
                        lig_recs.append((ux_l, uy_l, t_lg_h.bbox))
                return sp_h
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
                    corner_radius=int(spec.get("corner_radius", 280)),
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
        title_color: str = "#334155",
        title_size: Optional[float] = None,
        title_bold: bool = False,
        bg_fill: Optional[str] = None,
        bg_opacity: float = 0.14,
        bg_border: Optional[str] = None,
        bg_dashed: bool = False,
        bg_scale: float = 0.90,
        color: str = "black",
        line_width: float = 1.05,
        head_size: int = 680,
        head_width: int = 300,
        head_center_size: int = 750,
        pad: float = 7.5,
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

            # Exact analytic concentric-circle arc geometry:
            # Every arc segment lies 100.00% on the exact parent circle (cx, cy, R) with angular clearance
            # computed directly along the circumference (never cutting along an inner chord!).
            ep_pad_s = float(st_cfg.get("pad_start", st_cfg.get("pad", pad)))
            ep_pad_e = float(st_cfg.get("pad_end", st_cfg.get("pad", pad)))
            has_explicit_curve = (st_cfg.get("sagitta") is not None) or (st_cfg.get("bulge") is not None)
            is_true_circle = abs(r_x - r_y) < 1e-3

            def _circle_clear_angle(node_h: HandleLike, base_ang_rad: float, dir_sgn: float, pad_pt: float, max_ang: float) -> float:
                raw_n = getattr(node_h, "_item", None)
                R_c = max(1.0, r_x)
                # 1) Base node clearance strictly along parent circle circumference
                if isinstance(raw_n, _SphereItem):
                    chord_req = float(raw_n.radius) + float(pad_pt)
                    d_ang = 2.0 * math.asin(min(0.92, max(0.0, chord_req / (2.0 * R_c))))
                else:
                    bx0, by0, bx1, by1 = node_h.bbox
                    ex0, ey0, ex1, ey1 = bx0 - pad_pt, by0 - pad_pt, bx1 + pad_pt, by1 + pad_pt

                    def _inside_ext(a_rad: float) -> bool:
                        px_c = cx + R_c * math.cos(a_rad)
                        py_c = cy + R_c * math.sin(a_rad)
                        return (ex0 <= px_c <= ex1) and (ey0 <= py_c <= ey1)

                    step_a = 0.015
                    a_hi = 0.0
                    while a_hi < max_ang and _inside_ext(base_ang_rad + dir_sgn * a_hi):
                        a_hi += step_a
                    a_lo = max(0.0, a_hi - step_a)
                    for _ in range(14):
                        a_md = 0.5 * (a_lo + a_hi)
                        if _inside_ext(base_ang_rad + dir_sgn * a_md):
                            a_lo = a_md
                        else:
                            a_hi = a_md
                    d_ang = a_hi

                # 2) Concentric ligand clearance (e.g. N3—FeIII): slide purely along the same circle circumference!
                lig_recs = getattr(raw_n, "_ligand_records", None) if raw_n is not None else None
                if lig_recs:
                    for _lux, _luy, lbb in lig_recs:
                        lx0, ly0, lx1, ly1 = lbb[0] - 4.5, lbb[1] - 4.5, lbb[2] + 4.5, lbb[3] + 4.5
                        scan_max = min(max_ang, max(d_ang + 0.85, 1.05))
                        last_hit: Optional[float] = None
                        for sk in range(1, 60):
                            a_test = (sk / 60.0) * scan_max
                            px_t = cx + R_c * math.cos(base_ang_rad + dir_sgn * a_test)
                            py_t = cy + R_c * math.sin(base_ang_rad + dir_sgn * a_test)
                            if (lx0 <= px_t <= lx1) and (ly0 <= py_t <= ly1):
                                last_hit = a_test
                        if last_hit is not None and last_hit + 0.035 > d_ang:
                            d_ang = min(max_ang, last_hit + 0.045)
                return min(max_ang, max(0.0, d_ang))

            if is_true_circle and not has_explicit_curve:
                R_c = max(1.0, r_x)
                dir_sgn = 1.0 if cw else -1.0
                a1_r = math.radians(a1)
                a2_r = math.radians(a2)
                sweep_tot_r = math.radians(sweep_d)
                max_trim = 0.44 * sweep_tot_r
                da_s = _circle_clear_angle(h_src, a1_r, dir_sgn, ep_pad_s, max_trim)
                da_e = _circle_clear_angle(h_dst, a2_r, -dir_sgn, ep_pad_e, max_trim)
                ang_s = a1_r + dir_sgn * da_s
                ang_e = a2_r - dir_sgn * da_e
                rem_sweep_r = sweep_tot_r - da_s - da_e
                if rem_sweep_r < math.radians(4.0):
                    continue
                p1 = (cx + R_c * math.cos(ang_s), cy + R_c * math.sin(ang_s))
                p2 = (cx + R_c * math.cos(ang_e), cy + R_c * math.sin(ang_e))
                cd_ang_c = -math.degrees(rem_sweep_r) if cw else math.degrees(rem_sweep_r)

                st_s = str(st_cfg.get("style", "full") or "full").strip().lower()
                ah_cfg = st_cfg.get("arrowhead")
                if ah_cfg is not None:
                    ah_l = str(ah_cfg).strip().lower()
                    htype_c = "None" if ah_l in ("", "none", "off", "false") else (
                        "HalfLeft" if ah_l in ("halfleft", "half_left", "fishhook_left") else (
                            "HalfRight" if ah_l in ("halfright", "half_right", "fishhook_right") else "Full"
                        )
                    )
                elif st_s in ("none", "plain", "no_head"):
                    htype_c = "None"
                elif st_s in ("fishhook", "half", "1e"):
                    htype_c = "HalfLeft" if cd_ang_c < 0.0 else "HalfRight"
                else:
                    htype_c = "Full"

                arc_nm = st_cfg.get("name") or (f"{name}_arc_{i + 1}" if name else None)
                item_id_c = self._alloc_item_id("arc_arrow", arc_nm)
                c_item = _CurvedArrowItem(
                    tail=p1,
                    head=p2,
                    center=(cx, cy),
                    radius=R_c,
                    angular_size=cd_ang_c,
                    head_type=htype_c,
                    tail_type=str(st_cfg.get("tail_head", "") or ""),
                    dashed=bool(st_cfg.get("dashed", False)) or ("dash" in st_s),
                    color=str(st_cfg.get("color", color)),
                    line_width=float(st_cfg.get("line_width", line_width)),
                    head_size=int(st_cfg.get("head_size", head_size)),
                    head_width=int(st_cfg.get("head_width", head_width)),
                    head_center_size=int(st_cfg.get("head_center_size", head_center_size)),
                    name=arc_nm,
                    item_id=item_id_c,
                    semantic_role="cycle_arc",
                    tags=tags,
                )
                named_bd_c: List[Dict[str, Any]] = []
                if st_cfg.get("badge") is not None:
                    built_b_c = _make_badge_specs(
                        st_cfg.get("badge"),
                        default_t=float(st_cfg.get("badge_t", 0.5)),
                        default_style=str(st_cfg.get("badge_style", "circle")),
                        default_fill=str(st_cfg.get("badge_fill", "#111827")),
                        default_color=str(st_cfg.get("badge_color", "#FFFFFF")),
                        default_border=st_cfg.get("badge_border"),
                        default_size=float(st_cfg.get("badge_size", 9.5)),
                        default_offset=float(st_cfg.get("badge_offset", 0.0)),
                        point_fn=c_item.point,
                        normal_fn=c_item.normal,
                    )
                    for bsp_c in built_b_c:
                        if bsp_c.get("name"):
                            named_bd_c.append(bsp_c)
                        else:
                            c_item.badges.append(bsp_c)
                if st_cfg.get("label") and str(st_cfg.get("label")).strip():
                    lt_c = float(st_cfg.get("label_t", 0.5))
                    lx_c, ly_c = c_item.offset_point(lt_c, dist=float(st_cfg.get("label_offset", 14.0)), side=str(st_cfg.get("label_side", "outside")))
                    lsz_c = float(st_cfg["label_size"]) if st_cfg.get("label_size") is not None else max(8.5, self._default_text_size() * 0.85)
                    lcol_c = normalize_hex_color(str(st_cfg.get("label_color") or st_cfg.get("color", color)))
                    c_item.labels.append(
                        _TextItem(
                            parse_workbench_text(str(st_cfg["label"]).strip(), default_color=lcol_c, default_size=lsz_c, default_bold=bool(st_cfg.get("label_bold", False)), auto_chem=True),
                            lx_c,
                            ly_c + 0.34 * lsz_c,
                            just="Center",
                            size=lsz_c,
                            semantic_role="arc_label",
                            tags=tags,
                        )
                    )
                self._items.append(c_item)
                arc_h = ItemHandle(c_item, self)
                self._register_handle(arc_h, arc_nm)
                for bsp_c in named_bd_c:
                    b_st = str(bsp_c.get("style", "round_square")).lower()
                    b_is_circle = b_st == "circle"
                    b_rx = float(bsp_c.get("rx", 9.5))
                    b_ry = float(bsp_c.get("ry", 10.5))
                    b_cr = 280 if b_st in ("round_square", "round_rect", "square_round") else (420 if b_st == "pill" else 0)
                    bd_h = self.box(
                        at=(float(bsp_c["x"]), float(bsp_c["y"])),
                        width=2.0 * b_rx,
                        height=2.0 * b_ry,
                        shape="oval" if b_is_circle else "rect",
                        fill=str(bsp_c.get("fill", "#111827")),
                        border=bsp_c.get("border"),
                        line_width=1.0 if bsp_c.get("border") else 0.0,
                        rounded=b_cr > 0,
                        corner_radius=b_cr,
                        layer="foreground",
                        label=str(bsp_c.get("text", "")),
                        label_pos="center",
                        label_color=str(bsp_c.get("color", "#FFFFFF")),
                        label_size=float(bsp_c.get("size", 11.0)),
                        label_bold=bool(bsp_c.get("bold", False)),
                        name=str(bsp_c["name"]),
                        semantic_role="cycle_badge",
                        tags=tags,
                    )
                    members.append(bd_h)
            else:
                p1 = self._resolve_arc_endpoint(h_src, p_mid, ep_pad_s)
                p2 = self._resolve_arc_endpoint(h_dst, p_mid, ep_pad_e)
                chord_dx, chord_dy = p2[0] - p1[0], p2[1] - p1[1]
                chord_L = math.hypot(chord_dx, chord_dy)
                if chord_L < 4.0:
                    continue
                mx_c, my_c = 0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1])
                if cw:
                    onx, ony = chord_dy / chord_L, -chord_dx / chord_L
                else:
                    onx, ony = -chord_dy / chord_L, chord_dx / chord_L
                proj_sag = (p_mid[0] - mx_c) * onx + (p_mid[1] - my_c) * ony
                eff_sag = float(st_cfg["sagitta"]) if st_cfg.get("sagitta") is not None else max(6.0, proj_sag)
                eff_bulge = float(st_cfg["bulge"]) if st_cfg.get("bulge") is not None else None
                if eff_bulge is not None:
                    eff_sag = None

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
                    head_width=int(st_cfg.get("head_width", head_width)),
                    head_center_size=int(st_cfg.get("head_center_size", head_center_size)),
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
                    name=st_cfg.get("name") or (f"{name}_arc_{i + 1}" if name else None),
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
            title_s = str(title).strip()
            tsz = float(title_size if title_size is not None else max(9.5, self._default_text_size() * 0.88))
            n_tlines = max(1, len(title_s.splitlines()))
            t_lh = tsz * 1.24
            y_t0 = cy - 0.5 * (n_tlines - 1) * t_lh + 0.34 * tsz
            h_t = self.text(
                title_s,
                at=(cx, y_t0),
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

        if m_k in ("figure8_badge", "figure8", "shared_badge", "interlocked"):
            # True continuous figure-8 dual catalytic cycle: left & right circles kiss tangentially at (cx, cy)
            # with uninterrupted sweeping arcs passing smoothly through the shared junction under a foreground badge!
            c_l = (cx - r_l, cy)
            c_r = (cx + r_r, cy)
            l_cfg = dict(left)
            r_cfg = dict(right)
            l_nodes = list(l_cfg.pop("nodes", []))
            r_nodes = list(r_cfg.pop("nodes", []))
            l_cfg.setdefault("center", c_l)
            l_cfg.setdefault("start_angle", -90.0)
            l_cfg.setdefault("cw", True)
            r_cfg.setdefault("center", c_r)
            r_cfg.setdefault("start_angle", -90.0)
            r_cfg.setdefault("cw", False)
            if font and "font" not in l_cfg:
                l_cfg["font"] = font
            if font and "font" not in r_cfg:
                r_cfg["font"] = font
            gh_l = self.cycle(l_nodes, tags=tags, **l_cfg)
            gh_r = self.cycle(r_nodes, tags=tags, **r_cfg)
            members.extend([gh_l, gh_r])
            if shared is not None:
                if isinstance(shared, str):
                    sh_spec: Any = {
                        "box": True,
                        "text": shared,
                        "fill": "#000000",
                        "border": None,
                        "line_width": 0.0,
                        "color": "#FFFFFF",
                        "label_color": "#FFFFFF",
                        "bold": True,
                        "width": 19.0,
                        "height": 22.0,
                        "rounded": True,
                        "name": f"{name or 'dual'}_shared",
                    }
                elif isinstance(shared, dict):
                    sh_spec = dict(shared)
                    sh_spec.setdefault("box", True)
                    sh_spec.setdefault("fill", "#000000")
                    sh_spec.setdefault("border", None)
                    sh_spec.setdefault("line_width", 0.0)
                    sh_spec.setdefault("color", "#FFFFFF")
                    sh_spec.setdefault("label_color", "#FFFFFF")
                    sh_spec.setdefault("bold", True)
                    sh_spec.setdefault("rounded", True)
                else:
                    sh_spec = shared
                shared_h = self._place_cycle_node(sh_spec, (cx, cy), default_color="#FFFFFF", font=font, tags=tags)
                members.append(shared_h)
                # Optional direct vertical feed bar entering the shared junction badge (e.g. TMS-N3 / H2O -> A)
                feed_cfg = sh_spec.get("feed") if isinstance(sh_spec, dict) else None
                if isinstance(feed_cfg, dict):
                    bl_f = max(8.0, float(self.bond_length or 25.2))
                    f_dir = str(feed_cfg.get("dir", "top")).strip().lower()
                    f_len = float(feed_cfg.get("length_bl", 3.6)) * bl_f
                    f_lw = float(feed_cfg.get("line_width", 2.4))
                    f_col = normalize_hex_color(str(feed_cfg.get("color") or "#000000"))
                    sy_sgn = -1.0 if f_dir in ("top", "up", "above", "n") else 1.0
                    y_edge = float(shared_h.top) if sy_sgn < 0 else float(shared_h.bottom)
                    y_far = y_edge + sy_sgn * f_len
                    f_line = self.divider(
                        orient="v",
                        x=cx,
                        y0=min(y_far, y_edge),
                        y1=max(y_far, y_edge),
                        color=f_col,
                        line_width=f_lw,
                        name=f"{shared_h.name}_feed_line",
                        tags=tags,
                    )
                    members.append(f_line)
                    f_lbl = str(feed_cfg.get("label") or feed_cfg.get("text") or "").strip()
                    if f_lbl:
                        fsz_f = float(feed_cfg.get("size") or max(11.0, self._default_text_size() * 0.96))
                        f_txt = self.text(
                            f_lbl,
                            above=f_line if sy_sgn < 0 else None,
                            below=f_line if sy_sgn > 0 else None,
                            gap=float(feed_cfg.get("label_gap", 7.0)),
                            size=fsz_f,
                            bold=bool(feed_cfg.get("bold", False)),
                            color=f_col,
                            font=font,
                            name=f"{shared_h.name}_feed_label",
                            tags=tags,
                        )
                        members.append(f_txt)
        elif m_k == "shared":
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
        meta: Optional[Dict[str, Any]] = None,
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
            meta=meta,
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

    def _resolve_site_pair(self, ref: Any) -> Optional[Tuple[Mol, str]]:
        """Detect semantic `(mol_handle_or_name, site_str)` endpoint references for glyph-box clearance."""
        if isinstance(ref, (tuple, list)) and len(ref) == 2 and isinstance(ref[1], str):
            first = ref[0]
            try:
                if isinstance(first, Mol):
                    return (first, ref[1])
                h = self.resolve(first) if isinstance(first, (ItemHandle, str)) else None
                if isinstance(h, ItemHandle) and isinstance(h._item, _MolItem):
                    return (h._item.mol, ref[1])
            except Exception:
                return None
        return None

    def _collect_obstacle_ink_boxes(self, *, ignore_boxes: Sequence[Tuple[float, float, float, float]] = ()) -> List[Tuple[float, float, float, float]]:
        """Collect all atom/label and standalone text ink bounding boxes currently on the canvas."""
        out: List[Tuple[float, float, float, float]] = []
        for it in self._items:
            if isinstance(it, _MolItem):
                out.extend(it.mol.all_ink_bboxes())
            elif isinstance(it, _TextItem):
                if it.semantic_role not in ("card_header", "arrow_label"):
                    out.append(it.bbox())
        return out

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
        auto_route: bool = True,
        name: Optional[str] = None,
        semantic_role: Optional[str] = "noncovalent",
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Draw H-bond/halogen/TS dashed interaction, red steric-clash zigzag, or obstacle-aware NOESY/HMBC arc."""
        from .diagrams import build_noncovalent_spec

        site_src = self._resolve_site_pair(src)
        site_dst = self._resolve_site_pair(dst)
        raw_p1 = site_src[0].site(site_src[1]) if site_src else self._resolve_anchor_xy(src)
        raw_p2 = site_dst[0].site(site_dst[1]) if site_dst else self._resolve_anchor_xy(dst)

        ignore_boxes: List[Tuple[float, float, float, float]] = []
        if site_src is not None:
            p1 = site_src[0].clearance_point(site_src[1], raw_p2)
            ignore_boxes.append(site_src[0].atom_ink_bbox(site_src[1]))
        else:
            p1 = raw_p1
        if site_dst is not None:
            p2 = site_dst[0].clearance_point(site_dst[1], raw_p1)
            ignore_boxes.append(site_dst[0].atom_ink_bbox(site_dst[1]))
        else:
            p2 = raw_p2

        eff_trim = 0.6 if (site_src is not None and site_dst is not None) else float(trim)
        eff_bend = bend if bend is not None else bow
        k_low = str(kind or "hbond").strip().lower().replace("-", "_")
        if eff_bend is None and auto_route and k_low in ("noe", "noesy", "roesy", "hmbc", "cosy", "curved_double"):
            obs = self._collect_obstacle_ink_boxes(ignore_boxes=ignore_boxes)
            if obs:
                eff_bend = choose_obstacle_free_bend(p1, p2, obs, ignore_boxes=ignore_boxes)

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
            trim=eff_trim,
            label=label,
            label_offset=label_offset,
            label_size=label_size,
            label_color=label_color,
            font_family=font,
        )
        nc_meta = {
            "noncovalent": {
                "kind": kind,
                "p1": [float(p1[0]), float(p1[1])],
                "p2": [float(p2[0]), float(p2[1])],
                "color": color,
                "line_width": line_width,
                "bend": eff_bend,
                "dashed": dashed,
                "double_headed": double_headed,
                "head_size": int(head_size),
                "trim": float(eff_trim),
                "label": label,
                "label_offset": float(label_offset),
                "label_size": float(label_size),
                "label_color": label_color,
                "font": font,
            }
        }
        return self._spec_to_vector_drawing(
            spec,
            name=name,
            semantic_role=semantic_role or "noncovalent",
            tags=tags,
            meta=nc_meta,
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
            eff_stub = float(stub_ratio)
            if lbl_list and abs(x_edge - x_start) > 1e-3:
                # Give labeled horizontal branches extra runway so condition text clears the vertical bus stem cleanly
                eff_stub = min(eff_stub, 0.20)
            x_bus = x_start + eff_stub * (x_edge - x_start)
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
        style: str = "step",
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
            style=style,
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
        plain_text: bool = False,
    ) -> ItemHandle:
        """Place formatted chemistry rich text using relative handles or explicit coordinates.

        Set ``plain_text=True`` (or ``literal=True``) to preserve inventory codes, catalog numbers,
        and sample IDs (e.g. ``C7B-0017``) verbatim without chemical subscript formatting.
        """
        explicit_sz = size is not None
        size = float(self._default_text_size() if size is None else size)
        eff_font = normalize_font_name(font_family if font_family is not None else font)
        eff_literal = bool(literal or plain_text)
        eff_auto_chem = False if eff_literal else bool(auto_chem)
        spans = parse_workbench_text(
            content,
            default_color=color,
            default_bold=bold,
            default_italic=italic,
            default_size=float(size),
            default_font=eff_font,
            auto_chem=eff_auto_chem,
            literal=eff_literal,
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
                if eff_just == "Center":
                    bx0_m, _, bx1_m, _ = measure_rich_bbox(spans, 0.0, 0.0, just="Center", default_size=float(size))
                    tx += 0.5 * (bx1_m - bx0_m)
                elif eff_just == "Right":
                    bx0_m, _, bx1_m, _ = measure_rich_bbox(spans, 0.0, 0.0, just="Right", default_size=float(size))
                    tx += (bx1_m - bx0_m)
            elif left_of is not None:
                tx = left_of.left - float(gap)
                if eff_just == "Center":
                    bx0_m, _, bx1_m, _ = measure_rich_bbox(spans, 0.0, 0.0, just="Center", default_size=float(size))
                    tx -= 0.5 * (bx1_m - bx0_m)
                elif eff_just == "Left":
                    bx0_m, _, bx1_m, _ = measure_rich_bbox(spans, 0.0, 0.0, just="Left", default_size=float(size))
                    tx -= (bx1_m - bx0_m)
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
                parse_workbench_text(
                    c_txt,
                    default_color=c_col,
                    default_bold=c_bold,
                    default_size=def_size,
                    default_font=eff_font,
                    auto_chem=True,
                )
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
                sec_spans = parse_workbench_text(sec_txt, default_color=sec_col, default_bold=sec_bold, default_size=base_sz, default_font=eff_font, auto_chem=True)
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
                fn_spans = parse_workbench_text(fn_joined, default_color=col_hex, default_size=fn_sz, default_font=eff_font, auto_chem=True)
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
        line_width: Optional[float] = None,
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
        if line_width is None:
            line_width = 1.2 if float(self.line_width or 1.59) >= 1.3 else max(0.65, round(float(self.line_width or 0.8) * 1.05, 2))
        norm_layer = str(layer or "background").strip().lower()
        if norm_layer in ("bg", "back", "card"):
            norm_layer = "background"
        elif norm_layer in ("fg", "front"):
            norm_layer = "foreground"

        eff_font = normalize_font_name(font_family if font_family is not None else font)
        lbl_sz = float(label_size if label_size is not None else (self.caption_size if norm_layer == "mask" else max(7.2, self.caption_size - 1.0)))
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

        resolved_target_ids: List[str] = []
        if bounds is not None:
            x0, y0, x1, y1 = float(bounds[0]), float(bounds[1]), float(bounds[2]), float(bounds[3])
        elif targets is not None:
            t_list = [targets] if isinstance(targets, (ItemHandle, GroupHandle, str)) else list(targets)
            if not t_list:
                raise ValueError("Canvas.box(targets=...) requires at least one handle.")
            resolved_hs = [self.resolve(t) for t in t_list]
            for rh in resolved_hs:
                if isinstance(rh, GroupHandle):
                    resolved_target_ids.extend([m.id for m in rh.leaf_items()])
                elif isinstance(rh, ItemHandle):
                    resolved_target_ids.append(rh.id)
            bbs = [rh.bbox for rh in resolved_hs]
            is_broken = str(shape or "").strip().lower() in ("broken_frame", "broken", "inline_title")
            header_extra = hb_bar_h if hb_spans is not None else (0.0 if is_broken else ((lbl_th + 10.0) if (lbl_spans is not None and eff_lpos in ("top_left", "top_center")) else 0.0))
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
        is_broken_shape = str(shape or "").strip().lower() in ("broken_frame", "broken", "inline_title")
        if lbl_spans is not None:
            y_body0 = y0 + hb_bar_h
            if is_broken_shape:
                # True journal broken_frame: title breaks directly through the top border line
                if eff_lpos == "top_center":
                    lx = 0.5 * (x0 + x1)
                    l_just = "Center"
                else:
                    lx = x0 + max(10.0, 0.7 * float(self.bond_length or 14.4))
                    l_just = "Left"
                ly = y0 + 0.34 * lbl_sz
                lbl_item = _TextItem(lbl_spans, lx, ly, just=l_just, size=lbl_sz, font_family=eff_font)
            elif eff_lpos == "center":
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
            target_ids=resolved_target_ids,
            pad_x=px,
            pad_y=py,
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
        flat: bool = False,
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
            orbital_type="flat" if flat else orbital_type,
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
                m_obj_out: Dict[str, Any] = {
                    "id": it.item_id,
                    "type": "mol",
                    "name": it.name,
                    "mol_id": mid,
                    "semantic_role": it.semantic_role,
                    "tags": list(it.tags),
                    "pos": [round(float(bx0), 4), round(float(it.ring_cy()), 4)],
                    "bbox": [round(float(bx0), 4), round(float(by0), 4), round(float(bx1), 4), round(float(by1), 4)],
                }
                if getattr(it, "stoich", None):
                    m_obj_out["stoich"] = copy.deepcopy(it.stoich)
                objects_out.append(m_obj_out)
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
                        "head_width": int(getattr(it, "head_width", 300)),
                        "head_center_size": int(getattr(it, "head_center_size", 750)),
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
                        "head_width": int(getattr(it, "head_width", 300)),
                        "head_center_size": int(getattr(it, "head_center_size", 750)),
                    }
                )
            elif isinstance(it, _SplineArrowItem):
                objects_out.append(
                    {
                        "id": it.item_id,
                        "type": "spline_arrow",
                        "name": it.name,
                        "semantic_role": it.semantic_role,
                        "tags": list(it.tags),
                        "segments": [[[float(p[0]), float(p[1])] for p in seg] for seg in it.segments],
                        "head_type": it.head_type,
                        "tail_type": it.tail_type,
                        "dashed": bool(it.dashed),
                        "labels": [lb.to_dict() for lb in it.labels],
                        "badges": [copy.deepcopy(bd) for bd in it.badges],
                        "color": it.color,
                        "line_width": float(it.line_width),
                        "head_size": int(it.head_size),
                        "head_width": int(getattr(it, "head_width", 300)),
                        "head_center_size": int(getattr(it, "head_center_size", 750)),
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

            # Persist universal object flags (freeze lock, presentation frame step, local style override)
            if objects_out:
                last_o = objects_out[-1]
                if bool(getattr(it, "locked", False)):
                    last_o["locked"] = True
                fstep = getattr(it, "frame_step", None)
                if fstep is not None:
                    last_o["frame_step"] = int(fstep)
                so = getattr(it, "style_override", None)
                if isinstance(so, dict) and so:
                    last_o["style_override"] = copy.deepcopy(so)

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
            "review_notes": copy.deepcopy(self.review_notes),
            "reference_image": copy.deepcopy(self.reference_image),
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
            bond_spacing=float(metrics.get("bond_spacing", 18.0)),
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
                m_item = _MolItem(
                    mol,
                    name=oname,
                    item_id=item_id,
                    semantic_role=orole,
                    tags=otags,
                    stoich=obj.get("stoich") if isinstance(obj.get("stoich"), dict) else None,
                )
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
                    head_width=int(obj.get("head_width", 300)),
                    head_center_size=int(obj.get("head_center_size", 750)),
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
                    head_width=int(obj.get("head_width", 300)),
                    head_center_size=int(obj.get("head_center_size", 750)),
                    name=oname,
                    item_id=item_id,
                    semantic_role=orole,
                    tags=otags,
                )
            elif otype == "spline_arrow":
                item_id = oid or cv._alloc_item_id("spline_arrow", oname)
                segs_in = [
                    tuple((float(p[0]), float(p[1])) for p in seg[:4])
                    for seg in (obj.get("segments") or [])
                    if len(seg) >= 4
                ]
                item = _SplineArrowItem(
                    segs_in,  # type: ignore[arg-type]
                    head_type=str(obj.get("head_type", "Full")),
                    tail_type=str(obj.get("tail_type", "")),
                    dashed=bool(obj.get("dashed", False)),
                    labels=[_TextItem.from_dict(ld) for ld in (obj.get("labels") or [])],
                    badges=obj.get("badges"),
                    color=str(obj.get("color", "#000000")),
                    line_width=float(obj.get("line_width", 1.25)),
                    head_size=int(obj.get("head_size", 800)),
                    head_width=int(obj.get("head_width", 300)),
                    head_center_size=int(obj.get("head_center_size", 750)),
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

            item.locked = bool(obj.get("locked", False))
            if obj.get("frame_step") is not None:
                try:
                    item.frame_step = int(obj["frame_step"])
                except Exception:
                    item.frame_step = None
            if isinstance(obj.get("style_override"), dict):
                item.style_override = copy.deepcopy(obj["style_override"])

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

        raw_notes = doc.get("review_notes")
        if isinstance(raw_notes, list):
            cv.review_notes = [copy.deepcopy(n) for n in raw_notes if isinstance(n, dict)]
        raw_ref = doc.get("reference_image")
        if isinstance(raw_ref, dict) and raw_ref.get("path"):
            cv.reference_image = copy.deepcopy(raw_ref)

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
            doc_id_default = p.stem
            if p.suffix.lower() == ".cdx":
                from ..io.normalizer import cdx_bytes_to_cdxml_text

                xml_text = cdx_bytes_to_cdxml_text(p.read_bytes())
            else:
                xml_text = p.read_text(encoding="utf-8")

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
                        tail_type=str(el.attrib.get("ArrowheadTail", "") or ""),
                        dashed=("dashed" in str(el.attrib.get("LineType", "")).lower()),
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
                elif gtype == "Oval":
                    ft = str(el.attrib.get("FillType", "")).lower()
                    ot = str(el.attrib.get("OvalType", "")).lower()
                    fill_s = ("solid" in ft) or ("filled" in ot) or ("shaded" in ot)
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
                        shape="oval",
                        layer="background",
                        name=iid,
                        item_id=iid,
                    )
                    cv._items.append(item)
                    cv._register_handle(ItemHandle(item, cv), iid)
                elif gtype == "Arc":
                    # Legacy ChemDraw curved arrows stored as <graphic GraphicType="Arc" AngularSize="..." ArrowType="...">
                    ang_sz = float(el.attrib.get("AngularSize", "90.0") or "90.0")
                    cx_g, cy_g = _xy(el.attrib.get("Center3D"))
                    maj_x, maj_y = _xy(el.attrib.get("MajorAxisEnd3D"))
                    if cx_g == 0.0 and cy_g == 0.0 and (x1 > x0 or y1 > y0):
                        cx_g, cy_g = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
                        rad_g = max(abs(x1 - x0), abs(y1 - y0), 16.0) * 0.5
                    else:
                        rad_g = math.hypot(maj_x - cx_g, maj_y - cy_g) or max(abs(x1 - x0), abs(y1 - y0), 16.0) * 0.5
                    a_type = str(el.attrib.get("ArrowType", "FullHead") or "FullHead").lower()
                    htype = "HalfLeft" if "half" in a_type else ("Full" if "head" in a_type or "full" in a_type else "")
                    iid = cv._alloc_item_id("curved_arrow", None)
                    item = _CurvedArrowItem(
                        tail=(x0, y0),
                        head=(x1, y1),
                        center=(cx_g, cy_g),
                        radius=rad_g,
                        angular_size=ang_sz,
                        head_type=htype or "Full",
                        dashed=dashed_g,
                        color=c_hex,
                        line_width=lw_g,
                        head_size=int(float(el.attrib.get("HeadSize", "800") or "800")),
                        name=iid,
                        item_id=iid,
                    )
                    cv._items.append(item)
                    cv._register_handle(ItemHandle(item, cv), iid)
                elif gtype == "Bracket":
                    iid = cv._alloc_item_id("bracket", None)
                    item = _BracketItem(
                        x0,
                        y0,
                        x1,
                        y1,
                        color=c_hex,
                        line_width=lw_g,
                        name=iid,
                        item_id=iid,
                    )
                    cv._items.append(item)
                    cv._register_handle(ItemHandle(item, cv), iid)
                elif gtype == "Orbital":
                    # Preserve standalone ChemDraw orbitals cleanly in canvas metadata + visual oval proxy
                    orb_type = str(el.attrib.get("OrbitalType", "pFilled") or "pFilled")
                    cx_o, cy_o = _xy(el.attrib.get("Center3D"))
                    if cx_o == 0.0 and cy_o == 0.0:
                        cx_o, cy_o = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
                    orbs = cv.metadata.setdefault("preserved_orbitals", [])
                    orbs.append(
                        {
                            "orbital_type": orb_type,
                            "bbox": [x0, y0, x1, y1],
                            "center": [cx_o, cy_o],
                            "color": c_hex,
                            "line_width": lw_g,
                        }
                    )
                    # Also emit a clean editable translucent orbital proxy box so it renders & moves on canvas
                    iid = cv._alloc_item_id("box", None)
                    item = _BoxItem(
                        x0,
                        y0,
                        x1,
                        y1,
                        fill=c_hex if "filled" in orb_type.lower() or "shaded" in orb_type.lower() else None,
                        fill_opacity=0.22 if ("filled" in orb_type.lower() or "shaded" in orb_type.lower()) else 1.0,
                        border=c_hex,
                        line_width=lw_g,
                        shape="oval",
                        layer="background",
                        name=iid,
                        item_id=iid,
                        semantic_role="orbital",
                    )
                    cv._items.append(item)
                    cv._register_handle(ItemHandle(item, cv), iid)
                elif gtype == "Line":
                    a_type = str(el.attrib.get("ArrowType", "") or "").strip()
                    if a_type:
                        # Legacy ChemDraw straight reaction arrow encoded as <graphic GraphicType="Line" ArrowType="...">
                        h_x, h_y = _xy(el.attrib.get("Head3D"))
                        t_x, t_y = _xy(el.attrib.get("Tail3D"))
                        if h_x == 0.0 and h_y == 0.0 and t_x == 0.0 and t_y == 0.0:
                            t_x, t_y, h_x, h_y = x0, 0.5 * (y0 + y1), x1, 0.5 * (y0 + y1)
                        iid = cv._alloc_item_id("arrow", None)
                        sh = {
                            "tail": (t_x, t_y),
                            "head": (h_x, h_y),
                            "head_type": "HalfLeft" if "half" in a_type.lower() else "Full",
                            "tail_type": "Full" if "double" in a_type.lower() or "equil" in a_type.lower() else "",
                            "arrow_style": "Solid",
                            "line_type": str(el.attrib.get("LineType", "") or ""),
                            "color": c_hex,
                            "line_width": lw_g,
                            "head_size": int(float(el.attrib.get("HeadSize", "850") or "850")),
                        }
                        item = _ArrowItem(shafts=[sh], labels=[], name=iid, item_id=iid)
                    else:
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
            elif el.tag == "bracketedgroup":
                # Polymer / repeat / TS bracketed group
                bx0, by0, bx1, by1 = _bb(el.attrib.get("BoundingBox"))
                if bx1 <= bx0 and by1 <= by0:
                    # Fallback: derive bbox from child <bracketattachment> graphics or overall canvas
                    b_pts = []
                    for ch in el.iter():
                        if "BoundingBox" in ch.attrib:
                            b_pts.append(_bb(ch.attrib["BoundingBox"]))
                    if b_pts:
                        bx0 = min(b[0] for b in b_pts)
                        by0 = min(b[1] for b in b_pts)
                        bx1 = max(b[2] for b in b_pts)
                        by1 = max(b[3] for b in b_pts)
                if bx1 > bx0 or by1 > by0:
                    rep_cnt = str(el.attrib.get("RepeatCount") or el.attrib.get("PolymerRepeatPattern") or "")
                    iid = cv._alloc_item_id("bracket", None)
                    item = _BracketItem(
                        bx0,
                        by0,
                        bx1,
                        by1,
                        charge=rep_cnt,
                        color=c_hex,
                        line_width=lw,
                        name=iid,
                        item_id=iid,
                    )
                    cv._items.append(item)
                    cv._register_handle(ItemHandle(item, cv), iid)

        return cv

    def save_doc(
        self,
        out_path: Union[str, Path],
        *,
        doc_id: Optional[str] = None,
        notify_live: bool = True,
    ) -> Path:
        """Write reversible `.csmith.json` document to disk and notify any live desktop workstation."""
        import os
        import tempfile

        dst = Path(out_path).expanduser()
        if not dst.name.lower().endswith(".csmith.json") and dst.suffix.lower() != ".json":
            dst = dst.with_name(f"{dst.stem}.csmith.json")
        dst.parent.mkdir(parents=True, exist_ok=True)
        eff_id = doc_id if doc_id is not None else (self.doc_id or dst.name.replace(".csmith.json", "").replace(".json", ""))
        payload = self.to_doc(doc_id=eff_id)
        dst.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

        # Single-truth projection hook: register every real user/agent save so desktop session switcher sees it immediately
        if notify_live and os.environ.get("CHEMSMITH_NO_LIVE_PUSH", "").strip() not in ("1", "true", "yes"):
            try:
                resolved = dst.resolve()
                tmp_root = Path(tempfile.gettempdir()).resolve()
                if tmp_root not in resolved.parents:
                    from ..desktop_ipc import register_live_doc, send_ipc_command

                    open_cnt = len(self.list_review_notes(status="open"))
                    register_live_doc(resolved, source="AI 会话", open_review_count=open_cnt)
                    send_ipc_command("doc_saved", {"doc_path": str(resolved)}, timeout=0.45)
            except Exception:
                pass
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
                attrs["LineHeight"] = f"{ti.line_height:.2f}"
            elif any("\n" in sp.text for sp in ti.spans):
                attrs["LineHeight"] = "auto"
            if abs(float(getattr(ti, "rotation", 0.0) or 0.0)) > 1e-3:
                attrs["RotationAngle"] = f"{float(ti.rotation):.2f}"
            if float(getattr(ti, "opacity", 1.0)) < 0.999:
                attrs["Opacity"] = f"{float(ti.opacity):.3f}"
            if getattr(ti, "bg_color", None):
                attrs["BgColor"] = str(ti.bg_color)
            if getattr(ti, "bg_border", None):
                attrs["BgBorder"] = str(ti.bg_border)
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
            dash_pattern: Optional[Sequence[float]] = None,
            stroke_opacity: Optional[float] = None,
            line_cap: Optional[str] = None,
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
            if dash_pattern:
                attrs["DashPattern"] = ",".join(f"{float(v):.1f}" for v in dash_pattern) if isinstance(dash_pattern, (list, tuple)) else str(dash_pattern)
            if stroke_opacity is not None and float(stroke_opacity) < 0.999:
                attrs["StrokeOpacity"] = f"{float(stroke_opacity):.3f}"
            if line_cap:
                attrs["LineCap"] = str(line_cap)
            if layer:
                attrs["ChemSmithLayer"] = str(layer)
            return ET.Element("graphic", attrs)

        def emit_badge_elems(badges: Sequence[Dict[str, Any]]) -> None:
            for bd in badges:
                bx, by = float(bd["x"]) + dx, float(bd["y"]) + dy
                rx_b, ry_b = float(bd["rx"]), float(bd["ry"])
                f_idx = color_table.register(str(bd.get("fill", "#111827")))
                st_bd = str(bd.get("style", "circle"))
                if st_bd in ("pill", "round_square"):
                    bb_b = f"{bx - rx_b:.2f} {by - ry_b:.2f} {bx + rx_b:.2f} {by + ry_b:.2f}"
                    cr_val = "280" if st_bd == "round_square" else "900"
                    page_fg.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Rectangle",
                                "RectangleType": "RoundEdge Filled",
                                "FillType": "Solid",
                                "CornerRadius": cr_val,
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
                                    "CornerRadius": cr_val,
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
                            "HeadSize": str(int(sh.get("head_size", it.head_size))),
                            "HeadCenterSize": str(int(sh.get("head_center_size", getattr(it, "head_center_size", 750)))),
                            "HeadWidth": str(int(sh.get("head_width", getattr(it, "head_width", 300)))),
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
                        "HeadSize": str(int(sh.get("head_size", it.head_size))),
                        "HeadCenterSize": str(int(sh.get("head_center_size", getattr(it, "head_center_size", 750)))),
                        "HeadWidth": str(int(sh.get("head_width", getattr(it, "head_width", 300)))),
                        "LineWidth": f"{float(sh.get('line_width', 1.4)):.2f}",
                        "color": str(cidx),
                    }
                    if sh.get("tail_type"):
                        a_attr["ArrowheadTail"] = sh["tail_type"]
                    if sh.get("line_type"):
                        a_attr["LineType"] = sh["line_type"]
                    if sh.get("dash_pattern"):
                        dp_s = sh["dash_pattern"]
                        a_attr["DashPattern"] = ",".join(f"{float(v):.1f}" for v in dp_s) if isinstance(dp_s, (list, tuple)) else str(dp_s)
                    if sh.get("stroke_opacity") is not None and float(sh["stroke_opacity"]) < 0.999:
                        a_attr["StrokeOpacity"] = f"{float(sh['stroke_opacity']):.3f}"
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
                    "HeadCenterSize": str(int(getattr(it, "head_center_size", 750))),
                    "HeadWidth": str(int(getattr(it, "head_width", 300))),
                    "LineWidth": f"{it.line_width:.2f}",
                    "color": str(cidx),
                }
                if it.tail_type:
                    a_attr["ArrowheadTail"] = it.tail_type
                if it.dashed:
                    a_attr["LineType"] = "Dashed"
                if getattr(it, "dash_pattern", None):
                    dp_c = it.dash_pattern
                    a_attr["DashPattern"] = ",".join(f"{float(v):.1f}" for v in dp_c) if isinstance(dp_c, (list, tuple)) else str(dp_c)
                if float(getattr(it, "stroke_opacity", 1.0)) < 0.999:
                    a_attr["StrokeOpacity"] = f"{float(it.stroke_opacity):.3f}"
                page_mid.append(ET.Element("arrow", a_attr))
                if it.badges:
                    emit_badge_elems(it.badges)
                for lb in it.labels:
                    page_fg.append(emit_text_elem(lb))
            elif isinstance(it, _SplineArrowItem):
                cidx = color_table.register(it.color)
                cpts_sp = it.to_cdx_curve_points_str(dx=dx, dy=dy)
                sbb = it.bbox()
                sp_attr: Dict[str, str] = {
                    "id": alloc_id(),
                    "Z": alloc_z(),
                    "FillType": "None",
                    "CurvePoints": cpts_sp,
                    "BoundingBox": f"{sbb[0] + dx:.2f} {sbb[1] + dy:.2f} {sbb[2] + dx:.2f} {sbb[3] + dy:.2f}",
                    "LineWidth": f"{it.line_width:.2f}",
                    "color": str(cidx),
                    "ChemSmithLayer": "arrow",
                }
                if it.head_type and it.head_type.lower() not in ("none", "unspecified"):
                    sp_attr["ArrowheadHead"] = it.head_type
                    sp_attr["ArrowheadType"] = "Solid"
                    sp_attr["HeadSize"] = str(it.head_size)
                    sp_attr["HeadCenterSize"] = str(int(getattr(it, "head_center_size", 750)))
                    sp_attr["HeadWidth"] = str(int(getattr(it, "head_width", 300)))
                    sp_attr["CurveType"] = "10" if it.dashed else "8"
                else:
                    sp_attr["CurveType"] = "2" if it.dashed else "0"
                if it.tail_type and it.tail_type.lower() not in ("none", "unspecified"):
                    sp_attr["ArrowheadTail"] = it.tail_type
                if it.dashed:
                    sp_attr["LineType"] = "Dashed"
                page_mid.append(ET.Element("curve", sp_attr))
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
                    is_broken_notched = (
                        it.label_item is not None
                        and str(getattr(it, "shape", "") or "").strip().lower() in ("broken_frame", "broken", "inline_title")
                    )
                    if it.border and it.line_width > 0.0:
                        bcidx = color_table.register(it.border)
                        if is_broken_notched:
                            # True physical gap in the top border around the title (works on transparent/colored backgrounds too!)
                            bx0, by0, bx1, by1 = it.x0 + dx, it.y0 + dy, it.x1 + dx, it.y1 + dy
                            t_bb = it.label_item.bbox()
                            gx0 = max(bx0 + 4.0, t_bb[0] + dx - 4.0)
                            gx1 = min(bx1 - 4.0, t_bb[2] + dx + 4.0)
                            segs = [
                                (bx0, by0, bx0, by1),
                                (bx0, by1, bx1, by1),
                                (bx1, by1, bx1, by0),
                            ]
                            if gx0 > bx0 + 2.0:
                                segs.append((bx0, by0, gx0, by0))
                            if bx1 > gx1 + 2.0:
                                segs.append((gx1, by0, bx1, by0))
                            for sx0, sy0, sx1, sy1 in segs:
                                l_attr: Dict[str, str] = {
                                    "id": alloc_id(),
                                    "Z": alloc_z(),
                                    "GraphicType": "Line",
                                    "BoundingBox": f"{sx0:.2f} {sy0:.2f} {sx1:.2f} {sy1:.2f}",
                                    "color": str(bcidx),
                                    "LineWidth": f"{it.line_width:.2f}",
                                    "ChemSmithLayer": layer_tag,
                                }
                                if it.dashed:
                                    l_attr["LineType"] = "Dashed"
                                target_bucket.append(ET.Element("graphic", l_attr))
                        else:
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
                sp_layer_attr = str(getattr(it, "layer", None) or "foreground")
                if ot_s_low in ("flat", "solid", "circle", "dot", "plain"):
                    sp_bucket.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Oval",
                                "OvalType": "Circle Filled",
                                "FillType": "Solid",
                                "FillOpacity": "1.00",
                                "ChemSmithLayer": sp_layer_attr,
                                "Center3D": f"{cx_s:.2f} {cy_s:.2f} 0",
                                "MajorAxisEnd3D": f"{cx_s + r_s:.2f} {cy_s:.2f} 0",
                                "MinorAxisEnd3D": f"{cx_s:.2f} {cy_s + r_s:.2f} 0",
                                "BoundingBox": f"{cx_s - r_s:.2f} {cy_s - r_s:.2f} {cx_s + r_s:.2f} {cy_s + r_s:.2f}",
                                "LineWidth": "0.00",
                                "color": str(scidx),
                            },
                        )
                    )
                else:
                    sp_bucket.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Orbital",
                                "OvalType": "Circle Shaded" if "shaded" in ot_s_low else "Circle Filled",
                                "OrbitalType": ot_s,
                                "ChemSmithLayer": sp_layer_attr,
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
                    b_lw_s = max(0.85, float(it.line_width or 0.0))
                    sp_bucket.append(
                        ET.Element(
                            "graphic",
                            {
                                "id": alloc_id(),
                                "Z": alloc_z(),
                                "GraphicType": "Oval",
                                "OvalType": "Circle",
                                "FillType": "None",
                                "ChemSmithLayer": sp_layer_attr,
                                "Center3D": f"{cx_s:.2f} {cy_s:.2f} 0",
                                "MajorAxisEnd3D": f"{cx_s + r_s:.2f} {cy_s:.2f} 0",
                                "MinorAxisEnd3D": f"{cx_s:.2f} {cy_s + r_s:.2f} 0",
                                "BoundingBox": f"{cx_s - r_s:.2f} {cy_s - r_s:.2f} {cx_s + r_s:.2f} {cy_s + r_s:.2f}",
                                "LineWidth": f"{b_lw_s:.2f}",
                                "color": str(bcidx_s),
                            },
                        )
                    )
                if it.label_item is not None:
                    if str(getattr(it, "shape", "") or "").strip().lower() in ("broken_frame", "broken", "inline_title"):
                        # Crisp white cutout pill masking the top border directly behind the broken-frame title
                        t_bb = it.label_item.bbox()
                        w_cidx = color_table.register("#FFFFFF")
                        mask_bb = f"{t_bb[0] + dx - 4.0:.2f} {t_bb[1] + dy - 1.5:.2f} {t_bb[2] + dx + 4.0:.2f} {t_bb[3] + dy + 1.5:.2f}"
                        page_fg.append(
                            ET.Element(
                                "graphic",
                                {
                                    "id": alloc_id(),
                                    "Z": alloc_z(),
                                    "GraphicType": "Rectangle",
                                    "FillType": "Solid",
                                    "BoundingBox": mask_bb,
                                    "color": str(w_cidx),
                                    "LineWidth": "0.00",
                                    "ChemSmithLayer": "mask",
                                },
                            )
                        )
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

                def _is_valid_color(c_val: Any) -> bool:
                    s = str(c_val or "").strip().lower()
                    return bool(s) and s not in ("none", "transparent", "null")

                for r in it.rects:
                    rx0, ry0, rx1, ry1 = float(r["x0"]) + dx, float(r["y0"]) + dy, float(r["x1"]) + dx, float(r["y1"]) + dy
                    bb_r = f"{min(rx0, rx1):.2f} {min(ry0, ry1):.2f} {max(rx0, rx1):.2f} {max(ry0, ry1):.2f}"
                    rlay = str(r.get("layer", "bg") or "bg").strip().lower()
                    rbucket = page_fg if rlay == "foreground" else (page_mid if rlay == "mid" else page_bg)
                    cl_r = rlay if rlay in ("bg", "mid", "foreground", "badge") else "bg"
                    if _is_valid_color(r.get("fill")) or r.get("fill_gradient"):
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
                    if _is_valid_color(r.get("stroke")) and float(r.get("line_width", 1.0)) > 0.0:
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
                    if _is_valid_color(o.get("fill")):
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
                    if _is_valid_color(o.get("stroke")) and float(o.get("line_width", 1.0)) > 0.0:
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
                        dp_open = p.get("dash_pattern")
                        for pi_l in range(len(pts_p) - 1):
                            pbucket.append(
                                emit_line_elem(
                                    float(pts_p[pi_l][0]), float(pts_p[pi_l][1]),
                                    float(pts_p[pi_l + 1][0]), float(pts_p[pi_l + 1][1]),
                                    color_hex=sc_p, line_width=lw_p,
                                    dashed=bool(p.get("dashed", False)),
                                    dash_pattern=dp_open,
                                    stroke_opacity=p.get("stroke_opacity"),
                                    layer=ln_lay,
                                )
                            )
                        continue
                    cpts_str = _poly_to_cdx_curve_pts_str(pts_p)
                    xs_p = [float(px_p) + dx for px_p, _ in pts_p]
                    ys_p = [float(py_p) + dy for _, py_p in pts_p]
                    bb_p = f"{min(xs_p):.2f} {min(ys_p):.2f} {max(xs_p):.2f} {max(ys_p):.2f}"
                    cl_p = play if play in ("bg", "mid", "foreground", "arrow", "badge") else "foreground"
                    if _is_valid_color(p.get("fill")):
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
                    if _is_valid_color(p.get("stroke")) and float(p.get("line_width", 1.0)) > 0.0:
                        sc_p = color_table.register(str(p["stroke"]))
                        sa_poly: Dict[str, str] = {
                            "id": alloc_id(),
                            "Z": alloc_z(),
                            "Closed": "yes",
                            "CurveType": "3" if p.get("dashed") else "1",
                            "FillType": "None",
                            "ArrowheadType": "Solid",
                            "CurvePoints": cpts_str,
                            "BoundingBox": bb_p,
                            "color": str(sc_p),
                            "LineWidth": f"{float(p.get('line_width', 1.0)):.2f}",
                            "ChemSmithLayer": cl_p,
                        }
                        if p.get("dashed") or p.get("dash_pattern"):
                            sa_poly["LineType"] = "Dashed"
                        if p.get("dash_pattern"):
                            sa_poly["DashPattern"] = " ".join(f"{float(v):.2f}" for v in p["dash_pattern"])
                        if p.get("stroke_opacity") is not None and float(p["stroke_opacity"]) < 0.999:
                            sa_poly["StrokeOpacity"] = f"{float(p['stroke_opacity']):.3f}"
                        pbucket.append(ET.Element("curve", sa_poly))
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
                            dash_pattern=ln.get("dash_pattern"),
                            stroke_opacity=ln.get("stroke_opacity"),
                            line_cap=ln.get("line_cap"),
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
                        "HeadCenterSize": str(int(ar.get("head_center_size", 750))),
                        "HeadWidth": str(int(ar.get("head_width", 300))),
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

    # ------------------------------------------------------------------
    # 7b. Agent Live Visual Sketchpad, Cross-Session Reuse & Sight Overlay (v0.7.0)
    # ------------------------------------------------------------------

    def _expand_leaf_ids(self, target: Union[HandleLike, str, Sequence[Union[HandleLike, str]]]) -> List[str]:
        t_list = [target] if isinstance(target, (ItemHandle, GroupHandle, str)) else list(target)
        ids: List[str] = []
        seen: set = set()
        for t in t_list:
            h = self.resolve(t)
            if isinstance(h, GroupHandle):
                for leaf in h.leaf_items():
                    if leaf.id not in seen:
                        ids.append(leaf.id)
                        seen.add(leaf.id)
            elif isinstance(h, ItemHandle):
                if h.id not in seen:
                    ids.append(h.id)
                    seen.add(h.id)
        return ids

    def import_from(
        self,
        source: Union[str, Path, Dict[str, Any], "Canvas"],
        items: Optional[Union[str, Sequence[str]]] = None,
        *,
        at: Optional[Any] = None,
        right_of: Optional[HandleLike] = None,
        left_of: Optional[HandleLike] = None,
        below: Optional[HandleLike] = None,
        above: Optional[HandleLike] = None,
        align_y: Optional[Union[HandleLike, float, int]] = None,
        align_ring_y: Optional[Union[HandleLike, float, int]] = None,
        gap: Optional[float] = None,
        gap_bl: Optional[float] = None,
        scale_to_bl: bool = True,
        prefix: Optional[str] = None,
        name: Optional[str] = None,
    ) -> HandleLike:
        """Import live editable items from another `.csmith.json` document or Canvas without redrawing SMILES.

        Preserves stereochemistry, hand-nudged atoms, colors, box bindings, and non-covalent arcs losslessly,
        scaling proportionally if ``scale_to_bl=True`` and source/target bond lengths differ.
        """
        if isinstance(source, Canvas):
            src_cv = source
        elif isinstance(source, dict):
            src_cv = Canvas.from_doc(source, use_local_prefs=False)
        else:
            src_p = Path(source)
            suf = src_p.suffix.lower()
            if suf == ".cdxml":
                src_cv = Canvas.from_cdxml(src_p, use_local_prefs=False)
            elif suf == ".cdx":
                from ..io.normalizer import cdx_bytes_to_cdxml_text

                xml_txt = cdx_bytes_to_cdxml_text(src_p.read_bytes())
                src_cv = Canvas.from_cdxml(xml_txt, use_local_prefs=False)
            else:
                src_cv = Canvas.from_doc(src_p, use_local_prefs=False)

        # Select matching source items (preserve original draw order)
        if items is None:
            selected_src = list(src_cv._items)
        else:
            wanted_raw = [items] if isinstance(items, str) else list(items)
            wanted_ids: set = set()
            for token in wanted_raw:
                tok = str(token).strip()
                if not tok:
                    continue
                if tok in src_cv._named:
                    h_src = src_cv._named[tok]
                    if isinstance(h_src, GroupHandle):
                        wanted_ids.update(lf.id for lf in h_src.leaf_items())
                    else:
                        wanted_ids.add(h_src.id)
                elif tok in src_cv._by_id:
                    wanted_ids.add(tok)
                else:
                    # Fallback: match by tag or item name
                    matched_any = False
                    for it_s in src_cv._items:
                        if it_s.name == tok or tok in (it_s.tags or ()):
                            wanted_ids.add(it_s.item_id)
                            matched_any = True
                    if not matched_any:
                        raise KeyError(f"import_from: item/tag {tok!r} not found in source canvas.")
            selected_src = [it_s for it_s in src_cv._items if it_s.item_id in wanted_ids]

        if not selected_src:
            raise ValueError("import_from selected zero items from source canvas.")

        # Deep-clone items cleanly across all _CanvasItem subclasses with zero shared mutable state
        id_remap: Dict[str, str] = {}
        new_items: List[_CanvasItem] = []
        new_handles: List[ItemHandle] = []

        for src_it in selected_src:
            itype = str(src_it.kind)
            raw_name = src_it.name
            if prefix:
                new_name = f"{prefix}_{raw_name or src_it.item_id}"
            elif raw_name and raw_name not in self._named and raw_name not in self._by_id:
                new_name = str(raw_name)
            else:
                new_name = None
            new_id = self._alloc_item_id(itype, new_name)
            if isinstance(src_it, _MolItem):
                cloned: _CanvasItem = _MolItem(
                    src_it.mol.clone(),
                    name=new_name,
                    item_id=new_id,
                    semantic_role=src_it.semantic_role,
                    tags=list(src_it.tags),
                )
            else:
                cloned = copy.deepcopy(src_it)
                cloned.item_id = new_id
                cloned.name = new_name
            id_remap[src_it.item_id] = new_id
            new_items.append(cloned)

        # Remap internal container references (Box.target_ids)
        for nit in new_items:
            if isinstance(nit, _BoxItem) and nit.target_ids:
                nit.target_ids = [id_remap.get(tid, tid) for tid in nit.target_ids if tid in id_remap]

        # Optional proportional scaling to match destination canvas bond_length
        sf = self.bond_length / max(1e-4, float(src_cv.bond_length))
        if scale_to_bl and abs(sf - 1.0) > 1e-3:
            bbs_s = [nit.bbox() for nit in new_items]
            gx0 = min(b[0] for b in bbs_s)
            gy0 = min(b[1] for b in bbs_s)
            for nit in new_items:
                if isinstance(nit, _MolItem):
                    for nd in nit.mol._nodes.values():
                        nd["x"] = gx0 + (float(nd["x"]) - gx0) * sf
                        nd["y"] = gy0 + (float(nd["y"]) - gy0) * sf
                        nd["label_size"] = float(nd.get("label_size", nit.mol.label_size)) * sf
                    nit.mol.bond_length = float(nit.mol.bond_length) * sf
                    nit.mol.label_size = float(nit.mol.label_size) * sf
                elif isinstance(nit, _BoxItem):
                    nit.x0 = gx0 + (nit.x0 - gx0) * sf
                    nit.y0 = gy0 + (nit.y0 - gy0) * sf
                    nit.x1 = gx0 + (nit.x1 - gx0) * sf
                    nit.y1 = gy0 + (nit.y1 - gy0) * sf
                else:
                    bb_i = nit.bbox()
                    icx, icy = 0.5 * (bb_i[0] + bb_i[2]), 0.5 * (bb_i[1] + bb_i[3])
                    ncx, ncy = gx0 + (icx - gx0) * sf, gy0 + (icy - gy0) * sf
                    nit.translate(ncx - icx, ncy - icy)

        for nit in new_items:
            self._items.append(nit)
            h = ItemHandle(nit, self)
            self._by_id[nit.item_id] = h
            if nit.name:
                self._named[nit.name] = h
            new_handles.append(h)

        result_h: HandleLike = new_handles[0] if len(new_handles) == 1 else self.group(new_handles, name=name)
        if len(new_handles) == 1 and name and name not in self._named:
            self._named[name] = result_h

        # Optional placement / relative alignment
        eff_gap = float(gap) if gap is not None else (self.metrics.pt(gap_bl) if gap_bl is not None else self.metrics.default_gap("mol"))
        if any(v is not None for v in (at, right_of, left_of, below, above, align_y, align_ring_y)):
            dx_m, dy_m = 0.0, 0.0
            bx0, by0, bx1, by1 = result_h.bbox
            bcx, bcy = 0.5 * (bx0 + bx1), 0.5 * (by0 + by1)
            if at is not None:
                ax, ay = self._resolve_anchor_xy(at)
                dx_m, dy_m = ax - bx0, ay - by0
            elif right_of is not None:
                rh = self.resolve(right_of)
                dx_m = (rh.right + eff_gap) - bx0
                dy_m = rh.cy - bcy
            elif left_of is not None:
                lh = self.resolve(left_of)
                dx_m = (lh.left - eff_gap) - bx1
                dy_m = lh.cy - bcy
            elif below is not None:
                bh = self.resolve(below)
                dx_m = bh.left - bx0
                dy_m = (bh.bottom + eff_gap) - by0
            elif above is not None:
                ah = self.resolve(above)
                dx_m = ah.left - bx0
                dy_m = (ah.top - eff_gap) - by1
            if abs(dx_m) > 1e-6 or abs(dy_m) > 1e-6:
                self.move(result_h, dx=dx_m, dy=dy_m)
            if align_ring_y is not None:
                ty = float(align_ring_y) if isinstance(align_ring_y, (int, float)) else self.resolve(align_ring_y).ring_cy
                self.move(result_h, dx=0.0, dy=ty - result_h.ring_cy)
            elif align_y is not None:
                ty = float(align_y) if isinstance(align_y, (int, float)) else self.resolve(align_y).cy
                self.move(result_h, dx=0.0, dy=ty - result_h.cy)

        return result_h

    def nudge(
        self,
        target: Union[HandleLike, str],
        *,
        dx_bl: float = 0.0,
        dy_bl: float = 0.0,
        dx: Optional[float] = None,
        dy: Optional[float] = None,
    ) -> HandleLike:
        """Translate any canvas item or group by exact bond-length (BL) or point increments."""
        h = self.resolve(target)
        off_x = float(dx) if dx is not None else self.metrics.pt(dx_bl)
        off_y = float(dy) if dy is not None else self.metrics.pt(dy_bl)
        self.move(h, dx=off_x, dy=off_y)
        return h

    def nudge_atoms(
        self,
        mol_target: Union[ItemHandle, str],
        sites: Sequence[str],
        *,
        dx_bl: float = 0.0,
        dy_bl: float = 0.0,
        dx: Optional[float] = None,
        dy: Optional[float] = None,
    ) -> ItemHandle:
        """Arrow-key nudge a subset of atoms inside a placed molecule on the canvas."""
        h = self.resolve(mol_target)
        if not isinstance(h, ItemHandle) or not isinstance(h._item, _MolItem):
            raise TypeError(f"Canvas.nudge_atoms expects a molecule handle, got {mol_target!r}.")
        if getattr(h._item, "locked", False):
            self._last_skipped_locked = list(dict.fromkeys(list(getattr(self, "_last_skipped_locked", [])) + [str(h._item.name or h._item.item_id)]))
            return h
        h._item.mol.nudge_atoms(sites, dx_bl=dx_bl, dy_bl=dy_bl, dx=dx, dy=dy)
        return h

    def swing(
        self,
        mol_target: Union[ItemHandle, str],
        site: str,
        deg: Optional[float] = None,
        *,
        auto: bool = False,
        flip: bool = False,
        anchor: Optional[str] = None,
    ) -> ItemHandle:
        """Rigidly rotate or auto-resolve collisions for an exocyclic substituent on a placed molecule."""
        h = self.resolve(mol_target)
        if not isinstance(h, ItemHandle) or not isinstance(h._item, _MolItem):
            raise TypeError(f"Canvas.swing expects a molecule handle, got {mol_target!r}.")
        if getattr(h._item, "locked", False):
            self._last_skipped_locked = list(dict.fromkeys(list(getattr(self, "_last_skipped_locked", [])) + [str(h._item.name or h._item.item_id)]))
            return h
        h._item.mol.swing(site, deg=deg, auto=auto, flip=flip, anchor=anchor)
        return h

    def tweak_arc(
        self,
        arc_target: Union[ItemHandle, str],
        *,
        bend_bl: Optional[float] = None,
        bend: Optional[float] = None,
        flip: bool = False,
        trim_bl: Optional[float] = None,
        dashed: Optional[bool] = None,
        color: Optional[str] = None,
        line_width: Optional[float] = None,
        label: Optional[str] = None,
    ) -> ItemHandle:
        """Interactively adjust curvature, bend side, dashing, color, or label of an existing NOESY/curved arc."""
        from .diagrams import build_noncovalent_spec

        h = self.resolve(arc_target)
        if not isinstance(h, ItemHandle):
            raise TypeError(f"Canvas.tweak_arc expects an ItemHandle, got {arc_target!r}.")
        it = h._item

        if isinstance(it, _VectorDrawingItem) and isinstance(it.meta.get("noncovalent"), dict):
            nc = dict(it.meta["noncovalent"])
            p1 = (float(nc["p1"][0]), float(nc["p1"][1]))
            p2 = (float(nc["p2"][0]), float(nc["p2"][1]))
            L = math.hypot(p2[0] - p1[0], p2[1] - p1[1])
            cur_bend = nc.get("bend")
            if cur_bend is None:
                cur_bend = max(6.4, 0.44 * L) if L <= 22.0 else max(9.0, min(30.0, 0.36 * L))
            cur_bend = float(cur_bend)
            if bend is not None:
                new_bend = float(bend)
            elif bend_bl is not None:
                new_bend = self.metrics.pt(bend_bl)
            else:
                new_bend = cur_bend
            if flip:
                new_bend = -new_bend
            nc["bend"] = new_bend
            if trim_bl is not None:
                nc["trim"] = self.metrics.pt(trim_bl)
            if dashed is not None:
                nc["dashed"] = bool(dashed)
            if color is not None:
                nc["color"] = normalize_hex_color(color)
            if line_width is not None:
                nc["line_width"] = float(line_width)
            if label is not None:
                nc["label"] = label

            spec = build_noncovalent_spec(
                p1,
                p2,
                kind=str(nc.get("kind", "noe")),
                color=nc.get("color"),
                line_width=nc.get("line_width"),
                bend=nc.get("bend"),
                dashed=nc.get("dashed"),
                double_headed=nc.get("double_headed"),
                head_size=int(nc.get("head_size", 620)),
                trim=float(nc.get("trim", 3.5)),
                label=nc.get("label"),
                label_offset=float(nc.get("label_offset", 9.0)),
                label_size=float(nc.get("label_size", 9.0)),
                label_color=nc.get("label_color"),
                font_family=nc.get("font"),
            )
            it.rects = copy.deepcopy(spec.get("rects") or [])
            it.ovals = copy.deepcopy(spec.get("ovals") or [])
            it.polygons = copy.deepcopy(spec.get("polygons") or [])
            it.curves = copy.deepcopy(spec.get("curves") or [])
            it.lines = copy.deepcopy(spec.get("lines") or [])
            it.arrows = copy.deepcopy(spec.get("arrows") or [])
            new_texts: List[_TextItem] = []
            for ts in spec.get("texts") or ():
                if isinstance(ts, dict):
                    t_sz = float(ts.get("size", 9.0))
                    t_col = normalize_hex_color(str(ts.get("color", "#000000")))
                    t_raw = str(ts.get("content", ""))
                    spans = parse_workbench_text(t_raw, default_color=t_col, default_size=t_sz, auto_chem=bool(ts.get("auto_chem", True)))
                    new_texts.append(_TextItem(spans, float(ts["x"]), float(ts["y"]), just=str(ts.get("just", "Center")), size=t_sz, raw_content=t_raw, default_color=t_col))
            it.texts = new_texts
            it.meta["noncovalent"] = nc
            return h

        if isinstance(it, _CurvedArrowItem):
            if flip:
                it.cw = not it.cw
            if bend is not None or bend_bl is not None:
                sag = abs(float(bend) if bend is not None else self.metrics.pt(bend_bl or 0.5))
                it.sagitta = max(2.0, sag)
                if (bend is not None and bend < 0) or (bend_bl is not None and bend_bl < 0):
                    it.cw = not it.cw
                # Recompute circular arc center/radius/angular_size from updated sagitta
                tx, ty = it.tail
                hx, hy = it.head
                ch = math.hypot(hx - tx, hy - ty)
                if ch > 1e-4:
                    r_new = (ch * ch) / (8.0 * it.sagitta) + 0.5 * it.sagitta
                    d_c = r_new - it.sagitta
                    nx_c, ny_c = -(hy - ty) / ch, (hx - tx) / ch
                    sgn_c = 1.0 if it.cw else -1.0
                    it.center = (0.5 * (tx + hx) + sgn_c * d_c * nx_c, 0.5 * (ty + hy) + sgn_c * d_c * ny_c)
                    it.radius = r_new
                    ang_mag = 2.0 * math.degrees(math.asin(max(-1.0, min(1.0, ch / (2.0 * r_new)))))
                    it.angular_size = -ang_mag if it.cw else ang_mag
            if dashed is not None:
                it.dashed = bool(dashed)
            if color is not None:
                it.color = normalize_hex_color(color)
            if line_width is not None:
                it.line_width = float(line_width)
            return h

        raise TypeError(f"Canvas.tweak_arc cannot adjust item of kind {it.kind!r}.")

    def refit(
        self,
        box_target: Union[ItemHandle, str],
        *,
        pad_bl: Optional[float] = None,
        padding: Optional[float] = None,
        pad_x: Optional[float] = None,
        pad_y: Optional[float] = None,
        include: Optional[Sequence[Union[HandleLike, str]]] = None,
    ) -> ItemHandle:
        """Re-fit a card/box snugly around its live contained items (including header bar clearance)."""
        h = self.resolve(box_target)
        if not isinstance(h, ItemHandle) or not isinstance(h._item, _BoxItem):
            raise TypeError(f"Canvas.refit expects a box handle, got {box_target!r}.")
        b_it: _BoxItem = h._item

        t_ids: List[str] = [tid for tid in b_it.target_ids if tid in self._by_id and tid != b_it.item_id]
        if include is not None:
            for tid in self._expand_leaf_ids(include):
                if tid != b_it.item_id and tid not in t_ids:
                    t_ids.append(tid)
        if not t_ids:
            # Auto-discover visually enclosed live content if box was created from static bounds
            for other in self._items:
                if other.item_id == b_it.item_id or other.kind == "box":
                    continue
                ob = other.bbox()
                ocx, ocy = 0.5 * (ob[0] + ob[2]), 0.5 * (ob[1] + ob[3])
                if b_it.x0 - 6.0 <= ocx <= b_it.x1 + 6.0 and b_it.y0 - 6.0 <= ocy <= b_it.y1 + 6.0:
                    t_ids.append(other.item_id)
        if not t_ids:
            return h
        b_it.target_ids = t_ids

        base_pad = (
            float(padding)
            if padding is not None
            else (self.metrics.pt(pad_bl) if pad_bl is not None else None)
        )
        px = float(pad_x) if pad_x is not None else (base_pad if base_pad is not None else b_it.pad_x)
        py = float(pad_y) if pad_y is not None else (base_pad if base_pad is not None else b_it.pad_y)
        b_it.pad_x, b_it.pad_y = px, py

        bbs = [self._by_id[tid].bbox for tid in t_ids if tid in self._by_id]
        hb_h = 0.0
        hb_min_w = 0.0
        if isinstance(b_it.header_bar, dict):
            hb_h = max(21.0, float(b_it.header_bar["y1"]) - float(b_it.y0))
            t_hb = b_it.header_bar.get("text_item")
            if isinstance(t_hb, _TextItem):
                tb_h = t_hb.bbox()
                hb_min_w = (tb_h[2] - tb_h[0]) + 22.0

        lbl_extra = 0.0
        lbl_min_w = 0.0
        if b_it.label_item is not None and b_it.header_bar is None:
            lb_b = b_it.label_item.bbox()
            lbl_extra = (lb_b[3] - lb_b[1]) + 10.0
            lbl_min_w = (lb_b[2] - lb_b[0]) + 18.0

        old_x0, old_y0 = b_it.x0, b_it.y0
        nx0 = min(b[0] for b in bbs) - px
        ny0 = min(b[1] for b in bbs) - py - (hb_h if hb_h > 0 else lbl_extra)
        nx1 = max(max(b[2] for b in bbs) + px, nx0 + hb_min_w, nx0 + lbl_min_w)
        ny1 = max(b[3] for b in bbs) + py

        b_it.x0, b_it.y0, b_it.x1, b_it.y1 = nx0, ny0, nx1, ny1
        if isinstance(b_it.header_bar, dict):
            b_it.header_bar["y1"] = ny0 + hb_h
            t_hb = b_it.header_bar.get("text_item")
            if isinstance(t_hb, _TextItem):
                if t_hb.just == "Center":
                    t_hb.translate(0.5 * (nx0 + nx1) - t_hb.x, (ny0 + 0.5 * hb_h + 0.34 * t_hb.size) - t_hb.y)
                else:
                    t_hb.translate((nx0 + 10.0) - t_hb.x, (ny0 + 0.5 * hb_h + 0.34 * t_hb.size) - t_hb.y)
        if b_it.label_item is not None:
            b_it.label_item.translate(nx0 - old_x0, ny0 - old_y0)
        return h

    def snap(
        self,
        target: Union[HandleLike, str],
        *,
        align: str = "ring_y",
        to: Union[HandleLike, str, float, int],
        gap_bl: Optional[float] = None,
        gap: Optional[float] = None,
    ) -> HandleLike:
        """Snap a target handle to another handle or coordinate along a semantic alignment axis."""
        h = self.resolve(target)
        al = str(align or "ring_y").strip().lower()
        eff_gap = float(gap) if gap is not None else (self.metrics.pt(gap_bl) if gap_bl is not None else self.metrics.default_gap("mol"))
        if isinstance(to, (int, float)):
            val = float(to)
            if al in ("ring_y", "ring_cy"):
                self.move(h, dx=0.0, dy=val - h.ring_cy)
            elif al in ("cy", "y", "center_y"):
                self.move(h, dx=0.0, dy=val - h.cy)
            elif al == "top":
                self.move(h, dx=0.0, dy=val - h.top)
            elif al == "bottom":
                self.move(h, dx=0.0, dy=val - h.bottom)
            elif al in ("cx", "x", "center_x"):
                self.move(h, dx=val - h.cx, dy=0.0)
            elif al == "left":
                self.move(h, dx=val - h.left, dy=0.0)
            elif al == "right":
                self.move(h, dx=val - h.right, dy=0.0)
            return h

        ref = self.resolve(to)
        if al in ("ring_y", "ring_cy"):
            self.move(h, dx=0.0, dy=ref.ring_cy - h.ring_cy)
        elif al in ("cy", "y", "center_y"):
            self.move(h, dx=0.0, dy=ref.cy - h.cy)
        elif al == "top":
            self.move(h, dx=0.0, dy=ref.top - h.top)
        elif al == "bottom":
            self.move(h, dx=0.0, dy=ref.bottom - h.bottom)
        elif al in ("cx", "x", "center_x"):
            self.move(h, dx=ref.cx - h.cx, dy=0.0)
        elif al == "left":
            self.move(h, dx=ref.left - h.left, dy=0.0)
        elif al == "right":
            self.move(h, dx=ref.right - h.right, dy=0.0)
        elif al == "right_of":
            self.move(h, dx=(ref.right + eff_gap) - h.left, dy=ref.ring_cy - h.ring_cy)
        elif al == "left_of":
            self.move(h, dx=(ref.left - eff_gap) - h.right, dy=ref.ring_cy - h.ring_cy)
        elif al == "below":
            self.move(h, dx=ref.cx - h.cx, dy=(ref.bottom + eff_gap) - h.top)
        elif al == "above":
            self.move(h, dx=ref.cx - h.cx, dy=(ref.top - eff_gap) - h.bottom)
        else:
            raise ValueError(f"Unsupported snap alignment {align!r}.")
        return h

    def pack_compact(
        self,
        targets: Sequence[Union[HandleLike, str]],
        *,
        axis: str = "x",
        gap_bl: float = 0.72,
        gap: Optional[float] = None,
        align: str = "ring_y",
    ) -> List[HandleLike]:
        """Tightly pack a sequence of items along 'x' or 'y' to eliminate dead whitespace."""
        hs = [self.resolve(t) for t in targets]
        if len(hs) < 2:
            return hs
        eff_gap = float(gap) if gap is not None else self.metrics.pt(gap_bl)
        ax = str(axis or "x").strip().lower()
        anchor = hs[0]
        prev = anchor
        for cur in hs[1:]:
            if ax in ("x", "h", "horizontal", "row"):
                dx_m = (prev.right + eff_gap) - cur.left
                dy_m = (
                    (anchor.ring_cy - cur.ring_cy)
                    if align == "ring_y"
                    else ((anchor.cy - cur.cy) if align == "cy" else ((anchor.top - cur.top) if align == "top" else 0.0))
                )
            else:
                dy_m = (prev.bottom + eff_gap) - cur.top
                dx_m = (
                    (anchor.cx - cur.cx)
                    if align in ("cx", "center")
                    else ((anchor.left - cur.left) if align == "left" else 0.0)
                )
            self.move(cur, dx=dx_m, dy=dy_m)
            prev = cur
        return hs

    def sketch_curve(
        self,
        waypoints_bl: Optional[Sequence[Tuple[float, float]]] = None,
        *,
        waypoints_pt: Optional[Sequence[Tuple[float, float]]] = None,
        kind: str = "noe",
        color: str = "#000000",
        dashed: bool = False,
        double_headed: Optional[bool] = None,
        line_width: Optional[float] = None,
        head_size: int = 680,
        label: Optional[str] = None,
        label_offset: float = 9.0,
        label_size: float = 9.0,
        name: Optional[str] = None,
        tags: Optional[Sequence[str]] = None,
    ) -> ItemHandle:
        """Fit a smooth native ChemDraw 3*N cubic Bezier curve through agent-picked BL (or pt) waypoints."""
        from .diagrams import _make_swallowtail_arrowhead, _make_text_spec

        if waypoints_pt is not None:
            pts_pt = [(float(p[0]), float(p[1])) for p in waypoints_pt]
        elif waypoints_bl is not None:
            pts_pt = [(self.metrics.pt(p[0]), self.metrics.pt(p[1])) for p in waypoints_bl]
        else:
            raise ValueError("Canvas.sketch_curve requires waypoints_bl or waypoints_pt.")
        if len(pts_pt) < 2:
            raise ValueError("Canvas.sketch_curve requires at least 2 waypoints.")

        k_low = str(kind or "noe").strip().lower()
        is_dbl = bool(double_headed) if double_headed is not None else (k_low in ("noe", "noesy", "roesy", "double", "curved_double"))
        has_head = k_low not in ("curve", "plain", "line", "spline")
        col_hex = normalize_hex_color(color)
        lw = float(line_width if line_width is not None else 1.40)

        triplets = catmull_rom_to_cdx_triplets(pts_pt)
        head_len, half_w, notch_frac = self.metrics.arrowhead_metrics(head_size)

        # Compute exact start/end secant directions for flush swallowtail arrowheads
        polygons: List[Dict[str, Any]] = []
        p_end = pts_pt[-1]
        p_end_in = triplets[-3]
        d_end = (p_end[0] - p_end_in[0], p_end[1] - p_end_in[1])
        if math.hypot(*d_end) < 1e-3:
            d_end = (pts_pt[-1][0] - pts_pt[-2][0], pts_pt[-1][1] - pts_pt[-2][1])
        len_end = math.hypot(*d_end) or 1.0
        ue_x, ue_y = d_end[0] / len_end, d_end[1] / len_end

        p_start = pts_pt[0]
        p_start_out = triplets[2]
        d_start = (p_start[0] - p_start_out[0], p_start[1] - p_start_out[1])
        if math.hypot(*d_start) < 1e-3:
            d_start = (pts_pt[0][0] - pts_pt[1][0], pts_pt[0][1] - pts_pt[1][1])
        len_start = math.hypot(*d_start) or 1.0
        us_x, us_y = d_start[0] / len_start, d_start[1] / len_start

        if has_head:
            poly_e, notch_e = _make_swallowtail_arrowhead(p_end, (ue_x, ue_y), head_len, half_w, notch_frac=notch_frac)
            polygons.append({"points": poly_e, "fill": col_hex, "fill_opacity": 1.0, "stroke": None, "line_width": 0.0, "closed": True, "layer": "arrow"})
            # Pull terminal anchor flush into swallowtail notch
            shift_ex, shift_ey = notch_e[0] - p_end[0], notch_e[1] - p_end[1]
            triplets[-2] = notch_e
            triplets[-1] = notch_e
            triplets[-3] = (triplets[-3][0] + 0.5 * shift_ex, triplets[-3][1] + 0.5 * shift_ey)
        if has_head and is_dbl:
            poly_s, notch_s = _make_swallowtail_arrowhead(p_start, (us_x, us_y), head_len, half_w, notch_frac=notch_frac)
            polygons.append({"points": poly_s, "fill": col_hex, "fill_opacity": 1.0, "stroke": None, "line_width": 0.0, "closed": True, "layer": "arrow"})
            shift_sx, shift_sy = notch_s[0] - p_start[0], notch_s[1] - p_start[1]
            triplets[0] = notch_s
            triplets[1] = notch_s
            triplets[2] = (triplets[2][0] + 0.5 * shift_sx, triplets[2][1] + 0.5 * shift_sy)

        texts_spec: List[Dict[str, Any]] = []
        if label and str(label).strip():
            mid_p = pts_pt[len(pts_pt) // 2]
            texts_spec.append(_make_text_spec(str(label).strip(), mid_p[0], mid_p[1] - float(label_offset), size=float(label_size), color=col_hex))

        spec = {
            "rects": [],
            "ovals": [],
            "polygons": polygons,
            "curves": [{"points": triplets, "color": col_hex, "line_width": lw, "dashed": bool(dashed)}],
            "lines": [],
            "arrows": [],
            "texts": texts_spec,
            "mols": [],
        }
        return self._spec_to_vector_drawing(spec, name=name, semantic_role="sketch_curve", tags=tags)

    def conflicts(self) -> List[Dict[str, Any]]:
        """Return structured container-overflow and ink-overlap diagnostics across the live canvas."""
        return detect_canvas_conflicts(self._items, bond_length=self.bond_length)

    def sight_overlay(
        self,
        out_png: Union[str, Path],
        *,
        grid_step_bl: float = 1.0,
        show_sites: bool = False,
        show_conflicts: bool = True,
        width_px: int = 1800,
        margin_pt: float = 24.0,
    ) -> Dict[str, Any]:
        """Render a multimodal Visual Sight Overlay PNG with BL grid, item short IDs, and red conflict boxes."""
        import tempfile
        from PIL import Image, ImageDraw, ImageFont

        dst_png = Path(out_png)
        dst_png.parent.mkdir(parents=True, exist_ok=True)
        conflicts_list = self.conflicts() if show_conflicts else []

        all_bbs_pre = [it.bbox() for it in self._items]
        if all_bbs_pre:
            fw_sight = (max(b[2] for b in all_bbs_pre) - min(b[0] for b in all_bbs_pre)) + 2.0 * float(margin_pt)
            fh_sight = (max(b[3] for b in all_bbs_pre) - min(b[1] for b in all_bbs_pre)) + 2.0 * float(margin_pt)
        else:
            fw_sight, fh_sight = 200.0, 140.0

        with tempfile.TemporaryDirectory() as tmp:
            tmp_cdxml = Path(tmp) / "sight_base.cdxml"
            xml_text, page_w, page_h, meta = self._build_cdxml(
                margin_pt=margin_pt,
                frame_width_pt=fw_sight,
                frame_height_pt=fh_sight,
                white_frame=True,
                center_in_frame=False,
            )
            tmp_cdxml.write_text(xml_text, encoding="utf-8")
            vdoc = cdxml_to_vector_doc(tmp_cdxml, pad=0.0)
            base_png = Path(tmp) / "sight_base.png"
            render_png(vdoc, base_png, width_px=int(width_px), pad_px=0)
            base_im = Image.open(base_png).convert("RGBA")

        frame_vr = next(
            (
                it_v
                for it_v in vdoc.items
                if isinstance(it_v, VRect)
                and it_v.fill is None
                and (it_v.stroke or "").upper() == "#FFFFFF"
                and abs((it_v.x2 - it_v.x1) - page_w) < 2.0
                and abs((it_v.y2 - it_v.y1) - page_h) < 2.0
            ),
            None,
        )
        # Crop strictly to the locked white frame so canvas -> pixel mapping is 0.0 px exact!
        if frame_vr is not None and vdoc.width > 0 and vdoc.height > 0:
            raw_sx = base_im.width / float(vdoc.width)
            raw_sy = base_im.height / float(vdoc.height)
            cx0 = max(0, int(round(frame_vr.x1 * raw_sx)))
            cy0 = max(0, int(round(frame_vr.y1 * raw_sy)))
            cx1 = min(base_im.width, int(round(frame_vr.x2 * raw_sx)))
            cy1 = min(base_im.height, int(round(frame_vr.y2 * raw_sy)))
            if cx1 > cx0 and cy1 > cy0:
                base_im = base_im.crop((cx0, cy0, cx1, cy1))

        im_w, im_h = base_im.size
        off_dx = float(meta.get("offset_dx", 0.0))
        off_dy = float(meta.get("offset_dy", 0.0))
        sx = im_w / max(1.0, float(page_w))
        sy = im_h / max(1.0, float(page_h))

        def _c2p(cx_pt: float, cy_pt: float) -> Tuple[float, float]:
            return ((cx_pt + off_dx) * sx, (cy_pt + off_dy) * sy)

        ov = Image.new("RGBA", (im_w, im_h), (0, 0, 0, 0))
        dr = ImageDraw.Draw(ov)
        try:
            font_sm = ImageFont.truetype("arial.ttf", max(12, int(round(11.5 * sx / 2.2))))
            font_xs = ImageFont.truetype("arial.ttf", max(10, int(round(9.5 * sx / 2.2))))
        except Exception:
            font_sm = ImageFont.load_default()
            font_xs = font_sm

        # 1. Subtle BL coordinate grid & ruler ticks (in BL units relative to canvas origin)
        step_pt = max(6.0, float(grid_step_bl) * self.bond_length)
        all_bbs = [it.bbox() for it in self._items]
        min_cx = min((b[0] for b in all_bbs), default=0.0) - self.bond_length
        max_cx = max((b[2] for b in all_bbs), default=100.0) + self.bond_length
        min_cy = min((b[1] for b in all_bbs), default=0.0) - self.bond_length
        max_cy = max((b[3] for b in all_bbs), default=100.0) + self.bond_length

        gx_start = math.floor(min_cx / step_pt) * step_pt
        gy_start = math.floor(min_cy / step_pt) * step_pt
        grid_col = (14, 165, 233, 46)
        tick_col = (2, 132, 199, 175)
        gx = gx_start
        while gx <= max_cx + 1e-3:
            px, _ = _c2p(gx, 0.0)
            if 0 <= px <= im_w:
                dr.line([(px, 0), (px, im_h)], fill=grid_col, width=1)
                bl_idx = round(gx / self.bond_length, 1)
                if abs(bl_idx - round(bl_idx)) < 1e-3 and int(round(bl_idx)) % 2 == 0:
                    dr.text((px + 3, 4), f"{int(round(bl_idx))}BL", fill=tick_col, font=font_xs)
            gx += step_pt
        gy = gy_start
        while gy <= max_cy + 1e-3:
            _, py = _c2p(0.0, gy)
            if 0 <= py <= im_h:
                dr.line([(0, py), (im_w, py)], fill=grid_col, width=1)
                bl_idx = round(gy / self.bond_length, 1)
                if abs(bl_idx - round(bl_idx)) < 1e-3 and int(round(bl_idx)) % 2 == 0:
                    dr.text((4, py + 2), f"{int(round(bl_idx))}BL", fill=tick_col, font=font_xs)
            gy += step_pt

        # 2. Item short-ID pills & optional semantic sites
        items_summary: List[Dict[str, Any]] = []
        for it in self._items:
            bx0, by0, bx1, by1 = it.bbox()
            p0 = _c2p(bx0, by0)
            p1 = _c2p(bx1, by1)
            short_lbl = it.name or it.item_id
            items_summary.append(
                {
                    "id": it.item_id,
                    "name": it.name,
                    "kind": it.kind,
                    "bbox_bl": [
                        round(bx0 / self.bond_length, 2),
                        round(by0 / self.bond_length, 2),
                        round(bx1 / self.bond_length, 2),
                        round(by1 / self.bond_length, 2),
                    ],
                }
            )
            outline_c = (15, 118, 110, 120) if it.kind == "box" else (37, 99, 235, 115)
            dr.rectangle([p0[0], p0[1], p1[0], p1[1]], outline=outline_c, width=1)
            pill_bg = (15, 118, 110, 210) if it.kind == "box" else (30, 64, 175, 205)
            tb = dr.textbbox((0, 0), short_lbl, font=font_xs)
            tw, th = tb[2] - tb[0], tb[3] - tb[1]
            lx = max(2.0, min(im_w - tw - 8.0, p0[0] + 2.0))
            ly = max(2.0, p0[1] - th - 5.0) if it.kind != "box" else max(2.0, p1[1] - th - 5.0)
            dr.rounded_rectangle([lx, ly, lx + tw + 6, ly + th + 4], radius=3, fill=pill_bg)
            dr.text((lx + 3, ly + 1), short_lbl, fill=(255, 255, 255, 255), font=font_xs)

            if show_sites and isinstance(it, _MolItem):
                for rname, nid in (it.mol._role_ids or {}).items():
                    nd = it.mol._nodes.get(nid)
                    if nd is None:
                        continue
                    spx, spy = _c2p(float(nd["x"]), float(nd["y"]))
                    dr.ellipse([spx - 3, spy - 3, spx + 3, spy + 3], fill=(22, 163, 74, 210))
                    dr.text((spx + 4, spy - 6), str(rname), fill=(21, 128, 61, 230), font=font_xs)

        # 3. Prominent red conflict boxes (box overflows & ink overlaps)
        for cf in conflicts_list:
            cb = cf["bbox"]
            cp0 = _c2p(cb[0] - 3.0, cb[1] - 3.0)
            cp1 = _c2p(cb[2] + 3.0, cb[3] + 3.0)
            dr.rectangle([cp0[0], cp0[1], cp1[0], cp1[1]], fill=(220, 38, 38, 38), outline=(220, 38, 38, 240), width=3)
            tag_txt = f"{'OVERFLOW' if cf['kind'] == 'box_overflow' else 'OVERLAP'}: {' x '.join(cf['names'])}"
            tb_c = dr.textbbox((0, 0), tag_txt, font=font_sm)
            cw_t, ch_t = tb_c[2] - tb_c[0], tb_c[3] - tb_c[1]
            tx = max(4.0, min(im_w - cw_t - 12.0, cp0[0]))
            ty = max(4.0, cp0[1] - ch_t - 8.0)
            dr.rounded_rectangle([tx, ty, tx + cw_t + 8, ty + ch_t + 5], radius=3, fill=(220, 38, 38, 235))
            dr.text((tx + 4, ty + 2), tag_txt, fill=(255, 255, 255, 255), font=font_sm)

        # 4. Prominent magenta/purple human pinpoint review notes (open only)
        open_notes: List[Dict[str, Any]] = [
            n for n in (self.review_notes or []) if isinstance(n, dict) and str(n.get("status", "open")) == "open"
        ]
        for idx_n, note_obj in enumerate(open_notes, start=1):
            nid_lbl = str(note_obj.get("id") or f"n{idx_n}")
            nb_pt: Optional[Tuple[float, float, float, float]] = None
            bb_bl = note_obj.get("bbox_bl")
            if isinstance(bb_bl, (list, tuple)) and len(bb_bl) == 4:
                nb_pt = (
                    float(bb_bl[0]) * self.bond_length,
                    float(bb_bl[1]) * self.bond_length,
                    float(bb_bl[2]) * self.bond_length,
                    float(bb_bl[3]) * self.bond_length,
                )
            elif note_obj.get("target"):
                try:
                    t_item = self.resolve(str(note_obj["target"]))._item
                    nb_pt = t_item.bbox()
                except Exception:
                    nb_pt = None
            elif isinstance(note_obj.get("point_bl"), (list, tuple)) and len(note_obj["point_bl"]) == 2:
                px_b, py_b = float(note_obj["point_bl"][0]) * self.bond_length, float(note_obj["point_bl"][1]) * self.bond_length
                rad_b = 0.55 * self.bond_length
                nb_pt = (px_b - rad_b, py_b - rad_b, px_b + rad_b, py_b + rad_b)

            if nb_pt is not None:
                np0 = _c2p(nb_pt[0] - 4.0, nb_pt[1] - 4.0)
                np1 = _c2p(nb_pt[2] + 4.0, nb_pt[3] + 4.0)
                dr.rectangle([np0[0], np0[1], np1[0], np1[1]], fill=(147, 51, 234, 34), outline=(147, 51, 234, 245), width=3)
                instr_s = str(note_obj.get("instruction") or "").strip()
                short_instr = (instr_s[:26] + "...") if len(instr_s) > 29 else instr_s
                tag_n = f"NOTE #{nid_lbl}: {short_instr}" if short_instr else f"NOTE #{nid_lbl}"
                tb_n = dr.textbbox((0, 0), tag_n, font=font_sm)
                nw_t, nh_t = tb_n[2] - tb_n[0], tb_n[3] - tb_n[1]
                ntx = max(4.0, min(im_w - nw_t - 12.0, np0[0]))
                nty = max(4.0, min(im_h - nh_t - 8.0, np1[1] + 4.0))
                dr.rounded_rectangle([ntx, nty, ntx + nw_t + 8, nty + nh_t + 5], radius=4, fill=(126, 34, 206, 238))
                dr.text((ntx + 4, nty + 2), tag_n, fill=(255, 255, 255, 255), font=font_sm)

        composed = Image.alpha_composite(base_im, ov).convert("RGB")
        composed.save(dst_png, dpi=(220, 220))
        return {
            "sight_png": str(dst_png),
            "conflict_count": len(conflicts_list),
            "conflicts": conflicts_list,
            "open_review_count": len(open_notes),
            "review_notes": copy.deepcopy(open_notes),
            "reference_image": copy.deepcopy(self.reference_image),
            "items": items_summary,
        }

    def set_reference_image(
        self,
        image_path: Union[str, Path],
        *,
        opacity: float = 0.32,
        visible: bool = True,
        mode: str = "overlay",
        note: str = "",
    ) -> Dict[str, Any]:
        """Attach a source screenshot reference image onto live truth (excluded from final CDX/PNG exports)."""
        self.reference_image = {
            "path": str(Path(image_path).expanduser().resolve()),
            "opacity": max(0.05, min(0.95, float(opacity))),
            "visible": bool(visible),
            "mode": str(mode or "overlay"),
            "note": str(note or ""),
        }
        return copy.deepcopy(self.reference_image)

    def clear_reference_image(self) -> None:
        self.reference_image = None

    def add_review_note(
        self,
        instruction: str,
        *,
        target: Optional[str] = None,
        bbox_bl: Optional[Sequence[float]] = None,
        point_bl: Optional[Sequence[float]] = None,
        kind: str = "box",
        strokes_bl: Optional[Sequence[Sequence[Sequence[float]]]] = None,
        arrow_bl: Optional[Dict[str, Any]] = None,
        category: str = "layout_balance",
        scope: str = "this_figure_only",
        author: str = "human",
        note_id: Optional[str] = None,
    ) -> Dict[str, Any]:
        """Attach a tracing-paper human annotation (box, freehand sketch, or sketch arrow) onto live Canvas truth."""
        from datetime import datetime

        instr = str(instruction or "").strip()
        if not instr:
            raise ValueError("Review note instruction cannot be empty.")
        existing_ids = {str(n.get("id")) for n in self.review_notes if isinstance(n, dict)}
        if note_id and str(note_id) not in existing_ids:
            nid = str(note_id)
        else:
            seq = len(self.review_notes) + 1
            while f"n{seq}" in existing_ids:
                seq += 1
            nid = f"n{seq}"

        norm_kind = str(kind or "box").strip().lower()
        if norm_kind not in ("box", "freehand", "arrow"):
            norm_kind = "box"

        clean_strokes: Optional[List[List[List[float]]]] = None
        if strokes_bl:
            clean_strokes = []
            for st in strokes_bl:
                pts_clean = [[round(float(p[0]), 3), round(float(p[1]), 3)] for p in st if len(p) >= 2]
                if len(pts_clean) >= 2:
                    clean_strokes.append(pts_clean)
            if not clean_strokes:
                clean_strokes = None

        clean_arrow: Optional[Dict[str, Any]] = None
        if isinstance(arrow_bl, dict) and arrow_bl.get("from") and arrow_bl.get("to"):
            clean_arrow = {
                "from": [round(float(arrow_bl["from"][0]), 3), round(float(arrow_bl["from"][1]), 3)],
                "to": [round(float(arrow_bl["to"][0]), 3), round(float(arrow_bl["to"][1]), 3)],
            }
            if arrow_bl.get("via") and len(arrow_bl["via"]) >= 2:
                clean_arrow["via"] = [round(float(arrow_bl["via"][0]), 3), round(float(arrow_bl["via"][1]), 3)]

        resolved_bbox_bl: Optional[List[float]] = None
        if bbox_bl is not None and len(bbox_bl) == 4:
            x0, y0, x1, y1 = [float(v) for v in bbox_bl]
            resolved_bbox_bl = [round(min(x0, x1), 2), round(min(y0, y1), 2), round(max(x0, x1), 2), round(max(y0, y1), 2)]
        elif clean_strokes:
            all_xs = [p[0] for st in clean_strokes for p in st]
            all_ys = [p[1] for st in clean_strokes for p in st]
            resolved_bbox_bl = [round(min(all_xs), 2), round(min(all_ys), 2), round(max(all_xs), 2), round(max(all_ys), 2)]
        elif clean_arrow:
            pts_a = [clean_arrow["from"], clean_arrow["to"]] + ([clean_arrow["via"]] if "via" in clean_arrow else [])
            resolved_bbox_bl = [
                round(min(p[0] for p in pts_a), 2),
                round(min(p[1] for p in pts_a), 2),
                round(max(p[0] for p in pts_a), 2),
                round(max(p[1] for p in pts_a), 2),
            ]
        elif target:
            try:
                it = self.resolve(str(target))._item
                bx0, by0, bx1, by1 = it.bbox()
                bl = max(1.0, float(self.bond_length))
                resolved_bbox_bl = [round(bx0 / bl, 2), round(by0 / bl, 2), round(bx1 / bl, 2), round(by1 / bl, 2)]
            except Exception:
                resolved_bbox_bl = None

        pt_bl_clean: Optional[List[float]] = None
        if point_bl is not None and len(point_bl) == 2:
            pt_bl_clean = [round(float(point_bl[0]), 2), round(float(point_bl[1]), 2)]

        entry: Dict[str, Any] = {
            "id": nid,
            "kind": norm_kind,
            "status": "open",
            "target": str(target).strip() if target else None,
            "bbox_bl": resolved_bbox_bl,
            "point_bl": pt_bl_clean,
            "strokes_bl": clean_strokes,
            "arrow_bl": clean_arrow,
            "instruction": instr,
            "category": str(category or "layout_balance").strip().lower(),
            "scope": str(scope or "this_figure_only").strip().lower(),
            "author": str(author or "human"),
            "created_at": datetime.now().astimezone().isoformat(timespec="seconds"),
            "resolved_at": None,
            "resolution": None,
        }
        self.review_notes.append(entry)
        return copy.deepcopy(entry)

    def list_review_notes(self, *, status: Optional[str] = None) -> List[Dict[str, Any]]:
        """Return pinpoint human review notes stored in this Canvas truth."""
        out: List[Dict[str, Any]] = []
        for n in self.review_notes:
            if not isinstance(n, dict):
                continue
            if status and str(n.get("status", "open")) != status:
                continue
            out.append(copy.deepcopy(n))
        return out

    def resolve_review_note(
        self,
        note_id: str,
        *,
        resolution: str = "",
        status: str = "resolved",
    ) -> Dict[str, Any]:
        """Mark a human review note as resolved (or reopen it) inside this Canvas truth."""
        from datetime import datetime

        nid = str(note_id).strip().lstrip("#")
        for n in self.review_notes:
            if isinstance(n, dict) and str(n.get("id")) == nid:
                n["status"] = str(status)
                n["resolution"] = str(resolution or "").strip() or n.get("resolution")
                n["resolved_at"] = datetime.now().astimezone().isoformat(timespec="seconds") if status == "resolved" else None
                return copy.deepcopy(n)
        raise KeyError(f"Review note {note_id!r} not found.")

    def delete_review_note(self, note_id: str) -> bool:
        """Delete a review note by ID from this Canvas truth."""
        nid = str(note_id).strip().lstrip("#")
        before = len(self.review_notes)
        self.review_notes = [n for n in self.review_notes if not (isinstance(n, dict) and str(n.get("id")) == nid)]
        return len(self.review_notes) < before

    def save(
        self,
        out_cdxml: Union[str, Path],
        *,
        emit_cdx: bool = True,
        emit_png: bool = True,
        emit_svg: bool = False,
        emit_doc: bool = False,
        emit_sight: bool = False,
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

        sight_info: Optional[Dict[str, Any]] = None
        if emit_sight:
            try:
                sight_info = self.sight_overlay(
                    dst.with_name(f"{dst.stem}_sight.png"),
                    width_px=min(int(width_px or 1800), 1800),
                    margin_pt=margin_pt,
                )
            except Exception as exc:
                warnings.append(f"Sight overlay skipped: {exc}")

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
        if sight_info is not None:
            out["sight_png"] = sight_info["sight_png"]
            out["conflicts"] = sight_info["conflicts"]
            out["conflict_count"] = sight_info["conflict_count"]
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
