"""ChemSmith Pro Universal Element Freedom Engine (v0.9.3).

Gives both human chemists and AI Agents full ChemDraw-level parametric freedom over EVERY
element and sub-element on the canvas — never trapped inside rigid black-box templates:

1. `transform_item`:
   Uniform scale, independent width/height stretch (`scale_x`, `scale_y`, `width_bl`, `height_bl`),
   arbitrary rotation (`rotate_deg`), horizontal/vertical flip (`flip_h`, `flip_v`), and anchor-pinned
   resizing across ALL 11 canvas item types (`mol`, `arrow`, `curved_arrow`, `text`, `box`, `bracket`,
   `divider`, `sphere`, `table`, `image`, and every composite `vector_drawing`).

2. `style_item`:
   Independent control of stroke thickness (`line_width` / `line_width_scale`), `bold_width`,
   stroke/fill colors, `fill_opacity`, `dashed`, one-click publication `monochrome` (pure B&W) or
   `grayscale` conversion, typography (`font_size`, `bold`, `italic`, `just`), AND fully decoupled
   arrow geometry (`head_size`, `head_width`, `head_center_size`, `head_type`, `tail_type`,
   `arrow_style`, `length_bl` / `length_scale`, endpoint nudges, `bend_bl` / `angular_size`).
   Supports e.g. "small sharp arrowhead + thick shaft" natively with zero Python workarounds!

3. `inspect_parts` / `edit_part` / `explode_item`:
   Inspect, surgically edit (without ungrouping), or break apart (`explode_item`, equivalent to
   ChemDraw Object -> Ungroup) any composite `_VectorDrawingItem` down to individual lines, curves,
   polygons/arrowheads, ovals, rectangles, embedded arrows, and text labels.
"""

from __future__ import annotations

import copy
import math
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .reaction_workflow import _unique_name
from .snap_align import _item_bbox, _unwrap_item
from .surgical import _get_mol_item, _mol_adjacency, _resolve_atom_ref
from .top_journal_primitives import _find_bond_by_ref, make_vector_text, register_canvas_item
from .workbench.canvas import (
    Canvas,
    ItemHandle,
    _ArrowItem,
    _BoxItem,
    _BracketItem,
    _CurvedArrowItem,
    _DividerItem,
    _ImageItem,
    _MolItem,
    _SphereItem,
    _TableItem,
    _TextItem,
    _VectorDrawingItem,
)
from .workbench.mol import _DEFAULT_BL
from .workbench.rich import RichSpan, normalize_font_name, normalize_hex_color, parse_workbench_text

__all__ = [
    "JOURNAL_PALETTES",
    "transform_item",
    "style_item",
    "edit_bond",
    "edit_atom",
    "doc_settings",
    "copy_style",
    "draw_primitive",
    "edit_vertices",
    "inspect_parts",
    "edit_part",
    "explode_item",
]

# Publication color palettes for one-click palette remapping (beyond ChemDraw!)
JOURNAL_PALETTES: Dict[str, List[str]] = {
    "jacs_morandi": ["#17497B", "#B83227", "#1E6B45", "#B96A00", "#5B3E8C", "#475569"],
    "nature_blue_orange": ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#334155"],
    "angew_crimson_slate": ["#B83227", "#0F172A", "#1D4ED8", "#0D9488", "#D97706", "#64748B"],
    "okabe_ito": ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9"],
}


# ---------------------------------------------------------------------------
# Color & Geometry Helpers
# ---------------------------------------------------------------------------

def _is_color_present(val: Any) -> bool:
    s = str(val or "").strip().lower()
    return bool(s) and s not in ("none", "transparent", "null")


def _color_luma(hex_col: str) -> float:
    hx = normalize_hex_color(hex_col, default="#000000").lstrip("#")
    r, g, b = int(hx[0:2], 16), int(hx[2:4], 16), int(hx[4:6], 16)
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def _to_grayscale_hex(val: Any) -> Any:
    if not _is_color_present(val):
        return val
    y = int(round(max(0.0, min(255.0, _color_luma(str(val))))))
    return f"#{y:02X}{y:02X}{y:02X}"


def _to_monochrome_hex(val: Any, *, is_fill: bool = False) -> Any:
    """Convert any color cleanly into crisp publication black-and-white (#000000 / #FFFFFF)."""
    if not _is_color_present(val):
        return val
    hx = normalize_hex_color(str(val), default="#000000")
    luma = _color_luma(hx)
    if luma >= 246.0:
        return "#FFFFFF"
    if is_fill:
        # Pastel / tinted fills become crisp white; deep solid fills (like arrowheads/beads) become pure black
        return "#FFFFFF" if luma >= 150.0 else "#000000"
    return "#000000"


def _palette_remap_hex(val: Any, palette_cols: Sequence[str], cache: Dict[str, str]) -> Any:
    """Consistently map chromatic colors onto a publication palette while preserving pure black/white/grays AND pastel fill lightness."""
    if not _is_color_present(val):
        return val
    hx = normalize_hex_color(str(val), default="#000000")
    raw = hx.lstrip("#")
    r, g, b = int(raw[0:2], 16), int(raw[2:4], 16), int(raw[4:6], 16)
    # Keep neutral black/white/grays untouched so molecular backbones and frames stay crisp!
    if max(r, g, b) - min(r, g, b) <= 18:
        return hx
    luma = 0.2126 * r + 0.7152 * g + 0.0722 * b
    if hx not in cache:
        base_hex = palette_cols[len(cache) % len(palette_cols)]
        if luma >= 185.0:
            # Preserve soft pastel lightness for tinted fills so foreground text stays readable!
            br = base_hex.lstrip("#")
            pr, pg, pb = int(br[0:2], 16), int(br[2:4], 16), int(br[4:6], 16)
            blend = 0.80  # 80% white + 20% target hue -> clean publication tint
            tr = int(round(pr + (255 - pr) * blend))
            tg = int(round(pg + (255 - pg) * blend))
            tb = int(round(pb + (255 - pb) * blend))
            cache[hx] = f"#{tr:02X}{tg:02X}{tb:02X}"
        else:
            cache[hx] = base_hex
    return cache[hx]


def _resolve_targets(wb: Canvas, target: Union[str, Dict[str, Any], Sequence[Any], ItemHandle]) -> List[Any]:
    if isinstance(target, dict):
        # Semantic batch selector: {"kind": "arrow", "color": "#DC2626", "role": ..., "tag": ...}
        want_kind = str(target.get("kind") or target.get("type") or "").strip().lower()
        want_role = str(target.get("role") or target.get("semantic_role") or "").strip().lower()
        want_tag = str(target.get("tag") or "").strip().lower()
        want_col = normalize_hex_color(target["color"]) if target.get("color") else None
        out_d: List[Any] = []
        for it in wb._items:
            if want_kind and str(it.kind).lower() != want_kind:
                continue
            if want_role and want_role not in str(getattr(it, "semantic_role", "") or "").lower():
                continue
            if want_tag and want_tag not in [str(t).lower() for t in (getattr(it, "tags", None) or ())]:
                continue
            if want_col:
                it_c = getattr(it, "color", None) or (it.dominant_color() if isinstance(it, _TextItem) else getattr(it, "border", None))
                if not it_c or normalize_hex_color(it_c) != want_col:
                    continue
            out_d.append(it)
        return out_d
    if isinstance(target, str):
        s = target.strip()
        sl = s.lower()
        if sl in ("all", "*", "__all__"):
            return list(wb._items)
        if sl.startswith("all:"):
            sub_k = sl.split(":", 1)[1].strip()
            alias_k = {"mols": "mol", "arrows": "arrow", "texts": "text", "boxes": "box", "brackets": "bracket", "vectors": "vector_drawing"}
            sub_k = alias_k.get(sub_k, sub_k)
            return [it for it in wb._items if str(it.kind).lower() == sub_k]
        h = wb.resolve(s)
        return list(h._collect_items()) if hasattr(h, "_collect_items") else [_unwrap_item(h)]
    if isinstance(target, (list, tuple, set)):
        out: List[Any] = []
        seen: set = set()
        for t in target:
            for it in _resolve_targets(wb, t):
                if id(it) not in seen:
                    seen.add(id(it))
                    out.append(it)
        return out
    if hasattr(target, "_collect_items"):
        return list(target._collect_items())
    return [_unwrap_item(target)]


def _anchor_point(bbox: Tuple[float, float, float, float], anchor: str) -> Tuple[float, float]:
    x0, y0, x1, y1 = bbox
    cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
    ak = str(anchor or "center").strip().lower().replace("-", "_").replace(" ", "_")
    mapping = {
        "center": (cx, cy),
        "c": (cx, cy),
        "top_left": (x0, y0),
        "nw": (x0, y0),
        "top": (cx, y0),
        "n": (cx, y0),
        "top_right": (x1, y0),
        "ne": (x1, y0),
        "left": (x0, cy),
        "w": (x0, cy),
        "right": (x1, cy),
        "e": (x1, cy),
        "bottom_left": (x0, y1),
        "sw": (x0, y1),
        "bottom": (cx, y1),
        "s": (cx, y1),
        "bottom_right": (x1, y1),
        "se": (x1, y1),
    }
    return mapping.get(ak, (cx, cy))


def _make_affine(
    ax: float,
    ay: float,
    sx: float,
    sy: float,
    rot_deg: float,
    skew_x_deg: float = 0.0,
    skew_y_deg: float = 0.0,
):
    rad = math.radians(float(rot_deg))
    cs, sn = math.cos(rad), math.sin(rad)
    tx = math.tan(math.radians(max(-75.0, min(75.0, float(skew_x_deg)))))
    ty = math.tan(math.radians(max(-75.0, min(75.0, float(skew_y_deg)))))

    def xform(px: float, py: float) -> Tuple[float, float]:
        lx0 = (float(px) - ax) * sx
        ly0 = (float(py) - ay) * sy
        # Optional perspective skew (beyond ChemDraw!)
        lx = lx0 + ly0 * tx
        ly = ly0 + lx0 * ty
        rx = lx * cs - ly * sn
        ry = lx * sn + ly * cs
        return (ax + rx, ay + ry)

    return xform


def _circle_from_3pts(
    p1: Tuple[float, float],
    pm: Tuple[float, float],
    p2: Tuple[float, float],
) -> Optional[Tuple[float, float, float, float]]:
    """Fit a circular arc (cx, cy, radius, angular_size_deg) passing strictly from p1 through pm to p2."""
    x1, y1 = p1
    x2, y2 = pm
    x3, y3 = p2
    d = 2.0 * (x1 * (y2 - y3) + x2 * (y3 - y1) + x3 * (y1 - y2))
    if abs(d) < 1e-5:
        return None
    ux = ((x1 * x1 + y1 * y1) * (y2 - y3) + (x2 * x2 + y2 * y2) * (y3 - y1) + (x3 * x3 + y3 * y3) * (y1 - y2)) / d
    uy = ((x1 * x1 + y1 * y1) * (x3 - x2) + (x2 * x2 + y2 * y2) * (x1 - x3) + (x3 * x3 + y3 * y3) * (x2 - x1)) / d
    r = math.hypot(x1 - ux, y1 - uy)
    if r < 1.0 or r > 1e5:
        return None
    a1 = math.atan2(y1 - uy, x1 - ux)
    am = math.atan2(y2 - uy, x2 - ux)
    a3 = math.atan2(y3 - uy, x3 - ux)
    # Check whether clockwise (increasing angle in screen Y-down) passes through am before a3
    cw_1m = (am - a1) % (2.0 * math.pi)
    cw_13 = (a3 - a1) % (2.0 * math.pi)
    if cw_1m < cw_13:
        ang_deg = -math.degrees(cw_13)
    else:
        ccw_13 = (a1 - a3) % (2.0 * math.pi)
        ang_deg = math.degrees(ccw_13)
    return (ux, uy, r, ang_deg)


def _rebuild_curved_arrow_arc(
    it: _CurvedArrowItem,
    tail: Tuple[float, float],
    head: Tuple[float, float],
    bend_pt: float,
) -> None:
    """Recompute circular arc geometry of a `_CurvedArrowItem` from (tail, head, signed bend sagitta)."""
    x1, y1 = float(tail[0]), float(tail[1])
    x2, y2 = float(head[0]), float(head[1])
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy)
    if L < 1e-4:
        return
    mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
    nx, ny = dy / L, -dx / L
    # Cap sagitta to <= 0.46 * chord so short arrows stay crisp ChemDraw arcs (< 170 deg) instead of curling into loops
    h = max(1.5, min(abs(float(bend_pt)), 0.46 * L))
    sgn = 1.0 if float(bend_pt) >= 0.0 else -1.0
    R = (L * L) / (8.0 * h) + 0.5 * h
    d = R - h
    cx = mx - sgn * d * nx
    cy = my - sgn * d * ny
    t0 = math.atan2(y1 - cy, x1 - cx)
    t1 = math.atan2(y2 - cy, x2 - cx)
    if sgn >= 0.0:
        ang_deg = -math.degrees((t1 - t0) % (2.0 * math.pi))
    else:
        ang_deg = math.degrees((t0 - t1) % (2.0 * math.pi))
    it.tail = (x1, y1)
    it.head = (x2, y2)
    it.center = (cx, cy)
    it.radius = R
    it.angular_size = ang_deg


def _is_arrowhead_polygon(p: Dict[str, Any]) -> bool:
    """Heuristic identifying filled vector arrowhead polygons (3-4 vertex solid filled polygons with no stroke)."""
    pts = p.get("points") or ()
    if not (3 <= len(pts) <= 4):
        return False
    if not bool(p.get("closed", True)):
        return False
    if not _is_color_present(p.get("fill")):
        return False
    if _is_color_present(p.get("stroke")) and float(p.get("line_width", 0.0)) > 0.05:
        return False
    xs = [float(pt[0]) for pt in pts]
    ys = [float(pt[1]) for pt in pts]
    span = max(max(xs) - min(xs), max(ys) - min(ys))
    return span <= 24.0


def _scale_polygon_around_tip(p: Dict[str, Any], sx: float, sy: float) -> None:
    """Scale an arrowhead polygon around its tip (vertex 0) or centroid."""
    pts = list(p.get("points") or ())
    if len(pts) < 3:
        return
    if _is_arrowhead_polygon(p):
        # Tip is vertex 0, direction from tail-center toward tip
        tx, ty = float(pts[0][0]), float(pts[0][1])
        bx = sum(float(pt[0]) for pt in pts[1:]) / float(len(pts) - 1)
        by = sum(float(pt[1]) for pt in pts[1:]) / float(len(pts) - 1)
        dx, dy = tx - bx, ty - by
        L = max(1e-4, math.hypot(dx, dy))
        ux, uy = dx / L, dy / L
        px, py = -uy, ux
        new_pts = []
        for x, y in pts:
            vx, vy = float(x) - tx, float(y) - ty
            along = vx * ux + vy * uy
            perp = vx * px + vy * py
            nx = tx + (along * sx) * ux + (perp * sy) * px
            ny = ty + (along * sx) * uy + (perp * sy) * py
            new_pts.append((nx, ny))
        p["points"] = new_pts
    else:
        cx = sum(float(pt[0]) for pt in pts) / float(len(pts))
        cy = sum(float(pt[1]) for pt in pts) / float(len(pts))
        p["points"] = [(cx + (float(x) - cx) * sx, cy + (float(y) - cy) * sy) for x, y in pts]


# ---------------------------------------------------------------------------
# 1. Universal Geometry Transform (`transform_item`)
# ---------------------------------------------------------------------------

def _transform_mol_obj(
    mol: Any,
    xform,
    *,
    sx: float,
    sy: float,
    rot_deg: float,
    scale_stroke: bool,
    scale_text: bool,
) -> None:
    for nd in mol._nodes.values():
        nx, ny = xform(float(nd["x"]), float(nd["y"]))
        nd["x"] = round(nx, 3)
        nd["y"] = round(ny, 3)
        if sx < 0.0:
            lj = str(nd.get("label_just") or "")
            if lj == "Left":
                nd["label_just"] = "Right"
            elif lj == "Right":
                nd["label_just"] = "Left"
            lo = nd.get("label_offset")
            if isinstance(lo, (list, tuple)) and len(lo) == 2:
                nd["label_offset"] = (-float(lo[0]), float(lo[1]))
    avg_sc = math.sqrt(max(1e-4, abs(sx * sy)))
    if abs(avg_sc - 1.0) > 1e-3:
        mol.bond_length = max(4.0, float(mol.bond_length or _DEFAULT_BL) * avg_sc)
        if scale_text:
            mol.label_size = max(4.5, float(mol.label_size or 10.0) * avg_sc)
        if scale_stroke and getattr(mol, "line_width", None):
            mol.line_width = max(0.3, float(mol.line_width) * avg_sc)
    # Mirror stereo wedges AND ring double-bond sides when reflection flips handedness (sx * sy < 0)
    if sx * sy < 0.0:
        swap_map = {
            "WedgeBegin": "WedgedHashBegin",
            "WedgedHashBegin": "WedgeBegin",
            "WedgeEnd": "WedgedHashEnd",
            "WedgedHashEnd": "WedgeEnd",
        }
        for b in mol._bonds:
            d = str(b.get("display") or "")
            if d in swap_map:
                b["display"] = swap_map[d]
            dp = str(b.get("double_position") or "").strip().lower()
            if dp == "left":
                b["double_position"] = "Right"
            elif dp == "right":
                b["double_position"] = "Left"
    # Transform all attached molecular decorations (3D sphere caps, orbitals, highlights, lines, counterions, brackets)
    for dec in getattr(mol, "_decorations", ()) or ():
        if not isinstance(dec, dict):
            continue
        if "x" in dec and "y" in dec:
            dx_n, dy_n = xform(float(dec["x"]), float(dec["y"]))
            dec["x"] = round(dx_n, 3)
            dec["y"] = round(dy_n, 3)
        if "x1" in dec and "y1" in dec:
            x1_n, y1_n = xform(float(dec["x1"]), float(dec["y1"]))
            dec["x1"] = round(x1_n, 3)
            dec["y1"] = round(y1_n, 3)
        if "x2" in dec and "y2" in dec:
            x2_n, y2_n = xform(float(dec["x2"]), float(dec["y2"]))
            dec["x2"] = round(x2_n, 3)
            dec["y2"] = round(y2_n, 3)
        if "tip_x" in dec and "tip_y" in dec:
            tx_n, ty_n = xform(float(dec["tip_x"]), float(dec["tip_y"]))
            dec["tip_x"] = round(tx_n, 3)
            dec["tip_y"] = round(ty_n, 3)
        if isinstance(dec.get("points"), list):
            dec["points"] = [tuple(round(v, 3) for v in xform(float(pt[0]), float(pt[1]))) for pt in dec["points"]]
        if abs(avg_sc - 1.0) > 1e-3:
            if "rx" in dec:
                dec["rx"] = round(float(dec["rx"]) * abs(sx), 3)
            if "ry" in dec:
                dec["ry"] = round(float(dec["ry"]) * abs(sy), 3)
            if "radius" in dec:
                dec["radius"] = round(float(dec["radius"]) * avg_sc, 3)
        if sx < 0.0 and dec.get("kind") == "text_symbol":
            jd = str(dec.get("just") or "")
            if jd == "Left":
                dec["just"] = "Right"
            elif jd == "Right":
                dec["just"] = "Left"
    mol._stamp_recipe = None


def transform_item(
    wb: Canvas,
    target: Union[str, Dict[str, Any], Sequence[Any], ItemHandle],
    *,
    scale: Optional[float] = None,
    scale_x: Optional[float] = None,
    scale_y: Optional[float] = None,
    width_bl: Optional[float] = None,
    height_bl: Optional[float] = None,
    rotate_deg: float = 0.0,
    skew_x_deg: float = 0.0,
    skew_y_deg: float = 0.0,
    flip_h: bool = False,
    flip_v: bool = False,
    dx_bl: float = 0.0,
    dy_bl: float = 0.0,
    anchor: str = "center",
    scale_stroke: bool = False,
    scale_text: Optional[bool] = None,
) -> Dict[str, Any]:
    """Freely resize (uniform OR independent width/height), rotate, skew, or mirror ANY element(s) on the canvas."""
    items = _resolve_targets(wb, target)
    if not items:
        raise ValueError(f"No canvas items resolved for target {target!r}.")

    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    bbs = [_item_bbox(it) for it in items]
    u_bb = (
        min(b[0] for b in bbs),
        min(b[1] for b in bbs),
        max(b[2] for b in bbs),
        max(b[3] for b in bbs),
    )
    cur_w = max(1e-3, u_bb[2] - u_bb[0])
    cur_h = max(1e-3, u_bb[3] - u_bb[1])

    sx = float(scale if scale is not None else 1.0)
    sy = float(scale if scale is not None else 1.0)
    if scale_x is not None:
        sx = float(scale_x)
    if scale_y is not None:
        sy = float(scale_y)
    if width_bl is not None and float(width_bl) > 0.0:
        sx = (float(width_bl) * bl) / cur_w
    if height_bl is not None and float(height_bl) > 0.0:
        sy = (float(height_bl) * bl) / cur_h
    if flip_h:
        sx = -sx
    if flip_v:
        sy = -sy

    if abs(sx) < 0.02 or abs(sy) < 0.02:
        raise ValueError("Scale factor magnitude must be >= 0.02.")

    ax, ay = _anchor_point(u_bb, anchor)
    tx_pt = float(dx_bl) * bl
    ty_pt = float(dy_bl) * bl
    _base_xform = _make_affine(ax, ay, sx, sy, float(rotate_deg), float(skew_x_deg), float(skew_y_deg))
    if abs(tx_pt) > 1e-6 or abs(ty_pt) > 1e-6:
        def xform(x: float, y: float) -> Tuple[float, float]:
            nx, ny = _base_xform(x, y)
            return (nx + tx_pt, ny + ty_pt)
    else:
        xform = _base_xform
    avg_sc = math.sqrt(abs(sx * sy))
    is_uniform = abs(abs(sx) - abs(sy)) < 0.02
    eff_scale_text = bool(is_uniform and abs(avg_sc - 1.0) > 1e-3) if scale_text is None else bool(scale_text)
    has_rot = abs(float(rotate_deg) % 360.0) > 1e-3 or abs(float(skew_x_deg)) > 1e-3 or abs(float(skew_y_deg)) > 1e-3

    transformed: List[str] = []
    skipped_locked: List[str] = []

    for it in items:
        if getattr(it, "locked", False):
            skipped_locked.append(str(it.name or it.item_id))
            continue

        if isinstance(it, _MolItem):
            _transform_mol_obj(
                it.mol, xform, sx=sx, sy=sy, rot_deg=float(rotate_deg),
                scale_stroke=scale_stroke, scale_text=eff_scale_text,
            )

        elif isinstance(it, _TextItem):
            nx, ny = xform(it.x, it.y)
            it.translate(nx - it.x, ny - it.y)
            if abs(float(rotate_deg)) > 1e-3:
                it.rotation = (float(getattr(it, "rotation", 0.0) or 0.0) + float(rotate_deg)) % 360.0
            if eff_scale_text or (abs(avg_sc - 1.0) > 1e-3 and len(items) == 1):
                it.set_size(max(4.0, float(it.size) * avg_sc))

        elif isinstance(it, _ArrowItem):
            for sh in it.shafts:
                sh["tail"] = xform(sh["tail"][0], sh["tail"][1])
                sh["head"] = xform(sh["head"][0], sh["head"][1])
                if scale_stroke and sh.get("line_width"):
                    sh["line_width"] = max(0.3, float(sh["line_width"]) * avg_sc)
            it.cross_lines = [
                (*xform(x1, y1), *xform(x2, y2), col, max(0.3, lw * avg_sc) if scale_stroke else lw)
                for x1, y1, x2, y2, col, lw in it.cross_lines
            ]
            for bd in it.badges:
                bx, by = xform(bd["x"], bd["y"])
                bd["x"], bd["y"] = bx, by
                bd["rx"] = float(bd["rx"]) * abs(sx)
                bd["ry"] = float(bd["ry"]) * abs(sy)
            for lb in it.labels:
                lx, ly = xform(lb.x, lb.y)
                lb.translate(lx - lb.x, ly - lb.y)
                if eff_scale_text:
                    lb.set_size(max(4.0, float(lb.size) * avg_sc))
            if scale_stroke:
                it.line_width = max(0.3, float(it.line_width) * avg_sc)

        elif isinstance(it, _CurvedArrowItem):
            old_mid = it.point(0.5)
            nt = xform(it.tail[0], it.tail[1])
            nm = xform(old_mid[0], old_mid[1])
            nh = xform(it.head[0], it.head[1])
            fitted = _circle_from_3pts(nt, nm, nh)
            if fitted is not None:
                it.tail = nt
                it.head = nh
                it.center = (fitted[0], fitted[1])
                it.radius = fitted[2]
                it.angular_size = fitted[3]
            else:
                it.tail = nt
                it.head = nh
                it.center = xform(it.center[0], it.center[1])
                it.radius = max(2.0, it.radius * avg_sc)
                if sx * sy < 0.0:
                    it.angular_size = -it.angular_size
            if sx * sy < 0.0:
                if it.head_type == "HalfLeft":
                    it.head_type = "HalfRight"
                elif it.head_type == "HalfRight":
                    it.head_type = "HalfLeft"
            for bd in it.badges:
                bx, by = xform(bd["x"], bd["y"])
                bd["x"], bd["y"] = bx, by
            for lb in it.labels:
                lx, ly = xform(lb.x, lb.y)
                lb.translate(lx - lb.x, ly - lb.y)
                if eff_scale_text:
                    lb.set_size(max(4.0, float(lb.size) * avg_sc))
            if scale_stroke:
                it.line_width = max(0.3, float(it.line_width) * avg_sc)

        elif isinstance(it, _BoxItem):
            p0 = xform(it.x0, it.y0)
            p1 = xform(it.x1, it.y1)
            it.x0, it.x1 = min(p0[0], p1[0]), max(p0[0], p1[0])
            it.y0, it.y1 = min(p0[1], p1[1]), max(p0[1], p1[1])
            if isinstance(it.header_bar, dict):
                hy1 = xform(it.x0, float(it.header_bar["y1"]))[1]
                it.header_bar["y1"] = max(it.y0 + 8.0, hy1)
                th = it.header_bar.get("text_item")
                if isinstance(th, _TextItem):
                    tx, ty = xform(th.x, th.y)
                    th.translate(tx - th.x, ty - th.y)
                    if eff_scale_text:
                        th.set_size(max(4.0, float(th.size) * avg_sc))
            if it.label_item is not None:
                lx, ly = xform(it.label_item.x, it.label_item.y)
                it.label_item.translate(lx - it.label_item.x, ly - it.label_item.y)
                if eff_scale_text:
                    it.label_item.set_size(max(4.0, float(it.label_item.size) * avg_sc))
            if scale_stroke:
                it.line_width = max(0.3, float(it.line_width) * avg_sc)

        elif isinstance(it, _BracketItem):
            p0 = xform(it.x0, it.y0)
            p1 = xform(it.x1, it.y1)
            it.x0, it.x1 = min(p0[0], p1[0]), max(p0[0], p1[0])
            it.y0, it.y1 = min(p0[1], p1[1]), max(p0[1], p1[1])
            for t_sub in (it.superscript_item, it.subscript_item):
                if t_sub is not None:
                    tx, ty = xform(t_sub.x, t_sub.y)
                    t_sub.translate(tx - t_sub.x, ty - t_sub.y)
                    if eff_scale_text:
                        t_sub.set_size(max(4.0, float(t_sub.size) * avg_sc))
            if scale_stroke:
                it.line_width = max(0.3, float(it.line_width) * avg_sc)

        elif isinstance(it, _DividerItem):
            p1 = xform(it.x1, it.y1)
            p2 = xform(it.x2, it.y2)
            it.x1, it.y1 = p1
            it.x2, it.y2 = p2
            if scale_stroke:
                it.line_width = max(0.3, float(it.line_width) * avg_sc)

        elif isinstance(it, _SphereItem):
            nc = xform(it.cx, it.cy)
            it.cx, it.cy = nc
            it.radius = max(2.0, float(it.radius) * avg_sc)
            if scale_stroke:
                it.line_width = max(0.3, float(it.line_width) * avg_sc)

        elif isinstance(it, _ImageItem):
            p0 = xform(it.x, it.y)
            p1 = xform(it.x + it.width, it.y + it.height)
            it.x = min(p0[0], p1[0])
            it.y = min(p0[1], p1[1])
            it.width = max(4.0, abs(p1[0] - p0[0]))
            it.height = max(4.0, abs(p1[1] - p0[1]))

        elif isinstance(it, _TableItem):
            for r in it.rects:
                p0 = xform(r["x0"], r["y0"])
                p1 = xform(r["x1"], r["y1"])
                r["x0"], r["x1"] = min(p0[0], p1[0]), max(p0[0], p1[0])
                r["y0"], r["y1"] = min(p0[1], p1[1]), max(p0[1], p1[1])
            for ln in it.lines:
                p0 = xform(ln["x0"], ln["y0"])
                p1 = xform(ln["x1"], ln["y1"])
                ln["x0"], ln["y0"] = p0
                ln["x1"], ln["y1"] = p1
                if scale_stroke and ln.get("line_width"):
                    ln["line_width"] = max(0.3, float(ln["line_width"]) * avg_sc)
            for t in it.texts:
                tx, ty = xform(t.x, t.y)
                t.translate(tx - t.x, ty - t.y)
                if eff_scale_text:
                    t.set_size(max(4.0, float(t.size) * avg_sc))
            for m in it.mols:
                _transform_mol_obj(
                    m, xform, sx=sx, sy=sy, rot_deg=float(rotate_deg),
                    scale_stroke=scale_stroke, scale_text=eff_scale_text,
                )

        elif isinstance(it, _VectorDrawingItem):
            new_rects: List[Dict[str, Any]] = []
            promoted_rect_polys: List[Dict[str, Any]] = []
            for r in it.rects:
                if has_rot:
                    # Promote rotated rectangle cleanly to a 4-vertex polygon (transformed ONCE — append after existing polygons!)
                    corners = [
                        xform(r["x0"], r["y0"]),
                        xform(r["x1"], r["y0"]),
                        xform(r["x1"], r["y1"]),
                        xform(r["x0"], r["y1"]),
                    ]
                    promoted_rect_polys.append({
                        "points": corners,
                        "closed": True,
                        "fill": r.get("fill"),
                        "fill_opacity": r.get("fill_opacity", 1.0),
                        "stroke": r.get("stroke"),
                        "line_width": max(0.3, float(r.get("line_width", 1.0)) * avg_sc) if scale_stroke else r.get("line_width", 1.0),
                        "layer": r.get("layer", "bg"),
                    })
                else:
                    p0 = xform(r["x0"], r["y0"])
                    p1 = xform(r["x1"], r["y1"])
                    r["x0"], r["x1"] = min(p0[0], p1[0]), max(p0[0], p1[0])
                    r["y0"], r["y1"] = min(p0[1], p1[1]), max(p0[1], p1[1])
                    if scale_stroke and r.get("line_width"):
                        r["line_width"] = max(0.3, float(r["line_width"]) * avg_sc)
                    new_rects.append(r)
            it.rects = new_rects

            for o in it.ovals:
                ocx, ocy = xform(o["cx"], o["cy"])
                o["cx"], o["cy"] = ocx, ocy
                if has_rot and abs(abs(sx) - abs(sy)) > 0.02:
                    o["rx"] = max(0.5, float(o["rx"]) * avg_sc)
                    o["ry"] = max(0.5, float(o["ry"]) * avg_sc)
                else:
                    o["rx"] = max(0.5, float(o["rx"]) * abs(sx))
                    o["ry"] = max(0.5, float(o["ry"]) * abs(sy))
                if scale_stroke and o.get("line_width"):
                    o["line_width"] = max(0.3, float(o["line_width"]) * avg_sc)

            for p in it.polygons:
                p["points"] = [xform(px, py) for px, py in (p.get("points") or ())]
                if scale_stroke and p.get("line_width"):
                    p["line_width"] = max(0.3, float(p["line_width"]) * avg_sc)
            if promoted_rect_polys:
                it.polygons.extend(promoted_rect_polys)

            for c in it.curves:
                c["points"] = [xform(px, py) for px, py in (c.get("points") or ())]
                if scale_stroke and c.get("line_width"):
                    c["line_width"] = max(0.3, float(c["line_width"]) * avg_sc)

            for ln in it.lines:
                p0 = xform(ln["x0"], ln["y0"])
                p1 = xform(ln["x1"], ln["y1"])
                ln["x0"], ln["y0"] = p0
                ln["x1"], ln["y1"] = p1
                if scale_stroke and ln.get("line_width"):
                    ln["line_width"] = max(0.3, float(ln["line_width"]) * avg_sc)

            for ar in it.arrows:
                ar["tail"] = xform(ar["tail"][0], ar["tail"][1])
                ar["head"] = xform(ar["head"][0], ar["head"][1])
                if scale_stroke and ar.get("line_width"):
                    ar["line_width"] = max(0.3, float(ar["line_width"]) * avg_sc)

            for t in it.texts:
                tx, ty = xform(t.x, t.y)
                t.translate(tx - t.x, ty - t.y)
                if eff_scale_text:
                    t.set_size(max(4.0, float(t.size) * avg_sc))

            for m in it.mols:
                _transform_mol_obj(
                    m, xform, sx=sx, sy=sy, rot_deg=float(rotate_deg),
                    scale_stroke=scale_stroke, scale_text=eff_scale_text,
                )

        transformed.append(str(it.name or it.item_id))

    new_bbs = [_item_bbox(it) for it in items]
    new_u = (
        min(b[0] for b in new_bbs),
        min(b[1] for b in new_bbs),
        max(b[2] for b in new_bbs),
        max(b[3] for b in new_bbs),
    )
    return {
        "ok": True,
        "transformed": transformed,
        "skipped_locked": skipped_locked,
        "scale_x": round(sx, 4),
        "scale_y": round(sy, 4),
        "rotate_deg": round(float(rotate_deg), 2),
        "new_width_bl": round((new_u[2] - new_u[0]) / bl, 3),
        "new_height_bl": round((new_u[3] - new_u[1]) / bl, 3),
    }


# ---------------------------------------------------------------------------
# 2. Universal Fine-Grained Style & Arrow Geometry Engine (`style_item`)
# ---------------------------------------------------------------------------

def _apply_bw_to_text_item(t: _TextItem, *, monochrome: bool, grayscale: bool) -> None:
    conv = (lambda c: _to_monochrome_hex(c, is_fill=False)) if monochrome else _to_grayscale_hex
    t.default_color = conv(t.default_color)
    t.spans = [sp.with_color(conv(sp.color)) for sp in t.spans]


def _apply_bw_to_mol(mol: Any, *, monochrome: bool, grayscale: bool) -> None:
    conv = (lambda c: _to_monochrome_hex(c, is_fill=False)) if monochrome else _to_grayscale_hex
    for nd in mol._nodes.values():
        if nd.get("color"):
            nd["color"] = conv(nd["color"])
        if nd.get("label_color"):
            nd["label_color"] = conv(nd["label_color"])
        if nd.get("bg_color"):
            nd["bg_color"] = _to_monochrome_hex(nd["bg_color"], is_fill=True) if monochrome else _to_grayscale_hex(nd["bg_color"])
    for b in mol._bonds:
        if b.get("color"):
            b["color"] = conv(b["color"])


def style_item(
    wb: Canvas,
    target: Union[str, Dict[str, Any], Sequence[Any], ItemHandle],
    *,
    color: Optional[str] = None,
    stroke: Optional[str] = None,
    fill: Optional[str] = None,
    fill_opacity: Optional[float] = None,
    stroke_opacity: Optional[float] = None,
    opacity: Optional[float] = None,
    line_width: Optional[float] = None,
    line_width_scale: Optional[float] = None,
    bold_width: Optional[float] = None,
    dashed: Optional[bool] = None,
    dash_pattern: Optional[Sequence[float]] = None,
    line_cap: Optional[str] = None,
    corner_radius: Optional[float] = None,
    shadow: Optional[bool] = None,
    fill_gradient: Optional[Sequence[str]] = None,
    gradient_orient: Optional[str] = None,
    bracket_style: Optional[str] = None,
    lip_length: Optional[float] = None,
    monochrome: bool = False,
    grayscale: bool = False,
    palette: Optional[str] = None,
    # Arrow-specific decoupled geometry controls (e.g. small sharp head + thick shaft!)
    head_size: Optional[int] = None,
    head_width: Optional[int] = None,
    head_center_size: Optional[int] = None,
    head_type: Optional[str] = None,
    tail_type: Optional[str] = None,
    arrow_style: Optional[str] = None,
    shaft_spacing: Optional[float] = None,
    length_bl: Optional[float] = None,
    length_scale: Optional[float] = None,
    tail_dx_bl: float = 0.0,
    tail_dy_bl: float = 0.0,
    head_dx_bl: float = 0.0,
    head_dy_bl: float = 0.0,
    bend_bl: Optional[float] = None,
    bend_scale: Optional[float] = None,
    angular_size: Optional[float] = None,
    flip_bend: bool = False,
    # Typography controls
    font_size: Optional[float] = None,
    size: Optional[float] = None,
    font_family: Optional[str] = None,
    bold: Optional[bool] = None,
    italic: Optional[bool] = None,
    underline: Optional[bool] = None,
    just: Optional[str] = None,
    line_height: Optional[float] = None,
    rotation: Optional[float] = None,
    bg_color: Optional[str] = None,
    bg_border: Optional[str] = None,
    text_color: Optional[str] = None,
    # Molecule-specific controls
    bond_length: Optional[float] = None,
    label_size: Optional[float] = None,
) -> Dict[str, Any]:
    """Freely adjust ANY visual attribute of ANY element(s) on the canvas (stroke, fill, opacity, gradient, dash pattern, B&W, journal palette, decoupled arrow head/shaft/notch, bend, rotated/underlined text)."""
    items = _resolve_targets(wb, target)
    if not items:
        raise ValueError(f"No canvas items resolved for target {target!r}.")

    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    eff_stroke = normalize_hex_color(stroke or color) if (stroke or color) else None
    eff_fill: Optional[str] = None
    clear_fill = False
    if fill is not None:
        if str(fill).strip().lower() in ("", "none", "transparent", "clear"):
            clear_fill = True
        else:
            eff_fill = normalize_hex_color(fill)
    eff_op = float(fill_opacity if fill_opacity is not None else opacity) if (fill_opacity is not None or opacity is not None) else None
    eff_sop = float(stroke_opacity if stroke_opacity is not None else opacity) if (stroke_opacity is not None or opacity is not None) else None
    eff_fsz = float(font_size if font_size is not None else size) if (font_size is not None or size is not None) else None
    eff_tcol = normalize_hex_color(text_color) if text_color else None
    eff_font = normalize_font_name(font_family) if font_family else None
    eff_dp = [max(0.4, float(v)) for v in dash_pattern] if dash_pattern else None
    eff_grad = [normalize_hex_color(c) for c in fill_gradient] if (fill_gradient and len(fill_gradient) >= 2) else None
    pal_key = str(palette or "").strip().lower().replace("-", "_").replace(" ", "_")
    if pal_key in ("monochrome", "bw", "black_white"):
        monochrome = True
        pal_cols = None
    elif pal_key in ("grayscale", "greyscale", "gray"):
        grayscale = True
        pal_cols = None
    else:
        pal_cols = JOURNAL_PALETTES.get(pal_key)
    pal_cache: Dict[str, str] = {}

    def _new_lw(cur: float) -> float:
        if line_width is not None:
            return max(0.2, float(line_width))
        if line_width_scale is not None:
            return max(0.2, float(cur) * float(line_width_scale))
        return float(cur)

    updated: List[str] = []
    skipped_locked: List[str] = []

    for it in items:
        if getattr(it, "locked", False):
            skipped_locked.append(str(it.name or it.item_id))
            continue

        # --- 1. Reaction / Straight Arrows ---
        if isinstance(it, _ArrowItem):
            if eff_stroke:
                it.color = eff_stroke
            if line_width is not None or line_width_scale is not None:
                it.line_width = _new_lw(it.line_width)
            if head_size is not None:
                it.head_size = max(120, int(head_size))
            if head_width is not None:
                it.head_width = max(60, int(head_width))
            if head_center_size is not None:
                it.head_center_size = max(300, min(1100, int(head_center_size)))

            for sh in it.shafts:
                if eff_stroke:
                    sh["color"] = eff_stroke
                if line_width is not None or line_width_scale is not None:
                    sh["line_width"] = _new_lw(float(sh.get("line_width", it.line_width)))
                if head_size is not None:
                    sh["head_size"] = int(it.head_size)
                if head_width is not None:
                    sh["head_width"] = int(it.head_width)
                if head_center_size is not None:
                    sh["head_center_size"] = int(it.head_center_size)
                if head_type is not None:
                    sh["head_type"] = "" if str(head_type).lower() in ("none", "") else str(head_type)
                if tail_type is not None:
                    sh["tail_type"] = "" if str(tail_type).lower() in ("none", "") else str(tail_type)
                if arrow_style is not None:
                    sh["arrow_style"] = str(arrow_style)
                if shaft_spacing is not None:
                    sh["shaft_spacing"] = max(1.0, float(shaft_spacing))
                if dashed is not None:
                    if dashed:
                        sh["line_type"] = "Dashed"
                    else:
                        sh.pop("line_type", None)
                if eff_dp is not None:
                    sh["dash_pattern"] = list(eff_dp)
                if eff_sop is not None:
                    sh["stroke_opacity"] = max(0.0, min(1.0, eff_sop))
                # Length / endpoint adjustments
                tx, ty = float(sh["tail"][0]), float(sh["tail"][1])
                hx, hy = float(sh["head"][0]), float(sh["head"][1])
                if tail_dx_bl or tail_dy_bl:
                    tx += float(tail_dx_bl) * bl
                    ty += float(tail_dy_bl) * bl
                if head_dx_bl or head_dy_bl:
                    hx += float(head_dx_bl) * bl
                    hy += float(head_dy_bl) * bl
                if length_bl is not None or length_scale is not None:
                    dx, dy = hx - tx, hy - ty
                    cur_L = max(1e-4, math.hypot(dx, dy))
                    target_L = (float(length_bl) * bl) if length_bl is not None else (cur_L * float(length_scale))
                    mx, my = 0.5 * (tx + hx), 0.5 * (ty + hy)
                    ux, uy = dx / cur_L, dy / cur_L
                    tx, ty = mx - 0.5 * target_L * ux, my - 0.5 * target_L * uy
                    hx, hy = mx + 0.5 * target_L * ux, my + 0.5 * target_L * uy
                sh["tail"] = (tx, ty)
                sh["head"] = (hx, hy)

            if eff_fsz is not None or eff_tcol or eff_stroke or bold is not None or italic is not None:
                for lb in it.labels:
                    if eff_fsz is not None:
                        lb.set_size(eff_fsz)
                    if eff_tcol or eff_stroke:
                        lb.recolor(eff_tcol or eff_stroke)
            if monochrome or grayscale:
                conv = (lambda c: _to_monochrome_hex(c, is_fill=False)) if monochrome else _to_grayscale_hex
                it.color = conv(it.color)
                for sh in it.shafts:
                    sh["color"] = conv(sh.get("color", "#000000"))
                it.cross_lines = [(x1, y1, x2, y2, conv(c), lw) for x1, y1, x2, y2, c, lw in it.cross_lines]
                for lb in it.labels:
                    _apply_bw_to_text_item(lb, monochrome=monochrome, grayscale=grayscale)

        # --- 2. Curved Mechanism Arrows ---
        elif isinstance(it, _CurvedArrowItem):
            if eff_stroke:
                it.color = eff_stroke
            if line_width is not None or line_width_scale is not None:
                it.line_width = _new_lw(it.line_width)
            if head_size is not None:
                it.head_size = max(120, int(head_size))
            if head_width is not None:
                it.head_width = max(60, int(head_width))
            if head_center_size is not None:
                it.head_center_size = max(300, min(1100, int(head_center_size)))
            if head_type is not None:
                it.head_type = "" if str(head_type).lower() in ("none", "") else str(head_type)
            if tail_type is not None:
                it.tail_type = "" if str(tail_type).lower() in ("none", "") else str(tail_type)
            if dashed is not None:
                it.dashed = bool(dashed)
            if eff_dp is not None:
                it.dash_pattern = list(eff_dp)
            if eff_sop is not None:
                it.stroke_opacity = max(0.0, min(1.0, eff_sop))

            # Recompute arc if endpoints, length, bend, or angular_size changed
            nt = (it.tail[0] + float(tail_dx_bl) * bl, it.tail[1] + float(tail_dy_bl) * bl)
            nh = (it.head[0] + float(head_dx_bl) * bl, it.head[1] + float(head_dy_bl) * bl)
            if length_bl is not None or length_scale is not None:
                dx, dy = nh[0] - nt[0], nh[1] - nt[1]
                cur_L = max(1e-4, math.hypot(dx, dy))
                target_L = (float(length_bl) * bl) if length_bl is not None else (cur_L * float(length_scale))
                mx, my = 0.5 * (nt[0] + nh[0]), 0.5 * (nt[1] + nh[1])
                ux, uy = dx / cur_L, dy / cur_L
                nt = (mx - 0.5 * target_L * ux, my - 0.5 * target_L * uy)
                nh = (mx + 0.5 * target_L * ux, my + 0.5 * target_L * uy)

            # Estimate current signed sagitta
            old_mid = it.point(0.5)
            dx0, dy0 = it.head[0] - it.tail[0], it.head[1] - it.tail[1]
            L0 = max(1e-4, math.hypot(dx0, dy0))
            nx0, ny0 = dy0 / L0, -dx0 / L0
            cur_bend = (old_mid[0] - 0.5 * (it.tail[0] + it.head[0])) * nx0 + (old_mid[1] - 0.5 * (it.tail[1] + it.head[1])) * ny0
            if abs(cur_bend) < 1.5:
                cur_bend = -6.0 if it.angular_size < 0 else 6.0

            need_arc_rebuild = any([
                tail_dx_bl, tail_dy_bl, head_dx_bl, head_dy_bl,
                length_bl is not None, length_scale is not None,
                bend_bl is not None, bend_scale is not None, flip_bend,
            ])
            if angular_size is not None and not need_arc_rebuild:
                # Recompute sagitta from target angular sweep (degrees)
                ang_rad = math.radians(max(5.0, min(300.0, abs(float(angular_size)))))
                chord = max(1.0, math.hypot(nh[0] - nt[0], nh[1] - nt[1]))
                sag = 0.5 * chord * math.tan(0.25 * ang_rad)
                signed_sag = sag if float(angular_size) < 0.0 else -sag
                _rebuild_curved_arrow_arc(it, nt, nh, signed_sag)
            elif need_arc_rebuild:
                if bend_bl is not None:
                    new_bend = float(bend_bl) * bl
                elif bend_scale is not None:
                    new_bend = cur_bend * float(bend_scale)
                else:
                    new_bend = cur_bend
                if flip_bend:
                    new_bend = -new_bend
                _rebuild_curved_arrow_arc(it, nt, nh, new_bend)

            if monochrome or grayscale:
                conv = (lambda c: _to_monochrome_hex(c, is_fill=False)) if monochrome else _to_grayscale_hex
                it.color = conv(it.color)
                for lb in it.labels:
                    _apply_bw_to_text_item(lb, monochrome=monochrome, grayscale=grayscale)

        # --- 3. Molecules ---
        elif isinstance(it, _MolItem):
            if eff_stroke:
                it.mol.recolor(eff_stroke)
            if line_width is not None or line_width_scale is not None:
                cur_mlw = float(getattr(it.mol, "line_width", None) or wb.line_width or 0.6)
                it.mol.line_width = _new_lw(cur_mlw)
            if bold_width is not None:
                it.mol.bold_width = max(0.5, float(bold_width))
            if bond_length is not None and float(bond_length) > 2.0:
                cur_bl = max(1.0, float(it.mol.bond_length or bl))
                sc_m = float(bond_length) / cur_bl
                bb_m = it.bbox()
                cx_m, cy_m = 0.5 * (bb_m[0] + bb_m[2]), 0.5 * (bb_m[1] + bb_m[3])
                _transform_mol_obj(it.mol, _make_affine(cx_m, cy_m, sc_m, sc_m, 0.0), sx=sc_m, sy=sc_m, rot_deg=0.0, scale_stroke=False, scale_text=False)
            if label_size is not None or eff_fsz is not None:
                it.mol.label_size = max(4.5, float(label_size if label_size is not None else eff_fsz))
            if dashed is not None:
                for b in it.mol._bonds:
                    if dashed:
                        b["display"] = "Dash"
                    elif str(b.get("display") or "").lower() == "dash":
                        b["display"] = ""
            if monochrome or grayscale:
                _apply_bw_to_mol(it.mol, monochrome=monochrome, grayscale=grayscale)

        # --- 4. Text ---
        elif isinstance(it, _TextItem):
            if eff_fsz is not None or bold is not None or italic is not None or just is not None or eff_tcol or eff_stroke:
                wb.set_style(
                    ItemHandle(it, wb),
                    size=eff_fsz,
                    color=eff_tcol or eff_stroke,
                    bold=bold,
                    italic=italic,
                    just=just,
                )
            if eff_font:
                it.font_family = eff_font
                it.spans = [sp.with_font(eff_font) for sp in it.spans]
            if underline is not None:
                it.spans = [
                    RichSpan(
                        text=sp.text, color=sp.color, bold=sp.bold, italic=sp.italic,
                        underline=bool(underline), script=sp.script, is_symbol=sp.is_symbol,
                        size=sp.size, font_family=sp.font_family,
                    )
                    for sp in it.spans
                ]
            if line_height is not None:
                it.line_height = max(0.7, float(line_height))
            if rotation is not None:
                it.rotation = float(rotation)
            if eff_op is not None:
                it.opacity = max(0.0, min(1.0, eff_op))
            if bg_color is not None:
                it.bg_color = None if str(bg_color).strip().lower() in ("", "none", "transparent") else normalize_hex_color(bg_color)
            if bg_border is not None:
                it.bg_border = None if str(bg_border).strip().lower() in ("", "none", "transparent") else normalize_hex_color(bg_border)
            if pal_cols:
                it.default_color = _palette_remap_hex(it.default_color, pal_cols, pal_cache)
                it.spans = [sp.with_color(_palette_remap_hex(sp.color, pal_cols, pal_cache)) for sp in it.spans]
            if monochrome or grayscale:
                _apply_bw_to_text_item(it, monochrome=monochrome, grayscale=grayscale)

        # --- 5. Boxes / Brackets / Dividers / Spheres ---
        elif isinstance(it, _BoxItem):
            if eff_stroke:
                it.border = eff_stroke
            if clear_fill:
                it.fill = None
            elif eff_fill:
                it.fill = eff_fill
            if line_width is not None or line_width_scale is not None:
                it.line_width = _new_lw(it.line_width)
            if dashed is not None:
                it.dashed = bool(dashed)
            if corner_radius is not None:
                it.corner_radius = max(0, int(round(float(corner_radius))))
                if it.corner_radius > 0 and it.shape == "rect":
                    it.shape = "rounded"
            if shadow is not None:
                it.shadow = bool(shadow)
            if it.label_item is not None and (eff_fsz is not None or eff_tcol or eff_font):
                if eff_fsz is not None:
                    it.label_item.set_size(eff_fsz)
                if eff_tcol:
                    it.label_item.recolor(eff_tcol)
                if eff_font:
                    it.label_item.font_family = eff_font
                    it.label_item.spans = [sp.with_font(eff_font) for sp in it.label_item.spans]
            if pal_cols:
                if it.border:
                    it.border = _palette_remap_hex(it.border, pal_cols, pal_cache)
                if it.fill:
                    it.fill = _palette_remap_hex(it.fill, pal_cols, pal_cache)
            if monochrome or grayscale:
                conv_s = (lambda c: _to_monochrome_hex(c, is_fill=False)) if monochrome else _to_grayscale_hex
                conv_f = (lambda c: _to_monochrome_hex(c, is_fill=True)) if monochrome else _to_grayscale_hex
                if it.border:
                    it.border = conv_s(it.border)
                if it.fill:
                    it.fill = conv_f(it.fill)
                if it.label_item is not None:
                    _apply_bw_to_text_item(it.label_item, monochrome=monochrome, grayscale=grayscale)

        elif isinstance(it, _BracketItem):
            if eff_stroke:
                it.color = eff_stroke
            if line_width is not None or line_width_scale is not None:
                it.line_width = _new_lw(it.line_width)
            if bracket_style is not None:
                it.style = str(bracket_style)
            if lip_length is not None:
                it.lip = max(1.0, float(lip_length))
            if pal_cols:
                it.color = _palette_remap_hex(it.color, pal_cols, pal_cache)
            if monochrome or grayscale:
                conv = (lambda c: _to_monochrome_hex(c, is_fill=False)) if monochrome else _to_grayscale_hex
                it.color = conv(it.color)
                for ts in (it.superscript_item, it.subscript_item):
                    if ts is not None:
                        _apply_bw_to_text_item(ts, monochrome=monochrome, grayscale=grayscale)

        elif isinstance(it, _DividerItem):
            if eff_stroke:
                it.color = eff_stroke
            if line_width is not None or line_width_scale is not None:
                it.line_width = _new_lw(it.line_width)
            if dashed is not None:
                it.dashed = bool(dashed)
            if monochrome or grayscale:
                conv = (lambda c: _to_monochrome_hex(c, is_fill=False)) if monochrome else _to_grayscale_hex
                it.color = conv(it.color)

        elif isinstance(it, _SphereItem):
            if eff_fill or eff_stroke:
                it.color = eff_fill or eff_stroke
            if stroke:
                it.border = normalize_hex_color(stroke)
            if line_width is not None or line_width_scale is not None:
                it.line_width = _new_lw(it.line_width)
            if monochrome or grayscale:
                it.color = _to_grayscale_hex(it.color) if grayscale else _to_monochrome_hex(it.color, is_fill=False)
                if it.border:
                    it.border = "#000000" if monochrome else _to_grayscale_hex(it.border)

        # --- 6. Composite Vector Drawings (Catalytic Cycles, Stereo Projections, Plots, TLC, Labware, Materials, Bio) ---
        elif isinstance(it, _VectorDrawingItem):
            # Decoupled arrowhead scaling on vector drawings with filled polygon arrowheads!
            if head_size is not None or head_width is not None:
                hs_ratio = (float(head_size) / 850.0) if head_size is not None else 1.0
                hw_ratio = (float(head_width) / 300.0) if head_width is not None else 1.0
                for p in it.polygons:
                    if _is_arrowhead_polygon(p):
                        _scale_polygon_around_tip(p, max(0.2, hs_ratio), max(0.2, hs_ratio * hw_ratio))

            for ln in it.lines:
                if eff_stroke:
                    ln["color"] = eff_stroke
                if line_width is not None or line_width_scale is not None:
                    ln["line_width"] = _new_lw(float(ln.get("line_width", 1.0)))
                if dashed is not None:
                    ln["dashed"] = bool(dashed)
                if eff_dp is not None:
                    ln["dash_pattern"] = list(eff_dp)
                if eff_sop is not None:
                    ln["stroke_opacity"] = max(0.0, min(1.0, eff_sop))
                if line_cap is not None:
                    ln["line_cap"] = str(line_cap).strip().lower()
                if pal_cols:
                    ln["color"] = _palette_remap_hex(ln.get("color", "#000000"), pal_cols, pal_cache)
                if monochrome or grayscale:
                    conv = (lambda c: _to_monochrome_hex(c, is_fill=False)) if monochrome else _to_grayscale_hex
                    ln["color"] = conv(ln.get("color", "#000000"))

            for c in it.curves:
                if eff_stroke:
                    c["color"] = eff_stroke
                if line_width is not None or line_width_scale is not None:
                    c["line_width"] = _new_lw(float(c.get("line_width", 1.0)))
                if dashed is not None:
                    c["dashed"] = bool(dashed)
                if monochrome or grayscale:
                    conv = (lambda c_: _to_monochrome_hex(c_, is_fill=False)) if monochrome else _to_grayscale_hex
                    c["color"] = conv(c.get("color", "#000000"))

            for ar in it.arrows:
                if eff_stroke:
                    ar["color"] = eff_stroke
                if line_width is not None or line_width_scale is not None:
                    ar["line_width"] = _new_lw(float(ar.get("line_width", 1.0)))
                if head_size is not None:
                    ar["head_size"] = max(120, int(head_size))
                if head_width is not None:
                    ar["head_width"] = max(60, int(head_width))
                if head_center_size is not None:
                    ar["head_center_size"] = max(300, min(1100, int(head_center_size)))
                if monochrome or grayscale:
                    conv = (lambda c_: _to_monochrome_hex(c_, is_fill=False)) if monochrome else _to_grayscale_hex
                    ar["color"] = conv(ar.get("color", "#000000"))

            for r in it.rects:
                if eff_stroke and _is_color_present(r.get("stroke")):
                    r["stroke"] = eff_stroke
                if clear_fill:
                    r["fill"] = None
                    r.pop("fill_gradient", None)
                elif eff_grad:
                    r["fill_gradient"] = list(eff_grad)
                    if gradient_orient:
                        r["gradient_orient"] = str(gradient_orient)
                elif eff_fill and _is_color_present(r.get("fill")):
                    r["fill"] = eff_fill
                if eff_op is not None:
                    r["fill_opacity"] = max(0.0, min(1.0, eff_op))
                if corner_radius is not None:
                    r["rounded"] = float(corner_radius) > 0.0
                    r["corner_radius"] = max(0, int(round(float(corner_radius))))
                if line_width is not None or line_width_scale is not None:
                    if float(r.get("line_width", 0.0)) > 0.0:
                        r["line_width"] = _new_lw(float(r["line_width"]))
                if dashed is not None:
                    r["dashed"] = bool(dashed)
                if pal_cols:
                    if _is_color_present(r.get("stroke")):
                        r["stroke"] = _palette_remap_hex(r["stroke"], pal_cols, pal_cache)
                    if _is_color_present(r.get("fill")):
                        r["fill"] = _palette_remap_hex(r["fill"], pal_cols, pal_cache)
                if monochrome or grayscale:
                    if _is_color_present(r.get("stroke")):
                        r["stroke"] = _to_monochrome_hex(r["stroke"], is_fill=False) if monochrome else _to_grayscale_hex(r["stroke"])
                    if _is_color_present(r.get("fill")):
                        r["fill"] = _to_monochrome_hex(r["fill"], is_fill=True) if monochrome else _to_grayscale_hex(r["fill"])

            for o in it.ovals:
                if eff_stroke and _is_color_present(o.get("stroke")):
                    o["stroke"] = eff_stroke
                if clear_fill:
                    o["fill"] = None
                elif eff_fill and _is_color_present(o.get("fill")) and str(o.get("fill")).upper() != "#FFFFFF":
                    o["fill"] = eff_fill
                if eff_op is not None:
                    o["fill_opacity"] = max(0.0, min(1.0, eff_op))
                if line_width is not None or line_width_scale is not None:
                    if float(o.get("line_width", 0.0)) > 0.0:
                        o["line_width"] = _new_lw(float(o["line_width"]))
                if dashed is not None:
                    o["dashed"] = bool(dashed)
                if monochrome or grayscale:
                    if _is_color_present(o.get("stroke")):
                        o["stroke"] = _to_monochrome_hex(o["stroke"], is_fill=False) if monochrome else _to_grayscale_hex(o["stroke"])
                    if _is_color_present(o.get("fill")):
                        o["fill"] = _to_monochrome_hex(o["fill"], is_fill=True) if monochrome else _to_grayscale_hex(o["fill"])

            for p in it.polygons:
                is_ah = _is_arrowhead_polygon(p)
                if eff_stroke:
                    if _is_color_present(p.get("stroke")):
                        p["stroke"] = eff_stroke
                    elif is_ah:
                        p["fill"] = eff_stroke
                if clear_fill and not is_ah:
                    p["fill"] = None
                elif eff_fill and _is_color_present(p.get("fill")) and not is_ah:
                    p["fill"] = eff_fill
                if eff_op is not None and not is_ah:
                    p["fill_opacity"] = max(0.0, min(1.0, eff_op))
                if line_width is not None or line_width_scale is not None:
                    if float(p.get("line_width", 0.0)) > 0.0:
                        p["line_width"] = _new_lw(float(p["line_width"]))
                if monochrome or grayscale:
                    if _is_color_present(p.get("stroke")):
                        p["stroke"] = _to_monochrome_hex(p["stroke"], is_fill=False) if monochrome else _to_grayscale_hex(p["stroke"])
                    if _is_color_present(p.get("fill")):
                        p["fill"] = _to_monochrome_hex(p["fill"], is_fill=(not is_ah)) if monochrome else _to_grayscale_hex(p["fill"])

            for t in it.texts:
                if eff_fsz is not None:
                    t.set_size(eff_fsz)
                if eff_tcol:
                    t.recolor(eff_tcol)
                elif eff_stroke:
                    t.recolor(eff_stroke)
                if monochrome or grayscale:
                    _apply_bw_to_text_item(t, monochrome=monochrome, grayscale=grayscale)

            for m in it.mols:
                if eff_stroke:
                    m.recolor(eff_stroke)
                if monochrome or grayscale:
                    _apply_bw_to_mol(m, monochrome=monochrome, grayscale=grayscale)

        elif isinstance(it, _TableItem):
            for ln in it.lines:
                if eff_stroke:
                    ln["color"] = eff_stroke
                if line_width is not None or line_width_scale is not None:
                    ln["line_width"] = _new_lw(float(ln.get("line_width", 1.0)))
                if monochrome or grayscale:
                    ln["color"] = "#000000" if monochrome else _to_grayscale_hex(ln.get("color", "#000000"))
            for t in it.texts:
                if eff_fsz is not None:
                    t.set_size(eff_fsz)
                if eff_tcol:
                    t.recolor(eff_tcol)
                if monochrome or grayscale:
                    _apply_bw_to_text_item(t, monochrome=monochrome, grayscale=grayscale)
            for m in it.mols:
                if monochrome or grayscale:
                    _apply_bw_to_mol(m, monochrome=monochrome, grayscale=grayscale)

        updated.append(str(it.name or it.item_id))

    return {
        "ok": True,
        "updated": updated,
        "skipped_locked": skipped_locked,
        "monochrome": bool(monochrome),
        "grayscale": bool(grayscale),
    }


# ---------------------------------------------------------------------------
# 3. Sub-Element Inspection, Surgical Part Editing & Break-Apart (Ungroup)
# ---------------------------------------------------------------------------

def inspect_parts(wb: Canvas, target: Union[str, ItemHandle]) -> Dict[str, Any]:
    """List every editable sub-element inside a composite vector drawing (or arrow/box) with stable part IDs."""
    it = _unwrap_item(wb.resolve(target) if isinstance(target, str) else target)
    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    parts: List[Dict[str, Any]] = []

    if isinstance(it, _VectorDrawingItem):
        for idx, r in enumerate(it.rects):
            parts.append({
                "part_id": f"rect:{idx}",
                "kind": "rect",
                "bbox_bl": [round(float(r["x0"]) / bl, 2), round(float(r["y0"]) / bl, 2), round(float(r["x1"]) / bl, 2), round(float(r["y1"]) / bl, 2)],
                "fill": r.get("fill"),
                "stroke": r.get("stroke"),
                "line_width": r.get("line_width"),
            })
        for idx, o in enumerate(it.ovals):
            cx, cy, rx, ry = float(o["cx"]), float(o["cy"]), float(o["rx"]), float(o["ry"])
            parts.append({
                "part_id": f"oval:{idx}",
                "kind": "oval",
                "bbox_bl": [round((cx - rx) / bl, 2), round((cy - ry) / bl, 2), round((cx + rx) / bl, 2), round((cy + ry) / bl, 2)],
                "fill": o.get("fill"),
                "stroke": o.get("stroke"),
                "line_width": o.get("line_width"),
            })
        for idx, p in enumerate(it.polygons):
            pts = p.get("points") or ()
            xs = [float(pt[0]) for pt in pts] or [0.0]
            ys = [float(pt[1]) for pt in pts] or [0.0]
            parts.append({
                "part_id": f"poly:{idx}",
                "kind": "arrowhead" if _is_arrowhead_polygon(p) else "polygon",
                "vertices": len(pts),
                "bbox_bl": [round(min(xs) / bl, 2), round(min(ys) / bl, 2), round(max(xs) / bl, 2), round(max(ys) / bl, 2)],
                "fill": p.get("fill"),
                "stroke": p.get("stroke"),
                "line_width": p.get("line_width"),
            })
        for idx, c in enumerate(it.curves):
            pts = c.get("points") or ()
            xs = [float(pt[0]) for pt in pts] or [0.0]
            ys = [float(pt[1]) for pt in pts] or [0.0]
            parts.append({
                "part_id": f"curve:{idx}",
                "kind": "curve",
                "bbox_bl": [round(min(xs) / bl, 2), round(min(ys) / bl, 2), round(max(xs) / bl, 2), round(max(ys) / bl, 2)],
                "color": c.get("color"),
                "line_width": c.get("line_width"),
            })
        for idx, ln in enumerate(it.lines):
            parts.append({
                "part_id": f"line:{idx}",
                "kind": "line",
                "bbox_bl": [
                    round(min(float(ln["x0"]), float(ln["x1"])) / bl, 2),
                    round(min(float(ln["y0"]), float(ln["y1"])) / bl, 2),
                    round(max(float(ln["x0"]), float(ln["x1"])) / bl, 2),
                    round(max(float(ln["y0"]), float(ln["y1"])) / bl, 2),
                ],
                "color": ln.get("color"),
                "line_width": ln.get("line_width"),
                "dashed": bool(ln.get("dashed", False)),
            })
        for idx, ar in enumerate(it.arrows):
            parts.append({
                "part_id": f"arrow:{idx}",
                "kind": "arrow",
                "color": ar.get("color"),
                "line_width": ar.get("line_width"),
                "head_size": ar.get("head_size", 650),
                "head_width": ar.get("head_width", 300),
            })
        for idx, t in enumerate(it.texts):
            tb = t.bbox()
            parts.append({
                "part_id": f"text:{idx}",
                "kind": "text",
                "text": t.plain_text(),
                "size": round(float(t.size), 2),
                "color": t.dominant_color(),
                "bbox_bl": [round(tb[0] / bl, 2), round(tb[1] / bl, 2), round(tb[2] / bl, 2), round(tb[3] / bl, 2)],
            })
    elif isinstance(it, _ArrowItem):
        for idx, sh in enumerate(it.shafts):
            parts.append({
                "part_id": f"shaft:{idx}",
                "kind": "arrow_shaft",
                "color": sh.get("color", it.color),
                "line_width": sh.get("line_width", it.line_width),
                "head_size": sh.get("head_size", it.head_size),
                "head_width": sh.get("head_width", getattr(it, "head_width", 300)),
                "head_type": sh.get("head_type", "Full"),
            })
        for idx, lb in enumerate(it.labels):
            parts.append({
                "part_id": f"text:{idx}",
                "kind": "arrow_label",
                "text": lb.plain_text(),
                "size": round(float(lb.size), 2),
                "color": lb.dominant_color(),
            })
    else:
        parts.append({"part_id": "self:0", "kind": it.kind, "name": it.name})

    return {
        "ok": True,
        "target": str(it.name or it.item_id),
        "item_kind": it.kind,
        "part_count": len(parts),
        "parts": parts,
    }


def edit_part(
    wb: Canvas,
    target: Union[str, ItemHandle],
    part: Union[str, Sequence[str]],
    *,
    color: Optional[str] = None,
    stroke: Optional[str] = None,
    fill: Optional[str] = None,
    fill_opacity: Optional[float] = None,
    line_width: Optional[float] = None,
    line_width_scale: Optional[float] = None,
    dashed: Optional[bool] = None,
    dx_bl: float = 0.0,
    dy_bl: float = 0.0,
    scale: Optional[float] = None,
    scale_x: Optional[float] = None,
    scale_y: Optional[float] = None,
    text: Optional[str] = None,
    font_size: Optional[float] = None,
    bold: Optional[bool] = None,
    head_size: Optional[int] = None,
    head_width: Optional[int] = None,
    delete: bool = False,
) -> Dict[str, Any]:
    """Surgically edit or delete one or more sub-elements inside a composite drawing without ungrouping it.

    `part` accepts exact IDs (`"line:0"`, `"poly:2"`, `"text:1"`, `"oval:0"`, `"rect:0"`, `"shaft:0"`)
    OR semantic batch selectors (`"all_lines"`, `"all_arrowheads"`, `"all_polygons"`, `"all_ovals"`,
    `"all_rects"`, `"all_curves"`, `"all_texts"`, `"all_arrows"`).
    """
    it = _unwrap_item(wb.resolve(target) if isinstance(target, str) else target)
    if getattr(it, "locked", False):
        raise ValueError(f"Item '{it.name}' is locked.")

    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    dx, dy = float(dx_bl) * bl, float(dy_bl) * bl
    sx = float(scale_x if scale_x is not None else (scale if scale is not None else 1.0))
    sy = float(scale_y if scale_y is not None else (scale if scale is not None else 1.0))
    eff_stroke = normalize_hex_color(stroke or color) if (stroke or color) else None
    eff_fill = None if (fill is None or str(fill).strip().lower() in ("", "none", "transparent")) else normalize_hex_color(fill)
    clear_fill = (fill is not None and str(fill).strip().lower() in ("", "none", "transparent"))

    def _lw(cur: float) -> float:
        if line_width is not None:
            return max(0.2, float(line_width))
        if line_width_scale is not None:
            return max(0.2, float(cur) * float(line_width_scale))
        return float(cur)

    raw_parts = [part] if isinstance(part, str) else list(part or [])
    expanded: List[Tuple[str, int]] = []

    if isinstance(it, _VectorDrawingItem):
        for p_sel in raw_parts:
            ps = str(p_sel or "").strip().lower()
            if ps == "all_lines":
                expanded.extend(("line", i) for i in range(len(it.lines)))
            elif ps == "all_polygons":
                expanded.extend(("poly", i) for i in range(len(it.polygons)))
            elif ps == "all_arrowheads":
                expanded.extend(("poly", i) for i, poly in enumerate(it.polygons) if _is_arrowhead_polygon(poly))
            elif ps == "all_ovals":
                expanded.extend(("oval", i) for i in range(len(it.ovals)))
            elif ps == "all_rects":
                expanded.extend(("rect", i) for i in range(len(it.rects)))
            elif ps == "all_curves":
                expanded.extend(("curve", i) for i in range(len(it.curves)))
            elif ps == "all_arrows":
                expanded.extend(("arrow", i) for i in range(len(it.arrows)))
            elif ps == "all_texts":
                expanded.extend(("text", i) for i in range(len(it.texts)))
            elif ":" in ps:
                k_p, idx_s = ps.split(":", 1)
                if idx_s.isdigit():
                    expanded.append((k_p, int(idx_s)))
    elif isinstance(it, _ArrowItem):
        for p_sel in raw_parts:
            ps = str(p_sel or "").strip().lower()
            if ps in ("all_shafts", "all_lines"):
                expanded.extend(("shaft", i) for i in range(len(it.shafts)))
            elif ps == "all_texts":
                expanded.extend(("text", i) for i in range(len(it.labels)))
            elif ":" in ps:
                k_p, idx_s = ps.split(":", 1)
                if idx_s.isdigit():
                    expanded.append((k_p, int(idx_s)))

    # Deduplicate while preserving order; reverse index order when deleting
    unique_sel = list(dict.fromkeys(expanded))
    if delete:
        unique_sel.sort(key=lambda pair: (pair[0], -pair[1]))

    edited_ids: List[str] = []
    for kind_p, idx in unique_sel:
        if isinstance(it, _VectorDrawingItem):
            if kind_p == "line" and 0 <= idx < len(it.lines):
                if delete:
                    it.lines.pop(idx)
                else:
                    ln = it.lines[idx]
                    if eff_stroke:
                        ln["color"] = eff_stroke
                    if line_width is not None or line_width_scale is not None:
                        ln["line_width"] = _lw(float(ln.get("line_width", 1.0)))
                    if dashed is not None:
                        ln["dashed"] = bool(dashed)
                    if abs(sx - 1.0) > 1e-4 or abs(sy - 1.0) > 1e-4:
                        mx = 0.5 * (float(ln["x0"]) + float(ln["x1"]))
                        my = 0.5 * (float(ln["y0"]) + float(ln["y1"]))
                        ln["x0"] = mx + (float(ln["x0"]) - mx) * sx
                        ln["x1"] = mx + (float(ln["x1"]) - mx) * sx
                        ln["y0"] = my + (float(ln["y0"]) - my) * sy
                        ln["y1"] = my + (float(ln["y1"]) - my) * sy
                    if dx or dy:
                        ln["x0"], ln["x1"] = float(ln["x0"]) + dx, float(ln["x1"]) + dx
                        ln["y0"], ln["y1"] = float(ln["y0"]) + dy, float(ln["y1"]) + dy
                edited_ids.append(f"line:{idx}")

            elif kind_p in ("poly", "polygon", "arrowhead") and 0 <= idx < len(it.polygons):
                if delete:
                    it.polygons.pop(idx)
                else:
                    p = it.polygons[idx]
                    is_ah = _is_arrowhead_polygon(p)
                    if eff_stroke:
                        if is_ah and not _is_color_present(p.get("stroke")):
                            p["fill"] = eff_stroke
                        else:
                            p["stroke"] = eff_stroke
                    if clear_fill:
                        p["fill"] = None
                    elif eff_fill:
                        p["fill"] = eff_fill
                    if fill_opacity is not None:
                        p["fill_opacity"] = max(0.0, min(1.0, float(fill_opacity)))
                    if line_width is not None or line_width_scale is not None:
                        p["line_width"] = _lw(float(p.get("line_width", 1.0)))
                    if dashed is not None:
                        p["dashed"] = bool(dashed)
                    if abs(sx - 1.0) > 1e-4 or abs(sy - 1.0) > 1e-4:
                        _scale_polygon_around_tip(p, sx, sy)
                    if dx or dy:
                        p["points"] = [(float(x) + dx, float(y) + dy) for x, y in (p.get("points") or ())]
                edited_ids.append(f"poly:{idx}")

            elif kind_p == "oval" and 0 <= idx < len(it.ovals):
                if delete:
                    it.ovals.pop(idx)
                else:
                    o = it.ovals[idx]
                    if eff_stroke:
                        o["stroke"] = eff_stroke
                    if clear_fill:
                        o["fill"] = None
                    elif eff_fill:
                        o["fill"] = eff_fill
                    if fill_opacity is not None:
                        o["fill_opacity"] = max(0.0, min(1.0, float(fill_opacity)))
                    if line_width is not None or line_width_scale is not None:
                        o["line_width"] = _lw(float(o.get("line_width", 1.0)))
                    if dashed is not None:
                        o["dashed"] = bool(dashed)
                    o["rx"] = max(0.5, float(o["rx"]) * abs(sx))
                    o["ry"] = max(0.5, float(o["ry"]) * abs(sy))
                    o["cx"] = float(o["cx"]) + dx
                    o["cy"] = float(o["cy"]) + dy
                edited_ids.append(f"oval:{idx}")

            elif kind_p == "rect" and 0 <= idx < len(it.rects):
                if delete:
                    it.rects.pop(idx)
                else:
                    r = it.rects[idx]
                    if eff_stroke:
                        r["stroke"] = eff_stroke
                    if clear_fill:
                        r["fill"] = None
                    elif eff_fill:
                        r["fill"] = eff_fill
                    if fill_opacity is not None:
                        r["fill_opacity"] = max(0.0, min(1.0, float(fill_opacity)))
                    if line_width is not None or line_width_scale is not None:
                        r["line_width"] = _lw(float(r.get("line_width", 1.0)))
                    if dashed is not None:
                        r["dashed"] = bool(dashed)
                    if abs(sx - 1.0) > 1e-4 or abs(sy - 1.0) > 1e-4:
                        mx = 0.5 * (float(r["x0"]) + float(r["x1"]))
                        my = 0.5 * (float(r["y0"]) + float(r["y1"]))
                        hw_r = 0.5 * abs(float(r["x1"]) - float(r["x0"])) * abs(sx)
                        hh_r = 0.5 * abs(float(r["y1"]) - float(r["y0"])) * abs(sy)
                        r["x0"], r["x1"] = mx - hw_r, mx + hw_r
                        r["y0"], r["y1"] = my - hh_r, my + hh_r
                    if dx or dy:
                        r["x0"], r["x1"] = float(r["x0"]) + dx, float(r["x1"]) + dx
                        r["y0"], r["y1"] = float(r["y0"]) + dy, float(r["y1"]) + dy
                edited_ids.append(f"rect:{idx}")

            elif kind_p == "curve" and 0 <= idx < len(it.curves):
                if delete:
                    it.curves.pop(idx)
                else:
                    c = it.curves[idx]
                    if eff_stroke:
                        c["color"] = eff_stroke
                    if line_width is not None or line_width_scale is not None:
                        c["line_width"] = _lw(float(c.get("line_width", 1.0)))
                    if dashed is not None:
                        c["dashed"] = bool(dashed)
                    if dx or dy:
                        c["points"] = [(float(x) + dx, float(y) + dy) for x, y in (c.get("points") or ())]
                edited_ids.append(f"curve:{idx}")

            elif kind_p == "arrow" and 0 <= idx < len(it.arrows):
                if delete:
                    it.arrows.pop(idx)
                else:
                    ar = it.arrows[idx]
                    if eff_stroke:
                        ar["color"] = eff_stroke
                    if line_width is not None or line_width_scale is not None:
                        ar["line_width"] = _lw(float(ar.get("line_width", 1.0)))
                    if head_size is not None:
                        ar["head_size"] = max(120, int(head_size))
                    if head_width is not None:
                        ar["head_width"] = max(60, int(head_width))
                    if dx or dy:
                        ar["tail"] = (float(ar["tail"][0]) + dx, float(ar["tail"][1]) + dy)
                        ar["head"] = (float(ar["head"][0]) + dx, float(ar["head"][1]) + dy)
                edited_ids.append(f"arrow:{idx}")

            elif kind_p == "text" and 0 <= idx < len(it.texts):
                if delete:
                    it.texts.pop(idx)
                else:
                    t = it.texts[idx]
                    if text is not None:
                        col_t = eff_stroke or t.dominant_color()
                        b_t = bool(bold) if bold is not None else t.default_bold
                        sz_t = float(font_size) if font_size is not None else t.size
                        t.raw_content = str(text)
                        t.size = sz_t
                        t.default_bold = b_t
                        t.default_color = col_t
                        t.spans = parse_workbench_text(str(text), default_color=col_t, default_bold=b_t, default_size=sz_t, auto_chem=True)
                    else:
                        if font_size is not None:
                            t.set_size(float(font_size))
                        if eff_stroke:
                            t.recolor(eff_stroke)
                    if dx or dy:
                        t.translate(dx, dy)
                edited_ids.append(f"text:{idx}")

        elif isinstance(it, _ArrowItem):
            if kind_p == "shaft" and 0 <= idx < len(it.shafts):
                sh = it.shafts[idx]
                if eff_stroke:
                    sh["color"] = eff_stroke
                if line_width is not None or line_width_scale is not None:
                    sh["line_width"] = _lw(float(sh.get("line_width", it.line_width)))
                if head_size is not None:
                    sh["head_size"] = max(120, int(head_size))
                if head_width is not None:
                    sh["head_width"] = max(60, int(head_width))
                if dashed is not None:
                    if dashed:
                        sh["line_type"] = "Dashed"
                    else:
                        sh.pop("line_type", None)
                edited_ids.append(f"shaft:{idx}")
            elif kind_p == "text" and 0 <= idx < len(it.labels):
                if delete:
                    it.labels.pop(idx)
                else:
                    lb = it.labels[idx]
                    if font_size is not None:
                        lb.set_size(float(font_size))
                    if eff_stroke:
                        lb.recolor(eff_stroke)
                    if dx or dy:
                        lb.translate(dx, dy)
                edited_ids.append(f"text:{idx}")

    if not edited_ids:
        raise ValueError(f"No matching sub-elements found for part={part!r} on '{it.name}'.")

    return {
        "ok": True,
        "target": str(it.name or it.item_id),
        "edited_parts": edited_ids,
        "deleted": bool(delete),
    }


def explode_item(wb: Canvas, target: Union[str, ItemHandle]) -> Dict[str, Any]:
    """Break a composite `_VectorDrawingItem` apart into independent canvas items (ChemDraw Ungroup / Break Apart)."""
    it = _unwrap_item(wb.resolve(target) if isinstance(target, str) else target)
    if getattr(it, "locked", False):
        raise ValueError(f"Item '{it.name}' is locked.")
    if not isinstance(it, _VectorDrawingItem):
        raise ValueError(f"explode_item operates on composite vector drawings; '{it.name}' is already an atomic '{it.kind}'.")

    base = str(it.name or "part")
    orig_idx = wb._items.index(it)
    wb._items.pop(orig_idx)
    wb._named.pop(it.name, None)
    wb._by_id.pop(it.item_id, None)

    created: List[str] = []
    insert_pos = orig_idx

    def _emit_child(child: Any, suffix: str) -> None:
        nonlocal insert_pos
        nm = _unique_name(wb, f"{base}_{suffix}")
        child.name = nm
        child.item_id = wb._alloc_item_id(child.kind, nm)
        wb._items.insert(insert_pos, child)
        insert_pos += 1
        wb._register_handle(ItemHandle(child, wb), nm)
        created.append(nm)

    for i, r in enumerate(it.rects):
        _emit_child(_VectorDrawingItem(rects=[copy.deepcopy(r)], semantic_role="part_rect"), f"rect_{i + 1}")
    for i, o in enumerate(it.ovals):
        _emit_child(_VectorDrawingItem(ovals=[copy.deepcopy(o)], semantic_role="part_oval"), f"oval_{i + 1}")
    for i, p in enumerate(it.polygons):
        role = "part_arrowhead" if _is_arrowhead_polygon(p) else "part_polygon"
        _emit_child(_VectorDrawingItem(polygons=[copy.deepcopy(p)], semantic_role=role), f"poly_{i + 1}")
    for i, c in enumerate(it.curves):
        _emit_child(_VectorDrawingItem(curves=[copy.deepcopy(c)], semantic_role="part_curve"), f"curve_{i + 1}")
    for i, ln in enumerate(it.lines):
        _emit_child(_VectorDrawingItem(lines=[copy.deepcopy(ln)], semantic_role="part_line"), f"line_{i + 1}")
    for i, ar in enumerate(it.arrows):
        _emit_child(_VectorDrawingItem(arrows=[copy.deepcopy(ar)], semantic_role="part_arrow"), f"arrow_{i + 1}")
    for i, m in enumerate(it.mols):
        _emit_child(_MolItem(copy.deepcopy(m), semantic_role="part_mol"), f"mol_{i + 1}")
    for i, t in enumerate(it.texts):
        _emit_child(copy.deepcopy(t), f"text_{i + 1}")

    return {
        "ok": True,
        "exploded": base,
        "created_count": len(created),
        "created_items": created,
    }


# ---------------------------------------------------------------------------
# 4. Per-Bond Freedom (`edit_bond`) & Per-Atom Freedom (`edit_atom`)
# ---------------------------------------------------------------------------

def _collect_branch_subtree(mol: Any, root_nid: str, blocked_nid: str) -> List[str]:
    """Collect nodes reachable from root_nid without crossing blocked_nid; empty if cyclic with blocked_nid."""
    adj = _mol_adjacency(mol)
    visited = {root_nid}
    stack = [root_nid]
    while stack:
        cur = stack.pop()
        for nb, _ in adj.get(cur, ()):
            if nb == blocked_nid:
                if cur != root_nid:
                    return []  # Bond is inside a ring — only move endpoint, not entire molecule!
                continue
            if nb not in visited:
                visited.add(nb)
                stack.append(nb)
    return list(visited)


def edit_bond(
    wb: Canvas,
    mol_name: str,
    bond_ref: Union[str, Sequence[Any]],
    *,
    order: Optional[Union[str, float, int]] = None,
    display: Optional[str] = None,
    double_position: Optional[str] = None,
    color: Optional[str] = None,
    line_width: Optional[float] = None,
    bold_width: Optional[float] = None,
    bond_spacing: Optional[float] = None,
    hash_spacing: Optional[float] = None,
    dash_pattern: Optional[Sequence[float]] = None,
    stroke_opacity: Optional[float] = None,
    swap_direction: bool = False,
    length_bl: Optional[float] = None,
    length_scale: Optional[float] = None,
    angle_deg: Optional[float] = None,
) -> Dict[str, Any]:
    """ChemDraw Bond Properties + beyond: control every single bond's order, display, double-side, independent width/spacing/dash/opacity, length, and angle."""
    item, mol = _get_mol_item(wb, mol_name)
    if getattr(item, "locked", False):
        raise ValueError(f"Molecule '{mol_name}' is locked.")

    refs = list(bond_ref) if (isinstance(bond_ref, (list, tuple)) and bond_ref and not (len(bond_ref) == 2 and all(isinstance(x, (int, str)) for x in bond_ref) and _find_bond_by_ref(mol, bond_ref, wb, item) is not None)) else [bond_ref]
    matched_bonds: List[Dict[str, Any]] = []
    for br in refs:
        if isinstance(br, str) and br.strip().lower() in ("all", "*"):
            matched_bonds = list(mol._bonds)
            break
        b = _find_bond_by_ref(mol, br, wb, item)
        if b is not None and b not in matched_bonds:
            matched_bonds.append(b)
    if not matched_bonds:
        raise KeyError(f"Bond '{bond_ref}' not found on '{mol_name}'.")

    bl = max(1.0, float(mol.bond_length or wb.bond_length or _DEFAULT_BL))
    disp_alias = {
        "solid": "", "normal": "", "single": "",
        "bold": "Bold", "dash": "Dash", "dashed": "Dash", "hash": "Hash",
        "dot": "Dot", "dotted": "Dot", "wavy": "Wavy",
        "wedge": "WedgeBegin", "wedgebegin": "WedgeBegin", "wedgeend": "WedgeEnd",
        "hashed_wedge": "WedgedHashBegin", "wedgedhashbegin": "WedgedHashBegin", "wedgedhashend": "WedgedHashEnd",
        "hollow_wedge": "HollowWedgeBegin", "hollowwedgebegin": "HollowWedgeBegin",
        "dative": "DativeBegin", "dativebegin": "DativeBegin", "dativeend": "DativeEnd",
    }

    edited_ids: List[str] = []
    for bd in matched_bonds:
        if order is not None:
            bd["order"] = str(order)
        if display is not None:
            dk = str(display).strip().lower().replace("-", "_").replace(" ", "_")
            bd["display"] = disp_alias.get(dk, str(display))
        if double_position is not None:
            dp_c = str(double_position).strip().capitalize()
            if dp_c in ("Left", "Right", "Center"):
                bd["double_position"] = dp_c
        if color is not None:
            bd["color"] = normalize_hex_color(color)
        if line_width is not None:
            bd["line_width"] = max(0.2, float(line_width))
        if bold_width is not None:
            bd["bold_width"] = max(0.4, float(bold_width))
        if bond_spacing is not None:
            bs_v = float(bond_spacing)
            if 0.0 < bs_v <= 1.0:
                bs_v *= 100.0
            bd["bond_spacing"] = max(4.0, bs_v)
        if hash_spacing is not None:
            bd["hash_spacing"] = max(0.8, float(hash_spacing))
        if dash_pattern is not None:
            bd["dash_pattern"] = [max(0.4, float(v)) for v in dash_pattern] if dash_pattern else None
        if stroke_opacity is not None:
            bd["stroke_opacity"] = max(0.0, min(1.0, float(stroke_opacity)))
        if swap_direction:
            bd["b"], bd["e"] = bd["e"], bd["b"]

        # Geometric single-bond length / angle adjustment (moves the smaller branch subtree cleanly!)
        if length_bl is not None or length_scale is not None or angle_deg is not None:
            u_id, v_id = str(bd["b"]), str(bd["e"])
            sub_v = _collect_branch_subtree(mol, v_id, u_id)
            sub_u = _collect_branch_subtree(mol, u_id, v_id)
            # Pick the smaller non-ring branch to move so the parent core stays anchored!
            if sub_v and (not sub_u or len(sub_v) <= len(sub_u)):
                anchor_id, move_id, move_nodes = u_id, v_id, sub_v
            elif sub_u:
                anchor_id, move_id, move_nodes = v_id, u_id, sub_u
            else:
                anchor_id, move_id, move_nodes = u_id, v_id, [v_id]

            ax, ay = float(mol._nodes[anchor_id]["x"]), float(mol._nodes[anchor_id]["y"])
            mx, my = float(mol._nodes[move_id]["x"]), float(mol._nodes[move_id]["y"])
            dx, dy = mx - ax, my - ay
            cur_L = max(1e-3, math.hypot(dx, dy))
            cur_ang = math.atan2(dy, dx)
            tgt_L = (float(length_bl) * bl) if length_bl is not None else (cur_L * float(length_scale) if length_scale is not None else cur_L)
            tgt_ang = math.radians(float(angle_deg)) if angle_deg is not None else cur_ang
            d_ang = tgt_ang - cur_ang
            nmx = ax + tgt_L * math.cos(tgt_ang)
            nmy = ay + tgt_L * math.sin(tgt_ang)
            cs, sn = math.cos(d_ang), math.sin(d_ang)
            for nid_m in move_nodes:
                ox, oy = float(mol._nodes[nid_m]["x"]) - mx, float(mol._nodes[nid_m]["y"]) - my
                rx = ox * cs - oy * sn
                ry = ox * sn + oy * cs
                mol._nodes[nid_m]["x"] = round(nmx + rx, 3)
                mol._nodes[nid_m]["y"] = round(nmy + ry, 3)
        edited_ids.append(str(bd.get("id", f"{bd['b']}-{bd['e']}")))

    mol._stamp_recipe = None
    return {"ok": True, "mol": item.name, "edited_bonds": edited_ids}


_ATOM_VALENCE_SHELLS: Dict[int, Tuple[int, ...]] = {
    1: (1,),
    5: (3,),
    6: (4,),
    7: (3,),
    8: (2,),
    9: (1,),
    14: (4,),
    15: (3, 5),
    16: (2, 4, 6),
    17: (1,),
    35: (1,),
    53: (1,),
}


def _compute_atom_implicit_h(nd: Dict[str, Any], inc_bonds: Sequence[Dict[str, Any]]) -> int:
    """Derive exact implicit hydrogen count from valence conservation (charge + radical + bond order)."""
    if nd.get("num_h") is not None:
        return max(0, int(nd["num_h"]))
    el = int(nd.get("element", 6) or 6)
    chg = int(nd.get("charge", 0) or 0)
    rad = int(nd.get("radical", 0) or 0)
    bo_sum = sum(
        float(b.get("order", 1.0) or 1.0)
        for b in inc_bonds
        if str(b.get("order", "1")).strip().lower() not in ("dative", "hydrogen", "ionic", "0")
    )
    shells = _ATOM_VALENCE_SHELLS.get(el)
    if el == 1 and chg > 0:
        return 0
    if el == 6:
        return max(0, int(round(4 - abs(chg) - rad - bo_sum)))
    if el in (5, 13, 31) and chg < 0 and shells:
        return max(0, int(round(shells[0] - chg - bo_sum - rad)))
    if shells:
        if chg > 0 and el in (7, 8, 15, 16, 17, 35, 53):
            target = shells[0] + chg
        elif chg < 0:
            target = max(0, shells[0] + chg)
        else:
            target = shells[0]
            for sh in shells:
                target = sh
                if sh >= bo_sum - 1e-6:
                    break
        return max(0, int(round(target - bo_sum - rad)))
    return 0


def _build_chem_atom_label(
    mol: Mol,
    nid: str,
    *,
    color: str,
    size: float,
    font_family: Optional[str] = None,
    bold: Optional[bool] = None,
    italic: Optional[bool] = None,
    explicit_just: Optional[str] = None,
    label_dx_pt: float = 0.0,
    label_dy_pt: float = 0.0,
) -> Tuple[List[RichSpan], str, Tuple[float, float], Optional[float]]:
    """Build a ChemDraw-authentic heavy-atom-anchored rich label using valence + VSEPR open-direction (-sum u_i).

    Default layer strictly obeys chemical rules:
      - Heavy atom glyph (C/O/N/S...) is riveted directly over the node vertex (never blind-centering 'CH2').
      - Degree-1 terminals auto-flip along the open direction (H3C- when bond goes right, -CH3 when bond goes left).
      - Degree>=2 internal chain atoms (CH2/CH/NH) extend H toward the uncrowded side; when BOTH horizontal
        neighbors already carry visible labels on a zigzag apex, stack vertically (H2 over C or C over H2) so
        adjacent C-C / C-O bonds remain crisp and unobstructed.
    Freedom layer:
      - If `explicit_just` or `label_dx_pt`/`label_dy_pt` is explicitly supplied, honor it faithfully.
    """
    from rdkit import Chem as _Chem

    nd = mol._nodes[nid]
    adj = _mol_adjacency(mol)
    inc = adj.get(nid, ())
    inc_bonds = [bd for _, bd in inc]
    el = int(nd.get("element", 6) or 6)
    iso = int(nd.get("isotope", 0) or 0)
    chg = int(nd.get("charge", 0) or 0)
    try:
        sym = _Chem.GetPeriodicTable().GetElementSymbol(el) if 1 <= el <= 118 else "C"
    except Exception:
        sym = "C"

    nh = _compute_atom_implicit_h(nd, inc_bonds)
    nx, ny = float(nd["x"]), float(nd["y"])

    # Compute VSEPR open direction vector o = -sum(unit bond vectors)
    vx, vy = 0.0, 0.0
    left_nbr_labeled = False
    right_nbr_labeled = False
    for nb_id, _ in inc:
        nb = mol._nodes.get(nb_id)
        if nb is None:
            continue
        dx_b = float(nb["x"]) - nx
        dy_b = float(nb["y"]) - ny
        ln_b = math.hypot(dx_b, dy_b)
        if ln_b > 1e-4:
            vx += dx_b / ln_b
            vy += dy_b / ln_b
        nb_el = int(nb.get("element", 6) or 6)
        nb_visible = bool(nb.get("label_spans")) or (nb_el not in (0, 6)) or bool(nb.get("charge")) or bool(nb.get("isotope"))
        if nb_visible:
            if dx_b < -0.5:
                left_nbr_labeled = True
            elif dx_b > 0.5:
                right_nbr_labeled = True
    ox_vec, oy_vec = -vx, -vy

    def _mk_span(txt: str, script: str = "normal") -> RichSpan:
        return RichSpan(
            text=txt,
            color=color,
            bold=bool(bold) if bold is not None else False,
            italic=bool(italic) if italic is not None else False,
            script=script,
            size=size,
            font_family=font_family,
        )

    def _chg_str(c: int) -> str:
        if c == 1:
            return "+"
        if c == -1:
            return "-"
        return f"{c}+" if c > 1 else f"{abs(c)}-"

    # Helper to construct left-aligned (CH3 / OH) or right-aligned (H3C / HO) single-line spans
    def _single_line_spans(h_first: bool) -> List[RichSpan]:
        out: List[RichSpan] = []
        if h_first and nh > 0:
            out.append(_mk_span("H"))
            if nh > 1:
                out.append(_mk_span(str(nh), script="sub"))
            if iso > 0:
                out.append(_mk_span(str(iso), script="super"))
            out.append(_mk_span(sym))
        else:
            if iso > 0:
                out.append(_mk_span(str(iso), script="super"))
            out.append(_mk_span(sym))
            if nh > 0:
                out.append(_mk_span("H"))
                if nh > 1:
                    out.append(_mk_span(str(nh), script="sub"))
        if chg != 0:
            out.append(_mk_span(_chg_str(chg), script="super"))
        return out

    # Explicit user justification override (freedom layer — never block!)
    if explicit_just is not None:
        ej = str(explicit_just).strip().capitalize()
        if ej == "Right":
            spans = _single_line_spans(h_first=(nh > 0))
            off = (0.36 * size + label_dx_pt, 0.36 * size + label_dy_pt)
            return spans, "Right", off, None
        if ej == "Center":
            spans = _single_line_spans(h_first=False)
            off = (0.0 + label_dx_pt, 0.35 * size + label_dy_pt)
            return spans, "Center", off, None
        spans = _single_line_spans(h_first=False)
        off = (-0.36 * size + label_dx_pt, 0.36 * size + label_dy_pt)
        return spans, "Left", off, None

    # Default chemical-truth layer (heavy atom riveted to vertex)
    if nh == 0 and iso == 0 and chg == 0:
        return _single_line_spans(h_first=False), "Center", (label_dx_pt, 0.35 * size + label_dy_pt), None

    deg = len(inc)
    if deg <= 1:
        # Terminal atom: flip H to the open quadrant so heavy atom sits on vertex and H extends outward
        if ox_vec < -0.18:
            return _single_line_spans(h_first=True), "Right", (0.36 * size + label_dx_pt, 0.36 * size + label_dy_pt), None
        return _single_line_spans(h_first=False), "Left", (-0.36 * size + label_dx_pt, 0.36 * size + label_dy_pt), None

    # Internal atom (degree >= 2, e.g. CH2 / CH / NH on chain or ring)
    # 1. Horizontally asymmetric VSEPR open quadrant (e.g. left/right ring vertex) -> extend horizontally outward
    if ox_vec < -0.25:
        return _single_line_spans(h_first=True), "Right", (0.36 * size + label_dx_pt, 0.36 * size + label_dy_pt), None
    if ox_vec > 0.25:
        return _single_line_spans(h_first=False), "Left", (-0.36 * size + label_dx_pt, 0.36 * size + label_dy_pt), None

    # 2. Zigzag peak/valley (VSEPR open vector points vertically UP or DOWN, |ox_vec| <= 0.25, |oy_vec| > 0.35):
    # Place H2/H strictly along the vertical open direction -v (tight ChemDraw stacked H2/C or C/H2) so the
    # horizontal bond corridor on BOTH sides remains completely unobstructed regardless of labeling order!
    if abs(oy_vec) > 0.35 and nh > 0:
        lh_compact = 0.92
        line_step = lh_compact * size
        h_part = [_mk_span("H")] + ([_mk_span(str(nh), script="sub")] if nh > 1 else [])
        c_part = ([_mk_span(str(iso), script="super")] if iso > 0 else []) + [_mk_span(sym)] + ([_mk_span(_chg_str(chg), script="super")] if chg else [])
        if oy_vec < 0.0:
            # Open space ABOVE vertex (inverted-V peak): H2 tightly above C, C riveted directly on vertex
            spans_st = h_part + [_mk_span("\n")] + c_part
            return spans_st, "Center", (label_dx_pt, 0.35 * size - line_step + label_dy_pt), lh_compact
        # Open space BELOW vertex (V valley): C riveted directly on vertex, H2 tightly below C
        spans_st = c_part + [_mk_span("\n")] + h_part
        return spans_st, "Center", (label_dx_pt, 0.35 * size + label_dy_pt), lh_compact

    if right_nbr_labeled and not left_nbr_labeled:
        return _single_line_spans(h_first=True), "Right", (0.36 * size + label_dx_pt, 0.36 * size + label_dy_pt), None
    return _single_line_spans(h_first=False), "Left", (-0.36 * size + label_dx_pt, 0.36 * size + label_dy_pt), None


def edit_atom(
    wb: Canvas,
    mol_name: str,
    atom_ref: Union[int, str],
    *,
    dx_bl: float = 0.0,
    dy_bl: float = 0.0,
    label_dx_bl: float = 0.0,
    label_dy_bl: float = 0.0,
    label: Optional[str] = None,
    color: Optional[str] = None,
    label_size: Optional[float] = None,
    font_family: Optional[str] = None,
    bold: Optional[bool] = None,
    italic: Optional[bool] = None,
    just: Optional[str] = None,
    show_h: Optional[bool] = None,
    charge: Optional[int] = None,
    radical: Optional[int] = None,
    isotope: Optional[int] = None,
) -> Dict[str, Any]:
    """ChemDraw Atom Properties + coordinate nudge + explicit carbon H display (`CH3`/`CH2`/`CH`).

    Default behavior follows chemical truth (heavy-atom vertex anchoring + VSEPR open-direction flipping
    + unified heteroatom styling); explicit `just`, `dx_bl`/`dy_bl`, `label_dx_bl`/`label_dy_bl`, `label_size`,
    `bold`/`italic`, and `label` overrides are always honored freely.
    """
    item, mol = _get_mol_item(wb, mol_name)
    if getattr(item, "locked", False):
        raise ValueError(f"Molecule '{mol_name}' is locked.")

    nid = _resolve_atom_ref(wb, item, mol, int(atom_ref) if isinstance(atom_ref, str) and atom_ref.strip().isdigit() else atom_ref)
    nd = mol._nodes[nid]
    bl = max(1.0, float(mol.bond_length or wb.bond_length or _DEFAULT_BL))

    if dx_bl or dy_bl:
        nd["x"] = round(float(nd["x"]) + float(dx_bl) * bl, 3)
        nd["y"] = round(float(nd["y"]) + float(dy_bl) * bl, 3)
    if charge is not None:
        nd["charge"] = int(charge)
    if radical is not None:
        nd["radical"] = max(0, int(radical))
    if isotope is not None:
        nd["isotope"] = max(0, int(isotope))
    if color is not None:
        col_h = normalize_hex_color(color)
        nd["color"] = col_h
        if nd.get("label_spans"):
            nd["label_spans"] = [sp.with_color(col_h) for sp in nd["label_spans"]]
    if label_size is not None:
        nd["label_size"] = max(4.5, float(label_size))
        if nd.get("label_spans"):
            nd["label_spans"] = [sp.with_size(float(label_size)) for sp in nd["label_spans"]]

    eff_col = normalize_hex_color(nd.get("color", "#000000"))
    eff_sz = float(nd.get("label_size", mol.label_size or wb.label_size or 10.0))
    eff_font = normalize_font_name(font_family) if font_family else None
    ldx_pt = float(label_dx_bl) * bl
    ldy_pt = float(label_dy_bl) * bl
    elem = int(nd.get("element", 6) or 6)
    has_style_override = (
        label_size is not None
        or eff_font is not None
        or bold is not None
        or italic is not None
        or just is not None
        or bool(label_dx_bl)
        or bool(label_dy_bl)
    )

    if label is not None:
        mol.set_label(nid, str(label), color=eff_col)
        if label_size is not None and nd.get("label_spans"):
            nd["label_size"] = eff_sz
            nd["label_spans"] = [sp.with_size(eff_sz) for sp in nd["label_spans"]]
        if just is not None:
            ej = str(just).strip().capitalize()
            nd["label_just"] = ej
            nd["label_offset"] = (
                (0.36 * eff_sz if ej == "Right" else (-0.36 * eff_sz if ej == "Left" else 0.0)) + ldx_pt,
                0.36 * eff_sz + ldy_pt,
            )
        elif ldx_pt or ldy_pt:
            cur_ox, cur_oy = nd.get("label_offset") or (0.0, 0.35 * eff_sz)
            nd["label_offset"] = (float(cur_ox) + ldx_pt, float(cur_oy) + ldy_pt)
    elif show_h is not None:
        if show_h:
            spans_h, just_h, off_h, lh_h = _build_chem_atom_label(
                mol,
                nid,
                color=eff_col,
                size=eff_sz,
                font_family=eff_font,
                bold=bold,
                italic=italic,
                explicit_just=just,
                label_dx_pt=ldx_pt,
                label_dy_pt=ldy_pt,
            )
            nd["label_spans"] = spans_h
            nd["label_just"] = just_h
            nd["label_offset"] = off_h
            nd["label_size"] = eff_sz
            if lh_h is not None:
                nd["label_line_height"] = lh_h
            else:
                nd.pop("label_line_height", None)
        else:
            nd.pop("label_spans", None)
            nd.pop("label_offset", None)
            nd.pop("label_line_height", None)
            if just is None:
                nd["label_just"] = ""
    elif not nd.get("label_spans") and has_style_override and (elem != 6 or nd.get("charge") or nd.get("radical") or nd.get("isotope")):
        # Unified Atom pipeline: styling a standard heteroatom (O/N/S/halogen) materializes its real H-aware label
        # so label_size / bold / italic / font_family / just / offset ALWAYS take effect in CDXML, SVG, and PNG!
        spans_het, just_het, off_het, lh_het = _build_chem_atom_label(
            mol,
            nid,
            color=eff_col,
            size=eff_sz,
            font_family=eff_font,
            bold=bold,
            italic=italic,
            explicit_just=just,
            label_dx_pt=ldx_pt,
            label_dy_pt=ldy_pt,
        )
        nd["label_spans"] = spans_het
        nd["label_just"] = just_het
        nd["label_offset"] = off_het
        nd["label_size"] = eff_sz
        if lh_het is not None:
            nd["label_line_height"] = lh_het
        else:
            nd.pop("label_line_height", None)
    else:
        if just is not None:
            ej = str(just).strip().capitalize()
            nd["label_just"] = ej
            if nd.get("label_spans"):
                nd["label_offset"] = (
                    (0.36 * eff_sz if ej == "Right" else (-0.36 * eff_sz if ej == "Left" else 0.0)) + ldx_pt,
                    0.36 * eff_sz + ldy_pt,
                )
        elif (ldx_pt or ldy_pt) and nd.get("label_spans"):
            cur_ox, cur_oy = nd.get("label_offset") or (0.0, 0.35 * eff_sz)
            nd["label_offset"] = (float(cur_ox) + ldx_pt, float(cur_oy) + ldy_pt)

    if nd.get("label_spans") and (eff_font or bold is not None or italic is not None):
        nd["label_spans"] = [
            RichSpan(
                text=sp.text, color=sp.color,
                bold=bool(bold) if bold is not None else sp.bold,
                italic=bool(italic) if italic is not None else sp.italic,
                underline=sp.underline, script=sp.script, is_symbol=sp.is_symbol,
                size=sp.size, font_family=eff_font or sp.font_family,
            )
            for sp in nd["label_spans"]
        ]

    # When an internal neighbor was previously materialized with show_h=True and its neighbor just became labeled,
    # its H-side remains valid; never mutate user's explicit overrides on other atoms.
    mol._stamp_recipe = None
    return {"ok": True, "mol": item.name, "node_id": nid, "x": nd["x"], "y": nd["y"]}


# ---------------------------------------------------------------------------
# 5. Document Settings, Style Eyedropper, Native Free Primitives & Vertex Surgery
# ---------------------------------------------------------------------------

def doc_settings(
    wb: Canvas,
    *,
    bond_length: Optional[float] = None,
    line_width: Optional[float] = None,
    bold_width: Optional[float] = None,
    bond_spacing: Optional[float] = None,
    hash_spacing: Optional[float] = None,
    label_size: Optional[float] = None,
    caption_size: Optional[float] = None,
    font_family: Optional[str] = None,
    apply_to_existing: bool = True,
) -> Dict[str, Any]:
    """ChemDraw Document Settings: freely configure global bond length, stroke widths, spacing, typography & propagate to live canvas."""
    if bond_length is not None:
        wb.bond_length = max(6.0, float(bond_length))
    if line_width is not None:
        wb.line_width = max(0.25, float(line_width))
    if bold_width is not None:
        wb.bold_width = max(0.5, float(bold_width))
    if bond_spacing is not None:
        wb.bond_spacing = max(5.0, float(bond_spacing))
    if hash_spacing is not None:
        wb.hash_spacing = max(0.8, float(hash_spacing))
    if label_size is not None:
        wb.label_size = max(5.0, float(label_size))
    if caption_size is not None:
        wb.caption_size = max(5.0, float(caption_size))
    if font_family is not None:
        wb.metadata["font_family"] = normalize_font_name(font_family)

    # Keep wb.metrics strictly synchronized with live Canvas metrics so downstream builders inherit them
    if hasattr(wb, "metrics") and wb.metrics is not None:
        try:
            from dataclasses import replace as _dc_rep_m

            wb.metrics = _dc_rep_m(
                wb.metrics,
                bond_length=float(wb.bond_length),
                line_width=float(wb.line_width),
                bold_width=float(wb.bold_width),
                bond_spacing=float(getattr(wb, "bond_spacing", 18.0)),
                hash_spacing=float(getattr(wb, "hash_spacing", 5.05)),
                label_size=float(wb.label_size),
                caption_size=float(wb.caption_size),
            )
        except Exception:
            pass

    if apply_to_existing:
        from dataclasses import replace as _dc_rep_sp

        for it in wb._items:
            if getattr(it, "locked", False):
                continue
            if isinstance(it, _MolItem):
                if line_width is not None:
                    it.mol.line_width = wb.line_width
                if bold_width is not None:
                    it.mol.bold_width = wb.bold_width
                if label_size is not None:
                    it.mol.label_size = wb.label_size
                    for nd in it.mol._nodes.values():
                        nd["label_size"] = wb.label_size
                        if nd.get("label_spans"):
                            nd["label_spans"] = [
                                _dc_rep_sp(sp, size=wb.label_size) if isinstance(sp, RichSpan) else sp
                                for sp in nd["label_spans"]
                            ]
            elif isinstance(it, _TextItem):
                if caption_size is not None:
                    it.set_size(wb.caption_size)
                if font_family is not None:
                    fn = normalize_font_name(font_family)
                    it.font_family = fn
                    it.spans = [sp.with_font(fn) for sp in it.spans]
            elif isinstance(it, (_ArrowItem, _CurvedArrowItem)):
                if line_width is not None:
                    it.line_width = wb.line_width
                    if isinstance(it, _ArrowItem):
                        for sh in it.shafts:
                            sh["line_width"] = wb.line_width

    return {
        "ok": True,
        "bond_length": wb.bond_length,
        "line_width": wb.line_width,
        "bold_width": wb.bold_width,
        "bond_spacing": getattr(wb, "bond_spacing", 18.0),
        "hash_spacing": getattr(wb, "hash_spacing", 2.5),
        "label_size": wb.label_size,
        "caption_size": wb.caption_size,
        "font_family": wb.metadata.get("font_family"),
    }


def copy_style(
    wb: Canvas,
    source: Union[str, ItemHandle],
    targets: Union[str, Dict[str, Any], Sequence[Any]],
) -> Dict[str, Any]:
    """Style Eyedropper (beyond ChemDraw!): extract visual styling from `source` and apply cleanly onto `targets`."""
    src_it = _unwrap_item(wb.resolve(source) if isinstance(source, str) else source)
    kwargs: Dict[str, Any] = {}
    if isinstance(src_it, _ArrowItem):
        sh0 = src_it.shafts[0] if src_it.shafts else {}
        kwargs.update({
            "color": sh0.get("color", src_it.color),
            "line_width": float(sh0.get("line_width", src_it.line_width)),
            "head_size": int(sh0.get("head_size", src_it.head_size)),
            "head_width": int(sh0.get("head_width", getattr(src_it, "head_width", 300))),
            "head_center_size": int(sh0.get("head_center_size", getattr(src_it, "head_center_size", 750))),
            "dash_pattern": sh0.get("dash_pattern"),
            "dashed": str(sh0.get("line_type", "")).lower() == "dashed",
        })
    elif isinstance(src_it, _CurvedArrowItem):
        kwargs.update({
            "color": src_it.color,
            "line_width": float(src_it.line_width),
            "head_size": int(src_it.head_size),
            "head_width": int(getattr(src_it, "head_width", 300)),
            "head_center_size": int(getattr(src_it, "head_center_size", 750)),
            "dashed": bool(src_it.dashed),
            "dash_pattern": getattr(src_it, "dash_pattern", None),
        })
    elif isinstance(src_it, _TextItem):
        kwargs.update({
            "color": src_it.dominant_color(),
            "font_size": float(src_it.size),
            "font_family": src_it.font_family,
            "bold": bool(src_it.default_bold),
            "italic": bool(src_it.default_italic),
            "line_height": src_it.line_height,
            "bg_color": getattr(src_it, "bg_color", None),
            "bg_border": getattr(src_it, "bg_border", None),
        })
    elif isinstance(src_it, _BoxItem):
        kwargs.update({
            "stroke": src_it.border,
            "fill": src_it.fill if src_it.fill else "none",
            "line_width": float(src_it.line_width),
            "dashed": bool(src_it.dashed),
            "corner_radius": getattr(src_it, "corner_radius", 0),
            "shadow": bool(getattr(src_it, "shadow", False)),
        })
    elif isinstance(src_it, _MolItem):
        b0 = src_it.mol._bonds[0] if src_it.mol._bonds else {}
        kwargs.update({
            "color": b0.get("color", "#000000"),
            "line_width": float(getattr(src_it.mol, "line_width", None) or wb.line_width or 0.6),
            "label_size": float(src_it.mol.label_size or wb.label_size or 10.0),
        })
    elif isinstance(src_it, _VectorDrawingItem):
        if src_it.lines:
            kwargs["stroke"] = src_it.lines[0].get("color")
            kwargs["line_width"] = float(src_it.lines[0].get("line_width", 1.0))
        if src_it.rects:
            if src_it.rects[0].get("fill"):
                kwargs["fill"] = src_it.rects[0]["fill"]
            if src_it.rects[0].get("stroke"):
                kwargs["stroke"] = src_it.rects[0]["stroke"]
        elif src_it.polygons:
            if src_it.polygons[0].get("fill"):
                kwargs["fill"] = src_it.polygons[0]["fill"]
            if src_it.polygons[0].get("stroke"):
                kwargs["stroke"] = src_it.polygons[0]["stroke"]

    clean_kw = {k: v for k, v in kwargs.items() if v is not None}
    res = style_item(wb, targets, **clean_kw)
    res["source"] = str(src_it.name or src_it.item_id)
    res["copied_attributes"] = sorted(clean_kw.keys())
    return res


def draw_primitive(
    wb: Canvas,
    kind: str,
    *,
    points_bl: Optional[Sequence[Sequence[float]]] = None,
    at_bl: Optional[Sequence[float]] = None,
    width_bl: float = 2.5,
    height_bl: float = 1.6,
    color: str = "#0F172A",
    stroke: Optional[str] = None,
    fill: Optional[str] = None,
    fill_gradient: Optional[Sequence[str]] = None,
    gradient_orient: str = "v",
    fill_opacity: float = 1.0,
    stroke_opacity: float = 1.0,
    line_width: Optional[float] = None,
    dashed: bool = False,
    dash_pattern: Optional[Sequence[float]] = None,
    wavy: bool = False,
    closed: bool = True,
    corner_radius: float = 0.0,
    gradient_sphere: bool = False,
    head_size: int = 800,
    head_width: int = 300,
    head_center_size: int = 750,
    head_type: str = "Full",
    bend_bl: float = 0.6,
    label: Optional[str] = None,
    layer: str = "foreground",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Native free-form vector primitive drawer (line, bezier, polygon, rect, oval, arrow, curved_arrow) with 100% open styling."""
    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    lw = float(line_width) if line_width is not None else max(0.60, float(wb.line_width or 0.60))
    scol = normalize_hex_color(stroke or color)
    fcol = None if (fill is None or str(fill).strip().lower() in ("", "none", "transparent")) else normalize_hex_color(fill)
    pts_pt = [(float(p[0]) * bl, float(p[1]) * bl) for p in (points_bl or ())]
    cx, cy = (float(at_bl[0]) * bl, float(at_bl[1]) * bl) if (at_bl and len(at_bl) >= 2) else (0.0, 0.0)
    k = str(kind or "line").strip().lower().replace("-", "_")
    nm = _unique_name(wb, str(name or f"prim_{k}"))

    if k == "curved_arrow":
        p1 = pts_pt[0] if len(pts_pt) >= 1 else (cx - 1.2 * bl, cy)
        p2 = pts_pt[1] if len(pts_pt) >= 2 else (cx + 1.2 * bl, cy)
        h = wb.curved_arrow(p1, p2, bend=float(bend_bl) * bl, color=scol, line_width=lw, head_size=int(head_size), name=nm)
        it_ca = _unwrap_item(h)
        it_ca.head_width = int(head_width)
        it_ca.head_center_size = int(head_center_size)
        it_ca.head_type = str(head_type)
        it_ca.dashed = bool(dashed)
        if dash_pattern:
            it_ca.dash_pattern = [max(0.4, float(v)) for v in dash_pattern]
        it_ca.stroke_opacity = max(0.0, min(1.0, float(stroke_opacity)))
        return {"ok": True, "name": nm, "kind": k}

    rects: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    polygons: List[Dict[str, Any]] = []
    curves: List[Dict[str, Any]] = []
    lines: List[Dict[str, Any]] = []
    arrows: List[Dict[str, Any]] = []
    texts: List[_TextItem] = []

    if k == "line":
        p1 = pts_pt[0] if len(pts_pt) >= 1 else (cx - 0.5 * width_bl * bl, cy)
        p2 = pts_pt[1] if len(pts_pt) >= 2 else (cx + 0.5 * width_bl * bl, cy)
        ln_d: Dict[str, Any] = {"x0": p1[0], "y0": p1[1], "x1": p2[0], "y1": p2[1], "color": scol, "line_width": lw, "dashed": bool(dashed), "wavy": bool(wavy), "layer": layer}
        if dash_pattern:
            ln_d["dash_pattern"] = [max(0.4, float(v)) for v in dash_pattern]
        if float(stroke_opacity) < 0.999:
            ln_d["stroke_opacity"] = max(0.0, min(1.0, float(stroke_opacity)))
        lines.append(ln_d)
    elif k == "arrow":
        p1 = pts_pt[0] if len(pts_pt) >= 1 else (cx - 0.5 * width_bl * bl, cy)
        p2 = pts_pt[1] if len(pts_pt) >= 2 else (cx + 0.5 * width_bl * bl, cy)
        arrows.append({
            "tail": p1, "head": p2, "color": scol, "line_width": lw,
            "head_type": str(head_type), "head_size": int(head_size),
            "head_width": int(head_width), "head_center_size": int(head_center_size),
        })
    elif k in ("bezier", "curve"):
        if len(pts_pt) < 4:
            pts_pt = [(cx - 1.5 * bl, cy), (cx - 0.5 * bl, cy - 1.2 * bl), (cx + 0.5 * bl, cy + 1.2 * bl), (cx + 1.5 * bl, cy)]
        curves.append({"points": pts_pt, "color": scol, "line_width": lw, "dashed": bool(dashed)})
    elif k in ("polygon", "polyline"):
        if len(pts_pt) < 3:
            pts_pt = [(cx, cy - 0.8 * bl), (cx + 0.9 * bl, cy + 0.7 * bl), (cx - 0.9 * bl, cy + 0.7 * bl)]
        poly_d: Dict[str, Any] = {
            "points": pts_pt, "closed": bool(closed and k != "polyline"),
            "fill": fcol, "fill_opacity": max(0.0, min(1.0, float(fill_opacity))),
            "stroke": scol, "line_width": lw, "dashed": bool(dashed), "layer": layer,
        }
        if dash_pattern:
            poly_d["dash_pattern"] = [max(0.4, float(v)) for v in dash_pattern]
        if float(stroke_opacity) < 0.999:
            poly_d["stroke_opacity"] = max(0.0, min(1.0, float(stroke_opacity)))
        polygons.append(poly_d)
    elif k == "rect":
        x0, y0 = cx - 0.5 * width_bl * bl, cy - 0.5 * height_bl * bl
        x1, y1 = cx + 0.5 * width_bl * bl, cy + 0.5 * height_bl * bl
        rd: Dict[str, Any] = {
            "x0": x0, "y0": y0, "x1": x1, "y1": y1,
            "fill": fcol, "fill_opacity": max(0.0, min(1.0, float(fill_opacity))),
            "stroke": scol, "line_width": lw, "dashed": bool(dashed), "layer": layer,
            "rounded": float(corner_radius) > 0.0, "corner_radius": int(round(float(corner_radius))),
        }
        if fill_gradient and len(fill_gradient) >= 2:
            rd["fill_gradient"] = [normalize_hex_color(c) for c in fill_gradient]
            rd["gradient_orient"] = str(gradient_orient)
        rects.append(rd)
    elif k in ("oval", "circle", "ellipse"):
        ovals.append({
            "cx": cx, "cy": cy, "rx": 0.5 * width_bl * bl, "ry": 0.5 * height_bl * bl,
            "fill": fcol, "fill_opacity": max(0.0, min(1.0, float(fill_opacity))),
            "stroke": scol, "line_width": lw, "dashed": bool(dashed),
            "gradient_sphere": bool(gradient_sphere), "layer": layer,
        })
    else:
        raise ValueError(f"Unsupported primitive kind '{kind}'. Use line|arrow|curved_arrow|bezier|polygon|polyline|rect|oval.")

    if label and str(label).strip():
        tx_l = sum(p[0] for p in pts_pt) / len(pts_pt) if pts_pt else cx
        ty_l = sum(p[1] for p in pts_pt) / len(pts_pt) if pts_pt else cy
        texts.append(make_vector_text(str(label), tx_l, ty_l, size=float(wb.label_size or 10.0) * 0.9, color=scol, auto_chem=True))

    vi = _VectorDrawingItem(
        rects=rects, ovals=ovals, polygons=polygons, curves=curves, lines=lines, arrows=arrows, texts=texts,
        name=nm, semantic_role=f"primitive_{k}",
    )
    register_canvas_item(wb, vi, to_back=(str(layer).lower() == "bg"))
    return {"ok": True, "name": nm, "kind": k}


def edit_vertices(
    wb: Canvas,
    target: Union[str, ItemHandle],
    *,
    part: Optional[str] = None,
    move: Optional[Dict[str, Sequence[float]]] = None,
    set_points: Optional[Dict[str, Sequence[float]]] = None,
    insert: Optional[Dict[str, Sequence[float]]] = None,
    delete_indices: Optional[Sequence[int]] = None,
    closed: Optional[bool] = None,
) -> Dict[str, Any]:
    """Direct vertex-level surgery on any polygon, bezier curve, or composite vector part (beyond ChemDraw!)."""
    it = _unwrap_item(wb.resolve(target) if isinstance(target, str) else target)
    if not isinstance(it, _VectorDrawingItem):
        raise TypeError(f"edit_vertices operates on vector drawings; got '{it.kind}'.")
    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))

    # Resolve target geometry container
    container: Optional[Dict[str, Any]] = None
    if part and ":" in str(part):
        pk, pidx_s = str(part).strip().lower().split(":", 1)
        pidx = int(pidx_s)
        if pk in ("poly", "polygon") and 0 <= pidx < len(it.polygons):
            container = it.polygons[pidx]
        elif pk == "curve" and 0 <= pidx < len(it.curves):
            container = it.curves[pidx]
    else:
        if it.polygons:
            container = it.polygons[0]
        elif it.curves:
            container = it.curves[0]
    if container is None:
        raise ValueError(f"No polygon or curve found in '{it.name}' (part={part!r}).")

    pts = [(float(p[0]), float(p[1])) for p in (container.get("points") or ())]
    if move:
        for k_idx, delta in move.items():
            idx = int(k_idx)
            if 0 <= idx < len(pts):
                pts[idx] = (pts[idx][0] + float(delta[0]) * bl, pts[idx][1] + float(delta[1]) * bl)
    if set_points:
        for k_idx, xy in set_points.items():
            idx = int(k_idx)
            if 0 <= idx < len(pts):
                pts[idx] = (float(xy[0]) * bl, float(xy[1]) * bl)
    if insert:
        for k_idx, xy in sorted(((int(k), v) for k, v in insert.items()), reverse=True):
            idx = max(0, min(len(pts), k_idx))
            pts.insert(idx, (float(xy[0]) * bl, float(xy[1]) * bl))
    if delete_indices:
        for idx in sorted({int(i) for i in delete_indices}, reverse=True):
            if 0 <= idx < len(pts) and len(pts) > 2:
                pts.pop(idx)
    container["points"] = pts
    if closed is not None:
        container["closed"] = bool(closed)

    return {"ok": True, "target": str(it.name), "vertex_count": len(pts)}
