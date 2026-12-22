"""Deterministic Agent-Native kernel primitives for ChemSmith Workbench (v0.7.0).

Centralizes five orthogonal invariants so neither small nor frontier models have
to guess pixel coordinates, z-layer numbers, trim distances, or collision angles:

1. ``SemanticZStack``  — 6-tier physical z-ordering derived from object semantics.
2. ``MetricContext``   — single bond-length (BL) proportional metric system.
3. ``ObstacleRouter``  — deterministic obstacle-aware side & sagitta selection for arcs.
4. ``FragmentSolver``  — rigid-core DOF discrete-angle overlap resolver for Mol edits.
5. ``detect_canvas_conflicts`` — structured box-overflow and ink-overlap diagnostics
   powering both programmatic assertions and visual Sight Overlay highlights.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

BBox = Tuple[float, float, float, float]
Point = Tuple[float, float]


# ---------------------------------------------------------------------------
# 1. SemanticZStack — 6-tier physical z-ordering
# ---------------------------------------------------------------------------


class SemanticZStack:
    """Six strictly-ordered semantic drawing tiers eliminating manual z guessing."""

    CANVAS_BG: float = 0.0
    CARD_FILL: float = 10.0
    CARD_BORDER: float = 12.0
    HIGHLIGHT_HALO: float = 20.0
    STRUCTURE_AND_DIAGRAM: float = 30.0
    ARROWS_AND_CURVES: float = 40.0
    LABELS_AND_BADGES: float = 50.0
    MASK_PILL: float = 54.0
    OVERLAY_ANNOTATION: float = 65.0

    _ALIAS_MAP: Dict[str, float] = {
        "canvas_bg": CANVAS_BG,
        "bg": CARD_FILL,
        "background": CARD_FILL,
        "card": CARD_FILL,
        "card_fill": CARD_FILL,
        "card_border": CARD_BORDER,
        "halo": HIGHLIGHT_HALO,
        "highlight": HIGHLIGHT_HALO,
        "highlight_halo": HIGHLIGHT_HALO,
        "mid": STRUCTURE_AND_DIAGRAM,
        "structure": STRUCTURE_AND_DIAGRAM,
        "structure_and_diagram": STRUCTURE_AND_DIAGRAM,
        "diagram": STRUCTURE_AND_DIAGRAM,
        "foreground": STRUCTURE_AND_DIAGRAM + 3.5,
        "fg": STRUCTURE_AND_DIAGRAM + 3.5,
        "arrow": ARROWS_AND_CURVES,
        "arrows": ARROWS_AND_CURVES,
        "arrows_and_curves": ARROWS_AND_CURVES,
        "curve": ARROWS_AND_CURVES,
        "label": LABELS_AND_BADGES,
        "labels": LABELS_AND_BADGES,
        "labels_and_badges": LABELS_AND_BADGES,
        "badge": LABELS_AND_BADGES + 2.0,
        "mask": MASK_PILL,
        "mask_pill": MASK_PILL,
        "overlay": OVERLAY_ANNOTATION,
    }

    @classmethod
    def resolve(cls, tier: Optional[str], z_seq: float = 0.0, *, default: float = STRUCTURE_AND_DIAGRAM) -> float:
        """Map a semantic layer name plus document order sequence into a monotonic float z."""
        key = str(tier or "").strip().lower()
        base = cls._ALIAS_MAP.get(key, default)
        return float(base) + min(1.8, float(z_seq) * 1e-4)

    @classmethod
    def canonical_name(cls, tier: Optional[str]) -> str:
        """Normalize legacy or shorthand tier hints to canonical semantic tier tokens."""
        key = str(tier or "").strip().lower()
        if key in ("canvas_bg",):
            return "canvas_bg"
        if key in ("bg", "background", "card", "card_fill"):
            return "card_fill"
        if key in ("halo", "highlight", "highlight_halo"):
            return "highlight_halo"
        if key in ("mid", "structure", "structure_and_diagram", "diagram"):
            return "structure"
        if key in ("fg", "foreground"):
            return "foreground"
        if key in ("arrow", "arrows", "arrows_and_curves", "curve"):
            return "arrows"
        if key in ("badge", "label", "labels", "labels_and_badges"):
            return "badge"
        if key in ("mask", "mask_pill"):
            return "mask"
        return "structure"


# ---------------------------------------------------------------------------
# 2. MetricContext — Single Bond-Length (BL) Proportional System
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class MetricContext:
    """Proportional geometry metrics anchored to document ``bond_length`` (BL)."""

    bond_length: float = 25.2
    line_width: float = 1.59
    bold_width: float = 3.66
    bond_spacing: float = 18.0
    hash_spacing: float = 5.05
    margin_width: float = 2.01
    label_size: float = 14.0
    caption_size: float = 12.0

    def pt(self, value_bl: float) -> float:
        """Convert dimensionless bond-length units (BL) into points."""
        return float(value_bl) * float(self.bond_length)

    def bl(self, value_pt: float) -> float:
        """Convert points into dimensionless bond-length units (BL)."""
        denom = float(self.bond_length) if abs(self.bond_length) > 1e-6 else 25.2
        return float(value_pt) / denom

    def scale_factor(self, ref_bl: float = 25.2) -> float:
        """Return proportional scale relative to the standard 25.2 pt paper bond length."""
        return float(self.bond_length) / float(ref_bl)

    def default_gap(self, kind: str = "mol") -> float:
        """Return canonical spacing in points scaled proportionally to ``bond_length``."""
        k = str(kind or "mol").strip().lower()
        factors = {
            "mol": 0.85,
            "compact": 0.65,
            "arrow": 0.55,
            "text": 0.45,
            "card": 0.60,
            "card_pad": 0.52,
            "row": 1.10,
            "section": 1.45,
            "ink_margin": 0.09,
        }
        return self.pt(factors.get(k, 0.75))

    def arrowhead_metrics(self, head_size: int = 700, *, scale: float = 1.0) -> Tuple[float, float, float]:
        """Return ``(head_len, half_width, notch_frac)`` following canonical 2000:1750:500 ratios."""
        base_len = 6.2 * self.scale_factor(25.2) * max(0.70, min(1.35, float(head_size) / 700.0)) * float(scale)
        half_w = 0.42 * base_len
        notch_frac = 0.78
        return (base_len, half_w, notch_frac)


# ---------------------------------------------------------------------------
# 3. Geometry Helpers & ObstacleRouter (Deterministic Arc Side Selection)
# ---------------------------------------------------------------------------


def bbox_expand(box: BBox, margin: float) -> BBox:
    return (box[0] - margin, box[1] - margin, box[2] + margin, box[3] + margin)


def bbox_intersection(a: BBox, b: BBox) -> Optional[BBox]:
    x0 = max(a[0], b[0])
    y0 = max(a[1], b[1])
    x1 = min(a[2], b[2])
    y1 = min(a[3], b[3])
    if x1 > x0 and y1 > y0:
        return (x0, y0, x1, y1)
    return None


def bbox_area(box: BBox) -> float:
    return max(0.0, box[2] - box[0]) * max(0.0, box[3] - box[1])


def point_to_bbox_dist(px: float, py: float, box: BBox) -> float:
    """Return signed-like distance from point (px, py) to axis-aligned box (0.0 if inside)."""
    dx = max(box[0] - px, 0.0, px - box[2])
    dy = max(box[1] - py, 0.0, py - box[3])
    return math.hypot(dx, dy)


def _point_to_seg_dist(px: float, py: float, ax: float, ay: float, bx: float, by: float) -> float:
    vx, vy = bx - ax, by - ay
    seg_sq = vx * vx + vy * vy
    if seg_sq < 1e-9:
        return math.hypot(px - ax, py - ay)
    t = max(0.0, min(1.0, ((px - ax) * vx + (py - ay) * vy) / seg_sq))
    return math.hypot(px - (ax + t * vx), py - (ay + t * vy))


def _segments_intersect(a1: Point, a2: Point, b1: Point, b2: Point) -> bool:
    def _ccw(p: Point, q: Point, r: Point) -> float:
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])

    d1 = _ccw(a1, a2, b1)
    d2 = _ccw(a1, a2, b2)
    d3 = _ccw(b1, b2, a1)
    d4 = _ccw(b1, b2, a2)
    return (d1 * d2 < -1e-6) and (d3 * d4 < -1e-6)


def ray_exit_bbox(origin: Point, direction: Point, box: BBox, pad: float = 2.0, max_dist: float = 40.0) -> Point:
    """Return point where ray from ``origin`` along ``direction`` exits ``box`` expanded by ``pad``."""
    ox, oy = float(origin[0]), float(origin[1])
    dx, dy = float(direction[0]), float(direction[1])
    ln = math.hypot(dx, dy)
    if ln < 1e-6:
        return origin
    ux, uy = dx / ln, dy / ln
    bx0, by0, bx1, by1 = box[0] - pad, box[1] - pad, box[2] + pad, box[3] + pad
    if abs(ux) > 1e-6:
        tx1, tx2 = (bx0 - ox) / ux, (bx1 - ox) / ux
        tx_min, tx_max = (tx1, tx2) if tx1 <= tx2 else (tx2, tx1)
    else:
        tx_min, tx_max = (-1e9, 1e9) if bx0 <= ox <= bx1 else (1e9, -1e9)
    if abs(uy) > 1e-6:
        ty1, ty2 = (by0 - oy) / uy, (by1 - oy) / uy
        ty_min, ty_max = (ty1, ty2) if ty1 <= ty2 else (ty2, ty1)
    else:
        ty_min, ty_max = (-1e9, 1e9) if by0 <= oy <= by1 else (1e9, -1e9)
    t_enter = max(tx_min, ty_min)
    t_exit = min(tx_max, ty_max)
    if t_exit > 0.0 and t_enter <= t_exit:
        step = min(t_exit, max_dist)
        return (ox + ux * step, oy + uy * step)
    return origin


def choose_obstacle_free_bend(
    p1: Point,
    p2: Point,
    obstacles: Sequence[BBox],
    *,
    preferred_mag: Optional[float] = None,
    ignore_boxes: Sequence[BBox] = (),
    clearance_pt: float = 3.5,
) -> float:
    """Deterministically choose arc sagitta sign and magnitude clearing nearby ink boxes.

    Evaluates symmetric positive and negative quadratic-Bezier candidates along the
    chord normal ``(dy/L, -dx/L)`` (positive bends UP on a rightward chord). Returns
    the candidate with zero (or fewest) obstacle hits and largest minimum clearance.
    """
    x1, y1 = float(p1[0]), float(p1[1])
    x2, y2 = float(p2[0]), float(p2[1])
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy)
    if L < 1e-4:
        return 10.0
    nx, ny = dy / L, -dx / L
    if preferred_mag is not None and abs(float(preferred_mag)) > 0.5:
        base_mag = abs(float(preferred_mag))
    elif L <= 22.0:
        base_mag = max(6.4, 0.44 * L)
    else:
        base_mag = max(9.0, min(30.0, 0.36 * L))

    # Filter out boxes that directly enclose p1 or p2 (the endpoint labels themselves)
    active_obs: List[BBox] = []
    for ob in obstacles:
        if any(bbox_intersection(ob, ig) is not None and bbox_area(bbox_intersection(ob, ig)) > 0.5 * min(bbox_area(ob), bbox_area(ig)) for ig in ignore_boxes):
            continue
        if point_to_bbox_dist(x1, y1, ob) < 2.5 or point_to_bbox_dist(x2, y2, ob) < 2.5:
            continue
        active_obs.append(ob)

    if not active_obs:
        return base_mag

    mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
    # Candidate order preserves gentle upward bias on ties (+base, -base, +wider, -wider)
    candidates = [base_mag, -base_mag, base_mag * 1.38, -base_mag * 1.38]
    best_bow = base_mag
    best_key: Optional[Tuple[int, float, float]] = None

    for idx_c, bow in enumerate(candidates):
        pcx = mx + 2.0 * bow * nx
        pcy = my + 2.0 * bow * ny
        hits = 0
        min_d = 1e6
        # Sample interior of arc (t in [0.14, 0.86] avoids endpoint attachment clutter)
        for k in range(2, 15):
            t = k / 16.0
            mt = 1.0 - t
            qx = mt * mt * x1 + 2.0 * mt * t * pcx + t * t * x2
            qy = mt * mt * y1 + 2.0 * mt * t * pcy + t * t * y2
            for ob in active_obs:
                d = point_to_bbox_dist(qx, qy, ob)
                if d < min_d:
                    min_d = d
                if d < clearance_pt:
                    hits += 1
        # Lower hits better, higher capped min_d better, earlier (canonical) candidate preferred on ties
        capped_clr = min(min_d, 22.0)
        key = (hits, -round(capped_clr, 2), float(idx_c) * 0.25)
        if best_key is None or key < best_key:
            best_key = key
            best_bow = bow
    return float(best_bow)


# ---------------------------------------------------------------------------
# 4. FragmentSolver — Rigid-Core DOF Discrete Collision Resolver
# ---------------------------------------------------------------------------


def collect_attached_subtree(
    nodes: Dict[str, Dict[str, Any]],
    bonds: Sequence[Dict[str, Any]],
    anchor_id: str,
    seed_id: str,
) -> Set[str]:
    """Collect all nodes reachable from ``seed_id`` without crossing back through ``anchor_id``.

    Returns empty set if ``seed_id`` belongs to the same ring as ``anchor_id`` (cannot swing
    an endocyclic bond independently without breaking ring closure).
    """
    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    for b in bonds:
        u, v = b["b"], b["e"]
        if u in adj and v in adj:
            adj[u].append(v)
            adj[v].append(u)

    visited: Set[str] = {seed_id}
    stack: List[str] = [seed_id]
    while stack:
        cur = stack.pop()
        for nb in adj.get(cur, ()):
            if cur == seed_id and nb == anchor_id:
                continue
            if nb == anchor_id:
                # Cycle back to anchor => endocyclic bond; refuse to tear ring
                return set()
            if nb not in visited:
                visited.add(nb)
                stack.append(nb)
    return visited


def solve_subtree_discrete_swing(
    nodes: Dict[str, Dict[str, Any]],
    bonds: Sequence[Dict[str, Any]],
    anchor_id: str,
    sub_ids: Set[str],
    *,
    bond_length: float = 25.2,
    candidate_degs: Sequence[float] = (0.0, 30.0, -30.0, 60.0, -60.0, 15.0, -15.0, 90.0, -90.0, 120.0, -120.0, 180.0),
    allow_mirror: bool = True,
    min_clear_bl: float = 0.44,
) -> Tuple[float, bool, float]:
    """Find the minimal-deviation canonical rotation/mirror of ``sub_ids`` around ``anchor_id`` clearing core nodes/bonds.

    Returns ``(best_deg, do_mirror, best_penalty)``. Returns ``(0.0, False, 0.0)`` immediately
    when the initial pose already satisfies ``min_clear_bl`` clearance.
    """
    if not sub_ids or anchor_id not in nodes:
        return (0.0, False, 0.0)
    ax, ay = float(nodes[anchor_id]["x"]), float(nodes[anchor_id]["y"])
    core_ids = [nid for nid in nodes if nid not in sub_ids and nid != anchor_id]
    if not core_ids:
        return (0.0, False, 0.0)

    bl = float(bond_length) if bond_length > 1e-4 else 25.2
    clear_pt = float(min_clear_bl) * bl

    core_pts: Dict[str, Point] = {nid: (float(nodes[nid]["x"]), float(nodes[nid]["y"])) for nid in core_ids}
    core_radii: Dict[str, float] = {}
    for nid in core_ids:
        nd = nodes[nid]
        has_lbl = bool(nd.get("label_spans")) or int(nd.get("element", 6)) != 6
        core_radii[nid] = 0.34 * bl if has_lbl else 0.16 * bl

    core_bonds: List[Tuple[Point, Point]] = []
    for b in bonds:
        u, v = b["b"], b["e"]
        if u not in sub_ids and v not in sub_ids and u != anchor_id and v != anchor_id:
            if u in nodes and v in nodes:
                core_bonds.append(((float(nodes[u]["x"]), float(nodes[u]["y"])), (float(nodes[v]["x"]), float(nodes[v]["y"]))))

    sub_bonds_idx: List[Tuple[str, str]] = [
        (b["b"], b["e"])
        for b in bonds
        if (b["b"] in sub_ids or b["e"] in sub_ids) and not (b["b"] == anchor_id or b["e"] == anchor_id)
    ]

    # Axis vector from anchor to direct child in sub_ids for mirror reflections
    direct_child = next(
        (b["e"] if b["b"] == anchor_id else b["b"] for b in bonds if (b["b"] == anchor_id and b["e"] in sub_ids) or (b["e"] == anchor_id and b["b"] in sub_ids)),
        next(iter(sub_ids)),
    )
    axis_dx = float(nodes[direct_child]["x"]) - ax
    axis_dy = float(nodes[direct_child]["y"]) - ay
    axis_len = math.hypot(axis_dx, axis_dy) or 1.0
    ux_ax, uy_ax = axis_dx / axis_len, axis_dy / axis_len

    def _transform_sub(deg: float, mirror: bool) -> Dict[str, Point]:
        rad = math.radians(deg)
        c, s = math.cos(rad), math.sin(rad)
        out: Dict[str, Point] = {}
        for sid in sub_ids:
            rx = float(nodes[sid]["x"]) - ax
            ry = float(nodes[sid]["y"]) - ay
            if mirror:
                proj = rx * ux_ax + ry * uy_ax
                rx = 2.0 * proj * ux_ax - rx
                ry = 2.0 * proj * uy_ax - ry
            out[sid] = (ax + rx * c - ry * s, ay + rx * s + ry * c)
        return out

    def _score(tpts: Dict[str, Point], deg: float, mirror: bool) -> float:
        pen = 0.0
        for sid, (sx, sy) in tpts.items():
            nd = nodes[sid]
            s_rad = 0.34 * bl if (bool(nd.get("label_spans")) or int(nd.get("element", 6)) != 6) else 0.16 * bl
            for cid, (cx, cy) in core_pts.items():
                req = max(clear_pt, s_rad + core_radii[cid])
                d = math.hypot(sx - cx, sy - cy)
                if d < req:
                    overlap = (req - d) / bl
                    pen += 120.0 * overlap * overlap + 15.0 * overlap
            for bp1, bp2 in core_bonds:
                d_seg = _point_to_seg_dist(sx, sy, bp1[0], bp1[1], bp2[0], bp2[1])
                req_b = max(0.32 * bl, s_rad)
                if d_seg < req_b:
                    ov = (req_b - d_seg) / bl
                    pen += 90.0 * ov * ov + 10.0 * ov
        for u, v in sub_bonds_idx:
            p_u = tpts.get(u, (ax, ay))
            p_v = tpts.get(v, (ax, ay))
            for bp1, bp2 in core_bonds:
                if _segments_intersect(p_u, p_v, bp1, bp2):
                    pen += 200.0
        # Tiny deterministic tie-breaker preferring smaller deviation from initial orientation
        pen += abs(deg) * 0.002 + (0.08 if mirror else 0.0)
        return pen

    base_score = _score(_transform_sub(0.0, False), 0.0, False)
    if base_score < 0.05:
        return (0.0, False, 0.0)

    best = (0.0, False, base_score)
    mirrors = (False, True) if allow_mirror else (False,)
    for mir in mirrors:
        for deg in candidate_degs:
            sc = _score(_transform_sub(deg, mir), deg, mir)
            if sc < best[2] - 1e-6:
                best = (float(deg), bool(mir), float(sc))
    return best


def catmull_rom_to_cdx_triplets(waypoints: Sequence[Point], *, tension: float = 0.35) -> List[Point]:
    """Fit a smooth C1 open cubic Bezier spline through ``waypoints`` as native ChemDraw ``3*N`` triplets.

    Every node ``i`` emits ``(in_handle_i, anchor_i, out_handle_i)``, matching official
    ChemDraw ``CurvePoints`` (``0x0A23``) 1:1.
    """
    pts = [(float(p[0]), float(p[1])) for p in waypoints]
    n = len(pts)
    if n < 2:
        raise ValueError("sketch_curve requires at least 2 waypoints.")
    if n == 2:
        p0, p1 = pts[0], pts[1]
        return [p0, p0, p0, p1, p1, p1]

    triplets: List[Point] = []
    k_t = float(tension) / 3.0
    for i in range(n):
        p_cur = pts[i]
        p_prev = pts[i - 1] if i > 0 else pts[0]
        p_next = pts[i + 1] if i < n - 1 else pts[-1]
        if i == 0:
            # Estimate smooth start tangent pointing toward p1 with subtle curvature from p2
            tx = (pts[1][0] - pts[0][0]) - 0.25 * (pts[2][0] - pts[1][0]) if n >= 3 else (pts[1][0] - pts[0][0])
            ty = (pts[1][1] - pts[0][1]) - 0.25 * (pts[2][1] - pts[1][1]) if n >= 3 else (pts[1][1] - pts[0][1])
            h_in = p_cur
            h_out = (p_cur[0] + tx * k_t * 2.0, p_cur[1] + ty * k_t * 2.0)
        elif i == n - 1:
            tx = (pts[-1][0] - pts[-2][0]) - 0.25 * (pts[-2][0] - pts[-3][0]) if n >= 3 else (pts[-1][0] - pts[-2][0])
            ty = (pts[-1][1] - pts[-2][1]) - 0.25 * (pts[-2][1] - pts[-3][1]) if n >= 3 else (pts[-1][1] - pts[-2][1])
            h_in = (p_cur[0] - tx * k_t * 2.0, p_cur[1] - ty * k_t * 2.0)
            h_out = p_cur
        else:
            tx = p_next[0] - p_prev[0]
            ty = p_next[1] - p_prev[1]
            h_in = (p_cur[0] - tx * k_t, p_cur[1] - ty * k_t)
            h_out = (p_cur[0] + tx * k_t, p_cur[1] + ty * k_t)
        triplets.extend([h_in, p_cur, h_out])
    return triplets


# ---------------------------------------------------------------------------
# 5. Canvas Conflict Diagnostics (Box Overflow + Ink Overlap)
# ---------------------------------------------------------------------------


def detect_canvas_conflicts(
    items: Sequence[Any],
    *,
    bond_length: float = 25.2,
    overflow_tol_pt: float = 1.2,
    overlap_tol_pt: float = 2.4,
) -> List[Dict[str, Any]]:
    """Detect container overflows and non-container ink collisions across a Canvas.

    Returns structured conflict dicts with ``kind`` (``'box_overflow'`` or ``'item_overlap'``),
    involved ``ids``, ``bbox`` (in canvas pt), ``severity``, and a concise human/agent ``message``.
    """
    bl = float(bond_length) if bond_length > 1e-4 else 25.2
    conflicts: List[Dict[str, Any]] = []
    by_id: Dict[str, Any] = {it.item_id: it for it in items}
    bboxes: Dict[str, BBox] = {it.item_id: it.bbox() for it in items}

    # 1. Container box overflow check (explicit target_ids OR visually enclosed content)
    for it in items:
        if getattr(it, "kind", "") != "box":
            continue
        bx0, by0, bx1, by1 = float(it.x0), float(it.y0), float(it.x1), float(it.y1)
        hb = getattr(it, "header_bar", None)
        inner_top = float(hb["y1"]) if isinstance(hb, dict) and "y1" in hb else by0
        inner_box: BBox = (bx0, inner_top, bx1, by1)

        explicit_targets: List[str] = list(getattr(it, "target_ids", None) or ())
        check_ids: List[str] = [tid for tid in explicit_targets if tid in by_id and tid != it.item_id]
        if not check_ids:
            # Infer visually associated mol/text items whose center falls inside the box
            for other in items:
                if other.item_id == it.item_id or other.kind not in ("mol", "text", "table", "vector_drawing"):
                    continue
                ob = bboxes[other.item_id]
                ocx, ocy = 0.5 * (ob[0] + ob[2]), 0.5 * (ob[1] + ob[3])
                if bx0 <= ocx <= bx1 and by0 <= ocy <= by1:
                    check_ids.append(other.item_id)

        for tid in check_ids:
            other = by_id[tid]
            if other.kind == "box":
                continue
            tb = bboxes[tid]
            ov_l = max(0.0, inner_box[0] - tb[0])
            ov_t = max(0.0, inner_box[1] - tb[1])
            ov_r = max(0.0, tb[2] - inner_box[2])
            ov_b = max(0.0, tb[3] - inner_box[3])
            max_ov = max(ov_l, ov_t, ov_r, ov_b)
            if max_ov > overflow_tol_pt:
                sides = []
                if ov_l > overflow_tol_pt:
                    sides.append(f"left +{ov_l / bl:.2f} BL")
                if ov_t > overflow_tol_pt:
                    sides.append(f"top +{ov_t / bl:.2f} BL")
                if ov_r > overflow_tol_pt:
                    sides.append(f"right +{ov_r / bl:.2f} BL")
                if ov_b > overflow_tol_pt:
                    sides.append(f"bottom +{ov_b / bl:.2f} BL")
                label_t = getattr(other, "name", None) or tid
                label_b = getattr(it, "name", None) or it.item_id
                conflicts.append(
                    {
                        "kind": "box_overflow",
                        "ids": [tid, it.item_id],
                        "names": [label_t, label_b],
                        "bbox": tb,
                        "overflow_bl": round(max_ov / bl, 3),
                        "sides": sides,
                        "message": f"{label_t} overflows {label_b} ({', '.join(sides)})",
                        "fix_hint": f"refit({label_b!r}) or nudge({label_t!r}, ...)",
                    }
                )

    # 2. Pairwise non-container overlap check (mol/text/table/image + standalone widgets + arrow labels)
    _LINE_LIKE_ROLES = {"noncovalent", "freehand_curve", "cycle_arc", "cycle_branch", "bracket", "divider"}
    checkable_entries: List[Tuple[str, str, str, BBox]] = []
    for it in items:
        k_it = getattr(it, "kind", "")
        role_it = str(getattr(it, "semantic_role", "") or "")
        if k_it in ("mol", "text", "table", "image") and role_it not in ("mask_pill", "card_header", "arrow_label"):
            checkable_entries.append((it.item_id, getattr(it, "name", None) or it.item_id, k_it, bboxes[it.item_id]))
        elif k_it == "vector_drawing" and role_it not in _LINE_LIKE_ROLES and not (getattr(it, "meta", None) or {}).get("noncovalent"):
            vbb = bboxes[it.item_id]
            # Thin horizontal/vertical decorative rules (e.g. custom table rules) are line-like, not solid ink blocks
            if (vbb[2] - vbb[0]) > 3.5 and (vbb[3] - vbb[1]) > 3.5:
                checkable_entries.append((it.item_id, getattr(it, "name", None) or it.item_id, "widget", vbb))
        elif k_it == "arrow":
            a_lbl = getattr(it, "name", None) or it.item_id
            for li, t_sub in enumerate(getattr(it, "labels", None) or ()):
                checkable_entries.append((f"{it.item_id}_lbl{li}", f"{a_lbl}.label", "arrow_label", t_sub.bbox()))

    n_chk = len(checkable_entries)
    for i in range(n_chk):
        id_a, la, ka, ba = checkable_entries[i]
        for j in range(i + 1, n_chk):
            id_b, lb, kb, bb = checkable_entries[j]
            if ka == "arrow_label" and kb == "arrow_label":
                continue
            inter = bbox_intersection(ba, bb)
            if inter is None:
                continue
            iw = inter[2] - inter[0]
            ih = inter[3] - inter[1]
            if iw <= overlap_tol_pt or ih <= overlap_tol_pt:
                continue
            if iw * ih < 26.0:
                continue
            conflicts.append(
                {
                    "kind": "item_overlap",
                    "ids": [id_a, id_b],
                    "names": [la, lb],
                    "bbox": inter,
                    "overlap_bl": round(min(iw, ih) / bl, 3),
                    "message": f"{la} overlaps {lb} ({iw / bl:.2f}x{ih / bl:.2f} BL)",
                    "fix_hint": f"move({la!r} or {lb!r})",
                }
            )

    # 3. Card header bar & external-intrusion check against boxes
    for it in items:
        if getattr(it, "kind", "") != "box":
            continue
        label_b = getattr(it, "name", None) or it.item_id
        bx0, by0, bx1, by1 = float(it.x0), float(it.y0), float(it.x1), float(it.y1)
        box_bb: BBox = (bx0, by0, bx1, by1)
        hb = getattr(it, "header_bar", None)
        hb_bb: Optional[BBox] = (bx0, by0, bx1, float(hb["y1"])) if isinstance(hb, dict) and "y1" in hb else None
        owned_ids = set(getattr(it, "target_ids", None) or ())
        for cid, clbl, ckind, cbb in checkable_entries:
            base_cid = cid.split("_lbl")[0] if ckind == "arrow_label" else cid
            if hb_bb is not None:
                inter_h = bbox_intersection(cbb, hb_bb)
                if inter_h is not None and (inter_h[2] - inter_h[0]) > overlap_tol_pt and (inter_h[3] - inter_h[1]) > overlap_tol_pt:
                    conflicts.append(
                        {
                            "kind": "item_overlap",
                            "ids": [cid, it.item_id],
                            "names": [clbl, f"{label_b}.header"],
                            "bbox": inter_h,
                            "overlap_bl": round(min(inter_h[2] - inter_h[0], inter_h[3] - inter_h[1]) / bl, 3),
                            "message": f"{clbl} overlaps {label_b}.header",
                            "fix_hint": f"move({clbl!r}) or layout({label_b!r}, refit=True)",
                        }
                    )
                    continue
            if owned_ids and base_cid not in owned_ids:
                inter_b = bbox_intersection(cbb, box_bb)
                if inter_b is not None and (inter_b[2] - inter_b[0]) > overlap_tol_pt and (inter_b[3] - inter_b[1]) > overlap_tol_pt:
                    conflicts.append(
                        {
                            "kind": "item_overlap",
                            "ids": [cid, it.item_id],
                            "names": [clbl, label_b],
                            "bbox": inter_b,
                            "overlap_bl": round(min(inter_b[2] - inter_b[0], inter_b[3] - inter_b[1]) / bl, 3),
                            "message": f"{clbl} intrudes into {label_b}",
                            "fix_hint": f"move({clbl!r})",
                        }
                    )
    return conflicts


# ---------------------------------------------------------------------------
# 7. Hierarchical Scaffold Alignment (Clark 2010 JCIM — MCS Rigid Orientation Lock)
# ---------------------------------------------------------------------------


def _wb_mol_to_proxy_rdkit(mol: Any) -> Tuple[Any, Dict[int, str]]:
    """Build a lightweight RDKit proxy graph from a Workbench Mol's live nodes/bonds."""
    from rdkit import Chem

    rw = Chem.RWMol()
    nid_to_idx: Dict[str, int] = {}
    idx_to_nid: Dict[int, str] = {}
    pt = Chem.GetPeriodicTable()
    for nid, nd in mol._nodes.items():
        if nd.get("node_type") in ("ExternalConnectionPoint",):
            continue
        raw_el = nd.get("element", 6)
        if isinstance(raw_el, int):
            anum = raw_el if raw_el > 0 else 6
        else:
            el = str(raw_el or "C").strip()
            if el.isdigit():
                anum = int(el) if int(el) > 0 else 6
            else:
                try:
                    anum = pt.GetAtomicNumber(el)
                except Exception:
                    anum = 6
        if anum <= 0:
            anum = 6
        atom = Chem.Atom(anum)
        chg = int(nd.get("charge", 0) or 0)
        if chg:
            atom.SetFormalCharge(chg)
        idx = rw.AddAtom(atom)
        nid_to_idx[nid] = idx
        idx_to_nid[idx] = nid
    seen_pairs: Set[Tuple[int, int]] = set()
    for bd in mol._bonds:
        b_id, e_id = bd.get("b"), bd.get("e")
        if b_id not in nid_to_idx or e_id not in nid_to_idx or b_id == e_id:
            continue
        ia, ib = nid_to_idx[b_id], nid_to_idx[e_id]
        pair = (ia, ib) if ia < ib else (ib, ia)
        if pair in seen_pairs:
            continue
        seen_pairs.add(pair)
        ord_val = float(bd.get("order", 1.0) or 1.0)
        if ord_val >= 2.5:
            bt = Chem.BondType.TRIPLE
        elif ord_val >= 1.75:
            bt = Chem.BondType.DOUBLE
        elif ord_val >= 1.25:
            bt = Chem.BondType.AROMATIC
        else:
            bt = Chem.BondType.SINGLE
        rw.AddBond(ia, ib, bt)
    rd_m = rw.GetMol()
    try:
        Chem.SanitizeMol(rd_m, Chem.SanitizeFlags.SANITIZE_SYMMRINGS | Chem.SanitizeFlags.SANITIZE_SETAROMATICITY)
    except Exception:
        try:
            Chem.FastFindRings(rd_m)
        except Exception:
            pass
    return rd_m, idx_to_nid


def _kabsch_2d_angle(pts_src: Sequence[Point], pts_ref: Sequence[Point]) -> Tuple[float, float, float]:
    """Return ``(theta_rad, rmsd_before, rmsd_after)`` for pure 2D rotation (det=+1, chirality-preserving)."""
    n = len(pts_src)
    if n < 2:
        return (0.0, 0.0, 0.0)
    mx_s = sum(p[0] for p in pts_src) / n
    my_s = sum(p[1] for p in pts_src) / n
    mx_r = sum(p[0] for p in pts_ref) / n
    my_r = sum(p[1] for p in pts_ref) / n
    a_sum = 0.0
    b_sum = 0.0
    sq_before = 0.0
    for (sx, sy), (rx, ry) in zip(pts_src, pts_ref):
        ux, uy = sx - mx_s, sy - my_s
        vx, vy = rx - mx_r, ry - my_r
        sq_before += (ux - vx) ** 2 + (uy - vy) ** 2
        a_sum += ux * vx + uy * vy
        b_sum += ux * vy - uy * vx
    rmsd_before = math.sqrt(sq_before / n)
    if math.hypot(a_sum, b_sum) < 1e-9:
        return (0.0, rmsd_before, rmsd_before)
    theta = math.atan2(b_sum, a_sum)
    ct, st = math.cos(theta), math.sin(theta)
    sq_after = 0.0
    for (sx, sy), (rx, ry) in zip(pts_src, pts_ref):
        ux, uy = sx - mx_s, sy - my_s
        vx, vy = rx - mx_r, ry - my_r
        dx = (ct * ux - st * uy) - vx
        dy = (st * ux + ct * uy) - vy
        sq_after += dx * dx + dy * dy
    return (theta, rmsd_before, math.sqrt(sq_after / n))


def align_molecules_to_scaffold(
    mols: Sequence[Any],
    *,
    ref_index: int = 0,
    min_mcs_atoms: int = 4,
    allow_flip: bool = False,
) -> List[Dict[str, Any]]:
    """Align a family of Workbench Mol objects to share the reference molecule's MCS 2D orientation.

    Uses pure 2D Kabsch rotation (`det=+1`, strictly preserving stereochemistry unless `allow_flip=True`).
    Returns a per-molecule report of matched MCS atom count, rotation applied (deg), and RMSD improvement.
    """
    from rdkit import Chem
    from rdkit.Chem import rdFMCS

    if len(mols) < 2:
        return []
    ref_idx = max(0, min(len(mols) - 1, int(ref_index)))
    ref_mol = mols[ref_idx]
    ref_rd, ref_idx_to_nid = _wb_mol_to_proxy_rdkit(ref_mol)
    reports: List[Dict[str, Any]] = []

    for i, tgt_mol in enumerate(mols):
        if i == ref_idx:
            reports.append({"index": i, "role": "reference", "mcs_atoms": len(ref_mol._nodes), "rotated_deg": 0.0})
            continue
        tgt_rd, tgt_idx_to_nid = _wb_mol_to_proxy_rdkit(tgt_mol)
        mcs = rdFMCS.FindMCS(
            [ref_rd, tgt_rd],
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
            atomCompare=rdFMCS.AtomCompare.CompareElements,
            bondCompare=rdFMCS.BondCompare.CompareOrderExact,
            timeout=2,
        )
        if mcs.numAtoms < min_mcs_atoms:
            mcs = rdFMCS.FindMCS(
                [ref_rd, tgt_rd],
                ringMatchesRingOnly=True,
                completeRingsOnly=False,
                atomCompare=rdFMCS.AtomCompare.CompareElements,
                bondCompare=rdFMCS.BondCompare.CompareAny,
                timeout=2,
            )
        if mcs.numAtoms < min_mcs_atoms or not mcs.smartsString:
            reports.append({"index": i, "role": "skipped", "mcs_atoms": int(mcs.numAtoms), "rotated_deg": 0.0})
            continue
        patt = Chem.MolFromSmarts(mcs.smartsString)
        if patt is None:
            reports.append({"index": i, "role": "skipped", "mcs_atoms": 0, "rotated_deg": 0.0})
            continue
        ref_matches = ref_rd.GetSubstructMatches(patt, uniquify=True)
        tgt_matches = tgt_rd.GetSubstructMatches(patt, uniquify=True)
        if not ref_matches or not tgt_matches:
            reports.append({"index": i, "role": "skipped", "mcs_atoms": 0, "rotated_deg": 0.0})
            continue

        best_choice: Optional[Tuple[float, float, float, bool]] = None  # (rmsd_after, theta_deg, rmsd_before, did_flip)
        ref_m0 = ref_matches[0]
        pts_ref = [
            (float(ref_mol._nodes[ref_idx_to_nid[ai]]["x"]), float(ref_mol._nodes[ref_idx_to_nid[ai]]["y"]))
            for ai in ref_m0
        ]
        for tm in tgt_matches[:12]:
            pts_tgt = [
                (float(tgt_mol._nodes[tgt_idx_to_nid[ai]]["x"]), float(tgt_mol._nodes[tgt_idx_to_nid[ai]]["y"]))
                for ai in tm
            ]
            theta_r, r_bef, r_aft = _kabsch_2d_angle(pts_tgt, pts_ref)
            cand = (r_aft, math.degrees(theta_r), r_bef, False)
            if best_choice is None or cand[0] < best_choice[0]:
                best_choice = cand
            if allow_flip:
                pts_fl = [(-p[0], p[1]) for p in pts_tgt]
                theta_f, r_bef_f, r_aft_f = _kabsch_2d_angle(pts_fl, pts_ref)
                cand_f = (r_aft_f, math.degrees(theta_f), r_bef_f, True)
                if cand_f[0] + 1.0 < best_choice[0]:
                    best_choice = cand_f

        if best_choice is None:
            reports.append({"index": i, "role": "skipped", "mcs_atoms": int(mcs.numAtoms), "rotated_deg": 0.0})
            continue

        r_aft, deg_rot, r_bef, did_flip = best_choice
        # Preserve original visual centroid while aligning orientation
        bb_before = tgt_mol.visual_bbox()
        cx_orig = 0.5 * (bb_before[0] + bb_before[2])
        cy_orig = 0.5 * (bb_before[1] + bb_before[3])
        applied_deg = 0.0
        if did_flip:
            tgt_mol.flip_h(preserve_stereo=True)
        if abs(deg_rot) > 1.5 and (did_flip or r_aft <= r_bef * 0.96 + 0.5):
            tgt_mol.rotate(deg_rot)
            applied_deg = deg_rot
        if did_flip or abs(applied_deg) > 1.5:
            bb_after = tgt_mol.visual_bbox()
            tgt_mol._translate(cx_orig - 0.5 * (bb_after[0] + bb_after[2]), cy_orig - 0.5 * (bb_after[1] + bb_after[3]))
            if hasattr(tgt_mol, "_auto_orient_node_label"):
                for nid in list(tgt_mol._nodes.keys()):
                    tgt_mol._auto_orient_node_label(nid)
        reports.append(
            {
                "index": i,
                "role": "aligned",
                "mcs_atoms": int(mcs.numAtoms),
                "rotated_deg": round(applied_deg, 2),
                "flipped": did_flip,
                "rmsd_before": round(r_bef, 2),
                "rmsd_after": round(r_aft, 2),
            }
        )
    return reports
