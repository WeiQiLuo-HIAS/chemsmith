"""Dual-mode real-time canvas perception for Vision and Text-only Agents.

Design principle:
- Vision-capable Agents do NOT need walls of raw coordinate dumps; they see the live rendered
  canvas image directly alongside a concise object list and actionable alerts.
- Text-only (non-vision) Agents operate on a fixed canvas reference frame and receive immediate
  tactile perception on every stroke: live neighbor collisions, molecule scale/angle/orientation
  feel, page/container boundary checks, and a compact ASCII spatial minimap.
"""

from __future__ import annotations

import math
import statistics
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

from .workbench.canvas import Canvas

__all__ = [
    "perceive_canvas",
    "format_perception_text",
]

# Items that are naturally background / container / decorative and should not trigger false overlap alerts
_DECORATIVE_ROLES = {"highlight", "glow", "bg", "background", "backdrop", "atom_dot", "marker", "dot"}
_CONTAINER_KINDS = {"box", "bracket"}


def _item_bbox(it: Any) -> Tuple[float, float, float, float]:
    bb = it.bbox() if callable(getattr(it, "bbox", None)) else it.bbox
    return (float(bb[0]), float(bb[1]), float(bb[2]), float(bb[3]))


def _item_name(it: Any, idx: int) -> str:
    return str(getattr(it, "name", None) or getattr(it, "item_id", None) or f"{getattr(it, 'kind', 'item')}_{idx}")


def _item_kind(it: Any) -> str:
    return str(getattr(it, "kind", "unknown") or "unknown").lower()


def _is_decorative(it: Any) -> bool:
    role = str(getattr(it, "semantic_role", "") or "").lower()
    if role in _DECORATIVE_ROLES:
        return True
    tags = {str(t).lower() for t in (getattr(it, "tags", None) or ())}
    if tags & _DECORATIVE_ROLES:
        return True
    if _item_kind(it) == "shape" and str(getattr(it, "layer", "") or "").lower() == "bg":
        return True
    return False


def _rect_intersection(a: Tuple[float, float, float, float], b: Tuple[float, float, float, float]) -> Tuple[float, float]:
    ox = min(a[2], b[2]) - max(a[0], b[0])
    oy = min(a[3], b[3]) - max(a[1], b[1])
    return (ox, oy)


def _contains_rect(outer: Tuple[float, float, float, float], inner: Tuple[float, float, float, float], tol: float = 4.0) -> bool:
    return (
        inner[0] >= outer[0] - tol
        and inner[1] >= outer[1] - tol
        and inner[2] <= outer[2] + tol
        and inner[3] <= outer[3] + tol
    )


def _center_inside(outer: Tuple[float, float, float, float], inner: Tuple[float, float, float, float]) -> bool:
    cx = 0.5 * (inner[0] + inner[2])
    cy = 0.5 * (inner[1] + inner[3])
    return (outer[0] <= cx <= outer[2]) and (outer[1] <= cy <= outer[3])


def _point_zone_cn(cx: float, cy: float, frame: Tuple[float, float, float, float]) -> str:
    fx0, fy0, fx1, fy1 = frame
    fw = max(1.0, fx1 - fx0)
    fh = max(1.0, fy1 - fy0)
    rx = (cx - fx0) / fw
    ry = (cy - fy0) / fh
    col = "左" if rx < 0.33 else ("右" if rx > 0.67 else "中")
    row = "上" if ry < 0.33 else ("下" if ry > 0.67 else "中")
    if col == "中" and row == "中":
        return "中央"
    return f"{col}{row}区"


def _analyze_mol_feel(mol: Any, canvas_bl: float) -> Dict[str, Any]:
    """Return intuitive human-readable feel for a molecule (scale, tilt, functional group direction)."""
    nodes = getattr(mol, "_nodes", None) or {}
    bonds = getattr(mol, "_bonds", None) or []
    if not nodes:
        return {"status": "empty"}

    xs = [float(n["x"]) for n in nodes.values()]
    ys = [float(n["y"]) for n in nodes.values()]
    cx = 0.5 * (min(xs) + max(xs))
    cy = 0.5 * (min(ys) + max(ys))

    bls: List[float] = []
    double_angles: List[float] = []
    co_dirs: List[Tuple[float, float]] = []
    hetero_dirs: List[Tuple[float, float]] = []

    for b in bonds:
        nu = nodes.get(str(b.get("b", "")))
        nv = nodes.get(str(b.get("e", "")))
        if nu is None or nv is None:
            continue
        dx = float(nv["x"]) - float(nu["x"])
        dy = float(nv["y"]) - float(nu["y"])
        d = math.hypot(dx, dy)
        if d > 1e-3:
            bls.append(d)
        ord_s = str(b.get("order", "1"))
        eu = int(nu.get("element", 6) or 6)
        ev = int(nv.get("element", 6) or 6)
        if ord_s in ("2", "2.0"):
            ang = math.degrees(math.atan2(dy, dx))
            if {eu, ev} == {6, 8}:
                c_nd, o_nd = (nv, nu) if eu == 8 else (nu, nv)
                co_dirs.append((float(o_nd["x"]) - cx, float(o_nd["y"]) - cy))
            elif eu == 6 and ev == 6:
                double_angles.append(ang)

    for nd in nodes.values():
        el = int(nd.get("element", 6) or 6)
        if el not in (0, 6) or nd.get("label_spans"):
            hetero_dirs.append((float(nd["x"]) - cx, float(nd["y"]) - cy))

    med_bl = float(statistics.median(bls)) if bls else float(getattr(mol, "bond_length", canvas_bl) or canvas_bl)
    scale_ratio = med_bl / max(1.0, canvas_bl)

    alerts: List[str] = []
    notes: List[str] = []

    if abs(scale_ratio - 1.0) > 0.08:
        alerts.append(f"键长偏离画布标准（当前 {med_bl:.1f} pt，画布基准 {canvas_bl:.1f} pt，约 {scale_ratio:.2f} 倍）")
    else:
        notes.append(f"尺寸合群({med_bl:.1f}pt)")

    # Check if primary C=C double bond is tilted off standard chemistry grid
    # (4-membered rings use strict 0/90 orthogonal grid; general alkenes/6-rings use 0/30/60/90 grid)
    if double_angles:
        from .surgical import _find_small_rings

        ring_lens = [len(r) for r in _find_small_rings(mol, max_len=8)]
        is_square_ring = (4 in ring_lens) and (6 not in ring_lens) and (5 not in ring_lens)
        grid_angles = (0.0, 90.0, 180.0) if is_square_ring else (0.0, 30.0, 60.0, 90.0, 120.0, 150.0, 180.0)
        tol_deg = 5.0
        a0 = abs(double_angles[0]) % 180.0
        nearest_grid = min(abs(a0 - g) for g in grid_angles)
        if nearest_grid > tol_deg:
            alerts.append(f"双键倾斜约 {nearest_grid:.0f}°（未对齐标准水平/竖直网格，可用 orient 一键摆正）")
        else:
            if min(abs(a0 - 0.0), abs(a0 - 180.0)) <= tol_deg:
                notes.append("双键水平")
            elif abs(a0 - 90.0) <= tol_deg:
                notes.append("双键竖直")

    def _dir_label(vx: float, vy: float) -> str:
        if math.hypot(vx, vy) < 2.0:
            return "居中"
        ang = math.degrees(math.atan2(vy, vx))
        if -25 <= ang <= 25:
            return "朝右"
        if 25 < ang < 65:
            return "朝右下"
        if 65 <= ang <= 115:
            return "朝下"
        if 115 < ang < 155:
            return "朝左下"
        if ang >= 155 or ang <= -155:
            return "朝左"
        if -155 < ang < -115:
            return "朝左上"
        if -115 <= ang <= -65:
            return "朝上"
        return "朝右上"

    if co_dirs:
        vx = sum(p[0] for p in co_dirs) / len(co_dirs)
        vy = sum(p[1] for p in co_dirs) / len(co_dirs)
        notes.append(f"羰基{_dir_label(vx, vy)}")
    elif hetero_dirs and len(hetero_dirs) <= 3:
        vx = sum(p[0] for p in hetero_dirs) / len(hetero_dirs)
        vy = sum(p[1] for p in hetero_dirs) / len(hetero_dirs)
        notes.append(f"主要基团{_dir_label(vx, vy)}")

    return {
        "bond_length_pt": round(med_bl, 2),
        "scale_ratio": round(scale_ratio, 2),
        "summary": "，".join(notes) if notes else "正常",
        "alerts": alerts,
    }


def _detect_live_collisions(
    items: List[Tuple[str, Any, Tuple[float, float, float, float]]],
    *,
    touched: Set[str],
    bl: float,
) -> List[Dict[str, Any]]:
    """Detect real visual collisions & border-clipping (distinguishing intentional box containment from border collision)."""
    issues: List[Dict[str, Any]] = []
    n = len(items)
    for i in range(n):
        na, ita, ba = items[i]
        ka = _item_kind(ita)
        if _is_decorative(ita):
            continue
        for j in range(i + 1, n):
            nb, itb, bb = items[j]
            kb = _item_kind(itb)
            if _is_decorative(itb):
                continue

            # Ignore dividers/lines crossing boxes intentionally unless text/mol hits divider
            if ka == "divider" and kb == "divider":
                continue

            ox, oy = _rect_intersection(ba, bb)
            if ox <= 1.5 or oy <= 1.5:
                continue

            # Special handling for containers (box / bracket):
            # - If an inner item sits cleanly INSIDE the box, that's intentional framing, NOT a collision!
            # - If an outside item's center is outside the box, or the box border slices through an item, THAT IS a real collision!
            if ka in _CONTAINER_KINDS and kb not in _CONTAINER_KINDS:
                if _contains_rect(ba, bb, tol=3.5):
                    continue
                if _center_inside(ba, bb):
                    # Item starts inside box but pokes out of one of the box walls!
                    pokes = []
                    if bb[0] < ba[0] - 2.0:
                        pokes.append(f"左边缘探出框外 {ba[0] - bb[0]:.0f}pt")
                    if bb[2] > ba[2] + 2.0:
                        pokes.append(f"右边缘探出框外 {bb[2] - ba[2]:.0f}pt")
                    if bb[1] < ba[1] - 2.0:
                        pokes.append(f"上边缘探出框外 {ba[1] - bb[1]:.0f}pt")
                    if bb[3] > ba[3] + 2.0:
                        pokes.append(f"下边缘探出框外 {bb[3] - ba[3]:.0f}pt")
                    if pokes:
                        issues.append({
                            "a": na,
                            "b": nb,
                            "severity": "high",
                            "involves_touched": (na in touched or nb in touched),
                            "message": f"{nb} 与方框 {na} 擦边（{'、'.join(pokes)}），可用 wrap_box 重新紧贴包框",
                            "fix_hint": f"wrap_box 扩大 {na} 或把 {nb} 往框内收一点",
                        })
                    continue
                # Center is OUTSIDE the box, yet overlaps the box -> box collided with neighbor!
                side = _relative_side_cn(ba, bb)
                issues.append({
                    "a": na,
                    "b": nb,
                    "severity": "high",
                    "involves_touched": (na in touched or nb in touched),
                    "message": f"方框 {na} 的{side}压到了框外对象 {nb}（重叠 {min(ox, oy):.0f}pt）",
                    "fix_hint": f"用 clear_overlap 把 {nb} 推到 {na} {side}让开",
                })
                continue

            if kb in _CONTAINER_KINDS and ka not in _CONTAINER_KINDS:
                if _contains_rect(bb, ba, tol=3.5):
                    continue
                if _center_inside(bb, ba):
                    pokes = []
                    if ba[0] < bb[0] - 2.0:
                        pokes.append(f"左边缘探出框外 {bb[0] - ba[0]:.0f}pt")
                    if ba[2] > bb[2] + 2.0:
                        pokes.append(f"右边缘探出框外 {ba[2] - bb[2]:.0f}pt")
                    if ba[1] < bb[1] - 2.0:
                        pokes.append(f"上边缘探出框外 {bb[1] - ba[1]:.0f}pt")
                    if ba[3] > bb[3] + 2.0:
                        pokes.append(f"下边缘探出框外 {ba[3] - bb[3]:.0f}pt")
                    if pokes:
                        issues.append({
                            "a": nb,
                            "b": na,
                            "severity": "high",
                            "involves_touched": (na in touched or nb in touched),
                            "message": f"{na} 与方框 {nb} 擦边（{'、'.join(pokes)}），可用 wrap_box 重新紧贴包框",
                            "fix_hint": f"wrap_box 扩大 {nb} 或把 {na} 往框内收一点",
                        })
                    continue
                side = _relative_side_cn(bb, ba)
                issues.append({
                    "a": nb,
                    "b": na,
                    "severity": "high",
                    "involves_touched": (na in touched or nb in touched),
                    "message": f"方框 {nb} 的{side}压到了框外对象 {na}（重叠 {min(ox, oy):.0f}pt）",
                    "fix_hint": f"用 clear_overlap 把 {na} 推到 {nb} {side}让开",
                })
                continue

            # Two boxes overlapping without one containing the other
            if ka in _CONTAINER_KINDS and kb in _CONTAINER_KINDS:
                if _contains_rect(ba, bb, tol=3.0) or _contains_rect(bb, ba, tol=3.0):
                    continue

            # Ignore arrow-to-arrow intersections (e.g. curves sharing a junction/cycle hub)
            _curve_kinds = {"arrow", "curved_arrow", "spline_arrow"}
            if ka in _curve_kinds and kb in _curve_kinds:
                continue

            # True 2D geometry clearance for curves vs text/mol/sphere (eliminates false bbox alerts & catches real line-through-text)
            if (ka in _curve_kinds and kb == "text") or (kb in _curve_kinds and ka == "text"):
                c_n, c_it, t_n, t_it, t_b = (na, ita, nb, itb, bb) if ka in _curve_kinds else (nb, itb, na, ita, ba)
                if hasattr(c_it, "distance_to_box"):
                    rdist = float(c_it.distance_to_box(*t_b))
                    if rdist >= 1.2:
                        continue
                    issues.append({
                        "a": t_n,
                        "b": c_n,
                        "severity": "high",
                        "involves_touched": (na in touched or nb in touched),
                        "message": f"文字 {t_n} 压到了曲线/箭头 {c_n}（净距 {max(0.0, rdist):.1f}pt）",
                        "fix_hint": f"沿曲线滑移或微推 {t_n} 到无遮挡空白处",
                    })
                    continue

            if (ka in _curve_kinds and kb == "mol") or (kb in _curve_kinds and ka == "mol"):
                c_n, c_it, m_n, m_it = (na, ita, nb, itb) if ka in _curve_kinds else (nb, itb, na, ita)
                # Connected endpoints are expected to approach within pad; only flag actual deep stroke intrusion
                if min(ox, oy) < 4.5:
                    continue
                if hasattr(c_it, "distance_to_point") and hasattr(m_it, "_geom_primitives"):
                    # Check if curve interior (excluding endpoints 12%) cuts straight through molecule atoms/labels
                    m_boxes, m_circles, _ = m_it._geom_primitives()
                    hit = False
                    for lb in m_boxes:
                        if float(c_it.distance_to_box(*lb)) < 0.5:
                            hit = True
                            break
                    if not hit:
                        continue

            # True 2D silhouette clearance for mol vs mol (no diagonal-bbox false positives, catches real ring clashes)
            if ka == "mol" and kb == "mol" and hasattr(ita, "distance_to_mol"):
                mdist = float(ita.distance_to_mol(itb))
                if mdist >= 2.2:
                    continue
                side = _relative_side_cn(ba, bb)
                issues.append({
                    "a": na,
                    "b": nb,
                    "severity": "high" if mdist <= 0.5 else "medium",
                    "involves_touched": (na in touched or nb in touched),
                    "message": f"分子 {na} 与 {nb} 真实结构过近/相撞（净距 {max(0.0, mdist):.1f}pt，{nb} 在 {na} {side}）",
                    "fix_hint": f"用 clear_overlap 把 {nb} 沿 {side} 推开留出净空",
                })
                continue

            # True 2D silhouette clearance for text vs mol
            if (ka == "mol" and kb == "text") or (kb == "mol" and ka == "text"):
                m_n, m_it, t_n, t_b = (na, ita, nb, bb) if ka == "mol" else (nb, itb, na, ba)
                if hasattr(m_it, "distance_to_box"):
                    tdist = float(m_it.distance_to_box(*t_b))
                    if tdist >= 1.2:
                        continue
                    side = _relative_side_cn(m_it.bbox(), t_b)
                    issues.append({
                        "a": t_n,
                        "b": m_n,
                        "severity": "high",
                        "involves_touched": (na in touched or nb in touched),
                        "message": f"文字 {t_n} 压到了分子 {m_n} 的真实结构（净距 {max(0.0, tdist):.1f}pt）",
                        "fix_hint": f"把 {t_n} 沿 {side} 移出分子轮廓",
                    })
                    continue

            # Ignore small overlap between an arrow and its connected spheres/other items when tiny (< 3.5pt)
            if "arrow" in (ka, kb) and min(ox, oy) < 3.5:
                continue

            # Table vs non-table
            if ka == "table" or kb == "table":
                tbl_n, tbl_b, oth_n, oth_b = (na, ba, nb, bb) if ka == "table" else (nb, bb, na, ba)
                side = _relative_side_cn(tbl_b, oth_b)
                issues.append({
                    "a": tbl_n,
                    "b": oth_n,
                    "severity": "high",
                    "involves_touched": (na in touched or nb in touched),
                    "message": f"{oth_n} 压到了表格 {tbl_n} 的{side}（重叠 {min(ox, oy):.0f}pt）",
                    "fix_hint": f"用 clear_overlap 把 {tbl_n} 往下挪或把 {oth_n} 往上挪让开",
                })
                continue

            # General item-item overlap
            if min(ox, oy) >= 2.5:
                side = _relative_side_cn(ba, bb)
                issues.append({
                    "a": na,
                    "b": nb,
                    "severity": "high" if min(ox, oy) >= 5.0 else "medium",
                    "involves_touched": (na in touched or nb in touched),
                    "message": f"{na} 与 {nb} 发生重叠（重叠约 {ox:.0f}×{oy:.0f}pt，{nb} 在 {na} {side}）",
                    "fix_hint": f"用 clear_overlap 把 {nb} 沿 {side} 推开",
                })

    # Also check horizontal overflow of items directly above a table (classic Table 1 overhang bug!)
    tables = [(n, it, bb) for n, it, bb in items if _item_kind(it) == "table"]
    for tn, _, tb in tables:
        for on, oit, ob in items:
            if on == tn or _item_kind(oit) in _CONTAINER_KINDS or _is_decorative(oit):
                continue
            # Check items sitting in the header band directly above the table (within 7*bl above top edge)
            if ob[3] <= tb[1] + 4.0 and (tb[1] - ob[3]) <= 7.0 * bl:
                if ob[2] > tb[2] + 8.0:
                    issues.append({
                        "a": on,
                        "b": tn,
                        "severity": "medium",
                        "involves_touched": (on in touched or tn in touched),
                        "message": f"表格上方的 {on} 右侧超出了表格 {tn} 右边界 {ob[2] - tb[2]:.0f}pt",
                        "fix_hint": f"用 match_width 让 {tn} 宽度贴合上方内容，或缩紧上方反应式间距",
                    })
                elif ob[0] < tb[0] - 8.0:
                    issues.append({
                        "a": on,
                        "b": tn,
                        "severity": "medium",
                        "involves_touched": (on in touched or tn in touched),
                        "message": f"表格上方的 {on} 左侧超出了表格 {tn} 左边界 {tb[0] - ob[0]:.0f}pt",
                        "fix_hint": f"用 match_width 让 {tn} 宽度贴合上方内容",
                    })

    # Sort touched collisions first, then severity
    issues.sort(key=lambda d: (0 if d.get("involves_touched") else 1, 0 if d.get("severity") == "high" else 1))
    return issues


def _relative_side_cn(base: Tuple[float, float, float, float], other: Tuple[float, float, float, float]) -> str:
    bcx, bcy = 0.5 * (base[0] + base[2]), 0.5 * (base[1] + base[3])
    ocx, ocy = 0.5 * (other[0] + other[2]), 0.5 * (other[1] + other[3])
    dx, dy = ocx - bcx, ocy - bcy
    if abs(dx) >= abs(dy):
        return "右侧" if dx >= 0 else "左侧"
    return "下方" if dy >= 0 else "上方"


def _build_ascii_minimap(
    items: List[Tuple[str, Any, Tuple[float, float, float, float]]],
    frame: Tuple[float, float, float, float],
    *,
    cols: int = 44,
    rows: int = 14,
) -> Tuple[str, List[str]]:
    """Build a crisp fixed-canvas ASCII tactile map for non-vision Agents (marks overlaps with '!')."""
    if not items:
        return ("(空白画布)", [])

    fx0, fy0, fx1, fy1 = frame
    fw = max(1.0, fx1 - fx0)
    fh = max(1.0, fy1 - fy0)

    # Assign compact single-char codes: 1-9, A-Z, a-z
    alphabet = "123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
    grid = [["." for _ in range(cols)] for _ in range(rows)]
    legend: List[str] = []

    # Draw containers/boxes first as subtle borders ('+' / '-' / '|'), then foreground items
    fg_items: List[Tuple[str, Any, Tuple[float, float, float, float], str]] = []
    bg_items: List[Tuple[str, Any, Tuple[float, float, float, float], str]] = []
    for idx, (nm, it, bb) in enumerate(items):
        if _is_decorative(it):
            continue
        code = alphabet[idx % len(alphabet)]
        k = _item_kind(it)
        if k in _CONTAINER_KINDS:
            bg_items.append((nm, it, bb, code))
        else:
            fg_items.append((nm, it, bb, code))
        legend.append(f"{code}={nm}({k})")

    def _to_cell(x: float, y: float) -> Tuple[int, int]:
        c = int(round((x - fx0) / fw * (cols - 1)))
        r = int(round((y - fy0) / fh * (rows - 1)))
        return (max(0, min(cols - 1, c)), max(0, min(rows - 1, r)))

    for nm, it, bb, code in bg_items:
        c0, r0 = _to_cell(bb[0], bb[1])
        c1, r1 = _to_cell(bb[2], bb[3])
        for c in range(c0, c1 + 1):
            if grid[r0][c] == ".":
                grid[r0][c] = "-"
            if grid[r1][c] == ".":
                grid[r1][c] = "-"
        for r in range(r0, r1 + 1):
            if grid[r][c0] == ".":
                grid[r][c0] = "|"
            if grid[r][c1] == ".":
                grid[r][c1] = "|"
        grid[r0][c0] = code

    owner: List[List[Optional[str]]] = [[None for _ in range(cols)] for _ in range(rows)]
    for nm, it, bb, code in fg_items:
        c0, r0 = _to_cell(bb[0], bb[1])
        c1, r1 = _to_cell(bb[2], bb[3])
        for r in range(r0, r1 + 1):
            for c in range(c0, c1 + 1):
                if owner[r][c] is None:
                    owner[r][c] = code
                    grid[r][c] = code
                elif owner[r][c] != code:
                    grid[r][c] = "!"

    border = "+" + "-" * cols + "+"
    lines = [border] + ["|" + "".join(row) + "|" for row in grid] + [border]
    return ("\n".join(lines), legend)


def perceive_canvas(
    wb: Canvas,
    *,
    touched: Optional[Sequence[str]] = None,
    mode: str = "auto",
) -> Dict[str, Any]:
    """Compute real-time tactile & structural perception of the Canvas.

    mode:
      - "vision": ultra-concise summary (object names + active alerts only; NO coordinate dumps,
                  since the Agent directly sees the live rendered canvas image).
      - "text" / "blind": fixed-canvas reference frame + tactile collision/pose/boundary feel + ASCII minimap.
      - "auto": includes concise tactile alerts, molecule feel, zone summary, and compact minimap (zero raw bbox dumps).
    """
    m = str(mode or "auto").strip().lower()
    bl = max(1.0, float(getattr(wb, "bond_length", 25.2) or 25.2))
    touched_set: Set[str] = {str(t) for t in (touched or ()) if str(t).strip()}

    entries: List[Tuple[str, Any, Tuple[float, float, float, float]]] = []
    for idx, it in enumerate(getattr(wb, "_items", []) or []):
        try:
            bb = _item_bbox(it)
            entries.append((_item_name(it, idx), it, bb))
        except Exception:
            continue

    # Fixed reference page frame (falls back to clean content-padded page frame if canvas has no fixed frame)
    if entries:
        cx0 = min(b[0] for _, _, b in entries)
        cy0 = min(b[1] for _, _, b in entries)
        cx1 = max(b[2] for _, _, b in entries)
        cy1 = max(b[3] for _, _, b in entries)
    else:
        cx0, cy0, cx1, cy1 = (0.0, 0.0, 240.0, 160.0)

    # Active stylesheet target width (single column ~240pt, double column ~504pt, PPT ~960pt)
    page_w = float(getattr(wb, "frame_width_pt", 0.0) or 0.0)
    if page_w <= 10.0:
        page_w = 504.0 if bl <= 16.5 else 720.0
    content_w = max(0.0, cx1 - cx0)
    content_h = max(0.0, cy1 - cy0)
    pad = max(12.0, 0.8 * bl)
    frame = (
        min(cx0, 0.0) - pad if cx0 < 0 else cx0 - pad,
        min(cy0, 0.0) - pad if cy0 < 0 else cy0 - pad,
        max(cx1 + pad, cx0 + page_w * 0.55),
        max(cy1 + pad, cy0 + max(120.0, content_h + pad)),
    )

    collisions = _detect_live_collisions(entries, touched=touched_set, bl=bl)

    # Molecule feel: inspect touched molecules (or all molecules if none specified)
    mol_feel: Dict[str, Any] = {}
    mol_alerts: List[str] = []
    for nm, it, bb in entries:
        if _item_kind(it) != "mol":
            continue
        feel = _analyze_mol_feel(it.mol, bl)
        if feel.get("alerts"):
            for al in feel["alerts"]:
                mol_alerts.append(f"{nm}: {al}")
        if (not touched_set) or (nm in touched_set) or feel.get("alerts"):
            zone = _point_zone_cn(0.5 * (bb[0] + bb[2]), 0.5 * (bb[1] + bb[3]), frame)
            mol_feel[nm] = {
                "zone": zone,
                "feel": feel.get("summary", "正常"),
                "alerts": feel.get("alerts", []),
            }

    # Boundary & aspect feedback in human physical units (cm)
    w_cm = content_w / 28.3465
    h_cm = content_h / 28.3465
    bounds_alerts: List[str] = []
    if content_w > page_w * 1.15:
        bounds_alerts.append(
            f"画布总宽 {w_cm:.1f} cm（{content_w:.0f}pt）已超过建议版心 {page_w / 28.3465:.1f} cm，可考虑紧凑排布或换行"
        )

    # Build concise item roster (names + kinds + zones, ZERO raw numeric coordinate dumps!)
    roster = [
        {
            "name": nm,
            "kind": _item_kind(it),
            "zone": _point_zone_cn(0.5 * (bb[0] + bb[2]), 0.5 * (bb[1] + bb[3]), frame),
        }
        for nm, it, bb in entries
        if not _is_decorative(it)
    ]

    all_alerts: List[str] = []
    for c in collisions[:8]:
        all_alerts.append(c["message"])
    all_alerts.extend(mol_alerts[:6])
    all_alerts.extend(bounds_alerts)

    status_clean = len(all_alerts) == 0

    out: Dict[str, Any] = {
        "mode": m,
        "item_count": len(roster),
        "bond_length_pt": round(bl, 2),
        "canvas_size_cm": f"{w_cm:.1f} × {h_cm:.1f} cm",
        "clean": status_clean,
        "alerts": all_alerts,
        "mol_feel": mol_feel,
        "items": [f"{r['name']}({r['kind']}@{r['zone']})" for r in roster],
    }

    if m != "vision":
        amap, legend = _build_ascii_minimap(entries, frame)
        out["minimap"] = amap
        out["minimap_legend"] = " ".join(legend)
        if collisions:
            out["collision_details"] = collisions[:6]

    return out


def format_perception_text(perception: Dict[str, Any]) -> str:
    """Render perception into crisp plain-Chinese feedback suitable for direct Agent consumption."""
    lines: List[str] = []
    cnt = perception.get("item_count", 0)
    sz = perception.get("canvas_size_cm", "")
    bl = perception.get("bond_length_pt", 14.4)
    lines.append(f"画布现状：共 {cnt} 个对象，版面 {sz}，基准键长 {bl} pt。")

    alerts = perception.get("alerts") or []
    if alerts:
        lines.append("实时感知提醒：")
        for a in alerts:
            lines.append(f"  - {a}")
    else:
        lines.append("实时感知：当前无重叠、无尺寸异常、版面干净。")

    mf = perception.get("mol_feel") or {}
    if mf:
        parts = [f"{k}({v.get('zone','')}: {v.get('feel','')})" for k, v in list(mf.items())[:8]]
        lines.append("分子姿态：" + "；".join(parts))

    if perception.get("mode") != "vision" and perception.get("minimap"):
        lines.append("固定画布占位图（! 表示重叠）：")
        lines.append(perception["minimap"])
        if perception.get("minimap_legend"):
            lines.append("图例：" + perception["minimap_legend"])
    elif perception.get("items"):
        lines.append("画布对象：" + ", ".join(perception["items"][:20]))

    return "\n".join(lines)
