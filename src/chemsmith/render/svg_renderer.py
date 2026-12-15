"""100% clean-room pure-stdlib SVG renderer over VectorDoc."""

from __future__ import annotations

import base64
import math
from pathlib import Path
from typing import List, Tuple, Union
from xml.sax.saxutils import escape

from ..canvas.vector_doc import (
    VArc,
    VArrow,
    VBracket,
    VDot,
    VImage,
    VLine,
    VOrbital,
    VOval,
    VPolygon,
    VRect,
    VText,
    VTextRun,
    VWavy,
    VectorDoc,
    compute_circular_arc_draw,
)
from ..core.rich_text import symbol_ascii_to_unicode


def _arrow_head_polygons(
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    head_style: str,
    head_size: float,
    head_width: float,
) -> List[Tuple[Tuple[float, float], ...]]:
    """Compute arrowhead polygon(s) in screen y-down coordinates.

    For forward vector u = (ux, uy), screen-left normal is n = (uy, -ux):
      - rightward arrow (1, 0) -> n = (0, -1) -> HalfLeft points UP
      - leftward arrow (-1, 0) -> n = (0, +1) -> HalfLeft points DOWN
    So parallel opposing equilibrium arrows automatically point OUTWARD!
    """
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy)
    if L < 1e-5:
        return []
    ux, uy = dx / L, dy / L
    # Screen-left normal in y-down coordinates
    nx, ny = uy, -ux
    st = (head_style or "").strip().lower()
    if not st or st in ("none", "unspecified"):
        return []
    bx = x2 - ux * head_size
    by = y2 - uy * head_size
    notch_x = x2 - ux * head_size * 0.72
    notch_y = y2 - uy * head_size * 0.72
    if st == "halfleft":
        return [((x2, y2), (notch_x, notch_y), (bx + nx * head_width, by + ny * head_width))]
    if st == "halfright":
        return [((x2, y2), (notch_x, notch_y), (bx - nx * head_width, by - ny * head_width))]
    return [((x2, y2), (bx + nx * head_width, by + ny * head_width), (notch_x, notch_y), (bx - nx * head_width, by - ny * head_width))]


def _estimate_run_width(run: VTextRun) -> float:
    txt = symbol_ascii_to_unicode(run.text) if run.is_symbol else run.text
    sz = run.size * (0.72 if run.script in ("sub", "super") else 1.0)
    return max(0.0, len(txt) * 0.56 * sz)


def _estimate_line_width(runs: Tuple[VTextRun, ...]) -> float:
    return sum(_estimate_run_width(r) for r in runs)


def render_svg_text(vdoc: VectorDoc) -> str:
    """Serialize a VectorDoc to a clean standalone SVG document string."""
    parts: List[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" '
            f'width="{vdoc.width:.2f}" height="{vdoc.height:.2f}" '
            f'viewBox="0 0 {vdoc.width:.2f} {vdoc.height:.2f}">'
        ),
        "<defs>",
        '  <filter id="chemsmith-shadow" x="-5%" y="-5%" width="115%" height="115%">',
        '    <feDropShadow dx="2.0" dy="2.0" stdDeviation="2.2" flood-color="#94A3B8" flood-opacity="0.35"/>',
        "  </filter>",
        "</defs>",
        f'<rect x="0" y="0" width="{vdoc.width:.2f}" height="{vdoc.height:.2f}" fill="{escape(vdoc.bg)}"/>',
    ]

    grad_count = 0
    for item in vdoc.sorted_items():
        if isinstance(item, VRect):
            fill_s = escape(item.fill) if item.fill else "none"
            grad_stops = getattr(item, "fill_gradient", None)
            if grad_stops and len(grad_stops) >= 2:
                grad_count += 1
                gid = f"rect-grad-{grad_count}"
                ori_g = str(getattr(item, "gradient_orient", "v") or "v").strip().lower()
                x2_g, y2_g = ("100%", "0%") if ori_g.startswith("h") else ("0%", "100%")
                stop_xml = []
                n_s = len(grad_stops) - 1
                for idx_s, c_s in enumerate(grad_stops):
                    pct = 100.0 * idx_s / float(max(1, n_s))
                    stop_xml.append(f'<stop offset="{pct:.1f}%" stop-color="{escape(c_s)}"/>')
                parts.append(f'<linearGradient id="{gid}" x1="0%" y1="0%" x2="{x2_g}" y2="{y2_g}">{"".join(stop_xml)}</linearGradient>')
                fill_s = f"url(#{gid})"
            op_r = f' fill-opacity="{item.fill_opacity:.3f}"' if ((item.fill or grad_stops) and float(getattr(item, "fill_opacity", 1.0)) < 0.999) else ""
            stroke_s = escape(item.stroke) if item.stroke else "none"
            sw = f"{item.stroke_width:.2f}" if item.stroke else "0"
            dash_a = f' stroke-dasharray="{item.dash[0]:.1f},{item.dash[1]:.1f}"' if item.dash else ""
            rx_a = f' rx="{item.rx:.2f}" ry="{item.ry:.2f}"' if item.rx > 0 or item.ry > 0 else ""
            flt_a = ' filter="url(#chemsmith-shadow)"' if item.shadow else ""
            parts.append(
                f'<rect x="{item.x1:.2f}" y="{item.y1:.2f}" '
                f'width="{max(0.1, item.x2 - item.x1):.2f}" height="{max(0.1, item.y2 - item.y1):.2f}" '
                f'fill="{fill_s}"{op_r} stroke="{stroke_s}" stroke-width="{sw}"{rx_a}{dash_a}{flt_a}/>'
            )

        elif isinstance(item, VOval):
            fill_s = escape(item.fill) if item.fill else "none"
            op_o = ""
            if item.gradient_sphere and item.fill:
                grad_count += 1
                gid = f"sphere-grad-{grad_count}"
                parts.append(
                    f'<radialGradient id="{gid}" cx="50%" cy="50%" r="54%" fx="34%" fy="30%">'
                    f'<stop offset="0%" stop-color="#FFFFFF" stop-opacity="0.96"/>'
                    f'<stop offset="32%" stop-color="#FFFFFF" stop-opacity="0.52"/>'
                    f'<stop offset="72%" stop-color="{escape(item.fill)}" stop-opacity="0.96"/>'
                    f'<stop offset="100%" stop-color="{escape(item.fill)}" stop-opacity="1"/>'
                    f"</radialGradient>"
                )
                fill_s = f"url(#{gid})"
            elif item.fill and float(getattr(item, "fill_opacity", 1.0)) < 0.999:
                op_o = f' fill-opacity="{item.fill_opacity:.3f}"'
            stroke_s = escape(item.stroke) if item.stroke else "none"
            sw = f"{item.stroke_width:.2f}" if item.stroke else "0"
            dash_a = f' stroke-dasharray="{item.dash[0]:.1f},{item.dash[1]:.1f}"' if item.dash else ""
            parts.append(
                f'<ellipse cx="{item.cx:.2f}" cy="{item.cy:.2f}" rx="{item.rx:.2f}" ry="{item.ry:.2f}" '
                f'fill="{fill_s}"{op_o} stroke="{stroke_s}" stroke-width="{sw}"{dash_a}/>'
            )

        elif isinstance(item, VLine):
            dash_a = f' stroke-dasharray="{item.dash[0]:.1f},{item.dash[1]:.1f}"' if item.dash else ""
            parts.append(
                f'<line x1="{item.x1:.2f}" y1="{item.y1:.2f}" x2="{item.x2:.2f}" y2="{item.y2:.2f}" '
                f'stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}" stroke-linecap="{escape(item.cap)}"{dash_a}/>'
            )

        elif isinstance(item, VPolygon):
            pts_s = " ".join(f"{px:.2f},{py:.2f}" for px, py in item.points)
            fill_s = escape(item.fill) if item.fill else "none"
            op_p = f' fill-opacity="{item.fill_opacity:.3f}"' if (item.fill and float(getattr(item, "fill_opacity", 1.0)) < 0.999) else ""
            stroke_s = escape(item.stroke) if item.stroke else "none"
            sw = f"{item.stroke_width:.2f}" if item.stroke else "0"
            tag = "polygon" if item.closed else "polyline"
            parts.append(f'<{tag} points="{pts_s}" fill="{fill_s}"{op_p} stroke="{stroke_s}" stroke-width="{sw}" stroke-linejoin="round"/>')

        elif isinstance(item, VWavy):
            dx, dy = item.x2 - item.x1, item.y2 - item.y1
            L = math.hypot(dx, dy)
            if L > 1e-4:
                ux, uy = dx / L, dy / L
                nx, ny = -uy, ux
                n_pts = max(24, item.half_waves * 8)
                pts_w: List[str] = []
                for k in range(n_pts + 1):
                    t = k / float(n_pts)
                    amp = item.amplitude * math.sin(math.pi * item.half_waves * t)
                    wx = item.x1 + dx * t + nx * amp
                    wy = item.y1 + dy * t + ny * amp
                    pts_w.append(f"{wx:.2f},{wy:.2f}")
                parts.append(
                    f'<polyline points="{" ".join(pts_w)}" fill="none" stroke="{escape(item.stroke)}" '
                    f'stroke-width="{item.width:.2f}" stroke-linecap="round" stroke-linejoin="round"/>'
                )

        elif isinstance(item, VArrow):
            dx, dy = item.x2 - item.x1, item.y2 - item.y1
            L = math.hypot(dx, dy)
            if L > 1e-4:
                ux, uy = dx / L, dy / L
                nx, ny = uy, -ux
                dash_a = f' stroke-dasharray="{item.dash[0]:.1f},{item.dash[1]:.1f}"' if item.dash else ""
                ast_l = (item.arrow_style or "").lower()
                if ast_l == "angle" or ast_l == "hollow":
                    sep = 2.6 if ast_l == "angle" else 3.2
                    head_back = item.head_size * 0.95
                    ex = item.x2 - ux * head_back * 0.55
                    ey = item.y2 - uy * head_back * 0.55
                    parts.append(f'<line x1="{item.x1 + nx * sep:.2f}" y1="{item.y1 + ny * sep:.2f}" x2="{ex + nx * sep:.2f}" y2="{ey + ny * sep:.2f}" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}"/>')
                    parts.append(f'<line x1="{item.x1 - nx * sep:.2f}" y1="{item.y1 - ny * sep:.2f}" x2="{ex - nx * sep:.2f}" y2="{ey - ny * sep:.2f}" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}"/>')
                    if ast_l == "angle":
                        tip_p = (item.x2, item.y2)
                        w1 = (item.x2 - ux * (head_back + 2.5) + nx * (sep + 4.5), item.y2 - uy * (head_back + 2.5) + ny * (sep + 4.5))
                        w2 = (item.x2 - ux * (head_back + 2.5) - nx * (sep + 4.5), item.y2 - uy * (head_back + 2.5) - ny * (sep + 4.5))
                        parts.append(f'<polyline points="{w1[0]:.2f},{w1[1]:.2f} {tip_p[0]:.2f},{tip_p[1]:.2f} {w2[0]:.2f},{w2[1]:.2f}" fill="none" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}" stroke-linecap="round"/>')
                    else:
                        parts.append(f'<line x1="{item.x1 + nx * sep:.2f}" y1="{item.y1 + ny * sep:.2f}" x2="{item.x1 - nx * sep:.2f}" y2="{item.y1 - ny * sep:.2f}" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}"/>')
                        tip_p = (item.x2, item.y2)
                        w1 = (ex + nx * (sep + 4.0), ey + ny * (sep + 4.0))
                        w2 = (ex - nx * (sep + 4.0), ey - ny * (sep + 4.0))
                        parts.append(f'<polyline points="{ex + nx * sep:.2f},{ey + ny * sep:.2f} {w1[0]:.2f},{w1[1]:.2f} {tip_p[0]:.2f},{tip_p[1]:.2f} {w2[0]:.2f},{w2[1]:.2f} {ex - nx * sep:.2f},{ey - ny * sep:.2f}" fill="none" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}" stroke-linejoin="round"/>')
                else:
                    has_tail = (item.tail_style or "").strip().lower() not in ("", "none", "unspecified")
                    has_head = (item.head_style or "").strip().lower() not in ("", "none", "unspecified")
                    s_x1 = item.x1 + (ux * item.head_size * 0.65 if has_tail else 0.0)
                    s_y1 = item.y1 + (uy * item.head_size * 0.65 if has_tail else 0.0)
                    s_x2 = item.x2 - (ux * item.head_size * 0.65 if has_head else 0.0)
                    s_y2 = item.y2 - (uy * item.head_size * 0.65 if has_head else 0.0)
                    parts.append(
                        f'<line x1="{s_x1:.2f}" y1="{s_y1:.2f}" x2="{s_x2:.2f}" y2="{s_y2:.2f}" '
                        f'stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}" stroke-linecap="round"{dash_a}/>'
                    )
                    for poly in _arrow_head_polygons(item.x1, item.y1, item.x2, item.y2, item.head_style, item.head_size, item.head_width):
                        pts_p = " ".join(f"{px:.2f},{py:.2f}" for px, py in poly)
                        parts.append(f'<polygon points="{pts_p}" fill="{escape(item.stroke)}"/>')
                    for poly in _arrow_head_polygons(item.x2, item.y2, item.x1, item.y1, item.tail_style, item.head_size, item.head_width):
                        pts_p = " ".join(f"{px:.2f},{py:.2f}" for px, py in poly)
                        parts.append(f'<polygon points="{pts_p}" fill="{escape(item.stroke)}"/>')

        elif isinstance(item, VArc):
            arc_geom = compute_circular_arc_draw(item)
            dash_a = f' stroke-dasharray="{item.dash[0]:.1f},{item.dash[1]:.1f}"' if item.dash else ""
            if arc_geom is not None:
                rx_a = arc_geom.get("rx", arc_geom["r"])
                ry_a = arc_geom.get("ry", arc_geom["r"])
                d_arc = (
                    f'M {arc_geom["tx"]:.2f} {arc_geom["ty"]:.2f} '
                    f'A {rx_a:.2f} {ry_a:.2f} 0 '
                    f'{arc_geom["large_arc"]} {arc_geom["sweep_flag"]} '
                    f'{arc_geom["x_trim"]:.2f} {arc_geom["y_trim"]:.2f}'
                )
                lcap = "butt" if item.head_style else "round"
                parts.append(
                    f'<path d="{d_arc}" fill="none" stroke="{escape(item.stroke)}" '
                    f'stroke-width="{item.width:.2f}" stroke-linecap="{lcap}"{dash_a}/>'
                )
                if item.head_style:
                    p_prev = arc_geom["tan_prev"]
                    p_end = arc_geom["head_pt"]
                    for poly in _arrow_head_polygons(p_prev[0], p_prev[1], p_end[0], p_end[1], item.head_style, item.head_size, item.head_width):
                        pts_p = " ".join(f"{px:.2f},{py:.2f}" for px, py in poly)
                        parts.append(f'<polygon points="{pts_p}" fill="{escape(item.stroke)}"/>')
            elif len(item.points) >= 2:
                draw_pts = list(item.points)
                if item.head_style:
                    p_prev_t = draw_pts[-2]
                    p_end_t = draw_pts[-1]
                    tdx_t, tdy_t = p_end_t[0] - p_prev_t[0], p_end_t[1] - p_prev_t[1]
                    tlen_t = math.hypot(tdx_t, tdy_t)
                    trim_t = 0.65 * float(item.head_size)
                    if tlen_t > trim_t + 0.5:
                        draw_pts[-1] = (p_end_t[0] - (tdx_t / tlen_t) * trim_t, p_end_t[1] - (tdy_t / tlen_t) * trim_t)
                pts_a = " ".join(f"{px:.2f},{py:.2f}" for px, py in draw_pts)
                lcap_p = "butt" if item.head_style else "round"
                parts.append(
                    f'<polyline points="{pts_a}" fill="none" stroke="{escape(item.stroke)}" '
                    f'stroke-width="{item.width:.2f}" stroke-linecap="{lcap_p}" stroke-linejoin="round"{dash_a}/>'
                )
                if item.head_style:
                    p_prev = item.points[-2]
                    p_end = item.points[-1]
                    for poly in _arrow_head_polygons(p_prev[0], p_prev[1], p_end[0], p_end[1], item.head_style, item.head_size, item.head_width):
                        pts_p = " ".join(f"{px:.2f},{py:.2f}" for px, py in poly)
                        parts.append(f'<polygon points="{pts_p}" fill="{escape(item.stroke)}"/>')

        elif isinstance(item, VBracket):
            dx, dy = item.x2 - item.x1, item.y2 - item.y1
            L = math.hypot(dx, dy)
            if L > 1e-4:
                ux, uy = dx / L, dy / L
                nx, ny = -uy, ux  # left bracket (bottom->top) has (+1, 0), right bracket (top->bottom) has (-1, 0)
                if str(item.style or "Square").strip().lower() in ("round", "roundpair", "curved", "parenthesis"):
                    # Smooth cubic Bezier parenthesis matching native ChemDraw curved brackets
                    p0 = (item.x1 + nx * item.lip, item.y1 + ny * item.lip)
                    p1 = (item.x2 + nx * item.lip, item.y2 + ny * item.lip)
                    c1 = (item.x1 - nx * (0.28 * item.lip) + ux * (0.20 * L), item.y1 - ny * (0.28 * item.lip) + uy * (0.20 * L))
                    c2 = (item.x2 - nx * (0.28 * item.lip) - ux * (0.20 * L), item.y2 - ny * (0.28 * item.lip) - uy * (0.20 * L))
                    d_br = (
                        f"M {p0[0]:.2f} {p0[1]:.2f} "
                        f"C {c1[0]:.2f} {c1[1]:.2f} {c2[0]:.2f} {c2[1]:.2f} {p1[0]:.2f} {p1[1]:.2f}"
                    )
                    parts.append(
                        f'<path d="{d_br}" fill="none" stroke="{escape(item.stroke)}" '
                        f'stroke-width="{item.width:.2f}" stroke-linecap="round"/>'
                    )
                else:
                    p_a = (item.x1 + nx * item.lip, item.y1 + ny * item.lip)
                    p_b = (item.x1, item.y1)
                    p_c = (item.x2, item.y2)
                    p_d = (item.x2 + nx * item.lip, item.y2 + ny * item.lip)
                    pts_br = " ".join(f"{px:.2f},{py:.2f}" for px, py in (p_a, p_b, p_c, p_d))
                    parts.append(
                        f'<polyline points="{pts_br}" fill="none" stroke="{escape(item.stroke)}" '
                        f'stroke-width="{item.width:.2f}" stroke-linecap="square" stroke-linejoin="miter"/>'
                    )

        elif isinstance(item, VOrbital):
            lobe_tips = [(item.tip_x, item.tip_y)]
            if item.double_lobe:
                lobe_tips.append((2.0 * item.cx - item.tip_x, 2.0 * item.cy - item.tip_y))
            for idx_lb, (ltx_i, lty_i) in enumerate(lobe_tips):
                dx, dy = ltx_i - item.cx, lty_i - item.cy
                L = math.hypot(dx, dy)
                if L <= 1e-4:
                    continue
                ux, uy = dx / L, dy / L
                nx, ny = -uy, ux
                bw = L * item.lobe_width
                c1x, c1y = item.cx + ux * (L * 0.65) + nx * bw, item.cy + uy * (L * 0.65) + ny * bw
                c2x, c2y = item.cx + ux * (L * 1.05) + nx * (bw * 0.55), item.cy + uy * (L * 1.05) + ny * (bw * 0.55)
                c3x, c3y = item.cx + ux * (L * 1.05) - nx * (bw * 0.55), item.cy + uy * (L * 1.05) - ny * (bw * 0.55)
                c4x, c4y = item.cx + ux * (L * 0.65) - nx * bw, item.cy + uy * (L * 0.65) - ny * bw
                d_str = (
                    f"M {item.cx:.2f} {item.cy:.2f} "
                    f"C {c1x:.2f} {c1y:.2f} {c2x:.2f} {c2y:.2f} {ltx_i:.2f} {lty_i:.2f} "
                    f"C {c3x:.2f} {c3y:.2f} {c4x:.2f} {c4y:.2f} {item.cx:.2f} {item.cy:.2f} Z"
                )
                base_op = float(item.fill_opacity) * (0.45 if (item.double_lobe and idx_lb == 1) else 1.0)
                if item.fill and item.shaded:
                    gid = f"orb_grad_{len(parts)}_{idx_lb}"
                    parts.append(
                        f'<defs><radialGradient id="{gid}" cx="50%" cy="50%" r="62%" fx="38%" fy="38%">'
                        f'<stop offset="0%" stop-color="#FFFFFF" stop-opacity="{base_op * 0.55:.2f}"/>'
                        f'<stop offset="58%" stop-color="{escape(item.fill)}" stop-opacity="{base_op * 0.85:.2f}"/>'
                        f'<stop offset="100%" stop-color="{escape(item.fill)}" stop-opacity="{min(0.65, base_op * 1.25):.2f}"/>'
                        f"</radialGradient></defs>"
                    )
                    parts.append(
                        f'<path d="{d_str}" fill="url(#{gid})" stroke="{escape(item.stroke)}" stroke-width="{item.stroke_width:.2f}"/>'
                    )
                elif item.fill:
                    parts.append(
                        f'<path d="{d_str}" fill="{escape(item.fill)}" fill-opacity="{base_op:.2f}" '
                        f'stroke="{escape(item.stroke)}" stroke-width="{item.stroke_width:.2f}"/>'
                    )
                else:
                    parts.append(
                        f'<path d="{d_str}" fill="none" stroke="{escape(item.stroke)}" stroke-width="{item.stroke_width:.2f}"/>'
                    )

        elif isinstance(item, VImage):
            iw = max(1.0, item.x2 - item.x1)
            ih = max(1.0, item.y2 - item.y1)
            clip_m = str(item.clip or "none").strip().lower()
            clip_attr = ""
            if clip_m in ("circle", "rounded"):
                grad_count += 1
                cid = f"img-clip-{grad_count}"
                if clip_m == "circle":
                    cx_i, cy_i = 0.5 * (item.x1 + item.x2), 0.5 * (item.y1 + item.y2)
                    parts.append(
                        f'<clipPath id="{cid}"><ellipse cx="{cx_i:.2f}" cy="{cy_i:.2f}" '
                        f'rx="{0.5 * iw:.2f}" ry="{0.5 * ih:.2f}"/></clipPath>'
                    )
                else:
                    rad_i = max(2.0, float(item.rx or 6.0))
                    parts.append(
                        f'<clipPath id="{cid}"><rect x="{item.x1:.2f}" y="{item.y1:.2f}" '
                        f'width="{iw:.2f}" height="{ih:.2f}" rx="{rad_i:.2f}" ry="{rad_i:.2f}"/></clipPath>'
                    )
                clip_attr = f' clip-path="url(#{cid})"'
            p_img = Path(item.path)
            href = ""
            if p_img.is_file():
                ext = p_img.suffix.lower().lstrip(".")
                mime = {
                    "png": "image/png",
                    "jpg": "image/jpeg",
                    "jpeg": "image/jpeg",
                    "webp": "image/webp",
                    "gif": "image/gif",
                    "svg": "image/svg+xml",
                }.get(ext, "image/png")
                try:
                    b64 = base64.b64encode(p_img.read_bytes()).decode("ascii")
                    href = f"data:{mime};base64,{b64}"
                except Exception:
                    href = ""
            if href:
                op_i = f' opacity="{item.opacity:.3f}"' if float(item.opacity) < 0.999 else ""
                parts.append(
                    f'<image x="{item.x1:.2f}" y="{item.y1:.2f}" width="{iw:.2f}" height="{ih:.2f}" '
                    f'href="{href}" preserveAspectRatio="none"{clip_attr}{op_i}/>'
                )
            else:
                parts.append(
                    f'<rect x="{item.x1:.2f}" y="{item.y1:.2f}" width="{iw:.2f}" height="{ih:.2f}" '
                    f'fill="#F8FAFC" stroke="#94A3B8" stroke-width="1.0"{clip_attr}/>'
                )
            if item.border and float(item.border_width) > 0.0:
                if clip_m == "circle":
                    cx_i, cy_i = 0.5 * (item.x1 + item.x2), 0.5 * (item.y1 + item.y2)
                    parts.append(
                        f'<ellipse cx="{cx_i:.2f}" cy="{cy_i:.2f}" rx="{0.5 * iw:.2f}" ry="{0.5 * ih:.2f}" '
                        f'fill="none" stroke="{escape(item.border)}" stroke-width="{item.border_width:.2f}"/>'
                    )
                elif clip_m == "rounded":
                    rad_i = max(2.0, float(item.rx or 6.0))
                    parts.append(
                        f'<rect x="{item.x1:.2f}" y="{item.y1:.2f}" width="{iw:.2f}" height="{ih:.2f}" '
                        f'rx="{rad_i:.2f}" ry="{rad_i:.2f}" fill="none" stroke="{escape(item.border)}" '
                        f'stroke-width="{item.border_width:.2f}"/>'
                    )
                else:
                    parts.append(
                        f'<rect x="{item.x1:.2f}" y="{item.y1:.2f}" width="{iw:.2f}" height="{ih:.2f}" '
                        f'fill="none" stroke="{escape(item.border)}" stroke-width="{item.border_width:.2f}"/>'
                    )

        elif isinstance(item, VDot):
            parts.append(f'<circle cx="{item.cx:.2f}" cy="{item.cy:.2f}" r="{item.r:.2f}" fill="{escape(item.fill)}"/>')

        elif isinstance(item, VText):
            anchor = {"left": "start", "center": "middle", "right": "end"}.get(item.align.lower(), "start")
            max_sz = max((r.size for ln in item.lines for r in ln), default=14.0)
            line_step = max_sz * item.line_height
            if item.halo_fill and item.lines:
                max_w = max((_estimate_line_width(ln) for ln in item.lines), default=0.0)
                if max_w > 0.5:
                    pad_h = item.halo_pad
                    hx0 = item.x if anchor == "start" else (item.x - 0.5 * max_w if anchor == "middle" else item.x - max_w)
                    hy0 = item.y - 0.78 * max_sz
                    tot_h = max_sz * 0.96 + max(0, len(item.lines) - 1) * line_step
                    parts.append(
                        f'<rect x="{hx0 - pad_h:.2f}" y="{hy0 - pad_h:.2f}" '
                        f'width="{max_w + 2 * pad_h:.2f}" height="{tot_h + 2 * pad_h:.2f}" '
                        f'rx="2.0" ry="2.0" fill="{escape(item.halo_fill)}"/>'
                    )
            for l_idx, ln in enumerate(item.lines):
                if not ln:
                    continue
                ly = item.y + l_idx * line_step
                tspans: List[str] = []
                prev_dy = 0.0
                for r in ln:
                    txt = symbol_ascii_to_unicode(r.text) if r.is_symbol else r.text
                    sz = r.size * (0.72 if r.script in ("sub", "super") else 1.0)
                    ffam = "Arial, Helvetica, sans-serif" if r.is_symbol else f"{r.font_family}, Arial, sans-serif"
                    wt = ' font-weight="bold"' if r.bold else ""
                    st_f = ' font-style="italic"' if r.italic else ""
                    target_dy = 0.22 * r.size if r.script == "sub" else (-0.34 * r.size if r.script == "super" else 0.0)
                    delta_dy = target_dy - prev_dy
                    dy_a = f' dy="{delta_dy:.2f}"' if abs(delta_dy) > 1e-4 else ""
                    prev_dy = target_dy
                    tspans.append(
                        f'<tspan font-family="{escape(ffam)}" font-size="{sz:.2f}" fill="{escape(r.color)}"{wt}{st_f}{dy_a}>{escape(txt)}</tspan>'
                    )
                parts.append(f'<text x="{item.x:.2f}" y="{ly:.2f}" text-anchor="{anchor}">{"".join(tspans)}</text>')

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def render_svg(vdoc: VectorDoc, out_svg: Union[str, Path]) -> Path:
    """Write a VectorDoc to disk as an SVG file."""
    out = Path(out_svg)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(render_svg_text(vdoc), encoding="utf-8")
    return out
