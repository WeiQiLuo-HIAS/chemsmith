"""100% clean-room pure-stdlib SVG renderer over VectorDoc."""

from __future__ import annotations

import base64
import math
from pathlib import Path
from typing import List, Optional, Tuple, Union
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
    layout_vtext_line_positions,
    resolve_vtext_run_style,
)
from ..core.rich_text import symbol_ascii_to_unicode


def _fmt_dash_attr(dash: Optional[Tuple[float, ...]]) -> str:
    if not dash:
        return ""
    return f' stroke-dasharray="{",".join(f"{float(v):.1f}" for v in dash)}"'


def _fmt_stroke_op_attr(op: float) -> str:
    return f' stroke-opacity="{float(op):.3f}"' if float(op) < 0.999 else ""


def _arrow_head_polygons(
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    head_style: str,
    head_size: float,
    head_width: float,
    head_center_ratio: float = 0.72,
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
    cr = max(0.35, min(1.05, float(head_center_ratio)))
    notch_x = x2 - ux * head_size * cr
    notch_y = y2 - uy * head_size * cr
    if st == "halfleft":
        return [((x2, y2), (notch_x, notch_y), (bx + nx * head_width, by + ny * head_width))]
    if st == "halfright":
        return [((x2, y2), (notch_x, notch_y), (bx - nx * head_width, by - ny * head_width))]
    return [((x2, y2), (bx + nx * head_width, by + ny * head_width), (notch_x, notch_y), (bx - nx * head_width, by - ny * head_width))]


_HELV_CHAR_WIDTHS = {
    " ": 278, "!": 278, '"': 355, "#": 556, "$": 556, "%": 889, "&": 667, "'": 191,
    "(": 333, ")": 333, "*": 389, "+": 584, ",": 278, "-": 333, ".": 278, "/": 278,
    "0": 556, "1": 556, "2": 556, "3": 556, "4": 556, "5": 556, "6": 556, "7": 556,
    "8": 556, "9": 556, ":": 278, ";": 278, "<": 584, "=": 584, ">": 584, "?": 556,
    "@": 1015, "A": 667, "B": 667, "C": 722, "D": 722, "E": 667, "F": 611, "G": 778,
    "H": 722, "I": 278, "J": 500, "K": 667, "L": 556, "M": 833, "N": 722, "O": 778,
    "P": 667, "Q": 778, "R": 722, "S": 667, "T": 611, "U": 722, "V": 667, "W": 944,
    "X": 667, "Y": 667, "Z": 611, "[": 278, "\\": 278, "]": 278, "^": 469, "_": 556,
    "`": 333, "a": 556, "b": 556, "c": 500, "d": 556, "e": 556, "f": 278, "g": 556,
    "h": 556, "i": 222, "j": 222, "k": 500, "l": 222, "m": 833, "n": 556, "o": 556,
    "p": 556, "q": 556, "r": 333, "s": 500, "t": 278, "u": 556, "v": 500, "w": 722,
    "x": 500, "y": 500, "z": 500, "{": 334, "|": 260, "}": 334, "~": 584,
    "°": 400, "±": 584, "·": 278, "•": 350, "×": 584, "–": 556, "—": 1000, "−": 584,
    "α": 580, "β": 580, "γ": 520, "δ": 556, "Δ": 612, "η": 560, "λ": 556, "μ": 576,
    "ν": 520, "π": 556, "σ": 560, "τ": 450, "φ": 600, "ω": 740, "‡": 556, "†": 556,
}


from functools import lru_cache


@lru_cache(maxsize=2048)
def _measure_ttf_width_100(txt: str, font_family: str, bold: bool, italic: bool) -> Optional[float]:
    """Measure exact advance width at 100pt using real system TrueType font via Pillow."""
    try:
        from .png_renderer import _load_pil_font

        font = _load_pil_font(100, bold=bold, italic=italic, font_family=font_family)
        if hasattr(font, "getlength"):
            return float(font.getlength(txt))
    except Exception:
        pass
    return None


def _estimate_text_width(
    txt: str,
    sz: float,
    bold: bool = False,
    italic: bool = False,
    font_family: str = "Arial",
    *,
    use_ttf: bool = True,
) -> float:
    """Accurate width in points: real TTF advance when available, exact Helvetica AFM fallback."""
    if not txt:
        return 0.0
    if use_ttf:
        w100 = _measure_ttf_width_100(txt, font_family or "Arial", bool(bold), bool(italic))
        if w100 is not None and w100 > 0.0:
            return w100 * (float(sz) / 100.0)
    total = 0.0
    b_mul = 1.05 if bold else 1.0
    for ch in txt:
        o = ord(ch)
        if (0x3000 <= o <= 0x9FFF) or (0xF900 <= o <= 0xFAFF) or (0xFF00 <= o <= 0xFFEF):
            total += 1.0 * sz
        else:
            w1000 = _HELV_CHAR_WIDTHS.get(ch, 556)
            total += (w1000 / 1000.0) * sz * b_mul
    return total


def _has_cjk_chars(txt: str) -> bool:
    for ch in txt:
        o = ord(ch)
        if (0x3000 <= o <= 0x9FFF) or (0xF900 <= o <= 0xFAFF) or (0xFF00 <= o <= 0xFFEF):
            return True
    return False


def _resolve_svg_font_family(txt: str, font_family: str, *, is_symbol: bool = False) -> str:
    """Return a single concrete font family name (QtSvg breaks on CSS comma fallback lists and falls back to narrow UI fonts)."""
    if is_symbol:
        return "Arial"
    fam = (font_family or "Arial").split(",")[0].strip() or "Arial"
    if _has_cjk_chars(txt):
        low = fam.lower()
        if not any(k in low for k in ("yahei", "simhei", "simsun", "song", "hei", "kai", "noto", "pingfang", "source han", "dengxian")):
            return "Microsoft YaHei"
    return fam


def _estimate_run_width(run: VTextRun, *, use_ttf: bool = True) -> float:
    txt, scale, eff_bold, _ = resolve_vtext_run_style(run)
    sz = run.size * scale
    ffam = _resolve_svg_font_family(txt, run.font_family or "Arial", is_symbol=bool(run.is_symbol))
    return _estimate_text_width(txt, sz, bold=eff_bold, italic=bool(run.italic), font_family=ffam, use_ttf=use_ttf)


def _estimate_line_width(runs: Tuple[VTextRun, ...], *, use_ttf: bool = True) -> float:
    widths = [_estimate_run_width(r, use_ttf=use_ttf) for r in runs]
    total_w, _, _ = layout_vtext_line_positions(runs, widths)
    return total_w


def render_svg_text(
    vdoc: VectorDoc,
    *,
    transparent_bg: bool = False,
    offset: Tuple[float, float] = (0.0, 0.0),
    canvas_size: Optional[Tuple[float, float]] = None,
) -> str:
    """Serialize a VectorDoc to a clean standalone SVG document string."""
    out_w = float(canvas_size[0]) if canvas_size is not None else float(vdoc.width)
    out_h = float(canvas_size[1]) if canvas_size is not None else float(vdoc.height)
    ox, oy = float(offset[0]), float(offset[1])
    parts: List[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" '
            f'width="{out_w:.2f}" height="{out_h:.2f}" '
            f'viewBox="0 0 {out_w:.2f} {out_h:.2f}">'
        ),
        "<defs>",
        '  <filter id="chemsmith-shadow" x="-5%" y="-5%" width="115%" height="115%">',
        '    <feDropShadow dx="2.0" dy="2.0" stdDeviation="2.2" flood-color="#94A3B8" flood-opacity="0.35"/>',
        "  </filter>",
        "</defs>",
    ]
    if not transparent_bg:
        parts.append(f'<rect x="0" y="0" width="{out_w:.2f}" height="{out_h:.2f}" fill="{escape(vdoc.bg)}"/>')
    if abs(ox) > 1e-4 or abs(oy) > 1e-4:
        parts.append(f'<g transform="translate({ox:.3f},{oy:.3f})">')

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
            sop_r = _fmt_stroke_op_attr(getattr(item, "stroke_opacity", 1.0)) if item.stroke else ""
            dash_a = _fmt_dash_attr(item.dash)
            rx_a = f' rx="{item.rx:.2f}" ry="{item.ry:.2f}"' if item.rx > 0 or item.ry > 0 else ""
            flt_a = ' filter="url(#chemsmith-shadow)"' if item.shadow else ""
            parts.append(
                f'<rect x="{item.x1:.2f}" y="{item.y1:.2f}" '
                f'width="{max(0.1, item.x2 - item.x1):.2f}" height="{max(0.1, item.y2 - item.y1):.2f}" '
                f'fill="{fill_s}"{op_r} stroke="{stroke_s}" stroke-width="{sw}"{sop_r}{rx_a}{dash_a}{flt_a}/>'
            )

        elif isinstance(item, VOval):
            fill_s = escape(item.fill) if item.fill else "none"
            op_o = ""
            if item.gradient_sphere and item.fill:
                grad_count += 1
                gid = f"sphere-grad-{grad_count}"
                # Luminous, glossy 3D glass bead (broad bright highlight -> vivid body -> crisp shaded rim)
                hx_f = str(item.fill).strip().lstrip("#")
                if len(hx_f) == 6:
                    try:
                        r_c, g_c, b_c = int(hx_f[0:2], 16), int(hx_f[2:4], 16), int(hx_f[4:6], 16)
                        luma = 0.299 * r_c + 0.587 * g_c + 0.114 * b_c
                        rim_k = 0.88 if luma > 165 else 0.80
                        mid_hex = f"#{min(255, int(r_c + (255 - r_c) * 0.54)):02X}{min(255, int(g_c + (255 - g_c) * 0.54)):02X}{min(255, int(b_c + (255 - b_c) * 0.54)):02X}"
                        dark_hex = f"#{max(0, int(r_c * rim_k)):02X}{max(0, int(g_c * rim_k)):02X}{max(0, int(b_c * rim_k)):02X}"
                    except ValueError:
                        mid_hex, dark_hex = item.fill, item.fill
                else:
                    mid_hex, dark_hex = item.fill, item.fill
                parts.append(
                    f'<radialGradient id="{gid}" cx="48%" cy="46%" r="55%" fx="40%" fy="37%">'
                    f'<stop offset="0%" stop-color="#FFFFFF" stop-opacity="0.98"/>'
                    f'<stop offset="38%" stop-color="{escape(mid_hex)}" stop-opacity="0.96"/>'
                    f'<stop offset="82%" stop-color="{escape(item.fill)}" stop-opacity="1"/>'
                    f'<stop offset="100%" stop-color="{escape(dark_hex)}" stop-opacity="1"/>'
                    f"</radialGradient>"
                )
                fill_s = f"url(#{gid})"
            elif item.fill and float(getattr(item, "fill_opacity", 1.0)) < 0.999:
                op_o = f' fill-opacity="{item.fill_opacity:.3f}"'
            stroke_s = escape(item.stroke) if item.stroke else "none"
            sw = f"{item.stroke_width:.2f}" if item.stroke else "0"
            sop_o = _fmt_stroke_op_attr(getattr(item, "stroke_opacity", 1.0)) if item.stroke else ""
            dash_a = _fmt_dash_attr(item.dash)
            parts.append(
                f'<ellipse cx="{item.cx:.2f}" cy="{item.cy:.2f}" rx="{item.rx:.2f}" ry="{item.ry:.2f}" '
                f'fill="{fill_s}"{op_o} stroke="{stroke_s}" stroke-width="{sw}"{sop_o}{dash_a}/>'
            )

        elif isinstance(item, VLine):
            dash_a = _fmt_dash_attr(item.dash)
            sop_l = _fmt_stroke_op_attr(getattr(item, "stroke_opacity", 1.0))
            parts.append(
                f'<line x1="{item.x1:.2f}" y1="{item.y1:.2f}" x2="{item.x2:.2f}" y2="{item.y2:.2f}" '
                f'stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}" stroke-linecap="{escape(item.cap)}"{sop_l}{dash_a}/>'
            )

        elif isinstance(item, VPolygon):
            pts_s = " ".join(f"{px:.2f},{py:.2f}" for px, py in item.points)
            fill_s = escape(item.fill) if item.fill else "none"
            op_p = f' fill-opacity="{item.fill_opacity:.3f}"' if (item.fill and float(getattr(item, "fill_opacity", 1.0)) < 0.999) else ""
            stroke_s = escape(item.stroke) if item.stroke else "none"
            sw = f"{item.stroke_width:.2f}" if item.stroke else "0"
            sop_p = _fmt_stroke_op_attr(getattr(item, "stroke_opacity", 1.0)) if item.stroke else ""
            dash_p = _fmt_dash_attr(getattr(item, "dash", None))
            tag = "polygon" if item.closed else "polyline"
            parts.append(f'<{tag} points="{pts_s}" fill="{fill_s}"{op_p} stroke="{stroke_s}" stroke-width="{sw}"{sop_p}{dash_p} stroke-linejoin="round"/>')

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
                dash_a = _fmt_dash_attr(item.dash)
                sop_a = _fmt_stroke_op_attr(getattr(item, "stroke_opacity", 1.0))
                fop_a = f' fill-opacity="{float(getattr(item, "stroke_opacity", 1.0)):.3f}"' if float(getattr(item, "stroke_opacity", 1.0)) < 0.999 else ""
                hcr_a = float(getattr(item, "head_center_ratio", 0.72))
                ast_l = (item.arrow_style or "").lower()
                if ast_l == "angle" or ast_l == "hollow":
                    sep = (0.5 * float(item.shaft_spacing)) if float(getattr(item, "shaft_spacing", 0.0)) > 0.5 else (2.4 if ast_l == "angle" else 3.0)
                    head_back = item.head_size * 0.95
                    if ast_l == "angle":
                        wing_back = head_back + 2.5
                        wing_half = sep + 4.0
                        hit_back = wing_back * (sep / max(0.1, wing_half))
                        ex = item.x2 - ux * hit_back
                        ey = item.y2 - uy * hit_back
                        parts.append(f'<line x1="{item.x1 + nx * sep:.2f}" y1="{item.y1 + ny * sep:.2f}" x2="{ex + nx * sep:.2f}" y2="{ey + ny * sep:.2f}" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}"{sop_a}/>')
                        parts.append(f'<line x1="{item.x1 - nx * sep:.2f}" y1="{item.y1 - ny * sep:.2f}" x2="{ex - nx * sep:.2f}" y2="{ey - ny * sep:.2f}" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}"{sop_a}/>')
                        tip_p = (item.x2, item.y2)
                        w1 = (item.x2 - ux * wing_back + nx * wing_half, item.y2 - uy * wing_back + ny * wing_half)
                        w2 = (item.x2 - ux * wing_back - nx * wing_half, item.y2 - uy * wing_back - ny * wing_half)
                        parts.append(f'<polyline points="{w1[0]:.2f},{w1[1]:.2f} {tip_p[0]:.2f},{tip_p[1]:.2f} {w2[0]:.2f},{w2[1]:.2f}" fill="none" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}" stroke-linecap="round"{sop_a}/>')
                    else:
                        ex = item.x2 - ux * head_back * 0.55
                        ey = item.y2 - uy * head_back * 0.55
                        parts.append(f'<line x1="{item.x1 + nx * sep:.2f}" y1="{item.y1 + ny * sep:.2f}" x2="{ex + nx * sep:.2f}" y2="{ey + ny * sep:.2f}" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}"{sop_a}/>')
                        parts.append(f'<line x1="{item.x1 - nx * sep:.2f}" y1="{item.y1 - ny * sep:.2f}" x2="{ex - nx * sep:.2f}" y2="{ey - ny * sep:.2f}" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}"{sop_a}/>')
                        parts.append(f'<line x1="{item.x1 + nx * sep:.2f}" y1="{item.y1 + ny * sep:.2f}" x2="{item.x1 - nx * sep:.2f}" y2="{item.y1 - ny * sep:.2f}" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}"{sop_a}/>')
                        tip_p = (item.x2, item.y2)
                        w1 = (ex + nx * (sep + 4.0), ey + ny * (sep + 4.0))
                        w2 = (ex - nx * (sep + 4.0), ey - ny * (sep + 4.0))
                        parts.append(f'<polyline points="{ex + nx * sep:.2f},{ey + ny * sep:.2f} {w1[0]:.2f},{w1[1]:.2f} {tip_p[0]:.2f},{tip_p[1]:.2f} {w2[0]:.2f},{w2[1]:.2f} {ex - nx * sep:.2f},{ey - ny * sep:.2f}" fill="none" stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}" stroke-linejoin="round"{sop_a}/>')
                else:
                    has_tail = (item.tail_style or "").strip().lower() not in ("", "none", "unspecified")
                    has_head = (item.head_style or "").strip().lower() not in ("", "none", "unspecified")
                    trim_f = min(0.85, max(0.32, hcr_a * 0.90))
                    s_x1 = item.x1 + (ux * item.head_size * trim_f if has_tail else 0.0)
                    s_y1 = item.y1 + (uy * item.head_size * trim_f if has_tail else 0.0)
                    s_x2 = item.x2 - (ux * item.head_size * trim_f if has_head else 0.0)
                    s_y2 = item.y2 - (uy * item.head_size * trim_f if has_head else 0.0)
                    parts.append(
                        f'<line x1="{s_x1:.2f}" y1="{s_y1:.2f}" x2="{s_x2:.2f}" y2="{s_y2:.2f}" '
                        f'stroke="{escape(item.stroke)}" stroke-width="{item.width:.2f}" stroke-linecap="round"{sop_a}{dash_a}/>'
                    )
                    for poly in _arrow_head_polygons(item.x1, item.y1, item.x2, item.y2, item.head_style, item.head_size, item.head_width, hcr_a):
                        pts_p = " ".join(f"{px:.2f},{py:.2f}" for px, py in poly)
                        parts.append(f'<polygon points="{pts_p}" fill="{escape(item.stroke)}"{fop_a}/>')
                    for poly in _arrow_head_polygons(item.x2, item.y2, item.x1, item.y1, item.tail_style, item.head_size, item.head_width, hcr_a):
                        pts_p = " ".join(f"{px:.2f},{py:.2f}" for px, py in poly)
                        parts.append(f'<polygon points="{pts_p}" fill="{escape(item.stroke)}"{fop_a}/>')

        elif isinstance(item, VArc):
            arc_geom = compute_circular_arc_draw(item)
            dash_a = _fmt_dash_attr(item.dash)
            sop_arc = _fmt_stroke_op_attr(getattr(item, "stroke_opacity", 1.0))
            fop_arc = f' fill-opacity="{float(getattr(item, "stroke_opacity", 1.0)):.3f}"' if float(getattr(item, "stroke_opacity", 1.0)) < 0.999 else ""
            hcr_arc = float(getattr(item, "head_center_ratio", 0.72))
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
                    f'stroke-width="{item.width:.2f}" stroke-linecap="{lcap}"{sop_arc}{dash_a}/>'
                )
                if item.head_style:
                    p_prev = arc_geom["tan_prev"]
                    p_end = arc_geom["head_pt"]
                    for poly in _arrow_head_polygons(p_prev[0], p_prev[1], p_end[0], p_end[1], item.head_style, item.head_size, item.head_width, hcr_arc):
                        pts_p = " ".join(f"{px:.2f},{py:.2f}" for px, py in poly)
                        parts.append(f'<polygon points="{pts_p}" fill="{escape(item.stroke)}"{fop_arc}/>')
            elif len(item.points) >= 2:
                draw_pts = list(item.points)
                svg_tan_prev = item.points[-2]
                svg_head_pt = item.points[-1]
                if item.head_style:
                    cum_s = [0.0]
                    for ci in range(1, len(item.points)):
                        cum_s.append(cum_s[-1] + math.hypot(item.points[ci][0] - item.points[ci - 1][0], item.points[ci][1] - item.points[ci - 1][1]))
                    tot_s = cum_s[-1]
                    if tot_s > 1e-4:
                        def _svg_pt_at(sv: float) -> Tuple[float, float]:
                            sv_c = max(0.0, min(tot_s, sv))
                            lo_s, hi_s = 0, len(cum_s) - 1
                            while lo_s + 1 < hi_s:
                                md_s = (lo_s + hi_s) // 2
                                if cum_s[md_s] <= sv_c:
                                    lo_s = md_s
                                else:
                                    hi_s = md_s
                            ds_s = max(1e-6, cum_s[hi_s] - cum_s[lo_s])
                            fr_s = (sv_c - cum_s[lo_s]) / ds_s
                            return (
                                item.points[lo_s][0] + fr_s * (item.points[hi_s][0] - item.points[lo_s][0]),
                                item.points[lo_s][1] + fr_s * (item.points[hi_s][1] - item.points[lo_s][1]),
                            )
                        trim_t = min(0.75 * tot_s, min(0.92, max(0.35, hcr_arc * 0.92)) * float(item.head_size))
                        cut_s = tot_s - trim_t
                        draw_pts = [p for p, cs in zip(item.points, cum_s) if cs < cut_s - 1e-4]
                        draw_pts.append(_svg_pt_at(cut_s))
                        if len(draw_pts) < 2:
                            draw_pts = [item.points[0], draw_pts[-1]]
                        svg_tan_prev = _svg_pt_at(max(0.0, tot_s - min(0.65 * tot_s, max(1.5, 0.72 * float(item.head_size)))))
                pts_a = " ".join(f"{px:.2f},{py:.2f}" for px, py in draw_pts)
                lcap_p = "butt" if item.head_style else "round"
                parts.append(
                    f'<polyline points="{pts_a}" fill="none" stroke="{escape(item.stroke)}" '
                    f'stroke-width="{item.width:.2f}" stroke-linecap="{lcap_p}" stroke-linejoin="round"{sop_arc}{dash_a}/>'
                )
                if item.head_style:
                    for poly in _arrow_head_polygons(svg_tan_prev[0], svg_tan_prev[1], svg_head_pt[0], svg_head_pt[1], item.head_style, item.head_size, item.head_width, hcr_arc):
                        pts_p = " ".join(f"{px:.2f},{py:.2f}" for px, py in poly)
                        parts.append(f'<polygon points="{pts_p}" fill="{escape(item.stroke)}"{fop_arc}/>')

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
            rot_deg = float(getattr(item, "rotation", 0.0) or 0.0)
            op_t = float(getattr(item, "opacity", 1.0) or 1.0)
            wrap_g = (abs(rot_deg % 360.0) > 1e-3) or (op_t < 0.999)
            if wrap_g:
                g_attrs = []
                if abs(rot_deg % 360.0) > 1e-3:
                    g_attrs.append(f'transform="rotate({rot_deg:.2f},{item.x:.2f},{item.y:.2f})"')
                if op_t < 0.999:
                    g_attrs.append(f'opacity="{op_t:.3f}"')
                parts.append(f'<g {" ".join(g_attrs)}>')
            h_stroke = getattr(item, "halo_stroke", None)
            if (item.halo_fill or h_stroke) and item.lines:
                max_w = max((_estimate_line_width(ln) for ln in item.lines), default=0.0)
                if max_w > 0.5:
                    pad_h = item.halo_pad
                    hx0 = item.x if anchor == "start" else (item.x - 0.5 * max_w if anchor == "middle" else item.x - max_w)
                    hy0 = item.y - 0.78 * max_sz
                    tot_h = max_sz * 0.96 + max(0, len(item.lines) - 1) * line_step
                    hs_attr = f' stroke="{escape(h_stroke)}" stroke-width="0.85"' if h_stroke else ""
                    hf_attr = escape(item.halo_fill) if item.halo_fill else "none"
                    parts.append(
                        f'<rect x="{hx0 - pad_h:.2f}" y="{hy0 - pad_h:.2f}" '
                        f'width="{max_w + 2 * pad_h:.2f}" height="{tot_h + 2 * pad_h:.2f}" '
                        f'rx="2.5" ry="2.5" fill="{hf_attr}"{hs_attr}/>'
                    )
            for l_idx, ln in enumerate(item.lines):
                if not ln:
                    continue
                ly = item.y + l_idx * line_step
                has_script = any(r.script in ("sub", "super") for r in ln)
                if has_script:
                    # Emit positioned <text> siblings inside a <g> so sub/superscript vertical
                    # offsets & ChemDraw stacked sub+ionic-charge alignment render identically
                    # across Chrome, Inkscape, Illustrator, AND QtSvg.
                    run_widths = [_estimate_run_width(r) for r in ln]
                    line_w, run_xs, run_stacked = layout_vtext_line_positions(ln, run_widths)
                    if anchor == "middle":
                        x_line0 = item.x - 0.5 * line_w
                    elif anchor == "end":
                        x_line0 = item.x - line_w
                    else:
                        x_line0 = item.x
                    seg_parts: List[str] = []
                    for r, rx_off, is_stacked in zip(ln, run_xs, run_stacked):
                        txt, r_scale, eff_bold, is_chg = resolve_vtext_run_style(r)
                        sz = r.size * r_scale
                        ffam = _resolve_svg_font_family(txt, r.font_family or "Arial", is_symbol=bool(r.is_symbol))
                        wt = ' font-weight="bold"' if eff_bold else ""
                        st_f = ' font-style="italic"' if r.italic else ""
                        ul_f = ' text-decoration="underline"' if getattr(r, "underline", False) else ""
                        if r.script == "sub":
                            target_dy = 0.24 * r.size
                        elif r.script == "super":
                            target_dy = ((-0.46 if is_stacked else -0.40) if is_chg else -0.34) * r.size
                        else:
                            target_dy = 0.0
                        seg_parts.append(
                            f'<text x="{x_line0 + rx_off:.2f}" y="{ly + target_dy:.2f}" text-anchor="start" '
                            f'xml:space="preserve" font-family="{escape(ffam)}" font-size="{sz:.2f}" fill="{escape(r.color)}"{wt}{st_f}{ul_f}>{escape(txt)}</text>'
                        )
                    parts.append(f'<g class="chem-rich-line">{"".join(seg_parts)}</g>')
                else:
                    tspans: List[str] = []
                    for r in ln:
                        txt = symbol_ascii_to_unicode(r.text) if r.is_symbol else r.text
                        sz = r.size
                        ffam = _resolve_svg_font_family(txt, r.font_family or "Arial", is_symbol=bool(r.is_symbol))
                        wt = ' font-weight="bold"' if r.bold else ""
                        st_f = ' font-style="italic"' if r.italic else ""
                        ul_f = ' text-decoration="underline"' if getattr(r, "underline", False) else ""
                        tspans.append(
                            f'<tspan font-family="{escape(ffam)}" font-size="{sz:.2f}" fill="{escape(r.color)}"{wt}{st_f}{ul_f}>{escape(txt)}</tspan>'
                        )
                    parts.append(f'<text x="{item.x:.2f}" y="{ly:.2f}" text-anchor="{anchor}" xml:space="preserve">{"".join(tspans)}</text>')
            if wrap_g:
                parts.append("</g>")

    if abs(ox) > 1e-4 or abs(oy) > 1e-4:
        parts.append("</g>")
    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def render_svg(vdoc: VectorDoc, out_svg: Union[str, Path]) -> Path:
    """Write a VectorDoc to disk as an SVG file."""
    out = Path(out_svg)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(render_svg_text(vdoc), encoding="utf-8")
    return out
