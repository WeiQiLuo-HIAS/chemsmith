"""100% clean-room Pillow PNG renderer over VectorDoc with 2x supersampling anti-aliasing."""

from __future__ import annotations

import math
import os
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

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
    layout_vtext_line_positions,
    resolve_vtext_run_style,
)
from ..core.rich_text import symbol_ascii_to_unicode


def _hex_to_rgba(hx: Optional[str], alpha: int = 255) -> Tuple[int, int, int, int]:
    if not hx:
        return (0, 0, 0, alpha)
    s = hx.lstrip("#")
    if len(s) == 3:
        s = "".join(c * 2 for c in s)
    if len(s) != 6:
        return (0, 0, 0, alpha)
    return (int(s[0:2], 16), int(s[2:4], 16), int(s[4:6], 16), alpha)


_NAMED_FONT_CANDIDATES: Dict[str, Tuple[List[str], List[str], List[str], List[str]]] = {
    # key: (regular, bold, italic, bold_italic)
    "arial": (
        ["arial.ttf", "LiberationSans-Regular.ttf", "DejaVuSans.ttf", "segoeui.ttf"],
        ["arialbd.ttf", "LiberationSans-Bold.ttf", "DejaVuSans-Bold.ttf", "segoeuib.ttf"],
        ["ariali.ttf", "LiberationSans-Italic.ttf", "DejaVuSans-Oblique.ttf"],
        ["arialbi.ttf", "LiberationSans-BoldItalic.ttf", "DejaVuSans-BoldOblique.ttf"],
    ),
    "helvetica": (
        ["Helvetica.ttc", "arial.ttf", "LiberationSans-Regular.ttf", "DejaVuSans.ttf"],
        ["Helvetica-Bold.ttf", "arialbd.ttf", "LiberationSans-Bold.ttf", "DejaVuSans-Bold.ttf"],
        ["Helvetica-Oblique.ttf", "ariali.ttf", "LiberationSans-Italic.ttf"],
        ["Helvetica-BoldOblique.ttf", "arialbi.ttf", "LiberationSans-BoldItalic.ttf"],
    ),
    "times new roman": (
        ["times.ttf", "Times.ttc", "LiberationSerif-Regular.ttf", "DejaVuSerif.ttf"],
        ["timesbd.ttf", "LiberationSerif-Bold.ttf", "DejaVuSerif-Bold.ttf"],
        ["timesi.ttf", "LiberationSerif-Italic.ttf", "DejaVuSerif-Italic.ttf"],
        ["timesbi.ttf", "LiberationSerif-BoldItalic.ttf", "DejaVuSerif-BoldItalic.ttf"],
    ),
    "cambria": (
        ["cambria.ttc", "times.ttf", "DejaVuSerif.ttf"],
        ["cambriab.ttf", "cambria.ttc", "timesbd.ttf"],
        ["cambriai.ttf", "cambria.ttc", "timesi.ttf"],
        ["cambriaz.ttf", "cambria.ttc", "timesbi.ttf"],
    ),
    "calibri": (
        ["calibri.ttf", "arial.ttf", "DejaVuSans.ttf"],
        ["calibrib.ttf", "arialbd.ttf", "DejaVuSans-Bold.ttf"],
        ["calibrii.ttf", "ariali.ttf", "DejaVuSans-Oblique.ttf"],
        ["calibriz.ttf", "arialbi.ttf", "DejaVuSans-BoldOblique.ttf"],
    ),
    "segoe ui": (
        ["segoeui.ttf", "arial.ttf", "DejaVuSans.ttf"],
        ["segoeuib.ttf", "arialbd.ttf", "DejaVuSans-Bold.ttf"],
        ["segoeuii.ttf", "ariali.ttf"],
        ["segoeuiz.ttf", "arialbi.ttf"],
    ),
    "consolas": (
        ["consola.ttf", "cour.ttf", "DejaVuSansMono.ttf"],
        ["consolab.ttf", "courbd.ttf", "DejaVuSansMono-Bold.ttf"],
        ["consolai.ttf", "couri.ttf", "DejaVuSansMono-Oblique.ttf"],
        ["consolaz.ttf", "courbi.ttf", "DejaVuSansMono-BoldOblique.ttf"],
    ),
    "courier new": (
        ["cour.ttf", "LiberationMono-Regular.ttf", "DejaVuSansMono.ttf"],
        ["courbd.ttf", "LiberationMono-Bold.ttf", "DejaVuSansMono-Bold.ttf"],
        ["couri.ttf", "LiberationMono-Italic.ttf"],
        ["courbi.ttf", "LiberationMono-BoldItalic.ttf"],
    ),
    "microsoft yahei": (
        ["msyh.ttc", "simhei.ttf", "PingFang.ttc", "NotoSansCJK-Regular.ttc", "NotoSansSC-Regular.otf", "wqy-zenhei.ttc"],
        ["msyhbd.ttc", "msyh.ttc", "simhei.ttf", "PingFang.ttc", "NotoSansCJK-Bold.ttc", "NotoSansSC-Regular.otf", "wqy-zenhei.ttc"],
        ["msyh.ttc", "simhei.ttf", "NotoSansCJK-Regular.ttc", "wqy-zenhei.ttc"],
        ["msyhbd.ttc", "msyh.ttc", "simhei.ttf", "NotoSansCJK-Bold.ttc", "wqy-zenhei.ttc"],
    ),
    "simhei": (
        ["simhei.ttf", "msyh.ttc", "NotoSansCJK-Regular.ttc", "wqy-zenhei.ttc"],
        ["simhei.ttf", "msyhbd.ttc", "NotoSansCJK-Bold.ttc", "wqy-zenhei.ttc"],
        ["simhei.ttf", "msyh.ttc", "NotoSansCJK-Regular.ttc"],
        ["simhei.ttf", "msyhbd.ttc", "NotoSansCJK-Bold.ttc"],
    ),
    "simsun": (
        ["simsun.ttc", "simsunb.ttf", "Songti.ttc", "NotoSerifCJK-Regular.ttc", "msyh.ttc"],
        ["simsun.ttc", "simhei.ttf", "NotoSerifCJK-Bold.ttc", "msyhbd.ttc"],
        ["simsun.ttc", "Songti.ttc", "msyh.ttc"],
        ["simsun.ttc", "simhei.ttf", "msyhbd.ttc"],
    ),
    "kaiti": (
        ["simkai.ttf", "Kaiti.ttc", "simsun.ttc", "msyh.ttc"],
        ["simkai.ttf", "Kaiti.ttc", "msyhbd.ttc"],
        ["simkai.ttf", "Kaiti.ttc", "msyh.ttc"],
        ["simkai.ttf", "Kaiti.ttc", "msyhbd.ttc"],
    ),
    "fangsong": (
        ["simfang.ttf", "STFangsong.ttf", "simsun.ttc", "msyh.ttc"],
        ["simfang.ttf", "simsun.ttc", "msyhbd.ttc"],
        ["simfang.ttf", "simsun.ttc", "msyh.ttc"],
        ["simfang.ttf", "simsun.ttc", "msyhbd.ttc"],
    ),
    "noto sans sc": (
        ["NotoSansSC-Regular.otf", "NotoSansCJK-Regular.ttc", "msyh.ttc", "wqy-zenhei.ttc"],
        ["NotoSansSC-Bold.otf", "NotoSansCJK-Bold.ttc", "msyhbd.ttc", "wqy-zenhei.ttc"],
        ["NotoSansSC-Regular.otf", "NotoSansCJK-Regular.ttc", "msyh.ttc"],
        ["NotoSansSC-Bold.otf", "NotoSansCJK-Bold.ttc", "msyhbd.ttc"],
    ),
    "pingfang sc": (
        ["PingFang.ttc", "msyh.ttc", "NotoSansCJK-Regular.ttc", "wqy-zenhei.ttc"],
        ["PingFang.ttc", "msyhbd.ttc", "NotoSansCJK-Bold.ttc", "wqy-zenhei.ttc"],
        ["PingFang.ttc", "msyh.ttc", "NotoSansCJK-Regular.ttc"],
        ["PingFang.ttc", "msyhbd.ttc", "NotoSansCJK-Bold.ttc"],
    ),
}

_CJK_FAMILY_KEYS = frozenset({
    "microsoft yahei", "simhei", "simsun", "kaiti", "fangsong",
    "noto sans sc", "noto sans cjk sc", "pingfang sc",
})


def _font_search_dirs() -> List[Path]:
    win_fonts = Path(os.environ.get("WINDIR", r"C:\Windows")) / "Fonts"
    return [
        win_fonts,
        Path("/usr/share/fonts/opentype/noto"),
        Path("/usr/share/fonts/truetype/noto"),
        Path("/usr/share/fonts/truetype/wqy"),
        Path("/usr/share/fonts/truetype/dejavu"),
        Path("/usr/share/fonts/truetype/liberation"),
        Path("/usr/share/fonts"),
        Path("/System/Library/Fonts"),
        Path("/System/Library/Fonts/Supplemental"),
        Path("/Library/Fonts"),
    ]


def _is_cjk_family(font_family: Optional[str]) -> bool:
    s = str(font_family or "").strip().lower()
    if not s:
        return False
    if s in _CJK_FAMILY_KEYS:
        return True
    return any(k in s for k in ("yahei", "msyh", "simhei", "simsun", "kaiti", "fangsong", "pingfang", "noto sans sc", "cjk", "wqy", "黑体", "宋体", "雅黑", "楷体", "仿宋"))


def _find_font_file(bold: bool = False, italic: bool = False, font_family: str = "Arial") -> Optional[str]:
    search_dirs = _font_search_dirs()
    key = str(font_family or "Arial").strip().lower()
    slot = 3 if (bold and italic) else (1 if bold else (2 if italic else 0))

    # Direct file path support if caller passed an explicit .ttf/.otf/.ttc path
    if key.endswith((".ttf", ".otf", ".ttc")) and Path(font_family).is_file():
        return str(font_family)

    cand = _NAMED_FONT_CANDIDATES.get(key)
    if cand is None:
        if _is_cjk_family(key):
            cand = _NAMED_FONT_CANDIDATES["microsoft yahei"]
        else:
            cand = _NAMED_FONT_CANDIDATES["arial"]
    names = cand[slot]
    for nm in names:
        for d in search_dirs:
            p = d / nm
            if p.is_file():
                return str(p)
    # Fallback to Arial / DejaVu if named family missing on this OS
    if cand is not _NAMED_FONT_CANDIDATES["arial"]:
        for nm in _NAMED_FONT_CANDIDATES["arial"][slot]:
            for d in search_dirs:
                p = d / nm
                if p.is_file():
                    return str(p)
    return None


@lru_cache(maxsize=128)
def _load_pil_font(px_size: int, bold: bool, italic: bool, font_family: str = "Arial"):
    from PIL import ImageFont

    path = _find_font_file(bold=bold, italic=italic, font_family=font_family)
    if path:
        try:
            return ImageFont.truetype(path, max(8, px_size))
        except Exception:
            pass
    return ImageFont.load_default()


def _find_fallback_font(script_kind: str, bold: bool = False, preferred_cjk: str = "Microsoft YaHei") -> Optional[str]:
    if script_kind == "cjk":
        return _find_font_file(bold=bold, italic=False, font_family=preferred_cjk)
    names = ["seguisym.ttf", "cambria.ttc", "DejaVuSans.ttf", "ArialUnicode.ttf", "msyh.ttc"]
    for nm in names:
        for d in _font_search_dirs():
            p = d / nm
            if p.is_file():
                return str(p)
    return None


@lru_cache(maxsize=128)
def _load_fallback_font(script_kind: str, px_size: int, bold: bool, preferred_cjk: str = "Microsoft YaHei"):
    from PIL import ImageFont

    path = _find_fallback_font(script_kind, bold=bold, preferred_cjk=preferred_cjk)
    if path:
        try:
            return ImageFont.truetype(path, max(8, px_size))
        except Exception:
            pass
    return _load_pil_font(px_size, bold=bold, italic=False, font_family="Arial")


def _char_script(ch: str) -> str:
    o = ord(ch)
    if (0x3000 <= o <= 0x9FFF) or (0xF900 <= o <= 0xFAFF) or (0xFF00 <= o <= 0xFFEF):
        return "cjk"
    # Keep U+2212 (mathematical minus) in the primary Latin/Sans family so Bold and metrics match '+' & letters cleanly
    if ch == "\u2212":
        return "latin"
    if (0x2190 <= o <= 0x22FF) or (0x25A0 <= o <= 0x25FF) or ch in ("•", "·", "‡", "†"):
        return "math"
    return "latin"


def _split_text_by_script(txt: str, *, unify_cjk: bool = False) -> List[Tuple[str, str]]:
    """Split text into font-compatible runs.

    When ``unify_cjk=True`` (the run uses a CJK font or the line is CJK-dominant),
    ASCII digits, Latin letters, and standard punctuation stay unified inside the CJK font
    to prevent weight/baseline jumps and awkward full-width parenthesis gaps, isolating only
    specialized math symbols that require a math fallback font.
    """
    if not txt:
        return []
    out: List[Tuple[str, str]] = []

    def eff_script(ch: str) -> str:
        k = _char_script(ch)
        if unify_cjk and k != "math":
            return "cjk"
        return k

    cur_k = eff_script(txt[0])
    buf = [txt[0]]
    for ch in txt[1:]:
        k = eff_script(ch)
        if k == cur_k:
            buf.append(ch)
        else:
            out.append(("".join(buf), cur_k))
            cur_k = k
            buf = [ch]
    out.append(("".join(buf), cur_k))
    return out


def _arrow_head_polygons(
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    head_style: str,
    head_size: float,
    head_width: float,
    head_center_ratio: float = 0.72,
) -> List[List[Tuple[float, float]]]:
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy)
    if L < 1e-4:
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
        return [[(x2, y2), (notch_x, notch_y), (bx + nx * head_width, by + ny * head_width)]]
    if st == "halfright":
        return [[(x2, y2), (notch_x, notch_y), (bx - nx * head_width, by - ny * head_width)]]
    return [[(x2, y2), (bx + nx * head_width, by + ny * head_width), (notch_x, notch_y), (bx - nx * head_width, by - ny * head_width)]]


def _draw_dashed_line(draw, p1, p2, fill, width: int, dash_on: float, dash_off: float, pattern: Optional[Tuple[float, ...]] = None):
    x1, y1 = p1
    x2, y2 = p2
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy)
    if L < 1e-4:
        return
    ux, uy = dx / L, dy / L
    pat = [max(0.8, float(v)) for v in (pattern if (pattern and len(pattern) >= 2) else (dash_on, dash_off))]
    pos = 0.0
    idx = 0
    while pos < L:
        seg = pat[idx % len(pat)]
        end = min(L, pos + seg)
        if idx % 2 == 0:
            draw.line([(x1 + ux * pos, y1 + uy * pos), (x1 + ux * end, y1 + uy * end)], fill=fill, width=width)
        pos += seg
        idx += 1


def _trim_polyline_for_head(
    pts: Sequence[Tuple[float, float]],
    trim_dist: float,
    lookback_dist: float,
) -> Tuple[List[Tuple[float, float]], Tuple[float, float], Tuple[float, float]]:
    """Trim a polyline cleanly back along cumulative arc-length by `trim_dist` and return
    `(trimmed_pts, stable_tan_prev, head_tip)` so sampled Bezier arrowheads never get blunted or tilted."""
    if len(pts) < 2:
        return list(pts), (0.0, 0.0), (pts[-1] if pts else (0.0, 0.0))
    cum = [0.0]
    for i in range(1, len(pts)):
        cum.append(cum[-1] + math.hypot(pts[i][0] - pts[i - 1][0], pts[i][1] - pts[i - 1][1]))
    total = cum[-1]
    if total < 1e-4:
        return list(pts), pts[0], pts[-1]

    def _pt_at_s(s_val: float) -> Tuple[float, float]:
        sv = max(0.0, min(total, s_val))
        lo, hi = 0, len(cum) - 1
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if cum[mid] <= sv:
                lo = mid
            else:
                hi = mid
        seg = max(1e-6, cum[hi] - cum[lo])
        f = (sv - cum[lo]) / seg
        return (pts[lo][0] + f * (pts[hi][0] - pts[lo][0]), pts[lo][1] + f * (pts[hi][1] - pts[lo][1]))

    eff_trim = min(max(0.0, trim_dist), 0.75 * total)
    cut_s = total - eff_trim
    trimmed: List[Tuple[float, float]] = [p for p, cs in zip(pts, cum) if cs < cut_s - 1e-4]
    trimmed.append(_pt_at_s(cut_s))
    if len(trimmed) < 2:
        trimmed = [pts[0], trimmed[-1]]
    lb_s = max(0.0, total - min(max(1.5, lookback_dist), 0.65 * total))
    tan_prev = _pt_at_s(lb_s)
    return trimmed, tan_prev, pts[-1]


def _draw_smooth_ribbon(
    draw,
    pts: Sequence[Tuple[float, float]],
    width_px: float,
    fill,
    *,
    cap_start: str = "round",
    cap_end: str = "round",
) -> None:
    """Rasterize a smooth polyline as an exact sub-pixel constant-width polygon ribbon.

    Avoids Pillow's `draw.line(..., width=sw)` integer-vertex truncation and width-lumping artifacts
    on fine catalytic-cycle arcs, Bezier splines, and wavy arrows.
    """
    if len(pts) < 2 or width_px <= 0.1:
        return
    # Deduplicate consecutive near-coincident points
    clean: List[Tuple[float, float]] = [pts[0]]
    for p in pts[1:]:
        if math.hypot(p[0] - clean[-1][0], p[1] - clean[-1][1]) > 0.15:
            clean.append(p)
    if len(clean) < 2:
        return
    hw = 0.5 * float(width_px)
    n = len(clean)
    left_side: List[Tuple[float, float]] = []
    right_side: List[Tuple[float, float]] = []
    for i in range(n):
        if i == 0:
            dx, dy = clean[1][0] - clean[0][0], clean[1][1] - clean[0][1]
        elif i == n - 1:
            dx, dy = clean[-1][0] - clean[-2][0], clean[-1][1] - clean[-2][1]
        else:
            d1x, d1y = clean[i][0] - clean[i - 1][0], clean[i][1] - clean[i - 1][1]
            l1 = max(1e-6, math.hypot(d1x, d1y))
            d2x, d2y = clean[i + 1][0] - clean[i][0], clean[i + 1][1] - clean[i][1]
            l2 = max(1e-6, math.hypot(d2x, d2y))
            dx, dy = (d1x / l1) + (d2x / l2), (d1y / l1) + (d2y / l2)
            if math.hypot(dx, dy) < 1e-4:
                dx, dy = d2x, d2y
        L = max(1e-6, math.hypot(dx, dy))
        nx, ny = -dy / L, dx / L
        px_i, py_i = clean[i]
        left_side.append((px_i + nx * hw, py_i + ny * hw))
        right_side.append((px_i - nx * hw, py_i - ny * hw))
    ribbon = left_side + list(reversed(right_side))
    draw.polygon(ribbon, fill=fill)
    if hw >= 1.2:
        if cap_start == "round":
            x0, y0 = clean[0]
            draw.ellipse([x0 - hw, y0 - hw, x0 + hw, y0 + hw], fill=fill)
        if cap_end == "round":
            x1, y1 = clean[-1]
            draw.ellipse([x1 - hw, y1 - hw, x1 + hw, y1 + hw], fill=fill)


def _draw_thick_line(draw, x1: float, y1: float, x2: float, y2: float, fill, width: int, cap: str = "round"):
    draw.line([(x1, y1), (x2, y2)], fill=fill, width=max(1, width))
    if cap == "round" and width >= 3:
        r = 0.45 * width
        draw.ellipse([x1 - r, y1 - r, x1 + r, y1 + r], fill=fill)
        draw.ellipse([x2 - r, y2 - r, x2 + r, y2 + r], fill=fill)


def render_png(
    vdoc: VectorDoc,
    out_png: Union[str, Path],
    width_px: Optional[int] = None,
    pad_px: int = 20,
    max_height_px: int = 4000,
    transparent: bool = False,
    dpi: Optional[int] = None,
) -> Path:
    """Rasterize VectorDoc with 2x supersampling using Pillow (no native DLL dependencies)."""
    try:
        from PIL import Image, ImageDraw
    except ImportError as exc:
        raise ImportError("Pillow is required to emit PNG previews. Install with: pip install 'chemsmith[png]'") from exc

    if dpi is not None and dpi > 0:
        scale = max(1.0, float(dpi) / 72.0)
        max_height_px = max(max_height_px, 8000)
    else:
        target_w = width_px if width_px is not None else (960 if vdoc.width < 360 else 1800)
        scale = max(1.6, min(4.2, float(target_w - 2 * pad_px) / max(1.0, vdoc.width)))
    out_w = max(120, int(round(vdoc.width * scale + 2 * pad_px)))
    out_h = max(90, int(round(vdoc.height * scale + 2 * pad_px)))
    if out_h > max_height_px:
        scale *= float(max_height_px - 2 * pad_px) / max(1.0, vdoc.height * scale)
        out_w = max(120, int(round(vdoc.width * scale + 2 * pad_px)))
        out_h = max_height_px

    ss = 3 if (out_w * out_h) <= 4_200_000 else 2
    s = scale * ss
    ox = pad_px * ss
    oy = pad_px * ss

    def px(v: float) -> float:
        return ox + v * s

    def py(v: float) -> float:
        return oy + v * s

    bg_rgba = (255, 255, 255, 0) if transparent else _hex_to_rgba(vdoc.bg, 255)
    canvas = Image.new("RGBA", (out_w * ss, out_h * ss), bg_rgba)
    draw = ImageDraw.Draw(canvas, "RGBA")

    def _alpha_draw(bx0: float, by0: float, bx1: float, by1: float, fn) -> None:
        """Render semi-transparent shapes onto a tight RGBA overlay and alpha_composite onto canvas."""
        ix0 = max(0, int(math.floor(bx0)) - 2)
        iy0 = max(0, int(math.floor(by0)) - 2)
        ix1 = min(canvas.width, int(math.ceil(bx1)) + 2)
        iy1 = min(canvas.height, int(math.ceil(by1)) + 2)
        if ix1 <= ix0 or iy1 <= iy0:
            return
        layer = Image.new("RGBA", (ix1 - ix0, iy1 - iy0), (0, 0, 0, 0))
        ldr = ImageDraw.Draw(layer, "RGBA")
        fn(ldr, ix0, iy0)
        canvas.alpha_composite(layer, dest=(ix0, iy0))

    for item in vdoc.sorted_items():
        if isinstance(item, VRect):
            if transparent and item.fill is None and (item.stroke or "").upper() == "#FFFFFF":
                continue
            x0, y0, x1, y1 = px(item.x1), py(item.y1), px(item.x2), py(item.y2)
            rad = max(0, int(round(item.rx * s)))
            if item.shadow:
                off = max(4, int(round(2.8 * s)))
                _alpha_draw(
                    x0 + off,
                    y0 + off,
                    x1 + off,
                    y1 + off,
                    lambda ldr, ox0, oy0: (
                        ldr.rounded_rectangle([x0 + off - ox0, y0 + off - oy0, x1 + off - ox0, y1 + off - oy0], radius=rad, fill=(148, 163, 184, 95))
                        if rad > 0
                        else ldr.rectangle([x0 + off - ox0, y0 + off - oy0, x1 + off - ox0, y1 + off - oy0], fill=(148, 163, 184, 95))
                    ),
                )
            alpha_r = max(0, min(255, int(round(255.0 * float(getattr(item, "fill_opacity", 1.0))))))
            grad_stops = getattr(item, "fill_gradient", None)
            if grad_stops and len(grad_stops) >= 2:
                gx0, gy0, gx1, gy1 = int(round(x0)), int(round(y0)), int(round(x1)), int(round(y1))
                gw, gh = max(2, gx1 - gx0), max(2, gy1 - gy0)
                rgbs = [_hex_to_rgba(c, alpha_r) for c in grad_stops]
                g_img = Image.new("RGBA", (gw, gh), (0, 0, 0, 0))
                g_dr = ImageDraw.Draw(g_img, "RGBA")
                ori_g = str(getattr(item, "gradient_orient", "v") or "v").strip().lower()
                n_seg = len(rgbs) - 1
                if ori_g.startswith("h"):
                    for ix in range(gw):
                        t = ix / float(max(1, gw - 1))
                        seg_f = t * n_seg
                        si = min(n_seg - 1, int(seg_f))
                        u = seg_f - si
                        c0, c1 = rgbs[si], rgbs[si + 1]
                        col_i = tuple(int(round(c0[k] + (c1[k] - c0[k]) * u)) for k in range(4))
                        g_dr.line([(ix, 0), (ix, gh - 1)], fill=col_i)
                else:
                    for iy in range(gh):
                        t = iy / float(max(1, gh - 1))
                        seg_f = t * n_seg
                        si = min(n_seg - 1, int(seg_f))
                        u = seg_f - si
                        c0, c1 = rgbs[si], rgbs[si + 1]
                        col_i = tuple(int(round(c0[k] + (c1[k] - c0[k]) * u)) for k in range(4))
                        g_dr.line([(0, iy), (gw - 1, iy)], fill=col_i)
                if rad > 0:
                    from PIL import ImageChops

                    gmask = Image.new("L", (gw, gh), 0)
                    ImageDraw.Draw(gmask).rounded_rectangle([0, 0, gw - 1, gh - 1], radius=rad, fill=255)
                    rc, gc, bc, ac = g_img.split()
                    g_img = Image.merge("RGBA", (rc, gc, bc, ImageChops.multiply(ac, gmask)))
                canvas.alpha_composite(g_img, dest=(gx0, gy0))
                if item.stroke and item.stroke_width > 0:
                    sc_r = _hex_to_rgba(item.stroke, 255)
                    sw_r = max(1, int(round(item.stroke_width * s)))
                    if rad > 0:
                        draw.rounded_rectangle([x0, y0, x1, y1], radius=rad, outline=sc_r, width=sw_r)
                    else:
                        draw.rectangle([x0, y0, x1, y1], outline=sc_r, width=sw_r)
                continue
            fill_c = _hex_to_rgba(item.fill, alpha_r) if item.fill else None
            stroke_c = _hex_to_rgba(item.stroke, 255) if item.stroke else None
            sw = max(1, int(round(item.stroke_width * s)))
            if item.dash and stroke_c:
                if fill_c:
                    if alpha_r < 255:
                        _alpha_draw(
                            x0, y0, x1, y1,
                            lambda ldr, ox0, oy0: (
                                ldr.rounded_rectangle([x0 - ox0, y0 - oy0, x1 - ox0, y1 - oy0], radius=rad, fill=fill_c, outline=None)
                                if rad > 0
                                else ldr.rectangle([x0 - ox0, y0 - oy0, x1 - ox0, y1 - oy0], fill=fill_c, outline=None)
                            ),
                        )
                    elif rad > 0:
                        draw.rounded_rectangle([x0, y0, x1, y1], radius=rad, fill=fill_c, outline=None)
                    else:
                        draw.rectangle([x0, y0, x1, y1], fill=fill_c, outline=None)
                don, doff = item.dash[0] * s, item.dash[1] * s
                for lp1, lp2 in [((x0, y0), (x1, y0)), ((x1, y0), (x1, y1)), ((x1, y1), (x0, y1)), ((x0, y1), (x0, y0))]:
                    _draw_dashed_line(draw, lp1, lp2, stroke_c, sw, don, doff)
            else:
                if fill_c and alpha_r < 255:
                    _alpha_draw(
                        x0, y0, x1, y1,
                        lambda ldr, ox0, oy0: (
                            ldr.rounded_rectangle([x0 - ox0, y0 - oy0, x1 - ox0, y1 - oy0], radius=rad, fill=fill_c, outline=None)
                            if rad > 0
                            else ldr.rectangle([x0 - ox0, y0 - oy0, x1 - ox0, y1 - oy0], fill=fill_c, outline=None)
                        ),
                    )
                    if stroke_c:
                        if rad > 0:
                            draw.rounded_rectangle([x0, y0, x1, y1], radius=rad, outline=stroke_c, width=sw)
                        else:
                            draw.rectangle([x0, y0, x1, y1], outline=stroke_c, width=sw)
                elif rad > 0:
                    draw.rounded_rectangle([x0, y0, x1, y1], radius=rad, fill=fill_c, outline=stroke_c, width=sw if stroke_c else 0)
                else:
                    draw.rectangle([x0, y0, x1, y1], fill=fill_c, outline=stroke_c, width=sw if stroke_c else 0)

        elif isinstance(item, VOval):
            cx, cy = px(item.cx), py(item.cy)
            rx, ry = item.rx * s, item.ry * s
            box = [cx - rx, cy - ry, cx + rx, cy + ry]
            alpha_o = max(0, min(255, int(round(255.0 * float(getattr(item, "fill_opacity", 1.0))))))
            fill_c = _hex_to_rgba(item.fill, alpha_o) if item.fill else None
            stroke_c = _hex_to_rgba(item.stroke, 255) if item.stroke else None
            sw = max(1, int(round(item.stroke_width * s)))
            if item.gradient_sphere and fill_c:
                # Luminous publication-grade 3D glossy glass bead (broad white-center specular glow -> vivid saturated midtone -> crisp rim)
                r0, g0, b0, _ = fill_c
                luma = 0.299 * r0 + 0.587 * g0 + 0.114 * b0
                rim_k = 0.88 if luma > 165 else 0.80
                r_dark = max(0, min(255, int(round(r0 * rim_k))))
                g_dark = max(0, min(255, int(round(g0 * rim_k))))
                b_dark = max(0, min(255, int(round(b0 * rim_k))))
                n_steps = 40
                for k_step in range(n_steps):
                    t_s = k_step / float(n_steps - 1)
                    frac = 1.0 - 0.86 * (t_s ** 0.90)
                    rrx, rry = rx * frac, ry * frac
                    shift = (1.0 - frac) * 0.24
                    hx = cx - rx * shift * 0.68
                    hy = cy - ry * shift * 0.76
                    if t_s < 0.16:
                        u = t_s / 0.16
                        col_b = (
                            int(round(r_dark + (r0 - r_dark) * u)),
                            int(round(g_dark + (g0 - g_dark) * u)),
                            int(round(b_dark + (b0 - b_dark) * u)),
                            255,
                        )
                    else:
                        u = ((t_s - 0.16) / 0.84) ** 0.76
                        col_b = (
                            int(round(r0 + (255 - r0) * u)),
                            int(round(g0 + (255 - g0) * u)),
                            int(round(b0 + (255 - b0) * u)),
                            255,
                        )
                    draw.ellipse([hx - rrx, hy - rry, hx + rrx, hy + rry], fill=col_b)
                if stroke_c and sw > 0:
                    draw.ellipse(box, outline=stroke_c, width=sw)
            else:
                if fill_c and alpha_o < 255:
                    _alpha_draw(
                        box[0], box[1], box[2], box[3],
                        lambda ldr, ox0, oy0: ldr.ellipse([box[0] - ox0, box[1] - oy0, box[2] - ox0, box[3] - oy0], fill=fill_c),
                    )
                    if stroke_c:
                        if item.dash:
                            n_seg_o = max(36, int(round(2.0 * math.pi * max(rx, ry) / max(4.0, (item.dash[0] + item.dash[1]) * s))))
                            for k_o in range(0, n_seg_o, 2):
                                a0 = 2.0 * math.pi * k_o / n_seg_o
                                a1 = 2.0 * math.pi * min(n_seg_o, k_o + 1) / n_seg_o
                                draw.line([(cx + rx * math.cos(a0), cy + ry * math.sin(a0)), (cx + rx * math.cos(a1), cy + ry * math.sin(a1))], fill=stroke_c, width=sw)
                        else:
                            draw.ellipse(box, outline=stroke_c, width=sw)
                elif item.dash and stroke_c and not fill_c:
                    n_seg_o = max(36, int(round(2.0 * math.pi * max(rx, ry) / max(4.0, (item.dash[0] + item.dash[1]) * s))))
                    for k_o in range(0, n_seg_o, 2):
                        a0 = 2.0 * math.pi * k_o / n_seg_o
                        a1 = 2.0 * math.pi * min(n_seg_o, k_o + 1) / n_seg_o
                        draw.line([(cx + rx * math.cos(a0), cy + ry * math.sin(a0)), (cx + rx * math.cos(a1), cy + ry * math.sin(a1))], fill=stroke_c, width=sw)
                else:
                    draw.ellipse(box, fill=fill_c, outline=stroke_c, width=sw if stroke_c else 0)

        elif isinstance(item, VLine):
            x1, y1, x2, y2 = px(item.x1), py(item.y1), px(item.x2), py(item.y2)
            al_l = max(0, min(255, int(round(255.0 * float(getattr(item, "stroke_opacity", 1.0))))))
            col = _hex_to_rgba(item.stroke, al_l)
            sw = max(1, int(round(item.width * s)))
            pat_s = tuple(float(v) * s for v in item.dash) if item.dash else None
            if al_l < 255:
                _alpha_draw(
                    min(x1, x2) - sw, min(y1, y2) - sw, max(x1, x2) + sw, max(y1, y2) + sw,
                    lambda ldr, ox0, oy0: (
                        _draw_dashed_line(ldr, (x1 - ox0, y1 - oy0), (x2 - ox0, y2 - oy0), col, sw, pat_s[0], pat_s[1], pattern=pat_s)
                        if pat_s else _draw_thick_line(ldr, x1 - ox0, y1 - oy0, x2 - ox0, y2 - oy0, col, sw, cap=item.cap)
                    ),
                )
            elif pat_s:
                _draw_dashed_line(draw, (x1, y1), (x2, y2), col, sw, pat_s[0], pat_s[1], pattern=pat_s)
            else:
                _draw_thick_line(draw, x1, y1, x2, y2, col, sw, cap=item.cap)

        elif isinstance(item, VPolygon):
            pts = [(px(x), py(y)) for x, y in item.points]
            alpha_p = max(0, min(255, int(round(255.0 * float(getattr(item, "fill_opacity", 1.0))))))
            fill_c = _hex_to_rgba(item.fill, alpha_p) if item.fill else None
            stroke_c = _hex_to_rgba(item.stroke, 255) if item.stroke else None
            if fill_c:
                if alpha_p < 255 and pts:
                    pxs = [p[0] for p in pts]
                    pys = [p[1] for p in pts]
                    _alpha_draw(
                        min(pxs), min(pys), max(pxs), max(pys),
                        lambda ldr, ox0, oy0: ldr.polygon([(p[0] - ox0, p[1] - oy0) for p in pts], fill=fill_c),
                    )
                else:
                    draw.polygon(pts, fill=fill_c)
            if stroke_c:
                if item.closed:
                    sw = max(1, int(round(item.stroke_width * s)))
                    draw.line(pts + [pts[0]], fill=stroke_c, width=sw)
                else:
                    _draw_smooth_ribbon(draw, pts, float(item.stroke_width) * s, stroke_c, cap_start="round", cap_end="round")

        elif isinstance(item, VWavy):
            x1, y1, x2, y2 = px(item.x1), py(item.y1), px(item.x2), py(item.y2)
            dx, dy = x2 - x1, y2 - y1
            L = math.hypot(dx, dy)
            if L > 1e-4:
                ux, uy = dx / L, dy / L
                nx, ny = -uy, ux
                n_pts = max(24, item.half_waves * 8)
                pts_w = [
                    (
                        x1 + dx * (k / n_pts) + nx * (item.amplitude * s * math.sin(math.pi * item.half_waves * (k / n_pts))),
                        y1 + dy * (k / n_pts) + ny * (item.amplitude * s * math.sin(math.pi * item.half_waves * (k / n_pts))),
                    )
                    for k in range(n_pts + 1)
                ]
                draw.line(pts_w, fill=_hex_to_rgba(item.stroke, 255), width=max(1, int(round(item.width * s))), joint="curve")

        elif isinstance(item, VArrow):
            x1, y1, x2, y2 = px(item.x1), py(item.y1), px(item.x2), py(item.y2)
            dx, dy = x2 - x1, y2 - y1
            L = math.hypot(dx, dy)
            if L > 1e-4:
                ux, uy = dx / L, dy / L
                nx, ny = uy, -ux
                al_a = max(0, min(255, int(round(255.0 * float(getattr(item, "stroke_opacity", 1.0))))))
                col = _hex_to_rgba(item.stroke, al_a)
                sw = max(1, int(round(item.width * s)))
                hs = item.head_size * s
                hw = item.head_width * s
                hcr_a = float(getattr(item, "head_center_ratio", 0.72))
                ast_l = (item.arrow_style or "").lower()
                if ast_l == "angle" or ast_l == "hollow":
                    sep = (0.5 * float(item.shaft_spacing) * s) if float(getattr(item, "shaft_spacing", 0.0)) > 0.5 else ((2.4 if ast_l == "angle" else 3.0) * s)
                    head_back = hs * 0.95
                    if ast_l == "angle":
                        wing_back = head_back + 2.5 * s
                        wing_half = sep + 4.0 * s
                        hit_back = wing_back * (sep / max(0.1, wing_half))
                        ex = x2 - ux * hit_back
                        ey = y2 - uy * hit_back
                        _draw_thick_line(draw, x1 + nx * sep, y1 + ny * sep, ex + nx * sep, ey + ny * sep, col, sw, cap="butt")
                        _draw_thick_line(draw, x1 - nx * sep, y1 - ny * sep, ex - nx * sep, ey - ny * sep, col, sw, cap="butt")
                        w1 = (x2 - ux * wing_back + nx * wing_half, y2 - uy * wing_back + ny * wing_half)
                        w2 = (x2 - ux * wing_back - nx * wing_half, y2 - uy * wing_back - ny * wing_half)
                        draw.line([w1, (x2, y2), w2], fill=col, width=sw)
                    else:
                        ex = x2 - ux * head_back * 0.55
                        ey = y2 - uy * head_back * 0.55
                        _draw_thick_line(draw, x1 + nx * sep, y1 + ny * sep, ex + nx * sep, ey + ny * sep, col, sw, cap="butt")
                        _draw_thick_line(draw, x1 - nx * sep, y1 - ny * sep, ex - nx * sep, ey - ny * sep, col, sw, cap="butt")
                        draw.line([(x1 + nx * sep, y1 + ny * sep), (x1 - nx * sep, y1 - ny * sep)], fill=col, width=sw)
                        w1 = (ex + nx * (sep + 4.0 * s), ey + ny * (sep + 4.0 * s))
                        w2 = (ex - nx * (sep + 4.0 * s), ey - ny * (sep + 4.0 * s))
                        draw.line([(ex + nx * sep, ey + ny * sep), w1, (x2, y2), w2, (ex - nx * sep, ey - ny * sep)], fill=col, width=sw)
                else:
                    has_tail = (item.tail_style or "").strip().lower() not in ("", "none", "unspecified")
                    has_head = (item.head_style or "").strip().lower() not in ("", "none", "unspecified")
                    trim_f = min(0.85, max(0.32, hcr_a * 0.90))
                    s_x1 = x1 + (ux * hs * trim_f if has_tail else 0.0)
                    s_y1 = y1 + (uy * hs * trim_f if has_tail else 0.0)
                    s_x2 = x2 - (ux * hs * trim_f if has_head else 0.0)
                    s_y2 = y2 - (uy * hs * trim_f if has_head else 0.0)
                    pat_a = tuple(float(v) * s for v in item.dash) if item.dash else None
                    def _draw_arr(tdr, ox0=0.0, oy0=0.0):
                        if pat_a:
                            _draw_dashed_line(tdr, (s_x1 - ox0, s_y1 - oy0), (s_x2 - ox0, s_y2 - oy0), col, sw, pat_a[0], pat_a[1], pattern=pat_a)
                        else:
                            _draw_thick_line(tdr, s_x1 - ox0, s_y1 - oy0, s_x2 - ox0, s_y2 - oy0, col, sw, cap="round")
                        for poly in _arrow_head_polygons(x1 - ox0, y1 - oy0, x2 - ox0, y2 - oy0, item.head_style, hs, hw, hcr_a):
                            tdr.polygon(poly, fill=col)
                        for poly in _arrow_head_polygons(x2 - ox0, y2 - oy0, x1 - ox0, y1 - oy0, item.tail_style, hs, hw, hcr_a):
                            tdr.polygon(poly, fill=col)
                    if al_a < 255:
                        pad_a = max(sw, hw, hs) + 4.0
                        _alpha_draw(min(x1, x2) - pad_a, min(y1, y2) - pad_a, max(x1, x2) + pad_a, max(y1, y2) + pad_a, _draw_arr)
                    else:
                        _draw_arr(draw)

        elif isinstance(item, VArc):
            from ..canvas.vector_doc import compute_circular_arc_draw
            arc_geom = compute_circular_arc_draw(item)
            src_pts = arc_geom["poly_pts"] if arc_geom is not None else item.points
            if len(src_pts) >= 2:
                pts_a = [(px(x), py(y)) for x, y in src_pts]
                draw_pts_a = list(pts_a)
                hcr_arc = float(getattr(item, "head_center_ratio", 0.72))
                poly_tan_prev: Optional[Tuple[float, float]] = None
                poly_head_pt: Optional[Tuple[float, float]] = None
                if arc_geom is None and item.head_style:
                    trim_t = min(0.92, max(0.35, hcr_arc * 0.92)) * float(item.head_size) * s
                    lb_t = max(2.0, 0.72 * float(item.head_size) * s)
                    draw_pts_a, poly_tan_prev, poly_head_pt = _trim_polyline_for_head(pts_a, trim_t, lb_t)
                al_arc = max(0, min(255, int(round(255.0 * float(getattr(item, "stroke_opacity", 1.0))))))
                col = _hex_to_rgba(item.stroke, al_arc)
                sw = max(1, int(round(item.width * s)))
                if item.dash:
                    on_px = max(2.0, float(item.dash[0]) * s)
                    off_px = max(1.5, float(item.dash[1]) * s)
                    dash_on = True
                    rem = on_px
                    cur_seg: List[Tuple[float, float]] = [draw_pts_a[0]]
                    for k in range(len(draw_pts_a) - 1):
                        p0 = draw_pts_a[k]
                        p1 = draw_pts_a[k + 1]
                        seg_dx = p1[0] - p0[0]
                        seg_dy = p1[1] - p0[1]
                        seg_len = math.hypot(seg_dx, seg_dy)
                        if seg_len < 1e-6:
                            continue
                        pos = 0.0
                        while pos < seg_len - 1e-6:
                            step = min(rem, seg_len - pos)
                            pos += step
                            rem -= step
                            t_f = pos / seg_len
                            pt_m = (p0[0] + seg_dx * t_f, p0[1] + seg_dy * t_f)
                            if dash_on:
                                cur_seg.append(pt_m)
                            if rem <= 1e-6:
                                if dash_on and len(cur_seg) >= 2:
                                    draw.line(cur_seg, fill=col, width=sw, joint="curve")
                                dash_on = not dash_on
                                rem = on_px if dash_on else off_px
                                cur_seg = [pt_m] if dash_on else []
                    if dash_on and len(cur_seg) >= 2:
                        draw.line(cur_seg, fill=col, width=sw, joint="curve")
                else:
                    _draw_smooth_ribbon(
                        draw,
                        draw_pts_a,
                        float(item.width) * s,
                        col,
                        cap_start="round",
                        cap_end="butt" if item.head_style else "round",
                    )
                if item.head_style:
                    if arc_geom is not None:
                        tp, hp = arc_geom["tan_prev"], arc_geom["head_pt"]
                        p_prev, p_end = (px(tp[0]), py(tp[1])), (px(hp[0]), py(hp[1]))
                    elif poly_tan_prev is not None and poly_head_pt is not None:
                        p_prev, p_end = poly_tan_prev, poly_head_pt
                    else:
                        p_prev, p_end = pts_a[-2], pts_a[-1]
                    for poly in _arrow_head_polygons(p_prev[0], p_prev[1], p_end[0], p_end[1], item.head_style, item.head_size * s, item.head_width * s, hcr_arc):
                        draw.polygon(poly, fill=col)

        elif isinstance(item, VBracket):
            x1, y1, x2, y2 = px(item.x1), py(item.y1), px(item.x2), py(item.y2)
            dx, dy = x2 - x1, y2 - y1
            L = math.hypot(dx, dy)
            if L > 1e-4:
                ux, uy = dx / L, dy / L
                nx, ny = -uy, ux
                lip = item.lip * s
                sw_b = max(1, int(round(item.width * s)))
                col_b = _hex_to_rgba(item.stroke, 255)
                if str(item.style or "Square").strip().lower() in ("round", "roundpair", "curved", "parenthesis"):
                    # Smooth cubic Bezier parenthesis matching native ChemDraw curved brackets
                    p0 = (x1 + nx * lip, y1 + ny * lip)
                    p1 = (x2 + nx * lip, y2 + ny * lip)
                    c1 = (x1 - nx * (0.28 * lip) + ux * (0.20 * L), y1 - ny * (0.28 * lip) + uy * (0.20 * L))
                    c2 = (x2 - nx * (0.28 * lip) - ux * (0.20 * L), y2 - ny * (0.28 * lip) - uy * (0.20 * L))
                    n_seg = 28
                    pts_q = []
                    for k_b in range(n_seg + 1):
                        t = k_b / float(n_seg)
                        mt = 1.0 - t
                        b0 = mt * mt * mt
                        b1 = 3.0 * mt * mt * t
                        b2 = 3.0 * mt * t * t
                        b3 = t * t * t
                        pts_q.append((
                            b0 * p0[0] + b1 * c1[0] + b2 * c2[0] + b3 * p1[0],
                            b0 * p0[1] + b1 * c1[1] + b2 * c2[1] + b3 * p1[1],
                        ))
                    draw.line(pts_q, fill=col_b, width=sw_b, joint="curve")
                else:
                    pts_br = [
                        (x1 + nx * lip, y1 + ny * lip),
                        (x1, y1),
                        (x2, y2),
                        (x2 + nx * lip, y2 + ny * lip),
                    ]
                    draw.line(pts_br, fill=col_b, width=sw_b)

        elif isinstance(item, VOrbital):
            cx, cy = px(item.cx), py(item.cy)
            tx_o, ty_o = px(item.tip_x), py(item.tip_y)

            def _cubic(a, b, c, d, t):
                mt = 1.0 - t
                return (
                    mt**3 * a[0] + 3 * mt**2 * t * b[0] + 3 * mt * t**2 * c[0] + t**3 * d[0],
                    mt**3 * a[1] + 3 * mt**2 * t * b[1] + 3 * mt * t**2 * c[1] + t**3 * d[1],
                )

            def _lobe_poly(lx0: float, ly0: float, ltx: float, lty: float, scale_f: float = 1.0, center_shift: float = 0.0) -> List[Tuple[float, float]]:
                dx_l, dy_l = ltx - lx0, lty - ly0
                L_l = math.hypot(dx_l, dy_l)
                if L_l <= 1e-4:
                    return []
                ux_l, uy_l = dx_l / L_l, dy_l / L_l
                nx_l, ny_l = -uy_l, ux_l
                ox_l = lx0 + ux_l * (L_l * center_shift)
                oy_l = ly0 + uy_l * (L_l * center_shift)
                Ls = L_l * scale_f
                bw_l = Ls * item.lobe_width
                p0 = (ox_l, oy_l)
                p1 = (ox_l + ux_l * (Ls * 0.65) + nx_l * bw_l, oy_l + uy_l * (Ls * 0.65) + ny_l * bw_l)
                p2 = (ox_l + ux_l * (Ls * 1.05) + nx_l * (bw_l * 0.55), oy_l + uy_l * (Ls * 1.05) + ny_l * (bw_l * 0.55))
                p3 = (ox_l + ux_l * Ls, oy_l + uy_l * Ls)
                p4 = (ox_l + ux_l * (Ls * 1.05) - nx_l * (bw_l * 0.55), oy_l + uy_l * (Ls * 1.05) - ny_l * (bw_l * 0.55))
                p5 = (ox_l + ux_l * (Ls * 0.65) - nx_l * bw_l, oy_l + uy_l * (Ls * 0.65) - ny_l * bw_l)
                return [_cubic(p0, p1, p2, p3, k / 16.0) for k in range(17)] + [_cubic(p3, p4, p5, p0, k / 16.0) for k in range(1, 17)]

            lobe_tips = [(tx_o, ty_o)]
            if item.double_lobe:
                lobe_tips.append((2.0 * cx - tx_o, 2.0 * cy - ty_o))

            for idx_lb, (ltx_i, lty_i) in enumerate(lobe_tips):
                pts_outer = _lobe_poly(cx, cy, ltx_i, lty_i)
                if not pts_outer:
                    continue
                if item.fill:
                    r_f, g_f, b_f, _ = _hex_to_rgba(item.fill, 255)
                    # On double-lobe p orbitals, shade the primary lobe and keep the opposite phase lighter/crisp
                    base_op = float(item.fill_opacity) * (0.45 if (item.double_lobe and idx_lb == 1) else 1.0)
                    if item.shaded:
                        # Soft ChemDraw-style shaded orbital cloud: translucent outer rim fading smoothly to pale highlight
                        n_sh = 12
                        for k_sh in range(n_sh):
                            t_sh = k_sh / float(n_sh - 1)
                            sc_sh = 1.0 - 0.72 * (t_sh ** 0.9)
                            sh_off = 0.56 * (1.0 - sc_sh)
                            pts_sh = _lobe_poly(cx, cy, ltx_i, lty_i, scale_f=sc_sh, center_shift=sh_off)
                            if not pts_sh:
                                continue
                            # Blend color smoothly toward white at lobe highlight while keeping low soft alpha
                            wb = 0.25 + 0.70 * (t_sh ** 1.1)
                            rc = int(round(r_f + (255 - r_f) * wb))
                            gc = int(round(g_f + (255 - g_f) * wb))
                            bc = int(round(b_f + (255 - b_f) * wb))
                            al = max(12, min(140, int(round(255.0 * base_op * (1.0 - 0.45 * t_sh)))))
                            draw.polygon(pts_sh, fill=(rc, gc, bc, al))
                    else:
                        al_f = max(24, min(200, int(round(255.0 * base_op))))
                        draw.polygon(pts_outer, fill=(r_f, g_f, b_f, al_f))
                draw.line(
                    pts_outer + [pts_outer[0]],
                    fill=_hex_to_rgba(item.stroke, 255),
                    width=max(1, int(round(item.stroke_width * s))),
                )

        elif isinstance(item, VImage):
            x0, y0, x1, y1 = int(round(px(item.x1))), int(round(py(item.y1))), int(round(px(item.x2))), int(round(py(item.y2)))
            bw = max(2, x1 - x0)
            bh = max(2, y1 - y0)
            p_img = Path(item.path)
            if p_img.is_file():
                try:
                    src_im = Image.open(str(p_img)).convert("RGBA")
                    res_im = src_im.resize((bw, bh), Image.Resampling.LANCZOS)
                    if float(item.opacity) < 0.999:
                        r_c, g_c, b_c, a_c = res_im.split()
                        a_c = a_c.point(lambda v: int(round(v * max(0.0, min(1.0, float(item.opacity))))))
                        res_im = Image.merge("RGBA", (r_c, g_c, b_c, a_c))
                    clip_m = str(item.clip or "none").strip().lower()
                    if clip_m in ("circle", "rounded"):
                        mask = Image.new("L", (bw, bh), 0)
                        mdraw = ImageDraw.Draw(mask)
                        if clip_m == "circle":
                            mdraw.ellipse([0, 0, bw - 1, bh - 1], fill=255)
                        else:
                            rad_i = max(2, int(round(max(item.rx, 6.0) * s)))
                            mdraw.rounded_rectangle([0, 0, bw - 1, bh - 1], radius=rad_i, fill=255)
                        r_c, g_c, b_c, a_c = res_im.split()
                        from PIL import ImageChops

                        a_c = ImageChops.multiply(a_c, mask)
                        res_im = Image.merge("RGBA", (r_c, g_c, b_c, a_c))
                    canvas.alpha_composite(res_im, dest=(x0, y0))
                except Exception:
                    draw.rectangle([x0, y0, x1, y1], fill=(241, 245, 249, 255), outline=(148, 163, 184, 255), width=max(1, int(round(1.0 * s))))
            else:
                draw.rectangle([x0, y0, x1, y1], fill=(248, 250, 252, 255), outline=(148, 163, 184, 255), width=max(1, int(round(1.0 * s))))
            if item.border and float(item.border_width) > 0.0:
                b_col = _hex_to_rgba(item.border, 255)
                b_w = max(1, int(round(float(item.border_width) * s)))
                clip_m = str(item.clip or "none").strip().lower()
                if clip_m == "circle":
                    draw.ellipse([x0, y0, x1, y1], outline=b_col, width=b_w)
                elif clip_m == "rounded":
                    rad_i = max(2, int(round(max(item.rx, 6.0) * s)))
                    draw.rounded_rectangle([x0, y0, x1, y1], radius=rad_i, outline=b_col, width=b_w)
                else:
                    draw.rectangle([x0, y0, x1, y1], outline=b_col, width=b_w)

        elif isinstance(item, VDot):
            cx, cy = px(item.cx), py(item.cy)
            r = max(1.5, item.r * s)
            draw.ellipse([cx - r, cy - r, cx + r, cy + r], fill=_hex_to_rgba(item.fill, 255))

        elif isinstance(item, VText):
            if not item.lines:
                continue
            max_sz = max((r.size for ln in item.lines for r in ln), default=14.0)
            line_step = max_sz * item.line_height * s
            measured_lines: List[Tuple[float, List[Tuple[float, bool, bool, List[Tuple[str, Any, VTextRun, float]]]]]] = []
            for ln in item.lines:
                line_has_cjk = any(
                    any(_char_script(ch) == "cjk" for ch in (symbol_ascii_to_unicode(r0.text) if r0.is_symbol else r0.text))
                    for r0 in ln
                )
                run_widths: List[float] = []
                run_packs: List[Tuple[bool, List[Tuple[str, Any, VTextRun, float]]]] = []
                for r in ln:
                    txt, r_scale, eff_bold, is_chg = resolve_vtext_run_style(r)
                    sz_px = int(round(r.size * s * r_scale))
                    rfam = str(r.font_family or "Arial").strip() or "Arial"
                    run_is_cjk_font = _is_cjk_family(rfam)
                    unify_cjk = (not r.is_symbol) and (run_is_cjk_font or (line_has_cjk and rfam.lower() in ("arial", "helvetica")))
                    pref_cjk = rfam if run_is_cjk_font else "Microsoft YaHei"
                    r_segs: List[Tuple[str, Any, VTextRun, float]] = []
                    r_w = 0.0
                    for seg_txt, seg_kind in _split_text_by_script(txt, unify_cjk=unify_cjk):
                        if seg_kind == "latin":
                            font = _load_pil_font(sz_px, bold=eff_bold, italic=r.italic, font_family=rfam)
                        elif seg_kind == "cjk":
                            font = _load_fallback_font("cjk", sz_px, bold=eff_bold, preferred_cjk=pref_cjk)
                        else:
                            font = _load_fallback_font("math", sz_px, bold=eff_bold, preferred_cjk=pref_cjk)
                        rw = float(font.getlength(seg_txt))
                        r_segs.append((seg_txt, font, r, rw))
                        r_w += rw
                    run_widths.append(r_w)
                    run_packs.append((is_chg, r_segs))
                lw_px, run_xs, run_stacked = layout_vtext_line_positions(ln, run_widths)
                laid_runs = [
                    (run_xs[ri], run_stacked[ri], run_packs[ri][0], run_packs[ri][1])
                    for ri in range(len(ln))
                ]
                measured_lines.append((lw_px, laid_runs))

            align_l = item.align.lower()
            rot_deg = float(getattr(item, "rotation", 0.0) or 0.0)
            op_t = max(0.0, min(1.0, float(getattr(item, "opacity", 1.0) or 1.0)))
            al_t = max(0, min(255, int(round(255.0 * op_t))))
            h_stroke = getattr(item, "halo_stroke", None)
            max_lw = max((w for w, _ in measured_lines), default=0.0)
            hp = item.halo_pad * s

            def _render_text_block(tdr, anchor_x: float, anchor_y: float):
                if (item.halo_fill or h_stroke) and max_lw > 1.0:
                    ax0 = anchor_x if align_l == "left" else (anchor_x - 0.5 * max_lw if align_l == "center" else anchor_x - max_lw)
                    ay0 = anchor_y - 0.78 * max_sz * s
                    tot_h = max_sz * 0.96 * s + max(0, len(item.lines) - 1) * line_step
                    tdr.rounded_rectangle(
                        [ax0 - hp, ay0 - hp, ax0 + max_lw + hp, ay0 + tot_h + hp],
                        radius=max(2, int(round(2.5 * s))),
                        fill=_hex_to_rgba(item.halo_fill, al_t) if item.halo_fill else None,
                        outline=_hex_to_rgba(h_stroke, al_t) if h_stroke else None,
                        width=max(1, int(round(0.85 * s))) if h_stroke else 0,
                    )
                for l_idx, (lw_px, laid_runs) in enumerate(measured_lines):
                    if not laid_runs:
                        continue
                    if align_l == "center":
                        x_line0 = anchor_x - 0.5 * lw_px
                    elif align_l == "right":
                        x_line0 = anchor_x - lw_px
                    else:
                        x_line0 = anchor_x
                    base_y = anchor_y + l_idx * line_step
                    for rx_off, is_stacked, is_chg, r_segs in laid_runs:
                        cur_x = x_line0 + rx_off
                        for txt, font, r, rw in r_segs:
                            dy_script = 0.0
                            if r.script == "sub":
                                dy_script = 0.24 * r.size * s
                            elif r.script == "super":
                                if is_chg:
                                    dy_script = (-0.46 if is_stacked else -0.40) * r.size * s
                                else:
                                    dy_script = -0.34 * r.size * s
                            fcol = _hex_to_rgba(r.color, al_t)
                            try:
                                tdr.text((cur_x, base_y + dy_script), txt, font=font, fill=fcol, anchor="ls")
                            except ValueError:
                                tdr.text((cur_x, base_y - r.size * s * 0.8 + dy_script), txt, font=font, fill=fcol)
                            if getattr(r, "underline", False) and rw > 0.5:
                                uy = base_y + dy_script + max(1.2, 0.10 * r.size * s)
                                tdr.line([(cur_x, uy), (cur_x + rw, uy)], fill=fcol, width=max(1, int(round(0.06 * r.size * s))))
                            cur_x += rw

            if abs(rot_deg % 360.0) > 1e-3:
                # Render text onto centered RGBA tile, rotate smoothly around anchor, and composite onto canvas
                tot_h_px = max_sz * 1.15 * s + max(0, len(item.lines) - 1) * line_step
                pad_r = max(24, int(math.ceil(max(max_lw, tot_h_px) + hp + 20)))
                tile_sz = pad_r * 2
                tile = Image.new("RGBA", (tile_sz, tile_sz), (0, 0, 0, 0))
                tdr = ImageDraw.Draw(tile, "RGBA")
                _render_text_block(tdr, float(pad_r), float(pad_r))
                rot_tile = tile.rotate(-rot_deg, resample=Image.Resampling.BICUBIC, expand=False)
                tx_i = int(round(px(item.x) - pad_r))
                ty_i = int(round(py(item.y) - pad_r))
                canvas.alpha_composite(rot_tile, dest=(tx_i, ty_i))
            elif al_t < 255:
                tot_h_px = max_sz * 1.15 * s + max(0, len(item.lines) - 1) * line_step
                ax0_c = px(item.x) if align_l == "left" else (px(item.x) - 0.5 * max_lw if align_l == "center" else px(item.x) - max_lw)
                ay0_c = py(item.y) - max_sz * s
                _alpha_draw(
                    ax0_c - hp - 6, ay0_c - hp - 6, ax0_c + max_lw + hp + 6, ay0_c + tot_h_px + hp + 12,
                    lambda ldr, ox0, oy0: _render_text_block(ldr, px(item.x) - ox0, py(item.y) - oy0),
                )
            else:
                _render_text_block(draw, px(item.x), py(item.y))

    if transparent:
        out_img = canvas.resize((out_w, out_h), Image.Resampling.LANCZOS)
    else:
        out_img = canvas.convert("RGB").resize((out_w, out_h), Image.Resampling.LANCZOS)
    out = Path(out_png)
    out.parent.mkdir(parents=True, exist_ok=True)
    save_kw: Dict[str, Any] = {"format": "PNG"}
    if dpi is not None and dpi > 0:
        save_kw["dpi"] = (int(dpi), int(dpi))
    out_img.save(str(out), **save_kw)
    return out
