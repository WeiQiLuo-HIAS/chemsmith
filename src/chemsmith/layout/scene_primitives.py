"""General native CDXML scene layouts (tables, catalytic cycles, composites) & mechanism/NMR annotations."""

from __future__ import annotations

import math
from typing import Any, Callable, Dict, List, Optional, Tuple

from ..core.ir import AtomIR, BondIR, ChemIR
from ..core.label_truth import compute_visual_frame, resolve_node_label
from ..core.rich_text import (
    _heteroatom_h_on_left,
    estimate_spans_bbox,
    estimate_spans_width_height,
    flip_left_chem_label,
    parse_rich_text,
)
from .models import (
    AssembledMolecule,
    AtomHaloGraphic,
    SphereGraphic,
    _normalize_hex_color,
    _resolve_color_idx,
    find_bond_rings,
)


def _resolve_col(color_spec: Any, style: Dict[str, Any], default: int = 3) -> int:
    return _resolve_color_idx(color_spec, style, default=default)


def _is_minimal_thesis(style: Optional[Dict[str, Any]]) -> bool:
    st = style or {}
    return bool(st.get("minimal_thesis")) or str(st.get("name", "")).lower() == "thesis_minimal"


def _is_thesis_style(style: Optional[Dict[str, Any]]) -> bool:
    st = style or {}
    return _is_minimal_thesis(st) or str(st.get("name", "")).lower() == "thesis_clean"


def _resolve_suppress_decorations(scene_spec: Optional[Dict[str, Any]], style: Optional[Dict[str, Any]]) -> bool:
    if isinstance(scene_spec, dict) and scene_spec.get("suppress_decorations") is not None:
        return bool(scene_spec["suppress_decorations"])
    return bool((style or {}).get("suppress_decorations", False))


def _resolve_cycle_node_boxed(
    item: Dict[str, Any],
    scene_spec: Dict[str, Any],
    style: Dict[str, Any],
) -> bool:
    if "box" in item and item["box"] is not None:
        return bool(item["box"])
    if "boxed_nodes" in scene_spec and scene_spec["boxed_nodes"] is not None:
        return bool(scene_spec["boxed_nodes"])
    if "cycle_box_nodes" in scene_spec and scene_spec["cycle_box_nodes"] is not None:
        return bool(scene_spec["cycle_box_nodes"])
    return bool(style.get("cycle_box_nodes", True))


def _resolve_cycle_center_text(scene_spec: Dict[str, Any], style: Dict[str, Any]) -> str:
    if "show_center_title" in scene_spec and scene_spec["show_center_title"] is not None:
        show_center = bool(scene_spec["show_center_title"])
    else:
        show_center = bool(style.get("cycle_show_center_title", True))
    if not show_center:
        return ""
    parts: List[str] = []
    if scene_spec.get("center_label"):
        parts.append(str(scene_spec["center_label"]))
    else:
        if scene_spec.get("center_title"):
            parts.append(str(scene_spec["center_title"]))
        if scene_spec.get("center_subtitle"):
            parts.append(str(scene_spec["center_subtitle"]))
    return "\n".join(p for p in parts if p)


def translate_scene(scene: Any, dx: float, dy: float) -> None:
    """Shift an entire AssembledScene cleanly (molecules, arrows, curved centers, graphics, frames, dividers, captions)."""
    for mol in scene.molecules:
        mol.translate(dx, dy)
    for arr in scene.arrows:
        arr["tail"] = (arr["tail"][0] + dx, arr["tail"][1] + dy)
        arr["head"] = (arr["head"][0] + dx, arr["head"][1] + dy)
        if arr.get("center") is not None:
            arr["center"] = (arr["center"][0] + dx, arr["center"][1] + dy)
        if arr.get("major_end") is not None:
            arr["major_end"] = (arr["major_end"][0] + dx, arr["major_end"][1] + dy)
        if arr.get("minor_end") is not None:
            arr["minor_end"] = (arr["minor_end"][0] + dx, arr["minor_end"][1] + dy)
        if arr.get("slash_lines"):
            arr["slash_lines"] = [
                ((p1[0] + dx, p1[1] + dy), (p2[0] + dx, p2[1] + dy))
                for p1, p2 in arr["slash_lines"]
            ]
    for cap in scene.captions:
        cap["x"] += dx
        cap["y"] += dy
    for fr in scene.frames:
        fr["x0"] += dx
        fr["x1"] += dx
        fr["y0"] += dy
        fr["y1"] += dy
    for dv in scene.dividers:
        dv["p1"] = (dv["p1"][0] + dx, dv["p1"][1] + dy)
        dv["p2"] = (dv["p2"][0] + dx, dv["p2"][1] + dy)
    for gr in getattr(scene, "graphics", []):
        if "center" in gr:
            gr["center"] = (gr["center"][0] + dx, gr["center"][1] + dy)
        if "tip" in gr:
            gr["tip"] = (gr["tip"][0] + dx, gr["tip"][1] + dy)
        if "p1" in gr:
            gr["p1"] = (gr["p1"][0] + dx, gr["p1"][1] + dy)
        if "p2" in gr:
            gr["p2"] = (gr["p2"][0] + dx, gr["p2"][1] + dy)


def scene_bbox(scene: Any, style: Dict[str, Any], pad: float = 0.0) -> Tuple[float, float, float, float]:
    """Compute full bounding box of all molecules, arrows, graphics, frames, dividers, and captions."""
    label_size = float(style.get("label_size", 14.0))
    bond_len = float(style.get("bond_length", 25.2))
    xs: List[float] = []
    ys: List[float] = []
    for m in scene.molecules:
        b = m.bbox(pad=8.0)
        vb = _mol_visual_bbox(m, pad=0.0, label_size=label_size, bond_len=bond_len, include_implicit_h=False)
        xs.extend([min(b[0], vb[0]), max(b[2], vb[2])])
        ys.extend([min(b[1], vb[1]), max(b[3], vb[3])])
    for arr in scene.arrows:
        xs.extend([arr["tail"][0], arr["head"][0]])
        ys.extend([arr["tail"][1], arr["head"][1]])
        if arr.get("center") is not None and arr.get("major_end") is not None and arr.get("angular_size") is not None:
            cx, cy = arr["center"]
            mx, my = arr["major_end"]
            nx_a, ny_a = arr["minor_end"]
            ax, ay = mx - cx, my - cy
            bx, by = nx_a - cx, ny_a - cy
            det = ax * by - ay * bx
            if abs(det) > 1e-6:
                t0 = math.atan2((-(arr["tail"][0] - cx) * ay + (arr["tail"][1] - cy) * ax) / det, ((arr["tail"][0] - cx) * by - (arr["tail"][1] - cy) * bx) / det)
                t1 = math.atan2((-(arr["head"][0] - cx) * ay + (arr["head"][1] - cy) * ax) / det, ((arr["head"][0] - cx) * by - (arr["head"][1] - cy) * bx) / det)
                ang_val = float(arr["angular_size"])
                want_signed = math.radians(-ang_val if det > 0 else ang_val)
                d_pos = (t1 - t0) % (2.0 * math.pi)
                d_neg = d_pos - 2.0 * math.pi
                dt = d_pos if abs(d_pos - want_signed) <= abs(d_neg - want_signed) else d_neg
                for k_s in range(1, 8):
                    t_s = t0 + dt * (k_s / 8.0)
                    xs.append(cx + ax * math.cos(t_s) + bx * math.sin(t_s))
                    ys.append(cy + ay * math.cos(t_s) + by * math.sin(t_s))
        for p1, p2 in arr.get("slash_lines", []):
            xs.extend([p1[0], p2[0]])
            ys.extend([p1[1], p2[1]])
    for fr in scene.frames:
        xs.extend([fr["x0"], fr["x1"]])
        ys.extend([fr["y0"], fr["y1"]])
    for dv in scene.dividers:
        xs.extend([dv["p1"][0], dv["p2"][0]])
        ys.extend([dv["p1"][1], dv["p2"][1]])
    for gr in getattr(scene, "graphics", []):
        if "center" in gr:
            r_g = float(gr.get("radius", 0.0) or 0.0)
            xs.extend([gr["center"][0] - r_g, gr["center"][0] + r_g])
            ys.extend([gr["center"][1] - r_g, gr["center"][1] + r_g])
        if "tip" in gr:
            xs.append(gr["tip"][0])
            ys.append(gr["tip"][1])
        if "p1" in gr and "p2" in gr:
            xs.extend([gr["p1"][0], gr["p2"][0]])
            ys.extend([gr["p1"][1], gr["p2"][1]])
    for cap in scene.captions:
        sz = float(cap.get("size", label_size))
        fc = int(cap.get("face", 0))
        cidx = int(cap.get("color_idx", 3))
        spans = parse_rich_text(
            cap["text"],
            default_color_idx=cidx,
            default_size=sz,
            default_face=fc,
            style=style,
        )
        cb = estimate_spans_bbox(spans, cap["x"], cap["y"], cap.get("justification", "Center"), sz)
        xs.extend([cb[0], cb[2]])
        ys.extend([cb[1], cb[3]])
    if not xs:
        return (0.0, 0.0, 100.0, 100.0)
    return (min(xs) - pad, min(ys) - pad, max(xs) + pad, max(ys) + pad)


_HETERO_PT_SYMS: Dict[int, str] = {
    1: "H", 5: "B", 7: "N", 8: "O", 9: "F",
    14: "Si", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I",
}
_HETERO_VAL_SHELLS: Dict[int, Tuple[int, ...]] = {
    1: (1,), 5: (3,), 6: (4,), 7: (3,), 8: (2,), 9: (1,),
    14: (4,), 15: (3, 5), 16: (2, 4, 6), 17: (1,), 35: (1,), 53: (1,),
}


def scene_heteroatom_label_bounds(
    scene: Any,
    style: Dict[str, Any],
) -> Optional[Tuple[float, float, float, float]]:
    """Compute tight world-space bounds of implicit heteroatom text labels (HO, H2N, OH, etc.) at style label_size."""
    label_size = float(style.get("label_size", 14.0))
    xs: List[float] = []
    ys: List[float] = []

    def _collect_mol(mol: Any) -> None:
        nodes = getattr(mol, "nodes", None) or {}
        if not nodes:
            return
        nbr_xs: Dict[Any, List[float]] = {}
        nbr_pts: Dict[Any, List[Tuple[float, float]]] = {}
        bo_sum: Dict[Any, float] = {}
        deg_map: Dict[Any, int] = {}
        for bd in getattr(mol, "bonds", ()):
            u, v = bd["b"], bd["e"]
            if u in nodes and v in nodes:
                nu, nv = nodes[u], nodes[v]
                nbr_xs.setdefault(u, []).append(float(nv["x"]))
                nbr_xs.setdefault(v, []).append(float(nu["x"]))
                nbr_pts.setdefault(u, []).append((float(nv["x"]), float(nv["y"])))
                nbr_pts.setdefault(v, []).append((float(nu["x"]), float(nu["y"])))
                deg_map[u] = deg_map.get(u, 0) + 1
                deg_map[v] = deg_map.get(v, 0) + 1
                bk = str(bd.get("kind", "") or "").lower()
                bdsp = str(bd.get("display", "") or "").lower()
                if bk not in ("hbond", "dative", "ionic") and bdsp != "dative":
                    ov = float(bd.get("order", 1.0) or 1.0)
                    bo_sum[u] = bo_sum.get(u, 0.0) + ov
                    bo_sum[v] = bo_sum.get(v, 0.0) + ov
        for nid, n in nodes.items():
            if n.get("fragment_data") or n.get("custom_text") or n.get("explicit_label") or n.get("suppress_label"):
                continue
            el = int(n.get("element", 6) or 0)
            sym = _HETERO_PT_SYMS.get(el)
            if not sym:
                continue
            chg = int(n.get("charge", 0) or 0)
            rad = int(n.get("radical", 0) or 0)
            if n.get("num_h") is not None:
                nh = max(0, int(n["num_h"]))
            else:
                sh = _HETERO_VAL_SHELLS.get(el)
                bo = bo_sum.get(nid, 0.0)
                if el == 1 and chg > 0:
                    nh = 0
                elif sh:
                    if chg > 0 and el in (7, 8, 15, 16, 17, 35, 53):
                        tgt = sh[0] + chg
                    elif chg < 0:
                        tgt = max(0, sh[0] + chg)
                    else:
                        tgt = sh[0]
                        for cand in sh:
                            tgt = cand
                            if cand >= bo - 1e-6:
                                break
                    nh = max(0, int(round(tgt - bo - rad)))
                else:
                    nh = 0
            nx, ny = float(n["x"]), float(n["y"])
            if nh > 0:
                h_left = _heteroatom_h_on_left(nx, ny, nbr_xs.get(nid, []), nbr_pts=nbr_pts.get(nid, []))
                if el in (8, 16) and deg_map.get(nid, 0) == 1 and bo_sum.get(nid, 1.0) <= 1.1 and chg == 0:
                    if h_left:
                        xs.extend([nx - 1.15 * label_size, nx + 0.42 * label_size])
                    else:
                        xs.extend([nx - 0.42 * label_size, nx + 1.15 * label_size])
                    ys.extend([ny - 0.37 * label_size, ny + 0.49 * label_size])
                else:
                    h_txt = "H" if nh == 1 else f"H{nh}"
                    lbl = f"{h_txt}{sym}" if h_left else f"{sym}{h_txt}"
                    w_h = max(0.55, len(lbl)) * 0.64 * label_size
                    tx_h = nx + 0.36 * label_size if h_left else nx - 0.36 * label_size
                    if h_left:
                        xs.extend([tx_h - w_h, tx_h])
                    else:
                        xs.extend([tx_h, tx_h + w_h])
                    ys.extend([ny - 0.50 * label_size, ny + 0.50 * label_size])
            else:
                w_h = max(0.55, len(sym) + (1 if chg else 0)) * 0.64 * (0.9 * label_size)
                xs.extend([nx - 0.5 * w_h, nx + 0.5 * w_h])
                ys.extend([ny - 0.45 * label_size, ny + 0.45 * label_size])
        for ch in getattr(mol, "affiliated_assemblies", ()):
            _collect_mol(ch)

    for m in getattr(scene, "molecules", ()):
        _collect_mol(m)
    if not xs:
        return None
    return (min(xs), min(ys), max(xs), max(ys))


def _estimate_rich_width_cjk_aware(spans: List[Dict[str, Any]], default_size: float = 14.0) -> float:
    """Estimate single- or multi-line max width (pt), accounting for bold and CJK/fullwidth glyphs."""
    if not spans:
        return 0.0
    base_w = estimate_spans_width_height(spans, default_size=default_size)[0]
    lines_w: List[float] = [0.0]
    for sp in spans:
        sz = float(sp.get("size", default_size))
        fc = int(sp.get("face", 0))
        script_scale = 0.68 if (fc & 96) else 1.0
        bold_scale = 1.05 if (fc & 1) else 1.0
        parts = str(sp.get("text", "")).split("\n")
        for idx_p, part in enumerate(parts):
            if idx_p > 0:
                lines_w.append(0.0)
            acc = 0.0
            for ch in part:
                cp = ord(ch)
                if cp >= 0x2E80:
                    acc += 1.00 * sz * script_scale
                elif ch in "WM@%":
                    acc += 0.78 * sz * script_scale * bold_scale
                elif ch in "ilI1.,;:!|'()[] ":
                    acc += 0.36 * sz * script_scale * bold_scale
                else:
                    acc += 0.57 * sz * script_scale * bold_scale
            lines_w[-1] += acc
    return max(base_w, max(lines_w, default=0.0))


def _tokenize_rich_paragraph(para: str) -> List[Tuple[str, bool]]:
    """Split a rich-text paragraph into (token, had_space_before) pairs without breaking {...} blocks."""
    tokens: List[Tuple[str, bool]] = []
    n = len(para)
    i = 0
    buf: List[str] = []
    had_space = False
    brace_depth = 0

    def _flush() -> None:
        nonlocal had_space
        if buf:
            tokens.append(("".join(buf), had_space))
            buf.clear()
            had_space = False

    while i < n:
        ch = para[i]
        if ch == "{":
            brace_depth += 1
            buf.append(ch)
            i += 1
            continue
        if ch == "}":
            brace_depth = max(0, brace_depth - 1)
            buf.append(ch)
            i += 1
            continue
        if brace_depth > 0:
            buf.append(ch)
            i += 1
            continue

        if ch in (" ", "\t"):
            _flush()
            while i < n and para[i] in (" ", "\t"):
                i += 1
            had_space = True
            continue

        # Keep ** / * markdown markers attached to adjacent non-space text
        if para.startswith("**", i):
            buf.append("**")
            i += 2
            continue

        cp = ord(ch)
        # CJK / fullwidth characters can break cleanly between characters
        if cp >= 0x2E80:
            if ch in "，。、；：！？）》】」』":
                buf.append(ch)
                _flush()
            else:
                if buf and not (len(buf) == 1 and buf[0] in ("**", "*", "（", "(", "《", "【", "「", "『")):
                    _flush()
                buf.append(ch)
                if ch not in "（《【「『":
                    _flush()
            i += 1
            continue

        buf.append(ch)
        # Allow soft breaks after punctuation / slash separators inside long unspaced formulas
        if ch in (",", ";", "/") and (i + 1 < n) and para[i + 1] not in (" ", "\t", "*", ")", "]", "}"):
            _flush()
        i += 1

    _flush()
    return tokens


def wrap_rich_text(
    text: str,
    max_width_pt: float,
    *,
    size: float = 12.0,
    face: int = 0,
    style: Optional[Dict[str, Any]] = None,
) -> str:
    """Wrap rich-text cleanly to max_width_pt preserving existing newlines, {...} markup, and CJK/word boundaries."""
    raw = str(text or "")
    if not raw or max_width_pt <= 1.0:
        return raw

    def _w(cand: str) -> float:
        sp = parse_rich_text(cand, default_size=size, default_face=face, style=style)
        return _estimate_rich_width_cjk_aware(sp, default_size=size)

    out_lines: List[str] = []
    for para in raw.split("\n"):
        para_s = para.strip()
        if not para_s:
            out_lines.append("")
            continue
        if _w(para_s) <= max_width_pt:
            out_lines.append(para_s)
            continue

        tokens = _tokenize_rich_paragraph(para_s)
        cur = ""
        for tok, sp_before in tokens:
            if not cur:
                cand = tok
            else:
                sep = " " if sp_before else ""
                cand = cur + sep + tok
            if not cur:
                cur = cand
                continue
            if _w(cand) <= max_width_pt:
                cur = cand
            else:
                out_lines.append(cur.rstrip())
                cur = tok.lstrip()
        if cur:
            # Hard-split an overlong single token only if it has no {...} markup
            if _w(cur) > max_width_pt and "{" not in cur and "}" not in cur and "*" not in cur:
                chunk = ""
                for ch in cur:
                    if chunk and _w(chunk + ch) > max_width_pt:
                        out_lines.append(chunk)
                        chunk = ch
                    else:
                        chunk += ch
                if chunk:
                    out_lines.append(chunk)
            else:
                out_lines.append(cur.rstrip())
    return "\n".join(out_lines)


def build_curved_arrow_spec(
    p0: Tuple[float, float],
    p1: Tuple[float, float],
    curvature: float = -0.28,
    *,
    color_idx: int = 3,
    double_headed: bool = False,
    head_type: str = "Full",
    arrow_style: str = "Solid",
    line_type: str = "",
    line_width: Optional[float] = None,
    head_size: int = 1000,
) -> Tuple[Dict[str, Any], Tuple[float, float], Tuple[float, float]]:
    """Build curved <arrow> parameters (Center3D/MajorAxisEnd3D/MinorAxisEnd3D/AngularSize) + apex & normal."""
    dx = p1[0] - p0[0]
    dy = p1[1] - p0[1]
    chord = math.hypot(dx, dy) or 1.0
    ux, uy = dx / chord, dy / chord
    # Outward screen-left normal: for left->right (1, 0), (ux, uy) gives nx=0, ny=-1 (upward arch for curvature > 0)
    nx, ny = uy, -ux
    mx = 0.5 * (p0[0] + p1[0])
    my = 0.5 * (p0[1] + p1[1])
    h = curvature * chord
    apex = (mx + h * nx, my + h * ny)
    sgn_h = 1.0 if h >= 0 else -1.0
    out_dir = (sgn_h * nx, sgn_h * ny)

    if abs(h) < 0.5:
        arr = {
            "tail": p0,
            "head": p1,
            "color_idx": color_idx,
            "head_type": head_type,
            "tail_type": head_type if double_headed else "",
            "arrow_style": arrow_style,
            "line_type": line_type,
            "line_width": line_width,
            "head_size": head_size,
        }
        return arr, apex, out_dir

    r = ((0.5 * chord) ** 2 + h ** 2) / (2.0 * abs(h))
    cx = mx + (h - sgn_h * r) * nx
    cy = my + (h - sgn_h * r) * ny
    # Exact full-range half-sweep (handles both |curvature| <= 0.5 and |curvature| > 0.5 without sign flip)
    theta_half = math.atan2(0.5 * chord, r - abs(h))
    sweep_deg = 2.0 * math.degrees(theta_half)
    # Walking p0 -> apex -> p1: h > 0 bows toward screen-left (uy, -ux) -> CW sweep (negative AngularSize);
    # h < 0 bows toward screen-right (-uy, ux) -> CCW sweep (positive AngularSize).
    ang_size = -sweep_deg if h > 0 else sweep_deg
    # Guarantee out_dir points strictly outward from arc center through drawn apex (convex exterior normal)
    odx, ody = apex[0] - cx, apex[1] - cy
    od_len = math.hypot(odx, ody)
    if od_len > 1e-6:
        out_dir = (odx / od_len, ody / od_len)
    arr = {
        "tail": p0,
        "head": p1,
        "center": (cx, cy),
        "major_end": (cx + r, cy),
        "minor_end": (cx, cy + r),
        "angular_size": round(ang_size, 2),
        "color_idx": color_idx,
        "head_type": head_type,
        "tail_type": head_type if double_headed else "",
        "arrow_style": arrow_style,
        "line_type": line_type,
        "line_width": line_width,
        "head_size": head_size,
    }
    return arr, apex, out_dir


def make_no_go_slashes(
    tail: Tuple[float, float],
    head: Tuple[float, float],
    size: float = 6.5,
) -> List[Tuple[Tuple[float, float], Tuple[float, float]]]:
    """Return two crossed 'X' line segments centered on an arrow midpoint in its local (ux, uy)/(nx, ny) frame."""
    # Cap cross half-height cleanly (~6.5-7.2 pt) so it remains crisp without crowding reagent labels.
    sz = max(4.0, min(7.2, float(size)))
    mx = 0.5 * (tail[0] + head[0])
    my = 0.5 * (tail[1] + head[1])
    dx, dy = head[0] - tail[0], head[1] - tail[1]
    L = math.hypot(dx, dy)
    if L > 1e-6:
        ux, uy = dx / L, dy / L
    else:
        ux, uy = 1.0, 0.0
    nx, ny = -uy, ux
    return [
        ((mx - sz * ux - sz * nx, my - sz * uy - sz * ny), (mx + sz * ux + sz * nx, my + sz * uy + sz * ny)),
        ((mx - sz * ux + sz * nx, my - sz * uy + sz * ny), (mx + sz * ux - sz * nx, my + sz * uy - sz * ny)),
    ]


def build_reaction_arrow_dicts(
    conn: Dict[str, Any],
    tail_pt: Tuple[float, float],
    head_pt: Tuple[float, float],
    style: Dict[str, Any],
) -> List[Dict[str, Any]]:
    """Build 1 or 2 arrow dicts supporting forward, equilibrium, unequal_equilibrium, resonance, retro, failed, and dashed."""
    raw_style = str(
        conn.get("arrow_type")
        or conn.get("style")
        or conn.get("arrow_style")
        or "solid"
    ).strip().lower().replace("-", "_")
    if raw_style in ("", "auto", "forward"):
        raw_style = "solid"
    elif raw_style in ("retro", "retrosynthesis"):
        raw_style = "retrosynthetic"
    elif raw_style == "failed":
        raw_style = "no_go"

    acol = _resolve_col(conn.get("color", "fg"), style, default=3)
    lw = float(conn.get("line_width", 1.5))

    if raw_style in ("unequal_equilibrium", "equilibrium_right", "equilibrium_left"):
        dx, dy = head_pt[0] - tail_pt[0], head_pt[1] - tail_pt[1]
        length = math.hypot(dx, dy) or 1.0
        nx, ny = dy / length, -dx / length
        sep = 0.5 * float(conn.get("equilibrium_gap_pt", 3.2))
        ratio = max(0.35, min(0.85, float(conn.get("ratio", conn.get("equilibrium_ratio", 0.58)))))
        inset = 0.5 * (1.0 - ratio)
        bias_raw = str(conn.get("bias") or "").strip().lower()
        favor_left = (raw_style == "equilibrium_left") or (raw_style == "unequal_equilibrium" and bias_raw == "left")
        ltype = "Dashed" if conn.get("dashed") else ""
        if favor_left:
            top_tail = (tail_pt[0] + dx * inset + nx * sep, tail_pt[1] + dy * inset + ny * sep)
            top_head = (head_pt[0] - dx * inset + nx * sep, head_pt[1] - dy * inset + ny * sep)
            bot_tail = (head_pt[0] - nx * sep, head_pt[1] - ny * sep)
            bot_head = (tail_pt[0] - nx * sep, tail_pt[1] - ny * sep)
        else:
            top_tail = (tail_pt[0] + nx * sep, tail_pt[1] + ny * sep)
            top_head = (head_pt[0] + nx * sep, head_pt[1] + ny * sep)
            bot_tail = (head_pt[0] - dx * inset - nx * sep, head_pt[1] - dy * inset - ny * sep)
            bot_head = (tail_pt[0] + dx * inset - nx * sep, tail_pt[1] + dy * inset - ny * sep)
        return [
            {
                "tail": top_tail,
                "head": top_head,
                "color_idx": acol,
                "head_type": "HalfLeft",
                "tail_type": "",
                "line_type": ltype,
                "line_width": lw,
            },
            {
                "tail": bot_tail,
                "head": bot_head,
                "color_idx": acol,
                "head_type": "HalfLeft",
                "tail_type": "",
                "line_type": ltype,
                "line_width": lw,
            },
        ]

    if raw_style in ("resonance", "double_headed"):
        return [
            {
                "tail": tail_pt,
                "head": head_pt,
                "color_idx": acol,
                "head_type": "Full",
                "tail_type": "Full",
                "line_type": "Dashed" if conn.get("dashed") else "",
                "line_width": lw,
            }
        ]

    from .scene_graph import build_arrow_dicts as _base_build_arrow_dicts

    conn_eff = dict(conn)
    conn_eff["style"] = raw_style
    return _base_build_arrow_dicts(conn_eff, tail_pt, head_pt, style)


_SOFT_HIGHLIGHT_NAMED: Dict[str, str] = {
    "amber": "#FDE68A",
    "yellow": "#FDE68A",
    "gold": "#FDE68A",
    "blue": "#BAE6FD",
    "sky": "#BAE6FD",
    "cyan": "#BAE6FD",
    "rose": "#FECDD3",
    "pink": "#FECDD3",
    "red": "#FECDD3",
    "green": "#BBF7D0",
    "mint": "#BBF7D0",
    "purple": "#DDD6FE",
    "lavender": "#DDD6FE",
    "peach": "#FFCCB2",
}


def _soft_highlight_color_idx(
    color_spec: Any,
    opacity: float,
    style: Dict[str, Any],
    *,
    default_hex: str = "#FDE68A",
) -> Tuple[int, str]:
    """Resolve a soft translucent highlight color into (color_idx, hex), blending dark hues over white."""
    op = max(0.05, min(1.0, float(opacity)))
    raw_hex: Optional[str] = None
    if isinstance(color_spec, str) and color_spec.strip():
        cs = color_spec.strip()
        raw_hex = _normalize_hex_color(cs)
        if raw_hex is None:
            raw_hex = _SOFT_HIGHLIGHT_NAMED.get(cs.lower())
        if raw_hex is None:
            colors_map = style.get("colors") or {}
            if cs in colors_map:
                raw_hex = _normalize_hex_color(str(colors_map[cs]))
            else:
                for ck, cv in colors_map.items():
                    if str(ck).lower() == cs.lower():
                        raw_hex = _normalize_hex_color(str(cv))
                        break
    if raw_hex is None:
        raw_hex = default_hex

    r = int(raw_hex[1:3], 16)
    g = int(raw_hex[3:5], 16)
    b = int(raw_hex[5:7], 16)
    lum = 0.299 * r + 0.587 * g + 0.114 * b
    # Dark saturated colors are alpha-composited over white at `opacity` so black bonds remain crisp;
    # already-pastel highlight hexes (#FDE68A, #BAE6FD, #FECDD3) stay verbatim.
    if lum < 185.0 and op < 0.99:
        r = max(0, min(255, int(round(r * op + 255.0 * (1.0 - op)))))
        g = max(0, min(255, int(round(g * op + 255.0 * (1.0 - op)))))
        b = max(0, min(255, int(round(b * op + 255.0 * (1.0 - op)))))
        eff_hex = f"#{r:02X}{g:02X}{b:02X}"
    else:
        eff_hex = raw_hex
    cidx = _resolve_col(eff_hex, style, default=12)
    return cidx, eff_hex


def _resolve_mol_atom_ref(mol: AssembledMolecule, ref: Any) -> Optional[str]:
    """Resolve an atom index (0-based int), atom ID, scaffold role, or unique element symbol inside mol."""
    if ref is None or isinstance(ref, bool):
        return None
    if isinstance(ref, int):
        if mol.ir is not None and 0 <= ref < len(mol.ir.atoms):
            cid = mol.ir.atoms[ref].id
            if cid in mol.nodes:
                return cid
        node_keys = list(mol.nodes.keys())
        if 0 <= ref < len(node_keys):
            return node_keys[ref]
        return None
    s = str(ref).strip()
    if not s:
        return None
    if s.isdigit():
        idx_i = int(s)
        aid_i = _resolve_mol_atom_ref(mol, idx_i)
        if aid_i:
            return aid_i
    found = _find_atom_id(mol, s)
    if found and found in mol.nodes:
        return found
    # Fallback: match unique element symbol (e.g. "O", "N", "Br", "Pd")
    if mol.ir is not None:
        el_hits = [a.id for a in mol.ir.atoms if a.id in mol.nodes and a.element == s]
        if len(el_hits) == 1:
            return el_hits[0]
    return None


def _find_mol_rings(mol: AssembledMolecule) -> List[List[str]]:
    """Return deduplicated chordless rings (size 3..8) in mol ordered by scaffold / aromatic / 6-5 priority."""
    nodes = mol.nodes
    if not nodes or not mol.bonds:
        return []
    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    b_ord: Dict[Tuple[str, str], float] = {}
    for bd in mol.bonds:
        u, v = bd["b"], bd["e"]
        if u in adj and v in adj:
            if v not in adj[u]:
                adj[u].append(v)
            if u not in adj[v]:
                adj[v].append(u)
            ov = float(bd.get("order", 1.0) or 1.0)
            b_ord[(u, v)] = ov
            b_ord[(v, u)] = ov

    seen: set = set()
    ranked: List[Tuple[Tuple[int, int, int, int], List[str]]] = []
    # Prefer sugar scaffold core rings first so ring index 0 is intuitive
    for sm in getattr(mol, "scaffold_matches", ()) or ():
        cids = [aid for aid in getattr(sm, "core_atom_ids", ()) if aid in nodes]
        if len(cids) >= 3:
            fs = frozenset(cids)
            if fs not in seen:
                seen.add(fs)
                ranked.append(((2, 1, 1 if len(cids) in (5, 6) else 0, -len(cids)), cids))

    for bd in mol.bonds:
        u, v = bd["b"], bd["e"]
        if u not in adj or v not in adj:
            continue
        for cyc in find_bond_rings(u, v, adj, max_ring_size=8):
            fs = frozenset(cyc)
            if fs in seen:
                continue
            seen.add(fs)
            rk = len(cyc)
            pi_cnt = sum(
                1 for k in range(rk)
                if b_ord.get((cyc[k], cyc[(k + 1) % rk]), 1.0) >= 1.4
            )
            is_arom = 1 if (rk == 6 and pi_cnt >= 3) or (rk == 5 and pi_cnt >= 2) else 0
            is_56 = 1 if rk in (5, 6) else 0
            ranked.append(((1, is_arom, is_56, -rk), list(cyc)))

    ranked.sort(key=lambda item: item[0], reverse=True)
    return [r for _, r in ranked]


def apply_molecule_highlights(
    mol: AssembledMolecule,
    highlight_atoms: Any,
    highlight_rings: Any,
    style: Dict[str, Any],
    bond_len: float,
) -> None:
    """Attach low-Z soft translucent highlight halos behind requested atoms and rings on mol."""
    if not mol.nodes:
        return

    existing_keys = {
        (round(float(h.cx), 2), round(float(h.cy), 2), round(float(h.radius), 2), int(h.color_idx))
        for h in mol.halos
    }

    def _add_halo(cx: float, cy: float, radius: float, cidx: int, hex_c: str, opacity: float, extra: Optional[Dict[str, Any]] = None) -> None:
        key = (round(cx, 2), round(cy, 2), round(radius, 2), int(cidx))
        if key in existing_keys:
            return
        existing_keys.add(key)
        hl = AtomHaloGraphic(cx=cx, cy=cy, radius=radius, color_idx=cidx)
        hl.opacity = float(opacity)  # type: ignore[attr-defined]
        hl.color_hex = hex_c  # type: ignore[attr-defined]
        if extra:
            for ek, ev in extra.items():
                setattr(hl, ek, ev)
        mol.halos.append(hl)

    # 1. highlight_atoms: list[int|str|dict] | dict
    if highlight_atoms is not None:
        atom_entries: List[Tuple[Any, Any, float, float]] = []  # (ref, color, radius_bl, opacity)
        if isinstance(highlight_atoms, dict):
            if "atoms" in highlight_atoms or "atom" in highlight_atoms:
                col_g = highlight_atoms.get("color", "#FDE68A")
                rad_g = float(highlight_atoms.get("radius_bl", 0.40))
                op_g = float(highlight_atoms.get("opacity", 0.30))
                raw_list = highlight_atoms.get("atoms")
                if raw_list is None and highlight_atoms.get("atom") is not None:
                    raw_list = [highlight_atoms["atom"]]
                for ref in (raw_list or ()):
                    atom_entries.append((ref, col_g, rad_g, op_g))
            else:
                for k_ref, v_spec in highlight_atoms.items():
                    if isinstance(v_spec, dict):
                        atom_entries.append((
                            k_ref,
                            v_spec.get("color", "#FDE68A"),
                            float(v_spec.get("radius_bl", 0.40)),
                            float(v_spec.get("opacity", 0.30)),
                        ))
                    else:
                        atom_entries.append((k_ref, v_spec or "#FDE68A", 0.40, 0.30))
        elif isinstance(highlight_atoms, (list, tuple)):
            for entry in highlight_atoms:
                if isinstance(entry, dict):
                    col_e = entry.get("color", "#FDE68A")
                    rad_e = float(entry.get("radius_bl", 0.40))
                    op_e = float(entry.get("opacity", 0.30))
                    if entry.get("atoms") is not None:
                        for sub_r in entry["atoms"]:
                            atom_entries.append((sub_r, col_e, rad_e, op_e))
                    else:
                        ref_e = entry.get("atom", entry.get("atom_id", entry.get("id", entry.get("target"))))
                        if ref_e is not None:
                            atom_entries.append((ref_e, col_e, rad_e, op_e))
                else:
                    atom_entries.append((entry, "#FDE68A", 0.40, 0.30))

        for ref, col_a, rad_bl, op_a in atom_entries:
            aid = _resolve_mol_atom_ref(mol, ref)
            if not aid or aid not in mol.nodes:
                continue
            nd = mol.nodes[aid]
            cidx, hex_c = _soft_highlight_color_idx(col_a, op_a, style, default_hex="#FDE68A")
            _add_halo(float(nd["x"]), float(nd["y"]), rad_bl * bond_len, cidx, hex_c, op_a, {"kind": "atom", "atom_id": aid})

    # 2. highlight_rings: list[int|str|dict] | dict
    if highlight_rings is not None:
        rings = _find_mol_rings(mol)
        ring_specs: List[Tuple[List[str], Any, float, float]] = []

        def _resolve_ring_ref(rref: Any) -> List[List[str]]:
            if isinstance(rref, int) and not isinstance(rref, bool):
                return [rings[rref]] if 0 <= rref < len(rings) else []
            if isinstance(rref, str):
                rs = rref.strip().lower()
                if not rs or rs in ("primary", "first", "0"):
                    return [rings[0]] if rings else []
                if rs == "all":
                    return list(rings)
                if rs.isdigit():
                    ri = int(rs)
                    return [rings[ri]] if 0 <= ri < len(rings) else []
                if rs in ("sugar", "pyranose", "furanose"):
                    for sm in getattr(mol, "scaffold_matches", ()) or ():
                        pk = str(getattr(sm, "plugin_name", "") or "").lower()
                        if rs == "sugar" and pk in ("pyranose", "furanose"):
                            return [[a for a in sm.core_atom_ids if a in mol.nodes]]
                        if pk == rs:
                            return [[a for a in sm.core_atom_ids if a in mol.nodes]]
                    return [rings[0]] if rings else []
                if rs == "aromatic":
                    b_o = {(bd["b"], bd["e"]): float(bd.get("order", 1.0) or 1.0) for bd in mol.bonds}
                    b_o.update({(bd["e"], bd["b"]): float(bd.get("order", 1.0) or 1.0) for bd in mol.bonds})
                    ar = [
                        r for r in rings
                        if sum(1 for k in range(len(r)) if b_o.get((r[k], r[(k + 1) % len(r)]), 1.0) >= 1.4) >= 2
                    ]
                    return ar[:1] if ar else ([rings[0]] if rings else [])
                # Atom belonging to a ring
                aid_r = _resolve_mol_atom_ref(mol, rref)
                if aid_r:
                    for r in rings:
                        if aid_r in r:
                            return [r]
            return []

        if isinstance(highlight_rings, dict):
            col_r = highlight_rings.get("color", "#FDE68A")
            op_r = float(highlight_rings.get("opacity", 0.30))
            rsc_r = float(highlight_rings.get("radius_scale", 1.02))
            if highlight_rings.get("atoms"):
                r_ids = [a for a in (_resolve_mol_atom_ref(mol, x) for x in highlight_rings["atoms"]) if a]
                if len(r_ids) >= 3:
                    ring_specs.append((r_ids, col_r, rsc_r, op_r))
            elif highlight_rings.get("rings") is not None or highlight_rings.get("ring") is not None:
                raw_rs = highlight_rings.get("rings")
                if raw_rs is None:
                    raw_rs = [highlight_rings["ring"]]
                for rr in raw_rs:
                    for matched_r in _resolve_ring_ref(rr):
                        ring_specs.append((matched_r, col_r, rsc_r, op_r))
            else:
                for k_r, v_r in highlight_rings.items():
                    col_k = v_r.get("color", "#FDE68A") if isinstance(v_r, dict) else (v_r or "#FDE68A")
                    op_k = float(v_r.get("opacity", 0.30)) if isinstance(v_r, dict) else 0.30
                    rsc_k = float(v_r.get("radius_scale", 1.02)) if isinstance(v_r, dict) else 1.02
                    for matched_r in _resolve_ring_ref(k_r):
                        ring_specs.append((matched_r, col_k, rsc_k, op_k))
        elif isinstance(highlight_rings, (list, tuple)):
            for entry in highlight_rings:
                if isinstance(entry, dict):
                    col_e = entry.get("color", "#FDE68A")
                    op_e = float(entry.get("opacity", 0.30))
                    rsc_e = float(entry.get("radius_scale", 1.02))
                    if entry.get("atoms"):
                        r_ids = [a for a in (_resolve_mol_atom_ref(mol, x) for x in entry["atoms"]) if a]
                        if len(r_ids) >= 3:
                            ring_specs.append((r_ids, col_e, rsc_e, op_e))
                    else:
                        rref_e = entry.get("ring", entry.get("index", 0))
                        for matched_r in _resolve_ring_ref(rref_e):
                            ring_specs.append((matched_r, col_e, rsc_e, op_e))
                else:
                    for matched_r in _resolve_ring_ref(entry):
                        ring_specs.append((matched_r, "#FDE68A", 1.02, 0.30))

        for r_ids, col_r, rsc_r, op_r in ring_specs:
            pts_r = [(float(mol.nodes[a]["x"]), float(mol.nodes[a]["y"])) for a in r_ids if a in mol.nodes]
            if len(pts_r) < 3:
                continue
            rcx = sum(p[0] for p in pts_r) / float(len(pts_r))
            rcy = sum(p[1] for p in pts_r) / float(len(pts_r))
            r_mean = sum(math.hypot(p[0] - rcx, p[1] - rcy) for p in pts_r) / float(len(pts_r))
            rad_r = max(0.55 * bond_len, r_mean * rsc_r)
            cidx, hex_c = _soft_highlight_color_idx(col_r, op_r, style, default_hex="#FDE68A")
            _add_halo(rcx, rcy, rad_r, cidx, hex_c, op_r, {"kind": "ring", "ring_points": pts_r})


def ensure_failed_arrow_label_clearance(
    scene: Any,
    style: Optional[Dict[str, Any]] = None,
    *,
    min_above_gap_pt: float = 9.5,
    min_below_gap_pt: float = 6.5,
) -> None:
    """Ensure captions above/below failed-reaction arrows stay cleanly clear of the X cross strokes (idempotent)."""
    arrows = getattr(scene, "arrows", None) or []
    captions = getattr(scene, "captions", None) or []
    if not arrows or not captions:
        return
    st = style if style is not None else (getattr(scene, "style", None) or {})
    label_size = float(st.get("label_size", 14.0))

    failed_boxes: List[Tuple[float, float, float, float, float]] = []  # (x0, y0, x1, y1, mid_y)
    for arr in arrows:
        slashes = list(arr.get("slash_lines") or [])
        nogo_v = str(arr.get("no_go") or "").strip().lower()
        if not slashes and nogo_v == "cross":
            slashes = make_no_go_slashes(arr["tail"], arr["head"])
        if not slashes:
            continue
        xs_s = [pt[0] for seg in slashes for pt in seg]
        ys_s = [pt[1] for seg in slashes for pt in seg]
        if not xs_s:
            continue
        # Account for 1.6 pt stroke half-width
        stroke_half = 0.85
        tx, ty = arr["tail"]
        hx, hy = arr["head"]
        x_lo = min(min(xs_s) - 6.0, min(tx, hx))
        x_hi = max(max(xs_s) + 6.0, max(tx, hx))
        y_top = min(ys_s) - stroke_half
        y_bot = max(ys_s) + stroke_half
        mid_y = 0.5 * (y_top + y_bot)
        failed_boxes.append((x_lo, y_top, x_hi, y_bot, mid_y))

    if not failed_boxes:
        return

    for cap in captions:
        txt = cap.get("text")
        if not txt:
            continue
        csz = float(cap.get("size", label_size))
        cface = int(cap.get("face", 0))
        ccol = int(cap.get("color_idx", 3))
        just = str(cap.get("justification", "Center"))
        spans = parse_rich_text(txt, default_color_idx=ccol, default_size=csz, default_face=cface, style=st)
        cx0, cy0, cx1, cy1 = estimate_spans_bbox(spans, float(cap["x"]), float(cap["y"]), just, csz)
        # Account for subscript descenders (e.g. "+ H2O") extending slightly below standard alphabetic bbox
        has_sub = any(int(sp.get("face", 0)) & 32 for sp in spans)
        eff_cy1 = cy1 + (0.14 * csz if has_sub else 0.0)
        cap_mid_y = 0.5 * (cy0 + eff_cy1)
        for fx0, fy_top, fx1, fy_bot, fmid_y in failed_boxes:
            if cx1 < fx0 or cx0 > fx1:
                continue
            if abs(cap_mid_y - fmid_y) > 48.0:
                continue
            if cap_mid_y < fmid_y:
                gap = fy_top - eff_cy1
                if gap < min_above_gap_pt:
                    shift_up = min_above_gap_pt - gap
                    cap["y"] = float(cap["y"]) - shift_up
                    cy0 -= shift_up
                    eff_cy1 -= shift_up
                    cap_mid_y -= shift_up
            else:
                gap = cy0 - fy_bot
                if gap < min_below_gap_pt:
                    shift_dn = min_below_gap_pt - gap
                    cap["y"] = float(cap["y"]) + shift_dn
                    cy0 += shift_dn
                    eff_cy1 += shift_dn
                    cap_mid_y += shift_dn


def _find_bond_pair(mol: Any, bond_spec: Any) -> Optional[Tuple[str, str]]:
    """Resolve an explicit [u, v] atom pair or semantic 'triple' / 'double' / 'carbonyl' bond on an AssembledMolecule."""
    if isinstance(bond_spec, (list, tuple)) and len(bond_spec) == 2:
        u, v = str(bond_spec[0]), str(bond_spec[1])
        if u in mol.nodes and v in mol.nodes:
            return (u, v)
        return None
    if isinstance(bond_spec, str):
        kind_b = bond_spec.lower()
        for bd in mol.bonds:
            u, v = bd["b"], bd["e"]
            if u not in mol.nodes or v not in mol.nodes:
                continue
            ord_v = float(bd.get("order", 1.0))
            if kind_b == "triple" and ord_v >= 2.5:
                return (u, v)
            if kind_b == "double" and 1.8 <= ord_v <= 2.2:
                return (u, v)
            if kind_b == "carbonyl" and ord_v >= 1.8:
                els = {mol.nodes[u].get("element"), mol.nodes[v].get("element")}
                if els == {6, 8}:
                    return (u, v)
    return None


def _find_atom_id(mol: Any, atom_key: str) -> Optional[str]:
    """Resolve an explicit atom ID, scaffold role (C1..C6, O4, O5), or unique suffix inside an AssembledMolecule."""
    if not atom_key:
        return None
    if atom_key in mol.nodes:
        return atom_key
    if atom_key in ("anomeric", "quaternary_anomeric", "C1", "C2", "C3", "C4", "C5", "C6", "O4", "O5"):
        role_want = "C1" if atom_key in ("anomeric", "quaternary_anomeric") else atom_key
        for mt in getattr(mol.ir, "motifs", []):
            tid = mt.atom_map.get(role_want)
            if tid and tid in mol.nodes:
                return tid
        for sm in getattr(mol, "scaffold_matches", ()) or ():
            tid = getattr(sm, "atom_map", {}).get(role_want)
            if tid and tid in mol.nodes:
                return tid
        if atom_key == "anomeric":
            for k, nd in mol.nodes.items():
                if nd.get("charge", 0) > 0:
                    return k
        from ..scaffolds import default_scaffold_registry
        for _, sm in default_scaffold_registry().match_all(mol.ir):
            tid = sm.atom_map.get(role_want)
            if tid and tid in mol.nodes:
                return tid
    for k in mol.nodes:
        if k == atom_key or k.endswith(f"_{atom_key}") or k.endswith(f".{atom_key}"):
            return k
    return None


def _find_fallback_oxaring_edge(
    mol: AssembledMolecule,
    *,
    side: str = "left",
) -> Optional[Tuple[str, str]]:
    """Fallback for bare THP/glycal/THF rings without scaffold tags: pick the side-most C-C ring edge."""
    nodes = mol.nodes
    if not nodes:
        return None
    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    for bd in mol.bonds:
        u, v = bd["b"], bd["e"]
        if u in adj and v in adj:
            adj[u].append(v)
            adj[v].append(u)
    o_ring_atoms: Optional[List[str]] = None
    for target_len in (6, 5):
        for nid in sorted(nodes):
            if int(nodes[nid].get("element", 6)) != 8:
                continue
            stack: List[List[str]] = [[nid]]
            while stack:
                path = stack.pop()
                if len(path) == target_len:
                    if nid in adj[path[-1]]:
                        if all(int(nodes[a].get("element", 6)) == 6 for a in path[1:]):
                            o_ring_atoms = path
                            break
                    continue
                for nxt in adj[path[-1]]:
                    if nxt not in path and int(nodes[nxt].get("element", 6)) == 6:
                        stack.append(path + [nxt])
            if o_ring_atoms:
                break
        if o_ring_atoms:
            break
    if not o_ring_atoms:
        return None
    n_r = len(o_ring_atoms)
    o_id = o_ring_atoms[0]
    ring_cx = sum(float(nodes[a]["x"]) for a in o_ring_atoms) / float(n_r)
    want_right = str(side).lower() == "right"
    cands: List[Tuple[float, float, Tuple[str, str]]] = []
    for i in range(1, n_r - 1):
        u, v = o_ring_atoms[i], o_ring_atoms[i + 1]
        if u == o_id or v == o_id:
            continue
        nu, nv = nodes[u], nodes[v]
        dx = float(nv["x"]) - float(nu["x"])
        dy = float(nv["y"]) - float(nu["y"])
        L = math.hypot(dx, dy)
        if L < 1e-4:
            continue
        vert_frac = abs(dy) / L
        if vert_frac < 0.25:
            continue
        mx = 0.5 * (float(nu["x"]) + float(nv["x"]))
        # Strictly require edge to lie on the requested exterior side of the ring centroid
        if want_right and mx <= ring_cx + 1e-3:
            continue
        if (not want_right) and mx >= ring_cx - 1e-3:
            continue
        adj_o_pen = 1.0 if (o_id in adj[u] or o_id in adj[v]) else 0.0
        side_key = -mx if want_right else mx
        cands.append((side_key, adj_o_pen, (u, v)))
    if not cands:
        return None
    cands.sort(key=lambda t: (t[0], t[1]))
    return cands[0][2]


def markush_protect_to_annotation(spec: Any, mol_idx: int = 0) -> Optional[Dict[str, Any]]:
    """Convert first-class markush_protect (str like '(OR)n' or dict) into a markush_pg annotation dict."""
    if spec is None:
        return None
    if isinstance(spec, str):
        lbl = spec.strip()
        if not lbl:
            return None
        return {
            "kind": "markush_pg",
            "mol": int(mol_idx),
            "label": lbl,
            "bond": ("C4", "C3"),
            "side": "left",
        }
    if isinstance(spec, dict):
        lbl = str(spec.get("label", "(OR)n") or "").strip()
        if not lbl:
            return None
        out: Dict[str, Any] = {
            "kind": "markush_pg",
            "mol": int(spec.get("mol", mol_idx)),
            "label": lbl,
            "bond": tuple(spec.get("bond", ("C4", "C3"))),
            "side": str(spec.get("side", "left") or "left"),
        }
        for opt_k in ("length_bl", "color", "dy_bl", "keep_positions"):
            if opt_k in spec and spec[opt_k] is not None:
                out[opt_k] = spec[opt_k]
        return out
    return None


_BRACKET_CHARGE_ALIASES: Dict[str, str] = {
    "ts": "\u2021",
    "double_dagger": "\u2021",
    "dagger": "\u2021",
    ".": "\u00b7",
    "rad": "\u00b7",
    "radical": "\u00b7",
}


def _normalize_bracket_charge(raw: Optional[str]) -> str:
    s = str(raw or "").strip()
    if not s:
        return ""
    return _BRACKET_CHARGE_ALIASES.get(s.lower(), s)


def resolve_bracket_spec(source: Any) -> Optional[Dict[str, Any]]:
    """Resolve first-class bracketed / bracket / bracket_charge / bracket_style into a normalized dict or None."""
    if source is None:
        return None
    if isinstance(source, dict):
        bracketed = source.get("bracketed")
        bracket = source.get("bracket")
        bracket_charge = source.get("bracket_charge")
        bracket_style = source.get("bracket_style")
    else:
        bracketed = getattr(source, "bracketed", None)
        bracket = getattr(source, "bracket", None)
        bracket_charge = getattr(source, "bracket_charge", None)
        bracket_style = getattr(source, "bracket_style", None)

    if bracketed is False:
        return None

    enabled = bool(bracketed is True)
    style_raw = str(bracket_style or "").strip().lower()
    charge_raw = str(bracket_charge or "").strip()
    sub_raw = ""
    color_spec: Any = "fg"
    pad_x: Optional[float] = None
    pad_y: Optional[float] = None
    lip_size: float = 60.0
    line_width: Optional[float] = None

    if isinstance(bracket, bool):
        if bracket is False and bracketed is not True:
            return None
        enabled = enabled or bracket
    elif isinstance(bracket, str):
        bs = bracket.strip()
        if bs:
            enabled = True
            if bs.lower() in ("square", "round"):
                if not style_raw:
                    style_raw = bs.lower()
            elif not charge_raw:
                charge_raw = bs
    elif isinstance(bracket, dict):
        if bracket.get("enabled") is False and bracketed is not True:
            return None
        enabled = True
        if not style_raw:
            style_raw = str(bracket.get("bracket_style") or bracket.get("style") or "").strip().lower()
        if not charge_raw:
            charge_raw = str(bracket.get("charge") or bracket.get("superscript") or "").strip()
        sub_raw = str(bracket.get("subscript") or "").strip()
        if bracket.get("color") is not None:
            color_spec = bracket["color"]
        if bracket.get("pad_pt") is not None:
            pad_x = float(bracket["pad_pt"])
            pad_y = float(bracket["pad_pt"])
        if bracket.get("pad_x") is not None:
            pad_x = float(bracket["pad_x"])
        if bracket.get("pad_y") is not None:
            pad_y = float(bracket["pad_y"])
        if bracket.get("lip_size") is not None:
            lip_size = float(bracket["lip_size"])
        if bracket.get("line_width") is not None:
            line_width = float(bracket["line_width"])

    if not enabled and bracketed is None and charge_raw:
        enabled = True
    if not enabled:
        return None

    btype = "Round" if style_raw == "round" else "Square"
    return {
        "style": btype,
        "charge": _normalize_bracket_charge(charge_raw),
        "subscript": sub_raw,
        "color": color_spec,
        "pad_x": float(pad_x) if pad_x is not None else (8.5 if btype == "Round" else 7.0),
        "pad_y": float(pad_y) if pad_y is not None else 5.0,
        "lip_size": lip_size,
        "line_width": line_width,
    }


def apply_molecule_bracket(
    mol: AssembledMolecule,
    bracket_spec: Optional[Dict[str, Any]],
    style: Dict[str, Any],
) -> None:
    """Attach native CDXML Square/Round brackets + optional top-right charge/TS symbol around VisualFrame.ink_bbox."""
    if not bracket_spec:
        return
    if any(gr.get("_source") == "mol_bracket" for gr in getattr(mol, "graphics", ())):
        return

    vf = compute_visual_frame(mol, style, include_implicit_h=True)
    ix0, iy0, ix1, iy1 = vf.ink_bbox
    bstyle = str(bracket_spec.get("style", "Square"))
    pad_x = float(bracket_spec.get("pad_x", 8.5 if bstyle == "Round" else 7.0))
    pad_y = float(bracket_spec.get("pad_y", 5.0))
    bx0 = ix0 - pad_x
    by0 = iy0 - pad_y
    bx1 = ix1 + pad_x
    by1 = iy1 + pad_y

    bcol = _resolve_col(bracket_spec.get("color", "fg"), style, default=3)
    lip_sz = float(bracket_spec.get("lip_size", 60.0))
    lw = (
        float(bracket_spec["line_width"])
        if bracket_spec.get("line_width") is not None
        else float(style.get("line_width", 1.59))
    )

    mol.graphics.append({
        "kind": "bracket",
        "bracket_type": bstyle,
        "p1": (bx0, by1),
        "p2": (bx0, by0),
        "color_idx": bcol,
        "lip_size": lip_sz,
        "line_width": lw,
        "_source": "mol_bracket",
    })
    mol.graphics.append({
        "kind": "bracket",
        "bracket_type": bstyle,
        "p1": (bx1, by0),
        "p2": (bx1, by1),
        "color_idx": bcol,
        "lip_size": lip_sz,
        "line_width": lw,
        "_source": "mol_bracket",
    })

    label_size = float(style.get("label_size", 14.0))
    chg_s = str(bracket_spec.get("charge") or "").strip()
    if chg_s:
        mol.captions.append({
            "text": chg_s if chg_s.startswith("^") else f"^{{{chg_s}}}",
            "x": bx1 + 3.5,
            "y": by0 + 0.68 * label_size,
            "justification": "Left",
            "color_idx": bcol,
            "size": label_size,
        })
    sub_s = str(bracket_spec.get("subscript") or "").strip()
    if sub_s:
        mol.captions.append({
            "text": sub_s if sub_s.startswith("_") else f"_{{{sub_s}}}",
            "x": bx1 + 3.5,
            "y": by1 - 2.0,
            "justification": "Left",
            "color_idx": bcol,
            "size": label_size,
        })


def _normalize_flip_label_requests(flip_specs: Any, edits: Any = None) -> List[Tuple[str, str]]:
    """Normalize flip_label specs and/or edits entries into ordered (target_key, justification) tuples.

    Returns justification in ``{"Right", "Left", "Center", "toggle"}`` where CDXML ``"Right"``
    extends visually leftward (reversed e.g. ``BnO``) and ``"Left"`` extends visually rightward (``OBn``).
    """
    out: List[Tuple[str, str]] = []

    def _norm_just(raw: Any, *, is_side_key: bool = False) -> str:
        if raw is None or isinstance(raw, bool):
            return "toggle"
        s = str(raw).strip().lower()
        if is_side_key:
            if s in ("left", "rtl", "l"):
                return "Right"
            if s in ("right", "ltr", "r"):
                return "Left"
            if s in ("center", "c"):
                return "Center"
            return "toggle"
        if s in ("right", "rtl"):
            return "Right"
        if s in ("left", "ltr"):
            return "Left"
        if s == "center":
            return "Center"
        return "toggle"

    def _ingest(obj: Any) -> None:
        if obj is None or obj is False:
            return
        if isinstance(obj, str):
            t = obj.strip()
            if t:
                out.append((t, "toggle"))
            return
        if isinstance(obj, (list, tuple)):
            # Handle 2-element [site, "Left"|"Right"|"Center"] pair matching pose_seed edit syntax
            if (
                len(obj) == 2
                and isinstance(obj[0], str)
                and isinstance(obj[1], str)
                and obj[1].strip().lower() in ("left", "right", "center", "toggle")
            ):
                t = obj[0].strip()
                if t:
                    out.append((t, _norm_just(obj[1], is_side_key=False)))
                return
            for it in obj:
                _ingest(it)
            return
        if isinstance(obj, dict):
            if "flip_label" in obj:
                fl_val = obj["flip_label"]
                if isinstance(fl_val, str) and fl_val.strip():
                    if obj.get("justification") is not None or obj.get("align") is not None:
                        j_v = _norm_just(obj.get("justification", obj.get("align")), is_side_key=False)
                    else:
                        j_v = _norm_just(obj.get("side", obj.get("direction")), is_side_key=True)
                    out.append((fl_val.strip(), j_v))
                elif isinstance(fl_val, (list, tuple, dict)):
                    _ingest(fl_val)
                return
            op_k = str(obj.get("op") or obj.get("kind") or obj.get("action") or "").strip().lower()
            if op_k == "flip_label" or any(k in obj for k in ("site", "atom", "target", "label")):
                if op_k and op_k != "flip_label":
                    return
                tgt = obj.get("site") or obj.get("atom") or obj.get("target") or obj.get("label")
                if isinstance(tgt, str) and tgt.strip():
                    if obj.get("justification") is not None or obj.get("align") is not None:
                        j_v = _norm_just(obj.get("justification", obj.get("align")), is_side_key=False)
                    else:
                        j_v = _norm_just(obj.get("side", obj.get("direction")), is_side_key=True)
                    out.append((tgt.strip(), j_v))
                return
            # Mapping form: {"C2": "Right", "C4": "Left"}
            for k_s, v_s in obj.items():
                if v_s is False or v_s is None:
                    continue
                ks = str(k_s).strip()
                if ks:
                    out.append((ks, _norm_just(v_s, is_side_key=False)))

    _ingest(flip_specs)
    if isinstance(edits, (list, tuple)):
        for ed in edits:
            if isinstance(ed, dict):
                if "flip_label" in ed or str(ed.get("op") or ed.get("kind") or "").strip().lower() == "flip_label":
                    _ingest(ed)
    return out


def apply_flip_label_overrides(
    mol: AssembledMolecule,
    flip_specs: Any,
    style: Dict[str, Any],
    *,
    edits: Any = None,
) -> None:
    """Apply discrete horizontal label justification flips to terminal labels without ever tilting a bond."""
    reqs = _normalize_flip_label_requests(flip_specs, edits=edits)
    if not reqs or not mol.nodes:
        return

    label_size = float(style.get("label_size", 14.0))
    bond_len = float(style.get("bond_length", 25.2))
    adj: Dict[str, List[str]] = {nid: [] for nid in mol.nodes}
    for bd in mol.bonds:
        u, v = bd["b"], bd["e"]
        if u in adj and v in adj:
            adj[u].append(v)
            adj[v].append(u)

    def _is_labeled_node(nd: Dict[str, Any]) -> bool:
        if nd.get("suppress_label"):
            return False
        return bool(
            (nd.get("node_type") == "Fragment" and nd.get("fragment_data"))
            or nd.get("custom_text")
            or nd.get("explicit_label")
        )

    def _resolve_target_node(key: str) -> Optional[str]:
        aid = _find_atom_id(mol, key)
        if aid and aid in mol.nodes:
            if _is_labeled_node(mol.nodes[aid]):
                return aid
            # Site refers to an anchor carbon (e.g. "C2"): locate attached terminal labeled substituent
            site_nd = mol.nodes[aid]
            sx, sy = float(site_nd["x"]), float(site_nd["y"])
            cands: List[Tuple[int, float, str]] = []
            for nb in adj.get(aid, ()):
                if nb not in mol.nodes:
                    continue
                nb_nd = mol.nodes[nb]
                if len(adj.get(nb, ())) != 1 or not _is_labeled_node(nb_nd):
                    continue
                dx = float(nb_nd["x"]) - sx
                dy = float(nb_nd["y"]) - sy
                ln = math.hypot(dx, dy) or 1.0
                is_vert = 0 if abs(dx) <= 0.45 * ln else 1
                cands.append((is_vert, abs(dx) / ln, nb))
            if cands:
                cands.sort()
                return cands[0][2]

        # Fallback: match unique labeled node by raw/canonical label string
        key_low = key.lower()
        hits: List[str] = []
        for nid, nd in mol.nodes.items():
            if not _is_labeled_node(nd):
                continue
            fd = nd.get("fragment_data")
            lbl = (
                str(fd.get("label", ""))
                if isinstance(fd, dict) and fd.get("label")
                else str(nd.get("_canonical_label") or nd.get("custom_text") or nd.get("explicit_label") or "")
            ).strip()
            if lbl and lbl.lower() == key_low:
                hits.append(nid)
        if len(hits) == 1:
            return hits[0]
        return None

    for tgt_key, just_req in reqs:
        nid = _resolve_target_node(tgt_key)
        if not nid or nid not in mol.nodes:
            continue
        nd = mol.nodes[nid]
        nx, ny = float(nd["x"]), float(nd["y"])
        nbr_pts = [
            (float(mol.nodes[nb]["x"]), float(mol.nodes[nb]["y"]))
            for nb in adj.get(nid, ())
            if nb in mol.nodes
        ]
        cur_res = resolve_node_label(nd, nbr_pts, font_size=label_size, bond_len=bond_len)
        cur_just = cur_res.justification if cur_res is not None else "Left"
        if just_req == "toggle":
            target_just = "Left" if cur_just == "Right" else "Right"
        else:
            target_just = just_req

        if nd.get("node_type") == "Fragment" and nd.get("fragment_data"):
            tl = nd["fragment_data"]["text_layout"]
            if target_just == "Right":
                tl["reversed_visual"] = True
                tl["preserve_ltr"] = False
                tl["justification"] = "Right"
                tl["x"] = nx + 0.39 * label_size
                tl["y"] = ny + 0.39 * label_size
            elif target_just == "Center":
                tl["reversed_visual"] = False
                tl["preserve_ltr"] = True
                tl["justification"] = "Center"
                tl["x"] = nx
                tl["y"] = ny + 0.39 * label_size
            else:
                tl["reversed_visual"] = False
                tl["preserve_ltr"] = True
                tl["justification"] = "Left"
                tl["x"] = nx - 0.36 * label_size
                tl["y"] = ny + 0.39 * label_size
        else:
            lbl_key = "custom_text" if nd.get("custom_text") else "explicit_label"
            raw_cur = str(nd.get(lbl_key) or "").strip()
            if not raw_cur:
                continue
            canon_lbl = str(nd.setdefault("_canonical_label", raw_cur))
            if target_just == "Right":
                nd["label_justification"] = "Right"
                nd[lbl_key] = flip_left_chem_label(canon_lbl)
            elif target_just == "Center":
                nd["label_justification"] = "Center"
                nd[lbl_key] = canon_lbl
            else:
                nd["label_justification"] = "Left"
                nd[lbl_key] = canon_lbl


_STEREO_BOND_DISPLAYS = frozenset({
    "WedgeBegin",
    "WedgedHashBegin",
    "WedgeEnd",
    "WedgedHashEnd",
    "Wavy",
})


def apply_hero_bond_highlights(
    mol: AssembledMolecule,
    hero_bond_spec: Any,
    style: Dict[str, Any],
) -> None:
    """Apply hero_bond highlight (color + bold on plain bonds, preserving stereo wedges) cleanly."""
    if not hero_bond_spec or not mol.nodes or not mol.bonds:
        return

    if isinstance(hero_bond_spec, (list, tuple)):
        if len(hero_bond_spec) == 2 and all(isinstance(x, str) for x in hero_bond_spec):
            specs: List[Any] = [{"bond": list(hero_bond_spec)}]
        else:
            specs = list(hero_bond_spec)
    else:
        specs = [hero_bond_spec]

    adj: Dict[str, List[str]] = {nid: [] for nid in mol.nodes}
    for bd in mol.bonds:
        u, v = bd["b"], bd["e"]
        if u in adj and v in adj:
            adj[u].append(v)
            adj[v].append(u)

    ring_core_ids: set = set()
    for sm in getattr(mol, "scaffold_matches", ()) or ():
        ring_core_ids.update(getattr(sm, "core_atom_ids", ()) or ())
    if mol.ir is not None:
        for mt in getattr(mol.ir, "motifs", ()) or ():
            ring_core_ids.update((getattr(mt, "atom_map", {}) or {}).values())

    def _find_exocyclic_bond_at_site(site_key: str) -> Optional[Tuple[str, str]]:
        sid = _find_atom_id(mol, site_key)
        if not sid or sid not in mol.nodes:
            return None
        nbs = adj.get(sid, [])
        exo = [nb for nb in nbs if nb not in ring_core_ids]
        if exo:
            # Prefer heteroatom (O/S/N) exocyclic bond if multiple exist
            het_exo = [nb for nb in exo if int(mol.nodes[nb].get("element", 6) or 0) in (0, 7, 8, 9, 16, 17, 35, 53)]
            chosen = het_exo[0] if het_exo else exo[0]
            return (sid, chosen)
        if len(nbs) == 1:
            return (sid, nbs[0])
        return None

    def _resolve_hero_pair(sp: Any) -> Tuple[Optional[Tuple[str, str]], Any, Optional[str]]:
        default_col = "glycosidic_purple"
        if sp is True:
            return _find_exocyclic_bond_at_site("C1"), default_col, None
        if isinstance(sp, str):
            s = sp.strip()
            if not s:
                return None, default_col, None
            if s.startswith("#") or s in (style.get("color_indices") or {}) or s.lower() in (
                "glycosidic_purple", "optimal_red", "accent_blue", "accent_rose", "accent_teal", "red", "blue", "purple", "fg",
            ):
                return _find_exocyclic_bond_at_site("C1"), s, None
            for sep in ("-", ":", ","):
                if sep in s:
                    parts = [p.strip() for p in s.split(sep, 1)]
                    if len(parts) == 2 and parts[0] and parts[1]:
                        u_id = _find_atom_id(mol, parts[0])
                        v_id = _find_atom_id(mol, parts[1])
                        if u_id and v_id:
                            return (u_id, v_id), default_col, None
            if s.lower() in ("anomeric", "glycosidic", "c1"):
                return _find_exocyclic_bond_at_site("C1"), default_col, None
            return _find_exocyclic_bond_at_site(s), default_col, None

        if isinstance(sp, dict):
            col_v = sp.get("color", default_col)
            disp_v = sp.get("display", sp.get("style"))
            raw_pair = sp.get("bond") if sp.get("bond") is not None else sp.get("atoms")
            if raw_pair is None and sp.get("from") is not None and sp.get("to") is not None:
                raw_pair = (sp["from"], sp["to"])
            if isinstance(raw_pair, (list, tuple)) and len(raw_pair) == 2:
                u_id = _find_atom_id(mol, str(raw_pair[0]))
                v_id = _find_atom_id(mol, str(raw_pair[1]))
                if u_id and v_id:
                    return (u_id, v_id), col_v, (str(disp_v) if disp_v is not None else None)
            elif isinstance(raw_pair, str):
                bp = _find_bond_pair(mol, raw_pair)
                if bp is not None:
                    return bp, col_v, (str(disp_v) if disp_v is not None else None)
                for sep in ("-", ":"):
                    if sep in raw_pair:
                        p0, p1 = [p.strip() for p in raw_pair.split(sep, 1)]
                        u_id = _find_atom_id(mol, p0)
                        v_id = _find_atom_id(mol, p1)
                        if u_id and v_id:
                            return (u_id, v_id), col_v, (str(disp_v) if disp_v is not None else None)
            site_k = sp.get("site") or sp.get("atom") or sp.get("role")
            if site_k:
                return _find_exocyclic_bond_at_site(str(site_k)), col_v, (str(disp_v) if disp_v is not None else None)
            return _find_exocyclic_bond_at_site("C1"), col_v, (str(disp_v) if disp_v is not None else None)

        return None, default_col, None

    for sp in specs:
        pair, col_spec, disp_req = _resolve_hero_pair(sp)
        if pair is None:
            continue
        u_id, v_id = pair
        pair_set = {u_id, v_id}
        cidx = _resolve_col(col_spec, style, default=_resolve_col("glycosidic_purple", style, default=28))
        chex = _normalize_hex_color(col_spec)
        for bd in mol.bonds:
            if {bd["b"], bd["e"]} == pair_set:
                bd["color_idx"] = cidx
                if chex:
                    bd["color_hex"] = chex
                cur_disp = str(bd.get("display") or "")
                if disp_req is not None:
                    d_low = disp_req.strip().lower()
                    bd["display"] = "Bold" if d_low == "bold" else ("" if d_low == "plain" else disp_req.strip())
                elif cur_disp not in _STEREO_BOND_DISPLAYS:
                    bd["display"] = "Bold"
                bd["_hero_bond"] = True
                break


def attach_markush_pg_crossing(
    mol: AssembledMolecule,
    style: Dict[str, Any],
    *,
    label: str = "(OR)n",
    bond: Tuple[str, str] = ("C4", "C3"),
    length_bl: float = 1.25,
    color_idx: int = 3,
    side: str = "left",
    dy_bl: float = 0.0,
    tag: str = "0",
) -> Optional[AssembledMolecule]:
    """Build a separate crossing Markush protecting-group fragment across a ring bond (e.g. C4-C3) with bidirectional CrossingBonds."""
    u_id = _find_atom_id(mol, str(bond[0]))
    v_id = _find_atom_id(mol, str(bond[1]))
    if (not u_id or not v_id or u_id not in mol.nodes or v_id not in mol.nodes) and {
        str(bond[0]),
        str(bond[1]),
    } == {"C3", "C4"}:
        fb = _find_fallback_oxaring_edge(mol, side=side)
        if fb is not None:
            u_id, v_id = fb
    if not u_id or not v_id or u_id not in mol.nodes or v_id not in mol.nodes:
        return None
    target_bd = None
    for bd in mol.bonds:
        if {bd["b"], bd["e"]} == {u_id, v_id}:
            target_bd = bd
            break
    if target_bd is None:
        return None

    bond_len = float(style.get("bond_length", 25.2))
    seg_len = max(0.72, min(1.30, float(length_bl))) * bond_len
    nu, nv = mol.nodes[u_id], mol.nodes[v_id]
    mx = 0.5 * (float(nu["x"]) + float(nv["x"]))
    my = 0.5 * (float(nu["y"]) + float(nv["y"])) + float(dy_bl) * bond_len

    if str(side).lower() == "right":
        out_x = mx + 0.62 * seg_len
        in_x = mx - 0.38 * seg_len
    else:
        out_x = mx - 0.62 * seg_len
        in_x = mx + 0.38 * seg_len

    out_id = f"mpg_{tag}_out"
    in_id = f"mpg_{tag}_in"
    target_key = tuple(sorted((u_id, v_id)))
    mpg_key = tuple(sorted((out_id, in_id)))
    ck_t = list(target_bd.get("crosses_keys", []))
    if mpg_key not in ck_t:
        ck_t.append(mpg_key)
    target_bd["crosses_keys"] = ck_t

    ir_stub = ChemIR(
        atoms=[AtomIR(out_id, "*", label=label), AtomIR(in_id, "C")],
        bonds=[BondIR(f"b_mpg_{tag}", out_id, in_id)],
    )
    nodes_m = {
        out_id: {
            "id": out_id,
            "element": 0,
            "charge": 0,
            "radical": 0,
            "isotope": 0,
            "x": out_x,
            "y": my,
            "node_type": "GenericNickname",
            "custom_text": label,
            "color_idx": int(color_idx),
        },
        in_id: {
            "id": in_id,
            "element": 6,
            "charge": 0,
            "radical": 0,
            "isotope": 0,
            "x": in_x,
            "y": my,
            "node_type": "Element",
            "suppress_label": True,
            "color_idx": int(color_idx),
        },
    }
    bonds_m = [
        {
            "id": f"b_mpg_{tag}",
            "b": out_id,
            "e": in_id,
            "order": 1.0,
            "kind": "covalent",
            "display": "",
            "color_idx": int(color_idx),
            "z_boost": 20,
            "crosses_keys": [target_key],
        }
    ]
    return AssembledMolecule(ir=ir_stub, nodes=nodes_m, bonds=bonds_m)


def _preattach_markush_pg(
    asms: List[AssembledMolecule],
    annotations: List[Dict[str, Any]],
    style: Dict[str, Any],
) -> None:
    """Attach markush_pg crossing fragments into parent affiliated_assemblies before scene layout."""
    if not annotations or not asms:
        return
    for ann in annotations:
        if ann.get("kind") != "markush_pg":
            continue
        mi = int(ann.get("mol", 0))
        if not (0 <= mi < len(asms)):
            continue
        mol = asms[mi]
        bond_spec = tuple(ann.get("bond", ("C4", "C3")))
        mpg_asm = attach_markush_pg_crossing(
            mol,
            style,
            label=str(ann.get("label", "(OR)n")),
            bond=(str(bond_spec[0]), str(bond_spec[1])) if len(bond_spec) >= 2 else ("C4", "C3"),
            length_bl=float(ann.get("length_bl", 1.25)),
            color_idx=_resolve_col(ann.get("color", "fg"), style, default=3),
            side=str(ann.get("side", "left")),
            dy_bl=float(ann.get("dy_bl", 0.0)),
            tag=f"{mi}_{len(mol.affiliated_assemblies)}",
        )
        if mpg_asm is not None:
            mol.affiliated_assemblies.append(mpg_asm)


def _format_counterion_markup(text: str) -> str:
    """Format counterion labels (e.g. 'X-', '-OTf', 'BF4-') with crisp superscript charges."""
    s = str(text or "").strip()
    if not s or "^" in s:
        return s
    if s.startswith("-") and len(s) >= 2:
        return f"^{{-}}{s[1:]}"
    if s.startswith("+") and len(s) >= 2:
        return f"^{{+}}{s[1:]}"
    if s.endswith("-") and len(s) >= 2:
        return f"{s[:-1]}^{{-}}"
    if s.endswith("+") and len(s) >= 2:
        return f"{s[:-1]}^{{+}}"
    return s


def build_generic_haworth_molecule(
    spec: Optional[Dict[str, Any]] = None,
    *,
    style: Optional[Dict[str, Any]] = None,
    color_idx: Optional[int] = None,
    tag: str = "0",
) -> AssembledMolecule:
    """Build a native CDXML generic 5/6-ring truncated Haworth sugar (donor/product or oxocarbenium).

    Features:
      - Left vertical wavy scission line spanning slightly past top horizontal and bottom Bold bonds
      - Optional crossing protecting-group stem (default 'PGO', set None/'' for bare ring) with
        bidirectional CrossingBonds white halo
      - Flush mitered bottom Bold + up-right WedgeEnd front perspective plane
      - Variant 'donor'/'product'/'glycoside': O-C1 single bond + right-side anomeric group
        (default 'OABz' for donor, \"OR'\" for product; wavy/alpha/beta/plain/wedge/hash)
      - Variant 'oxocarbenium'/'oxo': interior O+=C1 double bond (DoublePosition='Left'),
        formal '+' (or circled '+' when circled_charge=True) upper-right of O, and optional counterion.
    """
    sp = dict(spec or {})
    st = style or {}
    bl = float(st.get("bond_length", 25.2))
    label_size = float(st.get("label_size", 14.0))
    line_width = float(st.get("line_width", 1.59))
    col = int(color_idx) if color_idx is not None else _resolve_col(sp.get("color", "fg"), st, default=3)

    variant = str(sp.get("variant") or "donor").strip().lower()
    is_oxo = variant in ("oxocarbenium", "oxo")
    pg_raw = sp["pg_label"] if "pg_label" in sp else "PGO"
    pg_label = str(pg_raw).strip() if pg_raw is not None else ""

    if "anomeric_group" in sp:
        ag_raw = sp["anomeric_group"]
        anom_group = str(ag_raw).strip() if ag_raw is not None else ""
    elif is_oxo:
        anom_group = ""
    else:
        anom_group = "OABz" if variant == "donor" else "OR'"
    raw_anom_bond = sp.get("anomeric_bond")
    if raw_anom_bond is None or str(raw_anom_bond).strip() == "":
        anom_bond = "plain" if is_oxo else "wavy"
    else:
        anom_bond = str(raw_anom_bond).strip().lower()
    counterion_raw = sp.get("counterion")
    counterion = str(counterion_raw).strip() if counterion_raw is not None else ""
    circled_charge = bool(sp.get("circled_charge", False))

    pfx = f"gh_{tag}"
    top_l_id = f"{pfx}_top_l"
    o5_id = f"{pfx}_o5"
    c1_id = f"{pfx}_c1"
    bot_r_id = f"{pfx}_bot_r"
    bot_l_id = f"{pfx}_bot_l"

    # Normalized truncated Haworth frame in BL units (all ring edges strictly in [0.87, 1.14] BL)
    top_l_xy = (-0.96 * bl, -0.40 * bl)
    o5_xy = (+0.18 * bl, -0.40 * bl)
    c1_xy = (+0.88 * bl, +0.12 * bl)
    bot_r_xy = (+0.18 * bl, +0.64 * bl)
    bot_l_xy = (-0.96 * bl, +0.64 * bl)

    nodes: Dict[str, Dict[str, Any]] = {
        top_l_id: {
            "id": top_l_id, "element": 6, "charge": 0, "radical": 0, "isotope": 0,
            "x": top_l_xy[0], "y": top_l_xy[1], "node_type": "Element",
            "suppress_label": True, "num_h": 0, "color_idx": col,
        },
        o5_id: {
            "id": o5_id, "element": 8, "charge": 0, "radical": 0, "isotope": 0,
            "x": o5_xy[0], "y": o5_xy[1], "node_type": "Element",
            "num_h": 0, "color_idx": col,
        },
        c1_id: {
            "id": c1_id, "element": 6, "charge": 0, "radical": 0, "isotope": 0,
            "x": c1_xy[0], "y": c1_xy[1], "node_type": "Element",
            "num_h": 0, "color_idx": col,
        },
        bot_r_id: {
            "id": bot_r_id, "element": 6, "charge": 0, "radical": 0, "isotope": 0,
            "x": bot_r_xy[0], "y": bot_r_xy[1], "node_type": "Element",
            "num_h": 0, "color_idx": col,
        },
        bot_l_id: {
            "id": bot_l_id, "element": 6, "charge": 0, "radical": 0, "isotope": 0,
            "x": bot_l_xy[0], "y": bot_l_xy[1], "node_type": "Element",
            "suppress_label": True, "num_h": 0, "color_idx": col,
        },
    }

    top_bond: Dict[str, Any] = {
        "id": f"{pfx}_b_top",
        "b": top_l_id,
        "e": o5_id,
        "order": 1.0,
        "kind": "covalent",
        "display": "",
        "color_idx": col,
        "z_boost": 0,
    }
    o5_c1_bond: Dict[str, Any] = {
        "id": f"{pfx}_b_o5c1",
        "b": o5_id,
        "e": c1_id,
        "order": 2.0 if is_oxo else 1.0,
        "kind": "covalent",
        "display": "",
        "double_position": "Left" if is_oxo else "",
        "color_idx": col,
        "z_boost": 0,
    }
    bot_bold_bond: Dict[str, Any] = {
        "id": f"{pfx}_b_bot",
        "b": bot_l_id,
        "e": bot_r_id,
        "order": 1.0,
        "kind": "covalent",
        "display": "Bold",
        "color_idx": col,
        "z_boost": 2,
    }
    bot_wedge_bond: Dict[str, Any] = {
        "id": f"{pfx}_b_wedge",
        "b": bot_r_id,
        "e": c1_id,
        "order": 1.0,
        "kind": "covalent",
        "display": "WedgeEnd",
        "color_idx": col,
        "z_boost": 2,
    }
    bonds: List[Dict[str, Any]] = [top_bond, o5_c1_bond, bot_bold_bond, bot_wedge_bond]

    extra_lines: List[Dict[str, Any]] = [
        {
            "p1": (-0.96 * bl, -0.56 * bl),
            "p2": (-0.96 * bl, +0.80 * bl),
            "line_type": "Wavy",
            "color_idx": col,
            "line_width": line_width,
        }
    ]
    graphics: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []

    ir_atoms: List[AtomIR] = [
        AtomIR(top_l_id, "C"),
        AtomIR(o5_id, "O", charge=1 if is_oxo else 0, explicit_h=0),
        AtomIR(c1_id, "C"),
        AtomIR(bot_r_id, "C"),
        AtomIR(bot_l_id, "C"),
    ]
    ir_bonds: List[BondIR] = [
        BondIR(f"{pfx}_b_top", top_l_id, o5_id, order=1.0),
        BondIR(f"{pfx}_b_o5c1", o5_id, c1_id, order=2.0 if is_oxo else 1.0),
        BondIR(f"{pfx}_b_bot", bot_l_id, bot_r_id, order=1.0),
        BondIR(f"{pfx}_b_wedge", bot_r_id, c1_id, order=1.0),
    ]

    if pg_label:
        pg_top_id = f"{pfx}_pg_top"
        pg_bot_id = f"{pfx}_pg_bot"
        nodes[pg_top_id] = {
            "id": pg_top_id, "element": 0, "charge": 0, "radical": 0, "isotope": 0,
            "x": -0.44 * bl, "y": -1.26 * bl,
            "node_type": "GenericNickname",
            "custom_text": pg_label,
            "label_justification": "Center",
            "color_idx": col,
        }
        nodes[pg_bot_id] = {
            "id": pg_bot_id, "element": 6, "charge": 0, "radical": 0, "isotope": 0,
            "x": -0.44 * bl, "y": +0.10 * bl,
            "node_type": "Element",
            "suppress_label": True, "num_h": 0,
            "color_idx": col,
        }
        top_key = tuple(sorted((top_l_id, o5_id)))
        pg_key = tuple(sorted((pg_top_id, pg_bot_id)))
        top_bond["crosses_keys"] = [pg_key]
        bonds.append({
            "id": f"{pfx}_b_pg",
            "b": pg_top_id,
            "e": pg_bot_id,
            "order": 1.0,
            "kind": "covalent",
            "display": "",
            "color_idx": col,
            "z_boost": 10,
            "crosses_keys": [top_key],
        })
        ir_atoms.extend([AtomIR(pg_top_id, "*", label=pg_label), AtomIR(pg_bot_id, "C")])
        ir_bonds.append(BondIR(f"{pfx}_b_pg", pg_top_id, pg_bot_id, order=1.0))

    if anom_group:
        lg_id = f"{pfx}_lg"
        if anom_bond == "alpha":
            lg_xy = (c1_xy[0], c1_xy[1] + 0.96 * bl)
            lg_disp = ""
        elif anom_bond == "beta":
            lg_xy = (c1_xy[0], c1_xy[1] - 0.96 * bl)
            lg_disp = ""
        elif anom_bond == "wedge":
            lg_xy = (c1_xy[0] + 0.90 * bl, c1_xy[1] - 0.42 * bl)
            lg_disp = "WedgeBegin"
        elif anom_bond == "hash":
            lg_xy = (c1_xy[0] + 0.90 * bl, c1_xy[1] + 0.42 * bl)
            lg_disp = "WedgedHashBegin"
        elif anom_bond in ("plain", ""):
            lg_xy = (c1_xy[0] + 1.02 * bl, c1_xy[1])
            lg_disp = ""
        else:
            lg_xy = (c1_xy[0] + 1.04 * bl, c1_xy[1])
            lg_disp = "Wavy"
        nodes[lg_id] = {
            "id": lg_id, "element": 0, "charge": 0, "radical": 0, "isotope": 0,
            "x": lg_xy[0], "y": lg_xy[1],
            "node_type": "GenericNickname",
            "custom_text": anom_group,
            "label_display": "Left",
            "label_justification": "Left",
            "color_idx": col,
        }
        bonds.append({
            "id": f"{pfx}_b_lg",
            "b": c1_id,
            "e": lg_id,
            "order": 1.0,
            "kind": "covalent",
            "display": lg_disp,
            "color_idx": col,
            "z_boost": 1,
        })
        ir_atoms.append(AtomIR(lg_id, "*", label=anom_group))
        ir_bonds.append(BondIR(f"{pfx}_b_lg", c1_id, lg_id, order=1.0))

    if is_oxo:
        if circled_charge:
            dx_cc, dy_cc = 0.48 * bl, -0.44 * bl
            rad_cc = 10.5
            graphics.append({
                "kind": "symbol",
                "symbol_type": "CirclePlus",
                "center": (o5_xy[0] + dx_cc, o5_xy[1] + dy_cc),
                "radius": rad_cc,
                "color_idx": col,
            })
            nodes[o5_id]["_circled_charges"] = [(dx_cc, dy_cc, rad_cc)]
        else:
            captions.append({
                "text": "+",
                "x": o5_xy[0] + 0.48 * bl,
                "y": o5_xy[1] - 0.34 * bl,
                "justification": "Center",
                "color_idx": col,
                "face": 1,
                "size": label_size,
            })
        if counterion:
            extra_ci_shift = (1.35 * bl + len(anom_group) * 0.48 * label_size) if anom_group else 0.0
            captions.append({
                "text": _format_counterion_markup(counterion),
                "x": c1_xy[0] + 0.62 * bl + extra_ci_shift,
                "y": c1_xy[1] + 0.35 * label_size,
                "justification": "Left",
                "color_idx": col,
                "face": 0,
                "size": label_size,
            })

    ir_stub = ChemIR(
        atoms=ir_atoms,
        bonds=ir_bonds,
        provenance={"source": "generic_haworth", "generic_haworth": sp},
    )
    return AssembledMolecule(
        ir=ir_stub,
        nodes=nodes,
        bonds=bonds,
        extra_lines=extra_lines,
        graphics=graphics,
        captions=captions,
        skip_identity_gate=True,
    )


def _resolve_anchor_point(
    ref: Any,
    asms: List[Any],
    bond_len: float,
) -> Tuple[float, float]:
    """Resolve an annotation point: explicit (x, y), {mol, atom, dx_bl, dy_bl}, or {mol, bond, ...}."""
    if isinstance(ref, (list, tuple)) and len(ref) >= 2:
        return (float(ref[0]), float(ref[1]))
    if isinstance(ref, dict):
        mi = int(ref.get("mol", 0))
        dx = float(ref.get("dx_bl", 0.0)) * bond_len
        dy = float(ref.get("dy_bl", 0.0)) * bond_len
        if 0 <= mi < len(asms):
            mol = asms[mi]
            if "bond" in ref:
                bp = _find_bond_pair(mol, ref["bond"])
                if bp is not None:
                    nu, nv = mol.nodes[bp[0]], mol.nodes[bp[1]]
                    mx = 0.5 * (nu["x"] + nv["x"])
                    my = 0.5 * (nu["y"] + nv["y"])
                    n_off = float(ref.get("normal_bl", 0.0)) * bond_len
                    if abs(n_off) > 1e-6:
                        vx, vy = nv["x"] - nu["x"], nv["y"] - nu["y"]
                        ln = math.hypot(vx, vy) or 1.0
                        mx += (-vy / ln) * n_off
                        my += (vx / ln) * n_off
                    return (mx + dx, my + dy)
            aid = ref.get("atom")
            if aid == "carbonyl_o":
                bp = _find_bond_pair(mol, "carbonyl")
                if bp is not None:
                    o_id = bp[0] if mol.nodes[bp[0]].get("element") == 8 else bp[1]
                    return (mol.nodes[o_id]["x"] + dx, mol.nodes[o_id]["y"] + dy)
            if aid:
                resolved_aid = _find_atom_id(mol, str(aid))
                if resolved_aid and resolved_aid in mol.nodes:
                    nd = mol.nodes[resolved_aid]
                    return (nd["x"] + dx, nd["y"] + dy)
            b = mol.bbox(pad=0.0)
            edge = ref.get("anchor", "center")
            ax = 0.5 * (b[0] + b[2])
            ay = 0.5 * (b[1] + b[3])
            if "left" in edge:
                ax = b[0]
            elif "right" in edge:
                ax = b[2]
            if "top" in edge:
                ay = b[1]
            elif "bottom" in edge:
                ay = b[3]
            return (ax + dx, ay + dy)
    return (0.0, 0.0)


def _mol_visual_bbox(
    mol: Any,
    pad: float,
    label_size: float,
    *,
    bond_len: float = 25.2,
    include_implicit_h: bool = True,
) -> Tuple[float, float, float, float]:
    """Delegate rendered visual bbox calculation to Single Canvas Truth (VisualFrame.ink_bbox)."""
    vf = compute_visual_frame(
        mol,
        {"label_size": float(label_size), "bond_length": float(bond_len)},
        include_implicit_h=include_implicit_h,
    )
    ix0, iy0, ix1, iy1 = vf.ink_bbox
    return (ix0 - pad, iy0 - pad, ix1 + pad, iy1 + pad)


def apply_annotations(
    scene: Any,
    annotations: List[Dict[str, Any]],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> None:
    """Resolve orbital_2p, noesy, curved_arrow, steric_shield, and bracket annotations onto AssembledScene."""
    if not annotations:
        return
    asms = scene.molecules
    # Pre-register circled_charge extents on target nodes so bracket/pair_bracket always enclose them cleanly
    for ann in annotations:
        if ann.get("kind") == "circled_charge":
            mi = int(ann.get("mol", 0))
            if 0 <= mi < len(asms):
                mol = asms[mi]
                aid = _find_atom_id(mol, str(ann.get("atom", "O5")))
                if aid and aid in mol.nodes:
                    nd = mol.nodes[aid]
                    dx_c = float(ann.get("dx_bl", 0.45)) * bond_len
                    dy_c = float(ann.get("dy_bl", -0.45)) * bond_len
                    rad_pt = float(ann.get("radius", 10.5))
                    cc_list = nd.setdefault("_circled_charges", [])
                    entry_cc = (dx_c, dy_c, rad_pt)
                    if entry_cc not in cc_list:
                        cc_list.append(entry_cc)
    is_minimal = _is_minimal_thesis(style)
    for ann in annotations:
        kind = ann.get("kind", "")
        col_i = _resolve_col(ann.get("color", "fg" if is_minimal else "accent_blue"), style, default=3 if is_minimal else 4)

        if kind == "orbital_2p":
            if "center" in ann:
                cx, cy = _resolve_anchor_point(ann["center"], asms, bond_len)
            else:
                cx, cy = _resolve_anchor_point(
                    {"mol": ann.get("mol", 0), "atom": ann.get("atom"), "dx_bl": ann.get("dx_bl", 0.0), "dy_bl": ann.get("dy_bl", 0.0)},
                    asms,
                    bond_len,
                )
            ang = math.radians(float(ann.get("angle_deg", -90.0)))
            lobe_len = float(ann.get("lobe_len_bl", 1.15)) * bond_len
            tip1 = (cx + lobe_len * math.cos(ang), cy + lobe_len * math.sin(ang))
            tip2 = (cx - lobe_len * math.cos(ang), cy - lobe_len * math.sin(ang))
            top_type = ann.get("top_phase", "pFilled")
            bot_type = ann.get("bottom_phase", "lobe")
            scene.graphics.append({
                "kind": "orbital_lobe",
                "orbital_type": top_type,
                "center": (cx, cy),
                "tip": tip1,
                "color_idx": col_i,
                "line_width": float(ann.get("line_width", 1.2)),
            })
            scene.graphics.append({
                "kind": "orbital_lobe",
                "orbital_type": bot_type,
                "center": (cx, cy),
                "tip": tip2,
                "color_idx": col_i,
                "line_width": float(ann.get("line_width", 1.2)),
            })
            if ann.get("label"):
                loff = float(ann.get("label_offset_bl", 0.45)) * bond_len
                lx = cx + (lobe_len + loff) * math.cos(ang) + float(ann.get("label_dx_bl", 0.0)) * bond_len
                ly = cy + (lobe_len + loff) * math.sin(ang) + float(ann.get("label_dy_bl", 0.0)) * bond_len
                scene.captions.append({
                    "text": ann["label"],
                    "x": lx,
                    "y": ly,
                    "justification": "Center",
                    "color_idx": col_i,
                    "size": float(ann.get("label_size", label_size - 1.5)),
                })

        elif kind in ("noesy", "curved_arrow"):
            p0_raw = _resolve_anchor_point(ann.get("from"), asms, bond_len)
            p1_raw = _resolve_anchor_point(ann.get("to"), asms, bond_len)
            dx, dy = p1_raw[0] - p0_raw[0], p1_raw[1] - p0_raw[1]
            dist = math.hypot(dx, dy) or 1.0
            trim = float(ann.get("trim_bl", 0.34 if kind == "noesy" else 0.25)) * bond_len
            if dist > 2.4 * trim:
                ux, uy = dx / dist, dy / dist
                p0 = (p0_raw[0] + ux * trim, p0_raw[1] + uy * trim)
                p1 = (p1_raw[0] - ux * trim, p1_raw[1] - uy * trim)
            else:
                p0, p1 = p0_raw, p1_raw
            curv = float(ann.get("curvature", -0.32 if kind == "noesy" else 0.30))
            is_double = bool(ann.get("double_headed", kind == "noesy"))
            fallback_ca = "fg" if is_minimal else ("accent_rose" if kind == "noesy" else "accent_blue")
            default_col = _resolve_col(ann.get("color", fallback_ca), style, default=3 if is_minimal else 8)
            arr, apex, out_dir = build_curved_arrow_spec(
                p0,
                p1,
                curvature=curv,
                color_idx=default_col,
                double_headed=is_double,
                line_type="Dashed" if ann.get("dashed") else "",
                line_width=float(ann.get("line_width", 1.35)),
                head_size=int(ann.get("head_size", 850)),
            )
            scene.arrows.append(arr)
            if ann.get("label"):
                lbl_sz = float(ann.get("label_size", max(11.0, label_size - 2.0)))
                ldist = float(ann.get("label_offset_bl", 0.55)) * bond_len
                lx = apex[0] + out_dir[0] * ldist + float(ann.get("label_dx_bl", 0.0)) * bond_len
                if out_dir[1] > 0.25:
                    y_adj = 0.72 * lbl_sz
                elif out_dir[1] < -0.25:
                    y_adj = -0.15 * lbl_sz
                else:
                    y_adj = 0.30 * lbl_sz
                ly = apex[1] + out_dir[1] * ldist + float(ann.get("label_dy_bl", 0.0)) * bond_len + y_adj
                default_just = (
                    "Left" if out_dir[0] > 0.45 else ("Right" if out_dir[0] < -0.45 else "Center")
                )
                scene.captions.append({
                    "text": ann["label"],
                    "x": lx,
                    "y": ly,
                    "justification": ann.get("label_just", default_just),
                    "color_idx": default_col,
                    "size": lbl_sz,
                })

        elif kind == "steric_shield":
            col_s = _resolve_col(ann.get("color", "optimal_red"), style, default=19)
            p1 = _resolve_anchor_point(ann.get("p1"), asms, bond_len)
            p2 = _resolve_anchor_point(ann.get("p2"), asms, bond_len)
            chord = math.hypot(p2[0] - p1[0], p2[1] - p1[1]) or 1.0
            ux, uy = (p2[0] - p1[0]) / chord, (p2[1] - p1[1]) / chord
            nx, ny = uy, -ux
            curv = float(ann.get("curvature", 0.26))
            bulge = curv * chord
            ctrl = (0.5 * (p1[0] + p2[0]) + nx * bulge, 0.5 * (p1[1] + p2[1]) + ny * bulge)
            n_seg = int(ann.get("segments", 14))
            pts: List[Tuple[float, float]] = []
            for k in range(n_seg + 1):
                t = k / float(n_seg)
                a = (1.0 - t) ** 2
                b = 2.0 * (1.0 - t) * t
                c = t * t
                pts.append((a * p1[0] + b * ctrl[0] + c * p2[0], a * p1[1] + b * ctrl[1] + c * p2[1]))
            dashed = bool(ann.get("dashed", True))
            lw = float(ann.get("line_width", 1.8))
            for k in range(n_seg):
                if dashed and (k % 2 == 1):
                    continue
                scene.dividers.append({
                    "p1": pts[k],
                    "p2": pts[k + 1],
                    "color_idx": col_s,
                    "line_width": lw,
                })
            if ann.get("hash_ticks", True):
                out_sign = 1.0 if curv >= 0 else -1.0
                tick_len = float(ann.get("tick_len_pt", 5.5))
                for k in range(1, n_seg, 2):
                    tx = pts[k][0]
                    ty = pts[k][1]
                    tx2, ty2 = pts[min(n_seg, k + 1)]
                    tx0, ty0 = pts[max(0, k - 1)]
                    tl = math.hypot(tx2 - tx0, ty2 - ty0) or 1.0
                    tnx, tny = (ty2 - ty0) / tl * out_sign, -(tx2 - tx0) / tl * out_sign
                    scene.dividers.append({
                        "p1": (tx, ty),
                        "p2": (tx + tnx * tick_len, ty + tny * tick_len),
                        "color_idx": col_s,
                        "line_width": 1.2,
                    })
            if ann.get("label"):
                apex = (0.5 * (p1[0] + p2[0]) + nx * 0.55 * bulge, 0.5 * (p1[1] + p2[1]) + ny * 0.55 * bulge)
                out_sign = 1.0 if curv >= 0 else -1.0
                off = float(ann.get("label_offset_bl", 0.55)) * bond_len
                lx = apex[0] + nx * out_sign * off + float(ann.get("label_dx_bl", 0.0)) * bond_len
                ly = apex[1] + ny * out_sign * off + float(ann.get("label_dy_bl", 0.0)) * bond_len + 0.3 * label_size
                scene.captions.append({
                    "text": ann["label"],
                    "x": lx,
                    "y": ly,
                    "justification": "Center",
                    "color_idx": col_s,
                    "size": float(ann.get("label_size", max(11.0, label_size - 1.5))),
                })
            if ann.get("blocked_attack"):
                ba = ann["blocked_attack"]
                btail = _resolve_anchor_point(ba["tail"], asms, bond_len)
                bhead = _resolve_anchor_point(ba["head"], asms, bond_len)
                bcol = _resolve_col(ba.get("color", "optimal_red"), style, default=col_s)
                scene.arrows.append({
                    "tail": btail,
                    "head": bhead,
                    "color_idx": bcol,
                    "head_type": "Full",
                    "line_type": "Dashed" if ba.get("dashed", True) else "",
                    "line_width": float(ba.get("line_width", 1.5)),
                    "slash_lines": make_no_go_slashes(btail, bhead, size=6.0),
                })

        elif kind == "attack_arrow":
            tail = _resolve_anchor_point(ann.get("tail"), asms, bond_len)
            head = _resolve_anchor_point(ann.get("head"), asms, bond_len)
            is_blocked = bool(ann.get("blocked", False))
            fallback_atk = "fg" if is_minimal else ("optimal_red" if is_blocked else "accent_teal")
            acol = _resolve_col(ann.get("color", fallback_atk), style, default=3 if is_minimal else 7)
            curv = float(ann.get("curvature", 0.0))
            if abs(curv) > 1e-3:
                arr, apex, out_dir = build_curved_arrow_spec(
                    tail,
                    head,
                    curvature=curv,
                    color_idx=acol,
                    line_type="Dashed" if (ann.get("dashed") or is_blocked) else "",
                    line_width=float(ann.get("line_width", 1.6)),
                )
            else:
                arr = {
                    "tail": tail,
                    "head": head,
                    "color_idx": acol,
                    "head_type": "Full",
                    "line_type": "Dashed" if (ann.get("dashed") or is_blocked) else "",
                    "line_width": float(ann.get("line_width", 1.6)),
                }
                apex = (0.5 * (tail[0] + head[0]), 0.5 * (tail[1] + head[1]))
                out_dir = (0.0, -1.0)
            if is_blocked:
                mid = apex if abs(curv) > 1e-3 else (0.5 * (tail[0] + head[0]), 0.5 * (tail[1] + head[1]))
                arr["slash_lines"] = make_no_go_slashes(
                    (mid[0] - 8.0, mid[1]),
                    (mid[0] + 8.0, mid[1]),
                    size=5.8,
                )
            scene.arrows.append(arr)
            if ann.get("label"):
                off = float(ann.get("label_offset_bl", 0.45)) * bond_len + (8.0 if is_blocked else 0.0)
                scene.captions.append({
                    "text": ann["label"],
                    "x": apex[0] + out_dir[0] * off + float(ann.get("label_dx_bl", 0.0)) * bond_len,
                    "y": apex[1] + out_dir[1] * off + float(ann.get("label_dy_bl", 0.0)) * bond_len + 0.3 * label_size,
                    "justification": "Center",
                    "color_idx": acol,
                    "size": float(ann.get("label_size", max(11.0, label_size - 1.5))),
                })

        elif kind in ("bracket", "pair_bracket"):
            pad = float(ann.get("pad_pt", 10.0))
            if "bbox" in ann:
                bx0, by0, bx1, by1 = [float(v) for v in ann["bbox"]]
            elif "mols" in ann:
                mol_idxs = [int(i) for i in ann["mols"] if 0 <= int(i) < len(asms)]
                bbs = [_mol_visual_bbox(asms[i], pad, label_size, bond_len=bond_len) for i in mol_idxs]
                bx0 = min(b[0] for b in bbs)
                by0 = min(b[1] for b in bbs)
                bx1 = max(b[2] for b in bbs)
                by1 = max(b[3] for b in bbs)
                if ann.get("plus_between") and len(mol_idxs) >= 2:
                    ordered_mols = sorted(
                        [(_mol_visual_bbox(asms[i], 0.0, label_size, bond_len=bond_len), i) for i in mol_idxs],
                        key=lambda t: t[0][0],
                    )
                    for k_p in range(len(ordered_mols) - 1):
                        b_l = ordered_mols[k_p][0]
                        b_r = ordered_mols[k_p + 1][0]
                        px_plus = 0.5 * (b_l[2] + b_r[0])
                        py_plus = 0.25 * (b_l[1] + b_l[3] + b_r[1] + b_r[3]) + 0.35 * label_size
                        scene.captions.append({
                            "text": "+",
                            "x": px_plus,
                            "y": py_plus,
                            "justification": "Center",
                            "color_idx": _resolve_col(ann.get("color", "fg"), style, default=3),
                            "face": 1,
                            "size": label_size + 1.0,
                        })
            else:
                mi = int(ann.get("mol", 0))
                bx0, by0, bx1, by1 = _mol_visual_bbox(asms[mi], pad, label_size, bond_len=bond_len)
            bstyle = ann.get("style", "Square")
            bcol = _resolve_col(ann.get("color", "fg"), style, default=3)
            scene.graphics.append({
                "kind": "bracket",
                "bracket_type": bstyle,
                "p1": (bx0, by1),
                "p2": (bx0, by0),
                "color_idx": bcol,
                "lip_size": float(ann.get("lip_size", 60.0)),
            })
            scene.graphics.append({
                "kind": "bracket",
                "bracket_type": bstyle,
                "p1": (bx1, by0),
                "p2": (bx1, by1),
                "color_idx": bcol,
                "lip_size": float(ann.get("lip_size", 60.0)),
            })
            if ann.get("superscript"):
                sup_s = str(ann["superscript"])
                scene.captions.append({
                    "text": f"^{{{sup_s}}}" if not sup_s.startswith("^") else sup_s,
                    "x": bx1 + 5.0,
                    "y": by0 + 10.0,
                    "justification": "Left",
                    "color_idx": bcol,
                    "size": label_size,
                })
            if ann.get("subscript"):
                sub_s = str(ann["subscript"])
                scene.captions.append({
                    "text": f"_{{{sub_s}}}" if not sub_s.startswith("_") else sub_s,
                    "x": bx1 + 5.0,
                    "y": by1 - 2.0,
                    "justification": "Left",
                    "color_idx": bcol,
                    "size": label_size,
                })

        elif kind == "pi_coord":
            mi = int(ann.get("mol", 0))
            if 0 <= mi < len(asms):
                mol = asms[mi]
                bp = _find_bond_pair(mol, ann.get("bond", "triple"))
                if bp is not None:
                    nu, nv = mol.nodes[bp[0]], mol.nodes[bp[1]]
                    mx = 0.5 * (nu["x"] + nv["x"])
                    my = 0.5 * (nu["y"] + nv["y"])
                    vx, vy = nv["x"] - nu["x"], nv["y"] - nu["y"]
                    ln = math.hypot(vx, vy) or 1.0
                    n1 = (-vy / ln, vx / ln)
                    n2 = (vy / ln, -vx / ln)
                    side = str(ann.get("side", "auto")).lower()
                    if side == "up":
                        nx, ny = n1 if n1[1] <= n2[1] else n2
                    elif side == "down":
                        nx, ny = n1 if n1[1] >= n2[1] else n2
                    elif side == "left":
                        nx, ny = n1 if n1[0] <= n2[0] else n2
                    elif side == "right":
                        nx, ny = n1 if n1[0] >= n2[0] else n2
                    else:
                        mb = mol.bbox(pad=0.0)
                        mcx, mcy = 0.5 * (mb[0] + mb[2]), 0.5 * (mb[1] + mb[3])
                        dot1 = (mx - mcx) * n1[0] + (my - mcy) * n1[1]
                        dot2 = (mx - mcx) * n2[0] + (my - mcy) * n2[1]
                        nx, ny = n1 if dot1 >= dot2 else n2
                    pcol = _resolve_col(ann.get("color", "fg"), style, default=3)
                    lw_p = float(ann.get("line_width", 1.5))
                    if ann.get("metal_atom"):
                        m_pt = _resolve_anchor_point(ann["metal_atom"], asms, bond_len)
                        mdx, mdy = m_pt[0] - mx, m_pt[1] - my
                        mlen = math.hypot(mdx, mdy) or 1.0
                        trim_m = min(0.38 * bond_len, 0.35 * mlen)
                        end_pt = (m_pt[0] - (mdx / mlen) * trim_m, m_pt[1] - (mdy / mlen) * trim_m)
                        scene.dividers.append({
                            "p1": (mx, my),
                            "p2": end_pt,
                            "color_idx": pcol,
                            "line_width": lw_p,
                            "line_type": "Dashed" if ann.get("dashed", False) else "",
                        })
                    else:
                        tlen = float(ann.get("length_bl", 1.15)) * bond_len
                        end_pt = (mx + nx * tlen, my + ny * tlen)
                        scene.dividers.append({
                            "p1": (mx, my),
                            "p2": end_pt,
                            "color_idx": pcol,
                            "line_width": lw_p,
                            "line_type": "Dashed" if ann.get("dashed", False) else "",
                        })
                        if ann.get("metal_label"):
                            loff = 0.42 * bond_len
                            lx = end_pt[0] + nx * loff
                            ly = end_pt[1] + ny * loff + 0.35 * label_size
                            just_p = "Left" if nx > 0.45 else ("Right" if nx < -0.45 else "Center")
                            scene.captions.append({
                                "text": str(ann["metal_label"]),
                                "x": lx,
                                "y": ly,
                                "justification": just_p,
                                "color_idx": pcol,
                                "face": 1,
                                "size": float(ann.get("label_size", label_size)),
                            })

        elif kind in ("electron_push", "fishhook"):
            default_mi = int(ann.get("mol", 0))

            def _resolve_mech_pt(raw_ref: Any) -> Tuple[float, float]:
                if isinstance(raw_ref, (str, int)) and not isinstance(raw_ref, bool):
                    if 0 <= default_mi < len(asms):
                        aid_m = _resolve_mol_atom_ref(asms[default_mi], raw_ref)
                        if aid_m and aid_m in asms[default_mi].nodes:
                            nd_m = asms[default_mi].nodes[aid_m]
                            return (float(nd_m["x"]), float(nd_m["y"]))
                return _resolve_anchor_point(raw_ref, asms, bond_len)

            from_ref = ann.get("from")
            if from_ref is None:
                if ann.get("from_bond") is not None:
                    from_ref = {"mol": default_mi, "bond": ann["from_bond"]}
                elif ann.get("from_atom") is not None:
                    from_ref = ann["from_atom"]
            to_ref = ann.get("to")
            if to_ref is None:
                if ann.get("to_bond") is not None:
                    to_ref = {"mol": default_mi, "bond": ann["to_bond"]}
                elif ann.get("to_atom") is not None:
                    to_ref = ann["to_atom"]

            p0_raw = _resolve_mech_pt(from_ref)
            p1_raw = _resolve_mech_pt(to_ref)
            dx, dy = p1_raw[0] - p0_raw[0], p1_raw[1] - p0_raw[1]
            dist = math.hypot(dx, dy) or 1.0
            trim = float(ann.get("trim_bl", 0.24)) * bond_len
            if dist > 2.4 * trim:
                ux, uy = dx / dist, dy / dist
                p0 = (p0_raw[0] + ux * trim, p0_raw[1] + uy * trim)
                p1 = (p1_raw[0] - ux * trim, p1_raw[1] - uy * trim)
            else:
                p0, p1 = p0_raw, p1_raw
            curv_ep = float(ann.get("curvature", 0.35))
            n_el = 1 if kind == "fishhook" else int(ann.get("electrons", 2))
            if ann.get("head_type") is not None:
                htype = str(ann["head_type"])
            elif n_el == 1:
                barb_dir = str(ann.get("barb", "out") or "out").strip().lower()
                if barb_dir == "left":
                    htype = "HalfLeft"
                elif barb_dir == "right":
                    htype = "HalfRight"
                elif barb_dir == "in":
                    htype = "HalfRight" if curv_ep >= 0.0 else "HalfLeft"
                else:
                    htype = "HalfLeft" if curv_ep >= 0.0 else "HalfRight"
            else:
                htype = "Full"
            ep_col = _resolve_col(ann.get("color", "fg" if is_minimal else "accent_blue"), style, default=3 if is_minimal else 4)
            arr, apex_ep, out_ep = build_curved_arrow_spec(
                p0,
                p1,
                curvature=curv_ep,
                color_idx=ep_col,
                double_headed=False,
                head_type=htype,
                line_type="Dashed" if ann.get("dashed") else "",
                line_width=float(ann.get("line_width", 1.35)),
                head_size=int(ann.get("head_size", 850)),
            )
            scene.arrows.append(arr)
            if ann.get("label"):
                lbl_sz_ep = float(ann.get("label_size", max(11.0, label_size - 2.0)))
                ldist_ep = float(ann.get("label_offset_bl", 0.45)) * bond_len
                lx_ep = apex_ep[0] + out_ep[0] * ldist_ep + float(ann.get("label_dx_bl", 0.0)) * bond_len
                ly_ep = apex_ep[1] + out_ep[1] * ldist_ep + float(ann.get("label_dy_bl", 0.0)) * bond_len + 0.30 * lbl_sz_ep
                just_ep = "Left" if out_ep[0] > 0.45 else ("Right" if out_ep[0] < -0.45 else "Center")
                scene.captions.append({
                    "text": str(ann["label"]),
                    "x": lx_ep,
                    "y": ly_ep,
                    "justification": ann.get("label_just", just_ep),
                    "color_idx": ep_col,
                    "size": lbl_sz_ep,
                })

        elif kind == "lone_pair":
            at_d = ann.get("at") if isinstance(ann.get("at"), dict) else {}
            mi = int(at_d.get("mol", ann.get("mol", 0)))
            if 0 <= mi < len(asms):
                mol = asms[mi]
                raw_aref = at_d.get("atom", ann.get("atom", ann.get("target", ann.get("atom_id"))))
                aid = _resolve_mol_atom_ref(mol, raw_aref)
                if aid and aid in mol.nodes:
                    nd = mol.nodes[aid]
                    nx_a, ny_a = float(nd["x"]), float(nd["y"])
                    nbr_angs: List[float] = []
                    for bd in mol.bonds:
                        other_id = bd["e"] if bd["b"] == aid else (bd["b"] if bd["e"] == aid else None)
                        if other_id and other_id in mol.nodes:
                            on = mol.nodes[other_id]
                            nbr_angs.append(math.atan2(float(on["y"]) - ny_a, float(on["x"]) - nx_a))
                    if ann.get("angle_deg") is not None:
                        open_ang = math.radians(float(ann["angle_deg"]))
                    elif not nbr_angs:
                        open_ang = -0.5 * math.pi
                    elif len(nbr_angs) == 1:
                        open_ang = nbr_angs[0] + math.pi
                    else:
                        s_angs = sorted(nbr_angs)
                        best_gap = -1.0
                        open_ang = -0.5 * math.pi
                        for idx_a in range(len(s_angs)):
                            a_curr = s_angs[idx_a]
                            a_next = s_angs[(idx_a + 1) % len(s_angs)] + (2.0 * math.pi if idx_a + 1 == len(s_angs) else 0.0)
                            gap_a = a_next - a_curr
                            if gap_a > best_gap:
                                best_gap = gap_a
                                open_ang = a_curr + 0.5 * gap_a
                    has_lbl = bool(
                        nd.get("custom_text")
                        or nd.get("explicit_label")
                        or int(nd.get("element", 6)) != 6
                        or int(nd.get("charge") or 0) != 0
                        or int(nd.get("isotope") or 0) != 0
                        or len(nbr_angs) == 0
                    )
                    if ann.get("dist_bl") is not None or ann.get("offset_bl") is not None:
                        dot_dist = float(ann.get("dist_bl", ann.get("offset_bl", 0.50))) * bond_len
                    else:
                        dot_dist = (0.50 * bond_len) if has_lbl else max(6.0, 0.28 * bond_len)
                    n_pairs = max(1, min(3, int(ann.get("pairs", 1))))
                    if n_pairs == 1:
                        pair_angs = [open_ang]
                    elif n_pairs == 2:
                        spread = 0.85 if len(nbr_angs) <= 1 else 0.55
                        pair_angs = [open_ang - spread, open_ang + spread]
                    else:
                        pair_angs = [open_ang - 0.85, open_ang, open_ang + 0.85]
                    half_sep = 0.5 * float(ann.get("spacing_pt", 4.6))
                    dot_r = float(ann.get("radius", 2.0))
                    lp_col = _resolve_col(ann.get("color", "fg"), style, default=3)
                    for pang in pair_angs:
                        rx_lp = nx_a + dot_dist * math.cos(pang)
                        ry_lp = ny_a + dot_dist * math.sin(pang)
                        tx_p = -math.sin(pang) * half_sep
                        ty_p = math.cos(pang) * half_sep
                        for sgn_d in (-1.0, 1.0):
                            scene.graphics.append({
                                "kind": "symbol",
                                "symbol_type": "Electron",
                                "center": (rx_lp + sgn_d * tx_p, ry_lp + sgn_d * ty_p),
                                "radius": dot_r,
                                "color_idx": lp_col,
                            })

        elif kind == "highlight":
            mi = int(ann.get("mol", 0))
            if 0 <= mi < len(asms):
                mol = asms[mi]
                col_h = ann.get("color", "#FDE68A")
                op_h = float(ann.get("opacity", 0.30))
                ha_spec = None
                hr_spec = None
                if ann.get("atoms") is not None or ann.get("atom") is not None:
                    ha_spec = {
                        "atoms": list(ann["atoms"]) if ann.get("atoms") is not None else [ann["atom"]],
                        "color": col_h,
                        "opacity": op_h,
                        "radius_bl": float(ann.get("radius_bl", 0.40)),
                    }
                if ann.get("rings") is not None or ann.get("ring") is not None:
                    hr_spec = {
                        "rings": list(ann["rings"]) if ann.get("rings") is not None else [ann["ring"]],
                        "color": col_h,
                        "opacity": op_h,
                        "radius_scale": float(ann.get("radius_scale", 1.02)),
                    }
                apply_molecule_highlights(mol, ha_spec, hr_spec, style, bond_len)

        elif kind == "ring_circle":
            mi = int(ann.get("mol", 0))
            if 0 <= mi < len(asms):
                mol = asms[mi]
                r_atoms = list(ann.get("atoms", []))
                if not r_atoms:
                    # Find first aromatic (order>=1.4) or conjugated >=2-double-bond 5/6-membered cycle
                    ar_adj: Dict[str, List[str]] = {}
                    all_adj: Dict[str, List[str]] = {}
                    db_set = set()
                    for bd in mol.bonds:
                        all_adj.setdefault(bd["b"], []).append(bd["e"])
                        all_adj.setdefault(bd["e"], []).append(bd["b"])
                        ov = float(bd.get("order", 1.0))
                        if ov >= 1.4:
                            ar_adj.setdefault(bd["b"], []).append(bd["e"])
                            ar_adj.setdefault(bd["e"], []).append(bd["b"])
                        if ov >= 1.9:
                            db_set.add(tuple(sorted((bd["b"], bd["e"]))))
                    for start_a in sorted(ar_adj):
                        stack = [[start_a]]
                        found_c = None
                        while stack and not found_c:
                            pth = stack.pop()
                            if len(pth) in (5, 6) and pth[-1] in all_adj.get(pth[0], []):
                                has_ar_15 = any(float(bd.get("order", 1.0)) == 1.5 for bd in mol.bonds if bd["b"] in pth and bd["e"] in pth)
                                db_cnt = sum(1 for k_p in range(len(pth)) if tuple(sorted((pth[k_p], pth[(k_p + 1) % len(pth)]))) in db_set)
                                if has_ar_15 or db_cnt >= 2:
                                    found_c = pth
                                    break
                            if len(pth) < 6:
                                for nxt_a in all_adj.get(pth[-1], []):
                                    if nxt_a not in pth:
                                        stack.append(pth + [nxt_a])
                        if found_c:
                            r_atoms = found_c
                            break
                pts_rc = [(mol.nodes[a]["x"], mol.nodes[a]["y"]) for a in r_atoms if a in mol.nodes]
                if len(pts_rc) >= 4:
                    rcx = sum(p[0] for p in pts_rc) / len(pts_rc)
                    rcy = sum(p[1] for p in pts_rc) / len(pts_rc)
                    rad_mean = sum(math.hypot(p[0] - rcx, p[1] - rcy) for p in pts_rc) / len(pts_rc)
                    r_circ = rad_mean * float(ann.get("radius_scale", 0.58))
                    r_col = _resolve_col(ann.get("color", "fg"), style, default=3)
                    is_dash_c = bool(ann.get("dashed", True))
                    n_segs = 24
                    for ks in range(n_segs):
                        if is_dash_c and (ks % 2 == 1):
                            continue
                        a0_r = 2.0 * math.pi * ks / n_segs
                        a1_r = 2.0 * math.pi * (ks + 1) / n_segs
                        scene.dividers.append({
                            "p1": (rcx + r_circ * math.cos(a0_r), rcy + r_circ * math.sin(a0_r)),
                            "p2": (rcx + r_circ * math.cos(a1_r), rcy + r_circ * math.sin(a1_r)),
                            "color_idx": r_col,
                            "line_width": float(ann.get("line_width", 1.3)),
                        })

        elif kind == "circled_charge":
            mi = int(ann.get("mol", 0))
            if 0 <= mi < len(asms):
                mol = asms[mi]
                aid = _find_atom_id(mol, str(ann.get("atom", "O5")))
                if aid and aid in mol.nodes:
                    nd = mol.nodes[aid]
                    if ann.get("suppress_inline_charge", True):
                        nd["suppress_inline_charge"] = True
                    sign_s = str(ann.get("sign", "+")).strip()
                    stype = "CircleMinus" if sign_s in ("-", "minus", "CircleMinus") else "CirclePlus"
                    dx_c = float(ann.get("dx_bl", 0.45)) * bond_len
                    dy_c = float(ann.get("dy_bl", -0.45)) * bond_len
                    rad_pt = float(ann.get("radius", 10.5))
                    ccol = _resolve_col(ann.get("color", "fg"), style, default=3)
                    scene.graphics.append({
                        "kind": "symbol",
                        "symbol_type": stype,
                        "center": (float(nd["x"]) + dx_c, float(nd["y"]) + dy_c),
                        "radius": rad_pt,
                        "color_idx": ccol,
                    })

        elif kind == "markush_pg":
            continue

        elif kind in ("text", "line", "box", "arrow"):
            def _resolve_bl_pt(pt_ref: Any) -> Optional[Tuple[float, float]]:
                if pt_ref is None:
                    return None
                if isinstance(pt_ref, (list, tuple)) and len(pt_ref) >= 2:
                    return (float(pt_ref[0]) * bond_len, float(pt_ref[1]) * bond_len)
                if isinstance(pt_ref, dict):
                    return _resolve_anchor_point(pt_ref, asms, bond_len)
                if isinstance(pt_ref, int) and not isinstance(pt_ref, bool) and 0 <= pt_ref < len(asms):
                    vf_p = compute_visual_frame(asms[pt_ref], style, include_implicit_h=True)
                    return vf_p.core_anchor
                if isinstance(pt_ref, str) and asms:
                    aid_p = _find_atom_id(asms[0], pt_ref)
                    if aid_p and aid_p in asms[0].nodes:
                        nd_p = asms[0].nodes[aid_p]
                        return (float(nd_p["x"]), float(nd_p["y"]))
                return None

            if kind == "text":
                txt_v = str(ann.get("text") or "")
                if not txt_v:
                    continue
                if ann.get("target") is not None:
                    base_pt = _resolve_bl_pt(ann["target"]) or (0.0, 0.0)
                    off_raw = ann.get("offset_bl")
                    if isinstance(off_raw, (list, tuple)) and len(off_raw) >= 2:
                        dx_t, dy_t = float(off_raw[0]) * bond_len, float(off_raw[1]) * bond_len
                    else:
                        dx_t = float(ann.get("dx_bl", 0.0)) * bond_len
                        dy_t = float(ann.get("dy_bl", 0.0)) * bond_len
                    tx_g, ty_g = base_pt[0] + dx_t, base_pt[1] + dy_t
                elif isinstance(ann.get("pos_bl"), (list, tuple)) and len(ann["pos_bl"]) >= 2:
                    tx_g = float(ann["pos_bl"][0]) * bond_len
                    ty_g = float(ann["pos_bl"][1]) * bond_len
                else:
                    tx_g = float(ann.get("x_bl", 0.0)) * bond_len
                    ty_g = float(ann.get("y_bl", 0.0)) * bond_len
                sz_t = float(ann.get("size", label_size))
                if ann.get("face") is not None:
                    face_t = int(ann["face"])
                else:
                    face_t = (1 if ann.get("bold") else 0) | (2 if ann.get("italic") else 0)
                al_raw = str(ann.get("align", ann.get("justification", "center")) or "center").strip().lower()
                just_t = {"left": "Left", "right": "Right", "center": "Center"}.get(al_raw, "Center")
                col_t = _resolve_col(ann.get("color", "fg"), style, default=3)
                scene.captions.append({
                    "text": txt_v,
                    "x": tx_g,
                    "y": ty_g,
                    "justification": just_t,
                    "color_idx": col_t,
                    "face": face_t,
                    "size": sz_t,
                })

            elif kind == "line":
                p1_src = ann.get("from_bl") if ann.get("from_bl") is not None else (
                    ann.get("p1_bl") if ann.get("p1_bl") is not None else ann.get("from", ann.get("p1"))
                )
                p2_src = ann.get("to_bl") if ann.get("to_bl") is not None else (
                    ann.get("p2_bl") if ann.get("p2_bl") is not None else ann.get("to", ann.get("p2"))
                )
                p1_l = _resolve_bl_pt(p1_src)
                p2_l = _resolve_bl_pt(p2_src)
                if p1_l is None or p2_l is None:
                    continue
                col_l = _resolve_col(ann.get("color", "fg"), style, default=3)
                lw_l = float(ann.get("width", ann.get("line_width", 1.4)))
                scene.dividers.append({
                    "p1": p1_l,
                    "p2": p2_l,
                    "color_idx": col_l,
                    "line_width": lw_l,
                    "line_type": "Dashed" if bool(ann.get("dashed", False)) else "",
                })

            elif kind == "box":
                if ann.get("target") is not None:
                    pad_b = float(ann.get("pad_bl", 0.45)) * bond_len
                    tgt_b = ann["target"]
                    if isinstance(tgt_b, int) and not isinstance(tgt_b, bool) and 0 <= tgt_b < len(asms):
                        bx0, by0, bx1, by1 = _mol_visual_bbox(asms[tgt_b], pad_b, label_size, bond_len=bond_len)
                    elif isinstance(tgt_b, (list, tuple)) and tgt_b and all(
                        isinstance(i, int) and not isinstance(i, bool) for i in tgt_b
                    ):
                        bbs_b = [_mol_visual_bbox(asms[i], pad_b, label_size, bond_len=bond_len) for i in tgt_b if 0 <= i < len(asms)]
                        if not bbs_b:
                            continue
                        bx0 = min(b[0] for b in bbs_b)
                        by0 = min(b[1] for b in bbs_b)
                        bx1 = max(b[2] for b in bbs_b)
                        by1 = max(b[3] for b in bbs_b)
                    elif isinstance(tgt_b, dict) and tgt_b.get("mol") is not None and 0 <= int(tgt_b["mol"]) < len(asms):
                        bx0, by0, bx1, by1 = _mol_visual_bbox(asms[int(tgt_b["mol"])], pad_b, label_size, bond_len=bond_len)
                    else:
                        continue
                else:
                    w_b = float(ann.get("width_bl", 2.0)) * bond_len
                    h_b = float(ann.get("height_bl", 1.5)) * bond_len
                    x_b = float(ann.get("x_bl", 0.0)) * bond_len
                    y_b = float(ann.get("y_bl", 0.0)) * bond_len
                    if str(ann.get("anchor", "top_left") or "top_left").strip().lower() == "center":
                        bx0, by0, bx1, by1 = x_b - 0.5 * w_b, y_b - 0.5 * h_b, x_b + 0.5 * w_b, y_b + 0.5 * h_b
                    else:
                        bx0, by0, bx1, by1 = x_b, y_b, x_b + w_b, y_b + h_b

                rnd_raw = ann.get("rounded", False)
                crad_b = (
                    int(rnd_raw)
                    if (isinstance(rnd_raw, (int, float)) and not isinstance(rnd_raw, bool) and float(rnd_raw) > 1.0)
                    else (450 if rnd_raw else 0)
                )
                is_dash_b = bool(ann.get("dashed", False))
                lw_b = float(ann.get("width", ann.get("line_width", 1.2)))
                col_b = _resolve_col(ann.get("color", "fg"), style, default=3)
                if ann.get("fill"):
                    fill_col_b = _resolve_col(ann["fill"], style, default=21)
                    scene.frames.append({
                        "kind": "rect",
                        "x0": bx0,
                        "y0": by0,
                        "x1": bx1,
                        "y1": by1,
                        "color_idx": fill_col_b,
                        "line_width": 0.0,
                        "fill_solid": True,
                        "z_layer": -5,
                        "rect_type": "RoundEdge Filled" if crad_b else "Filled",
                        "corner_radius": crad_b,
                    })
                if lw_b > 0.0:
                    rt_b: List[str] = []
                    if crad_b:
                        rt_b.append("RoundEdge")
                    if is_dash_b:
                        rt_b.append("Dashed")
                    scene.frames.append({
                        "kind": "rect",
                        "x0": bx0,
                        "y0": by0,
                        "x1": bx1,
                        "y1": by1,
                        "color_idx": col_b,
                        "line_width": lw_b,
                        "fill_solid": False,
                        "z_layer": 0,
                        "rect_type": " ".join(rt_b),
                        "corner_radius": crad_b,
                    })

            elif kind == "arrow":
                p0_src = ann.get("from_bl") if ann.get("from_bl") is not None else (
                    ann.get("p1_bl") if ann.get("p1_bl") is not None else ann.get("from", ann.get("p1"))
                )
                p1_src = ann.get("to_bl") if ann.get("to_bl") is not None else (
                    ann.get("p2_bl") if ann.get("p2_bl") is not None else ann.get("to", ann.get("p2"))
                )
                p0_a = _resolve_bl_pt(p0_src)
                p1_a = _resolve_bl_pt(p1_src)
                if p0_a is None or p1_a is None:
                    continue
                col_a = _resolve_col(ann.get("color", "fg"), style, default=3)
                lw_a = float(ann.get("width", ann.get("line_width", 1.5)))
                is_dash_a = bool(ann.get("dashed", False))
                is_dbl_a = bool(ann.get("double_headed", False))
                curv_a = float(ann.get("curvature", 0.0) or 0.0)
                if abs(curv_a) > 1e-3:
                    arr_g, apex_a, out_dir_a = build_curved_arrow_spec(
                        p0_a,
                        p1_a,
                        curvature=curv_a,
                        color_idx=col_a,
                        double_headed=is_dbl_a,
                        head_type=str(ann.get("head_type", "Full")),
                        line_type="Dashed" if is_dash_a else "",
                        line_width=lw_a,
                        head_size=int(ann.get("head_size", 900)),
                    )
                else:
                    arr_g = {
                        "tail": p0_a,
                        "head": p1_a,
                        "color_idx": col_a,
                        "head_type": str(ann.get("head_type", "Full")),
                        "tail_type": str(ann.get("tail_type", "Full" if is_dbl_a else "")),
                        "line_type": "Dashed" if is_dash_a else "",
                        "line_width": lw_a,
                        "head_size": int(ann.get("head_size", 900)),
                    }
                    apex_a = (0.5 * (p0_a[0] + p1_a[0]), 0.5 * (p0_a[1] + p1_a[1]))
                    dx_a, dy_a = p1_a[0] - p0_a[0], p1_a[1] - p0_a[1]
                    out_dir_a = (0.0, -1.0) if abs(dx_a) >= abs(dy_a) else (1.0, 0.0)
                scene.arrows.append(arr_g)
                if ann.get("label"):
                    lbl_sz_a = float(ann.get("label_size", max(11.0, label_size - 1.0)))
                    off_a = float(ann.get("label_offset_bl", 0.42)) * bond_len
                    just_a = "Left" if out_dir_a[0] > 0.45 else ("Right" if out_dir_a[0] < -0.45 else "Center")
                    if out_dir_a[1] > 0.25:
                        y_adj_a = 0.72 * lbl_sz_a
                    elif out_dir_a[1] < -0.25:
                        y_adj_a = -0.15 * lbl_sz_a
                    else:
                        y_adj_a = 0.34 * lbl_sz_a
                    scene.captions.append({
                        "text": str(ann["label"]),
                        "x": apex_a[0] + out_dir_a[0] * off_a + float(ann.get("label_dx_bl", 0.0)) * bond_len,
                        "y": apex_a[1] + out_dir_a[1] * off_a + float(ann.get("label_dy_bl", 0.0)) * bond_len + y_adj_a,
                        "justification": ann.get("label_just", just_a),
                        "color_idx": col_a,
                        "size": lbl_sz_a,
                    })


def _resolve_col_align(col_align: Any, headers: List[str], n_cols: int) -> List[str]:
    out = ["Center"] * n_cols
    _map = {"left": "Left", "center": "Center", "right": "Right"}
    if isinstance(col_align, (list, tuple)):
        for i in range(min(n_cols, len(col_align))):
            val = _map.get(str(col_align[i]).strip().lower())
            if val:
                out[i] = val
    elif isinstance(col_align, dict):
        for i in range(n_cols):
            raw = col_align.get(i, col_align.get(str(i), col_align.get(headers[i])))
            if raw is not None:
                val = _map.get(str(raw).strip().lower())
                if val:
                    out[i] = val
    return out


def _build_three_line_optimization_table(
    table_spec: Dict[str, Any],
    *,
    headers: List[str],
    norm_rows: List[Tuple[List[str], bool, Any]],
    n_cols: int,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    center_x: float,
    top_y: float,
) -> Dict[str, List[Dict[str, Any]]]:
    """Academic pure B&W 3-line condition screening table (0 boxes/fills/vertical rules)."""
    fg_col = _resolve_col("fg", style, default=3)
    default_best_col = "fg" if _is_minimal_thesis(style) else "thesis_yield_navy"
    best_yield_col = _resolve_col(
        table_spec.get("best_yield_color", table_spec.get("best_color", default_best_col)),
        style,
        default=fg_col if _is_minimal_thesis(style) else 25,
    )
    cell_size = float(table_spec.get("cell_size", style.get("caption_size", max(12.0, label_size - 2.0))))
    hdr_size = float(table_spec.get("header_size", cell_size))
    title_size = float(table_spec.get("title_size", cell_size + 1.0))
    show_title = bool(table_spec.get("show_title", False))
    title = str(table_spec.get("title", "Condition Optimization"))
    footnote = str(table_spec.get("footnote") or "")

    yc_raw = table_spec.get("yield_col", n_cols - 1)
    if isinstance(yc_raw, str):
        yc_low = yc_raw.strip().lower()
        y_col_idx = next((i for i, h in enumerate(headers) if h.strip().lower() == yc_low), n_cols - 1)
    else:
        y_col_idx = int(yc_raw)
        if y_col_idx < 0:
            y_col_idx = max(0, n_cols + y_col_idx)
    y_col_idx = max(0, min(n_cols - 1, y_col_idx))

    hl_yield_raw = list(table_spec.get("highlight_yield_rows", []))
    hl_yield_ints = {int(x) for x in hl_yield_raw if isinstance(x, int) and not isinstance(x, bool)}
    hl_yield_strs = {str(x).strip() for x in hl_yield_raw if isinstance(x, str)}

    row_is_hl: List[bool] = []
    for r_idx, (cells, is_hl, _) in enumerate(norm_rows):
        entry_s = str(cells[0]).strip() if cells else ""
        matched = bool(is_hl) or ((r_idx + 1) in hl_yield_ints) or (entry_s in hl_yield_strs)
        row_is_hl.append(matched)

    def _text_w(txt: Any, sz: float, fc: int = 0) -> float:
        sp = parse_rich_text(txt, default_size=sz, default_face=fc, style=style)
        return estimate_spans_width_height(sp, default_size=sz)[0]

    nat_ws: List[float] = []
    for c_i in range(n_cols):
        hw = _text_w(headers[c_i], hdr_size, 1)
        cw_max = max(
            (_text_w(cells[c_i], cell_size, 1 if (row_is_hl[ri] and c_i == y_col_idx) else 0) for ri, (cells, _, _) in enumerate(norm_rows)),
            default=0.0,
        )
        nat_ws.append(max(hw, cw_max, 26.0))

    pad_each = 16.0
    col_widths = [nw + pad_each for nw in nat_ws]
    sum_w = sum(col_widths)
    max_w = float(style.get("max_content_width_pt", 520.0))
    rxn_w = float(table_spec.get("_reaction_width_pt", 0.0) or 0.0)

    if table_spec.get("table_width_pt") is not None:
        target_w = max(sum(nat_ws) + 8.0 * n_cols, float(table_spec["table_width_pt"]))
    elif rxn_w > 0.0:
        target_w = max(sum_w, 320.0, rxn_w * 0.96)
    else:
        desired_min = min(max_w, 440.0)
        target_w = min(max_w, max(sum_w, desired_min))

    if target_w > sum_w + 1e-3:
        extra = target_w - sum_w
        weight_sum = sum(nat_ws) or float(n_cols)
        col_widths = [cw + extra * (nw / weight_sum) for cw, nw in zip(col_widths, nat_ws)]
    elif target_w < sum_w - 1e-3:
        min_sum = sum(nat_ws) + 6.0 * n_cols
        if target_w >= min_sum:
            avail_pad = target_w - sum(nat_ws)
            col_widths = [nw + avail_pad / float(n_cols) for nw in nat_ws]
        else:
            scale = target_w / max(sum_w, 1.0)
            col_widths = [cw * scale for cw in col_widths]

    total_w = sum(col_widths)
    x0 = center_x - 0.5 * total_w
    x1 = center_x + 0.5 * total_w

    dividers: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []

    cur_y = top_y
    if show_title and title:
        captions.append({
            "text": f"**{title}**" if "**" not in title else title,
            "x": center_x,
            "y": cur_y + 0.85 * title_size,
            "justification": "Center",
            "color_idx": fg_col,
            "face": 1,
            "size": title_size,
        })
        cur_y += 1.45 * title_size

    hdr_y0 = cur_y
    header_h = 1.78 * hdr_size
    hdr_y1 = hdr_y0 + header_h
    hdr_base_y = hdr_y0 + 0.5 * header_h + 0.34 * hdr_size

    dividers.append({"p1": (x0, hdr_y0), "p2": (x1, hdr_y0), "color_idx": fg_col, "line_width": 1.6})
    dividers.append({"p1": (x0, hdr_y1), "p2": (x1, hdr_y1), "color_idx": fg_col, "line_width": 1.0})

    col_bounds: List[Tuple[float, float]] = []
    acc_x = x0
    for cw in col_widths:
        col_bounds.append((acc_x, acc_x + cw))
        acc_x += cw

    aligns = _resolve_col_align(
        table_spec.get("col_align") or table_spec.get("column_aligns"),
        headers,
        n_cols,
    )
    for (cx0, cx1), htxt, j_str in zip(col_bounds, headers, aligns):
        if htxt:
            if j_str == "Left":
                tx_h = cx0 + 6.0
            elif j_str == "Right":
                tx_h = cx1 - 6.0
            else:
                tx_h = 0.5 * (cx0 + cx1)
            captions.append({
                "text": htxt,
                "x": tx_h,
                "y": hdr_base_y,
                "justification": j_str,
                "color_idx": fg_col,
                "face": 1,
                "size": hdr_size,
            })

    row_h = 1.72 * cell_size
    pad_top_rows = 0.22 * cell_size
    pad_bot_rows = 0.28 * cell_size
    for r_idx, (cells, _, _) in enumerate(norm_rows):
        ry = hdr_y1 + pad_top_rows + (r_idx + 0.5) * row_h + 0.32 * cell_size
        is_best_row = row_is_hl[r_idx]
        for c_i, ((cx0, cx1), vtxt, j_str) in enumerate(zip(col_bounds, cells, aligns)):
            if not vtxt:
                continue
            if j_str == "Left":
                tx_c = cx0 + 6.0
            elif j_str == "Right":
                tx_c = cx1 - 6.0
            else:
                tx_c = 0.5 * (cx0 + cx1)
            is_best_cell = is_best_row and (c_i == y_col_idx)
            captions.append({
                "text": str(vtxt),
                "x": tx_c,
                "y": ry,
                "justification": j_str,
                "color_idx": best_yield_col if is_best_cell else fg_col,
                "face": 1 if is_best_cell else 0,
                "size": cell_size,
            })

    body_bot_y = hdr_y1 + pad_top_rows + max(1, len(norm_rows)) * row_h + pad_bot_rows
    dividers.append({"p1": (x0, body_bot_y), "p2": (x1, body_bot_y), "color_idx": fg_col, "line_width": 1.6})

    if footnote:
        fn_size = max(10.0, cell_size - 1.5)
        fn_max_w = max(80.0, (x1 - x0) - 8.0)
        fn_wrapped = wrap_rich_text(footnote, fn_max_w, size=fn_size, face=0, style=style)
        captions.append({
            "text": fn_wrapped,
            "x": x0 + 4.0,
            "y": body_bot_y + 1.20 * fn_size,
            "justification": "Left",
            "color_idx": fg_col,
            "size": fn_size,
        })

    return {"frames": [], "dividers": dividers, "captions": captions}


def build_optimization_table(
    table_spec: Dict[str, Any],
    *,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    center_x: float = 0.0,
    top_y: float = 0.0,
) -> Dict[str, List[Dict[str, Any]]]:
    """Construct native CDXML Condition Optimization table primitives (3-line or card style)."""
    title = str(table_spec.get("title", "Condition Optimization"))
    headers = [
        str(h)
        for h in table_spec.get(
            "headers",
            table_spec.get("columns", ["Entry", "Deviation from standard conditions", "Yield^{a}"]),
        )
    ]
    raw_entries = list(table_spec.get("entries", table_spec.get("rows", [])))
    hl_row_set = {int(i) for i in table_spec.get("highlight_rows", [])}

    norm_rows: List[Tuple[List[str], bool, Any]] = []
    for r_idx, row in enumerate(raw_entries):
        if isinstance(row, dict):
            if len(headers) <= 3 and any(k in row for k in ("entry", "change", "yield")):
                cells = [str(row.get("entry", "")), str(row.get("change", "")), str(row.get("yield", ""))]
            else:
                cells = [str(row.get(h, "")) for h in headers]
            is_hl = bool(row.get("highlight", False)) or (r_idx in hl_row_set)
            hl_mode = row.get("highlight", "row" if r_idx in hl_row_set else False)
        elif isinstance(row, (list, tuple)):
            cells = [str(c) for c in row]
            is_hl = r_idx in hl_row_set
            hl_mode = "row" if is_hl else False
        else:
            cells = [str(row)]
            is_hl = r_idx in hl_row_set
            hl_mode = "row" if is_hl else False
        norm_rows.append((cells, is_hl, hl_mode))

    n_cols = max(len(headers), max((len(c) for c, _, _ in norm_rows), default=0), 1)
    while len(headers) < n_cols:
        headers.append("")
    for cells, _, _ in norm_rows:
        while len(cells) < n_cols:
            cells.append("")

    table_style = str(table_spec.get("table_style", style.get("default_table_style", "card"))).lower()
    if table_style == "three_line":
        return _build_three_line_optimization_table(
            table_spec,
            headers=headers,
            norm_rows=norm_rows,
            n_cols=n_cols,
            style=style,
            bond_len=bond_len,
            label_size=label_size,
            center_x=center_x,
            top_y=top_y,
        )

    default_split = 2 if n_cols <= 3 else 1
    columns_split = 2 if int(table_spec.get("columns_split", default_split)) >= 2 and len(norm_rows) >= 2 else 1
    footnote = table_spec.get("footnote", "")

    border_col = _resolve_col(table_spec.get("border_color", "table_border"), style, default=15)
    title_col = _resolve_col(table_spec.get("title_color", "section_navy"), style, default=13)
    hdr_bg_col = _resolve_col(table_spec.get("header_bg_color", "table_header_bg"), style, default=16)
    if table_spec.get("best_color"):
        opt_col = _resolve_col(table_spec["best_color"], style, default=19)
        row_bg_col: Optional[int] = _resolve_col(table_spec.get("highlight_color", "soft_red_bg"), style, default=22)
    else:
        opt_col = _resolve_col(table_spec.get("highlight_color", "optimal_red"), style, default=19)
        row_bg_col = None
    change_hdr_col = _resolve_col(table_spec.get("change_header_color", "section_navy"), style, default=13)

    cell_size = float(table_spec.get("cell_size", max(12.0, label_size - 0.5)))
    hdr_size = float(table_spec.get("header_size", cell_size + 0.5))
    title_size = float(table_spec.get("title_size", label_size + 1.5))

    half = math.ceil(len(norm_rows) / 2) if columns_split == 2 else len(norm_rows)
    groups = [norm_rows[:half], norm_rows[half:]] if columns_split == 2 else [norm_rows]
    max_rows = max((len(g) for g in groups), default=1)

    def _text_w(txt: Any, sz: float, fc: int = 0) -> float:
        sp = parse_rich_text(txt, default_size=sz, default_face=fc, style=style)
        return estimate_spans_width_height(sp, default_size=sz)[0]

    col_widths: List[float] = []
    for c_i in range(n_cols):
        if n_cols == 3:
            min_cw = (28.0, 80.0, 42.0)[c_i]
            pad_cw = (22.0, 36.0, 26.0)[c_i]
        else:
            min_cw = 30.0
            pad_cw = 26.0
        max_cell_w = max(
            (_text_w(cells[c_i], cell_size, 1 if is_hl else 0) for cells, is_hl, _ in norm_rows),
            default=0.0,
        )
        col_widths.append(max(_text_w(headers[c_i], hdr_size, 1), max_cell_w, min_cw) + pad_cw)

    group_w = sum(col_widths)
    mid_gap = 0.85 * bond_len if columns_split == 2 else 0.0
    pad_x = 0.65 * bond_len
    total_w = columns_split * group_w + mid_gap + 2.0 * pad_x
    min_title_w = _text_w(title, title_size, 1) + 90.0
    if total_w < min_title_w:
        extra = (min_title_w - total_w) / float(columns_split)
        grow_idx = 1 if n_cols > 1 else 0
        col_widths[grow_idx] += extra
        group_w += extra
        total_w = min_title_w

    header_h = 1.95 * hdr_size
    row_h = 1.95 * cell_size
    top_inner_pad = 1.35 * title_size
    bot_inner_pad = 0.55 * bond_len
    body_h = header_h + max_rows * row_h + 0.35 * bond_len
    x0 = center_x - 0.5 * total_w
    x1 = center_x + 0.5 * total_w
    y0 = top_y
    y1 = y0 + top_inner_pad + body_h + bot_inner_pad

    frames: List[Dict[str, Any]] = []
    dividers: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []

    # Split-top outer border around centered table title (consistent across CDXML and SVG/PNG viewers)
    pill_w = max(130.0, _text_w(title, title_size, 1) + 26.0)
    gap_l = max(x0, center_x - 0.5 * pill_w)
    gap_r = min(x1, center_x + 0.5 * pill_w)
    for lp1, lp2 in [
        ((x0, y0), (gap_l, y0)),
        ((gap_r, y0), (x1, y0)),
        ((x0, y0), (x0, y1)),
        ((x1, y0), (x1, y1)),
        ((x0, y1), (x1, y1)),
    ]:
        dividers.append({"p1": lp1, "p2": lp2, "color_idx": border_col, "line_width": 1.6})

    captions.append({
        "text": f"**{title}**" if "**" not in title else title,
        "x": center_x,
        "y": y0 + 0.34 * title_size,
        "justification": "Center",
        "color_idx": title_col,
        "face": 1,
        "size": title_size,
    })

    hdr_y0 = y0 + top_inner_pad
    hdr_y1 = hdr_y0 + header_h
    hdr_base_y = hdr_y0 + 0.5 * header_h + 0.33 * hdr_size

    if columns_split == 2:
        dividers.append({
            "p1": (center_x, hdr_y0 + 2.0),
            "p2": (center_x, y1 - 0.4 * bond_len),
            "color_idx": border_col,
            "line_width": 1.3,
            "line_type": "Dashed",
        })

    if n_cols == 3:
        hdr_cols = [3, change_hdr_col, 3]
    else:
        hdr_cols = [change_hdr_col if ("change_header_color" in table_spec and c == 1) else 3 for c in range(n_cols)]

    for g_idx, grp in enumerate(groups):
        gx0 = x0 + pad_x + g_idx * (group_w + mid_gap)
        gx1 = gx0 + group_w
        frames.append({
            "kind": "rect",
            "x0": gx0,
            "y0": hdr_y0,
            "x1": gx1,
            "y1": hdr_y1,
            "color_idx": hdr_bg_col,
            "line_width": 0.0,
            "fill_solid": True,
            "rect_type": "Filled",
        })
        col_xs: List[float] = []
        acc_x = gx0
        for cw in col_widths:
            col_xs.append(acc_x + 0.5 * cw)
            acc_x += cw
        for cx_col, htxt, hcol in zip(col_xs, headers, hdr_cols):
            if htxt:
                captions.append({
                    "text": htxt,
                    "x": cx_col,
                    "y": hdr_base_y,
                    "justification": "Center",
                    "color_idx": hcol,
                    "face": 1,
                    "size": hdr_size,
                })
        for r_idx, (cells, is_hl, hl_mode) in enumerate(grp):
            row_y0 = hdr_y1 + r_idx * row_h + 0.08 * row_h
            row_y1 = row_y0 + 0.92 * row_h
            if is_hl and row_bg_col is not None:
                frames.append({
                    "kind": "rect",
                    "x0": gx0,
                    "y0": row_y0,
                    "x1": gx1,
                    "y1": row_y1,
                    "color_idx": row_bg_col,
                    "line_width": 0.0,
                    "fill_solid": True,
                    "z_layer": -5,
                    "rect_type": "Filled",
                })
            ry = hdr_y1 + (r_idx + 0.58) * row_h + 0.30 * cell_size
            row_face = 1 if is_hl else 0
            for c_idx_col, (cx_col, vtxt) in enumerate(zip(col_xs, cells)):
                if not vtxt:
                    continue
                is_best_cell = is_hl and (c_idx_col == n_cols - 1 or hl_mode == "row" or bool(table_spec.get("best_color")))
                use_col = opt_col if is_best_cell else 3
                use_fc = 1 if is_best_cell else row_face
                captions.append({
                    "text": str(vtxt),
                    "x": cx_col,
                    "y": ry,
                    "justification": "Center",
                    "color_idx": use_col,
                    "face": use_fc,
                    "size": cell_size,
                })

    if footnote:
        fn_size = max(10.5, label_size - 2.0)
        fn_max_w = max(80.0, (x1 - x0) - 2.0 * pad_x)
        fn_wrapped = wrap_rich_text(str(footnote), fn_max_w, size=fn_size, face=0, style=style)
        captions.append({
            "text": fn_wrapped,
            "x": x0 + pad_x,
            "y": y1 + 1.15 * fn_size,
            "justification": "Left",
            "color_idx": 3,
            "size": fn_size,
        })

    return {"frames": frames, "dividers": dividers, "captions": captions}


def wrap_card_around_scene(
    scene: Any,
    card_spec: Dict[str, Any],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> None:
    """Wrap an already positioned AssembledScene block inside a Shadow/Plain/Dashed card + optional capsule title."""
    pad_x = float(card_spec.get("pad_x_bl", 0.9)) * bond_len
    pad_top = float(card_spec.get("pad_top_bl", 1.1)) * bond_len
    pad_bot = float(card_spec.get("pad_bot_bl", 0.65)) * bond_len
    b = scene_bbox(scene, style, pad=0.0)
    x0, y0, x1, y1 = b[0] - pad_x, b[1] - pad_top, b[2] + pad_x, b[3] + pad_bot
    min_w = max(
        float(card_spec.get("min_width_bl", 0.0)) * bond_len,
        float(card_spec.get("fixed_width", 0.0)),
    )
    if (x1 - x0) < min_w:
        extra = 0.5 * (min_w - (x1 - x0))
        x0 -= extra
        x1 += extra
    min_h = max(
        float(card_spec.get("min_height_bl", 0.0)) * bond_len,
        float(card_spec.get("fixed_height", 0.0)),
    )
    if (y1 - y0) < min_h:
        extra_h = 0.5 * (min_h - (y1 - y0))
        y0 -= extra_h
        y1 += extra_h

    c_style = str(card_spec.get("style", "shadow")).lower()
    col_i = _resolve_col(card_spec.get("color", "frame_slate"), style, default=14)
    capsule = card_spec.get("capsule_title")
    header = card_spec.get("header")
    bg_spec = card_spec.get("bg_color")
    crad = int(card_spec.get("corner_radius", 0))

    if bg_spec:
        bg_col = _resolve_col(bg_spec, style, default=21)
        scene.frames.append({
            "kind": "rect",
            "x0": x0,
            "y0": y0,
            "x1": x1,
            "y1": y1,
            "color_idx": bg_col,
            "line_width": 0.0,
            "fill_solid": True,
            "z_layer": -10,
            "rect_type": "RoundEdge Filled" if crad else "Filled",
            "corner_radius": crad,
        })

    if c_style == "none":
        pass
    elif c_style == "dashed":
        scene.frames.append({
            "kind": "rect",
            "x0": x0,
            "y0": y0,
            "x1": x1,
            "y1": y1,
            "color_idx": col_i,
            "line_width": 0.0,
            "z_layer": 0,
            "rect_type": "Dashed",
            "layout_only": True,
        })
        for lp1, lp2 in [
            ((x0, y0), (x1, y0)),
            ((x1, y0), (x1, y1)),
            ((x1, y1), (x0, y1)),
            ((x0, y1), (x0, y0)),
        ]:
            scene.dividers.append({
                "p1": lp1,
                "p2": lp2,
                "color_idx": col_i,
                "line_width": float(card_spec.get("line_width", 1.4)),
                "line_type": "Dashed",
            })
    else:
        rect_type = "Shadow" if c_style == "shadow" else ("RoundEdge" if crad else "")
        fr_d: Dict[str, Any] = {
            "kind": "rect",
            "x0": x0,
            "y0": y0,
            "x1": x1,
            "y1": y1,
            "color_idx": col_i,
            "line_width": float(card_spec.get("line_width", 1.6)),
            "z_layer": 0,
            "rect_type": rect_type,
        }
        if crad:
            fr_d["corner_radius"] = crad
        if c_style == "shadow":
            fr_d["shadow_size"] = int(card_spec.get("shadow_size", 400))
        scene.frames.append(fr_d)

    if capsule:
        csz = float(card_spec.get("capsule_size", label_size))
        sp = parse_rich_text(capsule, default_size=csz, default_face=1, style=style)
        tw = estimate_spans_width_height(sp, default_size=csz)[0]
        pw = max(120.0, tw + 34.0)
        ph = 1.65 * csz
        cx = 0.5 * (x0 + x1)
        scene.frames.append({
            "kind": "rect",
            "x0": cx - 0.5 * pw,
            "y0": y0 - 0.5 * ph,
            "x1": cx + 0.5 * pw,
            "y1": y0 + 0.5 * ph,
            "color_idx": _resolve_col(card_spec.get("capsule_color", "section_navy"), style, default=13),
            "line_width": 0.0,
            "fill_solid": True,
            "z_layer": 2,
            "rect_type": "RoundEdge Filled",
            "corner_radius": 600,
        })
        scene.captions.append({
            "text": str(capsule),
            "x": cx,
            "y": y0 + 0.34 * csz,
            "justification": "Center",
            "color_idx": 2,  # white text on filled navy capsule
            "face": 1,
            "size": csz,
        })
    elif header:
        hsz = float(card_spec.get("header_size", label_size + 0.5))
        scene.captions.append({
            "text": str(header),
            "x": x0 + 0.65 * bond_len,
            "y": y0 + 1.15 * hsz,
            "justification": "Left",
            "color_idx": _resolve_col(card_spec.get("header_color", "section_navy"), style, default=13),
            "face": 1,
            "size": hsz,
        })


def build_text_card(
    scene_spec: Dict[str, Any],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    scene_cls: Any,
) -> Any:
    """Build a molecule-free styled text/workflow/comparison card AssembledScene."""
    sc = scene_cls(style=style)
    sz = float(scene_spec.get("size", max(11.5, label_size - 0.5)))
    title = scene_spec.get("title")
    sections = list(scene_spec.get("sections", []))
    raw_lines = list(scene_spec.get("lines", scene_spec.get("bullets", [])))
    if raw_lines and not sections:
        sections = [{"heading": None, "bullets": raw_lines}]
    align = str(scene_spec.get("align", "left" if (sections and (sections[0].get("heading") or len(sections[0].get("bullets", [])) > 1)) else "center")).lower()
    lh = float(scene_spec.get("line_spacing", 1.32)) * sz

    # Compute widths of all text lines to center or left-align inside card cleanly
    def _w(txt: str, fsz: float, ffc: int = 0) -> float:
        sp = parse_rich_text(txt, default_size=fsz, default_face=ffc, style=style)
        return estimate_spans_width_height(sp, default_size=fsz)[0]

    max_w = float(scene_spec.get("min_width_bl", 6.5)) * bond_len
    if title:
        max_w = max(max_w, _w(str(title), sz + 1.0, 1))
    for sec in sections:
        if sec.get("heading"):
            max_w = max(max_w, _w(str(sec["heading"]), sz + 0.5, 1))
        for btxt in sec.get("bullets", []):
            max_w = max(max_w, _w(str(btxt), sz, 0))

    x_left = 0.0
    x_center = 0.5 * max_w
    cur_y = 0.0

    if title:
        tsz = sz + 1.0
        sc.captions.append({
            "text": str(title),
            "x": x_center if align == "center" or not sections else x_left,
            "y": cur_y + 0.72 * tsz,
            "justification": "Center" if (align == "center" or not sections) else "Left",
            "color_idx": _resolve_col(scene_spec.get("title_color", "section_navy"), style, default=13),
            "face": 1,
            "size": tsz,
        })
        sp_t = parse_rich_text(str(title), default_size=tsz, default_face=1, style=style)
        _, th_t = estimate_spans_width_height(sp_t, default_size=tsz)
        cur_y += th_t + 0.75 * sz

    for idx_s, sec in enumerate(sections):
        if sec.get("heading"):
            hsz = sz + 0.5
            h_txt = str(sec["heading"])
            sc.captions.append({
                "text": h_txt,
                "x": x_center if align == "center" else x_left,
                "y": cur_y + 0.72 * hsz,
                "justification": "Center" if align == "center" else "Left",
                "color_idx": _resolve_col(sec.get("heading_color", "section_navy"), style, default=13),
                "face": 1,
                "size": hsz,
            })
            _, hh = estimate_spans_width_height(parse_rich_text(h_txt, default_size=hsz, default_face=1, style=style), hsz)
            cur_y += hh + 0.55 * sz
        bcol = _resolve_col(sec.get("bullet_color", scene_spec.get("color", "fg")), style, default=3)
        for btxt in sec.get("bullets", []):
            bs = str(btxt)
            sp_b = parse_rich_text(bs, default_size=sz, style=style)
            _, bh = estimate_spans_width_height(sp_b, default_size=sz)
            sc.captions.append({
                "text": bs,
                "x": x_center if align == "center" else x_left,
                "y": cur_y + 0.72 * sz,
                "justification": "Center" if align == "center" else "Left",
                "color_idx": _resolve_col(sec.get("color", bcol), style, default=bcol),
                "face": 0,
                "size": sz,
            })
            cur_y += max(lh, bh + 0.45 * sz)
        if idx_s < len(sections) - 1:
            cur_y += 0.35 * sz

    # Anchor an explicit right-edge spacer? Estimate_spans_bbox already sets full text bbox!
    if not _resolve_suppress_decorations(scene_spec, style):
        card_opts = dict(scene_spec.get("card", {}))
        card_opts.setdefault("style", scene_spec.get("border_style", "solid"))
        card_opts.setdefault("color", scene_spec.get("border_color", "frame_slate"))
        if "bg_color" in scene_spec:
            card_opts.setdefault("bg_color", scene_spec["bg_color"])
        if "min_width_bl" in scene_spec:
            card_opts.setdefault("min_width_bl", scene_spec["min_width_bl"])
        card_opts.setdefault("pad_x_bl", 0.75)
        card_opts.setdefault("pad_top_bl", 0.55)
        card_opts.setdefault("pad_bot_bl", 0.55)
        wrap_card_around_scene(sc, card_opts, style, bond_len, label_size)
    return sc


def apply_slide_header(
    scene: Any,
    header_spec: Optional[Dict[str, Any]],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> None:
    """Render PPT-style slide header (centered bold-italic title, blue italic subtitle, left square section)."""
    if not header_spec:
        return
    b = scene_bbox(scene, style, pad=0.0)
    cx = 0.5 * (b[0] + b[2])
    y_top = b[1] - 0.75 * bond_len

    section = header_spec.get("section")
    if section:
        ssz = float(header_spec.get("section_size", label_size + 1.5))
        sq_sz = 0.58 * ssz
        sx0 = b[0]
        sy_mid = y_top - 0.38 * ssz
        sq_col = _resolve_col(header_spec.get("square_color", "slide_navy"), style, default=24)
        scene.frames.append({
            "kind": "rect",
            "x0": sx0,
            "y0": sy_mid - 0.5 * sq_sz,
            "x1": sx0 + sq_sz,
            "y1": sy_mid + 0.5 * sq_sz,
            "color_idx": sq_col,
            "line_width": 0.0,
            "fill_solid": True,
            "z_layer": 1,
            "rect_type": "Filled",
        })
        scene.captions.append({
            "text": str(section),
            "x": sx0 + sq_sz + 0.45 * ssz,
            "y": y_top,
            "justification": "Left",
            "color_idx": _resolve_col(header_spec.get("section_color", "fg"), style, default=3),
            "face": 1,
            "size": ssz,
        })
        y_top -= 1.45 * ssz

    subtitle = header_spec.get("subtitle")
    if subtitle:
        sub_sz = float(header_spec.get("subtitle_size", label_size + 2.0))
        scene.captions.append({
            "text": str(subtitle),
            "x": cx,
            "y": y_top,
            "justification": "Center",
            "color_idx": _resolve_col(header_spec.get("subtitle_color", "slide_navy"), style, default=24),
            "face": 2,
            "size": sub_sz,
        })
        y_top -= 1.40 * sub_sz

    title = header_spec.get("title")
    if title:
        t_sz = float(header_spec.get("title_size", label_size + 4.0))
        scene.captions.append({
            "text": str(title),
            "x": cx,
            "y": y_top,
            "justification": "Center",
            "color_idx": _resolve_col(header_spec.get("title_color", "fg"), style, default=3),
            "face": 3,
            "size": t_sz,
        })


def apply_slide_frame(
    scene: Any,
    frame_spec: Any,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> None:
    """Wrap scene inside a 16:9 PPT presentation locator frame (default 1281.0 x 715.5 pt Shadow border)."""
    if not frame_spec:
        return
    if isinstance(frame_spec, dict):
        preset = str(frame_spec.get("preset", "ppt_16_9")).lower()
        target_w = float(frame_spec.get("width_pt", 1281.0 if preset in ("ppt_16_9", "16:9", "") else 1000.0))
        target_h = float(frame_spec.get("height_pt", 715.5 if preset in ("ppt_16_9", "16:9", "") else 600.0))
        border = bool(frame_spec.get("border", True))
        shadow = bool(frame_spec.get("shadow", True))
        shadow_size = int(frame_spec.get("shadow_size", 4))
        bcol = _resolve_col(frame_spec.get("border_color", frame_spec.get("color", "frame_slate")), style, default=14)
        lw_f = float(frame_spec.get("line_width", 1.6))
        if "padding_bl" in frame_spec and frame_spec["padding_bl"] is not None:
            pad_pt = float(frame_spec["padding_bl"]) * bond_len
        else:
            pad_pt = float(frame_spec.get("pad_pt", 36.0))
        hdr_div = bool(frame_spec.get("header_divider", False))
        hdr_div_y = frame_spec.get("header_divider_y_pt")
        title = str(frame_spec.get("title") or "").strip()
        title_col = _resolve_col(frame_spec.get("title_color", "slide_navy"), style, default=24)
        title_sz = float(frame_spec.get("title_size", 18.0))
    else:
        target_w, target_h = 1281.0, 715.5
        border, shadow, shadow_size = True, True, 4
        bcol = _resolve_col("frame_slate", style, default=14)
        lw_f, pad_pt = 1.6, 36.0
        hdr_div, hdr_div_y = False, None
        title = ""
        title_col = _resolve_col("slide_navy", style, default=24)
        title_sz = 18.0

    b = scene_bbox(scene, style, pad=0.0)
    cw = b[2] - b[0]
    ch = b[3] - b[1]
    aspect = target_w / max(1.0, target_h)
    fw = max(target_w, cw + 2.0 * pad_pt)
    fh = max(target_h, ch + 2.0 * pad_pt, fw / aspect)
    fw = max(fw, fh * aspect)
    cx = 0.5 * (b[0] + b[2])
    cy = 0.5 * (b[1] + b[3])
    fx0 = cx - 0.5 * fw
    fy0 = cy - 0.5 * fh
    fx1 = fx0 + fw
    fy1 = fy0 + fh

    if title:
        if shadow:
            scene.frames.insert(0, {
                "kind": "rect",
                "x0": fx0,
                "y0": fy0,
                "x1": fx1,
                "y1": fy1,
                "color_idx": bcol,
                "line_width": 0.0,
                "rect_type": "Shadow",
                "shadow_size": shadow_size,
                "z_layer": -10,
            })
        if border:
            sp_t = parse_rich_text(title, default_size=title_sz, default_face=3, style=style)
            tw_t, _ = estimate_spans_width_height(sp_t, default_size=title_sz)
            gap_w = tw_t + 28.0
            gap_l = max(fx0, cx - 0.5 * gap_w)
            gap_r = min(fx1, cx + 0.5 * gap_w)
            for lp1, lp2 in [
                ((fx0, fy0), (gap_l, fy0)),
                ((gap_r, fy0), (fx1, fy0)),
                ((fx0, fy0), (fx0, fy1)),
                ((fx1, fy0), (fx1, fy1)),
                ((fx0, fy1), (fx1, fy1)),
            ]:
                scene.dividers.append({"p1": lp1, "p2": lp2, "color_idx": bcol, "line_width": lw_f})
        scene.captions.append({
            "text": title,
            "x": cx,
            "y": fy0 + 0.34 * title_sz,
            "justification": "Center",
            "color_idx": title_col,
            "face": 3,
            "size": title_sz,
        })
    elif border:
        scene.frames.insert(0, {
            "kind": "rect",
            "x0": fx0,
            "y0": fy0,
            "x1": fx1,
            "y1": fy1,
            "color_idx": bcol,
            "line_width": lw_f,
            "rect_type": "Shadow" if shadow else "",
            "shadow_size": shadow_size if shadow else 0,
            "z_layer": -10,
        })
    if hdr_div or hdr_div_y is not None:
        div_y = (fy0 + float(hdr_div_y)) if hdr_div_y is not None else (b[1] + 2.2 * label_size)
        scene.dividers.append({
            "p1": (fx0, div_y),
            "p2": (fx1, div_y),
            "color_idx": _resolve_col("fg", style, default=3),
            "line_width": float(style.get("line_width", 1.59)),
        })


def layout_three_line_scope(
    asms: List[Any],
    scene_spec: Dict[str, Any],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    scene_cls: Any,
) -> Any:
    """Arrange substrates in a group-meeting 3-line horizontal-rule scope table with blue group headers."""
    sc = scene_cls(style=style, molecules=asms)
    groups = list(scene_spec.get("groups", []))
    if not groups:
        groups = [{"title": "", "items": list(range(len(asms))), "per_row": int(scene_spec.get("per_row", 4))}]
    titles = list(scene_spec.get("titles", []))
    subtitles = list(scene_spec.get("subtitles", []))
    is_minimal = _is_minimal_thesis(style)
    rule_col = _resolve_col(
        scene_spec.get("rule_color", "fg" if is_minimal else "slide_navy"),
        style,
        default=3 if is_minimal else 24,
    )
    default_per_row = max(1, int(scene_spec.get("per_row", 4)))
    col_gap = float(scene_spec.get("col_gap_bl", 2.0)) * bond_len
    row_gap = float(scene_spec.get("row_gap_bl", 2.2)) * bond_len
    bboxes = [m.bbox(pad=0.35 * bond_len) for m in asms]
    cell_w = max((b[2] - b[0] for b in bboxes), default=4.0 * bond_len) + col_gap

    # Determine unified table width across all groups
    max_cols = max((min(len(g.get("items", [])), int(g.get("per_row", default_per_row))) for g in groups), default=1)
    max_cols = max(1, max_cols)
    max_gtitle_w = 0.0
    for grp in groups:
        gt = str(grp.get("title", ""))
        if gt:
            gsz = float(grp.get("title_size", label_size + 0.5))
            sp_g = parse_rich_text(gt, default_size=gsz, default_face=3, style=style)
            max_gtitle_w = max(max_gtitle_w, estimate_spans_width_height(sp_g, default_size=gsz)[0])
    hdr_pad_w = max(4.2 * bond_len, max_gtitle_w + 0.9 * bond_len) if any(g.get("title") for g in groups) else 0.0
    table_w = max(max_cols * cell_w + hdr_pad_w + 1.0 * bond_len, float(scene_spec.get("min_width_bl", 12.0)) * bond_len)

    x0 = 0.0
    x1 = table_w
    y_top = 0.0
    # Top 3-line navy rule
    sc.dividers.append({"p1": (x0, y_top), "p2": (x1, y_top), "color_idx": rule_col, "line_width": 2.1})
    cur_y = y_top + 0.55 * bond_len

    for g_idx, grp in enumerate(groups):
        items = [int(i) for i in grp.get("items", []) if 0 <= int(i) < len(asms)]
        per_row = max(1, int(grp.get("per_row", default_per_row)))
        g_title = str(grp.get("title", ""))
        g_col = _resolve_col(
            grp.get("title_color", "fg" if is_minimal else "slide_navy"),
            style,
            default=3 if is_minimal else 24,
        )
        n_rows = max(1, math.ceil(len(items) / float(per_row))) if items else 1
        g_y0 = cur_y

        row_y = g_y0
        for r_i in range(n_rows):
            row_items = items[r_i * per_row:(r_i + 1) * per_row]
            max_h = max(((bboxes[i][3] - bboxes[i][1]) for i in row_items), default=2.2 * bond_len)
            cy_mol = row_y + 0.5 * max_h
            start_x = x0 + (hdr_pad_w if hdr_pad_w > 0 else 0.4 * bond_len)
            avail_w = (x1 - start_x) - 0.3 * bond_len
            step_x = avail_w / float(max(len(row_items), 1))
            max_cap_bot = cy_mol + 0.5 * max_h
            for c_i, m_idx in enumerate(row_items):
                b = bboxes[m_idx]
                cx_cell = start_x + (c_i + 0.5) * step_x
                asms[m_idx].translate(cx_cell - 0.5 * (b[0] + b[2]), cy_mol - 0.5 * (b[1] + b[3]))
                nb = asms[m_idx].bbox(pad=0.35 * bond_len)
                ny_t = cy_mol + 0.5 * max_h + 1.05 * label_size
                if m_idx < len(titles) and titles[m_idx]:
                    sc.captions.append({
                        "text": str(titles[m_idx]),
                        "x": cx_cell,
                        "y": ny_t,
                        "justification": "Center",
                        "color_idx": 3,
                        "face": 1,
                        "size": max(11.5, label_size - 0.5),
                    })
                    ny_t += 1.25 * label_size
                    max_cap_bot = max(max_cap_bot, ny_t)
                if m_idx < len(subtitles) and subtitles[m_idx]:
                    sc.captions.append({
                        "text": str(subtitles[m_idx]),
                        "x": cx_cell,
                        "y": ny_t,
                        "justification": "Center",
                        "color_idx": 3,
                        "size": max(11.0, label_size - 1.0),
                    })
                    max_cap_bot = max(max_cap_bot, ny_t + 0.8 * label_size)
                max_cap_bot = max(max_cap_bot, nb[3])
            row_y = max_cap_bot + (0.65 * bond_len if r_i < n_rows - 1 else 0.45 * bond_len)

        if g_title:
            sc.captions.append({
                "text": g_title,
                "x": x0 + 0.45 * bond_len,
                "y": 0.5 * (g_y0 + row_y) + 0.35 * label_size,
                "justification": "Left",
                "color_idx": g_col,
                "face": 3,
                "size": float(grp.get("title_size", label_size + 0.5)),
            })

        cur_y = row_y
        if g_idx < len(groups) - 1:
            sc.dividers.append({
                "p1": (x0, cur_y),
                "p2": (x1, cur_y),
                "color_idx": _resolve_col("table_border", style, default=15),
                "line_width": 1.0,
            })
            cur_y += 0.55 * bond_len

    y_bot = cur_y + 0.15 * bond_len
    sc.dividers.append({"p1": (x0, y_bot), "p2": (x1, y_bot), "color_idx": rule_col, "line_width": 2.1})

    footnote = scene_spec.get("footnote")
    if footnote:
        fn_sz = max(10.5, label_size - 2.0)
        fn_align = str(scene_spec.get("footnote_align", "right")).lower()
        fn_max_w = max(80.0, (x1 - x0) - 0.50 * bond_len)
        fn_wrapped = wrap_rich_text(str(footnote), fn_max_w, size=fn_sz, face=0, style=style)
        sc.captions.append({
            "text": fn_wrapped,
            "x": x1 - 0.25 * bond_len if fn_align == "right" else x0 + 0.25 * bond_len,
            "y": y_bot + 1.25 * fn_sz,
            "justification": "Right" if fn_align == "right" else "Left",
            "color_idx": 3,
            "size": fn_sz,
        })
    return sc


def _ray_box_exit_angles(
    cx: float,
    cy: float,
    w: float,
    h: float,
    radius: float,
    clearance: float = 14.0,
) -> Tuple[float, float]:
    """Compute exact (pad_ccw, pad_cw) exit angles on circle R around (0,0) for box at (cx, cy)."""
    R = max(float(radius), 1.0)
    hw = 0.5 * float(w) + clearance
    hh = 0.5 * float(h) + clearance
    a_deg = math.degrees(math.atan2(cy, cx))
    pts: List[Tuple[float, float]] = []
    for xe in (cx - hw, cx + hw):
        if abs(xe) <= R:
            sy = math.sqrt(max(0.0, R * R - xe * xe))
            for yi in (-sy, sy):
                if (cy - hh - 1e-6) <= yi <= (cy + hh + 1e-6):
                    pts.append((xe, yi))
    for ye in (cy - hh, cy + hh):
        if abs(ye) <= R:
            sx = math.sqrt(max(0.0, R * R - ye * ye))
            for xi in (-sx, sx):
                if (cx - hw - 1e-6) <= xi <= (cx + hw + 1e-6):
                    pts.append((xi, ye))
    if len(pts) < 2:
        return (90.0, 90.0)
    das = [(math.degrees(math.atan2(iy, ix)) - a_deg + 180.0) % 360.0 - 180.0 for ix, iy in pts]
    pos_das = [da for da in das if da > 1e-6]
    neg_das = [-da for da in das if da < -1e-6]
    if not pos_das or not neg_das:
        return (90.0, 90.0)
    return (min(90.0, max(neg_das)), min(90.0, max(pos_das)))


def _ray_box_exit_angle(cx: float, cy: float, w: float, h: float, radius: float) -> float:
    """Half-angle subtended on a circle of given radius by a rectangle centered at (cx, cy)."""
    pad_ccw, pad_cw = _ray_box_exit_angles(cx, cy, w, h, radius, clearance=14.0)
    return max(pad_ccw, pad_cw)


def _sample_arrow_segments(
    arr: Dict[str, Any],
    n_pts: int = 36,
) -> Tuple[List[Tuple[Tuple[float, float], Tuple[float, float]]], Tuple[float, float, float, float]]:
    """Sample dense polyline segments along a straight or curved arrow plus its arrowhead wings & bbox."""
    tx, ty = float(arr["tail"][0]), float(arr["tail"][1])
    hx, hy = float(arr["head"][0]), float(arr["head"][1])
    pts: List[Tuple[float, float]] = [(tx, ty), (hx, hy)]
    if arr.get("center") is not None and arr.get("angular_size") is not None:
        cx, cy = float(arr["center"][0]), float(arr["center"][1])
        r_arc = math.hypot(tx - cx, ty - cy)
        mx, my = arr["major_end"] if arr.get("major_end") is not None else (cx + r_arc, cy)
        nx_a, ny_a = arr["minor_end"] if arr.get("minor_end") is not None else (cx, cy + r_arc)
        ax, ay = float(mx) - cx, float(my) - cy
        bx, by = float(nx_a) - cx, float(ny_a) - cy
        det = ax * by - ay * bx
        if abs(det) > 1e-6:
            t0 = math.atan2((-(tx - cx) * ay + (ty - cy) * ax) / det, ((tx - cx) * by - (ty - cy) * bx) / det)
            t1 = math.atan2((-(hx - cx) * ay + (hy - cy) * ax) / det, ((hx - cx) * by - (hy - cy) * bx) / det)
            ang_val = float(arr["angular_size"])
            want_signed = math.radians(-ang_val if det > 0 else ang_val)
            d_pos = (t1 - t0) % (2.0 * math.pi)
            d_neg = d_pos - 2.0 * math.pi
            dt = d_pos if abs(d_pos - want_signed) <= abs(d_neg - want_signed) else d_neg
            pts = [
                (
                    cx + ax * math.cos(t0 + dt * (k / float(n_pts))) + bx * math.sin(t0 + dt * (k / float(n_pts))),
                    cy + ay * math.cos(t0 + dt * (k / float(n_pts))) + by * math.sin(t0 + dt * (k / float(n_pts))),
                )
                for k in range(n_pts + 1)
            ]

    segs: List[Tuple[Tuple[float, float], Tuple[float, float]]] = [
        (pts[k], pts[k + 1]) for k in range(len(pts) - 1)
    ]

    def _add_arrowhead(tip: Tuple[float, float], prev: Tuple[float, float], head_size: float) -> None:
        dx = tip[0] - prev[0]
        dy = tip[1] - prev[1]
        ln = math.hypot(dx, dy)
        if ln <= 1e-6:
            return
        ux, uy = dx / ln, dy / ln
        px, py = -uy, ux
        hs = max(6.5, (head_size / 1000.0) * 8.0)
        hw = 0.62 * hs
        w1 = (tip[0] - ux * hs + px * hw, tip[1] - uy * hs + py * hw)
        w2 = (tip[0] - ux * hs - px * hw, tip[1] - uy * hs - py * hw)
        segs.append((tip, w1))
        segs.append((tip, w2))
        segs.append((w1, w2))

    hs_raw = float(arr.get("head_size", 950) or 950)
    if arr.get("head_type", "Full") and len(pts) >= 2:
        _add_arrowhead(pts[-1], pts[-2], hs_raw)
    if arr.get("tail_type") and len(pts) >= 2:
        _add_arrowhead(pts[0], pts[1], hs_raw)
    for sp1, sp2 in arr.get("slash_lines", ()) or ():
        segs.append(((float(sp1[0]), float(sp1[1])), (float(sp2[0]), float(sp2[1]))))

    xs = [p[0] for seg in segs for p in seg]
    ys = [p[1] for seg in segs for p in seg]
    bbox = (min(xs), min(ys), max(xs), max(ys)) if xs else (tx, ty, hx, hy)
    return segs, bbox


def _pt_to_rect_signed_dist(px: float, py: float, rect: Tuple[float, float, float, float]) -> float:
    x0, y0, x1, y1 = rect
    dx = max(0.0, x0 - px, px - x1)
    dy = max(0.0, y0 - py, py - y1)
    if dx > 0.0 or dy > 0.0:
        return math.hypot(dx, dy)
    return -min(px - x0, x1 - px, py - y0, y1 - py)


def _pt_to_seg_dist(px: float, py: float, p1: Tuple[float, float], p2: Tuple[float, float]) -> float:
    dx = p2[0] - p1[0]
    dy = p2[1] - p1[1]
    l2 = dx * dx + dy * dy
    if l2 <= 1e-12:
        return math.hypot(px - p1[0], py - p1[1])
    t = max(0.0, min(1.0, ((px - p1[0]) * dx + (py - p1[1]) * dy) / l2))
    return math.hypot(px - (p1[0] + t * dx), py - (p1[1] + t * dy))


def _segs_intersect_closed(
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    p3: Tuple[float, float],
    p4: Tuple[float, float],
) -> bool:
    if (
        max(p1[0], p2[0]) < min(p3[0], p4[0]) - 1e-9
        or max(p3[0], p4[0]) < min(p1[0], p2[0]) - 1e-9
        or max(p1[1], p2[1]) < min(p3[1], p4[1]) - 1e-9
        or max(p3[1], p4[1]) < min(p1[1], p2[1]) - 1e-9
    ):
        return False

    def _orient(a: Tuple[float, float], b: Tuple[float, float], c: Tuple[float, float]) -> float:
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    o1 = _orient(p1, p2, p3)
    o2 = _orient(p1, p2, p4)
    o3 = _orient(p3, p4, p1)
    o4 = _orient(p3, p4, p2)
    return (o1 * o2 <= 1e-9) and (o3 * o4 <= 1e-9)


def _seg_to_rect_signed_dist(
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    rect: Tuple[float, float, float, float],
) -> float:
    x0, y0, x1, y1 = rect
    d1 = _pt_to_rect_signed_dist(p1[0], p1[1], rect)
    d2 = _pt_to_rect_signed_dist(p2[0], p2[1], rect)
    c00, c10, c11, c01 = (x0, y0), (x1, y0), (x1, y1), (x0, y1)
    intersects = (
        d1 <= 0.0
        or d2 <= 0.0
        or _segs_intersect_closed(p1, p2, c00, c10)
        or _segs_intersect_closed(p1, p2, c10, c11)
        or _segs_intersect_closed(p1, p2, c11, c01)
        or _segs_intersect_closed(p1, p2, c01, c00)
    )
    if intersects:
        best_in = min(d1, d2, 0.0)
        for k in range(1, 8):
            t = k / 8.0
            best_in = min(best_in, _pt_to_rect_signed_dist(p1[0] + t * (p2[0] - p1[0]), p1[1] + t * (p2[1] - p1[1]), rect))
        return best_in
    return min(
        d1,
        d2,
        _pt_to_seg_dist(x0, y0, p1, p2),
        _pt_to_seg_dist(x1, y0, p1, p2),
        _pt_to_seg_dist(x1, y1, p1, p2),
        _pt_to_seg_dist(x0, y1, p1, p2),
    )


def _rect_signed_dist(
    r1: Tuple[float, float, float, float],
    r2: Tuple[float, float, float, float],
) -> float:
    dx = max(0.0, r1[0] - r2[2], r2[0] - r1[2])
    dy = max(0.0, r1[1] - r2[3], r2[1] - r1[3])
    if dx > 0.0 or dy > 0.0:
        return math.hypot(dx, dy)
    ox = min(r1[2], r2[2]) - max(r1[0], r2[0])
    oy = min(r1[3], r2[3]) - max(r1[1], r2[1])
    return -min(ox, oy)


def _caption_effective_bbox(
    spans: List[Dict[str, Any]],
    x: float,
    y: float,
    justification: str,
    size: float,
) -> Tuple[float, float, float, float]:
    """Compute caption bbox matching estimate_spans_bbox with safe subscript/superscript margins."""
    x0, y0, x1, y1 = estimate_spans_bbox(spans, x, y, justification, size)
    has_sub = any(int(sp.get("face", 0)) & 32 for sp in spans)
    has_sup = any(int(sp.get("face", 0)) & 64 for sp in spans)
    if has_sub:
        y1 += 0.14 * size
    if has_sup:
        y0 -= 0.12 * size
    return (x0, y0, x1, y1)


def _pick_clear_cycle_caption(
    spans: List[Dict[str, Any]],
    size: float,
    candidates: List[Tuple[float, float, str, float]],
    ref_pt: Tuple[float, float],
    arrow_polys: List[Tuple[List[Tuple[Tuple[float, float], Tuple[float, float]]], Tuple[float, float, float, float]]],
    mol_rects: List[Tuple[float, float, float, float]],
    cap_rects: List[Tuple[float, float, float, float]],
    *,
    req_arrow_clr: float,
    req_mol_clr: float,
    req_cap_clr: float,
) -> Tuple[float, float, str, Tuple[float, float, float, float]]:
    """Select closest candidate placement achieving guaranteed arrow, molecule, and caption clearances."""
    best_valid_score: Optional[float] = None
    best_valid: Optional[Tuple[float, float, str, Tuple[float, float, float, float]]] = None
    best_fallback_key: Optional[Tuple[float, float]] = None
    best_fallback: Optional[Tuple[float, float, str, Tuple[float, float, float, float]]] = None

    for cx, cy, just, bias in candidates:
        rb = _caption_effective_bbox(spans, cx, cy, just, size)
        d_arr = 1e9
        for segs, abox in arrow_polys:
            if _rect_signed_dist(rb, abox) >= req_arrow_clr and d_arr >= req_arrow_clr:
                continue
            for p1, p2 in segs:
                d_s = _seg_to_rect_signed_dist(p1, p2, rb)
                if d_s < d_arr:
                    d_arr = d_s
                    if d_arr < -1.0:
                        break
            if d_arr < -1.0:
                break

        d_mol = 1e9
        for mr in mol_rects:
            dm = _rect_signed_dist(rb, mr)
            if dm < d_mol:
                d_mol = dm

        d_cap = 1e9
        for cr in cap_rects:
            dc = _rect_signed_dist(rb, cr)
            if dc < d_cap:
                d_cap = dc

        box_cx = 0.5 * (rb[0] + rb[2])
        box_cy = 0.5 * (rb[1] + rb[3])
        dist_ref = math.hypot(box_cx - ref_pt[0], box_cy - ref_pt[1])

        if d_arr >= req_arrow_clr and d_mol >= req_mol_clr and d_cap >= req_cap_clr:
            score = dist_ref + bias
            if best_valid_score is None or score < best_valid_score:
                best_valid_score = score
                best_valid = (cx, cy, just, rb)
        else:
            worst_margin = min(d_arr - req_arrow_clr, d_mol - req_mol_clr, d_cap - req_cap_clr)
            fb_key = (worst_margin, -(dist_ref + bias))
            if best_fallback_key is None or fb_key > best_fallback_key:
                best_fallback_key = fb_key
                best_fallback = (cx, cy, just, rb)

    if best_valid is not None:
        return best_valid
    assert best_fallback is not None
    return best_fallback


def _ellipse_box_exit_angles(
    box: Tuple[float, float, float, float],
    ref_deg: float,
    rx: float,
    ry: float,
    clearance: float = 10.0,
) -> Tuple[float, float]:
    """Compute exact (pad_ccw, pad_cw) parametric exit angles on ellipse (rx, ry) for box near ref_deg."""
    rx_s = max(float(rx), 1.0)
    ry_s = max(float(ry), 1.0)
    u0 = (box[0] - clearance) / rx_s
    v0 = (box[1] - clearance) / ry_s
    u1 = (box[2] + clearance) / rx_s
    v1 = (box[3] + clearance) / ry_s
    pts: List[Tuple[float, float]] = []
    for ue in (u0, u1):
        if abs(ue) <= 1.0:
            sv = math.sqrt(max(0.0, 1.0 - ue * ue))
            for vi in (-sv, sv):
                if (v0 - 1e-6) <= vi <= (v1 + 1e-6):
                    pts.append((ue, vi))
    for ve in (v0, v1):
        if abs(ve) <= 1.0:
            su = math.sqrt(max(0.0, 1.0 - ve * ve))
            for ui in (-su, su):
                if (u0 - 1e-6) <= ui <= (u1 + 1e-6):
                    pts.append((ui, ve))
    ref_r = math.radians(ref_deg)
    ref_in = (u0 <= math.cos(ref_r) <= u1) and (v0 <= math.sin(ref_r) <= v1)
    if len(pts) < 2:
        return (180.0, 180.0) if ref_in else (6.0, 6.0)
    das = [(math.degrees(math.atan2(iv, iu)) - ref_deg + 180.0) % 360.0 - 180.0 for iu, iv in pts]
    pos_das = [da for da in das if da > 1e-6]
    neg_das = [-da for da in das if da < -1e-6]
    if not pos_das or not neg_das:
        return (180.0, 180.0) if ref_in else (6.0, 6.0)
    return (min(175.0, max(neg_das)), min(175.0, max(pos_das)))


def _ellipse_frame(
    t_deg: float,
    rx: float,
    ry: float,
    cw_sgn: float,
) -> Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float]]:
    """Return (point, unit_forward_tangent, unit_outward_normal) on ellipse (rx, ry) at parametric angle t_deg."""
    tr = math.radians(t_deg)
    ct, st = math.cos(tr), math.sin(tr)
    pt = (rx * ct, ry * st)
    tx_raw, ty_raw = -rx * st * cw_sgn, ry * ct * cw_sgn
    t_len = math.hypot(tx_raw, ty_raw) or 1.0
    t_hat = (tx_raw / t_len, ty_raw / t_len)
    nx_raw, ny_raw = ry * ct, rx * st
    n_len = math.hypot(nx_raw, ny_raw) or 1.0
    n_hat = (nx_raw / n_len, ny_raw / n_len)
    return pt, t_hat, n_hat


def _make_circular_arc_spec(
    tail: Tuple[float, float],
    head: Tuple[float, float],
    center: Tuple[float, float],
    radius: float,
    sweep_deg: float,
    *,
    color_idx: int,
    line_width: float,
    head_type: str = "Full",
    head_size: int = 880,
) -> Dict[str, Any]:
    """Build exact circular <arrow> spec with ChemDraw-consistent AngularSize sign (supports headless arcs)."""
    cx, cy = center
    cr = (tail[0] - cx) * (head[1] - cy) - (tail[1] - cy) * (head[0] - cx)
    ang_sz = -abs(sweep_deg) if cr > 0.0 else abs(sweep_deg)
    return {
        "tail": tail,
        "head": head,
        "center": center,
        "major_end": (cx + radius, cy),
        "minor_end": (cx, cy + radius),
        "angular_size": round(ang_sz, 2),
        "color_idx": color_idx,
        "head_type": head_type,
        "tail_type": "",
        "line_width": line_width,
        "head_size": head_size if head_type else 0,
    }


def _ray_dist_to_rel_box(
    rel_box: Tuple[float, float, float, float],
    dir_x: float,
    dir_y: float,
) -> float:
    """Distance from origin inside rel_box to its boundary along unit ray (dir_x, dir_y)."""
    x0, y0, x1, y1 = rel_box
    tx = (x1 / dir_x) if dir_x > 1e-6 else ((x0 / dir_x) if dir_x < -1e-6 else 1e9)
    ty = (y1 / dir_y) if dir_y > 1e-6 else ((y0 / dir_y) if dir_y < -1e-6 else 1e9)
    return max(0.0, min(tx, ty))


def _boundary_anchor_candidates(
    vis_box: Tuple[float, float, float, float],
    target_pt: Tuple[float, float],
    clearances: Tuple[float, ...] = (12.0, 13.5, 10.5, 15.0),
) -> List[Tuple[Tuple[float, float], Tuple[float, float], float]]:
    """Return candidate (anchor_pt, closest_box_pt, clearance) points around vis_box facing target_pt."""
    x0, y0, x1, y1 = vis_box
    tx, ty = target_pt
    out: List[Tuple[Tuple[float, float], Tuple[float, float], float]] = []
    qx = max(x0, min(tx, x1))
    qy = max(y0, min(ty, y1))
    dx, dy = tx - qx, ty - qy
    dlen = math.hypot(dx, dy)
    for cl in clearances:
        if dlen > 1e-4:
            out.append(((qx + cl * dx / dlen, qy + cl * dy / dlen), (qx, qy), cl))
        if tx < x0:
            for f in (0.25, 0.50, 0.75):
                py = y0 + f * (y1 - y0)
                out.append(((x0 - cl, py), (x0, py), cl))
        if tx > x1:
            for f in (0.25, 0.50, 0.75):
                py = y0 + f * (y1 - y0)
                out.append(((x1 + cl, py), (x1, py), cl))
        if ty < y0:
            for f in (0.25, 0.50, 0.75):
                px = x0 + f * (x1 - x0)
                out.append(((px, y0 - cl), (px, y0), cl))
        if ty > y1:
            for f in (0.25, 0.50, 0.75):
                px = x0 + f * (x1 - x0)
                out.append(((px, y1 + cl), (px, y1), cl))
    return out


def _refit_unpaired_io_arc(
    io_kind: str,
    vis_box: Tuple[float, float, float, float],
    s_deg: float,
    e_deg: float,
    rx: float,
    ry: float,
    cw_sgn: float,
    bond_len: float,
    io_col: int,
    branch_lw: float,
    other_rects: List[Tuple[float, float, float, float]],
    *,
    relaxed: bool = False,
) -> Optional[Dict[str, Any]]:
    """Fit an exact tangent circular branch arc anchored 10-16 pt from vis_box edge into/out of the main cycle."""
    if relaxed:
        fracs = (0.14, 0.22, 0.30, 0.38, 0.46, 0.54, 0.62, 0.70, 0.78, 0.86)
    else:
        fracs = (
            (0.24, 0.34, 0.42, 0.50, 0.58, 0.66, 0.74, 0.82)
            if io_kind == "in"
            else (0.18, 0.26, 0.34, 0.42, 0.50, 0.58, 0.66, 0.76)
        )
    bx_cx = 0.5 * (vis_box[0] + vis_box[2])
    bx_cy = 0.5 * (vis_box[1] + vis_box[3])
    best_valid: Optional[Dict[str, Any]] = None
    best_valid_score: Optional[float] = None
    best_fb: Optional[Dict[str, Any]] = None
    best_fb_key: Optional[Tuple[float, float]] = None

    min_phi = 10.0 if relaxed else 14.0
    max_phi = 148.0 if relaxed else 128.0
    min_self_clr = 4.8 if relaxed else 6.5
    min_other_clr = 4.5 if relaxed else 6.5
    in_aim_min = -0.58 if relaxed else -0.30
    out_aim_min = 0.05 if relaxed else 0.28

    for frac_m in fracs:
        t_m = s_deg + frac_m * (e_deg - s_deg)
        m_pt, t_hat, n_hat = _ellipse_frame(t_m, rx, ry, cw_sgn)
        cands = _boundary_anchor_candidates(vis_box, m_pt)
        for p_anc, q_box, cl in cands:
            if (p_anc[0] / max(rx, 1.0)) ** 2 + (p_anc[1] / max(ry, 1.0)) ** 2 < 1.0 - 1e-3:
                continue
            d_box = _pt_to_rect_signed_dist(p_anc[0], p_anc[1], vis_box)
            if not (9.8 <= d_box <= 16.0):
                continue
            rx_v = p_anc[0] - m_pt[0]
            ry_v = p_anc[1] - m_pt[1]
            u = rx_v * t_hat[0] + ry_v * t_hat[1]
            v = rx_v * n_hat[0] + ry_v * n_hat[1]
            if v <= (3.0 if relaxed else 5.0):
                continue
            if io_kind == "in" and u >= -2.5:
                continue
            if io_kind == "out" and u <= 2.5:
                continue
            r = (u * u + v * v) / (2.0 * v)
            if r < 10.0 or r > (24.0 if relaxed else 18.0) * bond_len:
                continue
            phi_rad = math.atan2(abs(u), r - v)
            phi_deg = math.degrees(phi_rad)
            arc_len = r * phi_rad
            if not (min_phi <= phi_deg <= max_phi) or arc_len < 15.0:
                continue

            c_b = (m_pt[0] + r * n_hat[0], m_pt[1] + r * n_hat[1])
            cp, sp_v = math.cos(phi_rad), math.sin(phi_rad)
            hm = 0.5 * phi_rad
            if io_kind == "in":
                arr_c = _make_circular_arc_spec(
                    p_anc, m_pt, c_b, r, phi_deg,
                    color_idx=io_col, line_width=branch_lw, head_type="", head_size=0,
                )
                end_dir = (-cp * t_hat[0] + sp_v * n_hat[0], -cp * t_hat[1] + sp_v * n_hat[1])
                leave_dir = (-end_dir[0], -end_dir[1])
                ox, oy = p_anc[0] - bx_cx, p_anc[1] - bx_cy
                oln = math.hypot(ox, oy) or 1.0
                aim_dot = (leave_dir[0] * ox + leave_dir[1] * oy) / oln
                if aim_dot < in_aim_min:
                    continue
                apex_p = (
                    m_pt[0] + r * (1.0 - math.cos(hm)) * n_hat[0] - r * math.sin(hm) * t_hat[0],
                    m_pt[1] + r * (1.0 - math.cos(hm)) * n_hat[1] - r * math.sin(hm) * t_hat[1],
                )
                p_tail, p_head = p_anc, m_pt
                skip_t, skip_h = 0, 2
            else:
                arr_c = _make_circular_arc_spec(
                    m_pt, p_anc, c_b, r, phi_deg,
                    color_idx=io_col, line_width=branch_lw, head_type="Full", head_size=880,
                )
                end_dir = (cp * t_hat[0] + sp_v * n_hat[0], cp * t_hat[1] + sp_v * n_hat[1])
                tbx, tby = q_box[0] - p_anc[0], q_box[1] - p_anc[1]
                tbl = math.hypot(tbx, tby) or 1.0
                aim_dot = (end_dir[0] * tbx + end_dir[1] * tby) / tbl
                if aim_dot < out_aim_min:
                    continue
                apex_p = (
                    m_pt[0] + r * (1.0 - math.cos(hm)) * n_hat[0] + r * math.sin(hm) * t_hat[0],
                    m_pt[1] + r * (1.0 - math.cos(hm)) * n_hat[1] + r * math.sin(hm) * t_hat[1],
                )
                p_tail, p_head = m_pt, p_anc
                skip_t, skip_h = 2, 0

            segs_c, _ = _sample_arrow_segments(arr_c, n_pts=20)
            n_shaft = min(20, len(segs_c))
            # Check clearance against own molecule vis_box
            d_self = min((_seg_to_rect_signed_dist(s1, s2, vis_box) for s1, s2 in segs_c), default=1e9)
            # Check clearance against all other nodes & molecules (excluding main-cycle touch end)
            test_other = segs_c[skip_t:max(skip_t + 1, n_shaft - skip_h)] + segs_c[n_shaft:]
            d_other = 1e9
            for nr in other_rects:
                for s1, s2 in test_other:
                    ds = _seg_to_rect_signed_dist(s1, s2, nr)
                    if ds < d_other:
                        d_other = ds
                        if d_other < -1.0:
                            break
                if d_other < -1.0:
                    break

            target_frac = 0.50 if io_kind == "in" else 0.48
            score = (
                0.35 * abs(phi_deg - 50.0)
                + 1.6 * abs(d_box - 12.5)
                + 18.0 * abs(frac_m - target_frac)
                + 0.08 * arc_len
                - 10.0 * aim_dot
            )
            payload = {
                "arr": arr_c,
                "p_tail": p_tail,
                "p_head": p_head,
                "ext_pt": p_anc,
                "apex_p": apex_p,
                "t_hat": t_hat,
                "n_hat": n_hat,
                "end_dir": end_dir,
                "merge_pt": m_pt,
                "d_box": d_box,
            }
            if d_self >= min_self_clr and d_other >= min_other_clr:
                if best_valid_score is None or score < best_valid_score:
                    best_valid_score = score
                    best_valid = payload
            elif best_valid is None:
                margin = min(d_self - min_self_clr, d_other - min_other_clr)
                fb_key = (margin, -score)
                if best_fb_key is None or fb_key > best_fb_key:
                    best_fb_key = fb_key
                    best_fb = payload

    return best_valid if best_valid is not None else best_fb


def _place_snug_io_mol(
    rel_vis: Tuple[float, float, float, float],
    rel_full: Tuple[float, float, float, float],
    ext_pt: Tuple[float, float],
    end_dir: Tuple[float, float],
    n_hat: Tuple[float, float],
    t_hat: Tuple[float, float],
    node_rects: List[Tuple[float, float, float, float]],
    arrow_polys: List[Tuple[List[Tuple[Tuple[float, float], Tuple[float, float]]], Tuple[float, float, float, float]]],
    *,
    req_node_clr: float = 12.5,
    req_arrow_clr: float = 8.0,
    avoid_tan_sgn: float = 0.0,
) -> Tuple[float, float]:
    """Place an entering/leaving molecule compactly beside its branch arrow end (10-16 pt target gap, no outward drift)."""
    def _norm(vx: float, vy: float) -> Tuple[float, float]:
        ln = math.hypot(vx, vy)
        return (vx / ln, vy / ln) if ln > 1e-6 else (1.0, 0.0)

    def _rot(v: Tuple[float, float], deg: float) -> Tuple[float, float]:
        r = math.radians(deg)
        c, s = math.cos(r), math.sin(r)
        return (v[0] * c - v[1] * s, v[0] * s + v[1] * c)

    dirs: List[Tuple[Tuple[float, float], float]] = [
        (end_dir, 0.0),
        (_norm(0.65 * end_dir[0] + 0.35 * n_hat[0], 0.65 * end_dir[1] + 0.35 * n_hat[1]), 1.8),
        (_norm(0.35 * end_dir[0] + 0.65 * n_hat[0], 0.35 * end_dir[1] + 0.65 * n_hat[1]), 3.0),
        (n_hat, 4.2),
        (_rot(end_dir, 16.0), 4.2),
        (_rot(end_dir, -16.0), 4.2),
        (_rot(n_hat, 22.0), 6.0),
        (_rot(n_hat, -22.0), 6.0),
        (_rot(n_hat, 40.0), 8.5),
        (_rot(n_hat, -40.0), 8.5),
    ]
    mol_span = max(rel_vis[2] - rel_vis[0], rel_vis[3] - rel_vis[1], 36.0)
    gaps = (10.5, 12.0, 13.5, 15.0, 16.5, 20.0, 26.0, 34.0, 44.0)
    lat_fracs = (0.0, 0.14, -0.14, 0.28, -0.28, 0.46, -0.46)

    best_valid_score: Optional[float] = None
    best_valid: Optional[Tuple[float, float]] = None
    best_fb_key: Optional[Tuple[float, float]] = None
    best_fb: Optional[Tuple[float, float]] = None

    for d_vec, d_bias in dirs:
        r_edge = _ray_dist_to_rel_box(rel_vis, -d_vec[0], -d_vec[1])
        for gap in gaps:
            base_x = ext_pt[0] + d_vec[0] * (r_edge + gap)
            base_y = ext_pt[1] + d_vec[1] * (r_edge + gap)
            for lf in lat_fracs:
                lat = lf * mol_span
                cx = base_x + t_hat[0] * lat
                cy = base_y + t_hat[1] * lat
                rb_full = (rel_full[0] + cx, rel_full[1] + cy, rel_full[2] + cx, rel_full[3] + cy)
                rb_vis = (rel_vis[0] + cx, rel_vis[1] + cy, rel_vis[2] + cx, rel_vis[3] + cy)

                tip_gap = _pt_to_rect_signed_dist(ext_pt[0], ext_pt[1], rb_vis)
                if tip_gap < 8.5 and best_valid is not None:
                    continue

                d_node = min((_rect_signed_dist(rb_full, nr) for nr in node_rects), default=1e9)
                if d_node < req_node_clr and best_valid is not None:
                    continue

                d_arr = 1e9
                for segs, abox in arrow_polys:
                    if _rect_signed_dist(rb_full, abox) >= req_arrow_clr and d_arr >= req_arrow_clr:
                        continue
                    for p1, p2 in segs:
                        ds = _seg_to_rect_signed_dist(p1, p2, rb_full)
                        if ds < d_arr:
                            d_arr = ds
                            if d_arr < -2.0:
                                break
                    if d_arr < -2.0:
                        break

                # Penalize outward floating drift strongly so external molecules stay snugly within 10-16 pt
                drift_pen = 14.0 * max(0.0, tip_gap - 16.0) + 6.0 * max(0.0, 10.0 - tip_gap)
                tan_pen = 0.0
                if avoid_tan_sgn != 0.0:
                    proj_t = (cx - ext_pt[0]) * t_hat[0] + (cy - ext_pt[1]) * t_hat[1]
                    if proj_t * avoid_tan_sgn > 0.0:
                        tan_pen = 0.55 * abs(proj_t)
                score = 2.0 * abs(tip_gap - 12.5) + drift_pen + 0.45 * gap + 0.30 * abs(lat) + d_bias + tan_pen
                if d_node >= req_node_clr and d_arr >= req_arrow_clr and tip_gap >= 8.5:
                    if best_valid_score is None or score < best_valid_score:
                        best_valid_score = score
                        best_valid = (cx, cy)
                elif best_valid is None:
                    margin = min(d_node - req_node_clr, d_arr - req_arrow_clr, tip_gap - 8.5)
                    fb_key = (margin, -score)
                    if best_fb_key is None or fb_key > best_fb_key:
                        best_fb_key = fb_key
                        best_fb = (cx, cy)

    if best_valid is not None:
        return best_valid
    assert best_fb is not None
    return best_fb


def layout_catalytic_cycle(
    asms: List[Any],
    scene_spec: Dict[str, Any],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> Dict[str, Any]:
    """Arrange catalytic intermediates & text catalyst nodes on a compact ring/ellipse with literature-grade branch arrows."""
    raw_nodes = list(scene_spec.get("cycle_nodes", scene_spec.get("cycle_mols", list(range(len(asms))))))
    n_cyc = len(raw_nodes)
    if n_cyc < 2:
        return {"arrows": [], "captions": [], "frames": [], "dividers": []}

    angles_deg = list(scene_spec.get("angles_deg", []))
    if len(angles_deg) != n_cyc:
        angles_deg = [-90.0 + k * (360.0 / n_cyc) for k in range(n_cyc)]

    captions: List[Dict[str, Any]] = []
    arrows: List[Dict[str, Any]] = []
    frames: List[Dict[str, Any]] = []
    dividers: List[Dict[str, Any]] = []
    titles = list(scene_spec.get("titles", []))
    title_sz_node = max(11.5, label_size - 1.0)

    # Build uniform node descriptors (molecule index, {mol: idx, ...} dict, str, OR rich-text catalyst node dict)
    is_minimal = _is_minimal_thesis(style)
    node_entries: List[Dict[str, Any]] = []
    for k, item in enumerate(raw_nodes):
        if isinstance(item, str):
            item = {"text": item}
        mol_idx_cand: Optional[int] = None
        if isinstance(item, int) and not isinstance(item, bool) and 0 <= item < len(asms):
            mol_idx_cand = item
        elif isinstance(item, dict) and item.get("mol") is not None and "text" not in item:
            mi_c = int(item["mol"])
            if 0 <= mi_c < len(asms):
                mol_idx_cand = mi_c
        if mol_idx_cand is not None:
            vf_n = compute_visual_frame(asms[mol_idx_cand], style, include_implicit_h=True)
            cx0, cy0 = vf_n.core_anchor
            el_n, er_n, et_n, eb_n = vf_n.ink_extents
            pad_c = 0.18 * bond_len
            mol_rel_vis = (
                min(-el_n, vf_n.core_bbox[0] - pad_c - cx0),
                min(-et_n, vf_n.core_bbox[1] - pad_c - cy0),
                max(er_n, vf_n.core_bbox[2] + pad_c - cx0),
                max(eb_n, vf_n.core_bbox[3] + pad_c - cy0),
            )
            full_rel_vis = mol_rel_vis
            if mol_idx_cand < len(titles) and titles[mol_idx_cand]:
                sp_t = parse_rich_text(str(titles[mol_idx_cand]), default_size=title_sz_node, default_face=1, style=style)
                ty_rel = mol_rel_vis[3] + 0.98 * label_size
                tx_rel = 0.5 * (mol_rel_vis[0] + mol_rel_vis[2])
                t_rb = _caption_effective_bbox(sp_t, tx_rel, ty_rel, "Center", title_sz_node)
                full_rel_vis = (
                    min(full_rel_vis[0], t_rb[0]),
                    min(full_rel_vis[1], t_rb[1]),
                    max(full_rel_vis[2], t_rb[2]),
                    max(full_rel_vis[3], t_rb[3]),
                )
            node_entries.append({
                "kind": "mol",
                "mol_idx": mol_idx_cand,
                "bbox": vf_n.ink_bbox,
                "core_anchor": (cx0, cy0),
                "vis_bbox": vf_n.ink_bbox,
                "mol_rel_vis": mol_rel_vis,
                "full_rel_vis": full_rel_vis,
            })
        elif isinstance(item, dict):
            raw_txt = str(item["text"]) if item.get("text") is not None else str(item.get("label", "Cat"))
            tsz = float(item.get("size", label_size + 0.5))
            face_t = int(item.get("face", 1))
            is_boxed = _resolve_cycle_node_boxed(item, scene_spec, style)
            raw_sub = str(item["subtitle"]) if item.get("subtitle") else ""
            sub_sz = max(10.5, label_size - 2.0)

            txt = raw_txt
            sub_txt = raw_sub
            if is_boxed:
                max_bw_raw = item.get("max_box_width_bl", scene_spec.get("max_box_width_bl", 6.2))
                if max_bw_raw is not None and float(max_bw_raw) > 0.0:
                    max_box_w = float(max_bw_raw) * bond_len
                    inner_max_w = max(3.2 * bond_len, max_box_w - 28.0)
                    txt = wrap_rich_text(raw_txt, inner_max_w, size=tsz, face=face_t, style=style)
                    if raw_sub:
                        sub_txt = wrap_rich_text(raw_sub, inner_max_w, size=sub_sz, face=0, style=style)

            sp = parse_rich_text(txt, default_size=tsz, default_face=face_t, style=style)
            tw, th = estimate_spans_width_height(sp, default_size=tsz)
            eb_main = _caption_effective_bbox(sp, 0.0, 0.0, "Center", tsz)
            tw_eff = max(tw, eb_main[2] - eb_main[0])
            th_eff = max(th, eb_main[3] - eb_main[1])
            sub_tw, sub_th = 0.0, 0.0
            if sub_txt:
                sub_sp = parse_rich_text(sub_txt, default_size=sub_sz, style=style)
                sub_tw, sub_th = estimate_spans_width_height(sub_sp, default_size=sub_sz)
                eb_sub = _caption_effective_bbox(sub_sp, 0.0, 0.0, "Center", sub_sz)
                sub_tw = max(sub_tw, eb_sub[2] - eb_sub[0])
                sub_th = max(sub_th, eb_sub[3] - eb_sub[1])
            if is_boxed:
                pad_b = 0.45 * bond_len
                sub_gap = 0.35 * label_size if sub_txt else 0.0
                content_h = th + sub_gap + sub_th
                bw = max(tw, sub_tw) + 28.0
                bh = content_h + 2.0 * pad_b
            else:
                pad_x_u = 2.0
                pad_y_u = 2.0
                sub_gap = 0.30 * label_size if sub_txt else 0.0
                content_h = th_eff + sub_gap + sub_th
                bw = max(tw_eff, sub_tw) + 2.0 * pad_x_u
                bh = content_h + 2.0 * pad_y_u
            tb = (-0.5 * bw, -0.5 * bh, 0.5 * bw, 0.5 * bh)
            node_entries.append({
                "kind": "text",
                "spec": item,
                "is_boxed": is_boxed,
                "wrapped_text": txt,
                "wrapped_subtitle": sub_txt,
                "sub_sz": sub_sz,
                "sub_gap": sub_gap,
                "content_h": content_h,
                "bbox": tb,
                "vis_bbox": tb,
                "mol_rel_vis": tb,
                "full_rel_vis": tb,
                "th": th,
            })

    n_cyc = len(node_entries)
    if n_cyc < 2:
        return {"arrows": [], "captions": [], "frames": [], "dividers": []}

    is_clean_arc = (
        str(scene_spec.get("cycle_style", "")).lower() == "clean_arc"
        or (
            _is_thesis_style(style)
            and str(scene_spec.get("cycle_style", "")).lower() != "poster"
        )
    )
    arc_clearance = 9.5 if is_clean_arc else 13.0
    min_sweep_gap = 15.0 if is_clean_arc else 19.0
    min_node_gap = 26.0 if is_clean_arc else 30.0
    center_gap = 13.5 if is_clean_arc else 15.5
    default_lw = float(style.get("line_width", 1.59)) if is_clean_arc else 1.5
    clockwise = bool(scene_spec.get("clockwise", True))
    cw_sgn = 1.0 if clockwise else -1.0

    steps = list(scene_spec.get("steps", []))
    raw_io_list = list(scene_spec.get("tangential_io", []))
    step_has_io_or_lbl: List[bool] = [False] * n_cyc
    for k in range(n_cyc):
        st_sp = steps[k] if k < len(steps) else {}
        if any(st_sp.get(f) for f in ("label", "reagent", "above", "below", "condition", "in_label", "in_mol", "out_label", "out_mol")):
            step_has_io_or_lbl[k] = True
    for io_sp in raw_io_list:
        sk = int(io_sp.get("step", -1))
        if 0 <= sk < n_cyc:
            step_has_io_or_lbl[sk] = True

    center_txt = _resolve_cycle_center_text(scene_spec, style)
    center_lbl_box: Optional[Tuple[float, float, float, float]] = None
    if center_txt:
        c_txt_pre = center_txt
        c_sz_pre = float(scene_spec.get("center_size", label_size))
        n_lines_pre = max(1, len(c_txt_pre.splitlines()))
        line_h_pre = 1.18 * c_sz_pre
        c_y_pre = 0.35 * c_sz_pre - 0.5 * (n_lines_pre - 1) * line_h_pre
        c_sp_pre = parse_rich_text(c_txt_pre, default_size=c_sz_pre, default_face=1, style=style)
        center_lbl_box = _caption_effective_bbox(c_sp_pre, 0.0, c_y_pre, "Center", c_sz_pre)

    def _compute_node_placements(rx_c: float, ry_c: float) -> Tuple[List[Tuple[float, float]], List[Tuple[float, float, float, float]]]:
        centers_out: List[Tuple[float, float]] = []
        boxes_out: List[Tuple[float, float, float, float]] = []
        for k, ne in enumerate(node_entries):
            ar = math.radians(angles_deg[k])
            px, py = rx_c * math.cos(ar), ry_c * math.sin(ar)
            pl = math.hypot(px, py) or 1.0
            ux, uy = px / pl, py / pl
            ray_in = _ray_dist_to_rel_box(ne["mol_rel_vis"], -ux, -uy)
            # Tuck nodes snugly along outward ray while keeping ellipse anchor cleanly inside node silhouette
            inset = min(ray_in, max(8.5, 0.14 * ray_in))
            dr = max(0.0, ray_in - inset)
            cx_k, cy_k = px + dr * ux, py + dr * uy
            fv = ne["full_rel_vis"]
            centers_out.append((cx_k, cy_k))
            boxes_out.append((fv[0] + cx_k, fv[1] + cy_k, fv[2] + cx_k, fv[3] + cy_k))
        return centers_out, boxes_out

    def _is_compact_cycle_feasible(rx_c: float, ry_c: float) -> bool:
        if rx_c < 1.6 * bond_len or ry_c < 1.6 * bond_len:
            return False
        _, full_boxes = _compute_node_placements(rx_c, ry_c)

        # 1) Pairwise compact node spacing (>= 26-30 pt clear gap)
        for i in range(n_cyc):
            for j in range(i + 1, n_cyc):
                if _rect_signed_dist(full_boxes[i], full_boxes[j]) < min_node_gap:
                    return False

        # 2) Center label clearance from both all cycle nodes and the ellipse perimeter
        if center_lbl_box is not None:
            for fb in full_boxes:
                if _rect_signed_dist(fb, center_lbl_box) < center_gap:
                    return False
            c_pad = 10.5
            for cx_c in (center_lbl_box[0] - c_pad, center_lbl_box[2] + c_pad):
                for cy_c in (center_lbl_box[1] - c_pad, center_lbl_box[3] + c_pad):
                    if (cx_c / rx_c) ** 2 + (cy_c / ry_c) ** 2 > 1.0:
                        return False

        # 3) Every visible cycle arc clears endpoint + non-adjacent node boxes and has crisp visible length
        for k in range(n_cyc):
            kn = (k + 1) % n_cyc
            a0 = angles_deg[k]
            a1 = angles_deg[kn]
            sweep = ((a1 - a0) % 360.0) if clockwise else ((a0 - a1) % 360.0)
            if sweep <= 1e-3:
                sweep = 360.0 / n_cyc
            ccw0, cw0 = _ellipse_box_exit_angles(full_boxes[k], a0, rx_c, ry_c, clearance=arc_clearance)
            ccw1, cw1 = _ellipse_box_exit_angles(full_boxes[kn], a1, rx_c, ry_c, clearance=arc_clearance)
            pad0 = cw0 if clockwise else ccw0
            pad1 = ccw1 if clockwise else cw1
            if pad0 + pad1 + min_sweep_gap > sweep:
                return False
            if clockwise:
                s_d = a0 + pad0
                e_d = a0 + sweep - pad1
            else:
                s_d = a0 - pad0
                e_d = a0 - sweep + pad1

            n_seg = 10
            pts_arc = [
                (
                    rx_c * math.cos(math.radians(s_d + (e_d - s_d) * (m / float(n_seg)))),
                    ry_c * math.sin(math.radians(s_d + (e_d - s_d) * (m / float(n_seg)))),
                )
                for m in range(n_seg + 1)
            ]
            vis_len = sum(math.hypot(pts_arc[m + 1][0] - pts_arc[m][0], pts_arc[m + 1][1] - pts_arc[m][1]) for m in range(n_seg))
            min_len = (34.0 if step_has_io_or_lbl[k] else 26.0) if is_clean_arc else (44.0 if step_has_io_or_lbl[k] else 34.0)
            if vis_len < min_len:
                return False

            # Ensure visible arc never clips any node box (especially non-adjacent wide nodes)
            for j_node in range(n_cyc):
                req_d = 7.0 if j_node not in (k, kn) else 5.0
                for m in range(n_seg):
                    if _seg_to_rect_signed_dist(pts_arc[m], pts_arc[m + 1], full_boxes[j_node]) < req_d:
                        return False
        return True

    def _solve_min_rx(aspect_ratio: float, rx_hi: float) -> float:
        lo = 1.8 * bond_len
        hi = max(rx_hi, lo + 10.0)
        while not _is_compact_cycle_feasible(hi, hi * aspect_ratio) and hi < 36.0 * bond_len:
            hi *= 1.25
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            if _is_compact_cycle_feasible(mid, mid * aspect_ratio):
                hi = mid
            else:
                lo = mid
        return hi + 2.0

    # Determine tightest compact (rx, ry): honor explicit rx_bl/ry_bl/radius_bl if specified
    exp_rx = float(scene_spec.get("rx_bl", 0.0)) * bond_len
    exp_ry = float(scene_spec.get("ry_bl", 0.0)) * bond_len
    exp_r = float(scene_spec.get("radius_bl", 0.0)) * bond_len
    if exp_rx > 1e-3 and exp_ry > 1e-3:
        rx, ry = exp_rx, exp_ry
        for _ in range(30):
            if _is_compact_cycle_feasible(rx, ry):
                break
            rx += 0.30 * bond_len
            ry += 0.30 * bond_len * (exp_ry / exp_rx)
    elif exp_r > 1e-3:
        rx = ry = exp_r
        for _ in range(30):
            if _is_compact_cycle_feasible(rx, ry):
                break
            rx += 0.30 * bond_len
            ry = rx
    else:
        r_circ = _solve_min_rx(1.0, 14.0 * bond_len)
        rx, ry = r_circ, r_circ
        allow_ellipse = is_clean_arc or bool(scene_spec.get("elliptical", False))
        if allow_ellipse and (r_circ >= 85.0 or bool(scene_spec.get("elliptical", False))):
            best_area = r_circ * r_circ
            best_pair: Optional[Tuple[float, float]] = None
            # Enforce near-circular aspect ratio >= 0.85 (on both ellipse radii and placed node centers)
            force_ell = bool(scene_spec.get("elliptical", False))
            for aspect in (0.85, 0.88, 0.92, 0.96, 1.04, 1.10, 1.16):
                rx_e = _solve_min_rx(aspect, r_circ * 1.15)
                ry_e = rx_e * aspect
                if min(rx_e, ry_e) / max(rx_e, ry_e, 1e-6) < 0.85 - 1e-9:
                    continue
                if not force_ell:
                    cand_ctrs, _ = _compute_node_placements(rx_e, ry_e)
                    c_xs = [pt[0] for pt in cand_ctrs]
                    c_ys = [pt[1] for pt in cand_ctrs]
                    sp_x = max(c_xs) - min(c_xs)
                    sp_y = max(c_ys) - min(c_ys)
                    if sp_x > 1e-3 and sp_y > 1e-3 and (min(sp_x, sp_y) / max(sp_x, sp_y)) < 0.85 - 1e-9:
                        continue
                area_e = rx_e * ry_e
                if area_e < best_area:
                    best_area = area_e
                    best_pair = (rx_e, ry_e)
            if best_pair is not None:
                rx_e, ry_e = best_pair
                if force_ell or ((abs(rx_e - ry_e) >= 10.0) and (rx_e * ry_e) <= 0.92 * (r_circ * r_circ)):
                    rx, ry = rx_e, ry_e
        if min(rx, ry) / max(rx, ry, 1e-6) < 0.85:
            rx, ry = r_circ, r_circ

    node_centers, _ = _compute_node_placements(rx, ry)

    mol_centers: Dict[int, Tuple[float, float]] = {}
    node_bboxes: List[Tuple[float, float, float, float]] = []
    node_vis_rects: List[Tuple[float, float, float, float]] = []

    for k, ne in enumerate(node_entries):
        cx_m, cy_m = node_centers[k]
        b = ne["bbox"]
        if ne["kind"] == "mol":
            m_idx = ne["mol_idx"]
            anc_x0, anc_y0 = ne.get("core_anchor", compute_visual_frame(asms[m_idx], style, include_implicit_h=True).core_anchor)
            asms[m_idx].translate(cx_m - anc_x0, cy_m - anc_y0)
            mol_centers[m_idx] = (cx_m, cy_m)
            vf_now = compute_visual_frame(asms[m_idx], style, include_implicit_h=True)
            pad_m = 0.15 * bond_len
            full_nb = (
                min(vf_now.ink_bbox[0], vf_now.core_bbox[0] - pad_m),
                min(vf_now.ink_bbox[1], vf_now.core_bbox[1] - pad_m),
                max(vf_now.ink_bbox[2], vf_now.core_bbox[2] + pad_m),
                max(vf_now.ink_bbox[3], vf_now.core_bbox[3] + pad_m),
            )
            if m_idx < len(titles) and titles[m_idx]:
                ty_m = full_nb[3] + 0.98 * label_size
                tx_m = 0.5 * (vf_now.ink_bbox[0] + vf_now.ink_bbox[2])
                captions.append({
                    "text": str(titles[m_idx]),
                    "x": tx_m,
                    "y": ty_m,
                    "justification": "Center",
                    "color_idx": 3,
                    "face": 1,
                    "size": title_sz_node,
                })
                sp_tm = parse_rich_text(str(titles[m_idx]), default_size=title_sz_node, default_face=1, style=style)
                trb_m = _caption_effective_bbox(sp_tm, tx_m, ty_m, "Center", title_sz_node)
                full_nb = (
                    min(full_nb[0], trb_m[0]),
                    min(full_nb[1], trb_m[1]),
                    max(full_nb[2], trb_m[2]),
                    max(full_nb[3], trb_m[3]),
                )
            node_bboxes.append(full_nb)
            node_vis_rects.append(full_nb)
        else:
            sp_d = ne["spec"]
            tsz = float(sp_d.get("size", label_size + 0.5))
            def_node_col = "fg" if (is_clean_arc or is_minimal) else "section_navy"
            tcol = _resolve_col(sp_d.get("color", def_node_col), style, default=3 if (is_clean_arc or is_minimal) else 13)
            bw = b[2] - b[0]
            bh = b[3] - b[1]
            bx0, by0, bx1, by1 = cx_m - 0.5 * bw, cy_m - 0.5 * bh, cx_m + 0.5 * bw, cy_m + 0.5 * bh
            node_bboxes.append((bx0, by0, bx1, by1))
            node_vis_rects.append((bx0, by0, bx1, by1))
            if ne.get("is_boxed"):
                if sp_d.get("bg_color") and not is_clean_arc:
                    frames.append({
                        "kind": "rect",
                        "x0": bx0, "y0": by0, "x1": bx1, "y1": by1,
                        "color_idx": _resolve_col(sp_d["bg_color"], style, default=17),
                        "line_width": 0.0,
                        "fill_solid": True,
                        "z_layer": -10,
                        "rect_type": "RoundEdge Filled",
                        "corner_radius": 500,
                    })
                frames.append({
                    "kind": "rect",
                    "x0": bx0, "y0": by0, "x1": bx1, "y1": by1,
                    "color_idx": _resolve_col(sp_d.get("box_color", sp_d.get("color", "fg" if is_clean_arc else "frame_slate")), style, default=3 if is_clean_arc else 14),
                    "line_width": 1.0 if is_clean_arc else 1.4,
                    "z_layer": 0,
                    "rect_type": "RoundEdge",
                    "corner_radius": 450 if is_clean_arc else 500,
                })
            txt_emit = ne.get("wrapped_text", str(sp_d.get("text") if sp_d.get("text") is not None else sp_d.get("label", "")))
            sub_emit = ne.get("wrapped_subtitle", str(sp_d.get("subtitle") or ""))
            sub_sz_emit = float(ne.get("sub_sz", max(10.5, label_size - 2.0)))
            sub_gap_emit = float(ne.get("sub_gap", 0.35 * label_size if sub_emit else 0.0))
            th_emit = float(ne.get("th", 0.86 * tsz))
            content_h_emit = float(ne.get("content_h", th_emit))
            top_main = cy_m - 0.5 * content_h_emit
            captions.append({
                "text": txt_emit,
                "x": cx_m,
                "y": top_main + 0.72 * tsz,
                "justification": "Center",
                "color_idx": tcol,
                "face": int(sp_d.get("face", 1)),
                "size": tsz,
            })
            if sub_emit:
                captions.append({
                    "text": sub_emit,
                    "x": cx_m,
                    "y": top_main + th_emit + sub_gap_emit + 0.72 * sub_sz_emit,
                    "justification": "Center",
                    "color_idx": _resolve_col(sp_d.get("subtitle_color", "fg" if is_minimal else "muted_gray"), style, default=3 if is_minimal else 11),
                    "size": sub_sz_emit,
                })

    tangential_io_list = list(raw_io_list)
    arc_spans: List[Tuple[float, float, float, float]] = []
    pending_step_labels: List[Dict[str, Any]] = []
    placed_mol_indices: List[int] = [ne["mol_idx"] for ne in node_entries if ne["kind"] == "mol"]

    # Emit main cycle arcs on exact (rx, ry)
    for k in range(n_cyc):
        b0 = node_bboxes[k]
        b1 = node_bboxes[(k + 1) % n_cyc]
        a0 = angles_deg[k]
        a1 = angles_deg[(k + 1) % n_cyc]
        step_spec = steps[k] if k < len(steps) else {}
        acol = _resolve_col(step_spec.get("color", "fg"), style, default=3)

        ccw0, cw0 = _ellipse_box_exit_angles(b0, a0, rx, ry, clearance=arc_clearance)
        ccw1, cw1 = _ellipse_box_exit_angles(b1, a1, rx, ry, clearance=arc_clearance)

        if clockwise:
            sweep = (a1 - a0) % 360.0
            if sweep <= 1e-3:
                sweep = 360.0 / n_cyc
            s_deg = a0 + cw0
            e_deg = a0 + sweep - ccw1
            ang_size = -(e_deg - s_deg)
            mid_deg = 0.5 * (s_deg + e_deg)
        else:
            sweep = (a0 - a1) % 360.0
            if sweep <= 1e-3:
                sweep = 360.0 / n_cyc
            s_deg = a0 - ccw0
            e_deg = a0 - sweep + cw1
            ang_size = +(s_deg - e_deg)
            mid_deg = 0.5 * (s_deg + e_deg)

        arc_spans.append((s_deg, e_deg, mid_deg, sweep))
        tail = (rx * math.cos(math.radians(s_deg)), ry * math.sin(math.radians(s_deg)))
        head = (rx * math.cos(math.radians(e_deg)), ry * math.sin(math.radians(e_deg)))
        arrows.append({
            "tail": tail,
            "head": head,
            "center": (0.0, 0.0),
            "major_end": (rx, 0.0),
            "minor_end": (0.0, ry),
            "angular_size": round(ang_size, 2),
            "color_idx": acol,
            "head_type": "Full",
            "line_type": "Dashed" if step_spec.get("dashed") else "",
            "line_width": float(step_spec.get("line_width", default_lw)),
            "head_size": int(step_spec.get("head_size", 950)),
        })

        lbl_primary = step_spec.get("label") or step_spec.get("reagent") or step_spec.get("above")
        lbl_secondary = step_spec.get("below") or (step_spec.get("condition") if not step_spec.get("label") else None)
        if lbl_primary:
            pending_step_labels.append({
                "step": k,
                "mid_deg": mid_deg,
                "s_deg": s_deg,
                "e_deg": e_deg,
                "text": str(lbl_primary),
                "spec": step_spec,
                "secondary": False,
            })
        if lbl_secondary:
            pending_step_labels.append({
                "step": k,
                "mid_deg": mid_deg,
                "s_deg": s_deg,
                "e_deg": e_deg,
                "text": str(lbl_secondary),
                "spec": step_spec,
                "secondary": True,
            })

        # Support inline step tangential substrate_in / product_out specs
        for io_dir in ("in", "out"):
            has_io = any(f"{io_dir}_{k_io}" in step_spec for k_io in ("label", "mol"))
            if has_io:
                tangential_io_list.append({
                    "step": k,
                    "kind": io_dir,
                    "label": step_spec.get(f"{io_dir}_label"),
                    "mol": step_spec.get(f"{io_dir}_mol"),
                    "color": step_spec.get(f"{io_dir}_color", "fg"),
                    "offset_bl": step_spec.get(f"{io_dir}_offset_bl"),
                })

    # Literature-standard branch arrows (grouped by step):
    # - `in` ONLY: smooth headless concave arc (~52 deg) physically merging tangentially into main cycle arc
    # - `out` ONLY: smooth forward-outward arc (~48 deg) physically departing tangentially from main arc with 1 arrowhead
    # - Simultaneous `in` + `out`: ONE single shallow grazing kissing-arc (~68 deg) outside midpoint with 1 arrowhead
    branch_lw = default_lw if is_clean_arc else 1.45
    step_io_kinds: Dict[int, set] = {}
    step_branch_meta: Dict[int, Dict[str, Any]] = {}
    pending_io_mols: List[Dict[str, Any]] = []
    pending_io_labels: List[Dict[str, Any]] = []

    step_in_map: Dict[int, List[Dict[str, Any]]] = {}
    step_out_map: Dict[int, List[Dict[str, Any]]] = {}
    for io_sp in tangential_io_list:
        sk = int(io_sp.get("step", 0))
        if not (0 <= sk < len(arc_spans)):
            continue
        if str(io_sp.get("kind", "in")).lower() == "in":
            step_in_map.setdefault(sk, []).append(io_sp)
        else:
            step_out_map.setdefault(sk, []).append(io_sp)

    def _branch_arc_clears_nodes(arr_cand: Dict[str, Any], skip_tail: int = 0, skip_head: int = 0) -> float:
        segs_c, _ = _sample_arrow_segments(arr_cand, n_pts=20)
        # Keep only shaft segments excluding exact touch end on main cycle arc
        n_shaft = min(20, len(segs_c))
        test_segs = segs_c[skip_tail:max(skip_tail + 1, n_shaft - skip_head)] + segs_c[n_shaft:]
        min_d = 1e9
        for nr in node_vis_rects:
            for p1, p2 in test_segs:
                d = _seg_to_rect_signed_dist(p1, p2, nr)
                if d < min_d:
                    min_d = d
        return min_d

    for sk in sorted(set(step_in_map.keys()) | set(step_out_map.keys())):
        s_deg, e_deg, mid_deg, _ = arc_spans[sk]
        ins = step_in_map.get(sk, [])
        outs = step_out_map.get(sk, [])
        n_pairs = min(len(ins), len(outs))

        # 1) Paired simultaneous `in` + `out`: ONE single shallow grazing kissing-arc
        for pi in range(n_pairs):
            in_sp = ins[pi]
            out_sp = outs[pi]
            io_col = _resolve_col(out_sp.get("color", in_sp.get("color", "fg")), style, default=3)
            both_mols = (in_sp.get("mol") is not None) and (out_sp.get("mol") is not None)
            any_mol = (in_sp.get("mol") is not None) or (out_sp.get("mol") is not None)
            off_raw = in_sp.get("offset_bl") or out_sp.get("offset_bl")
            base_rg = float(off_raw) * bond_len if off_raw else ((2.35 if both_mols else (2.15 if any_mol else 2.05)) * bond_len)

            best_tuple = None
            best_clr = -1e9
            for k_gap, alpha_d, r_mul in (
                (3.0, 34.0, 1.0),
                (3.5, 31.0, 0.90),
                (4.5, 29.0, 0.82),
                (6.0, 27.0, 0.76),
                (3.5, 32.0, 1.12),
                (7.5, 25.0, 0.70),
            ):
                t_m = mid_deg
                p_mid, t_hat, n_hat = _ellipse_frame(t_m, rx, ry, cw_sgn)
                k_pt = (p_mid[0] + k_gap * n_hat[0], p_mid[1] + k_gap * n_hat[1])
                rg = base_rg * r_mul
                ar = math.radians(alpha_d)
                ca, sa = math.cos(ar), math.sin(ar)
                c_g = (k_pt[0] + rg * n_hat[0], k_pt[1] + rg * n_hat[1])
                s_pt = (
                    k_pt[0] + rg * (1.0 - ca) * n_hat[0] - rg * sa * t_hat[0],
                    k_pt[1] + rg * (1.0 - ca) * n_hat[1] - rg * sa * t_hat[1],
                )
                e_pt = (
                    k_pt[0] + rg * (1.0 - ca) * n_hat[0] + rg * sa * t_hat[0],
                    k_pt[1] + rg * (1.0 - ca) * n_hat[1] + rg * sa * t_hat[1],
                )
                arr_c = _make_circular_arc_spec(
                    s_pt, e_pt, c_g, rg, 2.0 * alpha_d,
                    color_idx=io_col, line_width=branch_lw, head_type="Full", head_size=880,
                )
                clr = _branch_arc_clears_nodes(arr_c)
                if clr > best_clr:
                    best_clr = clr
                    in_dir = (-ca * t_hat[0] + sa * n_hat[0], -ca * t_hat[1] + sa * n_hat[1])
                    out_dir = (ca * t_hat[0] + sa * n_hat[0], ca * t_hat[1] + sa * n_hat[1])
                    best_tuple = (arr_c, s_pt, e_pt, k_pt, t_hat, n_hat, in_dir, out_dir)
                if clr >= 11.0:
                    break

            assert best_tuple is not None
            arr_io, s_pt, e_pt, k_pt, t_hat, n_hat, in_dir, out_dir = best_tuple
            pair_arr_idx = len(arrows)
            arrows.append(arr_io)
            step_io_kinds.setdefault(sk, set()).update({"in", "out"})
            step_branch_meta[sk] = {"mode": "pair", "kiss_pt": k_pt, "n_hat": n_hat, "t_hat": t_hat}

            if in_sp.get("mol") is not None:
                pending_io_mols.append({
                    "step": sk, "io_sp": in_sp, "io_kind": "in", "io_col": _resolve_col(in_sp.get("color", "fg"), style, default=3),
                    "ext_pt": s_pt, "end_dir": in_dir, "n_hat": n_hat, "t_hat": t_hat,
                    "arr_idx": pair_arr_idx, "is_pair": True, "pair_col": io_col,
                })
            if out_sp.get("mol") is not None:
                pending_io_mols.append({
                    "step": sk, "io_sp": out_sp, "io_kind": "out", "io_col": _resolve_col(out_sp.get("color", "fg"), style, default=3),
                    "ext_pt": e_pt, "end_dir": out_dir, "n_hat": n_hat, "t_hat": t_hat,
                    "arr_idx": pair_arr_idx, "is_pair": True, "pair_col": io_col,
                })
            if in_sp.get("label"):
                pending_io_labels.append({
                    "io_sp": in_sp, "io_kind": "in", "io_col": _resolve_col(in_sp.get("color", "fg"), style, default=3),
                    "io_mol": in_sp.get("mol"), "arr_io": arr_io, "arr_idx": pair_arr_idx, "apex_io": k_pt, "out_io": n_hat,
                    "p_tail": s_pt, "p_head": e_pt, "ext_pt": s_pt, "end_dir": in_dir, "n_hat": n_hat, "t_hat": t_hat,
                    "is_pair": True,
                })
            if out_sp.get("label"):
                pending_io_labels.append({
                    "io_sp": out_sp, "io_kind": "out", "io_col": _resolve_col(out_sp.get("color", "fg"), style, default=3),
                    "io_mol": out_sp.get("mol"), "arr_io": arr_io, "arr_idx": pair_arr_idx, "apex_io": k_pt, "out_io": n_hat,
                    "p_tail": s_pt, "p_head": e_pt, "ext_pt": e_pt, "end_dir": out_dir, "n_hat": n_hat, "t_hat": t_hat,
                    "is_pair": True,
                })

        # 2) Unpaired `in` ONLY: smooth HEADLESS concave arc merging tangentially into main cycle arc
        for in_sp in ins[n_pairs:]:
            io_col = _resolve_col(in_sp.get("color", "fg"), style, default=3)
            has_m = in_sp.get("mol") is not None
            base_rb = float(in_sp.get("offset_bl") or (1.68 if has_m else 1.65)) * bond_len
            best_tuple = None
            best_clr = -1e9
            in_tries = (
                (0.45, 52.0, 1.0),
                (0.52, 52.0, 0.92),
                (0.58, 56.0, 0.85),
                (0.64, 58.0, 0.78),
                (0.52, 54.0, 1.12),
                (0.66, 62.0, 0.72),
            )
            for frac_m, phi_d, r_mul in in_tries:
                t_m = s_deg + frac_m * (e_deg - s_deg)
                m_pt, t_hat, n_hat = _ellipse_frame(t_m, rx, ry, cw_sgn)
                rb = base_rb * r_mul
                pr = math.radians(phi_d)
                cp, sp_v = math.cos(pr), math.sin(pr)
                c_b = (m_pt[0] + rb * n_hat[0], m_pt[1] + rb * n_hat[1])
                s_pt = (
                    m_pt[0] + rb * (1.0 - cp) * n_hat[0] - rb * sp_v * t_hat[0],
                    m_pt[1] + rb * (1.0 - cp) * n_hat[1] - rb * sp_v * t_hat[1],
                )
                arr_c = _make_circular_arc_spec(
                    s_pt, m_pt, c_b, rb, phi_d,
                    color_idx=io_col, line_width=branch_lw, head_type="", head_size=0,
                )
                clr = _branch_arc_clears_nodes(arr_c, skip_head=2)
                if clr > best_clr:
                    best_clr = clr
                    end_dir = (-cp * t_hat[0] + sp_v * n_hat[0], -cp * t_hat[1] + sp_v * n_hat[1])
                    hm = 0.5 * pr
                    apex_p = (
                        m_pt[0] + rb * (1.0 - math.cos(hm)) * n_hat[0] - rb * math.sin(hm) * t_hat[0],
                        m_pt[1] + rb * (1.0 - math.cos(hm)) * n_hat[1] - rb * math.sin(hm) * t_hat[1],
                    )
                    best_tuple = (arr_c, s_pt, m_pt, apex_p, t_hat, n_hat, end_dir)
                if clr >= 10.5:
                    break

            assert best_tuple is not None
            arr_io, s_pt, m_pt, apex_p, t_hat, n_hat, end_dir = best_tuple
            in_arr_idx = len(arrows)
            arrows.append(arr_io)
            step_io_kinds.setdefault(sk, set()).add("in")
            step_branch_meta.setdefault(sk, {"mode": "in", "merge_pt": m_pt, "n_hat": n_hat, "t_hat": t_hat})

            if has_m:
                pending_io_mols.append({
                    "step": sk, "io_sp": in_sp, "io_kind": "in", "io_col": io_col,
                    "ext_pt": s_pt, "end_dir": end_dir, "n_hat": n_hat, "t_hat": t_hat,
                    "arr_idx": in_arr_idx, "is_pair": False,
                })
            if in_sp.get("label"):
                pending_io_labels.append({
                    "io_sp": in_sp, "io_kind": "in", "io_col": io_col,
                    "io_mol": in_sp.get("mol"), "arr_io": arr_io, "arr_idx": in_arr_idx, "apex_io": apex_p, "out_io": n_hat,
                    "p_tail": s_pt, "p_head": m_pt, "ext_pt": s_pt, "end_dir": end_dir, "n_hat": n_hat, "t_hat": t_hat,
                    "is_pair": False,
                })

        # 3) Unpaired `out` ONLY: smooth forward-outward tangential departure (~48-54 deg) with 1 arrowhead
        for out_sp in outs[n_pairs:]:
            io_col = _resolve_col(out_sp.get("color", "fg"), style, default=3)
            has_m = out_sp.get("mol") is not None
            base_rb = float(out_sp.get("offset_bl") or (1.68 if has_m else 1.65)) * bond_len
            best_tuple = None
            best_clr = -1e9
            out_tries = (
                (0.46 if has_m else 0.54, 50.0 if has_m else 48.0, 1.0),
                (0.42, 50.0, 0.92),
                (0.38, 52.0, 0.85),
                (0.34, 54.0, 0.78),
                (0.48, 52.0, 1.12),
                (0.32, 55.0, 0.72),
            )
            for frac_m, phi_d, r_mul in out_tries:
                t_m = s_deg + frac_m * (e_deg - s_deg)
                m_pt, t_hat, n_hat = _ellipse_frame(t_m, rx, ry, cw_sgn)
                rb = base_rb * r_mul
                pr = math.radians(phi_d)
                cp, sp_v = math.cos(pr), math.sin(pr)
                c_b = (m_pt[0] + rb * n_hat[0], m_pt[1] + rb * n_hat[1])
                e_pt = (
                    m_pt[0] + rb * (1.0 - cp) * n_hat[0] + rb * sp_v * t_hat[0],
                    m_pt[1] + rb * (1.0 - cp) * n_hat[1] + rb * sp_v * t_hat[1],
                )
                arr_c = _make_circular_arc_spec(
                    m_pt, e_pt, c_b, rb, phi_d,
                    color_idx=io_col, line_width=branch_lw, head_type="Full", head_size=880,
                )
                clr = _branch_arc_clears_nodes(arr_c, skip_tail=2)
                if clr > best_clr:
                    best_clr = clr
                    end_dir = (cp * t_hat[0] + sp_v * n_hat[0], cp * t_hat[1] + sp_v * n_hat[1])
                    hm = 0.5 * pr
                    apex_p = (
                        m_pt[0] + rb * (1.0 - math.cos(hm)) * n_hat[0] + rb * math.sin(hm) * t_hat[0],
                        m_pt[1] + rb * (1.0 - math.cos(hm)) * n_hat[1] + rb * math.sin(hm) * t_hat[1],
                    )
                    best_tuple = (arr_c, m_pt, e_pt, apex_p, t_hat, n_hat, end_dir)
                if clr >= 10.5:
                    break

            assert best_tuple is not None
            arr_io, m_pt, e_pt, apex_p, t_hat, n_hat, end_dir = best_tuple
            out_arr_idx = len(arrows)
            arrows.append(arr_io)
            step_io_kinds.setdefault(sk, set()).add("out")
            step_branch_meta.setdefault(sk, {"mode": "out", "merge_pt": m_pt, "n_hat": n_hat, "t_hat": t_hat})

            if has_m:
                pending_io_mols.append({
                    "step": sk, "io_sp": out_sp, "io_kind": "out", "io_col": io_col,
                    "ext_pt": e_pt, "end_dir": end_dir, "n_hat": n_hat, "t_hat": t_hat,
                    "arr_idx": out_arr_idx, "is_pair": False,
                })
            if out_sp.get("label"):
                pending_io_labels.append({
                    "io_sp": out_sp, "io_kind": "out", "io_col": io_col,
                    "io_mol": out_sp.get("mol"), "arr_io": arr_io, "arr_idx": out_arr_idx, "apex_io": apex_p, "out_io": n_hat,
                    "p_tail": m_pt, "p_head": e_pt, "ext_pt": e_pt, "end_dir": end_dir, "n_hat": n_hat, "t_hat": t_hat,
                    "is_pair": False,
                })

    # Place entering/leaving molecules snugly beside the cycle, then boundary-anchor branch arrows to their actual visual bboxes
    if pending_io_mols:
        pre_arrow_polys = [_sample_arrow_segments(arr, n_pts=28) for arr in arrows]
        occupied_mol_rects = list(node_vis_rects)
        title_sz_io = max(11.0, label_size - 1.5)
        steps_with_labels = {int(st["step"]) for st in pending_step_labels}
        placed_io_records: List[Dict[str, Any]] = []
        for im in pending_io_mols:
            mi_io = int(im["io_sp"]["mol"])
            if not (0 <= mi_io < len(asms)):
                continue
            vf_io0 = compute_visual_frame(asms[mi_io], style, include_implicit_h=True)
            cx0, cy0 = vf_io0.core_anchor
            el_io, er_io, et_io, eb_io = vf_io0.ink_extents
            pad_io = 0.15 * bond_len
            rel_vis = (
                min(-el_io, vf_io0.core_bbox[0] - pad_io - cx0),
                min(-et_io, vf_io0.core_bbox[1] - pad_io - cy0),
                max(er_io, vf_io0.core_bbox[2] + pad_io - cx0),
                max(eb_io, vf_io0.core_bbox[3] + pad_io - cy0),
            )
            rel_full = rel_vis
            if mi_io < len(titles) and titles[mi_io]:
                sp_ti = parse_rich_text(str(titles[mi_io]), default_size=title_sz_io, default_face=1, style=style)
                ty_i = rel_vis[3] + 0.98 * label_size
                tx_i = 0.5 * (rel_vis[0] + rel_vis[2])
                t_rb_i = _caption_effective_bbox(sp_ti, tx_i, ty_i, "Center", title_sz_io)
                rel_full = (
                    min(rel_full[0], t_rb_i[0]),
                    min(rel_full[1], t_rb_i[1]),
                    max(rel_full[2], t_rb_i[2]),
                    max(rel_full[3], t_rb_i[3]),
                )
            avoid_t = 0.0
            if int(im.get("step", -1)) in steps_with_labels:
                avoid_t = -1.0 if im["io_kind"] == "out" else +1.0
            own_aidx = int(im.get("arr_idx", -1))
            # Avoid dodging own draft branch arrow that will be boundary-anchored right after placement
            active_arrow_polys = [
                poly for a_i, poly in enumerate(pre_arrow_polys)
                if a_i != own_aidx
            ]
            mc_x, mc_y = _place_snug_io_mol(
                rel_vis,
                rel_full,
                im["ext_pt"],
                im["end_dir"],
                im["n_hat"],
                im["t_hat"],
                occupied_mol_rects,
                active_arrow_polys,
                req_node_clr=13.0,
                req_arrow_clr=8.5,
                avoid_tan_sgn=avoid_t,
            )
            asms[mi_io].translate(mc_x - cx0, mc_y - cy0)
            placed_mol_indices.append(mi_io)
            vf_io = compute_visual_frame(asms[mi_io], style, include_implicit_h=True)
            vis_box_fin = vf_io.ink_bbox
            occ_box = (
                min(vf_io.ink_bbox[0], vf_io.core_bbox[0] - pad_io),
                min(vf_io.ink_bbox[1], vf_io.core_bbox[1] - pad_io),
                max(vf_io.ink_bbox[2], vf_io.core_bbox[2] + pad_io),
                max(vf_io.ink_bbox[3], vf_io.core_bbox[3] + pad_io),
            )
            title_cap_idx: Optional[int] = None
            title_box: Optional[Tuple[float, float, float, float]] = None
            if mi_io < len(titles) and titles[mi_io]:
                ty_fin = occ_box[3] + 0.98 * label_size
                tx_fin = 0.5 * (vf_io.ink_bbox[0] + vf_io.ink_bbox[2])
                title_cap_idx = len(captions)
                captions.append({
                    "text": str(titles[mi_io]),
                    "x": tx_fin,
                    "y": ty_fin,
                    "justification": "Center",
                    "color_idx": im["io_col"],
                    "face": 1,
                    "size": title_sz_io,
                })
                sp_ti = parse_rich_text(str(titles[mi_io]), default_size=title_sz_io, default_face=1, style=style)
                trb_f = _caption_effective_bbox(sp_ti, tx_fin, ty_fin, "Center", title_sz_io)
                title_box = trb_f
                occ_box = (
                    min(occ_box[0], trb_f[0]),
                    min(occ_box[1], trb_f[1]),
                    max(occ_box[2], trb_f[2]),
                    max(occ_box[3], trb_f[3]),
                )
            occ_idx = len(occupied_mol_rects)
            occupied_mol_rects.append(occ_box)
            placed_io_records.append({
                "im": im,
                "mol_idx": mi_io,
                "vis_box": vis_box_fin,
                "occ_box": occ_box,
                "occ_idx": occ_idx,
                "title_cap_idx": title_cap_idx,
                "title_box": title_box,
            })

        # Left-right vertical height symmetry pass for paired opposite-side upper/lower external molecules
        if len(placed_io_records) >= 2:
            def _shift_box(box: Tuple[float, float, float, float], dy_s: float) -> Tuple[float, float, float, float]:
                return (box[0], box[1] + dy_s, box[2], box[3] + dy_s)

            def _box_clears_arrows(box: Tuple[float, float, float, float], skip_aidxs: set, min_clr: float) -> bool:
                for a_i, (segs_a, abox_a) in enumerate(pre_arrow_polys):
                    if a_i in skip_aidxs:
                        continue
                    if _rect_signed_dist(box, abox_a) >= min_clr:
                        continue
                    for s1, s2 in segs_a:
                        if _seg_to_rect_signed_dist(s1, s2, box) < min_clr:
                            return False
                return True

            for half_sgn in (-1.0, +1.0):
                left_recs: List[Dict[str, Any]] = []
                right_recs: List[Dict[str, Any]] = []
                for rec_s in placed_io_records:
                    vb_s = rec_s["vis_box"]
                    cx_s = 0.5 * (vb_s[0] + vb_s[2])
                    cy_s = 0.5 * (vb_s[1] + vb_s[3])
                    if cy_s * half_sgn <= 0.0:
                        continue
                    if cx_s < -10.0:
                        left_recs.append(rec_s)
                    elif cx_s > 10.0:
                        right_recs.append(rec_s)
                if not left_recs or not right_recs:
                    continue
                left_recs.sort(key=lambda r: abs(0.5 * (r["vis_box"][1] + r["vis_box"][3])))
                right_recs.sort(key=lambda r: abs(0.5 * (r["vis_box"][1] + r["vis_box"][3])))
                max_sym_span = max(95.0, 0.85 * ry)
                for rec_l, rec_r in zip(left_recs, right_recs):
                    vl, vr = rec_l["vis_box"], rec_r["vis_box"]
                    cyl = 0.5 * (vl[1] + vl[3])
                    cyr = 0.5 * (vr[1] + vr[3])
                    if abs(cyl - cyr) <= 0.5 or abs(cyl - cyr) > max_sym_span:
                        continue
                    mid_y = 0.5 * (cyl + cyr)
                    y_cands = (
                        mid_y,
                        mid_y - 6.0,
                        mid_y + 6.0,
                        mid_y - 12.0,
                        mid_y + 12.0,
                        0.5 * (mid_y + cyl),
                        0.5 * (mid_y + cyr),
                        cyl,
                        cyr,
                    )
                    skip_occ_pair = {rec_l["occ_idx"], rec_r["occ_idx"]}
                    other_rects_pair = [r for r_i, r in enumerate(occupied_mol_rects) if r_i not in skip_occ_pair]
                    skip_aidxs_pair = {int(rec_l["im"].get("arr_idx", -1)), int(rec_r["im"].get("arr_idx", -1))}
                    chosen_dy: Optional[Tuple[float, float]] = None
                    for y_tgt in y_cands:
                        dy_l = y_tgt - cyl
                        dy_r = y_tgt - cyr
                        if abs(dy_l) > 65.0 or abs(dy_r) > 65.0:
                            continue
                        occ_l_n = _shift_box(rec_l["occ_box"], dy_l)
                        occ_r_n = _shift_box(rec_r["occ_box"], dy_r)
                        if _rect_signed_dist(occ_l_n, occ_r_n) < 14.0:
                            continue
                        if any(_rect_signed_dist(occ_l_n, nr) < 10.5 or _rect_signed_dist(occ_r_n, nr) < 10.5 for nr in other_rects_pair):
                            continue
                        if not _box_clears_arrows(occ_l_n, skip_aidxs_pair, 7.5):
                            continue
                        if not _box_clears_arrows(occ_r_n, skip_aidxs_pair, 7.5):
                            continue
                        vis_l_n = _shift_box(vl, dy_l)
                        vis_r_n = _shift_box(vr, dy_r)
                        arcs_ok = True
                        for rec_side, vis_side, occ_other in ((rec_l, vis_l_n, occ_r_n), (rec_r, vis_r_n, occ_l_n)):
                            im_side = rec_side["im"]
                            if im_side.get("is_pair"):
                                continue
                            sk_side = int(im_side["step"])
                            s_ds, e_ds, _, _ = arc_spans[sk_side]
                            rf_chk = _refit_unpaired_io_arc(
                                im_side["io_kind"],
                                vis_side,
                                s_ds,
                                e_ds,
                                rx,
                                ry,
                                cw_sgn,
                                bond_len,
                                im_side["io_col"],
                                branch_lw,
                                other_rects_pair + [occ_other],
                                relaxed=False,
                            )
                            if rf_chk is None:
                                rf_chk = _refit_unpaired_io_arc(
                                    im_side["io_kind"],
                                    vis_side,
                                    s_ds,
                                    e_ds,
                                    rx,
                                    ry,
                                    cw_sgn,
                                    bond_len,
                                    im_side["io_col"],
                                    branch_lw,
                                    other_rects_pair + [occ_other],
                                    relaxed=True,
                                )
                            if rf_chk is None:
                                arcs_ok = False
                                break
                        if arcs_ok:
                            chosen_dy = (dy_l, dy_r)
                            break
                    if chosen_dy is not None:
                        dy_l_ok, dy_r_ok = chosen_dy
                        for rec_side, dy_ok in ((rec_l, dy_l_ok), (rec_r, dy_r_ok)):
                            if abs(dy_ok) <= 1e-6:
                                continue
                            asms[rec_side["mol_idx"]].translate(0.0, dy_ok)
                            rec_side["vis_box"] = _shift_box(rec_side["vis_box"], dy_ok)
                            rec_side["occ_box"] = _shift_box(rec_side["occ_box"], dy_ok)
                            if rec_side.get("title_box") is not None:
                                rec_side["title_box"] = _shift_box(rec_side["title_box"], dy_ok)
                            occupied_mol_rects[rec_side["occ_idx"]] = rec_side["occ_box"]
                            tc_idx = rec_side.get("title_cap_idx")
                            if tc_idx is not None and 0 <= tc_idx < len(captions):
                                captions[tc_idx]["y"] = float(captions[tc_idx]["y"]) + dy_ok

        # Boundary-anchor unpaired in_mol / out_mol branch arrows directly to their placed molecule visual bboxes (10-16 pt gap)
        pair_groups: Dict[int, Dict[str, Dict[str, Any]]] = {}
        for rec in placed_io_records:
            im = rec["im"]
            a_idx = int(im.get("arr_idx", -1))
            if not (0 <= a_idx < len(arrows)):
                continue
            if im.get("is_pair"):
                pair_groups.setdefault(a_idx, {})[im["io_kind"]] = rec
                continue
            sk_r = int(im["step"])
            s_d_r, e_d_r, _, _ = arc_spans[sk_r]
            other_rects_r = [r for r_i, r in enumerate(occupied_mol_rects) if r_i != rec["occ_idx"]]
            if rec.get("title_box") is not None:
                other_rects_r.append(rec["title_box"])
            refit = _refit_unpaired_io_arc(
                im["io_kind"],
                rec["vis_box"],
                s_d_r,
                e_d_r,
                rx,
                ry,
                cw_sgn,
                bond_len,
                im["io_col"],
                branch_lw,
                other_rects_r,
                relaxed=False,
            )
            if refit is None:
                refit = _refit_unpaired_io_arc(
                    im["io_kind"],
                    rec["vis_box"],
                    s_d_r,
                    e_d_r,
                    rx,
                    ry,
                    cw_sgn,
                    bond_len,
                    im["io_col"],
                    branch_lw,
                    other_rects_r,
                    relaxed=True,
                )
            if refit is None:
                # Safe compact fallback: curved branch directly from main arc midpoint to a 12.5 pt boundary anchor
                t_fb = s_d_r + (0.50 if im["io_kind"] == "in" else 0.48) * (e_d_r - s_d_r)
                m_fb, t_fb_hat, n_fb_hat = _ellipse_frame(t_fb, rx, ry, cw_sgn)
                vb_fb = rec["vis_box"]
                qx_fb = max(vb_fb[0], min(m_fb[0], vb_fb[2]))
                qy_fb = max(vb_fb[1], min(m_fb[1], vb_fb[3]))
                vx_fb, vy_fb = m_fb[0] - qx_fb, m_fb[1] - qy_fb
                vl_fb = math.hypot(vx_fb, vy_fb) or 1.0
                anc_fb = (qx_fb + 12.5 * vx_fb / vl_fb, qy_fb + 12.5 * vy_fb / vl_fb)
                if im["io_kind"] == "in":
                    arr_fb, apex_fb, _ = build_curved_arrow_spec(
                        anc_fb, m_fb, curvature=0.18 * cw_sgn, color_idx=im["io_col"],
                        head_type="", line_width=branch_lw, head_size=0,
                    )
                    p_t_fb, p_h_fb = anc_fb, m_fb
                    ed_fb = (-vx_fb / vl_fb, -vy_fb / vl_fb)
                else:
                    arr_fb, apex_fb, _ = build_curved_arrow_spec(
                        m_fb, anc_fb, curvature=-0.18 * cw_sgn, color_idx=im["io_col"],
                        head_type="Full", line_width=branch_lw, head_size=880,
                    )
                    p_t_fb, p_h_fb = m_fb, anc_fb
                    ed_fb = (-vx_fb / vl_fb, -vy_fb / vl_fb)
                refit = {
                    "arr": arr_fb,
                    "p_tail": p_t_fb,
                    "p_head": p_h_fb,
                    "ext_pt": anc_fb,
                    "apex_p": apex_fb,
                    "t_hat": t_fb_hat,
                    "n_hat": n_fb_hat,
                    "end_dir": ed_fb,
                    "merge_pt": m_fb,
                }
            arrows[a_idx] = refit["arr"]
            step_branch_meta[sk_r] = {
                "mode": im["io_kind"],
                "merge_pt": refit["merge_pt"],
                "n_hat": refit["n_hat"],
                "t_hat": refit["t_hat"],
            }
            for lbl_item in pending_io_labels:
                if lbl_item.get("arr_idx") == a_idx and lbl_item.get("io_kind") == im["io_kind"]:
                    lbl_item["arr_io"] = refit["arr"]
                    lbl_item["apex_io"] = refit["apex_p"]
                    lbl_item["out_io"] = refit["n_hat"]
                    lbl_item["p_tail"] = refit["p_tail"]
                    lbl_item["p_head"] = refit["p_head"]
                    lbl_item["ext_pt"] = refit["ext_pt"]
                    lbl_item["end_dir"] = refit["end_dir"]
                    lbl_item["n_hat"] = refit["n_hat"]
                    lbl_item["t_hat"] = refit["t_hat"]

        # Refine paired kissing-arc endpoints so in_mol / out_mol endpoints sit 10-16 pt from their visual bboxes
        for a_idx, grp in pair_groups.items():
            cur_arr = arrows[a_idx]
            rec_in = grp.get("in")
            rec_out = grp.get("out")
            d_in_now = _pt_to_rect_signed_dist(cur_arr["tail"][0], cur_arr["tail"][1], rec_in["vis_box"]) if rec_in else 12.5
            d_out_now = _pt_to_rect_signed_dist(cur_arr["head"][0], cur_arr["head"][1], rec_out["vis_box"]) if rec_out else 12.5
            if (10.0 <= d_in_now <= 16.0) and (10.0 <= d_out_now <= 16.0):
                continue
            ref_rec = rec_in or rec_out
            assert ref_rec is not None
            im_ref = ref_rec["im"]
            sk_p = int(im_ref["step"])
            s_dp, e_dp, mid_dp, _ = arc_spans[sk_p]
            pair_col = int(im_ref.get("pair_col", im_ref["io_col"]))
            skip_occ = {r["occ_idx"] for r in grp.values()}
            other_rects_p = [r for r_i, r in enumerate(occupied_mol_rects) if r_i not in skip_occ]
            best_pair_cand = None
            best_pair_score: Optional[float] = None
            for frac_off in (0.0, -0.10, 0.10, -0.20, 0.20):
                t_m = mid_dp + frac_off * (e_dp - s_dp)
                p_mid, t_hat_p, n_hat_p = _ellipse_frame(t_m, rx, ry, cw_sgn)
                for k_gap in (3.0, 5.0, 8.0, 12.0):
                    k_pt = (p_mid[0] + k_gap * n_hat_p[0], p_mid[1] + k_gap * n_hat_p[1])
                    for rg_bl in (1.4, 1.8, 2.2, 2.7, 3.3, 4.0, 4.8):
                        rg = rg_bl * bond_len
                        c_g = (k_pt[0] + rg * n_hat_p[0], k_pt[1] + rg * n_hat_p[1])

                        def _best_alpha_for_box(vis_b: Tuple[float, float, float, float], sign_t: float) -> Tuple[float, Tuple[float, float], float]:
                            best_a, best_pt, best_err = 32.0, k_pt, 1e9
                            for ad in range(16, 82, 3):
                                ar = math.radians(ad)
                                ca, sa = math.cos(ar), math.sin(ar)
                                pt = (
                                    k_pt[0] + rg * (1.0 - ca) * n_hat_p[0] + sign_t * rg * sa * t_hat_p[0],
                                    k_pt[1] + rg * (1.0 - ca) * n_hat_p[1] + sign_t * rg * sa * t_hat_p[1],
                                )
                                dg = _pt_to_rect_signed_dist(pt[0], pt[1], vis_b)
                                err = abs(dg - 12.5) + (25.0 if dg < 9.5 else 0.0) + (12.0 if dg > 16.0 else 0.0)
                                if err < best_err:
                                    best_err = err
                                    best_a, best_pt = float(ad), pt
                            return best_a, best_pt, best_err

                        if rec_in:
                            a_in, s_pt_p, err_in = _best_alpha_for_box(rec_in["vis_box"], -1.0)
                        else:
                            a_in = 32.0
                            ar_i = math.radians(a_in)
                            s_pt_p = (
                                k_pt[0] + rg * (1.0 - math.cos(ar_i)) * n_hat_p[0] - rg * math.sin(ar_i) * t_hat_p[0],
                                k_pt[1] + rg * (1.0 - math.cos(ar_i)) * n_hat_p[1] - rg * math.sin(ar_i) * t_hat_p[1],
                            )
                            err_in = 0.0
                        if rec_out:
                            a_out, e_pt_p, err_out = _best_alpha_for_box(rec_out["vis_box"], +1.0)
                        else:
                            a_out = 32.0
                            ar_o = math.radians(a_out)
                            e_pt_p = (
                                k_pt[0] + rg * (1.0 - math.cos(ar_o)) * n_hat_p[0] + rg * math.sin(ar_o) * t_hat_p[0],
                                k_pt[1] + rg * (1.0 - math.cos(ar_o)) * n_hat_p[1] + rg * math.sin(ar_o) * t_hat_p[1],
                            )
                            err_out = 0.0
                        if err_in + err_out > 8.0:
                            continue
                        arr_c = _make_circular_arc_spec(
                            s_pt_p, e_pt_p, c_g, rg, a_in + a_out,
                            color_idx=pair_col, line_width=branch_lw, head_type="Full", head_size=880,
                        )
                        segs_p, _ = _sample_arrow_segments(arr_c, n_pts=20)
                        d_own = 1e9
                        for rec_m in grp.values():
                            for sp1, sp2 in segs_p:
                                d_own = min(d_own, _seg_to_rect_signed_dist(sp1, sp2, rec_m["vis_box"]))
                        if d_own < 6.5:
                            continue
                        d_oth = 1e9
                        for nr in other_rects_p:
                            for sp1, sp2 in segs_p:
                                d_oth = min(d_oth, _seg_to_rect_signed_dist(sp1, sp2, nr))
                        if d_oth < 6.0:
                            continue
                        sc_p = (err_in + err_out) * 3.0 + 0.15 * abs(a_in - a_out) + 0.3 * k_gap
                        if best_pair_score is None or sc_p < best_pair_score:
                            best_pair_score = sc_p
                            ar_i, ar_o = math.radians(a_in), math.radians(a_out)
                            in_d_p = (-math.cos(ar_i) * t_hat_p[0] + math.sin(ar_i) * n_hat_p[0], -math.cos(ar_i) * t_hat_p[1] + math.sin(ar_i) * n_hat_p[1])
                            out_d_p = (math.cos(ar_o) * t_hat_p[0] + math.sin(ar_o) * n_hat_p[0], math.cos(ar_o) * t_hat_p[1] + math.sin(ar_o) * n_hat_p[1])
                            best_pair_cand = (arr_c, s_pt_p, e_pt_p, k_pt, t_hat_p, n_hat_p, in_d_p, out_d_p)
            if best_pair_cand is not None:
                arr_c, s_pt_p, e_pt_p, k_pt, t_hat_p, n_hat_p, in_d_p, out_d_p = best_pair_cand
                arrows[a_idx] = arr_c
                step_branch_meta[sk_p] = {"mode": "pair", "kiss_pt": k_pt, "n_hat": n_hat_p, "t_hat": t_hat_p}
                for lbl_item in pending_io_labels:
                    if lbl_item.get("arr_idx") == a_idx:
                        lbl_item["arr_io"] = arr_c
                        lbl_item["apex_io"] = k_pt
                        lbl_item["out_io"] = n_hat_p
                        lbl_item["p_tail"] = s_pt_p
                        lbl_item["p_head"] = e_pt_p
                        lbl_item["ext_pt"] = s_pt_p if lbl_item.get("io_kind") == "in" else e_pt_p
                        lbl_item["end_dir"] = in_d_p if lbl_item.get("io_kind") == "in" else out_d_p
                        lbl_item["n_hat"] = n_hat_p
                        lbl_item["t_hat"] = t_hat_p

    # Optional center caption inside catalytic ring (omitted by default under thesis_minimal unless show_center_title=True)
    if center_txt:
        c_txt = center_txt
        c_sz = float(scene_spec.get("center_size", label_size))
        n_lines = max(1, len(c_txt.splitlines()))
        line_h = 1.18 * c_sz
        captions.append({
            "text": c_txt,
            "x": 0.0,
            "y": 0.35 * c_sz - 0.5 * (n_lines - 1) * line_h,
            "justification": "Center",
            "color_idx": _resolve_col(scene_spec.get("center_color", "fg" if (is_clean_arc or is_minimal) else "section_navy"), style, default=3 if (is_clean_arc or is_minimal) else 13),
            "face": 1,
            "size": c_sz,
        })

    # Optional side branches (e.g. competing dashed elimination pathway out of an intermediate)
    for sb in scene_spec.get("side_branches", []):
        from_i = int(sb.get("from_mol", 0))
        to_i = int(sb.get("to_mol", -1))
        if from_i not in mol_centers:
            continue
        ang_d = float(sb.get("direction_deg", -45.0))
        ang_r = math.radians(ang_d)
        ux, uy = math.cos(ang_r), math.sin(ang_r)
        vf_from = compute_visual_frame(asms[from_i], style, include_implicit_h=True)
        cx_f, cy_f = vf_from.core_anchor
        hx_f = vf_from.ink_extents[1] if ux >= 0.0 else vf_from.ink_extents[0]
        hy_f = vf_from.ink_extents[3] if uy >= 0.0 else vf_from.ink_extents[2]
        exit_dist = max(abs(hx_f * ux), abs(hy_f * uy), 0.7 * bond_len) + 0.5 * bond_len
        t_pt = (cx_f + ux * exit_dist, cy_f + uy * exit_dist)
        dist_bl = float(sb.get("dist_bl", 3.6)) * bond_len

        if 0 <= to_i < len(asms):
            vf_to = compute_visual_frame(asms[to_i], style, include_implicit_h=True)
            hx_t = vf_to.ink_extents[0] if ux >= 0.0 else vf_to.ink_extents[1]
            hy_t = vf_to.ink_extents[2] if uy >= 0.0 else vf_to.ink_extents[3]
            enter_dist = max(abs(hx_t * ux), abs(hy_t * uy), 0.7 * bond_len) + 0.5 * bond_len
            center_to = (t_pt[0] + ux * (dist_bl + enter_dist), t_pt[1] + uy * (dist_bl + enter_dist))
            asms[to_i].translate(
                center_to[0] - vf_to.core_anchor[0],
                center_to[1] - vf_to.core_anchor[1],
            )
            placed_mol_indices.append(to_i)
            h_pt = (center_to[0] - ux * enter_dist, center_to[1] - uy * enter_dist)
            if to_i < len(titles) and titles[to_i]:
                vf_t_fin = compute_visual_frame(asms[to_i], style, include_implicit_h=True)
                captions.append({
                    "text": str(titles[to_i]),
                    "x": 0.5 * (vf_t_fin.ink_bbox[0] + vf_t_fin.ink_bbox[2]),
                    "y": max(vf_t_fin.ink_bbox[3], vf_t_fin.core_bbox[3] + 0.15 * bond_len) + 0.98 * label_size,
                    "justification": "Center",
                    "color_idx": _resolve_col(sb.get("color", "fg" if is_minimal else "muted_gray"), style, default=3 if is_minimal else 11),
                    "face": 1,
                    "size": max(11.0, label_size - 1.5),
                })
        else:
            h_pt = (t_pt[0] + ux * dist_bl, t_pt[1] + uy * dist_bl)

        sb_col = _resolve_col(sb.get("color", "fg" if is_minimal else "optimal_red"), style, default=3 if is_minimal else 19)
        is_dashed = (sb.get("style", "dashed") == "dashed") or bool(sb.get("dashed", False))
        arr_d: Dict[str, Any] = {
            "tail": t_pt,
            "head": h_pt,
            "color_idx": sb_col,
            "head_type": "Full",
            "line_type": "Dashed" if is_dashed else "",
            "line_width": float(sb.get("line_width", 1.5)),
        }
        is_blocked_sb = bool(sb.get("blocked") or sb.get("style") == "no_go" or sb.get("failed") or sb.get("cross"))
        if is_blocked_sb:
            arr_d["slash_lines"] = make_no_go_slashes(t_pt, h_pt)
        arrows.append(arr_d)

        if sb.get("label"):
            l_sz = max(11.0, label_size - 1.8)
            sp_sb = parse_rich_text(str(sb["label"]), default_size=l_sz, style=style)
            _, lh_sb = estimate_spans_width_height(sp_sb, default_size=l_sz)
            px_perp, py_perp = (-uy, ux)
            want_below = str(sb.get("label_side", "above")).lower() == "below"
            if sb.get("flip_label"):
                want_below = not want_below
            if (want_below and py_perp < 0) or ((not want_below) and py_perp > 0):
                px_perp, py_perp = -px_perp, -py_perp
            extra_sb = (8.5 if not want_below else 6.5) if is_blocked_sb else 0.0
            perp_dist = ((0.5 * lh_sb + 1.15 * l_sz) if want_below else (lh_sb + 0.55 * l_sz)) + extra_sb
            mx = 0.5 * (t_pt[0] + h_pt[0]) + px_perp * perp_dist + float(sb.get("label_dx_bl", 0.0)) * bond_len
            my = 0.5 * (t_pt[1] + h_pt[1]) + py_perp * perp_dist + float(sb.get("label_dy_bl", 0.0)) * bond_len
            captions.append({
                "text": str(sb["label"]),
                "x": mx,
                "y": my,
                "justification": "Center",
                "color_idx": sb_col,
                "size": l_sz,
            })

    # Place tangential I/O labels & step labels with guaranteed clearance >= max(0.38 BL, 9.6 pt) from all
    # main cycle arcs, tangential branch arrows + arrowheads, intermediate molecules, and sibling captions.
    if pending_io_labels or pending_step_labels:
        arrow_polys = [_sample_arrow_segments(arr, n_pts=36) for arr in arrows]
        mol_rects: List[Tuple[float, float, float, float]] = []
        seen_mi: set = set()
        for mi in placed_mol_indices:
            if mi not in seen_mi and 0 <= mi < len(asms):
                seen_mi.add(mi)
                mol_rects.append(compute_visual_frame(asms[mi], style, include_implicit_h=True).ink_bbox)
        for k_ne, ne in enumerate(node_entries):
            if ne["kind"] != "mol" and k_ne < len(node_bboxes):
                mol_rects.append(node_bboxes[k_ne])
        for fr in frames:
            if fr.get("kind") == "rect":
                mol_rects.append((float(fr["x0"]), float(fr["y0"]), float(fr["x1"]), float(fr["y1"])))

        cap_rects: List[Tuple[float, float, float, float]] = []
        for cap in captions:
            csz = float(cap.get("size", label_size))
            cfc = int(cap.get("face", 0))
            ccol = int(cap.get("color_idx", 3))
            csp = parse_rich_text(cap["text"], default_color_idx=ccol, default_size=csz, default_face=cfc, style=style)
            cap_rects.append(_caption_effective_bbox(csp, float(cap["x"]), float(cap["y"]), cap.get("justification", "Center"), csz))

        req_arrow_clr = max(10.5, 0.42 * bond_len)
        req_mol_clr = max(6.5, 0.27 * bond_len)
        req_cap_clr = max(5.0, 0.20 * bond_len)

        def _just_from_dx(dx_v: float, thresh: float = 0.28) -> str:
            return "Left" if dx_v > thresh else ("Right" if dx_v < -thresh else "Center")

        # 1) Place tangential I/O labels cleanly around their branch arrow tip or arc flank
        for io_item in pending_io_labels:
            io_sp = io_item["io_sp"]
            io_kind = io_item["io_kind"]
            io_col = io_item["io_col"]
            io_mol = io_item["io_mol"]
            apex_io = io_item["apex_io"]
            p_tail = io_item["p_tail"]
            p_head = io_item["p_head"]
            ext_pt = io_item["ext_pt"]
            e_dir = io_item["end_dir"]
            n_hat = io_item["n_hat"]
            t_hat_io = io_item["t_hat"]
            is_pair_io = bool(io_item.get("is_pair", False))

            txt_io = str(io_sp["label"])
            sz_io = float(io_sp.get("label_size", max(11.0, label_size - 1.5)))
            fc_io = int(io_sp.get("label_face", 1))
            sp_io = parse_rich_text(txt_io, default_color_idx=io_col, default_size=sz_io, default_face=fc_io, style=style)
            _, th_io = estimate_spans_width_height(sp_io, default_size=sz_io)
            dx_user = float(io_sp.get("label_dx_bl", 0.0)) * bond_len
            dy_user = float(io_sp.get("label_dy_bl", 0.0)) * bond_len

            def _y_io_center(bcy: float) -> float:
                return bcy + 0.72 * sz_io - 0.5 * th_io

            io_cands: List[Tuple[float, float, str, float]] = []
            if io_mol is not None:
                # Label annotating a branch arrow that also carries a full structure -> place cleanly beside arc flank
                cdx, cdy = p_head[0] - p_tail[0], p_head[1] - p_tail[1]
                clen = math.hypot(cdx, cdy) or 1.0
                ch_u = (cdx / clen, cdy / clen)
                perp_a = (-ch_u[1], ch_u[0])
                if perp_a[0] * n_hat[0] + perp_a[1] * n_hat[1] < 0.0:
                    perp_a = (-perp_a[0], -perp_a[1])
                lbl_side = str(io_sp.get("label_side", "out")).lower()
                if io_sp.get("flip_label"):
                    lbl_side = "in" if lbl_side != "in" else "out"
                side_dir = (-perp_a[0], -perp_a[1]) if lbl_side == "in" else perp_a
                anchor_io = apex_io
                for s_sgn, s_bias in ((1.0, 0.0), (-1.0, 8.0)):
                    sd = (side_dir[0] * s_sgn, side_dir[1] * s_sgn)
                    pref_j = _just_from_dx(sd[0], 0.25)
                    for off_bl in (0.55, 0.78, 1.05, 1.35, 1.75, 2.25, 2.85, 3.55):
                        for along_bl in (0.0, -0.45, 0.45, -0.90, 0.90):
                            ax = anchor_io[0] + sd[0] * off_bl * bond_len + ch_u[0] * along_bl * bond_len + dx_user
                            ay = anchor_io[1] + sd[1] * off_bl * bond_len + ch_u[1] * along_bl * bond_len + dy_user
                            for just_c in ("Center", "Left", "Right"):
                                jb = 0.0 if just_c == pref_j else 4.0
                                io_cands.append((ax, _y_io_center(ay), just_c, s_bias + jb + abs(along_bl) * 3.0))
                ref_io = anchor_io
            else:
                # Text-only entering/leaving label -> place snugly at the free end along e_dir
                bl_dx, bl_dy = e_dir[0] + n_hat[0], e_dir[1] + n_hat[1]
                bl_ln = math.hypot(bl_dx, bl_dy) or 1.0
                b_dir = (bl_dx / bl_ln, bl_dy / bl_ln)
                want_t_sgn = -1.0 if io_kind == "in" else +1.0
                for dir_v, d_bias in ((e_dir, 0.0), (b_dir, 2.0), (n_hat, 4.5)):
                    pref_j = _just_from_dx(dir_v[0], 0.26)
                    perp_v = (-dir_v[1], dir_v[0])
                    for dist_bl in (0.48, 0.65, 0.85, 1.10, 1.40, 1.75, 2.20, 2.80, 3.50):
                        for p_off in (0.0, -0.35, 0.35, -0.75, 0.75):
                            ax = ext_pt[0] + dir_v[0] * dist_bl * bond_len + perp_v[0] * p_off * bond_len + dx_user
                            ay = ext_pt[1] + dir_v[1] * dist_bl * bond_len + perp_v[1] * p_off * bond_len + dy_user
                            pair_pen = 0.0
                            if is_pair_io:
                                proj_t = (ax - apex_io[0]) * t_hat_io[0] + (ay - apex_io[1]) * t_hat_io[1]
                                if proj_t * want_t_sgn < 2.0:
                                    pair_pen = 55.0
                            for just_c in ("Center", "Left", "Right"):
                                jb = 0.0 if just_c == pref_j else 4.0
                                io_cands.append((ax, _y_io_center(ay), just_c, d_bias + jb + abs(p_off) * 4.0 + pair_pen))
                ref_io = ext_pt

            fx, fy, fjust, frb = _pick_clear_cycle_caption(
                sp_io,
                sz_io,
                io_cands,
                ref_io,
                arrow_polys,
                mol_rects,
                cap_rects,
                req_arrow_clr=req_arrow_clr,
                req_mol_clr=req_mol_clr,
                req_cap_clr=req_cap_clr,
            )
            captions.append({
                "text": txt_io,
                "x": fx,
                "y": fy,
                "justification": fjust,
                "color_idx": io_col,
                "face": fc_io,
                "size": sz_io,
            })
            cap_rects.append(frb)

        # 2) Place step labels with guaranteed clearance from main cycle arcs + tangential branch curves
        for st_item in pending_step_labels:
            sk = st_item["step"]
            mid_deg = st_item["mid_deg"]
            step_spec = st_item["spec"]
            txt_st = st_item["text"]
            is_sec = bool(st_item["secondary"])

            st_col = _resolve_col(step_spec.get("label_color", "fg"), style, default=3)
            st_sz = float(step_spec.get("label_size", max(11.5, label_size - 1.5)))
            st_fc = int(step_spec.get("label_face", 0))
            sp_st = parse_rich_text(txt_st, default_color_idx=st_col, default_size=st_sz, default_face=st_fc, style=style)
            _, th_st = estimate_spans_width_height(sp_st, default_size=st_sz)

            arc_mid_pt, t_hat, n_hat = _ellipse_frame(mid_deg, rx, ry, cw_sgn)
            st_lbl_side = str(step_spec.get("label_side", "out") or "out").strip().lower()
            st_flip_in = (st_lbl_side == "in") ^ bool(step_spec.get("flip_label"))
            n_dir = (-n_hat[0], -n_hat[1]) if st_flip_in else n_hat
            io_kinds = step_io_kinds.get(sk, set())
            has_in = "in" in io_kinds
            has_out = "out" in io_kinds
            br_meta = step_branch_meta.get(sk, {})

            def _y_st_center(bcy: float) -> float:
                return bcy + 0.72 * st_sz - 0.5 * th_st

            nom_off_bl = float(step_spec.get("label_offset_bl", 0.85))
            nom_just = "Left" if n_dir[0] > 0.32 else ("Right" if n_dir[0] < -0.32 else "Center")
            nom_x = arc_mid_pt[0] + nom_off_bl * bond_len * n_dir[0]
            nom_y = _y_st_center(arc_mid_pt[1] + nom_off_bl * bond_len * n_dir[1])

            if (not has_in) and (not has_out) and (not is_sec):
                nom_rb = _caption_effective_bbox(sp_st, nom_x, nom_y, nom_just, st_sz)
                d_arr_n = 1e9
                for segs, abox in arrow_polys:
                    if _rect_signed_dist(nom_rb, abox) >= req_arrow_clr and d_arr_n >= req_arrow_clr:
                        continue
                    for p1, p2 in segs:
                        d_arr_n = min(d_arr_n, _seg_to_rect_signed_dist(p1, p2, nom_rb))
                d_mol_n = min((_rect_signed_dist(nom_rb, mr) for mr in mol_rects), default=1e9)
                d_cap_n = min((_rect_signed_dist(nom_rb, cr) for cr in cap_rects), default=1e9)
                if d_arr_n >= req_arrow_clr and d_mol_n >= req_mol_clr and d_cap_n >= req_cap_clr:
                    captions.append({
                        "text": txt_st,
                        "x": nom_x,
                        "y": nom_y,
                        "justification": nom_just,
                        "color_idx": st_col,
                        "size": st_sz,
                    })
                    cap_rects.append(nom_rb)
                    continue

            if has_out and not has_in:
                pref_tan = -1.0
            elif has_in and not has_out:
                pref_tan = +1.0
            else:
                pref_tan = 0.0

            base_anchor = br_meta.get("kiss_pt", arc_mid_pt) if (has_in and has_out) else arc_mid_pt
            st_cands: List[Tuple[float, float, str, float]] = [(nom_x, nom_y, nom_just, 0.0)]
            dr_list = (0.65, 0.88, 1.15, 1.45, 1.80, 2.20, 2.70, 3.30, 4.00, 4.80)
            dt_list = (0.0, 0.35, -0.35, 0.70, -0.70, 1.10, -1.10, 1.55, -1.55, 2.05, -2.05, 2.65, -2.65, 3.30, -3.30)
            for dr_bl in dr_list:
                for dt_bl in dt_list:
                    if dt_bl == 0.0:
                        side_bias = 0.0 if pref_tan == 0.0 else 2.5
                    elif pref_tan != 0.0 and (dt_bl * pref_tan > 0.0):
                        side_bias = 0.0
                    elif pref_tan != 0.0:
                        side_bias = 14.0
                    else:
                        side_bias = 2.0
                    ax = base_anchor[0] + dr_bl * bond_len * n_dir[0] + dt_bl * bond_len * t_hat[0]
                    ay = base_anchor[1] + dr_bl * bond_len * n_dir[1] + dt_bl * bond_len * t_hat[1]
                    if pref_tan != 0.0 and (dt_bl * pref_tan > 0.0) and abs(t_hat[0]) > 0.35:
                        pref_j = _just_from_dx(pref_tan * t_hat[0], 0.25)
                    else:
                        odx = ax - arc_mid_pt[0]
                        ody = ay - arc_mid_pt[1]
                        oln = math.hypot(odx, ody) or 1.0
                        pref_j = _just_from_dx(odx / oln, 0.30)
                    for just_c in ("Center", "Left", "Right"):
                        jb = 0.0 if just_c == pref_j else 4.0
                        st_cands.append((ax, _y_st_center(ay), just_c, side_bias + jb))

            # Angularly shifted candidates following true elliptical perimeter
            for da_deg in (-26.0, -19.0, -13.0, -7.0, 7.0, 13.0, 19.0, 26.0):
                tan_sgn = 1.0 if (da_deg * cw_sgn > 0.0) else -1.0
                side_bias = 0.0 if (pref_tan == 0.0 or tan_sgn == pref_tan) else 14.0
                p_a, _, n_a = _ellipse_frame(mid_deg + da_deg, rx, ry, cw_sgn)
                n_a_dir = (-n_a[0], -n_a[1]) if st_flip_in else n_a
                pref_j = _just_from_dx(n_a_dir[0], 0.30)
                for dr_bl in (0.75, 1.05, 1.40, 1.85, 2.35, 2.95, 3.65):
                    ax = p_a[0] + dr_bl * bond_len * n_a_dir[0]
                    ay = p_a[1] + dr_bl * bond_len * n_a_dir[1]
                    for just_c in ("Center", "Left", "Right"):
                        jb = 0.0 if just_c == pref_j else 4.0
                        st_cands.append((ax, _y_st_center(ay), just_c, side_bias + jb))

            fx, fy, fjust, frb = _pick_clear_cycle_caption(
                sp_st,
                st_sz,
                st_cands,
                base_anchor,
                arrow_polys,
                mol_rects,
                cap_rects,
                req_arrow_clr=req_arrow_clr,
                req_mol_clr=req_mol_clr,
                req_cap_clr=req_cap_clr,
            )
            captions.append({
                "text": txt_st,
                "x": fx,
                "y": fy,
                "justification": fjust,
                "color_idx": st_col,
                "size": st_sz,
            })
            cap_rects.append(frb)

    return {"arrows": arrows, "captions": captions, "frames": frames, "dividers": dividers}


def apply_substituent_spheres(
    mol: AssembledMolecule,
    specs: Any,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> None:
    """Attach native ChemDraw sShaded orbital spheres onto matched terminal/placeholder atoms of a molecule."""
    if not specs or not mol.nodes:
        return
    spec_list = [specs] if isinstance(specs, dict) else list(specs)
    if not spec_list:
        return

    adj: Dict[str, List[str]] = {nid: [] for nid in mol.nodes}
    inc_bonds: Dict[str, List[Dict[str, Any]]] = {nid: [] for nid in mol.nodes}
    for bd in mol.bonds:
        u, v = bd["b"], bd["e"]
        if u in adj and v in adj:
            adj[u].append(v)
            adj[v].append(u)
            inc_bonds[u].append(bd)
            inc_bonds[v].append(bd)

    ir_atom_labels: Dict[str, str] = {}
    ir_atom_order: List[str] = []
    if mol.ir is not None:
        for a in getattr(mol.ir, "atoms", ()):
            ir_atom_order.append(a.id)
            if a.label:
                ir_atom_labels[a.id] = str(a.label).strip()

    used_nodes: set = {
        nid for nid, nd in mol.nodes.items() if nd.get("sphere_attached")
    }

    def _node_label_candidates(nid: str, nd: Dict[str, Any]) -> List[str]:
        cands: List[str] = []
        for raw_v in (
            nd.get("custom_text"),
            nd.get("explicit_label"),
            ir_atom_labels.get(nid),
            (nd.get("fragment_data") or {}).get("label") if isinstance(nd.get("fragment_data"), dict) else None,
        ):
            if raw_v is not None:
                s_v = str(raw_v).strip()
                if s_v and s_v not in cands:
                    cands.append(s_v)
        return cands

    def _is_wildcard_node(nid: str, nd: Dict[str, Any]) -> bool:
        if nd.get("node_type") in ("Fragment",):
            return False
        if int(nd.get("element", 6) or 0) == 0:
            return True
        if nd.get("symbol") == "*":
            return True
        return False

    def _match_target(sp_spec: Dict[str, Any]) -> Optional[str]:
        # 1. Explicit atom ID / role / target / attach_atom / site / position
        explicit_aid = (
            sp_spec.get("atom_id")
            or sp_spec.get("atom")
            or sp_spec.get("attach_atom_id")
            or sp_spec.get("attach_atom")
            or sp_spec.get("target")
        )
        if explicit_aid is not None and str(explicit_aid).strip():
            found_id = _find_atom_id(mol, str(explicit_aid).strip())
            if found_id and found_id in mol.nodes and found_id not in used_nodes:
                return found_id
            return None

        site_ref = sp_spec.get("site") or sp_spec.get("position") or sp_spec.get("role")
        if site_ref is not None and str(site_ref).strip():
            site_id = _find_atom_id(mol, str(site_ref).strip())
            if site_id and site_id in mol.nodes:
                if len(adj.get(site_id, ())) <= 1 and site_id not in used_nodes:
                    return site_id
                # Walk short exocyclic branch from site_id to find terminal wildcard/heteroatom leaf
                q_s = [nb for nb in adj.get(site_id, ()) if nb != site_id]
                seen_s = {site_id}
                wild_hits: List[str] = []
                term_hits: List[str] = []
                while q_s:
                    cur_s = q_s.pop(0)
                    if cur_s in seen_s or cur_s in used_nodes:
                        continue
                    seen_s.add(cur_s)
                    if len(adj.get(cur_s, ())) <= 1:
                        if _is_wildcard_node(cur_s, mol.nodes[cur_s]):
                            wild_hits.append(cur_s)
                        else:
                            term_hits.append(cur_s)
                    elif len(adj.get(cur_s, ())) == 2:
                        for nb2 in adj.get(cur_s, ()):
                            if nb2 not in seen_s:
                                q_s.append(nb2)
                if wild_hits:
                    return wild_hits[0]
                if term_hits:
                    return term_hits[0]
                if site_id not in used_nodes:
                    return site_id

        # 2. Explicit 0-based atom/node index
        nidx = sp_spec.get("node_idx", sp_spec.get("node_index"))
        if nidx is not None:
            idx_i = int(nidx)
            if 0 <= idx_i < len(ir_atom_order):
                cand_id = ir_atom_order[idx_i]
                if cand_id in mol.nodes and cand_id not in used_nodes:
                    return cand_id
            node_keys = list(mol.nodes.keys())
            if 0 <= idx_i < len(node_keys):
                cand_id = node_keys[idx_i]
                if cand_id not in used_nodes:
                    return cand_id
            return None

        # 3. Match by match_label / custom_label / label on terminal (deg <= 1) nodes first
        want_raw = sp_spec.get("match_label") or sp_spec.get("custom_label") or sp_spec.get("label") or ""
        want = str(want_raw).strip()
        want_low = want.lower()

        terminal_ids = [nid for nid in mol.nodes if nid not in used_nodes and len(adj.get(nid, ())) <= 1]
        if want and want != "*":
            for nid in terminal_ids:
                cands = _node_label_candidates(nid, mol.nodes[nid])
                if want in cands:
                    return nid
            for nid in terminal_ids:
                cands = _node_label_candidates(nid, mol.nodes[nid])
                if any(c.lower() == want_low for c in cands):
                    return nid

        # 4. Wildcard / dummy terminal node fallback (e.g. [*] in SMILES or unlabeled GenericNickname)
        for nid in terminal_ids:
            nd = mol.nodes[nid]
            if _is_wildcard_node(nid, nd):
                cands = _node_label_candidates(nid, nd)
                if not cands or any(c in ("*", "R") for c in cands) or want in ("", "*"):
                    return nid
        # Last resort: any unused terminal dummy node
        for nid in terminal_ids:
            if _is_wildcard_node(nid, mol.nodes[nid]):
                return nid
        return None

    for sp_spec in spec_list:
        if not isinstance(sp_spec, dict):
            continue
        target_id = _match_target(sp_spec)
        if not target_id or target_id not in mol.nodes:
            continue
        used_nodes.add(target_id)
        nd = mol.nodes[target_id]

        inc = inc_bonds.get(target_id, [])
        if len(inc) == 1:
            bd = inc[0]
            nbr_id = bd["e"] if bd["b"] == target_id else bd["b"]
            if nbr_id in mol.nodes:
                nbr_nd = mol.nodes[nbr_id]
                dx = float(nd["x"]) - float(nbr_nd["x"])
                dy = float(nd["y"]) - float(nbr_nd["y"])
                cur_len = math.hypot(dx, dy)
                cur_bl = (cur_len / bond_len) if bond_len > 1e-6 else 1.0
                bl_spec = sp_spec.get("bond_length_bl")
                if bl_spec is not None:
                    tgt_bl = float(bl_spec)
                elif cur_bl < 1.15:
                    tgt_bl = 1.25
                else:
                    tgt_bl = cur_bl
                if cur_len > 1e-6 and abs(tgt_bl - cur_bl) > 1e-3:
                    nd["x"] = float(nbr_nd["x"]) + (dx / cur_len) * (tgt_bl * bond_len)
                    nd["y"] = float(nbr_nd["y"]) + (dy / cur_len) * (tgt_bl * bond_len)

            bcol_spec = sp_spec.get("bond_color")
            if bcol_spec is not None:
                bd["color_idx"] = _resolve_color_idx(bcol_spec, style, default=3)
                b_hex = _normalize_hex_color(bcol_spec)
                if b_hex:
                    bd["color_hex"] = b_hex

            bstyle_spec = sp_spec.get("bond_style")
            if bstyle_spec is not None:
                bs_low = str(bstyle_spec).strip().lower()
                if bs_low == "bold":
                    bd["display"] = "Bold"
                elif bs_low == "plain":
                    bd["display"] = ""
                else:
                    bd["display"] = str(bstyle_spec).strip()

        # Mark terminal node as centered sphere anchor and suppress duplicate <n><t> text underneath the sphere
        orig_lbl = (
            nd.get("custom_text")
            or nd.get("explicit_label")
            or ir_atom_labels.get(target_id)
            or ""
        )
        disp_lbl = str(sp_spec.get("label") or sp_spec.get("custom_label") or orig_lbl or "").strip()
        if int(nd.get("element", 6) or 0) == 0:
            nd["node_type"] = "GenericNickname"
        nd["suppress_label"] = True
        nd["label_display"] = "Center"
        nd["sphere_attached"] = True

        fill_spec = sp_spec.get("fill", sp_spec.get("color", "sphere_rose"))
        fill_idx = _resolve_color_idx(fill_spec, style, default=_resolve_color_idx("sphere_rose", style, default=27))
        fill_hex = _normalize_hex_color(fill_spec)

        text_col_spec = sp_spec.get("text_color", "#000000")
        text_idx = _resolve_color_idx(text_col_spec, style, default=3)
        text_hex = _normalize_hex_color(text_col_spec)

        stroke_spec = sp_spec.get("stroke")
        stroke_idx = _resolve_color_idx(stroke_spec, style, default=3) if stroke_spec else None
        stroke_hex = _normalize_hex_color(stroke_spec) if stroke_spec else None

        radius = float(sp_spec.get("radius_bl", 0.60)) * bond_len
        sp_lbl_sz = (
            float(sp_spec["label_size"])
            if sp_spec.get("label_size") is not None
            else round(0.554 * bond_len, 1)
        )
        raw_style = sp_spec.get("style", sp_spec.get("sphere_style"))
        raw_style_low = str(raw_style or "").strip().lower()
        if raw_style_low == "oval":
            sp_style = "oval"
            orb_type = str(sp_spec.get("orbital_type") or "")
        else:
            orb_type = str(sp_spec.get("orbital_type", "sShaded") or "sShaded")
            sp_style = str(raw_style or "sShaded")

        mol.spheres.append(
            SphereGraphic(
                label=disp_lbl,
                cx=float(nd["x"]),
                cy=float(nd["y"]),
                radius=radius,
                color_idx=fill_idx,
                text_color_idx=text_idx,
                attach_atom_id="",
                orbital_type=orb_type,
                sphere_style=sp_style,
                label_size=sp_lbl_sz,
                fill_hex=fill_hex,
                text_color_hex=text_hex,
                stroke_color_idx=stroke_idx,
                stroke_hex=stroke_hex,
            )
        )


def build_substituent_legend_box(
    spec: Dict[str, Any],
    *,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    scene_cls: Any,
    donor_asm: Optional[AssembledMolecule] = None,
    resolve_donor_fn: Optional[Callable[[Dict[str, Any]], AssembledMolecule]] = None,
) -> Any:
    """Build a rounded substituent legend box: [sShaded Sphere] === [Full Motif + Bold Colored Stub + Wavy Cut]."""
    if donor_asm is None:
        if resolve_donor_fn is None:
            raise ValueError("build_substituent_legend_box requires either 'donor_asm' or 'resolve_donor_fn'.")
        donor_asm = resolve_donor_fn(spec)

    # Mark donor fragment as schematic motif so Gate 1 does not reject open-valence / cut-stub legend depictions
    donor_asm.skip_identity_gate = True

    bond_col_spec = spec.get("bond_color", "glycosidic_purple")
    bond_col_idx = _resolve_color_idx(
        bond_col_spec,
        style,
        default=_resolve_color_idx("glycosidic_purple", style, default=28),
    )
    bond_col_hex = _normalize_hex_color(bond_col_spec)

    bstyle_raw = str(spec.get("bond_style", "Bold") or "Bold").strip()
    bstyle_disp = "Bold" if bstyle_raw.lower() == "bold" else ("" if bstyle_raw.lower() == "plain" else bstyle_raw)

    cut_col_spec = spec.get("cut_color", "#000000")
    cut_col_idx = _resolve_color_idx(cut_col_spec, style, default=3)
    cut_col_hex = _normalize_hex_color(cut_col_spec)
    cut_len = float(spec.get("cut_length_bl", 0.88)) * bond_len

    # Identify attachment stub (wildcard [*] node, explicit attach_atom, or anomeric C1 terminal leaving group)
    adj_d: Dict[str, List[str]] = {nid: [] for nid in donor_asm.nodes}
    inc_d: Dict[str, List[Dict[str, Any]]] = {nid: [] for nid in donor_asm.nodes}
    for bd in donor_asm.bonds:
        u, v = bd["b"], bd["e"]
        if u in adj_d and v in adj_d:
            adj_d[u].append(v)
            adj_d[v].append(u)
            inc_d[u].append(bd)
            inc_d[v].append(bd)

    stub_id: Optional[str] = None
    root_id: Optional[str] = None
    stub_bond: Optional[Dict[str, Any]] = None

    # 1. Explicit attach_atom
    att_spec = spec.get("attach_atom")
    if att_spec:
        att_id = _find_atom_id(donor_asm, str(att_spec))
        if att_id and att_id in donor_asm.nodes:
            if len(adj_d.get(att_id, ())) == 1:
                stub_id = att_id
                root_id = adj_d[att_id][0]
                stub_bond = inc_d[att_id][0]
            else:
                # Look for a degree-1 terminal neighbor on att_id
                term_nbs = [nb for nb in adj_d.get(att_id, ()) if len(adj_d.get(nb, ())) == 1]
                if term_nbs:
                    stub_id = term_nbs[0]
                    root_id = att_id
                    stub_bond = next((b for b in inc_d[att_id] if stub_id in (b["b"], b["e"])), None)

    # 2. Wildcard [*] / dummy GenericNickname node
    if stub_id is None:
        for nid, nd in donor_asm.nodes.items():
            is_wild = (
                nd.get("symbol") == "*"
                or (
                    int(nd.get("element", 6) or 0) == 0
                    and nd.get("node_type") not in ("Fragment", "Nickname")
                    and not str(nd.get("custom_text") or "").strip("* ")
                )
            )
            if is_wild and len(adj_d.get(nid, ())) >= 1:
                stub_id = nid
                root_id = adj_d[nid][0]
                stub_bond = inc_d[nid][0]
                break

    # 3. Sugar anomeric C1 terminal heteroatom fallback (when caller supplies a closed sugar_spec without [*])
    if stub_id is None:
        c1_id = _find_atom_id(donor_asm, "C1")
        if c1_id and c1_id in donor_asm.nodes:
            for nb in adj_d.get(c1_id, ()):
                nd_nb = donor_asm.nodes[nb]
                if len(adj_d.get(nb, ())) == 1 and int(nd_nb.get("element", 6) or 0) in (0, 8, 9, 16, 17, 35, 53):
                    stub_id = nb
                    root_id = c1_id
                    stub_bond = next((b for b in inc_d[c1_id] if nb in (b["b"], b["e"])), None)
                    break

    if stub_id is not None and root_id is not None and stub_bond is not None:
        st_nd = donor_asm.nodes[stub_id]
        rt_nd = donor_asm.nodes[root_id]
        st_nd["node_type"] = "GenericNickname"
        st_nd["element"] = 0
        st_nd["suppress_label"] = True
        st_nd["custom_text"] = None
        st_nd["explicit_label"] = None

        dx_s = float(st_nd["x"]) - float(rt_nd["x"])
        dy_s = float(st_nd["y"]) - float(rt_nd["y"])
        ln_s = math.hypot(dx_s, dy_s)
        if ln_s > 1e-6:
            cur_s_bl = ln_s / bond_len
            if cur_s_bl < 0.85 or cur_s_bl > 1.12:
                tgt_s = 0.96 * bond_len
                st_nd["x"] = float(rt_nd["x"]) + (dx_s / ln_s) * tgt_s
                st_nd["y"] = float(rt_nd["y"]) + (dy_s / ln_s) * tgt_s

        stub_bond["color_idx"] = bond_col_idx
        if bond_col_hex:
            stub_bond["color_hex"] = bond_col_hex
        if bstyle_disp:
            stub_bond["display"] = bstyle_disp

        # Attach perpendicular black Display="Wavy" scission cut bar (~0.88 BL) flush at stub tip
        sx_t, sy_t = float(st_nd["x"]), float(st_nd["y"])
        vx_w = sx_t - float(rt_nd["x"])
        vy_w = sy_t - float(rt_nd["y"])
        ln_w = math.hypot(vx_w, vy_w) or 1.0
        # Offset cut center ~0.04 BL outward so the black wavy line cleanly caps the bold round endcap
        sx_t = sx_t + (vx_w / ln_w) * (0.04 * bond_len)
        sy_t = sy_t + (vy_w / ln_w) * (0.04 * bond_len)
        px_w, py_w = -vy_w / ln_w, vx_w / ln_w
        half_w = 0.5 * cut_len
        w_a = f"__leg_wavy_a_{len(donor_asm.affiliated_assemblies)}"
        w_b = f"__leg_wavy_b_{len(donor_asm.affiliated_assemblies)}"
        wavy_ir = ChemIR(
            atoms=[AtomIR(w_a, "C"), AtomIR(w_b, "C")],
            bonds=[BondIR(f"b_wavy_{w_a}", w_a, w_b, display="wavy")],
        )
        wavy_bd: Dict[str, Any] = {
            "id": f"b_wavy_{w_a}",
            "b": w_a,
            "e": w_b,
            "order": 1.0,
            "kind": "covalent",
            "display": "Wavy",
            "color_idx": cut_col_idx,
            "z_boost": 15,
        }
        if cut_col_hex:
            wavy_bd["color_hex"] = cut_col_hex
        wavy_asm = AssembledMolecule(
            ir=wavy_ir,
            nodes={
                w_a: {
                    "id": w_a,
                    "element": 6,
                    "charge": 0,
                    "radical": 0,
                    "isotope": 0,
                    "x": sx_t - px_w * half_w,
                    "y": sy_t - py_w * half_w,
                    "node_type": "Element",
                    "suppress_label": True,
                    "color_idx": cut_col_idx,
                },
                w_b: {
                    "id": w_b,
                    "element": 6,
                    "charge": 0,
                    "radical": 0,
                    "isotope": 0,
                    "x": sx_t + px_w * half_w,
                    "y": sy_t + py_w * half_w,
                    "node_type": "Element",
                    "suppress_label": True,
                    "color_idx": cut_col_idx,
                },
            },
            bonds=[wavy_bd],
            skip_identity_gate=True,
        )
        donor_asm.affiliated_assemblies.append(wavy_asm)

    # Measure full donor visual bbox (including wavy cut bar and protruding labels)
    db0 = donor_asm.bbox(pad=0.12 * bond_len)
    dvb = _mol_visual_bbox(donor_asm, 0.12 * bond_len, label_size)
    dx0 = min(db0[0], dvb[0])
    dy0 = min(db0[1], dvb[1])
    dx1 = max(db0[2], dvb[2])
    dy1 = max(db0[3], dvb[3])
    dw = max(1.0, dx1 - dx0)
    dh = max(1.0, dy1 - dy0)

    r_sp = float(spec.get("radius_bl", 0.60)) * bond_len
    lbl = str(spec.get("label", "Man")).strip()
    sp_lbl_sz = (
        float(spec["label_size"])
        if spec.get("label_size") is not None
        else round(0.554 * bond_len, 1)
    )
    lbl_w = 0.0
    if lbl:
        sp_l = parse_rich_text(lbl, default_size=sp_lbl_sz, default_face=1, style=style)
        lbl_w = estimate_spans_width_height(sp_l, default_size=sp_lbl_sz)[0]
    sp_half_w = max(r_sp, 0.5 * lbl_w)

    pad_x = float(spec.get("pad_x_bl", 0.55)) * bond_len
    pad_y = float(spec.get("pad_y_bl", 0.42)) * bond_len
    gap_sp_eq = 0.44 * bond_len
    eq_w = 0.65 * bond_len
    gap_eq_mol = 0.50 * bond_len

    box_h = max(dh, 2.0 * r_sp) + 2.0 * pad_y
    box_w = pad_x + 2.0 * sp_half_w + gap_sp_eq + eq_w + gap_eq_mol + dw + pad_x
    cy = 0.5 * box_h

    sp_cx = pad_x + sp_half_w
    sp_cy = cy
    eq_x0 = sp_cx + sp_half_w + gap_sp_eq
    eq_x1 = eq_x0 + eq_w
    mol_target_x0 = eq_x1 + gap_eq_mol

    donor_asm.translate(mol_target_x0 - dx0, cy - 0.5 * (dy0 + dy1))

    border_spec = spec.get("border_color", spec.get("frame_color", "legend_mauve"))
    border_col_idx = _resolve_color_idx(
        border_spec,
        style,
        default=_resolve_color_idx("legend_mauve", style, default=29),
    )
    border_col_hex = _normalize_hex_color(border_spec)

    fill_spec = spec.get("fill", spec.get("sphere_fill", spec.get("sphere_color", "sphere_rose")))
    fill_col_idx = _resolve_color_idx(
        fill_spec,
        style,
        default=_resolve_color_idx("sphere_rose", style, default=27),
    )
    fill_col_hex = _normalize_hex_color(fill_spec)

    text_spec = spec.get("text_color", "#000000")
    text_col_idx = _resolve_color_idx(text_spec, style, default=3)
    text_col_hex = _normalize_hex_color(text_spec)

    sym_spec = spec.get("symbol_color", "#000000")
    sym_col_idx = _resolve_color_idx(sym_spec, style, default=3)
    sym_col_hex = _normalize_hex_color(sym_spec)

    stroke_spec = spec.get("stroke")
    stroke_col_idx = _resolve_color_idx(stroke_spec, style, default=3) if stroke_spec else None
    stroke_col_hex = _normalize_hex_color(stroke_spec) if stroke_spec else None

    frame_d: Dict[str, Any] = {
        "kind": "rect",
        "x0": 0.0,
        "y0": 0.0,
        "x1": box_w,
        "y1": box_h,
        "color_idx": border_col_idx,
        "line_width": float(spec.get("line_width", spec.get("border_width", 1.4))),
        "rect_type": "RoundEdge",
        "corner_radius": int(spec.get("corner_radius", 600)),
        "fill_solid": False,
        "z_layer": 0,
    }
    if border_col_hex:
        frame_d["color_hex"] = border_col_hex

    # Crisp 3-bar equivalence symbol (===) in middle
    dy_eq = 0.16 * bond_len
    dividers: List[Dict[str, Any]] = []
    for y_bar in (cy - dy_eq, cy, cy + dy_eq):
        dv_d: Dict[str, Any] = {
            "p1": (eq_x0, y_bar),
            "p2": (eq_x1, y_bar),
            "color_idx": sym_col_idx,
            "line_width": 1.6,
        }
        if sym_col_hex:
            dv_d["color_hex"] = sym_col_hex
        dividers.append(dv_d)

    orb_gr: Dict[str, Any] = {
        "kind": "orbital_sphere",
        "orbital_type": str(spec.get("orbital_type", "sShaded") or "sShaded"),
        "sphere_style": str(spec.get("sphere_style", "sShaded") or "sShaded"),
        "center": (sp_cx, sp_cy),
        "radius": r_sp,
        "color_idx": fill_col_idx,
    }
    if fill_col_hex:
        orb_gr["color_hex"] = fill_col_hex
    if stroke_col_idx is not None:
        orb_gr["stroke_color_idx"] = stroke_col_idx
    if stroke_col_hex:
        orb_gr["stroke_hex"] = stroke_col_hex

    captions: List[Dict[str, Any]] = []
    if lbl:
        cap_d: Dict[str, Any] = {
            "text": lbl,
            "x": sp_cx,
            "y": sp_cy + 0.34 * sp_lbl_sz,
            "justification": "Center",
            "color_idx": text_col_idx,
            "face": 1,
            "size": sp_lbl_sz,
        }
        if text_col_hex:
            cap_d["color_hex"] = text_col_hex
        captions.append(cap_d)

    return scene_cls(
        style=style,
        molecules=[donor_asm],
        arrows=[],
        captions=captions,
        frames=[frame_d],
        dividers=dividers,
        graphics=[orb_gr],
    )


def attach_substituent_legend_to_scene(
    scene: Any,
    leg_scene: Any,
    *,
    position: str = "top_right",
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> None:
    """Place a built substituent legend box cleanly alongside/above scene without overlapping molecules."""
    sb = scene_bbox(scene, style, pad=0.0)
    hb = scene_heteroatom_label_bounds(scene, style)
    if hb is not None:
        sb = (min(sb[0], hb[0]), min(sb[1], hb[1]), max(sb[2], hb[2]), max(sb[3], hb[3]))
    lb = scene_bbox(leg_scene, style, pad=0.0)
    lw = lb[2] - lb[0]
    lh = lb[3] - lb[1]
    gap = 0.75 * bond_len
    pos = str(position or "top_right").strip().lower().replace("-", "_")

    if pos in ("top_left", "above_left"):
        target_x0 = sb[0]
        target_y0 = sb[1] - gap - lh
    elif pos in ("bottom_right", "below_right"):
        target_x0 = max(sb[0], sb[2] - lw)
        target_y0 = sb[3] + gap
    elif pos in ("bottom_left", "below_left"):
        target_x0 = sb[0]
        target_y0 = sb[3] + gap
    elif pos == "right":
        target_x0 = sb[2] + gap
        target_y0 = sb[1]
    elif pos == "left":
        target_x0 = sb[0] - gap - lw
        target_y0 = sb[1]
    else:
        # Default "top_right" / "above_right": cleanly above top-right corner, right-aligned to content span
        target_x0 = max(sb[0], sb[2] - lw)
        target_y0 = sb[1] - gap - lh

    translate_scene(leg_scene, target_x0 - lb[0], target_y0 - lb[1])
    scene.molecules.extend(leg_scene.molecules)
    scene.arrows.extend(leg_scene.arrows)
    scene.captions.extend(leg_scene.captions)
    scene.frames.extend(leg_scene.frames)
    scene.dividers.extend(leg_scene.dividers)
    scene.graphics.extend(getattr(leg_scene, "graphics", []))
