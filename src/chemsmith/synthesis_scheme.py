"""ChemSmith Pro v0.8.6 Core 3: Multi-Step Synthesis Scheme Builder, Full ChemDraw Arrow Family & Mechanism Symbols.

Dual-native core (Agent 1-line semantic invocation with zero coordinate math + Human menu/palette):
1. `build_synthesis_scheme`: Declaratively lays out 2-to-12-step total-synthesis routes with
   automatic snake wrapping (`layout="snake"`) or left-to-right multi-row layout (`layout="rows"`).
   Supports both fresh SMILES/chemical names AND pose-locked in-place derivation from the previous
   step (`derive_replace`/`derive_grow`), dynamic condition-fitted arrows, and top-journal
   `compact_legend=True` mode that places crisp `(a)`, `(b)`, `(c)` labels on arrows and emits a
   wrapped `Reagents and conditions: (a) ...; (b) ...` footnote underneath.
2. `add_chem_arrow`: Complete ChemDraw reaction arrow family including asymmetric biased equilibrium
   arrows (`eq_right`, `eq_left`), resonance (`↔`), retrosynthesis (`⇒`), no-reaction (`↛`),
   equilibrium (`⇌`), dashed, and solid arrows.
3. `add_mech_symbol`: One-line placement of standard mechanistic/reaction symbols (`hν`, `Δ`, `‡`,
   `e⁻`, `⊕`, `⊖`, `[O]`, `[H]`, `cat.`, `r.t.`, `δ⁺`, `δ⁻`) anchored neatly next to any object.
"""

from __future__ import annotations

import copy
import math
import uuid
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .reaction_workflow import _estimate_condition_width_pt, _match_replace_targets, _unique_name
from .snap_align import _item_bbox, _mol_primary_ring_center, _unwrap_item
from .surgical import _find_small_rings, grow_substituent
from .top_journal_primitives import make_vector_text, register_canvas_item
from .workbench.canvas import Canvas, _VectorDrawingItem
from .workbench.mol import Mol, _DEFAULT_BL
from .workbench.rich import normalize_hex_color

__all__ = [
    "CHEM_ARROW_KINDS",
    "MECH_SYMBOLS",
    "add_chem_arrow",
    "add_mech_symbol",
    "build_synthesis_scheme",
]

CHEM_ARROW_KINDS: Tuple[str, ...] = (
    "solid",
    "eq",
    "eq_right",
    "eq_left",
    "resonance",
    "retro",
    "no_reaction",
    "dashed",
)

MECH_SYMBOLS: Dict[str, Tuple[str, str]] = {
    "hv": ("*h*ν", "光照 (hν)"),
    "heat": ("Δ", "加热 (Δ)"),
    "delta": ("Δ", "加热 (Δ)"),
    "ts": ("‡", "过渡态双剑号 (‡)"),
    "dagger": ("‡", "过渡态双剑号 (‡)"),
    "e_minus": ("e⁻", "电子 (e⁻)"),
    "electron": ("e⁻", "电子 (e⁻)"),
    "plus_circle": ("⊕", "正电荷圈 (⊕)"),
    "minus_circle": ("⊖", "负电荷圈 (⊖)"),
    "ox": ("[O]", "氧化 ([O])"),
    "red": ("[H]", "还原 ([H])"),
    "cat": ("cat.", "催化量 (cat.)"),
    "rt": ("r.t.", "室温 (r.t.)"),
    "radical": ("•", "自由基点 (•)"),
    "delta_plus": ("δ⁺", "部分正电荷 (δ⁺)"),
    "delta_minus": ("δ⁻", "部分负电荷 (δ⁻)"),
}


def _resolve_arrow_endpoints(
    wb: Canvas,
    src: Any,
    dst: Any,
    length_pt: float,
    gap_pt: float,
    bl: float,
) -> Tuple[Tuple[float, float], Tuple[float, float]]:
    if isinstance(src, (list, tuple)) and len(src) >= 2:
        p1 = (float(src[0]) * bl, float(src[1]) * bl)
        if isinstance(dst, (list, tuple)) and len(dst) >= 2:
            return p1, (float(dst[0]) * bl, float(dst[1]) * bl)
        return p1, (p1[0] + length_pt, p1[1])

    src_it = _unwrap_item(wb.get(str(src)))
    sx0, sy0, sx1, sy1 = _item_bbox(src_it)
    _, s_cy = _mol_primary_ring_center(src_it)

    if dst is None:
        return (sx1 + gap_pt, s_cy), (sx1 + gap_pt + length_pt, s_cy)

    if isinstance(dst, (list, tuple)) and len(dst) >= 2:
        p2 = (float(dst[0]) * bl, float(dst[1]) * bl)
        x1 = (sx1 + gap_pt) if p2[0] >= 0.5 * (sx0 + sx1) else (sx0 - gap_pt)
        return (x1, s_cy), p2

    dst_it = _unwrap_item(wb.get(str(dst)))
    dx0, dy0, dx1, dy1 = _item_bbox(dst_it)
    _, d_cy = _mol_primary_ring_center(dst_it)
    scx, dcx = 0.5 * (sx0 + sx1), 0.5 * (dx0 + dx1)

    if dx0 >= sx1 - 2.0:
        y_mid = 0.5 * (s_cy + d_cy)
        return (sx1 + gap_pt, y_mid), (dx0 - gap_pt, y_mid)
    if sx0 >= dx1 - 2.0:
        y_mid = 0.5 * (s_cy + d_cy)
        return (sx0 - gap_pt, y_mid), (dx1 + gap_pt, y_mid)
    if dy0 >= sy1 - 2.0:
        x_mid = 0.5 * (scx + dcx)
        return (x_mid, sy1 + gap_pt), (x_mid, dy0 - gap_pt)
    x_mid = 0.5 * (scx + dcx)
    return (x_mid, sy0 - gap_pt), (x_mid, dy1 + gap_pt)


def _draw_biased_equilibrium_arrow(
    wb: Canvas,
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    *,
    bias: str,
    above: Optional[str],
    below: Optional[str],
    color: str,
    name: str,
) -> Dict[str, Any]:
    """Draw a crisp publication asymmetric equilibrium arrow (`eq_right` = long top/short bottom; `eq_left` = inverse)."""
    x1, y1 = p1
    x2, y2 = p2
    dx, dy = x2 - x1, y2 - y1
    L = max(12.0, math.hypot(dx, dy))
    tx, ty = dx / L, dy / L
    nx, ny = -ty, tx  # points downward for rightward arrow (y-down screen coords); above is (-nx, -ny)
    sep = 2.6
    col_hex = normalize_hex_color(color, default="#000000")

    # Top shaft (forward p1 -> p2) and bottom shaft (reverse p2 -> p1)
    top_frac = 1.0 if bias == "right" else 0.58
    bot_frac = 0.58 if bias == "right" else 1.0
    mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)

    t_half = 0.5 * L * top_frac
    b_half = 0.5 * L * bot_frac
    # Top shaft offset above center (-nx, -ny)
    t_start = (mx - tx * t_half - nx * sep, my - ty * t_half - ny * sep)
    t_end = (mx + tx * t_half - nx * sep, my + ty * t_half - ny * sep)
    # Bottom shaft offset below center (+nx, +ny)
    b_start = (mx + tx * b_half + nx * sep, my + ty * b_half + ny * sep)
    b_end = (mx - tx * b_half + nx * sep, my - ty * b_half + ny * sep)

    barb_len = 6.2
    barb_w = 3.2
    # Half-barbs on outer sides (classic ChemDraw harpoon equilibrium style)
    t_barb = (t_end[0] - tx * barb_len - nx * barb_w, t_end[1] - ty * barb_len - ny * barb_w)
    b_barb = (b_end[0] + tx * barb_len + nx * barb_w, b_end[1] + ty * barb_len + ny * barb_w)

    lines: List[Dict[str, Any]] = [
        {"x0": t_start[0], "y0": t_start[1], "x1": t_end[0], "y1": t_end[1], "color": col_hex, "line_width": 1.35},
        {"x0": t_end[0], "y0": t_end[1], "x1": t_barb[0], "y1": t_barb[1], "color": col_hex, "line_width": 1.35},
        {"x0": b_start[0], "y0": b_start[1], "x1": b_end[0], "y1": b_end[1], "color": col_hex, "line_width": 1.35},
        {"x0": b_end[0], "y0": b_end[1], "x1": b_barb[0], "y1": b_barb[1], "color": col_hex, "line_width": 1.35},
    ]

    texts: List[Any] = []
    lsz = float(wb._default_text_size())
    if above and str(above).strip():
        texts.append(make_vector_text(str(above).strip(), mx - nx * 13.0, my - ny * 13.0, size=lsz, color=col_hex))
    if below and str(below).strip():
        texts.append(make_vector_text(str(below).strip(), mx + nx * (13.0 + 0.55 * lsz), my + ny * (13.0 + 0.55 * lsz), size=lsz, color=col_hex))

    item = _VectorDrawingItem(
        lines=lines,
        texts=texts,
        name=name,
        semantic_role="reaction_arrow",
        meta={"chem_arrow": {"kind": f"eq_{bias}", "above": above, "below": below}},
    )
    register_canvas_item(wb, item)
    return {"ok": True, "name": name, "kind": f"eq_{bias}"}


def add_chem_arrow(
    wb: Canvas,
    src: Any,
    dst: Any = None,
    *,
    kind: str = "solid",
    above: Optional[str] = None,
    below: Optional[str] = None,
    length_bl: float = 3.2,
    gap_bl: float = 0.65,
    color: str = "#000000",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Insert any ChemDraw reaction arrow kind (`solid`, `eq`, `eq_right`, `eq_left`, `resonance`, `retro`, `no_reaction`, `dashed`)."""
    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    k = str(kind or "solid").strip().lower().replace("-", "_").replace(" ", "_")
    alias_map = {
        "rxn": "solid",
        "forward": "solid",
        "equilibrium": "eq",
        "reversible": "eq",
        "eq_forward": "eq_right",
        "biased_right": "eq_right",
        "eq_reverse": "eq_left",
        "biased_left": "eq_left",
        "res": "resonance",
        "double_headed": "resonance",
        "retrosynthesis": "retro",
        "no": "no_reaction",
        "no_go": "no_reaction",
        "cross": "no_reaction",
    }
    k = alias_map.get(k, k)
    if k not in CHEM_ARROW_KINDS:
        raise ValueError(f"Unknown arrow kind '{kind}'. Supported: {', '.join(CHEM_ARROW_KINDS)}")

    arr_name = _unique_name(wb, str(name or f"arrow_{k}"))
    p1, p2 = _resolve_arrow_endpoints(wb, src, dst, float(length_bl) * bl, float(gap_bl) * bl, bl)

    if k in ("eq_right", "eq_left"):
        return _draw_biased_equilibrium_arrow(
            wb,
            p1,
            p2,
            bias="right" if k == "eq_right" else "left",
            above=above,
            below=below,
            color=color,
            name=arr_name,
        )

    wb_style_map = {
        "solid": "solid",
        "eq": "eq",
        "resonance": "resonance",
        "retro": "retro",
        "no_reaction": "no_go",
        "dashed": "dashed",
    }
    h = wb.arrow(
        p1,
        p2,
        above=above,
        below=below,
        style=wb_style_map[k],
        color=color,
        gap=0.0,
        name=arr_name,
    )
    return {"ok": True, "name": h.name, "kind": k}


def add_mech_symbol(
    wb: Canvas,
    kind: str,
    *,
    target: Optional[str] = None,
    at_bl: Optional[Sequence[float]] = None,
    side: str = "top",
    color: str = "#0F172A",
    size: float = 11.0,
    bold: bool = False,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Place a standard chemical mechanism/reaction symbol (`hν`, `Δ`, `‡`, `e⁻`, `⊕`, `⊖`, `[O]`, `[H]`, `cat.`, `r.t.`)."""
    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    k = str(kind or "hv").strip().lower().replace("-", "_").replace(" ", "_")
    sym_entry = MECH_SYMBOLS.get(k)
    if sym_entry is None:
        raise ValueError(f"Unknown mechanism symbol '{kind}'. Supported: {', '.join(MECH_SYMBOLS.keys())}")
    glyph, zh_desc = sym_entry

    if at_bl is not None and len(at_bl) >= 2:
        tx, ty = float(at_bl[0]) * bl, float(at_bl[1]) * bl
    elif target:
        it = _unwrap_item(wb.get(target))
        x0, y0, x1, y1 = _item_bbox(it)
        cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        sd = str(side or "top").strip().lower()
        pad = 0.52 * bl
        if sd == "bottom":
            tx, ty = cx, y1 + pad
        elif sd == "left":
            tx, ty = x0 - pad, cy
        elif sd == "right":
            tx, ty = x1 + pad, cy
        else:
            tx, ty = cx, y0 - pad
    else:
        tx, ty = 0.0, 0.0

    item_name = _unique_name(wb, str(name or f"sym_{k}"))
    ti = make_vector_text(glyph, tx, ty, size=float(size), color=normalize_hex_color(color), bold=bool(bold))
    ti.name = item_name
    ti.semantic_role = "mech_symbol"
    register_canvas_item(wb, ti)
    return {"ok": True, "name": item_name, "kind": k, "glyph": glyph, "description": zh_desc}


# ---------------------------------------------------------------------------
# Multi-Step Synthesis Route Builder (`build_synthesis_scheme`)
# ---------------------------------------------------------------------------

def _letter_tag(index: int, start_letter: str = "a") -> str:
    base = ord(str(start_letter or "a")[0].lower())
    return f"({chr(base + index)})"


def _wrap_legend_text(text: str, max_chars: int = 86) -> str:
    words = text.split(" ")
    lines: List[str] = []
    cur = ""
    for w in words:
        if not cur:
            cur = w
        elif len(cur) + 1 + len(w) <= max_chars:
            cur = f"{cur} {w}"
        else:
            lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    return "\n".join(lines)


def build_synthesis_scheme(
    wb: Canvas,
    steps: Sequence[Dict[str, Any]],
    *,
    layout: str = "snake",
    max_per_row: int = 3,
    row_gap_bl: float = 4.4,
    gap_bl: float = 0.72,
    min_arrow_bl: float = 2.6,
    compact_legend: bool = False,
    legend_title: str = "Reagents and conditions:",
    start_letter: str = "a",
    origin_bl: Sequence[float] = (0.0, 0.0),
) -> Dict[str, Any]:
    """Lay out a complete multi-step synthesis route automatically (snake or multi-row + optional `(a)(b)(c)` legend).

    Each dict in `steps` represents one compound (and the reaction arrow leading INTO it from the previous step):
      - `smiles` or `chem_name`: fresh structure (or omit and pass `derive_replace`/`derive_grow` to clone previous pose!)
      - `name`: optional canvas item name
      - `label`: bold compound number below structure (e.g., `"1"`, `"2"`)
      - `yield`: yield text (e.g., `"92%"`)
      - `above` / `below`: reaction conditions on the arrow leading into this compound
      - `arrow_kind`: optional arrow style (`solid`, `eq_right`, `retro`, `dashed`, ...)
      - `highlight_color` / `bold_new`: accent style for derived changes
    """
    if len(steps) < 2:
        raise ValueError("build_synthesis_scheme requires at least 2 steps.")

    bl = max(1.0, float(wb.bond_length or _DEFAULT_BL))
    lsz = float(wb._default_text_size())
    lay_mode = str(layout or "snake").strip().lower()
    if lay_mode in ("linear", "row", "single_row") and int(max_per_row) <= 3:
        per_row = max(len(steps), int(max_per_row))
    else:
        per_row = max(2, int(max_per_row))
    ox, oy = float(origin_bl[0]) * bl, float(origin_bl[1]) * bl

    placed_mols: List[Tuple[str, Any, int, int]] = []  # (name, handle, row_idx, col_in_row)
    created_arrows: List[str] = []
    created_labels: List[str] = []
    legend_entries: List[str] = []

    prev_mol_obj: Optional[Mol] = None
    step_mol_objs: List[Tuple[Mol, Dict[str, Any]]] = []

    # 1. Build all Mol objects first (supporting pose-locked derivation from previous step!)
    for idx, st in enumerate(steps):
        if not isinstance(st, dict):
            raise ValueError(f"Step {idx} must be a dict.")
        smi_or_name = st.get("smiles") or st.get("chem_name") or st.get("structure")
        if smi_or_name:
            m_obj = Mol.stamp(str(smi_or_name), bond_length=bl, label_size=wb.label_size)
        elif prev_mol_obj is not None:
            m_obj = copy.deepcopy(prev_mol_obj)
            # Apply derive_replace in place on the cloned molecule
            d_rep = st.get("derive_replace") or st.get("replace")
            hl_hex = normalize_hex_color(st["highlight_color"]) if st.get("highlight_color") else None
            bold_new = bool(st.get("bold_new", False))
            if isinstance(d_rep, dict):
                for old_k, new_v in d_rep.items():
                    for nid in _match_replace_targets(m_obj, str(old_k)):
                        m_obj.set_label(nid, str(new_v), color=hl_hex or m_obj._nodes[nid].get("color", "#000000"))
                        m_obj._stamp_recipe = None
                        if hl_hex or bold_new:
                            for b in m_obj._bonds:
                                if str(b.get("b")) == nid or str(b.get("e")) == nid:
                                    if hl_hex:
                                        b["color"] = hl_hex
                                    if bold_new:
                                        b["display"] = "Bold"
        else:
            raise ValueError(f"Step 0 must specify 'smiles' or 'chem_name'.")
        prev_mol_obj = m_obj
        step_mol_objs.append((m_obj, dict(st)))

    # 2. Compute horizontal arrow lengths & pack each row cleanly
    gap_pt = max(8.0, float(gap_bl) * bl)
    min_arr_pt = max(2.0 * bl, float(min_arrow_bl) * bl)
    row_step_pt = max(3.4 * bl, float(row_gap_bl) * bl)

    # Pre-format above/below per transition (index 1..N-1)
    arrow_texts: Dict[int, Tuple[Optional[str], Optional[str]]] = {}
    for idx in range(1, len(step_mol_objs)):
        st = step_mol_objs[idx][1]
        above_raw = str(st.get("above") or st.get("reagents") or "").strip()
        below_raw = str(st.get("below") or st.get("conditions") or st.get("solvent") or "").strip()
        if not above_raw and below_raw:
            above_raw, below_raw = below_raw, ""
        raw_ab, raw_bl = above_raw, below_raw
        yld = str(st.get("yield") or st.get("yield_note") or "").strip()
        if compact_legend:
            tag = _letter_tag(idx - 1, start_letter)
            full_cond = ", ".join(p for p in (raw_ab, raw_bl, yld) if p)
            if full_cond:
                legend_entries.append(f"{tag} {full_cond}")
            arrow_texts[idx] = (tag, yld if yld else None)
        else:
            arrow_texts[idx] = (raw_ab or None, raw_bl or None)

    # Compute uniform column slot centers so vertical turn arrows line up cleanly!
    max_mol_w = max(float(m.visual_bbox()[2] - m.visual_bbox()[0]) for m, _ in step_mol_objs)
    max_mol_h = max(float(m.visual_bbox()[3] - m.visual_bbox()[1]) for m, _ in step_mol_objs)
    max_cond_w = 0.0
    for idx in range(1, len(step_mol_objs)):
        ab_t, bl_t = arrow_texts[idx]
        max_cond_w = max(
            max_cond_w,
            _estimate_condition_width_pt(ab_t, lsz),
            _estimate_condition_width_pt(bl_t, lsz),
        )
    arr_len_pt = max(min_arr_pt, max_cond_w + 1.4 * bl)
    col_pitch = max_mol_w + 2.0 * gap_pt + arr_len_pt
    row_pitch = max(max_mol_h + 2.6 * bl, row_step_pt)

    # 3. Place molecules row-by-row (snake reverses odd rows!)
    for idx, (m_obj, st) in enumerate(step_mol_objs):
        row_i = idx // per_row
        pos_in_row = idx % per_row
        # Reverse odd rows for snake/wrapped routes so vertical turn arrows always connect prev -> curr directly
        col_i = (per_row - 1 - pos_in_row) if (row_i % 2 == 1 and lay_mode not in ("grid", "left_to_right")) else pos_in_row

        target_cx = ox + col_i * col_pitch + 0.5 * max_mol_w
        target_rcy = oy + row_i * row_pitch

        m_name = _unique_name(wb, str(st.get("name") or f"step_{idx + 1}"))
        mh = wb.place(m_obj, align_cx=target_cx, align_ring_y=target_rcy, name=m_name)

        # Optional grow mutations after placement
        for g_sp in st.get("derive_grow") or ():
            if isinstance(g_sp, dict) and g_sp.get("atom") and g_sp.get("group"):
                grow_substituent(
                    wb,
                    m_name,
                    g_sp["atom"],
                    str(g_sp["group"]),
                    color=g_sp.get("color") or st.get("highlight_color"),
                )

        # Bold compound number & yield below molecule
        lbl_parts: List[str] = []
        if st.get("label"):
            raw_lbl_s = str(st["label"]).strip()
            lbl_parts.append(raw_lbl_s if "**" in raw_lbl_s else f"**{raw_lbl_s}**")
        if (not compact_legend) and st.get("yield"):
            lbl_parts.append(str(st["yield"]).strip())
        if lbl_parts:
            bx0, _, bx1, by1 = mh.bbox
            c_name = _unique_name(wb, f"lbl_{m_name}")
            ti = make_vector_text(
                " ".join(lbl_parts),
                x=0.5 * (bx0 + bx1),
                y=by1 + 0.52 * bl,
                size=max(9.0, lsz * 0.95),
                color="#000000",
                just="Center",
            )
            ti.name = c_name
            ti.semantic_role = "compound_label"
            register_canvas_item(wb, ti)
            created_labels.append(c_name)

        placed_mols.append((m_name, mh, row_i, col_i))

        # 4. Connect arrow from previous step to current step
        if idx > 0:
            prev_name, prev_h, prev_row, prev_col = placed_mols[idx - 1]
            ab_t, bl_t = arrow_texts[idx]
            a_kind = str(st.get("arrow_kind") or "solid")
            if row_i == prev_row:
                # Same row horizontal arrow (rightward on even rows, leftward on odd snake rows)
                ar_res = add_chem_arrow(
                    wb,
                    prev_name,
                    m_name,
                    kind=a_kind,
                    above=ab_t,
                    below=bl_t,
                    gap_bl=float(gap_bl),
                    name=f"arr_{prev_name}_to_{m_name}",
                )
                created_arrows.append(ar_res["name"])
            else:
                # Row-turn vertical arrow (in snake mode prev and curr share same column!)
                px0, py0, px1, py1 = prev_h.bbox
                cx0, cy0, cx1, cy1 = mh.bbox
                vx = 0.5 * (px0 + px1) if prev_col == col_i else 0.5 * (cx0 + cx1)
                p_top_y = py1 + (1.15 * bl if created_labels else 0.55 * bl)
                p_bot_y = cy0 - 0.55 * bl
                if p_bot_y <= p_top_y + 12.0:
                    p_top_y = py1 + 0.35 * bl
                    p_bot_y = cy0 - 0.35 * bl
                ar_name = _unique_name(wb, f"arr_{prev_name}_to_{m_name}")
                h_ar = wb.arrow(
                    (vx, p_top_y),
                    (vx, p_bot_y),
                    above=ab_t,
                    below=bl_t,
                    style="solid",
                    gap=0.0,
                    name=ar_name,
                )
                created_arrows.append(h_ar.name)

    # 5. Optional top-journal Reagents and conditions footnote underneath the entire scheme
    legend_name: Optional[str] = None
    if compact_legend and legend_entries:
        all_bbs = [_item_bbox(wb.get(m[0])) for m in placed_mols]
        min_x = min(bb[0] for bb in all_bbs)
        max_y = max(bb[3] for bb in all_bbs)
        full_str = f"{legend_title} " + "; ".join(legend_entries) + "."
        wrapped = _wrap_legend_text(full_str, max_chars=84)
        legend_name = _unique_name(wb, "scheme_legend")
        lt = make_vector_text(
            wrapped,
            x=min_x,
            y=max_y + 1.55 * bl,
            size=max(8.8, lsz * 0.9),
            color="#1E293B",
            just="Left",
        )
        lt.name = legend_name
        lt.semantic_role = "scheme_legend"
        register_canvas_item(wb, lt)

    return {
        "ok": True,
        "layout": lay_mode,
        "step_count": len(placed_mols),
        "molecules": [m[0] for m in placed_mols],
        "arrows": created_arrows,
        "labels": created_labels,
        "legend_item": legend_name,
        "legend_entries": legend_entries,
    }
