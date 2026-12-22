"""Relation-driven layout actions for intuitive Human & Agent ChemDraw workflows.

Eliminates blind coordinate guessing by providing the exact spatial gestures a chemist uses:
- `draw_reaction_row`: place reactants -> auto-sized arrow -> products (+ captions, optional wrap box, right notes) in one aligned flow
- `wrap_box`: tightly wrap existing canvas items in a frame/dashed/broken_frame box (updates in-place if box name exists)
- `clear_overlap`: push an item (or group) cleanly clear of a colliding neighbor along a chosen or automatic side
- `nudge`: arrow-key style relative shift by direction or bond-length delta
- `align_items`: ChemDraw-style Align Left/Right/Top/Bottom/Center-X/Center-Y and Distribute-X/Y
- `match_width`: fit a divider or table cleanly to the span of reference items
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .chem_name import place_named_structure
from .workbench.canvas import Canvas
from .workbench.rich import measure_rich_spans, parse_workbench_text

__all__ = [
    "draw_reaction_row",
    "wrap_box",
    "clear_overlap",
    "nudge_items",
    "align_items",
    "match_width",
    "set_demo_step",
]


def _resolve_items(wb: Canvas, names: Union[str, Sequence[str]]) -> List[Any]:
    if isinstance(names, str):
        name_list = [names]
    else:
        name_list = [str(n) for n in names if str(n).strip()]
    out: List[Any] = []
    for nm in name_list:
        h = wb.get(nm)
        out.append(h)
    return out


def _bbox_of(it: Any) -> Tuple[float, float, float, float]:
    bb = it.bbox() if callable(getattr(it, "bbox", None)) else it.bbox
    return (float(bb[0]), float(bb[1]), float(bb[2]), float(bb[3]))


def _union_bbox(items: Sequence[Any]) -> Tuple[float, float, float, float]:
    bbs = [_bbox_of(it) for it in items]
    return (
        min(b[0] for b in bbs),
        min(b[1] for b in bbs),
        max(b[2] for b in bbs),
        max(b[3] for b in bbs),
    )


def _translate_handle(it: Any, dx: float, dy: float) -> None:
    if abs(dx) < 1e-6 and abs(dy) < 1e-6:
        return
    inner = getattr(it, "_item", it)
    if hasattr(inner, "translate"):
        inner.translate(dx, dy)
    elif hasattr(it, "translate"):
        it.translate(dx, dy)


def _measure_label_width(text: Optional[str], size: float) -> float:
    if not text or not str(text).strip():
        return 0.0
    max_w = 0.0
    for line in str(text).splitlines():
        spans = parse_workbench_text(line.strip(), default_size=size)
        w, _ = measure_rich_spans(spans, default_size=size)
        if w > max_w:
            max_w = w
    return float(max_w)


def _remove_existing_by_name(wb: Canvas, name: Optional[str]) -> bool:
    if not name:
        return False
    removed = False
    for idx in range(len(wb._items) - 1, -1, -1):
        if getattr(wb._items[idx], "name", None) == name:
            wb._items.pop(idx)
            removed = True
    return removed


def wrap_box(
    wb: Canvas,
    targets: Union[str, Sequence[str]],
    *,
    name: Optional[str] = None,
    label: Optional[str] = None,
    style: str = "dashed",
    border: str = "#64748B",
    fill: Optional[str] = None,
    fill_opacity: float = 0.08,
    dashed: Optional[bool] = None,
    pad_bl: float = 0.55,
    pad_x_bl: Optional[float] = None,
    pad_y_bl: Optional[float] = None,
    label_color: Optional[str] = None,
    label_size: Optional[float] = None,
    avoid_overlap: bool = False,
    clear_gap_bl: float = 0.7,
) -> Dict[str, Any]:
    """Wrap one or more existing canvas items cleanly in a tight frame (or broken_frame notched title box)."""
    bl = max(1.0, float(wb.bond_length or 25.2))
    target_names = [targets] if isinstance(targets, str) else [str(t) for t in targets if str(t).strip()]
    if not target_names:
        raise ValueError("wrap_box requires at least one target item name.")
    handles = _resolve_items(wb, target_names)
    if name:
        _remove_existing_by_name(wb, name)

    px = float(pad_x_bl if pad_x_bl is not None else pad_bl) * bl
    py = float(pad_y_bl if pad_y_bl is not None else pad_bl) * bl
    st = str(style or "dashed").strip().lower()
    is_broken = st in ("broken_frame", "notched", "notch", "title_cutout")
    use_dashed = bool(dashed) if dashed is not None else (st in ("dashed", "broken_frame", "notched", "notch"))
    lbl_pos = "broken_frame" if (is_broken and label) else ("top_center" if label else "auto")

    h = wb.box(
        handles,
        pad_x=px,
        pad_y=py,
        border=border,
        fill=fill,
        fill_opacity=float(fill_opacity),
        dashed=use_dashed,
        shape="broken_frame" if (is_broken and label) else "rect",
        label=label,
        label_pos="top_left" if (is_broken and label) else ("top_center" if label else "auto"),
        label_color=label_color or border,
        label_size=label_size,
        name=name,
    )

    pushed: List[str] = []
    if avoid_overlap:
        box_bb = _bbox_of(h)
        inside_set = set(target_names) | {h.name}
        gap_pt = float(clear_gap_bl) * bl
        for it in list(wb._items):
            nm = str(getattr(it, "name", "") or "")
            if not nm or nm in inside_set or getattr(it, "kind", "") == "box":
                continue
            ib = _bbox_of(it)
            ox = min(box_bb[2], ib[2]) - max(box_bb[0], ib[0])
            oy = min(box_bb[3], ib[3]) - max(box_bb[1], ib[1])
            if ox > 1.0 and oy > 1.0:
                icx = 0.5 * (ib[0] + ib[2])
                icy = 0.5 * (ib[1] + ib[3])
                # Skip items whose center is inside the box (they belong inside)
                if box_bb[0] <= icx <= box_bb[2] and box_bb[1] <= icy <= box_bb[3]:
                    continue
                bcx = 0.5 * (box_bb[0] + box_bb[2])
                bcy = 0.5 * (box_bb[1] + box_bb[3])
                if abs(icx - bcx) >= abs(icy - bcy):
                    dx = (box_bb[2] + gap_pt - ib[0]) if icx >= bcx else (box_bb[0] - gap_pt - ib[2])
                    _translate_handle(it, dx, 0.0)
                else:
                    dy = (box_bb[3] + gap_pt - ib[1]) if icy >= bcy else (box_bb[1] - gap_pt - ib[3])
                    _translate_handle(it, 0.0, dy)
                pushed.append(nm)

    return {
        "ok": True,
        "box_name": h.name,
        "wrapped": target_names,
        "pushed_clear": pushed,
    }


def clear_overlap(
    wb: Canvas,
    targets: Union[str, Sequence[str]],
    from_obj: Union[str, Sequence[str]],
    *,
    side: str = "auto",
    gap_bl: float = 0.7,
) -> Dict[str, Any]:
    """Shift `targets` (single item or group) cleanly clear of `from_obj` on the chosen or nearest side."""
    bl = max(1.0, float(wb.bond_length or 25.2))
    gap_pt = float(gap_bl) * bl
    t_handles = _resolve_items(wb, targets)
    f_handles = _resolve_items(wb, from_obj)
    tb = _union_bbox(t_handles)
    fb = _union_bbox(f_handles)

    s = str(side or "auto").strip().lower()
    if s == "auto":
        tcx, tcy = 0.5 * (tb[0] + tb[2]), 0.5 * (tb[1] + tb[3])
        fcx, fcy = 0.5 * (fb[0] + fb[2]), 0.5 * (fb[1] + fb[3])
        if abs(tcx - fcx) >= abs(tcy - fcy):
            s = "right" if tcx >= fcx else "left"
        else:
            s = "below" if tcy >= fcy else "above"

    dx, dy = 0.0, 0.0
    if s in ("right", "east", "r"):
        dx = (fb[2] + gap_pt) - tb[0]
    elif s in ("left", "west", "l"):
        dx = (fb[0] - gap_pt) - tb[2]
    elif s in ("below", "down", "bottom", "south", "b"):
        dy = (fb[3] + gap_pt) - tb[1]
    elif s in ("above", "up", "top", "north", "t"):
        dy = (fb[1] - gap_pt) - tb[3]
    else:
        raise ValueError(f"Unknown side '{side}'. Use 'right', 'left', 'above', 'below', or 'auto'.")

    for h in t_handles:
        _translate_handle(h, dx, dy)
    return {
        "ok": True,
        "moved": [h.name for h in t_handles],
        "side": s,
        "shift_bl": [round(dx / bl, 2), round(dy / bl, 2)],
    }


def nudge_items(
    wb: Canvas,
    targets: Union[str, Sequence[str]],
    *,
    direction: Optional[str] = None,
    distance_bl: float = 0.8,
    dx_bl: Optional[float] = None,
    dy_bl: Optional[float] = None,
) -> Dict[str, Any]:
    """Arrow-key style relative move of one or more canvas items."""
    bl = max(1.0, float(wb.bond_length or 25.2))
    handles = _resolve_items(wb, targets)
    dx = float(dx_bl or 0.0) * bl
    dy = float(dy_bl or 0.0) * bl
    if direction:
        d = str(direction).strip().lower()
        dist = float(distance_bl) * bl
        if d in ("right", "r", "east"):
            dx += dist
        elif d in ("left", "l", "west"):
            dx -= dist
        elif d in ("down", "below", "d", "south"):
            dy += dist
        elif d in ("up", "above", "u", "north"):
            dy -= dist
        else:
            raise ValueError(f"Unknown direction '{direction}'. Use 'left', 'right', 'up', 'down'.")
    for h in handles:
        _translate_handle(h, dx, dy)
    return {
        "ok": True,
        "moved": [h.name for h in handles],
        "shift_bl": [round(dx / bl, 2), round(dy / bl, 2)],
    }


def align_items(
    wb: Canvas,
    targets: Sequence[str],
    *,
    mode: str = "center_y",
    reference: Optional[str] = None,
) -> Dict[str, Any]:
    """ChemDraw-style alignment & distribution across multiple canvas items."""
    handles = _resolve_items(wb, targets)
    if len(handles) < 2 and not reference:
        return {"ok": False, "error": "align_items requires at least 2 targets (or 1 target + reference)."}

    m = str(mode or "center_y").strip().lower().replace("-", "_")
    ref_h = wb.get(str(reference)) if reference else handles[0]
    rb = _bbox_of(ref_h)
    rcx, rcy = 0.5 * (rb[0] + rb[2]), 0.5 * (rb[1] + rb[3])

    if m in ("distribute_x", "distribute_h"):
        ordered = sorted(handles, key=lambda h: _bbox_of(h)[0])
        if len(ordered) >= 3:
            first_b, last_b = _bbox_of(ordered[0]), _bbox_of(ordered[-1])
            total_w = sum(_bbox_of(h)[2] - _bbox_of(h)[0] for h in ordered)
            span = last_b[2] - first_b[0]
            gap = (span - total_w) / float(len(ordered) - 1)
            cur_x = first_b[2] + gap
            for h in ordered[1:-1]:
                hb = _bbox_of(h)
                _translate_handle(h, cur_x - hb[0], 0.0)
                cur_x += (hb[2] - hb[0]) + gap
        return {"ok": True, "mode": m, "aligned": [h.name for h in handles]}

    if m in ("distribute_y", "distribute_v"):
        ordered = sorted(handles, key=lambda h: _bbox_of(h)[1])
        if len(ordered) >= 3:
            first_b, last_b = _bbox_of(ordered[0]), _bbox_of(ordered[-1])
            total_h = sum(_bbox_of(h)[3] - _bbox_of(h)[1] for h in ordered)
            span = last_b[3] - first_b[1]
            gap = (span - total_h) / float(len(ordered) - 1)
            cur_y = first_b[3] + gap
            for h in ordered[1:-1]:
                hb = _bbox_of(h)
                _translate_handle(h, 0.0, cur_y - hb[1])
                cur_y += (hb[3] - hb[1]) + gap
        return {"ok": True, "mode": m, "aligned": [h.name for h in handles]}

    for h in handles:
        if h.name == ref_h.name and not reference:
            continue
        hb = _bbox_of(h)
        hcx, hcy = 0.5 * (hb[0] + hb[2]), 0.5 * (hb[1] + hb[3])
        dx, dy = 0.0, 0.0
        if m == "left":
            dx = rb[0] - hb[0]
        elif m == "right":
            dx = rb[2] - hb[2]
        elif m in ("center_x", "cx", "hcenter"):
            dx = rcx - hcx
        elif m == "top":
            dy = rb[1] - hb[1]
        elif m == "bottom":
            dy = rb[3] - hb[3]
        elif m in ("center_y", "cy", "vcenter", "middle"):
            dy = rcy - hcy
        else:
            raise ValueError(
                f"Unknown align mode '{mode}'. Use left, right, top, bottom, center_x, center_y, distribute_x, distribute_y."
            )
        _translate_handle(h, dx, dy)

    return {"ok": True, "mode": m, "reference": ref_h.name, "aligned": [h.name for h in handles]}


def match_width(
    wb: Canvas,
    target: str,
    to_items: Union[str, Sequence[str]],
    *,
    pad_bl: float = 0.0,
    align: str = "center",
) -> Dict[str, Any]:
    """Fit a divider or table cleanly to the horizontal span of `to_items` (eliminates table overhang)."""
    bl = max(1.0, float(wb.bond_length or 25.2))
    pad = float(pad_bl) * bl
    t_h = wb.get(str(target))
    t_item = getattr(t_h, "_item", t_h)
    ref_handles = _resolve_items(wb, to_items)
    rx0, _, rx1, _ = _union_bbox(ref_handles)
    want_x0 = rx0 - pad
    want_x1 = rx1 + pad
    want_w = max(20.0, want_x1 - want_x0)
    kind = str(getattr(t_item, "kind", "") or "").lower()

    if kind == "divider":
        t_item.x0 = want_x0
        t_item.x1 = want_x1
        if hasattr(t_item, "span_canvas"):
            t_item.span_canvas = False
        return {"ok": True, "target": target, "kind": "divider", "width_bl": round(want_w / bl, 2)}

    if kind == "table":
        tb = _bbox_of(t_h)
        cur_x0, cur_x1 = tb[0], tb[2]
        cur_w = max(1.0, cur_x1 - cur_x0)
        if want_w > cur_w + 1.0:
            scale = want_w / cur_w
            def _sx(vx: float) -> float:
                return cur_x0 + (float(vx) - cur_x0) * scale

            t_item.x0 = _sx(t_item.x0)
            t_item.x1 = _sx(t_item.x1)
            for r in getattr(t_item, "rects", []) or []:
                r["x0"] = _sx(r["x0"])
                r["x1"] = _sx(r["x1"])
            for ln in getattr(t_item, "lines", []) or []:
                ln["x0"] = _sx(ln["x0"])
                ln["x1"] = _sx(ln["x1"])
            for ti in getattr(t_item, "texts", []) or []:
                ti.x = _sx(ti.x)
            for m in getattr(t_item, "mols", []) or []:
                mb = m.visual_bbox()
                mcx = 0.5 * (mb[0] + mb[2])
                m._translate(_sx(mcx) - mcx, 0.0)
        tb2 = _bbox_of(t_h)
        if align == "left":
            dx = want_x0 - tb2[0]
        elif align == "right":
            dx = want_x1 - tb2[2]
        else:
            dx = 0.5 * (want_x0 + want_x1) - 0.5 * (tb2[0] + tb2[2])
        _translate_handle(t_h, dx, 0.0)
        tb3 = _bbox_of(t_h)
        return {"ok": True, "target": target, "kind": "table", "width_bl": round((tb3[2] - tb3[0]) / bl, 2)}

    if kind == "box":
        t_item.x0 = want_x0
        t_item.x1 = want_x1
        return {"ok": True, "target": target, "kind": "box", "width_bl": round(want_w / bl, 2)}

    raise ValueError(f"match_width supports divider, table, or box (got '{kind}').")


def draw_reaction_row(
    wb: Canvas,
    *,
    reactants: Sequence[Union[str, Dict[str, Any]]],
    products: Sequence[Union[str, Dict[str, Any]]] = (),
    arrow: Optional[Dict[str, Any]] = None,
    row_label: Optional[str] = None,
    row_label_name: Optional[str] = None,
    below: Optional[Union[str, Sequence[str]]] = None,
    align_left_to: Optional[str] = None,
    at_bl: Optional[Sequence[float]] = None,
    row_gap_bl: float = 2.0,
    mol_gap_bl: float = 1.4,
    notes_right: Optional[str] = None,
    notes_name: Optional[str] = None,
    notes_italic: bool = False,
    notes_color: str = "#334155",
    notes_size: Optional[float] = None,
    box: Optional[Dict[str, Any]] = None,
    home: Optional[Any] = None,
) -> Dict[str, Any]:
    """Draw a complete aligned reaction row (reactants -> auto-sized arrow -> products + captions + optional box + right notes)."""
    bl = max(1.0, float(wb.bond_length or 25.2))
    cap_sz = float(wb.caption_size or max(8.5, round(bl * 0.62, 1)))

    # Determine starting anchor (x_start, y_mid) from relative `below` or `at_bl` or clean bottom of canvas
    if below:
        ref_handles = _resolve_items(wb, below)
        rb = _union_bbox(ref_handles)
        if align_left_to:
            x_start = _bbox_of(wb.get(str(align_left_to)))[0]
        else:
            x_start = rb[0]
        y_top = rb[3] + float(row_gap_bl) * bl
        y_mid = y_top + 1.4 * bl
    elif at_bl is not None and len(at_bl) >= 2:
        x_start = float(at_bl[0]) * bl
        y_mid = float(at_bl[1]) * bl
    else:
        if wb._items:
            all_b = _union_bbox(wb._items)
            x_start = all_b[0]
            y_mid = all_b[3] + (float(row_gap_bl) + 1.4) * bl
        else:
            x_start = 2.0 * bl
            y_mid = 3.0 * bl

    created_names: List[str] = []
    core_reaction_names: List[str] = []

    def _norm_mol_spec(spec: Union[str, Dict[str, Any]], idx: int, prefix: str) -> Dict[str, Any]:
        if isinstance(spec, str):
            return {"query": spec, "name": f"{prefix}_{idx}"}
        d = dict(spec)
        if not d.get("name") and d.get("as"):
            d["name"] = d["as"]
        if not d.get("query"):
            d["query"] = d.get("smiles") or d.get("structure") or d.get("mol") or ""
        return d

    def _place_mol_spec(spec: Dict[str, Any], *, prev_handle: Optional[Any], gap_pt: float) -> Tuple[Any, List[str]]:
        local_created: List[str] = []
        kw: Dict[str, Any] = {
            "item_name": spec.get("name"),
            "orient": spec.get("orient"),
            "align_pose_to": spec.get("align_pose_to"),
            "rotate_deg": float(spec.get("rotate_deg", 0.0)),
            "flip_h": bool(spec.get("flip_h", False)),
            "flip_v": bool(spec.get("flip_v", False)),
            "explicit_me": bool(spec.get("explicit_me", False)),
            "abbreviate": spec.get("abbreviate"),
            "home": home,
        }
        if prev_handle is None:
            kw["at_bl"] = [x_start / bl, y_mid / bl]
        else:
            kw["right_of"] = prev_handle.name
            kw["gap_bl"] = gap_pt / bl
            kw["align_y"] = prev_handle.name
        res_p = place_named_structure(wb, str(spec["query"]), **kw)
        if not res_p.get("ok"):
            raise ValueError(f"Failed placing '{spec.get('query')}': {res_p.get('error')}")
        h = wb.get(res_p["placed_name"])
        # Align left edge cleanly when first molecule in row
        if prev_handle is None:
            hb = _bbox_of(h)
            _translate_handle(h, x_start - hb[0], y_mid - 0.5 * (hb[1] + hb[3]))
        local_created.append(h.name)

        # Optional per-molecule caption directly underneath
        cap = spec.get("caption")
        if cap:
            cap_h = wb.text(
                str(cap),
                below=h,
                align_cx=h,
                gap=0.45 * bl,
                size=float(spec.get("caption_size", cap_sz * 0.92)),
                bold=bool(spec.get("caption_bold", False)),
                color=str(spec.get("caption_color", "black")),
                name=spec.get("caption_name") or f"{h.name}_cap",
            )
            local_created.append(cap_h.name)
        return h, local_created

    prev_h: Optional[Any] = None
    last_reactant_h: Optional[Any] = None

    # Place reactants (with automatic '+' between multiple reactants)
    for idx, r_raw in enumerate(reactants):
        r_spec = _norm_mol_spec(r_raw, idx + 1, "r")
        if prev_h is not None:
            plus_h = wb.text(
                "+",
                right_of=prev_h,
                align_y=prev_h,
                gap=0.55 * bl,
                size=cap_sz * 1.15,
                name=f"plus_{prev_h.name}_{idx}",
            )
            created_names.append(plus_h.name)
            core_reaction_names.append(plus_h.name)
            prev_h = plus_h
        h, loc = _place_mol_spec(r_spec, prev_handle=prev_h, gap_pt=(0.55 * bl if idx > 0 else float(mol_gap_bl) * bl))
        created_names.extend(loc)
        core_reaction_names.extend(loc)
        prev_h = h
        last_reactant_h = h

    # Place reaction arrow & products with automatic condition-aware arrow length!
    if products or arrow:
        arr_spec = dict(arrow or {})
        above_txt = arr_spec.get("above")
        below_txt = arr_spec.get("below")
        arr_lbl_sz = float(arr_spec.get("label_size") or cap_sz * 0.9)
        lbl_w = max(_measure_label_width(above_txt, arr_lbl_sz), _measure_label_width(below_txt, arr_lbl_sz))
        min_len_pt = max(float(arr_spec.get("min_len_bl", 2.8)) * bl, lbl_w + 1.1 * bl)

        first_prod_h: Optional[Any] = None
        if products:
            p0_spec = _norm_mol_spec(products[0], 1, "p")
            # Place first product at exact distance accommodating arrow + condition text!
            arr_gap = float(arr_spec.get("gap_bl", 0.55)) * bl
            total_span = min_len_pt + 2.0 * arr_gap
            p0_h, loc = _place_mol_spec(p0_spec, prev_handle=prev_h, gap_pt=total_span)
            created_names.extend(loc)
            core_reaction_names.extend(loc)
            first_prod_h = p0_h

            if last_reactant_h is not None:
                arr_h = wb.arrow(
                    last_reactant_h,
                    first_prod_h,
                    above=above_txt,
                    below=below_txt,
                    style=str(arr_spec.get("style", "solid")),
                    color=str(arr_spec.get("color", "black")),
                    gap=arr_gap,
                    label_size=arr_lbl_sz,
                    name=arr_spec.get("name"),
                )
                created_names.append(arr_h.name)
                core_reaction_names.append(arr_h.name)

            prev_h = first_prod_h
            for idx, p_raw in enumerate(products[1:], start=2):
                p_spec = _norm_mol_spec(p_raw, idx, "p")
                plus_h = wb.text(
                    "+",
                    right_of=prev_h,
                    align_y=prev_h,
                    gap=0.55 * bl,
                    size=cap_sz * 1.15,
                    name=f"plus_{prev_h.name}_{idx}",
                )
                created_names.append(plus_h.name)
                core_reaction_names.append(plus_h.name)
                ph, loc = _place_mol_spec(p_spec, prev_handle=plus_h, gap_pt=0.55 * bl)
                created_names.extend(loc)
                core_reaction_names.extend(loc)
                prev_h = ph
        elif last_reactant_h is not None:
            lb = _bbox_of(last_reactant_h)
            arr_gap = float(arr_spec.get("gap_bl", 0.55)) * bl
            ay = 0.5 * (lb[1] + lb[3])
            arr_h = wb.arrow(
                (lb[2] + arr_gap, ay),
                (lb[2] + arr_gap + min_len_pt, ay),
                above=above_txt,
                below=below_txt,
                style=str(arr_spec.get("style", "solid")),
                color=str(arr_spec.get("color", "black")),
                gap=0.0,
                label_size=arr_lbl_sz,
                name=arr_spec.get("name"),
            )
            created_names.append(arr_h.name)
            core_reaction_names.append(arr_h.name)
            prev_h = arr_h

    # Optional left row label (e.g. "a)", "b)") aligned cleanly to top-left of row
    if row_label and core_reaction_names:
        first_core_h = wb.get(core_reaction_names[0])
        rl_h = wb.text(
            str(row_label),
            left_of=first_core_h,
            align_y=first_core_h,
            gap=0.85 * bl,
            size=cap_sz * 1.05,
            bold=True,
            name=row_label_name or f"label_{core_reaction_names[0]}",
        )
        created_names.append(rl_h.name)

    # Optional wrapping box around core reaction (placed BEFORE notes_right so notes_right NEVER collides with box!)
    right_anchor_names = list(core_reaction_names)
    box_name_out: Optional[str] = None
    if box and core_reaction_names:
        box_res = wrap_box(
            wb,
            core_reaction_names,
            name=box.get("name"),
            label=box.get("label") or box.get("title"),
            style=str(box.get("style", "broken_frame" if (box.get("label") or box.get("title")) else "dashed")),
            border=str(box.get("border", "#0F766E")),
            fill=box.get("fill"),
            fill_opacity=float(box.get("fill_opacity", 0.06)),
            dashed=box.get("dashed"),
            pad_bl=float(box.get("pad_bl", 0.55)),
            label_color=box.get("label_color"),
            label_size=box.get("label_size"),
        )
        box_name_out = box_res["box_name"]
        created_names.append(box_name_out)
        right_anchor_names.append(box_name_out)

    # If placed `below` another block, ensure the ENTIRE row (including box top padding & arrow above-labels!) clears `below` cleanly!
    if below and created_names:
        ref_b = _union_bbox(_resolve_items(wb, below))
        row_handles = _resolve_items(wb, created_names)
        row_b = _union_bbox(row_handles)
        need_top = ref_b[3] + float(row_gap_bl) * bl
        if row_b[1] < need_top:
            shift_y = need_top - row_b[1]
            for rh in row_handles:
                _translate_handle(rh, 0.0, shift_y)

    # Optional right-hand notes anchored cleanly OUTSIDE the row/box right edge!
    if notes_right and right_anchor_names:
        rb_all = _union_bbox(_resolve_items(wb, right_anchor_names))
        nx = rb_all[2] + 1.0 * bl
        ny = 0.5 * (rb_all[1] + rb_all[3])
        nh = wb.text(
            str(notes_right),
            at=(nx, ny),
            just="Left",
            size=float(notes_size or cap_sz * 0.9),
            italic=bool(notes_italic),
            color=str(notes_color),
            name=notes_name or f"notes_{core_reaction_names[0]}",
        )
        created_names.append(nh.name)

    return {
        "ok": True,
        "created": created_names,
        "box_name": box_name_out,
    }


def set_demo_step(
    wb: Canvas,
    *,
    step: Optional[int] = None,
    targets: Optional[Union[str, Sequence[str]]] = None,
    title: Optional[str] = None,
    explanation: Optional[str] = None,
    steps: Optional[Sequence[Dict[str, Any]]] = None,
    active_step: Optional[int] = None,
    focus: bool = False,
    clear: bool = False,
) -> Dict[str, Any]:
    """Tag canvas items with sequential reveal steps (1..N) and per-step mechanism explanations for live playback."""
    if not isinstance(getattr(wb, "metadata", None), dict):
        wb.metadata = {}

    if clear:
        for it in getattr(wb, "_items", []) or []:
            it.frame_step = None
        wb.metadata.pop("demo_story", None)
        return {"ok": True, "cleared": True, "demo_story": {"steps": [], "active_step": 0}}

    story = wb.metadata.get("demo_story")
    if not isinstance(story, dict):
        story = {"steps": [], "active_step": 0}
    step_map: Dict[int, Dict[str, Any]] = {}
    for entry in story.get("steps") or []:
        if isinstance(entry, dict) and entry.get("step") is not None:
            s_no = int(entry["step"])
            if s_no > 0:
                step_map[s_no] = {
                    "step": s_no,
                    "title": str(entry.get("title") or f"第 {s_no} 步"),
                    "explanation": str(entry.get("explanation") or ""),
                }

    def _apply_one(st_no: int, t_raw: Any, ttl: Optional[str], exp: Optional[str]) -> List[str]:
        tagged: List[str] = []
        val = int(st_no) if int(st_no) > 0 else None
        if t_raw:
            t_list = [t_raw] if isinstance(t_raw, str) else [str(x) for x in t_raw if str(x).strip()]
            for nm in t_list:
                h = wb.get(nm)
                inner = getattr(h, "_item", h)
                inner.frame_step = val
                tagged.append(h.name)
        if val is not None and val > 0:
            prev = step_map.get(val, {"step": val, "title": f"第 {val} 步", "explanation": ""})
            if ttl is not None and str(ttl).strip():
                prev["title"] = str(ttl).strip()
            if exp is not None:
                prev["explanation"] = str(exp).strip()
            step_map[val] = prev
        return tagged

    tagged_all: List[str] = []
    last_step_set: Optional[int] = None
    if steps and isinstance(steps, (list, tuple)):
        for sd in steps:
            if not isinstance(sd, dict):
                continue
            s_no = int(sd.get("step", 0))
            tagged_all.extend(
                _apply_one(
                    s_no,
                    sd.get("targets") or sd.get("target"),
                    sd.get("title"),
                    sd.get("explanation") if sd.get("explanation") is not None else sd.get("note"),
                )
            )
            if s_no > 0:
                last_step_set = s_no
    elif step is not None:
        s_no = int(step)
        tagged_all.extend(_apply_one(s_no, targets, title, explanation))
        if s_no > 0:
            last_step_set = s_no

    # Sync max step across all tagged items so empty metadata steps still know total count
    for it in getattr(wb, "_items", []) or []:
        fs = getattr(it, "frame_step", None)
        if fs and int(fs) > 0 and int(fs) not in step_map:
            step_map[int(fs)] = {"step": int(fs), "title": f"第 {int(fs)} 步", "explanation": ""}

    ordered_steps = [step_map[k] for k in sorted(step_map.keys())]
    if active_step is not None:
        cur_active = max(0, int(active_step))
    elif focus and last_step_set is not None:
        cur_active = int(last_step_set)
    else:
        cur_active = int(story.get("active_step") or 0)

    new_story = {"steps": ordered_steps, "active_step": cur_active}
    wb.metadata["demo_story"] = new_story
    return {
        "ok": True,
        "tagged": list(dict.fromkeys(tagged_all)),
        "step_count": len(ordered_steps),
        "active_step": cur_active,
        "demo_story": new_story,
    }
