"""ChemSmith Pro v0.8.2: 14 Journal Official Style Sheets & Automatic Compound Renumbering.

Pure dual-use engine core (zero harness glue):
1. `JOURNAL_STYLESHEETS` + `list_stylesheets` + `apply_stylesheet`:
   14 publication & presentation stylesheets (ACS 1996, JACS, Org. Lett./JOC, RSC, Angewandte,
   Nature Chemistry, Science, Cell/Chem, Tetrahedron, GB A4 Thesis, 16:9 Slide, A0 Poster,
   ACS Compact SI, Monochrome SI) with exact proportional geometry rescaling across molecules,
   arrows, curved arcs, boxes, brackets, and text.
2. `renumber_compounds`:
   Scans all molecules in natural reading order (top-to-bottom bands, left-to-right), updates or
   creates bold compound numbers (`1, 2, 3...` or `3a, 3b, 3c...`) cleanly without losing yields
   or notes, and optionally updates matching references in canvas captions.
"""

from __future__ import annotations

import copy
from dataclasses import replace as dc_replace
import re
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from .physics_layout import sync_attached_arrows
from .workbench.canvas import Canvas, _ArrowItem, _BoxItem, _BracketItem, _CurvedArrowItem, _DividerItem, _MolItem, _TextItem
from .workbench.mol import _DEFAULT_BL
from .workbench.rich import RichSpan

__all__ = [
    "JOURNAL_STYLESHEETS",
    "list_stylesheets",
    "apply_stylesheet",
    "renumber_compounds",
]


JOURNAL_STYLESHEETS: Dict[str, Dict[str, Any]] = {
    "acs_1996": {
        "name": "ACS Document 1996（经典美国化学会投稿）",
        "bond_length": 14.4,
        "line_width": 0.60,
        "bold_width": 2.00,
        "bond_spacing": 18.0,
        "hash_spacing": 2.50,
        "label_size": 10.0,
        "caption_size": 10.0,
        "frame_width_pt": 240.0,
        "monochrome": False,
    },
    "acs_jacs": {
        "name": "JACS / ACS Modern（现代期刊高清）",
        "bond_length": 18.0,
        "line_width": 0.85,
        "bold_width": 2.40,
        "bond_spacing": 18.0,
        "hash_spacing": 2.70,
        "label_size": 10.5,
        "caption_size": 10.0,
        "frame_width_pt": 250.0,
        "monochrome": False,
    },
    "org_lett_joc": {
        "name": "Org. Lett. / JOC（有机快报单栏）",
        "bond_length": 15.6,
        "line_width": 0.70,
        "bold_width": 2.15,
        "bond_spacing": 18.0,
        "hash_spacing": 2.55,
        "label_size": 10.0,
        "caption_size": 9.5,
        "frame_width_pt": 240.0,
        "monochrome": False,
    },
    "rsc": {
        "name": "RSC / Chem. Sci. / Chem. Commun.",
        "bond_length": 17.0,
        "line_width": 0.75,
        "bold_width": 2.25,
        "bond_spacing": 18.0,
        "hash_spacing": 2.60,
        "label_size": 10.0,
        "caption_size": 10.0,
        "frame_width_pt": 245.0,
        "monochrome": False,
    },
    "angew": {
        "name": "Wiley / Angewandte Chemie（德国应化）",
        "bond_length": 17.5,
        "line_width": 0.80,
        "bold_width": 2.35,
        "bond_spacing": 18.0,
        "hash_spacing": 2.65,
        "label_size": 10.0,
        "caption_size": 10.0,
        "frame_width_pt": 248.0,
        "monochrome": False,
    },
    "nature": {
        "name": "Nature Chemistry / Nature Synthesis",
        "bond_length": 18.0,
        "line_width": 0.82,
        "bold_width": 2.30,
        "bond_spacing": 18.0,
        "hash_spacing": 2.65,
        "label_size": 9.5,
        "caption_size": 9.0,
        "frame_width_pt": 252.0,
        "monochrome": False,
    },
    "nature_mech": {
        "name": "Nature / Nat. Commun. Mechanism（细线紧凑机理图）",
        "bond_length": 17.2,
        "line_width": 1.02,
        "bold_width": 2.25,
        "bond_spacing": 18.0,
        "hash_spacing": 2.60,
        "label_size": 11.5,
        "caption_size": 11.0,
        "frame_width_pt": 360.0,
        "monochrome": False,
    },
    "science": {
        "name": "Science（极简紧凑单栏）",
        "bond_length": 16.5,
        "line_width": 0.75,
        "bold_width": 2.15,
        "bond_spacing": 17.5,
        "hash_spacing": 2.55,
        "label_size": 9.5,
        "caption_size": 9.0,
        "frame_width_pt": 240.0,
        "monochrome": False,
    },
    "cell_chem": {
        "name": "Cell / Chem（现代无衬线宽栏）",
        "bond_length": 18.5,
        "line_width": 0.90,
        "bold_width": 2.45,
        "bond_spacing": 18.0,
        "hash_spacing": 2.70,
        "label_size": 10.5,
        "caption_size": 10.0,
        "frame_width_pt": 260.0,
        "monochrome": False,
    },
    "elsevier_tet": {
        "name": "Elsevier / Tetrahedron / J. Med. Chem.",
        "bond_length": 16.0,
        "line_width": 0.72,
        "bold_width": 2.10,
        "bond_spacing": 18.0,
        "hash_spacing": 2.55,
        "label_size": 10.0,
        "caption_size": 9.5,
        "frame_width_pt": 242.0,
        "monochrome": False,
    },
    "thesis_a4": {
        "name": "中文博硕士学位论文（A4 版心 15.0 cm）",
        "bond_length": 25.2,
        "line_width": 1.40,
        "bold_width": 3.40,
        "bond_spacing": 18.0,
        "hash_spacing": 3.00,
        "label_size": 13.5,
        "caption_size": 11.5,
        "frame_width_pt": 425.2,
        "monochrome": False,
    },
    "slide_16_9": {
        "name": "16:9 组会 / 答辩汇报 PPT（清晰大字）",
        "bond_length": 28.0,
        "line_width": 1.65,
        "bold_width": 3.85,
        "bond_spacing": 18.0,
        "hash_spacing": 3.20,
        "label_size": 15.0,
        "caption_size": 15.0,
        "frame_width_pt": 720.0,
        "monochrome": False,
    },
    "poster_a0": {
        "name": "学术会议海报（A0 远视粗线大字）",
        "bond_length": 34.0,
        "line_width": 2.20,
        "bold_width": 4.80,
        "bond_spacing": 18.0,
        "hash_spacing": 3.60,
        "label_size": 18.0,
        "caption_size": 16.5,
        "frame_width_pt": 840.0,
        "monochrome": False,
    },
    "acs_compact": {
        "name": "高密度 SI / 综述小图（Compact）",
        "bond_length": 13.5,
        "line_width": 0.58,
        "bold_width": 1.85,
        "bond_spacing": 17.5,
        "hash_spacing": 2.40,
        "label_size": 9.0,
        "caption_size": 8.5,
        "frame_width_pt": 230.0,
        "monochrome": False,
    },
    "monochrome_si": {
        "name": "纯黑白支持信息 SI（全黑单色）",
        "bond_length": 15.0,
        "line_width": 0.65,
        "bold_width": 2.05,
        "bond_spacing": 18.0,
        "hash_spacing": 2.50,
        "label_size": 10.0,
        "caption_size": 9.5,
        "frame_width_pt": 240.0,
        "monochrome": True,
    },
    "acs_toc": {
        "name": "顶刊 TOC / Graphic Abstract（紧实粗线清晰大字）",
        "bond_length": 22.0,
        "line_width": 1.55,
        "bold_width": 3.50,
        "bond_spacing": 18.0,
        "hash_spacing": 3.85,
        "label_size": 14.0,
        "caption_size": 12.5,
        "frame_width_pt": 480.0,
        "monochrome": False,
    },
}

_STYLESHEET_ALIASES: Dict[str, str] = {
    "toc": "acs_toc",
    "angew_toc": "acs_toc",
    "nature_toc": "acs_toc",
    "jacs_toc": "acs_toc",
    "graphic_abstract": "acs_toc",
}


def list_stylesheets() -> List[Dict[str, Any]]:
    return [{"id": k, **v} for k, v in JOURNAL_STYLESHEETS.items()]


def _scale_pt(val: float, origin: float, ratio: float) -> float:
    return round(origin + (float(val) - origin) * ratio, 2)


def apply_stylesheet(
    wb: Canvas,
    style_id: str,
    *,
    rescale_geometry: bool = True,
    monochrome: Optional[bool] = None,
) -> Dict[str, Any]:
    """Apply any of the 14 official journal/presentation stylesheets to the entire Canvas with exact proportional scaling."""
    key = str(style_id or "").strip().lower().replace("-", "_").replace(" ", "_")
    key = _STYLESHEET_ALIASES.get(key, key)
    if key not in JOURNAL_STYLESHEETS:
        raise KeyError(f"Unknown stylesheet '{style_id}'. Available: {', '.join(JOURNAL_STYLESHEETS.keys())}")
    spec = JOURNAL_STYLESHEETS[key]

    old_bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    new_bl = float(spec["bond_length"])
    ratio = (new_bl / old_bl) if rescale_geometry else 1.0
    do_mono = bool(spec.get("monochrome", False)) if monochrome is None else bool(monochrome)

    # Anchor proportional scaling around canvas content top-left so coordinates stay neat & positive
    bbs = [it.bbox() for it in wb._items]
    ox = min((b[0] for b in bbs), default=0.0)
    oy = min((b[1] for b in bbs), default=0.0)

    new_lsz = float(spec["label_size"])
    new_csz = float(spec["caption_size"])
    new_lw = float(spec["line_width"])
    new_bw = float(spec["bold_width"])

    for it in wb._items:
        if it.kind == "mol":
            mol = it.mol
            mol.bond_length = new_bl
            mol.label_size = new_lsz
            mol.line_width = new_lw
            mol.bold_width = new_bw
            for nd in mol._nodes.values():
                if rescale_geometry:
                    nd["x"] = _scale_pt(nd["x"], ox, ratio)
                    nd["y"] = _scale_pt(nd["y"], oy, ratio)
                nd["label_size"] = new_lsz
                if do_mono:
                    nd["color"] = "#000000"
                if nd.get("label_spans"):
                    nd["label_spans"] = [
                        dc_replace(sp, size=new_lsz, color="#000000" if do_mono else sp.color)
                        if isinstance(sp, RichSpan)
                        else sp
                        for sp in nd["label_spans"]
                    ]
            for b in mol._bonds:
                if do_mono:
                    b["color"] = "#000000"
                    b.pop("end_color", None)
            if rescale_geometry:
                for dec in getattr(mol, "_decorations", ()):
                    if not isinstance(dec, dict):
                        continue
                    for kx, ky in (("x", "y"), ("cx", "cy"), ("x0", "y0"), ("x1", "y1"), ("p1", None), ("p2", None)):
                        if ky is None:
                            pv = dec.get(kx)
                            if isinstance(pv, (list, tuple)) and len(pv) == 2:
                                dec[kx] = (_scale_pt(pv[0], ox, ratio), _scale_pt(pv[1], oy, ratio))
                        elif kx in dec and ky in dec and dec[kx] is not None and dec[ky] is not None:
                            dec[kx] = _scale_pt(dec[kx], ox, ratio)
                            dec[ky] = _scale_pt(dec[ky], oy, ratio)
                    for kr in ("r", "rx", "ry", "radius", "width", "height"):
                        if dec.get(kr) is not None:
                            dec[kr] = round(float(dec[kr]) * ratio, 2)
                    if dec.get("size") is not None:
                        dec["size"] = round(max(6.0, float(dec["size"]) * ratio), 1)
                    if dec.get("points") and isinstance(dec["points"], list):
                        dec["points"] = [(_scale_pt(p[0], ox, ratio), _scale_pt(p[1], oy, ratio)) for p in dec["points"]]
                    if do_mono and dec.get("color"):
                        dec["color"] = "#000000"
        elif it.kind == "arrow":
            arr: _ArrowItem = it  # type: ignore[assignment]
            arr.line_width = max(0.75, new_lw * 1.1)
            arr.label_size = new_csz
            if do_mono:
                arr.color = "#000000"
            for sh in arr.shafts:
                if rescale_geometry:
                    sh["tail"] = (_scale_pt(sh["tail"][0], ox, ratio), _scale_pt(sh["tail"][1], oy, ratio))
                    sh["head"] = (_scale_pt(sh["head"][0], ox, ratio), _scale_pt(sh["head"][1], oy, ratio))
                sh["line_width"] = max(0.75, new_lw * 1.1)
                if do_mono:
                    sh["color"] = "#000000"
            for lb in arr.labels:
                if rescale_geometry:
                    lb.x = _scale_pt(lb.x, ox, ratio)
                    lb.y = _scale_pt(lb.y, oy, ratio)
                lb.size = new_csz
                if getattr(lb, "spans", None):
                    lb.spans = [
                        dc_replace(sp, size=new_csz, color="#000000" if do_mono else sp.color)
                        if isinstance(sp, RichSpan)
                        else sp
                        for sp in lb.spans
                    ]
        elif it.kind == "curved_arrow":
            ca: _CurvedArrowItem = it  # type: ignore[assignment]
            ca.line_width = max(0.7, new_lw * 1.05)
            if do_mono:
                ca.color = "#000000"
            if rescale_geometry:
                ca.tail = (_scale_pt(ca.tail[0], ox, ratio), _scale_pt(ca.tail[1], oy, ratio))
                ca.head = (_scale_pt(ca.head[0], ox, ratio), _scale_pt(ca.head[1], oy, ratio))
                ca.center = (_scale_pt(ca.center[0], ox, ratio), _scale_pt(ca.center[1], oy, ratio))
                ca.radius = round(float(ca.radius) * ratio, 2)
        elif it.kind == "spline_arrow":
            it.line_width = max(0.7, new_lw * 1.05)  # type: ignore[attr-defined]
            if do_mono:
                it.color = "#000000"  # type: ignore[attr-defined]
            if rescale_geometry:
                it.segments = [  # type: ignore[attr-defined]
                    tuple((_scale_pt(px, ox, ratio), _scale_pt(py, oy, ratio)) for px, py in seg)
                    for seg in it.segments  # type: ignore[attr-defined]
                ]
                it._rebuild_arc_table()  # type: ignore[attr-defined]
        elif it.kind == "text":
            ti: _TextItem = it  # type: ignore[assignment]
            if rescale_geometry:
                ti.x = _scale_pt(ti.x, ox, ratio)
                ti.y = _scale_pt(ti.y, oy, ratio)
            # Keep relative hierarchy (titles stay slightly larger than captions)
            rel_scale = max(0.75, min(1.5, float(ti.size or new_csz) / max(float(wb.caption_size or 11.0), 1.0)))
            eff_sz = round(new_csz * rel_scale, 1)
            ti.size = eff_sz
            ti.spans = [
                dc_replace(sp, size=eff_sz, color="#000000" if do_mono else sp.color)
                if isinstance(sp, RichSpan)
                else sp
                for sp in ti.spans
            ]
        elif it.kind == "box":
            bx: _BoxItem = it  # type: ignore[assignment]
            if rescale_geometry:
                bx.x0 = _scale_pt(bx.x0, ox, ratio)
                bx.y0 = _scale_pt(bx.y0, oy, ratio)
                bx.x1 = _scale_pt(bx.x1, ox, ratio)
                bx.y1 = _scale_pt(bx.y1, oy, ratio)
            bx.line_width = max(0.7, new_lw)
            if do_mono and bx.border:
                bx.border = "#000000"
        elif it.kind == "bracket":
            br: _BracketItem = it  # type: ignore[assignment]
            if rescale_geometry:
                br.x0 = _scale_pt(br.x0, ox, ratio)
                br.y0 = _scale_pt(br.y0, oy, ratio)
                br.x1 = _scale_pt(br.x1, ox, ratio)
                br.y1 = _scale_pt(br.y1, oy, ratio)
            br.line_width = max(0.7, new_lw * 1.05)
            br.charge_size = new_csz
            if do_mono:
                br.color = "#000000"
        elif it.kind == "divider":
            dv: _DividerItem = it  # type: ignore[assignment]
            if rescale_geometry:
                dv.x0 = _scale_pt(dv.x0, ox, ratio)
                dv.y0 = _scale_pt(dv.y0, oy, ratio)
                dv.x1 = _scale_pt(dv.x1, ox, ratio)
                dv.y1 = _scale_pt(dv.y1, oy, ratio)
            dv.line_width = max(0.7, new_lw)
            if do_mono:
                dv.color = "#000000"
        elif it.kind == "vector":
            if rescale_geometry:
                for ln_v in getattr(it, "lines", ()):
                    ln_v["x0"] = _scale_pt(ln_v["x0"], ox, ratio)
                    ln_v["y0"] = _scale_pt(ln_v["y0"], oy, ratio)
                    ln_v["x1"] = _scale_pt(ln_v["x1"], ox, ratio)
                    ln_v["y1"] = _scale_pt(ln_v["y1"], oy, ratio)
                    if ln_v.get("line_width") is not None:
                        ln_v["line_width"] = round(max(0.5, float(ln_v["line_width"]) * ratio), 2)
                for rc_v in getattr(it, "rects", ()):
                    rc_v["x0"] = _scale_pt(rc_v["x0"], ox, ratio)
                    rc_v["y0"] = _scale_pt(rc_v["y0"], oy, ratio)
                    rc_v["x1"] = _scale_pt(rc_v["x1"], ox, ratio)
                    rc_v["y1"] = _scale_pt(rc_v["y1"], oy, ratio)
                    if rc_v.get("line_width") is not None:
                        rc_v["line_width"] = round(max(0.5, float(rc_v["line_width"]) * ratio), 2)
                for ov_v in getattr(it, "ovals", ()):
                    ov_v["cx"] = _scale_pt(ov_v["cx"], ox, ratio)
                    ov_v["cy"] = _scale_pt(ov_v["cy"], oy, ratio)
                    ov_v["rx"] = round(float(ov_v["rx"]) * ratio, 2)
                    ov_v["ry"] = round(float(ov_v["ry"]) * ratio, 2)
                    if ov_v.get("line_width") is not None:
                        ov_v["line_width"] = round(max(0.5, float(ov_v["line_width"]) * ratio), 2)
                for pg_v in getattr(it, "polygons", ()):
                    pg_v["points"] = [(_scale_pt(p[0], ox, ratio), _scale_pt(p[1], oy, ratio)) for p in pg_v.get("points", ())]
                    if pg_v.get("line_width") is not None and float(pg_v["line_width"]) > 0:
                        pg_v["line_width"] = round(max(0.5, float(pg_v["line_width"]) * ratio), 2)
                for cv_v in getattr(it, "curves", ()):
                    cv_v["points"] = [(_scale_pt(p[0], ox, ratio), _scale_pt(p[1], oy, ratio)) for p in cv_v.get("points", ())]
                    if cv_v.get("line_width") is not None:
                        cv_v["line_width"] = round(max(0.5, float(cv_v["line_width"]) * ratio), 2)
                for ar_v in getattr(it, "arrows", ()):
                    for k_a in ("tail", "head"):
                        if k_a in ar_v and isinstance(ar_v[k_a], (list, tuple)) and len(ar_v[k_a]) == 2:
                            ar_v[k_a] = (_scale_pt(ar_v[k_a][0], ox, ratio), _scale_pt(ar_v[k_a][1], oy, ratio))
                    if ar_v.get("line_width") is not None:
                        ar_v["line_width"] = round(max(0.5, float(ar_v["line_width"]) * ratio), 2)
                for tx_v in getattr(it, "texts", ()):
                    tx_v["x"] = _scale_pt(tx_v["x"], ox, ratio)
                    tx_v["y"] = _scale_pt(tx_v["y"], oy, ratio)
                    if tx_v.get("size") is not None:
                        tx_v["size"] = round(max(6.0, float(tx_v["size"]) * ratio), 1)
                    if tx_v.get("spans"):
                        tx_v["spans"] = [
                            dc_replace(sp, size=round(max(6.0, float(sp.size or tx_v.get("size") or new_csz) * ratio), 1), color="#000000" if do_mono else sp.color)
                            if isinstance(sp, RichSpan)
                            else sp
                            for sp in tx_v["spans"]
                        ]

    wb.bond_length = new_bl
    wb.line_width = new_lw
    wb.bold_width = new_bw
    wb.bond_spacing = float(spec["bond_spacing"])
    wb.hash_spacing = float(spec["hash_spacing"])
    wb.label_size = new_lsz
    wb.caption_size = new_csz
    if hasattr(wb, "metrics") and wb.metrics is not None:
        try:
            wb.metrics = dc_replace(
                wb.metrics,
                bond_length=new_bl,
                line_width=new_lw,
                bold_width=new_bw,
                bond_spacing=float(spec["bond_spacing"]),
                hash_spacing=float(spec["hash_spacing"]),
                label_size=new_lsz,
                caption_size=new_csz,
            )
        except Exception:
            pass
    wb.metadata["stylesheet"] = key
    sync_attached_arrows(wb)

    return {
        "ok": True,
        "stylesheet": key,
        "name": spec["name"],
        "old_bond_length_pt": old_bl,
        "new_bond_length_pt": new_bl,
        "scale_ratio": round(ratio, 4),
        "monochrome": do_mono,
    }


# ---------------------------------------------------------------------------
# Automatic Compound Renumbering (`renumber_compounds`)
# ---------------------------------------------------------------------------

_CMPD_LEAD_RE = re.compile(r"^(\s*)(\d+[a-z']{0,2})(\b.*)$", re.DOTALL)


def renumber_compounds(
    wb: Canvas,
    *,
    start: int = 1,
    series_prefix: str = "",
    style: str = "numeric",
    create_missing: bool = False,
    update_text_refs: bool = True,
) -> Dict[str, Any]:
    """Renumber all molecules on the canvas sequentially in reading order (`1, 2, 3...` or `3a, 3b, 3c...`)."""
    bl = max(float(wb.bond_length or _DEFAULT_BL), 1.0)
    mols = [it for it in wb._items if it.kind == "mol"]
    if not mols:
        return {"ok": True, "count": 0, "mapping": {}, "entries": []}

    # Reading order: band by vertical center (~2.6 BL bands), then left-to-right
    mols_sorted = sorted(
        mols,
        key=lambda m: (
            round(0.5 * (m.bbox()[1] + m.bbox()[3]) / (bl * 2.6)),
            round(m.bbox()[0], 1),
        ),
    )
    texts = [it for it in wb._items if it.kind == "text"]

    # Match each molecule to its closest caption label directly below it
    matched_texts: Set[str] = set()
    entries: List[Dict[str, Any]] = []
    rename_map: Dict[str, str] = {}

    for idx, m_it in enumerate(mols_sorted):
        if str(style or "numeric").strip().lower() == "lettered":
            letter = chr(ord("a") + (idx % 26))
            new_num = f"{series_prefix or start}{letter}"
        else:
            new_num = f"{series_prefix}{int(start) + idx}"

        mx0, my0, mx1, my1 = m_it.bbox()
        mcx = 0.5 * (mx0 + mx1)
        mw = max(mx1 - mx0, bl * 2.0)

        best_txt: Optional[_TextItem] = None
        best_dist = 1e9
        for t_it in texts:
            if t_it.name in matched_texts:
                continue
            tx0, ty0, tx1, ty1 = t_it.bbox()
            tcx = 0.5 * (tx0 + tx1)
            # Must sit underneath the molecule within ~2.4 BL and horizontally aligned
            if ty0 >= my1 - bl * 0.35 and ty0 <= my1 + bl * 2.5 and abs(tcx - mcx) <= max(mw * 0.65, bl * 2.2):
                d = abs(tcx - mcx) + (ty0 - my1) * 1.2
                if d < best_dist:
                    best_dist = d
                    best_txt = t_it

        old_num: Optional[str] = None
        if best_txt is not None and best_txt.spans:
            matched_texts.add(best_txt.name)
            first_sp = best_txt.spans[0]
            m_lead = _CMPD_LEAD_RE.match(first_sp.text or "")
            if m_lead:
                old_num = m_lead.group(2)
                best_txt.spans[0] = dc_replace(
                    first_sp,
                    text=f"{m_lead.group(1)}{new_num}{m_lead.group(3)}",
                    bold=True,
                )
                if old_num != new_num:
                    rename_map[old_num] = new_num
            else:
                # Prepend bold compound number cleanly while keeping yield/note intact
                best_txt.spans.insert(
                    0,
                    RichSpan(
                        text=f"{new_num} ",
                        color=first_sp.color,
                        bold=True,
                        italic=False,
                        script="normal",
                        size=first_sp.size,
                    ),
                )
            entries.append({"mol": m_it.name, "caption": best_txt.name, "old": old_num, "new": new_num, "created": False})
        elif create_missing:
            cname = f"{m_it.name}_num"
            wb.text(
                f"**{new_num}**",
                at=(mcx, my1 + bl * 0.55),
                name=cname,
                size=float(wb.caption_size or 10.5),
                just="Center",
                color="#000000",
            )
            matched_texts.add(cname)
            entries.append({"mol": m_it.name, "caption": cname, "old": None, "new": new_num, "created": True})
        else:
            entries.append({"mol": m_it.name, "caption": None, "old": None, "new": new_num, "created": False})

    # Optional: update cross-references like "compound 2" or "-> 2" in remaining non-matched texts safely (two-pass placeholder)
    refs_updated = 0
    if update_text_refs and rename_map:
        placeholders = {old_k: f"__CMPD_REF_{i}__" for i, old_k in enumerate(rename_map)}
        for t_it in texts:
            if t_it.name in matched_texts:
                continue
            new_spans = []
            for sp in t_it.spans:
                txt = sp.text or ""
                changed = False
                for old_k, ph in placeholders.items():
                    pat = re.compile(
                        rf"(\b(?:compound|cmpd|intermediate|substrate|product|from|to)\s+|(?:化合物|底物|产物)\s*){re.escape(old_k)}\b",
                        re.IGNORECASE,
                    )
                    if pat.search(txt):
                        txt = pat.sub(rf"\g<1>{ph}", txt)
                        changed = True
                if changed:
                    for old_k, ph in placeholders.items():
                        txt = txt.replace(ph, rename_map[old_k])
                    new_spans.append(dc_replace(sp, text=txt))
                    refs_updated += 1
                else:
                    new_spans.append(sp)
            t_it.spans = new_spans

    return {
        "ok": True,
        "count": len(entries),
        "mapping": rename_map,
        "refs_updated": refs_updated,
        "entries": entries,
    }
