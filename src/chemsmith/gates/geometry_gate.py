"""Gate 2: Independent mechanical geometry, collision, and CDXML hygiene checker."""

from __future__ import annotations

import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

from ..canvas.vector_doc import _compute_double_side_hint, _heteroatom_h_on_left
from ..core.label_truth import resolve_chem_label, split_formula_segments
from ..core.rich_text import estimate_spans_bbox
from ..scaffolds.pyranose_chair import chair_exo_lobes
from ..scaffolds.templates import (
    CHAIR_1C4_REL,
    CHAIR_1C4_YFLIP_REL,
    CHAIR_4C1_REL,
    CHAIR_4C1_YFLIP_REL,
    HALF_CHAIR_4H5_REL,
    HALF_CHAIR_4H5_YFLIP_REL,
    HALF_CHAIR_5H4_REL,
    HALF_CHAIR_5H4_YFLIP_REL,
    OXO_HALF_CHAIR_3H4_REL,
    OXO_HALF_CHAIR_4H3_REL,
    PYRANOSE_OXO_3H4_SIDEON_REL,
    PYRANOSE_OXO_4E_ENVELOPE_REL,
    PYRANOSE_OXO_4H3_SIDEON_REL,
    PYRANOSE_OXO_B25_BOAT_REL,
    PYRANOSE_OXO_CHAIR_1C4_REL,
    PYRANOSE_OXO_CHAIR_1C4_YFLIP_REL,
    PYRANOSE_OXO_CHAIR_4C1_REL,
    PYRANOSE_OXO_CHAIR_4C1_YFLIP_REL,
)
from .identity_gate import _collect_fragments, _find_simple_cycles, _parse_xy

_NON_METAL_ELEMENTS = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}

_UNAMBIGUOUS_RIGHT_FACING_LABELS: Set[str] = {
    "CF3", "CCl3", "CBr3", "CI3", "CHF2", "CF2H", "CH2F",
    "CH2CF3", "CH2Cl", "CH2Br", "CH2I", "CH2OH", "CH2OBn", "CH2OAc", "CH2OBz", "CH2OMe",
    "NO2", "CO2H", "COOH", "CO2Me", "CO2Et", "CO2Bn", "CO2tBu", "CHO", "CONH2",
    "AuPPh3", "AuCl", "AuBr", "AuNTf2", "AuOTf", "PPh3", "P(O)(OEt)2",
    "SiMe3", "SiEt3", "SiPh3", "SnBu3", "B(OH)2", "BF3K",
    "OH", "OMe", "OEt", "OPr", "OiPr", "OtBu", "OBn", "OAc", "OBz", "OPiv", "OLev",
    "OTf", "OTs", "OMs", "ONs", "OTMS", "OTES", "OTBS", "OTBDPS", "OTIPS",
    "OPMB", "OMOM", "OAllyl", "OAll", "OABz", "OPh", "OCF3", "OCCl3", "OPG", "OPg", "OR", "OR'",
    "SH", "SMe", "SEt", "SPh", "STol", "SBn", "SCF3", "SF5", "SO2Ph", "SO2Me", "SO2Tol", "SO2R", "SR",
    "NH2", "NMe2", "NEt2", "NHAc", "NHBoc", "NHCbz", "NHFmoc", "NHTs", "NHNs", "NHMs",
    "NHTroc", "NHBz", "NHTFA", "NPhth", "NHPG", "CO2R", "CH3",
}


def _is_metal_el(el: int) -> bool:
    return el > 0 and el not in _NON_METAL_ELEMENTS


def _collect_tag_elems(container: ET.Element, tag: str) -> List[ET.Element]:
    found: List[ET.Element] = []
    for ch in container:
        if ch.tag == tag:
            found.append(ch)
        elif ch.tag == "group":
            found.extend(_collect_tag_elems(ch, tag))
    return found


def _collect_top_texts(container: ET.Element) -> List[ET.Element]:
    return _collect_tag_elems(container, "t")


def _seg_intersect_strict(p1, p2, p3, p4) -> bool:
    x1, y1 = p1
    x2, y2 = p2
    x3, y3 = p3
    x4, y4 = p4
    denom = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
    if abs(denom) < 1e-8:
        return False
    t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / denom
    u = -((x1 - x2) * (y1 - y3) - (y1 - y2) * (x1 - x3)) / denom
    return 0.03 < t < 0.97 and 0.03 < u < 0.97


def _seg_intersects_rect(p1, p2, rect: Tuple[float, float, float, float]) -> bool:
    x0, y0, x1, y1 = rect
    # Shrink rect slightly so endpoint touching is ignored (non-incident bonds are tested)
    if (x0 <= p1[0] <= x1 and y0 <= p1[1] <= y1) or (x0 <= p2[0] <= x1 and y0 <= p2[1] <= y1):
        return True
    edges = [
        ((x0, y0), (x1, y0)),
        ((x1, y0), (x1, y1)),
        ((x1, y1), (x0, y1)),
        ((x0, y1), (x0, y0)),
    ]
    return any(_seg_intersect_strict(p1, p2, e1, e2) for e1, e2 in edges)


def _rect_clearance(r1: Tuple[float, float, float, float], r2: Tuple[float, float, float, float]) -> float:
    dx = max(0.0, r1[0] - r2[2], r2[0] - r1[2])
    dy = max(0.0, r1[1] - r2[3], r2[1] - r1[3])
    if dx > 0 or dy > 0:
        return math.hypot(dx, dy)
    ox = min(r1[2], r2[2]) - max(r1[0], r2[0])
    oy = min(r1[3], r2[3]) - max(r1[1], r2[1])
    return -min(ox, oy)


def _point_in_polygon_with_margin(
    pt: Tuple[float, float],
    poly: List[Tuple[float, float]],
) -> Tuple[bool, float]:
    """Return (is_inside_polygon, min_distance_to_any_edge_pt) via ray casting."""
    px, py = pt
    n = len(poly)
    if n < 3:
        return False, 0.0
    inside = False
    min_d = 1e9
    j = n - 1
    for i in range(n):
        xi, yi = poly[i]
        xj, yj = poly[j]
        if ((yi > py) != (yj > py)) and (px < (xj - xi) * (py - yi) / ((yj - yi) or 1e-18) + xi):
            inside = not inside
        dx, dy = xi - xj, yi - yj
        l2 = dx * dx + dy * dy
        if l2 > 1e-12:
            t = max(0.0, min(1.0, ((px - xj) * dx + (py - yj) * dy) / l2))
            d = math.hypot(px - (xj + t * dx), py - (yj + t * dy))
        else:
            d = math.hypot(px - xi, py - yi)
        if d < min_d:
            min_d = d
        j = i
    return inside, min_d


def _fit_chair_canonical(
    nodes: Dict[str, Dict[str, Any]],
    bonds: List[Dict[str, Any]],
    cyc: List[str],
    adj: Dict[str, Set[str]],
) -> Optional[Tuple[List[str], bool, str, float, Tuple[float, float], str]]:
    """Fit a 6-membered chair, glycal, or oxocarbenium ring to its canonical template frame.

    Returns (order, is_1c4, view_mode, rot_rad, centroid, conf_name) where view_mode is
    'default', 'x_flip', or 'y_flip' and conf_name is one of:
    '4C1', '1C4', '4H5', '5H4', '4H3', '3H4', '4E', 'B25', '4H3_sideon', '3H4_sideon'.
    """
    bmap: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for bd in bonds:
        bmap[(bd["b"], bd["e"])] = bd
        bmap[(bd["e"], bd["b"])] = bd
    o_nodes = [nid for nid in cyc if nodes[nid].get("element") == 8]
    if len(o_nodes) != 1:
        return None
    o5 = o_nodes[0]
    rset = set(cyc)
    nbs_o = [x for x in adj[o5] if x in rset]
    if len(nbs_o) != 2:
        return None

    bold_pair = None
    for k in range(6):
        u, v = cyc[k], cyc[(k + 1) % 6]
        if (bmap.get((u, v), {}).get("display") or "").lower() == "bold":
            bold_pair = (u, v)
            break

    view_mode = "default"
    is_sideon_oxo = False
    is_b25_oxo = False

    if bold_pair is None:
        # Recognize side-on horizontal oxocarbenium half-chairs (4H3_sideon / 3H4_sideon):
        # no Bold bond, intra-ring O5=C1 double bond.
        c1_dbl = [x for x in nbs_o if float(bmap.get((o5, x), {}).get("order", 1.0)) >= 2.0]
        if len(c1_dbl) != 1:
            return None
        c1 = c1_dbl[0]
        order = [o5, c1]
        while len(order) < 6:
            cur = order[-1]
            nxts = [x for x in adj[cur] if x in rset and x != order[-2]]
            if not nxts:
                return None
            order.append(nxts[0])
        pts = {nid: (nodes[nid]["x"], nodes[nid]["y"]) for nid in order}
        is_sideon_oxo = True
    else:
        if o5 in bold_pair:
            c5 = bold_pair[1] if bold_pair[0] == o5 else bold_pair[0]
            c1 = [x for x in nbs_o if x != c5][0]
            order = [o5, c1]
            while len(order) < 6:
                cur = order[-1]
                nxts = [x for x in adj[cur] if x in rset and x != order[-2]]
                if not nxts:
                    return None
                order.append(nxts[0])
            if (bmap.get((order[0], order[5]), {}).get("display") or "").lower() != "bold":
                return None
            # Distinguish true 3D y_flip (clockwise from above, area2 > 0) vs x_flip (CCW from below, area2 < 0)
            raw_pts = {nid: (nodes[nid]["x"], nodes[nid]["y"]) for nid in order}
            area2_raw = sum(
                raw_pts[order[i]][0] * raw_pts[order[(i + 1) % 6]][1]
                - raw_pts[order[(i + 1) % 6]][0] * raw_pts[order[i]][1]
                for i in range(6)
            )
            if area2_raw > 0.0:
                view_mode = "y_flip"
                pts = raw_pts
            else:
                view_mode = "x_flip"
                pts = {nid: (nodes[nid]["x"], -nodes[nid]["y"]) for nid in order}
        else:
            order = [o5, nbs_o[0]]
            while len(order) < 6:
                cur = order[-1]
                nxts = [x for x in adj[cur] if x in rset and x != order[-2]]
                if not nxts:
                    return None
                order.append(nxts[0])
            pts = {nid: (nodes[nid]["x"], nodes[nid]["y"]) for nid in order}
            area2 = sum(
                pts[order[i]][0] * pts[order[(i + 1) % 6]][1] - pts[order[(i + 1) % 6]][0] * pts[order[i]][1]
                for i in range(6)
            )
            if area2 < 0:
                order = [o5] + list(reversed(order[1:]))
            if (bmap.get((order[2], order[3]), {}).get("display") or "").lower() == "bold":
                pass
            elif (
                (bmap.get((order[3], order[4]), {}).get("display") or "").lower() == "bold"
                and float(bmap.get((order[0], order[1]), {}).get("order", 1.0)) >= 2.0
            ):
                is_b25_oxo = True
            else:
                return None

    roles = ("O5", "C1", "C2", "C3", "C4", "C5")
    cx = sum(pts[n][0] for n in order) / 6.0
    cy = sum(pts[n][1] for n in order) / 6.0
    obs_c = [(pts[n][0] - cx, pts[n][1] - cy) for n in order]
    r_obs = math.sqrt(sum(x * x + y * y for x, y in obs_c) / 6.0) or 1.0
    obs_n = [(x / r_obs, y / r_obs) for x, y in obs_c]

    def _fit(tpl: Dict[str, Tuple[float, float]]) -> Tuple[float, float]:
        tx = sum(tpl[r][0] for r in roles) / 6.0
        ty = sum(tpl[r][1] for r in roles) / 6.0
        tq = [(tpl[r][0] - tx, tpl[r][1] - ty) for r in roles]
        rt = math.sqrt(sum(x * x + y * y for x, y in tq) / 6.0) or 1.0
        qn = [(x / rt, y / rt) for x, y in tq]
        num = sum(p[0] * q[1] - p[1] * q[0] for p, q in zip(obs_n, qn))
        den = sum(p[0] * q[0] + p[1] * q[1] for p, q in zip(obs_n, qn))
        rot = math.atan2(num, den)
        cr, sr = math.cos(rot), math.sin(rot)
        err = sum((cr * p[0] - sr * p[1] - q[0]) ** 2 + (sr * p[0] + cr * p[1] - q[1]) ** 2 for p, q in zip(obs_n, qn))
        return rot, err

    if is_sideon_oxo:
        rot_4h3s, err_4h3s = _fit(PYRANOSE_OXO_4H3_SIDEON_REL)
        rot_3h4s, err_3h4s = _fit(PYRANOSE_OXO_3H4_SIDEON_REL)
        if min(err_4h3s, err_3h4s) > 0.45:
            return None
        if err_3h4s < err_4h3s:
            return order, False, "default", rot_3h4s, (cx, cy), "3H4_sideon"
        return order, False, "default", rot_4h3s, (cx, cy), "4H3_sideon"

    if is_b25_oxo:
        rot_b25, err_b25 = _fit(PYRANOSE_OXO_B25_BOAT_REL)
        if err_b25 > 0.55:
            return None
        return order, False, "default", rot_b25, (cx, cy), "B25"

    is_endo_g = float(bmap.get((order[1], order[2]), {}).get("order", 1.0)) >= 2.0
    is_oxo_g = (not is_endo_g) and float(bmap.get((order[0], order[1]), {}).get("order", 1.0)) >= 2.0
    if is_oxo_g:
        if view_mode == "y_flip":
            oxo_cands = (
                ("4C1", PYRANOSE_OXO_CHAIR_4C1_YFLIP_REL, False),
                ("1C4", PYRANOSE_OXO_CHAIR_1C4_YFLIP_REL, True),
            )
        else:
            oxo_cands = (
                ("4C1", PYRANOSE_OXO_CHAIR_4C1_REL, False),
                ("1C4", PYRANOSE_OXO_CHAIR_1C4_REL, True),
                ("4E", PYRANOSE_OXO_4E_ENVELOPE_REL, False),
                ("4H3", OXO_HALF_CHAIR_4H3_REL, False),
                ("3H4", OXO_HALF_CHAIR_3H4_REL, True),
            )
        best_err = 1e9
        best_rot = 0.0
        best_conf = "4C1"
        best_1c4 = False
        for cname, ctpl, c_is_1c4 in oxo_cands:
            c_rot, c_err = _fit(ctpl)
            if c_err < best_err:
                best_err = c_err
                best_rot = c_rot
                best_conf = cname
                best_1c4 = c_is_1c4
        return order, best_1c4, view_mode, best_rot, (cx, cy), best_conf

    if view_mode == "y_flip":
        tpl_d = HALF_CHAIR_4H5_YFLIP_REL if is_endo_g else CHAIR_4C1_YFLIP_REL
        tpl_l = HALF_CHAIR_5H4_YFLIP_REL if is_endo_g else CHAIR_1C4_YFLIP_REL
    else:
        tpl_d = HALF_CHAIR_4H5_REL if is_endo_g else CHAIR_4C1_REL
        tpl_l = HALF_CHAIR_5H4_REL if is_endo_g else CHAIR_1C4_REL
    rot4, err4 = _fit(tpl_d)
    rot1, err1 = _fit(tpl_l)
    is_1c4 = err1 < err4
    conf_name = ("5H4" if is_1c4 else "4H5") if is_endo_g else ("1C4" if is_1c4 else "4C1")
    return order, is_1c4, view_mode, (rot1 if is_1c4 else rot4), (cx, cy), conf_name


def _label_rect_from_t(
    text: str,
    tx: float,
    ty: float,
    just: str,
    size: float,
) -> Tuple[float, float, float, float]:
    # Calibrated sans-serif 14pt glyph bbox
    w = max(0.55, len(text)) * 0.64 * size
    top = ty - 0.72 * size
    bottom = ty + 0.14 * size
    if just.lower() == "right":
        return (tx - w, top, tx, bottom)
    if just.lower() == "center":
        return (tx - 0.5 * w, top, tx + 0.5 * w, bottom)
    return (tx, top, tx + w, bottom)


def _rect_from_t_elem(
    t_elem: ET.Element,
    tx: float,
    ty: float,
    just: str,
    default_size: float,
) -> Tuple[Tuple[float, float, float, float], str]:
    s_elems = t_elem.findall(".//s")
    if s_elems:
        spans: List[Dict[str, Any]] = []
        for se in s_elems:
            stxt = se.text or ""
            if not stxt:
                continue
            ssz = float(se.attrib.get("size", default_size))
            sfc = int(se.attrib.get("face", "0"))
            if (sfc & 96) == 96:
                base_fc = sfc & ~96
                for chunk, scr in split_formula_segments(stxt):
                    s_flag = 32 if scr == "sub" else (64 if scr == "super" else 0)
                    spans.append({"text": chunk, "size": ssz, "face": base_fc | s_flag})
            else:
                spans.append({"text": stxt, "size": ssz, "face": sfc})
        txt = "".join(sp["text"] for sp in spans)
        if txt:
            return estimate_spans_bbox(spans, tx, ty, just, default_size), txt
    txt = (t_elem.attrib.get("UTF8Text") or "")
    return _label_rect_from_t(txt, tx, ty, just, default_size), txt


def run_geometry_gate(cdxml_path: str | Path) -> Dict[str, Any]:
    """Read CDXML from disk and verify hygiene, bond lengths, clearances, labels, and crossings."""
    path = Path(cdxml_path)
    root = ET.parse(str(path)).getroot()
    bl = float(root.attrib.get("BondLength", "25.2"))
    default_size = float(root.attrib.get("LabelSize", "14.0"))

    errors: List[Dict[str, Any]] = []
    warnings: List[Dict[str, Any]] = []

    # 1. Header & CDXML hygiene
    if root.find("colortable") is None:
        errors.append({"code": "missing_colortable", "detail": "CDXML root missing <colortable>"})
    ft = root.find("fonttable")
    if ft is None:
        errors.append({"code": "missing_fonttable", "detail": "CDXML root missing <fonttable>"})
    else:
        fmap = {f.attrib.get("id"): f.attrib.get("name") for f in ft.findall("font") if f.attrib.get("id")}
        if not fmap:
            errors.append({"code": "invalid_fonttable", "detail": "CDXML <fonttable> has no <font> entries"})
        else:
            for s_el in root.iter("s"):
                fid = s_el.attrib.get("font")
                if fid and fid not in fmap:
                    errors.append({"code": "invalid_fonttable", "detail": f"Missing <font id='{fid}'> in <fonttable>"})
                    break

    # Check Z positive integer across page elements
    for elem in root.iter():
        if "Z" in elem.attrib:
            try:
                zv = int(elem.attrib["Z"])
                if zv <= 0:
                    errors.append({"code": "non_positive_z", "detail": f"Element {elem.tag} id={elem.attrib.get('id')} has Z={zv}"})
            except ValueError:
                errors.append({"code": "invalid_z", "detail": f"Element {elem.tag} has non-integer Z={elem.attrib['Z']}"})


    # Check zero raw Unicode Greek in <s> text elements (must use font="7" Symbol ASCII)
    for elem in root.iter():
        if elem.tag in ("s", "t") and elem.text:
            for ch in elem.text:
                if 0x0370 <= ord(ch) <= 0x03FF:
                    errors.append({
                        "code": "raw_unicode_greek",
                        "detail": f"Raw Unicode Greek {ch!r} in <{elem.tag}>; encode via Symbol font='7'",
                    })
                    break

    root_bbox: Optional[Tuple[float, float, float, float]] = None
    if "BoundingBox" in root.attrib:
        parts_rbb = root.attrib["BoundingBox"].strip().split()
        if len(parts_rbb) >= 4:
            try:
                root_bbox = (
                    float(parts_rbb[0]),
                    float(parts_rbb[1]),
                    float(parts_rbb[2]),
                    float(parts_rbb[3]),
                )
            except ValueError:
                root_bbox = None

    pages = root.findall("page") or [root]
    for page in pages:
        _validate_geometry_page(page, bl, default_size, errors, warnings, root_bbox=root_bbox)

    return {
        "ok": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
    }


def _validate_geometry_page(
    page: ET.Element,
    bl: float,
    default_size: float,
    errors: List[Dict[str, Any]],
    warnings: List[Dict[str, Any]],
    *,
    root_bbox: Optional[Tuple[float, float, float, float]] = None,
) -> None:
    all_label_rects: List[Tuple[str, Tuple[float, float, float, float], str]] = []  # (owner_id, rect, text)
    all_atom_nodes: Dict[str, Tuple[float, float]] = {}
    has_round_brackets = any(
        g.attrib.get("GraphicType") == "Bracket" and g.attrib.get("BracketType") == "Round"
        for g in _collect_tag_elems(page, "graphic")
    )

    for frag_idx, frag in enumerate(_collect_fragments(page)):
        nodes: Dict[str, Dict[str, Any]] = {}
        bonds: List[Dict[str, Any]] = []
        bond_by_id: Dict[str, Dict[str, Any]] = {}
        adj: Dict[str, Set[str]] = {}

        for child in frag:
            if child.tag == "n":
                nid = child.attrib["id"]
                x, y = _parse_xy(child.attrib.get("p"))
                el = int(child.attrib.get("Element", "6"))
                nt = child.attrib.get("NodeType", "")
                chg = int(child.attrib.get("Charge", "0"))
                rad_str = str(child.attrib.get("Radical", "")).strip().lower()
                rad_v = 1 if rad_str == "doublet" else (2 if rad_str in ("triplet", "diradical", "singlet") else 0)
                nh_v = int(child.attrib["NumHydrogens"]) if "NumHydrogens" in child.attrib else None
                nodes[nid] = {
                    "id": nid,
                    "x": x,
                    "y": y,
                    "element": el,
                    "charge": chg,
                    "radical": rad_v,
                    "num_h": nh_v,
                    "node_type": nt,
                    "node_label_just": child.attrib.get("LabelJustification", ""),
                    "z": int(child.attrib.get("Z", "1")),
                }
                adj[nid] = set()
                t = child.find("t")
                if t is not None:
                    tx, ty = _parse_xy(t.attrib.get("p"))
                    just = t.attrib.get("Justification", t.attrib.get("LabelJustification", "Left"))
                    rect_t, txt = _rect_from_t_elem(t, tx, ty, just, default_size)
                    if txt:
                        nodes[nid]["label_text"] = txt
                        nodes[nid]["label_just"] = just
                        all_label_rects.append((nid, rect_t, txt))
            elif child.tag == "b":
                bid = child.attrib.get("id", "")
                b_id = child.attrib["B"]
                e_id = child.attrib["E"]
                disp = child.attrib.get("Display", "")
                ord_str = child.attrib.get("Order", "1.0")
                ord_low = ord_str.strip().lower()
                non_cov = ord_low in ("hydrogen", "ionic", "dative") or disp.strip().lower() == "dative"
                try:
                    ord_v = float(ord_str)
                except ValueError:
                    ord_v = 0.5 if ord_low in ("partial", "half") else 1.0
                cb = set((child.attrib.get("CrossingBonds") or "").split())
                dpos = child.attrib.get("DoublePosition", "")
                bd = {
                    "id": bid,
                    "b": b_id,
                    "e": e_id,
                    "order": ord_v,
                    "order_raw": ord_low,
                    "non_covalent": non_cov,
                    "display": disp,
                    "double_position": dpos,
                    "cb": cb,
                    "z": int(child.attrib.get("Z", "1")),
                }
                bonds.append(bd)
                if bid:
                    bond_by_id[bid] = bd

        bo_sum: Dict[str, float] = {nid: 0.0 for nid in nodes}
        for bd in bonds:
            if bd["b"] in adj and bd["e"] in adj:
                adj[bd["b"]].add(bd["e"])
                adj[bd["e"]].add(bd["b"])
                if not bd.get("non_covalent"):
                    bo_sum[bd["b"]] += float(bd.get("order", 1.0))
                    bo_sum[bd["e"]] += float(bd.get("order", 1.0))

        # Add implicit heteroatom label rects so label collisions against O/OH/HO/NH/PH/SH/H are caught too!
        pt_syms = {1: "H", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}
        val_shells = {
            1: (1,), 5: (3,), 6: (4,), 7: (3,), 8: (2,), 9: (1,),
            14: (4,), 15: (3, 5), 16: (2, 4, 6), 17: (1,), 35: (1,), 53: (1,),
        }
        for nid, nd in nodes.items():
            if nd["node_type"] != "Fragment" and nd["element"] in pt_syms and not any(o == nid for o, _, _ in all_label_rects):
                deg = len(adj[nid])
                el = nd["element"]
                sym = pt_syms[el]
                chg_n = int(nd.get("charge", 0) or 0)
                rad_n = int(nd.get("radical", 0) or 0)
                if nd.get("num_h") is not None:
                    num_h = max(0, int(nd["num_h"]))
                else:
                    sh = val_shells.get(el)
                    if el == 1 and chg_n > 0:
                        num_h = 0
                    elif sh:
                        if chg_n > 0 and el in (7, 8, 15, 16, 17, 35, 53):
                            tgt = sh[0] + chg_n
                        elif chg_n < 0:
                            tgt = max(0, sh[0] + chg_n)
                        else:
                            tgt = sh[0]
                            for cand_s in sh:
                                tgt = cand_s
                                if cand_s >= bo_sum.get(nid, 0.0) - 1e-6:
                                    break
                        num_h = max(0, int(round(tgt - bo_sum.get(nid, 0.0) - rad_n)))
                    else:
                        num_h = 0

                if num_h > 0:
                    nbr_xs = [nodes[x]["x"] for x in adj[nid] if x in nodes]
                    nbr_pts = [(nodes[x]["x"], nodes[x]["y"]) for x in adj[nid] if x in nodes]
                    explicit_nlj = str(nd.get("node_label_just") or "").strip().lower()
                    if explicit_nlj == "right":
                        h_on_left = True
                    elif explicit_nlj == "left":
                        h_on_left = False
                    else:
                        h_on_left = _heteroatom_h_on_left(nd["x"], nd["y"], nbr_xs, nbr_pts=nbr_pts)
                    h_txt = "H" if num_h == 1 else f"H{num_h}"
                    lbl_txt = f"{h_txt}{sym}" if h_on_left else f"{sym}{h_txt}"
                    if el in (8, 16) and deg == 1 and bo_sum.get(nid, 1.0) <= 1.1 and chg_n == 0:
                        top = nd["y"] - 0.37 * default_size
                        bot = nd["y"] + 0.49 * default_size
                        if h_on_left:
                            all_label_rects.append((nid, (nd["x"] - 1.15 * default_size, top, nd["x"] + 0.42 * default_size, bot), lbl_txt))
                        elif nbr_xs and abs(nd["x"] - nbr_xs[0]) > 0.5:
                            all_label_rects.append((nid, (nd["x"] - 0.42 * default_size, top, nd["x"] + 1.15 * default_size, bot), lbl_txt))
                        else:
                            all_label_rects.append((nid, (nd["x"] - 0.42 * default_size, top, nd["x"] + 1.15 * default_size, bot), lbl_txt))
                    else:
                        tx_h = nd["x"] + 0.36 * default_size if h_on_left else nd["x"] - 0.36 * default_size
                        just_h = "Right" if h_on_left else "Left"
                        all_label_rects.append((nid, _label_rect_from_t(lbl_txt, tx_h, nd["y"] + 0.35 * default_size, just_h, default_size), lbl_txt))
                else:
                    all_label_rects.append((nid, _label_rect_from_t(sym, nd["x"], nd["y"] + 0.35 * default_size, "Center", default_size * 0.9), sym))

        # Identify Haworth, Chair, and 3/4-membered spiro/fused ring edges to apply canonical perspective & angle checks
        haworth_ring_edges: Set[Tuple[str, str]] = set()
        haworth_ring_atoms: Set[str] = set()
        haworth_ring_bond_ids: Set[str] = set()
        chair_c23_up_bonds: Set[Tuple[str, str]] = set()
        chair_ring_edges: Set[Tuple[str, str]] = set()
        chair_bold_edges: Set[Tuple[str, str]] = set()
        chair_o5c5_edges: Set[Tuple[str, str]] = set()
        chair_exo_c23: Set[Tuple[str, str]] = set()
        ring_atom_owner: Dict[str, int] = {}
        atom_ring_indices: Dict[str, Set[int]] = {}
        sugar_like_ring_indices: Set[int] = set()
        all_ring_bonds: Set[Tuple[str, str]] = set()
        bond_cycle_count: Dict[Tuple[str, str], int] = {}
        atom_cycle_count: Dict[str, int] = {}
        ring_idx_seq = 0

        def _is_exo_heteroatom_node(ex_id: str) -> bool:
            nd_e = nodes[ex_id]
            el_e = nd_e["element"]
            nt_e = str(nd_e.get("node_type") or "")
            if nt_e in ("Fragment", "GenericNickname", "Nickname"):
                lbl_e = str(nd_e.get("label_text") or "").strip()
                if not lbl_e or lbl_e in ("OHC", "CHO", "CN", "NC", "CF3", "F3C", "CO2Me", "MeO2C", "CO2Et", "EtO2C", "CO2H", "HO2C"):
                    return False
                if lbl_e.startswith(("O", "HO", "N", "HN", "H2N", "S", "HS", "F", "Cl", "Br", "I", "P")):
                    return True
                if lbl_e.endswith(("O", "N", "S")) and not lbl_e.endswith(("CN", "CHO")):
                    return True
                return False
            return el_e in (7, 8, 9, 15, 16, 17, 35, 53)

        def _is_oxygenated_sugar_like_ring(cyc_r: List[str]) -> bool:
            if len(cyc_r) not in (5, 6):
                return False
            if any(_is_metal_el(nodes[rn]["element"]) for rn in cyc_r):
                return False
            if not any(nodes[rn]["element"] == 8 for rn in cyc_r):
                return False
            rset_r = set(cyc_r)
            exo_het_cnt = 0
            for rn in cyc_r:
                for ex in adj.get(rn, ()):
                    if ex not in rset_r and ex in nodes and _is_exo_heteroatom_node(ex):
                        exo_het_cnt += 1
            return exo_het_cnt >= 2

        for clen in (3, 4):
            for cyc in _find_simple_cycles(nodes, bonds, clen):
                for k in range(clen):
                    edge = tuple(sorted((cyc[k], cyc[(k + 1) % clen])))
                    all_ring_bonds.add(edge)
                    bond_cycle_count[edge] = bond_cycle_count.get(edge, 0) + 1
                for rn in cyc:
                    ring_atom_owner.setdefault(rn, ring_idx_seq)
                    atom_ring_indices.setdefault(rn, set()).add(ring_idx_seq)
                    atom_cycle_count[rn] = atom_cycle_count.get(rn, 0) + 1
                ring_idx_seq += 1

        chair_rings = _find_simple_cycles(nodes, bonds, 6)
        five_rings = _find_simple_cycles(nodes, bonds, 5)
        fitted_chairs: List[Tuple[List[str], bool, str, float, Tuple[float, float], str]] = []
        oxo_4h3_c2_exo: Set[Tuple[str, str]] = set()
        bmap_pre = {(b["b"], b["e"]): b for b in bonds} | {(b["e"], b["b"]): b for b in bonds}
        for cyc in chair_rings:
            cur_ridx = ring_idx_seq
            for k in range(6):
                edge = tuple(sorted((cyc[k], cyc[(k + 1) % 6])))
                all_ring_bonds.add(edge)
                bond_cycle_count[edge] = bond_cycle_count.get(edge, 0) + 1
            for rn in cyc:
                ring_atom_owner.setdefault(rn, cur_ridx)
                atom_ring_indices.setdefault(rn, set()).add(cur_ridx)
                atom_cycle_count[rn] = atom_cycle_count.get(rn, 0) + 1
            ring_idx_seq += 1

            fit = _fit_chair_canonical(nodes, bonds, cyc, adj)
            if fit is not None:
                sugar_like_ring_indices.add(cur_ridx)
                fitted_chairs.append(fit)
                order, is_1c4, view_mode, _, _, conf_name = fit
                for j in range(6):
                    chair_ring_edges.add(tuple(sorted((order[j], order[(j + 1) % 6]))))
                if conf_name == "B25":
                    chair_bold_edges.add(tuple(sorted((order[3], order[4]))))
                    chair_o5c5_edges.add(tuple(sorted((order[0], order[1]))))
                    front_exo_nodes: Tuple[str, ...] = (order[3], order[4])
                elif conf_name in ("4H3_sideon", "3H4_sideon"):
                    front_exo_nodes = ()
                elif view_mode in ("x_flip", "y_flip"):
                    chair_bold_edges.add(tuple(sorted((order[0], order[5]))))
                    chair_o5c5_edges.add(tuple(sorted((order[2], order[3]))))
                    front_exo_nodes = (order[5],)
                else:
                    chair_bold_edges.add(tuple(sorted((order[2], order[3]))))
                    chair_o5c5_edges.add(tuple(sorted((order[0], order[5]))))
                    front_exo_nodes = (order[2], order[3])
                cyc_set = set(order)
                is_oxo_pre = (
                    float(bmap_pre.get((order[1], order[2]), {}).get("order", 1.0)) < 2.0
                    and float(bmap_pre.get((order[0], order[1]), {}).get("order", 1.0)) >= 2.0
                )
                for rnode in order:
                    for ex in adj[rnode] - cyc_set:
                        chair_c23_up_bonds.add(tuple(sorted((rnode, ex))))
                if is_oxo_pre and conf_name not in ("B25", "4H3_sideon", "3H4_sideon"):
                    cross_oxo_node = order[3] if is_1c4 else order[2]
                    for ex in adj[cross_oxo_node] - cyc_set:
                        oxo_4h3_c2_exo.add(tuple(sorted((cross_oxo_node, ex))))
                for rnode in front_exo_nodes:
                    for ex in adj[rnode] - cyc_set:
                        chair_exo_c23.add(tuple(sorted((rnode, ex))))
            elif _is_oxygenated_sugar_like_ring(cyc):
                sugar_like_ring_indices.add(cur_ridx)

        for cyc in five_rings:
            cur_ridx = ring_idx_seq
            for k in range(5):
                edge = tuple(sorted((cyc[k], cyc[(k + 1) % 5])))
                all_ring_bonds.add(edge)
                bond_cycle_count[edge] = bond_cycle_count.get(edge, 0) + 1
            for rn in cyc:
                ring_atom_owner.setdefault(rn, cur_ridx)
                atom_ring_indices.setdefault(rn, set()).add(cur_ridx)
                atom_cycle_count[rn] = atom_cycle_count.get(rn, 0) + 1
            ring_idx_seq += 1
            matched_haworth = False
            for k in range(5):
                u, v = cyc[k], cyc[(k + 1) % 5]
                if any((b["b"] == u and b["e"] == v or b["b"] == v and b["e"] == u) and b["display"] == "Bold" for b in bonds):
                    matched_haworth = True
                    haworth_ring_atoms.update(cyc)
                    for j in range(5):
                        eh = tuple(sorted((cyc[j], cyc[(j + 1) % 5])))
                        haworth_ring_edges.add(eh)
                        bd_h = bmap_pre.get(eh)
                        if bd_h and bd_h.get("id"):
                            haworth_ring_bond_ids.add(bd_h["id"])
                    break
            if matched_haworth or _is_oxygenated_sugar_like_ring(cyc):
                sugar_like_ring_indices.add(cur_ridx)

        # Identify 3-membered rings with >=2 non-carbon heteroatoms (e.g. diaziridine NH-NH, diazirine N=N)
        # where glyph-aware clearance legitimately extends all 3 triangle edges up to ~1.45 BL.
        hetero_3ring_bonds: Set[Tuple[str, str]] = set()
        for a_id, nbs_a in adj.items():
            nb_list = list(nbs_a)
            for i_n in range(len(nb_list)):
                for j_n in range(i_n + 1, len(nb_list)):
                    u3, v3 = nb_list[i_n], nb_list[j_n]
                    if v3 in adj.get(u3, ()):
                        het_cnt = sum(1 for x3 in (a_id, u3, v3) if nodes.get(x3, {}).get("element", 6) != 6)
                        if het_cnt >= 2:
                            hetero_3ring_bonds.add(tuple(sorted((a_id, u3))))
                            hetero_3ring_bonds.add(tuple(sorted((a_id, v3))))
                            hetero_3ring_bonds.add(tuple(sorted((u3, v3))))

        # Identify bridged polycycles / cages (any 5/6-ring sharing >= 3 atoms with another 5/6-ring,
        # e.g. adamantane, [3.2.1] bicyclics, norbornane) so 3D cage perspective foreshortening & interior
        # bridge projections are cleanly distinguished from 2D monocyclic / fused-ring defects.
        rings_56 = list(five_rings) + list(chair_rings)
        rings_56_sets = [set(c) for c in rings_56]
        bridged_ring_indices: Set[int] = set()
        bridged_cage_atoms: Set[str] = set()
        for r_i in range(len(rings_56_sets)):
            for r_j in range(r_i + 1, len(rings_56_sets)):
                if len(rings_56_sets[r_i] & rings_56_sets[r_j]) >= 3:
                    bridged_ring_indices.add(r_i)
                    bridged_ring_indices.add(r_j)
                    bridged_cage_atoms |= rings_56_sets[r_i]
                    bridged_cage_atoms |= rings_56_sets[r_j]

        # Detect inter-ring glycosidic bridge bonds (including 1->6 via C6 and C-glycosidic -CHF-/-CF2-/-CH2-)
        # Scope glycosidic_bridge_atoms strictly to bridges touching at least one sugar-like ring so
        # diaryl ethers (Ph-O-Ph), diarylmethanes, and bis-heterocycle ligands never false-positive!
        glycosidic_bridge_bonds: Set[Tuple[str, str]] = set()
        glycosidic_bridge_atoms: List[Tuple[str, str, str]] = []
        for nid, nd in nodes.items():
            if nid in ring_atom_owner:
                continue
            el_br = nd["element"]
            nb_list = sorted(adj[nid])
            if el_br in (7, 8, 16) and len(nb_list) == 2:
                cand_nbs = nb_list
            elif el_br == 6 and 2 <= len(nb_list) <= 4:
                # sp3 C-glycosidic bridge (e.g. -CH2-, -CHF-, -CF2-) linking two distinct rings (never sp/sp2 C#C/C=C!)
                if any(
                    float(bmap_pre.get((nid, nb), {}).get("order", 1.0)) > 1.1
                    for nb in nb_list
                ):
                    continue
                ring_side_nbs: List[str] = []
                non_ring_ok = True
                for nb in nb_list:
                    if nb in ring_atom_owner or any(x != nid and x in ring_atom_owner for x in adj[nb]):
                        ring_side_nbs.append(nb)
                    elif len(adj[nb]) > 1:
                        non_ring_ok = False
                        break
                if (not non_ring_ok) or len(ring_side_nbs) != 2:
                    continue
                cand_nbs = ring_side_nbs
            else:
                continue
            reached_ring_sets: List[Set[int]] = []
            for nb in cand_nbs:
                if nb in atom_ring_indices:
                    reached_ring_sets.append(set(atom_ring_indices[nb]))
                else:
                    r2_set: Set[int] = set()
                    for x in adj[nb]:
                        if x != nid and x in atom_ring_indices:
                            r2_set |= atom_ring_indices[x]
                    if r2_set:
                        reached_ring_sets.append(r2_set)
            if len(reached_ring_sets) == 2 and not (reached_ring_sets[0] & reached_ring_sets[1]):
                glycosidic_bridge_bonds.add(tuple(sorted((nid, cand_nbs[0]))))
                glycosidic_bridge_bonds.add(tuple(sorted((nid, cand_nbs[1]))))
                if (reached_ring_sets[0] | reached_ring_sets[1]) & sugar_like_ring_indices:
                    glycosidic_bridge_atoms.append((nid, cand_nbs[0], cand_nbs[1]))

        # Detect collapsed symmetric-anhydride C_acyl -> O_br bridge bonds (O with NumHydrogens=0 outside Round bracket)
        anhydride_bridge_bonds: Set[Tuple[str, str]] = set()
        if has_round_brackets:
            for bd_a in bonds:
                if abs(float(bd_a.get("order", 1.0)) - 1.0) >= 0.15:
                    continue
                u_a, v_a = bd_a["b"], bd_a["e"]
                if u_a not in nodes or v_a not in nodes:
                    continue
                for o_cand, c_cand in ((u_a, v_a), (v_a, u_a)):
                    nd_o = nodes[o_cand]
                    nd_c = nodes[c_cand]
                    if (
                        nd_o["element"] == 8
                        and nd_o["num_h"] == 0
                        and nd_o["charge"] == 0
                        and len(adj.get(o_cand, ())) == 1
                        and nd_c["element"] == 6
                        and any(
                            nb_c != o_cand
                            and nb_c in nodes
                            and nodes[nb_c]["element"] == 8
                            and abs(float(bmap_pre.get((c_cand, nb_c), {}).get("order", 1.0)) - 2.0) < 0.2
                            for nb_c in adj.get(c_cand, ())
                        )
                    ):
                        anhydride_bridge_bonds.add(tuple(sorted((u_a, v_a))))
                        break

        # 2. Bond lengths check
        for bd in bonds:
            u, v = bd["b"], bd["e"]
            if u not in nodes or v not in nodes:
                continue
            d_bl = math.hypot(nodes[u]["x"] - nodes[v]["x"], nodes[u]["y"] - nodes[v]["y"]) / bl
            ksort = tuple(sorted((u, v)))
            disp_low_b = str(bd.get("display") or "").strip().lower()
            ord_raw_b = str(bd.get("order_raw") or "").strip().lower()
            ord_num_b = float(bd.get("order", 1.0))
            is_ts_or_noncov = (
                bool(bd.get("non_covalent"))
                or ord_raw_b in ("partial", "half")
                or (0.0 < ord_num_b < 0.99)
                or (disp_low_b in ("dash", "dashed") and ksort not in chair_ring_edges and ksort not in haworth_ring_edges)
                or (disp_low_b == "hash" and (bool(bd.get("non_covalent")) or ord_raw_b in ("partial", "half") or ord_num_b < 0.99))
            )
            if ksort in haworth_ring_edges:
                if not (0.65 <= d_bl <= 1.80):
                    errors.append({"code": "bond_length_out_of_bounds", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
            elif ksort in chair_ring_edges:
                if not (0.75 <= d_bl <= 1.25):
                    errors.append({"code": "bond_length_out_of_bounds", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
            elif is_ts_or_noncov:
                if not (0.50 <= d_bl <= 2.25):
                    errors.append({"code": "bond_length_out_of_bounds", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
            elif ksort in glycosidic_bridge_bonds:
                if not (0.65 <= d_bl <= 1.65):
                    errors.append({"code": "bond_length_out_of_bounds", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
                elif d_bl < 0.70 or d_bl > 1.52:
                    warnings.append({"code": "bond_length_deviation", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
            elif ksort in anhydride_bridge_bonds and 0.90 <= d_bl <= 1.55:
                # Whitelisted collapsed symmetric-anhydride C_acyl -> O_br bridge for crisp right-parenthesis clearance
                pass
            elif ksort in oxo_4h3_c2_exo and 1.05 <= d_bl <= 1.82:
                # Whitelisted 4H3/3H4 oxocarbenium axial-UP crossing bond clearing elevated C5-O5 & O5+
                pass
            elif ksort in chair_c23_up_bonds and ((bool(bd.get("cb")) and 1.05 <= d_bl <= 1.48) or 1.05 <= d_bl <= 1.28):
                # Whitelisted chair axial-up / C5-down lengthened crossing bond (e.g. D-Manp 4C1 C2-ax clearing O5)
                pass
            elif (
                bool(bd.get("cb") & haworth_ring_bond_ids)
                and ((u in haworth_ring_atoms) ^ (v in haworth_ring_atoms))
                and 1.00 <= d_bl <= 1.55
            ):
                # Whitelisted Haworth / [3.3.0] envelope upward perspective bond crossing rear O4-C1/O4-C4
                pass
            elif bool(bd.get("cb")) and len(adj.get(u, ())) == 1 and len(adj.get(v, ())) == 1:
                # Exempt CrossingBonds single-bond stubs (e.g. Markush PG stubs) from deviation warnings
                if d_bl < 0.65 or d_bl > 1.55:
                    errors.append({"code": "bond_length_out_of_bounds", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
            elif ksort in hetero_3ring_bonds:
                if d_bl < 0.70 or d_bl > 1.58:
                    errors.append({"code": "bond_length_out_of_bounds", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
                elif d_bl < 0.85 or d_bl > 1.48:
                    warnings.append({"code": "bond_length_deviation", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
            elif _is_metal_el(nodes[u]["element"]) or _is_metal_el(nodes[v]["element"]):
                if d_bl < 0.25 or d_bl > 4.0:
                    errors.append({"code": "bond_length_out_of_bounds", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
                elif d_bl < 0.70 or d_bl > 1.32:
                    warnings.append({"code": "bond_length_deviation", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
            elif (
                (u in bridged_cage_atoms and v in bridged_cage_atoms)
                or bond_cycle_count.get(ksort, 0) >= 2
                or (atom_cycle_count.get(u, 0) >= 2 and atom_cycle_count.get(v, 0) >= 2)
            ):
                if not (0.55 <= d_bl <= 1.85):
                    errors.append({"code": "bond_length_out_of_bounds", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
                elif d_bl < 0.68 or d_bl > 1.40:
                    warnings.append({"code": "bond_length_deviation", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
            else:
                if d_bl < 0.70 or d_bl > 1.32:
                    errors.append({"code": "bond_length_out_of_bounds", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})
                elif d_bl < 0.85 or d_bl > 1.15:
                    warnings.append({"code": "bond_length_deviation", "bond_id": bd["id"], "len_bl": round(d_bl, 3)})

        # 2b. Chair axial/equatorial bond angle fidelity check
        sp2_ring_nodes: Set[str] = set()
        for bd in bonds:
            if float(bd.get("order", 1.0)) >= 2.0:
                sp2_ring_nodes.add(bd["b"])
                sp2_ring_nodes.add(bd["e"])

        bmap_g = {(b["b"], b["e"]): b for b in bonds} | {(b["e"], b["b"]): b for b in bonds}
        chair_axial_bonds: Set[Tuple[str, str]] = set()
        upright_chair_c1s: Set[str] = {
            ord_c[1]
            for ord_c, _, vm_c, _, _, _ in fitted_chairs
            if vm_c == "default" and (nodes[ord_c[0]]["y"] <= sum(nodes[n]["y"] for n in ord_c) / 6.0 + 0.12 * bl)
        }
        all_chair_ring_atoms: Set[str] = {n for ord_c, _, _, _, _, _ in fitted_chairs for n in ord_c}

        def _is_c1_head_to_head_partner(c1_id: str) -> bool:
            """True when c1_id connects via a short acyclic linker (<= 4 hops, e.g. trehalose 1<->1 or C1-C#C-C1) to an upright chair C1."""
            if not upright_chair_c1s:
                return False
            frontier = [(nb, 1) for nb in adj.get(c1_id, ()) if nb not in all_chair_ring_atoms]
            seen_h: Set[str] = {c1_id}
            while frontier:
                cur_h, dist_h = frontier.pop(0)
                if cur_h in seen_h:
                    continue
                seen_h.add(cur_h)
                if dist_h >= 4:
                    continue
                for nxt_h in adj.get(cur_h, ()):
                    if nxt_h in upright_chair_c1s and nxt_h != c1_id:
                        return True
                    if nxt_h not in all_chair_ring_atoms and nxt_h not in seen_h:
                        frontier.append((nxt_h, dist_h + 1))
            return False

        for order, is_1c4, view_mode, rot_to_tpl, _, conf_name in fitted_chairs:
            is_non_chair_oxo = conf_name in ("B25", "4H3_sideon", "3H4_sideon", "4E")
            # 2b-i. Gently warn on upside-down (180-deg inverted) standard pyranose chairs where O5 sits in lower half!
            # Exempt true 3D y_flip (O5-C5 is intentionally front bottom) and symmetric C1-to-C1 head-to-head partner chairs.
            if view_mode == "default" and conf_name not in ("B25", "4H3_sideon", "3H4_sideon"):
                y_center_ch = sum(nodes[nid]["y"] for nid in order) / 6.0
                y_o5_ch = nodes[order[0]]["y"]
                if y_o5_ch > y_center_ch + 0.12 * bl and not (
                    len(fitted_chairs) >= 2 and _is_c1_head_to_head_partner(order[1])
                ):
                    warnings.append({
                        "code": "upside_down_pyranose_chair",
                        "o5_atom": order[0],
                        "dy_bl": round((y_o5_ch - y_center_ch) / bl, 3),
                    })

            is_endo_g = conf_name in ("4H5", "5H4")
            is_oxo_hc = conf_name in ("4H3", "3H4")
            lobes_ref = chair_exo_lobes(
                conf_name,
                "y_flip" if view_mode == "y_flip" else "default",
                glycal=is_endo_g,
                oxocarbenium=is_oxo_hc,
            )
            roles = ("O5", "C1", "C2", "C3", "C4", "C5")
            rset = set(order)
            for idx_r in range(1, 6):
                role = roles[idx_r]
                cid = order[idx_r]
                if cid in sp2_ring_nodes:
                    continue
                for ex in adj[cid] - rset:
                    ksort = tuple(sorted((cid, ex)))
                    if ksort in all_ring_bonds:
                        continue
                    vx = nodes[ex]["x"] - nodes[cid]["x"]
                    vy = nodes[ex]["y"] - nodes[cid]["y"]
                    nrm = math.hypot(vx, vy) or 1.0
                    vy_canon = -vy if view_mode == "x_flip" else vy
                    # Rotate observed exocyclic vector into canonical chair frame
                    cr, sr = math.cos(rot_to_tpl), math.sin(rot_to_tpl)
                    cx_u = (cr * vx - sr * vy_canon) / nrm
                    cy_u = (sr * vx + cr * vy_canon) / nrm
                    up_lobes, _, up_ax = lobes_ref[role]["up"]
                    dn_lobes, _, dn_ax = lobes_ref[role]["down"]
                    is_wavy_exo = any(
                        ((b["b"] == cid and b["e"] == ex) or (b["b"] == ex and b["e"] == cid))
                        and (b.get("display") or "").lower() == "wavy"
                        for b in bonds
                    )
                    if role == "C1" and is_wavy_exo:
                        bis_a = 0.5 * (up_lobes[0] + dn_lobes[0])
                        wavy_refs = (bis_a, up_lobes[0], dn_lobes[0], 0.0)
                        chosen_dot = max(-1.0, min(1.0, max(cx_u * math.cos(math.radians(a)) + cy_u * math.sin(math.radians(a)) for a in wavy_refs)))
                        dev_deg = math.degrees(math.acos(chosen_dot))
                        is_ax = False
                    else:
                        dot_up = max(cx_u * math.cos(math.radians(a)) + cy_u * math.sin(math.radians(a)) for a in up_lobes)
                        dot_dn = max(cx_u * math.cos(math.radians(a)) + cy_u * math.sin(math.radians(a)) for a in dn_lobes)
                        is_ax = up_ax if dot_up >= dot_dn else dn_ax
                        chosen_dot = max(-1.0, min(1.0, max(dot_up, dot_dn)))
                        dev_deg = math.degrees(math.acos(chosen_dot))
                    if is_ax and not is_non_chair_oxo:
                        chair_axial_bonds.add(ksort)
                    if is_ax and dev_deg > 28.0:
                        if is_non_chair_oxo:
                            warnings.append({
                                "code": "chair_bond_angle_deviation",
                                "atom": cid,
                                "role": role,
                                "conformer": conf_name,
                                "dev_deg": round(dev_deg, 1),
                            })
                        else:
                            errors.append({
                                "code": "chair_axial_angle_distorted",
                                "atom": cid,
                                "role": role,
                                "dev_deg": round(dev_deg, 1),
                            })
                    elif (not is_non_chair_oxo) and ((is_ax and dev_deg > 18.0) or ((not is_ax) and dev_deg > 35.0)):
                        warnings.append({
                            "code": "chair_bond_angle_deviation",
                            "atom": cid,
                            "role": role,
                            "dev_deg": round(dev_deg, 1),
                        })
                    # Check collinearity with either incoming ring-bond extension at this chair vertex
                    p_cid = (nodes[cid]["x"], nodes[cid]["y"])
                    p_prev = (nodes[order[idx_r - 1]]["x"], nodes[order[idx_r - 1]]["y"])
                    p_next = (nodes[order[(idx_r + 1) % 6]]["x"], nodes[order[(idx_r + 1) % 6]]["y"])
                    exo_deg = math.degrees(math.atan2(vy, vx))
                    ext1 = math.degrees(math.atan2(p_cid[1] - p_prev[1], p_cid[0] - p_prev[0]))
                    ext2 = math.degrees(math.atan2(p_cid[1] - p_next[1], p_cid[0] - p_next[0]))
                    diff1 = abs((exo_deg - ext1 + 180.0) % 360.0 - 180.0)
                    diff2 = abs((exo_deg - ext2 + 180.0) % 360.0 - 180.0)
                    min_ext_diff = min(diff1, diff2)
                    if min_ext_diff < 13.5:
                        col_entry = {
                            "code": "chair_bond_collinear_with_ring",
                            "atom": cid,
                            "role": role,
                            "min_ext_diff_deg": round(min_ext_diff, 1),
                        }
                        if conf_name in ("B25", "4H3_sideon", "3H4_sideon"):
                            warnings.append(col_entry)
                        else:
                            errors.append(col_entry)

        # 2c. Glycosidic sp3 bridge angle check (prevent near-linear 170+ deg ether links)
        for bid_at, nb0, nb1 in glycosidic_bridge_atoms:
            pb = (nodes[bid_at]["x"], nodes[bid_at]["y"])
            v1 = (nodes[nb0]["x"] - pb[0], nodes[nb0]["y"] - pb[1])
            v2 = (nodes[nb1]["x"] - pb[0], nodes[nb1]["y"] - pb[1])
            n1 = math.hypot(*v1) or 1.0
            n2 = math.hypot(*v2) or 1.0
            cos_v = max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / (n1 * n2)))
            v_deg = math.degrees(math.acos(cos_v))
            k0 = tuple(sorted((bid_at, nb0)))
            k1 = tuple(sorted((bid_at, nb1)))
            both_axial = (k0 in chair_axial_bonds) and (k1 in chair_axial_bonds)
            if v_deg > 168.0 or (both_axial and v_deg > 158.0):
                errors.append({
                    "code": "glycosidic_bridge_too_linear",
                    "atom": bid_at,
                    "angle_deg": round(v_deg, 1),
                })

        # 2d. Reject exocyclic C/O/N substituents collapsing strictly inside a parent sugar 5- or 6-ring
        #     (downgrade non-sugar organometallic/chelate ring projections to WARNING).
        for r_idx_56, cyc in enumerate(rings_56):
            if r_idx_56 in bridged_ring_indices:
                continue
            rset = rings_56_sets[r_idx_56]
            clen = len(cyc)
            if sum(1 for rn in cyc if atom_cycle_count.get(rn, 0) >= 2) >= 3:
                continue
            # Skip non-SSSR chordal cycles (two non-adjacent vertices directly bonded)
            has_chord = False
            for ci in range(clen):
                u_c = cyc[ci]
                prev_c = cyc[(ci - 1) % clen]
                next_c = cyc[(ci + 1) % clen]
                for nb_c in adj.get(u_c, ()):
                    if nb_c in rset and nb_c not in (prev_c, next_c):
                        has_chord = True
                        break
                if has_chord:
                    break
            if has_chord:
                continue
            has_endo_o = any(nodes[rn]["element"] == 8 for rn in cyc)
            is_metal_or_chelate = (
                any(_is_metal_el(nodes[rn]["element"]) for rn in cyc)
                or any(
                    (bmap_g.get((cyc[ci], cyc[(ci + 1) % clen])) or {}).get("non_covalent")
                    for ci in range(clen)
                )
                or any(
                    _is_metal_el(nodes[nb_m]["element"])
                    for rn in cyc
                    for nb_m in adj.get(rn, ())
                    if nb_m in nodes
                )
            )
            is_sugar_ring_inside = (not is_metal_or_chelate) and (
                has_endo_o or any(rn in all_chair_ring_atoms or rn in haworth_ring_atoms for rn in cyc)
            )
            poly = [(nodes[rn]["x"], nodes[rn]["y"]) for rn in cyc]
            for rn in cyc:
                for ex in adj.get(rn, ()):
                    if ex in rset or atom_cycle_count.get(ex, 0) > 0:
                        continue
                    bd_ex = bmap_g.get((rn, ex))
                    if bd_ex is None or bd_ex.get("non_covalent") or float(bd_ex.get("order", 1.0)) < 1.0:
                        continue
                    nd_ex = nodes[ex]
                    el_ex = nd_ex["element"]
                    if el_ex in (0, 1) or _is_metal_el(el_ex):
                        continue
                    if nd_ex.get("node_type") in ("GenericNickname", "ExternalConnectionPoint", "Unspecified"):
                        continue
                    inside_poly, margin_pt = _point_in_polygon_with_margin((nd_ex["x"], nd_ex["y"]), poly)
                    if inside_poly and margin_pt >= 2.5:
                        inside_entry = {
                            "code": "exocyclic_inside_ring",
                            "ring_atom": rn,
                            "atom": ex,
                            "ring_size": clen,
                            "margin_pt": round(margin_pt, 2),
                        }
                        if is_sugar_ring_inside and el_ex in (6, 7, 8):
                            errors.append(inside_entry)
                        else:
                            warnings.append(inside_entry)

        # 2e. Verify every 5- or 6-membered ring double bond's rendered parallel stroke lies strictly INSIDE
        #     its containing ring (for fused bicyclics, inside EITHER containing 5/6-ring passes cleanly).
        chordless_rings_56: List[Tuple[List[str], Set[str]]] = []
        for r_idx_56, cyc in enumerate(rings_56):
            if r_idx_56 in bridged_ring_indices:
                continue
            rset = rings_56_sets[r_idx_56]
            clen = len(cyc)
            has_chord_r = False
            for ci in range(clen):
                u_c = cyc[ci]
                prev_c = cyc[(ci - 1) % clen]
                next_c = cyc[(ci + 1) % clen]
                for nb_c in adj.get(u_c, ()):
                    if nb_c in rset and nb_c not in (prev_c, next_c):
                        has_chord_r = True
                        break
                if has_chord_r:
                    break
            if not has_chord_r:
                chordless_rings_56.append((cyc, rset))

        if chordless_rings_56:
            adj_list_g: Dict[str, List[str]] = {k: list(v) for k, v in adj.items()}
            bond_orders_g: Dict[Tuple[str, str], float] = {}
            for bd_o in bonds:
                ov_g = float(bd_o.get("order", 1.0))
                bond_orders_g[(bd_o["b"], bd_o["e"])] = ov_g
                bond_orders_g[(bd_o["e"], bd_o["b"])] = ov_g
            for bd in bonds:
                ord_v = float(bd.get("order", 1.0))
                if abs(ord_v - 2.0) >= 0.2 and abs(ord_v - 1.5) >= 0.2:
                    continue
                u, v = bd["b"], bd["e"]
                if u not in nodes or v not in nodes:
                    continue
                containing = [cyc for cyc, rset in chordless_rings_56 if u in rset and v in rset]
                if not containing:
                    continue
                p1 = (nodes[u]["x"], nodes[u]["y"])
                p2 = (nodes[v]["x"], nodes[v]["y"])
                dx_d, dy_d = p2[0] - p1[0], p2[1] - p1[1]
                L_d = math.hypot(dx_d, dy_d)
                if L_d < 1e-5:
                    continue
                hint = _compute_double_side_hint(
                    ord_v,
                    str(bd.get("double_position", "")),
                    u,
                    v,
                    p1,
                    p2,
                    adj_list_g,
                    lambda nid: (nodes[nid]["x"], nodes[nid]["y"]),
                    bond_orders=bond_orders_g,
                )
                if abs(hint) < 0.5:
                    continue
                nx_d, ny_d = -dy_d / L_d, dx_d / L_d
                ox_d, oy_d = (nx_d, ny_d) if hint >= 0.0 else (-nx_d, -ny_d)
                mx_d, my_d = 0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1])
                inside_any = False
                for cyc in containing:
                    cx_r = sum(nodes[rn]["x"] for rn in cyc) / len(cyc)
                    cy_r = sum(nodes[rn]["y"] for rn in cyc) / len(cyc)
                    if (cx_r - mx_d) * ox_d + (cy_r - my_d) * oy_d > 0.0:
                        inside_any = True
                        break
                if not inside_any:
                    errors.append({
                        "code": "ring_double_bond_outside",
                        "bond_id": bd["id"],
                        "atoms": [u, v],
                        "double_position": bd.get("double_position", ""),
                    })

        # 2f. Reject unflipped right-facing substituent labels on left-attached terminal atoms
        #     (hard ERROR for clearly left-horizontal dx < -0.58*L; soft WARNING for borderline -0.58*L <= dx < -0.45*L)
        for nid, nd in nodes.items():
            lbl_t = str(nd.get("label_text") or "").strip()
            if not lbl_t or lbl_t not in _UNAMBIGUOUS_RIGHT_FACING_LABELS:
                continue
            nbs_l = [nb for nb in adj.get(nid, ()) if nb in nodes]
            if len(nbs_l) != 1:
                continue
            nbr_l = nodes[nbs_l[0]]
            dx_l = nd["x"] - nbr_l["x"]
            dy_l = nd["y"] - nbr_l["y"]
            len_l = math.hypot(dx_l, dy_l)
            if len_l <= 1e-6 or dx_l >= -0.45 * len_l:
                continue
            nt_l = str(nd.get("node_type") or "")
            just_l = str(nd.get("label_just") or "").strip().lower()
            # Native ChemDraw NodeType="Fragment" with Justification="Right" stores canonical unflipped text
            # and reverses visually in ChemDraw Desktop & vector_doc; non-Fragment labels or Left-justified
            # Fragments render backwards on the left side.
            if nt_l != "Fragment" or just_l == "left":
                ws_entry = {
                    "code": "wrong_side_group_label",
                    "node": nid,
                    "label": lbl_t,
                    "expected": resolve_chem_label(lbl_t, bond_dx=dx_l, bond_dy=dy_l).display_text,
                }
                if dx_l < -0.58 * len_l:
                    errors.append(ws_entry)
                else:
                    warnings.append(ws_entry)

        # 3. Non-bonded atom clearance (>= 0.50 BL)
        markush_stub_inner_atoms: Set[str] = set()
        for bd in bonds:
            if bool(bd.get("cb")):
                bu, bv = bd["b"], bd["e"]
                if len(adj.get(bu, ())) == 1 and len(adj.get(bv, ())) == 1:
                    for ep in (bu, bv):
                        if nodes[ep]["element"] == 6 and not nodes[ep].get("label"):
                            markush_stub_inner_atoms.add(ep)

        nids = sorted(nodes.keys())
        for i in range(len(nids)):
            a = nids[i]
            if a in markush_stub_inner_atoms:
                continue
            pa = (nodes[a]["x"], nodes[a]["y"])
            for j in range(i + 1, len(nids)):
                b = nids[j]
                if b in markush_stub_inner_atoms:
                    continue
                if b in adj[a]:
                    continue
                pb = (nodes[b]["x"], nodes[b]["y"])
                d_bl = math.hypot(pa[0] - pb[0], pa[1] - pb[1]) / bl
                if (
                    a in bridged_cage_atoms
                    and b in bridged_cage_atoms
                    and nodes[a]["element"] == 6
                    and nodes[b]["element"] == 6
                    and d_bl >= 0.44
                ):
                    # Canonical 3D bridged-cage perspective foreshortening (e.g. ChemDraw pointed-apex adamantane)
                    continue
                if d_bl < 0.48:
                    has_non_chair_bridge = (not chair_ring_edges) and (not haworth_ring_edges) and any(
                        cnt >= 2 for cnt in bond_cycle_count.values()
                    )
                    if d_bl >= 0.35 and (has_non_chair_bridge or (atom_cycle_count.get(a, 0) >= 2 and atom_cycle_count.get(b, 0) >= 2)):
                        warnings.append({"code": "tight_atom_clearance", "atoms": [a, b], "dist_bl": round(d_bl, 3)})
                    else:
                        errors.append({"code": "atom_collision", "atoms": [a, b], "dist_bl": round(d_bl, 3)})
                elif d_bl < 0.60:
                    warnings.append({"code": "tight_atom_clearance", "atoms": [a, b], "dist_bl": round(d_bl, 3)})

        # 4. Crossing bonds check (every interior crossing must be mutually recorded in CrossingBonds and distinct Z!)
        for i in range(len(bonds)):
            b1 = bonds[i]
            p1 = (nodes[b1["b"]]["x"], nodes[b1["b"]]["y"])
            p2 = (nodes[b1["e"]]["x"], nodes[b1["e"]]["y"])
            for j in range(i + 1, len(bonds)):
                b2 = bonds[j]
                if {b1["b"], b1["e"]} & {b2["b"], b2["e"]}:
                    continue
                p3 = (nodes[b2["b"]]["x"], nodes[b2["b"]]["y"])
                p4 = (nodes[b2["e"]]["x"], nodes[b2["e"]]["y"])
                if _seg_intersect_strict(p1, p2, p3, p4):
                    if b2["id"] not in b1["cb"] or b1["id"] not in b2["cb"]:
                        errors.append({"code": "unmarked_crossing", "bonds": [b1["id"], b2["id"]]})
                    if b1["z"] == b2["z"]:
                        errors.append({"code": "crossing_equal_z", "bonds": [b1["id"], b2["id"]]})
                    k1 = tuple(sorted((b1["b"], b1["e"])))
                    k2 = tuple(sorted((b2["b"], b2["e"])))
                    # Verify foreground vs background Z depth matches 3D chair perspective!
                    if k1 in chair_bold_edges and k2 not in chair_ring_edges:
                        if b1["z"] <= b2["z"]:
                            errors.append({"code": "crossing_wrong_z_order", "front": b1["id"], "rear": b2["id"]})
                    elif k2 in chair_bold_edges and k1 not in chair_ring_edges:
                        if b2["z"] <= b1["z"]:
                            errors.append({"code": "crossing_wrong_z_order", "front": b2["id"], "rear": b1["id"]})
                    elif k1 in chair_o5c5_edges and k2 in chair_exo_c23:
                        if b2["z"] <= b1["z"]:
                            errors.append({"code": "crossing_wrong_z_order", "front": b2["id"], "rear": b1["id"]})
                    elif k2 in chair_o5c5_edges and k1 in chair_exo_c23:
                        if b1["z"] <= b2["z"]:
                            errors.append({"code": "crossing_wrong_z_order", "front": b1["id"], "rear": b2["id"]})

        # 5. Check multi-character atom/superatom label bboxes vs non-incident bonds in same fragment
        for nid, nd in nodes.items():
            all_atom_nodes[nid] = (nd["x"], nd["y"])
        frag_rects = [(o, r, t) for o, r, t in all_label_rects if o in nodes]
        for owner_id, rect, txt in frag_rects:
            if len(txt) < 2:
                continue
            inset_rect = (rect[0] + 1.0, rect[1] + 1.0, rect[2] - 1.0, rect[3] - 1.0)
            for bd in bonds:
                if owner_id in (bd["b"], bd["e"]):
                    continue
                p1 = (nodes[bd["b"]]["x"], nodes[bd["b"]]["y"])
                p2 = (nodes[bd["e"]]["x"], nodes[bd["e"]]["y"])
                if _seg_intersects_rect(p1, p2, inset_rect):
                    errors.append({"code": "label_bond_overlap", "label": txt, "node": owner_id, "bond": bd["id"]})

    # 6. Check standalone page-level <t> captions too (including inside <group>)
    standalone_captions: List[Dict[str, Any]] = []
    for t in _collect_top_texts(page):
        tx, ty = _parse_xy(t.attrib.get("p"))
        just = t.attrib.get("Justification", t.attrib.get("LabelJustification", "Left"))
        rect_t, txt = _rect_from_t_elem(t, tx, ty, just, default_size)
        if txt:
            cap_id = f"cap_{t.attrib.get('id', '')}"
            all_label_rects.append((cap_id, rect_t, txt))
            s_elems_c = [se for se in t.findall(".//s") if (se.text or "").strip()]
            norm_s = [se for se in s_elems_c if (int(se.attrib.get("face", "0")) & 96) not in (32, 64)]
            use_s = norm_s if norm_s else s_elems_c
            if use_s:
                tot_ch = sum(len((se.text or "").strip()) for se in use_s) or 1
                sz_c = sum(float(se.attrib.get("size", default_size)) * len((se.text or "").strip()) for se in use_s) / tot_ch
                bold_ch = sum(len((se.text or "").strip()) for se in use_s if (int(se.attrib.get("face", "0")) & 1))
                bold_c = (bold_ch / tot_ch) >= 0.5
            else:
                sz_c = default_size
                bold_c = False
            txt_clean = txt.strip()
            standalone_captions.append({
                "id": cap_id,
                "text": txt_clean,
                "tx": tx,
                "ty": ty,
                "rect": rect_t,
                "xmid": 0.5 * (rect_t[0] + rect_t[2]),
                "ymid": 0.5 * (rect_t[1] + rect_t[3]),
                "n_lines": len([ln for ln in txt_clean.splitlines() if ln.strip()]) or 1,
                "size": sz_c,
                "bold": bold_c,
            })

    # 6-peer. Soft WARNING when horizontally parallel peer captions in the same tier mix font size or bold/regular
    def _is_peer_style_candidate(cap_d: Dict[str, Any]) -> bool:
        t_s = cap_d["text"]
        if len(t_s) <= 2:
            return False
        if re.match(r"^[\(\[]?[a-zA-Z0-9][\)\]]?$", t_s):
            return False
        if re.match(r"^[+\-\u2212\u2021\u2020\*\s]+$", t_s):
            return False
        return True

    peer_cands = [c for c in standalone_captions if _is_peer_style_candidate(c)]
    for pi in range(len(peer_cands)):
        c1 = peer_cands[pi]
        r1 = c1["rect"]
        for pj in range(pi + 1, len(peer_cands)):
            c2 = peer_cands[pj]
            if c1["n_lines"] != c2["n_lines"]:
                continue
            if abs(c1["ty"] - c2["ty"]) >= 18.0 or abs(c1["ymid"] - c2["ymid"]) >= 18.0:
                continue
            r2 = c2["rect"]
            # Require strict horizontal separation (h_gap > 0) so vertically stacked title + subtitle pairs never fire
            h_gap = max(0.0, r1[0] - r2[2], r2[0] - r1[2])
            if h_gap <= 0.0 or abs(c1["xmid"] - c2["xmid"]) >= 160.0:
                continue
            ds = abs(c1["size"] - c2["size"])
            if (0.3 < ds <= 2.5) or (c1["bold"] != c2["bold"] and ds <= 2.5):
                warnings.append({
                    "code": "inconsistent_peer_text_style",
                    "items": [
                        {"id": c1["id"], "text": c1["text"], "size": round(c1["size"], 2), "bold": c1["bold"]},
                        {"id": c2["id"], "text": c2["text"], "size": round(c2["size"], 2), "bold": c2["bold"]},
                    ],
                })

    # 6a. Page-boundary overflow guard: every text/caption bbox must stay inside page bounds (1.0 pt tolerance)
    page_bounds: Optional[Tuple[float, float, float, float]] = None
    if "Width" in page.attrib and "Height" in page.attrib:
        try:
            pw_v = float(page.attrib["Width"])
            ph_v = float(page.attrib["Height"])
            if pw_v > 0.0 and ph_v > 0.0:
                page_bounds = (0.0, 0.0, pw_v, ph_v)
        except ValueError:
            page_bounds = None
    if page_bounds is None and "BoundingBox" in page.attrib:
        parts_pbb = page.attrib["BoundingBox"].strip().split()
        if len(parts_pbb) >= 4:
            try:
                bx0_p, by0_p, bx1_p, by1_p = (
                    float(parts_pbb[0]),
                    float(parts_pbb[1]),
                    float(parts_pbb[2]),
                    float(parts_pbb[3]),
                )
                if bx1_p > bx0_p and by1_p > by0_p:
                    page_bounds = (bx0_p, by0_p, bx1_p, by1_p)
            except ValueError:
                page_bounds = None
    if page_bounds is None and root_bbox is not None and root_bbox[2] > root_bbox[0] and root_bbox[3] > root_bbox[1]:
        page_bounds = root_bbox

    if page_bounds is not None:
        px0_b, py0_b, px1_b, py1_b = page_bounds
        tol_b = 1.0
        for oid, (rx0, ry0, rx1, ry1), txt in all_label_rects:
            if rx0 < px0_b - tol_b or rx1 > px1_b + tol_b or ry0 < py0_b - tol_b or ry1 > py1_b + tol_b:
                errors.append({
                    "code": "text_overflows_page",
                    "id": oid,
                    "text": txt,
                    "rect": [round(rx0, 2), round(ry0, 2), round(rx1, 2), round(ry1, 2)],
                    "page_bounds": [round(px0_b, 2), round(py0_b, 2), round(px1_b, 2), round(py1_b, 2)],
                })

    # 6b. Check curved <arrow AngularSize=...> circle radius consistency and interior label crossings
    atom_label_rects = [
        (oid, rect, txt, all_atom_nodes[oid])
        for oid, rect, txt in all_label_rects
        if oid in all_atom_nodes
    ]
    for arr_el in _collect_tag_elems(page, "arrow"):
        if "AngularSize" not in arr_el.attrib or "Center3D" not in arr_el.attrib:
            continue
        tx_a, ty_a = _parse_xy(arr_el.attrib.get("Tail3D"))
        hx_a, hy_a = _parse_xy(arr_el.attrib.get("Head3D"))
        cx_a, cy_a = _parse_xy(arr_el.attrib.get("Center3D"))
        ang_val = float(arr_el.attrib["AngularSize"])
        r_tail = math.hypot(tx_a - cx_a, ty_a - cy_a)
        r_head = math.hypot(hx_a - cx_a, hy_a - cy_a)
        if "MajorAxisEnd3D" in arr_el.attrib and "MinorAxisEnd3D" in arr_el.attrib:
            mx_a, my_a = _parse_xy(arr_el.attrib["MajorAxisEnd3D"])
            nx_a, ny_a = _parse_xy(arr_el.attrib["MinorAxisEnd3D"])
            r_maj = math.hypot(mx_a - cx_a, my_a - cy_a)
            r_min = math.hypot(nx_a - cx_a, ny_a - cy_a)
            if abs(r_maj - r_min) <= 2.0:
                r_ref = 0.5 * (r_maj + r_min)
                tol = max(3.0, 0.08 * max(r_ref, 1.0))
                if max(abs(r_tail - r_ref), abs(r_head - r_ref), abs(r_tail - r_head)) > tol:
                    errors.append({
                        "code": "arc_radius_inconsistent",
                        "arrow_id": arr_el.attrib.get("id", ""),
                        "r_tail": round(r_tail, 2),
                        "r_head": round(r_head, 2),
                        "r_ref": round(r_ref, 2),
                    })
        else:
            mx_a, my_a = cx_a + r_tail, cy_a
            nx_a, ny_a = cx_a, cy_a + r_tail
            tol = max(3.0, 0.08 * max(r_tail, r_head, 1.0))
            if abs(r_tail - r_head) > tol:
                errors.append({
                    "code": "arc_radius_inconsistent",
                    "arrow_id": arr_el.attrib.get("id", ""),
                    "r_tail": round(r_tail, 2),
                    "r_head": round(r_head, 2),
                })

        ax_v, ay_v = mx_a - cx_a, my_a - cy_a
        bx_v, by_v = nx_a - cx_a, ny_a - cy_a
        det = ax_v * by_v - ay_v * bx_v
        if abs(det) > 1e-6:
            t0 = math.atan2((-(tx_a - cx_a) * ay_v + (ty_a - cy_a) * ax_v) / det, ((tx_a - cx_a) * by_v - (ty_a - cy_a) * bx_v) / det)
            t1 = math.atan2((-(hx_a - cx_a) * ay_v + (hy_a - cy_a) * ax_v) / det, ((hx_a - cx_a) * by_v - (hy_a - cy_a) * bx_v) / det)
            want_signed = math.radians(-ang_val if det > 0 else ang_val)
            d_pos = (t1 - t0) % (2.0 * math.pi)
            d_neg = d_pos - 2.0 * math.pi
            dt = d_pos if abs(d_pos - want_signed) <= abs(d_neg - want_signed) else d_neg
            n_arc_steps = 16
            arc_pts = [
                (
                    cx_a + ax_v * math.cos(t0 + dt * (k / float(n_arc_steps))) + bx_v * math.sin(t0 + dt * (k / float(n_arc_steps))),
                    cy_a + ay_v * math.cos(t0 + dt * (k / float(n_arc_steps))) + by_v * math.sin(t0 + dt * (k / float(n_arc_steps))),
                )
                for k in range(n_arc_steps + 1)
            ]
            for oid, rect, txt, (ax_n, ay_n) in atom_label_rects:
                if min(math.hypot(ax_n - tx_a, ay_n - ty_a), math.hypot(ax_n - hx_a, ay_n - hy_a)) < 0.75 * bl:
                    continue
                inset_rect = (rect[0] + 1.0, rect[1] + 1.0, rect[2] - 1.0, rect[3] - 1.0)
                if inset_rect[2] <= inset_rect[0] or inset_rect[3] <= inset_rect[1]:
                    continue
                if any(_seg_intersects_rect(arc_pts[k], arc_pts[k + 1], inset_rect) for k in range(2, n_arc_steps - 2)):
                    errors.append({
                        "code": "arc_label_overlap",
                        "arrow_id": arr_el.attrib.get("id", ""),
                        "label": txt,
                        "node": oid,
                    })

    # 7. All pairs of explicit/atom label bboxes must not overlap (and warn on < 1.5 pt margin)
    for i in range(len(all_label_rects)):
        id1, r1, t1 = all_label_rects[i]
        for j in range(i + 1, len(all_label_rects)):
            id2, r2, t2 = all_label_rects[j]
            clr_pt = _rect_clearance(r1, r2)
            if clr_pt < 0.0:
                errors.append({
                    "code": "label_collision",
                    "items": [{"id": id1, "text": t1}, {"id": id2, "text": t2}],
                })
            elif clr_pt < 1.5:
                warnings.append({
                    "code": "tight_label_clearance",
                    "items": [{"id": id1, "text": t1}, {"id": id2, "text": t2}],
                    "clearance_pt": round(clr_pt, 2),
                })

    # 8. Anti-shortcut lint: floating punctuation text (':', '•', '·', '••') placed right next to an atom
    # instead of native ChemDraw SymbolType='LonePair' / 'Electron' or Mol.decorate(site, 'lone_pair'|'radical'|'carbene').
    _PSEUDO_ELECTRON_TEXTS = {":", "\u2022", "\u00b7", "\u2022\u2022", "\u00b7\u00b7", ".."}
    page_atom_pts: List[Tuple[float, float]] = [
        _parse_xy(n_el.attrib.get("p"))
        for frag_el in page.findall("fragment")
        for n_el in frag_el.findall("n")
        if "p" in n_el.attrib
    ]
    for t_el in page.findall("t"):
        t_txt = "".join(s.text or "" for s in t_el.findall("s")).strip()
        if t_txt not in _PSEUDO_ELECTRON_TEXTS or "p" not in t_el.attrib:
            continue
        tx_p, ty_p = _parse_xy(t_el.attrib.get("p"))
        near_atom = any(
            math.hypot(tx_p - ax_p, ty_p - ay_p) <= 0.85 * bl
            for ax_p, ay_p in page_atom_pts
        )
        if near_atom:
            warnings.append({
                "code": "text_pseudo_electronic_symbol",
                "text": t_txt,
                "id": t_el.attrib.get("id", ""),
                "hint": "Use native SymbolType='LonePair'/'Electron' or Mol.decorate(site, 'lone_pair'|'radical'|'carbene') instead of floating punctuation text.",
            })
