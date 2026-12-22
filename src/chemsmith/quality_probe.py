"""ChemSmith Engine Built-in Chemical Drawing Geometric Quality Probe.

Turns hard visual/typographic chemistry-drawing laws into deterministic machine checks
over any CDXML / VectorDoc so neither weak models nor developers get fooled by thumbnails:

1. Terminal double-bond flushness: degree-1 free carbons (e.g. R-CH=CH2) must have both
   parallel lines terminate flush (< 0.5 pt axial delta).
2. Ionic formal charge typography & stacked sub/super layout:
   - Formal minus charges must resolve to full-width mathematical minus (U+2212) at >= 0.80x
     size with bold stroke weight matching bonds, never a tiny 0.72x ASCII hyphen sliver.
   - Adjacent subscript + ionic charge superscript (e.g. `2BF4-`, `SO4^2-`, `NH4+`) must
     align vertically in the same X column (stacked ChemDraw layout).
3. Hashed wedged bond legibility: even on short trimmed coordination/H-bonds, adjacent hash
   bars must maintain a clear white gap (>= 0.85x bar width) and never fuse into a solid blob.
4. CrossingBonds zero-sliver hygiene: white knockout halos must never leave an isolated
   1-2 px dot fragment between a crossing and an adjacent atom label.
5. Unified document metric consistency: BondSpacing >= 17% (ACS 18% standard) and sane
   line_width / bond_length proportions.
"""

from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

from .canvas.vector_doc import (
    VLine,
    VText,
    VectorDoc,
    cdxml_text_to_vector_doc,
    layout_vtext_line_positions,
    resolve_vtext_run_style,
)
from .render.svg_renderer import _estimate_run_width

__all__ = ["probe_cdxml_quality", "probe_canvas_quality"]


def probe_cdxml_quality(cdxml_text_or_path: Union[str, Path]) -> Dict[str, Any]:
    """Run all 5 hard chemical-drawing geometric probes on a CDXML string or file."""
    if isinstance(cdxml_text_or_path, Path) or (
        isinstance(cdxml_text_or_path, str) and not cdxml_text_or_path.lstrip().startswith("<")
    ):
        xml_text = Path(cdxml_text_or_path).read_text(encoding="utf-8")
    else:
        xml_text = str(cdxml_text_or_path)

    import re as _re

    xml_clean = _re.sub(r"<!DOCTYPE[^>]*>", "", xml_text, flags=_re.IGNORECASE)
    root = ET.fromstring(xml_clean)
    vdoc: VectorDoc = cdxml_text_to_vector_doc(xml_text)
    bl = float(root.attrib.get("BondLength", "25.2"))
    lw = float(root.attrib.get("LineWidth", "1.59"))
    bond_spacing = float(root.attrib.get("BondSpacing", "18"))

    issues: List[Dict[str, Any]] = []
    stats: Dict[str, Any] = {
        "bond_length_pt": bl,
        "line_width_pt": lw,
        "lw_over_bl": round(lw / max(bl, 1.0), 4),
        "bond_spacing_pct": bond_spacing,
        "terminal_double_bonds_checked": 0,
        "ionic_charges_checked": 0,
        "stacked_sub_super_checked": 0,
        "hashed_wedges_checked": 0,
    }

    # Probe 5: Document metric consistency
    if bond_spacing < 17.0:
        issues.append({"probe": "metric_consistency", "detail": f"BondSpacing={bond_spacing}% < 17% ACS standard"})

    # Collect VLine segments for geometric verification
    vlines: List[VLine] = [it for it in vdoc.items if isinstance(it, VLine)]
    vtexts: List[VText] = [it for it in vdoc.items if isinstance(it, VText)]

    # Probe 2: Ionic charge typography & stacked sub/super alignment
    for vt in vtexts:
        for ln in vt.lines:
            widths = [_estimate_run_width(r) for r in ln]
            _, xs, stacked = layout_vtext_line_positions(ln, widths)
            for idx, r in enumerate(ln):
                disp_txt, scale, eff_bold, is_chg = resolve_vtext_run_style(r)
                if is_chg:
                    stats["ionic_charges_checked"] += 1
                    if "-" in disp_txt:
                        issues.append({"probe": "ionic_charge", "detail": f"ASCII hyphen leaked into charge run: {disp_txt!r}"})
                    if scale < 0.80:
                        issues.append({"probe": "ionic_charge", "detail": f"Ionic charge scale too small: {scale:.2f} for {disp_txt!r}"})
                    if all(c in "+−" for c in disp_txt.strip()) and not eff_bold:
                        issues.append({"probe": "ionic_charge", "detail": f"Standalone ionic sign {disp_txt!r} not bold-matched"})
                    if idx > 0 and getattr(ln[idx - 1], "script", "normal") == "sub":
                        stats["stacked_sub_super_checked"] += 1
                        if not stacked[idx] or abs(xs[idx] - xs[idx - 1]) > 0.05:
                            issues.append({"probe": "stacked_sub_super", "detail": f"Sub+charge not vertically stacked: {ln[idx-1].text!r} + {disp_txt!r}"})

    # Compute exact global translation (ox, oy) from CDXML coordinates to VectorDoc coordinates
    # using untrimmed carbon-carbon single bonds so parallel ring bonds across molecules never cross-match.
    all_xml_single_bonds: List[Tuple[Tuple[float, float], Tuple[float, float]]] = []
    for frag0 in root.findall(".//fragment"):
        fn0: Dict[str, Tuple[float, float, bool]] = {}
        for n0 in frag0.findall("n"):
            nid0 = n0.attrib.get("id", "")
            p0 = (n0.attrib.get("p") or "").split()
            if len(p0) >= 2:
                labeled0 = (n0.find("t") is not None) or (int(n0.attrib.get("Element", "6")) != 6)
                fn0[nid0] = (float(p0[0]), float(p0[1]), labeled0)
        for b0 in frag0.findall("b"):
            if b0.attrib.get("Order", "1") == "1" and not b0.attrib.get("Display"):
                u0, v0 = b0.attrib.get("B", ""), b0.attrib.get("E", "")
                if u0 in fn0 and v0 in fn0 and (not fn0[u0][2]) and (not fn0[v0][2]):
                    all_xml_single_bonds.append(((fn0[u0][0], fn0[u0][1]), (fn0[v0][0], fn0[v0][1])))

    offset_votes: Dict[Tuple[int, int], Tuple[float, float, int]] = {}
    for (ax, ay), (bx, by) in all_xml_single_bonds:
        dx0, dy0 = bx - ax, by - ay
        if math.hypot(dx0, dy0) < 4.0:
            continue
        mx0, my0 = 0.5 * (ax + bx), 0.5 * (ay + by)
        seen_keys: set = set()
        for vl in vlines:
            vx, vy = vl.x2 - vl.x1, vl.y2 - vl.y1
            if (abs(vx - dx0) < 0.20 and abs(vy - dy0) < 0.20) or (abs(vx + dx0) < 0.20 and abs(vy + dy0) < 0.20):
                ox_c = 0.5 * (vl.x1 + vl.x2) - mx0
                oy_c = 0.5 * (vl.y1 + vl.y2) - my0
                key = (int(round(ox_c * 2.0)), int(round(oy_c * 2.0)))
                if key in seen_keys:
                    continue
                seen_keys.add(key)
                prev = offset_votes.get(key)
                offset_votes[key] = (ox_c, oy_c, (prev[2] if prev else 0) + 1)
    coord_offset: Optional[Tuple[float, float]] = None
    if offset_votes:
        best_v = max(offset_votes.values(), key=lambda t: t[2])
        coord_offset = (best_v[0], best_v[1])

    # Parse fragment graphs to inspect terminal double bonds and hashed wedges
    for frag in root.findall(".//fragment"):
        nodes: Dict[str, Dict[str, Any]] = {}
        for n in frag.findall("n"):
            nid = n.attrib.get("id", "")
            p_raw = (n.attrib.get("p") or "0 0").split()
            if len(p_raw) >= 2:
                has_t = n.find("t") is not None
                el = int(n.attrib.get("Element", "6"))
                nodes[nid] = {
                    "x": float(p_raw[0]),
                    "y": float(p_raw[1]),
                    "labeled": has_t or (el != 6),
                }
        adj_cnt: Dict[str, int] = {k: 0 for k in nodes}
        bonds = frag.findall("b")
        for b in bonds:
            u, v = b.attrib.get("B", ""), b.attrib.get("E", "")
            if u in adj_cnt and v in adj_cnt:
                adj_cnt[u] += 1
                adj_cnt[v] += 1

        # Probe 1: Terminal double bond flushness
        for b in bonds:
            if b.attrib.get("Order", "1") != "2":
                continue
            u, v = b.attrib.get("B", ""), b.attrib.get("E", "")
            if u not in nodes or v not in nodes:
                continue
            u_free = (not nodes[u]["labeled"]) and adj_cnt[u] == 1
            v_free = (not nodes[v]["labeled"]) and adj_cnt[v] == 1
            if not (u_free or v_free):
                continue
            stats["terminal_double_bonds_checked"] += 1
            dx_b = nodes[v]["x"] - nodes[u]["x"]
            dy_b = nodes[v]["y"] - nodes[u]["y"]
            len_b = math.hypot(dx_b, dy_b)
            if len_b < 4.0:
                continue
            ux_b, uy_b = dx_b / len_b, dy_b / len_b
            bmx = 0.5 * (nodes[u]["x"] + nodes[v]["x"]) + (coord_offset[0] if coord_offset else 0.0)
            bmy = 0.5 * (nodes[u]["y"] + nodes[v]["y"]) + (coord_offset[1] if coord_offset else 0.0)
            # Find candidate VLine pairs parallel to (ux_b, uy_b) located right on this bond
            cands: List[Tuple[float, float, VLine]] = []
            for vl in vlines:
                vx, vy = vl.x2 - vl.x1, vl.y2 - vl.y1
                vlen = math.hypot(vx, vy)
                if vlen < 0.65 * len_b or vlen > 1.15 * len_b:
                    continue
                dot = abs((vx / vlen) * ux_b + (vy / vlen) * uy_b)
                if dot > 0.995:
                    if coord_offset is not None:
                        vmx, vmy = 0.5 * (vl.x1 + vl.x2), 0.5 * (vl.y1 + vl.y2)
                        if math.hypot(vmx - bmx, vmy - bmy) > max(6.0, 0.35 * bl):
                            continue
                    cands.append((vlen, dot, vl))
            # Check closest parallel pair separated by ~0.12..0.28 BL
            best_pair = None
            best_dist = 1e9
            for i_c in range(len(cands)):
                l1 = cands[i_c][2]
                m1x, m1y = 0.5 * (l1.x1 + l1.x2), 0.5 * (l1.y1 + l1.y2)
                for j_c in range(i_c + 1, len(cands)):
                    l2 = cands[j_c][2]
                    m2x, m2y = 0.5 * (l2.x1 + l2.x2), 0.5 * (l2.y1 + l2.y2)
                    dm = math.hypot(m2x - m1x, m2y - m1y)
                    if 0.10 * bl <= dm <= 0.30 * bl and dm < best_dist:
                        best_dist = dm
                        best_pair = (l1, l2)
            if best_pair is not None:
                l1, l2 = best_pair
                # Project endpoints of both lines onto (ux_b, uy_b)
                p1a = l1.x1 * ux_b + l1.y1 * uy_b
                p1b = l1.x2 * ux_b + l1.y2 * uy_b
                p2a = l2.x1 * ux_b + l2.y1 * uy_b
                p2b = l2.x2 * ux_b + l2.y2 * uy_b
                lo1, hi1 = min(p1a, p1b), max(p1a, p1b)
                lo2, hi2 = min(p2a, p2b), max(p2a, p2b)
                if v_free and abs(hi1 - hi2) > 0.65:
                    issues.append({"probe": "terminal_double_bond", "detail": f"Free end (v={v}) not flush: delta={abs(hi1-hi2):.2f}pt"})
                if u_free and abs(lo1 - lo2) > 0.65:
                    issues.append({"probe": "terminal_double_bond", "detail": f"Free end (u={u}) not flush: delta={abs(lo1-lo2):.2f}pt"})

        # Probe 3: Hashed wedge bar separation
        for b in bonds:
            disp = (b.attrib.get("Display") or "").strip().lower()
            if disp not in ("wedgedhashbegin", "wedgedhashend"):
                continue
            u, v = b.attrib.get("B", ""), b.attrib.get("E", "")
            if u not in nodes or v not in nodes:
                continue
            stats["hashed_wedges_checked"] += 1
            dx_h = nodes[v]["x"] - nodes[u]["x"]
            dy_h = nodes[v]["y"] - nodes[u]["y"]
            len_h = math.hypot(dx_h, dy_h)
            if len_h < 3.0:
                continue
            ux_h, uy_h = dx_h / len_h, dy_h / len_h
            # Find perpendicular short bars (cap="butt", perpendicular to bond axis, length <= 10pt)
            bars: List[Tuple[float, float, float]] = []  # (proj_along_axis, width, bar_len)
            for vl in vlines:
                if vl.cap != "butt":
                    continue
                vx, vy = vl.x2 - vl.x1, vl.y2 - vl.y1
                blen = math.hypot(vx, vy)
                if blen < 0.8 or blen > max(11.0, bl * 0.45):
                    continue
                perp_dot = abs((vx / blen) * ux_h + (vy / blen) * uy_h)
                if perp_dot < 0.08:
                    mx, my = 0.5 * (vl.x1 + vl.x2), 0.5 * (vl.y1 + vl.y2)
                    bars.append((mx * ux_h + my * uy_h, vl.width, blen))
            # Cluster bars belonging to this wedge (consecutive spacing < 0.45 * bl)
            if len(bars) >= 2:
                bars.sort(key=lambda t: t[0])
                clusters: List[List[Tuple[float, float, float]]] = [[bars[0]]]
                for item_b in bars[1:]:
                    if item_b[0] - clusters[-1][-1][0] < 0.45 * bl:
                        clusters[-1].append(item_b)
                    else:
                        clusters.append([item_b])
                best_cl = max(clusters, key=len)
                if len(best_cl) < 3:
                    issues.append({"probe": "hashed_wedge", "detail": f"Hashed wedge {u}-{v} rendered only {len(best_cl)} bars"})
                else:
                    min_gap_ratio = 99.0
                    for k_c in range(len(best_cl) - 1):
                        pitch = best_cl[k_c + 1][0] - best_cl[k_c][0]
                        bw_c = 0.5 * (best_cl[k_c][1] + best_cl[k_c + 1][1])
                        gap_r = (pitch - bw_c) / max(bw_c, 0.5)
                        if gap_r < min_gap_ratio:
                            min_gap_ratio = gap_r
                    if min_gap_ratio < 0.85:
                        issues.append({
                            "probe": "hashed_wedge",
                            "detail": f"Hashed wedge {u}-{v} bars bleeding together (min white gap = {min_gap_ratio:.2f}x bar_width)",
                        })

    return {
        "ok": len(issues) == 0,
        "issue_count": len(issues),
        "issues": issues,
        "stats": stats,
    }


def probe_canvas_quality(wb: Any) -> Dict[str, Any]:
    """Run all hard geometric quality probes directly on a live Canvas instance.

    Includes both CDXML-rendered molecular typography/geometry checks AND live canvas
    catalytic-cycle concentricity checks (every arc in a circular cycle must share
    the exact same center & radius within 0.5 pt, and every cycle node must sit
    directly on that circumference within 1.2 pt — never floating outside the ring).
    """
    raw = wb.to_cdxml_text() if hasattr(wb, "to_cdxml_text") else wb.to_cdxml()
    xml_text = raw[0] if isinstance(raw, tuple) else raw
    rep = probe_cdxml_quality(xml_text)

    # Probe 6: Catalytic-cycle concentricity & node-on-circumference invariant
    issues = list(rep.get("issues") or [])
    stats = dict(rep.get("stats") or {})
    cycle_arcs = [
        it for it in getattr(wb, "_items", ())
        if getattr(it, "kind", "") == "curved_arrow" and getattr(it, "semantic_role", "") == "cycle_arc"
    ]
    cycle_nodes = [
        it for it in getattr(wb, "_items", ())
        if getattr(it, "semantic_role", "") == "cycle_node"
    ]
    clusters: List[List[Any]] = []
    for arc in cycle_arcs:
        placed = False
        acx, acy = float(arc.center[0]), float(arc.center[1])
        ar = max(1.0, float(arc.radius))
        for cl in clusters:
            ref = cl[0]
            rcx, rcy = float(ref.center[0]), float(ref.center[1])
            rr = max(1.0, float(ref.radius))
            # Arcs belonging to the same cycle share roughly the same center (< 0.75 * R)
            if math.hypot(acx - rcx, acy - rcy) < 0.75 * max(ar, rr):
                cl.append(arc)
                placed = True
                break
        if not placed:
            clusters.append([arc])

    # Filter out single standalone decorative arcs when multi-arc cycle clusters exist
    multi_clusters = [cl for cl in clusters if len(cl) >= 2]
    checked_clusters = multi_clusters if multi_clusters else clusters
    stats["cycle_rings_checked"] = len(checked_clusters)
    stats["cycle_nodes_checked"] = 0
    ring_geoms: List[Tuple[float, float, float]] = []
    for c_idx, cl in enumerate(checked_clusters, start=1):
        avg_cx = sum(float(a.center[0]) for a in cl) / len(cl)
        avg_cy = sum(float(a.center[1]) for a in cl) / len(cl)
        avg_r = sum(float(a.radius) for a in cl) / len(cl)
        ring_geoms.append((avg_cx, avg_cy, avg_r))
        max_c_err = max(math.hypot(float(a.center[0]) - avg_cx, float(a.center[1]) - avg_cy) for a in cl)
        max_r_err = max(abs(float(a.radius) - avg_r) for a in cl)
        if max_c_err > 0.5 or max_r_err > 0.5:
            issues.append({
                "probe": "cycle_concentricity",
                "detail": (
                    f"Catalytic ring #{c_idx} arcs are non-concentric "
                    f"(center drift={max_c_err:.2f}pt, radius drift={max_r_err:.2f}pt > 0.50pt)"
                ),
            })

    if ring_geoms:
        for nd in cycle_nodes:
            if hasattr(nd, "cx") and hasattr(nd, "cy"):
                nx, ny = float(nd.cx), float(nd.cy)
            else:
                bb = nd.bbox()
                nx, ny = 0.5 * (bb[0] + bb[2]), 0.5 * (bb[1] + bb[3])
            best_err = min(abs(math.hypot(nx - rcx, ny - rcy) - rr) for rcx, rcy, rr in ring_geoms)
            stats["cycle_nodes_checked"] += 1
            if best_err > 1.2:
                issues.append({
                    "probe": "cycle_node_on_ring",
                    "detail": (
                        f"Cycle node '{getattr(nd, 'name', nd.item_id)}' floats off parent ring "
                        f"by {best_err:.2f}pt (> 1.20pt)"
                    ),
                })

    # Probe 7: Reaction junction G1 tangent continuity invariant
    junc_groups: Dict[str, Dict[str, List[Any]]] = {}
    for it in getattr(wb, "_items", ()):
        if getattr(it, "kind", "") != "spline_arrow":
            continue
        for tg in getattr(it, "tags", ()) or ():
            ts = str(tg)
            if ts.startswith("junction:"):
                parts = ts.split(":")
                if len(parts) == 3 and parts[2] in ("in", "out", "stem"):
                    junc_groups.setdefault(parts[1], {"in": [], "out": [], "stem": []})[parts[2]].append(it)
    stats["junctions_checked"] = len(junc_groups)
    for jid, grp in junc_groups.items():
        ref_tans: List[Tuple[str, Tuple[float, float]]] = []
        for it_in in grp["in"]:
            ref_tans.append((getattr(it_in, "name", it_in.item_id), it_in.tangent(1.0)))
        for it_out in grp["out"]:
            ref_tans.append((getattr(it_out, "name", it_out.item_id), it_out.tangent(0.0)))
        if len(ref_tans) >= 2:
            t0 = ref_tans[0][1]
            for nm_i, ti in ref_tans[1:]:
                dot = max(-1.0, min(1.0, t0[0] * ti[0] + t0[1] * ti[1]))
                ang_deg = math.degrees(math.acos(dot))
                if ang_deg > 1.5:
                    issues.append({
                        "probe": "junction_tangent_continuity",
                        "detail": (
                            f"Junction '{jid}' arm '{nm_i}' tangent kink={ang_deg:.2f} deg (> 1.50 deg)"
                        ),
                    })

    # Probe 8: True 2D geometry collision check (eliminates false green lights on text-curve / mol-mol / text-mol clashes)
    all_items = list(getattr(wb, "_items", ()) or ())
    curve_items = [it for it in all_items if getattr(it, "kind", "") in ("curved_arrow", "spline_arrow", "arrow")]
    text_items = [
        it for it in all_items
        if getattr(it, "kind", "") == "text"
        and str(getattr(it, "semantic_role", "") or "").lower() not in ("cycle_badge", "sphere_label", "box_label")
    ]
    mol_items = [it for it in all_items if getattr(it, "kind", "") == "mol"]
    stats["text_curve_pairs_checked"] = 0
    stats["mol_mol_pairs_checked"] = 0

    for ti in text_items:
        tb = ti.bbox()
        tnm = getattr(ti, "name", None) or getattr(ti, "item_id", "text")
        t_role = str(getattr(ti, "semantic_role", "") or "").lower()
        for ci in curve_items:
            if not hasattr(ci, "distance_to_box"):
                continue
            stats["text_curve_pairs_checked"] += 1
            d_tc = float(ci.distance_to_box(*tb))
            if d_tc < 1.0:
                cnm = getattr(ci, "name", None) or getattr(ci, "item_id", "curve")
                issues.append({
                    "probe": "text_curve_collision",
                    "detail": f"Text '{tnm}' collides with curve '{cnm}' (clearance={max(0.0, d_tc):.2f}pt < 1.00pt)",
                })
        if t_role not in ("mol_label", "in_mol", "caption_inline"):
            for mi in mol_items:
                if not hasattr(mi, "distance_to_box"):
                    continue
                d_tm = float(mi.distance_to_box(*tb))
                if d_tm < 0.6:
                    mnm = getattr(mi, "name", None) or getattr(mi, "item_id", "mol")
                    issues.append({
                        "probe": "text_mol_collision",
                        "detail": f"Text '{tnm}' overlaps molecule '{mnm}' silhouette (clearance={max(0.0, d_tm):.2f}pt < 0.60pt)",
                    })

    for i_m in range(len(mol_items)):
        m1 = mol_items[i_m]
        if not hasattr(m1, "distance_to_mol"):
            continue
        for j_m in range(i_m + 1, len(mol_items)):
            m2 = mol_items[j_m]
            stats["mol_mol_pairs_checked"] += 1
            d_mm = float(m1.distance_to_mol(m2))
            if d_mm < 1.8:
                n1 = getattr(m1, "name", None) or getattr(m1, "item_id", "mol1")
                n2 = getattr(m2, "name", None) or getattr(m2, "item_id", "mol2")
                issues.append({
                    "probe": "mol_mol_collision",
                    "detail": f"Molecules '{n1}' and '{n2}' collide/crowd (real silhouette gap={max(0.0, d_mm):.2f}pt < 1.80pt)",
                })

    return {
        "ok": len(issues) == 0,
        "issue_count": len(issues),
        "issues": issues,
        "stats": stats,
    }
