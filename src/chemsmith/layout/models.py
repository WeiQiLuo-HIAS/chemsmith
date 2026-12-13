"""Core 2D layout data models and selector helpers for ChemSmith."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Set, Tuple

from ..core.ir import ChemIR
from ..core.rich_text import (
    _heteroatom_h_on_left,
    estimate_spans_bbox,
    estimate_spans_width_height,
    parse_atom_label,
    parse_rich_text,
    resolve_atom_label_layout,
)
from ..scaffolds import default_scaffold_registry


@dataclass
class SphereGraphic:
    label: str
    cx: float
    cy: float
    radius: float
    color_idx: int
    text_color_idx: int
    attach_atom_id: str  # atom bonded to sphere (e.g. glycosidic O)
    display_link: str = ""
    link_color_idx: Optional[int] = None


@dataclass
class BoxGraphic:
    x0: float
    y0: float
    x1: float
    y1: float
    caption: str
    caption_xy: Tuple[float, float]
    rounded: bool = True
    color_idx: int = 3


@dataclass
class AtomHaloGraphic:
    """Soft circular highlight halo behind a semantic atom center."""

    cx: float
    cy: float
    radius: float
    color_idx: int = 12


@dataclass
class AssembledMolecule:
    """Complete 2D layout ready for CDXML emission."""

    ir: ChemIR
    nodes: Dict[str, Dict[str, Any]]           # atom_id -> {id, element, charge, x, y, node_type, fragment_data, color_idx, num_h}
    bonds: List[Dict[str, Any]]                # [{id, b, e, order, display, color_idx, z_boost, crossing_bonds}]
    spheres: List[SphereGraphic] = field(default_factory=list)
    boxes: List[BoxGraphic] = field(default_factory=list)
    halos: List[AtomHaloGraphic] = field(default_factory=list)
    extra_lines: List[Dict[str, Any]] = field(default_factory=list)
    graphics: List[Dict[str, Any]] = field(default_factory=list)
    captions: List[Dict[str, Any]] = field(default_factory=list)
    diagnostics: List[Dict[str, Any]] = field(default_factory=list)
    ball_stitch_info: Optional[Dict[str, Any]] = None
    energy_report: Optional[Dict[str, Any]] = None
    affiliated_assemblies: List["AssembledMolecule"] = field(default_factory=list)
    skip_identity_gate: bool = False

    def bbox(self, pad: float = 12.0) -> Tuple[float, float, float, float]:
        xs: List[float] = []
        ys: List[float] = []
        nbr_xs_map: Dict[str, List[float]] = {}
        nbr_pts_map: Dict[str, List[Tuple[float, float]]] = {}
        nbr_angs_map: Dict[str, List[float]] = {}
        bo_sum_map: Dict[str, float] = {}
        for bd in self.bonds:
            b_id, e_id = bd["b"], bd["e"]
            if b_id in self.nodes and e_id in self.nodes:
                nb_n, ne_n = self.nodes[b_id], self.nodes[e_id]
                nbr_xs_map.setdefault(b_id, []).append(float(ne_n["x"]))
                nbr_xs_map.setdefault(e_id, []).append(float(nb_n["x"]))
                nbr_pts_map.setdefault(b_id, []).append((float(ne_n["x"]), float(ne_n["y"])))
                nbr_pts_map.setdefault(e_id, []).append((float(nb_n["x"]), float(nb_n["y"])))
                nbr_angs_map.setdefault(b_id, []).append(math.atan2(ne_n["y"] - nb_n["y"], ne_n["x"] - nb_n["x"]))
                nbr_angs_map.setdefault(e_id, []).append(math.atan2(nb_n["y"] - ne_n["y"], nb_n["x"] - ne_n["x"]))
                b_kind = str(bd.get("kind", "") or "").lower()
                b_disp = str(bd.get("display", "") or "").lower()
                if b_kind not in ("hbond", "dative", "ionic") and b_disp != "dative":
                    ov = float(bd.get("order", 1.0) or 1.0)
                    bo_sum_map[b_id] = bo_sum_map.get(b_id, 0.0) + ov
                    bo_sum_map[e_id] = bo_sum_map.get(e_id, 0.0) + ov
        _PT_SYMS = {1: "H", 5: "B", 7: "N", 8: "O", 9: "F", 14: "Si", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}
        _VAL_SH = {
            1: (1,), 5: (3,), 6: (4,), 7: (3,), 8: (2,), 9: (1,),
            14: (4,), 15: (3, 5), 16: (2, 4, 6), 17: (1,), 35: (1,), 53: (1,),
        }
        for nid, n in self.nodes.items():
            xs.append(n["x"])
            ys.append(n["y"])
            if n.get("fragment_data"):
                tl = n["fragment_data"]["text_layout"]
                w = max(14.0, len(n["fragment_data"]["label"]) * 8.5)
                if tl["justification"] == "Right":
                    xs.extend([tl["x"] - w, tl["x"]])
                else:
                    xs.extend([tl["x"], tl["x"] + w])
                ys.extend([tl["y"] - 11.0, tl["y"] + 4.0])
            elif (n.get("custom_text") or n.get("explicit_label")) and not n.get("suppress_label"):
                disp_lbl, just, tx, ty = resolve_atom_label_layout(
                    n, nbr_xs_map.get(nid, []), bond_len=25.2, label_size=14.0
                )
                tw = estimate_spans_width_height(parse_atom_label(disp_lbl, default_size=14.0), default_size=14.0)[0]
                if just == "Right":
                    xs.extend([tx - tw, tx])
                else:
                    xs.extend([tx, tx + tw])
                ys.extend([ty - 11.0, ty + 4.0])
            elif not n.get("suppress_label"):
                el_n = int(n.get("element", 6) or 0)
                if el_n in _PT_SYMS:
                    sym_n = _PT_SYMS[el_n]
                    chg_n = int(n.get("charge", 0) or 0)
                    rad_n = int(n.get("radical", 0) or 0)
                    if n.get("num_h") is not None:
                        nh_n = max(0, int(n["num_h"]))
                    else:
                        sh_n = _VAL_SH.get(el_n)
                        bo_n = bo_sum_map.get(nid, 0.0)
                        if el_n == 1 and chg_n > 0:
                            nh_n = 0
                        elif sh_n:
                            if chg_n > 0 and el_n in (7, 8, 15, 16, 17, 35, 53):
                                tgt_n = sh_n[0] + chg_n
                            elif chg_n < 0:
                                tgt_n = max(0, sh_n[0] + chg_n)
                            else:
                                tgt_n = sh_n[0]
                                for cand_n in sh_n:
                                    tgt_n = cand_n
                                    if cand_n >= bo_n - 1e-6:
                                        break
                            nh_n = max(0, int(round(tgt_n - bo_n - rad_n)))
                        else:
                            nh_n = 0
                    nx_f, ny_f = float(n["x"]), float(n["y"])
                    sz_h = 14.0
                    if nh_n > 0:
                        h_left = _heteroatom_h_on_left(nx_f, ny_f, nbr_xs_map.get(nid, []), nbr_pts=nbr_pts_map.get(nid, []))
                        h_txt = "H" if nh_n == 1 else f"H{nh_n}"
                        lbl_h = f"{h_txt}{sym_n}" if h_left else f"{sym_n}{h_txt}"
                        w_h = max(0.55, len(lbl_h)) * 0.64 * sz_h
                        tx_h = nx_f + 0.36 * sz_h if h_left else nx_f - 0.36 * sz_h
                        if h_left:
                            xs.extend([tx_h - w_h, tx_h])
                        else:
                            xs.extend([tx_h, tx_h + w_h])
                    else:
                        w_h = max(0.55, len(sym_n) + (1 if chg_n else 0)) * 0.64 * sz_h
                        xs.extend([nx_f - 0.5 * w_h, nx_f + 0.5 * w_h])
                    ys.extend([ny_f - 0.5 * sz_h, ny_f + 0.5 * sz_h])
            rad_v = int(n.get("radical", 0) or 0)
            if rad_v >= 1 and n.get("node_type") != "Fragment":
                n_angs = nbr_angs_map.get(nid, [])
                if not n_angs:
                    open_ang = -math.pi * 0.25
                elif len(n_angs) == 1:
                    open_ang = n_angs[0] + math.pi
                else:
                    s_angs = sorted(n_angs)
                    best_gap = -1.0
                    open_ang = 0.0
                    for idx_a in range(len(s_angs)):
                        a_curr = s_angs[idx_a]
                        a_next = s_angs[(idx_a + 1) % len(s_angs)] + (2.0 * math.pi if idx_a + 1 == len(s_angs) else 0.0)
                        if (a_next - a_curr) > best_gap:
                            best_gap = a_next - a_curr
                            open_ang = a_curr + 0.5 * best_gap
                has_lbl = bool(
                    n.get("custom_text")
                    or n.get("explicit_label")
                    or int(n.get("element", 6)) != 6
                    or int(n.get("charge") or 0) != 0
                    or int(n.get("isotope") or 0) != 0
                    or len(n_angs) == 0
                )
                dot_dist = (0.52 * 25.2) if has_lbl else max(5.5, min(6.5, 0.24 * 25.2))
                rx = float(n["x"]) + dot_dist * math.cos(open_ang)
                ry = float(n["y"]) + dot_dist * math.sin(open_ang)
                rad_pad = 0.35 * 14.0 + (2.1 if rad_v >= 2 else 0.0)
                xs.extend([rx - rad_pad, rx + rad_pad])
                ys.extend([ry - rad_pad, ry + rad_pad])
        for sp in self.spheres:
            xs.extend([sp.cx - sp.radius, sp.cx + sp.radius])
            ys.extend([sp.cy - sp.radius, sp.cy + sp.radius])
        for bx in self.boxes:
            xs.extend([bx.x0, bx.x1])
            ys.extend([bx.y0, bx.y1])
        for hl in self.halos:
            xs.extend([hl.cx - hl.radius, hl.cx + hl.radius])
            ys.extend([hl.cy - hl.radius, hl.cy + hl.radius])
        for ln in self.extra_lines:
            xs.extend([ln["p1"][0], ln["p2"][0]])
            ys.extend([ln["p1"][1], ln["p2"][1]])
        for gr in self.graphics:
            if "center" in gr:
                r_g = float(gr.get("radius", 0.0) or 0.0)
                xs.extend([gr["center"][0] - r_g, gr["center"][0] + r_g])
                ys.extend([gr["center"][1] - r_g, gr["center"][1] + r_g])
            if "tip" in gr:
                xs.append(gr["tip"][0])
                ys.append(gr["tip"][1])
            if "p1" in gr and "p2" in gr:
                p1_g, p2_g = gr["p1"], gr["p2"]
                xs.extend([p1_g[0], p2_g[0]])
                ys.extend([p1_g[1], p2_g[1]])
                if gr.get("kind") == "bracket":
                    lip_pt = max(4.5, min(10.0, float(gr.get("lip_size", 60.0)) / 9.0))
                    dx_b, dy_b = p2_g[0] - p1_g[0], p2_g[1] - p1_g[1]
                    L_b = math.hypot(dx_b, dy_b)
                    if L_b > 1e-4:
                        nx_b, ny_b = -dy_b / L_b, dx_b / L_b
                        xs.extend([p1_g[0] + nx_b * lip_pt, p2_g[0] + nx_b * lip_pt])
                        ys.extend([p1_g[1] + ny_b * lip_pt, p2_g[1] + ny_b * lip_pt])
        for cap in self.captions:
            sz_c = float(cap.get("size", 14.0))
            fc_c = int(cap.get("face", 0))
            cidx_c = int(cap.get("color_idx", 3))
            sp_c = parse_rich_text(cap["text"], default_color_idx=cidx_c, default_size=sz_c, default_face=fc_c)
            cb = estimate_spans_bbox(sp_c, float(cap["x"]), float(cap["y"]), cap.get("justification", "Center"), sz_c)
            xs.extend([cb[0], cb[2]])
            ys.extend([cb[1], cb[3]])
        for child in self.affiliated_assemblies:
            cx0, cy0, cx1, cy1 = child.bbox(pad=0.0)
            xs.extend([cx0, cx1])
            ys.extend([cy0, cy1])
        if not xs:
            return (0.0, 0.0, 100.0, 100.0)
        return (min(xs) - pad, min(ys) - pad, max(xs) + pad, max(ys) + pad)

    def translate(self, dx: float, dy: float) -> None:
        for n in self.nodes.values():
            n["x"] += dx
            n["y"] += dy
            fd = n.get("fragment_data")
            if fd:
                fd["text_layout"]["x"] += dx
                fd["text_layout"]["y"] += dy
                for inn in fd["inner_nodes"]:
                    inn["x"] += dx
                    inn["y"] += dy
        for sp in self.spheres:
            sp.cx += dx
            sp.cy += dy
        for bx in self.boxes:
            bx.x0 += dx
            bx.x1 += dx
            bx.y0 += dy
            bx.y1 += dy
            bx.caption_xy = (bx.caption_xy[0] + dx, bx.caption_xy[1] + dy)
        for hl in self.halos:
            hl.cx += dx
            hl.cy += dy
        for ln in self.extra_lines:
            ln["p1"] = (ln["p1"][0] + dx, ln["p1"][1] + dy)
            ln["p2"] = (ln["p2"][0] + dx, ln["p2"][1] + dy)
        for gr in self.graphics:
            if "center" in gr:
                gr["center"] = (gr["center"][0] + dx, gr["center"][1] + dy)
            if "tip" in gr:
                gr["tip"] = (gr["tip"][0] + dx, gr["tip"][1] + dy)
            if "p1" in gr:
                gr["p1"] = (gr["p1"][0] + dx, gr["p1"][1] + dy)
            if "p2" in gr:
                gr["p2"] = (gr["p2"][0] + dx, gr["p2"][1] + dy)
        for cap in self.captions:
            cap["x"] = float(cap["x"]) + dx
            cap["y"] = float(cap["y"]) + dy
        if self.ball_stitch_info:
            for item in self.ball_stitch_info.get("balls", []):
                # Legend node coordinates shifted in place since they live in self.nodes!
                pass
        for child in self.affiliated_assemblies:
            child.translate(dx, dy)


@dataclass
class AssembledScene:
    """Multi-molecule scene (single molecule, reaction scheme, tables, cycles, or composites)."""

    style: Dict[str, Any]
    molecules: List[AssembledMolecule] = field(default_factory=list)
    arrows: List[Dict[str, Any]] = field(default_factory=list)
    captions: List[Dict[str, Any]] = field(default_factory=list)
    frames: List[Dict[str, Any]] = field(default_factory=list)
    dividers: List[Dict[str, Any]] = field(default_factory=list)
    graphics: List[Dict[str, Any]] = field(default_factory=list)
    meta: Dict[str, Any] = field(default_factory=dict)




_BUILTIN_EXTRA_COLORS: Tuple[Tuple[str, str], ...] = (
    ("dim_gray", "#808080"),
)


def ensure_builtin_colors(style: Dict[str, Any]) -> Tuple[Dict[str, str], Dict[str, int]]:
    """Return (colors_dict, color_indices_map) guaranteed to contain built-in semantic colors such as dim_gray (#808080)."""
    colors_dict: Dict[str, str] = dict(style.get("colors", {"bg": "#FFFFFF", "fg": "#000000"}))
    cidx_map: Dict[str, int] = {str(k): int(v) for k, v in style.get("color_indices", {"bg": 2, "fg": 3}).items()}
    next_idx = max(cidx_map.values(), default=3) + 1
    for cname, chex in _BUILTIN_EXTRA_COLORS:
        if cname not in cidx_map:
            cidx_map[cname] = next_idx
            next_idx += 1
        colors_dict.setdefault(cname, chex)
    return colors_dict, cidx_map


def _resolve_color_idx(color_spec: Any, style: Dict[str, Any], default: int = 3) -> int:
    if isinstance(color_spec, int):
        return color_spec
    if isinstance(color_spec, str):
        s = color_spec.strip()
        if not s:
            return default
        colors_dict, cidx_map = ensure_builtin_colors(style)
        cidx = cidx_map.get(s)
        if cidx is not None:
            return int(cidx)
        s_low = s.lower()
        if s_low in ("dim_gray", "gray", "grey", "#808080"):
            return int(cidx_map["dim_gray"])
        for cname, idx_v in cidx_map.items():
            if cname.lower() == s_low:
                return int(idx_v)
        if s_low.startswith("#") and len(s_low) == 7:
            for cname, chex in colors_dict.items():
                if str(chex).strip().lower() == s_low and cname in cidx_map:
                    return int(cidx_map[cname])
    return default


def find_bond_rings(
    b_id: str,
    e_id: str,
    adj_map: Dict[str, Any],
    max_ring_size: int = 8,
) -> List[Tuple[str, ...]]:
    """Find chordless simple cycles (size 3..max_ring_size) containing edge (b_id, e_id)."""
    if b_id == e_id or b_id not in adj_map or e_id not in adj_map:
        return []
    # Quick BFS from b_id to e_id ignoring direct edge (b_id, e_id)
    dist: Dict[str, int] = {b_id: 0}
    parent: Dict[str, Optional[str]] = {b_id: None}
    q: List[str] = [b_id]
    min_edges: Optional[int] = None
    while q:
        cur = q.pop(0)
        d = dist[cur]
        if d >= max_ring_size - 1:
            continue
        for nb in adj_map.get(cur, ()):
            if cur == b_id and nb == e_id:
                continue
            if nb == e_id:
                min_edges = d + 1
                parent.setdefault(e_id, cur)
                q.clear()
                break
            if nb not in dist:
                dist[nb] = d + 1
                parent[nb] = cur
                q.append(nb)
    if min_edges is None:
        return []

    cap_nodes = min(max_ring_size, max(6, min_edges + 1))
    adj_sets = {k: set(v) for k, v in adj_map.items()}
    found: List[Tuple[str, ...]] = []
    seen_sets: Set[frozenset] = set()
    visits = 0
    stack: List[Tuple[str, List[str]]] = [(b_id, [b_id])]
    while stack and len(found) < 8 and visits < 300:
        cur, path = stack.pop()
        visits += 1
        plen = len(path)
        for nb in adj_map.get(cur, ()):
            if cur == b_id and nb == e_id:
                continue
            if nb == e_id:
                cyc = path + [e_id]
                if len(cyc) < 3:
                    continue
                fs = frozenset(cyc)
                if fs in seen_sets:
                    continue
                # Require chordless cycle so fused perimeters are never selected over SSSR faces
                k_len = len(cyc)
                is_chordless = True
                for i_c in range(k_len):
                    u_c = cyc[i_c]
                    prev_c = cyc[(i_c - 1) % k_len]
                    next_c = cyc[(i_c + 1) % k_len]
                    for x_nb in adj_sets.get(u_c, ()):
                        if x_nb in fs and x_nb != prev_c and x_nb != next_c:
                            is_chordless = False
                            break
                    if not is_chordless:
                        break
                if is_chordless:
                    seen_sets.add(fs)
                    found.append(tuple(cyc))
            elif nb not in path and plen < cap_nodes - 1:
                # Prune chordal partial paths immediately
                if any(nb in adj_sets.get(prev_n, ()) for prev_n in path[:-1]):
                    continue
                stack.append((nb, path + [nb]))

    if found:
        return found

    # Fallback: reconstruct the shortest BFS cycle if all cycles had chords
    if e_id in parent:
        cyc_fb: List[str] = [e_id]
        cur_p = parent[e_id]
        while cur_p is not None:
            cyc_fb.append(cur_p)
            cur_p = parent.get(cur_p)
        cyc_fb.reverse()
        if len(cyc_fb) >= 3:
            return [tuple(cyc_fb)]
    return []


def resolve_ring_double_position(
    b_id: str,
    e_id: str,
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    adj_map: Dict[str, Any],
    get_xy: Any,
    bond_orders: Optional[Dict[Tuple[str, str], float]] = None,
) -> Optional[str]:
    """Return desktop-ChemDraw-exact DoublePosition ('Left' or 'Right') placing a ring double bond strictly inside its ring.

    Verified against desktop ChemDraw CDXML/CDX in y-down screen coordinates for B(p1) -> E(p2):
      - cross = (x2 - x1)*(cy - my) - (y2 - y1)*(cx - mx) > 0  =>  'Left'  (offset along (-uy, +ux))
      - cross = (x2 - x1)*(cy - my) - (y2 - y1)*(cx - mx) < 0  =>  'Right' (offset along (+uy, -ux))
    Returns None if (b_id, e_id) is acyclic (not in any <=8-membered ring).
    """
    rings = find_bond_rings(b_id, e_id, adj_map, max_ring_size=8)
    if not rings:
        return None

    dx = p2[0] - p1[0]
    dy = p2[1] - p1[1]
    L = math.hypot(dx, dy)
    if L < 1e-6:
        return None
    mx = 0.5 * (p1[0] + p2[0])
    my = 0.5 * (p1[1] + p2[1])

    best_score: Optional[Tuple[int, int, int, float]] = None
    best_cross = 0.0
    for r in rings:
        pts = [get_xy(nid) for nid in r]
        cx = sum(pt[0] for pt in pts) / len(pts)
        cy = sum(pt[1] for pt in pts) / len(pts)
        cross = dx * (cy - my) - dy * (cx - mx)
        if abs(cross) < 1e-6:
            continue
        pi_cnt = 0
        if bond_orders is not None:
            rk = len(r)
            for i_r in range(rk):
                u_r, v_r = r[i_r], r[(i_r + 1) % rk]
                ov = bond_orders.get((u_r, v_r), bond_orders.get((v_r, u_r), 1.0))
                if float(ov) >= 1.4:
                    pi_cnt += 1
        # Prefer 5/6-membered rings, then higher conjugation (e.g. benzene over fused pyrone/furan), then smaller ring
        is_56 = 1 if len(r) in (5, 6) else 0
        r_rad = sum(math.hypot(pt[0] - cx, pt[1] - cy) for pt in pts) / len(pts) or 1.0
        norm_cross = abs(cross) / (L * r_rad)
        score = (is_56, pi_cnt, -len(r), round(norm_cross, 4))
        if best_score is None or score > best_score:
            best_score = score
            best_cross = cross

    if best_score is None:
        return None
    return "Left" if best_cross >= 0.0 else "Right"


def _expand_subgraph_selector(selectors: List[str], ir: ChemIR) -> Set[str]:
    selected: Set[str] = set()
    motif_atom_sets: Dict[str, Set[str]] = {}
    motif_c1_ids: Dict[str, str] = {}
    for m in ir.motifs:
        rid = m.params.get("residue_id")
        if rid:
            motif_atom_sets[rid] = set(m.atom_map.values())
            if "C1" in m.atom_map:
                motif_c1_ids[rid] = m.atom_map["C1"]

    def _prefix_of(sel: str) -> Optional[str]:
        if sel.endswith(".*"):
            return sel[:-2]
        if sel.endswith(".glycosyl"):
            return sel[:-9]
        return None

    # Also allow selecting auto-matched scaffold match_ids (e.g. "fur_1.*", "pyr_1.*", "fur_1.glycosyl") on SMILES ChemIR
    prefixes = [p for p in (_prefix_of(s) for s in selectors) if p is not None]
    if any(p not in motif_atom_sets for p in prefixes):
        for _, sm in default_scaffold_registry().match_all(ir):
            motif_atom_sets.setdefault(sm.match_id, set(sm.core_atom_ids))
            if "C1" in sm.atom_map:
                motif_c1_ids.setdefault(sm.match_id, sm.atom_map["C1"])

    adj: Dict[str, List[str]] = {a.id: [] for a in ir.atoms}
    for b in ir.bonds:
        adj[b.a].append(b.b)
        adj[b.b].append(b.a)
    el_map = {a.id: a.element for a in ir.atoms}

    def _outside_component(start: str, blocked: Set[str]) -> Set[str]:
        comp: Set[str] = set()
        q = [start]
        while q:
            c = q.pop()
            if c in comp or c in blocked:
                continue
            comp.add(c)
            for nb in adj.get(c, []):
                if nb not in comp and nb not in blocked:
                    q.append(nb)
        return comp

    all_ids = {a.id for a in ir.atoms}
    for sel in selectors:
        if sel in all_ids:
            selected.add(sel)
            continue
        prefix = _prefix_of(sel)
        if prefix and prefix in motif_atom_sets:
            core_set = set(motif_atom_sets[prefix])
            other_cores: Set[str] = set()
            for k, v in motif_atom_sets.items():
                if k != prefix:
                    other_cores |= v

            # Identify non-sugar aglycone stop atom at C1 when no second sugar scaffold exists
            aglycone_stop: Optional[str] = None
            if not other_cores and prefix in motif_c1_ids:
                c1_id = motif_c1_ids[prefix]
                c1_exos = [nb for nb in adj.get(c1_id, []) if nb not in core_set]
                cand_stops: List[Tuple[int, int, str]] = []
                for nb in c1_exos:
                    comp = _outside_component(nb, core_set)
                    # Do not cut across intramolecular rings returning to another atom of core_set
                    if any(any(c2 in core_set and c2 != c1_id for c2 in adj.get(x, [])) for x in comp):
                        continue
                    el_nb = el_map.get(nb, "C")
                    has_f = any(el_map.get(x) == "F" for x in comp)
                    is_gly_bridge = 1 if (el_nb in ("O", "S", "N") and len(adj.get(nb, [])) >= 2) else 0
                    no_f_prio = 0 if has_f else 1
                    cand_stops.append((is_gly_bridge, no_f_prio * 100 + len(comp), nb))
                if cand_stops:
                    cand_stops.sort(reverse=True)
                    aglycone_stop = cand_stops[0][2]

            queue = list(core_set)
            visited: Set[str] = set()
            while queue:
                cur = queue.pop()
                if cur in visited or cur in other_cores or cur == aglycone_stop:
                    continue
                if cur not in core_set and any(nb in other_cores for nb in adj[cur]):
                    continue
                visited.add(cur)
                for nb in adj[cur]:
                    if nb not in visited and nb not in other_cores and nb != aglycone_stop:
                        queue.append(nb)
            selected |= visited
    return selected


