"""Core 2D layout data models and selector helpers for ChemSmith."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Set, Tuple

from ..core.ir import ChemIR
from ..core.rich_text import (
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
    orbital_type: str = ""  # "" -> legacy Oval Circle Shaded; "sShaded" -> native Orbital sShaded
    sphere_style: str = ""  # optional style alias ("sShaded", "orbital", "oval")
    label_size: Optional[float] = None
    fill_hex: Optional[str] = None
    text_color_hex: Optional[str] = None
    link_color_hex: Optional[str] = None
    stroke_color_idx: Optional[int] = None
    stroke_hex: Optional[str] = None


def is_sshaded_sphere(sp: Any) -> bool:
    """Return True when a SphereGraphic or sphere graphic dict targets native ChemDraw sShaded Orbital emission."""
    if isinstance(sp, dict):
        ot = str(sp.get("orbital_type") or "").strip().lower()
        ss = str(sp.get("sphere_style") or "").strip().lower()
    else:
        ot = str(getattr(sp, "orbital_type", "") or "").strip().lower()
        ss = str(getattr(sp, "sphere_style", "") or "").strip().lower()
    return (ot in ("s", "sshaded", "sfilled")) or (ss in ("s", "sshaded", "sfilled", "orbital", "shaded_orbital"))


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
    scaffold_matches: List[Any] = field(default_factory=list)
    skip_identity_gate: bool = False

    def bbox(self, pad: float = 12.0) -> Tuple[float, float, float, float]:
        xs: List[float] = []
        ys: List[float] = []
        nbr_xs_map: Dict[str, List[float]] = {}
        nbr_angs_map: Dict[str, List[float]] = {}
        for bd in self.bonds:
            b_id, e_id = bd["b"], bd["e"]
            if b_id in self.nodes and e_id in self.nodes:
                nb_n, ne_n = self.nodes[b_id], self.nodes[e_id]
                nbr_xs_map.setdefault(b_id, []).append(float(ne_n["x"]))
                nbr_xs_map.setdefault(e_id, []).append(float(nb_n["x"]))
                nbr_angs_map.setdefault(b_id, []).append(math.atan2(ne_n["y"] - nb_n["y"], ne_n["x"] - nb_n["x"]))
                nbr_angs_map.setdefault(e_id, []).append(math.atan2(nb_n["y"] - ne_n["y"], nb_n["x"] - ne_n["x"]))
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
            if sp.label:
                sp_sz = float(sp.label_size) if sp.label_size is not None else 14.0
                sp_spans = parse_rich_text(sp.label, default_size=sp_sz, default_face=1)
                sp_w, sp_h = estimate_spans_width_height(sp_spans, default_size=sp_sz)
                xs.extend([sp.cx - 0.5 * sp_w, sp.cx + 0.5 * sp_w])
                ys.extend([sp.cy - 0.5 * sp_h, sp.cy + 0.5 * sp_h])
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
    ("sphere_rose", "#F5E3E3"),
    ("glycosidic_purple", "#6A6199"),
    ("legend_mauve", "#C7ABB9"),
)


def _normalize_hex_color(raw: Any) -> Optional[str]:
    """Normalize a '#RGB' or '#RRGGBB' hex color string to uppercase '#RRGGBB', or return None."""
    if not isinstance(raw, str):
        return None
    s = raw.strip()
    if not s.startswith("#"):
        return None
    body = s[1:]
    if len(body) == 3 and all(ch in "0123456789abcdefABCDEF" for ch in body):
        body = "".join(ch * 2 for ch in body)
    if len(body) != 6 or not all(ch in "0123456789abcdefABCDEF" for ch in body):
        return None
    return f"#{body.upper()}"


def ensure_builtin_colors(style: Dict[str, Any]) -> Tuple[Dict[str, str], Dict[str, int]]:
    """Return (colors_dict, color_indices_map) guaranteed to contain built-in semantic colors."""
    colors_dict: Dict[str, str] = dict(style.get("colors", {"bg": "#FFFFFF", "fg": "#000000"}))
    cidx_map: Dict[str, int] = {str(k): int(v) for k, v in style.get("color_indices", {"bg": 2, "fg": 3}).items()}
    next_idx = max(cidx_map.values(), default=3) + 1
    for cname, chex in _BUILTIN_EXTRA_COLORS:
        if cname not in cidx_map:
            cidx_map[cname] = next_idx
            next_idx += 1
        colors_dict.setdefault(cname, chex)
    return colors_dict, cidx_map


def register_custom_color(hex_color: str, style: Dict[str, Any]) -> int:
    """Register an arbitrary #RRGGBB color into style's color table (copy-on-write) and return its index."""
    norm = _normalize_hex_color(hex_color)
    if norm is None:
        return 3
    colors_dict, cidx_map = ensure_builtin_colors(style)
    norm_low = norm.lower()
    for cname, chex in colors_dict.items():
        if str(chex).strip().lower() == norm_low and cname in cidx_map:
            style["colors"] = colors_dict
            style["color_indices"] = cidx_map
            return int(cidx_map[cname])
    next_idx = max(cidx_map.values(), default=3) + 1
    cname = f"custom_{norm_low[1:]}"
    while cname in cidx_map:
        cname = f"{cname}_{next_idx}"
    colors_dict[cname] = norm
    cidx_map[cname] = next_idx
    style["colors"] = colors_dict
    style["color_indices"] = cidx_map
    return int(next_idx)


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
        norm_hex = _normalize_hex_color(s)
        if norm_hex is not None:
            for cname, chex in colors_dict.items():
                if str(chex).strip().lower() == norm_hex.lower() and cname in cidx_map:
                    return int(cidx_map[cname])
            return register_custom_color(norm_hex, style)
    return default


def resolve_scene_color_table(scene: AssembledScene) -> Tuple[Dict[str, str], Dict[str, int]]:
    """Return a complete (colors_dict, cidx_map) for scene, registering any dynamic #RRGGBB hex colors on items."""
    style = scene.style if isinstance(scene.style, dict) else {}
    colors_dict, cidx_map = ensure_builtin_colors(style)
    style["colors"] = colors_dict
    style["color_indices"] = cidx_map

    def _reg_hex(raw_hex: Any) -> Optional[int]:
        norm = _normalize_hex_color(raw_hex)
        if norm is None:
            return None
        return register_custom_color(norm, style)

    def _sync_dict_colors(item: Dict[str, Any]) -> None:
        if "color_hex" in item and item["color_hex"]:
            idx_v = _reg_hex(item["color_hex"])
            if idx_v is not None:
                item["color_idx"] = idx_v
        elif isinstance(item.get("color_idx"), str):
            item["color_idx"] = _resolve_color_idx(item["color_idx"], style, default=3)
        if "stroke_hex" in item and item["stroke_hex"]:
            idx_s = _reg_hex(item["stroke_hex"])
            if idx_s is not None:
                item["stroke_color_idx"] = idx_s

    def _sync_mol(mol: AssembledMolecule) -> None:
        for nd in mol.nodes.values():
            _sync_dict_colors(nd)
        for bd in mol.bonds:
            _sync_dict_colors(bd)
        for sp in mol.spheres:
            if sp.fill_hex:
                idx_f = _reg_hex(sp.fill_hex)
                if idx_f is not None:
                    sp.color_idx = idx_f
            if sp.text_color_hex:
                idx_t = _reg_hex(sp.text_color_hex)
                if idx_t is not None:
                    sp.text_color_idx = idx_t
            if sp.link_color_hex:
                idx_l = _reg_hex(sp.link_color_hex)
                if idx_l is not None:
                    sp.link_color_idx = idx_l
            if sp.stroke_hex:
                idx_s = _reg_hex(sp.stroke_hex)
                if idx_s is not None:
                    sp.stroke_color_idx = idx_s
        for eln in getattr(mol, "extra_lines", []):
            _sync_dict_colors(eln)
        for gr in getattr(mol, "graphics", []):
            _sync_dict_colors(gr)
        for cap in getattr(mol, "captions", []):
            _sync_dict_colors(cap)
        for child in getattr(mol, "affiliated_assemblies", ()):
            _sync_mol(child)

    for fr in scene.frames:
        _sync_dict_colors(fr)
    for dv in scene.dividers:
        _sync_dict_colors(dv)
    for gr in getattr(scene, "graphics", []):
        _sync_dict_colors(gr)
    for arr in scene.arrows:
        _sync_dict_colors(arr)
    for cap in scene.captions:
        _sync_dict_colors(cap)
    for mol in scene.molecules:
        _sync_mol(mol)

    return ensure_builtin_colors(style)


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


_CHAIR_4C1_UP_IS_EQ: Dict[str, bool] = {
    "C1": True,
    "C2": False,
    "C3": True,
    "C4": False,
    "C5": True,
}


def summarize_molecule_scaffolds(m_asm: AssembledMolecule) -> List[Dict[str, Any]]:
    """Build a compact chemist-readable structural summary (conformer + ring substituent faces/eq-ax) for an assembled molecule."""
    out: List[Dict[str, Any]] = []
    ir = m_asm.ir
    if ir is None:
        return out
    nodes = m_asm.nodes or {}
    atom_by_id = {a.id: a for a in ir.atoms}
    adj_ir: Dict[str, List[str]] = {a.id: [] for a in ir.atoms}
    for b in ir.bonds:
        if b.kind in ("hbond", "ionic"):
            continue
        adj_ir.setdefault(b.a, []).append(b.b)
        adj_ir.setdefault(b.b, []).append(b.a)

    for sm in getattr(m_asm, "scaffold_matches", ()) or ():
        plugin = str(getattr(sm, "plugin_name", "") or "").lower()
        amap = dict(getattr(sm, "atom_map", {}) or {})
        params = dict(getattr(sm, "params", {}) or {})
        core_ids = set(getattr(sm, "core_atom_ids", ()) or ())
        conf_raw = str(params.get("_effective_conformer") or params.get("conformer") or "").strip()
        is_ulo_glyc = params.get("c6_kind") == "glycerol"
        iupac_conf = ""
        if plugin == "pyranose" and is_ulo_glyc:
            cu = conf_raw.upper()
            if cu in ("1C4", "2C5"):
                iupac_conf = "2C5"
            elif cu in ("4C1", "5C2"):
                iupac_conf = "5C2"

        exo_up_raw = params.get("exo_up_by_id")
        exo_up: Dict[str, bool] = dict(exo_up_raw) if isinstance(exo_up_raw, dict) else {}
        is_1c4 = conf_raw.upper() in ("1C4", "2C5", "5H4", "3H4")
        is_chair = plugin == "pyranose" and conf_raw.upper() in ("4C1", "1C4", "2C5", "5C2")

        ring_roles = ("C1", "C2", "C3", "C4", "C5") if plugin == "pyranose" else ("C1", "C2", "C3", "C4")
        subs_map: Dict[str, List[str]] = {}
        role_parts: List[str] = []
        for rk in ring_roles:
            cid = amap.get(rk)
            if not cid:
                continue
            exos = [nb for nb in adj_ir.get(cid, []) if nb not in core_ids]
            if not exos:
                continue
            tags_r: List[str] = []
            for nb in exos:
                nd = nodes.get(nb)
                lbl = ""
                if isinstance(nd, dict):
                    fd = nd.get("fragment_data")
                    if isinstance(fd, dict) and fd.get("label"):
                        lbl = str(fd["label"])
                    elif nd.get("label"):
                        lbl = str(nd["label"])
                if not lbl:
                    air = atom_by_id.get(nb)
                    if air is not None:
                        if air.label:
                            lbl = str(air.label)
                        elif rk == "C5" and is_ulo_glyc and nb == amap.get("C6"):
                            lbl = "glycerol"
                        elif rk == "C5" and nb == amap.get("C6"):
                            lbl = "C6"
                        else:
                            el = str(air.element or "C")
                            lbl = "OH" if (el == "O" and len(adj_ir.get(nb, [])) == 1) else el
                face_str = ""
                if nb in exo_up:
                    is_u = bool(exo_up[nb])
                    face_str = "up" if is_u else "down"
                    if is_chair and rk in _CHAIR_4C1_UP_IS_EQ:
                        eq_when_up = (not _CHAIR_4C1_UP_IS_EQ[rk]) if is_1c4 else _CHAIR_4C1_UP_IS_EQ[rk]
                        face_str += ",eq" if (is_u == eq_when_up) else ",ax"
                tags_r.append(f"{lbl}({face_str})" if face_str else lbl)
            if tags_r:
                subs_map[rk] = tags_r
                role_parts.append(f"{rk}={'+'.join(tags_r)}")

        conf_disp = f"{conf_raw} ({iupac_conf})" if (iupac_conf and iupac_conf.upper() != conf_raw.upper()) else (conf_raw or "default")
        text = f"{plugin} {conf_disp}: {', '.join(role_parts)}" if role_parts else f"{plugin} {conf_disp}"
        entry: Dict[str, Any] = {
            "plugin": plugin,
            "conformer": conf_raw or "default",
            "substituents": subs_map,
            "text": text,
        }
        if iupac_conf:
            entry["iupac_conformer"] = iupac_conf
        if params.get("sugar"):
            entry["sugar"] = str(params["sugar"])
        out.append(entry)
    return out



