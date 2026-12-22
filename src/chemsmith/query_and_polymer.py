"""ChemSmith Pro v0.8.8 Core 3: Patent / MedChem Query Atoms & Bonds + Advanced Copolymer Brackets.

Agent-First Design (zero coordinate arithmetic, structured patent/polymer semantics):
1. `set_query_atom`: Assign ChemDraw / Markush patent query symbols (`A`, `Q`, `X`, `M`, `Ar`,
   `Het`, `R`, `R1`..`R4`, `EWG`, `EDG`, `Alk`, `Cy`, `Any`/`*`) onto any atom with colored
   superscript/subscript rendering and persisted query metadata.
2. `set_query_bond`: Assign ChemDraw query bond types (`single_or_double` / `S/D`,
   `single_or_aromatic` / `S/A`, `double_or_aromatic` / `D/A`, `any`, `ring`, `chain`) with
   authentic solid+dashed visual rendering and persisted query bond metadata.
3. `add_copolymer_brackets`: Wrap one molecule (or two adjacent monomer molecules) in publication
   macromolecular repeat brackets supporting `homopolymer`, `block` (`-b-`), `random` (`ran`),
   `stat`, `alternating` (`alt`), `graft` (`-g-`), and `crosslinked` (`net`) topologies, with
   optional `head` / `tail` end-group callouts.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .reaction_workflow import _unique_name
from .snap_align import _item_bbox, _unwrap_item
from .surgical import _check_not_locked, _find_small_rings, _get_mol_item, _mol_adjacency, _resolve_atom_ref
from .top_journal_primitives import _find_bond_by_ref, make_vector_text, register_canvas_item, style_metrics
from .workbench.canvas import Canvas, _VectorDrawingItem
from .workbench.mol import _DEFAULT_BL
from .workbench.rich import normalize_hex_color, parse_workbench_text

__all__ = [
    "QUERY_ATOM_SPECS",
    "QUERY_BOND_SPECS",
    "COPOLYMER_STYLES",
    "set_query_atom",
    "set_query_bond",
    "add_copolymer_brackets",
]


# Canonical patent / MedChem Markush query atoms:
# key -> (display_markup, plain_symbol, description)
QUERY_ATOM_SPECS: Dict[str, Tuple[str, str, str]] = {
    "a": ("A", "A", "Any atom except hydrogen"),
    "q": ("Q", "Q", "Any heteroatom (non-C, non-H)"),
    "x": ("X", "X", "Any halogen (F, Cl, Br, I)"),
    "m": ("M", "M", "Any metal atom"),
    "ar": ("Ar", "Ar", "Any aryl ring"),
    "het": ("Het", "Het", "Any heteroaryl or heterocycle"),
    "any": ("*", "*", "Any atom including hydrogen"),
    "*": ("*", "*", "Any atom including hydrogen"),
    "alk": ("Alk", "Alk", "Any alkyl group"),
    "cy": ("Cy", "Cy", "Any cycloalkyl group"),
    "ewg": ("EWG", "EWG", "Electron-withdrawing group"),
    "edg": ("EDG", "EDG", "Electron-donating group"),
    "lg": ("LG", "LG", "Leaving group"),
    "pg": ("PG", "PG", "Protecting group"),
    "r": ("R", "R", "Generic substituent R"),
    "r1": ("R^{1}", "R1", "Generic substituent R1"),
    "r2": ("R^{2}", "R2", "Generic substituent R2"),
    "r3": ("R^{3}", "R3", "Generic substituent R3"),
    "r4": ("R^{4}", "R4", "Generic substituent R4"),
    "r5": ("R^{5}", "R5", "Generic substituent R5"),
}

# Canonical ChemDraw query bond types:
# key -> (canonical_name, short_badge, description)
QUERY_BOND_SPECS: Dict[str, Tuple[str, str, str]] = {
    "single_or_double": ("single_or_double", "S/D", "Single or double bond"),
    "s/d": ("single_or_double", "S/D", "Single or double bond"),
    "sd": ("single_or_double", "S/D", "Single or double bond"),
    "single_or_aromatic": ("single_or_aromatic", "S/A", "Single or aromatic bond"),
    "s/a": ("single_or_aromatic", "S/A", "Single or aromatic bond"),
    "sa": ("single_or_aromatic", "S/A", "Single or aromatic bond"),
    "double_or_aromatic": ("double_or_aromatic", "D/A", "Double or aromatic bond"),
    "d/a": ("double_or_aromatic", "D/A", "Double or aromatic bond"),
    "da": ("double_or_aromatic", "D/A", "Double or aromatic bond"),
    "any": ("any", "Any", "Any bond order"),
    "ring": ("ring", "Ring", "Ring bond constraint"),
    "chain": ("chain", "Chain", "Acyclic chain bond constraint"),
}

COPOLYMER_STYLES: Tuple[str, ...] = (
    "homopolymer",
    "block",
    "random",
    "stat",
    "alternating",
    "graft",
    "crosslinked",
)


def set_query_atom(
    wb: Canvas,
    mol_name: str,
    atom_ref: Union[int, str, Tuple[float, float], Dict[str, Any]],
    query_kind: str = "A",
    *,
    color: str = "#7C3AED",
    clear: bool = False,
) -> Dict[str, Any]:
    """Assign a patent/MedChem Markush query atom (`A`, `Q`, `X`, `M`, `Ar`, `Het`, `R1`..`R4`, `EWG`, etc.)."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    nid = _resolve_atom_ref(wb, item, mol, atom_ref)
    nd = mol._nodes[nid]

    if clear or str(query_kind or "").strip().lower() in ("", "none", "clear"):
        nd.pop("query_atom", None)
        nd["element"] = 6
        nd["node_type"] = ""
        nd["label_display"] = ""
        nd["label_spans"] = None
        nd["color"] = "#000000"
        mol._stamp_recipe = None
        return {"ok": True, "mol_name": mol_name, "node_id": nid, "cleared": True}

    raw = str(query_kind).strip()
    key = raw.lower().replace(" ", "")
    if key in QUERY_ATOM_SPECS:
        markup, plain, desc = QUERY_ATOM_SPECS[key]
    else:
        # Allow arbitrary custom Markush symbols like "R'", "X1", "Ar'", "Hal"
        markup = raw
        plain = raw
        desc = f"Custom Markush query atom ({raw})"

    col_hex = normalize_hex_color(color, default="#7C3AED")
    nd["element"] = 0
    nd["node_type"] = "GenericNickname"
    nd["query_atom"] = plain
    nd["num_hydrogens"] = 0
    nd["color"] = col_hex
    nd["label_display"] = markup
    nd["label_just"] = "Center"
    for stale_k in ("label_offset", "label_x", "label_y", "label_dx", "label_dy"):
        nd.pop(stale_k, None)
    nd["label_spans"] = parse_workbench_text(
        markup,
        default_color=col_hex,
        default_size=float(mol.label_size or 11.0),
        auto_chem=False,
    )
    mol._stamp_recipe = None

    qa_log = wb.metadata.setdefault("query_atoms", [])
    if isinstance(qa_log, list):
        qa_log.append({"mol": mol_name, "node_id": nid, "query": plain, "description": desc})

    return {
        "ok": True,
        "mol_name": mol_name,
        "node_id": nid,
        "query_atom": plain,
        "label": markup,
        "description": desc,
        "color": col_hex,
    }


def set_query_bond(
    wb: Canvas,
    mol_name: str,
    bond_ref: Union[str, Sequence[Any]],
    query_kind: str = "single_or_double",
    *,
    color: str = "#7C3AED",
    show_badge: bool = True,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Assign a patent/MedChem query bond (`single_or_double`, `single_or_aromatic`, `double_or_aromatic`, `any`, `ring`, `chain`)."""
    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    bond = _find_bond_by_ref(mol, bond_ref, wb, item)
    if bond is None:
        raise KeyError(f"Bond '{bond_ref}' not found on molecule '{mol_name}'.")

    key = str(query_kind or "single_or_double").strip().lower().replace("-", "_").replace(" ", "_")
    if key not in QUERY_BOND_SPECS:
        valid = ", ".join(sorted({v[0] for v in QUERY_BOND_SPECS.values()}))
        raise ValueError(f"Unknown query_kind '{query_kind}'. Valid options: {valid}")
    canon, badge, desc = QUERY_BOND_SPECS[key]

    col_hex = normalize_hex_color(color, default="#7C3AED")
    u_id, v_id = str(bond["b"]), str(bond["e"])
    ux, uy = float(mol._nodes[u_id]["x"]), float(mol._nodes[u_id]["y"])
    vx, vy = float(mol._nodes[v_id]["x"]), float(mol._nodes[v_id]["y"])
    dx, dy = vx - ux, vy - uy
    L = max(1e-4, math.hypot(dx, dy))
    nx, ny = -dy / L, dx / L
    sm = style_metrics(wb)
    bl = sm["bl"]
    lw_q = sm["lw"] * 0.88

    # Orient (nx, ny) toward the ring interior if this bond belongs to a ring (like double bonds),
    # so the parallel dashed stroke sits INSIDE the ring and the badge sits OUTSIDE cleanly!
    mx, my = 0.5 * (ux + vx), 0.5 * (uy + vy)
    rings = _find_small_rings(mol, max_len=10)
    in_ring_center: Optional[Tuple[float, float]] = None
    for r in rings:
        if u_id in r and v_id in r:
            in_ring_center = (
                sum(float(mol._nodes[n]["x"]) for n in r) / float(len(r)),
                sum(float(mol._nodes[n]["y"]) for n in r) / float(len(r)),
            )
            break
    if in_ring_center is not None:
        if (in_ring_center[0] - mx) * nx + (in_ring_center[1] - my) * ny < 0.0:
            nx, ny = -nx, -ny

    # Persist structured query bond metadata directly on the bond record using native order=1.5 rendering
    # so dashed secondary stroke matches exact ChemDraw bond spacing, atom-label trimming, and ring interior side!
    bond["query_bond"] = canon
    bond["color"] = col_hex
    # Match vector_doc DoublePosition convention: (-dy/L, +dx/L) is "Left", (+dy/L, -dx/L) is "Right"
    left_nx, left_ny = -dy / L, dx / L
    dbl_pos = "Left" if (nx * left_nx + ny * left_ny) >= 0.0 else "Right"
    if canon == "any":
        bond["order"] = 1
        bond["display"] = "Dash"
    elif canon in ("single_or_double", "single_or_aromatic"):
        bond["order"] = 1.5
        bond["display"] = ""
        bond["double_position"] = dbl_pos
    elif canon == "double_or_aromatic":
        bond["order"] = 2
        bond["display"] = ""
        bond["double_position"] = dbl_pos
    mol._stamp_recipe = None

    # Only add an extra exterior dashed line for `double_or_aromatic`; S/D & S/A are natively rendered via order=1.5!
    lines: List[Dict[str, Any]] = []
    texts: List[Any] = []
    if canon == "double_or_aromatic":
        off = 0.25 * bl
        sx_l = ux + dx * 0.20 + nx * off
        sy_l = uy + dy * 0.20 + ny * off
        ex_l = vx - dx * 0.20 + nx * off
        ey_l = vy - dy * 0.20 + ny * off
        lines.append({
            "x0": sx_l,
            "y0": sy_l,
            "x1": ex_l,
            "y1": ey_l,
            "color": col_hex,
            "line_width": lw_q * 0.92,
            "dashed": True,
            "dash_pattern": f"{max(1.8, bl * 0.105):.1f},{max(1.5, bl * 0.085):.1f}",
        })

    if show_badge:
        # Crisp ChemDraw-proportion exterior query indicator (smaller than atom letters, centered on bond midpoint,
        # nudged gently along bond away from any labeled heteroatom like Q so it clearly points to the bond!)
        u_vis = int(mol._nodes[u_id].get("element", 6) or 6) != 6 or bool(mol._nodes[u_id].get("label_spans"))
        v_vis = int(mol._nodes[v_id].get("element", 6) or 6) != 6 or bool(mol._nodes[v_id].get("label_spans"))
        t_shift = 0.12 if (u_vis and not v_vis) else (-0.12 if (v_vis and not u_vis) else 0.0)
        boff = 0.44 * bl
        bx = mx + dx * t_shift - nx * boff
        by = my + dy * t_shift - ny * boff
        lsz = max(6.8, sm["label_size"] * 0.58)
        texts.append(make_vector_text(badge, bx, by, size=lsz, color=col_hex, bold=False))

    overlay_name: Optional[str] = None
    if lines or texts:
        overlay_name = _unique_name(wb, str(name or f"qbond_{mol_name}_{u_id}_{v_id}"))
        vi = _VectorDrawingItem(
            name=overlay_name,
            semantic_role="query_bond_overlay",
            lines=lines,
            texts=texts,
        )
        register_canvas_item(wb, vi)

    qb_log = wb.metadata.setdefault("query_bonds", [])
    if isinstance(qb_log, list):
        qb_log.append({"mol": mol_name, "bond": [u_id, v_id], "query": canon, "badge": badge})

    return {
        "ok": True,
        "mol_name": mol_name,
        "bond": [u_id, v_id],
        "query_bond": canon,
        "badge": badge,
        "description": desc,
        "overlay_name": overlay_name,
        "color": col_hex,
    }


def _square_bracket_pair(
    x0: float,
    y0: float,
    x1: float,
    y1: float,
    *,
    tick: float,
    color: str,
    line_width: float = 1.6,
) -> List[Dict[str, Any]]:
    """Build left `[` and right `]` crisp square brackets spanning (x0..x1, y0..y1)."""
    return [
        # Left `[`
        {"x0": x0, "y0": y0, "x1": x0, "y1": y1, "color": color, "line_width": line_width},
        {"x0": x0, "y0": y0, "x1": x0 + tick, "y1": y0, "color": color, "line_width": line_width},
        {"x0": x0, "y0": y1, "x1": x0 + tick, "y1": y1, "color": color, "line_width": line_width},
        # Right `]`
        {"x0": x1, "y0": y0, "x1": x1, "y1": y1, "color": color, "line_width": line_width},
        {"x0": x1, "y0": y0, "x1": x1 - tick, "y1": y0, "color": color, "line_width": line_width},
        {"x0": x1, "y0": y1, "x1": x1 - tick, "y1": y1, "color": color, "line_width": line_width},
    ]


def _find_polymer_backbone_and_cuts(mol: Any, bl: float) -> Dict[str, Any]:
    """Identify the acyclic polymer main-chain carbon path (excluding aromatic/pendant rings and carbonyl/ester stubs).

    Follows polymer chemistry rules: repeat-unit brackets may ONLY bisect acyclic main-chain single bonds,
    NEVER slicing through pendant phenyl rings or ester/group labels like MeO2C!
    """
    adj = _mol_adjacency(mol)
    rings = _find_small_rings(mol, max_len=10)
    ring_atoms = {n for r in rings for n in r}

    # Acyclic backbone-eligible nodes: non-ring atoms (prefer sp3/sp2 carbons; allow main-chain O/N heteroatoms like PEG/nylon)
    def _is_pendant_carbonyl_leaf(nid: str) -> bool:
        inc = adj.get(nid, ())
        if len(inc) == 1:
            nb, bd = inc[0]
            if str(bd.get("order", "1")) in ("2", "2.0"):
                return True
        return False

    def _is_ester_or_amide_side(nid: str) -> bool:
        """True if node is a carbonyl C=O carbon whose branch terminates in a short ester/acid/amide group."""
        nd = mol._nodes.get(nid) or {}
        if int(nd.get("element", 6) or 6) != 6:
            return False
        inc = adj.get(nid, ())
        has_dbl_o = any(
            str(bd.get("order", "1")) in ("2", "2.0") and int((mol._nodes.get(nb) or {}).get("element", 6) or 6) == 8
            for nb, bd in inc
        )
        if not has_dbl_o:
            return False
        # If one neighbor is a degree-1 or terminal alkoxy (e.g. -OMe/-OH) and only ONE neighbor enters the rest of molecule, it's a pendant ester/acid!
        non_o_c_nbs = [
            nb for nb, bd in inc
            if not (str(bd.get("order", "1")) in ("2", "2.0") and int((mol._nodes.get(nb) or {}).get("element", 6) or 6) == 8)
        ]
        # Count neighbors that lead to >= 2 other heavy atoms (true backbone continuity)
        heavy_branches = 0
        for nb in non_o_c_nbs:
            # BFS avoiding nid
            seen = {nid, nb}
            q = [nb]
            while q and len(seen) < 5:
                cur = q.pop(0)
                for nxt, _ in adj.get(cur, ()):
                    if nxt not in seen:
                        seen.add(nxt)
                        q.append(nxt)
            if len(seen) >= 4:
                heavy_branches += 1
        return heavy_branches <= 1

    eligible = {
        nid for nid, nd in mol._nodes.items()
        if nid not in ring_atoms
        and not _is_pendant_carbonyl_leaf(nid)
        and not nd.get("label_spans")
        and int(nd.get("element", 6) or 6) in (6, 7, 8, 14, 16)
    }
    # Exclude pendant ester/acid carbonyl carbons and their attached alkoxy oxygens/methyls
    pendant_esters = {nid for nid in list(eligible) if _is_ester_or_amide_side(nid)}
    for ec in pendant_esters:
        eligible.discard(ec)
        for nb, _ in adj.get(ec, ()):
            # Discard terminal alkoxy O-CH3 attached solely through this ester carbon
            sub_seen = {ec, nb}
            q = [nb]
            while q and len(sub_seen) < 5:
                cur = q.pop(0)
                for nxt, _ in adj.get(cur, ()):
                    if nxt not in sub_seen:
                        sub_seen.add(nxt)
                        q.append(nxt)
            if len(sub_seen) <= 3:
                for sn in sub_seen:
                    eligible.discard(sn)

    if not eligible:
        eligible = {nid for nid in mol._nodes if nid not in ring_atoms}

    # Find longest simple acyclic single-bond chain within `eligible` (ordered left-to-right by x)
    def _xy(nid: str) -> Tuple[float, float]:
        nd = mol._nodes[nid]
        return float(nd["x"]), float(nd["y"])

    best_path: List[str] = []
    elig_adj: Dict[str, List[str]] = {n: [] for n in eligible}
    for bd in mol._bonds:
        u, v = str(bd["b"]), str(bd["e"])
        if u in eligible and v in eligible and str(bd.get("order", "1")) in ("1", "1.0"):
            elig_adj[u].append(v)
            elig_adj[v].append(u)

    starts = [n for n in eligible if len(elig_adj[n]) <= 1] or list(eligible)
    for st_n in sorted(starts, key=lambda n: (_xy(n)[0], _xy(n)[1])):
        stack = [(st_n, [st_n])]
        while stack:
            cur, path = stack.pop()
            if len(path) > len(best_path) or (
                len(path) == len(best_path)
                and best_path
                and (_xy(path[-1])[0] - _xy(path[0])[0]) > (_xy(best_path[-1])[0] - _xy(best_path[0])[0])
            ):
                best_path = list(path)
            for nxt in elig_adj.get(cur, ()):
                if nxt not in path:
                    stack.append((nxt, path + [nxt]))

    if best_path and _xy(best_path[0])[0] > _xy(best_path[-1])[0]:
        best_path.reverse()

    return {
        "backbone": best_path,
        "ring_atoms": ring_atoms,
        "adj": adj,
    }


def _subtree_excluding_edge(mol: Any, adj: Dict[str, List[Tuple[str, Any]]], start: str, blocked: str) -> List[str]:
    seen = {blocked, start}
    out = [start]
    q = [start]
    while q:
        cur = q.pop(0)
        for nb, _ in adj.get(cur, ()):
            if nb not in seen:
                seen.add(nb)
                out.append(nb)
                q.append(nb)
    return out


def _nodes_bbox(mol: Any, nids: Sequence[str], bl: float) -> Tuple[float, float, float, float]:
    xs, ys = [], []
    sz = float(mol.label_size or 10.0)
    for n in nids:
        nd = mol._nodes.get(n)
        if not nd:
            continue
        x, y = float(nd["x"]), float(nd["y"])
        xs.append(x)
        ys.append(y)
        if nd.get("label_spans"):
            from .workbench.rich import measure_rich_spans
            w_est, h_est = measure_rich_spans(nd["label_spans"], default_size=sz)
            w_est = max(0.75 * sz, w_est)
            h_est = max(0.95 * sz, h_est)
            just = str(nd.get("label_just", "Left")).lower()
            if just == "right":
                xs.extend([x + 0.38 * sz - w_est, x + 0.38 * sz])
            elif just == "center":
                xs.extend([x - 0.5 * w_est, x + 0.5 * w_est])
            else:
                xs.extend([x - 0.38 * sz, x - 0.38 * sz + w_est])
            ys.extend([y - 0.55 * h_est, y + 0.55 * h_est])
        elif int(nd.get("element", 6) or 6) != 6:
            xs.extend([x - 0.45 * sz, x + 0.45 * sz])
            ys.extend([y - 0.50 * sz, y + 0.50 * sz])
    if not xs:
        return (0.0, 0.0, 0.0, 0.0)
    return (min(xs), min(ys), max(xs), max(ys))


_LEFT_FLIP_POLYMER_GROUPS: Dict[str, str] = {
    "co2me": "MeO2C",
    "co2et": "EtO2C",
    "co2h": "HO2C",
    "co2tbu": "tBuO2C",
    "co2bn": "BnO2C",
    "cooh": "HOOC",
    "conh2": "H2NOC",
    "cho": "OHC",
    "ome": "MeO",
    "oet": "EtO",
    "oac": "AcO",
    "obz": "BzO",
    "obn": "BnO",
    "oh": "HO",
    "nh2": "H2N",
    "nhac": "AcHN",
    "nhboc": "BocHN",
    "cn": "NC",
    "cf3": "F3C",
    "no2": "O2N",
}


def _flip_pendant_label_inward(mol: Any, term_nid: str, bb_set: set, adj: Dict[str, List[Tuple[str, Any]]], toward: str) -> None:
    """Orient multi-char terminal pendant abbreviation (e.g. CO2Me <-> MeO2C) so it extends INWARD
    over the repeat unit instead of poking outward into the bracket gap and forcing abnormal bond stretching!
    """
    from .workbench.rich import parse_workbench_text

    for nb, _ in adj.get(term_nid, ()):
        if nb in bb_set:
            continue
        nd = mol._nodes.get(nb)
        if not nd or not nd.get("label_spans"):
            continue
        raw_txt = "".join(sp.text for sp in nd["label_spans"]).strip()
        low = raw_txt.lower().replace("₂", "2").replace("₃", "3")
        if toward == "left" and low in _LEFT_FLIP_POLYMER_GROUPS:
            flipped = _LEFT_FLIP_POLYMER_GROUPS[low]
            sz = float(nd["label_spans"][0].size or mol.label_size or 11.0)
            col = str(nd["label_spans"][0].color or "#000000")
            nd["label_spans"] = parse_workbench_text(flipped, default_size=sz, default_color=col, auto_chem=True)
            nd["label_just"] = "Right"
            # Flip stale Left-justified label_offset (-0.36*sz) to Right-justified (+0.36*sz) so trailing 'C' rivets onto the bond tip!
            nd["label_offset"] = (round(0.36 * sz, 2), round(0.36 * sz, 2))
            nd.pop("label_x", None)
            nd.pop("label_y", None)
            nd.pop("label_dx", None)
            nd.pop("label_dy", None)
            mol._stamp_recipe = None


def _sp3_terminal_extension(
    mol: Any,
    term_nid: str,
    inner_nid: str,
    bb_set: set,
    adj: Dict[str, List[Tuple[str, Any]]],
    side: str,
    bl: float,
) -> Tuple[float, float]:
    """Compute a chemically valid 120-deg sp3 zigzag continuation vector for a polymer terminal carbon,
    and rotate any blocking pendant strictly to the complementary 120-deg vertical axis (-90 peak / +90 valley).

    Guarantees ZERO 90-degree T-junctions and strictly authentic 120-degree tetrahedral zigzag angles!
    """
    tx, ty = float(mol._nodes[term_nid]["x"]), float(mol._nodes[term_nid]["y"])
    ix, iy = float(mol._nodes[inner_nid]["x"]), float(mol._nodes[inner_nid]["y"])
    # Screen Y is downward: if ty < iy the incoming backbone bond rose UP to a PEAK; if ty > iy it dropped DOWN to a VALLEY.
    is_peak = ty <= iy

    if side == "right":
        ext_ang_deg = 30.0 if is_peak else -30.0
    else:
        ext_ang_deg = 150.0 if is_peak else -150.0
    pendant_axis_deg = -90.0 if is_peak else 90.0

    ext_rad = math.radians(ext_ang_deg)
    ux_ext, uy_ext = math.cos(ext_rad), math.sin(ext_rad)

    pendant_roots = [nb for nb, _ in adj.get(term_nid, ()) if nb not in bb_set]
    for idx_p, nb in enumerate(pendant_roots):
        sub_nodes = _subtree_excluding_edge(mol, adj, nb, term_nid)
        nx0, ny0 = float(mol._nodes[nb]["x"]), float(mol._nodes[nb]["y"])
        vx_p, vy_p = nx0 - tx, ny0 - ty
        vl = max(1e-4, math.hypot(vx_p, vy_p))
        cos_ang = (vx_p / vl) * ux_ext + (vy_p / vl) * uy_ext
        # Check if this pendant bond points near the 120-deg continuation ray OR any subtree atom blocks that ray
        blocks_ext = cos_ang > 0.45
        if not blocks_ext:
            for sn in sub_nodes:
                rx = float(mol._nodes[sn]["x"]) - tx
                ry = float(mol._nodes[sn]["y"]) - ty
                proj = rx * ux_ext + ry * uy_ext
                perp = abs(-rx * uy_ext + ry * ux_ext)
                if proj > 0.15 * bl and perp < 0.62 * bl:
                    blocks_ext = True
                    break
        if not blocks_ext:
            continue

        # Rotate pendant rigidly onto the true 120-deg sp3 open axis (UP for peak, DOWN for valley)!
        cur_ang = math.atan2(vy_p, vx_p)
        target_deg = pendant_axis_deg if idx_p == 0 else (pendant_axis_deg + (28.0 if side == "right" else -28.0))
        d_ang = math.radians(target_deg) - cur_ang
        cs, sn_a = math.cos(d_ang), math.sin(d_ang)
        for sn in sub_nodes:
            rx = float(mol._nodes[sn]["x"]) - tx
            ry = float(mol._nodes[sn]["y"]) - ty
            mol._nodes[sn]["x"] = round(tx + rx * cs - ry * sn_a, 2)
            mol._nodes[sn]["y"] = round(ty + rx * sn_a + ry * cs, 2)
        for sn in sub_nodes:
            if hasattr(mol, "_auto_orient_node_label"):
                mol._auto_orient_node_label(sn)
        mol._stamp_recipe = None

    return (ux_ext, uy_ext)


def add_copolymer_brackets(
    wb: Canvas,
    mol_name: str,
    *,
    style: str = "block",
    repeat_a: str = "m",
    repeat_b: str = "n",
    second_mol: Optional[str] = None,
    split_ratio: float = 0.5,
    head: Optional[str] = None,
    tail: Optional[str] = None,
    graft_label: Optional[str] = None,
    color: str = "#0F172A",
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Wrap a polymer or copolymer structure in IUPAC/ChemDraw-authentic repeat brackets.

    Strictly obeys polymer structural & tetrahedral sp3 chemistry:
    - Preserves complete repeat units (never slicing a 2-carbon vinyl monomer down to 1 carbon!).
    - Every terminal continuation bond strictly follows the 120-deg sp3 zigzag angle (ZERO 90-deg T-junctions!).
    - Inter-block bridge bonds preserve their natural 120-deg slant without stretching into deformed rods;
      pendant labels adjacent to an inner bracket orient cleanly inward (e.g. MeO2C) to keep bond lengths authentic.
    """
    st = str(style or "block").strip().lower().replace("-", "_").replace(" ", "_")
    alias_map = {
        "homo": "homopolymer",
        "single": "homopolymer",
        "b": "block",
        "ran": "random",
        "statistical": "stat",
        "alt": "alternating",
        "g": "graft",
        "net": "crosslinked",
        "network": "crosslinked",
    }
    st = alias_map.get(st, st)
    if st not in COPOLYMER_STYLES:
        raise ValueError(f"Unknown copolymer style '{style}'. Valid styles: {', '.join(COPOLYMER_STYLES)}")

    it1 = _unwrap_item(wb.get(mol_name))
    mol1 = getattr(it1, "mol", None)
    sm = style_metrics(wb)
    bl = sm["bl"]
    lw_br = sm["lw"] * 1.10
    lw_bond = sm["lw"]
    col_hex = normalize_hex_color(color, default="#0F172A")
    lsz = max(8.0, sm["label_size"])

    it2 = _unwrap_item(wb.get(second_mol)) if second_mol else None
    mol2 = getattr(it2, "mol", None) if it2 is not None else None

    pad_y = 0.28 * bl
    tick = 0.26 * bl
    lines: List[Dict[str, Any]] = []
    texts: List[Any] = []
    sub_a = str(repeat_a or "m").strip()
    sub_b = str(repeat_b or "n").strip()

    def _emit_ray_bond(px: float, py: float, ux: float, uy: float, length_pt: float) -> Tuple[float, float]:
        """Emit a true 120-deg sp3 continuation single bond of exact standard 1.0 BL length."""
        ex, ey = px + ux * length_pt, py + uy * length_pt
        lines.append({"x0": px, "y0": py, "x1": ex, "y1": ey, "color": col_hex, "line_width": lw_bond})
        return (ex, ey)

    def _backbone_bracket_ys(bb_nodes: Sequence[Tuple[float, float]], cross_pts_y: Sequence[float]) -> Tuple[float, float]:
        """Compute Macromolecules/IUPAC backbone-spanning bracket vertical bounds.

        Encloses the main-chain zigzag & crossing continuation bonds cleanly while letting bulky
        pendant groups (Ph, CO2Me, etc.) hang naturally outside the vertical bracket band so
        EVERY backbone single bond remains strictly 1.00 BL with ZERO stretching!
        """
        ys_ref = [float(p[1]) for p in bb_nodes] + [float(cy) for cy in cross_pts_y]
        if not ys_ref:
            return (y0 - pad_y, y1 + pad_y)
        return (min(ys_ref) - 0.36 * bl, max(ys_ref) + 0.38 * bl)

    x0, y0, x1, y1 = _item_bbox(it1)
    tick = 0.18 * bl

    if st == "alternating" and it2 is not None and mol1 is not None and mol2 is not None:
        # Dual-monomer alternating copolymer `[ A — B ]_n` with strictly 1.00 BL terminal bonds & 1.12 BL bridge!
        info1 = _find_polymer_backbone_and_cuts(mol1, bl)
        info2 = _find_polymer_backbone_and_cuts(mol2, bl)
        bb1_n, bb2_n = info1["backbone"], info2["backbone"]
        if _item_bbox(it2)[0] < _item_bbox(it1)[0]:
            it1, it2, mol1, mol2, info1, info2, bb1_n, bb2_n = it2, it1, mol2, mol1, info2, info1, bb2_n, bb1_n
        ux1_L, uy1_L = _sp3_terminal_extension(mol1, bb1_n[0], bb1_n[1], set(bb1_n), info1["adj"], "left", bl) if len(bb1_n) >= 2 else (-0.866, 0.5)
        ux1_R, uy1_R = _sp3_terminal_extension(mol1, bb1_n[-1], bb1_n[-2], set(bb1_n), info1["adj"], "right", bl) if len(bb1_n) >= 2 else (0.866, 0.5)
        ux2_R, uy2_R = _sp3_terminal_extension(mol2, bb2_n[-1], bb2_n[-2], set(bb2_n), info2["adj"], "right", bl) if len(bb2_n) >= 2 else (0.866, -0.5)
        p1_L = (float(mol1._nodes[bb1_n[0]]["x"]), float(mol1._nodes[bb1_n[0]]["y"]))
        p1_R = (float(mol1._nodes[bb1_n[-1]]["x"]), float(mol1._nodes[bb1_n[-1]]["y"]))
        p2_L = (float(mol2._nodes[bb2_n[0]]["x"]), float(mol2._nodes[bb2_n[0]]["y"]))
        target_p2L = (p1_R[0] + ux1_R * 1.12 * bl, p1_R[1] + uy1_R * 1.12 * bl)
        it2.translate(target_p2L[0] - p2_L[0], target_p2L[1] - p2_L[1])
        p2_L = (float(mol2._nodes[bb2_n[0]]["x"]), float(mol2._nodes[bb2_n[0]]["y"]))
        p2_R = (float(mol2._nodes[bb2_n[-1]]["x"]), float(mol2._nodes[bb2_n[-1]]["y"]))
        ex_l = _emit_ray_bond(p1_L[0], p1_L[1], ux1_L, uy1_L, 1.00 * bl)
        lines.append({"x0": p1_R[0], "y0": p1_R[1], "x1": p2_L[0], "y1": p2_L[1], "color": col_hex, "line_width": lw_bond})
        ex_r = _emit_ray_bond(p2_R[0], p2_R[1], ux2_R, uy2_R, 1.00 * bl)
        bx0 = p1_L[0] + ux1_L * (0.50 * bl)
        bx1 = p2_R[0] + ux2_R * (0.50 * bl)
        all_bb = [(float(mol1._nodes[n]["x"]), float(mol1._nodes[n]["y"])) for n in bb1_n] + [(float(mol2._nodes[n]["x"]), float(mol2._nodes[n]["y"])) for n in bb2_n]
        by0, by1 = _backbone_bracket_ys(all_bb, [ex_l[1], ex_r[1], 0.5 * (p1_R[1] + p2_L[1])])
        lines.extend(_square_bracket_pair(bx0, by0, bx1, by1, tick=tick, color=col_hex, line_width=lw_br))
        texts.append(make_vector_text(sub_b, bx1 + 0.22 * bl, by1 + 0.08 * bl, size=lsz * 0.90, color=col_hex, italic=True))
        top_ref_y = min(_item_bbox(it1)[1], _item_bbox(it2)[1], by0)
        texts.append(make_vector_text("-alt-", 0.5 * (bx0 + bx1), top_ref_y - 0.32 * bl, size=lsz * 0.80, color="#1D4ED8", italic=True))
        outer_left, outer_right, mid_y = bx0, bx1, 0.5 * (by0 + by1)

    elif st == "crosslinked" and it2 is not None and mol1 is not None and mol2 is not None:
        # Dual-chain crosslinked network: stack Chain B cleanly below Chain A and connect with dashed crosslink bridge!
        def _bracket_chain(it_c, mol_c):
            inf_c = _find_polymer_backbone_and_cuts(mol_c, bl)
            bb_c = inf_c["backbone"]
            uxL, uyL = _sp3_terminal_extension(mol_c, bb_c[0], bb_c[1], set(bb_c), inf_c["adj"], "left", bl) if len(bb_c) >= 2 else (-0.866, 0.5)
            uxR, uyR = _sp3_terminal_extension(mol_c, bb_c[-1], bb_c[-2], set(bb_c), inf_c["adj"], "right", bl) if len(bb_c) >= 2 else (0.866, 0.5)
            pL_c = (float(mol_c._nodes[bb_c[0]]["x"]), float(mol_c._nodes[bb_c[0]]["y"]))
            pR_c = (float(mol_c._nodes[bb_c[-1]]["x"]), float(mol_c._nodes[bb_c[-1]]["y"]))
            exL_c = _emit_ray_bond(pL_c[0], pL_c[1], uxL, uyL, 1.00 * bl)
            exR_c = _emit_ray_bond(pR_c[0], pR_c[1], uxR, uyR, 1.00 * bl)
            c_bx0 = pL_c[0] + uxL * (0.50 * bl)
            c_bx1 = pR_c[0] + uxR * (0.50 * bl)
            c_by0, c_by1 = _backbone_bracket_ys([(float(mol_c._nodes[n]["x"]), float(mol_c._nodes[n]["y"])) for n in bb_c], [exL_c[1], exR_c[1]])
            return c_bx0, c_by0, c_bx1, c_by1

        # Align Chain B horizontally centered under Chain A with clear vertical room for pendants
        a_x0, a_y0, a_x1, a_y1 = _item_bbox(it1)
        b_x0, b_y0, b_x1, b_y1 = _item_bbox(it2)
        it2.translate(0.5 * (a_x0 + a_x1) - 0.5 * (b_x0 + b_x1), (a_y1 + 1.35 * bl) - b_y0)
        ax_0, ay_0, ax_1, ay_1 = _bracket_chain(it1, mol1)
        bx_0, by_0, bx_1, by_1 = _bracket_chain(it2, mol2)
        lines.extend(_square_bracket_pair(ax_0, ay_0, ax_1, ay_1, tick=tick, color=col_hex, line_width=lw_br))
        lines.extend(_square_bracket_pair(bx_0, by_0, bx_1, by_1, tick=tick, color=col_hex, line_width=lw_br))
        texts.append(make_vector_text(sub_a, ax_1 + 0.22 * bl, ay_1 + 0.08 * bl, size=lsz * 0.88, color=col_hex, italic=True))
        texts.append(make_vector_text(sub_b, bx_1 + 0.22 * bl, by_1 + 0.08 * bl, size=lsz * 0.88, color=col_hex, italic=True))
        # Crisp blue vertical crosslink bridge connecting the two polymer chains
        cl_x = 0.5 * (max(ax_0, bx_0) + min(ax_1, bx_1))
        lines.append({"x0": cl_x, "y0": ay_1, "x1": cl_x, "y1": by_0, "color": "#1D4ED8", "line_width": lw_bond * 1.15, "dashed": True})
        texts.append(make_vector_text("-net-", cl_x + 0.42 * bl, 0.5 * (ay_1 + by_0), size=lsz * 0.78, color="#1D4ED8", italic=True, just="Left"))
        outer_left, outer_right, mid_y = min(ax_0, bx_0), max(ax_1, bx_1), 0.5 * (ay_0 + by_1)

    elif st in ("homopolymer", "alternating", "crosslinked"):
        if mol1 is not None:
            info = _find_polymer_backbone_and_cuts(mol1, bl)
            bb = info["backbone"]
            adj1 = info["adj"]
            bb_set = set(bb)
            if len(bb) >= 2:
                ux_L, uy_L = _sp3_terminal_extension(mol1, bb[0], bb[1], bb_set, adj1, "left", bl)
                ux_R, uy_R = _sp3_terminal_extension(mol1, bb[-1], bb[-2], bb_set, adj1, "right", bl)
                x0, y0, x1, y1 = _item_bbox(it1)
                nL, nR = bb[0], bb[-1]
                pL = (float(mol1._nodes[nL]["x"]), float(mol1._nodes[nL]["y"]))
                pR = (float(mol1._nodes[nR]["x"]), float(mol1._nodes[nR]["y"]))
                bb_coords = [(float(mol1._nodes[n]["x"]), float(mol1._nodes[n]["y"])) for n in bb]
                # Keep full repeat unit inside brackets unless >= 4 backbone carbons with unadorned terminal stubs
                use_existing_L = len(bb) >= 4 and len(adj1.get(nL, ())) == 1
                use_existing_R = len(bb) >= 4 and len(adj1.get(nR, ())) == 1
                cross_ys: List[float] = []
                if use_existing_L:
                    pL_next = (float(mol1._nodes[bb[1]]["x"]), float(mol1._nodes[bb[1]]["y"]))
                    bx0 = 0.5 * (pL[0] + pL_next[0])
                    mid_y_L = 0.5 * (pL[1] + pL_next[1])
                    cross_ys.append(mid_y_L)
                else:
                    # Strictly 1.00 BL continuation bond; bracket bisects its exact midpoint!
                    exL = _emit_ray_bond(pL[0], pL[1], ux_L, uy_L, 1.00 * bl)
                    bx0 = pL[0] + ux_L * (0.50 * bl)
                    mid_y_L = pL[1] + uy_L * (0.50 * bl)
                    cross_ys.extend([mid_y_L, exL[1]])
                if use_existing_R:
                    pR_prev = (float(mol1._nodes[bb[-2]]["x"]), float(mol1._nodes[bb[-2]]["y"]))
                    bx1 = 0.5 * (pR[0] + pR_prev[0])
                    mid_y_R = 0.5 * (pR[1] + pR_prev[1])
                    cross_ys.append(mid_y_R)
                else:
                    # Strictly 1.00 BL continuation bond; bracket bisects its exact midpoint!
                    exR = _emit_ray_bond(pR[0], pR[1], ux_R, uy_R, 1.00 * bl)
                    bx1 = pR[0] + ux_R * (0.50 * bl)
                    mid_y_R = pR[1] + uy_R * (0.50 * bl)
                    cross_ys.extend([mid_y_R, exR[1]])
                by0, by1 = _backbone_bracket_ys(bb_coords, cross_ys)
                mid_y = 0.5 * (mid_y_L + mid_y_R)
            else:
                bx0, bx1 = x0 - 0.32 * bl, x1 + 0.32 * bl
                mid_y = 0.5 * (y0 + y1)
                _emit_ray_bond(x0, mid_y, -1.0, 0.0, 0.85 * bl)
                _emit_ray_bond(x1, mid_y, 1.0, 0.0, 0.85 * bl)
                by0, by1 = y0 - pad_y, y1 + pad_y
        else:
            bx0, bx1, mid_y = x0 + 0.12 * (x1 - x0), x1 - 0.12 * (x1 - x0), 0.5 * (y0 + y1)
            by0, by1 = y0 - pad_y, y1 + pad_y

        lines.extend(_square_bracket_pair(bx0, by0, bx1, by1, tick=tick, color=col_hex, line_width=lw_br))
        sub_txt = sub_b if (st == "homopolymer" and repeat_a == "m") else (sub_a if st != "crosslinked" else (sub_a if repeat_a != "m" else "x"))
        texts.append(make_vector_text(sub_txt, bx1 + 0.22 * bl, by1 + 0.08 * bl, size=lsz * 0.90, color=col_hex, bold=False, italic=True))
        top_ref_y = min(y0, by0)
        if st == "alternating":
            texts.append(make_vector_text("alt", 0.5 * (bx0 + bx1), top_ref_y - 0.30 * bl, size=lsz * 0.80, color="#1D4ED8", italic=True))
        elif st == "crosslinked":
            mx = 0.5 * (bx0 + bx1)
            lines.append({"x0": mx, "y0": by0 - 0.45 * bl, "x1": mx, "y1": by0, "color": col_hex, "line_width": lw_bond, "dashed": True})
            lines.append({"x0": mx, "y0": by1, "x1": mx, "y1": by1 + 0.45 * bl, "color": col_hex, "line_width": lw_bond, "dashed": True})
            texts.append(make_vector_text("net", bx1 + 0.28 * bl, by0 - 0.06 * bl, size=lsz * 0.78, color="#1D4ED8", italic=True))
        outer_left, outer_right = bx0, bx1

    elif st in ("block", "random", "stat"):
        if it2 is not None and mol1 is not None and mol2 is not None:
            # Dual-monomer copolymer: strictly uniform 1.00 BL terminal bonds + compact ~1.18 BL 120-deg bridge!
            info1 = _find_polymer_backbone_and_cuts(mol1, bl)
            info2 = _find_polymer_backbone_and_cuts(mol2, bl)
            bb1, bb2 = info1["backbone"], info2["backbone"]
            ax0, ay0, ax1, ay1 = _item_bbox(it1)
            cx0, cy0, cx1, cy1 = _item_bbox(it2)
            if cx0 < ax0:
                it1, it2 = it2, it1
                mol1, mol2 = mol2, mol1
                info1, info2 = info2, info1
                bb1, bb2 = bb2, bb1
            if len(bb1) >= 2:
                ux1_L, uy1_L = _sp3_terminal_extension(mol1, bb1[0], bb1[1], set(bb1), info1["adj"], "left", bl)
                ux1_R, uy1_R = _sp3_terminal_extension(mol1, bb1[-1], bb1[-2], set(bb1), info1["adj"], "right", bl)
            else:
                ux1_L, uy1_L, ux1_R, uy1_R = -0.866, 0.5, 0.866, 0.5
            if len(bb2) >= 2:
                ux2_L, uy2_L = _sp3_terminal_extension(mol2, bb2[0], bb2[1], set(bb2), info2["adj"], "left", bl)
                ux2_R, uy2_R = _sp3_terminal_extension(mol2, bb2[-1], bb2[-2], set(bb2), info2["adj"], "right", bl)
            else:
                ux2_L, uy2_L, ux2_R, uy2_R = -0.866, -0.5, 0.866, -0.5

            ax0, ay0, ax1, ay1 = _item_bbox(it1)
            cx0, cy0, cx1, cy1 = _item_bbox(it2)
            p1_L = (float(mol1._nodes[bb1[0]]["x"]), float(mol1._nodes[bb1[0]]["y"])) if bb1 else (ax0, 0.5 * (ay0 + ay1))
            p1_R = (float(mol1._nodes[bb1[-1]]["x"]), float(mol1._nodes[bb1[-1]]["y"])) if bb1 else (ax1, 0.5 * (ay0 + ay1))
            p2_L = (float(mol2._nodes[bb2[0]]["x"]), float(mol2._nodes[bb2[0]]["y"])) if bb2 else (cx0, 0.5 * (cy0 + cy1))

            # Uniform ~1.18 BL bridge bond strictly along 120-deg exit ray (ZERO stretched rods!)
            bridge_len = 1.18 * bl
            target_p2L = (p1_R[0] + ux1_R * bridge_len, p1_R[1] + uy1_R * bridge_len)
            it2.translate(target_p2L[0] - p2_L[0], target_p2L[1] - p2_L[1])
            ax0, ay0, ax1, ay1 = _item_bbox(it1)
            cx0, cy0, cx1, cy1 = _item_bbox(it2)
            p2_L = (float(mol2._nodes[bb2[0]]["x"]), float(mol2._nodes[bb2[0]]["y"])) if bb2 else target_p2L
            p2_R = (float(mol2._nodes[bb2[-1]]["x"]), float(mol2._nodes[bb2[-1]]["y"])) if bb2 else (cx1, target_p2L[1])

            ex_l = _emit_ray_bond(p1_L[0], p1_L[1], ux1_L, uy1_L, 1.00 * bl)
            lines.append({"x0": p1_R[0], "y0": p1_R[1], "x1": p2_L[0], "y1": p2_L[1], "color": col_hex, "line_width": lw_bond})
            ex_r = _emit_ray_bond(p2_R[0], p2_R[1], ux2_R, uy2_R, 1.00 * bl)

            ba0 = p1_L[0] + ux1_L * (0.50 * bl)
            ba1 = p1_R[0] + (p2_L[0] - p1_R[0]) * 0.24
            bb0 = p1_R[0] + (p2_L[0] - p1_R[0]) * 0.78
            bb1 = p2_R[0] + ux2_R * (0.50 * bl)

            all_bb = (
                [(float(mol1._nodes[n]["x"]), float(mol1._nodes[n]["y"])) for n in info1["backbone"]]
                + [(float(mol2._nodes[n]["x"]), float(mol2._nodes[n]["y"])) for n in info2["backbone"]]
            )
            by0, by1 = _backbone_bracket_ys(all_bb, [ex_l[1], ex_r[1], 0.5 * (p1_R[1] + p2_L[1])])
            top_all_y = min(ay0, cy0, by0)
            mid_y = 0.5 * (p1_R[1] + p2_L[1])
        elif mol1 is not None:
            # Single-chain block copolymer following Macromolecules / IUPAC standards:
            # 1. Preserve COMPLETE repeat units with STRICTLY uniform 1.00 BL terminal continuation bonds.
            # 2. Keep inter-block bridge bond at natural ~1.18 BL along its exact 120-deg zigzag vector (NEVER 2x rods!).
            # 3. Backbone-height square brackets let bulky pendants (Ph, CO2Me) hang naturally outside without collision!
            info = _find_polymer_backbone_and_cuts(mol1, bl)
            bb = info["backbone"]
            adj1 = info["adj"]
            bb_set = set(bb)
            cut_idx: Optional[int] = None
            if len(bb) >= 4:
                target_i = max(1, min(len(bb) - 3, int(round(len(bb) * float(split_ratio))) - 1))
                cut_idx = target_i
            elif len(bb) == 3:
                cut_idx = 0 if float(split_ratio) <= 0.5 else 1

            if cut_idx is not None:
                u_cut, v_cut = bb[cut_idx], bb[cut_idx + 1]
                ux_L, uy_L = _sp3_terminal_extension(mol1, bb[0], bb[1], bb_set, adj1, "left", bl)
                ux_R, uy_R = _sp3_terminal_extension(mol1, bb[-1], bb[-2], bb_set, adj1, "right", bl)
                # Flip inner u_cut pendant label inward (CO2Me -> MeO2C) so it never crowds Block B's bulky pendant (e.g. Ph)!
                _flip_pendant_label_inward(mol1, u_cut, bb_set, adj1, toward="left")

                sub_R = _subtree_excluding_edge(mol1, adj1, v_cut, u_cut)
                pu = (float(mol1._nodes[u_cut]["x"]), float(mol1._nodes[u_cut]["y"]))
                pv = (float(mol1._nodes[v_cut]["x"]), float(mol1._nodes[v_cut]["y"]))

                # Gentle <=20% extension ONLY if needed so `]m [` have clean subscript breathing room (total bridge <= 1.20 BL!)
                bdx, bdy = pv[0] - pu[0], pv[1] - pu[1]
                blen = max(1e-4, math.hypot(bdx, bdy))
                target_bridge = 1.20 * bl
                if blen < target_bridge:
                    bux, buy = bdx / blen, bdy / blen
                    add_len = target_bridge - blen
                    sdx, sdy = bux * add_len, buy * add_len
                    for sn in sub_R:
                        mol1._nodes[sn]["x"] = round(float(mol1._nodes[sn]["x"]) + sdx, 2)
                        mol1._nodes[sn]["y"] = round(float(mol1._nodes[sn]["y"]) + sdy, 2)
                    mol1._stamp_recipe = None

                x0, y0, x1, y1 = _item_bbox(it1)
                pL_end = (float(mol1._nodes[bb[0]]["x"]), float(mol1._nodes[bb[0]]["y"]))
                pR_end = (float(mol1._nodes[bb[-1]]["x"]), float(mol1._nodes[bb[-1]]["y"]))
                pu = (float(mol1._nodes[u_cut]["x"]), float(mol1._nodes[u_cut]["y"]))
                pv = (float(mol1._nodes[v_cut]["x"]), float(mol1._nodes[v_cut]["y"]))
                bb_coords = [(float(mol1._nodes[n]["x"]), float(mol1._nodes[n]["y"])) for n in bb]

                use_stub_L = len(bb) >= 6 and len(adj1.get(bb[0], ())) == 1
                cross_ys: List[float] = [0.5 * (pu[1] + pv[1])]
                if use_stub_L:
                    ba0 = 0.5 * (pL_end[0] + float(mol1._nodes[bb[1]]["x"]))
                    cross_ys.append(0.5 * (pL_end[1] + float(mol1._nodes[bb[1]]["y"])))
                else:
                    ex_l_pt = _emit_ray_bond(pL_end[0], pL_end[1], ux_L, uy_L, 1.00 * bl)
                    ba0 = pL_end[0] + ux_L * (0.50 * bl)
                    cross_ys.extend([pL_end[1] + uy_L * (0.50 * bl), ex_l_pt[1]])

                # Inner brackets cleanly bisect the natural ~1.20 BL bridge bond (clear of u_cut vertical pendant stem!)
                ba1 = pu[0] + (pv[0] - pu[0]) * 0.28
                bb0 = pu[0] + (pv[0] - pu[0]) * 0.80

                use_stub_R = len(bb) >= 6 and len(adj1.get(bb[-1], ())) == 1
                if use_stub_R:
                    bb1 = 0.5 * (pR_end[0] + float(mol1._nodes[bb[-2]]["x"]))
                    cross_ys.append(0.5 * (pR_end[1] + float(mol1._nodes[bb[-2]]["y"])))
                else:
                    ex_r_pt = _emit_ray_bond(pR_end[0], pR_end[1], ux_R, uy_R, 1.00 * bl)
                    bb1 = pR_end[0] + ux_R * (0.50 * bl)
                    cross_ys.extend([pR_end[1] + uy_R * (0.50 * bl), ex_r_pt[1]])

                by0, by1 = _backbone_bracket_ys(bb_coords, cross_ys)
                top_all_y = min(y0, by0)
                mid_y = 0.5 * (pu[1] + pv[1])
            else:
                by0, by1 = y0 - pad_y, y1 + pad_y
                ba0, bb1 = x0 - 0.32 * bl, x1 + 0.32 * bl
                mid_x = 0.5 * (ba0 + bb1)
                ba1, bb0 = mid_x - 0.32 * bl, mid_x + 0.32 * bl
                top_all_y = by0
                mid_y = 0.5 * (by0 + by1)
                _emit_ray_bond(x0, mid_y, -1.0, 0.0, 0.85 * bl)
                _emit_ray_bond(x1, mid_y, 1.0, 0.0, 0.85 * bl)
        else:
            w = max(2.0 * bl, x1 - x0)
            by0, by1 = y0 - pad_y, y1 + pad_y
            gap = 0.36 * bl
            split_x = x0 + max(0.28, min(0.72, float(split_ratio))) * w
            ba0, ba1 = x0 + 0.06 * w, split_x - gap
            bb0, bb1 = split_x + gap, x1 - 0.06 * w
            top_all_y = by0
            mid_y = 0.5 * (by0 + by1)

        lines.extend(_square_bracket_pair(ba0, by0, ba1, by1, tick=tick, color=col_hex, line_width=lw_br))
        lines.extend(_square_bracket_pair(bb0, by0, bb1, by1, tick=tick, color=col_hex, line_width=lw_br))
        texts.append(make_vector_text(sub_a, ba1 + 0.20 * bl, by1 + 0.08 * bl, size=lsz * 0.88, color=col_hex, bold=False, italic=True))
        texts.append(make_vector_text(sub_b, bb1 + 0.20 * bl, by1 + 0.08 * bl, size=lsz * 0.88, color=col_hex, bold=False, italic=True))

        tag = "-block-" if st == "block" else ("-ran-" if st == "random" else "-stat-")
        tag_x = 0.5 * (ba1 + bb0)
        texts.append(make_vector_text(tag, tag_x, top_all_y - 0.34 * bl, size=lsz * 0.78, color="#1D4ED8", italic=True))
        outer_left, outer_right = ba0, bb1

    else:  # graft
        # Main chain: strictly 1.00 BL continuation bonds + backbone-height brackets (never slicing through pendants!)
        inf_g1 = _find_polymer_backbone_and_cuts(mol1, bl) if mol1 is not None else None
        bb_g1 = inf_g1["backbone"] if inf_g1 else []
        if mol1 is not None and len(bb_g1) >= 2:
            uxL, uyL = _sp3_terminal_extension(mol1, bb_g1[0], bb_g1[1], set(bb_g1), inf_g1["adj"], "left", bl)
            uxR, uyR = _sp3_terminal_extension(mol1, bb_g1[-1], bb_g1[-2], set(bb_g1), inf_g1["adj"], "right", bl)
            pL_g = (float(mol1._nodes[bb_g1[0]]["x"]), float(mol1._nodes[bb_g1[0]]["y"]))
            pR_g = (float(mol1._nodes[bb_g1[-1]]["x"]), float(mol1._nodes[bb_g1[-1]]["y"]))
            exL_g = _emit_ray_bond(pL_g[0], pL_g[1], uxL, uyL, 1.00 * bl)
            exR_g = _emit_ray_bond(pR_g[0], pR_g[1], uxR, uyR, 1.00 * bl)
            bx0 = pL_g[0] + uxL * (0.50 * bl)
            bx1 = pR_g[0] + uxR * (0.50 * bl)
            by0, by1 = _backbone_bracket_ys([(float(mol1._nodes[n]["x"]), float(mol1._nodes[n]["y"])) for n in bb_g1], [exL_g[1], exR_g[1]])
            gx = float(mol1._nodes[bb_g1[-1]]["x"])
            gy_attach = float(mol1._nodes[bb_g1[-1]]["y"])
        else:
            w = max(1.4 * bl, x1 - x0)
            mid_g = 0.5 * (y0 + y1)
            _emit_ray_bond(x0, mid_g, -1.0, 0.0, 0.85 * bl)
            _emit_ray_bond(x1, mid_g, 1.0, 0.0, 0.85 * bl)
            bx0, bx1, by0, by1 = x0 - 0.35 * bl, x1 + 0.35 * bl, y0 - pad_y, y1 + pad_y
            gx, gy_attach = 0.5 * (bx0 + bx1), by1

        lines.extend(_square_bracket_pair(bx0, by0, bx1, by1, tick=tick, color=col_hex, line_width=lw_br))
        texts.append(make_vector_text(sub_a, bx1 + 0.22 * bl, by1 + 0.08 * bl, size=lsz * 0.90, color=col_hex, bold=False, italic=True))

        if it2 is not None and mol2 is not None:
            # Place graft side-chain monomer cleanly underneath the main-chain graft point and bracket it in blue!
            inf_g2 = _find_polymer_backbone_and_cuts(mol2, bl)
            bb_g2 = inf_g2["backbone"]
            g1_bb = _item_bbox(it1)
            g2_bb = _item_bbox(it2)
            target_y2 = max(g1_bb[3], by1) + 1.10 * bl
            it2.translate(gx - 0.5 * (g2_bb[0] + g2_bb[2]), target_y2 - g2_bb[1])
            g2_bb = _item_bbox(it2)
            if len(bb_g2) >= 2:
                p2L_g = (float(mol2._nodes[bb_g2[0]]["x"]), float(mol2._nodes[bb_g2[0]]["y"]))
                p2R_g = (float(mol2._nodes[bb_g2[-1]]["x"]), float(mol2._nodes[bb_g2[-1]]["y"]))
                ux2L, uy2L = _sp3_terminal_extension(mol2, bb_g2[0], bb_g2[1], set(bb_g2), inf_g2["adj"], "left", bl)
                ux2R, uy2R = _sp3_terminal_extension(mol2, bb_g2[-1], bb_g2[-2], set(bb_g2), inf_g2["adj"], "right", bl)
                ex2L = _emit_ray_bond(p2L_g[0], p2L_g[1], ux2L, uy2L, 1.00 * bl)
                ex2R = _emit_ray_bond(p2R_g[0], p2R_g[1], ux2R, uy2R, 1.00 * bl)
                g_bx0 = p2L_g[0] + ux2L * (0.50 * bl)
                g_bx1 = p2R_g[0] + ux2R * (0.50 * bl)
                g_by0, g_by1 = _backbone_bracket_ys([(float(mol2._nodes[n]["x"]), float(mol2._nodes[n]["y"])) for n in bb_g2], [ex2L[1], ex2R[1]])
                attach_y2 = min(p2L_g[1], p2R_g[1])
            else:
                g_bx0, g_bx1, g_by0, g_by1 = g2_bb[0] - 0.35 * bl, g2_bb[2] + 0.35 * bl, g2_bb[1] - pad_y, g2_bb[3] + pad_y
                attach_y2 = g2_bb[1]
            # Vertical graft stem from main-chain carbon down to side-chain top
            lines.append({"x0": gx, "y0": gy_attach, "x1": gx, "y1": attach_y2, "color": "#1D4ED8", "line_width": lw_bond * 1.1})
            lines.extend(_square_bracket_pair(g_bx0, g_by0, g_bx1, g_by1, tick=tick, color="#1D4ED8", line_width=lw_br))
            texts.append(make_vector_text(sub_b, g_bx1 + 0.22 * bl, g_by1 + 0.08 * bl, size=lsz * 0.88, color="#1D4ED8", italic=True))
            texts.append(make_vector_text(str(graft_label or "-graft-"), gx + 0.45 * bl, 0.5 * (by1 + g_by0), size=lsz * 0.78, color="#1D4ED8", italic=True, just="Left"))
            outer_left, outer_right, mid_y = min(bx0, g_bx0), max(bx1, g_bx1), 0.5 * (by0 + g_by1)
        else:
            # Single-monomer schematic graft arm
            gy0 = by1 + 0.16 * bl
            gy1 = gy0 + 1.45 * bl
            gw = 0.55 * bl
            lines.append({"x0": gx, "y0": gy_attach, "x1": gx, "y1": gy1 + 0.25 * bl, "color": "#1D4ED8", "line_width": 1.5})
            lines.extend([
                {"x0": gx - gw, "y0": gy0 + 0.22 * bl, "x1": gx + gw, "y1": gy0 + 0.22 * bl, "color": "#1D4ED8", "line_width": 1.45},
                {"x0": gx - gw, "y0": gy0 + 0.22 * bl, "x1": gx - gw, "y1": gy0 + 0.42 * bl, "color": "#1D4ED8", "line_width": 1.45},
                {"x0": gx + gw, "y0": gy0 + 0.22 * bl, "x1": gx + gw, "y1": gy0 + 0.42 * bl, "color": "#1D4ED8", "line_width": 1.45},
                {"x0": gx - gw, "y0": gy1, "x1": gx + gw, "y1": gy1, "color": "#1D4ED8", "line_width": 1.45},
                {"x0": gx - gw, "y0": gy1, "x1": gx - gw, "y1": gy1 - 0.20 * bl, "color": "#1D4ED8", "line_width": 1.45},
                {"x0": gx + gw, "y0": gy1, "x1": gx + gw, "y1": gy1 - 0.20 * bl, "color": "#1D4ED8", "line_width": 1.45},
            ])
            texts.append(make_vector_text(sub_b, gx + gw + 0.24 * bl, gy1 + 0.05 * bl, size=lsz * 0.88, color="#1D4ED8", italic=True))
            texts.append(make_vector_text(str(graft_label or "-graft-"), gx, gy1 + 0.52 * bl, size=lsz * 0.80, color="#1D4ED8", italic=True))
            outer_left, outer_right, mid_y = bx0, bx1, 0.5 * (by0 + by1)

    # Optional head / tail end-group badges
    if head:
        lines.append({"x0": outer_left - 0.42 * bl, "y0": mid_y, "x1": outer_left, "y1": mid_y, "color": col_hex, "line_width": 1.3})
        texts.append(make_vector_text(str(head), outer_left - 0.82 * bl, mid_y, size=lsz * 0.88, color=col_hex, bold=True))
    if tail:
        lines.append({"x0": outer_right, "y0": mid_y, "x1": outer_right + 0.42 * bl, "y1": mid_y, "color": col_hex, "line_width": 1.3})
        texts.append(make_vector_text(str(tail), outer_right + 0.86 * bl, mid_y, size=lsz * 0.88, color=col_hex, bold=True))

    bname = _unique_name(wb, str(name or f"copolymer_{st}_{mol_name}"))
    vi = _VectorDrawingItem(
        name=bname,
        semantic_role="copolymer_brackets",
        lines=lines,
        texts=texts,
    )
    register_canvas_item(wb, vi)

    cp_log = wb.metadata.setdefault("copolymer_brackets", [])
    if isinstance(cp_log, list):
        cp_log.append({
            "name": bname,
            "mol": mol_name,
            "second_mol": second_mol,
            "style": st,
            "repeat_a": sub_a,
            "repeat_b": sub_b,
            "head": head,
            "tail": tail,
        })

    return {
        "ok": True,
        "name": bname,
        "mol_name": mol_name,
        "second_mol": second_mol,
        "style": st,
        "repeat_a": sub_a,
        "repeat_b": sub_b,
        "bbox": list(vi.bbox()),
    }
