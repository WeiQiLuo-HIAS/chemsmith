"""Gate 1: Independent disk-reread chemical identity verification (zero self-check)."""

from __future__ import annotations

from collections import Counter
import math
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

from rdkit import Chem
from rdkit.Geometry import Point3D

from ..core.ir import (
    ChemIR,
    _element_z,
    _perm_parity,
    canonicalize_cyclic_oxocarbenium_rdkit,
    ir_to_rdkit,
)
from ..scaffolds.bicyclic_and_metallocene import NorbornanePlugin
from ..scaffolds.furanose_haworth import FuranoseHaworthPlugin
from ..scaffolds.pyranose_chair import PyranoseChairPlugin


def _parse_radical_state(raw: Optional[str]) -> Tuple[int, str]:
    s = str(raw or "").strip().lower()
    if s == "doublet":
        return 1, "doublet"
    if s in ("triplet", "diradical"):
        return 2, "triplet"
    if s == "singlet":
        return 2, "singlet"
    return 0, "none"


def _parse_radical(raw: Optional[str]) -> int:
    return _parse_radical_state(raw)[0]


def _collect_fragments(container: ET.Element) -> List[ET.Element]:
    frags: List[ET.Element] = []
    for ch in container:
        if ch.tag == "fragment":
            frags.append(ch)
        elif ch.tag == "group":
            frags.extend(_collect_fragments(ch))
    return frags


def _parse_xy(p_str: Optional[str]) -> Tuple[float, float]:
    if not p_str:
        return (0.0, 0.0)
    parts = p_str.strip().split()
    return (float(parts[0]), float(parts[1]))


def _parse_order_kind(o_str: Optional[str], disp_str: Optional[str] = None) -> Tuple[float, str]:
    s = str(o_str or "").strip().lower()
    d = str(disp_str or "").strip().lower()
    if s == "hydrogen":
        return 0.0, "hbond"
    if s == "ionic":
        return 0.0, "ionic"
    if s == "dative" or d == "dative":
        return 1.0, "dative"
    if not s:
        return 1.0, "covalent"
    if s == "1.5":
        return 1.5, "covalent"
    try:
        return float(s), "covalent"
    except ValueError:
        return 1.0, "covalent"


def _parse_order(o_str: Optional[str]) -> float:
    return _parse_order_kind(o_str)[0]


_ORD_TO_RDKIT = {
    1.0: Chem.BondType.SINGLE,
    1.5: Chem.BondType.AROMATIC,
    2.0: Chem.BondType.DOUBLE,
    3.0: Chem.BondType.TRIPLE,
}


def _extract_expanded_graph(
    cdxml_path: Path,
    ball_stitch_info: Optional[Dict[str, Any]] = None,
) -> Tuple[Dict[str, Dict[str, Any]], List[Dict[str, Any]], List[Tuple[str, str, str]]]:
    """Read CDXML from disk and expand all NodeType='Fragment' nodes via ExternalConnectionPoint."""
    root = ET.parse(str(cdxml_path)).getroot()
    nodes: Dict[str, Dict[str, Any]] = {}
    bonds: List[Dict[str, Any]] = []
    rewire: Dict[str, str] = {}

    def walk_fragment(frag_elem: ET.Element, frag_idx: int) -> None:
        for child in frag_elem:
            if child.tag == "n":
                nid = child.attrib["id"]
                x, y = _parse_xy(child.attrib.get("p"))
                nt = child.attrib.get("NodeType", "")
                if nt == "Fragment":
                    sub_frag = child.find("fragment")
                    if sub_frag is not None:
                        ext_ids: Set[str] = set()
                        sub_nodes: Dict[str, Dict[str, Any]] = {}
                        sub_bonds: List[Dict[str, Any]] = []
                        for sc in sub_frag:
                            if sc.tag == "n":
                                sid = sc.attrib["id"]
                                sx, sy = _parse_xy(sc.attrib.get("p"))
                                snt = sc.attrib.get("NodeType", "")
                                if snt == "ExternalConnectionPoint":
                                    ext_ids.add(sid)
                                else:
                                    r_cnt, r_tag = _parse_radical_state(sc.attrib.get("Radical"))
                                    sc_t = sc.find("t")
                                    sc_txt = (
                                        "".join(s.text or "" for s in sc_t.findall("s")).strip()
                                        if (sc_t is not None and snt in ("GenericNickname", "Nickname"))
                                        else None
                                    )
                                    sub_nodes[sid] = {
                                        "id": sid,
                                        "x": sx,
                                        "y": sy,
                                        "element": 0 if (snt == "GenericNickname" or sc_txt) else int(sc.attrib.get("Element", "6")),
                                        "charge": int(sc.attrib.get("Charge", "0")),
                                        "isotope": int(sc.attrib["Isotope"]) if "Isotope" in sc.attrib else None,
                                        "num_h": int(sc.attrib["NumHydrogens"]) if "NumHydrogens" in sc.attrib else None,
                                        "radical": r_cnt,
                                        "radical_tag": r_tag,
                                        "custom_text": sc_txt or None,
                                        "frag_idx": frag_idx,
                                    }
                            elif sc.tag == "b":
                                b_ord, b_kind = _parse_order_kind(sc.attrib.get("Order"), sc.attrib.get("Display"))
                                sub_bonds.append({
                                    "id": sc.attrib.get("id", ""),
                                    "b": sc.attrib["B"],
                                    "e": sc.attrib["E"],
                                    "order": b_ord,
                                    "kind": b_kind,
                                    "display": sc.attrib.get("Display", ""),
                                })
                        # Locate internal atom connected to ExternalConnectionPoint
                        int_attach = None
                        kept_sub_bonds = []
                        for sb in sub_bonds:
                            if sb["b"] in ext_ids and sb["e"] in sub_nodes:
                                int_attach = sb["e"]
                            elif sb["e"] in ext_ids and sb["b"] in sub_nodes:
                                int_attach = sb["b"]
                            else:
                                kept_sub_bonds.append(sb)
                        if int_attach is not None:
                            nodes.update(sub_nodes)
                            bonds.extend(kept_sub_bonds)
                            rewire[nid] = int_attach
                            continue
                custom_txt = child.attrib.get("GenericName")
                if not custom_txt:
                    t_child = child.find("t")
                    if t_child is not None and nt in ("GenericNickname", "Nickname"):
                        custom_txt = "".join(s.text or "" for s in t_child.findall(".//s")).strip()
                r_cnt, r_tag = _parse_radical_state(child.attrib.get("Radical"))
                nodes[nid] = {
                    "id": nid,
                    "x": x,
                    "y": y,
                    "element": 0 if nt == "GenericNickname" or custom_txt else int(child.attrib.get("Element", "6")),
                    "charge": int(child.attrib.get("Charge", "0")),
                    "isotope": int(child.attrib["Isotope"]) if "Isotope" in child.attrib else None,
                    "num_h": int(child.attrib["NumHydrogens"]) if "NumHydrogens" in child.attrib else None,
                    "radical": r_cnt,
                    "radical_tag": r_tag,
                    "custom_text": custom_txt,
                    "frag_idx": frag_idx,
                }
            elif child.tag == "b":
                b_ord, b_kind = _parse_order_kind(child.attrib.get("Order"), child.attrib.get("Display"))
                bonds.append({
                    "id": child.attrib.get("id", ""),
                    "b": child.attrib["B"],
                    "e": child.attrib["E"],
                    "order": b_ord,
                    "kind": b_kind,
                    "display": child.attrib.get("Display", ""),
                })

    pages = root.findall("page") or [root]
    fidx = 0
    all_lines: List[ET.Element] = []
    all_round_brackets: List[Tuple[float, float, float, float]] = []
    all_sub2_pts: List[Tuple[float, float]] = []

    def _collect_page_graphics_and_sub2(container: ET.Element) -> None:
        for ch in container:
            if ch.tag == "graphic":
                gtype = ch.attrib.get("GraphicType", "")
                if gtype == "Line":
                    all_lines.append(ch)
                elif gtype == "Bracket":
                    btype = str(ch.attrib.get("BracketType", "")).strip().lower()
                    if btype in ("round", "roundpair", "curved", "parenthesis"):
                        bb = ch.attrib.get("BoundingBox", "").split()
                        if len(bb) >= 4:
                            all_round_brackets.append(tuple(map(float, bb[:4])))
            elif ch.tag == "t":
                txt_t = "".join(s.text or "" for s in ch.findall(".//s")).strip()
                if txt_t == "2":
                    all_sub2_pts.append(_parse_xy(ch.attrib.get("p")))
            elif ch.tag == "group":
                _collect_page_graphics_and_sub2(ch)

    for page in pages:
        top_frags = _collect_fragments(page)
        for frag in top_frags:
            walk_fragment(frag, fidx)
            fidx += 1
        _collect_page_graphics_and_sub2(page)

    # Rewire main bonds pointing to expanded superatoms
    for b in bonds:
        b["b"] = rewire.get(b["b"], b["b"])
        b["e"] = rewire.get(b["e"], b["e"])

    # Reconstruct symmetric anhydrides (R-C(=O))2O drawn with curved parentheses + subscript "2" + bridging O (NumHydrogens="0")
    has_anh_hint = bool(ball_stitch_info and ball_stitch_info.get("symmetric_anhydride"))
    has_disk_anh_cues = (len(all_round_brackets) >= 2 and len(all_sub2_pts) >= 1)
    if has_anh_hint or has_disk_anh_cues:
        anh_adj: Dict[str, List[Tuple[str, Dict[str, Any]]]] = {nid: [] for nid in nodes}
        for b in bonds:
            if b["b"] in anh_adj and b["e"] in anh_adj:
                anh_adj[b["b"]].append((b["e"], b))
                anh_adj[b["e"]].append((b["b"], b))

        matched_anh_bridges: List[Tuple[str, str]] = []
        for nid, nd in sorted(nodes.items()):
            if int(nd.get("element", 0)) != 8 or int(nd.get("charge", 0) or 0) != 0:
                continue
            if nd.get("num_h") != 0:
                continue
            inc = anh_adj.get(nid, [])
            if len(inc) != 1:
                continue
            c_id, b_co = inc[0]
            if str(b_co.get("kind", "covalent")) != "covalent" or abs(float(b_co.get("order", 1.0)) - 1.0) >= 0.1:
                continue
            c_nd = nodes.get(c_id)
            if not c_nd or int(c_nd.get("element", 0)) != 6 or int(c_nd.get("charge", 0) or 0) != 0:
                continue
            c_inc = anh_adj.get(c_id, [])
            has_term_carbonyl_o = any(
                nb != nid
                and str(bd.get("kind", "covalent")) == "covalent"
                and abs(float(bd.get("order", 1.0)) - 2.0) < 0.1
                and int(nodes[nb].get("element", 0)) == 8
                and int(nodes[nb].get("charge", 0) or 0) == 0
                and len(anh_adj.get(nb, [])) == 1
                for nb, bd in c_inc
            )
            has_r_branch = any(
                nb != nid
                and str(bd.get("kind", "covalent")) == "covalent"
                and abs(float(bd.get("order", 1.0)) - 1.0) < 0.1
                for nb, bd in c_inc
            )
            if not (has_term_carbonyl_o and has_r_branch):
                continue
            if not has_anh_hint:
                ox_n, oy_n = float(nd["x"]), float(nd["y"])
                cx_n, cy_n = float(c_nd["x"]), float(c_nd["y"])
                mid_y_co = 0.5 * (oy_n + cy_n)
                near_br = False
                for bx0, by0, bx1, by1 in all_round_brackets:
                    bx_m = 0.5 * (bx0 + bx1)
                    by_lo, by_hi = min(by0, by1), max(by0, by1)
                    if (min(cx_n, ox_n) - 8.0 <= bx_m <= max(cx_n, ox_n) + 8.0) and (by_lo - 8.0 <= mid_y_co <= by_hi + 8.0):
                        if any(math.hypot(tx2 - bx_m, ty2 - by_hi) <= 50.0 for tx2, ty2 in all_sub2_pts):
                            near_br = True
                            break
                if not near_br:
                    continue
            matched_anh_bridges.append((nid, c_id))

        for o_br_id, c_a_id in matched_anh_bridges:
            comp_ids: Set[str] = set()
            q_a = [c_a_id]
            while q_a:
                cur = q_a.pop()
                if cur in comp_ids or cur == o_br_id:
                    continue
                comp_ids.add(cur)
                for nb, _ in anh_adj.get(cur, []):
                    if nb not in comp_ids and nb != o_br_id:
                        q_a.append(nb)
            ox_b, oy_b = float(nodes[o_br_id]["x"]), float(nodes[o_br_id]["y"])
            # Clone the half-molecule with a 180-deg proper in-plane rotation (det=+1) around bridging O
            # so 2D wedge/hash stereochemistry, E/Z bonds, and 3D scaffold lifts are preserved 100% losslessly!
            for cid in sorted(comp_ids):
                orig_nd = nodes[cid]
                clone_id = f"{cid}__anh2"
                nodes[clone_id] = {
                    **orig_nd,
                    "id": clone_id,
                    "x": 2.0 * ox_b - float(orig_nd["x"]),
                    "y": 2.0 * oy_b - float(orig_nd["y"]),
                }
            orig_comp_bonds = [b for b in bonds if b["b"] in comp_ids and b["e"] in comp_ids]
            for ob in orig_comp_bonds:
                bonds.append({
                    **ob,
                    "id": f"{ob['id']}__anh2",
                    "b": f"{ob['b']}__anh2",
                    "e": f"{ob['e']}__anh2",
                })
            bonds.append({
                "id": f"__b_anh2_{o_br_id}",
                "b": o_br_id,
                "e": f"{c_a_id}__anh2",
                "order": 1.0,
                "kind": "covalent",
                "display": "",
            })

    # Handle DisplayIntent.balls legend box stitching (works whether in 1 <fragment> or multiple!)
    pending_stitches: List[Tuple[str, str, str]] = []  # (stub_id, legend_root_id, main_attach_id)
    stub_ids = [nid for nid, nd in nodes.items() if nd.get("custom_text") == "R" or nd.get("element") == 0]
    if stub_ids and ball_stitch_info:
        adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
        for b in bonds:
            if b["b"] in adj and b["e"] in adj:
                adj[b["b"]].append(b["e"])
                adj[b["e"]].append(b["b"])

        def _component(start: str) -> Set[str]:
            comp: Set[str] = set()
            q = [start]
            while q:
                c = q.pop()
                if c in comp:
                    continue
                comp.add(c)
                for nb in adj.get(c, []):
                    if nb not in comp:
                        q.append(nb)
            return comp

        lines = all_lines
        line_pts: List[Tuple[float, float]] = []
        for ln in lines:
            bb = ln.attrib.get("BoundingBox", "").split()
            if len(bb) >= 4:
                x1, y1, x2, y2 = map(float, bb[:4])
                line_pts.extend([(x1, y1), (x2, y2)])

        for st_id in stub_ids:
            st_comp = _component(st_id)
            st_bonds = [b for b in bonds if b["b"] == st_id or b["e"] == st_id]
            if len(st_bonds) != 1:
                continue
            sb = st_bonds[0]
            legend_root = sb["e"] if sb["b"] == st_id else sb["b"]
            main_candidates = [
                nid for nid, nd in nodes.items()
                if nid not in st_comp and any(math.hypot(nd["x"] - lx, nd["y"] - ly) < 1.5 for lx, ly in line_pts)
            ]
            if main_candidates:
                main_attach = sorted(main_candidates)[0]
                nodes[st_id]["element"] = 17
                pending_stitches.append((st_id, legend_root, main_attach))

    return nodes, bonds, pending_stitches


def _find_simple_cycles(nodes: Dict[str, Any], bonds: List[Dict[str, Any]], length: int) -> List[List[str]]:
    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    for b in bonds:
        u, v = b["b"], b["e"]
        if u in adj and v in adj and v not in adj[u]:
            adj[u].append(v)
            adj[v].append(u)

    found: Set[Tuple[str, ...]] = set()
    cycles: List[List[str]] = []

    def dfs(start: str, path: List[str]):
        cur = path[-1]
        if len(path) == length:
            if start in adj[cur]:
                key = tuple(sorted(path))
                if key not in found:
                    found.add(key)
                    cycles.append(list(path))
            return
        for nxt in adj[cur]:
            if nxt not in path and nxt >= start:
                dfs(start, path + [nxt])

    for nid in sorted(nodes.keys()):
        dfs(nid, [nid])
    return cycles


def _find_norbornane_cages(
    nodes: Dict[str, Any],
    bonds: List[Dict[str, Any]],
) -> List[List[str]]:
    """Find induced 7-atom bicyclo[2.2.1] cages on the disk graph (independent of metadata)."""
    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    bond_ord: Dict[Tuple[str, str], float] = {}
    for b in bonds:
        bk = str(b.get("kind", "covalent") or "covalent").lower()
        if bk != "covalent":
            continue
        u, v = b["b"], b["e"]
        if u in adj and v in adj and v not in adj[u]:
            adj[u].append(v)
            adj[v].append(u)
            ov = float(b.get("order", 1.0) or 1.0)
            bond_ord[(u, v)] = ov
            bond_ord[(v, u)] = ov

    bh_cands = sorted(
        nid
        for nid, nd in nodes.items()
        if int(nd.get("element", 0)) == 6
        and len(adj.get(nid, ())) >= 3
        and all(abs(bond_ord.get((nid, nb), 1.0) - 1.0) <= 1e-4 for nb in adj.get(nid, ()))
    )

    seen: Set[frozenset[str]] = set()
    cages: List[List[str]] = []
    for i in range(len(bh_cands)):
        bh_a = bh_cands[i]
        na = set(adj[bh_a])
        for j in range(i + 1, len(bh_cands)):
            bh_b = bh_cands[j]
            if bh_b in na:
                continue
            nb = set(adj[bh_b])
            c7_cands = sorted(c for c in (na & nb) if int(nodes[c].get("element", 0)) in (6, 7, 8))
            if not c7_cands:
                continue
            two_bridges: List[Tuple[str, str]] = []
            for u in sorted(na):
                if u == bh_b or int(nodes[u].get("element", 0)) not in (6, 7, 8, 16):
                    continue
                for v in sorted(adj[u]):
                    if v in nb and v != bh_a and v != u and int(nodes[v].get("element", 0)) in (6, 7, 8, 16):
                        two_bridges.append((u, v))
            if len(two_bridges) < 2:
                continue
            for c7 in c7_cands:
                for bi in range(len(two_bridges)):
                    u1, v1 = two_bridges[bi]
                    if c7 in (u1, v1):
                        continue
                    for bj in range(bi + 1, len(two_bridges)):
                        u2, v2 = two_bridges[bj]
                        if c7 in (u2, v2) or ({u1, v1} & {u2, v2}):
                            continue
                        core = {bh_a, bh_b, c7, u1, v1, u2, v2}
                        if len(core) != 7:
                            continue
                        fkey = frozenset(core)
                        if fkey in seen:
                            continue
                        ind_bonds = sum(
                            1
                            for b in bonds
                            if str(b.get("kind", "covalent") or "covalent").lower() == "covalent"
                            and b["b"] in core
                            and b["e"] in core
                        )
                        if ind_bonds != 8:
                            continue
                        # Reject fused/larger polycyclic cages via external bridge check
                        ext_bridge = False
                        vis_ext: Set[str] = set()
                        for cid in core:
                            for nb_c in adj[cid]:
                                if nb_c in core or nb_c in vis_ext:
                                    continue
                                comp: Set[str] = set()
                                touched: Set[str] = {cid}
                                q = [nb_c]
                                while q:
                                    cur = q.pop()
                                    if cur in comp:
                                        continue
                                    comp.add(cur)
                                    for nxt in adj[cur]:
                                        if nxt in core:
                                            touched.add(nxt)
                                        elif nxt not in comp:
                                            q.append(nxt)
                                vis_ext |= comp
                                if len(touched) >= 2:
                                    ext_bridge = True
                                    break
                            if ext_bridge:
                                break
                        if ext_bridge:
                            continue
                        seen.add(fkey)
                        cages.append([bh_a, bh_b, c7, u1, v1, u2, v2])
    return cages


def _chiral_tag_from_star(
    star: Dict[str, Any],
    bond_nbr_ids: List[str],
) -> Tuple[Chem.ChiralType, bool]:
    """Compute exact RDKit ChiralTag for atom whose RDKit bond iteration matches bond_nbr_ids."""
    rw = Chem.RWMol()
    c_idx = rw.AddAtom(Chem.Atom(6))
    pos = {c_idx: star["center"]}
    distinct_z = [9, 17, 35, 53]
    for k, nb_id in enumerate(bond_nbr_ids):
        if nb_id not in star["neighbors"]:
            return Chem.ChiralType.CHI_UNSPECIFIED, False
        n_idx = rw.AddAtom(Chem.Atom(distinct_z[k % 4]))
        rw.AddBond(c_idx, n_idx, Chem.BondType.SINGLE)
        pos[n_idx] = star["neighbors"][nb_id]
    added_h = False
    if len(bond_nbr_ids) == 3 and star.get("implicit_h") is not None:
        h_idx = rw.AddAtom(Chem.Atom(1))
        rw.AddBond(c_idx, h_idx, Chem.BondType.SINGLE)
        pos[h_idx] = star["implicit_h"]
        added_h = True

    mol = rw.GetMol()
    conf = Chem.Conformer(mol.GetNumAtoms())
    for k, p in pos.items():
        conf.SetAtomPosition(k, Point3D(*p))
    mol.AddConformer(conf, assignId=True)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    return mol.GetAtomWithIdx(c_idx).GetChiralTag(), added_h


def _verify_subgraph(
    nodes: Dict[str, Dict[str, Any]],
    bonds: List[Dict[str, Any]],
    pending_stitches: List[Tuple[str, str, str]],
    expected_ir: ChemIR,
) -> Dict[str, Any]:
    """Verify an extracted graph subgraph against expected ChemIR."""
    # Non-closed-shell topology/conservation gate (organometallics, radicals, generic R groups)
    if expected_ir.has_non_closed_shell_features():
        exp_has_explicit_h = any(a.element == "H" for a in expected_ir.atoms)
        if exp_has_explicit_h:
            eff_nodes = nodes
            eff_bonds = bonds
        else:
            disp_h_ids = {nid for nid, nd in nodes.items() if nd.get("element") == 1}
            eff_nodes = {nid: nd for nid, nd in nodes.items() if nid not in disp_h_ids}
            eff_bonds = [b for b in bonds if b["b"] not in disp_h_ids and b["e"] not in disp_h_ids]

        pt = Chem.GetPeriodicTable()
        _generic_syms = {"*", "R", "X", "Ar", "M", "L", "PG", "LG", "Nu", "E"}

        def _exp_sym(a) -> str:
            z = _element_z(a.element)
            if z <= 0 or str(a.element).strip() in _generic_syms:
                return "*"
            return pt.GetElementSymbol(z)

        def _act_sym(nd: Dict[str, Any]) -> str:
            el = int(nd.get("element", 0))
            if el <= 0:
                return "*"
            return pt.GetElementSymbol(el)

        exp_sym_by_id = {a.id: _exp_sym(a) for a in expected_ir.atoms}
        act_sym_by_id = {nid: _act_sym(nd) for nid, nd in eff_nodes.items()}

        exp_counts = Counter(exp_sym_by_id.values())
        act_counts = Counter(act_sym_by_id.values())

        exp_chg = sum(int(a.charge) for a in expected_ir.atoms)
        act_chg = sum(int(nd.get("charge", 0) or 0) for nd in eff_nodes.values())
        # CDXML DTD Radical enum caps at Triplet/Diradical (2), so normalize >=2 to 2 when comparing roundtrip states
        exp_rad = sum(min(2, int(a.radical)) for a in expected_ir.atoms)
        act_rad = sum(min(2, int(nd.get("radical", 0) or 0)) for nd in eff_nodes.values())

        def _norm_exp_bond(eb) -> Tuple[str, float]:
            k = str(getattr(eb, "kind", "covalent") or "covalent").lower()
            if k == "hbond":
                return ("hbond", 0.0)
            if k == "ionic":
                return ("ionic", 0.0)
            if k == "dative":
                return ("dative", 1.0)
            return ("covalent", round(float(eb.order), 1))

        def _norm_act_bond(ab: Dict[str, Any]) -> Tuple[str, float]:
            k = str(ab.get("kind", "covalent") or "covalent").lower()
            if k == "hbond":
                return ("hbond", 0.0)
            if k == "ionic":
                return ("ionic", 0.0)
            if k == "dative":
                return ("dative", 1.0)
            return ("covalent", round(float(ab.get("order", 1.0)), 1))

        exp_adj: Dict[str, List[Tuple[str, str, float]]] = {a.id: [] for a in expected_ir.atoms}
        for eb in expected_ir.bonds:
            if eb.a in exp_adj and eb.b in exp_adj:
                ek, eo = _norm_exp_bond(eb)
                exp_adj[eb.a].append((exp_sym_by_id[eb.b], ek, eo))
                exp_adj[eb.b].append((exp_sym_by_id[eb.a], ek, eo))

        act_adj: Dict[str, List[Tuple[str, str, float]]] = {nid: [] for nid in eff_nodes}
        for ab in eff_bonds:
            if ab["b"] in act_adj and ab["e"] in act_adj:
                ak, ao = _norm_act_bond(ab)
                act_adj[ab["b"]].append((act_sym_by_id[ab["e"]], ak, ao))
                act_adj[ab["e"]].append((act_sym_by_id[ab["b"]], ak, ao))

        def _exp_rad_pair(a) -> Tuple[int, str]:
            r = min(2, int(a.radical))
            tag = "none" if r == 0 else ("doublet" if r == 1 else "triplet")
            return r, tag

        def _act_rad_pair(nd: Dict[str, Any]) -> Tuple[int, str]:
            r = min(2, int(nd.get("radical", 0) or 0))
            tag = nd.get("radical_tag") or ("none" if r == 0 else ("doublet" if r == 1 else "triplet"))
            return r, str(tag)

        exp_sigs = Counter(
            (exp_sym_by_id[a.id], int(a.charge), *_exp_rad_pair(a), tuple(sorted(exp_adj[a.id])))
            for a in expected_ir.atoms
        )
        act_sigs = Counter(
            (act_sym_by_id[nid], int(nd.get("charge", 0) or 0), *_act_rad_pair(nd), tuple(sorted(act_adj[nid])))
            for nid, nd in eff_nodes.items()
        )

        errors: List[str] = []
        if len(eff_nodes) != len(expected_ir.atoms) or len(eff_bonds) != len(expected_ir.bonds):
            errors.append(
                f"Graph size mismatch: got ({len(eff_nodes)} nodes, {len(eff_bonds)} bonds) "
                f"vs expected ({len(expected_ir.atoms)}, {len(expected_ir.bonds)})"
            )
        if exp_counts != act_counts:
            errors.append(f"Element count mismatch: got {dict(act_counts)} vs expected {dict(exp_counts)}")
        if exp_chg != act_chg:
            errors.append(f"Net charge mismatch: got {act_chg} vs expected {exp_chg}")
        if exp_rad != act_rad:
            errors.append(f"Radical electron mismatch: got {act_rad} vs expected {exp_rad}")
        if exp_sigs != act_sigs:
            errors.append("Per-atom connectivity/state signature mismatch")

        return {
            "ok": len(errors) == 0,
            "mode": "non_closed_shell",
            "expected_counts": dict(exp_counts),
            "actual_counts": dict(act_counts),
            "errors": errors,
        }

    # 1. Detect scaffold rings/cages on disk graph and obtain exact 3D stars
    pyr_plugin = PyranoseChairPlugin()
    fur_plugin = FuranoseHaworthPlugin()
    norb_plugin = NorbornanePlugin()
    stars: Dict[str, Dict[str, Any]] = {}

    for cyc6 in _find_simple_cycles(nodes, bonds, 6):
        s = pyr_plugin.lift_3d(nodes, bonds, cyc6)
        if s:
            stars.update(s)

    for cyc5 in _find_simple_cycles(nodes, bonds, 5):
        if any(c in stars for c in cyc5):
            continue
        s = fur_plugin.lift_3d(nodes, bonds, cyc5)
        if s:
            stars.update(s)

    has_defined_tetra = any(
        st.kind == "tetrahedral" and st.value in ("R", "S")
        for st in (expected_ir.stereo or ())
    )
    if has_defined_tetra:
        for norb_cage in _find_norbornane_cages(nodes, bonds):
            if any(c in stars for c in norb_cage):
                continue
            s = norb_plugin.lift_3d(nodes, bonds, norb_cage)
            if s:
                stars.update(s)

    wavy_nodes: Set[str] = set()
    popped_star_wavy: Set[str] = set()
    for b in bonds:
        if (b.get("display") or "").lower() == "wavy":
            wavy_nodes.add(b["b"])
            wavy_nodes.add(b["e"])
    for w_id in wavy_nodes:
        if stars.pop(w_id, None) is not None:
            popped_star_wavy.add(w_id)

    # 2. Construct RDKit Mol with 2D conformer + bond dirs for non-scaffold centers
    rw = Chem.RWMol()
    nid_to_idx: Dict[str, int] = {}
    for nid, nd in nodes.items():
        el = int(nd["element"])
        if el <= 0:
            return {"ok": False, "errors": [f"Unresolved non-element node {nid} in closed-shell Gate 1"]}
        a = Chem.Atom(el)
        if nd.get("charge"):
            a.SetFormalCharge(int(nd["charge"]))
        if nd.get("isotope"):
            a.SetIsotope(int(nd["isotope"]))
        if nd.get("radical"):
            a.SetNumRadicalElectrons(int(nd["radical"]))
        if nd.get("num_h") is not None:
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(int(nd["num_h"]))
        nid_to_idx[nid] = rw.AddAtom(a)

    for b in bonds:
        b_kind = str(b.get("kind", "covalent") or "covalent").lower()
        if b_kind in ("hbond", "ionic"):
            continue
        bt = Chem.BondType.DATIVE if b_kind == "dative" else _ORD_TO_RDKIT.get(float(b["order"]), Chem.BondType.SINGLE)
        u_i = nid_to_idx[b["b"]]
        v_i = nid_to_idx[b["e"]]
        disp = (b.get("display") or "").lower()
        if disp == "wedgeend":
            # Arrow points from E -> B in ChemDraw WedgeEnd! Swap begin/end for RDKit BEGINWEDGE.
            rw.AddBond(v_i, u_i, bt)
            rb = rw.GetBondBetweenAtoms(v_i, u_i)
            if b["b"] not in stars and b["e"] not in stars:
                rb.SetBondDir(Chem.BondDir.BEGINWEDGE)
        elif disp == "wedgedhashend":
            rw.AddBond(v_i, u_i, bt)
            rb = rw.GetBondBetweenAtoms(v_i, u_i)
            if b["b"] not in stars and b["e"] not in stars:
                rb.SetBondDir(Chem.BondDir.BEGINDASH)
        else:
            rw.AddBond(u_i, v_i, bt)
            rb = rw.GetBondBetweenAtoms(u_i, v_i)
            if disp == "wavy":
                if b["b"] not in popped_star_wavy and b["e"] not in popped_star_wavy:
                    rb.SetBondDir(Chem.BondDir.UNKNOWN)
            elif b["b"] not in stars and b["e"] not in stars:
                if disp == "wedgebegin":
                    rb.SetBondDir(Chem.BondDir.BEGINWEDGE)
                elif disp in ("wedgedhashbegin", "hash"):
                    rb.SetBondDir(Chem.BondDir.BEGINDASH)

    # First assign 2D conformer (y-up!) & detect 2D wedge/hash stereo and E/Z double bonds
    idx_to_nid = {v: k for k, v in nid_to_idx.items()}
    mol = rw.GetMol()
    conf2d = Chem.Conformer(mol.GetNumAtoms())
    for nid, ix in nid_to_idx.items():
        conf2d.SetAtomPosition(ix, Point3D(nodes[nid]["x"], -nodes[nid]["y"], 0.0))
    conf_id = mol.AddConformer(conf2d, assignId=True)
    Chem.SanitizeMol(mol)
    Chem.DetectBondStereoChemistry(mol, mol.GetConformer(conf_id))
    Chem.AssignChiralTypesFromBondDirs(mol, conf_id)
    for w_id in wavy_nodes:
        if w_id in nid_to_idx:
            mol.GetAtomWithIdx(nid_to_idx[w_id]).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)

    # Now override scaffold ring centers with exact 3D star chiral tags!
    rw2 = Chem.RWMol(mol)
    added_h_centers: List[Tuple[str, int, Chem.ChiralType]] = []
    for cid, star in stars.items():
        c_idx = nid_to_idx[cid]
        atom = rw2.GetAtomWithIdx(c_idx)
        cur_nbr_ids = [idx_to_nid[b.GetOtherAtom(atom).GetIdx()] for b in atom.GetBonds()]
        tag, needs_h = _chiral_tag_from_star(star, cur_nbr_ids)
        if needs_h:
            if atom.GetNoImplicit() and atom.GetNumExplicitHs() > 0:
                atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
            h_idx = rw2.AddAtom(Chem.Atom(1))
            rw2.AddBond(c_idx, h_idx, Chem.BondType.SINGLE)
            added_h_centers.append((cid, c_idx, tag))
        else:
            atom.SetChiralTag(tag)

    # For any star center that added an explicit H at the end of its bond list, bond order is [cur_nbrs..., H], matching mini-mol!
    for _, c_idx, tag in added_h_centers:
        rw2.GetAtomWithIdx(c_idx).SetChiralTag(tag)

    # Perform pending legend-box ball stitches while preserving exact ChiralTag parity on legend_root!
    stub_indices_to_remove: List[int] = []
    for st_id, legend_root, main_attach in pending_stitches:
        st_idx = nid_to_idx[st_id]
        lr_idx = nid_to_idx[legend_root]
        ma_idx = nid_to_idx[main_attach]
        lr_atom = rw2.GetAtomWithIdx(lr_idx)
        before_nbrs = [b.GetOtherAtom(lr_atom).GetIdx() for b in lr_atom.GetBonds()]
        before_tag = lr_atom.GetChiralTag()
        rw2.RemoveBond(lr_idx, st_idx)
        rw2.AddBond(lr_idx, ma_idx, Chem.BondType.SINGLE)
        after_nbrs = [b.GetOtherAtom(lr_atom).GetIdx() for b in lr_atom.GetBonds()]
        expected_nbrs = [ma_idx if x == st_idx else x for x in before_nbrs]
        if before_tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            if _perm_parity(expected_nbrs, after_nbrs) % 2 == 1:
                before_tag = (
                    Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                    if before_tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW
                    else Chem.ChiralType.CHI_TETRAHEDRAL_CW
                )
            lr_atom.SetChiralTag(before_tag)
        stub_indices_to_remove.append(st_idx)

    for st_idx in sorted(stub_indices_to_remove, reverse=True):
        rw2.RemoveAtom(st_idx)

    mol_final = rw2.GetMol()
    # Clean away wedge/hash BondDir before RemoveHs, preserving ENDUPRIGHT/ENDDOWNRIGHT double-bond dirs!
    for b in mol_final.GetBonds():
        if b.GetBondDir() in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH, Chem.BondDir.UNKNOWN):
            b.SetBondDir(Chem.BondDir.NONE)

    mol_no_h = Chem.RemoveHs(mol_final)
    Chem.SanitizeMol(mol_no_h)
    # Invariant A: recognize [C+]-O <-> C=[O+] resonance equivalence cleanly on cyclic oxocarbeniums
    mol_no_h = canonicalize_cyclic_oxocarbenium_rdkit(mol_no_h)
    Chem.AssignStereochemistry(mol_no_h, cleanIt=True, force=True)

    actual_ik = Chem.MolToInchiKey(mol_no_h)
    actual_smi = Chem.MolToSmiles(mol_no_h, isomericSmiles=True)
    expected_ik = expected_ir.identity.get("inchikey", "")
    expected_smi = expected_ir.identity.get("smiles", "")
    ok = (actual_ik == expected_ik) and bool(expected_ik)

    # Also check canonicalized cyclic oxocarbenium equivalence against expected_ir if it was constructed
    # manually in the [C+]-O resonance form without passing through ir_from_smiles().
    if (not ok) and expected_ik:
        try:
            exp_mol_res, _ = ir_to_rdkit(expected_ir)
            exp_mol_res = canonicalize_cyclic_oxocarbenium_rdkit(exp_mol_res)
            Chem.AssignStereochemistry(exp_mol_res, cleanIt=True, force=True)
            exp_res_ik = Chem.MolToInchiKey(exp_mol_res)
            if exp_res_ik and actual_ik == exp_res_ik:
                ok = True
        except Exception:
            pass

    # 2D drawings of acyclic C=N / C=C double bonds always have a concrete geometric bend, so RDKit's
    # DetectBondStereoChemistry assigns STEREOE/STEREOZ even when input SMILES had NO '/' or '\' on that bond.
    # If expected_ir left specific double bond(s) unspecified, clear ONLY those mapped unspecified double
    # bonds' 2D-inferred E/Z while keeping ALL explicitly specified E/Z bonds and ALL tetrahedral centers strict!
    if (not ok) and expected_ik:
        try:
            exp_mol, _ = ir_to_rdkit(expected_ir)
            Chem.AssignStereochemistry(exp_mol, cleanIt=True, force=True)
            exp_unspec_dbs = [
                (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
                for b in exp_mol.GetBonds()
                if b.GetBondType() == Chem.BondType.DOUBLE
                and b.GetStereo() not in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)
            ]
            exp_spec_db_atoms: Set[int] = {
                ix
                for b in exp_mol.GetBonds()
                if b.GetBondType() == Chem.BondType.DOUBLE
                and b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)
                for ix in (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
            }
            act_has_db_stereo = any(
                b.GetBondType() == Chem.BondType.DOUBLE
                and b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)
                for b in mol_no_h.GetBonds()
            )
            if (
                exp_unspec_dbs
                and act_has_db_stereo
                and mol_no_h.GetNumAtoms() == exp_mol.GetNumAtoms()
                and mol_no_h.GetNumBonds() == exp_mol.GetNumBonds()
            ):
                for match_map in mol_no_h.GetSubstructMatches(exp_mol, uniquify=False, maxMatches=64):
                    cand = Chem.Mol(mol_no_h)
                    spec_act_atoms = {match_map[ix] for ix in exp_spec_db_atoms}
                    cleared_any = False
                    for u_e, v_e in exp_unspec_dbs:
                        u_a, v_a = match_map[u_e], match_map[v_e]
                        bd_a = cand.GetBondBetweenAtoms(u_a, v_a)
                        if bd_a is not None and bd_a.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
                            bd_a.SetStereo(Chem.BondStereo.STEREONONE)
                            for end_ix in (u_a, v_a):
                                for nb_b in cand.GetAtomWithIdx(end_ix).GetBonds():
                                    other_ix = nb_b.GetOtherAtomIdx(end_ix)
                                    if (
                                        nb_b.GetIdx() != bd_a.GetIdx()
                                        and other_ix not in spec_act_atoms
                                        and nb_b.GetBondDir() in (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT)
                                    ):
                                        nb_b.SetBondDir(Chem.BondDir.NONE)
                            cleared_any = True
                    if not cleared_any:
                        continue
                    cand.RemoveAllConformers()
                    Chem.AssignStereochemistry(cand, cleanIt=True, force=False)
                    cand_ik = Chem.MolToInchiKey(cand)
                    if cand_ik == expected_ik:
                        actual_ik = cand_ik
                        actual_smi = Chem.MolToSmiles(cand, isomericSmiles=True)
                        ok = True
                        break
        except Exception:
            pass

    errors: List[str] = []
    if not ok:
        errors.append(
            f"GATE1_IDENTITY_MISMATCH: expected InChIKey={expected_ik} ({expected_smi}), "
            f"got {actual_ik} ({actual_smi})"
        )

    return {
        "ok": ok,
        "expected_inchikey": expected_ik,
        "actual_inchikey": actual_ik,
        "expected_smiles": expected_smi,
        "actual_smiles": actual_smi,
        "scaffold_centers_lifted": sorted(stars.keys()),
        "errors": errors,
    }


def run_identity_gate(
    cdxml_path: str | Path,
    expected_ir: ChemIR,
    ball_stitch_info: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Independent Gate 1: re-read disk CDXML, expand Fragment/ball, lift 3D, check InChIKey."""
    path = Path(cdxml_path)
    nodes, bonds, pending_stitches = _extract_expanded_graph(path, ball_stitch_info=ball_stitch_info)

    frag_indices = sorted({int(nd.get("frag_idx", 0)) for nd in nodes.values()})
    if not pending_stitches and len(frag_indices) > 1 and len(nodes) > len(expected_ir.atoms):
        for fidx in frag_indices:
            sub_nodes = {nid: nd for nid, nd in nodes.items() if int(nd.get("frag_idx", 0)) == fidx}
            sub_bonds = [b for b in bonds if b["b"] in sub_nodes and b["e"] in sub_nodes]
            res = _verify_subgraph(sub_nodes, sub_bonds, [], expected_ir)
            if res.get("ok"):
                return {**res, "matched_fragment_index": fidx}

    return _verify_subgraph(nodes, bonds, pending_stitches, expected_ir)
