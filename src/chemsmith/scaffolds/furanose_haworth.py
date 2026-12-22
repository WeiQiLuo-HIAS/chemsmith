"""Furanose Haworth and flat-pentagon acetal scaffold plugin."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Set, Tuple

from rdkit import Chem

from ..core.ir import ChemIR
from .base import ExocyclicSite, LockedSubgraph, ScaffoldMatch
from .pyranose_chair import _detect_up_down_via_3d_embed, _ir_to_proxy_rdkit, ir_to_rdkit

from .templates import (
    FURANOSE_OXO_BICYCLIC_330_REL,
    HAWORTH_FURANOSE_LEFT_REL,
    HAWORTH_FURANOSE_REL,
    get_furanose_template,
)


def _outward_ring_bisector(
    coords: Dict[str, Tuple[float, float]],
    ring_order: Tuple[str, ...],
    vertex_id: str,
) -> Tuple[float, float]:
    """Return unit exterior angle bisector at vertex_id pointing strictly away from ring centroid."""
    idx = ring_order.index(vertex_id)
    n = len(ring_order)
    px, py = coords[vertex_id]
    p_prev = coords[ring_order[(idx - 1) % n]]
    p_next = coords[ring_order[(idx + 1) % n]]
    rcx = sum(coords[r][0] for r in ring_order) / float(n)
    rcy = sum(coords[r][1] for r in ring_order) / float(n)
    out_x, out_y = px - rcx, py - rcy
    out_ln = math.hypot(out_x, out_y) or 1.0
    out_u = (out_x / out_ln, out_y / out_ln)

    v1x, v1y = p_prev[0] - px, p_prev[1] - py
    v2x, v2y = p_next[0] - px, p_next[1] - py
    n1 = math.hypot(v1x, v1y) or 1.0
    n2 = math.hypot(v2x, v2y) or 1.0
    bx = -(v1x / n1 + v2x / n2)
    by = -(v1y / n1 + v2y / n2)
    bln = math.hypot(bx, by)
    if bln < 1e-6:
        return out_u
    bu = (bx / bln, by / bln)
    if bu[0] * out_u[0] + bu[1] * out_u[1] < 0.0:
        bu = (-bu[0], -bu[1])
    return bu


def _find_5_ring_with_o(
    ir: ChemIR, amap: Dict[str, str]
) -> Optional[Dict[str, str]]:
    if all(k in amap for k in ("O4", "C1", "C2", "C3", "C4")):
        return amap
    return None


def _place_5ring_acetal_from_oo(
    p_a: Tuple[float, float],
    p_b: Tuple[float, float],
    outward_hint: Tuple[float, float],
    bond_len: float,
) -> Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float]]:
    """Compute ketal carbon Ck and two gem-Me positions completing a crisp dioxolane."""
    mx = (p_a[0] + p_b[0]) * 0.5
    my = (p_a[1] + p_b[1]) * 0.5
    dx = p_b[0] - p_a[0]
    dy = p_b[1] - p_a[1]
    d = math.hypot(dx, dy) or 1.0
    # Two unit normals
    n1 = (-dy / d, dx / d)
    n2 = (dy / d, -dx / d)
    n = n1 if (n1[0] * outward_hint[0] + n1[1] * outward_hint[1]) >= (n2[0] * outward_hint[0] + n2[1] * outward_hint[1]) else n2
    # Choose height so Ck is ~1.0 BL from both O atoms if possible (else min 0.45 BL)
    half_d = d * 0.5
    h = math.sqrt(max((bond_len ** 2) - half_d ** 2, (0.50 * bond_len) ** 2))
    ck = (mx + n[0] * h, my + n[1] * h)
    base_ang = math.atan2(n[1], n[0])
    m1 = (ck[0] + math.cos(base_ang - math.radians(32.0)) * bond_len, ck[1] + math.sin(base_ang - math.radians(32.0)) * bond_len)
    m2 = (ck[0] + math.cos(base_ang + math.radians(32.0)) * bond_len, ck[1] + math.sin(base_ang + math.radians(32.0)) * bond_len)
    return ck, m1, m2


_EXPLICIT_FURANOSE_CONFORMERS = frozenset({
    "3e",
    "e3",
    "haworth",
    "furanose_oxo_3e",
    "furanose_oxo_e3",
    "furanose_oxo_bicyclic_330",
    "envelope_330",
    "bicyclic_330",
})


def intent_allows_bare_furanose(intent: Optional[Any]) -> bool:
    """Return True iff DisplayIntent explicitly requests Markush protection or a furanose/3E conformer."""
    if intent is None:
        return False
    mp = getattr(intent, "markush_protect", None)
    if isinstance(mp, str) and mp.strip():
        return True
    if isinstance(mp, dict) and mp:
        return True
    for attr in ("conformer", "oxocarbenium_conformer"):
        tok = str(getattr(intent, attr, None) or "").strip().lower().replace(",", "")
        if tok in _EXPLICIT_FURANOSE_CONFORMERS:
            return True
    orients = getattr(intent, "orientations", None)
    if isinstance(orients, dict):
        for val in orients.values():
            if isinstance(val, dict):
                for key in ("conformer", "oxocarbenium_conformer", "view"):
                    tok = str(val.get(key) or "").strip().lower().replace(",", "")
                    if tok in _EXPLICIT_FURANOSE_CONFORMERS:
                        return True
    return False


class FuranoseHaworthPlugin:
    name = "furanose"
    priority = 55

    def match(self, ir: ChemIR, *, allow_bare: bool = False) -> List[ScaffoldMatch]:
        matches: List[ScaffoldMatch] = []
        claimed: Set[str] = set()
        for idx, motif in enumerate(ir.motifs):
            if motif.plugin != "furanose":
                continue
            amap = dict(motif.atom_map)
            if not all(r in amap for r in ("O4", "C1", "C2", "C3", "C4")):
                continue
            core_ids = {amap[r] for r in ("O4", "C1", "C2", "C3", "C4")}
            if core_ids & claimed:
                continue
            claimed |= core_ids
            matches.append(
                ScaffoldMatch(
                    plugin_name=self.name,
                    core_atom_ids=core_ids,
                    atom_map=amap,
                    params=dict(motif.params),
                    match_id=motif.params.get("residue_id", f"fur_{idx + 1}"),
                )
            )

        # 2. Automatic RDKit 5-ring furanose recognition on plain or non-closed-shell ChemIR (radicals, generic R/PG, oxocarbeniums, nucleosides)
        try:
            mol, id_to_idx = _ir_to_proxy_rdkit(ir)
        except Exception:
            return matches
        idx_to_id = {v: k for k, v in id_to_idx.items()}
        ir_atom_map = {a.id: a for a in ir.atoms}

        def _is_fur_het_or_generic(atom_ix: int) -> bool:
            sym = mol.GetAtomWithIdx(atom_ix).GetSymbol()
            if sym in ("O", "N", "S", "F"):
                return True
            aid_s = idx_to_id.get(atom_ix)
            if aid_s and aid_s in ir_atom_map:
                air = ir_atom_map[aid_s]
                if air.element in ("*", "R", "X"):
                    lbl_u = (air.label or "R").upper()
                    return lbl_u.startswith(("O", "N", "S", "PG", "LG", "NU", "R", "X"))
            return False

        ri = mol.GetRingInfo()
        atom_rings = ri.AtomRings()
        for r_idx, ring in enumerate(atom_rings):
            if len(ring) != 5:
                continue
            ring_ids = {idx_to_id[ix] for ix in ring}
            if ring_ids & claimed:
                continue
            elems = [mol.GetAtomWithIdx(ix).GetSymbol() for ix in ring]
            if elems.count("O") != 1 or elems.count("C") != 4:
                continue
            ring_btypes = [
                mol.GetBondBetweenAtoms(ring[k], ring[(k + 1) % 5]).GetBondType()
                for k in range(5)
            ]
            o_pos = elems.index("O")
            o_idx = ring[o_pos]
            all_single = all(bt == Chem.BondType.SINGLE for bt in ring_btypes)
            is_oxocarbenium = False
            forced_step: Optional[int] = None
            adj_a = ring[(o_pos + 1) % 5]
            adj_b = ring[(o_pos - 1) % 5]
            if not all_single:
                dbl_indices = [k for k, bt in enumerate(ring_btypes) if bt == Chem.BondType.DOUBLE]
                if len(dbl_indices) != 1 or any(bt not in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE) for bt in ring_btypes):
                    continue
                dk = dbl_indices[0]
                da, db = ring[dk], ring[(dk + 1) % 5]
                if o_idx not in (da, db):
                    continue
                is_oxocarbenium = True
                other_c = db if da == o_idx else da
                forced_step = 1 if other_c == adj_a else -1

            ring_s = set(ring)
            # Ring oxygen must NOT be shared with another ring (excludes bridged/polycyclic THF cages)
            if ri.NumAtomRings(o_idx) > 1:
                continue
            # Reject rings fused to a 6-membered or aromatic ring (e.g. benzofuran / pyranose-fused ketal)
            shares_6_or_arom = False
            for other_idx, other_ring in enumerate(atom_rings):
                if other_idx == r_idx:
                    continue
                overlap = set(other_ring) & ring_s
                if len(overlap) >= 2 and (len(other_ring) >= 6 or any(mol.GetAtomWithIdx(x).GetIsAromatic() for x in other_ring)):
                    shares_6_or_arom = True
                    break
            if shares_6_or_arom:
                continue

            def _score_fur_c1(c_idx: int, other_idx: int) -> int:
                sc = 0
                ac = mol.GetAtomWithIdx(c_idx)
                c_air = ir_atom_map.get(idx_to_id.get(c_idx, ""))
                if c_air is not None and (c_air.radical > 0 or c_air.charge > 0):
                    sc += 5
                exos = [b.GetOtherAtom(ac) for b in ac.GetBonds() if b.GetOtherAtom(ac).GetIdx() not in ring_s and b.GetOtherAtom(ac).GetAtomicNum() > 1]
                if any(_is_fur_het_or_generic(x.GetIdx()) or x.GetSymbol() in ("Br", "Cl") for x in exos):
                    sc += 5
                if any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(ac).GetIdx() not in ring_s for b in ac.GetBonds()):
                    sc += 4
                if any(x.GetIsAromatic() for x in exos):
                    sc += 4
                if len(exos) >= 2:
                    sc += 3
                ao = mol.GetAtomWithIdx(other_idx)
                other_exos = [b.GetOtherAtom(ao) for b in ao.GetBonds() if b.GetOtherAtom(ao).GetIdx() not in ring_s and b.GetOtherAtom(ao).GetAtomicNum() > 1]
                if len(other_exos) == 1 and other_exos[0].GetSymbol() == "C":
                    if any(n.GetSymbol() in ("O", "N", "P") or _is_fur_het_or_generic(n.GetIdx()) for n in other_exos[0].GetNeighbors()):
                        sc += 6
                return sc

            if forced_step is not None:
                step = forced_step
            else:
                step = 1 if _score_fur_c1(adj_a, adj_b) >= _score_fur_c1(adj_b, adj_a) else -1
            ordered = [ring[(o_pos + k * step) % 5] for k in range(5)]  # [O4, C1, C2, C3, C4]

            # Require genuine sugar hydroxylation on C2/C3 + anomeric functionality on C1
            c1_a = mol.GetAtomWithIdx(ordered[1])
            c2_a = mol.GetAtomWithIdx(ordered[2])
            c3_a = mol.GetAtomWithIdx(ordered[3])
            c2_has_het = any(b.GetOtherAtom(c2_a).GetIdx() not in ring_s and _is_fur_het_or_generic(b.GetOtherAtom(c2_a).GetIdx()) for b in c2_a.GetBonds())
            c3_has_het = any(b.GetOtherAtom(c3_a).GetIdx() not in ring_s and _is_fur_het_or_generic(b.GetOtherAtom(c3_a).GetIdx()) for b in c3_a.GetBonds())
            c1_exos = [b.GetOtherAtom(c1_a) for b in c1_a.GetBonds() if b.GetOtherAtom(c1_a).GetIdx() not in ring_s and b.GetOtherAtom(c1_a).GetAtomicNum() > 1]
            c1_ir = ir_atom_map.get(idx_to_id.get(ordered[1], ""))
            c1_is_anom = (
                is_oxocarbenium
                or len(c1_exos) >= 2
                or (c1_ir is not None and (c1_ir.radical > 0 or c1_ir.charge > 0))
                or any(
                    _is_fur_het_or_generic(x.GetIdx())
                    or x.GetIsAromatic()
                    or (mol.GetBondBetweenAtoms(ordered[1], x.GetIdx()).GetBondType() == Chem.BondType.DOUBLE)
                    for x in c1_exos
                )
            )
            if (not allow_bare) and (not ((c2_has_het and c3_has_het) or ((c2_has_het or c3_has_het) and c1_is_anom))):
                continue

            up_map = _detect_up_down_via_3d_embed(mol, ordered, id_to_idx)
            if (not up_map) and (not allow_bare):
                continue
            exo_up_by_id: Dict[str, bool] = {}
            for _, lst in (up_map or {}).items():
                for nb_ix, is_u in lst:
                    if nb_ix in idx_to_id:
                        exo_up_by_id[idx_to_id[nb_ix]] = is_u

            slot_map = {
                "O4": idx_to_id[ordered[0]],
                "C1": idx_to_id[ordered[1]],
                "C2": idx_to_id[ordered[2]],
                "C3": idx_to_id[ordered[3]],
                "C4": idx_to_id[ordered[4]],
            }
            def _is_dioxolane_ring_atom(atom_ix: int) -> bool:
                for o_idx_r, other_r in enumerate(atom_rings):
                    if o_idx_r == r_idx or len(other_r) != 5 or (set(other_r) & ring_s):
                        continue
                    if atom_ix in other_r:
                        r_elems = [mol.GetAtomWithIdx(x).GetSymbol() for x in other_r]
                        if r_elems.count("O") == 2 and r_elems.count("C") == 3:
                            return True
                return False

            c4_a = mol.GetAtomWithIdx(ordered[4])
            c4_exo_c = [
                b.GetOtherAtom(c4_a) for b in c4_a.GetBonds()
                if b.GetOtherAtom(c4_a).GetIdx() not in ring_s
                and b.GetOtherAtom(c4_a).GetSymbol() == "C"
                and (not b.GetOtherAtom(c4_a).IsInRing() or _is_dioxolane_ring_atom(b.GetOtherAtom(c4_a).GetIdx()))
            ]
            if len(c4_exo_c) == 1:
                c5_a = c4_exo_c[0]
                slot_map["C5"] = idx_to_id[c5_a.GetIdx()]
                c5_nbs = [n for n in c5_a.GetNeighbors() if n.GetIdx() != ordered[4] and n.GetAtomicNum() > 1]
                c5_cs = [
                    n for n in c5_nbs
                    if n.GetSymbol() == "C" and (not n.IsInRing() or _is_dioxolane_ring_atom(n.GetIdx()))
                ]
                if len(c5_nbs) == 2 and len(c5_cs) == 1:
                    slot_map["C6"] = idx_to_id[c5_cs[0].GetIdx()]

            auto_acetals: List[Dict[str, Any]] = []
            c2_exo_o = [
                b.GetOtherAtom(c2_a) for b in c2_a.GetBonds()
                if b.GetOtherAtom(c2_a).GetIdx() not in ring_s and b.GetOtherAtom(c2_a).GetSymbol() == "O"
            ]
            c3_exo_o = [
                b.GetOtherAtom(c3_a) for b in c3_a.GetBonds()
                if b.GetOtherAtom(c3_a).GetIdx() not in ring_s and b.GetOtherAtom(c3_a).GetSymbol() == "O"
            ]
            if len(c2_exo_o) == 1 and len(c3_exo_o) == 1:
                common23 = (
                    {n.GetIdx() for n in c2_exo_o[0].GetNeighbors()}
                    & {n.GetIdx() for n in c3_exo_o[0].GetNeighbors()}
                ) - ring_s
                if len(common23) == 1 and mol.GetAtomWithIdx(next(iter(common23))).GetSymbol() == "C":
                    auto_acetals.append({"sites": ["C2", "C3"]})

            claimed |= ring_ids
            matches.append(
                ScaffoldMatch(
                    plugin_name=self.name,
                    core_atom_ids=ring_ids,
                    atom_map=slot_map,
                    params={
                        "exo_up_by_id": exo_up_by_id,
                        "auto_matched": True,
                        "acetals": auto_acetals,
                    },
                    match_id=f"fur_{len(matches) + 1}",
                )
            )

        return matches

    def _exo_up_map(self, ir: ChemIR, match: ScaffoldMatch) -> Dict[str, bool]:
        if "exo_up_by_id" in match.params:
            return dict(match.params["exo_up_by_id"])
        amap = match.atom_map
        try:
            mol, id_to_idx = _ir_to_proxy_rdkit(ir)
        except Exception:
            return {}
        idx_to_id = {v: k for k, v in id_to_idx.items()}
        ring_ordered = [id_to_idx[amap[r]] for r in ("O4", "C1", "C2", "C3", "C4")]
        # Reuse bounded 3D normal check (works identically for 5-ring clockwise O4->C1->C2->C3->C4!)
        up_map = _detect_up_down_via_3d_embed(mol, ring_ordered, id_to_idx)
        out: Dict[str, bool] = {}
        for _, lst in up_map.items():
            for nb, is_up in lst:
                if nb in idx_to_id:
                    out[idx_to_id[nb]] = is_up
        return out

    def layout_2d(
        self,
        ir: ChemIR,
        match: ScaffoldMatch,
        bond_len: float = 25.2,
        options: Optional[Dict[str, Any]] = None,
    ) -> LockedSubgraph:
        options = options or {}
        view = str(options.get("view", match.params.get("view", "default"))).lower()
        projection = str(options.get("projection", match.params.get("projection", ""))).lower()
        conformer = str(options.get("conformer", match.params.get("conformer", ""))).lower()
        oxo_conf = str(options.get("oxocarbenium_conformer", match.params.get("oxocarbenium_conformer", ""))).lower()
        if (
            view in ("envelope_330", "bicyclic_330", "furanose_oxo_bicyclic_330")
            or conformer in ("envelope_330", "bicyclic_330", "furanose_oxo_bicyclic_330")
            or oxo_conf in ("envelope_330", "bicyclic_330", "furanose_oxo_bicyclic_330")
        ):
            return self._layout_envelope_330(ir, match, bond_len, self._exo_up_map(ir, match), options=options)

        amap = match.atom_map
        ring_roles = ("O4", "C1", "C2", "C3", "C4")
        ring_ids = {amap[r] for r in ring_roles}
        o4_id, c1_id = amap["O4"], amap["C1"]
        is_oxo_ring = (
            any(b.order >= 2.0 and {b.a, b.b} == {o4_id, c1_id} for b in ir.bonds)
            or ir.atom_by_id(o4_id).charge > 0
        )
        exo_up = self._exo_up_map(ir, match)
        acetals = list(match.params.get("acetals", []))

        # Detect whether C2 & C3 share a cis 2,3-O-acetal/ketal (cis-UP D-Manf or cis-DOWN L-Manf/D-Ribf)
        has_23_acetal = any(
            set(ac["sites"] if isinstance(ac, dict) else ac) == {"C2", "C3"}
            for ac in acetals
        )
        c2_nbs = [n for n in ir.neighbor_ids(amap["C2"]) if n not in ring_ids]
        c3_nbs = [n for n in ir.neighbor_ids(amap["C3"]) if n not in ring_ids]
        c2_up = any(exo_up.get(n, False) for n in c2_nbs)
        c3_up = any(exo_up.get(n, False) for n in c3_nbs)
        c2_down = bool(c2_nbs) and all(not exo_up.get(n, True) for n in c2_nbs)
        c3_down = bool(c3_nbs) and all(not exo_up.get(n, True) for n in c3_nbs)

        use_flat_pentagon = has_23_acetal and c2_up and c3_up
        has_cis_23_acetal = has_23_acetal and ((c2_up and c3_up) or (c2_down and c3_down))

        if (
            is_oxo_ring
            and has_cis_23_acetal
            and projection != "haworth"
            and conformer not in ("haworth", "left_anomer", "e3", "3e", "flat_pentagon")
            and view not in ("haworth", "left_anomer", "e3", "3e", "flat_pentagon")
            and oxo_conf not in ("haworth", "e3", "3e", "furanose_oxo_e3", "furanose_oxo_3e")
        ):
            return self._layout_envelope_330(ir, match, bond_len, exo_up, options=options)
        if use_flat_pentagon and projection != "haworth" and view not in ("haworth", "e3", "3e"):
            return self._layout_flat_pentagon(ir, match, bond_len, exo_up, options=options)
        return self._layout_haworth(ir, match, bond_len, exo_up, options=options)

    def _layout_haworth(
        self,
        ir: ChemIR,
        match: ScaffoldMatch,
        bond_len: float,
        exo_up: Dict[str, bool],
        options: Optional[Dict[str, Any]] = None,
    ) -> LockedSubgraph:
        options = options or {}
        view = str(options.get("view", match.params.get("view", "default"))).lower()
        conformer = str(options.get("conformer", match.params.get("conformer", ""))).lower()
        anom_style = str(options.get("anomeric_bond_style", "auto")).lower()
        is_left = (view == "left_anomer")

        amap = match.atom_map
        o4, c1, c2, c3, c4 = amap["O4"], amap["C1"], amap["C2"], amap["C3"], amap["C4"]
        ring_ids = {o4, c1, c2, c3, c4}
        is_oxo_ring = (
            any(b.order >= 2.0 and {b.a, b.b} == {o4, c1} for b in ir.bonds)
            or ir.atom_by_id(o4).charge > 0
        )
        oxo_conf = str(options.get("oxocarbenium_conformer", match.params.get("oxocarbenium_conformer", ""))).lower()
        oxo_norm = "e3" if oxo_conf in ("e3", "furanose_oxo_e3") else ("3e" if oxo_conf in ("3e", "furanose_oxo_3e") else "")
        fur_conf = oxo_norm or (conformer if conformer in ("e3", "3e") else (view if view in ("e3", "3e") else ""))
        want_flat_haworth = (conformer == "haworth") or (view == "haworth") or (oxo_conf == "haworth")
        tpl = get_furanose_template(fur_conf, left_anomer=is_left, oxocarbenium=(is_oxo_ring and not want_flat_haworth))
        is_3e_env = tpl.name in ("furanose_oxo_3E", "furanose_oxo_3E_left")
        rel_verts = tpl.coords
        coords: Dict[str, Tuple[float, float]] = {
            amap[r]: (rel_verts[r][0] * bond_len, rel_verts[r][1] * bond_len)
            for r in ("O4", "C1", "C2", "C3", "C4")
        }
        if is_3e_env:
            # Authentic literature 3E envelope: C4-O4+ horiz rear, C2-C1 horiz front Bold, C3->C2 steep WedgeBegin
            bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = {
                (c3, c2): {"display": "WedgeBegin", "b": c3, "e": c2},
                (c2, c1): {"display": "Bold", "b": c2, "e": c1},
                (c1, o4): {"display": "", "b": c1, "e": o4},
                (o4, c4): {"display": "", "b": o4, "e": c4},
                (c4, c3): {"display": "", "b": c4, "e": c3},
            }
            z_overrides: Dict[Tuple[str, str], int] = {(c2, c1): 10}
        elif is_left:
            # Inverted front-facing bond styles for 180-deg 3D Z-rotated Haworth / oxocarbenium furanose
            bond_styles = {
                (c1, c2): {"display": "" if is_oxo_ring else "WedgeBegin", "b": c1, "e": c2},
                (c2, c3): {"display": "Bold", "b": c2, "e": c3},
                (c3, c4): {"display": "WedgeEnd", "b": c3, "e": c4},
                (c4, o4): {"display": "", "b": c4, "e": o4},
                (o4, c1): {"display": "", "b": o4, "e": c1},
            }
            z_overrides = {(c2, c3): 10}
        else:
            bond_styles = {
                (c4, c3): {"display": "WedgeBegin", "b": c4, "e": c3},
                (c3, c2): {"display": "Bold", "b": c3, "e": c2},
                (c2, c1): {"display": "" if is_oxo_ring else "WedgeEnd", "b": c2, "e": c1},
                (c1, o4): {"display": "", "b": c1, "e": o4},
                (o4, c4): {"display": "", "b": o4, "e": c4},
            }
            z_overrides = {(c3, c2): 10}
        exocyclic_sites: List[ExocyclicSite] = []
        extra_crossings: List[Tuple[Tuple[str, str], Tuple[str, str]]] = []
        internal_ids: Set[str] = set(ring_ids)
        protected_tail_ids: Set[str] = set(ring_ids)

        def _are_spiro_connected(a: str, b: str) -> bool:
            seen_s: Set[str] = {a}
            q_s = [a]
            while q_s:
                cur_s = q_s.pop()
                if cur_s == b:
                    return True
                for nxt_s in ir.neighbor_ids(cur_s):
                    if nxt_s not in ring_ids and nxt_s not in seen_s:
                        seen_s.add(nxt_s)
                        q_s.append(nxt_s)
            return False

        b_ord_map = {(b.a, b.b): b.order for b in ir.bonds} | {(b.b, b.a): b.order for b in ir.bonds}
        c1_st_h = next((st for st in ir.stereo if st.kind == "tetrahedral" and st.atoms and st.atoms[0] == c1), None)
        has_c1_tet_h = (c1_st_h is not None) and (c1_st_h.value in ("R", "S"))
        c1_ir_h = ir.atom_by_id(c1)
        is_c1_rad_h = (c1_ir_h.radical > 0) or (c1_ir_h.charge > 0)
        ring_order_h = (o4, c1, c2, c3, c4)

        # Detect whether C2 and C3 share a cis-DOWN 2,3-acetal before placing C2/C3 exocyclic bonds
        _o2_pre = [n for n in ir.neighbor_ids(c2) if n not in ring_ids]
        _o3_pre = [n for n in ir.neighbor_ids(c3) if n not in ring_ids]
        has_cis_down_23_h = False
        if len(_o2_pre) == 1 and len(_o3_pre) == 1:
            _comm_pre = (set(ir.neighbor_ids(_o2_pre[0])) & set(ir.neighbor_ids(_o3_pre[0]))) - ring_ids
            _v2u = (not exo_up.get(_o2_pre[0], True)) if is_left else exo_up.get(_o2_pre[0], True)
            _v3u = (not exo_up.get(_o3_pre[0], True)) if is_left else exo_up.get(_o3_pre[0], True)
            has_cis_down_23_h = (len(_comm_pre) == 1) and (not _v2u) and (not _v3u)

        # Pre-check trans (C2-UP, C3-DOWN) on monocyclic 3E so C2-UP clears C3-DOWN cleanly across rear C4-O4+
        _c2_vis_up_3e = any(
            ((not exo_up.get(x, False)) if is_left else exo_up.get(x, False))
            for x in ir.neighbor_ids(c2)
            if x not in ring_ids
        )
        _c3_vis_down_3e = any(
            not ((not exo_up.get(x, False)) if is_left else exo_up.get(x, False))
            for x in ir.neighbor_ids(c3)
            if x not in ring_ids
        )
        _is_3e_trans_2u_3d = is_3e_env and _c2_vis_up_3e and _c3_vis_down_3e

        # Pre-check whether C1 carries a visually DOWN substituent (e.g. Remdesivir C1-OH / C1-CN,
        # 1-C-aryl hemiketal, alpha-furanosides) so C2-DOWN flips its label cleanly LEFT (BnO) away from C1-DOWN!
        _c1_nbs_pre = [nb for nb in ir.neighbor_ids(c1) if nb not in ring_ids]
        _c1_spiro_pre = len(_c1_nbs_pre) == 2 and _are_spiro_connected(_c1_nbs_pre[0], _c1_nbs_pre[1])
        _c1_plain_multi_pre = (
            (not _c1_spiro_pre)
            and len(_c1_nbs_pre) >= 2
            and (anom_style == "plain" or is_c1_rad_h or (anom_style == "auto" and not has_c1_tet_h))
        )
        _c1_has_vis_down = (
            (not is_3e_env)
            and (not is_oxo_ring)
            and (not _c1_spiro_pre)
            and (not _c1_plain_multi_pre)
            and not (len(_c1_nbs_pre) == 1 and anom_style in ("wavy", "plain"))
            and any(
                b_ord_map.get((c1, nb), 1.0) < 2.0
                and (((not exo_up.get(nb, False)) if is_left else exo_up.get(nb, False)) is False)
                for nb in _c1_nbs_pre
            )
        )
        label_just_hints: Dict[str, str] = {}

        for role in ("C1", "C2", "C3", "C4"):
            cid = amap[role]
            cx, cy = coords[cid]
            nbs = [nb for nb in ir.neighbor_ids(cid) if nb not in ring_ids]
            spiro_pair = (role == "C1" and len(nbs) == 2 and _are_spiro_connected(nbs[0], nbs[1]))
            if role == "C1" and (not spiro_pair) and len(nbs) >= 2 and (anom_style == "plain" or is_c1_rad_h or (anom_style == "auto" and not has_c1_tet_h)):
                def _h_c1_key(nid: str) -> Tuple[int, str]:
                    el = ir.atom_by_id(nid).element
                    return (1, nid) if el in ("O", "N", "S", "F", "Cl", "Br") else (0, nid)
                nbs_sorted = sorted(nbs, key=_h_c1_key)
                ang_pair = (-145.0, +145.0) if is_left else (-35.0, +35.0)
                for nb, ang_h in zip(nbs_sorted, ang_pair):
                    uv_h = (math.cos(math.radians(ang_h)), math.sin(math.radians(ang_h)))
                    sxy = (cx + uv_h[0] * bond_len, cy + uv_h[1] * bond_len)
                    coords[nb] = sxy
                    bond_styles[(cid, nb)] = {"display": "", "b": cid, "e": nb}
                    exocyclic_sites.append(
                        ExocyclicSite(core_atom_id=cid, sub_atom_id=nb, core_xy=(cx, cy), sub_xy=sxy, dir_vec=uv_h, length_bl=1.0, is_up=None, display="")
                    )
                continue
            is_quat_c1_chiral = (
                role == "C1"
                and (not spiro_pair)
                and len(nbs) == 2
                and all(b_ord_map.get((cid, x), 1.0) < 2.0 for x in nbs)
            )
            for nb in nbs:
                is_dbl = b_ord_map.get((cid, nb), 1.0) >= 2.0
                is_u = exo_up.get(nb, False)
                vis_up = None if is_dbl else ((not is_u) if is_left else is_u)
                if is_3e_env and role == "C1" and (is_oxo_ring or is_dbl):
                    # Literature 3E oxocarbenium C1 substituent slopes cleanly down-right (+30 deg; +150 deg if left)
                    ang_c1_3e = math.radians(150.0 if is_left else 30.0)
                    uv_n = (math.cos(ang_c1_3e), math.sin(ang_c1_3e))
                    vis_up = None
                elif is_dbl or (is_oxo_ring and role == "C1"):
                    # Any exocyclic double bond (e.g. Decoyinine C4=CH2, C1=O, C1=CH2) OR planar sp2
                    # furanosyl oxocarbenium C1 substituent MUST point strictly outward along the
                    # exterior angle bisector away from the furanose ring centroid!
                    uv_n = _outward_ring_bisector(coords, ring_order_h, cid)
                    vis_up = None
                elif is_3e_env:
                    # Literature 3E substituents across all 4 (C3, C2) diastereomers:
                    # C3-UP: -90; C3-DOWN: +130 (+50 left); C2-DOWN: +90;
                    # C2-UP: -152 (-28 left) when C3-UP, or -44 (-136 left) across C4-O4+ when trans C3-DOWN!
                    if role == "C3":
                        if vis_up:
                            uv_n = (0.0, -1.0)
                        else:
                            ang_3d = math.radians(50.0 if is_left else 130.0)
                            uv_n = (math.cos(ang_3d), math.sin(ang_3d))
                    elif role == "C2":
                        if vis_up:
                            if _is_3e_trans_2u_3d:
                                uv_n = (0.0, -1.0)
                                label_just_hints[nb] = "Left" if is_left else "Right"
                            else:
                                ang_2u = math.radians(-28.0 if is_left else -152.0)
                                uv_n = (math.cos(ang_2u), math.sin(ang_2u))
                        else:
                            uv_n = (0.0, 1.0)
                    else:  # role == "C4"
                        if vis_up:
                            deg_4u = (-108.0 if _is_3e_trans_2u_3d else -78.0) if is_left else (-72.0 if _is_3e_trans_2u_3d else -102.0)
                            ang_4u = math.radians(deg_4u)
                            uv_n = (math.cos(ang_4u), math.sin(ang_4u))
                        else:
                            ang_4d = math.radians(80.0 if is_left else 100.0)
                            uv_n = (math.cos(ang_4d), math.sin(ang_4d))
                elif spiro_pair:
                    # Fan quaternary spiro substituents cleanly outward (±54 deg) so 3D normal sign
                    # stays unambiguous AND spiro bisector is non-degenerate!
                    ang_sp = math.radians(
                        (-126.0 if vis_up else +126.0) if is_left else (-54.0 if vis_up else +54.0)
                    )
                    uv_n = (math.cos(ang_sp), math.sin(ang_sp))
                elif is_quat_c1_chiral:
                    # Haworth convention: quaternary chiral C1 keeps BOTH substituents strictly vertical:
                    # UP (beta) at -90.0 deg (dx == 0.0) and DOWN (alpha) at +90.0 deg (dx == 0.0).
                    uv_n = (0.0, -1.0 if vis_up else +1.0)
                elif role == "C1" and anom_style in ("wavy", "plain") and len(nbs) == 1:
                    # Canonical Haworth furanose C1 wavy/plain substituent angle
                    ang_w = math.radians(-155.0 if is_left else -25.0)
                    uv_n = (math.cos(ang_w), math.sin(ang_w))
                    vis_up = None
                else:
                    if role == "C4" and amap.get("C5") == nb and vis_up is not None:
                        c3_same_face = any(
                            (((not exo_up.get(x, False)) if is_left else exo_up.get(x, False)) == vis_up)
                            for x in ir.neighbor_ids(c3)
                            if x not in ring_ids
                        )
                        if c3_same_face:
                            ang_c5 = math.radians(
                                (-58.0 if vis_up else +66.0) if is_left else (-122.0 if vis_up else +114.0)
                            )
                            uv_n = (math.cos(ang_c5), math.sin(ang_c5))
                        else:
                            uv_n = (0.0, -1.0 if vis_up else +1.0)
                    elif role == "C1" and len(nbs) == 1 and vis_up is True:
                        c2_same_up = any(
                            (((not exo_up.get(x, False)) if is_left else exo_up.get(x, False)) is True)
                            for x in ir.neighbor_ids(c2)
                            if x not in ring_ids
                        )
                        if c2_same_up:
                            # Mirror C4-C5 outward tilt so beta-C1-OR clears elevated C2-UP crossing group cleanly
                            ang_c1_up = math.radians(-114.0 if is_left else -66.0)
                            uv_n = (math.cos(ang_c1_up), math.sin(ang_c1_up))
                        else:
                            uv_n = (0.0, -1.0)
                    elif role in ("C2", "C3") and (not has_cis_down_23_h) and vis_up is False:
                        # Strictly vertical (+90.0 deg, dx == 0.0): control BnO/HO (Right) vs OBn/OH (Left)
                        # purely via explicit semantic LabelJustification — NEVER tilt chemical bonds!
                        uv_n = (0.0, +1.0)
                        if role == "C2" and _c1_has_vis_down:
                            # When C1 also carries a DOWN substituent (e.g. Remdesivir C1-OH / C1-CN),
                            # face C2-DOWN cleanly LEFT into the open bay under C3-C2 (away from C1-DOWN).
                            label_just_hints[nb] = "Left" if is_left else "Right"
                        else:
                            # Left front-edge vertex (C3 in standard view) faces LEFT (Right-justified BnO/HO);
                            # right front-edge vertex (C2 in standard view) faces RIGHT (Left-justified OBn/OH).
                            label_just_hints[nb] = "Right" if cx < 0.0 else "Left"
                    elif role == "C3" and vis_up is True and (not is_dbl) and not spiro_pair:
                        # Strictly vertical (-90.0 deg, dx == 0.0) with outward semantic label justification away from O4.
                        uv_n = (0.0, -1.0)
                        label_just_hints[nb] = "Left" if is_left else "Right"
                    else:
                        uv_n = (0.0, -1.0 if vis_up else +1.0)
                cross_key = None
                z_boost = 0
                if is_3e_env:
                    # Zero crossings for (C3-UP, C2-DOWN), (C3-UP, C2-UP), and (C3-DOWN, C2-DOWN) on 3E;
                    # trans (C2-UP, C3-DOWN) lifts C2-UP cleanly in front of rear C4-C3, and rear C4-DOWN passes behind C2-C1.
                    if (not is_dbl) and role == "C2" and vis_up is True and _is_3e_trans_2u_3d:
                        cross_key = (c4, c3)
                        z_boost = 5
                        extra_crossings.append(((cid, nb), (c4, c3)))
                        z_overrides[(cid, nb)] = 5
                        z_overrides[(c4, c3)] = -5
                    elif (not is_dbl) and role == "C4" and vis_up is False:
                        cross_key = (c2, c1)
                        z_boost = -5
                        extra_crossings.append(((cid, nb), (c2, c1)))
                        z_overrides[(cid, nb)] = -5
                        z_overrides[(c2, c1)] = 10
                else:
                    # Visually upward bonds from C2/C3 cross rear O4-C1 / O4-C4 respectively!
                    if (not is_dbl) and not spiro_pair and vis_up and role == "C2" and abs(cx) < abs(coords[c1][0]):
                        cross_key = (o4, c1)
                        z_boost = 5
                        extra_crossings.append(((cid, nb), (o4, c1)))
                        z_overrides[(cid, nb)] = 5
                        z_overrides[(o4, c1)] = -5
                    elif (not is_dbl) and not spiro_pair and vis_up and role == "C3" and abs(cx) < abs(coords[c4][0]):
                        cross_key = (o4, c4)
                        z_boost = 5
                        extra_crossings.append(((cid, nb), (o4, c4)))
                        z_overrides[(cid, nb)] = 5
                        z_overrides[(o4, c4)] = -5

                if is_3e_env and cross_key is not None:
                    exo_len_bl = 1.52 if role == "C2" else 1.25
                else:
                    # Clear O4 & C4-C5 cleanly when C3-UP / C2-UP crosses rear O4-C4 / O4-C1
                    exo_len_bl = (1.42 if is_oxo_ring else 1.52) if cross_key is not None else 1.0
                sxy = (cx + uv_n[0] * bond_len * exo_len_bl, cy + uv_n[1] * bond_len * exo_len_bl)
                coords[nb] = sxy
                exo_disp = ""
                if role == "C1" and (not is_dbl) and anom_style in ("wavy", "plain") and len(nbs) == 1:
                    exo_disp = "Wavy" if anom_style == "wavy" else ""
                    bond_styles[(cid, nb)] = {"display": exo_disp, "b": cid, "e": nb}

                lock_site_ang = bool(is_quat_c1_chiral and not is_3e_env and not is_dbl and not is_oxo_ring)
                exocyclic_sites.append(
                    ExocyclicSite(
                        core_atom_id=cid,
                        sub_atom_id=nb,
                        core_xy=(cx, cy),
                        sub_xy=sxy,
                        dir_vec=uv_n,
                        length_bl=exo_len_bl,
                        is_up=vis_up,
                        display=exo_disp,
                        z_boost=z_boost,
                        crossing_bond_key=cross_key,
                        lock_angle=lock_site_ang,
                    )
                )

                # Handle C5 sidechain (pentofuranose C5-X or unprotected hexofuranose C5(OH)-C6(OH))
                if role == "C4" and amap.get("C5") == nb:
                    internal_ids.add(nb)
                    c5_nbs = [x for x in ir.neighbor_ids(nb) if x != cid]
                    if len(c5_nbs) == 1:
                        # Pentofuranose CH2-X (e.g. Ribf): point cleanly outward away from ring & C3-OR!
                        o5 = c5_nbs[0]
                        if is_3e_env:
                            x_sign = -1.0 if is_left else +1.0
                            y_sign = -1.0 if vis_up else +1.0
                            u5 = (x_sign * math.cos(math.radians(32.0)), y_sign * math.sin(math.radians(32.0)))
                        else:
                            x_sign = +1.0 if is_left else -1.0
                            y_sign = -1.0 if vis_up else +1.0
                            u5 = (x_sign * math.cos(math.radians(30.0)), y_sign * math.sin(math.radians(30.0)))
                        coords[o5] = (sxy[0] + u5[0] * bond_len, sxy[1] + u5[1] * bond_len)
                        exocyclic_sites.pop()
                        exocyclic_sites.append(
                            ExocyclicSite(
                                core_atom_id=nb,
                                sub_atom_id=o5,
                                core_xy=sxy,
                                sub_xy=coords[o5],
                                dir_vec=u5,
                                length_bl=1.0,
                                is_up=None,
                            )
                        )
                    elif len(c5_nbs) == 2 and "C6" in amap:
                        c6 = amap["C6"]
                        o5 = next(x for x in c5_nbs if x != c6)
                        if is_left:
                            u_c6 = (math.cos(math.radians(30.0 if not vis_up else -30.0)), math.sin(math.radians(30.0 if not vis_up else -30.0)))
                            u_o5 = (math.cos(math.radians(150.0 if not vis_up else -150.0)), math.sin(math.radians(150.0 if not vis_up else -150.0)))
                        else:
                            u_c6 = (math.cos(math.radians(-150.0 if vis_up else 150.0)), math.sin(math.radians(-150.0 if vis_up else 150.0)))
                            u_o5 = (math.cos(math.radians(-30.0 if vis_up else 30.0)), math.sin(math.radians(-30.0 if vis_up else 30.0)))
                        coords[c6] = (sxy[0] + u_c6[0] * bond_len, sxy[1] + u_c6[1] * bond_len)
                        coords[o5] = (sxy[0] + u_o5[0] * bond_len, sxy[1] + u_o5[1] * bond_len)
                        internal_ids.update([c6, o5])
                        target_c5_cip = next(
                            (st.value for st in ir.stereo if st.kind == "tetrahedral" and st.atoms and st.atoms[0] == nb),
                            "R",
                        )
                        disp_o5 = _pick_wedge_or_hash_for_cip(
                            sxy,
                            [(cid, (cx, cy), ""), (o5, coords[o5], "WedgeBegin"), (c6, coords[c6], "")],
                            [4, 8, 6],
                            target_c5_cip,
                        )
                        bond_styles[(nb, o5)] = {"display": disp_o5, "b": nb, "e": o5}
                        exocyclic_sites.pop()
                        exocyclic_sites.append(
                            ExocyclicSite(
                                core_atom_id=nb,
                                sub_atom_id=o5,
                                core_xy=sxy,
                                sub_xy=coords[o5],
                                dir_vec=u_o5,
                                length_bl=1.0,
                                is_up=None,
                                display=disp_o5,
                            )
                        )
                        c6_nbs = [x for x in ir.neighbor_ids(c6) if x != nb]
                        is_cyc56_h = False
                        if len(c6_nbs) == 1:
                            o6 = c6_nbs[0]
                            common56 = (set(ir.neighbor_ids(o5)) & set(ir.neighbor_ids(o6))) - {nb, c6}
                            if len(common56) == 1:
                                is_cyc56_h = True
                                ck56 = next(iter(common56))
                                # Canonical horizontal/tilted regular pentagon 5,6-dioxolane extending outward from ring!
                                # Tilted +/-30 deg around vertical so C4-C5-C6 is cleanly non-collinear for 2D wedge/hash CIP!
                                if is_left:
                                    ang_c6, ang_o6, ang_ck, ang_o5 = -120.0, -48.0, +24.0, +96.0
                                    ang56 = [-60.0, 20.0]
                                else:
                                    ang_c6, ang_o6, ang_ck, ang_o5 = -60.0, -132.0, +156.0, +84.0
                                    ang56 = [-140.0, +140.0]
                                coords[c6] = (sxy[0] + math.cos(math.radians(ang_c6)) * bond_len, sxy[1] + math.sin(math.radians(ang_c6)) * bond_len)
                                coords[o6] = (coords[c6][0] + math.cos(math.radians(ang_o6)) * bond_len, coords[c6][1] + math.sin(math.radians(ang_o6)) * bond_len)
                                coords[ck56] = (coords[o6][0] + math.cos(math.radians(ang_ck)) * bond_len, coords[o6][1] + math.sin(math.radians(ang_ck)) * bond_len)
                                coords[o5] = (coords[ck56][0] + math.cos(math.radians(ang_o5)) * bond_len, coords[ck56][1] + math.sin(math.radians(ang_o5)) * bond_len)
                                internal_ids.update([o5, c6, o6, ck56])
                                protected_tail_ids.update([o5, c6, o6, ck56])
                                disp_o5 = _pick_wedge_or_hash_for_cip(
                                    sxy,
                                    [(cid, (cx, cy), ""), (o5, coords[o5], "WedgeBegin"), (c6, coords[c6], "")],
                                    [4, 8, 6],
                                    target_c5_cip,
                                )
                                bond_styles[(nb, o5)] = {"display": disp_o5, "b": nb, "e": o5}
                                exocyclic_sites.pop()
                                ck_subs56 = [x for x in ir.neighbor_ids(ck56) if x not in (o5, o6)]
                                if len(ck_subs56) == 1:
                                    ang56 = [-20.0 if is_left else 160.0]
                                for sub, a_deg in zip(ck_subs56, ang56):
                                    uv_k = (math.cos(math.radians(a_deg)), math.sin(math.radians(a_deg)))
                                    coords[sub] = (coords[ck56][0] + uv_k[0] * bond_len, coords[ck56][1] + uv_k[1] * bond_len)
                                    if len(ir.neighbor_ids(sub)) == 1:
                                        internal_ids.add(sub)
                                        protected_tail_ids.add(sub)
                                    else:
                                        exocyclic_sites.append(
                                            ExocyclicSite(core_atom_id=ck56, sub_atom_id=sub, core_xy=coords[ck56], sub_xy=coords[sub], dir_vec=uv_k, length_bl=1.0, is_up=None)
                                        )
                        if not is_cyc56_h and len(c6_nbs) == 1:
                            o6 = c6_nbs[0]
                            u_o6 = (+1.0, 0.0) if is_left else (-1.0, 0.0)
                            coords[o6] = (coords[c6][0] + u_o6[0] * bond_len, coords[c6][1] + u_o6[1] * bond_len)
                            internal_ids.add(o6)
                            exocyclic_sites.append(
                                ExocyclicSite(
                                    core_atom_id=c6,
                                    sub_atom_id=o6,
                                    core_xy=coords[c6],
                                    sub_xy=coords[o6],
                                    dir_vec=u_o6,
                                    length_bl=1.0,
                                    is_up=None,
                                )
                            )

        # If cis-DOWN 2,3-acetal exists (O2 & O3 down, sharing common Ck), lay out ketal + gem-Me cleanly!
        o2_cands = [n for n in ir.neighbor_ids(c2) if n not in ring_ids]
        o3_cands = [n for n in ir.neighbor_ids(c3) if n not in ring_ids]
        if len(o2_cands) == 1 and len(o3_cands) == 1:
            o2, o3 = o2_cands[0], o3_cands[0]
            common = set(ir.neighbor_ids(o2)) & set(ir.neighbor_ids(o3)) - ring_ids
            v2_up = (not exo_up.get(o2, True)) if is_left else exo_up.get(o2, True)
            v3_up = (not exo_up.get(o3, True)) if is_left else exo_up.get(o3, True)
            if len(common) == 1 and not v2_up and not v3_up:
                ck = next(iter(common))
                # Replace O2/O3 vertical points so ketal sits with equal ~1.0 BL bonds
                ck_xy, m1_xy, m2_xy = _place_5ring_acetal_from_oo(coords[o2], coords[o3], (0.0, 1.0), bond_len)
                coords[ck] = ck_xy
                internal_ids.update([o2, o3, ck])
                ck_subs = [x for x in ir.neighbor_ids(ck) if x not in (o2, o3)]
                if len(ck_subs) == 2:
                    coords[ck_subs[0]] = m1_xy
                    coords[ck_subs[1]] = m2_xy
                    internal_ids.update(ck_subs)
                exocyclic_sites = [s for s in exocyclic_sites if s.sub_atom_id not in (o2, o3)]

        return LockedSubgraph(
            match=match,
            coords=coords,
            bond_styles=bond_styles,
            exocyclic_sites=exocyclic_sites,
            extra_crossing_pairs=extra_crossings,
            z_overrides=z_overrides,
            internal_atom_ids=internal_ids,
            meta={
                "view": view,
                "plugin": "furanose",
                "protected_tail_ids": protected_tail_ids,
                "label_just_hints": label_just_hints,
            },
        )

    def _layout_flat_pentagon(
        self,
        ir: ChemIR,
        match: ScaffoldMatch,
        bond_len: float,
        exo_up: Dict[str, bool],
        options: Optional[Dict[str, Any]] = None,
    ) -> LockedSubgraph:
        """Standard ACS flat-pentagon with Wedge/Hash bonds for fused 2,3-cis-UP furanoses (e.g. Manf diacetonide)."""
        options = options or {}
        anom_style = str(options.get("anomeric_bond_style", "auto")).lower()
        amap = match.atom_map
        o4, c1, c2, c3, c4 = amap["O4"], amap["C1"], amap["C2"], amap["C3"], amap["C4"]
        ring_ids = {o4, c1, c2, c3, c4}
        R = bond_len / (2.0 * math.sin(math.pi / 5.0))
        # Regular pentagon in screen y-down coords: O4 top (-90 deg), C1(-18), C2(+54), C3(+126), C4(-162)
        angs = {"O4": -90.0, "C1": -18.0, "C2": +54.0, "C3": +126.0, "C4": -162.0}
        coords: Dict[str, Tuple[float, float]] = {
            amap[r]: (R * math.cos(math.radians(a)), R * math.sin(math.radians(a)))
            for r, a in angs.items()
        }
        bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = {}
        for u, v in [(o4, c1), (c1, c2), (c2, c3), (c3, c4), (c4, o4)]:
            bond_styles[(u, v)] = {"display": "", "b": u, "e": v}

        exocyclic_sites: List[ExocyclicSite] = []
        internal_ids: Set[str] = set(ring_ids)
        extra_display_h: Dict[str, Dict[str, Any]] = {}

        # Place C2-O2 and C3-O3 downward with WedgeBegin, forming a crisp mirrored pentagon 2,3-acetonide
        o2 = next(n for n in ir.neighbor_ids(c2) if n not in ring_ids)
        o3 = next(n for n in ir.neighbor_ids(c3) if n not in ring_ids)
        u_o2 = (math.cos(math.radians(72.0)), math.sin(math.radians(72.0)))
        u_o3 = (math.cos(math.radians(108.0)), math.sin(math.radians(108.0)))
        coords[o2] = (coords[c2][0] + u_o2[0] * bond_len, coords[c2][1] + u_o2[1] * bond_len)
        coords[o3] = (coords[c3][0] + u_o3[0] * bond_len, coords[c3][1] + u_o3[1] * bond_len)
        bond_styles[(c2, o2)] = {"display": "WedgeBegin", "b": c2, "e": o2}
        bond_styles[(c3, o3)] = {"display": "WedgeBegin", "b": c3, "e": o3}
        internal_ids.update([o2, o3])

        common23 = set(ir.neighbor_ids(o2)) & set(ir.neighbor_ids(o3)) - ring_ids
        if len(common23) == 1:
            ck23 = next(iter(common23))
            coords[ck23] = (
                coords[o3][0] + math.cos(math.radians(36.0)) * bond_len,
                coords[o3][1] + math.sin(math.radians(36.0)) * bond_len,
            )
            internal_ids.add(ck23)
            ck_subs = [x for x in ir.neighbor_ids(ck23) if x not in (o2, o3)]
            ang23 = [128.0, 52.0] if len(ck_subs) == 2 else [90.0] if len(ck_subs) == 1 else []
            for sub, a_deg in zip(ck_subs, ang23):
                uv_k = (math.cos(math.radians(a_deg)), math.sin(math.radians(a_deg)))
                coords[sub] = (coords[ck23][0] + uv_k[0] * bond_len, coords[ck23][1] + uv_k[1] * bond_len)
                if len(ir.neighbor_ids(sub)) == 1:
                    internal_ids.add(sub)
                else:
                    exocyclic_sites.append(
                        ExocyclicSite(
                            core_atom_id=ck23,
                            sub_atom_id=sub,
                            core_xy=coords[ck23],
                            sub_xy=coords[sub],
                            dir_vec=uv_k,
                            length_bl=1.0,
                            is_up=None,
                        )
                    )

        # Place C4-C5 along exterior C4 bisector (-162 deg)
        c4_nbs = [n for n in ir.neighbor_ids(c4) if n not in ring_ids]
        c5 = amap.get("C5") or next(n for n in c4_nbs)
        c4_up = exo_up.get(c5, True)
        u_c45 = (math.cos(math.radians(-162.0)), math.sin(math.radians(-162.0)))
        coords[c5] = (coords[c4][0] + u_c45[0] * bond_len, coords[c4][1] + u_c45[1] * bond_len)
        internal_ids.add(c5)

        c5_nbs = [n for n in ir.neighbor_ids(c5) if n != c4]
        is_chiral_c5 = (len(c5_nbs) == 2 and "C6" in amap) or any(
            st.kind == "tetrahedral" and st.atoms and st.atoms[0] == c5 for st in ir.stereo
        )
        if is_chiral_c5 and len(c4_nbs) == 1:
            # Canonical IUPAC junction: plain C4-C5 bond + explicit hashed/wedged H4 (avoids consecutive wedges)
            bond_styles[(c4, c5)] = {"display": "", "b": c4, "e": c5}
            h_c4 = f"__h_{c4}"
            h4_len = 1.00 * bond_len
            coords[h_c4] = (
                coords[c4][0] + math.cos(math.radians(150.0)) * h4_len,
                coords[c4][1] + math.sin(math.radians(150.0)) * h4_len,
            )
            h4_disp = "WedgedHashBegin" if c4_up else "WedgeBegin"
            internal_ids.add(h_c4)
            bond_styles[(c4, h_c4)] = {"display": h4_disp, "b": c4, "e": h_c4}
            extra_display_h[h_c4] = {"parent": c4, "display": h4_disp}
        else:
            c45_disp = "WedgeBegin" if c4_up else "WedgedHashBegin"
            bond_styles[(c4, c5)] = {"display": c45_disp, "b": c4, "e": c5}
            if len(c5_nbs) == 1:
                o5_p = c5_nbs[0]
                u_o5_p = (0.0, -1.0)
                coords[o5_p] = (coords[c5][0] + u_o5_p[0] * bond_len, coords[c5][1] + u_o5_p[1] * bond_len)
                exocyclic_sites.append(
                    ExocyclicSite(
                        core_atom_id=c5,
                        sub_atom_id=o5_p,
                        core_xy=coords[c5],
                        sub_xy=coords[o5_p],
                        dir_vec=u_o5_p,
                        length_bl=1.0,
                        is_up=None,
                    )
                )

        # Canonical horizontal-left 5,6-dioxolane (or acyclic C5-C6 tail) when C6 is present
        if len(c5_nbs) == 2 and "C6" in amap:
            c6 = amap["C6"]
            o5 = next(n for n in c5_nbs if n != c6)
            u_c6 = (math.cos(math.radians(-90.0)), math.sin(math.radians(-90.0)))
            u_o5 = (math.cos(math.radians(162.0)), math.sin(math.radians(162.0)))
            coords[c6] = (coords[c5][0] + u_c6[0] * bond_len, coords[c5][1] + u_c6[1] * bond_len)
            coords[o5] = (coords[c5][0] + u_o5[0] * bond_len, coords[c5][1] + u_o5[1] * bond_len)
            target_c5_cip = next(
                (st.value for st in ir.stereo if st.kind == "tetrahedral" and st.atoms and st.atoms[0] == c5),
                "R",
            )
            disp_o5 = _pick_wedge_or_hash_for_cip(
                coords[c5],
                [(c4, coords[c4], ""), (o5, coords[o5], "WedgeBegin"), (c6, coords[c6], "")],
                [4, 8, 6],
                target_c5_cip,
            )
            bond_styles[(c5, o5)] = {"display": disp_o5, "b": c5, "e": o5}
            bond_styles[(c5, c6)] = {"display": "", "b": c5, "e": c6}

            c6_nbs = [n for n in ir.neighbor_ids(c6) if n != c5]
            is_cyclic_56 = False
            if len(c6_nbs) == 1:
                o6 = c6_nbs[0]
                common56 = set(ir.neighbor_ids(o5)) & set(ir.neighbor_ids(o6)) - {c5, c6}
                if len(common56) == 1:
                    is_cyclic_56 = True
                    ck56 = next(iter(common56))
                    # Exact regular pentagon oriented horizontally LEFT: C5->C6(-90), C6->O6(-162), O6->Ck(+126), Ck->O5(+54)
                    coords[o6] = (
                        coords[c6][0] + math.cos(math.radians(-162.0)) * bond_len,
                        coords[c6][1] + math.sin(math.radians(-162.0)) * bond_len,
                    )
                    coords[ck56] = (
                        coords[o6][0] + math.cos(math.radians(126.0)) * bond_len,
                        coords[o6][1] + math.sin(math.radians(126.0)) * bond_len,
                    )
                    coords[o5] = (
                        coords[ck56][0] + math.cos(math.radians(54.0)) * bond_len,
                        coords[ck56][1] + math.sin(math.radians(54.0)) * bond_len,
                    )
                    bond_styles[(c5, o5)] = {"display": "", "b": c5, "e": o5}
                    internal_ids.update([o5, c6, o6, ck56])
                    ck_subs = [x for x in ir.neighbor_ids(ck56) if x not in (o5, o6)]
                    ang56 = [-142.0, 142.0] if len(ck_subs) == 2 else [180.0] if len(ck_subs) == 1 else []
                    for sub, a_deg in zip(ck_subs, ang56):
                        uv_k = (math.cos(math.radians(a_deg)), math.sin(math.radians(a_deg)))
                        coords[sub] = (coords[ck56][0] + uv_k[0] * bond_len, coords[ck56][1] + uv_k[1] * bond_len)
                        if len(ir.neighbor_ids(sub)) == 1:
                            internal_ids.add(sub)
                        else:
                            exocyclic_sites.append(
                                ExocyclicSite(
                                    core_atom_id=ck56,
                                    sub_atom_id=sub,
                                    core_xy=coords[ck56],
                                    sub_xy=coords[sub],
                                    dir_vec=uv_k,
                                    length_bl=1.0,
                                    is_up=None,
                                )
                            )
                    # Emit explicit C5-H (1.00 BL) so endocyclic 5,6-ketal (c5, o5) stays plain without visual foreshortening
                    h_c5 = f"__h_{c5}"
                    h5_len = 1.00 * bond_len
                    cand_h5_m30 = (
                        coords[c5][0] + math.cos(math.radians(-30.0)) * h5_len,
                        coords[c5][1] + math.sin(math.radians(-30.0)) * h5_len,
                    )
                    other_pts_c5 = [pt for aid_k, pt in coords.items() if aid_k != c5]
                    clr_m30 = min(
                        (math.hypot(cand_h5_m30[0] - px, cand_h5_m30[1] - py) / bond_len for px, py in other_pts_c5),
                        default=2.0,
                    )
                    if clr_m30 >= 0.60:
                        h5_xy = cand_h5_m30
                    else:
                        h5_xy = (
                            coords[c5][0] + math.cos(math.radians(90.0)) * h5_len,
                            coords[c5][1] + math.sin(math.radians(90.0)) * h5_len,
                        )
                    h5_disp = _pick_wedge_or_hash_for_explicit_h(
                        coords[c5],
                        coords[c4],
                        coords[o5],
                        coords[c6],
                        h5_xy,
                        target_c5_cip,
                    )
                    coords[h_c5] = h5_xy
                    internal_ids.add(h_c5)
                    bond_styles[(c5, h_c5)] = {"display": h5_disp, "b": c5, "e": h_c5}
                    extra_display_h[h_c5] = {"parent": c5, "display": h5_disp}
            if not is_cyclic_56:
                internal_ids.add(c6)
                exocyclic_sites.append(
                    ExocyclicSite(
                        core_atom_id=c5,
                        sub_atom_id=o5,
                        core_xy=coords[c5],
                        sub_xy=coords[o5],
                        dir_vec=u_o5,
                        length_bl=1.0,
                        is_up=None,
                        display=disp_o5,
                    )
                )
                if len(c6_nbs) == 1:
                    o6 = c6_nbs[0]
                    u_o6 = (math.cos(math.radians(-150.0)), math.sin(math.radians(-150.0)))
                    coords[o6] = (coords[c6][0] + u_o6[0] * bond_len, coords[c6][1] + u_o6[1] * bond_len)
                    exocyclic_sites.append(
                        ExocyclicSite(
                            core_atom_id=c6,
                            sub_atom_id=o6,
                            core_xy=coords[c6],
                            sub_xy=coords[o6],
                            dir_vec=u_o6,
                            length_bl=1.0,
                            is_up=None,
                        )
                    )

        # C1 exocyclic substituents with WedgeBegin (beta UP) / WedgedHashBegin (alpha DOWN),
        # or plain in-plane bond when C1 is planar sp2, unassigned stereocenter, or anomeric_bond_style='plain'/'wavy'
        b_ord_flat = {(b.a, b.b): b.order for b in ir.bonds} | {(b.b, b.a): b.order for b in ir.bonds}
        c1_st = next((st for st in ir.stereo if st.kind == "tetrahedral" and st.atoms and st.atoms[0] == c1), None)
        has_c1_tet = (c1_st is not None) and (c1_st.value in ("R", "S"))
        c1_nbs = [n for n in ir.neighbor_ids(c1) if n not in ring_ids]
        c1_ir_atom = ir.atom_by_id(c1)
        is_c1_rad = (c1_ir_atom.radical > 0) or (c1_ir_atom.charge > 0)

        def _c1_nb_sort_key(nid: str) -> Tuple[int, str]:
            el = ir.atom_by_id(nid).element
            if el in ("O", "N", "S", "F", "Cl", "Br"):
                return (1, nid)
            return (0, nid)

        def _place_outward_ch2cf3(nb_id: str, ang_in: float) -> None:
            if ir.atom_by_id(nb_id).element != "C" or b_ord_flat.get((c1, nb_id), 1.0) != 1.0:
                return
            sub_nbs = [x for x in ir.neighbor_ids(nb_id) if x != c1]
            if len(sub_nbs) != 1:
                return
            cf3_c = sub_nbs[0]
            if ir.atom_by_id(cf3_c).element != "C" or b_ord_flat.get((nb_id, cf3_c), 1.0) != 1.0:
                return
            cf3_leaves = [x for x in ir.neighbor_ids(cf3_c) if x != nb_id]
            if len(cf3_leaves) != 3 or any(
                ir.atom_by_id(x).element != "F" or len(ir.neighbor_ids(x)) != 1 for x in cf3_leaves
            ):
                return
            # Canonical outward sp3 zigzag: C1->CH2 (-56 deg) then CH2->CF3 (+4 deg, right away from ring)
            ang_out = ang_in + 60.0
            uv2 = (math.cos(math.radians(ang_out)), math.sin(math.radians(ang_out)))
            coords[cf3_c] = (coords[nb_id][0] + uv2[0] * bond_len, coords[nb_id][1] + uv2[1] * bond_len)
            internal_ids.add(cf3_c)

        if len(c1_nbs) >= 2 and (anom_style == "plain" or (anom_style == "auto" and not has_c1_tet)):
            c1_nbs_sorted = sorted(c1_nbs, key=_c1_nb_sort_key)
            slot_angs = [-56.0, +20.0] + [(-18.0 + (k - 1) * 35.0) for k in range(2, len(c1_nbs_sorted))]
            for nb, ang in zip(c1_nbs_sorted, slot_angs):
                uv = (math.cos(math.radians(ang)), math.sin(math.radians(ang)))
                sxy = (coords[c1][0] + uv[0] * bond_len, coords[c1][1] + uv[1] * bond_len)
                coords[nb] = sxy
                bond_styles[(c1, nb)] = {"display": "", "b": c1, "e": nb}
                exocyclic_sites.append(
                    ExocyclicSite(
                        core_atom_id=c1,
                        sub_atom_id=nb,
                        core_xy=coords[c1],
                        sub_xy=sxy,
                        dir_vec=uv,
                        length_bl=1.0,
                        is_up=None,
                        display="",
                    )
                )
                _place_outward_ch2cf3(nb, ang)
        else:
            for nb in c1_nbs:
                is_planar_c1 = is_c1_rad or (b_ord_flat.get((c1, nb), 1.0) >= 2.0) or (len(c1_nbs) == 1 and not has_c1_tet)
                if anom_style == "wavy":
                    ang = -18.0 if len(c1_nbs) == 1 else (+20.0 if ir.atom_by_id(nb).element in ("O", "N", "S") else -56.0)
                    disp = "Wavy" if (len(c1_nbs) == 1 or ir.atom_by_id(nb).element in ("O", "N", "S")) else ""
                    is_u_val: Optional[bool] = None
                elif anom_style == "plain" or is_planar_c1:
                    ang = -18.0 if len(c1_nbs) == 1 else (-56.0 if ir.atom_by_id(nb).element == "C" else +20.0)
                    disp = ""
                    is_u_val = None
                else:
                    is_u_val = exo_up.get(nb, False)
                    ang = -18.0 - 38.0 if is_u_val else -18.0 + 38.0
                    disp = "WedgeBegin" if is_u_val else "WedgedHashBegin"
                uv = (math.cos(math.radians(ang)), math.sin(math.radians(ang)))
                sxy = (coords[c1][0] + uv[0] * bond_len, coords[c1][1] + uv[1] * bond_len)
                coords[nb] = sxy
                bond_styles[(c1, nb)] = {"display": disp, "b": c1, "e": nb}
                exocyclic_sites.append(
                    ExocyclicSite(
                        core_atom_id=c1,
                        sub_atom_id=nb,
                        core_xy=coords[c1],
                        sub_xy=sxy,
                        dir_vec=uv,
                        length_bl=1.0,
                        is_up=is_u_val,
                        display=disp,
                    )
                )
                _place_outward_ch2cf3(nb, ang)

        view = str(options.get("view", match.params.get("view", "default"))).lower()
        is_left = view in ("left_anomer", "flat_pentagon_left")
        if is_left:
            def _flip_wedge(disp: str) -> str:
                if disp == "WedgeBegin":
                    return "WedgedHashBegin"
                if disp == "WedgedHashBegin":
                    return "WedgeBegin"
                return disp

            coords = {k: (-xy[0], xy[1]) for k, xy in coords.items()}
            bond_styles = {
                bk: {**bv, "display": _flip_wedge(str(bv.get("display", "")))}
                for bk, bv in bond_styles.items()
            }
            extra_display_h = {
                hk: {**hv, "display": _flip_wedge(str(hv.get("display", "")))}
                for hk, hv in extra_display_h.items()
            }
            exocyclic_sites = [
                ExocyclicSite(
                    core_atom_id=s.core_atom_id,
                    sub_atom_id=s.sub_atom_id,
                    core_xy=(-s.core_xy[0], s.core_xy[1]),
                    sub_xy=(-s.sub_xy[0], s.sub_xy[1]),
                    dir_vec=(-s.dir_vec[0], s.dir_vec[1]),
                    length_bl=s.length_bl,
                    is_up=s.is_up,
                    display=_flip_wedge(s.display),
                    lock_angle=s.lock_angle,
                )
                for s in exocyclic_sites
            ]

        return LockedSubgraph(
            match=match,
            coords=coords,
            bond_styles=bond_styles,
            exocyclic_sites=exocyclic_sites,
            internal_atom_ids=internal_ids,
            extra_display_h=extra_display_h,
            meta={
                "view": "left_anomer" if is_left else "flat_pentagon",
                "projection": "flat_pentagon",
                "plugin": "furanose",
            },
        )

    def _layout_envelope_330(
        self,
        ir: ChemIR,
        match: ScaffoldMatch,
        bond_len: float,
        exo_up: Dict[str, bool],
        options: Optional[Dict[str, Any]] = None,
    ) -> LockedSubgraph:
        """Literature zero-crossing [3.3.0] bicyclic 3E furanosyl oxocarbenium envelope."""
        options = options or {}
        anom_style = str(options.get("anomeric_bond_style", "auto")).lower()
        amap = match.atom_map
        o4, c1, c2, c3, c4 = amap["O4"], amap["C1"], amap["C2"], amap["C3"], amap["C4"]
        ring_ids = {o4, c1, c2, c3, c4}
        is_oxo_env = (
            any(b.order >= 2.0 and {b.a, b.b} == {o4, c1} for b in ir.bonds)
            or ir.atom_by_id(o4).charge > 0
        )
        rel = FURANOSE_OXO_BICYCLIC_330_REL
        coords: Dict[str, Tuple[float, float]] = {
            amap[r]: (rel[r][0] * bond_len, rel[r][1] * bond_len)
            for r in ("O4", "C1", "C2", "C3", "C4")
        }
        bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = {
            (c3, c2): {"display": "WedgeBegin", "b": c3, "e": c2},
            (c2, c1): {"display": "Bold", "b": c2, "e": c1},
            (c1, o4): {"display": "", "b": c1, "e": o4},
            (o4, c4): {"display": "", "b": o4, "e": c4},
            (c4, c3): {"display": "", "b": c4, "e": c3},
        }
        z_overrides: Dict[Tuple[str, str], int] = {(c2, c1): 10}
        extra_crossings: List[Tuple[Tuple[str, str], Tuple[str, str]]] = []
        exocyclic_sites: List[ExocyclicSite] = []
        internal_ids: Set[str] = set(ring_ids)
        protected_tail_ids: Set[str] = set(ring_ids)

        # Fused cis-UP 2,3-O-isopropylidene / acetal on the upper-left exterior of C3-C2 (ZERO ring crossings!):
        # Compact balanced proportions: C3->O3 straight UP (-90 deg, 0.88 BL), C2->O2 up-left (-152 deg, 0.88 BL),
        # Ck23 closes cleanly upper-left with 0.86 BL gem-dimethyls at -124 / +138 deg.
        c2_nbs = [n for n in ir.neighbor_ids(c2) if n not in ring_ids]
        c3_nbs = [n for n in ir.neighbor_ids(c3) if n not in ring_ids]
        has_up_23 = False
        if len(c2_nbs) == 1 and len(c3_nbs) == 1 and exo_up.get(c2_nbs[0], False) and exo_up.get(c3_nbs[0], False):
            o2, o3 = c2_nbs[0], c3_nbs[0]
            common23 = (set(ir.neighbor_ids(o2)) & set(ir.neighbor_ids(o3))) - ring_ids
            if len(common23) == 1:
                has_up_23 = True
                ck23 = next(iter(common23))
                coords[o3] = (coords[c3][0], coords[c3][1] - 0.88 * bond_len)
                ang_o2 = math.radians(-152.0)
                coords[o2] = (
                    coords[c2][0] + math.cos(ang_o2) * 0.88 * bond_len,
                    coords[c2][1] + math.sin(ang_o2) * 0.88 * bond_len,
                )
                ck23_xy, _, _ = _place_5ring_acetal_from_oo(coords[o2], coords[o3], (-1.0, -0.30), 0.90 * bond_len)
                coords[ck23] = ck23_xy
                internal_ids.update([o2, o3, ck23])
                protected_tail_ids.update([o2, o3, ck23])
                ck_subs = [x for x in ir.neighbor_ids(ck23) if x not in (o2, o3)]
                ang23 = [-124.0, +138.0] if len(ck_subs) == 2 else [-165.0] if len(ck_subs) == 1 else []
                for sub, a_deg in zip(ck_subs, ang23):
                    uv_k = (math.cos(math.radians(a_deg)), math.sin(math.radians(a_deg)))
                    me23_len = 0.86 if len(ir.neighbor_ids(sub)) == 1 else 1.0
                    coords[sub] = (coords[ck23][0] + uv_k[0] * me23_len * bond_len, coords[ck23][1] + uv_k[1] * me23_len * bond_len)
                    if len(ir.neighbor_ids(sub)) == 1:
                        internal_ids.add(sub)
                        protected_tail_ids.add(sub)
                    else:
                        exocyclic_sites.append(
                            ExocyclicSite(core_atom_id=ck23, sub_atom_id=sub, core_xy=coords[ck23], sub_xy=coords[sub], dir_vec=uv_k, length_bl=1.0, is_up=None)
                        )

        has_cis_down_23 = False
        if not has_up_23:
            cis_down_ck = None
            if len(c2_nbs) == 1 and len(c3_nbs) == 1 and not exo_up.get(c2_nbs[0], True) and not exo_up.get(c3_nbs[0], True):
                o2_d, o3_d = c2_nbs[0], c3_nbs[0]
                comm_d = (set(ir.neighbor_ids(o2_d)) & set(ir.neighbor_ids(o3_d))) - ring_ids
                if len(comm_d) == 1:
                    cis_down_ck = (o2_d, o3_d, next(iter(comm_d)))
                    has_cis_down_23 = True
            for cid_r, nbs_r in ((c2, c2_nbs), (c3, c3_nbs)):
                for nb in nbs_r:
                    isu = exo_up.get(nb, False)
                    if cid_r == c3:
                        if isu:
                            uv_r = (0.0, -1.0)
                        else:
                            ang_3d = math.radians(125.0 if cis_down_ck else 115.0)
                            uv_r = (math.cos(ang_3d), math.sin(ang_3d))
                    else:
                        if isu:
                            ang_2u = math.radians(-152.0)
                            uv_r = (math.cos(ang_2u), math.sin(ang_2u))
                        else:
                            uv_r = (0.0, 1.0)
                    r_len = 0.94 * bond_len if (cis_down_ck and nb in cis_down_ck[:2]) else bond_len
                    coords[nb] = (coords[cid_r][0] + uv_r[0] * r_len, coords[cid_r][1] + uv_r[1] * r_len)
                    if not (cis_down_ck and nb in cis_down_ck[:2]):
                        exocyclic_sites.append(ExocyclicSite(core_atom_id=cid_r, sub_atom_id=nb, core_xy=coords[cid_r], sub_xy=coords[nb], dir_vec=uv_r, length_bl=1.0, is_up=isu))
            if cis_down_ck:
                o2_d, o3_d, ck_d = cis_down_ck
                ck_xy, m1_xy, m2_xy = _place_5ring_acetal_from_oo(coords[o2_d], coords[o3_d], (-0.4, 1.0), bond_len)
                coords[ck_d] = ck_xy
                internal_ids.update([o2_d, o3_d, ck_d])
                protected_tail_ids.update([o2_d, o3_d, ck_d])
                ck_subs = [x for x in ir.neighbor_ids(ck_d) if x not in (o2_d, o3_d)]
                if len(ck_subs) == 2:
                    coords[ck_subs[0]] = m1_xy
                    coords[ck_subs[1]] = m2_xy
                    internal_ids.update(ck_subs)
                    protected_tail_ids.update(ck_subs)

        # C4-C5 sidechain standing cleanly ABOVE C4 (-100 deg) into open space between O3 and O4+ (ZERO crossings!),
        # with upright 5,6-O-isopropylidene dioxolane when present (or rear-crossing DOWN placement if C4 epimer).
        b_ord_env = {(b.a, b.b): b.order for b in ir.bonds} | {(b.b, b.a): b.order for b in ir.bonds}
        ring_order_env = (o4, c1, c2, c3, c4)
        for nb in [n for n in ir.neighbor_ids(c4) if n not in ring_ids]:
            if b_ord_env.get((c4, nb), 1.0) >= 2.0:
                u45 = _outward_ring_bisector(coords, ring_order_env, c4)
                coords[nb] = (coords[c4][0] + u45[0] * bond_len, coords[c4][1] + u45[1] * bond_len)
                exocyclic_sites.append(ExocyclicSite(core_atom_id=c4, sub_atom_id=nb, core_xy=coords[c4], sub_xy=coords[nb], dir_vec=u45, length_bl=1.0, is_up=None))
                continue
            isu = exo_up.get(nb, True)
            if isu:
                u45 = (math.cos(math.radians(-105.0)), math.sin(math.radians(-105.0)))
                c45_len_bl = 0.855
            else:
                ang45_dn = +76.0 if has_cis_down_23 else +100.0
                u45 = (math.cos(math.radians(ang45_dn)), math.sin(math.radians(ang45_dn)))
                c45_len_bl = 1.25
                extra_crossings.append(((c4, nb), (c2, c1)))
                z_overrides[(c4, nb)] = -5
                z_overrides[(c2, c1)] = 10
            coords[nb] = (coords[c4][0] + u45[0] * c45_len_bl * bond_len, coords[c4][1] + u45[1] * c45_len_bl * bond_len)
            if amap.get("C5") == nb:
                internal_ids.add(nb)
                protected_tail_ids.add(nb)
                c5_nbs = [x for x in ir.neighbor_ids(nb) if x != c4]
                if len(c5_nbs) == 1:
                    o5_p = c5_nbs[0]
                    ang_o5p = math.radians(-35.0 if isu else +35.0)
                    u_o5p = (math.cos(ang_o5p), math.sin(ang_o5p))
                    coords[o5_p] = (coords[nb][0] + u_o5p[0] * bond_len, coords[nb][1] + u_o5p[1] * bond_len)
                    exocyclic_sites.append(
                        ExocyclicSite(core_atom_id=nb, sub_atom_id=o5_p, core_xy=coords[nb], sub_xy=coords[o5_p], dir_vec=u_o5p, length_bl=1.0, is_up=None)
                    )
                elif len(c5_nbs) == 2 and "C6" in amap:
                    c6 = amap["C6"]
                    o5 = next(x for x in c5_nbs if x != c6)
                    target_c5_cip = next(
                        (st.value for st in ir.stereo if st.kind == "tetrahedral" and st.atoms and st.atoms[0] == nb),
                        "R",
                    )
                    c6_nbs = [x for x in ir.neighbor_ids(c6) if x != nb]
                    is_cyc56 = False
                    if len(c6_nbs) == 1:
                        o6 = c6_nbs[0]
                        common56 = (set(ir.neighbor_ids(o5)) & set(ir.neighbor_ids(o6))) - {nb, c6}
                        if len(common56) == 1:
                            is_cyc56 = True
                            ck56 = next(iter(common56))
                            if isu:
                                # Compact upright 5,6-O-isopropylidene standing proportionally above C4
                                # (total height ~3.14 BL above C4; all bonds strictly in [0.855, 1.09] BL)
                                u_c6 = (math.cos(math.radians(-16.0)), math.sin(math.radians(-16.0)))
                                u_o6 = (math.cos(math.radians(-84.0)), math.sin(math.radians(-84.0)))
                                u_o5 = (math.cos(math.radians(-94.0)), math.sin(math.radians(-94.0)))
                                coords[c6] = (coords[nb][0] + u_c6[0] * 0.86 * bond_len, coords[nb][1] + u_c6[1] * 0.86 * bond_len)
                                coords[o6] = (coords[c6][0] + u_o6[0] * 0.855 * bond_len, coords[c6][1] + u_o6[1] * 0.855 * bond_len)
                                coords[o5] = (coords[nb][0] + u_o5[0] * 0.86 * bond_len, coords[nb][1] + u_o5[1] * 0.86 * bond_len)
                                ck56_xy, _, _ = _place_5ring_acetal_from_oo(coords[o5], coords[o6], (-0.15, -1.0), 0.855 * bond_len)
                                coords[ck56] = ck56_xy
                                ang56 = [-134.0, -52.0]
                            else:
                                # Compact downward 5,6-O-isopropylidene below C2-C1 for C4-DOWN epimer;
                                # open RIGHT-DOWN when a cis-DOWN 2,3-acetal occupies the lower-left bay!
                                if has_cis_down_23:
                                    u_c6 = (math.cos(math.radians(+16.0)), math.sin(math.radians(+16.0)))
                                    u_o6 = (math.cos(math.radians(+84.0)), math.sin(math.radians(+84.0)))
                                    u_o5 = (math.cos(math.radians(+94.0)), math.sin(math.radians(+94.0)))
                                    coords[c6] = (coords[nb][0] + u_c6[0] * 0.86 * bond_len, coords[nb][1] + u_c6[1] * 0.86 * bond_len)
                                    coords[o6] = (coords[c6][0] + u_o6[0] * 0.855 * bond_len, coords[c6][1] + u_o6[1] * 0.855 * bond_len)
                                    coords[o5] = (coords[nb][0] + u_o5[0] * 0.86 * bond_len, coords[nb][1] + u_o5[1] * 0.86 * bond_len)
                                    ck56_xy, _, _ = _place_5ring_acetal_from_oo(coords[o5], coords[o6], (+0.15, +1.0), 0.855 * bond_len)
                                    coords[ck56] = ck56_xy
                                    ang56 = [+128.0, +46.0]
                                else:
                                    u_c6 = (math.cos(math.radians(+164.0)), math.sin(math.radians(+164.0)))
                                    u_o6 = (math.cos(math.radians(+96.0)), math.sin(math.radians(+96.0)))
                                    u_o5 = (math.cos(math.radians(+86.0)), math.sin(math.radians(+86.0)))
                                    coords[c6] = (coords[nb][0] + u_c6[0] * 0.86 * bond_len, coords[nb][1] + u_c6[1] * 0.86 * bond_len)
                                    coords[o6] = (coords[c6][0] + u_o6[0] * 0.855 * bond_len, coords[c6][1] + u_o6[1] * 0.855 * bond_len)
                                    coords[o5] = (coords[nb][0] + u_o5[0] * 0.86 * bond_len, coords[nb][1] + u_o5[1] * 0.86 * bond_len)
                                    ck56_xy, _, _ = _place_5ring_acetal_from_oo(coords[o5], coords[o6], (+0.15, +1.0), 0.855 * bond_len)
                                    coords[ck56] = ck56_xy
                                    ang56 = [+128.0, +46.0]
                            internal_ids.update([o5, c6, o6, ck56])
                            protected_tail_ids.update([o5, c6, o6, ck56])
                            disp_o5 = _pick_wedge_or_hash_for_cip(
                                coords[nb],
                                [(c4, coords[c4], ""), (o5, coords[o5], "WedgeBegin"), (c6, coords[c6], "")],
                                [4, 8, 6],
                                target_c5_cip,
                            )
                            bond_styles[(nb, o5)] = {"display": disp_o5, "b": nb, "e": o5}
                            ck_subs56 = [x for x in ir.neighbor_ids(ck56) if x not in (o5, o6)]
                            if len(ck_subs56) == 1:
                                ang56 = [-105.0 if isu else +105.0]
                            for sub, a_deg in zip(ck_subs56, ang56):
                                uv_k = (math.cos(math.radians(a_deg)), math.sin(math.radians(a_deg)))
                                me56_len = 0.855 if len(ir.neighbor_ids(sub)) == 1 else 1.0
                                coords[sub] = (coords[ck56][0] + uv_k[0] * me56_len * bond_len, coords[ck56][1] + uv_k[1] * me56_len * bond_len)
                                if len(ir.neighbor_ids(sub)) == 1:
                                    internal_ids.add(sub)
                                    protected_tail_ids.add(sub)
                                else:
                                    exocyclic_sites.append(ExocyclicSite(core_atom_id=ck56, sub_atom_id=sub, core_xy=coords[ck56], sub_xy=coords[sub], dir_vec=uv_k, length_bl=1.0, is_up=None))
                    if not is_cyc56:
                        u_c6 = (math.cos(math.radians(-20.0 if isu else +20.0)), math.sin(math.radians(-20.0 if isu else +20.0)))
                        u_o5 = (math.cos(math.radians(-98.0 if isu else +98.0)), math.sin(math.radians(-98.0 if isu else +98.0)))
                        coords[c6] = (coords[nb][0] + u_c6[0] * bond_len, coords[nb][1] + u_c6[1] * bond_len)
                        coords[o5] = (coords[nb][0] + u_o5[0] * bond_len, coords[nb][1] + u_o5[1] * bond_len)
                        internal_ids.add(c6)
                        protected_tail_ids.add(c6)
                        disp_o5 = _pick_wedge_or_hash_for_cip(
                            coords[nb],
                            [(c4, coords[c4], ""), (o5, coords[o5], "WedgeBegin"), (c6, coords[c6], "")],
                            [4, 8, 6],
                            target_c5_cip,
                        )
                        bond_styles[(nb, o5)] = {"display": disp_o5, "b": nb, "e": o5}
                        exocyclic_sites.append(ExocyclicSite(core_atom_id=nb, sub_atom_id=o5, core_xy=coords[nb], sub_xy=coords[o5], dir_vec=u_o5, length_bl=1.0, is_up=None, display=disp_o5))
                        if len(c6_nbs) == 1:
                            o6 = c6_nbs[0]
                            ang_o6a = math.radians(-85.0 if isu else +85.0)
                            u_o6a = (math.cos(ang_o6a), math.sin(ang_o6a))
                            coords[o6] = (coords[c6][0] + u_o6a[0] * bond_len, coords[c6][1] + u_o6a[1] * bond_len)
                            exocyclic_sites.append(ExocyclicSite(core_atom_id=c6, sub_atom_id=o6, core_xy=coords[c6], sub_xy=coords[o6], dir_vec=u_o6a, length_bl=1.0, is_up=None))
            else:
                exocyclic_sites.append(ExocyclicSite(core_atom_id=c4, sub_atom_id=nb, core_xy=coords[c4], sub_xy=coords[nb], dir_vec=u45, length_bl=c45_len_bl, is_up=isu))

        # C1 substituents: down-right (+30 deg) for oxocarbenium/planar sp2 -> keeps bottom alpha-face wide open!
        c1_st = next((st for st in ir.stereo if st.kind == "tetrahedral" and st.atoms and st.atoms[0] == c1), None)
        has_c1_tet = (c1_st is not None) and (c1_st.value in ("R", "S"))
        c1_nbs = [n for n in ir.neighbor_ids(c1) if n not in ring_ids]
        is_oxo_c1 = b_ord_env.get((c1, o4), 1.0) >= 2.0 or ir.atom_by_id(o4).charge > 0 or ir.atom_by_id(c1).charge > 0 or ir.atom_by_id(c1).radical > 0
        c1_nbs_ordered = (
            sorted(
                c1_nbs,
                key=lambda nid: (1 if ir.atom_by_id(nid).element in ("O", "N", "S", "F", "Cl", "Br") else 0, nid),
            )
            if len(c1_nbs) >= 2
            else list(c1_nbs)
        )
        for idx_c1, nb in enumerate(c1_nbs_ordered):
            is_dbl_c1 = b_ord_env.get((c1, nb), 1.0) >= 2.0
            is_planar = is_oxo_c1 or is_dbl_c1 or (not has_c1_tet)
            if anom_style == "wavy" and not is_dbl_c1:
                ang = +30.0 if len(c1_nbs_ordered) == 1 else (+52.0 if ir.atom_by_id(nb).element in ("O", "N", "S") else -12.0)
                is_u_val: Optional[bool] = None
                disp_c1 = "Wavy" if (len(c1_nbs_ordered) == 1 or ir.atom_by_id(nb).element in ("O", "N", "S")) else ""
            elif anom_style == "plain" or is_planar:
                ang = +30.0 if len(c1_nbs_ordered) == 1 else (-12.0 if idx_c1 == 0 else +52.0)
                is_u_val = None
                disp_c1 = ""
            else:
                is_u_val = exo_up.get(nb, False)
                ang = -12.0 if is_u_val else +55.0
                disp_c1 = "WedgeBegin" if is_u_val else "WedgedHashBegin"
            uv = (math.cos(math.radians(ang)), math.sin(math.radians(ang)))
            sxy = (coords[c1][0] + uv[0] * bond_len, coords[c1][1] + uv[1] * bond_len)
            coords[nb] = sxy
            bond_styles[(c1, nb)] = {"display": disp_c1, "b": c1, "e": nb}
            exocyclic_sites.append(
                ExocyclicSite(core_atom_id=c1, sub_atom_id=nb, core_xy=coords[c1], sub_xy=sxy, dir_vec=uv, length_bl=1.0, is_up=is_u_val, display=disp_c1)
            )

        return LockedSubgraph(
            match=match,
            coords=coords,
            bond_styles=bond_styles,
            exocyclic_sites=exocyclic_sites,
            extra_crossing_pairs=extra_crossings,
            z_overrides=z_overrides,
            internal_atom_ids=internal_ids,
            meta={"view": "envelope_330", "plugin": "furanose", "protected_tail_ids": protected_tail_ids},
        )

    def lift_3d(
        self,
        nodes: Dict[str, Dict[str, Any]],
        bonds: List[Dict[str, Any]],
        candidate_ring: List[str],
    ) -> Optional[Dict[str, Dict[str, Any]]]:
        """Lift a Haworth/E3 (Bold C3-C2) or 3E/[3.3.0] (Bold C2-C1) 5-ring to 3D planar pentagon stars."""
        if len(candidate_ring) != 5:
            return None
        bmap: Dict[Tuple[str, str], Dict[str, Any]] = {}
        adj: Dict[str, List[str]] = {nid: [] for nid in candidate_ring}
        rset = set(candidate_ring)
        for b in bonds:
            u, v = b["b"], b["e"]
            bmap[(u, v)] = b
            bmap[(v, u)] = b
            if u in rset and v in rset:
                adj[u].append(v)
                adj[v].append(u)

        o_nodes = [nid for nid in candidate_ring if nodes[nid].get("element") == 8]
        if len(o_nodes) != 1:
            return None
        o4 = o_nodes[0]
        nbs_o = adj[o4]
        order = [o4, nbs_o[0]]
        while len(order) < 5:
            cur = order[-1]
            nxt = [x for x in adj[cur] if x != order[-2]][0]
            order.append(nxt)

        is_mid_bold = (bmap.get((order[2], order[3]), {}).get("display") or "").lower() == "bold"
        is_12_bold = (bmap.get((order[1], order[2]), {}).get("display") or "").lower() == "bold"
        is_34_bold = (bmap.get((order[3], order[4]), {}).get("display") or "").lower() == "bold"
        if not (is_mid_bold or is_12_bold or is_34_bold):
            return None

        pts2d = {nid: (nodes[nid]["x"], nodes[nid]["y"]) for nid in order}
        cx = sum(p[0] for p in pts2d.values()) / 5.0
        cy = sum(p[1] for p in pts2d.values()) / 5.0

        if is_mid_bold:
            u_id, v_id = order[2], order[3]
            cr2d = (pts2d[v_id][0] - pts2d[u_id][0]) * (cy - pts2d[u_id][1]) - (pts2d[v_id][1] - pts2d[u_id][1]) * (cx - pts2d[u_id][0])
            if cr2d > 0:
                order = [o4] + list(reversed(order[1:]))
            c3_id, c2_id = order[3], order[2]
            theta = math.atan2(pts2d[c2_id][1] - pts2d[c3_id][1], pts2d[c2_id][0] - pts2d[c3_id][0])
            angles3d = [270.0, 342.0, 54.0, 126.0, 198.0]  # O4, C1, C2, C3, C4
        else:
            if is_34_bold:
                order = [o4] + list(reversed(order[1:]))
            c1_id, c2_id = order[1], order[2]
            cr_3e = (pts2d[c1_id][0] - pts2d[c2_id][0]) * (cy - pts2d[c2_id][1]) - (pts2d[c1_id][1] - pts2d[c2_id][1]) * (cx - pts2d[c2_id][0])
            if cr_3e <= 0.0:
                # Right-anomer 3E / [3.3.0]: C2->C1 points right, ring sits above C2-C1
                theta = math.atan2(pts2d[c1_id][1] - pts2d[c2_id][1], pts2d[c1_id][0] - pts2d[c2_id][0])
                angles3d = [270.0, 342.0, 54.0, 126.0, 198.0]
            else:
                # Left-anomer 3E_left: C1->C2 points right, ring sits above C1-C2
                theta = math.atan2(pts2d[c2_id][1] - pts2d[c1_id][1], pts2d[c2_id][0] - pts2d[c1_id][0])
                angles3d = [270.0, 198.0, 126.0, 54.0, 342.0]

        ct, st = math.cos(-theta), math.sin(-theta)

        def to_canon(xy: Tuple[float, float]) -> Tuple[float, float]:
            px, py = xy[0] - cx, xy[1] - cy
            return (ct * px - st * py, st * px + ct * py)

        R = 1.54 / (2.0 * math.sin(math.pi / 5.0))
        coords3d: Dict[str, Tuple[float, float, float]] = {}
        for nid, ang in zip(order, angles3d):
            th = math.radians(ang)
            coords3d[nid] = (R * math.cos(th), 0.0, R * math.sin(th))

        ring_adj_all: Dict[str, List[str]] = {nid: [] for nid in order}
        for b in bonds:
            u, v = b["b"], b["e"]
            if u in ring_adj_all and v not in ring_adj_all and v in nodes:
                ring_adj_all[u].append(v)
            elif v in ring_adj_all and u not in ring_adj_all and u in nodes:
                ring_adj_all[v].append(u)

        sp2_indices: Set[int] = set()
        for k_e in range(5):
            u_e, v_e = order[k_e], order[(k_e + 1) % 5]
            if float(bmap.get((u_e, v_e), {}).get("order", 1.0)) >= 2.0:
                sp2_indices.add(k_e)
                sp2_indices.add((k_e + 1) % 5)

        stars: Dict[str, Dict[str, Any]] = {}
        for idx in range(1, 5):
            if idx in sp2_indices:
                continue
            cid = order[idx]
            if any(float(bmap.get((cid, ex), {}).get("order", 1.0)) >= 2.0 for ex in ring_adj_all.get(cid, [])):
                continue
            p = coords3d[cid]
            rn = math.hypot(p[0], p[2]) or 1.0
            ux, uz = p[0] / rn, p[2] / rn
            c2_canon = to_canon(pts2d[cid])
            # Skip planar/unassigned coplanar C1 substituents angled predominantly horizontally outward (e.g. +/-35 deg plain, not +/-54 deg spiro!)
            if idx in (1, 4) and len(ring_adj_all[cid]) >= 2:
                exo_vecs_c1 = [
                    (to_canon((nodes[ex]["x"], nodes[ex]["y"]))[0] - c2_canon[0], to_canon((nodes[ex]["x"], nodes[ex]["y"]))[1] - c2_canon[1])
                    for ex in ring_adj_all[cid]
                ]
                has_c1_disp = any(
                    (bmap.get((cid, ex), {}).get("display") or "").lower() in ("wedgebegin", "wedgedhashbegin", "wedgeend", "wedgedhashend")
                    for ex in ring_adj_all[cid]
                )
                if (not has_c1_disp) and all(abs(vx_e) > 1.05 * abs(vy_e) for vx_e, vy_e in exo_vecs_c1) and any(vy_e > 0 for _, vy_e in exo_vecs_c1) and any(vy_e < 0 for _, vy_e in exo_vecs_c1):
                    continue
            nbr_3d: Dict[str, Tuple[float, float, float]] = {
                order[(idx - 1) % 5]: coords3d[order[(idx - 1) % 5]],
                order[(idx + 1) % 5]: coords3d[order[(idx + 1) % 5]],
            }
            used_up = False
            for ex in ring_adj_all[cid]:
                ex_canon = to_canon((nodes[ex]["x"], nodes[ex]["y"]))
                is_up = (ex_canon[1] - c2_canon[1]) < 0.0  # canonical y-down: negative = UP!
                if is_up:
                    used_up = True
                sy = +1.3 if is_up else -1.3
                nbr_3d[ex] = (p[0] + 0.6 * ux, sy, p[2] + 0.6 * uz)
            implicit_h = None
            if len(ring_adj_all[cid]) == 1:
                sy_h = -1.0 if used_up else +1.0
                implicit_h = (p[0] + 0.5 * ux, sy_h, p[2] + 0.5 * uz)
            stars[cid] = {"center": p, "neighbors": nbr_3d, "implicit_h": implicit_h}

        return stars


def _pick_wedge_or_hash_for_cip(
    center_xy: Tuple[float, float],
    nbrs_xy_disp: List[Tuple[str, Tuple[float, float], str]],
    _unused: List[int],
    target_cip: str,
) -> str:
    """Compute whether WedgeBegin or WedgedHashBegin on neighbor[1] (O5) gives target_cip via 2D bond-dirs."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    # Exact 2D bond-dir test (same AssignChiralTypesFromBondDirs semantics used by Gate 1!)
    for candidate_disp in ("WedgeBegin", "WedgedHashBegin"):
        rw = Chem.RWMol()
        c5_i = rw.AddAtom(Chem.Atom(6))
        c4_i = rw.AddAtom(Chem.Atom(6))
        o4_proxy = rw.AddAtom(Chem.Atom(8))
        c4_proxy2 = rw.AddAtom(Chem.Atom(6))
        o5_i = rw.AddAtom(Chem.Atom(8))
        c6_i = rw.AddAtom(Chem.Atom(6))
        o6_i = rw.AddAtom(Chem.Atom(8))
        rw.AddBond(c5_i, c4_i, Chem.BondType.SINGLE)
        rw.AddBond(c4_i, o4_proxy, Chem.BondType.SINGLE)
        rw.AddBond(c4_i, c4_proxy2, Chem.BondType.SINGLE)
        rw.AddBond(c5_i, o5_i, Chem.BondType.SINGLE)
        rw.AddBond(c5_i, c6_i, Chem.BondType.SINGLE)
        rw.AddBond(c6_i, o6_i, Chem.BondType.SINGLE)
        b_o5 = rw.GetBondBetweenAtoms(c5_i, o5_i)
        b_o5.SetBondDir(Chem.BondDir.BEGINWEDGE if candidate_disp == "WedgeBegin" else Chem.BondDir.BEGINDASH)

        pos = {
            c5_i: (center_xy[0], -center_xy[1], 0.0),
            c4_i: (nbrs_xy_disp[0][1][0], -nbrs_xy_disp[0][1][1], 0.0),
            o5_i: (nbrs_xy_disp[1][1][0], -nbrs_xy_disp[1][1][1], 0.0),
            c6_i: (nbrs_xy_disp[2][1][0], -nbrs_xy_disp[2][1][1], 0.0),
            o4_proxy: (nbrs_xy_disp[0][1][0] + 10.0, -nbrs_xy_disp[0][1][1] + 5.0, 0.0),
            c4_proxy2: (nbrs_xy_disp[0][1][0] + 10.0, -nbrs_xy_disp[0][1][1] - 5.0, 0.0),
            o6_i: (nbrs_xy_disp[2][1][0] - 10.0, -nbrs_xy_disp[2][1][1], 0.0),
        }
        m = rw.GetMol()
        cf = Chem.Conformer(m.GetNumAtoms())
        for k, pt in pos.items():
            cf.SetAtomPosition(k, Point3D(*pt))
        cid_c = m.AddConformer(cf, assignId=True)
        Chem.SanitizeMol(m)
        Chem.AssignChiralTypesFromBondDirs(m, cid_c)
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
        cip = dict(Chem.FindMolChiralCenters(m, includeCIP=True)).get(c5_i)
        if cip == target_cip:
            return candidate_disp
    return "WedgeBegin"


def _pick_wedge_or_hash_for_explicit_h(
    center_xy: Tuple[float, float],
    c4_xy: Tuple[float, float],
    o5_xy: Tuple[float, float],
    c6_xy: Tuple[float, float],
    h_xy: Tuple[float, float],
    target_cip: str,
) -> str:
    """Compute whether WedgeBegin or WedgedHashBegin on (C5 -> explicit H) gives target_cip via 2D bond-dirs."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    for candidate_disp in ("WedgeBegin", "WedgedHashBegin"):
        rw = Chem.RWMol()
        c5_i = rw.AddAtom(Chem.Atom(6))
        c4_i = rw.AddAtom(Chem.Atom(6))
        o4_proxy = rw.AddAtom(Chem.Atom(8))
        c4_proxy2 = rw.AddAtom(Chem.Atom(6))
        o5_i = rw.AddAtom(Chem.Atom(8))
        c6_i = rw.AddAtom(Chem.Atom(6))
        o6_i = rw.AddAtom(Chem.Atom(8))
        h5_i = rw.AddAtom(Chem.Atom(1))
        rw.AddBond(c5_i, c4_i, Chem.BondType.SINGLE)
        rw.AddBond(c4_i, o4_proxy, Chem.BondType.SINGLE)
        rw.AddBond(c4_i, c4_proxy2, Chem.BondType.SINGLE)
        rw.AddBond(c5_i, o5_i, Chem.BondType.SINGLE)
        rw.AddBond(c5_i, c6_i, Chem.BondType.SINGLE)
        rw.AddBond(c6_i, o6_i, Chem.BondType.SINGLE)
        rw.AddBond(c5_i, h5_i, Chem.BondType.SINGLE)
        b_h5 = rw.GetBondBetweenAtoms(c5_i, h5_i)
        b_h5.SetBondDir(Chem.BondDir.BEGINWEDGE if candidate_disp == "WedgeBegin" else Chem.BondDir.BEGINDASH)

        pos = {
            c5_i: (center_xy[0], -center_xy[1], 0.0),
            c4_i: (c4_xy[0], -c4_xy[1], 0.0),
            o5_i: (o5_xy[0], -o5_xy[1], 0.0),
            c6_i: (c6_xy[0], -c6_xy[1], 0.0),
            h5_i: (h_xy[0], -h_xy[1], 0.0),
            o4_proxy: (c4_xy[0] + 10.0, -c4_xy[1] + 5.0, 0.0),
            c4_proxy2: (c4_xy[0] + 10.0, -c4_xy[1] - 5.0, 0.0),
            o6_i: (c6_xy[0] - 10.0, -c6_xy[1], 0.0),
        }
        m = rw.GetMol()
        cf = Chem.Conformer(m.GetNumAtoms())
        for k, pt in pos.items():
            cf.SetAtomPosition(k, Point3D(*pt))
        cid_c = m.AddConformer(cf, assignId=True)
        Chem.SanitizeMol(m)
        Chem.AssignChiralTypesFromBondDirs(m, cid_c)
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
        cip = dict(Chem.FindMolChiralCenters(m, includeCIP=True)).get(c5_i)
        if cip == target_cip:
            return candidate_disp
    return "WedgeBegin"
