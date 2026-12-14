"""Discrete pose-seed extraction, inheritance, and programmatic clone+edits compiler.

Implements "Correctness by Construction" pose inheritance: instead of copying raw 2D
coordinates across stereochemically changed sites, `PoseSeed` transfers discrete
assembly decisions (scaffold template, ring view, C6 rotamer, alkyne direction,
superatom fold choices, glycosidic dihedral/wing angles, and quantized core angle)
while always building changed reaction sites from the target ChemIR's true 3D stereo.
"""

from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field, replace as _dc_replace
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from rdkit import Chem
from rdkit.Chem import rdFMCS
from rdkit.Geometry import Point3D

from ..core.ir import (
    AtomIR,
    BondIR,
    ChemIR,
    DisplayIntent,
    MotifTagIR,
    StereoIR,
    _element_z,
    _perm_parity,
    ir_to_rdkit,
    verify_ir,
)
from ..core.sugar_truth import (
    SUGAR_TRUTH_TABLE,
    _GENERIC_TOKEN_PREFIX,
    _load_abbr_smiles_map,
    _resolve_generic_label,
    _sub_smiles_for_name,
    _tet_dirs_at_ring_vertex,
    anomeric_is_up,
)
from ..scaffolds import default_scaffold_registry
from ..scaffolds.pyranose_chair import (
    PyranoseChairPlugin,
    _ir_to_proxy_rdkit,
)
from ..scaffolds.templates import (
    CHAIR_1C4_REL,
    CHAIR_4C1_REL,
    HALF_CHAIR_4H5_REL,
    HALF_CHAIR_5H4_REL,
    OXO_HALF_CHAIR_3H4_REL,
    OXO_HALF_CHAIR_4H3_REL,
    PYRANOSE_OXO_3H4_SIDEON_REL,
    PYRANOSE_OXO_4E_ENVELOPE_REL,
    PYRANOSE_OXO_4H3_SIDEON_REL,
    PYRANOSE_OXO_B25_BOAT_REL,
    PYRANOSE_OXO_CHAIR_1C4_REL,
    PYRANOSE_OXO_CHAIR_4C1_REL,
)
from .models import AssembledMolecule


_DEFAULT_HERO_BOND_COLOR = "#6A6199"

_EXTRA_GROUP_SHORTHANDS: Dict[str, str] = {
    "SH": "[*]S",
    "CH3": "[*]C",
    "CF3": "[*]C(F)(F)F",
    "CCl3": "[*]C(Cl)(Cl)Cl",
    "NO2": "[*][N+](=O)[O-]",
    "CN": "[*]C#N",
    "N3": "[*]N=[N+]=[N-]",
    "OH": "[*]O",
    "NH2": "[*]N",
    "F": "[*]F",
    "Cl": "[*]Cl",
    "Br": "[*]Br",
    "I": "[*]I",
    "H": "[*][H]",
    "CO2H": "[*]C(=O)O",
    "COOH": "[*]C(=O)O",
    "CO2Me": "[*]C(=O)OC",
    "CO2Et": "[*]C(=O)OCC",
    "OPr": "[*]OCCC",
    "OiPr": "[*]OC(C)C",
    "OtBu": "[*]OC(C)(C)C",
    "OPh": "[*]Oc1ccccc1",
}

_HETERO_ELEMENTS = frozenset({"O", "N", "S", "F", "Cl", "Br", "I", "Se", "P"})

_VALID_JUSTIFICATIONS = {
    "left": "Left",
    "right": "Right",
    "center": "Center",
}


@dataclass
class PoseSeed:
    """Discrete assembly decisions extracted from an already-assembled anchor molecule."""

    scaffold_template: Optional[str] = None  # e.g. "chair_4C1", "chair_1C4", "furanose_haworth", "4H3"
    ring_xflip: bool = False
    c6_rotamer: Optional[str] = None  # "left_180" | "upright_-28" | None
    alkyne_dir: Optional[str] = None  # "up" | "down" | None
    superatom_folds: Set[str] = field(default_factory=set)
    glycosidic_dihedral_deg: Optional[float] = None
    glycosidic_wing_deg: Optional[float] = None
    core_angle_deg_30: Optional[int] = None  # discrete k * 30 deg orientation of primary ring core
    source_smiles: Optional[str] = None
    scaffold_plugin: Optional[str] = None  # "pyranose" | "furanose" | None
    c6_compact: bool = False
    from_clone: bool = False


def _heavy_atom_count(mol: Chem.Mol) -> int:
    return sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)


def _find_simple_cycles_from_adj(adj: Dict[str, List[str]], length: int) -> List[List[str]]:
    found: Set[Tuple[str, ...]] = set()
    cycles: List[List[str]] = []

    def _dfs(start: str, path: List[str]) -> None:
        cur = path[-1]
        if len(path) == length:
            if start in adj.get(cur, ()):
                key = tuple(sorted(path))
                if key not in found:
                    found.add(key)
                    cycles.append(list(path))
            return
        for nxt in adj.get(cur, ()):
            if nxt not in path and nxt >= start:
                _dfs(start, path + [nxt])

    for nid in sorted(adj.keys()):
        _dfs(nid, [nid])
    return cycles


def measure_core_angle_deg_30(
    nodes: Dict[str, Dict[str, Any]],
    bonds: Sequence[Dict[str, Any]],
) -> Optional[int]:
    """Measure discrete k * 30 deg orientation of the primary cyclic core from assembled 2D nodes."""
    if not nodes or not bonds:
        return None
    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    b_ord: Dict[Tuple[str, str], float] = {}
    for bd in bonds:
        u, v = bd["b"], bd["e"]
        if u in adj and v in adj:
            if v not in adj[u]:
                adj[u].append(v)
            if u not in adj[v]:
                adj[v].append(u)
            bo = float(bd.get("order", 1.0) or 1.0)
            b_ord[(u, v)] = bo
            b_ord[(v, u)] = bo

    # Pick primary ring: prefer aromatic 6-ring, then any 6-ring, then 5-ring, then 7/4-ring
    chosen_ring: Optional[List[str]] = None
    best_rank: Tuple[int, int, int] = (-1, -1, -1)
    for clen, size_pref in ((6, 4), (5, 3), (7, 2), (4, 1)):
        for cyc in _find_simple_cycles_from_adj(adj, clen):
            dbl_cnt = sum(
                1 for k in range(clen) if b_ord.get((cyc[k], cyc[(k + 1) % clen]), 1.0) >= 1.4
            )
            is_arom = 1 if (clen == 6 and dbl_cnt >= 3) or (clen == 5 and dbl_cnt >= 2) else 0
            het_cnt = sum(1 for a in cyc if int(nodes[a].get("element", 6)) != 6)
            rank = (size_pref, is_arom, het_cnt)
            if rank > best_rank:
                best_rank = rank
                chosen_ring = cyc

    if not chosen_ring:
        return None

    pts = [(float(nodes[a]["x"]), float(nodes[a]["y"])) for a in chosen_ring]
    cx = sum(p[0] for p in pts) / len(pts)
    cy = sum(p[1] for p in pts) / len(pts)

    # Anchor angle: centroid -> heteroatom (if unique) else highest-degree ring atom else canonical edge 0->1
    anchor_id = None
    hets = [a for a in chosen_ring if int(nodes[a].get("element", 6)) != 6]
    if len(hets) == 1:
        anchor_id = hets[0]
    else:
        max_deg = max(len(adj[a]) for a in chosen_ring)
        top_deg = [a for a in chosen_ring if len(adj[a]) == max_deg]
        if len(top_deg) == 1:
            anchor_id = top_deg[0]

    if anchor_id is not None:
        vx = float(nodes[anchor_id]["x"]) - cx
        vy = float(nodes[anchor_id]["y"]) - cy
    else:
        # Use ring edge direction of first vertex pair (quantized mod 60 deg for regular benzene)
        vx = pts[1][0] - pts[0][0]
        vy = pts[1][1] - pts[0][1]
    if math.hypot(vx, vy) < 1e-6:
        return None
    raw_deg = math.degrees(math.atan2(vy, vx))
    q_deg = int(round(raw_deg / 30.0) * 30) % 360
    return q_deg


def _fit_pyranose_template_name(
    nodes: Dict[str, Dict[str, Any]],
    bonds: Sequence[Dict[str, Any]],
    amap: Dict[str, str],
    is_xflip: bool,
) -> str:
    roles = ("O5", "C1", "C2", "C3", "C4", "C5")
    if not all(r in amap and amap[r] in nodes for r in roles):
        return "chair_4C1"
    bmap: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for bd in bonds:
        bmap[(bd["b"], bd["e"])] = bd
        bmap[(bd["e"], bd["b"])] = bd
    o5, c1, c2 = amap["O5"], amap["C1"], amap["C2"]
    is_glycal = float(bmap.get((c1, c2), {}).get("order", 1.0)) >= 2.0
    is_oxo = (not is_glycal) and float(bmap.get((o5, c1), {}).get("order", 1.0)) >= 2.0

    pts2d = {
        r: (
            float(nodes[amap[r]]["x"]),
            -float(nodes[amap[r]]["y"]) if is_xflip else float(nodes[amap[r]]["y"]),
        )
        for r in roles
    }
    cx = sum(pts2d[r][0] for r in roles) / 6.0
    cy = sum(pts2d[r][1] for r in roles) / 6.0
    obs_c = [(pts2d[r][0] - cx, pts2d[r][1] - cy) for r in roles]
    r_obs = math.sqrt(sum(px * px + py * py for px, py in obs_c) / 6.0) or 1.0
    obs_n = [(px / r_obs, py / r_obs) for px, py in obs_c]

    def _fit_err(tpl: Dict[str, Tuple[float, float]]) -> float:
        tx = sum(tpl[r][0] for r in roles) / 6.0
        ty = sum(tpl[r][1] for r in roles) / 6.0
        tq = [(tpl[r][0] - tx, tpl[r][1] - ty) for r in roles]
        rt = math.sqrt(sum(qx * qx + qy * qy for qx, qy in tq) / 6.0) or 1.0
        qn = [(qx / rt, qy / rt) for qx, qy in tq]
        num = sum(p[0] * q[1] - p[1] * q[0] for p, q in zip(obs_n, qn))
        den = sum(p[0] * q[0] + p[1] * q[1] for p, q in zip(obs_n, qn))
        rot = math.atan2(num, den)
        cr, sr = math.cos(rot), math.sin(rot)
        return sum(
            (cr * p[0] - sr * p[1] - q[0]) ** 2 + (sr * p[0] + cr * p[1] - q[1]) ** 2
            for p, q in zip(obs_n, qn)
        )

    if is_oxo:
        cands = (
            ("chair_4C1", PYRANOSE_OXO_CHAIR_4C1_REL),
            ("chair_1C4", PYRANOSE_OXO_CHAIR_1C4_REL),
            ("4H3", OXO_HALF_CHAIR_4H3_REL),
            ("3H4", OXO_HALF_CHAIR_3H4_REL),
            ("4E", PYRANOSE_OXO_4E_ENVELOPE_REL),
            ("B25", PYRANOSE_OXO_B25_BOAT_REL),
            ("4H3_sideon", PYRANOSE_OXO_4H3_SIDEON_REL),
            ("3H4_sideon", PYRANOSE_OXO_3H4_SIDEON_REL),
        )
        return min(cands, key=lambda item: _fit_err(item[1]))[0]
    if is_glycal:
        return "4H5" if _fit_err(HALF_CHAIR_4H5_REL) <= _fit_err(HALF_CHAIR_5H4_REL) else "5H4"
    return "chair_4C1" if _fit_err(CHAIR_4C1_REL) <= _fit_err(CHAIR_1C4_REL) else "chair_1C4"


def _detect_unfolded_abz_alkyne_dir(
    nodes: Dict[str, Dict[str, Any]],
    bonds: Sequence[Dict[str, Any]],
) -> Optional[str]:
    """Detect whether an unfolded ortho-alkynylbenzoate (ABz) points UP or DOWN relative to its aryl ring."""
    if not nodes or not bonds:
        return None
    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    b_ord: Dict[Tuple[str, str], float] = {}
    for bd in bonds:
        u, v = bd["b"], bd["e"]
        if u in adj and v in adj:
            if v not in adj[u]:
                adj[u].append(v)
            if u not in adj[v]:
                adj[v].append(u)
            bo = float(bd.get("order", 1.0) or 1.0)
            b_ord[(u, v)] = bo
            b_ord[(v, u)] = bo

    # Estimate bond_len from median drawn bond length
    bl_vals = sorted(
        math.hypot(float(nodes[bd["b"]]["x"]) - float(nodes[bd["e"]]["x"]), float(nodes[bd["b"]]["y"]) - float(nodes[bd["e"]]["y"]))
        for bd in bonds
        if bd["b"] in nodes and bd["e"] in nodes
    )
    bond_len = bl_vals[len(bl_vals) // 2] if bl_vals else 25.2

    def _el(nid: str) -> int:
        return int(nodes[nid].get("element", 0) or 0)

    def _is_frag(nid: str) -> bool:
        return nodes[nid].get("node_type") == "Fragment"

    def _find_aryl_six(c_ipso: str, blocked: str) -> Optional[List[str]]:
        found: Optional[List[str]] = None

        def _dfs(path: List[str]) -> None:
            nonlocal found
            if found is not None:
                return
            cur = path[-1]
            if len(path) == 6:
                if c_ipso in adj.get(cur, ()):
                    dbl_c = sum(1 for k in range(6) if b_ord.get((path[k], path[(k + 1) % 6]), 1.0) >= 1.4)
                    if dbl_c >= 2:
                        found = list(path)
                return
            for nb in adj.get(cur, ()):
                if nb == blocked or nb in path or _is_frag(nb) or _el(nb) != 6:
                    continue
                _dfs(path + [nb])

        _dfs([c_ipso])
        return found

    for c_acyl in sorted(nodes.keys()):
        if _is_frag(c_acyl) or _el(c_acyl) != 6:
            continue
        nbs = adj.get(c_acyl, [])
        if len(nbs) != 3:
            continue
        o_dbls = [n for n in nbs if (not _is_frag(n)) and _el(n) == 8 and abs(b_ord.get((c_acyl, n), 1.0) - 2.0) < 0.2 and len(adj[n]) == 1]
        o_ests = [n for n in nbs if (not _is_frag(n)) and _el(n) == 8 and abs(b_ord.get((c_acyl, n), 1.0) - 1.0) < 0.2 and len(adj[n]) == 2]
        c_ipsos = [n for n in nbs if (not _is_frag(n)) and _el(n) == 6 and abs(b_ord.get((c_acyl, n), 1.0) - 1.0) < 0.2]
        if len(o_dbls) != 1 or len(o_ests) != 1 or len(c_ipsos) != 1:
            continue
        ph_ring = _find_aryl_six(c_ipsos[0], c_acyl)
        if ph_ring is None:
            continue
        ph_set = set(ph_ring)
        for c_o in (ph_ring[1], ph_ring[5]):
            for nb_o in adj.get(c_o, ()):
                if nb_o in ph_set or _is_frag(nb_o) or _el(nb_o) != 6:
                    continue
                for nb_a in adj.get(nb_o, ()):
                    if nb_a != c_o and b_ord.get((nb_o, nb_a), 1.0) >= 2.8:
                        y_ph = sum(float(nodes[a]["y"]) for a in ph_ring) / 6.0
                        y_alk = 0.5 * (float(nodes[nb_o]["y"]) + float(nodes[nb_a]["y"]))
                        if (y_ph - y_alk) > 0.10 * bond_len:
                            return "up"
                        if (y_alk - y_ph) > 0.10 * bond_len:
                            return "down"
    return None


def extract_pose_seed(
    mol_asm: AssembledMolecule,
    chem_ir: Optional[ChemIR] = None,
) -> PoseSeed:
    """Extract discrete layout choices from an already-assembled anchor molecule."""
    ir = chem_ir if chem_ir is not None else mol_asm.ir
    nodes = mol_asm.nodes or {}
    bonds = mol_asm.bonds or []

    # 1. Source SMILES
    source_smiles: Optional[str] = None
    if ir is not None:
        source_smiles = (ir.identity or {}).get("smiles") or (ir.provenance or {}).get("smiles")
        if not source_smiles:
            try:
                m_src, _ = _ir_to_proxy_rdkit(ir)
                source_smiles = Chem.MolToSmiles(m_src, isomericSmiles=True)
            except Exception:
                source_smiles = None

    # 2. Folded superatom labels
    superatom_folds: Set[str] = set()
    for nd in nodes.values():
        if nd.get("node_type") == "Fragment" and isinstance(nd.get("fragment_data"), dict):
            lbl = str(nd["fragment_data"].get("label") or "").strip()
            if lbl:
                superatom_folds.add(lbl)

    # 3. Scaffold matches
    matches = list(getattr(mol_asm, "scaffold_matches", None) or [])
    if not matches and ir is not None:
        try:
            matches = [m for _, m in default_scaffold_registry().match_all(ir)]
        except Exception:
            matches = []

    adj_n: Dict[str, List[str]] = {nid: [] for nid in nodes}
    bmap_n: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for bd in bonds:
        u, v = bd["b"], bd["e"]
        if u in adj_n and v in adj_n:
            adj_n[u].append(v)
            adj_n[v].append(u)
            bmap_n[(u, v)] = bd
            bmap_n[(v, u)] = bd

    sugar_matches = [m for m in matches if getattr(m, "plugin_name", None) in ("pyranose", "furanose")]
    primary_match = None
    for pref_plug in ("pyranose", "furanose"):
        for m in sugar_matches:
            if m.plugin_name == pref_plug:
                primary_match = m
                break
        if primary_match is not None:
            break

    scaffold_template: Optional[str] = None
    scaffold_plugin: Optional[str] = None
    ring_xflip = False
    c6_rotamer: Optional[str] = None
    c6_compact = False

    if primary_match is not None:
        scaffold_plugin = str(primary_match.plugin_name)
        amap = primary_match.atom_map or {}
        if scaffold_plugin == "pyranose":
            o5_id = amap.get("O5")
            c5_id = amap.get("C5")
            if o5_id and c5_id:
                o5c5_disp = str(bmap_n.get((o5_id, c5_id), {}).get("display") or "").lower()
                if o5c5_disp == "bold" or (primary_match.params or {}).get("view") == "x_flip":
                    ring_xflip = True
            scaffold_template = _fit_pyranose_template_name(nodes, bonds, amap, ring_xflip)

            # Measure C6->O6 rotamer directly from assembled coordinates
            c6_id = amap.get("C6")
            ring_set = set(primary_match.core_atom_ids)
            if c5_id and c6_id and c5_id in nodes and c6_id in nodes:
                c6_exos = [nb for nb in adj_n.get(c6_id, []) if nb != c5_id and nb not in ring_set]
                if len(c6_exos) == 1:
                    c6_sub = c6_exos[0]
                    dx6 = float(nodes[c6_sub]["x"]) - float(nodes[c6_id]["x"])
                    dy6 = float(nodes[c6_sub]["y"]) - float(nodes[c6_id]["y"])
                    d6 = math.hypot(dx6, dy6)
                    if d6 > 1e-4:
                        ang6 = math.degrees(math.atan2(dy6, dx6))
                        if dx6 < -0.30 * d6 and abs(dy6) < 0.65 * d6:
                            c6_rotamer = "left_180"
                        elif dx6 > +0.30 * d6 or abs(ang6 - (-28.0 if not ring_xflip else +28.0)) < 42.0:
                            c6_rotamer = "upright_-28"
                            # Detect compact C5->C6 placement (-112 deg, 0.86 BL) vs standard (-102 deg, 1.0 BL)
                            dx56 = float(nodes[c6_id]["x"]) - float(nodes[c5_id]["x"])
                            dy56 = float(nodes[c6_id]["y"]) - float(nodes[c5_id]["y"])
                            if math.hypot(dx56, dy56) > 1e-4:
                                ang56 = math.degrees(math.atan2(dy56, dx56))
                                if (not ring_xflip) and (-125.0 <= ang56 <= -107.0):
                                    c6_compact = True
                        elif scaffold_template == "chair_1C4":
                            c6_rotamer = "upright_-28" if abs(dy6) > 0.45 * d6 else "left_180"
        elif scaffold_plugin == "furanose":
            c1_id = amap.get("C1")
            c4_id = amap.get("C4")
            if c1_id in nodes and c4_id in nodes and float(nodes[c1_id]["x"]) < float(nodes[c4_id]["x"]):
                scaffold_template = "furanose_left_anomer"
            else:
                scaffold_template = "furanose_haworth"

    # 4. Unfolded ABz alkyne direction
    alkyne_dir = _detect_unfolded_abz_alkyne_dir(nodes, bonds)

    # 5. Glycosidic dihedral & wing angles for multi-sugar assemblies
    glycosidic_dihedral_deg: Optional[float] = None
    glycosidic_wing_deg: Optional[float] = None
    if len(sugar_matches) >= 2:
        core_owner: Dict[str, int] = {}
        for s_idx, sm in enumerate(sugar_matches):
            for cid in sm.core_atom_ids:
                core_owner[cid] = s_idx
            c6_sm = (sm.atom_map or {}).get("C6")
            if c6_sm:
                core_owner[c6_sm] = s_idx
        for nid in sorted(nodes.keys()):
            if nid in core_owner:
                continue
            touched = [(core_owner[nb], nb) for nb in adj_n.get(nid, []) if nb in core_owner]
            if len(touched) >= 2 and touched[0][0] != touched[1][0]:
                (i0, a0), (i1, a1) = touched[0], touched[1]
                c1_0 = (sugar_matches[i0].atom_map or {}).get("C1")
                c1_1 = (sugar_matches[i1].atom_map or {}).get("C1")
                if a1 == c1_1 and a0 != c1_0:
                    c_don, c_acc = a1, a0
                else:
                    c_don, c_acc = a0, a1
                p_br = (float(nodes[nid]["x"]), float(nodes[nid]["y"]))
                p_don = (float(nodes[c_don]["x"]), float(nodes[c_don]["y"]))
                p_acc = (float(nodes[c_acc]["x"]), float(nodes[c_acc]["y"]))
                vd = (p_br[0] - p_don[0], p_br[1] - p_don[1])
                va = (p_br[0] - p_acc[0], p_br[1] - p_acc[1])
                nd_v = math.hypot(*vd) or 1.0
                na_v = math.hypot(*va) or 1.0
                glycosidic_dihedral_deg = round(math.degrees(math.atan2(vd[1], vd[0])), 2)
                cos_w = max(-1.0, min(1.0, ((-vd[0]) * (-va[0]) + (-vd[1]) * (-va[1])) / (nd_v * na_v)))
                glycosidic_wing_deg = round(math.degrees(math.acos(cos_w)), 2)
                break

    # 6. Quantized 30-deg core orientation (primarily for non-sugar aromatic/cyclic cores)
    core_angle_deg_30 = measure_core_angle_deg_30(nodes, bonds)

    return PoseSeed(
        scaffold_template=scaffold_template,
        ring_xflip=ring_xflip,
        c6_rotamer=c6_rotamer,
        alkyne_dir=alkyne_dir,
        superatom_folds=superatom_folds,
        glycosidic_dihedral_deg=glycosidic_dihedral_deg,
        glycosidic_wing_deg=glycosidic_wing_deg,
        core_angle_deg_30=core_angle_deg_30,
        source_smiles=source_smiles,
        scaffold_plugin=scaffold_plugin,
        c6_compact=c6_compact,
    )


def seeds_match_core(
    seed: Optional[PoseSeed],
    target_ir: ChemIR,
    min_overlap: float = 0.50,
) -> bool:
    """Return True only when seed and target_ir genuinely share a common ring/scaffold core."""
    if seed is None or target_ir is None:
        return False
    if seed.from_clone:
        return True

    reg = default_scaffold_registry()
    target_hits = reg.match_all(target_ir)
    target_sugar_plugins = {
        m.plugin_name for _, m in target_hits if m.plugin_name in ("pyranose", "furanose")
    }

    if seed.scaffold_plugin in ("pyranose", "furanose"):
        if seed.scaffold_plugin in target_sugar_plugins:
            return True
        if target_sugar_plugins:
            return False
        # Allow pyranose seed -> bare THP/lactone target only if MCS includes an O-containing 6-ring
        if seed.scaffold_plugin != "pyranose" or not seed.source_smiles:
            return False
    elif target_sugar_plugins:
        # Non-sugar seed should not transfer to a sugar scaffold
        return False

    if not seed.source_smiles:
        return False
    try:
        m_src = Chem.MolFromSmiles(seed.source_smiles)
        if m_src is None:
            return False
        m_tgt, _ = _ir_to_proxy_rdkit(target_ir)
    except Exception:
        return False

    n_src = _heavy_atom_count(m_src)
    n_tgt = _heavy_atom_count(m_tgt)
    n_min = min(n_src, n_tgt)
    n_max = max(n_src, n_tgt)
    if n_min < 5:
        return False

    try:
        mcs = rdFMCS.FindMCS(
            [m_src, m_tgt],
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
            atomCompare=rdFMCS.AtomCompare.CompareElements,
            bondCompare=rdFMCS.BondCompare.CompareAny,
            timeout=1,
        )
    except Exception:
        return False

    if mcs.canceled or not mcs.smartsString or mcs.numBonds < 1:
        return False
    if mcs.numAtoms < max(5, int(math.ceil(min_overlap * float(n_min)))):
        return False
    # Guard against a small 6-atom aromatic reagent matching a peripheral benzyl/phenyl protecting group
    if seed.scaffold_plugin is None and (mcs.numAtoms / float(max(1, n_max))) < 0.25:
        return False

    q_mol = Chem.MolFromSmarts(mcs.smartsString)
    if q_mol is None:
        return False
    match_src = m_src.GetSubstructMatch(q_mol)
    if not match_src:
        return False
    mset = set(match_src)
    has_ring_bond = any(
        b.IsInRing() and b.GetBeginAtomIdx() in mset and b.GetEndAtomIdx() in mset
        for b in m_src.GetBonds()
    )
    if not has_ring_bond:
        return False
    if seed.scaffold_plugin == "pyranose":
        # Require at least one 6-ring containing oxygen inside the matched MCS
        has_pyr_ring = any(
            len(ring) == 6
            and set(ring) <= mset
            and any(m_src.GetAtomWithIdx(ix).GetAtomicNum() == 8 for ix in ring)
            for ring in m_src.GetRingInfo().AtomRings()
        )
        return has_pyr_ring
    return True


def _target_pyranose_natural_conformer(target_ir: ChemIR) -> Tuple[Optional[str], bool]:
    """Return (natural_conformer '4C1'|'1C4'|None, is_oxocarbenium) for target_ir's primary pyranose."""
    hits = default_scaffold_registry().match_all(target_ir)
    pyr = next((m for _, m in hits if m.plugin_name == "pyranose"), None)
    if pyr is None:
        return None, False
    amap = pyr.atom_map or {}
    o5, c1 = amap.get("O5"), amap.get("C1")
    is_oxo = bool((pyr.params or {}).get("oxocarbenium")) or any(
        float(b.order or 1.0) >= 2.0 and {b.a, b.b} == {o5, c1}
        for b in target_ir.bonds
    )
    conf = str((pyr.params or {}).get("conformer") or "4C1").upper()
    if conf in ("1C4", "2C5", "3H4", "5H4"):
        return "1C4", is_oxo
    return "4C1", is_oxo


def apply_pose_seed_to_intent(
    seed: Optional[PoseSeed],
    target_ir: ChemIR,
    target_intent: DisplayIntent,
) -> DisplayIntent:
    """Return a shallow-copied DisplayIntent enriched ONLY with non-overridden discrete PoseSeed choices."""
    out = _dc_replace(
        target_intent,
        abbreviate=copy.deepcopy(dict(target_intent.abbreviate or {})),
        orientations=copy.deepcopy(dict(target_intent.orientations or {})),
        highlights=list(target_intent.highlights or []),
        annotations=list(target_intent.annotations or []),
        face_toward=list(target_intent.face_toward or []),
        balls=list(target_intent.balls or []),
        substituent_spheres=list(target_intent.substituent_spheres or []),
        scene=dict(target_intent.scene or {"kind": "single", "per_row": 4, "arrows": []}),
    )
    if getattr(target_intent, "inherit_pose", None) is False:
        return out
    if seed is None or not seeds_match_core(seed, target_ir):
        return out

    # Inherit scaffold conformer only when caller did not explicitly specify conformer/oxocarbenium_conformer
    if out.conformer is None and out.oxocarbenium_conformer is None and seed.scaffold_template:
        st_low = seed.scaffold_template.strip().lower()
        if st_low in ("chair_4c1", "chair_1c4", "4c1", "1c4"):
            seed_is_1c4 = "1c4" in st_low
            nat_conf, is_oxo = _target_pyranose_natural_conformer(target_ir)
            if seed.from_clone or nat_conf is None:
                out.conformer = seed.scaffold_template
            elif (nat_conf == "1C4") == seed_is_1c4:
                # Same series/chair chirality (including D-donor -> D-oxocarbenium!) -> inherit cleanly
                out.conformer = seed.scaffold_template
        elif seed.from_clone and st_low in ("4h3", "3h4", "4e", "b25", "4h3_sideon", "3h4_sideon"):
            out.conformer = seed.scaffold_template

    # Inherit alkyne_dir only when not explicitly overridden and not force-folded as OABz
    force_abbr = out.abbreviate.get("force_abbreviate") or {}
    if out.alkyne_dir is None and seed.alkyne_dir in ("up", "down") and force_abbr.get("OABz") is not True:
        out.alkyne_dir = seed.alkyne_dir

    # Attach seed cleanly for mol_assembler to honor c6_rotamer, ring_xflip, glycosidic angles, core_angle_deg_30
    out._pose_seed = seed
    return out


# ---------------------------------------------------------------------------
# Explicit clone: <id> + declarative local edits compiler
# ---------------------------------------------------------------------------

def _deep_copy_ir(ir: ChemIR) -> ChemIR:
    return ChemIR(
        atoms=[AtomIR(**a.to_dict()) for a in ir.atoms],
        bonds=[
            BondIR(
                id=b.id,
                a=b.a,
                b=b.b,
                kind=b.kind,
                order=b.order,
                double_position=b.double_position,
                display=b.display,
            )
            for b in ir.bonds
        ],
        stereo=[
            StereoIR(
                kind=s.kind,
                atoms=list(s.atoms),
                value=s.value,
                source=s.source,
                params=copy.deepcopy(dict(s.params or {})),
            )
            for s in ir.stereo
        ],
        groups=[copy.deepcopy(g) for g in ir.groups],
        motifs=[
            MotifTagIR(
                plugin=m.plugin,
                atom_map=dict(m.atom_map),
                params=copy.deepcopy(dict(m.params or {})),
            )
            for m in ir.motifs
        ],
        identity=copy.deepcopy(dict(ir.identity or {})),
        issues=[],
        provenance=copy.deepcopy(dict(ir.provenance or {})),
    )


def _ensure_sugar_motifs(ir: ChemIR) -> List[MotifTagIR]:
    """Return ir.motifs, populating auto-detected pyranose/furanose maps if source_ir came from SMILES."""
    if ir.motifs:
        for mt in ir.motifs:
            if isinstance(mt.params, dict):
                mt.params.pop("exo_up_by_id", None)
        return ir.motifs
    hits = default_scaffold_registry().match_all(ir)
    auto_motifs: List[MotifTagIR] = []
    for _, m in hits:
        if m.plugin_name in ("pyranose", "furanose"):
            clean_params = copy.deepcopy(dict(m.params or {}))
            clean_params.pop("exo_up_by_id", None)
            auto_motifs.append(
                MotifTagIR(
                    plugin=m.plugin_name,
                    atom_map=dict(m.atom_map),
                    params=clean_params,
                )
            )
    return auto_motifs


def _resolve_site_atom_id(
    ir: ChemIR,
    site_ref: Any,
    motifs: Sequence[MotifTagIR],
) -> Tuple[str, Optional[MotifTagIR], Optional[str]]:
    """Resolve site reference ('C1', 'O5', 'r1.C1', atom id, or int index) -> (atom_id, motif, role_name)."""
    if isinstance(site_ref, int) and not isinstance(site_ref, bool):
        if 0 <= site_ref < len(ir.atoms):
            aid = ir.atoms[site_ref].id
            for mt in motifs:
                for rn, mapped in mt.atom_map.items():
                    if mapped == aid:
                        return aid, mt, rn
            return aid, None, None
        raise ValueError(f"Atom index {site_ref} out of range (0..{len(ir.atoms) - 1}).")

    s = str(site_ref or "").strip()
    if not s:
        raise ValueError("Empty site reference in clone edit.")

    # Direct residue.role lookup (e.g. 'r1.C1')
    if "." in s:
        res_k, role_k = s.split(".", 1)
        role_u = role_k.strip().upper()
        for mt in motifs:
            if str((mt.params or {}).get("residue_id", "")) == res_k.strip():
                for rn, mapped in mt.atom_map.items():
                    if rn.upper() == role_u:
                        return mapped, mt, rn

    # Role lookup across motifs (case-insensitive: 'c1' -> 'C1', 'o5' -> 'O5')
    s_up = s.upper()
    for mt in motifs:
        for rn, mapped in mt.atom_map.items():
            if rn.upper() == s_up:
                return mapped, mt, rn

    # Exact AtomIR.id lookup
    for a in ir.atoms:
        if a.id == s:
            for mt in motifs:
                for rn, mapped in mt.atom_map.items():
                    if mapped == a.id:
                        return a.id, mt, rn
            return a.id, None, None

    # Integer string fallback
    if s.isdigit():
        idx = int(s)
        if 0 <= idx < len(ir.atoms):
            return _resolve_site_atom_id(ir, idx, motifs)

    raise ValueError(f"Unknown site reference {site_ref!r} in clone edit.")


def _resolve_group_to_star_smiles(group: str, abbr_map: Dict[str, str]) -> str:
    """Resolve shorthand ('OMe', 'OABz', 'OPG', 'OR\\'', 'F', 'SPh') or SMILES ('OC', 'Sc1ccccc1') -> [*] SMILES."""
    s = str(group or "").strip()
    if not s:
        raise ValueError("Empty 'group' in replace_site edit.")
    if "[*]" in s:
        if Chem.MolFromSmiles(s) is None:
            raise ValueError(f"Invalid [*] SMILES group: {group!r}")
        return s
    if s.startswith("*") and len(s) > 1:
        cand = "[*]" + s[1:]
        if Chem.MolFromSmiles(cand) is not None:
            return cand
    if s in abbr_map:
        return abbr_map[s]
    if s in _EXTRA_GROUP_SHORTHANDS:
        return _EXTRA_GROUP_SHORTHANDS[s]
    # Try sugar_truth shorthand & generic label resolver (handles BnO/AcO/OPG/OR'/etc.)
    try:
        return _sub_smiles_for_name(s, abbr_map)
    except ValueError:
        pass
    # Try raw SMILES substituent (e.g. 'OC', 'OC(=O)C', 'Sc1ccccc1', 'OCC(F)(F)F')
    cand_star = "[*]" + s
    if Chem.MolFromSmiles(cand_star) is not None:
        return cand_star
    gen_lbl = _resolve_generic_label(s)
    if gen_lbl is not None:
        return f"{_GENERIC_TOKEN_PREFIX}{gen_lbl}"
    raise ValueError(f"Unsupported replacement group {group!r}: pass a standard shorthand or valid SMILES.")


def _collect_protected_ring_ids(ir: ChemIR, motifs: Sequence[MotifTagIR]) -> Set[str]:
    prot: Set[str] = set()
    for mt in motifs:
        for rn, aid in mt.atom_map.items():
            if rn in ("O5", "O4", "C1", "C2", "C3", "C4", "C5", "C6"):
                prot.add(aid)
    return prot


def _collect_exocyclic_branch(
    ir: ChemIR,
    anchor_id: str,
    start_id: str,
    protected_ring_ids: Set[str],
) -> Optional[Set[str]]:
    """BFS from start_id away from anchor_id; returns branch atom IDs or None if branch re-enters a protected ring."""
    adj: Dict[str, List[str]] = {a.id: [] for a in ir.atoms}
    for b in ir.bonds:
        if b.a in adj and b.b in adj:
            adj[b.a].append(b.b)
            adj[b.b].append(b.a)
    branch: Set[str] = set()
    stack = [start_id]
    while stack:
        cur = stack.pop()
        if cur in branch:
            continue
        if cur in protected_ring_ids and cur != start_id:
            return None
        branch.add(cur)
        for nb in adj.get(cur, ()):
            if cur == start_id and nb == anchor_id:
                continue
            if nb == anchor_id:
                # Cyclic attachment back to anchor (e.g. spiro ring) — still removable as a single spiro branch
                continue
            if nb in protected_ring_ids:
                return None
            if nb not in branch:
                stack.append(nb)
    return branch


def _remove_atoms_from_ir(ir: ChemIR, remove_ids: Set[str], motifs: Sequence[MotifTagIR]) -> None:
    if not remove_ids:
        return
    ir.atoms = [a for a in ir.atoms if a.id not in remove_ids]
    ir.bonds = [b for b in ir.bonds if b.a not in remove_ids and b.b not in remove_ids]
    new_stereo: List[StereoIR] = []
    for st in ir.stereo:
        if any(aid in remove_ids for aid in st.atoms):
            continue
        nbr_ord = (st.params or {}).get("nbr_order")
        if nbr_ord and any(aid in remove_ids for aid in nbr_ord):
            continue
        new_stereo.append(st)
    ir.stereo = new_stereo
    for mt in motifs:
        for rn in list(mt.atom_map.keys()):
            if mt.atom_map[rn] in remove_ids:
                del mt.atom_map[rn]


def _resolve_sugar_series(ir: ChemIR, motif: Optional[MotifTagIR]) -> str:
    """Return 'D' or 'L' series for a sugar motif (falling back to C5/C4 3D orientation)."""
    if motif is None:
        return "D"
    ser = (motif.params or {}).get("series")
    if ser in ("D", "L"):
        return str(ser)
    sugar_name = (motif.params or {}).get("sugar")
    if sugar_name and sugar_name in SUGAR_TRUTH_TABLE:
        return SUGAR_TRUTH_TABLE[sugar_name].series
    if motif.plugin == "pyranose":
        c5_id = motif.atom_map.get("C5")
        c6_id = motif.atom_map.get("C6")
        if c5_id and c6_id:
            try:
                plug = PyranoseChairPlugin()
                matches = plug.match(ir)
                for m in matches:
                    if m.atom_map.get("C5") == c5_id:
                        exo_up = plug._resolve_exo_up_map(ir, m)
                        if c6_id in exo_up:
                            return "D" if exo_up[c6_id] else "L"
            except Exception:
                pass
    return "D"


def _stereo_spec_to_is_up(
    stereo_str: Optional[str],
    motif: Optional[MotifTagIR],
    ir: ChemIR,
) -> Optional[bool]:
    """Convert 'alpha'|'beta'|'up'|'down' into True (UP/+y) or False (DOWN/-y)."""
    if stereo_str is None:
        return None
    s = str(stereo_str).strip().lower()
    if s in ("up", "u"):
        return True
    if s in ("down", "d"):
        return False
    if s in ("alpha", "a", "beta", "b"):
        anomer = "alpha" if s in ("alpha", "a") else "beta"
        if motif is not None:
            sugar_name = (motif.params or {}).get("sugar")
            if sugar_name and sugar_name in SUGAR_TRUTH_TABLE:
                return anomeric_is_up(SUGAR_TRUTH_TABLE[sugar_name], anomer)
        series = _resolve_sugar_series(ir, motif)
        if series == "D":
            return anomer == "beta"
        return anomer == "alpha"
    return None


def _compute_ring_chiral_parity_3d(
    motif: MotifTagIR,
    role: str,
    new_exo_id: str,
    target_is_up: bool,
    other_exo: Optional[Tuple[str, bool]] = None,
) -> Optional[Tuple[str, List[str]]]:
    """Compute exact RDKit ('CW'|'CCW', nbr_order) at a sugar ring carbon using canonical 3D ring geometry."""
    amap = motif.atom_map or {}
    if motif.plugin == "pyranose":
        ring_roles = ["C1", "C2", "C3", "C4", "C5", "O5"]
        if role not in ring_roles or role == "O5":
            return None
        if not all(r in amap for r in ring_roles):
            return None
        d = 1.54
        R = d * math.sqrt(8.0 / 9.0)
        h = R / math.sqrt(32.0)
        coords3d: Dict[str, Tuple[float, float, float]] = {}
        for k, rl in enumerate(ring_roles):
            th = math.radians(k * 60.0)
            y3 = (-1.0 if k % 2 == 0 else 1.0) * h
            coords3d[rl] = (R * math.cos(th), y3, R * math.sin(th))
        idx_r = ring_roles.index(role)
        prev_r = ring_roles[(idx_r - 1) % 6]
        next_r = ring_roles[(idx_r + 1) % 6]
        vu, vd = _tet_dirs_at_ring_vertex(coords3d, ring_roles, idx_r)
        p_c = coords3d[role]
        p_prev = coords3d[prev_r]
        p_next = coords3d[next_r]
        prev_id, next_id = amap[prev_r], amap[next_r]
    elif motif.plugin == "furanose":
        ring_roles = ["O4", "C1", "C2", "C3", "C4"]
        if role not in ring_roles or role == "O4":
            return None
        if not all(r in amap for r in ring_roles):
            return None
        R = 1.54 / (2.0 * math.sin(math.pi / 5.0))
        angs = [270.0, 342.0, 54.0, 126.0, 198.0]
        coords3d = {}
        for rl, deg in zip(ring_roles, angs):
            th = math.radians(deg)
            coords3d[rl] = (R * math.cos(th), 0.0, R * math.sin(th))
        idx_r = ring_roles.index(role)
        prev_r = ring_roles[(idx_r - 1) % 5]
        next_r = ring_roles[(idx_r + 1) % 5]
        p_c = coords3d[role]
        p_prev = coords3d[prev_r]
        p_next = coords3d[next_r]
        rn = math.hypot(p_c[0], p_c[2]) or 1.0
        vu = [0.4 * p_c[0] / rn, 0.9, 0.4 * p_c[2] / rn]
        vd = [0.4 * p_c[0] / rn, -0.9, 0.4 * p_c[2] / rn]
        prev_id, next_id = amap[prev_r], amap[next_r]
    else:
        return None

    rw = Chem.RWMol()
    c_i = rw.AddAtom(Chem.Atom(6))
    p_i = rw.AddAtom(Chem.Atom(8))
    n_i = rw.AddAtom(Chem.Atom(7))
    e_i = rw.AddAtom(Chem.Atom(9))
    rw.AddBond(c_i, p_i, Chem.BondType.SINGLE)
    rw.AddBond(c_i, n_i, Chem.BondType.SINGLE)
    rw.AddBond(c_i, e_i, Chem.BondType.SINGLE)

    v_exo = vu if target_is_up else vd
    v_opp = vd if target_is_up else vu
    pos3: Dict[int, Tuple[float, float, float]] = {
        c_i: p_c,
        p_i: p_prev,
        n_i: p_next,
        e_i: (p_c[0] + 1.48 * v_exo[0], p_c[1] + 1.48 * v_exo[1], p_c[2] + 1.48 * v_exo[2]),
    }

    if other_exo is not None:
        other_id, other_up = other_exo
        o_i = rw.AddAtom(Chem.Atom(17))
        rw.AddBond(c_i, o_i, Chem.BondType.SINGLE)
        v_oth = vu if other_up else vd
        pos3[o_i] = (p_c[0] + 1.48 * v_oth[0], p_c[1] + 1.48 * v_oth[1], p_c[2] + 1.48 * v_oth[2])
        nbr_order = [prev_id, next_id, new_exo_id, other_id]
        mol = rw.GetMol()
        conf = Chem.Conformer(mol.GetNumAtoms())
        for ix, pt in pos3.items():
            conf.SetAtomPosition(ix, Point3D(*pt))
        mol.AddConformer(conf, assignId=True)
        Chem.SanitizeMol(mol)
        Chem.AssignStereochemistryFrom3D(mol)
        tag = mol.GetAtomWithIdx(c_i).GetChiralTag()
    else:
        h_i = rw.AddAtom(Chem.Atom(1))
        rw.AddBond(c_i, h_i, Chem.BondType.SINGLE)
        pos3[h_i] = (p_c[0] + 1.09 * v_opp[0], p_c[1] + 1.09 * v_opp[1], p_c[2] + 1.09 * v_opp[2])
        nbr_order = [prev_id, next_id, new_exo_id]
        mol = rw.GetMol()
        conf = Chem.Conformer(mol.GetNumAtoms())
        for ix, pt in pos3.items():
            conf.SetAtomPosition(ix, Point3D(*pt))
        mol.AddConformer(conf, assignId=True)
        Chem.SanitizeMol(mol)
        Chem.AssignStereochemistryFrom3D(mol)
        # Remove explicit H so the tag matches implicit-H 3-neighbor bond order [prev_id, next_id, new_exo_id]!
        mol_nh = Chem.RemoveHs(mol)
        tag = mol_nh.GetAtomWithIdx(c_i).GetChiralTag()

    if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
        return "CW", nbr_order
    if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
        return "CCW", nbr_order
    return None


def _next_unique_id(existing: Set[str], prefix: str) -> str:
    k = 1
    while f"{prefix}{k}" in existing:
        k += 1
    nid = f"{prefix}{k}"
    existing.add(nid)
    return nid


def _attach_group_to_ir(
    ir: ChemIR,
    anchor_id: str,
    star_smiles: str,
    *,
    bond_display: Optional[str] = None,
) -> str:
    """Attach a [*] SMILES or __GENERIC__ substituent onto anchor_id in ir. Returns new root atom ID."""
    existing_aids = {a.id for a in ir.atoms}
    existing_bids = {b.id for b in ir.bonds}

    if star_smiles.startswith(_GENERIC_TOKEN_PREFIX):
        gen_lbl = star_smiles[len(_GENERIC_TOKEN_PREFIX):]
        root_id = _next_unique_id(existing_aids, "ce_g")
        ir.atoms.append(AtomIR(id=root_id, element="*", label=gen_lbl))
        bid = _next_unique_id(existing_bids, "ce_b")
        ir.bonds.append(BondIR(id=bid, a=anchor_id, b=root_id, order=1.0, display=bond_display))
        return root_id

    frag = Chem.MolFromSmiles(star_smiles)
    if frag is None:
        raise ValueError(f"Invalid substituent SMILES: {star_smiles!r}")
    frag = Chem.Mol(frag)
    try:
        fk = Chem.Mol(frag)
        Chem.Kekulize(fk, clearAromaticFlags=True)
        frag = fk
    except Exception:
        pass
    Chem.AssignStereochemistry(frag, cleanIt=True, force=True)

    star_idx = None
    for a in frag.GetAtoms():
        if a.GetAtomicNum() == 0:
            star_idx = a.GetIdx()
            break
    if star_idx is None:
        raise ValueError(f"Substituent SMILES missing [*]: {star_smiles!r}")
    star_nbs = [b.GetOtherAtom(frag.GetAtomWithIdx(star_idx)).GetIdx() for b in frag.GetAtomWithIdx(star_idx).GetBonds()]
    if len(star_nbs) != 1:
        raise ValueError(f"Substituent [*] must have degree 1: {star_smiles!r}")
    root_local = star_nbs[0]

    ord_map = {
        Chem.BondType.SINGLE: 1.0,
        Chem.BondType.AROMATIC: 1.5,
        Chem.BondType.DOUBLE: 2.0,
        Chem.BondType.TRIPLE: 3.0,
    }
    local_to_id: Dict[int, str] = {}
    for a in frag.GetAtoms():
        ix = a.GetIdx()
        if ix == star_idx:
            continue
        aid = _next_unique_id(existing_aids, "ce_a")
        local_to_id[ix] = aid
        exp_h = a.GetTotalNumHs() if a.GetNoImplicit() else None
        ir.atoms.append(
            AtomIR(
                id=aid,
                element=a.GetSymbol(),
                charge=a.GetFormalCharge(),
                radical=a.GetNumRadicalElectrons(),
                isotope=a.GetIsotope() or None,
                explicit_h=exp_h,
            )
        )

    for b in frag.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if u == star_idx or v == star_idx:
            continue
        bid = _next_unique_id(existing_bids, "ce_b")
        ir.bonds.append(
            BondIR(
                id=bid,
                a=local_to_id[u],
                b=local_to_id[v],
                kind="dative" if b.GetBondType() == Chem.BondType.DATIVE else "covalent",
                order=ord_map.get(b.GetBondType(), 1.0),
            )
        )

    root_id = local_to_id[root_local]
    bid_att = _next_unique_id(existing_bids, "ce_b")
    ir.bonds.append(
        BondIR(
            id=bid_att,
            a=anchor_id,
            b=root_id,
            kind="covalent",
            order=1.0,
            display=bond_display,
        )
    )

    # Transfer any internal stereocenters / double bonds inside the newly attached substituent
    cip_f = dict(Chem.FindMolChiralCenters(frag, force=True, includeUnassigned=True, includeCIP=True))
    for a in frag.GetAtoms():
        ix = a.GetIdx()
        if ix == star_idx:
            continue
        tag = a.GetChiralTag()
        if tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            nbr_ids = [
                anchor_id if b.GetOtherAtom(a).GetIdx() == star_idx else local_to_id[b.GetOtherAtom(a).GetIdx()]
                for b in a.GetBonds()
            ]
            parity = "CW" if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW else "CCW"
            val = cip_f.get(ix, "unspecified")
            ir.stereo.append(
                StereoIR(
                    kind="tetrahedral",
                    atoms=[local_to_id[ix], *nbr_ids],
                    value=val,
                    source="explicit" if val in ("R", "S") else "unspecified",
                    params={"parity": parity, "nbr_order": nbr_ids},
                )
            )
    for b in frag.GetBonds():
        bs = b.GetStereo()
        if bs in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
            sat = list(b.GetStereoAtoms())
            if len(sat) == 2 and b.GetBeginAtomIdx() != star_idx and b.GetEndAtomIdx() != star_idx:
                sa0 = anchor_id if sat[0] == star_idx else local_to_id[sat[0]]
                sa1 = anchor_id if sat[1] == star_idx else local_to_id[sat[1]]
                ir.stereo.append(
                    StereoIR(
                        kind="double_bond",
                        atoms=[sa0, local_to_id[b.GetBeginAtomIdx()], local_to_id[b.GetEndAtomIdx()], sa1],
                        value="E" if bs == Chem.BondStereo.STEREOE else "Z",
                        source="explicit",
                    )
                )

    return root_id


def _refresh_ir_stereo_cip(ir: ChemIR) -> None:
    """Refresh tetrahedral CIP R/S values & parity cleanly from the sanitized RDKit representation."""
    if ir.has_non_closed_shell_features():
        return
    try:
        mol, id_to_idx = ir_to_rdkit(ir)
    except Exception:
        return
    idx_to_id = {v: k for k, v in id_to_idx.items()}
    cip_map = dict(Chem.FindMolChiralCenters(mol, force=True, includeUnassigned=True, includeCIP=True))
    existing_db = [s for s in ir.stereo if s.kind != "tetrahedral"]
    refreshed_tet: List[StereoIR] = []
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        tag = atom.GetChiralTag()
        if idx in cip_map or tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            nbr_ids = [idx_to_id[b.GetOtherAtom(atom).GetIdx()] for b in atom.GetBonds()]
            val = cip_map.get(idx, "unspecified")
            parity = (
                "CW"
                if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW
                else ("CCW" if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CCW else None)
            )
            refreshed_tet.append(
                StereoIR(
                    kind="tetrahedral",
                    atoms=[idx_to_id[idx], *nbr_ids],
                    value=val,
                    source="explicit" if val in ("R", "S") else "unspecified",
                    params={"parity": parity, "nbr_order": nbr_ids} if parity else {},
                )
            )
    ir.stereo = refreshed_tet + existing_db


def apply_clone_edits(
    source_ir: ChemIR,
    source_spec: Optional[Dict[str, Any]],
    edits: Sequence[Dict[str, Any]],
    *,
    source_seed: Optional[PoseSeed] = None,
) -> Tuple[ChemIR, Dict[str, Any]]:
    """Clone source_ir and apply declarative local edits while preserving core geometry & PoseSeed.

    Supported edits:
      - {"remove_site": "C1" | int}
      - {"replace_site": "C1" | int, "group": "OMe" | SMILES, "stereo": "alpha"|"beta"|"up"|"down"|"wavy", "hero_bond": "#6A6199"|True}
      - {"set_bond": ["O5", "C1", 2]}
      - {"set_charge": ["O5", 1]}
      - {"flip_label": ["C2", "Right"]}

    Returns (mutated_ir, intent_overrides).
    """
    ir = _deep_copy_ir(source_ir)
    motifs = _ensure_sugar_motifs(ir)
    # Persist auto-detected motifs onto cloned IR so scaffold role lookups stay stable across edits
    if not ir.motifs and motifs:
        ir.motifs = motifs

    abbr_map = _load_abbr_smiles_map()
    hero_bonds: List[Dict[str, Any]] = []
    flip_labels: Dict[str, str] = {}

    # Pre-resolve source exocyclic face map (UP/DOWN) before mutations so face-preserving replace_site works!
    old_exo_up: Dict[str, bool] = {}
    try:
        for _, m in default_scaffold_registry().match_all(ir):
            if m.plugin_name == "pyranose":
                old_exo_up.update(PyranoseChairPlugin()._resolve_exo_up_map(ir, m))
            elif m.plugin_name == "furanose":
                from ..scaffolds.furanose_haworth import FuranoseHaworthPlugin
                old_exo_up.update(FuranoseHaworthPlugin()._resolve_exo_up_map(ir, m))
    except Exception:
        pass

    for ed_idx, raw_ed in enumerate(edits or ()):
        if not isinstance(raw_ed, dict):
            raise ValueError(f"Clone edit[{ed_idx}] must be a dict, got {type(raw_ed).__name__}.")

        # 1. remove_site
        if "remove_site" in raw_ed and raw_ed["remove_site"] is not None:
            anchor_id, mt, role = _resolve_site_atom_id(ir, raw_ed["remove_site"], motifs)
            prot_ids = _collect_protected_ring_ids(ir, motifs)
            nbs = ir.neighbor_ids(anchor_id)
            exo_nbs = [nb for nb in nbs if nb not in prot_ids]
            if not exo_nbs and anchor_id not in prot_ids:
                # Target itself is an exocyclic atom/group: remove it cleanly
                _remove_atoms_from_ir(ir, {anchor_id}, motifs)
            else:
                to_drop: Set[str] = set()
                for ex in exo_nbs:
                    br = _collect_exocyclic_branch(ir, anchor_id, ex, prot_ids)
                    if br is not None:
                        to_drop |= br
                _remove_atoms_from_ir(ir, to_drop, motifs)
                # Clear chiral descriptor on anchor_id and reset explicit_h so valency is recomputed
                ir.stereo = [s for s in ir.stereo if not (s.kind == "tetrahedral" and s.atoms and s.atoms[0] == anchor_id)]
                anchor_atom = ir.atom_by_id(anchor_id)
                anchor_atom.explicit_h = None
                if mt is not None and role == "C1" and isinstance(mt.params, dict):
                    mt.params.pop("anomer", None)

        # 2. replace_site
        elif "replace_site" in raw_ed and raw_ed["replace_site"] is not None:
            anchor_id, mt, role = _resolve_site_atom_id(ir, raw_ed["replace_site"], motifs)
            group_str = raw_ed.get("group")
            if group_str is None:
                raise ValueError(f"Edit[{ed_idx}] 'replace_site' requires 'group'.")
            star_smi = _resolve_group_to_star_smiles(str(group_str), abbr_map)
            stereo_raw = raw_ed.get("stereo")
            stereo_norm = str(stereo_raw).strip().lower() if stereo_raw is not None else None
            is_wavy = stereo_norm in ("wavy", "unspecified", "?")
            target_is_up = None if is_wavy else _stereo_spec_to_is_up(stereo_norm, mt, ir)

            prot_ids = _collect_protected_ring_ids(ir, motifs)
            exo_nbs = [nb for nb in ir.neighbor_ids(anchor_id) if nb not in prot_ids]

            # Decide which existing exocyclic branch(es) to replace
            other_exo_keep: Optional[Tuple[str, bool]] = None
            replace_targets: List[str] = []
            prev_face_up: Optional[bool] = None

            if len(exo_nbs) == 1:
                replace_targets = [exo_nbs[0]]
                prev_face_up = old_exo_up.get(exo_nbs[0])
            elif len(exo_nbs) == 2:
                if target_is_up is not None:
                    # Replace ONLY the substituent occupying the requested face (supports quaternary C1!)
                    same_face = [nb for nb in exo_nbs if old_exo_up.get(nb) == target_is_up]
                    if len(same_face) == 1:
                        replace_targets = [same_face[0]]
                        other_nb = next(nb for nb in exo_nbs if nb != same_face[0])
                        other_exo_keep = (other_nb, bool(old_exo_up.get(other_nb, not target_is_up)))
                        prev_face_up = target_is_up
                    else:
                        replace_targets = list(exo_nbs)
                else:
                    # Prefer replacing heteroatom leaving group on quaternary C1
                    het_exos = [nb for nb in exo_nbs if ir.atom_by_id(nb).element in _HETERO_ELEMENTS]
                    if len(het_exos) == 1:
                        replace_targets = [het_exos[0]]
                        other_nb = next(nb for nb in exo_nbs if nb != het_exos[0])
                        prev_face_up = old_exo_up.get(het_exos[0])
                        other_exo_keep = (other_nb, bool(old_exo_up.get(other_nb, not bool(prev_face_up))))
                    else:
                        replace_targets = list(exo_nbs)
            elif len(exo_nbs) > 2:
                replace_targets = list(exo_nbs)

            # Capture old parity BEFORE removal (fallback for non-sugar chiral centers)
            old_tet_stereo = next(
                (s for s in ir.stereo if s.kind == "tetrahedral" and s.atoms and s.atoms[0] == anchor_id),
                None,
            )

            to_drop: Set[str] = set()
            for ex in replace_targets:
                br = _collect_exocyclic_branch(ir, anchor_id, ex, prot_ids)
                if br is not None:
                    to_drop |= br
            _remove_atoms_from_ir(ir, to_drop, motifs)
            ir.stereo = [s for s in ir.stereo if not (s.kind == "tetrahedral" and s.atoms and s.atoms[0] == anchor_id)]
            ir.atom_by_id(anchor_id).explicit_h = None

            if star_smi == "[*][H]":
                # Deoxygenation -> no heavy substituent added
                if mt is not None and role == "C1" and isinstance(mt.params, dict):
                    mt.params.pop("anomer", None)
            else:
                b_disp = "wavy" if stereo_norm == "wavy" else None
                new_root_id = _attach_group_to_ir(ir, anchor_id, star_smi, bond_display=b_disp)

                # Assign exact 3D tetrahedral stereo at anchor_id (unless wavy/unspecified or achiral C6)
                eff_is_up = target_is_up if target_is_up is not None else prev_face_up
                if is_wavy:
                    if mt is not None and role == "C1" and isinstance(mt.params, dict):
                        mt.params["anomer"] = "unspecified"
                elif mt is not None and role in ("C1", "C2", "C3", "C4", "C5") and eff_is_up is not None:
                    res_p = _compute_ring_chiral_parity_3d(
                        mt,
                        role,
                        new_root_id,
                        bool(eff_is_up),
                        other_exo=other_exo_keep,
                    )
                    if res_p is not None:
                        parity_str, nbr_ord = res_p
                        ir.stereo.append(
                            StereoIR(
                                kind="tetrahedral",
                                atoms=[anchor_id, *nbr_ord],
                                value="unspecified",
                                source="explicit",
                                params={"parity": parity_str, "nbr_order": nbr_ord},
                            )
                        )
                        old_exo_up[new_root_id] = bool(eff_is_up)
                    if role == "C1" and isinstance(mt.params, dict):
                        if stereo_norm in ("alpha", "beta"):
                            mt.params["anomer"] = stereo_norm
                        else:
                            series = _resolve_sugar_series(ir, mt)
                            mt.params["anomer"] = (
                                ("beta" if eff_is_up else "alpha")
                                if series == "D"
                                else ("alpha" if eff_is_up else "beta")
                            )
                elif (
                    old_tet_stereo is not None
                    and len(replace_targets) == 1
                    and (old_tet_stereo.params or {}).get("parity") in ("CW", "CCW")
                    and (old_tet_stereo.params or {}).get("nbr_order")
                ):
                    old_ex = replace_targets[0]
                    new_nbr_ord = [new_root_id if x == old_ex else x for x in old_tet_stereo.params["nbr_order"]]
                    old_par = str(old_tet_stereo.params["parity"])
                    flip_par = (target_is_up is not None and prev_face_up is not None and target_is_up != prev_face_up)
                    new_par = ("CCW" if old_par == "CW" else "CW") if flip_par else old_par
                    ir.stereo.append(
                        StereoIR(
                            kind="tetrahedral",
                            atoms=[anchor_id, *new_nbr_ord],
                            value="unspecified",
                            source="explicit",
                            params={"parity": new_par, "nbr_order": new_nbr_ord},
                        )
                    )

                # Record hero_bond if requested
                hb_raw = raw_ed.get("hero_bond")
                if hb_raw:
                    hb_col = str(hb_raw).strip() if isinstance(hb_raw, str) and hb_raw.strip() else _DEFAULT_HERO_BOND_COLOR
                    hero_bonds.append({"bond": [anchor_id, new_root_id], "color": hb_col, "display": "Bold"})

        # 3. set_bond
        elif "set_bond" in raw_ed and raw_ed["set_bond"] is not None:
            sb = raw_ed["set_bond"]
            if isinstance(sb, (list, tuple)) and len(sb) >= 3:
                s_a, s_b, s_ord = sb[0], sb[1], float(sb[2])
            elif isinstance(sb, dict):
                s_a, s_b, s_ord = sb["a"], sb["b"], float(sb["order"])
            else:
                raise ValueError(f"Edit[{ed_idx}].set_bond must be [site_a, site_b, order], got {sb!r}.")
            aid_a, mt_a, role_a = _resolve_site_atom_id(ir, s_a, motifs)
            aid_b, mt_b, role_b = _resolve_site_atom_id(ir, s_b, motifs)
            found_b = None
            for bd in ir.bonds:
                if {bd.a, bd.b} == {aid_a, aid_b}:
                    found_b = bd
                    break
            if found_b is not None:
                found_b.order = s_ord
            else:
                existing_bids = {b.id for b in ir.bonds}
                ir.bonds.append(
                    BondIR(
                        id=_next_unique_id(existing_bids, "ce_b"),
                        a=aid_a,
                        b=aid_b,
                        order=s_ord,
                    )
                )
            if s_ord >= 2.0:
                ir.stereo = [
                    s for s in ir.stereo
                    if not (s.kind == "tetrahedral" and s.atoms and s.atoms[0] in (aid_a, aid_b))
                ]
                ir.atom_by_id(aid_a).explicit_h = None
                ir.atom_by_id(aid_b).explicit_h = None
                mt_hit = mt_a or mt_b
                if mt_hit is not None and isinstance(mt_hit.params, dict):
                    if {role_a, role_b} == {"O5", "C1"}:
                        mt_hit.params["oxocarbenium"] = True
                        mt_hit.params.pop("anomer", None)
                    elif {role_a, role_b} == {"C1", "C2"}:
                        mt_hit.params["glycal"] = "endo_12"
                        mt_hit.params.pop("anomer", None)

        # 4. set_charge
        elif "set_charge" in raw_ed and raw_ed["set_charge"] is not None:
            sc = raw_ed["set_charge"]
            if isinstance(sc, (list, tuple)) and len(sc) >= 2:
                s_at, chg_val = sc[0], int(sc[1])
            elif isinstance(sc, dict):
                s_at, chg_val = sc["site"], int(sc["charge"])
            else:
                raise ValueError(f"Edit[{ed_idx}].set_charge must be [site, charge], got {sc!r}.")
            aid_c, _, _ = _resolve_site_atom_id(ir, s_at, motifs)
            at_c = ir.atom_by_id(aid_c)
            at_c.charge = chg_val
            at_c.explicit_h = None

        # 5. flip_label
        elif "flip_label" in raw_ed and raw_ed["flip_label"] is not None:
            fl = raw_ed["flip_label"]
            if isinstance(fl, (list, tuple)) and len(fl) >= 2:
                s_fl, just_raw = fl[0], str(fl[1]).strip().lower()
            elif isinstance(fl, dict):
                s_fl = fl["site"]
                just_raw = str(fl.get("justification") or fl.get("side") or "Right").strip().lower()
            else:
                raise ValueError(f"Edit[{ed_idx}].flip_label must be [site, 'Left'|'Right'|'Center'], got {fl!r}.")
            if just_raw not in _VALID_JUSTIFICATIONS:
                raise ValueError(f"Invalid flip_label justification {just_raw!r}; expected 'Left', 'Right', or 'Center'.")
            just_norm = _VALID_JUSTIFICATIONS[just_raw]
            aid_fl, _, role_fl = _resolve_site_atom_id(ir, s_fl, motifs)
            prot_ids = _collect_protected_ring_ids(ir, motifs)
            exo_fl = [nb for nb in ir.neighbor_ids(aid_fl) if nb not in prot_ids]
            if role_fl in ("C1", "C2", "C3", "C4", "C5", "C6") and exo_fl:
                for ex_id in exo_fl:
                    flip_labels[ex_id] = just_norm
            else:
                flip_labels[aid_fl] = just_norm

        else:
            raise ValueError(
                f"Unknown clone edit[{ed_idx}] keys {sorted(raw_ed.keys())}; "
                f"expected one of 'remove_site', 'replace_site', 'set_bond', 'set_charge', 'flip_label'."
            )

    # Refresh CIP & verify mutated ChemIR
    for mt in ir.motifs:
        if isinstance(mt.params, dict):
            mt.params.pop("exo_up_by_id", None)
    _refresh_ir_stereo_cip(ir)
    v_res = verify_ir(ir)
    if not v_res.get("ok"):
        raise ValueError(f"Cloned ChemIR failed chemical verification: {v_res.get('issues')}")

    # Build clean intent_overrides + provenance metadata
    intent_overrides: Dict[str, Any] = {}
    if hero_bonds:
        intent_overrides["hero_bond"] = hero_bonds if len(hero_bonds) > 1 else hero_bonds[0]
        intent_overrides["highlights"] = [
            {"bonds": [hb["bond"]], "color": hb["color"], "display": hb.get("display", "Bold")}
            for hb in hero_bonds
        ]
        ir.provenance["hero_bonds"] = list(hero_bonds)

    if flip_labels:
        ir.provenance["flip_labels"] = dict(flip_labels)

    if source_seed is not None:
        clone_seed = _dc_replace(
            source_seed,
            superatom_folds=set(source_seed.superatom_folds),
            from_clone=True,
        )
        ir.provenance["_pose_seed"] = clone_seed
        if clone_seed.scaffold_template:
            st_low = clone_seed.scaffold_template.strip().lower()
            if st_low in ("chair_4c1", "chair_1c4", "4c1", "1c4", "4h3", "3h4", "4e", "b25", "4h3_sideon", "3h4_sideon"):
                intent_overrides["conformer"] = clone_seed.scaffold_template
        if clone_seed.alkyne_dir in ("up", "down"):
            intent_overrides["alkyne_dir"] = clone_seed.alkyne_dir

    if isinstance(source_spec, dict) and source_spec.get("id"):
        ir.provenance["cloned_from"] = str(source_spec["id"])

    return ir, intent_overrides


__all__ = [
    "PoseSeed",
    "extract_pose_seed",
    "seeds_match_core",
    "apply_pose_seed_to_intent",
    "apply_clone_edits",
    "measure_core_angle_deg_30",
]
