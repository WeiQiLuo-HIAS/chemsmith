"""Native CDXML NodeType='Fragment' superatom builder and subgraph folder."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from rdkit import Chem
from rdkit.Chem import rdDepictor

from ..core.ir import AtomIR, BondIR, ChemIR, _element_z, _perm_parity
from ..packs import PackBundle, load_packs

# Acyl / sulfonyl protecting groups that are ONLY valid abbreviations on heteroatoms (N, O, S),
# NEVER on carbon atoms (prevents carbon ketones folding to "-Bz"/"-Ac" and carbon methyl sulfones
# like Julia reagent BT-SO2Me folding to "-Ms").
_HETEROATOM_ONLY_ACYL_ABBRS: Set[str] = {"Bz", "Ac", "Ms"}
_ACYL_ALLOWED_PARENT_Z: Set[int] = {7, 8, 16}  # N, O, S

# Friendly aliases for abbreviate_exclude / abbreviate.expand so users can write chemical formulas
# (e.g. "SO2Me", "OAc", "OTES") without memorizing internal registry labels ("Ms", "Ac", "TES").
_ABBREVIATE_EXCLUDE_ALIASES: Dict[str, Tuple[str, ...]] = {
    "SO2ME": ("SO2Me", "Ms"),
    "MS": ("Ms", "SO2Me", "OMs"),
    "OMS": ("OMs", "Ms"),
    "SO2PH": ("SO2Ph",),
    "SO2TOL": ("Ts", "SO2Tol"),
    "OTS": ("OTs", "Ts"),
    "OTF": ("OTf", "Tf"),
    "OAC": ("OAc", "Ac"),
    "OBZ": ("OBz", "Bz"),
    "OBN": ("OBn", "Bn"),
    "OPMB": ("OPMB", "PMB"),
    "OTES": ("OTES", "TES"),
    "OTBS": ("OTBS", "TBS"),
    "OTBDMS": ("OTBS", "TBS", "OTBDMS", "TBDMS"),
    "OTBDPS": ("OTBDPS", "TBDPS"),
    "OTIPS": ("OTIPS", "TIPS"),
    "OTMS": ("OTMS", "TMS"),
    "OME": ("OMe",),
    "OET": ("OEt",),
    "OPIV": ("OPiv", "Piv"),
    "STOL": ("STol",),
    "SPH": ("SPh",),
    "SME": ("SMe",),
    "NHAC": ("NHAc", "Ac"),
    "NAC2": ("NAc2", "Ac"),
}


def expand_abbreviate_exclude(items: Optional[Sequence[str]]) -> Set[str]:
    """Expand user-supplied abbreviate_exclude / expand entries into exact registry label names."""
    out: Set[str] = set()
    for raw in items or ():
        s = str(raw or "").strip()
        if not s:
            continue
        out.add(s)
        mapped = _ABBREVIATE_EXCLUDE_ALIASES.get(s.upper())
        if mapped:
            out.update(mapped)
        # Also handle generic O-prefixed protecting groups like "OAll" -> "All"
        if len(s) >= 3 and s[0] in ("O", "S") and s[1].isupper():
            out.add(s[1:])
    return out


@dataclass
class AbbreviationEntry:
    label: str
    smiles: str
    priority: int
    category: str
    frag_mol: Chem.Mol  # RDKit Mol with one dummy [*] atom (Z=0)
    heavy_count: int    # Heavy atoms excluding [*]
    default_collapse: bool = True


class AbbreviationRegistry:
    """Registry of protecting groups and common substituent fragments ordered by priority."""

    def __init__(self, bundle: Optional[PackBundle] = None):
        if bundle is None:
            bundle = load_packs()
        self.entries: List[AbbreviationEntry] = []
        self.by_label: Dict[str, AbbreviationEntry] = {}
        for item in bundle.abbreviations:
            smi = item["smiles"]
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            Chem.SanitizeMol(mol)
            heavy = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 0)
            entry = AbbreviationEntry(
                label=item["label"],
                smiles=smi,
                priority=int(item.get("priority", 50)),
                category=item.get("category", "substituent"),
                frag_mol=mol,
                heavy_count=heavy,
                default_collapse=bool(item.get("default_collapse", True)),
            )
            self.entries.append(entry)
            self.by_label[entry.label] = entry

        # Higher priority, then larger heavy-atom count first
        self.entries.sort(key=lambda e: (-e.priority, -e.heavy_count, e.label))
        for entry in self.entries:
            setattr(entry, "_canon_smi", Chem.MolToSmiles(entry.frag_mol, isomericSmiles=True))
            setattr(entry, "_plain_smi", Chem.MolToSmiles(entry.frag_mol, isomericSmiles=False))

    def get(self, label: str) -> Optional[AbbreviationEntry]:
        return self.by_label.get(label)

    def match_branch(
        self,
        branch_mol_with_star: Chem.Mol,
        *,
        parent_atomic_num: Optional[int] = None,
    ) -> Optional[AbbreviationEntry]:
        """Return highest-priority AbbreviationEntry whose graph equals branch_mol_with_star."""
        # Exact canonical SMILES matching with [*] dummy atom guarantees 100% lossless folding!
        target_heavy = sum(1 for a in branch_mol_with_star.GetAtoms() if a.GetAtomicNum() > 0)
        target_smi = Chem.MolToSmiles(branch_mol_with_star, isomericSmiles=True)
        target_smi_plain = Chem.MolToSmiles(branch_mol_with_star, isomericSmiles=False)

        for entry in self.entries:
            if entry.heavy_count != target_heavy:
                continue
            if (
                parent_atomic_num is not None
                and entry.label in _HETEROATOM_ONLY_ACYL_ABBRS
                and parent_atomic_num not in _ACYL_ALLOWED_PARENT_Z
            ):
                continue
            if not hasattr(entry, "_canon_smi"):
                setattr(entry, "_canon_smi", Chem.MolToSmiles(entry.frag_mol, isomericSmiles=True))
                setattr(entry, "_plain_smi", Chem.MolToSmiles(entry.frag_mol, isomericSmiles=False))
            canon = getattr(entry, "_canon_smi")
            has_stereo = any(ch in canon for ch in ("@", "/", "\\"))
            if canon == target_smi or (not has_stereo and getattr(entry, "_plain_smi") == target_smi_plain):
                return entry
        return None


_ABBR_REGISTRY_CACHE: Dict[Tuple[Tuple[str, str, int, bool], ...], AbbreviationRegistry] = {}


def default_abbreviation_registry(bundle: Optional[PackBundle] = None) -> AbbreviationRegistry:
    """Return a cached AbbreviationRegistry keyed by the bundle's exact abbreviation definitions."""
    if bundle is None:
        bundle = load_packs()
    sig = tuple(
        (
            str(it.get("label", "")),
            str(it.get("smiles", "")),
            int(it.get("priority", 50)),
            bool(it.get("default_collapse", True)),
        )
        for it in (bundle.abbreviations or ())
    )
    cached = _ABBR_REGISTRY_CACHE.get(sig)
    if cached is None:
        cached = AbbreviationRegistry(bundle)
        if len(_ABBR_REGISTRY_CACHE) > 32:
            _ABBR_REGISTRY_CACHE.clear()
        _ABBR_REGISTRY_CACHE[sig] = cached
    return cached


@dataclass
class FoldedSuperatom:
    """Represents a folded single-attachment substituent branch backed by its real ChemIR subgraph."""

    attach_atom_id: str        # First internal atom of the branch (connected to parent core atom)
    parent_atom_id: str        # Core/host atom ID this branch attaches to
    label: str                 # Canonical attachment-first label, e.g. "OBn", "CF3", "STol"
    branch_atom_ids: Set[str]  # All AtomIR.id in this folded branch (including attach_atom_id)
    branch_smiles_star: str    # Exact [*] SMILES for verification & XML <fragment> emission
    custom_dummy_label: Optional[str] = None  # For folded O-[* label=X] / S-[* label=X] custom protecting groups


@dataclass
class FoldedResult:
    """Result of superatom folding across a ChemIR molecule."""

    kept_atom_ids: Set[str]
    superatoms: Dict[str, FoldedSuperatom] = field(default_factory=dict)  # attach_atom_id -> FoldedSuperatom


def _build_adj(ir: ChemIR) -> Tuple[Dict[str, AtomIR], Dict[str, List[Tuple[str, BondIR]]]]:
    amap = {a.id: a for a in ir.atoms}
    adj: Dict[str, List[Tuple[str, BondIR]]] = {a.id: [] for a in ir.atoms}
    for b in ir.bonds:
        adj[b.a].append((b.b, b))
        adj[b.b].append((b.a, b))
    return amap, adj


_BOND_TYPES = {
    1.0: Chem.BondType.SINGLE,
    1.5: Chem.BondType.AROMATIC,
    2.0: Chem.BondType.DOUBLE,
    3.0: Chem.BondType.TRIPLE,
}


def _branch_to_star_mol(
    parent_id: str,
    root_id: str,
    branch_ids: Set[str],
    amap: Dict[str, AtomIR],
    ir: ChemIR,
) -> Optional[Chem.Mol]:
    """Convert a single-attachment subgraph + parent dummy [*] into an RDKit Mol."""
    from ..core.ir import _element_z

    rw = Chem.RWMol()
    star_idx = rw.AddAtom(Chem.Atom(0))
    id_to_idx: Dict[str, int] = {}
    for aid in sorted(branch_ids):
        air = amap[aid]
        z = _element_z(air.element)
        a = Chem.Atom(z)
        if air.charge:
            a.SetFormalCharge(int(air.charge))
        if air.radical:
            a.SetNumRadicalElectrons(int(air.radical))
        if air.isotope:
            a.SetIsotope(int(air.isotope))
        id_to_idx[aid] = rw.AddAtom(a)

    for b in ir.bonds:
        if b.a in id_to_idx and b.b in id_to_idx:
            rw.AddBond(id_to_idx[b.a], id_to_idx[b.b], _BOND_TYPES.get(float(b.order), Chem.BondType.SINGLE))
        elif (b.a == parent_id and b.b == root_id) or (b.b == parent_id and b.a == root_id):
            rw.AddBond(star_idx, id_to_idx[root_id], _BOND_TYPES.get(float(b.order), Chem.BondType.SINGLE))

    for st in ir.stereo:
        if st.kind == "tetrahedral" and st.atoms and st.atoms[0] in id_to_idx:
            cid = st.atoms[0]
            cidx = id_to_idx[cid]
            atom = rw.GetAtomWithIdx(cidx)
            parity = st.params.get("parity")
            nbr_order = st.params.get("nbr_order")
            if parity in ("CW", "CCW") and nbr_order:
                mapped = [star_idx if n == parent_id else id_to_idx.get(n) for n in nbr_order]
                if None not in mapped:
                    actual_nbrs = [b.GetOtherAtom(atom).GetIdx() for b in atom.GetBonds()]
                    if set(mapped) == set(actual_nbrs) and len(mapped) == len(actual_nbrs):
                        tag = Chem.ChiralType.CHI_TETRAHEDRAL_CW if parity == "CW" else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                        if _perm_parity(mapped, actual_nbrs) % 2 == 1:
                            tag = (
                                Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                                if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW
                                else Chem.ChiralType.CHI_TETRAHEDRAL_CW
                            )
                        atom.SetChiralTag(tag)
        elif st.kind == "double_bond" and len(st.atoms) >= 4:
            if all(x in id_to_idx for x in st.atoms[:4]):
                bond = rw.GetBondBetweenAtoms(id_to_idx[st.atoms[1]], id_to_idx[st.atoms[2]])
                if bond is not None and st.value in ("E", "Z"):
                    bond.SetStereoAtoms(id_to_idx[st.atoms[0]], id_to_idx[st.atoms[3]])
                    bond.SetStereo(Chem.BondStereo.STEREOE if st.value == "E" else Chem.BondStereo.STEREOZ)

    try:
        mol = rw.GetMol()
        Chem.SanitizeMol(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        return mol
    except Exception:
        return None


def fold_superatoms(
    ir: ChemIR,
    protected_atom_ids: Set[str],
    expand_atoms: Optional[Set[str]] = None,
    allowed_labels: Optional[Set[str]] = None,
    auto_fold: bool = True,
    force_abbreviate: Optional[Dict[str, bool]] = None,
    registry: Optional[AbbreviationRegistry] = None,
) -> FoldedResult:
    """Fold single-attachment peripheral branches into native Fragment superatoms.

    Single heavy-atom leaves (OH, F, Cl, Br, I, NH2) stay plain atoms; protecting groups
    like OBn, OBz, OAc, OTBS, CF3, STol are collapsed ONLY as visual layout nodes while
    preserving exact SMILES/subgraph for Gate 1 and ChemDraw Expand Label.
    """
    if registry is None:
        registry = AbbreviationRegistry()
    expand_atoms = set(expand_atoms or ())
    force_abbreviate = dict(force_abbreviate or {})

    amap, adj = _build_adj(ir)
    if not auto_fold and not force_abbreviate:
        return FoldedResult(kept_atom_ids={a.id for a in ir.atoms})

    never_fold = protected_atom_ids | expand_atoms
    # Exclude atoms that belong to a ring inside protected atoms or bridge two protected regions
    folded_atoms: Set[str] = set()
    superatoms: Dict[str, FoldedSuperatom] = {}

    # BFS outward from protected_atom_ids across all covalent edges to collect every outward
    # single-bond attachment (parent, child, hop_depth) at any hop depth (e.g. TCAI -C(=NH)-CCl3,
    # PTFAI -C(=NPh)-CF3, N6-Boc-Adenine, C1-CH2-UDP, C1-CH2-CF3).
    from collections import deque

    dist: Dict[str, int] = {}
    q_hop: deque[str] = deque()
    for p in sorted(protected_atom_ids):
        if p in adj:
            dist[p] = 0
            q_hop.append(p)

    candidate_roots: List[Tuple[str, str, int]] = []
    seen_roots: Set[Tuple[str, str]] = set()
    while q_hop:
        u = q_hop.popleft()
        d_u = dist[u]
        for v, bond in sorted(adj.get(u, []), key=lambda item: item[0]):
            if bond.kind != "covalent":
                continue
            if v not in dist and v not in protected_atom_ids:
                dist[v] = d_u + 1
                q_hop.append(v)
            if v in never_fold:
                continue
            b_ord = float(bond.order or 1.0)
            is_single = abs(b_ord - 1.0) < 0.1
            is_diazo_double = (
                abs(b_ord - 2.0) < 0.1
                and amap[u].element == "C"
                and amap[v].element == "N"
            )
            if dist.get(v) == d_u + 1 and (is_single or is_diazo_double):
                if (u, v) not in seen_roots:
                    seen_roots.add((u, v))
                    candidate_roots.append((u, v, d_u + 1))

    # Inspect candidate outward single-bond attachments in increasing hop-depth order
    for p, r, hop in candidate_roots:
        if r in folded_atoms or p in folded_atoms or r in never_fold:
            continue
        # BFS component of r when edge (p, r) is cut
        comp: Set[str] = set()
        queue = [r]
        touches_other_core = False
        touches_expand = False
        while queue:
            cur = queue.pop()
            if cur in comp:
                continue
            comp.add(cur)
            if cur in expand_atoms:
                touches_expand = True
            for nb, _ in adj[cur]:
                if cur == r and nb == p:
                    continue
                if nb == p:
                    # Ring closure back to p! Not a single-attachment substituent.
                    touches_other_core = True
                    continue
                if nb in protected_atom_ids:
                    touches_other_core = True
                    continue
                if nb not in comp:
                    queue.append(nb)

        if touches_other_core or touches_expand or (comp & folded_atoms):
            continue
        if len(comp) < 2 and amap[r].element in ("O", "N", "S", "F", "Cl", "Br", "I"):
            # Simple heteroatom leaf stays an ordinary ChemDraw atom (auto adds H)
            continue
        if len(comp) == 1 and amap[r].element == "C":
            # Plain Me group at ring/cage stays a crisp methyl line unless forced!
            if not force_abbreviate.get("Me", False):
                continue

        # Universal 2-atom custom protecting-group folding: O-[* label=Ppg] -> OPpg (PpgO on left),
        # S-[* label=R] -> SR (RS on left), preserving exact inner GenericNickname for Gate 1 & ChemDraw Expand Label.
        if (
            auto_fold
            and len(comp) == 2
            and amap[r].element in ("O", "S")
            and int(amap[r].charge or 0) == 0
            and int(amap[r].radical or 0) == 0
        ):
            leaf_id = next(x for x in comp if x != r)
            leaf_a = amap[leaf_id]
            leaf_lbl = str(leaf_a.label or "").strip()
            if (
                leaf_a.element in ("*", "R")
                and leaf_lbl
                and leaf_lbl != "*"
                and not leaf_lbl.startswith("__")
                and 1 <= len(leaf_lbl) <= 10
                and re.match(r"^[A-Za-z][A-Za-z0-9'_+-]*$", leaf_lbl)
                and not leaf_lbl.startswith(amap[r].element)
            ):
                comb_lbl = f"{amap[r].element}{leaf_lbl}"
                if allowed_labels is None or comb_lbl in allowed_labels:
                    if force_abbreviate.get(comb_lbl, True):
                        folded_atoms |= comp
                        superatoms[r] = FoldedSuperatom(
                            attach_atom_id=r,
                            parent_atom_id=p,
                            label=comb_lbl,
                            branch_atom_ids=comp,
                            branch_smiles_star=f"[*]{amap[r].element}[*]",
                            custom_dummy_label=leaf_lbl,
                        )
                        continue

        bmol = _branch_to_star_mol(p, r, comp, amap, ir)
        if bmol is None:
            continue
        parent_z = _element_z(amap[p].element)
        entry = registry.match_branch(bmol, parent_atomic_num=parent_z)
        if entry is None:
            continue
        if allowed_labels is not None and entry.label not in allowed_labels:
            continue
        if entry.label in force_abbreviate:
            if not force_abbreviate[entry.label]:
                continue
        else:
            if not auto_fold or not entry.default_collapse:
                continue
            if hop >= 2:
                is_het_ph = (
                    entry.label == "Ph"
                    and hop >= 3
                    and amap[p].element in ("N", "S", "P")
                )
                if entry.priority < 65 and not is_het_ph:
                    continue

        folded_atoms |= comp
        superatoms[r] = FoldedSuperatom(
            attach_atom_id=r,
            parent_atom_id=p,
            label=entry.label,
            branch_atom_ids=comp,
            branch_smiles_star=Chem.MolToSmiles(bmol, isomericSmiles=True),
        )

    kept = {a.id for a in ir.atoms if a.id not in folded_atoms}
    # Keep the attach_atom_id node itself as the NodeType="Fragment" placeholder
    kept |= {sa.attach_atom_id for sa in superatoms.values()}
    return FoldedResult(kept_atom_ids=kept, superatoms=superatoms)


def compute_superatom_text_layout(
    label: str,
    attach_xy: Tuple[float, float],
    parent_xy: Tuple[float, float],
    label_size: float = 14.0,
    force_side: Optional[str] = None,
) -> Dict[str, Any]:
    """Compute exact ChemDraw <t> justification and baseline anchor offset."""
    dx = parent_xy[0] - attach_xy[0]
    dy_lbl = 0.39 * label_size
    # Non-formula acronyms (UDP, GDP, CMP, Fmoc, etc. that don't start with an attachment-first O/S/N/H2N token)
    # should not be mirrored visually into "DPU"/"PDG"; use Right-justified normal display if on the left.
    preserve_ltr = label in {"UDP", "GDP", "CMP", "Dipp", "Mes", "All", "Bpin", "N3", "N2"}
    want_right = (force_side == "Right") if force_side in ("Left", "Right") else (dx > 0.5)
    if want_right:
        if preserve_ltr:
            return {
                "justification": "Right",
                "x": attach_xy[0] + 0.39 * label_size,
                "y": attach_xy[1] + dy_lbl,
                "reversed_visual": False,
                "preserve_ltr": True,
            }
        # Bond comes from the right -> label extends LEFT (display prefix-O flip: "OBn" -> "BnO")
        return {
            "justification": "Right",
            "x": attach_xy[0] + 0.39 * label_size,
            "y": attach_xy[1] + dy_lbl,
            "reversed_visual": True,
            "preserve_ltr": False,
        }
    factor = 0.33 if (label and label[0] in ("S", "N", "F", "I", "l")) else 0.39
    return {
        "justification": "Left",
        "x": attach_xy[0] - factor * label_size,
        "y": attach_xy[1] + dy_lbl,
        "reversed_visual": False,
        "preserve_ltr": preserve_ltr,
    }


def build_fragment_subgraph(
    label: str,
    attach_xy: Tuple[float, float],
    parent_xy: Tuple[float, float],
    bond_len: float = 25.2,
    label_size: float = 14.0,
    smiles_override: Optional[str] = None,
    registry: Optional[AbbreviationRegistry] = None,
    custom_dummy_label: Optional[str] = None,
) -> Dict[str, Any]:
    """Build native ChemDraw <fragment> nodes/bonds + ExternalConnectionPoint for NodeType='Fragment'."""
    if custom_dummy_label:
        dx_c = attach_xy[0] - parent_xy[0]
        dy_c = attach_xy[1] - parent_xy[1]
        d_c = math.hypot(dx_c, dy_c) or 1.0
        ux_c, uy_c = dx_c / d_c, dy_c / d_c
        # Rotate leaf 60 deg outward so expanded O-PG has natural tetrahedral geometry in ChemDraw
        c60, s60 = 0.5, 0.8660254
        lx_c = attach_xy[0] + bond_len * (c60 * ux_c - s60 * uy_c)
        ly_c = attach_xy[1] + bond_len * (s60 * ux_c + c60 * uy_c)
        root_z = 16 if label.startswith("S") else 8
        inner_nodes = [
            {
                "local_idx": 0,
                "node_type": "ExternalConnectionPoint",
                "external_connection_num": 1,
                "x": parent_xy[0],
                "y": parent_xy[1],
            },
            {
                "local_idx": 1,
                "node_type": "Element",
                "element": root_z,
                "charge": 0,
                "isotope": None,
                "x": attach_xy[0],
                "y": attach_xy[1],
            },
            {
                "local_idx": 2,
                "node_type": "GenericNickname",
                "element": 0,
                "label": str(custom_dummy_label),
                "charge": 0,
                "isotope": None,
                "x": lx_c,
                "y": ly_c,
            },
        ]
        inner_bonds = [
            {"a_idx": 0, "b_idx": 1, "order": 1.0, "display": ""},
            {"a_idx": 1, "b_idx": 2, "order": 1.0, "display": ""},
        ]
        t_layout = compute_superatom_text_layout(label, attach_xy, parent_xy, label_size=label_size)
        return {
            "label": label,
            "text_layout": t_layout,
            "inner_nodes": inner_nodes,
            "inner_bonds": inner_bonds,
            "root_local_idx": 1,
            "star_local_idx": 0,
        }

    if registry is None:
        registry = AbbreviationRegistry()
    smi = smiles_override
    if smi is None:
        entry = registry.get(label)
        if entry is None:
            raise KeyError(f"Unknown fragment abbreviation: {label!r}")
        smi = entry.smiles

    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        raise ValueError(f"Invalid fragment SMILES {smi!r} for {label!r}")
    Chem.SanitizeMol(mol)
    try:
        Chem.Kekulize(mol, clearAromaticFlags=True)
    except Exception:
        pass
    try:
        from rdkit.Chem import rdCoordGen
        rdCoordGen.AddCoords(mol)
    except Exception:
        rdDepictor.Compute2DCoords(mol)

    conf = mol.GetConformer()
    star_idx = next((a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0), None)
    if star_idx is None:
        raise ValueError(f"Fragment SMILES missing [*]: {smi!r}")
    star_atom = mol.GetAtomWithIdx(star_idx)
    root_idx = next(b.GetOtherAtom(star_atom).GetIdx() for b in star_atom.GetBonds())

    # Compute median RDKit bond length in 2D coords and scale to bond_len
    lens = []
    for b in mol.GetBonds():
        p1 = conf.GetAtomPosition(b.GetBeginAtomIdx())
        p2 = conf.GetAtomPosition(b.GetEndAtomIdx())
        lens.append(math.hypot(p2.x - p1.x, p2.y - p1.y))
    med_len = sorted(lens)[len(lens) // 2] if lens else 1.5
    scale = bond_len / (med_len or 1.5)

    p_star_2d = conf.GetAtomPosition(star_idx)
    p_root_2d = conf.GetAtomPosition(root_idx)
    ang_src = math.atan2(-(p_root_2d.y - p_star_2d.y), p_root_2d.x - p_star_2d.x)
    ang_dst = math.atan2(attach_xy[1] - parent_xy[1], attach_xy[0] - parent_xy[0])
    dtheta = ang_dst - ang_src
    ct, st = math.cos(dtheta), math.sin(dtheta)

    def xform(idx: int) -> Tuple[float, float]:
        q = conf.GetAtomPosition(idx)
        # Convert RDKit y-up to ChemDraw screen y-down, scaled, rotated, translated so root aligns to attach_xy
        vx = (q.x - p_root_2d.x) * scale
        vy = -(q.y - p_root_2d.y) * scale
        return (
            attach_xy[0] + ct * vx - st * vy,
            attach_xy[1] + st * vx + ct * vy,
        )

    inner_nodes: List[Dict[str, Any]] = []
    for a in mol.GetAtoms():
        idx = a.GetIdx()
        xy = xform(idx)
        if idx == star_idx:
            inner_nodes.append(
                {
                    "local_idx": idx,
                    "node_type": "ExternalConnectionPoint",
                    "external_connection_num": 1,
                    "x": parent_xy[0],
                    "y": parent_xy[1],
                }
            )
        else:
            inner_nodes.append(
                {
                    "local_idx": idx,
                    "node_type": "Element",
                    "element": a.GetAtomicNum(),
                    "charge": a.GetFormalCharge(),
                    "isotope": a.GetIsotope() or None,
                    "x": xy[0],
                    "y": xy[1],
                }
            )

    inner_bonds: List[Dict[str, Any]] = []
    Chem.WedgeMolBonds(mol, conf)
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        order = _RDKIT_TO_NUM.get(b.GetBondType(), 1.0)
        bdir = b.GetBondDir()
        disp = ""
        if bdir == Chem.BondDir.BEGINWEDGE:
            disp = "WedgeBegin"
        elif bdir == Chem.BondDir.BEGINDASH:
            disp = "WedgedHashBegin"
        elif bdir == Chem.BondDir.UNKNOWN:
            disp = "Wavy"
        inner_bonds.append({"a_idx": u, "b_idx": v, "order": order, "display": disp})

    t_layout = compute_superatom_text_layout(label, attach_xy, parent_xy, label_size=label_size)
    return {
        "label": label,
        "text_layout": t_layout,
        "inner_nodes": inner_nodes,
        "inner_bonds": inner_bonds,
        "root_local_idx": root_idx,
        "star_local_idx": star_idx,
    }


_RDKIT_TO_NUM = {
    Chem.BondType.SINGLE: 1.0,
    Chem.BondType.AROMATIC: 1.5,
    Chem.BondType.DOUBLE: 2.0,
    Chem.BondType.TRIPLE: 3.0,
}
