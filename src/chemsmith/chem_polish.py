"""ChemSmith Pro v0.8.5: Custom Chemical Nickname Registry, 3D Depth Fading & Enhanced Stereochemistry.

Dual-native core (Agent 1-line semantic invocation + Human right-click/menu):
1. Open Personal / Lab Custom Nickname Registry (`~/.chemsmith/custom_nicknames.json`):
   - `register_custom_nickname`, `list_custom_nicknames`, `delete_custom_nickname`,
     `lookup_custom_nickname`, `register_selection_as_nickname`.
   - Writable by BOTH users and their own AI Agents; seamlessly wired into `resolve_abbr_smiles`,
     in-place abbreviation expansion/contraction, HRMS/MW, elemental analysis, and stoichiometry.
2. Controllable 3D Structure Perspective / Depth Fading (`apply_depth_fade`):
   - `mode="auto"` detects back-side bonds from 3D crossing Z-order, wedged-hash subtrees, and
     upper-rear ring edges; `mode="manual"` fades explicitly specified back atoms or rings.
   - Directly colors bonds/atoms so depth gradation exports losslessly to CDXML, SVG, and PNG.
3. Enhanced Stereochemistry Annotations & Strict MDL V3000 Collections (`set_stereo_group`,
   `get_stereo_groups`, `inject_v3000_stereo_collections`):
   - Supports `abs`, `and` (`&1`), `or` (`or1`), `rac` (`(±)`), and `clear`.
   - Renders crisp publication annotations next to chiral centers / molecules and injects strict
     `MDLV30/STEABS`, `MDLV30/STERAC<n>`, and `MDLV30/STEREL<n>` blocks on V3000 SDF export.
"""

from __future__ import annotations

import json
import math
import os
import re
from collections import deque
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

from rdkit import Chem, RDLogger

from .snap_align import _item_bbox, _unwrap_item
from .top_journal_primitives import make_vector_text, register_canvas_item
from .workbench.canvas import Canvas, _MolItem, _TextItem, _VectorDrawingItem
from .workbench.rich import normalize_hex_color

__all__ = [
    "get_custom_nicknames_path",
    "register_custom_nickname",
    "list_custom_nicknames",
    "delete_custom_nickname",
    "lookup_custom_nickname",
    "register_selection_as_nickname",
    "apply_depth_fade",
    "set_stereo_group",
    "get_stereo_groups",
    "inject_v3000_stereo_collections",
]


# ---------------------------------------------------------------------------
# 1. Open Personal / Lab Custom Chemical Nickname Registry
# ---------------------------------------------------------------------------

def get_custom_nicknames_path(home: Optional[Union[str, Path]] = None) -> Path:
    """Return the persistent JSON path for user/Agent custom chemical abbreviations."""
    if home is not None:
        base = Path(home).expanduser().resolve()
    else:
        env_home = os.environ.get("CHEMSMITH_HOME", "").strip()
        base = Path(env_home).expanduser().resolve() if env_home else (Path.home() / ".chemsmith")
    return base / "custom_nicknames.json"


def _load_nickname_db(home: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    p = get_custom_nicknames_path(home)
    if not p.is_file():
        return {"version": 1, "entries": {}}
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
        if isinstance(data, dict) and isinstance(data.get("entries"), dict):
            return data
    except Exception:
        pass
    return {"version": 1, "entries": {}}


def _save_nickname_db(data: Dict[str, Any], home: Optional[Union[str, Path]] = None) -> Path:
    p = get_custom_nicknames_path(home)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    tmp.replace(p)
    return p


def _normalize_to_star_smiles(smiles: str) -> Tuple[str, str]:
    """Validate SMILES with RDKit and return (canonical_full_smiles, star_attachment_smiles).

    Accepts either fragment SMILES with an explicit attachment dummy (`[*]...` or `*...`)
    or a plain molecule/substituent SMILES (automatically attaching `[*]` at atom 0).
    """
    raw = str(smiles or "").strip()
    if not raw:
        raise ValueError("SMILES cannot be empty when registering a custom chemical nickname.")
    RDLogger.DisableLog("rdApp.*")
    try:
        rmol = Chem.MolFromSmiles(raw)
        if rmol is None:
            raise ValueError(f"Invalid SMILES for custom nickname: '{raw}'")
        has_star = any(a.GetAtomicNum() == 0 for a in rmol.GetAtoms())
        if has_star:
            star_smi = Chem.MolToSmiles(rmol, isomericSmiles=True)
            # Build capped plain SMILES for display/formula preview (replace [*] with H)
            rw = Chem.RWMol(rmol)
            for idx in reversed([a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0]):
                rw.RemoveAtom(idx)
            try:
                plain_m = rw.GetMol()
                Chem.SanitizeMol(plain_m)
                plain_smi = Chem.MolToSmiles(plain_m, isomericSmiles=True)
            except Exception:
                plain_smi = star_smi
            return plain_smi, star_smi

        # No [*] attachment point provided: attach [*] to atom 0 (first atom in SMILES)
        plain_smi = Chem.MolToSmiles(rmol, isomericSmiles=True)
        rw = Chem.RWMol(rmol)
        if rw.GetNumAtoms() == 0:
            raise ValueError(f"SMILES has no atoms: '{raw}'")
        star_idx = rw.AddAtom(Chem.Atom(0))
        rw.AddBond(star_idx, 0, Chem.BondType.SINGLE)
        star_m = rw.GetMol()
        try:
            Chem.SanitizeMol(star_m)
        except Exception:
            star_m.UpdatePropertyCache(strict=False)
        star_smi = Chem.MolToSmiles(star_m, isomericSmiles=True)
        return plain_smi, star_smi
    finally:
        RDLogger.EnableLog("rdApp.*")


def register_custom_nickname(
    abbr: str,
    smiles: str,
    *,
    category: str = "custom",
    note: str = "",
    density: Optional[float] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Register or update a personal/lab chemical abbreviation in `~/.chemsmith/custom_nicknames.json`."""
    label = str(abbr or "").strip()
    if not label:
        raise ValueError("Abbreviation name cannot be empty.")
    plain_smi, star_smi = _normalize_to_star_smiles(smiles)

    db = _load_nickname_db(home)
    entries = db.setdefault("entries", {})
    # Remove any case-variant duplicate key before storing canonical case
    for existing_k in [k for k in list(entries.keys()) if k.lower() == label.lower() and k != label]:
        entries.pop(existing_k, None)

    entry: Dict[str, Any] = {
        "abbr": label,
        "star_smiles": star_smi,
        "smiles": plain_smi,
        "category": str(category or "custom").strip() or "custom",
        "note": str(note or "").strip(),
        "updated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    if density is not None and float(density) > 0:
        entry["density"] = round(float(density), 4)
    entries[label] = entry
    path = _save_nickname_db(db, home)
    return {
        "ok": True,
        "abbr": label,
        "star_smiles": star_smi,
        "smiles": plain_smi,
        "category": entry["category"],
        "path": str(path),
        "total_custom_nicknames": len(entries),
    }


def _wrap_star_smiles_with_linker(star_smiles: str, linker_atom: str) -> Optional[str]:
    """Derive `[*]O-<R>`, `[*]S-<R>`, or `[*]N-<R>` from a custom `[*]-<R>` fragment SMILES."""
    RDLogger.DisableLog("rdApp.*")
    try:
        rm = Chem.MolFromSmiles(star_smiles)
        if rm is None:
            return None
        star_idx = next((a.GetIdx() for a in rm.GetAtoms() if a.GetAtomicNum() == 0), None)
        if star_idx is None:
            return None
        nbs = list(rm.GetAtomWithIdx(star_idx).GetNeighbors())
        if not nbs:
            return None
        root_idx = nbs[0].GetIdx()
        rw = Chem.RWMol(rm)
        z_map = {"O": 8, "S": 16, "N": 7}
        z = z_map.get(linker_atom.upper())
        if z is None:
            return None
        # Convert original dummy [*] into the heteroatom linker (O/S/N), then attach a new [*] to it
        rw.GetAtomWithIdx(star_idx).SetAtomicNum(z)
        new_star = rw.AddAtom(Chem.Atom(0))
        rw.AddBond(new_star, star_idx, Chem.BondType.SINGLE)
        out_m = rw.GetMol()
        try:
            Chem.SanitizeMol(out_m)
        except Exception:
            out_m.UpdatePropertyCache(strict=False)
        return Chem.MolToSmiles(out_m, isomericSmiles=True)
    except Exception:
        return None
    finally:
        RDLogger.EnableLog("rdApp.*")


def lookup_custom_nickname(
    abbr: str,
    *,
    home: Optional[Union[str, Path]] = None,
) -> Optional[Tuple[str, str]]:
    """Look up a custom nickname (case-insensitive) including automatic O/S/NH & left-flipped derivatives.

    For example, registering `ABz` (`[*]C(=O)c1ccccc1C#CC2CC2`) automatically resolves `ABz`,
    `OABz`, left-flipped `ABzO`, `SABz`, `ABzS`, `NHABz`, and `ABzHN` with exact MW/HRMS!
    """
    clean = str(abbr or "").strip(" -·•")
    if not clean:
        return None
    db = _load_nickname_db(home)
    entries = db.get("entries") or {}
    if not entries:
        return None

    def _find_exact(tok: str) -> Optional[Tuple[str, str]]:
        if tok in entries:
            e = entries[tok]
            return str(e.get("abbr", tok)), str(e.get("star_smiles", ""))
        low_t = tok.lower()
        for k, e in entries.items():
            if str(k).lower() == low_t:
                return str(e.get("abbr", k)), str(e.get("star_smiles", ""))
        return None

    direct = _find_exact(clean)
    if direct is not None:
        return direct

    # Automatic heteroatom prefix & left-flipped suffix resolution (e.g., OABz / ABzO / SABz / NHABz)
    low = clean.lower()
    patterns: Tuple[Tuple[str, str, str], ...] = (
        ("prefix", "nh", "N"),
        ("suffix", "hn", "N"),
        ("suffix", "nh", "N"),
        ("prefix", "o", "O"),
        ("suffix", "o", "O"),
        ("prefix", "s", "S"),
        ("suffix", "s", "S"),
    )
    for pos, aff, linker in patterns:
        if pos == "prefix" and low.startswith(aff) and len(clean) > len(aff) + 1:
            base = clean[len(aff):]
        elif pos == "suffix" and low.endswith(aff) and len(clean) > len(aff) + 1:
            base = clean[:-len(aff)]
        else:
            continue
        hit = _find_exact(base)
        if hit is not None and hit[1]:
            wrapped = _wrap_star_smiles_with_linker(hit[1], linker)
            if wrapped:
                canon_prefix = "NH" if linker == "N" else linker
                return f"{canon_prefix}{hit[0]}", wrapped
    return None


def list_custom_nicknames(
    *,
    query: str = "",
    category: str = "",
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """List personal/lab custom chemical abbreviations with optional keyword or category filtering."""
    db = _load_nickname_db(home)
    entries = db.get("entries") or {}
    q = str(query or "").strip().lower()
    cat = str(category or "").strip().lower()
    out: List[Dict[str, Any]] = []
    for _, e in sorted(entries.items(), key=lambda kv: kv[0].lower()):
        if cat and str(e.get("category", "")).lower() != cat:
            continue
        if q:
            hay = f"{e.get('abbr', '')} {e.get('smiles', '')} {e.get('note', '')} {e.get('category', '')}".lower()
            if q not in hay:
                continue
        out.append(dict(e))
    return {
        "ok": True,
        "count": len(out),
        "path": str(get_custom_nicknames_path(home)),
        "entries": out,
    }


def delete_custom_nickname(
    abbr: str,
    *,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Delete a custom abbreviation by name (case-insensitive)."""
    target = str(abbr or "").strip()
    db = _load_nickname_db(home)
    entries = db.get("entries") or {}
    removed: Optional[str] = None
    for k in list(entries.keys()):
        if k.lower() == target.lower():
            entries.pop(k, None)
            removed = k
            break
    if removed is None:
        return {"ok": False, "error": f"Custom nickname '{target}' not found."}
    _save_nickname_db(db, home)
    return {"ok": True, "deleted": removed, "remaining": len(entries)}


def register_selection_as_nickname(
    wb: Canvas,
    mol_name: str,
    abbr: str,
    *,
    atom_refs: Optional[Sequence[Union[int, str]]] = None,
    category: str = "custom",
    note: str = "",
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Extract a whole molecule or selected sub-fragment from canvas and register as a custom nickname."""
    from .surgical import _build_expanded_rdkit_from_mol, _build_rdkit_from_mol, _get_mol_item, _resolve_atom_ref

    item, mol = _get_mol_item(wb, mol_name)
    if atom_refs:
        sel_nids = {_resolve_atom_ref(wb, item, mol, r) for r in atom_refs}
        rmol, n2i, _ = _build_rdkit_from_mol(mol)
        if rmol is None:
            raise ValueError(f"Could not convert molecule '{mol_name}' for nickname extraction.")
        keep_idx = {n2i[nid] for nid in sel_nids if nid in n2i}
        if not keep_idx:
            raise ValueError("None of the specified atoms could be mapped into the fragment.")
        rw = Chem.RWMol(rmol)
        # Replace boundary bonds to excluded atoms with a [*] attachment dummy
        attach_targets: List[int] = []
        for b in rmol.GetBonds():
            u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if (u in keep_idx) ^ (v in keep_idx):
                attach_targets.append(u if u in keep_idx else v)
        for idx in sorted(set(range(rw.GetNumAtoms())) - keep_idx, reverse=True):
            rw.RemoveAtom(idx)
        # Remap surviving indices
        old_to_new: Dict[int, int] = {}
        new_i = 0
        for old_i in sorted(keep_idx):
            old_to_new[old_i] = new_i
            new_i += 1
        if attach_targets:
            root_new = old_to_new[attach_targets[0]]
            star_idx = rw.AddAtom(Chem.Atom(0))
            rw.AddBond(star_idx, root_new, Chem.BondType.SINGLE)
        frag_m = rw.GetMol()
        try:
            Chem.SanitizeMol(frag_m)
        except Exception:
            frag_m.UpdatePropertyCache(strict=False)
        smi = Chem.MolToSmiles(frag_m, isomericSmiles=True)
    else:
        rmol = _build_expanded_rdkit_from_mol(mol)
        if rmol is None:
            raise ValueError(f"Could not convert molecule '{mol_name}' to SMILES.")
        smi = Chem.MolToSmiles(rmol, isomericSmiles=True)

    return register_custom_nickname(abbr, smi, category=category, note=note, home=home)


# ---------------------------------------------------------------------------
# 2. Controllable 3D Structure Perspective / Depth Fading (`apply_depth_fade`)
# ---------------------------------------------------------------------------

def _mol_adj_map(mol: Any) -> Dict[str, List[Tuple[str, Dict[str, Any]]]]:
    adj: Dict[str, List[Tuple[str, Dict[str, Any]]]] = {nid: [] for nid in mol._nodes}
    for b in mol._bonds:
        u, v = str(b.get("b", "")), str(b.get("e", ""))
        if u in adj and v in adj:
            adj[u].append((v, b))
            adj[v].append((u, b))
    return adj


def apply_depth_fade(
    wb: Canvas,
    mol_name: str,
    *,
    mode: str = "auto",
    back_atoms: Optional[Sequence[Union[int, str]]] = None,
    back_ring: Optional[str] = None,
    fade_color: str = "#94A3B8",
    mid_color: str = "#475569",
    front_color: str = "#000000",
    reset: bool = False,
) -> Dict[str, Any]:
    """Apply controllable 3D perspective depth fading (ChemDraw Structure Perspective upgraded).

    - `reset=True`: Restores all atoms and bonds of `mol_name` back to `front_color` (`#000000`).
    - `mode="manual"` (or whenever `back_atoms` / `back_ring` is given): Fades those specified
      atoms and their incident non-foreground bonds to `fade_color`, preserving crisp black foreground.
    - `mode="auto"`: Automatically detects back-side depth cues from:
      1) 3D crossing Z-order (`crossing_bonds` / lower Z-index bonds);
      2) Wedged-hash (`WedgedHashBegin`) bonds and their terminal/exocyclic subtrees;
      3) Upper-rear bonds of 3D chairs/cages/rings (atoms in the top 35% Y band not attached to
         foreground `WedgeBegin`/`Bold` bonds).
    """
    from .surgical import _check_not_locked, _find_small_rings, _get_mol_item, _resolve_atom_ref

    item, mol = _get_mol_item(wb, mol_name)
    _check_not_locked(item)
    fg_hex = normalize_hex_color(front_color, default="#000000")
    fade_hex = normalize_hex_color(fade_color, default="#94A3B8")
    mid_hex = normalize_hex_color(mid_color, default="#475569")

    if reset:
        for nd in mol._nodes.values():
            nd["color"] = fg_hex
        for b in mol._bonds:
            b["color"] = fg_hex
        if isinstance(wb.metadata, dict) and isinstance(wb.metadata.get("depth_fade"), dict):
            wb.metadata["depth_fade"].pop(mol_name, None)
        return {
            "ok": True,
            "mol_name": mol_name,
            "mode": "reset",
            "faded_bonds": 0,
            "faded_atoms": 0,
        }

    adj = _mol_adj_map(mol)
    rings = _find_small_rings(mol)
    ring_atoms: Set[str] = set()
    for r in rings:
        ring_atoms.update(r)

    # Identify explicit foreground bonds (WedgeBegin / Bold)
    front_bonds: Set[int] = set()
    front_nodes: Set[str] = set()
    for idx_b, b in enumerate(mol._bonds):
        disp = str(b.get("display", "") or "").lower()
        if "wedgebegin" in disp or disp == "bold" or "bold" in disp:
            front_bonds.add(idx_b)
            front_nodes.add(str(b.get("b")))
            front_nodes.add(str(b.get("e")))

    back_nodes: Set[str] = set()
    back_bonds: Set[int] = set()
    mid_bonds: Set[int] = set()

    use_manual = str(mode or "auto").strip().lower() == "manual" or bool(back_atoms) or bool(back_ring)

    if use_manual:
        for ref in back_atoms or ():
            try:
                back_nodes.add(_resolve_atom_ref(wb, item, mol, ref))
            except Exception:
                pass
        if back_ring:
            rs = str(back_ring).strip().upper()
            if rs.startswith("R") and rs[1:].isdigit():
                r_idx = int(rs[1:]) - 1
                if 0 <= r_idx < len(rings):
                    back_nodes.update(rings[r_idx])
        for idx_b, b in enumerate(mol._bonds):
            u, v = str(b.get("b")), str(b.get("e"))
            if u in back_nodes and v in back_nodes:
                back_bonds.add(idx_b)
            elif (u in back_nodes or v in back_nodes) and idx_b not in front_bonds:
                mid_bonds.add(idx_b)
    else:
        # Auto depth cue 1: 3D bond crossings (bonds marked as passing underneath another bond)
        for idx_b, b in enumerate(mol._bonds):
            if b.get("crossing_bonds") or b.get("under_crossing"):
                back_bonds.add(idx_b)

        # Auto depth cue 2: WedgedHash bonds and their outward non-ring subtrees
        for idx_b, b in enumerate(mol._bonds):
            disp = str(b.get("display", "") or "").lower()
            if "hash" in disp:
                back_bonds.add(idx_b)
                u, v = str(b.get("b")), str(b.get("e"))
                # Walk outward from the terminal/exocyclic end of the hash bond
                seeds = [n for n in (u, v) if n not in ring_atoms] or [v]
                for seed in seeds:
                    if seed in front_nodes:
                        continue
                    q: deque = deque([seed])
                    visited: Set[str] = {u if seed == v else v}
                    while q:
                        cur = q.popleft()
                        if cur in visited or cur in front_nodes:
                            continue
                        visited.add(cur)
                        back_nodes.add(cur)
                        for nb, nb_bond in adj.get(cur, ()):
                            if nb not in visited and nb not in ring_atoms and nb not in front_nodes:
                                q.append(nb)

        # Auto depth cue 3: Upper-rear edges of rings/cages (top 36% of molecule Y range)
        ys = [float(nd["y"]) for nd in mol._nodes.values()]
        if ys:
            y_min, y_max = min(ys), max(ys)
            y_span = max(1.0, y_max - y_min)
            back_y_cut = y_min + 0.36 * y_span
            mid_y_cut = y_min + 0.56 * y_span
            for idx_b, b in enumerate(mol._bonds):
                if idx_b in front_bonds or idx_b in back_bonds:
                    continue
                u, v = str(b.get("b")), str(b.get("e"))
                if u in front_nodes and v in front_nodes:
                    continue
                yu, yv = float(mol._nodes[u]["y"]), float(mol._nodes[v]["y"])
                ymid = 0.5 * (yu + yv)
                if ymid <= back_y_cut:
                    back_bonds.add(idx_b)
                    if u not in front_nodes and yu <= back_y_cut:
                        back_nodes.add(u)
                    if v not in front_nodes and yv <= back_y_cut:
                        back_nodes.add(v)
                elif ymid <= mid_y_cut and (u in back_nodes or v in back_nodes):
                    mid_bonds.add(idx_b)

        # Propagate back_bonds to any bond completely connecting back_nodes
        for idx_b, b in enumerate(mol._bonds):
            if idx_b in front_bonds:
                continue
            u, v = str(b.get("b")), str(b.get("e"))
            if u in back_nodes and v in back_nodes:
                back_bonds.add(idx_b)

    # Apply colors cleanly
    for nid, nd in mol._nodes.items():
        if nid in front_nodes and not use_manual:
            nd["color"] = fg_hex
        elif nid in back_nodes:
            nd["color"] = fade_hex
        else:
            nd["color"] = fg_hex

    for idx_b, b in enumerate(mol._bonds):
        if idx_b in front_bonds and not use_manual:
            b["color"] = fg_hex
        elif idx_b in back_bonds:
            b["color"] = fade_hex
        elif idx_b in mid_bonds:
            b["color"] = mid_hex
        else:
            b["color"] = fg_hex

    if isinstance(wb.metadata, dict):
        df_map = wb.metadata.setdefault("depth_fade", {})
        df_map[mol_name] = {
            "mode": "manual" if use_manual else "auto",
            "fade_color": fade_hex,
            "mid_color": mid_hex,
            "back_atoms": sorted(back_nodes),
        }

    return {
        "ok": True,
        "mol_name": mol_name,
        "mode": "manual" if use_manual else "auto",
        "faded_bonds": len(back_bonds),
        "mid_bonds": len(mid_bonds),
        "faded_atoms": len(back_nodes),
        "fade_color": fade_hex,
    }


# ---------------------------------------------------------------------------
# 3. Enhanced Stereochemistry Annotations & Strict V3000 Collections
# ---------------------------------------------------------------------------

_STEREO_GROUP_ALIASES: Dict[str, str] = {
    "abs": "abs",
    "absolute": "abs",
    "and": "and",
    "&": "and",
    "rel": "and",
    "relative": "and",
    "rac": "rac",
    "racemic": "rac",
    "±": "rac",
    "(±)": "rac",
    "or": "or",
    "either": "or",
    "clear": "clear",
    "none": "clear",
    "remove": "clear",
}


def _stereo_display_text(gtype: str, group_id: int) -> str:
    if gtype == "abs":
        return "abs"
    if gtype == "and":
        return f"&{max(1, int(group_id))}"
    if gtype == "or":
        return f"or{max(1, int(group_id))}"
    if gtype == "rac":
        return "(±)"
    return ""


def get_stereo_groups(wb: Canvas, mol_name: Optional[str] = None) -> Dict[str, List[Dict[str, Any]]]:
    """Return stored enhanced stereochemistry group metadata on the canvas."""
    if not isinstance(wb.metadata, dict):
        return {}
    raw = wb.metadata.get("stereo_groups")
    if not isinstance(raw, dict):
        return {}
    if mol_name is not None:
        return {mol_name: list(raw.get(mol_name) or [])}
    return {str(k): list(v) for k, v in raw.items() if isinstance(v, list)}


def _remove_stereo_annotations_for_mol(wb: Canvas, mol_name: str) -> int:
    tag = f"stereo_grp:{mol_name}"
    to_remove = [
        it
        for it in list(wb._items)
        if tag in (getattr(it, "tags", None) or ())
        or str(getattr(it, "name", "")).startswith(f"__stereo_grp_{mol_name}_")
    ]
    for it in to_remove:
        if it in wb._items:
            wb._items.remove(it)
        if getattr(it, "name", None):
            wb._named.pop(it.name, None)
        if getattr(it, "item_id", None):
            wb._by_id.pop(it.item_id, None)
    return len(to_remove)


def set_stereo_group(
    wb: Canvas,
    mol_name: str,
    group_type: str = "rac",
    *,
    atoms: Optional[Sequence[Union[int, str]]] = None,
    group_id: int = 1,
    annotate: bool = True,
    color: str = "#1D4ED8",
) -> Dict[str, Any]:
    """Attach enhanced stereochemistry group (`abs`, `&1`, `or1`, `(±)` / `rac`) to a molecule or chiral centers.

    Stores machine-readable metadata in `wb.metadata["stereo_groups"]` (consumed by V3000 SDF export)
    and optionally renders crisp publication labels directly next to chiral centers or underneath the molecule.
    """
    from .surgical import _build_rdkit_from_mol, _get_mol_item, _pick_best_growth_angle_deg, _resolve_atom_ref

    item, mol = _get_mol_item(wb, mol_name)
    norm_type = _STEREO_GROUP_ALIASES.get(str(group_type or "rac").strip().lower())
    if norm_type is None:
        raise ValueError(f"Unsupported stereo group_type '{group_type}'. Use: abs, and, or, rac, clear.")

    if not isinstance(wb.metadata, dict):
        wb.metadata = {}
    sg_store: Dict[str, List[Dict[str, Any]]] = wb.metadata.setdefault("stereo_groups", {})

    if norm_type == "clear":
        removed_ann = _remove_stereo_annotations_for_mol(wb, mol_name)
        sg_store.pop(mol_name, None)
        return {
            "ok": True,
            "mol_name": mol_name,
            "group_type": "clear",
            "removed_annotations": removed_ann,
        }

    # Resolve target chiral center atoms (or auto-discover via RDKit)
    resolved_nids: List[str] = []
    if atoms:
        for ref in atoms:
            resolved_nids.append(_resolve_atom_ref(wb, item, mol, ref))
    else:
        rmol, _, i2n = _build_rdkit_from_mol(mol)
        if rmol is not None:
            try:
                centers = Chem.FindMolChiralCenters(rmol, includeUnassigned=True)
                for a_idx, _ in centers:
                    if a_idx in i2n and i2n[a_idx] in mol._nodes:
                        resolved_nids.append(i2n[a_idx])
            except Exception:
                pass
        # Fallback: look for wedge/hash origin atoms
        if not resolved_nids:
            for b in mol._bonds:
                disp = str(b.get("display", "") or "").lower()
                if "wedge" in disp or "hash" in disp:
                    u = str(b.get("b"))
                    if u in mol._nodes and u not in resolved_nids:
                        resolved_nids.append(u)

    gid = max(1, int(group_id))
    lbl_text = _stereo_display_text(norm_type, gid)
    col_hex = normalize_hex_color(color, default="#1D4ED8")
    bl = max(1.0, float(wb.bond_length or 25.2))

    # Idempotently replace previous annotations/groups on same molecule (or merge if distinct group_id)
    prev_groups = [
        g for g in (sg_store.get(mol_name) or [])
        if not (g.get("type") == norm_type and int(g.get("group_id", 1)) == gid)
    ]
    if not atoms:
        # Whole-molecule stereo group overrides previous whole-mol entries cleanly
        prev_groups = []
    prev_groups.append(
        {
            "type": norm_type,
            "group_id": gid,
            "label": lbl_text,
            "atoms": list(resolved_nids),
            "color": col_hex,
        }
    )
    sg_store[mol_name] = prev_groups

    # Re-render crisp annotations for this molecule
    _remove_stereo_annotations_for_mol(wb, mol_name)
    created_labels: List[str] = []
    if annotate:
        mx0, my0, mx1, my1 = _item_bbox(item)
        tag = f"stereo_grp:{mol_name}"
        for g_idx, g in enumerate(prev_groups):
            g_lbl = str(g["label"])
            g_col = str(g.get("color", col_hex))
            g_nids = list(g.get("atoms") or [])
            if g["type"] == "rac" and not atoms:
                # Molecule-level racemic `(±)` sits cleanly below center-right of molecule
                tname = f"__stereo_grp_{mol_name}_{g_idx}"
                ti = make_vector_text(
                    g_lbl,
                    x=0.5 * (mx0 + mx1),
                    y=my1 + 0.42 * bl,
                    size=max(8.5, float(wb.label_size or 11.0) * 0.85),
                    color=g_col,
                    bold=True,
                    just="Center",
                )
                ti.name = tname
                ti.semantic_role = "stereo_group_label"
                ti.tags = [tag]
                register_canvas_item(wb, ti)
                created_labels.append(tname)
            elif g_nids:
                # Collect existing canvas text boxes (e.g., CIP (R)/(S) labels) so stereo group labels never collide!
                existing_txt_pts: List[Tuple[float, float]] = []
                for it_ex in wb._items:
                    if it_ex is item or not hasattr(it_ex, "bbox"):
                        continue
                    ex_role = str(getattr(it_ex, "semantic_role", "") or "").lower()
                    ex_nm = str(getattr(it_ex, "name", "") or "").lower()
                    if "cip" in ex_role or "cip" in ex_nm or it_ex.__class__.__name__ == "_TextItem":
                        ebb = it_ex.bbox() if callable(it_ex.bbox) else it_ex.bbox
                        existing_txt_pts.append((0.5 * (ebb[0] + ebb[2]), 0.5 * (ebb[1] + ebb[3])))
                for a_i, nid in enumerate(g_nids):
                    if nid not in mol._nodes:
                        continue
                    nd = mol._nodes[nid]
                    base_ang = _pick_best_growth_angle_deg(mol, nid)
                    # Candidate angles around the chiral center; pick one that avoids both bonds and existing text
                    nbr_angs = []
                    for bd in mol._bonds:
                        other = None
                        if str(bd.get("b")) == nid:
                            other = str(bd.get("e"))
                        elif str(bd.get("e")) == nid:
                            other = str(bd.get("b"))
                        if other and other in mol._nodes:
                            ond = mol._nodes[other]
                            nbr_angs.append(math.degrees(math.atan2(float(ond["y"]) - float(nd["y"]), float(ond["x"]) - float(nd["x"]))) % 360.0)
                    best_pt = (
                        float(nd["x"]) + 0.62 * bl * math.cos(math.radians(base_ang)),
                        float(nd["y"]) + 0.62 * bl * math.sin(math.radians(base_ang)),
                    )
                    best_score = -1e9
                    for cand_off in (0.0, 180.0, 90.0, -90.0, 135.0, -135.0, 45.0, -45.0):
                        ang_c = (base_ang + cand_off) % 360.0
                        rad_c = math.radians(ang_c)
                        cx_c = float(nd["x"]) + 0.64 * bl * math.cos(rad_c)
                        cy_c = float(nd["y"]) + 0.64 * bl * math.sin(rad_c)
                        min_b_ang = min(
                            (min((ang_c - na) % 360.0, (na - ang_c) % 360.0) for na in nbr_angs),
                            default=90.0,
                        )
                        min_txt_d = min(
                            (math.hypot(cx_c - ex_x, cy_c - ex_y) for ex_x, ex_y in existing_txt_pts),
                            default=3.0 * bl,
                        )
                        score = min(min_b_ang, 75.0) * 0.45 + min(min_txt_d / bl, 1.4) * 45.0 - (0.0 if cand_off == 0.0 else 2.0)
                        if score > best_score:
                            best_score = score
                            best_pt = (cx_c, cy_c)
                    tx, ty = best_pt
                    existing_txt_pts.append((tx, ty))
                    tname = f"__stereo_grp_{mol_name}_{g_idx}_{a_i}"
                    ti = make_vector_text(
                        g_lbl,
                        x=tx,
                        y=ty,
                        size=max(8.0, float(wb.label_size or 11.0) * 0.78),
                        color=g_col,
                        bold=True,
                        just="Center",
                    )
                    ti.name = tname
                    ti.semantic_role = "stereo_group_label"
                    ti.tags = [tag]
                    register_canvas_item(wb, ti)
                    created_labels.append(tname)
            else:
                # No chiral center detected yet -> place cleanly at top-right corner of molecule
                tname = f"__stereo_grp_{mol_name}_{g_idx}"
                ti = make_vector_text(
                    g_lbl,
                    x=mx1 + 0.35 * bl,
                    y=my0 + 0.25 * bl,
                    size=max(8.5, float(wb.label_size or 11.0) * 0.85),
                    color=g_col,
                    bold=True,
                    just="Left",
                )
                ti.name = tname
                ti.semantic_role = "stereo_group_label"
                ti.tags = [tag]
                register_canvas_item(wb, ti)
                created_labels.append(tname)

    return {
        "ok": True,
        "mol_name": mol_name,
        "group_type": norm_type,
        "group_id": gid,
        "label": lbl_text,
        "atoms": resolved_nids,
        "annotations": created_labels,
    }


def inject_v3000_stereo_collections(
    mol_block: str,
    groups: Sequence[Dict[str, Any]],
    nid_to_idx: Dict[str, int],
) -> str:
    """Inject standard MDL V3000 enhanced stereochemistry collection lines (`STEABS`/`STERAC`/`STEREL`)."""
    if not groups or "M  V30 END CTAB" not in mol_block:
        return mol_block

    col_lines: List[str] = []
    for g in groups:
        gtype = str(g.get("type", "")).lower()
        gid = max(1, int(g.get("group_id", 1)))
        # MDL V3000 atom indices are 1-based
        a_indices = sorted(
            {nid_to_idx[nid] + 1 for nid in (g.get("atoms") or []) if nid in nid_to_idx}
        )
        if not a_indices:
            continue
        atom_str = " ".join(str(i) for i in a_indices)
        if gtype == "abs":
            col_lines.append(f"M  V30 MDLV30/STEABS ATOMS=({len(a_indices)} {atom_str})")
        elif gtype in ("and", "rac"):
            col_lines.append(f"M  V30 MDLV30/STERAC{gid} ATOMS=({len(a_indices)} {atom_str})")
        elif gtype == "or":
            col_lines.append(f"M  V30 MDLV30/STEREL{gid} ATOMS=({len(a_indices)} {atom_str})")

    if not col_lines:
        return mol_block

    # Avoid duplicating an existing COLLECTION block if RDKit already emitted one
    if "M  V30 BEGIN COLLECTION" in mol_block:
        return mol_block.replace(
            "M  V30 END COLLECTION",
            "\n".join(col_lines) + "\nM  V30 END COLLECTION",
            1,
        )
    block = "M  V30 BEGIN COLLECTION\n" + "\n".join(col_lines) + "\nM  V30 END COLLECTION\n"
    return mol_block.replace("M  V30 END CTAB", block + "M  V30 END CTAB", 1)
