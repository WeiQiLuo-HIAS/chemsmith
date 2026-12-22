"""ChemSmith Pro v0.8.9 Core 3: 2D Protein-Ligand Interaction Diagram (LigPlot/MOE Style) & Cyclic/Disulfide/HELM Peptides.

Agent-First Design (zero manual trigonometry or overlap headaches):
1. `add_ligand_interaction_2d`: Surrounds any canvas ligand (or SMILES/drug name) with color-coded
   amino-acid residue bubbles sorted angularly around their target ligand atoms to eliminate line
   crossings, drawing crisp H-bond dashed lines + Å distances, salt bridges, pi-pi stacking arcs,
   halogen bonds, and classic hydrophobic eyelash arcs!
2. `build_cyclic_or_helm_peptide`: Parses standard HELM notation (e.g.
   `PEPTIDE1{A.G.C.F.C.K}$PEPTIDE1,PEPTIDE1,3:R3-5:R3$$$`) or dash-separated sequences with
   non-natural amino acids (`D-Ala`, `Aib`, `Orn`, `Cit`, `NMe-Gly`, `Cha`, `PEG4`, `Ac`, `NH2`,
   `MMAE`, etc.), laying out crisp cyclic macrocycle rings (`cyclic=True`) and/or `S-S` disulfide
   bridges (`disulfides=[(3, 5)]`).
"""

from __future__ import annotations

import math
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .chem_name import name_to_structure
from .labware_and_tlc import _resolve_center
from .reaction_workflow import _unique_name
from .snap_align import _item_bbox, _unwrap_item
from .surgical import _get_mol_item, _resolve_atom_ref
from .top_journal_primitives import make_vector_text, register_canvas_item, style_metrics
from .workbench.canvas import Canvas, _VectorDrawingItem
from .workbench.mol import Mol, _DEFAULT_BL
from .workbench.rich import measure_rich_spans, normalize_hex_color, parse_workbench_text

__all__ = [
    "NON_NATURAL_MONOMERS",
    "add_ligand_interaction_2d",
    "parse_helm_peptide",
    "build_cyclic_or_helm_peptide",
]

# Residue chemical class colors (classic MOE / Maestro publication palette)
_RES_STYLE: Dict[str, Tuple[str, str]] = {
    # Acidic (negatively charged) -> soft rose
    "ASP": ("#FEE2E2", "#DC2626"), "GLU": ("#FEE2E2", "#DC2626"),
    # Basic (positively charged) -> soft sky blue
    "LYS": ("#DBEAFE", "#2563EB"), "ARG": ("#DBEAFE", "#2563EB"), "HIS": ("#DBEAFE", "#2563EB"),
    # Polar uncharged -> soft teal/emerald
    "SER": ("#CCFBF1", "#0D9488"), "THR": ("#CCFBF1", "#0D9488"), "ASN": ("#CCFBF1", "#0D9488"),
    "GLN": ("#CCFBF1", "#0D9488"), "TYR": ("#CCFBF1", "#0D9488"), "CYS": ("#FEF3C7", "#D97706"),
    # Hydrophobic / aromatic -> soft sage/slate
    "ALA": ("#DCFCE7", "#15803D"), "VAL": ("#DCFCE7", "#15803D"), "LEU": ("#DCFCE7", "#15803D"),
    "ILE": ("#DCFCE7", "#15803D"), "MET": ("#DCFCE7", "#15803D"), "PRO": ("#DCFCE7", "#15803D"),
    "PHE": ("#DCFCE7", "#15803D"), "TRP": ("#DCFCE7", "#15803D"), "GLY": ("#F1F5F9", "#475569"),
    # Water / metal
    "HOH": ("#E0F2FE", "#0284C7"), "H2O": ("#E0F2FE", "#0284C7"), "WAT": ("#E0F2FE", "#0284C7"),
    "ZN": ("#E2E8F0", "#334155"), "MG": ("#E2E8F0", "#334155"),
}

_INTERACTION_STYLE: Dict[str, Tuple[str, str]] = {
    "hbond": ("#16A34A", "H-bond"),
    "h_bond": ("#16A34A", "H-bond"),
    "salt_bridge": ("#7C3AED", "Salt bridge"),
    "pi_pi": ("#EA580C", "π–π stacking"),
    "cation_pi": ("#D97706", "Cation–π"),
    "halogen_bond": ("#0284C7", "Halogen bond"),
    "metal_coord": ("#475569", "Metal coord."),
    "hydrophobic": ("#B45309", "Hydrophobic"),
}

_INTERACTION_ALIASES: Dict[str, str] = {
    "h_bond": "hbond",
    "hydrogen_bond": "hbond",
    "pi_stack": "pi_pi",
    "pi_stacking": "pi_pi",
    "pi": "pi_pi",
    "salt": "salt_bridge",
    "halogen": "halogen_bond",
    "metal": "metal_coord",
}

_AA1_TO_3: Dict[str, str] = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
    "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
    "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
    "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
}

NON_NATURAL_MONOMERS: Dict[str, Dict[str, str]] = {
    "d-ala": {"label": "D-Ala", "fill": "#EDE9FE", "stroke": "#7C3AED"},
    "d-phe": {"label": "D-Phe", "fill": "#EDE9FE", "stroke": "#7C3AED"},
    "d-pro": {"label": "D-Pro", "fill": "#EDE9FE", "stroke": "#7C3AED"},
    "d-arg": {"label": "D-Arg", "fill": "#EDE9FE", "stroke": "#7C3AED"},
    "d-trp": {"label": "D-Trp", "fill": "#EDE9FE", "stroke": "#7C3AED"},
    "aib": {"label": "Aib", "fill": "#FEF3C7", "stroke": "#D97706"},
    "orn": {"label": "Orn", "fill": "#DBEAFE", "stroke": "#2563EB"},
    "cit": {"label": "Cit", "fill": "#CCFBF1", "stroke": "#0D9488"},
    "sar": {"label": "Sar", "fill": "#FEF3C7", "stroke": "#D97706"},
    "nme-gly": {"label": "NMe-G", "fill": "#FEF3C7", "stroke": "#D97706"},
    "cha": {"label": "Cha", "fill": "#DCFCE7", "stroke": "#15803D"},
    "nal": {"label": "Nal", "fill": "#DCFCE7", "stroke": "#15803D"},
    "bip": {"label": "Bip", "fill": "#DCFCE7", "stroke": "#15803D"},
    "peg2": {"label": "PEG2", "fill": "#E0F2FE", "stroke": "#0284C7"},
    "peg4": {"label": "PEG4", "fill": "#E0F2FE", "stroke": "#0284C7"},
    "ac": {"label": "Ac", "fill": "#F1F5F9", "stroke": "#475569"},
    "nh2": {"label": "NH2", "fill": "#F1F5F9", "stroke": "#475569"},
    "biotin": {"label": "Biotin", "fill": "#FCE7F3", "stroke": "#DB2777"},
    "fitc": {"label": "FITC", "fill": "#ECFCCB", "stroke": "#65A30D"},
    "mmae": {"label": "MMAE", "fill": "#FEE2E2", "stroke": "#DC2626"},
    "vc-pab": {"label": "VC-PAB", "fill": "#E0E7FF", "stroke": "#4F46E5"},
}


def _residue_palette(res_name: str) -> Tuple[str, str]:
    m = re.match(r"^([A-Za-z0-9]{2,4})", str(res_name or "").strip())
    key = m.group(1).upper() if m else ""
    if key in _RES_STYLE:
        return _RES_STYLE[key]
    if key[:3] in _RES_STYLE:
        return _RES_STYLE[key[:3]]
    return ("#F1F5F9", "#334155")


# ---------------------------------------------------------------------------
# 1. 2D Protein-Ligand Interaction Diagram (`add_ligand_interaction_2d`)
# ---------------------------------------------------------------------------

def add_ligand_interaction_2d(
    wb: Canvas,
    mol_or_smiles: str,
    interactions: Sequence[Dict[str, Any]],
    *,
    title: Optional[str] = None,
    ring_pad_bl: float = 2.6,
    show_legend: bool = True,
    at_bl: Optional[Sequence[float]] = None,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Generate a LigPlot/MOE-style 2D protein-ligand interaction diagram around a live canvas molecule or SMILES."""
    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    lsz = max(7.2, sm["label_size"] * 0.80)

    # Resolve existing canvas molecule OR stamp new ligand from SMILES/name
    mol_name = str(mol_or_smiles or "").strip()
    mol_item = None
    mol_obj = None
    try:
        mol_item, mol_obj = _get_mol_item(wb, mol_name)
    except Exception:
        smi = mol_name
        try:
            nres = name_to_structure(mol_name, allow_online=False)
            if nres.get("ok") and nres.get("smiles"):
                smi = str(nres["smiles"])
        except Exception:
            pass
        m = Mol.stamp(smi, bond_length=bl, label_size=float(wb.label_size or 11.0))
        mol_name = _unique_name(wb, str(name or "ligand"))
        cx_in, cy_in = (float(at_bl[0]) * bl, float(at_bl[1]) * bl) if (at_bl and len(at_bl) >= 2) else (0.0, 0.0)
        wb.place(m, align_cx=cx_in, align_y=cy_in, name=mol_name)
        mol_item, mol_obj = _get_mol_item(wb, mol_name)

    lx0, ly0, lx1, ly1 = _item_bbox(mol_item)
    lcx, lcy = 0.5 * (lx0 + lx1), 0.5 * (ly0 + ly1)
    rx_ring = 0.5 * (lx1 - lx0) + max(1.8, float(ring_pad_bl)) * bl
    ry_ring = 0.5 * (ly1 - ly0) + max(1.8, float(ring_pad_bl)) * bl

    # Resolve each interaction's target ligand atom (or ring centroid R1/R2) and natural outward angle to prevent crossing lines
    from .surgical import _find_small_rings
    mol_rings = _find_small_rings(mol_obj) if mol_obj is not None else []
    resolved: List[Dict[str, Any]] = []
    n_int = len(interactions)
    for idx, spec in enumerate(interactions):
        res_lbl = str(spec.get("residue") or spec.get("label") or f"Res{idx + 1}").strip()
        kd_raw = str(spec.get("kind") or "hbond").strip().lower().replace("-", "_").replace(" ", "_")
        kd = _INTERACTION_ALIASES.get(kd_raw, kd_raw)
        dist_s = str(spec.get("dist") or spec.get("distance") or "").strip()
        aref = spec.get("atom_ref") if spec.get("atom_ref") is not None else (
            spec.get("atom") if spec.get("atom") is not None else (
                spec.get("anchor") if spec.get("anchor") is not None else spec.get("ring")
            )
        )
        ax, ay = lcx, lcy
        is_ring_anchor = False
        if aref is not None and mol_obj is not None:
            m_ring = re.match(r"^[Rr](\d+)$", str(aref).strip())
            if m_ring and mol_rings:
                ridx = min(len(mol_rings) - 1, max(0, int(m_ring.group(1)) - 1))
                rnodes = mol_rings[ridx]
                ax = sum(float(mol_obj._nodes[rn]["x"]) for rn in rnodes) / float(len(rnodes))
                ay = sum(float(mol_obj._nodes[rn]["y"]) for rn in rnodes) / float(len(rnodes))
                is_ring_anchor = True
            else:
                try:
                    nid = _resolve_atom_ref(wb, mol_item, mol_obj, aref)
                    ax = float(mol_obj._nodes[nid]["x"])
                    ay = float(mol_obj._nodes[nid]["y"])
                except Exception:
                    pass
        if spec.get("angle_deg") is not None:
            ang = math.radians(float(spec["angle_deg"]))
        elif (not is_ring_anchor) and math.hypot(ax - lcx, ay - lcy) > 3.0:
            ang = math.atan2(ay - lcy, ax - lcx)
        else:
            ang = -0.5 * math.pi + (2.0 * math.pi * idx) / max(1, n_int)
        # When no explicit atom/ring was provided, pick the ligand boundary atom furthest along `ang`
        if aref is None and mol_obj is not None and mol_obj._nodes:
            best_nd = max(
                mol_obj._nodes.values(),
                key=lambda nd: (float(nd["x"]) - lcx) * math.cos(ang) + (float(nd["y"]) - lcy) * math.sin(ang),
            )
            ax, ay = float(best_nd["x"]), float(best_nd["y"])
        resolved.append({
            "residue": res_lbl,
            "kind": kd,
            "dist": dist_s,
            "ax": ax,
            "ay": ay,
            "is_ring": is_ring_anchor,
            "ang": ang,
            "explicit_ang": spec.get("angle_deg") is not None,
        })

    # Spread non-explicit angles gently so residue bubbles never collide (minimum angular separation)
    resolved.sort(key=lambda d: d["ang"])
    if len(resolved) >= 2:
        min_sep = min(2.0 * math.pi / float(len(resolved)) * 0.85, math.radians(34.0))
        for _ in range(8):
            for i in range(len(resolved)):
                j = (i + 1) % len(resolved)
                a1 = resolved[i]["ang"]
                a2 = resolved[j]["ang"] + (2.0 * math.pi if j == 0 else 0.0)
                diff = a2 - a1
                if diff < min_sep:
                    push = 0.5 * (min_sep - diff)
                    if not resolved[i]["explicit_ang"]:
                        resolved[i]["ang"] -= push
                    if not resolved[j]["explicit_ang"]:
                        resolved[j]["ang"] += push

    ovals: List[Dict[str, Any]] = []
    lines: List[Dict[str, Any]] = []
    texts: List[Any] = []
    used_kinds: List[str] = []

    bub_rx = 1.05 * bl
    bub_ry = 0.54 * bl

    for rec in resolved:
        ang = rec["ang"]
        bx = lcx + rx_ring * math.cos(ang)
        by = lcy + ry_ring * math.sin(ang)
        fill_c, stroke_c = _residue_palette(rec["residue"])
        kd = rec["kind"]
        int_col, int_name = _INTERACTION_STYLE.get(kd, ("#16A34A", kd))
        if kd not in used_kinds:
            used_kinds.append(kd)

        # Content-driven residue bubble width so long names (e.g. 'Trp142', 'His205') never overflow the oval!
        rw_txt, _ = measure_rich_spans(parse_workbench_text(rec["residue"], default_size=lsz * 0.88, default_bold=True), default_size=lsz * 0.88)
        cur_rx = max(bub_rx, 0.56 * rw_txt + 0.36 * bl)
        cur_ry = bub_ry
        ovals.append({
            "cx": bx, "cy": by, "rx": cur_rx, "ry": cur_ry,
            "fill": fill_c, "stroke": stroke_c, "line_width": lw * 1.15,
        })
        texts.append(make_vector_text(rec["residue"], bx, by, size=lsz * 0.88, color=stroke_c, bold=True))

        # Connector from ligand anchor (start from ring centroid for pi-pi, outside atom shell for heteroatoms)
        dx, dy = bx - rec["ax"], by - rec["ay"]
        L = max(1e-4, math.hypot(dx, dy))
        ux, uy = dx / L, dy / L
        start_trim = 0.0 if rec.get("is_ring") else 0.42 * bl
        sx = rec["ax"] + ux * start_trim
        sy = rec["ay"] + uy * start_trim
        ex = bx - ux * (cur_rx * 0.96 if abs(ux) > abs(uy) else cur_ry * 1.15)
        ey = by - uy * (cur_rx * 0.96 if abs(ux) > abs(uy) else cur_ry * 1.15)

        if kd == "hydrophobic":
            # Classic LigPlot eyelash arc facing the ligand
            arc_r = 0.72 * bl
            acx = bx - ux * (cur_ry + 0.12 * bl)
            acy = by - uy * (cur_ry + 0.12 * bl)
            base_a = math.atan2(-uy, -ux)
            n_sp = 7
            prev_p = None
            for k in range(n_sp):
                ta = base_a + (-0.65 + 1.30 * (k / float(n_sp - 1)))
                p_in = (acx + arc_r * 0.55 * math.cos(ta), acy + arc_r * 0.55 * math.sin(ta))
                p_out = (acx + arc_r * 0.90 * math.cos(ta), acy + arc_r * 0.90 * math.sin(ta))
                lines.append({"x0": p_in[0], "y0": p_in[1], "x1": p_out[0], "y1": p_out[1], "color": int_col, "line_width": lw})
                if prev_p is not None:
                    lines.append({"x0": prev_p[0], "y0": prev_p[1], "x1": p_in[0], "y1": p_in[1], "color": int_col, "line_width": lw * 1.1})
                prev_p = p_in
        else:
            lines.append({
                "x0": sx, "y0": sy, "x1": ex, "y1": ey,
                "color": int_col, "line_width": lw * 1.25, "dashed": True,
            })
            # Place interaction tag / distance strictly clear of the dashed line along its perpendicular normal!
            mx, my = 0.5 * (sx + ex), 0.5 * (sy + ey)
            nx_d, ny_d = -uy, ux
            if ny_d > 0.25:  # prefer upper side for near-horizontal lines
                nx_d, ny_d = -nx_d, -ny_d
            off_d = 0.42 * bl
            j_d = "Left" if nx_d > 0.45 else ("Right" if nx_d < -0.45 else "Center")
            if kd in ("pi_pi", "cation_pi"):
                short_tag = "π–π" if kd == "pi_pi" else "Cation–π"
                texts.append(make_vector_text(short_tag, mx + nx_d * off_d, my + ny_d * off_d, size=lsz * 0.78, color=int_col, bold=True, just=j_d))
            if rec["dist"]:
                texts.append(make_vector_text(rec["dist"], mx + nx_d * off_d, my + ny_d * off_d, size=lsz * 0.78, color=int_col, bold=True, just=j_d))

    actual_top = min([ly0] + [ov["cy"] - ov["ry"] for ov in ovals])
    actual_bot = max([ly1] + [ov["cy"] + ov["ry"] for ov in ovals])
    # Respect any spatial binding pocket already wrapping this ligand so title/legend stay cleanly outside it
    for it_other in wb._items:
        meta_o = getattr(it_other, "meta", None) or {}
        sp_o = meta_o.get("spatial_shape") if isinstance(meta_o, dict) else None
        if isinstance(sp_o, dict) and sp_o.get("kind") == "pocket" and sp_o.get("target") == mol_name:
            try:
                pbb = it_other.bbox()
                actual_top = min(actual_top, float(pbb[1]))
                actual_bot = max(actual_bot, float(pbb[3]))
            except Exception:
                pass
    top_y = actual_top - 0.72 * bl
    bot_y = actual_bot + 0.78 * bl
    if title:
        texts.append(make_vector_text(str(title), lcx, top_y, size=lsz * 1.12, color="#0F172A", bold=True))
    if show_legend and used_kinds:
        leg_s = "  ·  ".join(_INTERACTION_STYLE.get(k, ("", k))[1] for k in used_kinds[:5])
        texts.append(make_vector_text(leg_s, lcx, bot_y, size=lsz * 0.80, color="#475569"))

    iname = _unique_name(wb, str(name or f"ligplot_{mol_name}"))
    vi = _VectorDrawingItem(
        name=iname,
        semantic_role="ligand_interaction_2d",
        ovals=ovals,
        lines=lines,
        texts=texts,
        meta={"ligand_mol": mol_name, "interaction_count": len(resolved)},
    )
    register_canvas_item(wb, vi)

    return {
        "ok": True,
        "name": iname,
        "ligand_mol": mol_name,
        "interaction_count": len(resolved),
        "interaction_kinds": used_kinds,
        "bbox": list(vi.bbox()),
    }


# ---------------------------------------------------------------------------
# 2. Cyclic Peptide, Disulfide Bridges & HELM Parser (`build_cyclic_or_helm_peptide`)
# ---------------------------------------------------------------------------

def parse_helm_peptide(helm_str: str) -> Dict[str, Any]:
    """Parse standard HELM peptide notation (`PEPTIDE1{A.G.C.F.C.K}$PEPTIDE1,PEPTIDE1,3:R3-5:R3$$$`)."""
    s = str(helm_str or "").strip()
    parts = s.split("$")
    poly_part = parts[0] if parts else ""
    conn_part = parts[1] if len(parts) > 1 else ""

    m = re.search(r"\{([^}]+)\}", poly_part)
    if not m:
        raise ValueError(f"Could not find monomer sequence braces `{{...}}` in HELM string: {helm_str!r}")
    raw_tokens = [t.strip().strip("[]") for t in m.group(1).split(".") if t.strip()]
    seq: List[str] = []
    for tok in raw_tokens:
        if len(tok) == 1 and tok.upper() in _AA1_TO_3:
            seq.append(_AA1_TO_3[tok.upper()])
        else:
            seq.append(tok)

    cyclic = False
    disulfides: List[Tuple[int, int]] = []
    for seg in conn_part.split("|"):
        seg = seg.strip()
        if not seg:
            continue
        cm = re.search(r"(\d+):R(\d+)-(\d+):R(\d+)", seg)
        if cm:
            i1, r1, i2, r2 = int(cm.group(1)), int(cm.group(2)), int(cm.group(3)), int(cm.group(4))
            if (r1 == 1 and r2 == 2) or (r1 == 2 and r2 == 1):
                cyclic = True
            else:
                disulfides.append((min(i1, i2), max(i1, i2)))

    return {"monomers": seq, "cyclic": cyclic, "disulfides": disulfides}


def _monomer_visual(tok: str) -> Tuple[str, str, str]:
    raw = str(tok or "").strip()
    low = raw.lower()
    if low in NON_NATURAL_MONOMERS:
        spec = NON_NATURAL_MONOMERS[low]
        return spec["label"], spec["fill"], spec["stroke"]
    if len(raw) == 1 and raw.upper() in _AA1_TO_3:
        lbl = _AA1_TO_3[raw.upper()]
    else:
        lbl = raw
    fill_c, stroke_c = _residue_palette(lbl)
    return lbl, fill_c, stroke_c


def build_cyclic_or_helm_peptide(
    wb: Canvas,
    sequence: Union[str, Sequence[str]],
    *,
    cyclic: bool = False,
    disulfides: Optional[Sequence[Sequence[int]]] = None,
    title: Optional[str] = None,
    target: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Render a cyclic macrocycle peptide, disulfide-bridged peptide, or HELM / non-natural monomer chain."""
    eff_cyclic = bool(cyclic)
    eff_ss: List[Tuple[int, int]] = [(int(p[0]), int(p[1])) for p in (disulfides or ())]

    if isinstance(sequence, str):
        s_raw = sequence.strip()
        if s_raw.upper().startswith("PEPTIDE") and "{" in s_raw:
            parsed = parse_helm_peptide(s_raw)
            monomers = parsed["monomers"]
            eff_cyclic = eff_cyclic or parsed["cyclic"]
            for p in parsed["disulfides"]:
                if p not in eff_ss:
                    eff_ss.append(p)
        elif "-" in s_raw:
            # Keep internal hyphens inside non-natural monomers like D-Ala, L-Pro, NMe-Gly, VC-PAB intact
            protected = re.sub(r"(?:^|(?<=-))(D|L|d|l|NMe|nme|VC|vc)-", r"\1§", s_raw)
            monomers = [t.strip().replace("§", "-") for t in protected.split("-") if t.strip()]
        else:
            monomers = [_AA1_TO_3.get(ch.upper(), ch) for ch in s_raw if ch.isalpha()]
    else:
        monomers = [str(t).strip() for t in sequence if str(t).strip()]

    n_m = len(monomers)
    if n_m < 2:
        raise ValueError("build_cyclic_or_helm_peptide requires at least 2 monomers.")

    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    lsz = max(7.2, sm["label_size"] * 0.80)
    bead_rx = 0.78 * bl
    bead_ry = 0.48 * bl

    if eff_cyclic:
        rad = max(2.1 * bl, (n_m * 1.95 * bl) / (2.0 * math.pi))
        w_pt = 2.0 * (rad + bead_rx + 0.6 * bl)
        h_pt = 2.0 * (rad + bead_ry + 0.6 * bl)
    else:
        step_x = 2.05 * bl
        w_pt = max(3.0 * bl, (n_m - 1) * step_x + 2.4 * bl)
        h_pt = 3.2 * bl if eff_ss else 1.8 * bl

    cx, cy = _resolve_center(wb, target=target, at_bl=at_bl, side=side, w_pt=w_pt, h_pt=h_pt, bl=bl)

    centers: List[Tuple[float, float]] = []
    if eff_cyclic:
        for i in range(n_m):
            ang = -0.5 * math.pi + (2.0 * math.pi * i) / float(n_m)
            centers.append((cx + rad * math.cos(ang), cy + rad * math.sin(ang)))
    else:
        step_x = 2.05 * bl
        start_x = cx - 0.5 * (n_m - 1) * step_x
        for i in range(n_m):
            centers.append((start_x + i * step_x, cy))

    lines: List[Dict[str, Any]] = []
    ovals: List[Dict[str, Any]] = []
    texts: List[Any] = []

    # Backbone peptide bonds
    edge_count = n_m if eff_cyclic else (n_m - 1)
    for i in range(edge_count):
        p1 = centers[i]
        p2 = centers[(i + 1) % n_m]
        lines.append({"x0": p1[0], "y0": p1[1], "x1": p2[0], "y1": p2[1], "color": "#334155", "line_width": 1.8})

    # Disulfide `S-S` bridges (1-based residue indices)
    for b_idx, (r1, r2) in enumerate(eff_ss):
        if not (1 <= r1 <= n_m and 1 <= r2 <= n_m and r1 != r2):
            continue
        p1, p2 = centers[r1 - 1], centers[r2 - 1]
        if eff_cyclic:
            # Draw clean chord inside the macrocycle ring with gold S-S badge
            lines.append({"x0": p1[0], "y0": p1[1], "x1": p2[0], "y1": p2[1], "color": "#D97706", "line_width": 1.65, "dashed": False})
            mx, my = 0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1])
            texts.append(make_vector_text("S—S", mx, my - 0.20 * bl, size=lsz * 0.80, color="#B45309", bold=True))
        else:
            # Draw classic overhead rectangular staple bridge with S-S badge
            lift = (1.15 + 0.55 * b_idx) * bl
            top_b = min(p1[1], p2[1]) - lift
            lines.append({"x0": p1[0], "y0": p1[1] - bead_ry, "x1": p1[0], "y1": top_b, "color": "#D97706", "line_width": 1.6})
            lines.append({"x0": p2[0], "y0": p2[1] - bead_ry, "x1": p2[0], "y1": top_b, "color": "#D97706", "line_width": 1.6})
            lines.append({"x0": p1[0], "y0": top_b, "x1": p2[0], "y1": top_b, "color": "#D97706", "line_width": 1.6})
            texts.append(make_vector_text("S—S", 0.5 * (p1[0] + p2[0]), top_b - 0.24 * bl, size=lsz * 0.82, color="#B45309", bold=True))

    # Residue ovals drawn on top of backbone bonds
    for idx, tok in enumerate(monomers):
        lbl, fill_c, stroke_c = _monomer_visual(tok)
        bx, by = centers[idx]
        ovals.append({
            "cx": bx, "cy": by, "rx": bead_rx, "ry": bead_ry,
            "fill": fill_c, "stroke": stroke_c, "line_width": 1.35,
        })
        texts.append(make_vector_text(lbl, bx, by, size=lsz * 0.84, color=stroke_c, bold=True))

    if title:
        top_y = min(c[1] for c in centers) - (1.8 * bl if (eff_ss and not eff_cyclic) else 1.0 * bl)
        texts.append(make_vector_text(str(title), cx, top_y, size=lsz * 1.05, color="#0F172A", bold=True))

    pname = _unique_name(wb, str(name or ("cyclic_peptide" if eff_cyclic else "peptide_helm")))
    vi = _VectorDrawingItem(
        name=pname,
        semantic_role="peptide_macrocycle" if eff_cyclic else "peptide_helm",
        lines=lines,
        ovals=ovals,
        texts=texts,
        meta={"monomers": monomers, "cyclic": eff_cyclic, "disulfides": eff_ss},
    )
    register_canvas_item(wb, vi)

    return {
        "ok": True,
        "name": pname,
        "monomer_count": n_m,
        "monomers": monomers,
        "cyclic": eff_cyclic,
        "disulfides": eff_ss,
        "bbox": list(vi.bbox()),
    }
