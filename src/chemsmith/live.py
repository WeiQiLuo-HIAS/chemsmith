"""ChemSmith Live Action Engine: stateful Agent-Native ChemDraw software surface.

Core invariants:
- Zero Python-script boilerplate: agents drive the live canvas via plain action lines (`cs do`),
  eliminating throwaway `draw_*.py` scripts and source-code spelunking.
- Single truth: reversible `.csmith.json`; CDXML, binary `.cdx`, PNG, SVG, `Sight Overlay`,
  and structured `conflicts` are live projections of that truth.
- Single unit everywhere: BL (bond length, 1.0 = one standard chemical bond).
- Chemist-first default aesthetic: crisp white-paper look, restrained accents, muted gray for
  failed structures, no heavy web-dashboard banners by default, and automatic local preference loading.
"""

from __future__ import annotations

import inspect
import os
import re
import shlex
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .workbench.canvas import Canvas as _WBCanvas, GroupHandle, ItemHandle
from .workbench.mol import Mol as _WBMol
from .workbench.rich import measure_rich_bbox, normalize_hex_color, parse_workbench_text

__all__ = [
    "Mol",
    "Canvas",
    "PRESETS",
    "COLORS",
    "WIDGETS",
    "run_action_script",
    "get_guide_text",
    "get_help_topic",
    "get_catalog",
]

PRESETS: Dict[str, Dict[str, Any]] = {
    "paper": {
        "wb_preset": "paper",
        "bond_length": 25.2,
        "label_size": 14.0,
        "caption_size": 11.5,
        "desc": "Standard manuscript / journal scheme (BL=25.2 pt)",
    },
    "thesis": {
        "wb_preset": "thesis_a4",
        "bond_length": 25.2,
        "label_size": 14.0,
        "caption_size": 11.5,
        "desc": "A4 thesis fixed-width locking frame",
    },
    "slide": {
        "wb_preset": "slide_16_9",
        "bond_length": 25.2,
        "label_size": 14.0,
        "caption_size": 17.0,
        "desc": "16:9 presentation slide with clear 17 pt reaction conditions & 14 pt notes",
    },
    "acs": {
        "wb_preset": "paper",
        "bond_length": 14.4,
        "label_size": 10.0,
        "caption_size": 10.0,
        "line_width": 0.60,
        "bold_width": 2.00,
        "bond_spacing": 18.0,
        "margin_width": 1.60,
        "desc": "ACS Document 1996 compact metric (BL=14.4 pt)",
    },
    "nature": {
        "wb_preset": "paper",
        "bond_length": 18.0,
        "label_size": 10.5,
        "caption_size": 10.0,
        "line_width": 0.85,
        "bold_width": 2.40,
        "desc": "Nature / JACS compact crisp metric (BL=18.0 pt)",
    },
}

COLORS: Dict[str, str] = {
    "ink": "#000000",
    "black": "#000000",
    "muted": "#8A8F99",
    "gray": "#8A8F99",
    "accent": "#1D4ED8",
    "blue": "#1D4ED8",
    "warn": "#B91C1C",
    "red": "#B91C1C",
    "ok": "#15803D",
    "green": "#15803D",
    "purple": "#6D28D9",
    "amber": "#B45309",
    "teal": "#0F766E",
}

WIDGETS: Tuple[str, ...] = (
    "table",
    "energy",
    "axis",
    "snfg",
    "peptide",
    "icon",
    "sphere",
)

_IMAGE_EXTS = {".png", ".jpg", ".jpeg", ".bmp", ".webp", ".tif", ".tiff"}
_PROTECT_GROUPS = {
    "bn": "Bn",
    "obn": "Bn",
    "ac": "Ac",
    "oac": "Ac",
    "bz": "Bz",
    "obz": "Bz",
    "tbs": "TBS",
    "otbs": "TBS",
    "tbdms": "TBDMS",
    "tips": "TIPS",
    "otips": "TIPS",
    "tms": "TMS",
    "otms": "TMS",
    "pmb": "PMB",
    "opmb": "PMB",
    "me": "Me",
    "ome": "Me",
    "mom": "MOM",
    "omom": "MOM",
    "piv": "Piv",
    "opiv": "Piv",
    "pg": "PG",
    "opg": "PG",
}


def _resolve_color(color: Optional[str], default: Optional[str] = None) -> Optional[str]:
    if color is None:
        return default
    raw = str(color).strip()
    if not raw:
        return default
    mapped = COLORS.get(raw.lower(), raw)
    return normalize_hex_color(mapped)


def _unwrap_ref(ref: Any) -> Any:
    if isinstance(ref, Mol):
        return ref._wb
    return ref


def _unwrap_endpoint(ep: Any, cv: "_WBCanvas") -> Any:
    """Convert live endpoint specs into workbench endpoints (all coordinates in BL -> pt)."""
    if isinstance(ep, tuple) and len(ep) == 2:
        a, b = ep
        if isinstance(a, (int, float)) and isinstance(b, (int, float)):
            return (cv.metrics.pt(float(a)), cv.metrics.pt(float(b)))
        return (_unwrap_ref(a), str(b))
    if isinstance(ep, list) and len(ep) == 2 and all(isinstance(v, (int, float)) for v in ep):
        return (cv.metrics.pt(float(ep[0])), cv.metrics.pt(float(ep[1])))
    if isinstance(ep, str) and ":" in ep and not ep.startswith("#"):
        left, right = ep.split(":", 1)
        if left and right and "," not in right:
            return (left.strip(), right.strip())
    return _unwrap_ref(ep)


def _filter_kwargs(fn: Any, kwargs: Dict[str, Any]) -> Dict[str, Any]:
    sig = inspect.signature(fn)
    params = sig.parameters
    if any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values()):
        return kwargs
    return {k: v for k, v in kwargs.items() if k in params}


def _norm_cycle_nodes(nodes: Sequence[Any]) -> List[Any]:
    out: List[Any] = []
    for n in nodes:
        if isinstance(n, Mol):
            out.append(n._wb)
        elif isinstance(n, dict):
            d = dict(n)
            if isinstance(d.get("mol"), Mol):
                d["mol"] = d["mol"]._wb
            if d.get("color"):
                d["color"] = _resolve_color(d["color"])
            if d.get("fill"):
                d["fill"] = _resolve_color(d["fill"])
            out.append(d)
        else:
            out.append(n)
    return out


def _norm_cycle_steps(steps: Optional[Sequence[Any]]) -> Optional[List[Optional[Dict[str, Any]]]]:
    if steps is None:
        return None
    out: List[Optional[Dict[str, Any]]] = []
    for st in steps:
        if st is None:
            out.append(None)
        elif isinstance(st, str):
            s = st.strip()
            if not s or s == "-":
                out.append(None)
            elif "@" in s:
                lbl_part, badge_part = s.rsplit("@", 1)
                d_s: Dict[str, Any] = {}
                if lbl_part.strip():
                    d_s["label"] = lbl_part.strip()
                if badge_part.strip():
                    d_s["badge"] = badge_part.strip()
                out.append(d_s or None)
            else:
                out.append({"label": s})
        elif isinstance(st, (tuple, list)):
            d: Dict[str, Any] = {"label": str(st[0])}
            if len(st) >= 2 and st[1] is not None:
                d["badge"] = str(st[1])
            out.append(d)
        elif isinstance(st, dict):
            d = dict(st)
            if d.get("color"):
                d["color"] = _resolve_color(d["color"])
            if isinstance(d.get("branches"), list):
                brs = []
                for b in d["branches"]:
                    bd = dict(b)
                    if isinstance(bd.get("mol"), Mol):
                        bd["mol"] = bd["mol"]._wb
                    if bd.get("color"):
                        bd["color"] = _resolve_color(bd["color"])
                    brs.append(bd)
                d["branches"] = brs
            out.append(d)
        else:
            out.append({"label": str(st)})
    return out


class Mol:
    """Orthogonal molecular graph truth (9 public verbs, BL coordinates only)."""

    def __init__(
        self,
        spec: Union[str, "_WBMol", "Mol"],
        *,
        conformer: Optional[str] = None,
        subs: Optional[Dict[str, str]] = None,
        protect: Optional[str] = None,
        c1: Optional[str] = None,
        color: Optional[str] = None,
    ) -> None:
        if isinstance(spec, Mol):
            wb = spec._wb.clone()
        elif isinstance(spec, _WBMol):
            wb = spec.clone()
        else:
            stamp_kw: Dict[str, Any] = {}
            if conformer:
                stamp_kw["conformer"] = str(conformer)
            if subs:
                stamp_kw["subs"] = dict(subs)
            pg_raw = str(protect).strip() if protect else ""
            is_opgn = pg_raw.lower() in ("opgn", "(opg)n", "opg_n")
            if protect and not is_opgn:
                pg_norm = _PROTECT_GROUPS.get(pg_raw.lower(), pg_raw)
                stamp_kw["protect"] = pg_norm
            if c1:
                c1_parts = [p.strip() for p in str(c1).split(":")]
                stamp_kw["c1"] = c1_parts[0]
                if len(c1_parts) >= 2 and c1_parts[1]:
                    c1_dir_map = {"hash": "alpha", "down": "alpha", "wedge": "beta", "up": "beta"}
                    stamp_kw["c1_dir"] = c1_dir_map.get(c1_parts[1].lower(), c1_parts[1].lower())
                stamp_kw["keep"] = ("C1",)
            if color:
                stamp_kw["skeleton_color"] = _resolve_color(color)
            wb = _WBMol.stamp(str(spec), **stamp_kw)
            if is_opgn:
                wb.markush(label="(OPG)n", keep=("C1",))
        self._wb: _WBMol = wb
        if color and isinstance(spec, (Mol, _WBMol)):
            self._wb.recolor(_resolve_color(color, "#000000"))

    def atom(
        self,
        site: str,
        *,
        label: Optional[str] = None,
        color: Optional[str] = None,
        clear: bool = False,
        badge: Optional[str] = None,
        pos: Any = "auto",
    ) -> "Mol":
        """Edit an atom site: relabel (auto-oriented), recolor, clear, or attach charge/radical/orbital badge."""
        col = _resolve_color(color)
        if clear:
            self._wb.clear_site(site)
            self._wb.clear_charge(site)
        if label is not None:
            self._wb.set_label(site, str(label), color=col)
        elif col is not None and not badge:
            self._wb.recolor(col, sites=[site])
        if badge:
            self._wb.decorate(site, str(badge), pos=pos, color=col or "#000000")
        return self

    def bond(
        self,
        target: Union[str, Tuple[Any, Any]],
        *,
        style: Optional[str] = None,
        color: Optional[str] = None,
        pi: Optional[str] = None,
        gap: bool = False,
    ) -> "Mol":
        """Edit a bond: stereo/style/color, 3D bridge crossing gap, or metal-pi coordination."""
        col = _resolve_color(color)
        if gap:
            if (
                isinstance(target, tuple)
                and len(target) == 2
                and isinstance(target[0], (tuple, list))
                and isinstance(target[1], (tuple, list))
            ):
                self._wb.bridge_gap(tuple(target[0]), tuple(target[1]))
            else:
                self._wb.bridge_gap(auto=True)
            return self
        if pi is not None:
            if not (isinstance(target, tuple) and len(target) == 2):
                raise ValueError("pi bond requires target=(metal_site, [ring_sites...])")
            metal_site, ring_sites = target
            pi_kind = str(pi).strip().lower()
            self._wb.pi_bond(
                str(metal_site),
                list(ring_sites) if isinstance(ring_sites, (list, tuple)) else [str(ring_sites)],
                kind="auto" if pi_kind in ("eta", "auto", "circle") else pi_kind,
                color=col,
                dashed=(pi_kind != "solid"),
                ring_circle=(pi_kind != "no_circle"),
            )
            return self
        st = style or "single"
        self._wb.set_bond(target, style=st, color=col)
        return self

    def attach(
        self,
        site: str,
        group: Union[str, "Mol", Dict[str, Any]],
        *,
        dir: Any = "eq",
        style: Optional[str] = None,
        color: Optional[str] = None,
        length: Optional[float] = None,
    ) -> "Mol":
        """Attach a substituent, another Mol, a sphere cap, or a wavy truncation ('~~~') at site."""
        col = _resolve_color(color)
        if style == "truncate" or (isinstance(group, str) and group.strip() in ("~~~", "wavy_cut", "truncate")):
            self._wb.truncate(
                site,
                dir="auto" if dir == "eq" else dir,
                length_bl=float(length) if length is not None else 0.9,
                color=col,
            )
            return self
        if isinstance(group, dict):
            self._wb.cap(
                site,
                label=str(group.get("label", group.get("sphere", ""))),
                shape=str(group.get("shape", "sphere")),
                dir="auto" if dir == "eq" else dir,
                length_bl=float(length) if length is not None else 1.08,
                color=_resolve_color(group.get("color"), col),
                border=_resolve_color(group.get("border")),
            )
            return self
        order: Union[int, float, str] = 1
        display = ""
        if style:
            st_l = str(style).strip().lower()
            if st_l in ("double", "2", "="):
                order = 2
            elif st_l in ("triple", "3", "#"):
                order = 3
            elif st_l in ("wedge", "wedged", "up"):
                display = "WedgeBegin"
            elif st_l in ("hash", "wedgedhash", "down"):
                display = "WedgedHashBegin"
            elif st_l in ("wavy", "wiggly"):
                display = "Wavy"
            elif st_l in ("bold",):
                display = "Bold"
            elif st_l in ("dash", "dashed"):
                display = "Dash"
            else:
                display = style
        grp_val: Union[str, _WBMol] = group._wb if isinstance(group, Mol) else str(group)
        self._wb.attach(
            site,
            grp_val,
            dir=dir,
            order=order,
            display=display,
            color=col or "black",
            length_bl=float(length) if length is not None else None,
        )
        return self

    def replace(
        self,
        old: str,
        new: str,
        *,
        sites: Optional[Sequence[str]] = None,
        color: Optional[str] = None,
    ) -> "Mol":
        """Replace substituents, bulk-protect hydroxyls (replace('OH', 'OBn')), or show terminal methyls."""
        old_s = str(old).strip()
        new_s = str(new).strip()
        if old_s.lower() in ("me", "ch3") and new_s.lower() in ("show", "explicit", "me"):
            self._wb.show_terminal_me()
            return self
        if old_s.upper() == "OH" and sites is None:
            pg = _PROTECT_GROUPS.get(new_s.lower())
            if pg:
                cnt = self._wb.protect_oh(pg)
                if cnt > 0:
                    if color:
                        self._wb.swap_group(f"O{pg}", f"O{pg}", color=_resolve_color(color))
                    return self
        self._wb.swap_group(old_s, new_s, sites=sites, color=_resolve_color(color))
        return self

    def pose(
        self,
        *,
        rotate: float = 0.0,
        flip: Optional[str] = None,
        chair: Optional[str] = None,
    ) -> "Mol":
        """Orient the molecule: rotate (deg), flip ('h'|'v'), or switch ring chair conformer."""
        if chair:
            self._wb.flip_chair(str(chair))
        if flip:
            fl = str(flip).strip().lower()
            if fl in ("h", "horiz", "horizontal", "x"):
                self._wb.flip_h()
            elif fl in ("v", "vert", "vertical", "y"):
                self._wb.flip_v()
            else:
                raise ValueError(f"Unsupported flip direction {flip!r}; use 'h' or 'v'.")
        if abs(float(rotate)) > 1e-6:
            self._wb.rotate(float(rotate))
        return self

    def adjust(
        self,
        target: Union[str, Sequence[str]],
        *,
        move: Optional[Tuple[float, float]] = None,
        swing: Optional[float] = None,
        auto: bool = False,
        flip: bool = False,
        anchor: Optional[str] = None,
    ) -> "Mol":
        """In-truth fine escape hatch: nudge atom subset by (dx, dy) in BL or swing exocyclic subtree."""
        if move is not None:
            dx_bl, dy_bl = float(move[0]), float(move[1])
            sites = [target] if isinstance(target, str) else list(target)
            self._wb.nudge_atoms(sites, dx_bl=dx_bl, dy_bl=dy_bl)
        if swing is not None or auto or flip:
            site = target if isinstance(target, str) else str(list(target)[0])
            self._wb.swing(site, deg=swing, auto=auto, flip=flip, anchor=anchor)
        return self

    def mark(
        self,
        *,
        kind: str = "halo",
        sites: Optional[Union[str, Sequence[str]]] = None,
        bonds: Optional[Sequence[Tuple[str, str]]] = None,
        ring: Optional[Sequence[str]] = None,
        color: Optional[str] = None,
        text: Optional[str] = None,
    ) -> "Mol":
        """Visual emphasis or polymer/Markush markup: halo, dim, color, tint, bracket, markush."""
        kd = str(kind or "halo").strip().lower()
        col = _resolve_color(color)
        if kd == "dim":
            self._wb.dim(col or COLORS["muted"])
        elif kd == "color":
            site_list = [sites] if isinstance(sites, str) else (list(sites) if sites else None)
            self._wb.recolor(col or COLORS["accent"], sites=site_list)
        elif kd == "tint":
            site_list = [sites] if isinstance(sites, str) else (list(sites) if sites else None)
            self._wb.tint_skeleton(
                col or COLORS["muted"],
                keep_sites=site_list,
                highlight_bonds=bonds,
            )
        elif kd == "bracket":
            tgts = list(bonds) if bonds else ([sites] if isinstance(sites, str) else list(sites or []))
            self._wb.repeat_bracket(tgts, subscript=text or "n", color=col or "#000000")
        elif kd == "markush":
            keep = ([sites] if isinstance(sites, str) else list(sites)) if sites else ["C1"]
            self._wb.markush(label=text or "(OPG)n", keep=keep, color=col or "#000000")
        else:
            mode = "auto" if kd == "halo" else kd
            self._wb.highlight(
                sites=sites,
                bonds=bonds,
                ring=ring,
                mode=mode,
                color=col or COLORS["accent"],
                label=text,
            )
        return self

    def inspect(self) -> Dict[str, Any]:
        """Return sites, formula, and bounding box in BL."""
        info = dict(self._wb.inspect())
        bl = max(1.0, float(getattr(self._wb, "bond_length", 25.2)))
        bb = self._wb.visual_bbox()
        info["bbox_bl"] = [round(v / bl, 3) for v in bb]
        return info

    def clean(self, *, preserve_templates: bool = True, enforce_chair: bool = False) -> "Mol":
        """Clean bond lengths/angles while preserving 4C1/1C4 sugar chairs and 3D cage templates."""
        self._wb.clean_structure(preserve_templates=preserve_templates, enforce_chair=enforce_chair)
        return self

    def clone(self) -> "Mol":
        """Return an independent deep copy of this molecule."""
        return Mol(self._wb)


class Canvas:
    """Orthogonal live canvas truth (12 public verbs, BL unit everywhere, white-paper default)."""

    def __init__(
        self,
        preset: str = "paper",
        *,
        title: Optional[str] = None,
        subtitle: Optional[str] = None,
        doc_id: Optional[str] = None,
        use_local_prefs: bool = True,
        _wb: Optional[_WBCanvas] = None,
    ) -> None:
        if _wb is not None:
            self._wb = _wb
            self.preset = str(preset)
        else:
            key = str(preset or "paper").strip().lower()
            spec = PRESETS.get(key, PRESETS["paper"])
            self.preset = key if key in PRESETS else "paper"
            init_kw: Dict[str, Any] = {
                "preset": spec["wb_preset"],
                "bond_length": spec["bond_length"],
                "label_size": spec["label_size"],
                "caption_size": spec["caption_size"],
                "doc_id": doc_id,
                "use_local_prefs": use_local_prefs,
            }
            for opt in ("line_width", "bold_width", "bond_spacing", "margin_width"):
                if opt in spec:
                    init_kw[opt] = spec[opt]
            self._wb = _WBCanvas(**init_kw)
        self._pinned_ids: set[str] = set()
        if title:
            self.text(title, name="_slide_title", role="title", at=(1.0, 1.0))
        if subtitle:
            self.text(subtitle, name="_slide_subtitle", role="caption", below="_slide_title", gap=0.35, align="left")

    @classmethod
    def open(cls, doc_path: Union[str, Path], *, use_local_prefs: bool = True) -> "Canvas":
        """Open an existing `.csmith.json` live truth document."""
        wb = _WBCanvas.from_doc(doc_path, use_local_prefs=use_local_prefs)
        return cls(preset=getattr(wb, "preset", "paper"), _wb=wb)

    @property
    def bl(self) -> float:
        """Current bond length in pt (for internal projection reference)."""
        return float(self._wb.metrics.bond_length)

    def _pt(self, val_bl: Optional[float]) -> Optional[float]:
        if val_bl is None:
            return None
        return self._wb.metrics.pt(float(val_bl))

    def _resolve_ref(self, ref: Any) -> Any:
        u = _unwrap_ref(ref)
        if isinstance(u, str):
            return self._wb.resolve(u)
        return u

    def _resolve_item(self, ref: Any) -> Any:
        h = self._wb.resolve(_unwrap_ref(ref))
        return h._item if isinstance(h, ItemHandle) else h

    def _resolve_endpoint(self, ep: Any) -> Any:
        u = _unwrap_endpoint(ep, self._wb)
        if isinstance(u, str):
            try:
                return self._wb.resolve(u)
            except Exception:
                return u
        if isinstance(u, tuple) and len(u) == 2 and isinstance(u[0], str):
            try:
                return (self._wb.resolve(u[0]), u[1])
            except Exception:
                return u
        return u

    def _register_cycle_handles(self, base_name: Optional[str], gh: GroupHandle) -> None:
        """Register predictable named handles (`<name>.arc0`, `<name>.node0`) so agents never read source."""
        prefix = str(base_name or "").strip()
        if not prefix:
            return
        for idx, arc_h in enumerate(getattr(gh, "arcs", ()) or ()):
            alias = f"{prefix}.arc{idx}"
            if isinstance(arc_h, ItemHandle):
                arc_h._item.name = alias
                self._wb._named[alias] = arc_h
        for idx, node_h in enumerate(getattr(gh, "nodes", ()) or ()):
            alias = f"{prefix}.node{idx}"
            if isinstance(node_h, ItemHandle) and not node_h._item.name:
                node_h._item.name = alias
            self._wb._named[alias] = node_h

    def _place_kwargs(
        self,
        *,
        at: Optional[Tuple[float, float]] = None,
        right_of: Any = None,
        left_of: Any = None,
        below: Any = None,
        above: Any = None,
        gap: Optional[float] = None,
        align: str = "center",
        default_gap_bl: float = 1.6,
    ) -> Dict[str, Any]:
        kw: Dict[str, Any] = {}
        if at is not None:
            kw["at"] = (self._pt(at[0]), self._pt(at[1]))
        if right_of is not None:
            kw["right_of"] = self._resolve_ref(right_of)
        if left_of is not None:
            kw["left_of"] = self._resolve_ref(left_of)
        if below is not None:
            kw["below"] = self._resolve_ref(below)
        if above is not None:
            kw["above"] = self._resolve_ref(above)
        kw["gap"] = self._pt(default_gap_bl if gap is None else gap)

        ref = right_of if right_of is not None else (left_of if left_of is not None else (below if below is not None else above))
        al = str(align or "center").strip().lower()
        if ref is not None:
            ref_u = self._resolve_ref(ref)
            if right_of is not None or left_of is not None:
                if al in ("center", "ring", "ring_y"):
                    kw["align_ring_y"] = ref_u
                elif al in ("y", "mid", "middle"):
                    kw["align_y"] = ref_u
            else:
                if al in ("center", "cx"):
                    kw["align_cx"] = ref_u
                elif al == "left":
                    kw["align_left"] = ref_u
                elif al == "right":
                    kw["align_right"] = ref_u
        return kw

    def _post_align(self, h: Any, *, right_of: Any = None, left_of: Any = None, align: str = "center") -> None:
        """Apply exact top/bottom edge alignment for horizontal side-by-side placements (e.g. PPT cards)."""
        if right_of is None and left_of is None:
            return
        al = str(align or "center").strip().lower()
        if al not in ("top", "bottom"):
            return
        ref_h = self._resolve_ref(right_of if right_of is not None else left_of)
        if not hasattr(ref_h, "bbox") or not hasattr(h, "bbox"):
            return
        rbb = ref_h.bbox
        hbb = h.bbox
        dy = (rbb[1] - hbb[1]) if al == "top" else (rbb[3] - hbb[3])
        if abs(dy) > 1e-3:
            self._wb.move(h, 0.0, dy)

    def add(
        self,
        item: Union[str, Path, Mol, _WBMol],
        name: Optional[str] = None,
        *,
        at: Optional[Tuple[float, float]] = None,
        right_of: Any = None,
        left_of: Any = None,
        below: Any = None,
        above: Any = None,
        gap: Optional[float] = None,
        align: str = "center",
        width: Optional[float] = None,
        height: Optional[float] = None,
        color: Optional[str] = None,
    ) -> ItemHandle:
        """Place a molecule (Mol or SMILES/name string) or image file onto the canvas (all distances in BL)."""
        is_img = False
        if isinstance(item, Path):
            is_img = True
            img_path = item
        elif isinstance(item, str) and Path(item).suffix.lower() in _IMAGE_EXTS and os.path.exists(item):
            is_img = True
            img_path = Path(item)

        if is_img:
            pkw = self._place_kwargs(
                at=at, right_of=right_of, left_of=left_of, below=below, above=above, gap=gap, align=align, default_gap_bl=1.0
            )
            call_kw = _filter_kwargs(self._wb.image, {**pkw, "name": name, "width": self._pt(width), "height": self._pt(height)})
            h = self._wb.image(img_path, **call_kw)
        else:
            mol_obj = item if isinstance(item, Mol) else Mol(item, color=color)
            if color and isinstance(item, Mol):
                mol_obj = mol_obj.clone().mark(kind="color", color=color)
            pkw = self._place_kwargs(
                at=at, right_of=right_of, left_of=left_of, below=below, above=above, gap=gap, align=align, default_gap_bl=2.6
            )
            call_kw = _filter_kwargs(self._wb.place, {**pkw, "name": name})
            h = self._wb.place(mol_obj._wb, **call_kw)

        self._post_align(h, right_of=right_of, left_of=left_of, align=align)
        if at is not None:
            self._pinned_ids.add(h._item.item_id)
        return h

    def text(
        self,
        content: str,
        name: Optional[str] = None,
        *,
        role: str = "body",
        color: Optional[str] = None,
        at: Optional[Tuple[float, float]] = None,
        right_of: Any = None,
        left_of: Any = None,
        below: Any = None,
        above: Any = None,
        gap: Optional[float] = None,
        align: str = "center",
        scale: float = 1.0,
    ) -> ItemHandle:
        """Place styled text whose typography follows the canvas MetricContext role ('title'|'body'|'caption'|'badge')."""
        r = str(role or "body").strip().lower()
        base_cap = float(self._wb.caption_size)
        is_slide = self.preset == "slide"
        role_map = {
            "title": (base_cap * 1.30, True, False),
            "header": (base_cap * 1.12, True, False),
            "body": (base_cap, False, False),
            "caption": (14.0 if is_slide else max(9.5, base_cap * 0.90), False, False),
            "note": (14.0 if is_slide else max(9.5, base_cap * 0.88), False, True),
            "badge": (base_cap * 0.95, True, False),
        }
        sz, bold, italic = role_map.get(r, (base_cap, False, False))
        pkw = self._place_kwargs(
            at=at, right_of=right_of, left_of=left_of, below=below, above=above, gap=gap, align=align, default_gap_bl=0.55
        )
        just_map = {"left": "Left", "right": "Right", "center": "Center"}
        call_kw = _filter_kwargs(
            self._wb.text,
            {
                **pkw,
                "name": name,
                "size": sz * float(scale),
                "bold": bold,
                "italic": italic,
                "color": _resolve_color(color, "#000000"),
                "just": just_map.get(str(align).lower(), "Center"),
                "semantic_role": r,
            },
        )
        h = self._wb.text(str(content), **call_kw)
        if at is not None:
            self._pinned_ids.add(h._item.item_id)
        return h

    def box(
        self,
        targets: Any,
        name: Optional[str] = None,
        *,
        title: Optional[str] = None,
        style: str = "frame",
        color: Optional[str] = None,
        fill: Optional[str] = None,
        pad: Optional[float] = None,
    ) -> ItemHandle:
        """Chemist white-paper container: 'frame' (clean minimal), 'tint', 'panel' (dashed), 'banner', 'bracket', 'ts', 'divider'."""
        st = str(style or "frame").strip().lower()
        pad_pt = self._pt(0.65 if pad is None else pad)
        accent = _resolve_color(color, "#1E293B")
        fill_col = _resolve_color(fill)

        if isinstance(targets, (list, tuple)):
            resolved_targets: Any = [self._resolve_ref(t) for t in targets]
        elif targets is not None:
            resolved_targets = self._resolve_ref(targets)
        else:
            resolved_targets = None

        if st in ("bracket", "ts"):
            charge = title if title is not None else ("‡" if st == "ts" else "")
            bx_pad = self._pt(0.36 if pad is None else pad)
            by_pad = self._pt(0.24 if pad is None else pad * 0.72)
            return self._wb.bracket(
                resolved_targets,
                charge=str(charge),
                pad_x=bx_pad,
                pad_y=by_pad,
                lip=5.5,
                line_width=1.05,
                color=_resolve_color(color, "#000000"),
                name=name,
            )

        if st == "divider":
            between = tuple(resolved_targets) if isinstance(resolved_targets, list) and len(resolved_targets) == 2 else None
            return self._wb.divider(
                between=between,
                label=title,
                color=_resolve_color(color, "#94A3B8"),
                name=name,
            )

        if st == "banner":
            return self._wb.box(
                resolved_targets,
                padding=pad_pt,
                fill=fill_col or "#F8FAFC",
                border=_resolve_color(color, "#CBD5E1"),
                header_bar=title,
                header_bg=_resolve_color(color, COLORS["accent"]),
                header_color="#FFFFFF",
                name=name,
            )

        if st == "tint":
            return self._wb.box(
                resolved_targets,
                padding=pad_pt,
                fill=fill_col or "#F3F6FA",
                border=None,
                rounded=True,
                label=title,
                label_color=accent,
                label_bold=True,
                name=name,
            )

        if st in ("broken_frame", "broken", "inline_title"):
            bh = self._wb.box(
                resolved_targets,
                padding=pad_pt,
                fill=fill_col or "#FFFFFF",
                border=_resolve_color(color, "#94A3B8"),
                line_width=1.0,
                rounded=False,
                name=name,
            )
            if title:
                bx0, by0, bx1, _ = bh.bbox
                tsz = max(11.0, float(self._wb.caption_size) * 0.92)
                sp_t = parse_workbench_text(str(title), default_color=accent, default_bold=True, default_size=tsz, auto_chem=True)
                tbb = measure_rich_bbox(sp_t, 0.0, 0.0, default_size=tsz)
                tw, th = tbb[2] - tbb[0], tbb[3] - tbb[1]
                cx_t = 0.5 * (bx0 + bx1)
                self._wb.box(
                    bounds=(cx_t - 0.5 * tw - 7.0, by0 - 0.55 * th - 2.0, cx_t + 0.5 * tw + 7.0, by0 + 0.55 * th + 2.0),
                    padding=0.0,
                    fill="#FFFFFF",
                    border=None,
                    rounded=False,
                    layer="mask",
                    semantic_role="mask_pill",
                )
                self._wb.text(
                    str(title),
                    at=(cx_t, by0 + 0.34 * tsz),
                    just="Center",
                    size=tsz,
                    bold=True,
                    color=accent,
                    semantic_role="card_header",
                )
            return bh

        if st == "panel":
            return self._wb.box(
                resolved_targets,
                padding=pad_pt,
                fill=fill_col or "#FFFFFF",
                border=_resolve_color(color, "#CBD5E1"),
                dashed=True,
                line_width=0.95,
                label=title,
                label_color=accent,
                label_bold=True,
                name=name,
            )

        # Default ('frame' / 'card'): crisp chemist white-paper frame, zero heavy web banner
        return self._wb.box(
            resolved_targets,
            padding=pad_pt,
            fill=fill_col or "#FFFFFF",
            border=_resolve_color(color, "#CBD5E1"),
            line_width=0.95,
            rounded=False,
            label=title,
            label_color=accent,
            label_bold=True,
            name=name,
        )

    def widget(
        self,
        kind: str,
        data: Any,
        name: Optional[str] = None,
        *,
        at: Optional[Tuple[float, float]] = None,
        right_of: Any = None,
        left_of: Any = None,
        below: Any = None,
        above: Any = None,
        gap: Optional[float] = None,
        align: str = "center",
        title: Optional[str] = None,
        color: Optional[str] = None,
        **opts: Any,
    ) -> ItemHandle:
        """Place a structured scientific widget: 'table'|'energy'|'axis'|'snfg'|'peptide'|'icon'|'sphere'."""
        kd = str(kind or "").strip().lower()
        pkw = self._place_kwargs(
            at=at, right_of=right_of, left_of=left_of, below=below, above=above, gap=gap, align=align, default_gap_bl=1.1
        )
        col = _resolve_color(color)
        conv = dict(opts)
        for dim_k in ("width", "height", "length", "size", "radius", "spacing"):
            if dim_k in conv and conv[dim_k] is not None:
                conv[dim_k] = self._pt(float(conv[dim_k]))
        if col is not None and "color" not in conv:
            conv["color"] = col
        if title is not None and "title" not in conv:
            conv["title"] = title

        if kd == "table":
            if isinstance(data, dict):
                headers = data.get("headers", [])
                rows = data.get("rows", [])
            else:
                headers, rows = data[0], data[1:]
            call_kw = _filter_kwargs(self._wb.table, {**pkw, **conv, "name": name})
            return self._wb.table(headers, rows, **call_kw)
        if kd in ("energy", "energy_profile"):
            raw_list = data
            if isinstance(data, dict):
                palette = [COLORS["accent"], COLORS["warn"], COLORS["ok"], COLORS["purple"]]
                raw_list = [
                    {"name": str(k), "color": palette[i % len(palette)], "states": v}
                    for i, (k, v) in enumerate(data.items())
                ]
            elif isinstance(data, (list, tuple)) and data and isinstance(data[0], (list, tuple)):
                raw_list = [{"name": title or "", "color": col or COLORS["accent"], "states": list(data)}]
            norm_paths = []
            for p_item in raw_list:
                if isinstance(p_item, dict):
                    p_copy = dict(p_item)
                    if p_copy.get("color"):
                        p_copy["color"] = _resolve_color(p_copy["color"])
                    raw_states = p_copy.get("states") or p_copy.get("steps") or []
                    norm_states = []
                    for st_i in raw_states:
                        if isinstance(st_i, (tuple, list)) and len(st_i) >= 2:
                            norm_states.append({"label": str(st_i[0]), "energy": float(st_i[1])})
                        else:
                            norm_states.append(st_i)
                    p_copy["states"] = norm_states
                    norm_paths.append(p_copy)
                else:
                    norm_paths.append(p_item)
            call_kw = _filter_kwargs(self._wb.energy_profile, {**pkw, **conv, "name": name})
            return self._wb.energy_profile(norm_paths, **call_kw)
        if kd in ("axis", "scale_axis"):
            norm_entries = []
            for ent in data:
                if isinstance(ent, (tuple, list)) and len(ent) >= 2:
                    val, lbl = ent[0], ent[1]
                    if isinstance(lbl, Mol):
                        norm_entries.append({"value": float(val), "mol": lbl._wb})
                    else:
                        norm_entries.append({"value": float(val), "label": str(lbl)})
                elif isinstance(ent, dict):
                    ed = dict(ent)
                    if isinstance(ed.get("mol"), Mol):
                        ed["mol"] = ed["mol"]._wb
                    norm_entries.append(ed)
                else:
                    norm_entries.append(ent)
            call_kw = _filter_kwargs(self._wb.scale_axis, {**pkw, **conv, "name": name})
            return self._wb.scale_axis(norm_entries, **call_kw)
        if kd in ("snfg", "snfg_chain"):
            snfg_data = data
            if isinstance(data, str):
                raw_s = data.strip()
                toks = re.split(r"\(([^)]+)\)", raw_s)
                if len(toks) > 1:
                    seq_list: List[Any] = []
                    first_s = toks[0].strip().strip("-")
                    if first_s:
                        seq_list.append(first_s)
                    i_t = 1
                    while i_t + 1 < len(toks):
                        lnk = toks[i_t].strip().replace("alpha", "α").replace("beta", "β")
                        if lnk.startswith("a") and len(lnk) > 1 and lnk[1].isdigit():
                            lnk = "α" + lnk[1:]
                        elif lnk.startswith("b") and len(lnk) > 1 and lnk[1].isdigit():
                            lnk = "β" + lnk[1:]
                        nxt_s = toks[i_t + 1].strip().strip("-")
                        if nxt_s:
                            seq_list.append((lnk, nxt_s))
                        i_t += 2
                    snfg_data = seq_list
                else:
                    snfg_data = [p.strip() for p in re.split(r"[-|,]", raw_s) if p.strip()]
            call_kw = _filter_kwargs(self._wb.snfg_chain, {**pkw, **conv, "name": name})
            return self._wb.snfg_chain(snfg_data, **call_kw)
        if kd in ("peptide", "peptide_beads"):
            call_kw = _filter_kwargs(self._wb.peptide_beads, {**pkw, **conv, "name": name})
            return self._wb.peptide_beads(data, **call_kw)
        if kd == "icon":
            call_kw = _filter_kwargs(self._wb.icon, {**pkw, **conv, "name": name})
            return self._wb.icon(str(data), **call_kw)
        if kd == "sphere":
            label = data if isinstance(data, str) else str(data.get("label", ""))
            call_kw = _filter_kwargs(self._wb.sphere, {**pkw, **conv, "label": label, "name": name})
            return self._wb.sphere(**call_kw)
        raise ValueError(f"Unknown widget kind {kind!r}. Valid choices: {', '.join(WIDGETS)}")

    def import_from(
        self,
        source: Union[str, Path, Dict[str, Any], "Canvas"],
        items: Optional[Union[str, Sequence[str]]] = None,
        *,
        at: Optional[Tuple[float, float]] = None,
        right_of: Any = None,
        left_of: Any = None,
        below: Any = None,
        above: Any = None,
        gap: Optional[float] = None,
        align: str = "center",
        name: Optional[str] = None,
    ) -> Union[ItemHandle, GroupHandle]:
        """Import live editable items from `.csmith.json`, `.pptx`/`.docx`/`.cdx`/`.cdxml`, or `vault:<alias>`, rescaled to this canvas's BL."""
        src_obj: Any = source._wb if isinstance(source, Canvas) else source
        if isinstance(source, str) and source.strip().lower().startswith("vault:"):
            from .container_bridge import load_vault_asset_doc

            vdoc = load_vault_asset_doc(source.strip())
            if vdoc is None:
                raise FileNotFoundError(f"Asset vault entry not found: {source!r}")
            src_obj = vdoc
        elif isinstance(source, (str, Path)):
            sp = Path(source).expanduser()
            if sp.suffix.lower() in (".pptx", ".docx", ".cdx", ".cdxml"):
                from .container_bridge import extract_chemdraw_from_container

                ext_list = extract_chemdraw_from_container(sp)
                if not ext_list:
                    raise ValueError(f"No embedded ChemDraw object found inside {sp}")
                src_obj = ext_list[0]["doc"]
        pkw = self._place_kwargs(
            at=at, right_of=right_of, left_of=left_of, below=below, above=above, gap=gap, align=align, default_gap_bl=1.4
        )
        imp_kw = _filter_kwargs(
            self._wb.import_from,
            {
                **pkw,
                "gap_bl": gap,
                "scale_to_bl": True,
                "name": name,
            },
        )
        imp_kw.pop("gap", None)
        h_imp = self._wb.import_from(src_obj, items=items, **imp_kw)
        self._post_align(h_imp, right_of=right_of, left_of=left_of, align=align)
        return h_imp

    def _auto_space_reaction_pair(
        self,
        src: Any,
        dst: Any,
        above: Optional[str],
        below: Optional[str],
    ) -> None:
        """Condition-width-driven arrow spacing (Indigo/Ketcher invariant): prevent text-molecule clashes at birth."""
        if not (above or below):
            return
        try:
            s_it = self._resolve_item(src)
            d_it = self._resolve_item(dst)
        except Exception:
            return
        if not hasattr(s_it, "bbox") or not hasattr(d_it, "bbox"):
            return
        if getattr(d_it, "item_id", None) in self._pinned_ids:
            return
        sb = s_it.bbox()
        db = d_it.bbox()
        scy = 0.5 * (sb[1] + sb[3])
        dcy = 0.5 * (db[1] + db[3])
        if db[0] < sb[2] - 2.0 or abs(dcy - scy) > self._pt(2.2):
            return
        for other in self._wb._items:
            if other.item_id in (s_it.item_id, d_it.item_id) or other.kind in ("box", "divider"):
                continue
            ob = other.bbox()
            ocy = 0.5 * (ob[1] + ob[3])
            if ob[0] >= db[2] - 2.0 and abs(ocy - dcy) < self._pt(2.5):
                return
        lbl_sz = float(self._wb.caption_size)
        max_w = 0.0
        for txt in (above, below):
            if txt:
                sp = parse_workbench_text(str(txt), default_size=lbl_sz, auto_chem=True)
                tbb = measure_rich_bbox(sp, 0.0, 0.0, default_size=lbl_sz)
                max_w = max(max_w, float(tbb[2] - tbb[0]))
        needed_w = max(self._pt(2.4), max_w + self._pt(1.5))
        avail_w = db[0] - sb[2]
        if needed_w > avail_w + 1.0:
            d_it.translate(needed_w - avail_w, 0.0)

    def arrow(
        self,
        src: Any,
        dst: Any = None,
        *,
        above: Optional[str] = None,
        below: Optional[str] = None,
        kind: str = "rxn",
        bend: Optional[float] = None,
        color: Optional[str] = None,
        badge: Optional[Any] = None,
        steps: Optional[Sequence[Any]] = None,
        at_t: float = 0.5,
        direction: str = "exit",
        title: Optional[str] = None,
        center: Optional[Tuple[float, float]] = None,
        shared: Optional[Any] = None,
        name: Optional[str] = None,
    ) -> Union[ItemHandle, GroupHandle]:
        """Unified reaction & mechanism flow arrows: rxn/eq/retro/no/skip/hv/dashed/arc/branch/cycle/dual_cycle/fork/converge/radial."""
        kd = str(kind or "rxn").strip().lower()
        col = _resolve_color(color, "#000000")

        if kd == "cycle":
            nodes = _norm_cycle_nodes(list(src) if isinstance(src, (list, tuple)) else [src])
            rad = self._pt(4.5 if bend is None else abs(float(bend)))
            ctr = (self._pt(center[0]), self._pt(center[1])) if center is not None else (0.0, 0.0)
            gh = self._wb.cycle(
                nodes,
                center=ctr,
                radius=rad,
                steps=_norm_cycle_steps(steps),
                title=title,
                color=col,
                name=name,
            )
            self._register_cycle_handles(name, gh)
            return gh

        if kd == "couple":
            rad_c = self._pt(abs(float(bend))) if bend is not None else None
            src_sp = dst[0] if isinstance(dst, (tuple, list)) and len(dst) >= 2 else None
            dst_sp = dst[1] if isinstance(dst, (tuple, list)) and len(dst) >= 2 else dst
            if isinstance(src_sp, Mol):
                src_sp = src_sp._wb
            if isinstance(dst_sp, Mol):
                dst_sp = dst_sp._wb
            return self._wb.couple_arc(
                self._resolve_ref(src),
                t=float(at_t),
                src=src_sp,
                dst=dst_sp,
                radius=rad_c,
                side=direction if direction in ("outside", "inside", "in", "out", "above", "below") else "outside",
                color=col,
                label=above or below,
                badge=badge,
                name=name,
            )

        if kd == "dual_cycle":
            if not (isinstance(src, dict) and isinstance(dst, dict)):
                raise ValueError("dual_cycle expects left_dict as src and right_dict as dst.")

            def _prep_side(cfg: Dict[str, Any]) -> Dict[str, Any]:
                c = dict(cfg)
                if "nodes" in c:
                    c["nodes"] = _norm_cycle_nodes(c["nodes"])
                if "steps" in c:
                    c["steps"] = _norm_cycle_steps(c["steps"])
                for r_k in ("radius", "rx", "ry"):
                    if r_k in c and c[r_k] is not None:
                        c[r_k] = self._pt(float(c[r_k]))
                if c.get("color"):
                    c["color"] = _resolve_color(c["color"])
                if c.get("bg_fill"):
                    c["bg_fill"] = _resolve_color(c["bg_fill"])
                return c

            gap_pt = self._pt(2.1 if bend is None else abs(float(bend)))
            ctr = (self._pt(center[0]), self._pt(center[1])) if center is not None else (0.0, 0.0)
            sh = _norm_cycle_nodes([shared])[0] if shared is not None else None
            gh = self._wb.dual_cycle(_prep_side(src), _prep_side(dst), shared=sh, center=ctr, gap=gap_pt, name=name)
            if name and getattr(gh, "left", None) is not None:
                self._register_cycle_handles(f"{name}.left", gh.left)  # type: ignore[attr-defined]
            if name and getattr(gh, "right", None) is not None:
                self._register_cycle_handles(f"{name}.right", gh.right)  # type: ignore[attr-defined]
            return gh

        if kd == "radial":
            targets = _norm_cycle_nodes(list(dst) if isinstance(dst, (list, tuple)) else [dst])
            rad = self._pt(5.8 if bend is None else abs(float(bend)))
            ctr = (self._pt(center[0]), self._pt(center[1])) if center is not None else (0.0, 0.0)
            return self._wb.radial(self._resolve_ref(src), targets, center=ctr, radius=rad, color=col, name=name)

        if kd == "fork":
            targets = [self._resolve_ref(t) for t in (list(dst) if isinstance(dst, (list, tuple)) else [dst])]
            return self._wb.fork(self._resolve_ref(src), targets, labels=steps, color=col, name=name)

        if kd == "converge":
            sources = [self._resolve_ref(s) for s in (list(src) if isinstance(src, (list, tuple)) else [src])]
            return self._wb.converge(
                sources,
                self._resolve_ref(dst),
                above=above,
                below=below,
                color=col,
                badge=badge,
                name=name,
            )

        if kd == "branch":
            lbl = above or below
            sag = self._pt(bend) if bend is not None else None
            dir_l = str(direction or "exit").strip().lower()
            is_enter = dir_l in ("enter", "in", "incoming")
            ep_dst = _unwrap_endpoint(dst, self._wb)
            if isinstance(ep_dst, str):
                try:
                    ep_dst = self._wb.resolve(ep_dst)
                except Exception:
                    pass
            return self._wb.branch_at(
                self._resolve_ref(src),
                t=float(at_t),
                to=None if is_enter else ep_dst,
                from_pt=ep_dst if is_enter else None,
                direction="enter" if is_enter else "exit",
                sagitta=sag,
                color=col,
                label=lbl,
                badge=badge,
                name=name,
            )

        if kd == "arc":
            lbl = above or below
            sag = self._pt(bend) if bend is not None else None
            return self._wb.arc_arrow(
                self._resolve_endpoint(src),
                self._resolve_endpoint(dst),
                sagitta=sag,
                color=col,
                label=lbl,
                badge=badge,
                name=name,
            )

        style_map = {
            "rxn": "solid",
            "solid": "solid",
            "eq": "eq",
            "equilibrium": "eq",
            "retro": "retro",
            "no": "no_go",
            "no_go": "no_go",
            "failed": "no_go",
            "skip": "double_slash",
            "double_slash": "double_slash",
            "multistep": "double_slash",
            "triple": "triple_step",
            "hv": "wavy",
            "photo": "wavy",
            "wavy": "wavy",
            "dashed": "dashed",
        }
        st = style_map.get(kd, kd)
        self._auto_space_reaction_pair(src, dst, above, below)
        return self._wb.arrow(
            self._resolve_endpoint(src),
            self._resolve_endpoint(dst),
            above=above,
            below=below,
            style=st,
            color=col,
            badge=badge,
            name=name,
        )

    def link(
        self,
        src: Any = None,
        dst: Any = None,
        *,
        kind: str = "noe",
        waypoints: Optional[Sequence[Tuple[float, float]]] = None,
        bend: Optional[float] = None,
        dashed: Optional[bool] = None,
        color: Optional[str] = None,
        label: Optional[str] = None,
        name: Optional[str] = None,
    ) -> ItemHandle:
        """Unified atom-level arcs & freehand in-truth curves: 'noe', 'hbond', 'coord', 'curly', or 'curve'."""
        kd = str(kind or "noe").strip().lower()
        col = _resolve_color(color)

        if waypoints is not None or kd == "curve":
            if not waypoints or len(waypoints) < 2:
                raise ValueError("link(..., waypoints=...) requires at least 2 (x_bl, y_bl) points.")
            sk_kind = "noe" if kd == "noe" else ("curly" if kd == "curly" else "plain")
            return self._wb.sketch_curve(
                waypoints_bl=[(float(p[0]), float(p[1])) for p in waypoints],
                kind=sk_kind,
                color=col or "#000000",
                dashed=bool(dashed) if dashed is not None else False,
                label=label,
                name=name,
            )

        s_ep = self._resolve_endpoint(src)
        d_ep = self._resolve_endpoint(dst)
        bend_pt = self._pt(bend) if bend is not None else None
        if kd == "noe":
            return self._wb.noe_arc(
                s_ep,
                d_ep,
                bend=bend_pt,
                color=col or COLORS["accent"],
                dashed=True if dashed is None else bool(dashed),
                label=label,
                name=name,
            )
        return self._wb.noncovalent(
            s_ep,
            d_ep,
            kind=kd,
            color=col,
            bend=bend_pt,
            dashed=dashed,
            label=label,
            auto_route=(bend_pt is None),
            name=name,
        )

    def move(self, target: Any, dx: float = 0.0, dy: float = 0.0) -> Union[ItemHandle, GroupHandle]:
        """Nudge a whole item/group OR a molecule's atom subset ((mol, ['C2','C3']) or 'mol:C2,C3') in BL."""
        if isinstance(target, tuple) and len(target) == 2:
            mol_ref, sites = target
            site_list = [sites] if isinstance(sites, str) else list(sites)
            return self._wb.nudge_atoms(_unwrap_ref(mol_ref), site_list, dx_bl=float(dx), dy_bl=float(dy))
        if isinstance(target, str) and ":" in target:
            mol_name, sites_csv = target.split(":", 1)
            site_list = [s.strip() for s in sites_csv.split(",") if s.strip()]
            return self._wb.nudge_atoms(mol_name.strip(), site_list, dx_bl=float(dx), dy_bl=float(dy))
        return self._wb.nudge(_unwrap_ref(target), dx_bl=float(dx), dy_bl=float(dy))

    def layout(
        self,
        targets: Any,
        *,
        align: Optional[str] = None,
        pack: Optional[str] = None,
        gap: Optional[float] = None,
        refit: bool = False,
        pad: Optional[float] = None,
        to: Any = None,
        include: Optional[Sequence[Any]] = None,
    ) -> Any:
        """Unified layout operator: refit box, compact pack ('x'|'y'), snap to anchor, or align items."""
        if refit:
            inc = [self._resolve_ref(x) for x in include] if include is not None else None
            return self._wb.refit(self._resolve_ref(targets), pad_bl=pad, include=inc)
        if pack:
            tlist = [self._resolve_ref(t) for t in targets]
            return self._wb.pack_compact(
                tlist,
                axis=str(pack).strip().lower(),
                gap_bl=0.72 if gap is None else float(gap),
                align=align or "ring_y",
            )
        if to is not None:
            if str(align or "").strip().lower() in ("scaffold", "mcs", "core"):
                tlist = [self._resolve_ref(t) for t in (targets if isinstance(targets, (list, tuple)) else [targets])]
                return self._wb.align_scaffold(tlist, ref=self._resolve_ref(to))
            return self._wb.snap(
                self._resolve_ref(targets),
                align=align or "ring_y",
                to=self._resolve_ref(to),
                gap_bl=gap,
            )
        if align:
            tlist = [self._resolve_ref(t) for t in targets]
            self._wb.align(tlist, mode=str(align))
            return tlist
        return targets

    def edit(
        self,
        target: Any,
        *,
        text: Optional[str] = None,
        above: Optional[str] = None,
        below: Optional[str] = None,
        color: Optional[str] = None,
        dim: Optional[bool] = None,
        size: Optional[float] = None,
        rotate: Optional[float] = None,
        bend: Optional[float] = None,
        flip: bool = False,
        dashed: Optional[bool] = None,
        site: Optional[str] = None,
        swing: Optional[float] = None,
        auto: bool = False,
        remove: bool = False,
        locked: Optional[bool] = None,
        frame_step: Optional[int] = None,
        style_override: Optional[Dict[str, Any]] = None,
    ) -> Any:
        """Unified in-place property editor & delete for any live item on the canvas (enforces physical freeze locks)."""
        ref = _unwrap_ref(target)
        it = None
        try:
            it = self._resolve_item(ref)
        except Exception:
            it = None
        if it is not None:
            if locked is not None:
                it.locked = bool(locked)
            if frame_step is not None:
                it.frame_step = int(frame_step) if int(frame_step) > 0 else None
            if style_override is not None:
                it.style_override = dict(style_override)
            # If only updating lock/frame_step/override metadata, return cleanly
            if not any(
                x is not None and x is not False
                for x in (text, above, below, color, dim, size, rotate, bend, flip, dashed, site, swing, auto, remove)
            ):
                return ref
            if bool(getattr(it, "locked", False)):
                self._wb._last_skipped_locked = list(
                    dict.fromkeys(list(getattr(self._wb, "_last_skipped_locked", [])) + [str(it.name or it.item_id)])
                )
                return ref
        if remove:
            return self._wb.remove(ref)
        if site is not None and (swing is not None or auto or flip):
            return self._wb.swing(ref, str(site), deg=swing, auto=auto, flip=flip)
        col = _resolve_color(color)
        if dim is True:
            self._wb.dim(ref, color=col or COLORS["muted"])
            return ref
        if dim is False and col is None:
            col = "#000000"
        if it is not None and it.kind == "vector_drawing" and (
            bend is not None or flip or dashed is not None or col is not None or text is not None
        ):
            return self._wb.tweak_arc(
                ref,
                bend_bl=bend,
                flip=flip,
                dashed=dashed,
                color=col,
                label=text,
            )
        if it is not None and it.kind == "mol":
            if flip:
                it.mol.flip_h()
            if rotate is not None and abs(float(rotate)) > 1e-6:
                it.mol.rotate(float(rotate))
        if text is not None or above is not None or below is not None:
            self._wb.set_text(ref, content=text, above=above, below=below, color=col)
        elif col is not None:
            if it is not None and it.kind == "mol":
                self._wb.recolor(ref, col)
            else:
                self._wb.set_style(ref, color=col)
        if size is not None:
            if it is not None and it.kind == "arrow":
                self._wb.set_style(ref, label_size=float(size))
            else:
                self._wb.set_style(ref, size=float(size))
        return ref

    def inspect(
        self,
        sight: Optional[Union[str, Path]] = None,
        *,
        show_sites: bool = False,
        width_px: int = 1800,
        zoom_crops: bool = False,
        crops_dir: Optional[Union[str, Path]] = None,
        book_style: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        """Inspect live canvas state: items in BL, physical facts, locks, conflicts, open annotations & Sight PNG."""
        from .invariants import measure_physical_facts
        from .visual_diff import ANNOTATION_COLOR_ISOLATION_NOTICE, build_context_badges
        from .workbench.prefs import format_preference_brief

        bl = self.bl
        items_out: List[Dict[str, Any]] = []
        locked_items: List[str] = []
        for it in self._wb._items:
            bb = it.bbox()
            is_lck = bool(getattr(it, "locked", False))
            if is_lck:
                locked_items.append(str(it.name or it.item_id))
            entry_it: Dict[str, Any] = {
                "id": it.item_id,
                "name": it.name,
                "type": it.kind,
                "bbox_bl": [round(v / bl, 2) for v in bb],
            }
            if is_lck:
                entry_it["locked"] = True
            if getattr(it, "frame_step", None) is not None:
                entry_it["frame_step"] = int(it.frame_step)
            items_out.append(entry_it)
        cfs = self._wb.conflicts()
        open_notes = self._wb.list_review_notes(status="open")
        c_dir = Path(crops_dir) if crops_dir else (Path(sight).parent / ".csmith_crops" if sight else None)
        phys = measure_physical_facts(
            self._wb,
            book_style=book_style,
            out_crops_dir=c_dir,
            generate_crops=bool(zoom_crops and c_dir is not None),
        )
        pref_home = getattr(self._wb, "_prefs_path", None)
        pref_summary = format_preference_brief(
            preset=self._wb.preset,
            prefs_path=pref_home,
            compact=True,
            max_items=6,
        )
        out: Dict[str, Any] = {
            "doc_id": self._wb.doc_id,
            "preset": self.preset,
            "bond_length_pt": bl,
            "applied_preferences": list(getattr(self._wb, "applied_preferences", ()) or ()),
            "item_count": len(items_out),
            "items": items_out,
            "locked_items": locked_items,
            "conflict_count": len(cfs),
            "conflicts": cfs,
            "physical_facts": phys,
            "context_badges": build_context_badges(self._wb, issue_count=int(phys.get("issue_count", 0))),
            "open_review_count": len(open_notes),
            "open_review_notes": open_notes,
            "reference_image": getattr(self._wb, "reference_image", None),
        }
        if open_notes:
            out["annotation_layer_note"] = ANNOTATION_COLOR_ISOLATION_NOTICE
        skipped = list(getattr(self._wb, "_last_skipped_locked", []) or [])
        if skipped:
            out["skipped_locked"] = skipped
        if pref_summary:
            out["learned_preferences"] = [ln.strip() for ln in pref_summary.splitlines() if ln.strip()]
        if sight is not None:
            sg = self._wb.sight_overlay(sight, show_sites=show_sites, width_px=int(width_px))
            out["sight_png"] = sg.get("sight_png")
        return out

    def export(
        self,
        out_base: Union[str, Path],
        *,
        formats: Sequence[str] = ("json", "cdx", "cdxml", "png", "sight"),
        width_px: int = 2400,
    ) -> Dict[str, Any]:
        """Project the single truth into requested output artifacts (json/cdx/cdxml/png/svg/sight)."""
        p = Path(out_base)
        raw_name = p.name
        if raw_name.endswith(".csmith.json"):
            stem = raw_name[: -len(".csmith.json")]
        elif p.suffix.lower() in (".cdxml", ".cdx", ".png", ".svg", ".json"):
            stem = p.stem
        else:
            stem = raw_name
        base = p.parent / stem
        base.parent.mkdir(parents=True, exist_ok=True)

        fmts = {str(f).strip().lower().lstrip(".") for f in formats}
        emit_doc = "json" in fmts or "doc" in fmts or "csmith.json" in fmts
        emit_cdx = "cdx" in fmts
        emit_png = "png" in fmts
        emit_svg = "svg" in fmts
        emit_sight = "sight" in fmts
        emit_cdxml = "cdxml" in fmts or emit_cdx or emit_png or emit_svg or emit_sight

        # Auto-snapshot pre-AI checkpoint before overwriting an existing `.csmith.json`
        if emit_doc:
            existing_doc = base.with_name(f"{stem}.csmith.json")
            if existing_doc.is_file():
                try:
                    from .visual_diff import record_pre_ai_checkpoint

                    record_pre_ai_checkpoint(existing_doc, actor="ai", note=f"export:{stem}")
                except Exception:
                    pass

        out_cdxml = base.with_suffix(".cdxml")
        if emit_cdxml:
            res = self._wb.save(
                out_cdxml,
                emit_cdx=emit_cdx,
                emit_png=emit_png,
                emit_svg=emit_svg,
                emit_doc=emit_doc,
                emit_sight=emit_sight,
                width_px=int(width_px),
            )
            doc_path = res.get("doc")
        else:
            doc_p = base.with_name(f"{stem}.csmith.json")
            self._wb.save_doc(doc_p, doc_id=self._wb.doc_id or stem)
            cfs = self._wb.conflicts()
            res = {
                "ok": True,
                "doc": str(doc_p),
                "conflict_count": len(cfs),
                "conflicts": cfs,
            }
            doc_path = str(doc_p)

        if "conflicts" not in res:
            cfs = self._wb.conflicts()
            res["conflict_count"] = len(cfs)
            res["conflicts"] = cfs
        if "pptx" in fmts:
            from .container_bridge import export_editable_pptx

            rp = export_editable_pptx([self._wb], base.with_suffix(".pptx"), crop_vertical_white=False)
            res["pptx"] = rp.get("path")
        if "docx" in fmts:
            from .container_bridge import export_editable_docx

            rd = export_editable_docx([self._wb], base.with_suffix(".docx"), crop_vertical_white=True)
            res["docx"] = rd.get("path")
        if "cropped_png" in fmts or "cropped_cdx" in fmts:
            from .container_bridge import export_safe_cropped_figure

            rc = export_safe_cropped_figure(
                self._wb,
                base.with_name(f"{stem}_cropped"),
                emit_cdx=("cropped_cdx" in fmts),
                emit_png=("cropped_png" in fmts),
            )
            if rc.get("png"):
                res["cropped_png"] = rc["png"]
            if rc.get("cdx"):
                res["cropped_cdx"] = rc["cdx"]
        if "frames" in fmts:
            from .book import export_frame_sequence

            rf = export_frame_sequence(self._wb, base.parent / f"{stem}_frames", stem=stem, emit_png=True, emit_pptx=True)
            res["frames"] = rf
        if doc_path:
            res["doc"] = str(doc_path)
        return res


# ---------------------------------------------------------------------------
# Pure Canvas Action Stream Engine (`cs do` — zero Python scripts required)
# ---------------------------------------------------------------------------


def _parse_bool(val: Any) -> bool:
    return str(val).strip().lower() in ("1", "true", "yes", "y", "on")


def _parse_pair(raw: str) -> Tuple[float, float]:
    a, b = [p.strip() for p in str(raw).split(",", 1)]
    return (float(a), float(b))


def _parse_csv(raw: str) -> List[str]:
    return [p.strip() for p in str(raw).split(",") if p.strip()]


def _parse_pipe(raw: str) -> List[str]:
    return [p.strip() for p in str(raw).split("|")]


_KNOWN_ACTION_KEYS = {
    "preset", "title", "subtitle", "id", "prefs", "conformer", "subs", "protect", "c1", "color",
    "replace", "attach", "flip", "rotate", "chair", "halo", "dim", "at", "right_of", "left_of",
    "below", "above", "gap", "align", "label", "clear", "badge", "badge_fill", "badge_color", "pos",
    "style", "pi", "dir", "direction", "length", "sites", "move", "swing", "auto", "kind", "text",
    "role", "scale", "width", "height", "fill", "pad", "bend", "steps", "nodes", "radius", "center",
    "left_nodes", "right_nodes", "left_steps", "right_steps", "left_title", "right_title",
    "left_fill", "right_fill", "shared", "shared_sphere", "shared_fill", "t", "from", "src",
    "to", "dst", "side", "waypoints", "dashed", "rows", "highlight", "zebra", "states", "paths",
    "entries", "unit", "name", "refit", "pack", "include", "remove", "sight", "formats",
    "size", "target", "bbox", "point", "category", "scope", "reply", "learn", "resolution",
    "as", "bold", "yield", "anchor", "axis", "back", "ring", "reset", "atoms", "group",
    "mmol", "mg", "limiting", "place", "ref", "mode", "note", "accent", "layer", "show",
    "prefix", "start", "carbons", "col_gap", "row_gap", "row_align", "cols", "w",
    "leaving", "decimals", "formula", "recolor",
    "front", "back", "view", "eluent", "metal", "eq", "fade",
    "clockwise", "e_ox", "e_red", "reversible", "charge", "discharge", "capacity",
    "tl", "tr", "bl", "br", "top", "right", "bottom", "left", "diag",
    "repeat_a", "repeat_b", "head", "tail", "second", "split", "badge",
    "adduct", "measured", "rt1", "rt2", "ee", "racemic", "data", "cyclic", "ss", "resname",
}


def _tokenize_action_line(line: str) -> List[Tuple[str, bool]]:
    """Quote-aware tokenizer preserving quoted flags and chemical triple-bond `#` (only whitespace-preceded `#` starts a comment)."""
    tokens: List[Tuple[str, bool]] = []
    i = 0
    n = len(line)
    while i < n:
        while i < n and line[i].isspace():
            i += 1
        if i >= n:
            break
        if line[i] == "#":
            break
        buf: List[str] = []
        was_quoted = False
        starts_quoted = line[i] in ('"', "'")
        while i < n and not line[i].isspace():
            ch = line[i]
            if ch in ('"', "'"):
                q = ch
                was_quoted = True
                i += 1
                while i < n and line[i] != q:
                    if line[i] == "\\" and i + 1 < n and line[i + 1] in (q, "\\"):
                        buf.append(line[i + 1])
                        i += 2
                    else:
                        buf.append(line[i])
                        i += 1
                if i < n and line[i] == q:
                    i += 1
            else:
                buf.append(ch)
                i += 1
        tok_str = "".join(buf)
        # Only mark fully-quoted tokens (like "C=C1O...") as quoted; keep key="val with spaces" parseable as kv!
        tokens.append((tok_str, starts_quoted and was_quoted))
    return tokens


def _parse_action_tokens(line: str) -> Tuple[str, List[str], Dict[str, str]]:
    toks = _tokenize_action_line(line)
    if not toks:
        return ("", [], {})
    cmd = toks[0][0].strip().lower()
    pos: List[str] = []
    kw: Dict[str, str] = {}
    for tok, is_quoted in toks[1:]:
        if not is_quoted and "=" in tok and not tok.startswith("="):
            k, v = tok.split("=", 1)
            k_clean = k.strip().lower().replace("-", "_")
            # Never swallow ring-alkene SMILES like `C1=CCCCC1` as the sugar anomeric `c1=` kwarg!
            is_ring_smiles = k_clean == "c1" and k.strip().startswith("C") and "1" in v
            if k_clean in _KNOWN_ACTION_KEYS and not is_ring_smiles:
                kw[k_clean] = v
                continue
        pos.append(tok)
    return (cmd, pos, kw)


def _extract_placement(kw: Dict[str, str]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    if "at" in kw:
        out["at"] = _parse_pair(kw["at"])
    for rel in ("right_of", "left_of", "below", "above"):
        if rel in kw:
            out[rel] = kw[rel]
    if "gap" in kw:
        out["gap"] = float(kw["gap"])
    if "align" in kw:
        out["align"] = kw["align"]
    return out


def _unescape_text(val: Optional[str]) -> Optional[str]:
    if val is None:
        return None
    return str(val).replace("\\n", "\n")


_ACTION_LIVE_LABELS: Dict[str, str] = {
    "mol": "正在绘制分子结构",
    "atom": "正在调整原子标记",
    "bond": "正在调整化学键",
    "attach": "正在连接取代基团",
    "replace": "正在替换保护基/取代基",
    "pose": "正在调整分子朝向",
    "adjust": "正在精调局部构象",
    "mark": "正在添加高亮/括号标注",
    "text": "正在添加文字说明",
    "image": "正在插入图片",
    "box": "正在绘制分组外框",
    "arrow": "正在绘制反应箭头与条件",
    "cycle": "正在绘制催化循环",
    "couple": "正在绘制切线耦合弧",
    "dual_cycle": "正在绘制双催化循环",
    "branch": "正在连接循环分支",
    "link": "正在绘制交互弧线",
    "table": "正在绘制筛选表格",
    "energy": "正在绘制自由能曲线",
    "axis": "正在绘制标尺坐标轴",
    "snfg": "正在绘制糖链符号",
    "peptide": "正在绘制肽链珠串",
    "icon": "正在添加实验图标",
    "sphere": "正在添加球体图例",
    "import": "正在导入已有结构",
    "move": "正在微调位置",
    "layout": "正在自动对齐与整理排版",
    "edit": "正在调整样式与文字",
    "note": "正在添加批注",
    "resolve": "已按红笔批注修改完成",
}


def _live_step_bbox_bl(c: Canvas, cmd: str, pos: Sequence[str], prev_count: int) -> Optional[List[float]]:
    bl = max(1.0, float(c.bl))
    wb = c._wb
    target_item = None
    if cmd in ("move", "edit", "atom", "bond", "attach", "replace", "pose", "adjust", "mark") and pos:
        tname = str(pos[0]).split(":", 1)[0]
        try:
            target_item = wb.resolve(tname)._item
        except Exception:
            target_item = None
    elif cmd == "layout" and pos:
        first_t = _parse_csv(pos[0])[0] if _parse_csv(pos[0]) else ""
        try:
            target_item = wb.resolve(first_t)._item
        except Exception:
            target_item = None
    if target_item is None and len(wb._items) > prev_count:
        target_item = wb._items[-1]
    elif target_item is None and wb._items:
        target_item = wb._items[-1]
    if target_item is None:
        return None
    bx0, by0, bx1, by1 = target_item.bbox()
    return [round(bx0 / bl, 2), round(by0 / bl, 2), round(bx1 / bl, 2), round(by1 / bl, 2)]


def run_action_script(
    script_text: str,
    *,
    canvas: Optional[Canvas] = None,
    doc_path: Optional[Union[str, Path]] = None,
    use_local_prefs: bool = True,
) -> Dict[str, Any]:
    """Execute a pure multi-line ChemSmith action stream on a live canvas (zero Python boilerplate).

    Returns ``{ok, canvas, actions_run, doc, export, inspect, conflict_count, conflicts}``.
    """
    cv = canvas
    active_doc: Optional[Path] = Path(doc_path).resolve() if doc_path else None
    if cv is None and active_doc is not None and active_doc.is_file():
        cv = Canvas.open(active_doc, use_local_prefs=use_local_prefs)

    # Join backslash-continued lines (strip any UTF-8 BOM from Windows PowerShell files)
    merged_lines: List[str] = []
    buf = ""
    for raw_ln in str(script_text).lstrip("\ufeff").splitlines():
        s = raw_ln.strip()
        if not s or s.startswith("#"):
            if buf:
                merged_lines.append(buf)
                buf = ""
            continue
        if s.endswith("\\"):
            buf += s[:-1] + " "
        else:
            merged_lines.append((buf + s).strip())
            buf = ""
    if buf.strip():
        merged_lines.append(buf.strip())

    def _need_cv() -> Canvas:
        nonlocal cv
        if cv is None:
            cv = Canvas("paper", use_local_prefs=use_local_prefs)
        return cv

    last_export: Optional[Dict[str, Any]] = None
    last_inspect: Optional[Dict[str, Any]] = None
    actions_run = 0

    for idx, ln in enumerate(merged_lines, 1):
        cmd, pos, kw = _parse_action_tokens(ln)
        if not cmd:
            continue
        prev_item_count = len(cv._wb._items) if cv is not None else 0
        try:
            if cmd == "new":
                preset = pos[0] if pos else kw.get("preset", "paper")
                cv = Canvas(
                    preset=preset,
                    title=_unescape_text(kw.get("title")),
                    subtitle=_unescape_text(kw.get("subtitle")),
                    doc_id=kw.get("id"),
                    use_local_prefs=_parse_bool(kw["prefs"]) if "prefs" in kw else use_local_prefs,
                )
            elif cmd == "open":
                dp = Path(pos[0]).expanduser().resolve()
                active_doc = dp
                if dp.is_file():
                    cv = Canvas.open(dp, use_local_prefs=use_local_prefs)
                else:
                    cv = Canvas(preset=kw.get("preset", "paper"), use_local_prefs=use_local_prefs)
                    dp.parent.mkdir(parents=True, exist_ok=True)
                    cv._wb.save_doc(dp, doc_id=dp.stem.replace(".csmith", ""))
            elif cmd == "mol":
                c = _need_cv()
                if "from" in kw and len(pos) >= 1:
                    name = pos[0]
                    src_it = c._resolve_item(kw["from"])
                    if getattr(src_it, "kind", "") != "mol":
                        raise ValueError(f"mol from={kw['from']!r} must reference an existing molecule.")
                    m = Mol(src_it.mol)
                    if kw.get("color"):
                        m.mark(kind="color", color=kw["color"])
                else:
                    if len(pos) < 2:
                        raise ValueError("mol syntax: mol <name> <smiles_or_template> [protect=Bn] [right_of=...] [dim=true] | or mol <name> from=<existing_mol>")
                    name, spec = pos[0], pos[1]
                    subs_map: Optional[Dict[str, str]] = None
                    if "subs" in kw:
                        subs_map = {}
                        for kv in _parse_csv(kw["subs"]):
                            sk, sv = kv.split(":", 1)
                            subs_map[sk.strip()] = sv.strip()
                    m = Mol(
                        spec,
                        conformer=kw.get("conformer"),
                        subs=subs_map,
                        protect=kw.get("protect"),
                        c1=kw.get("c1"),
                        color=kw.get("color"),
                    )
                if "replace" in kw:
                    for rep_item in [r.strip() for r in kw["replace"].split(";") if r.strip()]:
                        old_g, new_g = [x.strip() for x in rep_item.split("->", 1)]
                        m.replace(old_g, new_g)
                if "attach" in kw:
                    for att_item in [a.strip() for a in kw["attach"].split(";") if a.strip()]:
                        parts = [x.strip() for x in att_item.split(":")]
                        site_a = parts[0]
                        grp_a = parts[1]
                        st_a = parts[2] if len(parts) >= 3 else None
                        col_a = parts[3] if len(parts) >= 4 else None
                        m.attach(site_a, grp_a, style=st_a, color=col_a)
                if "flip" in kw or "rotate" in kw or "chair" in kw:
                    m.pose(
                        rotate=float(kw.get("rotate", 0.0)),
                        flip=kw.get("flip"),
                        chair=kw.get("chair"),
                    )
                if "halo" in kw:
                    for h_item in [x.strip() for x in kw["halo"].split(";") if x.strip()]:
                        if ":" in h_item:
                            s_part, c_part = h_item.rsplit(":", 1)
                            m.mark(kind="halo", sites=_parse_csv(s_part), color=c_part.strip())
                        else:
                            m.mark(kind="halo", sites=_parse_csv(h_item))
                if _parse_bool(kw.get("dim", "false")):
                    m.mark(kind="dim", color=kw.get("color"))
                c.add(m, name, **_extract_placement(kw))
            elif cmd in ("atom", "bond", "attach", "replace", "pose", "adjust", "mark"):
                c = _need_cv()
                if not pos:
                    raise ValueError(f"{cmd} requires a placed molecule name first.")
                mol_name = pos[0]
                m_item = c._resolve_item(mol_name)
                if getattr(m_item, "kind", "") != "mol":
                    raise ValueError(f"{mol_name!r} is not a molecule.")
                m_wrap = Mol(m_item.mol)
                m_wrap._wb = m_item.mol  # edit live in place
                if cmd == "atom":
                    m_wrap.atom(
                        pos[1],
                        label=_unescape_text(kw.get("label")),
                        color=kw.get("color"),
                        clear=_parse_bool(kw.get("clear", "false")),
                        badge=kw.get("badge"),
                        pos=kw.get("pos", "auto"),
                    )
                elif cmd == "bond":
                    b_tgt: Any = tuple(pos[1].split("-")) if "-" in pos[1] else pos[1]
                    m_wrap.bond(
                        b_tgt,
                        style=kw.get("style"),
                        color=kw.get("color"),
                        pi=kw.get("pi"),
                        gap=_parse_bool(kw.get("gap", "false")),
                    )
                elif cmd == "attach":
                    m_wrap.attach(
                        pos[1],
                        pos[2],
                        dir=kw.get("dir", "eq"),
                        style=kw.get("style"),
                        color=kw.get("color"),
                        length=float(kw["length"]) if "length" in kw else None,
                    )
                elif cmd == "replace":
                    m_wrap.replace(
                        pos[1],
                        pos[2],
                        sites=_parse_csv(kw["sites"]) if "sites" in kw else None,
                        color=kw.get("color"),
                    )
                elif cmd == "pose":
                    m_wrap.pose(
                        rotate=float(kw.get("rotate", 0.0)),
                        flip=kw.get("flip"),
                        chair=kw.get("chair"),
                    )
                elif cmd == "adjust":
                    tgt_sites: Any = _parse_csv(pos[1]) if "," in pos[1] else pos[1]
                    mv_p = _parse_pair(kw["move"]) if "move" in kw else None
                    m_wrap.adjust(
                        tgt_sites,
                        move=mv_p,
                        swing=float(kw["swing"]) if "swing" in kw else None,
                        auto=_parse_bool(kw.get("auto", "false")),
                        flip=_parse_bool(kw.get("flip", "false")),
                    )
                elif cmd == "mark":
                    m_wrap.mark(
                        kind=kw.get("kind", "halo"),
                        sites=_parse_csv(kw["sites"]) if "sites" in kw else (pos[1] if len(pos) > 1 else None),
                        color=kw.get("color"),
                        text=_unescape_text(kw.get("text")),
                    )
            elif cmd == "text":
                c = _need_cv()
                if len(pos) < 2:
                    raise ValueError('text syntax: text <name> "<content>" [role=body|title|caption] [below=...]')
                c.text(
                    _unescape_text(pos[1]) or "",
                    name=pos[0],
                    role=kw.get("role", "body"),
                    color=kw.get("color"),
                    scale=float(kw.get("scale", 1.0)),
                    **_extract_placement(kw),
                )
            elif cmd == "image":
                c = _need_cv()
                c.add(
                    Path(pos[1]),
                    name=pos[0],
                    width=float(kw["width"]) if "width" in kw else None,
                    height=float(kw["height"]) if "height" in kw else None,
                    **_extract_placement(kw),
                )
            elif cmd == "box":
                c = _need_cv()
                if len(pos) < 2:
                    raise ValueError('box syntax: box <name> <target1,target2> [style=frame|tint|panel|banner|ts|divider] [title="..."]')
                c.box(
                    _parse_csv(pos[1]),
                    name=pos[0],
                    title=_unescape_text(kw.get("title")),
                    style=kw.get("style", "frame"),
                    color=kw.get("color"),
                    fill=kw.get("fill"),
                    pad=float(kw["pad"]) if "pad" in kw else None,
                )
            elif cmd == "arrow":
                c = _need_cv()
                if len(pos) < 3:
                    raise ValueError('arrow syntax: arrow <name> <src> <dst> [kind=rxn|eq|retro|no|skip|hv|arc|fork|converge|radial] [above="..."]')
                _ARROW_KINDS = {"rxn", "eq", "retro", "no", "skip", "hv", "photo", "wavy", "dashed", "arc", "fork", "converge", "radial"}
                a_name = pos[0]
                if "kind" in kw:
                    a_kind = kw["kind"]
                elif a_name.lower() in _ARROW_KINDS:
                    a_kind = a_name.lower()
                else:
                    a_kind = "rxn"
                def _maybe_pt(tok_s: str) -> Any:
                    if "," in tok_s and ":" not in tok_s:
                        parts_p = [p.strip() for p in tok_s.split(",")]
                        if len(parts_p) == 2:
                            try:
                                return (float(parts_p[0]), float(parts_p[1]))
                            except ValueError:
                                pass
                    return tok_s

                src_arg: Any = _parse_csv(pos[1]) if a_kind == "converge" else _maybe_pt(pos[1])
                dst_arg: Any = _parse_csv(pos[2]) if a_kind in ("fork", "radial") else _maybe_pt(pos[2])
                st_list = _parse_pipe(kw["steps"]) if "steps" in kw else None
                c.arrow(
                    src_arg,
                    dst_arg,
                    above=_unescape_text(kw.get("above")),
                    below=_unescape_text(kw.get("below")),
                    kind=a_kind,
                    bend=float(kw["bend"]) if "bend" in kw else None,
                    color=kw.get("color"),
                    badge=kw.get("badge"),
                    steps=st_list,
                    name=a_name,
                )
            elif cmd == "cycle":
                c = _need_cv()
                if not pos or "nodes" not in kw:
                    raise ValueError('cycle syntax: cycle <name> nodes="A|B|C" [steps="s1@1|s2@2|s3"] [radius=4.2] [title="..."]')
                c_name = pos[0]
                raw_nodes = [_unescape_text(x) or "" for x in _parse_pipe(kw["nodes"])]
                raw_steps = [_unescape_text(x) or "" for x in _parse_pipe(kw["steps"])] if "steps" in kw else None
                c.arrow(
                    raw_nodes,
                    kind="cycle",
                    bend=float(kw["radius"]) if "radius" in kw else None,
                    steps=raw_steps,
                    title=_unescape_text(kw.get("title")),
                    center=_parse_pair(kw["center"]) if "center" in kw else None,
                    color=kw.get("color"),
                    name=c_name,
                )
            elif cmd == "dual_cycle":
                c = _need_cv()
                if not pos or "left_nodes" not in kw or "right_nodes" not in kw:
                    raise ValueError('dual_cycle syntax: dual_cycle <name> left_nodes="A|B" right_nodes="C|D" [shared="Cat"] [left_steps="..."] [right_steps="..."]')
                dc_name = pos[0]
                l_dict: Dict[str, Any] = {"nodes": [_unescape_text(x) or "" for x in _parse_pipe(kw["left_nodes"])]}
                r_dict: Dict[str, Any] = {"nodes": [_unescape_text(x) or "" for x in _parse_pipe(kw["right_nodes"])]}
                if "left_steps" in kw:
                    l_dict["steps"] = [_unescape_text(x) or "" for x in _parse_pipe(kw["left_steps"])]
                if "right_steps" in kw:
                    r_dict["steps"] = [_unescape_text(x) or "" for x in _parse_pipe(kw["right_steps"])]
                if "left_title" in kw:
                    l_dict["title"] = _unescape_text(kw["left_title"])
                if "right_title" in kw:
                    r_dict["title"] = _unescape_text(kw["right_title"])
                if "radius" in kw:
                    l_dict["radius"] = float(kw["radius"])
                    r_dict["radius"] = float(kw["radius"])
                if "left_fill" in kw:
                    l_dict["bg_fill"] = kw["left_fill"]
                if "right_fill" in kw:
                    r_dict["bg_fill"] = kw["right_fill"]
                sh_val: Any = None
                if "shared" in kw:
                    sh_val = {"text": _unescape_text(kw["shared"]), "sphere": _parse_bool(kw.get("shared_sphere", "false"))}
                    if "shared_fill" in kw:
                        sh_val["fill"] = kw["shared_fill"]
                c.arrow(
                    l_dict,
                    r_dict,
                    kind="dual_cycle",
                    shared=sh_val,
                    bend=float(kw["gap"]) if "gap" in kw else None,
                    center=_parse_pair(kw["center"]) if "center" in kw else None,
                    name=dc_name,
                )
            elif cmd == "branch":
                c = _need_cv()
                if len(pos) < 3:
                    raise ValueError('branch syntax: branch <name> <cycle.arc0|arrow> <target_or_label> [dir=enter|exit] [t=0.5] [side=outside|inside] [label="..."]')
                b_dst: Any = _parse_pair(pos[2]) if "," in pos[2] and ":" not in pos[2] else _unescape_text(pos[2])
                c.arrow(
                    pos[1],
                    b_dst,
                    kind="branch",
                    at_t=float(kw.get("t", 0.5)),
                    direction=kw.get("dir", kw.get("direction", "exit")),
                    above=_unescape_text(kw.get("label", kw.get("above"))),
                    bend=float(kw["bend"]) if "bend" in kw else None,
                    color=kw.get("color"),
                    badge=kw.get("badge"),
                    name=pos[0],
                )
            elif cmd == "couple":
                c = _need_cv()
                if len(pos) < 2:
                    raise ValueError('couple syntax: couple <name> <cycle.arc0|arrow> from="X" to="Y" [t=0.5] [radius=2.2] [label="reagent"]')
                src_s = _unescape_text(kw.get("from", kw.get("src")))
                dst_s = _unescape_text(kw.get("to", kw.get("dst")))
                bd_arg: Any = kw.get("badge")
                if bd_arg and ("badge_fill" in kw or "badge_color" in kw):
                    bd_arg = {
                        "text": bd_arg,
                        "fill": _resolve_color(kw.get("badge_fill"), "#16A34A"),
                        "color": _resolve_color(kw.get("badge_color"), "#FFFFFF"),
                        "style": "pill" if len(bd_arg) >= 2 else "circle",
                    }
                elif bd_arg and len(bd_arg) >= 2:
                    _BADGE_FILLS = {"SET": "#16A34A", "HAT": "#16A34A", "XAT": "#EAB308", "PCET": "#2563EB", "LMCT": "#DC2626"}
                    bf = _BADGE_FILLS.get(bd_arg.upper(), "#1E293B")
                    bc = "#111827" if bf == "#EAB308" else "#FFFFFF"
                    bd_arg = {"text": bd_arg, "fill": bf, "color": bc, "style": "pill"}
                c.arrow(
                    pos[1],
                    (src_s, dst_s),
                    kind="couple",
                    at_t=float(kw.get("t", 0.5)),
                    direction=kw.get("side", "outside"),
                    bend=float(kw["radius"]) if "radius" in kw else None,
                    above=_unescape_text(kw.get("label")),
                    color=kw.get("color"),
                    badge=bd_arg,
                    name=pos[0],
                )
            elif cmd == "link":
                c = _need_cv()
                l_name = pos[0] if pos else kw.get("name")
                wps = [_parse_pair(seg) for seg in kw["waypoints"].split(";") if seg.strip()] if "waypoints" in kw else None
                src_ep = (_parse_pair(pos[1]) if "," in pos[1] and ":" not in pos[1] else pos[1]) if len(pos) >= 2 else None
                dst_ep = (_parse_pair(pos[2]) if "," in pos[2] and ":" not in pos[2] else pos[2]) if len(pos) >= 3 else None
                c.link(
                    src_ep,
                    dst_ep,
                    kind=kw.get("kind", "curve" if wps else "noe"),
                    waypoints=wps,
                    bend=float(kw["bend"]) if "bend" in kw else None,
                    dashed=_parse_bool(kw["dashed"]) if "dashed" in kw else None,
                    color=kw.get("color"),
                    label=_unescape_text(kw.get("label")),
                    name=l_name,
                )
            elif cmd == "table":
                c = _need_cv()
                if not pos or "rows" not in kw:
                    raise ValueError('table syntax: table <name> rows="H1|H2; r1c1|r1c2; r2c1|r2c2" [below=...] [highlight=0]')
                t_rows = [[cell.strip() for cell in r.split("|")] for r in kw["rows"].split(";") if r.strip()]
                t_opts: Dict[str, Any] = {}
                if "highlight" in kw:
                    t_opts["highlight_rows"] = [int(x) for x in _parse_csv(kw["highlight"])]
                if "zebra" in kw:
                    t_opts["zebra"] = _parse_bool(kw["zebra"])
                c.widget("table", t_rows, name=pos[0], title=_unescape_text(kw.get("title")), **_extract_placement(kw), **t_opts)
            elif cmd == "energy":
                c = _need_cv()
                if not pos or ("states" not in kw and "paths" not in kw):
                    raise ValueError('energy syntax: energy <name> states="SM:0|TS:12.4|P:-7.8" [color=accent] [title="..."]')
                if "paths" in kw:
                    p_dict: Dict[str, List[Tuple[str, float]]] = {}
                    for seg in kw["paths"].split(";"):
                        seg = seg.strip()
                        if not seg:
                            continue
                        p_name, st_str = seg.split("=", 1)
                        p_dict[p_name.strip()] = [
                            (s.split(":", 1)[0].strip(), float(s.split(":", 1)[1].strip()))
                            for s in st_str.split("|")
                            if ":" in s
                        ]
                    e_data: Any = p_dict
                else:
                    e_data = [
                        (s.split(":", 1)[0].strip(), float(s.split(":", 1)[1].strip()))
                        for s in kw["states"].split("|")
                        if ":" in s
                    ]
                e_opts: Dict[str, Any] = {}
                if "width" in kw:
                    e_opts["width"] = float(kw["width"])
                if "height" in kw:
                    e_opts["height"] = float(kw["height"])
                c.widget("energy", e_data, name=pos[0], title=_unescape_text(kw.get("title")), color=kw.get("color"), **_extract_placement(kw), **e_opts)
            elif cmd == "axis":
                c = _need_cv()
                if not pos or "entries" not in kw:
                    raise ValueError('axis syntax: axis <name> entries="0.8:PhSH|1.4:PhOH|2.1:MeOH" [unit="V vs SCE"] [title="..."]')
                a_entries = [
                    (float(s.split(":", 1)[0].strip()), s.split(":", 1)[1].strip())
                    for s in kw["entries"].split("|")
                    if ":" in s
                ]
                a_opts: Dict[str, Any] = {}
                if "unit" in kw:
                    a_opts["unit"] = kw["unit"]
                if "length" in kw:
                    a_opts["length"] = float(kw["length"])
                c.widget("axis", a_entries, name=pos[0], title=_unescape_text(kw.get("title")), **_extract_placement(kw), **a_opts)
            elif cmd in ("snfg", "peptide", "icon", "sphere"):
                c = _need_cv()
                if len(pos) < 2:
                    raise ValueError(f'{cmd} syntax: {cmd} <name> "<spec>" [below=...]')
                c.widget(cmd, pos[1], name=pos[0], color=kw.get("color"), title=_unescape_text(kw.get("title")), **_extract_placement(kw))
            elif cmd == "import":
                c = _need_cv()
                if not pos:
                    raise ValueError("import syntax: import <source.csmith.json> [item1,item2] [right_of=...] [name=...]")
                imp_items = _parse_csv(pos[1]) if len(pos) >= 2 else None
                c.import_from(pos[0], items=imp_items, name=kw.get("name"), **_extract_placement(kw))
            elif cmd == "move":
                c = _need_cv()
                if len(pos) < 3:
                    raise ValueError("move syntax: move <target_or_mol:C2,C3> <dx_bl> <dy_bl>")
                c.move(pos[0], dx=float(pos[1]), dy=float(pos[2]))
            elif cmd == "layout":
                c = _need_cv()
                if not pos:
                    raise ValueError("layout syntax: layout <targets> [refit=true] [pack=x|y] [align=...] [to=...] [gap=...]")
                tgts = _parse_csv(pos[0])
                is_refit = _parse_bool(kw.get("refit", "false"))
                tgt_arg: Any = tgts[0] if (is_refit or "to" in kw) and len(tgts) == 1 else tgts
                c.layout(
                    tgt_arg,
                    align=kw.get("align"),
                    pack=kw.get("pack"),
                    gap=float(kw["gap"]) if "gap" in kw else None,
                    refit=is_refit,
                    pad=float(kw["pad"]) if "pad" in kw else None,
                    to=kw.get("to"),
                    include=_parse_csv(kw["include"]) if "include" in kw else None,
                )
            elif cmd == "edit":
                c = _need_cv()
                if not pos:
                    raise ValueError("edit syntax: edit <target> [color=...] [dim=true] [size=...] [rotate=...] [text=...] [above=...] [below=...] [bend=...] [flip=true] [remove=true]")
                c.edit(
                    pos[0],
                    text=_unescape_text(kw.get("text")),
                    above=_unescape_text(kw.get("above")),
                    below=_unescape_text(kw.get("below")),
                    color=kw.get("color"),
                    dim=_parse_bool(kw["dim"]) if "dim" in kw else None,
                    size=float(kw["size"]) if "size" in kw else None,
                    rotate=float(kw["rotate"]) if "rotate" in kw else None,
                    bend=float(kw["bend"]) if "bend" in kw else None,
                    flip=_parse_bool(kw.get("flip", "false")),
                    dashed=_parse_bool(kw["dashed"]) if "dashed" in kw else None,
                    site=kw.get("site"),
                    swing=float(kw["swing"]) if "swing" in kw else None,
                    auto=_parse_bool(kw.get("auto", "false")),
                    remove=_parse_bool(kw.get("remove", "false")),
                )
            elif cmd == "note":
                c = _need_cv()
                if not pos:
                    raise ValueError("note syntax: note \"<instruction>\" [target=...] [bbox=x0,y0,x1,y1] [category=...] [scope=...]")
                bb_arg = None
                if "bbox" in kw:
                    bb_arg = [float(v) for v in _parse_csv(kw["bbox"])]
                pt_arg = _parse_pair(kw["point"]) if "point" in kw else None
                c._wb.add_review_note(
                    _unescape_text(pos[0]) or "",
                    target=kw.get("target"),
                    bbox_bl=bb_arg,
                    point_bl=pt_arg,
                    category=kw.get("category", "layout_balance"),
                    scope=kw.get("scope", "this_figure_only"),
                )
            elif cmd == "resolve":
                c = _need_cv()
                if not pos:
                    raise ValueError("resolve syntax: resolve <note_id> [reply=\"...\"] [learn=true]")
                resolved_n = c._wb.resolve_review_note(
                    pos[0],
                    resolution=_unescape_text(kw.get("reply") or kw.get("resolution") or "") or "",
                )
                if _parse_bool(kw.get("learn", "false")):
                    from .workbench.journal import record_coaching_note

                    record_coaching_note(
                        str(resolved_n.get("instruction") or ""),
                        categories=(str(resolved_n.get("category") or "layout_balance"),),
                        scope=str(resolved_n.get("scope") or "local_lab_preference"),
                        preset=c._wb.preset,
                        target=resolved_n.get("target"),
                        bbox_bl=resolved_n.get("bbox_bl"),
                        doc_id=c._wb.doc_id,
                    )
            elif cmd == "ref":
                c = _need_cv()
                if not pos:
                    raise ValueError('ref syntax: ref <image_path> [opacity=0.32] [visible=true]')
                c._wb.set_reference_image(
                    pos[0],
                    opacity=float(kw.get("opacity", 0.32)),
                    visible=_parse_bool(kw.get("visible", "true")),
                    mode=str(kw.get("mode", "overlay")),
                    note=_unescape_text(kw.get("note")) or "",
                )
            elif cmd == "grow":
                c = _need_cv()
                from .surgical import grow_substituent

                if len(pos) < 3:
                    raise ValueError("grow syntax: grow <mol> <atom_ref|para|1> <group> [bond=single] [color=...] [expand=false]")
                grow_substituent(
                    c._wb,
                    pos[0],
                    pos[1],
                    pos[2],
                    bond_type=str(kw.get("bond", kw.get("bond_type", "single"))),
                    angle_deg=float(kw["angle"]) if "angle" in kw else None,
                    color=kw.get("color"),
                    expand=_parse_bool(kw.get("expand", "false")),
                )
            elif cmd == "expand":
                c = _need_cv()
                from .surgical import expand_abbreviation

                if len(pos) < 2:
                    raise ValueError("expand syntax: expand <mol> <atom_ref>")
                expand_abbreviation(c._wb, pos[0], pos[1])
            elif cmd == "contract":
                c = _need_cv()
                from .surgical import contract_group

                if len(pos) < 2:
                    raise ValueError("contract syntax: contract <mol> <atom_ref|a1,a2> [alias=OBn]")
                refs = _parse_csv(pos[1]) if "," in pos[1] else pos[1]
                contract_group(c._wb, pos[0], refs, alias=kw.get("alias"))
            elif cmd == "protect":
                c = _need_cv()
                from .surgical import batch_modify_sites

                if len(pos) < 2:
                    raise ValueError("protect syntax: protect <mol> <PG> [pattern=OH] [except=C2] [set=C1:STol]")
                exc_list = _parse_csv(kw["except"]) if "except" in kw else None
                repl_map: Dict[str, str] = {}
                if "set" in kw:
                    for seg in _parse_csv(kw["set"]):
                        if ":" in seg:
                            rk, rv = seg.split(":", 1)
                            repl_map[rk.strip()] = rv.strip()
                batch_modify_sites(
                    c._wb,
                    pos[0],
                    default_group=pos[1],
                    target_pattern=str(kw.get("pattern", "OH")),
                    exceptions=exc_list,
                    replacements=repl_map or None,
                    color=kw.get("color"),
                )
            elif cmd == "cip":
                c = _need_cv()
                from .surgical import compute_and_annotate_cip

                if not pos:
                    raise ValueError("cip syntax: cip <mol> [color=#1D4ED8]")
                compute_and_annotate_cip(c._wb, pos[0], annotate=True, color=str(kw.get("color", "#1D4ED8")))
            elif cmd == "reflow":
                c = _need_cv()
                from .physics_layout import auto_reflow_overlaps

                auto_reflow_overlaps(c._wb, respect_locked=True, min_gap_bl=float(kw.get("gap", 0.35)))
            elif cmd == "ripple":
                c = _need_cv()
                from .physics_layout import ripple_shift

                if not pos:
                    raise ValueError("ripple syntax: ripple <anchor_name> [dx=1.0]")
                ripple_shift(c._wb, pos[0], dx_bl=float(kw["dx"]) if "dx" in kw else None)
            elif cmd == "push":
                c = _need_cv()
                from .physics_layout import attach_curved_arrow

                if len(pos) < 2:
                    raise ValueError("push syntax: push <mol:bond:b1|mol:lp:1> <mol:2> [electrons=2] [color=#1D4ED8]")
                attach_curved_arrow(
                    c._wb,
                    pos[0],
                    pos[1],
                    electrons=int(kw.get("electrons", 2)),
                    bend_bl=float(kw["bend"]) if "bend" in kw else None,
                    color=str(kw.get("color", "#1D4ED8")),
                    name=kw.get("name"),
                )
            elif cmd == "ts":
                c = _need_cv()
                from .physics_layout import add_ts_partial_bond

                if len(pos) < 3:
                    raise ValueError("ts syntax: ts <mol> <u_ref> <v_ref> [brackets=false]")
                add_ts_partial_bond(
                    c._wb,
                    pos[0],
                    pos[1],
                    pos[2],
                    add_dagger=True,
                    add_brackets=_parse_bool(kw.get("brackets", "false")),
                )
            elif cmd == "chain":
                c = _need_cv()
                from .chemdraw_tools import grow_acyclic_chain

                if not pos:
                    raise ValueError("chain syntax: chain <length> [mol=m1 atom=1] [at=x,y] [end=OH] [name=...]")
                grow_acyclic_chain(
                    c._wb,
                    length=int(pos[0]),
                    mol_name=kw.get("mol"),
                    atom_ref=kw.get("atom"),
                    origin_bl=_parse_pair(kw["at"]) if "at" in kw else (0.0, 0.0),
                    direction_deg=float(kw["angle"]) if "angle" in kw else None,
                    terminal_group=kw.get("end"),
                    color=str(kw.get("color", "#000000")),
                    name=kw.get("name"),
                )
            elif cmd == "invert":
                c = _need_cv()
                from .chemdraw_tools import invert_stereocenter

                if len(pos) < 2:
                    raise ValueError("invert syntax: invert <mol> <atom_ref>")
                invert_stereocenter(c._wb, pos[0], pos[1])
            elif cmd == "flipez":
                c = _need_cv()
                from .chemdraw_tools import flip_double_bond

                if len(pos) < 2:
                    raise ValueError("flipez syntax: flipez <mol> <bond_ref>")
                flip_double_bond(c._wb, pos[0], pos[1])
            elif cmd == "crossings":
                c = _need_cv()
                from .chemdraw_tools import resolve_bond_crossings

                if not pos:
                    raise ValueError("crossings syntax: crossings <mol>")
                resolve_bond_crossings(c._wb, pos[0])
            elif cmd == "orbital":
                c = _need_cv()
                from .chemdraw_tools import add_orbital

                if len(pos) < 2:
                    raise ValueError("orbital syntax: orbital <mol> <atom_ref> [kind=p|s|sp3|dz2|dxy] [angle=90]")
                add_orbital(
                    c._wb,
                    pos[0],
                    pos[1],
                    kind=str(kw.get("kind", "p")),
                    angle_deg=float(kw["angle"]) if "angle" in kw else None,
                    color=str(kw.get("color", "#1D4ED8")),
                )
            elif cmd == "aromcircle":
                c = _need_cv()
                from .chemdraw_tools import add_delocalized_ring

                if not pos:
                    raise ValueError("aromcircle syntax: aromcircle <mol> [ring=R1] [strip=false]")
                add_delocalized_ring(
                    c._wb,
                    pos[0],
                    ring_id=str(kw.get("ring", "R1")),
                    style=str(kw.get("style", "circle")),
                    strip_kekule=_parse_bool(kw.get("strip", "false")),
                )
            elif cmd == "biopolymer":
                c = _need_cv()
                from .chem_intel import build_biopolymer

                if not pos:
                    raise ValueError("biopolymer syntax: biopolymer <sequence> [kind=auto|dna|rna|peptide] [mode=structure|beads] [name=...]")
                build_biopolymer(
                    c._wb,
                    pos[0],
                    kind=str(kw.get("kind", "auto")),
                    mode=str(kw.get("mode", "structure")),
                    origin_bl=_parse_pair(kw["at"]) if "at" in kw else (0.0, 0.0),
                    name=kw.get("name"),
                )
            elif cmd == "stylesheet":
                c = _need_cv()
                from .stylesheets import apply_stylesheet

                if not pos:
                    raise ValueError("stylesheet syntax: stylesheet <acs_1996|acs_jacs|rsc|angew|nature|science|thesis_a4|slide_16_9|...>")
                apply_stylesheet(c._wb, pos[0], rescale_geometry=_parse_bool(kw.get("rescale", "true")))
            elif cmd == "renumber":
                c = _need_cv()
                from .stylesheets import renumber_compounds

                renumber_compounds(
                    c._wb,
                    start=int(kw.get("start", 1)),
                    series_prefix=str(kw.get("prefix", "")),
                    style=str(kw.get("style", "numeric")),
                    create_missing=_parse_bool(kw.get("create", "false")),
                )
            elif cmd == "maprxn":
                c = _need_cv()
                from .chem_intel import map_reaction_changes

                if len(pos) < 2:
                    raise ValueError("maprxn syntax: maprxn <reactant_mol> <product_mol>")
                map_reaction_changes(c._wb, pos[0], pos[1], highlight=True)
            elif cmd == "substyle":
                c = _need_cv()
                from .top_journal_primitives import style_substructure

                if len(pos) < 2:
                    raise ValueError("substyle syntax: substyle <mol> <group_or_SMARTS_or_R1> [color=#1D4ED8] [bold=true] [glow=#DBEAFE]")
                tgt_q = pos[1]
                style_substructure(
                    c._wb,
                    pos[0],
                    ring=tgt_q if tgt_q.upper().startswith("R") and tgt_q[1:].isdigit() else None,
                    match=None if (tgt_q.upper().startswith("R") and tgt_q[1:].isdigit()) else tgt_q,
                    color=kw.get("color"),
                    bold=_parse_bool(kw.get("bold", "false")),
                    glow_color=kw.get("glow"),
                    glow_mode=str(kw.get("mode", "auto")),
                    glow_opacity=float(kw.get("opacity", 0.28)),
                    glow_label=_unescape_text(kw.get("label")),
                )
            elif cmd == "bondcut":
                c = _need_cv()
                from .top_journal_primitives import add_bond_cut

                if len(pos) < 2:
                    raise ValueError('bondcut syntax: bondcut <mol> <bond_id|u-v> [style=wavy|double_slash|dashed] [color=#DC2626] [label="..."]')
                add_bond_cut(
                    c._wb,
                    pos[0],
                    pos[1],
                    style=str(kw.get("style", "wavy")),
                    color=str(kw.get("color", "#DC2626")),
                    label=_unescape_text(kw.get("label")),
                    name=kw.get("name"),
                )
            elif cmd == "shape":
                c = _need_cv()
                from .top_journal_primitives import add_spatial_shape

                if len(pos) < 2:
                    raise ValueError('shape syntax: shape <name> <pocket|steric_wall|cone|surface|cloud> [target=...] [side=behind] [w=3.8] [h=2.6] [angle=0] [color=#3B82F6] [label="..."]')
                add_spatial_shape(
                    c._wb,
                    pos[1],
                    target=kw.get("target"),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    side=str(kw.get("side", "behind")),
                    width_bl=float(kw.get("w", kw.get("width", 3.8))),
                    height_bl=float(kw.get("h", kw.get("height", 2.6))),
                    angle_deg=float(kw.get("angle", 0.0)),
                    color=str(kw.get("color", "#3B82F6")),
                    fill_opacity=float(kw.get("opacity", 0.16)),
                    stroke=kw.get("stroke"),
                    label=_unescape_text(kw.get("label")),
                    layer=str(kw.get("layer", "bg")),
                    name=pos[0],
                )
            elif cmd == "biomed":
                c = _need_cv()
                from .top_journal_primitives import add_biomed_motif

                if len(pos) < 2:
                    raise ValueError('biomed syntax: biomed <name> <pill|tablet|antibody|receptor|membrane|dna_helix|liposome|cell|mitochondria|bullseye> [target=...] [side=right] [size=2.6] [label="..."]')
                add_biomed_motif(
                    c._wb,
                    pos[1],
                    target=kw.get("target"),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    side=str(kw.get("side", "right")),
                    size_bl=float(kw.get("size", 2.6)),
                    width_bl=float(kw["w"]) if "w" in kw else None,
                    height_bl=float(kw["h"]) if "h" in kw else None,
                    angle_deg=float(kw["angle"]) if "angle" in kw else None,
                    color=kw.get("color"),
                    accent=kw.get("accent"),
                    label=_unescape_text(kw.get("label")),
                    layer=kw.get("layer"),
                    name=pos[0],
                )
            elif cmd == "cap":
                c = _need_cv()
                from .top_journal_primitives import attach_sphere_cap

                if len(pos) < 2:
                    raise ValueError('cap syntax: cap <mol> <atom_ref> [label=""] [shape=sphere|resin|capsule] [color=#2563EB]')
                attach_sphere_cap(
                    c._wb,
                    pos[0],
                    pos[1],
                    _unescape_text(kw.get("label")) or (pos[2] if len(pos) > 2 else ""),
                    shape=str(kw.get("shape", "sphere")),
                    color=str(kw.get("color", "#2563EB")),
                    bond_color=kw.get("bond_color"),
                    bond_style=str(kw.get("style", "")),
                    dir_hint=kw.get("dir", "auto"),
                    flip_c6=_parse_bool(kw.get("flip_c6", "false")),
                )
            elif cmd == "rscope":
                c = _need_cv()
                from .advanced_chem import enumerate_r_groups

                if not pos or "variants" not in kw:
                    raise ValueError('rscope syntax: rscope <tpl_mol> variants="R=H|label=3a|yield=91%; R=OMe|label=3b|yield=95%" [cols=3]')
                v_list: List[Dict[str, Any]] = []
                for row_s in kw["variants"].split(";"):
                    row_s = row_s.strip()
                    if not row_s:
                        continue
                    vd: Dict[str, Any] = {}
                    for seg in row_s.split("|"):
                        if "=" in seg:
                            vk, vv = seg.split("=", 1)
                            vd[vk.strip()] = _unescape_text(vv.strip()) or ""
                    if vd:
                        v_list.append(vd)
                enumerate_r_groups(
                    c._wb,
                    pos[0],
                    v_list,
                    cols=int(kw.get("cols", 3)),
                    highlight_color=kw.get("color"),
                    glow_color=kw.get("glow"),
                    group_title=_unescape_text(kw.get("title")),
                    remove_template=_parse_bool(kw.get("remove_template", "false")),
                )
            elif cmd == "varatt":
                c = _need_cv()
                from .advanced_chem import add_variable_attachment

                if not pos:
                    raise ValueError("varatt syntax: varatt <mol> [group=R] [ring=R1] [angle=0]")
                add_variable_attachment(
                    c._wb,
                    pos[0],
                    str(kw.get("group", pos[1] if len(pos) > 1 else "R")),
                    ring_id=str(kw.get("ring", "R1")),
                    angle_deg=float(kw.get("angle", 0.0)),
                    color=str(kw.get("color", "#000000")),
                    name=kw.get("name"),
                )
            elif cmd == "etacoord":
                c = _need_cv()
                from .advanced_chem import add_eta_coordination

                if len(pos) < 2:
                    raise ValueError("etacoord syntax: etacoord <mol> <metal> [ring=R1] [angle=90]")
                add_eta_coordination(
                    c._wb,
                    pos[0],
                    pos[1],
                    ring_id=str(kw.get("ring", "R1")),
                    angle_deg=float(kw.get("angle", 90.0)),
                    dashed=_parse_bool(kw.get("dashed", "false")),
                    add_ring_circle=_parse_bool(kw.get("circle", "true")),
                    name=kw.get("name"),
                )
            elif cmd == "enantiomer":
                c = _need_cv()
                from .advanced_chem import invert_enantiomer

                if not pos:
                    raise ValueError('enantiomer syntax: enantiomer <mol> [mode=invert|mirror] [as=ent_1] [label="ent-1"]')
                invert_enantiomer(
                    c._wb,
                    pos[0],
                    mode=str(kw.get("mode", "invert")),
                    clone_name=kw.get("as"),
                    label=_unescape_text(kw.get("label")),
                )
            elif cmd == "atomnums":
                c = _need_cv()
                from .advanced_chem import toggle_atom_numbers

                if not pos:
                    raise ValueError('atomnums syntax: atomnums <mol> [show=true|false] [prefix=""] [start=1]')
                toggle_atom_numbers(
                    c._wb,
                    pos[0],
                    show=_parse_bool(kw.get("show", "true")),
                    prefix=str(kw.get("prefix", "")),
                    start=int(kw.get("start", 1)),
                    carbons_only=_parse_bool(kw.get("carbons", "false")),
                )
            elif cmd == "group":
                c = _need_cv()
                from .advanced_chem import group_items

                if len(pos) < 2:
                    raise ValueError("group syntax: group <group_name> <item1,item2,...>")
                group_items(c._wb, _parse_csv(pos[1]), group_name=pos[0])
            elif cmd == "ungroup":
                c = _need_cv()
                from .advanced_chem import ungroup_items

                if not pos:
                    raise ValueError("ungroup syntax: ungroup <group_or_member>")
                ungroup_items(c._wb, pos[0])
            elif cmd == "zorder":
                c = _need_cv()
                from .advanced_chem import reorder_z

                if len(pos) < 2:
                    raise ValueError("zorder syntax: zorder <item1,item2> <front|back|forward|backward>")
                reorder_z(c._wb, _parse_csv(pos[0]), action=pos[1])
            elif cmd == "vault":
                c = _need_cv()
                from .container_bridge import place_vault_asset

                if len(pos) < 2:
                    raise ValueError('vault syntax: vault <name> "<asset_alias_or_id>" [target=...] [side=right] [w=3.4]')
                r_vp = place_vault_asset(
                    c._wb,
                    _unescape_text(pos[1]) or pos[1],
                    target=kw.get("target"),
                    side=str(kw.get("side", "right")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    width_bl=float(kw["w"]) if "w" in kw else (float(kw["width"]) if "width" in kw else None),
                    name=pos[0],
                )
                if not r_vp.get("ok"):
                    raise ValueError(str(r_vp.get("error") or "vault asset placement failed"))
            elif cmd == "snap":
                c = _need_cv()
                from .snap_align import snap_attach

                if len(pos) < 2:
                    raise ValueError('snap syntax: snap <src:anchor> <dst:anchor> [mode=move_to_anchor|connect_bond|dashed|connect_arrow] [gap=0] [label="..."]')
                snap_attach(
                    c._wb,
                    pos[0],
                    pos[1],
                    mode=str(kw.get("mode", "move_to_anchor")),
                    gap_bl=float(kw.get("gap", 0.0)),
                    bond_style=str(kw.get("style", "solid")),
                    color=str(kw.get("color", "#000000")),
                    label=_unescape_text(kw.get("label")),
                    name=kw.get("name"),
                )
            elif cmd == "align":
                c = _need_cv()
                from .snap_align import align_items

                if len(pos) < 2:
                    raise ValueError("align syntax: align <a,b,c> <left|right|center_x|top|bottom|center_y|ring_center_y|arrow_baseline|text_baseline>")
                align_items(c._wb, _parse_csv(pos[0]), mode=pos[1], reference=str(kw.get("ref", "first")))
            elif cmd == "distribute":
                c = _need_cv()
                from .snap_align import distribute_items

                if len(pos) < 2:
                    raise ValueError("distribute syntax: distribute <a,b,c> <horiz_gaps|vert_gaps|horiz_centers|vert_centers> [gap=...]")
                distribute_items(
                    c._wb,
                    _parse_csv(pos[0]),
                    mode=pos[1],
                    gap_bl=float(kw["gap"]) if "gap" in kw else None,
                )
            elif cmd == "grid":
                c = _need_cv()
                from .snap_align import align_grid

                if not pos:
                    raise ValueError("grid syntax: grid <a,b,c,d> [cols=3] [col_gap=1.8] [row_gap=1.6]")
                align_grid(
                    c._wb,
                    _parse_csv(pos[0]),
                    cols=int(kw.get("cols", 3)),
                    col_gap_bl=float(kw.get("col_gap", 1.8)),
                    row_gap_bl=float(kw.get("row_gap", 1.6)),
                    row_align=str(kw.get("row_align", "ring_center_y")),
                )
            elif cmd == "derive":
                c = _need_cv()
                from .reaction_workflow import derive_reaction_step

                if not pos:
                    raise ValueError('derive syntax: derive <src_mol> [as=p1] [replace="Br:Ph"] [above="..."] [below="..."] [color=...] [bold=true] [label="2a"] [yield="92%"]')
                repl_dict: Dict[str, str] = {}
                if "replace" in kw:
                    for seg in _parse_csv(kw["replace"]):
                        if ":" in seg:
                            rk, rv = seg.split(":", 1)
                            repl_dict[rk.strip()] = rv.strip()
                derive_reaction_step(
                    c._wb,
                    pos[0],
                    product_name=kw.get("as") or kw.get("name"),
                    above=_unescape_text(kw.get("above")),
                    below=_unescape_text(kw.get("below")),
                    arrow_kind=str(kw.get("kind", kw.get("style", "solid"))),
                    replace=repl_dict or None,
                    highlight_color=kw.get("color"),
                    bold_new=_parse_bool(kw.get("bold", "false")),
                    product_label=_unescape_text(kw.get("label")),
                    yield_note=_unescape_text(kw.get("yield")),
                )
            elif cmd == "cleanrxn":
                c = _need_cv()
                from .reaction_workflow import cleanup_reaction

                names_arg = _parse_csv(pos[0]) if pos else None
                cleanup_reaction(
                    c._wb,
                    item_names=names_arg,
                    gap_bl=float(kw.get("gap", 0.75)),
                    align_mode=str(kw.get("align", "ring_center_y")),
                )
            elif cmd == "alignsub":
                c = _need_cv()
                from .reaction_workflow import align_substructure

                if not pos:
                    raise ValueError("alignsub syntax: alignsub <m1,m2,...|m1:R1,m2:R1> [anchor=mcs|R1] [axis=y|x|both]")
                align_substructure(
                    c._wb,
                    _parse_csv(pos[0]),
                    anchor=str(kw.get("anchor", "mcs")),
                    axis=str(kw.get("axis", "y")),
                    reference=str(kw.get("ref", "first")),
                )
            elif cmd == "nickname":
                from .chem_polish import register_custom_nickname

                if len(pos) < 2:
                    raise ValueError('nickname syntax: nickname <abbr> "<star_or_plain_smiles>" [category=custom] [note="..."]')
                register_custom_nickname(
                    pos[0],
                    _unescape_text(pos[1]) or pos[1],
                    category=str(kw.get("category", "custom")),
                    note=_unescape_text(kw.get("note")) or "",
                )
            elif cmd == "depthfade":
                c = _need_cv()
                from .chem_polish import apply_depth_fade

                if not pos:
                    raise ValueError("depthfade syntax: depthfade <mol> [mode=auto|manual] [back=n_1,n_2] [ring=R1] [reset=false]")
                apply_depth_fade(
                    c._wb,
                    pos[0],
                    mode=str(kw.get("mode", "auto")),
                    back_atoms=_parse_csv(kw["back"]) if "back" in kw else None,
                    back_ring=kw.get("ring"),
                    fade_color=str(kw.get("color", "#94A3B8")),
                    reset=_parse_bool(kw.get("reset", "false")),
                )
            elif cmd == "stereogrp":
                c = _need_cv()
                from .chem_polish import set_stereo_group

                if len(pos) < 2:
                    raise ValueError("stereogrp syntax: stereogrp <mol> <abs|and|or|rac|clear> [group=1] [atoms=n_1]")
                set_stereo_group(
                    c._wb,
                    pos[0],
                    group_type=pos[1],
                    atoms=_parse_csv(kw["atoms"]) if "atoms" in kw else None,
                    group_id=int(kw.get("group", 1)),
                    color=str(kw.get("color", "#1D4ED8")),
                )
            elif cmd == "stoich":
                c = _need_cv()
                from .publishing import generate_reaction_stoich_table

                generate_reaction_stoich_table(
                    c._wb,
                    limiting_mmol=float(kw["mmol"]) if "mmol" in kw else None,
                    limiting_mass_mg=float(kw["mg"]) if "mg" in kw else None,
                    limiting_mol=kw.get("limiting"),
                    place_on_canvas=_parse_bool(kw.get("place", "true")),
                )
            elif cmd == "materials":
                c = _need_cv()
                from .materials_motifs import add_materials_motif

                if len(pos) < 2:
                    raise ValueError('materials syntax: materials <name> <battery_cell|electrode_slab|electrochem_cell|octahedron|tetrahedron|nanoparticle|layered_sheet|porous_cage|polymer_chain|block_copolymer|crosslink_network|micelle|custom_kind> [target=...] [side=right] [label="..."]')
                add_materials_motif(
                    c._wb,
                    pos[1],
                    target=kw.get("target"),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    side=str(kw.get("side", "right")),
                    size_bl=float(kw.get("size", 3.6)),
                    color=kw.get("color"),
                    accent=kw.get("accent"),
                    label=_unescape_text(kw.get("label")),
                    layer=kw.get("layer"),
                    name=pos[0],
                )
            elif cmd == "fuse":
                c = _need_cv()
                from .structure_fusion import fuse_ring

                if len(pos) < 2:
                    raise ValueError("fuse syntax: fuse <mol> <bond_ref> [ring=benzene|cyclohexane|pyridine|furan|...] [side=auto]")
                fuse_ring(
                    c._wb,
                    pos[0],
                    pos[1],
                    ring_kind=str(kw.get("ring", kw.get("kind", "benzene"))),
                    side=str(kw.get("side", "auto")),
                    color=kw.get("color"),
                )
            elif cmd == "spiro":
                c = _need_cv()
                from .structure_fusion import spiro_ring

                if len(pos) < 2:
                    raise ValueError("spiro syntax: spiro <mol> <atom_ref> [ring=cyclopentane|cyclohexane|oxetane]")
                spiro_ring(
                    c._wb,
                    pos[0],
                    pos[1],
                    ring_kind=str(kw.get("ring", kw.get("kind", "cyclopentane"))),
                    color=kw.get("color"),
                )
            elif cmd == "join":
                c = _need_cv()
                from .structure_fusion import join_molecules

                if len(pos) < 4:
                    raise ValueError("join syntax: join <mol_a> <atom_a> <mol_b> <atom_b> [leaving=false] [as=...]")
                join_molecules(
                    c._wb,
                    pos[0],
                    pos[1],
                    pos[2],
                    pos[3],
                    replace_leaving=_parse_bool(kw.get("leaving", "false")),
                    new_name=kw.get("as"),
                    color=kw.get("color"),
                )
            elif cmd == "batchreplace":
                c = _need_cv()
                from .structure_fusion import batch_replace_on_canvas

                if len(pos) < 2:
                    raise ValueError('batchreplace syntax: batchreplace "<old>" "<new>" [scope=all|molecules|conditions] [color=...]')
                batch_replace_on_canvas(
                    c._wb,
                    _unescape_text(pos[0]) or pos[0],
                    _unescape_text(pos[1]) or pos[1],
                    scope=str(kw.get("scope", "all")),
                    recolor=kw.get("color") or kw.get("recolor"),
                    bold=_parse_bool(kw.get("bold", "false")),
                )
            elif cmd == "masscut":
                c = _need_cv()
                from .mass_and_isotope import add_mass_fragmentation

                if len(pos) < 2:
                    raise ValueError("masscut syntax: masscut <mol> <bond_ref> [decimals=2] [color=#DC2626]")
                add_mass_fragmentation(
                    c._wb,
                    pos[0],
                    pos[1],
                    decimals=int(kw.get("decimals", 2)),
                    color=str(kw.get("color", "#DC2626")),
                    show_formula=_parse_bool(kw.get("formula", "true")),
                )
            elif cmd == "isotope":
                c = _need_cv()
                from .mass_and_isotope import set_isotope_label

                if len(pos) < 3:
                    raise ValueError("isotope syntax: isotope <mol> <atom_ref> <13C|D|15N|18O|clear> [color=#DC2626]")
                set_isotope_label(
                    c._wb,
                    pos[0],
                    pos[1],
                    pos[2],
                    color=kw.get("color"),
                )
            elif cmd == "chemarrow":
                c = _need_cv()
                from .synthesis_scheme import add_chem_arrow

                if len(pos) < 2:
                    raise ValueError('chemarrow syntax: chemarrow <src> <dst> [kind=eq_right|eq_left|resonance|retro|no_reaction] [above="..."] [below="..."]')
                add_chem_arrow(
                    c._wb,
                    pos[0],
                    pos[1],
                    kind=str(kw.get("kind", "solid")),
                    above=_unescape_text(kw.get("above")),
                    below=_unescape_text(kw.get("below")),
                    color=str(kw.get("color", "#000000")),
                    name=kw.get("name"),
                )
            elif cmd == "mechsym":
                c = _need_cv()
                from .synthesis_scheme import add_mech_symbol

                if not pos:
                    raise ValueError("mechsym syntax: mechsym <hv|heat|ts|e_minus|ox|red|cat|rt> [target=...] [side=top]")
                add_mech_symbol(
                    c._wb,
                    pos[0],
                    target=kw.get("target"),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    side=str(kw.get("side", "top")),
                    color=str(kw.get("color", "#0F172A")),
                    name=kw.get("name"),
                )
            elif cmd == "chairflip":
                c = _need_cv()
                from .stereo_projections import chair_flip

                if not pos:
                    raise ValueError("chairflip syntax: chairflip <mol> [as=m1_1c4] [eq=true]")
                chair_flip(
                    c._wb,
                    pos[0],
                    clone_name=kw.get("as"),
                    add_equilibrium=_parse_bool(kw.get("eq", "false")),
                    above=_unescape_text(kw.get("above")),
                )
            elif cmd == "newman":
                c = _need_cv()
                from .stereo_projections import add_newman_projection

                add_newman_projection(
                    c._wb,
                    front=_parse_csv(kw["front"]) if "front" in kw else ("Me", "H", "H"),
                    back=_parse_csv(kw["back"]) if "back" in kw else ("OH", "H", "H"),
                    conformation=str(kw.get("mode", "staggered")),
                    target=kw.get("target"),
                    side=str(kw.get("side", "right")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else (0.0, 0.0),
                    label=_unescape_text(kw.get("label")),
                    name=pos[0] if pos else kw.get("name"),
                )
            elif cmd == "fischer":
                c = _need_cv()
                from .stereo_projections import add_fischer_projection

                if not pos:
                    raise ValueError('fischer syntax: fischer <preset|D-glucose|L-alanine> [target=...] [name=...]')
                add_fischer_projection(
                    c._wb,
                    preset=pos[0],
                    target=kw.get("target"),
                    side=str(kw.get("side", "right")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else (0.0, 0.0),
                    label=_unescape_text(kw.get("label")),
                    name=kw.get("name"),
                )
            elif cmd == "haworth":
                c = _need_cv()
                from .stereo_projections import add_haworth_projection

                add_haworth_projection(
                    c._wb,
                    ring_size=int(pos[0]) if pos and pos[0].isdigit() else 6,
                    target=kw.get("target"),
                    side=str(kw.get("side", "right")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else (0.0, 0.0),
                    label=_unescape_text(kw.get("label")),
                    name=kw.get("name"),
                )
            elif cmd == "ztts":
                c = _need_cv()
                from .stereo_projections import add_zimmerman_traxler_ts

                add_zimmerman_traxler_ts(
                    c._wb,
                    metal=str(kw.get("metal", "Li")),
                    target=kw.get("target"),
                    side=str(kw.get("side", "right")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else (0.0, 0.0),
                    label=_unescape_text(kw.get("label")),
                    name=pos[0] if pos else kw.get("name"),
                )
            elif cmd == "proj3d":
                c = _need_cv()
                from .chem3d_bridge import generate_3d_projection

                if not pos:
                    raise ValueError('proj3d syntax: proj3d <smiles|name|mol> [view=auto|front|top|side] [name=...]')
                generate_3d_projection(
                    c._wb,
                    pos[0],
                    view=str(kw.get("view", "auto")),
                    depth_fade=_parse_bool(kw.get("fade", "true")),
                    target_anchor=kw.get("target"),
                    side=str(kw.get("side", "right")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    name=kw.get("name") or (pos[1] if len(pos) >= 2 else None),
                )
            elif cmd == "labware":
                c = _need_cv()
                from .labware_and_tlc import add_labware

                if len(pos) < 2:
                    raise ValueError('labware syntax: labware <name> <rbf|condenser|sep_funnel|column|buchner|schlenk|autoclave|syringe|glovebox|hotplate|rotavap> [target=...] [label="..."]')
                add_labware(
                    c._wb,
                    pos[1],
                    target=kw.get("target"),
                    side=str(kw.get("side", "right")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    size_bl=float(kw.get("size", 3.2)),
                    label=_unescape_text(kw.get("label")),
                    name=pos[0],
                )
            elif cmd == "flipfrag":
                c = _need_cv()
                from .conformation_and_mech import flip_fragment_around_bond

                if len(pos) < 2:
                    raise ValueError("flipfrag syntax: flipfrag <mol> <bond_ref> [side=smaller|larger]")
                flip_fragment_around_bond(c._wb, pos[0], pos[1], side=str(kw.get("side", "smaller")))
            elif cmd == "homolysis":
                c = _need_cv()
                from .conformation_and_mech import add_homolysis_arrows

                if len(pos) < 2:
                    raise ValueError("homolysis syntax: homolysis <mol> <bond_ref> [color=#DC2626]")
                add_homolysis_arrows(c._wb, pos[0], pos[1], color=str(kw.get("color", "#DC2626")), name=kw.get("name"))
            elif cmd == "measure":
                c = _need_cv()
                from .conformation_and_mech import measure_geometry

                if len(pos) < 2:
                    raise ValueError("measure syntax: measure <mol> <a1,a2[,a3]>")
                measure_geometry(c._wb, pos[0], _parse_csv(pos[1]), annotate=True, name=kw.get("name"))
            elif cmd == "catcycle":
                c = _need_cv()
                from .catalytic_and_pericyclic import build_catalytic_cycle

                nd_raw = kw.get("nodes") or (pos[1] if len(pos) >= 2 else (pos[0] if pos else ""))
                if not nd_raw:
                    raise ValueError('catcycle syntax: catcycle <name> nodes="Pd(0)|Ar-Pd-Br|Ar-Pd-R" [steps="OA|TM|RE"] [radius=4.2]')
                build_catalytic_cycle(
                    c._wb,
                    _parse_pipe(nd_raw),
                    steps=_parse_pipe(kw["steps"]) if "steps" in kw else None,
                    radius_bl=float(kw.get("radius", 4.2)),
                    clockwise=_parse_bool(kw.get("clockwise", "true")),
                    title=_unescape_text(kw.get("title")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else (0.0, 0.0),
                    name=pos[0] if (pos and "nodes" in kw) else kw.get("name"),
                )
            elif cmd == "pericyclic":
                c = _need_cv()
                from .catalytic_and_pericyclic import add_pericyclic_arrows

                if not pos:
                    raise ValueError("pericyclic syntax: pericyclic <mol> [ring=R1] [clockwise=true]")
                add_pericyclic_arrows(
                    c._wb,
                    pos[0],
                    ring_id=kw.get("ring"),
                    atoms=_parse_csv(kw["atoms"]) if "atoms" in kw else None,
                    clockwise=_parse_bool(kw.get("clockwise", "true")),
                    color=str(kw.get("color", "#1D4ED8")),
                    name=kw.get("name"),
                )
            elif cmd == "auditrxn":
                c = _need_cv()
                from .reaction_audit import audit_reaction_balance

                audit_reaction_balance(c._wb)
            elif cmd == "qatom":
                c = _need_cv()
                from .query_and_polymer import set_query_atom

                if len(pos) < 3:
                    raise ValueError("qatom syntax: qatom <mol> <atom_ref> <A|Q|X|M|Ar|Het|R1|EWG> [color=#7C3AED]")
                set_query_atom(c._wb, pos[0], pos[1], pos[2], color=str(kw.get("color", "#7C3AED")))
            elif cmd == "qbond":
                c = _need_cv()
                from .query_and_polymer import set_query_bond

                if len(pos) < 3:
                    raise ValueError("qbond syntax: qbond <mol> <bond_ref> <single_or_double|single_or_aromatic|any>")
                set_query_bond(c._wb, pos[0], pos[1], pos[2], color=str(kw.get("color", "#7C3AED")), name=kw.get("name"))
            elif cmd == "copolymer":
                c = _need_cv()
                from .query_and_polymer import add_copolymer_brackets

                if not pos:
                    raise ValueError("copolymer syntax: copolymer <mol> [style=block|random|alternating|graft|homopolymer] [repeat_a=m] [repeat_b=n]")
                add_copolymer_brackets(
                    c._wb,
                    pos[0],
                    style=str(kw.get("style", "block")),
                    repeat_a=str(kw.get("repeat_a", "m")),
                    repeat_b=str(kw.get("repeat_b", "n")),
                    second_mol=kw.get("second"),
                    head=kw.get("head"),
                    tail=kw.get("tail"),
                    name=kw.get("name"),
                )
            elif cmd == "cvcurve":
                c = _need_cv()
                from .electrochem_and_thermo import add_cv_curve

                add_cv_curve(
                    c._wb,
                    e_ox=float(kw.get("e_ox", 0.45)),
                    e_red=float(kw.get("e_red", 0.35)),
                    reversible=_parse_bool(kw.get("reversible", "true")),
                    title=_unescape_text(kw.get("title")),
                    target=kw.get("target"),
                    side=str(kw.get("side", "right")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    name=pos[0] if pos else kw.get("name"),
                )
            elif cmd == "gcdcurve":
                c = _need_cv()
                from .electrochem_and_thermo import add_gcd_curve

                add_gcd_curve(
                    c._wb,
                    charge_plateau=float(kw.get("charge", 3.80)),
                    discharge_plateau=float(kw.get("discharge", 3.60)),
                    capacity_max=float(kw.get("capacity", 180.0)),
                    title=_unescape_text(kw.get("title")),
                    target=kw.get("target"),
                    side=str(kw.get("side", "right")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    name=pos[0] if pos else kw.get("name"),
                )
            elif cmd == "thermocycle":
                c = _need_cv()
                from .electrochem_and_thermo import add_thermo_cycle

                add_thermo_cycle(
                    c._wb,
                    _unescape_text(kw.get("tl", "A")) or "A",
                    _unescape_text(kw.get("tr", "B")) or "B",
                    _unescape_text(kw.get("bl", "C")) or "C",
                    _unescape_text(kw.get("br", "D")) or "D",
                    top_label=_unescape_text(kw.get("top", "")) or "",
                    right_label=_unescape_text(kw.get("right", "")) or "",
                    bottom_label=_unescape_text(kw.get("bottom", "")) or "",
                    left_label=_unescape_text(kw.get("left", "")) or "",
                    diag_label=_unescape_text(kw.get("diag")),
                    title=_unescape_text(kw.get("title")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else (0.0, 0.0),
                    name=pos[0] if pos else kw.get("name"),
                )
            elif cmd == "cif":
                c = _need_cv()
                from .crystal_and_pdb import import_cif_structure

                if not pos:
                    raise ValueError("cif syntax: cif <path.cif> [style=ortep|ball_stick|wireframe] [view=auto]")
                import_cif_structure(
                    c._wb,
                    pos[0],
                    style=str(kw.get("style", "ortep")),
                    view=str(kw.get("view", "auto")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    name=kw.get("name"),
                )
            elif cmd == "pdb":
                c = _need_cv()
                from .crystal_and_pdb import import_pdb_ligand

                if not pos:
                    raise ValueError("pdb syntax: pdb <path.pdb> [resname=LIG] [style=ball_stick|wireframe]")
                import_pdb_ligand(
                    c._wb,
                    pos[0],
                    resname=kw.get("resname"),
                    style=str(kw.get("style", "ball_stick")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    name=kw.get("name"),
                )
            elif cmd == "hrmsplot":
                c = _need_cv()
                from .spectra_and_chrom import add_hrms_isotope_plot

                if not pos:
                    raise ValueError("hrmsplot syntax: hrmsplot <mol|smiles|formula> [adduct=M+H] [measured=312.1421]")
                add_hrms_isotope_plot(
                    c._wb,
                    pos[0],
                    adduct=str(kw.get("adduct", "M+H")),
                    measured_mz=float(kw["measured"]) if "measured" in kw else None,
                    title=_unescape_text(kw.get("title")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    name=kw.get("name"),
                )
            elif cmd == "hplc":
                c = _need_cv()
                from .spectra_and_chrom import add_chiral_hplc_trace

                add_chiral_hplc_trace(
                    c._wb,
                    rt_major=float(kw.get("rt1", 12.4)),
                    rt_minor=float(kw.get("rt2", 15.8)),
                    ee_pct=float(kw.get("ee", 94.0)),
                    racemic=_parse_bool(kw.get("racemic", "false")),
                    data_path=kw.get("data"),
                    title=_unescape_text(kw.get("title")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    name=pos[0] if pos else kw.get("name"),
                )
            elif cmd == "spectrum":
                c = _need_cv()
                from .spectra_and_chrom import add_spectrum_plot

                add_spectrum_plot(
                    c._wb,
                    kind=str(pos[0] if pos else kw.get("kind", "uv_vis")),
                    data_path=kw.get("data"),
                    title=_unescape_text(kw.get("title")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    name=pos[1] if len(pos) >= 2 else kw.get("name"),
                )
            elif cmd == "cycpep":
                c = _need_cv()
                from .medchem_bio import build_cyclic_or_helm_peptide

                if not pos:
                    raise ValueError("cycpep syntax: cycpep <sequence_or_HELM> [cyclic=true] [ss=3-6]")
                ss_pairs = []
                if "ss" in kw:
                    for seg in _parse_csv(kw["ss"]):
                        if "-" in seg:
                            a, b = seg.split("-", 1)
                            ss_pairs.append((int(a), int(b)))
                build_cyclic_or_helm_peptide(
                    c._wb,
                    pos[0],
                    cyclic=_parse_bool(kw.get("cyclic", "false")),
                    disulfides=ss_pairs or None,
                    title=_unescape_text(kw.get("title")),
                    at_bl=_parse_pair(kw["at"]) if "at" in kw else None,
                    name=kw.get("name"),
                )
            elif cmd == "ground":
                c = _need_cv()
                from .chem_grounding import ground_canvas_knowledge

                ground_canvas_knowledge(
                    c._wb,
                    include_stoich_mmol=float(kw["mmol"]) if "mmol" in kw else None,
                    adduct=str(kw.get("adduct", "M+H")),
                )
            elif cmd == "inspect":
                c = _need_cv()
                sight_p = kw.get("sight") or (pos[0] if pos else None)
                last_inspect = c.inspect(sight=sight_p, show_sites=_parse_bool(kw.get("sites", "false")))
            elif cmd == "export":
                c = _need_cv()
                if not pos:
                    raise ValueError("export syntax: export <out_base> [formats=json,cdx,cdxml,png,sight]")
                fmts = _parse_csv(kw["formats"]) if "formats" in kw else ("json", "cdx", "cdxml", "png", "sight")
                last_export = c.export(pos[0], formats=fmts, width_px=int(kw.get("width", 2400)))
                if last_export.get("doc"):
                    active_doc = Path(last_export["doc"]).resolve()
            else:
                raise ValueError(f"Unknown action {cmd!r}. Run `cs guide` or `cs help` to see all actions.")
            actions_run += 1
            # Throttle live IPC streaming on very large scripts (avoid flooding desktop with 40+ full-doc renders)
            total_lines_est = max(1, len(merged_lines))
            live_stride = max(1, total_lines_est // 12)
            if cmd in _ACTION_LIVE_LABELS and cv is not None and (actions_run % live_stride == 0 or idx >= total_lines_est):
                from .studio import push_live_step_if_running

                step_lbl = _ACTION_LIVE_LABELS[cmd]
                if cmd == "edit" and _parse_bool(kw.get("dim", "false")):
                    step_lbl = "正在将失败结构标灰"
                elif cmd == "layout" and kw.get("align") == "scaffold":
                    step_lbl = "正在对齐同族分子母核"
                elif cmd == "layout" and _parse_bool(kw.get("refit", "false")):
                    step_lbl = "正在重新贴合外框"
                push_live_step_if_running(
                    cv._wb,
                    step_lbl,
                    target_bbox_bl=_live_step_bbox_bl(cv, cmd, pos, prev_item_count),
                    doc_path=active_doc,
                )
        except Exception as exc:
            return {
                "ok": False,
                "line": idx,
                "action": ln,
                "error": f"{type(exc).__name__}: {exc}",
            }

    c_final = _need_cv()
    if last_export is None and active_doc is not None:
        c_final._wb.save_doc(active_doc, doc_id=c_final._wb.doc_id or active_doc.stem.replace(".csmith", ""))
    final_doc_str = str(active_doc) if active_doc else (last_export.get("doc") if last_export else None)
    if final_doc_str and Path(final_doc_str).is_file():
        from .desktop_ipc import register_live_doc

        register_live_doc(
            final_doc_str,
            source="AI 会话",
            open_review_count=len(c_final._wb.list_review_notes(status="open")),
        )
    info = last_inspect or c_final.inspect()
    return {
        "ok": True,
        "actions_run": actions_run,
        "canvas": c_final,
        "doc": final_doc_str,
        "export": last_export,
        "inspect": info,
        "conflict_count": info["conflict_count"],
        "conflicts": info["conflicts"],
    }


def get_catalog(section: Optional[str] = None) -> Dict[str, Any]:
    """Return finite choice-set metadata (presets, colors, widgets, icons, rigid_3d_templates)."""
    from .workbench.packs_3d import RIGID_3D_CANONICAL_NAMES
    from .workbench.diagrams import SCIENTIFIC_ICONS

    full: Dict[str, Any] = {
        "presets": {k: v["desc"] for k, v in PRESETS.items()},
        "colors": COLORS,
        "widgets": list(WIDGETS),
        "icons": sorted(SCIENTIFIC_ICONS),
        "rigid_3d_templates": sorted(RIGID_3D_CANONICAL_NAMES),
    }
    if section:
        key = str(section).strip().lower()
        if key in full:
            return {key: full[key]}
        raise ValueError(f"Unknown catalog section {section!r}. Choices: {', '.join(full.keys())}")
    return full


HELP_TOPICS: Dict[str, Dict[str, str]] = {
    "cycle": {
        "summary": "Circular catalytic cycle with plain black arcs (`<name>.arc0`) and optional tangent branches",
        "actions": """new paper
cycle cyc1 nodes="Cat|Int-1|Int-2" radius=4.5 title="Catalytic Cycle"
branch b_in cyc1.arc0 "Sub" dir=enter t=0.45
branch b_out cyc1.arc2 "Prod" dir=exit t=0.55""",
    },
    "couple": {
        "summary": "Optional back-to-back tangent `) (` coupling arc on an existing cycle arc or straight arrow",
        "actions": """new paper
cycle c1 nodes="A|B|C" radius=4.2
couple c_side c1.arc1 from="X" to="Y" t=0.5 radius=2.2 label="reagent" """,
    },
    "dual_cycle": {
        "summary": "Interlocking figure-8 (shared node) or side-by-side dual catalytic cycles (plain white-paper default)",
        "actions": """new paper
dual_cycle dc1 left_nodes="A1|A2" right_nodes="B1|B2" shared="Cat" radius=4.2 left_title="Cycle A" right_title="Cycle B" left_steps="step 1|step 2" right_steps="step 3|step 4" """,
    },
    "branch": {
        "summary": "Attach entering/exiting tangent branches to any arc (`<cycle>.arc0` or straight arrow)",
        "actions": """new paper
cycle c1 nodes="Cat|Int-1|Int-2" radius=4.5
mol sub c1ccccc1Br at=7.8,-2.5
mol prod c1ccccc1C#N at=-7.8,-2.5
branch b1 c1.arc0 sub dir=enter t=0.45 label="substrate"
branch b2 c1.arc2 prod dir=exit t=0.55 label="product" """,
    },
    "noe": {
        "summary": "Obstacle-aware NOESY/HMBC arcs, H-bonds, and freehand BL curves",
        "actions": """new paper
mol m1 C[C@H]1CCCC[C@@H]1O
link n1 m1:n_0 m1:n_4 kind=noe label="NOESY" color=accent
link c1 kind=curve waypoints="0,2.8;1.8,2.0;3.6,2.9" color=warn dashed=true""",
    },
    "mol": {
        "summary": "Molecule build (SMILES, 3-letter peptide sequences, 3D scaffolds, halos, dim, atom nudge & swing)",
        "actions": """new paper
mol sm CC(=O)Oc1ccccc1C(=O)O
mol pep Ala-Gly-Phe-Ser right_of=sm
mol cage bcp_111 right_of=pep
mol failed COc1ccccc1 below=sm dim=true
arrow rxn_no sm failed kind=no above="catalyst, solvent" below="ND" color=warn""",
    },
    "box": {
        "summary": "White-paper clean frame, broken_frame (centered title breaking top border), tint, panel, TS bracket, divider",
        "actions": """new slide
mol sm c1ccccc1O
mol pr COc1ccccc1 right_of=sm
arrow rxn1 sm pr above="MeI, K2CO3" below="acetone, 60 °C"
box grp1 sm,pr,rxn1 title="Methylation" style=broken_frame
mol ts_mol c1ccccc1 below=grp1 gap=1.6
box ts_br ts_mol style=ts
box div1 grp1,ts_br style=divider title="Proposed Model" """,
    },
    "table": {
        "summary": "Three-line reaction screening tables (`|` columns, `;` rows)",
        "actions": """new paper
table tbl1 rows="Entry|Ligand|Temp|Yield; 1|L1|25 °C|94%; 2|L2|60 °C|ND" highlight=0 zebra=true""",
    },
    "energy": {
        "summary": "DFT free-energy profiles (single path `states=` or multi-path `paths=`)",
        "actions": """new paper
energy pes1 paths="alpha=SM:0|TS-a:11.8|Prod:-8.4; beta=SM:0|TS-b:16.5|Prod:-5.1" title="Free Energy (kcal/mol)" """,
    },
    "axis": {
        "summary": "1D physicochemical scale / timeline axis (`value:label|...`)",
        "actions": """new paper
axis ax1 entries="0.8:PhSH|1.4:PhOH|2.1:MeOH" unit="V vs SCE" title="Oxidation Potential" """,
    },
    "snfg": {
        "summary": "SNFG glycan symbol chains and peptide bead sequences",
        "actions": """new paper
snfg gly1 "GlcNAc(b1-4)GlcNAc(b1-4)Man"
peptide pep1 "Ala-Gly-Cys-Ser" below=gly1 gap=1.2""",
    },
    "reuse": {
        "summary": "Import live editable items from another `.csmith.json` and refine in-place",
        "actions": """# 1. Start a slide and pull live molecules from an existing paper figure:
#    new slide
#    import paper_fig.csmith.json donor_4,prod_5b
#    arrow rxn donor_4 prod_5b above="Au(I) 5%"
#    export out/slide_fig
# 2. Inspect `_sight.png` & conflicts, then refine without rebuilding:
#    cs move prod_5b -0.5 0
#    cs layout card1 --refit
#    cs edit prod_5b --dim
#    cs export out/slide_fig""",
    },
    "review": {
        "summary": "Human pinpoint coaching notes on live truth (`note` / `resolve`, visible in `_sight.png` & `cs inspect`)",
        "actions": """new slide
mol sm c1ccccc1O
mol fail COc1ccccc1 right_of=sm
arrow rxn1 sm fail above="MeI, K2CO3" below="ND"
note "Dim failed products in gray and enlarge condition label to 17 pt" target=fail category=visual_hierarchy scope=local_lab_preference
edit fail dim=true
edit rxn1 size=17
resolve n1 reply="Dimmed failed product and set condition to 17 pt" """,
    },
    "surgical": {
        "summary": "In-place surgical edits without redrawing the core (`grow`, `expand`, `contract`, `protect`, `push`, `ts`, `reflow`, `ripple`, `cip`)",
        "actions": """new paper
mol m1 c1ccccc1
grow m1 1 Ph
expand m1 Ph
grow m1 para CF3 color=#1D4ED8
push m1:bond:b1 m1:2 electrons=2
reflow""",
    },
    "scope": {
        "summary": "One-shot substrate scope grid & auto-wrapping synthesis route (`cs gesture` JSON)",
        "actions": """# Pipe JSON into `cs gesture - --doc scope.csmith.json`:
# {"op":"scope_grid","core_smiles":"c1ccccc1","cols":3,"group_title":"Scope","entries":[{"label":"3a","yield":"91%","grow":[{"site":1,"group":"CF3"}]}]}
# {"op":"route_flow","max_width_bl":16,"style":"snake","steps":[{"smiles":"c1ccccc1O","label":"1"},{"smiles":"COc1ccccc1","above":"MeI, K2CO3","label":"2","yield":"95%"}]}""",
    },
    "book": {
        "summary": "Folder-as-Book style sync, cross-figure term replace, consistency audit, Vault & Office/Publication export",
        "actions": """# CLI commands (zero scripts needed):
# cs som [mol_name] --doc fig.csmith.json --out som.png
# cs book bind-style sample.cdx --dir ./figures
# cs book replace "t-BuOOH" "TBHP" --dir ./figures
# cs book audit --dir ./figures
# cs office pptx --doc fig.csmith.json -o slide.pptx
# cs office pub --doc fig.csmith.json -o fig_pub --formats tiff,pdf,eps
# cs office stoich --doc fig.csmith.json --scale-mmol 0.5
# cs vault list""",
    },
    "chemdraw": {
        "summary": "ChemDraw full-parity dual-use verbs (`chain`, `invert`, `flipez`, `crossings`, `orbital`, `aromcircle`, `biopolymer`, `stylesheet`, `renumber`, `maprxn`)",
        "actions": """new paper
chain 6 end=CO2H name=hexanoic
mol m1 c1ccccc1 at=8,0
aromcircle m1 ring=R1
orbital m1 1 kind=p
biopolymer "5'-AUCG-3'" mode=beads at=0,5 name=rna1
renumber start=1 create=true
stylesheet acs_jacs""",
    },
    "visuals": {
        "summary": "Top-journal visuals, biomed motifs, semantic highlight/cut, 3D sphere cap, R-group scope, eta-coord & z-order",
        "actions": """new paper
mol drug aspirin
substyle drug CO2H color=#1D4ED8 bold=true glow=#DBEAFE
shape cav1 pocket target=drug side=left color=#0D9488 label="Pocket"
biomed cap1 pill target=drug side=right label="Oral"
cap drug 1 label="Pd" shape=sphere color=#2563EB
atomnums drug show=true
enantiomer drug mode=mirror as=drug_ent
zorder cav1 back""",
    },
    "workflow": {
        "summary": "Reaction step derivation, one-click row cleanup, MCS/substructure align, 3D depth fade, stereo groups & stoichiometry",
        "actions": """new paper
mol sm Brc1ccccc1
derive sm as=prod replace="Br:Ph" above="Pd(PPh3)4 (5 mol%), K2CO3 (2.0 eq)" below="THF (0.1 M), 80 °C" color=#1D4ED8 bold=true label="2a" yield="94%"
cleanrxn
alignsub sm,prod anchor=mcs axis=y
depthfade prod mode=auto
stereogrp prod rac
stoich mmol=0.5 place=true""",
    },
}


def get_help_topic(topic: Optional[str] = None) -> str:
    """Return a concise, zero-context runnable action card (no Python scripts, no source reading)."""
    if not topic:
        lines = ["ChemSmith Action Cards (`cs help <topic>` — pipe straight into `cs do`):"]
        for k, v in HELP_TOPICS.items():
            lines.append(f"  {k:<11} {v['summary']}")
        return "\n".join(lines)
    key = str(topic).strip().lower()
    if key not in HELP_TOPICS:
        raise ValueError(f"Unknown help topic {topic!r}. Available: {', '.join(HELP_TOPICS.keys())}")
    item = HELP_TOPICS[key]
    return f"# {key}: {item['summary']}\n# Run directly with `cs do -` (stdin) or save to a .csa file and run `cs do file.csa`:\n\n{item['actions'].strip()}"


def get_guide_text(*, include_local_prefs: bool = False, home: Optional[Union[str, Path]] = None) -> str:
    """Compact <=38-line self-onboarding guide for any zero-context agent (zero Python boilerplate)."""
    base_lines = [
        "ChemSmith Live Software Guide (Single Truth: .csmith.json | Single Unit: BL | Zero .py Scripts)",
        "",
        "1. Live workflow: before drawing, tell the user and open `cs studio --bg` so they watch your AI cursor draw live; pipe actions into `cs do`, then refine in-place.",
        "   cs studio --bg [doc]       # open (or reuse) standalone desktop live canvas with AI ghost cursor & red-pen coaching",
        "   cs do -                    # run multi-line action stream (auto-streams every step to the live canvas)",
        "   cs move prod 0.5 0         # nudge item (or `mol:C2,C3` atoms) in BL & refresh `_sight.png`",
        "   cs layout card1 --refit    # refit container / `--pack x --gap 0.7` / `--align scaffold`",
        "   cs edit prod --dim         # dim failed mol / `--color accent` / `--size 17` / `--rotate 15` / `--flip`",
        "   cs import a.csmith.json|fig.cdxml d4 # import live molecules from .csmith.json/.cdxml/.cdx, scaled to BL",
        "   cs inspect [--sites]       # refresh `_sight.png` (BL grid + conflicts + human red-pen notes) & print JSON",
        "   cs review | cs inbox | cs assistant | cs som [mol] | cs gesture - | cs book/vault/office | cs analyze <smiles>",
        "   cs export out/fig          # project .csmith.json -> .cdx, .cdxml, .png, .svg, .pptx, .docx, _sight.png",
        "",
        "2. Action Stream Verbs (all distances in BL; white-paper chemist style & local prefs active by default):",
        "   new <paper|thesis|slide|acs|nature> [title=...]     |  open <doc.csmith.json>",
        "   mol <name> <SMILES|peptide|template> [halo=...] [dim=true] [right_of=... align=top]",
        "   grow|expand|contract|protect|cip|push|ts|reflow|ripple # in-place surgical edits & physics reflow (zero redraw)",
        "   atom|bond|attach|replace|pose|adjust|mark <mol> ... # fine in-truth molecular edits & atom nudges",
        "   text <name> \"...\" [role=title|body|caption|note]    |  image <name> <path> [width=6]",
        "   box <name> <a,b> [style=frame|broken_frame|tint|panel|banner|ts|divider] [title=\"...\"]",
        "   arrow <name> <src> <dst> [kind=rxn|eq|retro|no|skip|hv|arc|fork|converge|radial] [above=\"...\"] [below=\"...\"]",
        "   cycle <name> nodes=\"A|B|C\" [steps=\"s1|s2|s3\"] [radius=4.5] [title=\"...\"]       # plain circle; auto-names <name>.arc0",
        "   branch <name> <arc> <tgt> [dir=enter|exit] [t=0.5]  |  couple <name> <arc> from=\"X\" to=\"Y\"  |  dual_cycle ...",
        "   link <name> <mol:n_0> <mol:n_4> [kind=noe|hbond|coord|curly|curve] [waypoints=\"x,y;...\"] [label=\"NOESY\"]",
        "   table|energy|axis|snfg|peptide|icon|sphere <name> ...                          |  note|resolve|import|move|layout|edit|inspect|export",
        "",
        "3. Minimal Complete Example (pipe straight into `cs do -`):",
        "   new paper",
        "   mol sm c1ccccc1O",
        "   mol prod COc1ccccc1 right_of=sm",
        "   arrow rxn1 sm prod above=\"MeI, K2CO3\" below=\"acetone, 60 °C, 94%\"",
        "   export out/reaction",
        "",
        "Topic action cards (never read source code): `cs help workflow | visuals | chemdraw | surgical | scope | book | cycle | couple | dual_cycle | branch | noe | mol | box | table | energy | axis | snfg | reuse | review`",
        "Finite choices: `cs catalog` (presets, colors, widgets, icons, rigid_3d_templates).",
    ]
    if include_local_prefs:
        from .workbench.prefs import format_preference_brief

        brief = format_preference_brief(home=home, compact=True, max_items=6)
        if brief:
            base_lines.append("")
            base_lines.append("4. Local Human Coaching & Learned Preferences (auto-loaded from ~/.chemsmith/packs/learned/preferences.json; run `cs prefs brief` for full list):")
            base_lines.extend(brief.splitlines())
    return "\n".join(base_lines)
