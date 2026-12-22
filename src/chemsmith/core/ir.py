"""Unified chemical intermediate representation (ChemIR) and semantic DisplayIntent."""

from __future__ import annotations

from dataclasses import dataclass, field
import difflib
import json
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple
import re

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors


ELECTRON_MASS = 0.00054858
PROTON_MASS = 1.00727647
NA_ION_MASS = 22.989218
MAX_ATOMIC_NUM_COMMON = 118

_ELEMENT_Z: Dict[str, int] = {}


def _element_z(symbol: str) -> int:
    if not _ELEMENT_Z:
        pt = Chem.GetPeriodicTable()
        for z in range(1, 119):
            _ELEMENT_Z[pt.GetElementSymbol(z)] = z
    sym = symbol.strip()
    if sym in _ELEMENT_Z:
        return _ELEMENT_Z[sym]
    return 0


@dataclass
class AtomIR:
    """Single atom or generic/superatom placeholder in ChemIR."""

    id: str
    element: str
    charge: int = 0
    radical: int = 0
    isotope: Optional[int] = None
    explicit_h: Optional[int] = None
    label: Optional[str] = None
    role: Optional[str] = None
    x: Optional[float] = None
    y: Optional[float] = None

    def __post_init__(self) -> None:
        if self.x is not None:
            if isinstance(self.x, bool):
                raise ValueError("AtomIR.x must be a float or None.")
            self.x = float(self.x)
        if self.y is not None:
            if isinstance(self.y, bool):
                raise ValueError("AtomIR.y must be a float or None.")
            self.y = float(self.y)

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "AtomIR":
        return cls(
            id=str(data["id"]),
            element=str(data["element"]),
            charge=int(data.get("charge", 0) or 0),
            radical=int(data.get("radical", 0) or 0),
            isotope=int(data["isotope"]) if data.get("isotope") is not None else None,
            explicit_h=int(data["explicit_h"]) if data.get("explicit_h") is not None else None,
            label=data.get("label"),
            role=data.get("role"),
            x=float(data["x"]) if data.get("x") is not None else None,
            y=float(data["y"]) if data.get("y") is not None else None,
        )

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "element": self.element,
            "charge": self.charge,
            "radical": self.radical,
            "isotope": self.isotope,
            "explicit_h": self.explicit_h,
            "label": self.label,
            "role": self.role,
            "x": self.x,
            "y": self.y,
        }


_ALLOWED_BOND_DISPLAYS = frozenset({"wavy", "wedge", "hash", "plain", "bold"})


@dataclass
class BondIR:
    """Chemical or coordinative bond in ChemIR."""

    id: str
    a: str
    b: str
    kind: str = "covalent"  # covalent | dative | partial | hbond | ionic
    order: float = 1.0
    double_position: Optional[str] = None  # Center | Left | Right
    display: Optional[str] = None  # None | wavy | wedge | hash | plain | bold

    def __post_init__(self) -> None:
        if self.display is not None:
            norm = str(self.display).strip().lower()
            if not norm:
                self.display = None
            else:
                if norm not in _ALLOWED_BOND_DISPLAYS:
                    raise ValueError(
                        f"Invalid BondIR.display {self.display!r}; expected one of {sorted(_ALLOWED_BOND_DISPLAYS)} or None."
                    )
                self.display = norm


@dataclass
class StereoIR:
    """Stereochemical descriptor supporting 3D/CIP/axial/planar/coordination stereo."""

    kind: str  # tetrahedral | double_bond | axial | planar | coordination
    atoms: List[str]
    value: str  # R|S|E|Z|aR|aS|pR|pS|OC-6|SP-4|unspecified
    source: str = "explicit"
    params: Dict[str, Any] = field(default_factory=dict)  # e.g. {"parity": "CW"|"CCW", "nbr_order": [...]}


@dataclass
class GroupBoxIR:
    """Bracket, repeat unit, counterion, or TS enclosure."""

    kind: str
    atom_ids: List[str]
    charge: Optional[int] = None
    repeat_label: Optional[str] = None


@dataclass
class MotifTagIR:
    """Semantic motif hint identifying a scaffold subgraph without replacing atomic truth."""

    plugin: str
    atom_map: Dict[str, str]
    params: Dict[str, Any] = field(default_factory=dict)


@dataclass
class ChemIR:
    """Single source of truth for bidirectional read/write chemistry workflows."""

    atoms: List[AtomIR] = field(default_factory=list)
    bonds: List[BondIR] = field(default_factory=list)
    stereo: List[StereoIR] = field(default_factory=list)
    groups: List[GroupBoxIR] = field(default_factory=list)
    motifs: List[MotifTagIR] = field(default_factory=list)
    identity: Dict[str, Any] = field(default_factory=dict)
    issues: List[Dict[str, Any]] = field(default_factory=list)
    provenance: Dict[str, Any] = field(default_factory=dict)

    def atom_by_id(self, aid: str) -> AtomIR:
        for a in self.atoms:
            if a.id == aid:
                return a
        raise KeyError(f"Unknown AtomIR id: {aid}")

    def neighbor_ids(self, aid: str) -> List[str]:
        out: List[str] = []
        for b in self.bonds:
            if b.a == aid:
                out.append(b.b)
            elif b.b == aid:
                out.append(b.a)
        return out

    def has_non_closed_shell_features(self) -> bool:
        pt = Chem.GetPeriodicTable()
        non_metals = {
            "H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "As", "Se", "Br", "Te", "I",
        }
        for a in self.atoms:
            if a.element in ("R", "X", "*", "M") or a.label and a.element == "*":
                return True
            if a.radical > 0:
                return True
            if _element_z(a.element) > 0 and a.element not in non_metals:
                return True
        for b in self.bonds:
            if b.kind in ("dative", "partial", "hbond", "ionic"):
                return True
        for s in self.stereo:
            if s.kind in ("axial", "planar", "coordination"):
                return True
        for g in self.groups:
            if g.kind in ("repeat", "ts"):
                return True
        return False


def ir_from_dict(data: Dict[str, Any]) -> ChemIR:
    """Deserialize a ChemIR dictionary while preserving AtomIR 2D coordinate hints (x, y)."""
    return ChemIR(
        atoms=[a if isinstance(a, AtomIR) else AtomIR.from_dict(a) for a in data.get("atoms", [])],
        bonds=[b if isinstance(b, BondIR) else BondIR(**b) for b in data.get("bonds", [])],
        stereo=[s if isinstance(s, StereoIR) else StereoIR(**s) for s in data.get("stereo", [])],
        groups=[g if isinstance(g, GroupBoxIR) else GroupBoxIR(**g) for g in data.get("groups", [])],
        motifs=[m if isinstance(m, MotifTagIR) else MotifTagIR(**m) for m in data.get("motifs", [])],
        identity=dict(data.get("identity", {})),
        issues=list(data.get("issues", [])),
        provenance=dict(data.get("provenance", {})),
    )


SCENE_CATALOG: Tuple[Dict[str, str], ...] = (
    {"kind": "single", "description": "Single molecule with optional title/subtitle, card, highlights, and annotations"},
    {"kind": "reaction", "description": "Sequential reaction scheme with reagent/condition arrows, plus signs, top continuum, and tables"},
    {"kind": "divergent", "description": "One stem bifurcating into multiple reaction branches (fork or bracket)"},
    {"kind": "scope_grid", "description": "Multi-column substrate scope card grid with uniform row/column cell sizing and yield headers"},
    {"kind": "three_line_scope", "description": "Publication-grade 3-line substrate scope table"},
    {"kind": "condition_optimization", "description": "Reaction condition screening table with highlighted optimal row"},
    {"kind": "catalytic_cycle", "description": "Circular catalytic cycle with curved electron/turnover arcs and tangential I/O arrows"},
    {"kind": "panel_grid", "description": "Multi-panel divided frame layout with section banner title"},
    {"kind": "row", "description": "Composable horizontal row of nested child scenes"},
    {"kind": "col", "description": "Composable vertical column of nested child scenes"},
    {"kind": "grid", "description": "Composable N-column grid with uniform or row_col cell sizing"},
    {"kind": "composite", "description": "Nested grid/row/col composite blocks with optional inter-block arrows and top banner"},
    {"kind": "text_card", "description": "Rich-text methodology/rationale card with capsule header"},
    {"kind": "substituent_legend", "description": "Standalone rounded substituent sphere legend box ([sShaded sphere] === [motif + wavy cut])"},
    {"kind": "generic_haworth", "description": "Truncated generic 5/6-ring Haworth glycosyl donor, product, or oxocarbenium primitive"},
    {"kind": "canvas", "description": "Freeform BL-coordinate canvas placing blocks at (x_bl, y_bl) with custom arrows and annotations"},
)

SCENE_KINDS: Tuple[str, ...] = tuple(d["kind"] for d in SCENE_CATALOG)

ZERO_MOLECULE_SCENE_KINDS: Tuple[str, ...] = (
    "text_card",
    "substituent_legend",
    "generic_haworth",
    "canvas",
)

SCENE_TOPLEVEL_OVERRIDE_KEYS: Tuple[str, ...] = (
    "panel_label_style",
    "boxed_nodes",
    "cycle_box_nodes",
    "show_center_title",
    "suppress_decorations",
)


def _load_builtin_style_pack_names() -> Tuple[str, ...]:
    """Read built-in style pack names dynamically from assets/standard/styles.json."""
    styles_path = Path(__file__).resolve().parent.parent / "assets" / "standard" / "styles.json"
    if styles_path.is_file():
        try:
            data = json.loads(styles_path.read_text(encoding="utf-8"))
            if isinstance(data, dict) and data:
                return tuple(str(k) for k in data.keys())
        except Exception:
            pass
    return ("standard_acs", "rsc", "angew", "thesis_clean", "presentation", "thesis_minimal")


CANONICAL_STYLE_PACKS: Tuple[str, ...] = _load_builtin_style_pack_names()

_PUBLIC_STYLE_PACK_ALIASES: Tuple[str, ...] = (
    "acs_1996",
    "angewandte_compact",
    "ppt_16_9",
)

STYLE_PACK_ENUM: Tuple[str, ...] = tuple(
    dict.fromkeys((*CANONICAL_STYLE_PACKS, *_PUBLIC_STYLE_PACK_ALIASES))
)

_STYLE_PACK_ALIASES: Dict[str, str] = {
    "auto": "standard_acs",
    "custom": "standard_acs",
    "acs_1996": "standard_acs",
    "angewandte_compact": "angew",
    "thesis_clean": "thesis_clean",
    "academic_thesis": "thesis_clean",
    "manuscript_clean": "thesis_clean",
    "thesis_minimal": "thesis_minimal",
    "minimal_thesis": "thesis_minimal",
    "journal_minimal": "thesis_minimal",
    "presentation": "presentation",
}

_ALLOWED_PANEL_LABEL_STYLES = frozenset({"default", "letter_paren", "minimal"})
_ALLOWED_ALKYNE_DIRS = frozenset({"auto", "up", "down"})
_ALLOWED_SCAFFOLD_MODES = frozenset({"auto", "default", "all", "true", "none", "off", "false", "coordgen_only"})
_ALLOWED_SPHERE_STYLES = frozenset({"sshaded", "oval", "orbital", "s", "sfilled", "shaded_orbital"})
_ALLOWED_LEGEND_KINDS = frozenset({"text_def", "sphere_def"})
_ALLOWED_CANVAS_ANCHORS = frozenset({"center", "top_left", "top-left", "topleft"})
_ALLOWED_BRACKET_STYLES = frozenset({"square", "round"})
_ALLOWED_TRANSFORMS = frozenset({
    "auto",
    "none",
    "rotate_180_h",
    "rotate_180_v",
    "mirror_h",
    "mirror_v",
    "rotate_30",
    "rotate_60",
    "rotate_90",
    "rotate_120",
    "rotate_150",
    "rotate_180",
    "rotate_210",
    "rotate_240",
    "rotate_270",
    "rotate_300",
    "rotate_330",
})
_ALLOWED_FACE_TOWARD_DIRS = frozenset({"auto", "right", "left", "up", "down", "arrow"})
_ALLOWED_FOLD_HINTS = frozenset({"auto", "none", "pseudo_ring_6", "alkyne_up", "alkyne_down", "extended"})
_ALLOWED_ALIGN_MODES = frozenset({
    "left",
    "right",
    "center_x",
    "lr_centers",
    "h_center",
    "horizontal_center",
    "top",
    "bottom",
    "center_y",
    "tb_centers",
    "v_center",
    "vertical_center",
    "ring_center_y",
    "ring_center_x",
    "core_y",
    "core_x",
    "arrow_y",
    "title_baseline",
    "baseline",
})
_ALLOWED_DISTRIBUTE_AXES = frozenset({"horizontal", "vertical", "x", "y", "h", "v", "horiz", "vert"})
_ALLOWED_ARROW_STYLES = frozenset({
    "auto",
    "solid",
    "forward",
    "equilibrium",
    "unequal_equilibrium",
    "equilibrium_right",
    "equilibrium_left",
    "resonance",
    "double_headed",
    "retrosynthesis",
    "retrosynthetic",
    "retro",
    "hollow",
    "continuum",
    "failed",
    "no_go",
    "no_go_cross",
    "dashed",
})
_ALIGN_RULE_ALLOWED_KEYS = frozenset({"targets", "blocks", "mode", "anchor_id", "anchor"})
_DISTRIBUTE_RULE_ALLOWED_KEYS = frozenset({"targets", "blocks", "axis", "gap_pt", "gap_bl"})

_BRACKET_ALLOWED_KEYS = frozenset({
    "enabled",
    "style",
    "bracket_style",
    "charge",
    "superscript",
    "subscript",
    "color",
    "pad_x",
    "pad_y",
    "pad_pt",
    "lip_size",
    "line_width",
})

_STYLE_OVERRIDE_ALLOWED_KEYS = frozenset({
    "bond_length",
    "label_size",
    "caption_size",
    "line_width",
    "bold_width",
    "label_font_name",
    "caption_font_name",
    "tight_canvas",
    "colors",
    "minimal_thesis",
    "panel_label_style",
    "cycle_box_nodes",
    "cycle_show_center_title",
    "suppress_decorations",
    "explicit_heteroatom_me",
    "explicit_methyl",
    "terminal_carbons",
    "label_bond_compensation",
})

_ALLOWED_TERMINAL_CARBONS = frozenset({"skeletal", "hetero_me", "all_me", "alkene_ch2", "all"})
_ALLOWED_INTENT_BOND_STYLES = frozenset({"wavy", "wedge", "hash", "bold", "dashed", "dash", "solid", "plain"})

_INTENT_ALLOWED_KEYS = frozenset({
    "style_pack",
    "style_overrides",
    "style_role",
    "color",
    "abbreviate",
    "abbreviate_exclude",
    "balls",
    "substituent_spheres",
    "markush_protect",
    "bracketed",
    "bracket",
    "bracket_charge",
    "bracket_style",
    "orientations",
    "oxocarbenium_conformer",
    "conformer",
    "scaffolds",
    "alkyne_dir",
    "transform",
    "fold_hint",
    "explicit_heteroatom_me",
    "explicit_methyl",
    "terminal_carbons",
    "label_bond_compensation",
    "bond_styles",
    "wavy_anomeric",
    "layout_policy",
    "highlights",
    "highlight_atoms",
    "highlight_rings",
    "hero_bond",
    "flip_label",
    "annotations",
    "face_toward",
    "align_core",
    "inherit_pose",
    "scene",
})

INTENT_KEYS: Tuple[str, ...] = tuple(sorted(_INTENT_ALLOWED_KEYS))

_ALLOWED_OXOCARBENIUM_CONFORMERS = frozenset({
    "auto",
    "chair",
    "4c1",
    "1c4",
    "chair_4c1",
    "chair_1c4",
    "4h3",
    "3h4",
    "4h3_generic",
    "3h4_generic",
    "4h3_sideon",
    "3h4_sideon",
    "b25",
    "b2,5",
    "4e",
    "3e",
    "e3",
    "e4",
    "envelope_330",
    "bicyclic_330",
})

_ALLOWED_CONFORMERS = _ALLOWED_OXOCARBENIUM_CONFORMERS | frozenset({
    "none",
    "2c5",
    "5c2",
    "4h5",
    "5h4",
    "3t2",
    "2t3",
    "2,5b",
    "25b",
    "1s3",
    "3s1",
    "os2",
    "2so",
    "haworth",
    "envelope",
    "flat_hexagon",
    "flat",
    "hexagon",
    "diacetonide_flat",
    "twist_boat_flat",
    "diacetonide_gal_flat",
    "boat",
    "half_chair",
    "flat",
    "flat_pentagon",
    "norbornane",
    "bicyclo_222",
})

_GENERIC_HAWORTH_ALLOWED_KEYS = frozenset({
    "variant",
    "pg_label",
    "anomeric_group",
    "anomeric_bond",
    "counterion",
    "circled_charge",
    "color",
    "title",
    "subtitle",
})

_GENERIC_HAWORTH_VARIANTS = frozenset({"donor", "product", "glycoside", "oxocarbenium", "oxo"})
_GENERIC_HAWORTH_BONDS = frozenset({"", "wavy", "alpha", "beta", "plain", "wedge", "hash"})

_SUBSTITUENT_SPHERE_ALLOWED_KEYS = frozenset({
    "label",
    "match_label",
    "custom_label",
    "atom",
    "atom_id",
    "attach_atom",
    "attach_atom_id",
    "site",
    "position",
    "target",
    "role",
    "node_idx",
    "node_index",
    "fill",
    "color",
    "radius_bl",
    "text_color",
    "label_size",
    "bond_color",
    "bond_style",
    "bond_length_bl",
    "orbital_type",
    "sphere_style",
    "style",
    "stroke",
    "mol",
})

_ABBREVIATE_ALLOWED_KEYS = frozenset({
    "auto_fold",
    "expand",
    "force_abbreviate",
    "collapse_symmetric_anhydrides",
})

_ARROW_ALLOWED_KEYS = frozenset({
    "reagent",
    "condition",
    "style",
    "arrow_style",
    "arrow_type",
    "color",
    "length_bl",
    "line_width",
    "type",
    "dashed",
    "shaft_spacing",
    "equilibrium_gap_pt",
    "equilibrium_ratio",
    "ratio",
    "bias",
    "failed",
    "cross",
    "convergent_branch",
})

_CONNECTOR_ALLOWED_KEYS = _ARROW_ALLOWED_KEYS | frozenset({"kind"})

_CANVAS_ARROW_ALLOWED_KEYS = _ARROW_ALLOWED_KEYS | frozenset({
    "from",
    "to",
    "from_block",
    "to_block",
    "from_bl",
    "to_bl",
    "p1_bl",
    "p2_bl",
    "x0_bl",
    "y0_bl",
    "x1_bl",
    "y1_bl",
    "label",
    "label_size",
    "double_headed",
    "curvature",
    "head_type",
    "tail_type",
    "head_size",
})

_OPT_TABLE_ALLOWED_KEYS = frozenset({
    "title",
    "headers",
    "columns",
    "entries",
    "rows",
    "columns_split",
    "footnote",
    "border_color",
    "title_color",
    "header_bg_color",
    "highlight_color",
    "best_color",
    "highlight_rows",
    "change_header_color",
    "cell_size",
    "header_size",
    "title_size",
    "table_style",
    "highlight_yield_rows",
    "yield_col",
    "best_yield_color",
    "col_align",
    "column_aligns",
    "show_title",
    "table_width_pt",
})

_MARKUSH_PROTECT_ALLOWED_KEYS = frozenset({
    "label",
    "side",
    "bond",
    "length_bl",
    "color",
    "dy_bl",
    "mol",
    "keep_positions",
})

_PANEL_HEADER_ALLOWED_KEYS = frozenset({
    "tag",
    "label",
    "title",
    "text",
    "color",
    "size",
})

_SCENE_ALLOWED_KEYS = frozenset({
    "kind", "titles", "subtitles", "yield_notes", "yield_note", "product_note", "citation",
    "align_columns", "align_row_arrows", "panel_header",
    "align_rules", "align_groups", "distribute_rules", "distribute_groups",
    "per_row", "gap_bl", "col_gap_bl", "row_gap_bl", "align",
    "align_common_core", "reference_mol", "equal_width", "equal_height",
    "per_molecule_intents", "card", "slide_header", "slide_frame",
    "arrows", "connectors", "items", "top_continuum", "optimization_table",
    "stem", "stem_mols", "branches", "branch_gap_bl", "branch_style", "arrow_span_bl",
    "blocks", "children", "layout", "direction", "cols", "rows", "equal_size", "block_arrows", "top_banner",
    "banner_title", "banner_color", "frame_color",
    "groups", "rule_color", "min_width_bl", "footnote", "footnote_align",
    "cycle_nodes", "cycle_mols", "angles_deg", "radius_bl", "steps", "clockwise",
    "tangential_io", "center_label", "center_title", "center_subtitle", "center_color", "center_size", "side_branches",
    "title", "subtitle", "title_color", "size", "sections", "lines", "bullets",
    "line_spacing", "bg_color", "border_style", "border_color", "color",
    "tight_canvas", "canvas_pad_pt", "max_width_pt", "allow_halos",
    "wrap_after", "continuation_arrow", "failed", "cross",
    "scope_style", "top_reaction", "header_reaction", "show_divider", "divider_label",
    "legend", "legend_box", "substituent_legend", "unsuccessful_items", "unsuccessful",
    "unsuccessful_titles", "unsuccessful_subtitles", "show_bottom_rule",
    "cycle_style", "col_spans",
    "convergent_branch", "convergent_branches",
    "center_last_row", "max_box_width_bl", "rx_bl", "ry_bl", "elliptical",
    "panel_label", "label", "style_role",
    "panel_label_style", "boxed_nodes", "cycle_box_nodes", "show_center_title", "suppress_decorations",
    "inherit_pose",
    "commentary", "annotations",
}) | _OPT_TABLE_ALLOWED_KEYS

_SLIDE_FRAME_ALLOWED_KEYS = frozenset({
    "preset", "title", "color", "title_color", "title_size", "shadow", "shadow_size",
    "width_pt", "height_pt", "border", "border_color", "line_width", "pad_pt", "padding_bl",
    "header_divider", "header_divider_y_pt",
})

_CYCLE_NODE_ALLOWED_KEYS = frozenset({
    "mol", "text", "label", "title", "subtitle",
    "size", "face", "color", "subtitle_color",
    "box", "box_color", "bg_color", "max_box_width_bl",
    "style_role", "balls", "substituent_spheres", "markush_protect", "oxocarbenium_conformer", "conformer",
    "bracketed", "bracket", "bracket_charge", "bracket_style",
    "style_overrides", "scaffolds", "alkyne_dir",
    "transform", "fold_hint", "explicit_heteroatom_me", "explicit_methyl", "terminal_carbons", "label_bond_compensation", "abbreviate_exclude", "bond_styles", "wavy_anomeric", "face_toward", "highlight_atoms", "highlight_rings", "flip_label",
    "inherit_pose", "hero_bond",
    "intent", "display_intent", "angle_deg",
})

_SUBBLOCK_ALLOWED_KEYS = frozenset({
    "id", "mol_indices", "scene", "card", "balls", "substituent_spheres", "markush_protect",
    "bracketed", "bracket", "bracket_charge", "bracket_style",
    "highlights", "highlight_atoms", "highlight_rings", "hero_bond", "flip_label",
    "annotations", "face_toward", "orientations", "children",
    "transform", "fold_hint", "explicit_heteroatom_me", "explicit_methyl", "terminal_carbons", "label_bond_compensation", "abbreviate_exclude", "bond_styles", "wavy_anomeric",
    "align_rules", "align_groups", "distribute_rules", "distribute_groups",
    "style_role", "style_overrides", "scaffolds", "alkyne_dir",
    "color", "intent", "display_intent", "panel_label", "panel_header", "label", "title", "max_box_width_bl",
    "citation", "yield_note", "product_note", "align_columns", "align_row_arrows",
    "oxocarbenium_conformer", "conformer", "show_divider",
    "panel_label_style", "boxed_nodes", "cycle_box_nodes", "show_center_title", "suppress_decorations",
    "inherit_pose",
    "commentary",
})

_BRANCH_ALLOWED_KEYS = _SUBBLOCK_ALLOWED_KEYS | _ARROW_ALLOWED_KEYS | frozenset({"arrow"})

_ORIENTATION_ENTRY_ALLOWED_KEYS = frozenset({
    "view",
    "conformer",
    "oxocarbenium_conformer",
    "anomeric_bond_style",
    "anomeric_h",
    "projection",
    "rotate_deg",
    "auto_rotate",
    "c6_rotamer",
    "flip_x",
    "flip_y",
    "transform",
    "fold_hint",
    "align_core",
    "color",
    "style_role",
})


def reject_unknown_keys(
    data: Dict[str, Any],
    allowed: Iterable[str],
    path: str,
    *,
    special_hints: Optional[Dict[str, str]] = None,
) -> None:
    """Raise ValueError on any unrecognized key with self-healing 'did you mean', allowed fields, and starter tip."""
    allowed_set = frozenset(allowed)
    allowed_sorted = sorted(allowed_set)
    for k in data:
        if k in allowed_set:
            continue
        if special_hints and k in special_hints:
            raise ValueError(
                f"{special_hints[k]} Tip: call chem_catalog(section='starters') for copy-paste templates."
            )
        close = difflib.get_close_matches(str(k), allowed_sorted, n=2, cutoff=0.55)
        if len(close) == 1:
            hint = f" Did you mean '{close[0]}'?"
        elif len(close) >= 2:
            hint = f" Did you mean '{close[0]}'? (or '{close[1]}')"
        else:
            hint = ""
        raise ValueError(
            f"Unknown key '{k}' in '{path}' (field '{path}.{k}').{hint} "
            f"Allowed fields: {', '.join(allowed_sorted)}. "
            "Tip: call chem_catalog(section='starters') for copy-paste templates."
        )


def normalize_style_pack_value(raw: Optional[str], scene: Optional[Dict[str, Any]] = None) -> str:
    """Resolve style_pack aliases (including auto/custom -> standard_acs and ppt_16_9 -> standard_acs + slide_frame)."""
    sp = str(raw or "standard_acs").strip()
    sp_low = sp.lower()
    if not sp_low or sp_low in ("auto", "custom"):
        return "standard_acs"
    if sp_low == "ppt_16_9":
        if scene is not None and "slide_frame" not in scene:
            scene["slide_frame"] = "ppt_16_9"
        return "standard_acs"
    return _STYLE_PACK_ALIASES.get(sp, _STYLE_PACK_ALIASES.get(sp_low, sp))


_TOP_RXN_ALLOWED_KEYS = frozenset({
    "items", "reactants", "products", "smiles", "arrows", "connectors",
    "titles", "subtitles", "yield_notes", "yield_note", "product_note", "citation",
    "align", "gap_bl", "reagent", "condition",
    "failed", "cross", "per_molecule_intents",
})

_SCOPE_NESTED_ITEM_ALLOWED_KEYS = frozenset({
    "id", "clone", "edits",
    "smiles", "sugar_spec", "ir", "generic_haworth", "title", "subtitle", "yield", "yield_note", "product_note",
    "mol", "text", "size", "face", "color", "style_role",
    "balls", "substituent_spheres", "markush_protect", "oxocarbenium_conformer", "conformer",
    "bracketed", "bracket", "bracket_charge", "bracket_style",
    "style_overrides", "scaffolds", "alkyne_dir",
    "transform", "fold_hint", "explicit_heteroatom_me", "explicit_methyl", "terminal_carbons", "label_bond_compensation", "abbreviate_exclude", "bond_styles", "wavy_anomeric", "protect", "face_toward", "highlight_atoms", "highlight_rings", "flip_label",
    "inherit_pose", "hero_bond",
    "intent", "display_intent", "panel_label", "panel_header", "label", "max_box_width_bl",
})

_CANVAS_BLOCK_ALLOWED_KEYS = _SUBBLOCK_ALLOWED_KEYS | _SCOPE_NESTED_ITEM_ALLOWED_KEYS | frozenset({
    "x_bl", "y_bl", "anchor", "titles", "subtitles",
})

_LEGEND_ALLOWED_KEYS = frozenset({
    "kind", "smiles", "ir", "sugar_spec", "mol", "donor", "motif", "label", "prefix", "cut_color",
    "inline", "line_width", "border_width", "items", "position",
    "fill", "sphere_fill", "sphere_color", "radius_bl", "text_color", "label_size",
    "border_color", "frame_color", "corner_radius",
    "bond_color", "bond_style", "cut_length_bl",
    "symbol", "symbol_color", "attach_atom",
    "orientations", "abbreviate", "intent",
    "pad_x_bl", "pad_y_bl", "orbital_type", "sphere_style", "stroke", "style",
})

_SUBSTITUENT_LEGEND_SCENE_KEYS = _SCENE_ALLOWED_KEYS | _LEGEND_ALLOWED_KEYS
_GENERIC_HAWORTH_SCENE_KEYS = _SCENE_ALLOWED_KEYS | _GENERIC_HAWORTH_ALLOWED_KEYS | frozenset({"generic_haworth"})

_UNSUCCESSFUL_DICT_ALLOWED_KEYS = frozenset({
    "items", "titles", "subtitles", "per_row", "label", "title",
})

_CONVERGENT_BRANCH_ALLOWED_KEYS = frozenset({
    "step", "arrow_index", "items", "reactants", "products", "smiles",
    "arrows", "connectors", "reagent", "condition", "titles", "subtitles",
    "reactant_labels", "product_labels", "align", "gap_bl", "per_molecule_intents",
    "stem_length_bl", "stem_x_frac", "stem_head_type", "stem_color", "line_width",
    "label_side", "stem_reagent", "stem_condition",
})


def _dynamic_ring_template_keys() -> frozenset[str]:
    """Dynamically fetch canonical RING_TEMPLATES keys so catalog and validator never drift."""
    try:
        from ..scaffolds.templates import RING_TEMPLATES
        return frozenset(str(k).lower() for k in RING_TEMPLATES.keys())
    except Exception:
        return frozenset()


def _validate_conformer_value(val: Any, *, path: str, oxocarbenium_only: bool = False) -> Optional[str]:
    """Validate a conformer or oxocarbenium_conformer string value against aliases + all RING_TEMPLATES."""
    if val is None:
        return None
    if not isinstance(val, str):
        raise ValueError(f"Field '{path}' must be a string.")
    s = val.strip()
    if not s:
        return None
    tpl_keys = _dynamic_ring_template_keys()
    allowed = (_ALLOWED_OXOCARBENIUM_CONFORMERS if oxocarbenium_only else _ALLOWED_CONFORMERS) | tpl_keys
    if s.lower() not in allowed:
        raise ValueError(
            f"Invalid conformer {val!r} in '{path}'. Allowed values include canonical RING_TEMPLATES keys and "
            f"auto, chair, 4C1, 1C4, 4H3, 3H4, 4H3_generic, 3H4_generic, 4H3_sideon, 3H4_sideon, B25, B2,5, 4E, E3, 3E, 4H5, 5H4."
        )
    return s


def _validate_style_overrides(raw: Any, *, path: str = "style_overrides") -> Optional[Dict[str, Any]]:
    """Validate per-figure inline style_overrides dict."""
    if raw is None:
        return None
    if not isinstance(raw, dict):
        raise ValueError(f"Field '{path}' must be a dict.")
    reject_unknown_keys(raw, _STYLE_OVERRIDE_ALLOWED_KEYS, path)
    out: Dict[str, Any] = {}
    for k, v in raw.items():
        if v is None:
            continue
        if k in ("bond_length", "label_size", "caption_size", "line_width", "bold_width"):
            if isinstance(v, bool) or not isinstance(v, (int, float)) or float(v) <= 0.0:
                raise ValueError(f"Field '{path}.{k}' must be a positive number.")
            out[k] = float(v)
        elif k in ("tight_canvas", "minimal_thesis", "cycle_box_nodes", "cycle_show_center_title", "suppress_decorations", "explicit_heteroatom_me", "explicit_methyl"):
            if not isinstance(v, bool):
                raise ValueError(f"Field '{path}.{k}' must be a bool.")
            out[k] = v
        elif k == "terminal_carbons":
            tc = str(v).strip().lower()
            if tc not in _ALLOWED_TERMINAL_CARBONS:
                raise ValueError(
                    f"Invalid terminal_carbons {v!r} in '{path}.terminal_carbons'; "
                    f"expected one of {sorted(_ALLOWED_TERMINAL_CARBONS)}."
                )
            out[k] = tc
        elif k == "label_bond_compensation":
            if isinstance(v, bool):
                out[k] = 0.12 if v else 0.0
            elif isinstance(v, (int, float)) and 0.0 <= float(v) <= 0.25:
                out[k] = float(v)
            else:
                raise ValueError(f"Field '{path}.{k}' must be a bool or float in [0.0, 0.25].")
        elif k in ("label_font_name", "caption_font_name"):
            if not isinstance(v, str) or not v.strip():
                raise ValueError(f"Field '{path}.{k}' must be a non-empty string.")
            out[k] = v.strip()
        elif k == "panel_label_style":
            pls = str(v).strip().lower()
            if pls not in _ALLOWED_PANEL_LABEL_STYLES:
                raise ValueError(
                    f"Invalid panel_label_style {v!r} in '{path}.panel_label_style'; "
                    f"expected one of {sorted(_ALLOWED_PANEL_LABEL_STYLES)}."
                )
            out[k] = pls
        elif k == "colors":
            if not isinstance(v, dict):
                raise ValueError(f"Field '{path}.colors' must be a dict of color_name -> '#RRGGBB'.")
            out[k] = {str(ck): str(cv) for ck, cv in v.items()}
    return out


def _validate_scaffolds_value(val: Any, *, path: str = "scaffolds") -> Optional[Any]:
    """Validate scaffolds escape hatch: True/False or 'auto'|'none'|'coordgen_only'."""
    if val is None or isinstance(val, bool):
        return val
    if isinstance(val, str):
        s = val.strip().lower()
        if not s:
            return None
        if s not in _ALLOWED_SCAFFOLD_MODES:
            raise ValueError(
                f"Invalid scaffolds mode {val!r} in '{path}'; "
                f"expected bool or one of {sorted(_ALLOWED_SCAFFOLD_MODES)}."
            )
        return s
    raise ValueError(f"Field '{path}' must be a bool or string.")


def _validate_alkyne_dir_value(val: Any, *, path: str = "alkyne_dir") -> Optional[str]:
    """Validate alkyne_dir escape hatch: 'auto' | 'up' | 'down'."""
    if val is None:
        return None
    if not isinstance(val, str):
        raise ValueError(f"Field '{path}' must be a string.")
    s = val.strip().lower()
    if not s:
        return None
    if s not in _ALLOWED_ALKYNE_DIRS:
        raise ValueError(
            f"Invalid alkyne_dir {val!r} in '{path}'; expected one of {sorted(_ALLOWED_ALKYNE_DIRS)}."
        )
    return s


def _validate_transform_value(val: Any, *, path: str = "transform") -> Optional[str]:
    """Validate discrete ChemDraw symmetry transform ('auto'|'none'|'rotate_180_h'|'mirror_h'|'rotate_30'..)."""
    if val is None:
        return None
    if not isinstance(val, str):
        raise ValueError(f"Field '{path}' must be a string.")
    s = val.strip().lower().replace("-", "_")
    if not s:
        return None
    if s not in _ALLOWED_TRANSFORMS:
        raise ValueError(
            f"Invalid transform {val!r} in '{path}'; expected one of {sorted(_ALLOWED_TRANSFORMS)}."
        )
    return s


def _validate_fold_hint_value(val: Any, *, path: str = "fold_hint") -> Optional[str]:
    """Validate discrete folding hint ('auto'|'none'|'pseudo_ring_6'|'alkyne_up'|'alkyne_down'|'extended')."""
    if val is None:
        return None
    if not isinstance(val, str):
        raise ValueError(f"Field '{path}' must be a string.")
    s = val.strip().lower().replace("-", "_")
    if not s:
        return None
    if s not in _ALLOWED_FOLD_HINTS:
        raise ValueError(
            f"Invalid fold_hint {val!r} in '{path}'; expected one of {sorted(_ALLOWED_FOLD_HINTS)}."
        )
    return s


def _validate_face_toward_value(val: Any, *, path: str = "face_toward") -> Any:
    """Validate face_toward: directional string ('auto'|'right'|'left'|'up'|'down'|'arrow'), dict, or list of dicts."""
    if val is None:
        return []
    if isinstance(val, str):
        s = val.strip().lower()
        if not s:
            return []
        if s not in _ALLOWED_FACE_TOWARD_DIRS:
            raise ValueError(
                f"Invalid face_toward {val!r} in '{path}'; expected one of {sorted(_ALLOWED_FACE_TOWARD_DIRS)}, a dict, or a list of dicts."
            )
        return s
    if isinstance(val, dict):
        return dict(val)
    if isinstance(val, list):
        if not all(isinstance(entry, dict) for entry in val):
            raise ValueError(f"Field '{path}' list entries must be dicts.")
        return [dict(entry) for entry in val]
    raise ValueError(f"Field '{path}' must be a direction string, dict, or list of dicts.")


def _validate_highlight_spec(val: Any, *, path: str = "highlight_atoms") -> Optional[Any]:
    """Validate highlight_atoms / highlight_rings (list[int | str | dict] | dict)."""
    if val is None:
        return None
    if isinstance(val, dict):
        return dict(val)
    if isinstance(val, list):
        for idx, entry in enumerate(val):
            if isinstance(entry, bool) or not isinstance(entry, (int, str, dict)):
                raise ValueError(
                    f"Entry '{path}[{idx}]' must be an int, str, or dict, got {type(entry).__name__}."
                )
        return list(val)
    raise ValueError(f"Field '{path}' must be a list or dict.")


def _validate_align_rules(val: Any, *, path: str = "align_rules") -> Optional[List[Dict[str, Any]]]:
    """Validate ChemDraw Align rule list on canvas/composite scenes."""
    if val is None:
        return None
    entries = [val] if isinstance(val, dict) else (list(val) if isinstance(val, list) else None)
    if entries is None:
        raise ValueError(f"Field '{path}' must be a list of align rule dicts.")
    out: List[Dict[str, Any]] = []
    for idx, rule in enumerate(entries):
        if not isinstance(rule, dict):
            raise ValueError(f"Entry '{path}[{idx}]' must be a dict.")
        reject_unknown_keys(rule, _ALIGN_RULE_ALLOWED_KEYS, f"{path}[{idx}]")
        r_out = dict(rule)
        mode = str(r_out.get("mode") or "center_y").strip().lower().replace("-", "_")
        if mode not in _ALLOWED_ALIGN_MODES:
            raise ValueError(
                f"Invalid align mode {r_out.get('mode')!r} in '{path}[{idx}].mode'; "
                f"expected one of {sorted(_ALLOWED_ALIGN_MODES)}."
            )
        r_out["mode"] = mode
        tgts = r_out.get("targets") if r_out.get("targets") is not None else r_out.get("blocks")
        if tgts is not None and tgts != "all":
            if not isinstance(tgts, (list, tuple)) or not all(
                (isinstance(x, (int, str)) and not isinstance(x, bool)) for x in tgts
            ):
                raise ValueError(f"Field '{path}[{idx}].targets' must be a list of block indices/IDs or 'all'.")
            r_out["targets"] = list(tgts)
        out.append(r_out)
    return out


def _validate_distribute_rules(val: Any, *, path: str = "distribute_rules") -> Optional[List[Dict[str, Any]]]:
    """Validate ChemDraw Distribute rule list on canvas/composite scenes."""
    if val is None:
        return None
    entries = [val] if isinstance(val, dict) else (list(val) if isinstance(val, list) else None)
    if entries is None:
        raise ValueError(f"Field '{path}' must be a list of distribute rule dicts.")
    out: List[Dict[str, Any]] = []
    for idx, rule in enumerate(entries):
        if not isinstance(rule, dict):
            raise ValueError(f"Entry '{path}[{idx}]' must be a dict.")
        reject_unknown_keys(rule, _DISTRIBUTE_RULE_ALLOWED_KEYS, f"{path}[{idx}]")
        r_out = dict(rule)
        axis = str(r_out.get("axis") or "horizontal").strip().lower()
        if axis not in _ALLOWED_DISTRIBUTE_AXES:
            raise ValueError(
                f"Invalid distribute axis {r_out.get('axis')!r} in '{path}[{idx}].axis'; "
                f"expected 'horizontal' or 'vertical'."
            )
        r_out["axis"] = "vertical" if axis in ("vertical", "y", "v", "vert") else "horizontal"
        tgts = r_out.get("targets") if r_out.get("targets") is not None else r_out.get("blocks")
        if tgts is not None and tgts != "all":
            if not isinstance(tgts, (list, tuple)) or not all(
                (isinstance(x, (int, str)) and not isinstance(x, bool)) for x in tgts
            ):
                raise ValueError(f"Field '{path}[{idx}].targets' must be a list of block indices/IDs or 'all'.")
            r_out["targets"] = list(tgts)
        for gk in ("gap_pt", "gap_bl"):
            if r_out.get(gk) is not None:
                gv = r_out[gk]
                if isinstance(gv, bool) or not isinstance(gv, (int, float)):
                    raise ValueError(f"Field '{path}[{idx}].{gk}' must be a number.")
                r_out[gk] = float(gv)
        out.append(r_out)
    return out


_HERO_BOND_ALLOWED_KEYS = frozenset({"bond", "site", "color", "display"})


def _validate_hero_bond(val: Any, *, path: str = "hero_bond") -> Optional[Any]:
    """Validate hero_bond (bool | color str | dict | list of str/dict)."""
    if val is None or isinstance(val, bool):
        return val
    if isinstance(val, str):
        s = val.strip()
        return s if s else None
    if isinstance(val, dict):
        reject_unknown_keys(val, _HERO_BOND_ALLOWED_KEYS, path)
        out = dict(val)
        if "bond" in out and out["bond"] is not None:
            bd = out["bond"]
            if not isinstance(bd, (list, tuple)) or len(bd) != 2:
                raise ValueError(f"Field '{path}.bond' must be a 2-element list/tuple [atom_a, atom_b].")
            out["bond"] = [str(bd[0]), str(bd[1])]
        if "site" in out and out["site"] is not None and not isinstance(out["site"], (str, int)):
            raise ValueError(f"Field '{path}.site' must be a site string or atom index.")
        if "color" in out and out["color"] is not None and not isinstance(out["color"], str):
            raise ValueError(f"Field '{path}.color' must be a color string.")
        if "display" in out and out["display"] is not None and not isinstance(out["display"], str):
            raise ValueError(f"Field '{path}.display' must be a string.")
        return out
    if isinstance(val, list):
        return [_validate_hero_bond(entry, path=f"{path}[{i}]") for i, entry in enumerate(val)]
    raise ValueError(f"Field '{path}' must be a bool, color string, dict, or list.")


def _validate_markush_protect(val: Any, *, path: str = "markush_protect") -> Optional[Any]:
    """Validate first-class markush_protect shorthand (str like '(OR)n' or dict)."""
    if val is None:
        return None
    if isinstance(val, str):
        s = val.strip()
        return s if s else None
    if isinstance(val, dict):
        reject_unknown_keys(val, _MARKUSH_PROTECT_ALLOWED_KEYS, path)
        out = dict(val)
        if "label" in out and out["label"] is not None:
            if not isinstance(out["label"], str):
                raise ValueError(f"Field '{path}.label' must be a string.")
            out["label"] = out["label"].strip()
        if "side" in out and out["side"] is not None:
            sd = str(out["side"]).strip().lower()
            if sd not in ("left", "right"):
                raise ValueError(f"Invalid side {out['side']!r} in '{path}.side'; expected 'left' or 'right'.")
            out["side"] = sd
        if "bond" in out and out["bond"] is not None:
            bd = out["bond"]
            if not isinstance(bd, (list, tuple)) or len(bd) != 2 or not all(isinstance(x, str) and x.strip() for x in bd):
                raise ValueError(f"Field '{path}.bond' must be a 2-element list/tuple of atom role strings.")
            out["bond"] = [str(bd[0]).strip(), str(bd[1]).strip()]
        for nk in ("length_bl", "dy_bl"):
            if nk in out and out[nk] is not None:
                if isinstance(out[nk], bool) or not isinstance(out[nk], (int, float)):
                    raise ValueError(f"Field '{path}.{nk}' must be a number.")
                out[nk] = float(out[nk])
        if "mol" in out and out["mol"] is not None:
            if isinstance(out["mol"], bool) or not isinstance(out["mol"], int) or out["mol"] < 0:
                raise ValueError(f"Field '{path}.mol' must be a non-negative integer.")
        if "keep_positions" in out and out["keep_positions"] is not None:
            kp = out["keep_positions"]
            if not isinstance(kp, (list, tuple)) or not all(
                isinstance(x, int) and not isinstance(x, bool) and x >= 1 for x in kp
            ):
                raise ValueError(f"Field '{path}.keep_positions' must be a list of positive integers (e.g. [2]).")
            out["keep_positions"] = [int(x) for x in kp]
        return out
    raise ValueError(f"Field '{path}' must be a string or dict.")


def _validate_bracket_fields(data: Dict[str, Any], *, path: str) -> None:
    """Validate first-class bracketed / bracket / bracket_charge / bracket_style fields in place."""
    if "bracketed" in data and data["bracketed"] is not None:
        if not isinstance(data["bracketed"], bool):
            raise ValueError(f"Field '{path}.bracketed' must be a bool.")
    if "bracket_charge" in data and data["bracket_charge"] is not None:
        if not isinstance(data["bracket_charge"], str):
            raise ValueError(f"Field '{path}.bracket_charge' must be a string.")
        data["bracket_charge"] = data["bracket_charge"].strip()
    if "bracket_style" in data and data["bracket_style"] is not None:
        if not isinstance(data["bracket_style"], str):
            raise ValueError(f"Field '{path}.bracket_style' must be a string.")
        bs = data["bracket_style"].strip().lower()
        if bs and bs not in _ALLOWED_BRACKET_STYLES:
            raise ValueError(
                f"Invalid bracket_style {data['bracket_style']!r} in '{path}.bracket_style'; "
                f"expected one of {sorted(_ALLOWED_BRACKET_STYLES)}."
            )
        data["bracket_style"] = bs or None
    if "bracket" in data and data["bracket"] is not None:
        bv = data["bracket"]
        if isinstance(bv, bool):
            pass
        elif isinstance(bv, str):
            data["bracket"] = bv.strip()
        elif isinstance(bv, dict):
            reject_unknown_keys(bv, _BRACKET_ALLOWED_KEYS, f"{path}.bracket")
            bd = dict(bv)
            if "enabled" in bd and bd["enabled"] is not None and not isinstance(bd["enabled"], bool):
                raise ValueError(f"Field '{path}.bracket.enabled' must be a bool.")
            for sk in ("style", "bracket_style"):
                if sk in bd and bd[sk] is not None:
                    if not isinstance(bd[sk], str):
                        raise ValueError(f"Field '{path}.bracket.{sk}' must be a string.")
                    sv = bd[sk].strip().lower()
                    if sv and sv not in _ALLOWED_BRACKET_STYLES:
                        raise ValueError(
                            f"Invalid bracket style {bd[sk]!r} in '{path}.bracket.{sk}'; "
                            f"expected one of {sorted(_ALLOWED_BRACKET_STYLES)}."
                        )
                    bd[sk] = sv or None
            for tk in ("charge", "superscript", "subscript", "color"):
                if tk in bd and bd[tk] is not None and not isinstance(bd[tk], str):
                    raise ValueError(f"Field '{path}.bracket.{tk}' must be a string.")
            for nk in ("pad_x", "pad_y", "pad_pt", "lip_size", "line_width"):
                if nk in bd and bd[nk] is not None:
                    if isinstance(bd[nk], bool) or not isinstance(bd[nk], (int, float)):
                        raise ValueError(f"Field '{path}.bracket.{nk}' must be a number.")
                    bd[nk] = float(bd[nk])
            data["bracket"] = bd
        else:
            raise ValueError(f"Field '{path}.bracket' must be a bool, string, or dict.")


def _validate_panel_header(val: Any, *, path: str = "panel_header") -> Optional[Any]:
    """Validate panel_header (str like 'a) 1,2-cis glycosylation' or dict with tag/title)."""
    if val is None:
        return None
    if isinstance(val, str):
        s = val.strip()
        return s if s else None
    if isinstance(val, dict):
        reject_unknown_keys(val, _PANEL_HEADER_ALLOWED_KEYS, path)
        out = dict(val)
        for sk in ("tag", "label", "title", "text"):
            if sk in out and out[sk] is not None:
                if not isinstance(out[sk], str):
                    raise ValueError(f"Field '{path}.{sk}' must be a string.")
                out[sk] = out[sk].strip()
        if "size" in out and out["size"] is not None:
            if isinstance(out["size"], bool) or not isinstance(out["size"], (int, float)) or float(out["size"]) <= 0.0:
                raise ValueError(f"Field '{path}.size' must be a positive number.")
            out["size"] = float(out["size"])
        return out
    raise ValueError(f"Field '{path}' must be a string or dict.")


def validate_generic_haworth_spec(spec: Any, *, path: str = "generic_haworth") -> Dict[str, Any]:
    """Validate and normalize a generic 5/6-ring truncated Haworth specification dict."""
    if not isinstance(spec, dict):
        raise ValueError(f"Field '{path}' must be a dict.")
    reject_unknown_keys(spec, _GENERIC_HAWORTH_ALLOWED_KEYS, path)
    out = dict(spec)
    variant = str(out.get("variant") or "donor").strip().lower()
    if variant not in _GENERIC_HAWORTH_VARIANTS:
        raise ValueError(
            f"Invalid variant {out.get('variant')!r} in '{path}.variant'; "
            f"expected one of {sorted(_GENERIC_HAWORTH_VARIANTS)}."
        )
    out["variant"] = variant
    if "anomeric_bond" in out and out["anomeric_bond"] is not None:
        ab = str(out["anomeric_bond"]).strip().lower()
        if ab not in _GENERIC_HAWORTH_BONDS:
            raise ValueError(
                f"Invalid anomeric_bond {out['anomeric_bond']!r} in '{path}.anomeric_bond'; "
                f"expected one of {sorted(x for x in _GENERIC_HAWORTH_BONDS if x)}."
            )
        out["anomeric_bond"] = ab
    if "circled_charge" in out and out["circled_charge"] is not None and not isinstance(out["circled_charge"], bool):
        raise ValueError(f"Field '{path}.circled_charge' must be a bool.")
    return out


def ir_from_generic_haworth(spec: Dict[str, Any], prefix: str = "gh") -> ChemIR:
    """Create a lightweight non-closed-shell ChemIR carrier for a generic truncated Haworth primitive."""
    clean = validate_generic_haworth_spec(spec, path="generic_haworth")
    is_oxo = clean["variant"] in ("oxocarbenium", "oxo")
    atoms = [
        AtomIR(f"{prefix}_top_l", "C"),
        AtomIR(f"{prefix}_o5", "O", charge=1 if is_oxo else 0, explicit_h=0),
        AtomIR(f"{prefix}_c1", "C"),
        AtomIR(f"{prefix}_bot_r", "C"),
        AtomIR(f"{prefix}_bot_l", "C"),
        AtomIR(f"{prefix}_pg", "*", label=str(clean.get("pg_label") or "PG")),
    ]
    bonds = [
        BondIR(f"{prefix}_b1", f"{prefix}_top_l", f"{prefix}_o5", order=1.0),
        BondIR(f"{prefix}_b2", f"{prefix}_o5", f"{prefix}_c1", order=2.0 if is_oxo else 1.0),
        BondIR(f"{prefix}_b3", f"{prefix}_bot_r", f"{prefix}_c1", order=1.0),
        BondIR(f"{prefix}_b4", f"{prefix}_bot_l", f"{prefix}_bot_r", order=1.0),
    ]
    ir = ChemIR(
        atoms=atoms,
        bonds=bonds,
        motifs=[
            MotifTagIR(
                plugin="generic_haworth",
                atom_map={"O5": f"{prefix}_o5", "C1": f"{prefix}_c1"},
                params=dict(clean),
            )
        ],
        provenance={"source": "generic_haworth", "generic_haworth": dict(clean)},
    )
    verify_ir(ir)
    return ir


def _validate_nested_smiles_item(item: Any, path: str) -> None:
    if isinstance(item, str):
        if Chem.MolFromSmiles(item) is None:
            raise ValueError(f"Invalid SMILES in '{path}': {item!r}")
        return
    if not isinstance(item, dict):
        raise ValueError(f"Entry '{path}' must be a dict or SMILES string.")
    reject_unknown_keys(item, _SCOPE_NESTED_ITEM_ALLOWED_KEYS, path)
    if "smiles" in item and item["smiles"]:
        smi = str(item["smiles"])
        if Chem.MolFromSmiles(smi) is None:
            raise ValueError(f"Invalid SMILES in '{path}.smiles': {smi!r}")
    if item.get("generic_haworth") is not None:
        validate_generic_haworth_spec(item["generic_haworth"], path=f"{path}.generic_haworth")
    if item.get("oxocarbenium_conformer") is not None:
        _validate_conformer_value(item["oxocarbenium_conformer"], path=f"{path}.oxocarbenium_conformer", oxocarbenium_only=False)
    if item.get("conformer") is not None:
        _validate_conformer_value(item["conformer"], path=f"{path}.conformer", oxocarbenium_only=False)
    if item.get("style_overrides") is not None:
        _validate_style_overrides(item["style_overrides"], path=f"{path}.style_overrides")
    if item.get("scaffolds") is not None:
        _validate_scaffolds_value(item["scaffolds"], path=f"{path}.scaffolds")
    if item.get("alkyne_dir") is not None:
        _validate_alkyne_dir_value(item["alkyne_dir"], path=f"{path}.alkyne_dir")
    if item.get("transform") is not None:
        _validate_transform_value(item["transform"], path=f"{path}.transform")
    if item.get("fold_hint") is not None:
        _validate_fold_hint_value(item["fold_hint"], path=f"{path}.fold_hint")
    if item.get("face_toward") is not None:
        _validate_face_toward_value(item["face_toward"], path=f"{path}.face_toward")
    if item.get("highlight_atoms") is not None:
        _validate_highlight_spec(item["highlight_atoms"], path=f"{path}.highlight_atoms")
    if item.get("highlight_rings") is not None:
        _validate_highlight_spec(item["highlight_rings"], path=f"{path}.highlight_rings")
    if item.get("inherit_pose") is not None and not isinstance(item["inherit_pose"], bool):
        raise ValueError(f"Field '{path}.inherit_pose' must be a bool.")
    if item.get("hero_bond") is not None:
        _validate_hero_bond(item["hero_bond"], path=f"{path}.hero_bond")
    if item.get("markush_protect") is not None:
        _validate_markush_protect(item["markush_protect"], path=f"{path}.markush_protect")
    _validate_bracket_fields(dict(item), path=path)
    if item.get("panel_header") is not None:
        _validate_panel_header(item["panel_header"], path=f"{path}.panel_header")
    for yn_k in ("yield_note", "product_note"):
        if item.get(yn_k) is not None and not isinstance(item[yn_k], str):
            raise ValueError(f"Field '{path}.{yn_k}' must be a string.")


def _validate_convergent_branch(cb: Any, path: str) -> None:
    if not isinstance(cb, dict):
        raise ValueError(f"Field '{path}' must be a dict.")
    reject_unknown_keys(cb, _CONVERGENT_BRANCH_ALLOWED_KEYS, path)
    for idx_k in ("step", "arrow_index"):
        if cb.get(idx_k) is not None:
            v = cb[idx_k]
            if not isinstance(v, int) or isinstance(v, bool) or v < 0:
                raise ValueError(f"Field '{path}.{idx_k}' must be a non-negative integer.")
    if cb.get("stem_x_frac") is not None:
        fx = cb["stem_x_frac"]
        if isinstance(fx, bool) or not isinstance(fx, (int, float)) or not (0.0 < float(fx) < 1.0):
            raise ValueError(f"Field '{path}.stem_x_frac' must be a float strictly between 0.0 and 1.0.")
    if cb.get("stem_head_type") is not None:
        ht = cb["stem_head_type"]
        if not isinstance(ht, str) or ht not in ("", "Full", "HalfLeft", "HalfRight"):
            raise ValueError(
                f"Field '{path}.stem_head_type' must be one of '', 'Full', 'HalfLeft', 'HalfRight'."
            )
    if "arrows" in cb:
        _validate_arrow_list(cb["arrows"], f"{path}.arrows", allow_kind=False)
    if "connectors" in cb:
        _validate_arrow_list(cb["connectors"], f"{path}.connectors", allow_kind=True)
    for list_k in ("items", "reactants", "products", "smiles"):
        if cb.get(list_k) is not None:
            val = cb[list_k]
            if list_k == "smiles" and isinstance(val, str):
                _validate_nested_smiles_item(val, f"{path}.{list_k}")
            elif isinstance(val, list):
                for idx, it in enumerate(val):
                    _validate_nested_smiles_item(it, f"{path}.{list_k}[{idx}]")
            else:
                raise ValueError(f"Field '{path}.{list_k}' must be a list.")


def _validate_steps_list(steps: Any, path: str) -> None:
    if steps is None:
        return
    if not isinstance(steps, list):
        raise ValueError(f"Field '{path}' must be a list of dicts.")
    for idx, st in enumerate(steps):
        if not isinstance(st, dict):
            raise ValueError(f"Entry '{path}[{idx}]' must be a dict.")
        for bkey in ("failed", "cross"):
            if bkey in st and not isinstance(st[bkey], bool):
                raise ValueError(f"Field '{path}[{idx}].{bkey}' must be a bool.")
        if st.get("convergent_branch") is not None:
            _validate_convergent_branch(st["convergent_branch"], f"{path}[{idx}].convergent_branch")


def _validate_substituent_spheres(raw: Any, *, path: str) -> List[Dict[str, Any]]:
    """Validate and normalize substituent_spheres (dict or list of dicts) into a list of dicts."""
    if raw is None:
        return []
    entries = [raw] if isinstance(raw, dict) else (list(raw) if isinstance(raw, list) else None)
    if entries is None:
        raise ValueError(f"Field '{path}' must be a dict or list of dicts.")
    out: List[Dict[str, Any]] = []
    for idx, entry in enumerate(entries):
        if not isinstance(entry, dict):
            raise ValueError(f"Entry '{path}[{idx}]' must be a dict.")
        reject_unknown_keys(entry, _SUBSTITUENT_SPHERE_ALLOWED_KEYS, f"{path}[{idx}]")
        item_out = dict(entry)
        if item_out.get("style") is not None:
            st_v = str(item_out["style"]).strip().lower()
            if st_v not in _ALLOWED_SPHERE_STYLES:
                raise ValueError(
                    f"Invalid sphere style {item_out['style']!r} in '{path}[{idx}].style'; "
                    f"expected 'sshaded' or 'oval'."
                )
            item_out["style"] = st_v
        out.append(item_out)
    return out


def _validate_scope_extras(sc: Dict[str, Any], path: str) -> None:
    for tr_key in ("top_reaction", "header_reaction"):
        tr = sc.get(tr_key)
        if tr is not None:
            if not isinstance(tr, dict):
                raise ValueError(f"Field '{path}.{tr_key}' must be a dict.")
            reject_unknown_keys(tr, _TOP_RXN_ALLOWED_KEYS, f"{path}.{tr_key}")
            if "arrows" in tr:
                _validate_arrow_list(tr["arrows"], f"{path}.{tr_key}.arrows", allow_kind=False)
            if "connectors" in tr:
                _validate_arrow_list(tr["connectors"], f"{path}.{tr_key}.connectors", allow_kind=True)
            for list_k in ("items", "reactants", "products", "smiles"):
                if tr.get(list_k) is not None:
                    if not isinstance(tr[list_k], list):
                        raise ValueError(f"Field '{path}.{tr_key}.{list_k}' must be a list.")
                    for idx, it in enumerate(tr[list_k]):
                        _validate_nested_smiles_item(it, f"{path}.{tr_key}.{list_k}[{idx}]")

    for leg_key in ("legend", "legend_box", "substituent_legend"):
        leg = sc.get(leg_key)
        if leg is not None:
            if not isinstance(leg, dict):
                raise ValueError(f"Field '{path}.{leg_key}' must be a dict.")
            reject_unknown_keys(leg, _LEGEND_ALLOWED_KEYS, f"{path}.{leg_key}")
            if leg.get("kind") is not None:
                lk = str(leg["kind"]).strip().lower()
                if lk not in _ALLOWED_LEGEND_KINDS:
                    raise ValueError(
                        f"Invalid legend kind {leg['kind']!r} in '{path}.{leg_key}.kind'; "
                        f"expected one of {sorted(_ALLOWED_LEGEND_KINDS)}."
                    )
            if "smiles" in leg and leg["smiles"]:
                if Chem.MolFromSmiles(str(leg["smiles"])) is None:
                    raise ValueError(f"Invalid SMILES in '{path}.{leg_key}.smiles': {leg['smiles']!r}")
            if leg.get("items") is not None:
                if not isinstance(leg["items"], list):
                    raise ValueError(f"Field '{path}.{leg_key}.items' must be a list.")
                for idx, it in enumerate(leg["items"]):
                    _validate_nested_smiles_item(it, f"{path}.{leg_key}.items[{idx}]")

    for uns_key in ("unsuccessful_items", "unsuccessful"):
        uns = sc.get(uns_key)
        if uns is not None:
            if isinstance(uns, list):
                for idx, it in enumerate(uns):
                    _validate_nested_smiles_item(it, f"{path}.{uns_key}[{idx}]")
            elif isinstance(uns, dict):
                reject_unknown_keys(uns, _UNSUCCESSFUL_DICT_ALLOWED_KEYS, f"{path}.{uns_key}")
                uns_items = uns.get("items")
                if uns_items is not None:
                    if not isinstance(uns_items, list):
                        raise ValueError(f"Field '{path}.{uns_key}.items' must be a list.")
                    for idx, it in enumerate(uns_items):
                        _validate_nested_smiles_item(it, f"{path}.{uns_key}.items[{idx}]")
            else:
                raise ValueError(f"Field '{path}.{uns_key}' must be a list or dict.")


def _validate_arrow_list(
    items: Any,
    path: str,
    *,
    allow_kind: bool = False,
    allow_canvas: bool = False,
) -> None:
    if items is None:
        return
    if not isinstance(items, list):
        raise ValueError(f"Field '{path}' must be a list of dicts.")
    if allow_canvas:
        allowed = _CANVAS_ARROW_ALLOWED_KEYS | (frozenset({"kind"}) if allow_kind else frozenset())
    else:
        allowed = _CONNECTOR_ALLOWED_KEYS if allow_kind else _ARROW_ALLOWED_KEYS
    for idx, entry in enumerate(items):
        if not isinstance(entry, dict):
            raise ValueError(f"Entry '{path}[{idx}]' must be a dict.")
        hints = None if allow_canvas else {
            "label": (
                f"Unknown field '{path}[{idx}].label': use 'reagent' (above arrow) and "
                f"'condition' (below arrow); put reaction yield in 'scene.subtitles'."
            ),
            "yield": (
                f"Unknown field '{path}[{idx}].yield': use 'reagent' (above arrow) and "
                f"'condition' (below arrow); put reaction yield in 'scene.subtitles'."
            ),
        }
        reject_unknown_keys(entry, allowed, f"{path}[{idx}]", special_hints=hints)
        if entry.get("convergent_branch") is not None:
            _validate_convergent_branch(entry["convergent_branch"], f"{path}[{idx}].convergent_branch")


def _validate_orientations(orientations: Any, *, path: str) -> Dict[str, Any]:
    """Validate an orientations mapping from scaffold/molecule keys to orientation spec dicts."""
    if orientations is None:
        return {}
    if not isinstance(orientations, dict):
        raise ValueError(f"Field '{path}' must be a dict.")
    clean: Dict[str, Any] = {}
    for k, v in orientations.items():
        if k == "align_core":
            if not isinstance(v, bool):
                raise ValueError(f"Field '{path}.align_core' must be a bool.")
            clean[k] = v
            continue
        if v is None:
            continue
        if not isinstance(v, dict):
            raise ValueError(f"Entry '{path}.{k}' must be a dict.")
        reject_unknown_keys(v, _ORIENTATION_ENTRY_ALLOWED_KEYS, f"{path}.{k}")
        entry_c = dict(v)
        if entry_c.get("conformer") is not None:
            entry_c["conformer"] = _validate_conformer_value(
                entry_c["conformer"], path=f"{path}.{k}.conformer", oxocarbenium_only=False
            )
        if entry_c.get("oxocarbenium_conformer") is not None:
            entry_c["oxocarbenium_conformer"] = _validate_conformer_value(
                entry_c["oxocarbenium_conformer"], path=f"{path}.{k}.oxocarbenium_conformer", oxocarbenium_only=False
            )
            if entry_c.get("conformer") is None:
                entry_c["conformer"] = entry_c["oxocarbenium_conformer"]
        clean[str(k)] = entry_c
    return clean


def normalize_and_validate_scene(scene_spec: Optional[Dict[str, Any]], *, path: str = "scene") -> Dict[str, Any]:
    """Normalize unambiguous scene.title/subtitle aliases and strictly validate all scene keys."""
    if scene_spec is None:
        return {"kind": "single", "per_row": 4, "arrows": []}
    if not isinstance(scene_spec, dict):
        raise ValueError(f"Field '{path}' must be a dict.")
    sc = dict(scene_spec)
    kind_raw = str(sc.get("kind", "single")).strip().lower()
    if kind_raw == "custom":
        kind = "canvas" if ("blocks" in sc and "layout" not in sc) else "single"
        sc["kind"] = kind
    elif kind_raw == "auto":
        if "blocks" in sc and "children" not in sc and "layout" not in sc:
            kind = "canvas"
        elif "children" in sc or "layout" in sc:
            kind = "composite"
        elif sc.get("arrows") or sc.get("connectors"):
            kind = "reaction"
        else:
            kind = "single"
        sc["kind"] = kind
    else:
        kind = kind_raw

    if kind not in ("text_card", "condition_optimization", "substituent_legend") and "title" in sc:
        raw_t = sc.pop("title")
        if raw_t is not None and str(raw_t) and not sc.get("titles"):
            sc["titles"] = [str(raw_t)]
    if "subtitle" in sc:
        raw_s = sc.pop("subtitle")
        if raw_s is not None and str(raw_s) and not sc.get("subtitles"):
            sc["subtitles"] = [str(raw_s)]

    if kind == "substituent_legend":
        scene_allowed = _SUBSTITUENT_LEGEND_SCENE_KEYS
    elif kind == "generic_haworth":
        scene_allowed = _GENERIC_HAWORTH_SCENE_KEYS
    else:
        scene_allowed = _SCENE_ALLOWED_KEYS
    reject_unknown_keys(sc, scene_allowed, path)
    if kind == "generic_haworth":
        gh_nested = sc.get("generic_haworth")
        if gh_nested is not None:
            sc["generic_haworth"] = validate_generic_haworth_spec(gh_nested, path=f"{path}.generic_haworth")
        else:
            gh_flat = {k: sc[k] for k in _GENERIC_HAWORTH_ALLOWED_KEYS if k in sc}
            if gh_flat:
                validate_generic_haworth_spec(gh_flat, path=path)
    if kind == "substituent_legend" and sc.get("smiles"):
        if Chem.MolFromSmiles(str(sc["smiles"])) is None:
            raise ValueError(f"Invalid SMILES in '{path}.smiles': {sc['smiles']!r}")

    for bkey in (
        "center_last_row",
        "elliptical",
        "boxed_nodes",
        "cycle_box_nodes",
        "show_center_title",
        "suppress_decorations",
        "align_columns",
        "align_row_arrows",
        "inherit_pose",
    ):
        if bkey in sc and sc[bkey] is not None and not isinstance(sc[bkey], bool):
            raise ValueError(f"Field '{path}.{bkey}' must be a bool.")

    for skey in ("citation", "yield_note", "product_note"):
        if skey in sc and sc[skey] is not None:
            if not isinstance(sc[skey], str):
                raise ValueError(f"Field '{path}.{skey}' must be a string.")
            sc[skey] = sc[skey].strip()
    if "yield_notes" in sc and sc["yield_notes"] is not None:
        if not isinstance(sc["yield_notes"], list) or not all(x is None or isinstance(x, str) for x in sc["yield_notes"]):
            raise ValueError(f"Field '{path}.yield_notes' must be a list of strings.")
    if "panel_header" in sc and sc["panel_header"] is not None:
        sc["panel_header"] = _validate_panel_header(sc["panel_header"], path=f"{path}.panel_header")

    if "panel_label_style" in sc and sc["panel_label_style"] is not None:
        pls = str(sc["panel_label_style"]).strip().lower()
        if pls not in _ALLOWED_PANEL_LABEL_STYLES:
            raise ValueError(
                f"Invalid panel_label_style {sc['panel_label_style']!r} in '{path}.panel_label_style'; "
                f"expected one of {sorted(_ALLOWED_PANEL_LABEL_STYLES)}."
            )
        sc["panel_label_style"] = pls

    if "cycle_nodes" in sc and sc["cycle_nodes"] is not None:
        if not isinstance(sc["cycle_nodes"], list):
            raise ValueError(f"Field '{path}.cycle_nodes' must be a list.")
        for idx, cn in enumerate(sc["cycle_nodes"]):
            if isinstance(cn, dict):
                reject_unknown_keys(cn, _CYCLE_NODE_ALLOWED_KEYS, f"{path}.cycle_nodes[{idx}]")
                if "box" in cn and cn["box"] is not None and not isinstance(cn["box"], bool):
                    raise ValueError(f"Field '{path}.cycle_nodes[{idx}].box' must be a bool.")
                if cn.get("conformer") is not None:
                    _validate_conformer_value(cn["conformer"], path=f"{path}.cycle_nodes[{idx}].conformer")
                if cn.get("oxocarbenium_conformer") is not None:
                    _validate_conformer_value(cn["oxocarbenium_conformer"], path=f"{path}.cycle_nodes[{idx}].oxocarbenium_conformer")
                if cn.get("style_overrides") is not None:
                    _validate_style_overrides(cn["style_overrides"], path=f"{path}.cycle_nodes[{idx}].style_overrides")
                if cn.get("scaffolds") is not None:
                    _validate_scaffolds_value(cn["scaffolds"], path=f"{path}.cycle_nodes[{idx}].scaffolds")
                if cn.get("alkyne_dir") is not None:
                    _validate_alkyne_dir_value(cn["alkyne_dir"], path=f"{path}.cycle_nodes[{idx}].alkyne_dir")
                if cn.get("inherit_pose") is not None and not isinstance(cn["inherit_pose"], bool):
                    raise ValueError(f"Field '{path}.cycle_nodes[{idx}].inherit_pose' must be a bool.")
                if cn.get("hero_bond") is not None:
                    _validate_hero_bond(cn["hero_bond"], path=f"{path}.cycle_nodes[{idx}].hero_bond")
                if cn.get("markush_protect") is not None:
                    _validate_markush_protect(cn["markush_protect"], path=f"{path}.cycle_nodes[{idx}].markush_protect")
                _validate_bracket_fields(cn, path=f"{path}.cycle_nodes[{idx}]")
            elif isinstance(cn, bool) or not isinstance(cn, (int, str)):
                raise ValueError(f"Entry '{path}.cycle_nodes[{idx}]' must be an int, str, or dict.")

    if "slide_frame" in sc and sc["slide_frame"] is not None:
        sf = sc["slide_frame"]
        if isinstance(sf, dict):
            reject_unknown_keys(sf, _SLIDE_FRAME_ALLOWED_KEYS, f"{path}.slide_frame")
        elif not isinstance(sf, str):
            raise ValueError(f"Field '{path}.slide_frame' must be a str or dict.")

    if "arrows" in sc:
        _validate_arrow_list(sc["arrows"], f"{path}.arrows", allow_kind=False, allow_canvas=(kind == "canvas"))
    if "connectors" in sc:
        _validate_arrow_list(sc["connectors"], f"{path}.connectors", allow_kind=True, allow_canvas=(kind == "canvas"))
    for ak_rules in ("align_rules", "align_groups"):
        if sc.get(ak_rules) is not None:
            sc[ak_rules] = _validate_align_rules(sc[ak_rules], path=f"{path}.{ak_rules}")
    for dk_rules in ("distribute_rules", "distribute_groups"):
        if sc.get(dk_rules) is not None:
            sc[dk_rules] = _validate_distribute_rules(sc[dk_rules], path=f"{path}.{dk_rules}")
    if "annotations" in sc and sc["annotations"] is not None:
        if not isinstance(sc["annotations"], list) or not all(isinstance(a, dict) for a in sc["annotations"]):
            raise ValueError(f"Field '{path}.annotations' must be a list of dicts.")
    if "steps" in sc:
        _validate_steps_list(sc["steps"], f"{path}.steps")
    if sc.get("convergent_branch") is not None:
        cb_raw = sc["convergent_branch"]
        if isinstance(cb_raw, dict):
            _validate_convergent_branch(cb_raw, f"{path}.convergent_branch")
        elif isinstance(cb_raw, list):
            for idx, cb_item in enumerate(cb_raw):
                _validate_convergent_branch(cb_item, f"{path}.convergent_branch[{idx}]")
        else:
            raise ValueError(f"Field '{path}.convergent_branch' must be a dict or list of dicts.")
    if sc.get("convergent_branches") is not None:
        cbs_raw = sc["convergent_branches"]
        if not isinstance(cbs_raw, list):
            raise ValueError(f"Field '{path}.convergent_branches' must be a list of dicts.")
        for idx, cb_item in enumerate(cbs_raw):
            _validate_convergent_branch(cb_item, f"{path}.convergent_branches[{idx}]")
    if "col_spans" in sc and sc["col_spans"] is not None:
        c_spans = sc["col_spans"]
        if not isinstance(c_spans, list) or not all(
            isinstance(x, int) and not isinstance(x, bool) and x >= 1 for x in c_spans
        ):
            raise ValueError(f"Field '{path}.col_spans' must be a list of positive integers.")
    _validate_scope_extras(sc, path)

    opt_tbl = sc.get("optimization_table")
    if opt_tbl is not None:
        if not isinstance(opt_tbl, dict):
            raise ValueError(f"Field '{path}.optimization_table' must be a dict.")
        reject_unknown_keys(opt_tbl, _OPT_TABLE_ALLOWED_KEYS, f"{path}.optimization_table")

    def _normalize_subblock_extras(b_dict: Dict[str, Any], b_path: str, *, allow_canvas_fields: bool = False) -> None:
        for bkey in ("boxed_nodes", "cycle_box_nodes", "show_center_title", "suppress_decorations", "align_columns", "align_row_arrows", "show_divider", "inherit_pose", "explicit_heteroatom_me"):
            if bkey in b_dict and b_dict[bkey] is not None and not isinstance(b_dict[bkey], bool):
                raise ValueError(f"Field '{b_path}.{bkey}' must be a bool.")
        if b_dict.get("hero_bond") is not None:
            b_dict["hero_bond"] = _validate_hero_bond(b_dict["hero_bond"], path=f"{b_path}.hero_bond")
        for skey in ("citation", "yield_note", "product_note"):
            if skey in b_dict and b_dict[skey] is not None:
                if not isinstance(b_dict[skey], str):
                    raise ValueError(f"Field '{b_path}.{skey}' must be a string.")
                b_dict[skey] = b_dict[skey].strip()
        if b_dict.get("panel_header") is not None:
            b_dict["panel_header"] = _validate_panel_header(b_dict["panel_header"], path=f"{b_path}.panel_header")
        if b_dict.get("markush_protect") is not None:
            b_dict["markush_protect"] = _validate_markush_protect(
                b_dict["markush_protect"], path=f"{b_path}.markush_protect"
            )
        _validate_bracket_fields(b_dict, path=b_path)
        if "panel_label_style" in b_dict and b_dict["panel_label_style"] is not None:
            pls_b = str(b_dict["panel_label_style"]).strip().lower()
            if pls_b not in _ALLOWED_PANEL_LABEL_STYLES:
                raise ValueError(
                    f"Invalid panel_label_style {b_dict['panel_label_style']!r} in '{b_path}.panel_label_style'; "
                    f"expected one of {sorted(_ALLOWED_PANEL_LABEL_STYLES)}."
                )
            b_dict["panel_label_style"] = pls_b
        if b_dict.get("conformer") is not None:
            b_dict["conformer"] = _validate_conformer_value(b_dict["conformer"], path=f"{b_path}.conformer")
        if b_dict.get("oxocarbenium_conformer") is not None:
            b_dict["oxocarbenium_conformer"] = _validate_conformer_value(
                b_dict["oxocarbenium_conformer"], path=f"{b_path}.oxocarbenium_conformer"
            )
            if b_dict.get("conformer") is None:
                b_dict["conformer"] = b_dict["oxocarbenium_conformer"]
        if b_dict.get("style_overrides") is not None:
            b_dict["style_overrides"] = _validate_style_overrides(
                b_dict["style_overrides"], path=f"{b_path}.style_overrides"
            )
        if b_dict.get("scaffolds") is not None:
            b_dict["scaffolds"] = _validate_scaffolds_value(b_dict["scaffolds"], path=f"{b_path}.scaffolds")
        if b_dict.get("alkyne_dir") is not None:
            b_dict["alkyne_dir"] = _validate_alkyne_dir_value(b_dict["alkyne_dir"], path=f"{b_path}.alkyne_dir")
        if b_dict.get("transform") is not None:
            b_dict["transform"] = _validate_transform_value(b_dict["transform"], path=f"{b_path}.transform")
        if b_dict.get("fold_hint") is not None:
            b_dict["fold_hint"] = _validate_fold_hint_value(b_dict["fold_hint"], path=f"{b_path}.fold_hint")
        if b_dict.get("face_toward") is not None:
            b_dict["face_toward"] = _validate_face_toward_value(b_dict["face_toward"], path=f"{b_path}.face_toward")
        if b_dict.get("highlight_atoms") is not None:
            b_dict["highlight_atoms"] = _validate_highlight_spec(b_dict["highlight_atoms"], path=f"{b_path}.highlight_atoms")
        if b_dict.get("highlight_rings") is not None:
            b_dict["highlight_rings"] = _validate_highlight_spec(b_dict["highlight_rings"], path=f"{b_path}.highlight_rings")
        for ak_b in ("align_rules", "align_groups"):
            if b_dict.get(ak_b) is not None:
                b_dict[ak_b] = _validate_align_rules(b_dict[ak_b], path=f"{b_path}.{ak_b}")
        for dk_b in ("distribute_rules", "distribute_groups"):
            if b_dict.get(dk_b) is not None:
                b_dict[dk_b] = _validate_distribute_rules(b_dict[dk_b], path=f"{b_path}.{dk_b}")
        if "orientations" in b_dict:
            b_dict["orientations"] = _validate_orientations(b_dict["orientations"], path=f"{b_path}.orientations")
        if "substituent_spheres" in b_dict:
            b_dict["substituent_spheres"] = _validate_substituent_spheres(
                b_dict["substituent_spheres"], path=f"{b_path}.substituent_spheres"
            )
        if allow_canvas_fields:
            for ckey in ("x_bl", "y_bl"):
                if ckey in b_dict and b_dict[ckey] is not None:
                    cv = b_dict[ckey]
                    if isinstance(cv, bool) or not isinstance(cv, (int, float)):
                        raise ValueError(f"Field '{b_path}.{ckey}' must be a number.")
                    b_dict[ckey] = float(cv)
            if "anchor" in b_dict and b_dict["anchor"] is not None:
                anc = str(b_dict["anchor"]).strip().lower()
                if anc not in _ALLOWED_CANVAS_ANCHORS:
                    raise ValueError(
                        f"Invalid anchor {b_dict['anchor']!r} in '{b_path}.anchor'; expected 'center' or 'top_left'."
                    )
                b_dict["anchor"] = "top_left" if anc in ("top_left", "top-left", "topleft") else "center"
            if b_dict.get("smiles"):
                if Chem.MolFromSmiles(str(b_dict["smiles"])) is None:
                    raise ValueError(f"Invalid SMILES in '{b_path}.smiles': {b_dict['smiles']!r}")
            if b_dict.get("generic_haworth") is not None:
                b_dict["generic_haworth"] = validate_generic_haworth_spec(
                    b_dict["generic_haworth"], path=f"{b_path}.generic_haworth"
                )
        if b_dict.get("scene") is not None:
            b_dict["scene"] = normalize_and_validate_scene(b_dict["scene"], path=f"{b_path}.scene")
        for nested_ik in ("intent", "display_intent"):
            if b_dict.get(nested_ik) is not None:
                b_dict[nested_ik] = normalize_and_validate_intent(
                    b_dict[nested_ik], path=f"{b_path}.{nested_ik}"
                )

    for list_key in ("blocks", "children"):
        if list_key in sc and sc[list_key] is not None:
            if not isinstance(sc[list_key], list):
                raise ValueError(f"Field '{path}.{list_key}' must be a list.")
            norm_list: List[Any] = []
            is_canvas_blocks = (kind == "canvas" and list_key == "blocks")
            for idx, blk in enumerate(sc[list_key]):
                if not isinstance(blk, dict):
                    raise ValueError(f"Entry '{path}.{list_key}[{idx}]' must be a dict.")
                b_path = f"{path}.{list_key}[{idx}]"
                if "children" in blk and "scene" not in blk:
                    allowed_nested = _SCENE_ALLOWED_KEYS | (_CANVAS_BLOCK_ALLOWED_KEYS if is_canvas_blocks else _SUBBLOCK_ALLOWED_KEYS)
                    reject_unknown_keys(blk, allowed_nested, b_path)
                    blk_n = normalize_and_validate_scene(
                        {k: v for k, v in blk.items() if k in _SCENE_ALLOWED_KEYS},
                        path=b_path,
                    )
                    extra_keys = (_CANVAS_BLOCK_ALLOWED_KEYS if is_canvas_blocks else _SUBBLOCK_ALLOWED_KEYS) - {"scene", "children"}
                    for k_extra in extra_keys:
                        if k_extra in blk:
                            blk_n[k_extra] = blk[k_extra]
                    _normalize_subblock_extras(blk_n, b_path, allow_canvas_fields=is_canvas_blocks)
                    norm_list.append(blk_n)
                else:
                    reject_unknown_keys(blk, _CANVAS_BLOCK_ALLOWED_KEYS if is_canvas_blocks else _SUBBLOCK_ALLOWED_KEYS, b_path)
                    blk_c = dict(blk)
                    _normalize_subblock_extras(blk_c, b_path, allow_canvas_fields=is_canvas_blocks)
                    norm_list.append(blk_c)
            sc[list_key] = norm_list

    if sc.get("stem") is not None:
        stem = sc["stem"]
        if not isinstance(stem, dict):
            raise ValueError(f"Field '{path}.stem' must be a dict.")
        reject_unknown_keys(stem, _SUBBLOCK_ALLOWED_KEYS, f"{path}.stem")
        stem = dict(stem)
        _normalize_subblock_extras(stem, f"{path}.stem")
        sc["stem"] = stem

    if sc.get("branches") is not None:
        if not isinstance(sc["branches"], list):
            raise ValueError(f"Field '{path}.branches' must be a list.")
        norm_branches: List[Any] = []
        for idx, br in enumerate(sc["branches"]):
            if not isinstance(br, dict):
                raise ValueError(f"Entry '{path}.branches[{idx}]' must be a dict.")
            br_path = f"{path}.branches[{idx}]"
            reject_unknown_keys(br, _BRANCH_ALLOWED_KEYS, br_path)
            br_c = dict(br)
            if isinstance(br_c.get("arrow"), dict):
                reject_unknown_keys(
                    br_c["arrow"],
                    _ARROW_ALLOWED_KEYS,
                    f"{br_path}.arrow",
                    special_hints={
                        "label": (
                            f"Unknown field '{br_path}.arrow.label': use 'reagent' (above arrow) and "
                            f"'condition' (below arrow); put reaction yield in 'scene.subtitles'."
                        ),
                        "yield": (
                            f"Unknown field '{br_path}.arrow.yield': use 'reagent' (above arrow) and "
                            f"'condition' (below arrow); put reaction yield in 'scene.subtitles'."
                        ),
                    },
                )
            _normalize_subblock_extras(br_c, br_path)
            norm_branches.append(br_c)
        sc["branches"] = norm_branches

    if sc.get("per_molecule_intents") is not None:
        if not isinstance(sc["per_molecule_intents"], list):
            raise ValueError(f"Field '{path}.per_molecule_intents' must be a list.")
        norm_pmis: List[Any] = []
        for idx, pmi in enumerate(sc["per_molecule_intents"]):
            if pmi is None:
                norm_pmis.append({})
                continue
            if not isinstance(pmi, dict):
                raise ValueError(f"Entry '{path}.per_molecule_intents[{idx}]' must be a dict.")
            norm_pmis.append(normalize_and_validate_intent(pmi, path=f"{path}.per_molecule_intents[{idx}]"))
        sc["per_molecule_intents"] = norm_pmis

    return sc


def normalize_and_validate_intent(data: Optional[Dict[str, Any]], *, path: str = "intent") -> Dict[str, Any]:
    """Normalize aliases and strictly validate a DisplayIntent dict."""
    if not data:
        return {}
    if not isinstance(data, dict):
        raise ValueError(f"Field '{path}' must be a dict.")
    reject_unknown_keys(
        data,
        _INTENT_ALLOWED_KEYS,
        path,
        special_hints={
            "title": f"Unknown field '{path}.title': put titles in 'scene.titles' (or top-level 'title').",
            "subtitle": f"Unknown field '{path}.subtitle': put subtitles in 'scene.subtitles' (or top-level 'subtitle').",
        },
    )
    out = dict(data)
    if "abbreviate" in out and out["abbreviate"] is not None:
        if not isinstance(out["abbreviate"], dict):
            raise ValueError(f"Field '{path}.abbreviate' must be a dict.")
        reject_unknown_keys(out["abbreviate"], _ABBREVIATE_ALLOWED_KEYS, f"{path}.abbreviate")
    if "style_overrides" in out and out["style_overrides"] is not None:
        out["style_overrides"] = _validate_style_overrides(out["style_overrides"], path=f"{path}.style_overrides")
    if "scaffolds" in out and out["scaffolds"] is not None:
        out["scaffolds"] = _validate_scaffolds_value(out["scaffolds"], path=f"{path}.scaffolds")
    if "alkyne_dir" in out and out["alkyne_dir"] is not None:
        out["alkyne_dir"] = _validate_alkyne_dir_value(out["alkyne_dir"], path=f"{path}.alkyne_dir")
    if "transform" in out and out["transform"] is not None:
        out["transform"] = _validate_transform_value(out["transform"], path=f"{path}.transform")
    if "fold_hint" in out and out["fold_hint"] is not None:
        out["fold_hint"] = _validate_fold_hint_value(out["fold_hint"], path=f"{path}.fold_hint")
    if "explicit_heteroatom_me" in out and out["explicit_heteroatom_me"] is not None:
        if not isinstance(out["explicit_heteroatom_me"], bool):
            raise ValueError(f"Field '{path}.explicit_heteroatom_me' must be a bool.")
    if "explicit_methyl" in out and out["explicit_methyl"] is not None:
        if not isinstance(out["explicit_methyl"], bool):
            raise ValueError(f"Field '{path}.explicit_methyl' must be a bool.")
        if out["explicit_methyl"] and not out.get("terminal_carbons"):
            out["terminal_carbons"] = "all_me"
    if "terminal_carbons" in out and out["terminal_carbons"] is not None:
        tc_val = str(out["terminal_carbons"]).strip().lower()
        if tc_val not in _ALLOWED_TERMINAL_CARBONS:
            raise ValueError(
                f"Invalid terminal_carbons {out['terminal_carbons']!r} in '{path}.terminal_carbons'; "
                f"expected one of {sorted(_ALLOWED_TERMINAL_CARBONS)}."
            )
        out["terminal_carbons"] = tc_val
    if "label_bond_compensation" in out and out["label_bond_compensation"] is not None:
        lbc_raw = out["label_bond_compensation"]
        if isinstance(lbc_raw, bool):
            out["label_bond_compensation"] = 0.12 if lbc_raw else 0.0
        elif isinstance(lbc_raw, (int, float)) and 0.0 <= float(lbc_raw) <= 0.25:
            out["label_bond_compensation"] = float(lbc_raw)
        else:
            raise ValueError(f"Field '{path}.label_bond_compensation' must be a bool or float in [0.0, 0.25].")
    if "abbreviate_exclude" in out and out["abbreviate_exclude"] is not None:
        raw_ex = out["abbreviate_exclude"]
        if isinstance(raw_ex, str):
            ex_list = [raw_ex]
        elif isinstance(raw_ex, (list, tuple, set)):
            ex_list = [str(x).strip() for x in raw_ex if str(x).strip()]
        else:
            raise ValueError(f"Field '{path}.abbreviate_exclude' must be a list of group names.")
        out["abbreviate_exclude"] = ex_list
        abbr_cur = dict(out.get("abbreviate") or {"auto_fold": True, "expand": [], "force_abbreviate": {}})
        exp_cur = list(abbr_cur.get("expand") or [])
        for x_ex in ex_list:
            if x_ex not in exp_cur:
                exp_cur.append(x_ex)
        abbr_cur["expand"] = exp_cur
        out["abbreviate"] = abbr_cur
    if "bond_styles" in out and out["bond_styles"] is not None:
        if not isinstance(out["bond_styles"], dict):
            raise ValueError(f"Field '{path}.bond_styles' must be a dict mapping site -> style.")
        bs_clean: Dict[str, str] = {}
        for bk_s, bv_s in out["bond_styles"].items():
            st_l = str(bv_s).strip().lower()
            if st_l not in _ALLOWED_INTENT_BOND_STYLES:
                raise ValueError(
                    f"Invalid bond style {bv_s!r} for '{path}.bond_styles.{bk_s}'; "
                    f"expected one of {sorted(_ALLOWED_INTENT_BOND_STYLES)}."
                )
            bs_clean[str(bk_s).strip()] = st_l
        out["bond_styles"] = bs_clean
    if "wavy_anomeric" in out and out["wavy_anomeric"] is not None:
        if not isinstance(out["wavy_anomeric"], bool):
            raise ValueError(f"Field '{path}.wavy_anomeric' must be a bool.")
        if out["wavy_anomeric"]:
            bs_m = dict(out.get("bond_styles") or {})
            bs_m.setdefault("C1", "wavy")
            out["bond_styles"] = bs_m
    if "face_toward" in out and out["face_toward"] is not None:
        out["face_toward"] = _validate_face_toward_value(out["face_toward"], path=f"{path}.face_toward")
    if "highlight_atoms" in out and out["highlight_atoms"] is not None:
        out["highlight_atoms"] = _validate_highlight_spec(out["highlight_atoms"], path=f"{path}.highlight_atoms")
    if "highlight_rings" in out and out["highlight_rings"] is not None:
        out["highlight_rings"] = _validate_highlight_spec(out["highlight_rings"], path=f"{path}.highlight_rings")
    if "inherit_pose" in out and out["inherit_pose"] is not None:
        if not isinstance(out["inherit_pose"], bool):
            raise ValueError(f"Field '{path}.inherit_pose' must be a bool.")
    if "hero_bond" in out and out["hero_bond"] is not None:
        out["hero_bond"] = _validate_hero_bond(out["hero_bond"], path=f"{path}.hero_bond")
    if "substituent_spheres" in out:
        out["substituent_spheres"] = _validate_substituent_spheres(
            out["substituent_spheres"], path=f"{path}.substituent_spheres"
        )
    if "markush_protect" in out and out["markush_protect"] is not None:
        out["markush_protect"] = _validate_markush_protect(
            out["markush_protect"], path=f"{path}.markush_protect"
        )
    _validate_bracket_fields(out, path=path)
    if "orientations" in out:
        out["orientations"] = _validate_orientations(out["orientations"], path=f"{path}.orientations")
    if "oxocarbenium_conformer" in out and out["oxocarbenium_conformer"] is not None:
        out["oxocarbenium_conformer"] = _validate_conformer_value(
            out["oxocarbenium_conformer"], path=f"{path}.oxocarbenium_conformer", oxocarbenium_only=False
        )
    if "conformer" in out and out["conformer"] is not None:
        out["conformer"] = _validate_conformer_value(
            out["conformer"], path=f"{path}.conformer", oxocarbenium_only=False
        )
    if out.get("conformer") is None and out.get("oxocarbenium_conformer") is not None:
        out["conformer"] = out["oxocarbenium_conformer"]
    if "scene" in out and out["scene"] is not None:
        out["scene"] = normalize_and_validate_scene(out["scene"], path=f"{path}.scene")
    if "style_pack" in out and out["style_pack"] is not None:
        scene_ref = out.get("scene")
        if not isinstance(scene_ref, dict):
            scene_ref = {"kind": "single", "per_row": 4, "arrows": []}
        out["style_pack"] = normalize_style_pack_value(str(out["style_pack"]), scene=scene_ref)
        if "slide_frame" in scene_ref and "scene" not in out:
            out["scene"] = scene_ref
    return out


@dataclass
class DisplayIntent:
    """Zero-coordinate Agent control surface over visual presentation (plus optional strong-model escape hatches)."""

    style_pack: str = "standard_acs"
    style_overrides: Optional[Dict[str, Any]] = None
    style_role: Optional[str] = None
    color: Optional[str] = None
    abbreviate: Dict[str, Any] = field(
        default_factory=lambda: {"auto_fold": True, "expand": [], "force_abbreviate": {}}
    )
    balls: List[Dict[str, Any]] = field(default_factory=list)
    substituent_spheres: List[Dict[str, Any]] = field(default_factory=list)
    markush_protect: Optional[Any] = None
    bracketed: Optional[bool] = None
    bracket: Optional[Any] = None
    bracket_charge: Optional[str] = None
    bracket_style: Optional[str] = None
    orientations: Dict[str, Any] = field(default_factory=dict)
    oxocarbenium_conformer: Optional[str] = None
    conformer: Optional[str] = None
    scaffolds: Optional[Any] = None
    alkyne_dir: Optional[str] = None
    transform: Optional[str] = None
    fold_hint: Optional[str] = None
    explicit_heteroatom_me: Optional[bool] = None
    explicit_methyl: Optional[bool] = None
    terminal_carbons: Optional[str] = None
    label_bond_compensation: Optional[float] = None
    abbreviate_exclude: Optional[List[str]] = None
    bond_styles: Optional[Dict[str, str]] = None
    wavy_anomeric: Optional[bool] = None
    layout_policy: Optional[str] = None
    highlights: List[Dict[str, Any]] = field(default_factory=list)
    highlight_atoms: Optional[Any] = None
    highlight_rings: Optional[Any] = None
    hero_bond: Optional[Any] = None
    flip_label: Optional[Any] = None
    annotations: List[Dict[str, Any]] = field(default_factory=list)
    face_toward: Any = field(default_factory=list)
    align_core: Optional[bool] = None
    inherit_pose: Optional[bool] = None
    scene: Dict[str, Any] = field(default_factory=lambda: {"kind": "single", "per_row": 4, "arrows": []})
    _pose_seed: Optional[Any] = field(default=None, repr=False, compare=False)

    def __post_init__(self) -> None:
        if self.conformer is None and self.oxocarbenium_conformer is not None:
            self.conformer = self.oxocarbenium_conformer
        if self.explicit_methyl and not self.terminal_carbons:
            self.terminal_carbons = "all_me"
        elif self.explicit_heteroatom_me and not self.terminal_carbons:
            self.terminal_carbons = "hetero_me"
        if self.wavy_anomeric:
            bs = dict(self.bond_styles or {})
            bs.setdefault("C1", "wavy")
            self.bond_styles = bs
        if self.abbreviate_exclude:
            abbr = dict(self.abbreviate or {"auto_fold": True, "expand": [], "force_abbreviate": {}})
            exp_l = list(abbr.get("expand") or [])
            for item_ex in self.abbreviate_exclude:
                if item_ex not in exp_l:
                    exp_l.append(item_ex)
            abbr["expand"] = exp_l
            self.abbreviate = abbr
        if self.explicit_heteroatom_me is not None:
            so = dict(self.style_overrides or {})
            so.setdefault("explicit_heteroatom_me", bool(self.explicit_heteroatom_me))
            self.style_overrides = so
        if self.terminal_carbons is not None:
            so = dict(self.style_overrides or {})
            so.setdefault("terminal_carbons", str(self.terminal_carbons))
            self.style_overrides = so
        if self.label_bond_compensation is not None:
            so = dict(self.style_overrides or {})
            so.setdefault("label_bond_compensation", float(self.label_bond_compensation))
            self.style_overrides = so

    @classmethod
    def from_dict(cls, data: Optional[Dict[str, Any]]) -> "DisplayIntent":
        if not data:
            return cls()
        clean = normalize_and_validate_intent(data)
        so_val = clean.get("style_overrides")
        ft_raw = clean.get("face_toward", [])
        if isinstance(ft_raw, list):
            ft_val: Any = list(ft_raw)
        elif isinstance(ft_raw, dict):
            ft_val = dict(ft_raw)
        else:
            ft_val = ft_raw
        ha_raw = clean.get("highlight_atoms")
        ha_val = dict(ha_raw) if isinstance(ha_raw, dict) else (list(ha_raw) if isinstance(ha_raw, list) else ha_raw)
        hr_raw = clean.get("highlight_rings")
        hr_val = dict(hr_raw) if isinstance(hr_raw, dict) else (list(hr_raw) if isinstance(hr_raw, list) else hr_raw)
        return cls(
            style_pack=str(clean.get("style_pack", "standard_acs")),
            style_overrides=dict(so_val) if isinstance(so_val, dict) else None,
            style_role=clean.get("style_role"),
            color=clean.get("color"),
            abbreviate=dict(clean.get("abbreviate", {"auto_fold": True, "expand": [], "force_abbreviate": {}})),
            balls=list(clean.get("balls", [])),
            substituent_spheres=list(clean.get("substituent_spheres", [])),
            markush_protect=clean.get("markush_protect"),
            bracketed=clean.get("bracketed"),
            bracket=clean.get("bracket"),
            bracket_charge=clean.get("bracket_charge"),
            bracket_style=clean.get("bracket_style"),
            orientations=dict(clean.get("orientations", {})),
            oxocarbenium_conformer=clean.get("oxocarbenium_conformer"),
            conformer=clean.get("conformer"),
            scaffolds=clean.get("scaffolds"),
            alkyne_dir=clean.get("alkyne_dir"),
            transform=clean.get("transform"),
            fold_hint=clean.get("fold_hint"),
            explicit_heteroatom_me=clean.get("explicit_heteroatom_me"),
            explicit_methyl=clean.get("explicit_methyl"),
            terminal_carbons=clean.get("terminal_carbons"),
            label_bond_compensation=clean.get("label_bond_compensation"),
            abbreviate_exclude=list(clean["abbreviate_exclude"]) if clean.get("abbreviate_exclude") is not None else None,
            bond_styles=dict(clean["bond_styles"]) if isinstance(clean.get("bond_styles"), dict) else None,
            wavy_anomeric=clean.get("wavy_anomeric"),
            layout_policy=clean.get("layout_policy"),
            highlights=list(clean.get("highlights", [])),
            highlight_atoms=ha_val,
            highlight_rings=hr_val,
            hero_bond=clean.get("hero_bond"),
            flip_label=clean.get("flip_label"),
            annotations=list(clean.get("annotations", [])),
            face_toward=ft_val,
            align_core=clean.get("align_core"),
            inherit_pose=clean.get("inherit_pose"),
            scene=dict(clean.get("scene", {"kind": "single", "per_row": 4, "arrows": []})),
        )


_BOND_ORDER_MAP = {
    1.0: Chem.BondType.SINGLE,
    1.5: Chem.BondType.AROMATIC,
    2.0: Chem.BondType.DOUBLE,
    3.0: Chem.BondType.TRIPLE,
}

_RDKIT_ORDER_MAP = {
    Chem.BondType.SINGLE: 1.0,
    Chem.BondType.AROMATIC: 1.5,
    Chem.BondType.DOUBLE: 2.0,
    Chem.BondType.TRIPLE: 3.0,
}


def ir_to_rdkit(ir: ChemIR) -> Tuple[Chem.Mol, Dict[str, int]]:
    """Convert ChemIR into a sanitized RDKit Mol with exact stereochemistry."""
    rw = Chem.RWMol()
    id_to_idx: Dict[str, int] = {}

    for a in ir.atoms:
        z = _element_z(a.element)
        atom = Chem.Atom(z)
        if a.charge:
            atom.SetFormalCharge(int(a.charge))
        if a.radical:
            atom.SetNumRadicalElectrons(int(a.radical))
        if a.isotope is not None:
            atom.SetIsotope(int(a.isotope))
        if a.explicit_h is not None:
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(int(a.explicit_h))
        atom.SetProp("_ir_id", a.id)
        idx = rw.AddAtom(atom)
        id_to_idx[a.id] = idx

    for b in ir.bonds:
        bt = _BOND_ORDER_MAP.get(float(b.order), Chem.BondType.SINGLE)
        if b.kind == "dative":
            bt = Chem.BondType.DATIVE
        rw.AddBond(id_to_idx[b.a], id_to_idx[b.b], bt)

    # First apply parity-based chiral tags if stored explicitly
    deferred_cip: List[StereoIR] = []
    double_bond_specs: List[Tuple[int, int, int, int, str]] = []
    for st in ir.stereo:
        if st.kind == "tetrahedral" and st.atoms:
            cid = st.atoms[0]
            if cid not in id_to_idx:
                continue
            parity = st.params.get("parity")
            nbr_order = st.params.get("nbr_order")
            if parity in ("CW", "CCW"):
                # Match bond order on the atom in RWMol; if nbr_order matches current RDKit bond order,
                # direct tag applies; otherwise adjust by permutation parity!
                cidx = id_to_idx[cid]
                atom = rw.GetAtomWithIdx(cidx)
                actual_nbrs = [
                    b.GetOtherAtom(atom).GetIdx() for b in atom.GetBonds()
                ]
                tag = Chem.ChiralType.CHI_TETRAHEDRAL_CW if parity == "CW" else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                if nbr_order and len(nbr_order) == len(actual_nbrs):
                    mapped_order = [id_to_idx[nid] for nid in nbr_order if nid in id_to_idx]
                    if set(mapped_order) == set(actual_nbrs) and len(mapped_order) == len(actual_nbrs):
                        if _perm_parity(mapped_order, actual_nbrs) % 2 == 1:
                            tag = (
                                Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                                if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW
                                else Chem.ChiralType.CHI_TETRAHEDRAL_CW
                            )
                atom.SetChiralTag(tag)
            elif st.value in ("R", "S"):
                deferred_cip.append(st)
        elif st.kind == "double_bond" and len(st.atoms) >= 4:
            # atoms: [a1, db1, db2, a2]
            a1, d1, d2, a2 = [id_to_idx[x] for x in st.atoms[:4]]
            bond = rw.GetBondBetweenAtoms(d1, d2)
            if bond is not None and st.value in ("E", "Z"):
                bond.SetStereoAtoms(a1, a2)
                b1 = rw.GetBondBetweenAtoms(a1, d1)
                b2 = rw.GetBondBetweenAtoms(d2, a2)
                if b1 is not None and b2 is not None:
                    b1.SetBondDir(
                        Chem.BondDir.ENDUPRIGHT if b1.GetBeginAtomIdx() == a1 else Chem.BondDir.ENDDOWNRIGHT
                    )
                    want_trans = st.value == "E"
                    b2.SetBondDir(
                        (Chem.BondDir.ENDUPRIGHT if b2.GetBeginAtomIdx() == d2 else Chem.BondDir.ENDDOWNRIGHT)
                        if want_trans
                        else (Chem.BondDir.ENDDOWNRIGHT if b2.GetBeginAtomIdx() == d2 else Chem.BondDir.ENDUPRIGHT)
                    )
                    double_bond_specs.append((a1, d1, d2, a2, st.value))

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)

    # Resolve any purely-CIP-specified tetrahedral stereocenters deterministically
    if deferred_cip:
        for st in deferred_cip:
            cidx = id_to_idx[st.atoms[0]]
            atom = mol.GetAtomWithIdx(cidx)
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        for _ in range(3):
            cip_map = dict(Chem.FindMolChiralCenters(mol, force=True, includeUnassigned=True, includeCIP=True))
            changed = False
            for st in deferred_cip:
                cidx = id_to_idx[st.atoms[0]]
                got = cip_map.get(cidx, "?")
                if got in ("R", "S") and got != st.value:
                    atom = mol.GetAtomWithIdx(cidx)
                    atom.InvertChirality()
                    changed = True
            if not changed:
                break
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    else:
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    # Ensure each explicit E/Z double bond matches target CIP descriptor after AssignStereochemistry
    if double_bond_specs:
        flipped = False
        for a1, d1, d2, a2, target_ez in double_bond_specs:
            db = mol.GetBondBetweenAtoms(d1, d2)
            if db is None:
                continue
            want = Chem.BondStereo.STEREOE if target_ez == "E" else Chem.BondStereo.STEREOZ
            opp = Chem.BondStereo.STEREOZ if target_ez == "E" else Chem.BondStereo.STEREOE
            if db.GetStereo() == opp:
                b2 = mol.GetBondBetweenAtoms(d2, a2)
                if b2 is not None:
                    b2.SetBondDir(
                        Chem.BondDir.ENDDOWNRIGHT
                        if b2.GetBondDir() == Chem.BondDir.ENDUPRIGHT
                        else Chem.BondDir.ENDUPRIGHT
                    )
                    flipped = True
        if flipped:
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    return mol, id_to_idx


def _perm_parity(src: List[int], dst: List[int]) -> int:
    pos = {v: i for i, v in enumerate(dst)}
    arr = [pos[x] for x in src]
    inv = 0
    for i in range(len(arr)):
        for j in range(i + 1, len(arr)):
            if arr[i] > arr[j]:
                inv += 1
    return inv


_ADAMANTANE_CAGE_QUERY: Optional[Chem.Mol] = None


def _strip_redundant_adamantane_bridgehead_stereo(mol: Chem.Mol) -> bool:
    """Clear redundant non-stereogenic @/@@ tags on achiral adamantane bridgehead carbons.

    PubChem / ChemDraw SMILES exports often attach arbitrary or 3D-inconsistent @/@@ tags to
    bridgehead carbons of achiral 1-substituted adamantanes (e.g. 1-adamantanol, 1-adamantyl
    glycosides). RDKit's legacy AssignStereochemistry(cleanIt=True) does not strip these
    cage-dependent bridgehead tags even though FindMolChiralCenters(includeUnassigned=False)
    confirms none of them are true stereocenters; leaving them in causes impossible 3D chiral
    constraints (hanging ETKDG embedding) and spurious InChIKey stereo layers.
    """
    global _ADAMANTANE_CAGE_QUERY
    if _ADAMANTANE_CAGE_QUERY is None:
        _ADAMANTANE_CAGE_QUERY = Chem.MolFromSmarts(
            "[#6]12[#6][#6]3[#6][#6]([#6]1)[#6][#6]([#6]2)[#6]3"
        )
    if _ADAMANTANE_CAGE_QUERY is None or not mol.HasSubstructMatch(_ADAMANTANE_CAGE_QUERY):
        return False

    true_chiral = {
        idx
        for idx, _ in Chem.FindMolChiralCenters(mol, force=True, includeUnassigned=False)
    }
    cleared = False
    for hit in mol.GetSubstructMatches(_ADAMANTANE_CAGE_QUERY):
        bhs = (hit[0], hit[2], hit[4], hit[7])
        meths = (hit[1], hit[3], hit[5], hit[6], hit[8], hit[9])
        # Preserve bridgehead relative stereo on diastereomeric substituted-methylene cages (e.g. 2,4-cis/trans)
        if any(
            mol.GetAtomWithIdx(mi).GetChiralTag()
            in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
            for mi in meths
        ):
            continue
        for bi in bhs:
            if bi not in true_chiral:
                atom = mol.GetAtomWithIdx(bi)
                if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
                    atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                    cleared = True
    if cleared:
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return cleared


def canonicalize_cyclic_oxocarbenium_rdkit(mol: Chem.Mol) -> Chem.Mol:
    """Invariant A: canonicalize 5/6-ring cyclic alpha-oxy carbocations [C+]-O -> C=[O+].

    Converts a cyclic ether carbocation where a 3-coordinate sp2 C+ (+1, 0 radicals, single-bonded
    inside a 5- or 6-membered ring) is adjacent to a neutral 2-valent ring oxygen O (charge 0,
    0 H, 2 single bonds) into its canonical oxocarbenium resonance form C=[O+] without ever
    triggering AtomValenceException. Returns a sanitized Mol (unchanged if no match).
    """
    try:
        ring_info = mol.GetRingInfo()
        atom_rings = ring_info.AtomRings()
    except Exception:
        return mol
    if not atom_rings:
        return mol

    pairs: List[Tuple[int, int]] = []
    used_atoms: Set[int] = set()
    for ring in atom_rings:
        rlen = len(ring)
        if rlen not in (5, 6):
            continue
        rset = set(ring)
        for idx_in_r, c_idx in enumerate(ring):
            if c_idx in used_atoms:
                continue
            c_at = mol.GetAtomWithIdx(c_idx)
            if (
                c_at.GetAtomicNum() != 6
                or c_at.GetFormalCharge() != 1
                or c_at.GetNumRadicalElectrons() != 0
            ):
                continue
            # Require sp2 carbocation (all incident bonds single, total valence 3)
            if any(b.GetBondType() != Chem.BondType.SINGLE for b in c_at.GetBonds()):
                continue
            if c_at.GetTotalDegree() != 3:
                continue
            # Look for adjacent neutral 2-valent ring oxygen inside this 5/6-membered ring
            o_cand: Optional[int] = None
            for nb_pos in ((idx_in_r - 1) % rlen, (idx_in_r + 1) % rlen):
                o_idx = ring[nb_pos]
                if o_idx in used_atoms:
                    continue
                o_at = mol.GetAtomWithIdx(o_idx)
                if (
                    o_at.GetAtomicNum() != 8
                    or o_at.GetFormalCharge() != 0
                    or o_at.GetNumRadicalElectrons() != 0
                    or o_at.GetTotalNumHs() != 0
                    or o_at.GetDegree() != 2
                ):
                    continue
                if any(b.GetBondType() != Chem.BondType.SINGLE for b in o_at.GetBonds()):
                    continue
                bd = mol.GetBondBetweenAtoms(c_idx, o_idx)
                if bd is not None and bd.GetBondType() == Chem.BondType.SINGLE:
                    # Prefer ring oxygen whose other neighbor is also in this ring
                    other_nbs = [b.GetOtherAtomIdx(o_idx) for b in o_at.GetBonds()]
                    if all(nx in rset for nx in other_nbs):
                        o_cand = o_idx
                        break
            if o_cand is not None:
                pairs.append((c_idx, o_cand))
                used_atoms.add(c_idx)
                used_atoms.add(o_cand)

    if not pairs:
        return mol

    rw = Chem.RWMol(mol)
    for c_idx, o_idx in pairs:
        c_at = rw.GetAtomWithIdx(c_idx)
        o_at = rw.GetAtomWithIdx(o_idx)
        bd = rw.GetBondBetweenAtoms(c_idx, o_idx)
        if bd is None:
            continue
        c_at.SetFormalCharge(0)
        c_at.SetNoImplicit(False)
        c_at.SetNumExplicitHs(0)
        c_at.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        o_at.SetFormalCharge(1)
        o_at.SetNoImplicit(False)
        o_at.SetNumExplicitHs(0)
        bd.SetBondType(Chem.BondType.DOUBLE)
        bd.SetIsAromatic(False)
    cand = rw.GetMol()
    try:
        Chem.SanitizeMol(cand)
        return cand
    except Exception:
        return mol


def ir_from_rdkit(mol: Chem.Mol, prefix: str = "a") -> ChemIR:
    """Convert an RDKit Mol (with hydrogens already normalized as desired) into ChemIR."""
    m = Chem.Mol(mol)
    Chem.SanitizeMol(m)
    try:
        Chem.Kekulize(m, clearAromaticFlags=True)
    except Exception:
        pass
    m = canonicalize_cyclic_oxocarbenium_rdkit(m)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    _strip_redundant_adamantane_bridgehead_stereo(m)

    atoms: List[AtomIR] = []
    idx_to_id: Dict[int, str] = {}
    for atom in m.GetAtoms():
        idx = atom.GetIdx()
        aid = f"{prefix}{idx + 1}"
        idx_to_id[idx] = aid
        amap = int(atom.GetAtomMapNum() or 0)
        atom_role: Optional[str] = f"map:{amap}" if amap > 0 else None
        # Bracketed mapped neutral carbons like [CH3:1] or [CH2:2] use brackets solely to carry
        # the SMILES atom-map anchor; keep implicit H rendering unless charge/radical/isotope is present.
        if (
            amap > 0
            and atom.GetAtomicNum() == 6
            and atom.GetFormalCharge() == 0
            and atom.GetNumRadicalElectrons() == 0
            and atom.GetIsotope() == 0
        ):
            exp_h = None
        else:
            exp_h = atom.GetTotalNumHs() if atom.GetNoImplicit() else None
        atom_lbl: Optional[str] = None
        if atom.GetAtomicNum() == 0:
            if atom.HasProp("atomLabel"):
                atom_lbl = str(atom.GetProp("atomLabel")).strip() or None
            elif atom.HasProp("dummyLabel"):
                dl = str(atom.GetProp("dummyLabel")).strip()
                if dl and dl != "*":
                    atom_lbl = dl
        atoms.append(
            AtomIR(
                id=aid,
                element=atom.GetSymbol(),
                charge=atom.GetFormalCharge(),
                radical=atom.GetNumRadicalElectrons(),
                isotope=atom.GetIsotope() or None,
                explicit_h=exp_h,
                label=atom_lbl,
                role=atom_role,
            )
        )

    bonds: List[BondIR] = []
    for bidx, bond in enumerate(m.GetBonds()):
        order = _RDKIT_ORDER_MAP.get(bond.GetBondType(), 1.0)
        kind = "dative" if bond.GetBondType() == Chem.BondType.DATIVE else "covalent"
        bonds.append(
            BondIR(
                id=f"{prefix}_b{bidx + 1}",
                a=idx_to_id[bond.GetBeginAtomIdx()],
                b=idx_to_id[bond.GetEndAtomIdx()],
                kind=kind,
                order=order,
            )
        )

    cip_map = dict(Chem.FindMolChiralCenters(m, force=True, includeUnassigned=True, includeCIP=True))
    stereo: List[StereoIR] = []
    for atom in m.GetAtoms():
        idx = atom.GetIdx()
        tag = atom.GetChiralTag()
        if idx in cip_map or tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            nbr_ids = [idx_to_id[b.GetOtherAtom(atom).GetIdx()] for b in atom.GetBonds()]
            val = cip_map.get(idx, "unspecified")
            parity = None
            if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
                parity = "CW"
            elif tag == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
                parity = "CCW"
            stereo.append(
                StereoIR(
                    kind="tetrahedral",
                    atoms=[idx_to_id[idx], *nbr_ids],
                    value=val,
                    source="explicit" if val in ("R", "S") else "unspecified",
                    params={"parity": parity, "nbr_order": nbr_ids} if parity else {},
                )
            )

    for bond in m.GetBonds():
        bs = bond.GetStereo()
        if bs in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
            sat = list(bond.GetStereoAtoms())
            if len(sat) == 2:
                stereo.append(
                    StereoIR(
                        kind="double_bond",
                        atoms=[
                            idx_to_id[sat[0]],
                            idx_to_id[bond.GetBeginAtomIdx()],
                            idx_to_id[bond.GetEndAtomIdx()],
                            idx_to_id[sat[1]],
                        ],
                        value="E" if bs == Chem.BondStereo.STEREOE else "Z",
                        source="explicit",
                    )
                )

    ir = ChemIR(atoms=atoms, bonds=bonds, stereo=stereo)
    verify_ir(ir)
    return ir


def ir_from_smiles(smiles: str, prefix: str = "a") -> ChemIR:
    """Parse an isomeric SMILES string into verified ChemIR."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles!r}")
    ir = ir_from_rdkit(mol, prefix=prefix)
    ir.provenance = {"source": "smiles", "smiles": smiles}
    return ir


def verify_ir(ir: ChemIR) -> Dict[str, Any]:
    """Verify structural validity and compute formula, HRMS masses, InChIKey, and CIP table."""
    issues = list(ir.issues)
    if ir.has_non_closed_shell_features():
        formula_counts: Dict[str, int] = {}
        for a in ir.atoms:
            formula_counts[a.element] = formula_counts.get(a.element, 0) + 1
        ir.identity = {
            "mode": "non_closed_shell",
            "atom_counts": formula_counts,
            "net_charge": sum(a.charge for a in ir.atoms),
            "total_radicals": sum(a.radical for a in ir.atoms),
        }
        return {
            "ok": not any(i.get("level") == "error" for i in issues),
            "identity": ir.identity,
            "chiral_table": [],
            "issues": issues,
        }

    try:
        mol, id_to_idx = ir_to_rdkit(ir)
    except Exception as exc:
        issues.append({"level": "error", "code": "RDKIT_SANITIZE_FAIL", "detail": str(exc)})
        return {"ok": False, "identity": {}, "chiral_table": [], "issues": issues}

    idx_to_id = {v: k for k, v in id_to_idx.items()}
    formula = rdMolDescriptors.CalcMolFormula(mol)
    exact_mass = float(Descriptors.ExactMolWt(mol))
    smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    inchikey = Chem.MolToInchiKey(mol)
    ring_count = rdMolDescriptors.CalcNumRings(mol)
    centers = Chem.FindMolChiralCenters(mol, force=True, includeUnassigned=True, includeCIP=True)
    chiral_table = [{"atom_id": idx_to_id[idx], "cip": val} for idx, val in centers]
    unassigned = [c["atom_id"] for c in chiral_table if c["cip"] == "?"]
    if unassigned:
        issues.append(
            {
                "level": "warning",
                "code": "UNASSIGNED_STEREOCENTER",
                "detail": f"Chiral centers without defined stereo: {unassigned}",
                "atoms": unassigned,
            }
        )

    ir.identity = {
        "mode": "closed_shell",
        "formula": formula,
        "exact_mass": round(exact_mass, 6),
        "mh_plus": round(exact_mass + PROTON_MASS, 5),
        "mna_plus": round(exact_mass + NA_ION_MASS, 5),
        "inchikey": inchikey,
        "smiles": smiles,
        "rings": ring_count,
        "stereo_complete": len(unassigned) == 0,
        "chiral_centers": chiral_table,
    }
    return {
        "ok": not any(i.get("level") == "error" for i in issues),
        "identity": ir.identity,
        "chiral_table": chiral_table,
        "issues": issues,
    }


def ir_apply_protect_oh(
    ir: ChemIR,
    pg: str,
    *,
    keep_atom_ids: Optional[Set[str]] = None,
) -> ChemIR:
    """Cap all terminal free -OH groups in a ChemIR with a protecting group or generic symbol (e.g. 'R', 'PG', 'TES').

    Attaches a dummy atom `[* label=core_pg]` to each degree-1 neutral single-bonded hydroxyl oxygen on carbon.
    Native `fold_superatoms` then folds `O-[* label=X]` into reversible `OX`/`XO` fragments (e.g. `OR`/`RO`,
    `OPG`/`PGO`, `OTES`/`TESO`) with full layout collision awareness and Gate 1 compatibility on monomers and oligosaccharides.
    """
    raw_pg = str(pg or "").strip()
    if not raw_pg:
        return ir
    core_pg = raw_pg[1:] if (len(raw_pg) >= 2 and raw_pg[0] == "O" and raw_pg[1].isupper()) else raw_pg
    if not core_pg:
        return ir

    keep_set = set(keep_atom_ids or ())
    amap = {a.id: a for a in ir.atoms}
    adj_b: Dict[str, List[Tuple[str, BondIR]]] = {a.id: [] for a in ir.atoms}
    for b in ir.bonds:
        if b.a in adj_b and b.b in adj_b:
            adj_b[b.a].append((b.b, b))
            adj_b[b.b].append((b.a, b))

    new_atoms = list(ir.atoms)
    new_bonds = list(ir.bonds)
    existing_aids = {a.id for a in new_atoms}
    existing_bids = {b.id for b in new_bonds}
    next_a_idx = len(new_atoms) + 1
    next_b_idx = len(new_bonds) + 1
    capped = 0

    for a in ir.atoms:
        if (
            a.element != "O"
            or a.charge != 0
            or a.radical != 0
            or a.label
            or a.id in keep_set
        ):
            continue
        inc = adj_b.get(a.id, [])
        if len(inc) != 1:
            continue
        par_id, bd = inc[0]
        if par_id in keep_set:
            continue
        if bd.kind != "covalent" or abs(float(bd.order or 1.0) - 1.0) > 0.15:
            continue
        par_a = amap.get(par_id)
        if par_a is None or par_a.element != "C":
            continue
        while f"a_pg_{next_a_idx}" in existing_aids:
            next_a_idx += 1
        while f"b_pg_{next_b_idx}" in existing_bids:
            next_b_idx += 1
        dum_id = f"a_pg_{next_a_idx}"
        bnd_id = f"b_pg_{next_b_idx}"
        existing_aids.add(dum_id)
        existing_bids.add(bnd_id)
        next_a_idx += 1
        next_b_idx += 1
        new_atoms.append(AtomIR(id=dum_id, element="*", label=core_pg))
        new_bonds.append(BondIR(id=bnd_id, a=a.id, b=dum_id, order=1.0))
        capped += 1

    if capped == 0:
        return ir

    # Clear explicit_h on newly etherified oxygens and drop stale closed-shell SMILES/InChIKey
    ether_o_ids = {b.a for b in new_bonds[len(ir.bonds):]}
    clean_atoms = [
        AtomIR(
            id=a.id,
            element=a.element,
            charge=a.charge,
            radical=a.radical,
            isotope=a.isotope,
            explicit_h=(0 if a.id in ether_o_ids else a.explicit_h),
            label=a.label,
            role=a.role,
            x=a.x,
            y=a.y,
        )
        for a in new_atoms
    ]
    new_ident = {k: v for k, v in (ir.identity or {}).items() if k in ("id", "name")}
    out_ir = ChemIR(
        atoms=clean_atoms,
        bonds=new_bonds,
        stereo=list(ir.stereo),
        groups=list(ir.groups),
        motifs=list(ir.motifs),
        identity=new_ident,
        issues=list(ir.issues),
        provenance=dict(ir.provenance),
    )
    verify_ir(out_ir)
    return out_ir


def ir_clear_anomeric_stereo(ir: ChemIR) -> ChemIR:
    """Clear tetrahedral stereochemistry on pyranose/furanose C1 anomeric center(s) for α/β wavy mixtures.

    Preserves all other ring stereocenters (C2–C5) and recomputes canonical IR identity so Gate 1,
    scaffold layout, and CDXML Wavy output remain 100% chemically truthful and consistent.
    """
    try:
        from ..scaffolds import default_scaffold_registry
        hits = default_scaffold_registry().match_all(ir)
    except Exception:
        hits = []
    c1_ids: Set[str] = {
        sm.atom_map["C1"]
        for _, sm in hits
        if sm.plugin_name in ("pyranose", "furanose") and "C1" in sm.atom_map
    }
    if not c1_ids:
        return ir
    new_stereo = [
        s for s in (ir.stereo or ())
        if not (s.kind == "tetrahedral" and s.atoms and s.atoms[0] in c1_ids)
    ]
    if len(new_stereo) == len(ir.stereo or ()):
        return ir
    new_ident = {k: v for k, v in (ir.identity or {}).items() if k in ("id", "name")}
    out_ir = ChemIR(
        atoms=list(ir.atoms),
        bonds=list(ir.bonds),
        stereo=new_stereo,
        groups=list(ir.groups),
        motifs=list(ir.motifs),
        identity=new_ident,
        issues=list(ir.issues),
        provenance=dict(ir.provenance),
    )
    verify_ir(out_ir)
    return out_ir
