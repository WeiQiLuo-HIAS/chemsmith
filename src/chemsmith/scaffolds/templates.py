"""Unified declarative ring projection templates shared across layout, 3D lift, and geometry validation."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple


@dataclass(frozen=True)
class RingTemplate:
    """Declarative 2D ring projection template in BondLength units (y-down)."""

    name: str
    ring_size: int
    role_order: Tuple[str, ...]
    coords: Dict[str, Tuple[float, float]]
    bold_edges: Tuple[Tuple[str, str], ...] = ()
    wedge_edges: Tuple[Tuple[str, str], ...] = ()
    notes: str = ""

    @property
    def vertices(self) -> Tuple[Tuple[float, float], ...]:
        return tuple(self.coords[r] for r in self.role_order)


def _xflip_coords(coords: Dict[str, Tuple[float, float]]) -> Dict[str, Tuple[float, float]]:
    return {k: (x, -y) for k, (x, y) in coords.items()}


_CHAIR_4C1_COORDS: Dict[str, Tuple[float, float]] = {
    "C4": (-1.2145, -0.4688),
    "C3": (-0.7145, +0.4688),
    "C2": (+0.2530, +0.2153),
    "C1": (+1.2145, +0.4688),
    "O5": (+0.7145, -0.4688),
    "C5": (-0.2530, -0.2153),
}

_CHAIR_1C4_COORDS: Dict[str, Tuple[float, float]] = {
    "C4": (-1.2145, +0.4688),
    "C3": (-0.2530, +0.2153),
    "C2": (+0.7145, +0.4688),
    "C1": (+1.2145, -0.4688),
    "O5": (+0.2530, -0.2153),
    "C5": (-0.7145, -0.4688),
}

_HALF_CHAIR_4H5_COORDS: Dict[str, Tuple[float, float]] = {
    # Authentic 60-deg-sidewall pyranosyl 4H5 half-chair (W = 2.4290 BL matching CHAIR_4C1, H = 1.1301 BL, all 6 edges = 1.0000 BL).
    "C4": (-1.2145, -0.5651),
    "C5": (-0.2500, -0.3010),
    "O5": (+0.7145, -0.5651),
    "C1": (+1.2145, +0.3010),
    "C2": (+0.2500, +0.5651),
    "C3": (-0.7145, +0.3010),
}

_HALF_CHAIR_5H4_COORDS: Dict[str, Tuple[float, float]] = {
    # Exact 60-deg-sidewall L-series 5H4 half-chair mirror (W = 2.4290 BL, H = 1.1301 BL, all 6 edges = 1.0000 BL, O5 top-center).
    "C4": (-1.2145, +0.5651),
    "C5": (-0.7145, -0.3010),
    "O5": (+0.2500, -0.5651),
    "C1": (+1.2145, -0.3010),
    "C2": (+0.7145, +0.5651),
    "C3": (-0.2500, +0.3010),
}

_OXO_HALF_CHAIR_4H3_COORDS: Dict[str, Tuple[float, float]] = {
    # Authentic 60-deg-sidewall pyranosyl 4H3 oxocarbenium half-chair
    # (W = 2.4290 BL matching CHAIR_4C1, H = 1.1301 BL, all 6 ring edges = 1.0000 BL,
    # C4->C3 WedgeBegin, C3-C2 Bold, C2->C1 WedgeEnd, O5=C1 inner double bond).
    "C4": (-1.2145, -0.5651),
    "C5": (-0.2500, -0.3010),
    "O5": (+0.7145, -0.5651),
    "C1": (+1.2145, +0.3010),
    "C2": (+0.2500, +0.5651),
    "C3": (-0.7145, +0.3010),
}

_OXO_HALF_CHAIR_3H4_COORDS: Dict[str, Tuple[float, float]] = {
    # Exact 60-deg-sidewall L-series 3H4 oxocarbenium half-chair mirror (W = 2.4290 BL, H = 1.1301 BL, all 6 edges = 1.0000 BL, O5 top-center).
    "C4": (-1.2145, +0.5651),
    "C5": (-0.7145, -0.3010),
    "O5": (+0.2500, -0.5651),
    "C1": (+1.2145, -0.3010),
    "C2": (+0.7145, +0.5651),
    "C3": (-0.2500, +0.3010),
}

_HAWORTH_FURANOSE_COORDS: Dict[str, Tuple[float, float]] = {
    "O4": (0.0000, -0.6362),
    "C1": (+1.3570, -0.1342),
    "C2": (+0.8408, +0.4523),
    "C3": (-0.8408, +0.4523),
    "C4": (-1.3570, -0.1342),
}

_HAWORTH_FURANOSE_LEFT_COORDS: Dict[str, Tuple[float, float]] = {
    "O4": (0.0000, -0.6362),
    "C1": (-1.3570, -0.1342),
    "C2": (-0.8408, +0.4523),
    "C3": (+0.8408, +0.4523),
    "C4": (+1.3570, -0.1342),
}

_FURANOSE_OXO_E3_COORDS: Dict[str, Tuple[float, float]] = {
    # Canonical furanosyl E3 envelope oxocarbenium (C4-O4+=C1-C2 planar perspective, C3 down-flap,
    # C4-C3 WedgeBegin, C3-C2 Bold, C2-C1 plain — all 5 edges in 0.86-1.10 BL).
    "O4": (0.0000, -0.6000),
    "C1": (+0.9600, -0.1800),
    "C2": (+0.5600, +0.5800),
    "C3": (-0.5400, +0.6600),
    "C4": (-0.9800, -0.1600),
}

_FURANOSE_OXO_E3_LEFT_COORDS: Dict[str, Tuple[float, float]] = {
    k: (-x, y) for k, (x, y) in _FURANOSE_OXO_E3_COORDS.items()
}

_FURANOSE_OXO_3E_COORDS: Dict[str, Tuple[float, float]] = {
    # Canonical furanosyl 3E envelope oxocarbenium (C4-O4+=C1-C2 planar perspective, C3 up-flap,
    # C4-C3 WedgeBegin, C3-C2 Bold, C2-C1 plain — all 5 edges in 0.85-1.10 BL).
    "O4": (+0.0200, -0.5800),
    "C1": (+0.9800, -0.1400),
    "C2": (+0.5800, +0.6400),
    "C3": (-0.5000, +0.4400),
    "C4": (-0.9800, -0.2600),
}

_FURANOSE_OXO_3E_LEFT_COORDS: Dict[str, Tuple[float, float]] = {
    k: (-x, y) for k, (x, y) in _FURANOSE_OXO_3E_COORDS.items()
}

_FURANOSE_OXO_BICYCLIC_330_COORDS: Dict[str, Tuple[float, float]] = {
    # Bicyclic [3.3.0] side-view folded furanose envelope for cis-2,3-acetal oxocarbenium ions.
    "O4": (0.0000, -0.1800),
    "C1": (+1.2600, +0.0400),
    "C2": (+0.7200, +0.4600),
    "C3": (-0.7200, +0.4600),
    "C4": (-1.2600, +0.0400),
}

_PYR_ROLES = ("O5", "C1", "C2", "C3", "C4", "C5")
_FUR_ROLES = ("O4", "C1", "C2", "C3", "C4")

CHAIR_4C1 = RingTemplate(
    name="chair_4C1",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_CHAIR_4C1_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"), ("C1", "C2")),
    notes="Standard horizontal symmetric 4C1 pyranose chair",
)
CHAIR_1C4 = RingTemplate(
    name="chair_1C4",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_CHAIR_1C4_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"), ("C1", "C2")),
    notes="Standard horizontal symmetric 1C4 / 2C5 pyranose chair",
)
CHAIR_4C1_XFLIP = RingTemplate(
    name="chair_4C1_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_CHAIR_4C1_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated 4C1 chair view (O5 bottom-right)",
)
CHAIR_1C4_XFLIP = RingTemplate(
    name="chair_1C4_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_CHAIR_1C4_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated 1C4 chair view",
)

HALF_CHAIR_4H5 = RingTemplate(
    name="half_chair_4H5",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_HALF_CHAIR_4H5_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"),),
    notes="Endo-glycal C1=C2 4H5 half-chair",
)
HALF_CHAIR_5H4 = RingTemplate(
    name="half_chair_5H4",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_HALF_CHAIR_5H4_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"),),
    notes="Endo-glycal C1=C2 5H4 half-chair",
)
HALF_CHAIR_4H5_XFLIP = RingTemplate(
    name="half_chair_4H5_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_HALF_CHAIR_4H5_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated 4H5 half-chair",
)
HALF_CHAIR_5H4_XFLIP = RingTemplate(
    name="half_chair_5H4_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_HALF_CHAIR_5H4_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated 5H4 half-chair",
)

OXO_HALF_CHAIR_4H3 = RingTemplate(
    name="oxo_half_chair_4H3",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_OXO_HALF_CHAIR_4H3_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"), ("C1", "C2")),
    notes="Oxocarbenium C1=[O+]5 4H3 half-chair (60-deg sidewall, preserves C2 axial-up parity)",
)
OXO_HALF_CHAIR_3H4 = RingTemplate(
    name="oxo_half_chair_3H4",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_OXO_HALF_CHAIR_3H4_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"), ("C1", "C2")),
    notes="Oxocarbenium C1=[O+]5 3H4 half-chair (60-deg sidewall)",
)
OXO_HALF_CHAIR_4H3_XFLIP = RingTemplate(
    name="oxo_half_chair_4H3_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_OXO_HALF_CHAIR_4H3_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated oxocarbenium 4H3 half-chair",
)
OXO_HALF_CHAIR_3H4_XFLIP = RingTemplate(
    name="oxo_half_chair_3H4_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_OXO_HALF_CHAIR_3H4_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated oxocarbenium 3H4 half-chair",
)

FURANOSE_HAWORTH = RingTemplate(
    name="furanose_haworth",
    ring_size=5,
    role_order=_FUR_ROLES,
    coords=_HAWORTH_FURANOSE_COORDS,
    bold_edges=(("C3", "C2"),),
    wedge_edges=(("C4", "C3"), ("C1", "C2")),
    notes="Standard right-anomer Haworth furanose pentagon",
)
FURANOSE_HAWORTH_LEFT = RingTemplate(
    name="furanose_haworth_left",
    ring_size=5,
    role_order=_FUR_ROLES,
    coords=_HAWORTH_FURANOSE_LEFT_COORDS,
    bold_edges=(("C3", "C2"),),
    wedge_edges=(("C4", "C3"), ("C1", "C2")),
    notes="Left-anomer Haworth furanose pentagon (180-deg Z-rotated)",
)
FURANOSE_OXO_E3 = RingTemplate(
    name="furanose_oxo_E3",
    ring_size=5,
    role_order=_FUR_ROLES,
    coords=_FURANOSE_OXO_E3_COORDS,
    bold_edges=(("C3", "C2"),),
    wedge_edges=(("C4", "C3"),),
    notes="Standard right-anomer furanosyl E3 oxocarbenium envelope (C4-O4+=C1-C2 planar, C3 down-flap, plain C2-C1)",
)
FURANOSE_OXO_E3_LEFT = RingTemplate(
    name="furanose_oxo_E3_left",
    ring_size=5,
    role_order=_FUR_ROLES,
    coords=_FURANOSE_OXO_E3_LEFT_COORDS,
    bold_edges=(("C3", "C2"),),
    wedge_edges=(("C4", "C3"),),
    notes="Left-anomer furanosyl E3 oxocarbenium envelope",
)
FURANOSE_OXO_3E = RingTemplate(
    name="furanose_oxo_3E",
    ring_size=5,
    role_order=_FUR_ROLES,
    coords=_FURANOSE_OXO_3E_COORDS,
    bold_edges=(("C3", "C2"),),
    wedge_edges=(("C4", "C3"),),
    notes="Right-anomer furanosyl 3E oxocarbenium envelope (C4-O4+=C1-C2 planar, C3 up-flap, plain C2-C1)",
)
FURANOSE_OXO_3E_LEFT = RingTemplate(
    name="furanose_oxo_3E_left",
    ring_size=5,
    role_order=_FUR_ROLES,
    coords=_FURANOSE_OXO_3E_LEFT_COORDS,
    bold_edges=(("C3", "C2"),),
    wedge_edges=(("C4", "C3"),),
    notes="Left-anomer furanosyl 3E oxocarbenium envelope",
)
FURANOSE_OXO_BICYCLIC_330 = RingTemplate(
    name="furanose_oxo_bicyclic_330",
    ring_size=5,
    role_order=_FUR_ROLES,
    coords=_FURANOSE_OXO_BICYCLIC_330_COORDS,
    bold_edges=(("C3", "C2"),),
    wedge_edges=(("C4", "C3"),),
    notes="Bicyclic [3.3.0] side-view folded furanose envelope for cis-2,3-acetal oxocarbenium ions",
)

RING_TEMPLATES: Dict[str, RingTemplate] = {}


def register_template(tpl: RingTemplate) -> RingTemplate:
    """Register or update a RingTemplate in the global catalog."""
    RING_TEMPLATES[tpl.name] = tpl
    return tpl


for _tpl in (
    CHAIR_4C1,
    CHAIR_1C4,
    CHAIR_4C1_XFLIP,
    CHAIR_1C4_XFLIP,
    HALF_CHAIR_4H5,
    HALF_CHAIR_5H4,
    HALF_CHAIR_4H5_XFLIP,
    HALF_CHAIR_5H4_XFLIP,
    OXO_HALF_CHAIR_4H3,
    OXO_HALF_CHAIR_3H4,
    OXO_HALF_CHAIR_4H3_XFLIP,
    OXO_HALF_CHAIR_3H4_XFLIP,
    FURANOSE_HAWORTH,
    FURANOSE_HAWORTH_LEFT,
    FURANOSE_OXO_E3,
    FURANOSE_OXO_E3_LEFT,
    FURANOSE_OXO_3E,
    FURANOSE_OXO_3E_LEFT,
    FURANOSE_OXO_BICYCLIC_330,
):
    register_template(_tpl)


def get_pyranose_template(
    conformer: str,
    *,
    xflip: bool = False,
    glycal: bool = False,
    oxocarbenium: bool = False,
) -> RingTemplate:
    """Resolve canonical 6-membered carbohydrate ring template cleanly from flags (5C2 uses 4C1-like chair)."""
    conf = (conformer or "4C1").upper()
    is_inv = conf in ("1C4", "2C5", "5H4", "3H4")
    if oxocarbenium or conf in ("4H3", "3H4"):
        if is_inv:
            return OXO_HALF_CHAIR_3H4_XFLIP if xflip else OXO_HALF_CHAIR_3H4
        return OXO_HALF_CHAIR_4H3_XFLIP if xflip else OXO_HALF_CHAIR_4H3
    if glycal or conf in ("4H5", "5H4"):
        if is_inv:
            return HALF_CHAIR_5H4_XFLIP if xflip else HALF_CHAIR_5H4
        return HALF_CHAIR_4H5_XFLIP if xflip else HALF_CHAIR_4H5
    if is_inv:
        return CHAIR_1C4_XFLIP if xflip else CHAIR_1C4
    return CHAIR_4C1_XFLIP if xflip else CHAIR_4C1


def get_furanose_template(
    conformer: str = "",
    *,
    left_anomer: bool = False,
    oxocarbenium: bool = False,
    bicyclic_330: bool = False,
) -> RingTemplate:
    """Resolve canonical 5-membered furanose / furanosyl oxocarbenium ring template cleanly."""
    conf = (conformer or "").upper()
    if bicyclic_330 or conf in ("ENVELOPE_330", "BICYCLIC_330"):
        return FURANOSE_OXO_BICYCLIC_330
    if oxocarbenium or conf in ("E3", "3E"):
        if conf == "3E":
            return FURANOSE_OXO_3E_LEFT if left_anomer else FURANOSE_OXO_3E
        return FURANOSE_OXO_E3_LEFT if left_anomer else FURANOSE_OXO_E3
    return FURANOSE_HAWORTH_LEFT if left_anomer else FURANOSE_HAWORTH


# Backward-compatible dict exports shared by scaffolds and geometry_gate
CHAIR_4C1_REL = dict(CHAIR_4C1.coords)
CHAIR_1C4_REL = dict(CHAIR_1C4.coords)
CHAIR_4C1_XFLIP_REL = dict(CHAIR_4C1_XFLIP.coords)
CHAIR_1C4_XFLIP_REL = dict(CHAIR_1C4_XFLIP.coords)
HALF_CHAIR_4H5_REL = dict(HALF_CHAIR_4H5.coords)
HALF_CHAIR_5H4_REL = dict(HALF_CHAIR_5H4.coords)
HALF_CHAIR_4H5_XFLIP_REL = dict(HALF_CHAIR_4H5_XFLIP.coords)
HALF_CHAIR_5H4_XFLIP_REL = dict(HALF_CHAIR_5H4_XFLIP.coords)
OXO_HALF_CHAIR_4H3_REL = dict(OXO_HALF_CHAIR_4H3.coords)
OXO_HALF_CHAIR_3H4_REL = dict(OXO_HALF_CHAIR_3H4.coords)
OXO_HALF_CHAIR_4H3_XFLIP_REL = dict(OXO_HALF_CHAIR_4H3_XFLIP.coords)
OXO_HALF_CHAIR_3H4_XFLIP_REL = dict(OXO_HALF_CHAIR_3H4_XFLIP.coords)
HAWORTH_FURANOSE_REL = dict(FURANOSE_HAWORTH.coords)
HAWORTH_FURANOSE_LEFT_REL = dict(FURANOSE_HAWORTH_LEFT.coords)
FURANOSE_OXO_E3_REL = dict(FURANOSE_OXO_E3.coords)
FURANOSE_OXO_E3_LEFT_REL = dict(FURANOSE_OXO_E3_LEFT.coords)
FURANOSE_OXO_3E_REL = dict(FURANOSE_OXO_3E.coords)
FURANOSE_OXO_3E_LEFT_REL = dict(FURANOSE_OXO_3E_LEFT.coords)
FURANOSE_OXO_BICYCLIC_330_REL = dict(FURANOSE_OXO_BICYCLIC_330.coords)
