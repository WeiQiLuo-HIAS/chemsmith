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


def _yflip_coords(coords: Dict[str, Tuple[float, float]]) -> Dict[str, Tuple[float, float]]:
    """True 3D R_y(180 deg) viewed from above: C1 far-left, C4 far-right, O5-C5 front-bottom."""
    return {
        "C1": (-coords["C1"][0], coords["C1"][1]),
        "C4": (-coords["C4"][0], coords["C4"][1]),
        "O5": (-coords["C2"][0], coords["C2"][1]),
        "C5": (-coords["C3"][0], coords["C3"][1]),
        "C2": (-coords["O5"][0], coords["O5"][1]),
        "C3": (-coords["C5"][0], coords["C5"][1]),
    }


_CHAIR_4C1_COORDS: Dict[str, Tuple[float, float]] = {
    # Lab-stretched 4C1 chair (W = 2.4290 BL, H = 0.9850 BL, C4-C3 = O5-C1 = 1.1046 BL,
    # C4-C5 = C1-C2 = 0.9944 BL, C5-O5 = C2-C3 = 1.0002 BL).
    "C4": (-1.2145, -0.4925),
    "C3": (-0.7145, +0.4925),
    "C2": (+0.2530, +0.2390),
    "C1": (+1.2145, +0.4925),
    "O5": (+0.7145, -0.4925),
    "C5": (-0.2530, -0.2390),
}

_CHAIR_1C4_COORDS: Dict[str, Tuple[float, float]] = {
    # Exact stereochemical 1C4 chair flip (W = 2.4290 BL, H = 0.9850 BL, sidewalls = 1.1046 BL).
    "C4": (-1.2145, +0.4925),
    "C3": (-0.2530, +0.2390),
    "C2": (+0.7145, +0.4925),
    "C1": (+1.2145, -0.4925),
    "O5": (+0.2530, -0.2390),
    "C5": (-0.7145, -0.4925),
}

_OXO_CHAIR_4C1_COORDS: Dict[str, Tuple[float, float]] = dict(_CHAIR_4C1_COORDS)
_OXO_CHAIR_1C4_COORDS: Dict[str, Tuple[float, float]] = dict(_CHAIR_1C4_COORDS)

_OXO_4E_ENVELOPE_COORDS: Dict[str, Tuple[float, float]] = {
    # Family 1b: Literature 4E envelope pyranosyl oxocarbenium.
    # C5-O5=C1-C2-C3 coplanar 5-atom perspective base (C3-C2 horizontal Bold), C4 puckered cleanly UP-LEFT.
    # W = 2.3800 BL, H = 0.9900 BL, all 6 edges in [0.878, 1.092] BL.
    "C4": (-1.1800, -0.4900),
    "C5": (-0.2600, -0.2800),
    "O5": (+0.6700, -0.3600),
    "C1": (+1.2000, +0.3400),
    "C2": (+0.2500, +0.5000),
    "C3": (-0.7200, +0.5000),
}

_OXO_4H3_SIDEON_COORDS: Dict[str, Tuple[float, float]] = {
    # Family 3: Literature stereoelectronic side-on 4H3 half-chair.
    # C2-C1=O5-C5 crisp horizontal band (y = 0, centered C1=O5 double bond, circled + directly above O5);
    # C4 puckered UP above band and C3 puckered DOWN below band; rear C3-C4 crosses behind C1=O5.
    # W = 2.6000 BL, H = 1.0200 BL, all 6 edges in [0.865, 1.163] BL.
    "C2": (-1.3000, +0.0000),
    "C1": (-0.4350, +0.0000),
    "O5": (+0.4350, +0.0000),
    "C5": (+1.3000, +0.0000),
    "C4": (+0.2550, -0.5100),
    "C3": (-0.2550, +0.5100),
}

_OXO_3H4_SIDEON_COORDS: Dict[str, Tuple[float, float]] = {
    # Family 3: Exact vertical-pucker mirror stereoelectronic side-on 3H4 half-chair.
    # C2-C1=O5-C5 horizontal band, C3 puckered UP above band and C4 puckered DOWN below band.
    "C2": (-1.3000, +0.0000),
    "C1": (-0.4350, +0.0000),
    "O5": (+0.4350, +0.0000),
    "C5": (+1.3000, +0.0000),
    "C3": (-0.2550, -0.5100),
    "C4": (+0.2550, +0.5100),
}

_OXO_B25_BOAT_COORDS: Dict[str, Tuple[float, float]] = {
    # Family 4: Literature B2,5 boat pyranosyl oxocarbenium.
    # C4-C3 flat horizontal Bold floor (1.050 BL), C5 raised UP-LEFT stern, C2 raised UP-RIGHT prow,
    # O5=C1 horizontal upper bridge (0.950 BL, O5 left-center with circled + above-left, inner double bond below).
    # W = 2.7000 BL, H = 0.7400 BL, all 6 edges in [0.855, 1.054] BL.
    "C4": (-0.6450, +0.3800),
    "C3": (+0.4050, +0.3800),
    "C2": (+1.3800, -0.0200),
    "C1": (+0.5950, -0.3600),
    "O5": (-0.3550, -0.3600),
    "C5": (-1.3200, -0.1600),
}

_GENERIC_HAWORTH_ROLES = ("T_LEFT", "O", "C1", "C2", "B_LEFT")

_GENERIC_HAWORTH_COORDS: Dict[str, Tuple[float, float]] = {
    # Family 5: Generic 5/6-ring truncated Haworth glycosyl frame (left wavy vertical cut T_LEFT..B_LEFT,
    # rear horizontal T_LEFT-O = 0.95 BL, symmetric right chevron O-C1 & C2-C1 = 0.86 BL, bottom Bold B_LEFT-C2 = 0.95 BL).
    "T_LEFT": (-0.8000, -0.4200),
    "O": (+0.1500, -0.4200),
    "C1": (+0.8500, +0.0800),
    "C2": (+0.1500, +0.5800),
    "B_LEFT": (-0.8000, +0.5800),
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
    # Literature zero-crossing 3E furanosyl oxocarbenium envelope:
    # C4-O4+ strictly horizontal rear (1.08 BL), C2-C1 strictly horizontal front Bold (1.00 BL),
    # C1=O4+ up-right (-46 deg, 0.86 BL, inner double bond), C4-C3 up-left (-156 deg, 0.98 BL),
    # C3-C2 steep down-right WedgeBegin (+70 deg, 1.09 BL, flush join into C2-C1 Bold).
    "O4": (+1.0520, -0.1680),
    "C1": (+0.4520, +0.4520),
    "C2": (-0.5480, +0.4520),
    "C3": (-0.9280, -0.5680),
    "C4": (-0.0280, -0.1680),
}

_FURANOSE_OXO_3E_LEFT_COORDS: Dict[str, Tuple[float, float]] = {
    k: (-x, y) for k, (x, y) in _FURANOSE_OXO_3E_COORDS.items()
}

_FURANOSE_OXO_BICYCLIC_330_COORDS: Dict[str, Tuple[float, float]] = dict(_FURANOSE_OXO_3E_COORDS)

_NORBORNANE_ROLES = ("C1", "C2", "C3", "C4", "C5", "C6", "C7")
_NORBORNANE_COORDS: Dict[str, Tuple[float, float]] = {
    # Classic ChemDraw bicyclo[2.2.1]heptane boat silhouette with elevated C7 apex bridge;
    # all 8 bonds in [0.720, 1.333] BL, min non-bonded 0.705 BL, 1 clean crossing C3-C4 over C5-C6.
    "C7": (-0.0200, -0.9400),
    "C1": (-0.9000, -0.2200),
    "C4": (+0.9600, -0.3400),
    "C2": (-0.7000, +0.8400),
    "C3": (+0.3400, +0.8400),
    "C6": (-0.0600, +0.2600),
    "C5": (+0.9400, +0.3800),
}

_BICYCLO_222_ROLES = ("C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8")
_BICYCLO_222_COORDS: Dict[str, Tuple[float, float]] = {
    # Classic ChemDraw bicyclo[2.2.2]octane 3-bridge perspective silhouette;
    # all 9 bonds in [0.727, 1.372] BL, min non-bonded 0.756 BL, 1 clean crossing C3-C4 over C5-C6.
    "C1": (-1.0200, -0.0600),
    "C4": (+1.0400, -0.2800),
    "C7": (-0.5000, -0.9400),
    "C8": (+0.5000, -1.0000),
    "C2": (-0.6800, +0.9000),
    "C3": (+0.3400, +0.9000),
    "C6": (-0.0600, +0.2400),
    "C5": (+0.9400, +0.4400),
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
    wedge_edges=(("C4", "C5"), ("O5", "C1")),
    notes="180-deg X-rotated 4C1 chair view (O5 bottom-right)",
)
CHAIR_1C4_XFLIP = RingTemplate(
    name="chair_1C4_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_CHAIR_1C4_COORDS),
    bold_edges=(("O5", "C5"),),
    wedge_edges=(("C4", "C5"), ("O5", "C1")),
    notes="180-deg X-rotated 1C4 chair view",
)
CHAIR_4C1_YFLIP = RingTemplate(
    name="chair_4C1_yflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_yflip_coords(_CHAIR_4C1_COORDS),
    bold_edges=(("O5", "C5"),),
    wedge_edges=(("C1", "O5"), ("C5", "C4")),
    notes="True 3D 180-deg Y-rotated 4C1 chair view (viewed from above, C1 far-left, O5-C5 front-bottom Bold)",
)
CHAIR_1C4_YFLIP = RingTemplate(
    name="chair_1C4_yflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_yflip_coords(_CHAIR_1C4_COORDS),
    bold_edges=(("O5", "C5"),),
    wedge_edges=(("C1", "O5"), ("C5", "C4")),
    notes="True 3D 180-deg Y-rotated 1C4 chair view (viewed from above, C1 far-left, O5-C5 front-bottom Bold)",
)

PYRANOSE_OXO_CHAIR_4C1 = RingTemplate(
    name="pyranose_oxo_chair_4C1",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_OXO_CHAIR_4C1_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"), ("C1", "C2")),
    notes="Family 1: Chair-direct 4C1 pyranosyl oxocarbenium (0-deg substituent distortion, inner O5=C1)",
)
PYRANOSE_OXO_CHAIR_1C4 = RingTemplate(
    name="pyranose_oxo_chair_1C4",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_OXO_CHAIR_1C4_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"), ("C1", "C2")),
    notes="Family 1: Chair-direct 1C4 pyranosyl oxocarbenium (L-series mirror, inner O5=C1)",
)
PYRANOSE_OXO_CHAIR_4C1_XFLIP = RingTemplate(
    name="pyranose_oxo_chair_4C1_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_OXO_CHAIR_4C1_COORDS),
    bold_edges=(("O5", "C5"),),
    wedge_edges=(("C4", "C5"),),
    notes="180-deg X-rotated Chair-direct 4C1 pyranosyl oxocarbenium",
)
PYRANOSE_OXO_CHAIR_1C4_XFLIP = RingTemplate(
    name="pyranose_oxo_chair_1C4_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_OXO_CHAIR_1C4_COORDS),
    bold_edges=(("O5", "C5"),),
    wedge_edges=(("C4", "C5"),),
    notes="180-deg X-rotated Chair-direct 1C4 pyranosyl oxocarbenium",
)
PYRANOSE_OXO_CHAIR_4C1_YFLIP = RingTemplate(
    name="pyranose_oxo_chair_4C1_yflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_yflip_coords(_OXO_CHAIR_4C1_COORDS),
    bold_edges=(("O5", "C5"),),
    wedge_edges=(("C5", "C4"),),
    notes="True 3D 180-deg Y-rotated Chair-direct 4C1 pyranosyl oxocarbenium",
)
PYRANOSE_OXO_CHAIR_1C4_YFLIP = RingTemplate(
    name="pyranose_oxo_chair_1C4_yflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_yflip_coords(_OXO_CHAIR_1C4_COORDS),
    bold_edges=(("O5", "C5"),),
    wedge_edges=(("C5", "C4"),),
    notes="True 3D 180-deg Y-rotated Chair-direct 1C4 pyranosyl oxocarbenium",
)

PYRANOSE_OXO_4E_ENVELOPE = RingTemplate(
    name="pyranose_oxo_4E_envelope",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_OXO_4E_ENVELOPE_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"), ("C1", "C2")),
    notes="Family 1b: 4E envelope pyranosyl oxocarbenium (C5-O5=C1-C2-C3 coplanar base, C4 puckered UP-LEFT)",
)

PYRANOSE_OXO_4H3_SIDEON = RingTemplate(
    name="pyranose_oxo_4H3_sideon",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_OXO_4H3_SIDEON_COORDS,
    bold_edges=(),
    wedge_edges=(("C2", "C1"), ("C5", "O5")),
    notes="Family 3: Stereoelectronic side-on 4H3 half-chair (horizontal C2-C1=O5-C5 band, C4 UP, C3 DOWN)",
)
PYRANOSE_OXO_3H4_SIDEON = RingTemplate(
    name="pyranose_oxo_3H4_sideon",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_OXO_3H4_SIDEON_COORDS,
    bold_edges=(),
    wedge_edges=(("C2", "C1"), ("C5", "O5")),
    notes="Family 3: Stereoelectronic side-on 3H4 half-chair (horizontal C2-C1=O5-C5 band, C3 UP, C4 DOWN)",
)

PYRANOSE_OXO_B25_BOAT = RingTemplate(
    name="pyranose_oxo_B25_boat",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_OXO_B25_BOAT_COORDS,
    bold_edges=(("C4", "C3"),),
    wedge_edges=(("C5", "C4"), ("C2", "C3")),
    notes="Family 4: B2,5 boat pyranosyl oxocarbenium (C4-C3 flat floor, C5/C2 prow-stern, O5=C1 horizontal upper bridge)",
)

GENERIC_HAWORTH_SUGAR = RingTemplate(
    name="generic_haworth_sugar",
    ring_size=5,
    role_order=_GENERIC_HAWORTH_ROLES,
    coords=_GENERIC_HAWORTH_COORDS,
    bold_edges=(("B_LEFT", "C2"),),
    wedge_edges=(("C2", "C1"),),
    notes="Family 5: Generic 5/6-ring truncated Haworth glycosyl donor/product frame (left wavy truncation cut)",
)
GENERIC_HAWORTH_OXOCARBENIUM = RingTemplate(
    name="generic_haworth_oxocarbenium",
    ring_size=5,
    role_order=_GENERIC_HAWORTH_ROLES,
    coords=_GENERIC_HAWORTH_COORDS,
    bold_edges=(("B_LEFT", "C2"),),
    wedge_edges=(("C2", "C1"),),
    notes="Family 5: Generic 5/6-ring truncated Haworth oxocarbenium frame (inner O+=C1 double bond, left wavy cut)",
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
HALF_CHAIR_4H5_YFLIP = RingTemplate(
    name="half_chair_4H5_yflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_yflip_coords(_HALF_CHAIR_4H5_COORDS),
    bold_edges=(("O5", "C5"),),
    wedge_edges=(("C5", "C4"),),
    notes="True 3D 180-deg Y-rotated 4H5 half-chair",
)
HALF_CHAIR_5H4_YFLIP = RingTemplate(
    name="half_chair_5H4_yflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_yflip_coords(_HALF_CHAIR_5H4_COORDS),
    bold_edges=(("O5", "C5"),),
    wedge_edges=(("C5", "C4"),),
    notes="True 3D 180-deg Y-rotated 5H4 half-chair",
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
    bold_edges=(("C2", "C1"),),
    wedge_edges=(("C3", "C2"),),
    notes="Right-anomer literature 3E furanosyl oxocarbenium envelope (C4-O4+ horiz, C2-C1 Bold, C3->C2 WedgeBegin)",
)
FURANOSE_OXO_3E_LEFT = RingTemplate(
    name="furanose_oxo_3E_left",
    ring_size=5,
    role_order=_FUR_ROLES,
    coords=_FURANOSE_OXO_3E_LEFT_COORDS,
    bold_edges=(("C1", "C2"),),
    wedge_edges=(("C3", "C2"),),
    notes="Left-anomer literature 3E furanosyl oxocarbenium envelope",
)
FURANOSE_OXO_BICYCLIC_330 = RingTemplate(
    name="furanose_oxo_bicyclic_330",
    ring_size=5,
    role_order=_FUR_ROLES,
    coords=_FURANOSE_OXO_BICYCLIC_330_COORDS,
    bold_edges=(("C2", "C1"),),
    wedge_edges=(("C3", "C2"),),
    notes="Literature zero-crossing [3.3.0] bicyclic 3E furanosyl oxocarbenium envelope for cis-2,3-acetals",
)

NORBORNANE = RingTemplate(
    name="norbornane",
    ring_size=7,
    role_order=_NORBORNANE_ROLES,
    coords=_NORBORNANE_COORDS,
    bold_edges=(),
    wedge_edges=(),
    notes="Classic ChemDraw bicyclo[2.2.1]heptane (norbornane) perspective boat with elevated C7 apex bridge",
)
BICYCLO_222 = RingTemplate(
    name="bicyclo_222",
    ring_size=8,
    role_order=_BICYCLO_222_ROLES,
    coords=_BICYCLO_222_COORDS,
    bold_edges=(),
    wedge_edges=(),
    notes="Classic ChemDraw bicyclo[2.2.2]octane 3-bridge perspective cage with clean crossing halo",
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
    CHAIR_4C1_YFLIP,
    CHAIR_1C4_YFLIP,
    PYRANOSE_OXO_CHAIR_4C1,
    PYRANOSE_OXO_CHAIR_1C4,
    PYRANOSE_OXO_CHAIR_4C1_XFLIP,
    PYRANOSE_OXO_CHAIR_1C4_XFLIP,
    PYRANOSE_OXO_CHAIR_4C1_YFLIP,
    PYRANOSE_OXO_CHAIR_1C4_YFLIP,
    PYRANOSE_OXO_4E_ENVELOPE,
    HALF_CHAIR_4H5,
    HALF_CHAIR_5H4,
    HALF_CHAIR_4H5_XFLIP,
    HALF_CHAIR_5H4_XFLIP,
    HALF_CHAIR_4H5_YFLIP,
    HALF_CHAIR_5H4_YFLIP,
    OXO_HALF_CHAIR_4H3,
    OXO_HALF_CHAIR_3H4,
    OXO_HALF_CHAIR_4H3_XFLIP,
    OXO_HALF_CHAIR_3H4_XFLIP,
    PYRANOSE_OXO_4H3_SIDEON,
    PYRANOSE_OXO_3H4_SIDEON,
    PYRANOSE_OXO_B25_BOAT,
    GENERIC_HAWORTH_SUGAR,
    GENERIC_HAWORTH_OXOCARBENIUM,
    FURANOSE_HAWORTH,
    FURANOSE_HAWORTH_LEFT,
    FURANOSE_OXO_E3,
    FURANOSE_OXO_E3_LEFT,
    FURANOSE_OXO_3E,
    FURANOSE_OXO_3E_LEFT,
    FURANOSE_OXO_BICYCLIC_330,
    NORBORNANE,
    BICYCLO_222,
):
    register_template(_tpl)


def get_pyranose_template(
    conformer: str,
    *,
    xflip: bool = False,
    yflip: bool = False,
    glycal: bool = False,
    oxocarbenium: bool = False,
) -> RingTemplate:
    """Resolve canonical 6-membered carbohydrate ring template cleanly from flags (5C2 uses 4C1-like chair)."""
    conf = (conformer or "4C1").strip().upper().replace(",", "")
    if conf in ("4E", "ENVELOPE_4E", "PYRANOSE_OXO_4E_ENVELOPE"):
        return PYRANOSE_OXO_4E_ENVELOPE
    if conf in ("4H3_SIDEON", "WOERPEL_4H3", "PYRANOSE_OXO_4H3_SIDEON"):
        return PYRANOSE_OXO_4H3_SIDEON
    if conf in ("3H4_SIDEON", "WOERPEL_3H4", "PYRANOSE_OXO_3H4_SIDEON"):
        return PYRANOSE_OXO_3H4_SIDEON
    if conf in ("B25", "BOAT_B25", "PYRANOSE_OXO_B25_BOAT", "BOAT"):
        return PYRANOSE_OXO_B25_BOAT

    is_inv = conf in (
        "1C4", "2C5", "5H4", "3H4",
        "3H4_GENERIC", "3H4_SCHEMATIC", "OXO_HALF_CHAIR_3H4",
        "OXO_CHAIR_1C4", "PYRANOSE_OXO_CHAIR_1C4",
    )
    if conf in (
        "4H3", "3H4", "4H3_GENERIC", "3H4_GENERIC", "4H3_SCHEMATIC", "3H4_SCHEMATIC",
        "HALF_CHAIR_GENERIC", "OXO_HALF_CHAIR_4H3", "OXO_HALF_CHAIR_3H4",
    ):
        if yflip:
            return PYRANOSE_OXO_CHAIR_1C4_YFLIP if is_inv else PYRANOSE_OXO_CHAIR_4C1_YFLIP
        if is_inv:
            return OXO_HALF_CHAIR_3H4_XFLIP if xflip else OXO_HALF_CHAIR_3H4
        return OXO_HALF_CHAIR_4H3_XFLIP if xflip else OXO_HALF_CHAIR_4H3
    if oxocarbenium or conf in (
        "OXO_CHAIR", "OXO_CHAIR_4C1", "OXO_CHAIR_1C4",
        "PYRANOSE_OXO_CHAIR_4C1", "PYRANOSE_OXO_CHAIR_1C4",
    ):
        if yflip:
            return PYRANOSE_OXO_CHAIR_1C4_YFLIP if is_inv else PYRANOSE_OXO_CHAIR_4C1_YFLIP
        if is_inv:
            return PYRANOSE_OXO_CHAIR_1C4_XFLIP if xflip else PYRANOSE_OXO_CHAIR_1C4
        return PYRANOSE_OXO_CHAIR_4C1_XFLIP if xflip else PYRANOSE_OXO_CHAIR_4C1
    if glycal or conf in ("4H5", "5H4"):
        if yflip:
            return HALF_CHAIR_5H4_YFLIP if is_inv else HALF_CHAIR_4H5_YFLIP
        if is_inv:
            return HALF_CHAIR_5H4_XFLIP if xflip else HALF_CHAIR_5H4
        return HALF_CHAIR_4H5_XFLIP if xflip else HALF_CHAIR_4H5
    if yflip:
        return CHAIR_1C4_YFLIP if is_inv else CHAIR_4C1_YFLIP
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
CHAIR_4C1_YFLIP_REL = dict(CHAIR_4C1_YFLIP.coords)
CHAIR_1C4_YFLIP_REL = dict(CHAIR_1C4_YFLIP.coords)
PYRANOSE_OXO_CHAIR_4C1_REL = dict(PYRANOSE_OXO_CHAIR_4C1.coords)
PYRANOSE_OXO_CHAIR_1C4_REL = dict(PYRANOSE_OXO_CHAIR_1C4.coords)
PYRANOSE_OXO_CHAIR_4C1_XFLIP_REL = dict(PYRANOSE_OXO_CHAIR_4C1_XFLIP.coords)
PYRANOSE_OXO_CHAIR_1C4_XFLIP_REL = dict(PYRANOSE_OXO_CHAIR_1C4_XFLIP.coords)
PYRANOSE_OXO_CHAIR_4C1_YFLIP_REL = dict(PYRANOSE_OXO_CHAIR_4C1_YFLIP.coords)
PYRANOSE_OXO_CHAIR_1C4_YFLIP_REL = dict(PYRANOSE_OXO_CHAIR_1C4_YFLIP.coords)
PYRANOSE_OXO_4E_ENVELOPE_REL = dict(PYRANOSE_OXO_4E_ENVELOPE.coords)
HALF_CHAIR_4H5_REL = dict(HALF_CHAIR_4H5.coords)
HALF_CHAIR_5H4_REL = dict(HALF_CHAIR_5H4.coords)
HALF_CHAIR_4H5_XFLIP_REL = dict(HALF_CHAIR_4H5_XFLIP.coords)
HALF_CHAIR_5H4_XFLIP_REL = dict(HALF_CHAIR_5H4_XFLIP.coords)
HALF_CHAIR_4H5_YFLIP_REL = dict(HALF_CHAIR_4H5_YFLIP.coords)
HALF_CHAIR_5H4_YFLIP_REL = dict(HALF_CHAIR_5H4_YFLIP.coords)
OXO_HALF_CHAIR_4H3_REL = dict(OXO_HALF_CHAIR_4H3.coords)
OXO_HALF_CHAIR_3H4_REL = dict(OXO_HALF_CHAIR_3H4.coords)
OXO_HALF_CHAIR_4H3_XFLIP_REL = dict(OXO_HALF_CHAIR_4H3_XFLIP.coords)
OXO_HALF_CHAIR_3H4_XFLIP_REL = dict(OXO_HALF_CHAIR_3H4_XFLIP.coords)
PYRANOSE_OXO_4H3_SIDEON_REL = dict(PYRANOSE_OXO_4H3_SIDEON.coords)
PYRANOSE_OXO_3H4_SIDEON_REL = dict(PYRANOSE_OXO_3H4_SIDEON.coords)
PYRANOSE_OXO_B25_BOAT_REL = dict(PYRANOSE_OXO_B25_BOAT.coords)
GENERIC_HAWORTH_SUGAR_REL = dict(GENERIC_HAWORTH_SUGAR.coords)
GENERIC_HAWORTH_OXOCARBENIUM_REL = dict(GENERIC_HAWORTH_OXOCARBENIUM.coords)
HAWORTH_FURANOSE_REL = dict(FURANOSE_HAWORTH.coords)
HAWORTH_FURANOSE_LEFT_REL = dict(FURANOSE_HAWORTH_LEFT.coords)
FURANOSE_OXO_E3_REL = dict(FURANOSE_OXO_E3.coords)
FURANOSE_OXO_E3_LEFT_REL = dict(FURANOSE_OXO_E3_LEFT.coords)
FURANOSE_OXO_3E_REL = dict(FURANOSE_OXO_3E.coords)
FURANOSE_OXO_3E_LEFT_REL = dict(FURANOSE_OXO_3E_LEFT.coords)
FURANOSE_OXO_BICYCLIC_330_REL = dict(FURANOSE_OXO_BICYCLIC_330.coords)
NORBORNANE_REL = dict(NORBORNANE.coords)
BICYCLO_222_REL = dict(BICYCLO_222.coords)
