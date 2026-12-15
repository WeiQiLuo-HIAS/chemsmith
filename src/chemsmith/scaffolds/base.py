"""Base interfaces for peer scaffold plugins and locked 2D layouts."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Protocol, Set, Tuple

from ..core.ir import ChemIR


@dataclass
class ExocyclicSite:
    """Exit geometry for an exocyclic substituent bond attached to a locked scaffold atom."""

    core_atom_id: str
    sub_atom_id: str
    core_xy: Tuple[float, float]
    sub_xy: Tuple[float, float]
    dir_vec: Tuple[float, float]
    length_bl: float = 1.0
    is_up: Optional[bool] = None
    display: str = ""  # "", "Bold", "WedgeBegin", "WedgedHashBegin", "Wavy"
    z_boost: int = 0
    crossing_bond_key: Optional[Tuple[str, str]] = None  # Core bond crossed by this substituent
    lock_angle: bool = False


@dataclass
class ScaffoldMatch:
    """Identified scaffold instance within a ChemIR graph."""

    plugin_name: str
    core_atom_ids: Set[str]
    atom_map: Dict[str, str]
    params: Dict[str, Any] = field(default_factory=dict)
    match_id: str = ""


@dataclass
class LockedSubgraph:
    """Deterministic 2D coordinates, bond styles, and exit vectors for a scaffold instance."""

    match: ScaffoldMatch
    coords: Dict[str, Tuple[float, float]]           # atom_id -> (x, y) relative to local origin
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = field(default_factory=dict)
    exocyclic_sites: List[ExocyclicSite] = field(default_factory=list)
    extra_crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]] = field(default_factory=list)
    internal_atom_ids: Set[str] = field(default_factory=set)  # e.g. ring + attached C6/sidechain atoms laid out inside plugin
    z_overrides: Dict[Tuple[str, str], int] = field(default_factory=dict)
    extra_display_h: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    meta: Dict[str, Any] = field(default_factory=dict)


class ScaffoldPlugin(Protocol):
    name: str
    priority: int

    def match(self, ir: ChemIR) -> List[ScaffoldMatch]:
        ...

    def layout_2d(
        self,
        ir: ChemIR,
        match: ScaffoldMatch,
        bond_len: float = 25.2,
        options: Optional[Dict[str, Any]] = None,
    ) -> LockedSubgraph:
        ...

    def lift_3d(
        self,
        nodes: Dict[str, Dict[str, Any]],
        bonds: List[Dict[str, Any]],
        candidate_ring: List[str],
    ) -> Optional[Dict[str, Dict[str, Any]]]:
        ...


class ScaffoldRegistry:
    """Priority-ordered registry of peer scaffold plugins."""

    def __init__(self) -> None:
        self._plugins: List[Any] = []

    def register(self, plugin: Any) -> None:
        self._plugins.append(plugin)
        self._plugins.sort(key=lambda p: -int(getattr(p, "priority", 0)))

    @property
    def plugins(self) -> List[Any]:
        return list(self._plugins)

    def match_all(self, ir: ChemIR, *, intent: Optional[Any] = None) -> List[Tuple[Any, ScaffoldMatch]]:
        """Run all plugins by descending priority, avoiding double-claiming the same core atoms."""
        allow_bare_pyr = False
        allow_bare_fur = False
        if intent is not None:
            from .pyranose_chair import intent_allows_bare_pyranose
            from .furanose_haworth import intent_allows_bare_furanose
            allow_bare_pyr = intent_allows_bare_pyranose(intent)
            allow_bare_fur = intent_allows_bare_furanose(intent)
        claimed: Set[str] = set()
        results: List[Tuple[Any, ScaffoldMatch]] = []
        for plugin in self._plugins:
            pname = getattr(plugin, "name", "")
            if allow_bare_pyr and pname == "pyranose":
                found = plugin.match(ir, allow_bare=True)
            elif allow_bare_fur and pname == "furanose":
                found = plugin.match(ir, allow_bare=True)
            else:
                found = plugin.match(ir)
            for m in found:
                if m.core_atom_ids & claimed:
                    continue
                claimed |= set(m.core_atom_ids)
                results.append((plugin, m))
        return results
