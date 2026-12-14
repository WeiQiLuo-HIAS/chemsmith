"""Declarative scaffold template registry and carbohydrate/macrocycle geometry plugins."""

from .adamantane_cage import AdamantanePlugin
from .base import ExocyclicSite, LockedSubgraph, ScaffoldMatch, ScaffoldPlugin, ScaffoldRegistry
from .bicyclic_and_metallocene import Bicyclo222Plugin, NorbornanePlugin
from .furanose_haworth import FuranoseHaworthPlugin
from .pyranose_chair import PyranoseChairPlugin
from .steroid_tetracycle import SteroidPlugin
from .templates import RING_TEMPLATES, RingTemplate, get_pyranose_template, register_template


def default_scaffold_registry() -> ScaffoldRegistry:
    reg = ScaffoldRegistry()
    reg.register(PyranoseChairPlugin())
    reg.register(FuranoseHaworthPlugin())
    reg.register(SteroidPlugin())
    reg.register(AdamantanePlugin())
    reg.register(Bicyclo222Plugin())
    reg.register(NorbornanePlugin())
    return reg


__all__ = [
    "ExocyclicSite",
    "LockedSubgraph",
    "ScaffoldMatch",
    "ScaffoldPlugin",
    "ScaffoldRegistry",
    "PyranoseChairPlugin",
    "FuranoseHaworthPlugin",
    "SteroidPlugin",
    "AdamantanePlugin",
    "NorbornanePlugin",
    "Bicyclo222Plugin",
    "RingTemplate",
    "RING_TEMPLATES",
    "register_template",
    "get_pyranose_template",
    "default_scaffold_registry",
]
