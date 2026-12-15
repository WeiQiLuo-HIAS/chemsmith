"""Native CDXML Fragment (superatom) builder and SMARTS/graph folder."""

from .fragment_engine import (
    AbbreviationRegistry,
    FoldedSuperatom,
    FoldedResult,
    build_fragment_subgraph,
    compute_superatom_text_layout,
    default_abbreviation_registry,
    expand_abbreviate_exclude,
    fold_superatoms,
)

__all__ = [
    "AbbreviationRegistry",
    "FoldedSuperatom",
    "FoldedResult",
    "build_fragment_subgraph",
    "compute_superatom_text_layout",
    "default_abbreviation_registry",
    "expand_abbreviate_exclude",
    "fold_superatoms",
]
