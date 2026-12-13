"""ChemSmith: clean-room chemistry vector drawing engine for publication-grade stereochemistry."""

from __future__ import annotations

from .pipeline import draw, draw_from_ir, preview_file, verify_file
from .recipe import load_recipe, render_recipe

__version__ = "0.4.1"

__all__ = [
    "__version__",
    "draw",
    "draw_from_ir",
    "verify_file",
    "preview_file",
    "load_recipe",
    "render_recipe",
]
