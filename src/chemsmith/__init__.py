"""ChemSmith: clean-room chemistry vector drawing engine for publication-grade stereochemistry."""

from __future__ import annotations

from . import live
from .io import normalize_external_cdxml
from .pipeline import draw, draw_from_ir, preview_file, verify_file
from .recipe import load_recipe, render_recipe
from .workbench import (
    Canvas,
    Mol,
    diff_docs,
    format_preference_brief,
    load_preferences,
    promote_preferences_from_journal,
    record_edit_feedback,
    run_workbench_ops,
)

__version__ = "0.9.2"

__all__ = [
    "__version__",
    "draw",
    "draw_from_ir",
    "verify_file",
    "preview_file",
    "load_recipe",
    "render_recipe",
    "normalize_external_cdxml",
    "Canvas",
    "Mol",
    "run_workbench_ops",
    "diff_docs",
    "record_edit_feedback",
    "load_preferences",
    "promote_preferences_from_journal",
    "format_preference_brief",
]
