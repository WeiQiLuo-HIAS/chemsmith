"""ChemSmith Agent-Native ChemDraw Workbench (Mol + Canvas + RichText + JSON Ops)."""

from .canvas import Canvas, GroupHandle, ItemHandle
from .mol import Mol
from .ops import run_workbench_ops
from .rich import (
    PALETTE,
    ColorTable,
    RichSpan,
    measure_rich_bbox,
    measure_rich_lines,
    measure_rich_spans,
    normalize_hex_color,
    parse_workbench_text,
    split_rich_lines,
)

__all__ = [
    "Canvas",
    "ItemHandle",
    "GroupHandle",
    "Mol",
    "run_workbench_ops",
    "PALETTE",
    "ColorTable",
    "RichSpan",
    "normalize_hex_color",
    "parse_workbench_text",
    "split_rich_lines",
    "measure_rich_lines",
    "measure_rich_spans",
    "measure_rich_bbox",
]
