"""CDXML serialization, parsing, and normalization I/O."""

from .cdxml_reader import read_cdxml_molecules
from .cdxml_writer import scene_to_cdxml_text, write_cdxml
from .normalizer import (
    NormalizationReport,
    cdx_bytes_to_cdxml_text,
    cdx_to_cdxml,
    cdxml_text_to_cdx_bytes,
    cdxml_to_cdx,
    normalize_external_cdxml,
)

read_cdxml = read_cdxml_molecules

__all__ = [
    "scene_to_cdxml_text",
    "write_cdxml",
    "read_cdxml",
    "read_cdxml_molecules",
    "NormalizationReport",
    "cdx_bytes_to_cdxml_text",
    "cdx_to_cdxml",
    "cdxml_text_to_cdx_bytes",
    "cdxml_to_cdx",
    "normalize_external_cdxml",
]
