"""ChemSmith Agent-Native ChemDraw Workbench (Mol + Canvas + RichText + JSON Ops + Human-in-the-Loop Corpus)."""

from .canvas import SCHEMA_VERSION, Canvas, GroupHandle, ItemHandle
from .kernel import MetricContext, SemanticZStack
from .journal import (
    FEEDBACK_SCOPES,
    RATIONALE_CATEGORIES,
    diff_docs,
    export_anonymized_corpus,
    load_journal,
    record_edit_feedback,
)
from .gallery import GALLERY_FILENAMES, generate_template_gallery, get_builtin_gallery_paths
from .mol import Mol
from .ops import run_workbench_ops
from .paths import (
    get_chemsmith_home,
    get_corpus_dir,
    get_journal_path,
    get_learned_pack_dir,
    get_preferences_path,
    get_trajectories_dir,
)
from .prefs import (
    apply_preferences_to_canvas,
    format_preference_brief,
    load_preferences,
    pin_preference_rule,
    promote_preferences_from_journal,
    save_preferences,
)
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
    "SCHEMA_VERSION",
    "Canvas",
    "ItemHandle",
    "GroupHandle",
    "Mol",
    "MetricContext",
    "SemanticZStack",
    "GALLERY_FILENAMES",
    "generate_template_gallery",
    "get_builtin_gallery_paths",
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
    "RATIONALE_CATEGORIES",
    "FEEDBACK_SCOPES",
    "diff_docs",
    "record_edit_feedback",
    "load_journal",
    "export_anonymized_corpus",
    "load_preferences",
    "save_preferences",
    "promote_preferences_from_journal",
    "pin_preference_rule",
    "apply_preferences_to_canvas",
    "format_preference_brief",
    "get_chemsmith_home",
    "get_corpus_dir",
    "get_journal_path",
    "get_trajectories_dir",
    "get_learned_pack_dir",
    "get_preferences_path",
]
