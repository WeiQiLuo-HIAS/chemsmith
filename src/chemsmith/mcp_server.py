"""Converged 7-tool stdio MCP server & synchronous dispatcher for ChemSmith."""

from __future__ import annotations

import asyncio
import difflib
import importlib.util
import inspect
import json
import os
import subprocess
import sys
import tempfile
import threading
from copy import deepcopy
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, List, Optional

from .core.ir import (
    ChemIR,
    DisplayIntent,
    SCENE_CATALOG,
    SCENE_KINDS,
    STYLE_PACK_ENUM,
    ZERO_MOLECULE_SCENE_KINDS,
    ir_from_smiles,
    normalize_style_pack_value,
    verify_ir,
)
from .core.sugar_truth import SUGAR_TRUTH_TABLE, compile_sugar_spec
from .io import normalize_external_cdxml, read_cdxml
from .packs import load_packs
from .pipeline import draw_from_ir, preview_file, verify_file
from .playbooks import PLAYBOOK_GENRES, get_playbooks
from .recipe import normalize_item_captions, render_recipe, resolve_item_ir
from .scaffolds import RING_TEMPLATES
from .stoich import compute_stoichiometry
from .workbench.ops import WORKBENCH_OPS, get_workbench_catalog


_CHEM_DRAW_KEYS = frozenset({
    "recipe",
    "out_cdxml",
    "smiles",
    "sugar_spec",
    "ir",
    "generic_haworth",
    "items",
    "intent",
    "emit_svg",
    "emit_png",
    "emit_cdx",
    "width_px",
    "title",
    "subtitle",
    "reactants",
    "products",
    "reagent",
    "condition",
    "yield",
    "kind",
    "style_pack",
    "style",
    "style_overrides",
    "scaffolds",
    "alkyne_dir",
    "conformer",
    "transform",
    "fold_hint",
    "face_toward",
    "highlight_atoms",
    "highlight_rings",
    "hero_bond",
})

_CHEM_VERIFY_KEYS = frozenset({
    "cdxml_path",
    "expected_smiles",
    "expected_sugar_spec",
    "expected_ir",
    "expected_inchikey",
    "smiles",
    "sugar_spec",
    "ir",
    "emit_preview",
})

_CHEM_CATALOG_KEYS = frozenset({
    "section",
    "genre",
    "include_user_packs",
})

_CHEM_STOICH_KEYS = frozenset({
    "entries",
    "species",
    "scale_mmol",
    "target_scale_mmol",
})

_CHEM_INVENTORY_KEYS = frozenset({
    "action",
    "query",
    "cas",
    "location",
    "reagents",
    "in_stock_only",
    "limit",
    "group_by_cas",
    "file_path",
    "path",
    "mode",
    "doc",
    "annotate_mols",
    "home",
})

_NORMALIZE_CDXML_KEYS = frozenset({
    "input_path",
    "output_path",
    "strip_outer_frames",
    "monochrome_text",
    "monochrome_all",
    "font_name",
    "label_size",
    "caption_size",
    "target_bond_length",
    "tight_crop",
    "margin_pt",
    "write_cdx",
    "write_svg",
    "write_png",
})

_DRAW_WORKBENCH_KEYS = frozenset({
    "ops",
    "spec",
    "out_cdxml",
    "preset",
    "canvas",
    "frame_width_pt",
    "white_frame",
    "emit_cdx",
    "emit_png",
    "emit_svg",
    "emit_doc",
    "load_doc",
    "load_cdxml",
    "use_local_prefs",
    "feedback",
    "width_px",
    "margin_pt",
    "margin_px",
})

_CHEM_CATALOG_SECTIONS = frozenset({
    "all",
    "workbench",
    "styles",
    "abbreviations",
    "templates",
    "gallery",
    "scenes",
    "packs",
    "playbooks",
    "starters",
    "preferences",
})

_SCENE_KIND_ENUM = list(SCENE_KINDS)

_STYLE_PACK_ENUM = list(STYLE_PACK_ENUM)

_SCENE_CATALOG = [dict(entry) for entry in SCENE_CATALOG]

_STYLE_PACK_PRIORITY = (
    "thesis_minimal",
    "thesis_clean",
    "presentation",
    "standard_acs",
    "rsc",
    "angew",
)
_MCP_STYLE_PACK_ENUM: List[str] = [
    "auto",
    "custom",
    *[s for s in _STYLE_PACK_PRIORITY if s in _STYLE_PACK_ENUM],
    *[s for s in _STYLE_PACK_ENUM if s not in _STYLE_PACK_PRIORITY and s not in ("auto", "custom")],
]

_SCENE_KIND_PRIORITY = (
    "canvas",
    "single",
    "reaction",
    "catalytic_cycle",
    "scope_grid",
    "condition_optimization",
    "composite",
    "row",
    "grid",
)
_MCP_SCENE_KIND_ENUM: List[str] = [
    "auto",
    "custom",
    *[k for k in _SCENE_KIND_PRIORITY if k in _SCENE_KIND_ENUM],
    *[k for k in _SCENE_KIND_ENUM if k not in _SCENE_KIND_PRIORITY and k not in ("auto", "custom")],
]

_MCP_SUGAR_ENUM: List[str] = [
    "custom",
    "D-Glc",
    "D-Man",
    "D-Gal",
    "L-Rha",
    "L-Fuc",
    "D-Rib",
    "D-Xyl",
    "D-Ara",
    "D-Manf",
    "alpha-D-Glcp",
    "beta-D-Glcp",
    "alpha-D-Manp",
    "beta-D-Manp",
    "alpha-D-Galp",
    "beta-D-Galp",
    "alpha-L-Rhap",
    "alpha-L-Fucp",
    "beta-D-Ribf",
    "alpha-D-Araf",
]
_MCP_ANOMER_ENUM: List[str] = ["auto", "alpha", "beta", "wavy"]
_MCP_PG_ENUM: List[str] = [
    "auto",
    "custom",
    "Bn",
    "Ac",
    "Bz",
    "PG",
    "Me",
    "TBS",
    "TMS",
    "TES",
    "PMB",
    "Piv",
    "OH",
]
_MCP_CONFORMER_ENUM: List[str] = [
    "auto",
    "none",
    "chair_4C1",
    "chair_1C4",
    "flat_hexagon",
    "diacetonide_flat",
    "4H3_sideon",
    "3H4_sideon",
    "B25",
    "4E",
    "furanose_haworth",
    "furanose_oxo_E3",
    "furanose_oxo_3E",
    "furanose_oxo_bicyclic_330",
    "norbornane",
    "bicyclo_222",
    "ferrocene",
]
_MCP_TRANSFORM_ENUM: List[str] = [
    "auto",
    "none",
    "rotate_180_h",
    "rotate_180_v",
    "mirror_h",
    "mirror_v",
    "rotate_30",
    "rotate_60",
    "rotate_90",
    "rotate_120",
    "rotate_150",
    "rotate_180",
]
_MCP_FOLD_HINT_ENUM: List[str] = [
    "auto",
    "none",
    "pseudo_ring_6",
    "alkyne_up",
    "alkyne_down",
    "extended",
]
_MCP_FACE_TOWARD_ENUM: List[str] = ["auto", "right", "left", "up", "down", "arrow"]
_MCP_ARROW_TYPE_ENUM: List[str] = [
    "auto",
    "forward",
    "equilibrium",
    "unequal_equilibrium",
    "resonance",
    "retrosynthesis",
    "failed",
    "dashed",
]
_MCP_ALIGN_MODE_ENUM: List[str] = [
    "left",
    "right",
    "center_x",
    "top",
    "bottom",
    "center_y",
    "ring_center_y",
    "ring_center_x",
    "arrow_y",
    "title_baseline",
]
_MCP_DISTRIBUTE_AXIS_ENUM: List[str] = ["horizontal", "vertical"]

_MCP_WORKBENCH_PRESET_ENUM: List[str] = [
    "auto",
    "paper",
    "thesis_a4",
    "slide_16_9",
    "custom",
]

_MCP_WORKBENCH_OP_ENUM: List[str] = list(WORKBENCH_OPS)


STARTER_CARDS: Dict[str, Dict[str, Any]] = {
    "organic_reaction": {
        "title": "General Organic Catalysis Reaction (thesis_minimal + hero_bond)",
        "when_to_use": "Standard organic coupling, halogenation, or migration reaction with a highlighted newly formed bond.",
        "recipe": {
            "output": "organic_reaction.cdxml",
            "style_pack": "thesis_minimal",
            "items": [
                {"smiles": "Brc1ccc(OC)cc1", "title": "1a"},
                {"smiles": "Nc1ccccc1", "title": "2a"},
                {
                    "smiles": "COc1ccc(Nc2ccccc2)cc1",
                    "title": "3a",
                    "yield_note": "92% yield",
                    "hero_bond": {"bond": ["a5", "a6"], "color": "optimal_red"},
                },
            ],
            "scene": {
                "kind": "reaction",
                "connectors": [
                    {"kind": "plus"},
                    {
                        "kind": "arrow",
                        "reagent": "Pd_{2}(dba)_{3} (2 mol%), BINAP",
                        "condition": "NaO^{t}Bu, toluene, 90 °C",
                    },
                ],
            },
        },
    },
    "radical_mechanism": {
        "title": "Radical Mechanism (fishhook curved arrow + lone_pair + bracketed intermediate)",
        "when_to_use": "Homolytic cleavage, radical addition/migration, or single-electron elementary steps.",
        "recipe": {
            "output": "radical_mechanism.cdxml",
            "style_pack": "thesis_minimal",
            "items": [
                {"smiles": "BrC(C)(C)C(=O)OC", "title": "Init."},
                {
                    "smiles": "C[C](C)C(=O)OC",
                    "title": "Int. A",
                    "bracketed": True,
                    "bracket_charge": "•",
                },
            ],
            "annotations": [
                {
                    "kind": "fishhook",
                    "mol": 0,
                    "from_bond": [0, 1],
                    "to_atom": 0,
                    "curvature": 0.45,
                },
                {
                    "kind": "lone_pair",
                    "mol": 0,
                    "atom": 0,
                    "pairs": 1,
                },
            ],
            "scene": {
                "kind": "reaction",
                "arrows": [
                    {
                        "reagent": "hν (450 nm)",
                        "condition": "SET / C–Br homolysis",
                    }
                ],
            },
        },
    },
    "catalytic_cycle_minimal": {
        "title": "Minimalist Catalytic Cycle (unboxed top catalyst + open center)",
        "when_to_use": "Thesis or JACS catalytic cycles with an unboxed catalyst at 12 o'clock and clean open center.",
        "recipe": {
            "output": "catalytic_cycle_minimal.cdxml",
            "style_pack": "thesis_minimal",
            "items": [
                {"smiles": "C=Cc1ccccc1"},
                {"smiles": "CC(Br)c1ccccc1"},
                {"smiles": "CC(OC)c1ccccc1"},
            ],
            "scene": {
                "kind": "catalytic_cycle",
                "align_common_core": True,
                "cycle_nodes": [
                    {"text": "**[Cat.]**", "subtitle": "active species", "box": False},
                    1,
                    2,
                ],
                "angles_deg": [-90.0, 30.0, 150.0],
                "steps": [
                    {"label": "Activation", "in_mol": 0, "in_label": "Alkene"},
                    {"label": "Substitution"},
                    {"label": "Turnover", "out_label": "Product"},
                ],
            },
        },
    },
    "literature_review_rows": {
        "title": "Multi-Row Literature Review Stack (align_columns + right citation + yield_note)",
        "when_to_use": "Comparing prior literature methods in vertically aligned columns with flush-right citations.",
        "recipe": {
            "output": "literature_review_rows.cdxml",
            "style_pack": "thesis_minimal",
            "items": [
                {"smiles": "c1ccc(Br)cc1"},
                {"smiles": "c1ccc(-c2ccccc2)cc1", "yield_note": "88%"},
                {"smiles": "COc1ccc(Br)cc1"},
                {"smiles": "COc1ccc(-c2ccccc2)cc1", "yield_note": "94%"},
            ],
            "scene": {
                "kind": "composite",
                "layout": "col",
                "align_columns": True,
                "blocks": [
                    {
                        "mol_indices": [0, 1],
                        "citation": "Org. Lett. 2021, 23, 4120",
                        "scene": {
                            "kind": "reaction",
                            "arrows": [{"reagent": "PhB(OH)_{2}, Pd(PPh_{3})_{4}", "condition": "K_{2}CO_{3}, 80 °C"}],
                        },
                    },
                    {
                        "mol_indices": [2, 3],
                        "citation": "J. Am. Chem. Soc. 2023, 145, 9812",
                        "scene": {
                            "kind": "reaction",
                            "arrows": [{"reagent": "PhB(OH)_{2}, NiCl_{2}(dppf)", "condition": "K_{3}PO_{4}, 60 °C"}],
                        },
                    },
                ],
            },
        },
    },
    "clone_scope_matrix": {
        "title": "Clone + Edits Substrate Scope Matrix (sugar_spec + pose inheritance)",
        "when_to_use": "Substrate scope tables where derivatives inherit the exact ring pose of a base scaffold.",
        "recipe": {
            "output": "clone_scope_matrix.cdxml",
            "style_pack": "thesis_minimal",
            "items": [
                {
                    "id": "base",
                    "sugar_spec": {
                        "sugar": "D-Glc",
                        "anomer": "beta",
                        "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
                    },
                    "title": "3a (91%)",
                },
                {
                    "clone": "base",
                    "edits": [{"replace_site": "C1", "group": "OEt", "stereo": "beta", "hero_bond": "#6A6199"}],
                    "title": "3b (87%)",
                },
                {
                    "clone": "base",
                    "edits": [{"replace_site": "C1", "group": "SPh", "stereo": "alpha", "hero_bond": "#6A6199"}],
                    "title": "3c (84%)",
                },
            ],
            "scene": {"kind": "scope_grid", "cols": 3},
        },
    },
    "custom_canvas_align": {
        "title": "Custom Canvas + Clone + ChemDraw Align & Distribute",
        "when_to_use": "Arbitrary 2D topologies requiring exact ChemDraw Align (left/center_y/ring_center_y) and equal-gap Distribute.",
        "recipe": {
            "output": "custom_canvas_align.cdxml",
            "style_pack": "thesis_minimal",
            "scene": {
                "kind": "canvas",
                "blocks": [
                    {"id": "start", "smiles": "C1=CCCCC1", "x_bl": 0.0, "y_bl": 0.0, "title": "1"},
                    {"id": "mid", "smiles": "C1CCC2OC2C1", "x_bl": 6.0, "y_bl": 0.8, "title": "2"},
                    {"id": "prod", "smiles": "O[C@@H]1CCCC[C@H]1O", "x_bl": 13.0, "y_bl": -0.6, "title": "3"},
                ],
                "align_rules": [
                    {"targets": ["start", "mid", "prod"], "mode": "center_y"},
                ],
                "distribute_rules": [
                    {"targets": ["start", "mid", "prod"], "axis": "horizontal"},
                ],
                "arrows": [
                    {"from": "start", "to": "mid", "reagent": "mCPBA"},
                    {"from": "mid", "to": "prod", "arrow_type": "unequal_equilibrium", "reagent": "H_{3}O^{+}"},
                ],
            },
        },
    },
}


_CANVAS_APP_URI = "ui://chemsmith/canvas.html"
_CANVAS_APP_MIME = "text/html;profile=mcp-app"


def _load_canvas_app_html() -> str:
    """Load the self-contained single-file MCP App HTML for Antigravity side-pane canvas."""
    override = os.environ.get("CHEMSMITH_APP_HTML", "").strip()
    candidates: List[Path] = []
    if override:
        candidates.append(Path(override).expanduser())
    candidates.append(Path(__file__).resolve().parent / "assets" / "mcp_app_canvas.html")
    meipass = getattr(sys, "_MEIPASS", None)
    if meipass:
        candidates.append(Path(meipass) / "chemsmith" / "assets" / "mcp_app_canvas.html")
    for p in candidates:
        if p.is_file():
            return p.read_text(encoding="utf-8")
    return (
        "<!doctype html><html><body style='font-family:sans-serif;padding:16px'>"
        "<h3>ChemSmith 画板资源未找到</h3><p>请重新安装或构建 ChemSmith 资源文件。</p></body></html>"
    )


def _resolve_canvas_doc(
    doc_arg: Optional[str] = None,
    *,
    home: Optional[Path] = None,
) -> Path:
    from .desktop_ipc import list_live_docs

    raw = str(doc_arg or "").strip()
    if raw:
        return Path(raw).expanduser().resolve()
    recent = list_live_docs(home=home, limit=1)
    if recent and recent[0].get("doc"):
        return Path(str(recent[0]["doc"])).resolve()
    default_dir = Path.home() / "Documents" / "ChemSmith"
    default_dir.mkdir(parents=True, exist_ok=True)
    return (default_dir / "canvas.csmith.json").resolve()


def _format_recent_docs_for_app(*, home: Optional[Path] = None, limit: int = 12) -> List[Dict[str, Any]]:
    from .desktop_ipc import list_live_docs

    out: List[Dict[str, Any]] = []
    for entry in list_live_docs(home=home, limit=limit):
        title = str(entry.get("title") or "").strip()
        summary = str(entry.get("chem_summary") or "").strip()
        label = f"{title}（{summary}）" if (title and summary) else (title or Path(str(entry["doc"])).name)
        out.append(
            {
                "doc": str(entry["doc"]),
                "display_name": label,
                "open_review_count": int(entry.get("open_review_count", 0)),
            }
        )
    return out


def _build_canvas_app_payload(
    doc_path: Path,
    *,
    preset: str = "paper",
    home: Optional[Path] = None,
) -> Dict[str, Any]:
    from .assistant_hub import list_inbox_tasks
    from .desktop_ipc import summarize_doc_for_human
    from .studio import StudioState

    st = StudioState(doc_path, preset=preset, home=home)
    snap = st.svg_snapshot()
    info = summarize_doc_for_human(doc_path)
    title = info.get("display_name") or snap.get("doc_name") or doc_path.name
    chem_sum = info.get("chem_summary") or ""
    display_name = f"{title}（{chem_sum}）" if chem_sum else title
    inbox_cnt = len(list_inbox_tasks(status="open", home=home))
    return {
        "ok": True,
        "doc": str(doc_path),
        "doc_name": str(snap.get("doc_name") or doc_path.name),
        "display_name": display_name,
        "preset": str(snap.get("preset") or preset),
        "mtime_ns": int(snap.get("mtime_ns", 0)),
        "bond_length_pt": float(snap.get("bond_length_pt", 14.4)),
        "offset_x_pt": float(snap.get("offset_x_pt", 0.0)),
        "offset_y_pt": float(snap.get("offset_y_pt", 0.0)),
        "svg_text": str(snap.get("svg_text") or ""),
        "svg_w": float(snap.get("svg_w", 400.0)),
        "svg_h": float(snap.get("svg_h", 300.0)),
        "content_bbox_pt": list(snap.get("content_bbox_pt") or [0.0, 0.0, 400.0, 300.0]),
        "item_count": len(snap.get("items") or []),
        "items_brief": [
            {
                "name": i.get("name"),
                "type": i.get("type"),
                "locked": bool(i.get("locked", False)),
                "frame_step": i.get("frame_step"),
                "bbox_pt": i.get("bbox_pt"),
            }
            for i in (snap.get("items") or [])
        ],
        "review_notes": list(snap.get("review_notes") or []),
        "open_review_count": int(snap.get("open_review_count", 0)),
        "valence_errors": list(snap.get("valence_errors") or []),
        "physical_facts": snap.get("physical_facts") or {},
        "context_badges": list(snap.get("context_badges") or []),
        "demo_story": snap.get("demo_story") or {},
        "has_ai_checkpoint": bool(snap.get("has_ai_checkpoint", False)),
        "ai_diff": snap.get("ai_diff"),
        "recent_docs": _format_recent_docs_for_app(home=home),
        "inbox_open_count": inbox_cnt,
    }


def _handle_chem_canvas(args: Dict[str, Any]) -> Dict[str, Any]:
    home_raw = args.get("home")
    home_p = Path(str(home_raw)).expanduser().resolve() if home_raw else None
    preset = str(args.get("preset") or "paper").strip() or "paper"
    doc_p = _resolve_canvas_doc(args.get("doc"), home=home_p)

    action = args.get("action")
    steps = args.get("steps")
    want_look = bool(args.get("look", False))
    view_mode = str(args.get("mode") or "vision").strip().lower()
    if view_mode not in ("vision", "text", "blind", "auto"):
        view_mode = "vision"

    if action is not None or steps is not None or want_look:
        from .core_dispatch import dispatch_core_gesture

        if steps is not None:
            if not isinstance(steps, list) or not steps:
                return {"ok": False, "error": "'steps' must be a non-empty list of canvas gesture dicts."}
            g_payload: Dict[str, Any] = {
                "ops": [dict(s) for s in steps],
                "preset": preset,
                "perceive": view_mode,
                "render_preview": view_mode != "text",
                "preview_width_px": int(args.get("preview_width_px", 1200)),
            }
        elif action is not None:
            if isinstance(action, str):
                g_payload = {"op": action}
            elif isinstance(action, dict):
                g_payload = dict(action)
            else:
                return {"ok": False, "error": "'action' must be a gesture dict (e.g. {'op': 'reaction_row', ...})."}
            g_payload.setdefault("preset", preset)
            g_payload["perceive"] = view_mode
            g_payload["render_preview"] = view_mode != "text"
            g_payload["preview_width_px"] = int(args.get("preview_width_px", 1200))
        else:
            g_payload = {
                "op": "look",
                "preset": preset,
                "perceive": view_mode,
                "render_preview": view_mode != "text",
                "preview_width_px": int(args.get("preview_width_px", 1200)),
            }

        step_res = dispatch_core_gesture(g_payload, doc_path=doc_p, home=home_p)
        if step_res.get("ok"):
            _notify_desktop_canvas_live(str(doc_p))
        app_payload = _build_canvas_app_payload(doc_p, preset=preset, home=home_p)
        app_payload["ok"] = bool(step_res.get("ok", True))
        if not app_payload["ok"] and step_res.get("error"):
            app_payload["error"] = step_res["error"]
        app_payload["view_mode"] = view_mode
        app_payload["step_result"] = {
            k: v
            for k, v in step_res.items()
            if k not in ("perception", "perception_text", "preview_png")
        }
        if step_res.get("perception") is not None:
            app_payload["perception"] = step_res["perception"]
        if step_res.get("perception_text"):
            app_payload["perception_text"] = step_res["perception_text"]
        if step_res.get("preview_png"):
            app_payload["preview_png"] = step_res["preview_png"]
        return app_payload

    return _build_canvas_app_payload(doc_p, preset=preset, home=home_p)


def _handle_chem_app_rpc(args: Dict[str, Any]) -> Dict[str, Any]:
    from .shell_hub import (
        ack_shell_message,
        poll_shell_messages,
        register_or_heartbeat_shell,
        unregister_shell,
    )
    from .studio import StudioState, launch_studio_background

    action = str(args.get("action") or "snapshot").strip().lower()
    home_raw = args.get("home")
    home_p = Path(str(home_raw)).expanduser().resolve() if home_raw else None
    preset = str(args.get("preset") or "paper").strip() or "paper"

    if action == "unregister_shell":
        sid = str(args.get("shell_id") or "").strip()
        if sid:
            unregister_shell(sid, home=home_p)
        return {"ok": True}

    if action == "ack_outbox":
        sid = str(args.get("shell_id") or "").strip()
        mid = str(args.get("msg_id") or "").strip()
        st = str(args.get("status") or "delivered").strip()
        err = str(args.get("error") or "")
        ack_shell_message(mid, shell_id=sid, status=st, error=err, home=home_p)
        return {"ok": True}

    if action == "poll":
        sid = str(args.get("shell_id") or "").strip()
        caps = [str(c) for c in (args.get("capabilities") or [])]
        if sid:
            register_or_heartbeat_shell(
                sid,
                str(args.get("host_name") or "Antigravity"),
                host_id=str(args.get("host_id") or "antigravity"),
                session_label=str(args.get("session_label") or "当前会话"),
                capabilities=caps,
                home=home_p,
            )
        outbox = (
            poll_shell_messages(sid, limit=3, home=home_p)
            if (sid and "chat.sendMessage" in caps)
            else []
        )
        recent = _format_recent_docs_for_app(home=home_p)
        cur_doc_arg = str(args.get("doc") or "").strip()
        last_mtime = int(args.get("last_mtime_ns") or 0)

        target_doc: Optional[Path] = None
        if cur_doc_arg:
            p = Path(cur_doc_arg).expanduser().resolve()
            if p.is_file():
                target_doc = p
        if target_doc is None and recent:
            target_doc = Path(recent[0]["doc"]).resolve()
        elif target_doc is not None and recent and last_mtime == 0:
            # If user was staring at an empty placeholder canvas and a new real doc appeared, follow it
            newest = Path(recent[0]["doc"]).resolve()
            if newest != target_doc and newest.is_file():
                target_doc = newest

        changed = False
        snapshot_payload: Optional[Dict[str, Any]] = None
        if target_doc is not None and target_doc.is_file():
            cur_mtime = int(target_doc.stat().st_mtime_ns)
            doc_switched = bool(cur_doc_arg) and (Path(cur_doc_arg).expanduser().resolve() != target_doc)
            if cur_mtime != last_mtime or doc_switched or not cur_doc_arg:
                changed = True
                snapshot_payload = _build_canvas_app_payload(target_doc, preset=preset, home=home_p)

        return {
            "ok": True,
            "changed": changed,
            "snapshot": snapshot_payload,
            "recent_docs": recent,
            "outbox": outbox,
        }

    doc_p = _resolve_canvas_doc(args.get("doc"), home=home_p)

    if action == "snapshot":
        return _build_canvas_app_payload(doc_p, preset=preset, home=home_p)

    if action == "add_note":
        inst = str(args.get("instruction") or "").strip()
        if not inst:
            return {"ok": False, "error": "红笔意见不能为空"}
        st = StudioState(doc_p, preset=preset, home=home_p)
        st.add_note(
            instruction=inst,
            target=args.get("target"),
            bbox_bl=args.get("bbox_bl"),
            point_bl=args.get("point_bl"),
            kind=str(args.get("kind") or "box"),
            strokes_bl=args.get("strokes_bl"),
            arrow_bl=args.get("arrow_bl"),
            learn=bool(args.get("learn", False)),
        )
        return _build_canvas_app_payload(doc_p, preset=preset, home=home_p)

    if action == "toggle_lock":
        targets = args.get("targets") or ([args["target"]] if args.get("target") else [])
        st = StudioState(doc_p, preset=preset, home=home_p)
        st.set_locked([str(t) for t in targets], bool(args.get("locked", True)))
        return _build_canvas_app_payload(doc_p, preset=preset, home=home_p)

    if action == "revert_ai":
        st = StudioState(doc_p, preset=preset, home=home_p)
        res = st.revert_last_ai()
        if not res.get("ok"):
            return res
        return _build_canvas_app_payload(doc_p, preset=preset, home=home_p)

    if action == "revert_item":
        iname = str(args.get("item_name") or "").strip()
        if not iname:
            return {"ok": False, "error": "缺少需要恢复的对象名称"}
        st = StudioState(doc_p, preset=preset, home=home_p)
        res = st.revert_single_item(iname)
        if not res.get("ok"):
            return res
        return _build_canvas_app_payload(doc_p, preset=preset, home=home_p)

    if action == "resolve_note":
        nid = str(args.get("note_id") or "").strip()
        st = StudioState(doc_p, preset=preset, home=home_p)
        st.resolve_note(nid, resolution=str(args.get("resolution") or "已处理"))
        return _build_canvas_app_payload(doc_p, preset=preset, home=home_p)

    if action == "delete_note":
        nid = str(args.get("note_id") or "").strip()
        st = StudioState(doc_p, preset=preset, home=home_p)
        st.delete_note(nid)
        return _build_canvas_app_payload(doc_p, preset=preset, home=home_p)

    if action == "clean":
        st = StudioState(doc_p, preset=preset, home=home_p)
        snap = st.svg_snapshot()
        mols = [i["name"] for i in (snap.get("items") or []) if i.get("type") == "mol"]
        if not mols:
            return {"ok": False, "error": "当前图纸上还没有可规整的分子结构"}
        res = st.clean_structure(mols, preserve_templates=True, enforce_chair=bool(args.get("enforce_chair", False)))
        payload = _build_canvas_app_payload(doc_p, preset=preset, home=home_p)
        payload["summary"] = str(res.get("summary") or "已完成保真结构规整")
        return payload

    if action == "export":
        st = StudioState(doc_p, preset=preset, home=home_p)
        res = st.export_files()
        files = [k for k in ("cdx", "cdxml", "png", "svg") if res.get(k)]
        return {
            "ok": bool(res.get("ok", True)),
            "exported": res,
            "exported_summary": " / ".join(f.upper() for f in files) or "CDX / PNG / SVG",
        }

    if action == "open_desktop":
        info = launch_studio_background(doc_path=doc_p, preset=preset, open_browser=True, home=home_p)
        return {"ok": True, "desktop": info}

    if action == "open_chemdraw":
        st = StudioState(doc_p, preset=preset, home=home_p)
        res = st.prepare_chemdraw_open()
        if not res.get("ok"):
            return res
        fp = str(res.get("file") or "")
        if fp and os.name == "nt":
            try:
                os.startfile(fp)
            except OSError as exc:
                return {"ok": False, "error": f"未能调用本机 ChemDraw：{exc}"}
        return {"ok": True, "file": fp}

    from .core_dispatch import SUPPORTED_GESTURE_OPS, dispatch_core_gesture

    if action == "gesture" or action in SUPPORTED_GESTURE_OPS:
        sub_payload = dict(args.get("payload") or args) if action == "gesture" else dict(args)
        if action != "gesture":
            sub_payload["op"] = action
        res = dispatch_core_gesture(sub_payload, doc_path=doc_p, home=home_p)
        if res.get("ok") and action not in ("som", "anchors", "snap", "list_abbreviations", "copresence_state", "vault_list", "book_audit"):
            try:
                st = StudioState(doc_p, preset=preset, home=home_p)
                snap = st.svg_snapshot()
                res["svg_text"] = snap.get("svg_text")
                res["pending_proposals"] = snap.get("pending_proposals")
                res["copresence"] = snap.get("copresence")
            except Exception:
                pass
        return res

    return {"ok": False, "error": f"Unknown chem_app_rpc action: {action!r}"}


def _json_safe(obj: Any) -> Any:
    if isinstance(obj, ChemIR):
        return asdict(obj)
    if isinstance(obj, list):
        return [_json_safe(x) for x in obj]
    if isinstance(obj, dict):
        return {k: _json_safe(v) for k, v in obj.items()}
    return obj


def _check_unknown_mcp_params(
    args: Dict[str, Any],
    allowed: frozenset[str],
    tool_name: str,
) -> Optional[Dict[str, Any]]:
    allowed_sorted = sorted(allowed)
    for k in args:
        if k not in allowed:
            close = difflib.get_close_matches(str(k), allowed_sorted, n=2, cutoff=0.55)
            if len(close) == 1:
                hint = f" Did you mean '{close[0]}'?"
            elif len(close) >= 2:
                hint = f" Did you mean '{close[0]}'? (or '{close[1]}')"
            else:
                hint = ""
            return {
                "ok": False,
                "error": (
                    f"Unknown parameter '{k}' for {tool_name}.{hint} "
                    f"Allowed parameters: {', '.join(allowed_sorted)}. "
                    f"Tip: call chem_catalog(section='starters') for copy-paste templates."
                ),
            }
    return None


def _coerce_reaction_items(raw: Any) -> List[Any]:
    if raw is None:
        return []
    seq = [raw] if isinstance(raw, (str, dict)) else list(raw)
    out: List[Any] = []
    for entry in seq:
        if isinstance(entry, str):
            out.append({"smiles": entry})
        elif isinstance(entry, dict):
            out.append(entry)
        else:
            raise ValueError(f"Reaction item must be a SMILES string or item dict, got {type(entry).__name__}.")
    return out


def _notify_desktop_canvas_live(doc_path: Optional[str]) -> None:
    """Non-blocking IPC poke so an already-open standalone desktop canvas immediately shows new AI figures."""
    if not doc_path or os.environ.get("CHEMSMITH_DISABLE_IPC") == "1":
        return
    try:
        dp = Path(doc_path).expanduser().resolve()
        if not dp.is_file():
            return
        from .desktop_ipc import register_live_doc, send_ipc_command

        register_live_doc(dp, source="MCP AI 会话")
        send_ipc_command("switch_doc", {"doc_path": str(dp)}, timeout=0.45)
    except Exception:
        pass


def dispatch_tool(name: str, arguments: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Execute one ChemSmith MCP tool synchronously and return a JSON-serializable dict."""
    args = dict(arguments or {})

    if name == "chem_draw":
        if not args:
            return {
                "ok": False,
                "error": (
                    "chem_draw requires parameters: provide 'recipe', OR 'smiles' / 'sugar_spec' / 'ir' / "
                    "'items' / ('reactants' + 'products') together with 'out_cdxml'."
                ),
            }
        err = _check_unknown_mcp_params(args, _CHEM_DRAW_KEYS, "chem_draw")
        if err is not None:
            return err

        if args.get("recipe") is not None:
            res_rec = render_recipe(
                args["recipe"],
                out_cdxml=args.get("out_cdxml"),
                emit_svg=args.get("emit_svg"),
                emit_png=args.get("emit_png"),
                emit_cdx=args.get("emit_cdx"),
                width_px=args.get("width_px"),
            )
            if isinstance(res_rec, dict) and res_rec.get("ok") and res_rec.get("doc"):
                _notify_desktop_canvas_live(res_rec.get("doc"))
            return res_rec
        out_cdxml = args.get("out_cdxml")
        if not out_cdxml:
            return {
                "ok": False,
                "error": "chem_draw requires 'out_cdxml' (or 'recipe' with an 'output' field).",
            }

        intent_dict = dict(args.get("intent") or {})
        scene = dict(intent_dict.get("scene") or {})
        if args.get("kind") is not None:
            raw_kind_s = str(args["kind"]).strip()
            if raw_kind_s.lower() != "auto":
                scene["kind"] = raw_kind_s
        sp_raw = args.get("style_pack") if args.get("style_pack") is not None else args.get("style")
        if sp_raw is not None:
            intent_dict["style_pack"] = normalize_style_pack_value(str(sp_raw), scene=scene)
        for top_ik in (
            "style_overrides",
            "scaffolds",
            "alkyne_dir",
            "conformer",
            "transform",
            "fold_hint",
            "face_toward",
            "highlight_atoms",
            "highlight_rings",
            "hero_bond",
        ):
            if args.get(top_ik) is not None and top_ik not in intent_dict:
                intent_dict[top_ik] = args[top_ik]

        raw_items: Optional[List[Any]] = None
        if args.get("reactants") is not None or args.get("products") is not None:
            r_items = _coerce_reaction_items(args.get("reactants"))
            p_items = _coerce_reaction_items(args.get("products"))
            raw_items = r_items + p_items
            if not raw_items:
                return {
                    "ok": False,
                    "error": "chem_draw received empty 'reactants'/'products': provide at least one structure.",
                }
            scene.setdefault("kind", "reaction")
            reag = args.get("reagent")
            cond = args.get("condition")
            if len(r_items) == 1 and len(p_items) == 1:
                if "arrows" not in scene and "connectors" not in scene:
                    arr_d: Dict[str, Any] = {}
                    if reag is not None:
                        arr_d["reagent"] = str(reag)
                    if cond is not None:
                        arr_d["condition"] = str(cond)
                    scene["arrows"] = [arr_d]
            elif r_items and p_items and "connectors" not in scene:
                conns: List[Dict[str, Any]] = [{"kind": "plus"} for _ in range(len(r_items) - 1)]
                arr_c: Dict[str, Any] = {"kind": "arrow"}
                if reag is not None:
                    arr_c["reagent"] = str(reag)
                if cond is not None:
                    arr_c["condition"] = str(cond)
                conns.append(arr_c)
                conns.extend({"kind": "plus"} for _ in range(len(p_items) - 1))
                scene["connectors"] = conns

            if args.get("yield") is not None and str(args["yield"]):
                subs = list(scene.get("subtitles") or [""] * len(raw_items))
                while len(subs) < len(raw_items):
                    subs.append("")
                prod_idx = len(r_items) if p_items else len(raw_items) - 1
                if not subs[prod_idx]:
                    subs[prod_idx] = str(args["yield"])
                scene["subtitles"] = subs
        elif args.get("items") is not None:
            raw_items = list(args["items"])

        if raw_items is not None:
            scene = normalize_item_captions(
                raw_items,
                scene,
                top_title=args.get("title"),
                top_subtitle=args.get("subtitle"),
            )
            irs: Any = [resolve_item_ir(it) for it in raw_items]
        else:
            single_sub = args.get("subtitle") or args.get("yield")
            scene = normalize_item_captions(
                [],
                scene,
                top_title=args.get("title"),
                top_subtitle=single_sub,
            )
            if str(scene.get("kind", "single")).lower() in ZERO_MOLECULE_SCENE_KINDS and not any(
                args.get(k) is not None for k in ("smiles", "sugar_spec", "ir", "generic_haworth")
            ):
                irs = []
            else:
                irs = resolve_item_ir(args)

        if scene:
            intent_dict["scene"] = scene
        intent = DisplayIntent.from_dict(intent_dict)
        res_draw = draw_from_ir(
            irs=irs,
            out_cdxml=out_cdxml,
            intent=intent,
            emit_svg=bool(args.get("emit_svg", True)),
            emit_png=bool(args.get("emit_png", True)),
            emit_cdx=bool(args.get("emit_cdx", False)),
            width_px=args.get("width_px"),
        )
        if isinstance(res_draw, dict) and res_draw.get("ok") and res_draw.get("doc"):
            _notify_desktop_canvas_live(res_draw.get("doc"))
        return res_draw

    if name == "chem_verify":
        if not args:
            return {
                "ok": False,
                "error": (
                    "chem_verify requires parameters: provide 'cdxml_path' (with optional 'expected_smiles', "
                    "'expected_sugar_spec', 'expected_ir', 'expected_inchikey') OR 'smiles' / 'sugar_spec' / 'ir'."
                ),
            }
        err = _check_unknown_mcp_params(args, _CHEM_VERIFY_KEYS, "chem_verify")
        if err is not None:
            return err

        if args.get("cdxml_path"):
            res = verify_file(
                args["cdxml_path"],
                expected_smiles=args.get("expected_smiles"),
                expected_sugar_spec=args.get("expected_sugar_spec"),
                expected_ir=args.get("expected_ir"),
                expected_inchikey=args.get("expected_inchikey"),
            )
            if args.get("emit_preview"):
                res["preview"] = preview_file(args["cdxml_path"])
            return res
        ir = resolve_item_ir(args)
        rep = verify_ir(ir)
        return {
            "ok": bool(rep.get("ok")),
            "verify": rep,
            "identity": dict(ir.identity),
            "ir": asdict(ir),
        }

    if name == "chem_read":
        p = Path(args["cdxml_path"])
        return _json_safe(read_cdxml(p))

    if name == "chem_catalog":
        err = _check_unknown_mcp_params(args, _CHEM_CATALOG_KEYS, "chem_catalog")
        if err is not None:
            return err
        sec = str(args.get("section", "all")).lower()
        if sec not in _CHEM_CATALOG_SECTIONS:
            return {
                "ok": False,
                "error": (
                    f"Unknown section '{sec}' for chem_catalog. "
                    f"Allowed sections: {', '.join(sorted(_CHEM_CATALOG_SECTIONS))}"
                ),
            }
        if sec == "workbench":
            return {"ok": True, "workbench": get_workbench_catalog()}
        if sec == "playbooks":
            try:
                return {"ok": True, "playbooks": get_playbooks(str(args.get("genre", "all")))}
            except ValueError as exc:
                return {"ok": False, "error": str(exc)}
        if sec == "gallery":
            from .workbench.gallery import get_builtin_gallery_paths

            return get_builtin_gallery_paths(ensure_exists=True)
        if sec == "starters":
            return {
                "ok": True,
                "starter_names": list(STARTER_CARDS.keys()),
                "starters": deepcopy(STARTER_CARDS),
            }
        if sec == "preferences":
            from .workbench.journal import load_journal
            from .workbench.prefs import format_preference_brief, load_preferences

            prefs = load_preferences()
            return {
                "ok": True,
                "preferences": prefs,
                "brief": format_preference_brief(prefs=prefs),
                "journal_count": len(load_journal()),
            }

        bundle = load_packs(include_user_packs=bool(args.get("include_user_packs", True)))
        out: Dict[str, Any] = {"ok": True}
        if sec in ("all", "packs"):
            out["loaded_packs"] = list(bundle.loaded_packs)
        if sec in ("all", "styles"):
            out["styles"] = {
                k: {
                    "name": v.get("name", k),
                    "description": v.get("description", ""),
                    "bond_length": v.get("bond_length"),
                    "label_size": v.get("label_size"),
                }
                for k, v in bundle.styles.items()
            }
        if sec in ("all", "abbreviations"):
            out["abbreviations"] = [
                {
                    "label": a["label"],
                    "category": a.get("category", "substituent"),
                    "priority": a.get("priority", 50),
                }
                for a in bundle.abbreviations
            ]
        if sec in ("all", "templates"):
            out["templates"] = {
                name_t: {
                    "ring_size": tpl.ring_size,
                    "notes": tpl.notes,
                }
                for name_t, tpl in RING_TEMPLATES.items()
            }
            from .workbench.gallery import get_builtin_gallery_paths
            from .workbench.mol import _NAMED_TEMPLATES

            out["workbench_templates"] = sorted(
                k for k, v in _NAMED_TEMPLATES.items() if "alias" not in v
            )
            out["sugar_truth_templates"] = {
                sname: {
                    "ring_type": entry.ring_type,
                    "series": entry.series,
                    "default_conformer": entry.default_conformer,
                    "usage": f"Mol.stamp('alpha-{sname}', subs={{...}}) or sugar_spec={{'sugar': 'alpha-{sname}', ...}}",
                }
                for sname, entry in SUGAR_TRUTH_TABLE.items()
            }
            out["visual_gallery"] = get_builtin_gallery_paths(ensure_exists=True)
        if sec in ("all", "scenes"):
            out["scenes"] = _SCENE_CATALOG
        if sec == "all":
            from .workbench.prefs import format_preference_brief, load_preferences

            out["playbook_genres"] = list(PLAYBOOK_GENRES)
            out["starter_names"] = list(STARTER_CARDS.keys())
            out["workbench_op_count"] = len(WORKBENCH_OPS)
            out["workbench_ops"] = list(WORKBENCH_OPS)
            prefs = load_preferences()
            out["learned_preference_count"] = len(prefs.get("rules") or [])
            if prefs.get("rules") or prefs.get("guidance"):
                out["preference_brief"] = format_preference_brief(prefs=prefs)
        return out

    if name == "chem_stoich":
        err = _check_unknown_mcp_params(args, _CHEM_STOICH_KEYS, "chem_stoich")
        if err is not None:
            return err
        raw_entries = args.get("entries") if args.get("entries") is not None else args.get("species")
        if raw_entries is None:
            return {
                "ok": False,
                "error": "chem_stoich requires 'entries' (or alias 'species') as a list of component objects.",
            }
        scale = args.get("scale_mmol") if args.get("scale_mmol") is not None else args.get("target_scale_mmol")
        return compute_stoichiometry(raw_entries, target_scale_mmol=scale)

    if name == "chem_inventory":
        from .inventory import (
            check_canvas_inventory,
            check_reagents,
            clear_inventory,
            import_inventory,
            inventory_status,
            search_inventory,
        )

        err = _check_unknown_mcp_params(args, _CHEM_INVENTORY_KEYS, "chem_inventory")
        if err is not None:
            return err
        act = str(args.get("action") or ("check" if args.get("reagents") else ("search" if (args.get("query") or args.get("cas") or args.get("location")) else "status"))).strip().lower()
        home_arg = args.get("home")
        try:
            if act == "status":
                return inventory_status(home=home_arg)
            if act == "import":
                fp = args.get("file_path") or args.get("path")
                if not fp:
                    return {"ok": False, "error": "chem_inventory(action='import') requires 'file_path'."}
                return import_inventory(fp, mode=str(args.get("mode") or "replace"), home=home_arg)
            if act == "search":
                return search_inventory(
                    str(args.get("query") or ""),
                    cas=args.get("cas"),
                    location=args.get("location"),
                    in_stock_only=bool(args.get("in_stock_only", False)),
                    limit=int(args.get("limit", 12)),
                    group_by_cas=bool(args.get("group_by_cas", True)),
                    home=home_arg,
                )
            if act == "check":
                rlist = args.get("reagents") or []
                if isinstance(rlist, str):
                    rlist = [x.strip() for x in re.split(r"[,;\n]+", rlist) if x.strip()]
                return check_reagents(list(rlist), home=home_arg)
            if act == "check_canvas":
                from .live import Canvas as LiveCanvas

                doc_raw = args.get("doc")
                if not doc_raw:
                    return {"ok": False, "error": "chem_inventory(action='check_canvas') requires 'doc' path."}
                dp = Path(str(doc_raw)).expanduser().resolve()
                cv = LiveCanvas.open(dp, use_local_prefs=False)
                ann = bool(args.get("annotate_mols", False))
                res_chk = check_canvas_inventory(cv._wb, annotate_mols=ann, home=home_arg)
                if ann:
                    cv.save_doc(dp)
                return res_chk
            if act == "clear":
                return clear_inventory(home=home_arg)
            return {"ok": False, "error": f"Unknown chem_inventory action {act!r}. Use status|search|check|check_canvas|import|clear."}
        except Exception as exc:
            return {"ok": False, "error": str(exc)}

    if name == "normalize_cdxml":
        if not args or not args.get("input_path"):
            return {
                "ok": False,
                "error": "normalize_cdxml requires 'input_path' pointing to a .cdxml or .cdx file.",
            }
        err = _check_unknown_mcp_params(args, _NORMALIZE_CDXML_KEYS, "normalize_cdxml")
        if err is not None:
            return err
        font_raw = args.get("font_name", "Arial")
        font_val = (str(font_raw).strip() or None) if font_raw is not None else None
        res_norm = normalize_external_cdxml(
            input_path=args["input_path"],
            output_path=args.get("output_path"),
            strip_outer_frames=bool(args.get("strip_outer_frames", True)),
            monochrome_text=bool(args.get("monochrome_text", True)),
            monochrome_all=bool(args.get("monochrome_all", False)),
            font_name=font_val,
            label_size=float(args["label_size"]) if args.get("label_size") is not None else None,
            caption_size=float(args["caption_size"]) if args.get("caption_size") is not None else None,
            target_bond_length=float(args["target_bond_length"]) if args.get("target_bond_length") is not None else None,
            tight_crop=bool(args.get("tight_crop", True)),
            margin_pt=float(args.get("margin_pt", 12.0)),
            write_cdx=bool(args.get("write_cdx", False)),
            write_svg=bool(args.get("write_svg", False)),
            write_png=bool(args.get("write_png", False)),
        )
        # Keep response concise when written to disk while preserving full XML on in-memory calls
        if res_norm.get("output_path") is not None:
            return {k: v for k, v in res_norm.items() if k != "cdxml_text"}
        return res_norm

    if name == "draw_workbench":
        if not args:
            return {
                "ok": False,
                "error": (
                    "draw_workbench requires 'ops' + 'out_cdxml' (or 'spec' containing an 'ops' list and 'output')."
                ),
            }
        err = _check_unknown_mcp_params(args, _DRAW_WORKBENCH_KEYS, "draw_workbench")
        if err is not None:
            return err

        from .workbench.ops import run_workbench_ops

        if args.get("feedback") is not None:
            fb = args["feedback"]
            if not isinstance(fb, dict):
                return {"ok": False, "error": "draw_workbench 'feedback' must be an object."}
            from .workbench.journal import diff_docs, record_edit_feedback
            from .workbench.prefs import format_preference_brief, promote_preferences_from_journal

            fb_action = str(fb.get("action") or "record").strip().lower()
            try:
                if fb_action == "diff":
                    diffs = diff_docs(fb["before_doc"], fb["after_doc"])
                    return {"ok": True, "diff_count": len(diffs), "diffs": diffs}
                if fb_action == "promote":
                    return promote_preferences_from_journal(
                        min_count=int(fb.get("min_count", 2)),
                        pin=bool(fb.get("pin", False)),
                        home=fb.get("home"),
                    )
                if fb_action == "brief":
                    return {
                        "ok": True,
                        "brief": format_preference_brief(preset=fb.get("preset"), home=fb.get("home")),
                    }
                return record_edit_feedback(
                    before_doc=fb.get("before_doc"),
                    after_doc=fb.get("after_doc"),
                    events=fb.get("events"),
                    rationale=fb.get("rationale"),
                    scope=str(fb.get("scope", "local_lab_preference")),
                    actor=str(fb.get("actor", "human")),
                    doc_id=fb.get("doc_id"),
                    intent=fb.get("intent"),
                    per_event_overrides=fb.get("per_event_overrides"),
                    home=fb.get("home"),
                    save_trajectory=bool(fb.get("save_trajectory", False)),
                    auto_promote=bool(fb.get("auto_promote", False)),
                    promote_min_count=int(fb.get("promote_min_count", 2)),
                    pin_promoted=bool(fb.get("pin_promoted", False)),
                )
            except (ValueError, TypeError, KeyError, FileNotFoundError) as exc:
                return {"ok": False, "error": str(exc)}

        raw_spec = args.get("spec")
        if raw_spec is not None:
            if isinstance(raw_spec, dict):
                spec_dict: Dict[str, Any] = deepcopy(raw_spec)
            elif isinstance(raw_spec, str):
                sp_path = Path(raw_spec).expanduser()
                if sp_path.is_file():
                    spec_dict = json.loads(sp_path.read_text(encoding="utf-8"))
                else:
                    spec_dict = json.loads(raw_spec)
                if not isinstance(spec_dict, dict):
                    return {"ok": False, "error": "draw_workbench 'spec' must decode to a JSON object."}
            else:
                return {"ok": False, "error": "draw_workbench 'spec' must be a dict, JSON string, or file path."}
        else:
            spec_dict = {}

        if args.get("ops") is not None:
            spec_dict["ops"] = deepcopy(args["ops"])

        if args.get("canvas") is not None:
            if not isinstance(args["canvas"], dict):
                return {"ok": False, "error": "draw_workbench 'canvas' must be an object."}
            merged_cv = dict(spec_dict.get("canvas") or {})
            merged_cv.update(args["canvas"])
            spec_dict["canvas"] = merged_cv

        raw_preset = args.get("preset") if args.get("preset") is not None else spec_dict.get("preset")
        resolved_preset: Optional[str] = None
        if raw_preset is not None:
            preset_str = str(raw_preset).strip().lower()
            if preset_str not in _MCP_WORKBENCH_PRESET_ENUM:
                return {
                    "ok": False,
                    "error": (
                        f"Unknown preset '{raw_preset}' for draw_workbench. "
                        f"Allowed presets: {', '.join(_MCP_WORKBENCH_PRESET_ENUM)}."
                    ),
                }
            if preset_str == "auto":
                resolved_preset = "paper"
            elif preset_str == "custom":
                resolved_preset = None
            else:
                resolved_preset = preset_str
        else:
            resolved_preset = "paper"

        if resolved_preset is not None:
            spec_dict["preset"] = resolved_preset
            cv_cfg = dict(spec_dict.get("canvas") or {})
            cv_cfg.setdefault("preset", resolved_preset)
            spec_dict["canvas"] = cv_cfg
        else:
            spec_dict.pop("preset", None)

        frame_w_raw = (
            args["frame_width_pt"]
            if args.get("frame_width_pt") is not None
            else spec_dict.get("frame_width_pt")
        )
        frame_w_val = float(frame_w_raw) if frame_w_raw is not None else None
        if frame_w_val is not None:
            spec_dict["frame_width_pt"] = frame_w_val

        white_frame_val = (
            bool(args["white_frame"])
            if args.get("white_frame") is not None
            else bool(spec_dict.get("white_frame", True))
        )
        spec_dict["white_frame"] = white_frame_val

        emit_cdx_val = (
            bool(args["emit_cdx"])
            if args.get("emit_cdx") is not None
            else bool(spec_dict.get("emit_cdx", True))
        )
        emit_png_val = (
            bool(args["emit_png"])
            if args.get("emit_png") is not None
            else bool(spec_dict.get("emit_png", True))
        )
        emit_svg_val = (
            bool(args["emit_svg"])
            if args.get("emit_svg") is not None
            else bool(spec_dict.get("emit_svg", False))
        )
        emit_doc_val = (
            bool(args["emit_doc"])
            if args.get("emit_doc") is not None
            else bool(spec_dict.get("emit_doc", False))
        )

        wb_kwargs: Dict[str, Any] = {
            "emit_cdx": emit_cdx_val,
            "emit_png": emit_png_val,
            "emit_svg": emit_svg_val,
            "emit_doc": emit_doc_val,
        }
        if args.get("load_doc") is not None:
            wb_kwargs["load_doc"] = args["load_doc"]
        if args.get("load_cdxml") is not None:
            wb_kwargs["load_cdxml"] = args["load_cdxml"]
        if args.get("use_local_prefs") is not None:
            wb_kwargs["use_local_prefs"] = bool(args["use_local_prefs"])
        if args.get("width_px") is not None:
            wb_kwargs["width_px"] = int(args["width_px"])
        if args.get("margin_pt") is not None:
            wb_kwargs["margin_pt"] = float(args["margin_pt"])
        if args.get("margin_px") is not None:
            wb_kwargs["margin_px"] = int(args["margin_px"])

        sig_params = inspect.signature(run_workbench_ops).parameters
        if "preset" in sig_params and resolved_preset is not None:
            wb_kwargs["preset"] = resolved_preset
        if "frame_width_pt" in sig_params and frame_w_val is not None:
            wb_kwargs["frame_width_pt"] = frame_w_val
        if "white_frame" in sig_params:
            wb_kwargs["white_frame"] = white_frame_val

        try:
            res_wb = run_workbench_ops(
                spec_dict,
                out_cdxml=args.get("out_cdxml"),
                **wb_kwargs,
            )
            if isinstance(res_wb, dict) and res_wb.get("ok") and res_wb.get("doc"):
                _notify_desktop_canvas_live(res_wb.get("doc"))
            return res_wb
        except (ValueError, TypeError, KeyError, FileNotFoundError) as exc:
            return {"ok": False, "error": str(exc)}

    if name == "chem_canvas":
        return _handle_chem_canvas(args)

    if name == "chem_app_rpc":
        return _handle_chem_app_rpc(args)

    raise ValueError(f"Unknown ChemSmith MCP tool: {name!r}")


def _read_jsonrpc_response(
    proc: subprocess.Popen[str],
    target_id: Any,
) -> tuple[Optional[Dict[str, Any]], Optional[str]]:
    """Read stdout lines until a JSON-RPC message with matching id arrives or EOF."""
    assert proc.stdout is not None
    while True:
        line = proc.stdout.readline()
        if line == "":
            return None, None
        line_s = line.strip()
        if not line_s:
            continue
        try:
            obj = json.loads(line_s)
        except json.JSONDecodeError as exc:
            return None, f"Invalid JSON-RPC line {line_s!r}: {exc}"
        if isinstance(obj, dict) and obj.get("id") == target_id:
            return obj, None


def run_mcp_stdio_handshake(timeout_sec: float = 15.0) -> Dict[str, Any]:
    """Run an interactive stdio JSON-RPC initialize + tools/list handshake."""
    expected_tools = {
        "chem_draw",
        "draw_workbench",
        "chem_verify",
        "chem_read",
        "chem_catalog",
        "chem_stoich",
        "chem_inventory",
        "normalize_cdxml",
        "chem_canvas",
        "chem_app_rpc",
    }
    src_root = str(Path(__file__).resolve().parents[1])
    env = os.environ.copy()
    cur_pp = env.get("PYTHONPATH", "")
    if src_root not in cur_pp.split(os.pathsep):
        env["PYTHONPATH"] = f"{src_root}{os.pathsep}{cur_pp}" if cur_pp else src_root

    init_msg = {
        "jsonrpc": "2.0",
        "id": 1,
        "method": "initialize",
        "params": {
            "protocolVersion": "2024-11-05",
            "capabilities": {},
            "clientInfo": {"name": "chemsmith-selftest", "version": "1.0"},
        },
    }
    initialized_msg = {"jsonrpc": "2.0", "method": "notifications/initialized"}
    list_msg = {"jsonrpc": "2.0", "id": 2, "method": "tools/list", "params": {}}

    try:
        mcp_cmd = (
            [sys.executable, "mcp"]
            if getattr(sys, "frozen", False)
            else [sys.executable, "-X", "utf8", "-m", "chemsmith", "mcp"]
        )
        proc = subprocess.Popen(
            mcp_cmd,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            bufsize=1,
            env=env,
        )
    except Exception as exc:
        return {"mcp_installed": True, "mcp_ok": False, "error": f"stdio subprocess failed: {exc}"}

    timer = threading.Timer(timeout_sec, proc.kill)
    timer.start()
    init_resp: Optional[Dict[str, Any]] = None
    list_resp: Optional[Dict[str, Any]] = None
    parse_err: Optional[str] = None
    stderr_txt = ""
    try:
        assert proc.stdin is not None
        assert proc.stderr is not None

        proc.stdin.write(json.dumps(init_msg) + "\n")
        proc.stdin.flush()
        init_resp, parse_err = _read_jsonrpc_response(proc, 1)

        if parse_err is None and init_resp is not None and "result" in init_resp and "error" not in init_resp:
            proc.stdin.write(json.dumps(initialized_msg) + "\n")
            proc.stdin.write(json.dumps(list_msg) + "\n")
            proc.stdin.flush()
            list_resp, parse_err = _read_jsonrpc_response(proc, 2)

        try:
            proc.stdin.close()
        except OSError:
            pass

        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait()

        stderr_txt = proc.stderr.read()
    except Exception as exc:
        try:
            proc.kill()
            proc.wait()
        except Exception:
            pass
        return {"mcp_installed": True, "mcp_ok": False, "error": f"stdio subprocess failed: {exc}"}
    finally:
        timer.cancel()
        for stream in (proc.stdin, proc.stdout, proc.stderr):
            if stream is not None:
                try:
                    stream.close()
                except OSError:
                    pass

    if parse_err is not None:
        return {"mcp_installed": True, "mcp_ok": False, "error": parse_err}
    if not init_resp or "result" not in init_resp or "error" in init_resp:
        return {"mcp_installed": True, "mcp_ok": False, "error": f"initialize failed: {init_resp or stderr_txt}"}
    if not list_resp or "result" not in list_resp or "error" in list_resp:
        return {"mcp_installed": True, "mcp_ok": False, "error": f"tools/list failed: {list_resp or stderr_txt}"}
    if proc.returncode != 0:
        return {
            "mcp_installed": True,
            "mcp_ok": False,
            "error": f"stdio server exited {proc.returncode}: {stderr_txt.strip()}",
        }

    tool_names = [t.get("name") for t in (list_resp["result"].get("tools") or []) if isinstance(t, dict)]
    missing = sorted(expected_tools - set(tool_names))
    if missing:
        return {
            "mcp_installed": True,
            "mcp_ok": False,
            "mcp_tools": tool_names,
            "error": f"Missing expected MCP tools in tools/list: {missing}",
        }
    return {"mcp_installed": True, "mcp_ok": True, "mcp_tools": tool_names}


def _selftest_mcp_stdio() -> Dict[str, Any]:
    """Verify create_server() and live stdio JSON-RPC initialize + tools/list handshake."""
    try:
        srv = create_server()
        if srv is None:
            return {"mcp_installed": True, "mcp_ok": False, "error": "create_server() returned None"}
    except Exception as exc:
        return {"mcp_installed": True, "mcp_ok": False, "error": f"create_server() failed: {exc}"}

    return run_mcp_stdio_handshake()


def selftest() -> Dict[str, Any]:
    """Verify all 7 converged MCP tools and live stdio MCP handshake end-to-end."""
    with tempfile.TemporaryDirectory(prefix="chemsmith_mcp_test_") as tmp:
        cdxml_p = Path(tmp) / "selftest_glc.cdxml"
        wb_cdxml_p = Path(tmp) / "selftest_wb.cdxml"
        cat_res = dispatch_tool("chem_catalog", {"section": "all"})
        wb_cat_res = dispatch_tool("chem_catalog", {"section": "workbench"})
        pb_res = dispatch_tool("chem_catalog", {"section": "playbooks", "genre": "all"})
        starters_res = dispatch_tool("chem_catalog", {"section": "starters"})
        stoich_res = dispatch_tool(
            "chem_stoich",
            {
                "entries": [
                    {
                        "name": "Bromobenzene",
                        "role": "limiting",
                        "smiles": "Brc1ccccc1",
                        "mmol": 1.0,
                        "density_g_ml": 1.495,
                    },
                    {
                        "name": "Styrene",
                        "role": "reactant",
                        "smiles": "C=Cc1ccccc1",
                        "equiv": 1.5,
                        "density_g_ml": 0.909,
                    },
                    {
                        "name": "(E)-Stilbene",
                        "role": "product",
                        "smiles": "c1ccc(/C=C/c2ccccc2)cc1",
                        "actual_mass_mg": 153.2,
                    },
                ],
                "scale_mmol": 1.0,
            },
        )
        draw_res = dispatch_tool(
            "chem_draw",
            {
                "sugar_spec": {
                    "sugar": "alpha-D-Glcp",
                    "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
                },
                "out_cdxml": str(cdxml_p),
                "emit_svg": True,
                "emit_png": True,
            },
        )
        ver_res = dispatch_tool(
            "chem_verify",
            {
                "cdxml_path": str(cdxml_p),
                "expected_sugar_spec": {
                    "sugar": "alpha-D-Glcp",
                    "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
                },
            },
        )
        read_res = dispatch_tool("chem_read", {"cdxml_path": str(cdxml_p)})
        norm_p = Path(tmp) / "selftest_glc_norm.cdxml"
        norm_res = dispatch_tool(
            "normalize_cdxml",
            {
                "input_path": str(cdxml_p),
                "output_path": str(norm_p),
                "write_cdx": True,
            },
        )
        wb_res = dispatch_tool(
            "draw_workbench",
            {
                "preset": "auto",
                "out_cdxml": str(wb_cdxml_p),
                "emit_cdx": True,
                "emit_png": True,
                "ops": [
                    {"op": "stamp", "as": "ph", "smiles": "c1ccccc1"},
                    {"op": "place", "mol": "ph", "as": "h_ph", "x": 0.0, "y": 0.0},
                ],
            },
        )

        pb_ok = bool(
            pb_res.get("ok")
            and all(g in (pb_res.get("playbooks") or {}) for g in PLAYBOOK_GENRES)
        )
        starters_ok = bool(
            starters_res.get("ok")
            and len(starters_res.get("starters") or {}) == len(STARTER_CARDS)
        )
        stoich_ok = bool(
            stoich_res.get("ok")
            and all(
                isinstance(e.get("hrms"), dict) and "[M+Na]+" in e["hrms"]
                for e in (stoich_res.get("entries") or [])
            )
        )
        norm_ok = bool(norm_res.get("ok") and norm_p.is_file() and norm_p.with_suffix(".cdx").is_file())
        wb_ok = bool(
            wb_res.get("ok")
            and wb_cdxml_p.is_file()
            and wb_cdxml_p.with_suffix(".cdx").is_file()
            and wb_cdxml_p.with_suffix(".png").is_file()
        )
        wb_cat_ok = bool(wb_cat_res.get("ok") and (wb_cat_res.get("workbench") or {}).get("ops"))
        tools_ok = bool(
            cat_res.get("ok")
            and wb_cat_ok
            and pb_ok
            and starters_ok
            and stoich_ok
            and draw_res.get("ok")
            and wb_ok
            and ver_res.get("ok")
            and read_res.get("ok")
            and norm_ok
        )
        out: Dict[str, Any] = {
            "ok": tools_ok,
            "catalog_styles": sorted((cat_res.get("styles") or {}).keys()),
            "workbench_catalog_ok": wb_cat_ok,
            "playbook_genres": list(cat_res.get("playbook_genres") or []),
            "starter_names": list(starters_res.get("starter_names") or []),
            "playbooks_ok": pb_ok,
            "starters_ok": starters_ok,
            "stoich_ok": stoich_ok,
            "draw_ok": draw_res.get("ok"),
            "workbench_ok": wb_ok,
            "verify_ok": ver_res.get("ok"),
            "read_mol_count": len(read_res.get("molecules", [])),
            "normalize_ok": norm_ok,
        }

        if importlib.util.find_spec("mcp") is not None:
            mcp_res = _selftest_mcp_stdio()
            out.update(mcp_res)
            if not mcp_res.get("mcp_ok"):
                out["ok"] = False
        else:
            out["mcp_installed"] = False
        return out


def create_server():
    from mcp.server import Server
    from mcp.server.lowlevel.helper_types import ReadResourceContents
    from mcp.types import CallToolResult, ImageContent, Resource, TextContent, Tool, ToolAnnotations

    _ann_readonly = ToolAnnotations(
        readOnlyHint=True,
        destructiveHint=False,
        idempotentHint=True,
        openWorldHint=False,
    )
    _ann_local_write_idempotent = ToolAnnotations(
        readOnlyHint=False,
        destructiveHint=False,
        idempotentHint=True,
        openWorldHint=False,
    )
    _ann_local_write_stateful = ToolAnnotations(
        readOnlyHint=False,
        destructiveHint=False,
        idempotentHint=False,
        openWorldHint=False,
    )

    tool_defs: List[Tool] = [
        Tool(
            name="chem_draw",
            annotations=_ann_local_write_idempotent,
            description=(
                "Declarative chemistry renderer for single molecules and standard one-step reactions/tables "
                "(SMILES, sugar_spec, ChemIR, reactants/products, or YAML/JSON recipe -> verified CDXML/CDX/SVG/PNG). "
                "Built-in Gate 1 (identity) + Gate 2 (geometry) run automatically—no need to call chem_verify again when ok=true. "
                "For multi-step mechanisms, catalytic cycles, multi-panel figures, or exact site/alignment edits, prefer draw_workbench or Python Canvas+Mol."
            ),
            inputSchema={
                "type": "object",
                "properties": {
                    "recipe": {"type": ["object", "string"], "description": "Recipe dict, YAML/JSON string, or file path"},
                    "out_cdxml": {"type": "string", "description": "Output .cdxml path"},
                    "smiles": {"type": "string", "description": "Input SMILES string for single molecule"},
                    "sugar_spec": {
                        "type": "object",
                        "description": "Carbohydrate SugarSpec dict (use 'custom' or any monosaccharide code)",
                        "properties": {
                            "sugar": {
                                "type": "string",
                                "enum": _MCP_SUGAR_ENUM,
                                "description": "Monosaccharide scaffold ('custom' first for custom/disaccharide specs)",
                            },
                            "anomer": {
                                "type": "string",
                                "enum": _MCP_ANOMER_ENUM,
                                "description": "Anomeric configuration ('auto' | 'alpha' | 'beta' | 'wavy')",
                            },
                            "pg": {
                                "type": "string",
                                "enum": _MCP_PG_ENUM,
                                "description": "Default protecting group ('auto' | 'custom' | Bn/Ac/Bz/TBS/...)",
                            },
                            "subs": {
                                "type": "object",
                                "description": "Position-to-substituent map, e.g. {'C1': 'OMe', 'C2': 'OBn', 'C6': 'OTBS'}",
                            },
                        },
                    },
                    "ir": {"type": "object", "description": "Pre-built ChemIR dict"},
                    "generic_haworth": {"type": "object", "description": "Truncated generic 5/6-ring Haworth primitive spec"},
                    "items": {"type": "array", "items": {"type": "object"}, "description": "List of molecule items (supports id/clone/edits/transform/fold_hint/highlight_atoms/highlight_rings/hero_bond)"},
                    "reactants": {
                        "type": "array",
                        "items": {"type": ["object", "string"]},
                        "description": "Reactant SMILES strings or item dicts (for reaction shorthand)",
                    },
                    "products": {
                        "type": "array",
                        "items": {"type": ["object", "string"]},
                        "description": "Product SMILES strings or item dicts (for reaction shorthand)",
                    },
                    "reagent": {"type": "string", "description": "Reagent(s) shown above reaction arrow"},
                    "condition": {"type": "string", "description": "Condition(s) shown below reaction arrow"},
                    "yield": {"type": "string", "description": "Reaction yield label (placed in product subtitle)"},
                    "title": {"type": "string", "description": "Title shown below the structure"},
                    "subtitle": {"type": "string", "description": "Subtitle shown below the title"},
                    "kind": {
                        "type": "string",
                        "enum": _MCP_SCENE_KIND_ENUM,
                        "description": "Scene layout kind ('auto' infers single/reaction; 'custom' maps to canvas/single)",
                    },
                    "style_pack": {
                        "type": "string",
                        "enum": _MCP_STYLE_PACK_ENUM,
                        "description": "Visual style preset ('auto' | 'custom' | thesis_minimal | thesis_clean | presentation | standard_acs | rsc | angew)",
                    },
                    "style": {
                        "type": "string",
                        "enum": _MCP_STYLE_PACK_ENUM,
                        "description": "Alias for style_pack ('auto' | 'custom' first)",
                    },
                    "style_overrides": {
                        "type": "object",
                        "description": "Inline per-figure style overrides (bond_length, label_size, caption_size, line_width, colors, etc.)",
                    },
                    "scaffolds": {
                        "type": ["boolean", "string"],
                        "description": "Enable/disable automatic scaffold templates (true/false/'none'/'coordgen_only')",
                    },
                    "conformer": {
                        "type": "string",
                        "enum": _MCP_CONFORMER_ENUM,
                        "description": "3D/2D ring or scaffold conformer ('auto' | 'none' | chair_4C1 | 4H3_sideon | norbornane | ferrocene | ...)",
                    },
                    "transform": {
                        "type": "string",
                        "enum": _MCP_TRANSFORM_ENUM,
                        "description": "Whole-molecule orientation transform ('auto' | 'none' | rotate_180_h | mirror_h | rotate_30..180)",
                    },
                    "fold_hint": {
                        "type": "string",
                        "enum": _MCP_FOLD_HINT_ENUM,
                        "description": "Flexible chain folding preference ('auto' | 'none' | pseudo_ring_6 | alkyne_up | alkyne_down | extended)",
                    },
                    "face_toward": {
                        "anyOf": [
                            {"type": "string", "enum": _MCP_FACE_TOWARD_ENUM},
                            {"type": "object"},
                            {"type": "array"},
                        ],
                        "description": "Directional facing hint ('auto' | 'right' | 'left' | 'up' | 'down' | 'arrow') or anchor dict/list",
                    },
                    "alkyne_dir": {
                        "type": "string",
                        "enum": ["auto", "up", "down"],
                        "description": "Preferred internal alkyne orientation ('auto' | 'up' | 'down')",
                    },
                    "highlight_atoms": {
                        "type": ["array", "object"],
                        "description": "Soft translucent highlight circles behind specific atoms (list of atom refs or {atoms, color, opacity})",
                    },
                    "highlight_rings": {
                        "type": ["array", "object"],
                        "description": "Soft translucent highlight fills behind specific rings (list of ring indices/atoms or {rings, color, opacity})",
                    },
                    "hero_bond": {
                        "type": ["boolean", "string", "object", "array"],
                        "description": "Highlight a newly formed or key reacting bond (e.g. {'bond': ['a5', 'a6'], 'color': 'optimal_red'})",
                    },
                    "intent": {
                        "type": "object",
                        "description": "Advanced DisplayIntent dict (scene, orientations, highlights, annotations, balls, style_overrides)",
                        "properties": {
                            "style_pack": {"type": "string", "enum": _MCP_STYLE_PACK_ENUM},
                            "conformer": {"type": "string", "enum": _MCP_CONFORMER_ENUM},
                            "transform": {"type": "string", "enum": _MCP_TRANSFORM_ENUM},
                            "fold_hint": {"type": "string", "enum": _MCP_FOLD_HINT_ENUM},
                            "scene": {
                                "type": "object",
                                "properties": {
                                    "kind": {"type": "string", "enum": _MCP_SCENE_KIND_ENUM},
                                    "arrows": {
                                        "type": "array",
                                        "items": {
                                            "type": "object",
                                            "properties": {
                                                "arrow_type": {"type": "string", "enum": _MCP_ARROW_TYPE_ENUM},
                                            },
                                        },
                                    },
                                    "align_rules": {
                                        "type": "array",
                                        "items": {
                                            "type": "object",
                                            "properties": {
                                                "mode": {"type": "string", "enum": _MCP_ALIGN_MODE_ENUM},
                                            },
                                        },
                                    },
                                    "distribute_rules": {
                                        "type": "array",
                                        "items": {
                                            "type": "object",
                                            "properties": {
                                                "axis": {"type": "string", "enum": _MCP_DISTRIBUTE_AXIS_ENUM},
                                            },
                                        },
                                    },
                                },
                            },
                        },
                    },
                    "emit_svg": {"type": "boolean", "default": True},
                    "emit_png": {"type": "boolean", "default": True},
                    "emit_cdx": {"type": "boolean", "default": False},
                    "width_px": {"type": "integer"},
                },
                "anyOf": [
                    {"required": ["recipe"]},
                    {"required": ["out_cdxml", "smiles"]},
                    {"required": ["out_cdxml", "sugar_spec"]},
                    {"required": ["out_cdxml", "ir"]},
                    {"required": ["out_cdxml", "generic_haworth"]},
                    {"required": ["out_cdxml", "items"]},
                    {"required": ["out_cdxml", "reactants", "products"]},
                    {"required": ["out_cdxml", "intent"]},
                    {"required": ["out_cdxml", "kind"]},
                ],
            },
        ),
        Tool(
            name="draw_workbench",
            annotations=_ann_local_write_idempotent,
            description=(
                "Composable Agent-Native ChemDraw workbench for multi-step mechanisms, catalytic cycles, "
                "multi-panel figures, slides, and exact site/alignment control (presets: paper, thesis_a4, slide_16_9; "
                "optional fixed frame_width_pt & reversible .csmith.json; exports .cdxml/.cdx/.png/.svg with built-in Gate 2 checks). "
                "Call chem_catalog(section='workbench') for the full grouped op list and Python Canvas/Mol primitives."
            ),
            inputSchema={
                "type": "object",
                "properties": {
                    "ops": {
                        "type": "array",
                        "description": (
                            "Ordered list of atomic Workbench operations executed on Mol objects and the live Canvas. "
                            "Each item requires an 'op' field from the Workbench operation enum."
                        ),
                        "items": {
                            "type": "object",
                            "properties": {
                                "op": {
                                    "type": "string",
                                    "enum": _MCP_WORKBENCH_OP_ENUM,
                                    "description": "Atomic Workbench operation name",
                                },
                            },
                            "required": ["op"],
                            "additionalProperties": True,
                        },
                    },
                    "spec": {
                        "type": ["object", "string"],
                        "description": "Optional full Workbench spec dict, JSON string, or path to a JSON ops file (alternative to top-level 'ops')",
                    },
                    "out_cdxml": {
                        "type": "string",
                        "description": "Output .cdxml path (sibling .cdx / .png / .svg are written alongside it)",
                    },
                    "preset": {
                        "type": "string",
                        "enum": _MCP_WORKBENCH_PRESET_ENUM,
                        "default": "auto",
                        "description": "Canvas scale & width preset ('auto' -> 'paper'; 'custom' keeps explicit canvas/frame overrides)",
                    },
                    "canvas": {
                        "type": "object",
                        "description": "Optional custom canvas metric overrides (bond_length, label_size, caption_size, line_width, bold_width)",
                    },
                    "frame_width_pt": {
                        "type": "number",
                        "description": "Optional fixed-width invisible white locking frame width in pt",
                    },
                    "white_frame": {
                        "type": "boolean",
                        "default": True,
                        "description": "Emit invisible white locking frame rectangle when frame_width_pt is set",
                    },
                    "emit_cdx": {
                        "type": "boolean",
                        "default": True,
                        "description": "Emit native binary ChemDraw .cdx alongside .cdxml",
                    },
                    "emit_png": {
                        "type": "boolean",
                        "default": True,
                        "description": "Emit tight-cropped high-DPI .png preview alongside .cdxml",
                    },
                    "emit_svg": {
                        "type": "boolean",
                        "default": False,
                        "description": "Emit vector .svg preview alongside .cdxml",
                    },
                    "emit_doc": {
                        "type": "boolean",
                        "default": False,
                        "description": "Emit reversible .csmith.json project document alongside .cdxml for human tweaking and feedback diffing",
                    },
                    "load_doc": {
                        "type": ["string", "object"],
                        "description": "Optional existing .csmith.json path or dict to reload and apply subsequent ops on top of",
                    },
                    "load_cdxml": {
                        "type": "string",
                        "description": "Optional existing .cdxml file path (e.g. from chem_draw or desktop ChemDraw) to import directly into Workbench Canvas for editing",
                    },
                    "use_local_prefs": {
                        "type": "boolean",
                        "default": True,
                        "description": "Apply active learned local preference rules from ~/.chemsmith/packs/learned/preferences.json",
                    },
                    "feedback": {
                        "type": "object",
                        "description": (
                            "Human-in-the-loop feedback hook: {action: 'record'|'diff'|'promote'|'brief', "
                            "before_doc, after_doc, rationale: {categories, note}, scope, auto_promote}"
                        ),
                    },
                    "width_px": {
                        "type": "integer",
                        "description": "Target PNG width in pixels (default 2400)",
                    },
                    "margin_pt": {
                        "type": "number",
                        "description": "CDXML page margin in pt (default 24.0)",
                    },
                    "margin_px": {
                        "type": "integer",
                        "description": "Uniform PNG auto-crop border in px (default 42)",
                    },
                },
                "anyOf": [
                    {"required": ["ops", "out_cdxml"]},
                    {"required": ["load_doc", "out_cdxml"]},
                    {"required": ["load_cdxml", "out_cdxml"]},
                    {"required": ["spec"]},
                    {"required": ["feedback"]},
                ],
            },
        ),
        Tool(
            name="chem_verify",
            annotations=_ann_readonly,
            description=(
                "Verify an external CDXML file (Gate 2 + optional Gate 1) or pre-validate SMILES/sugar_spec/ChemIR before drawing. "
                "Not needed after chem_draw/draw_workbench already returns ok=true."
            ),
            inputSchema={
                "type": "object",
                "properties": {
                    "cdxml_path": {"type": "string"},
                    "expected_smiles": {"type": "string"},
                    "expected_sugar_spec": {"type": "object"},
                    "expected_ir": {"type": "object"},
                    "expected_inchikey": {"type": "string"},
                    "smiles": {"type": "string"},
                    "sugar_spec": {"type": "object"},
                    "ir": {"type": "object"},
                    "emit_preview": {"type": "boolean", "default": False},
                },
                "anyOf": [
                    {"required": ["cdxml_path"]},
                    {"required": ["smiles"]},
                    {"required": ["sugar_spec"]},
                    {"required": ["ir"]},
                ],
            },
        ),
        Tool(
            name="chem_read",
            annotations=_ann_readonly,
            description="Read a CDXML file back into verified ChemIR, SMILES, formula, InChIKey, and fragment labels.",
            inputSchema={
                "type": "object",
                "properties": {
                    "cdxml_path": {"type": "string"},
                },
                "required": ["cdxml_path"],
            },
        ),
        Tool(
            name="chem_catalog",
            annotations=_ann_readonly,
            description=(
                "On-demand catalog of ChemSmith workbench ops & Python Canvas/Mol primitives (section='workbench'), "
                "styles, ring/sugar templates, visual template gallery PNGs (section='gallery'), "
                "abbreviations, scene layouts, packs, playbooks, copy-paste starters, and learned local preferences."
            ),
            inputSchema={
                "type": "object",
                "properties": {
                    "section": {
                        "type": "string",
                        "enum": ["all", "workbench", "starters", "styles", "abbreviations", "templates", "gallery", "scenes", "packs", "playbooks", "preferences"],
                        "default": "all",
                    },
                    "genre": {
                        "type": "string",
                        "enum": [
                            "all",
                            "mechanism",
                            "control_experiments",
                            "condition_screening",
                            "substrate_scope",
                            "lab_notebook",
                        ],
                        "default": "all",
                        "description": "Playbook genre filter when section='playbooks'",
                    },
                    "include_user_packs": {"type": "boolean", "default": True},
                },
            },
        ),
        Tool(
            name="chem_stoich",
            annotations=_ann_readonly,
            description=(
                "Compute deterministic RDKit molecular formulas, exact monoisotopic masses, HRMS calculated adduct ions "
                "([M+H]+, [M+Na]+, [M+NH4]+, [M-H]-, [M+Cl]-), molecular weights, stoichiometry (mmol, mass_mg, "
                "volume_ml/volume_ul), and product theoretical/isolated yields."
            ),
            inputSchema={
                "type": "object",
                "properties": {
                    "entries": {
                        "type": "array",
                        "items": {"type": "object"},
                        "description": "List of component dicts (name, role, smiles, mw, mmol, mass_mg, equiv, mol_pct, density_g_ml, molarity_m, volume_ml, actual_mass_mg, purity)",
                    },
                    "species": {
                        "type": "array",
                        "items": {"type": "object"},
                        "description": "Alias for entries",
                    },
                    "scale_mmol": {
                        "type": "number",
                        "description": "Optional explicit target limiting-reagent scale in mmol",
                    },
                    "target_scale_mmol": {
                        "type": "number",
                        "description": "Alias for scale_mmol (explicit target limiting-reagent scale in mmol)",
                    },
                },
                "anyOf": [
                    {"required": ["entries"]},
                    {"required": ["species"]},
                ],
            },
        ),
        Tool(
            name="chem_inventory",
            annotations=_ann_local_write_idempotent,
            description=(
                "Query or sync the lab's local reagent inventory (imported from X-MOL / Excel / CSV into a compact SQLite index) "
                "WITHOUT feeding huge spreadsheets into chat context. Supports CAS lookup, common organic abbreviations "
                "(e.g. Pd(PPh3)4, Selectfluor, K2CO3, fac-Ir(ppy)3, C4F9I, DMF), Chinese/English names, cabinet locations, "
                "batch reagent checking, and live canvas reaction stock audits."
            ),
            inputSchema={
                "type": "object",
                "properties": {
                    "action": {
                        "type": "string",
                        "enum": ["status", "search", "check", "check_canvas", "import", "clear"],
                        "description": "Operation: status | search | check (batch list) | check_canvas | import (xls/xlsx/csv) | clear",
                    },
                    "query": {"type": "string", "description": "Keyword, chemical abbreviation, Chinese/English name, or CAS number"},
                    "cas": {"type": "string", "description": "Exact CAS number filter"},
                    "location": {"type": "string", "description": "Cabinet/fridge/shelf location filter"},
                    "reagents": {
                        "type": "array",
                        "items": {"type": "string"},
                        "description": "List of reagent names/abbreviations/CAS strings for batch checking (action='check')",
                    },
                    "in_stock_only": {"type": "boolean", "default": False},
                    "limit": {"type": "integer", "default": 12},
                    "group_by_cas": {"type": "boolean", "default": True},
                    "file_path": {"type": "string", "description": "Path to X-MOL .xls/.xlsx/.csv spreadsheet (action='import')"},
                    "mode": {"type": "string", "enum": ["replace", "merge"], "default": "replace"},
                    "doc": {"type": "string", "description": "Live .csmith.json canvas path (action='check_canvas')"},
                    "annotate_mols": {"type": "boolean", "default": False, "description": "Write matched CAS & location into canvas molecule stoich metadata"},
                },
            },
        ),
        Tool(
            name="normalize_cdxml",
            annotations=_ann_local_write_idempotent,
            description=(
                "Normalize an externally authored ChemDraw .cdxml or binary .cdx file in one step: "
                "strip decorative outer slide borders/header bars (while preserving small interior legend boxes), "
                "unify caption/text colors to pure black, unify Latin fonts (preserving CJK and Symbol fonts), "
                "proportionally rescale to a target bond length, tight-crop margins, and optionally emit .cdx/.svg/.png."
            ),
            inputSchema={
                "type": "object",
                "properties": {
                    "input_path": {
                        "type": "string",
                        "description": "Path to input .cdxml or binary .cdx file",
                    },
                    "output_path": {
                        "type": "string",
                        "description": "Optional output .cdxml path (if omitted, returns normalized cdxml_text in memory without writing to disk)",
                    },
                    "strip_outer_frames": {
                        "type": "boolean",
                        "default": True,
                        "description": "Strip decorative outer slide border frames and top/bottom colored header bars",
                    },
                    "monochrome_text": {
                        "type": "boolean",
                        "default": True,
                        "description": "Recolor standalone caption/title text runs to pure black",
                    },
                    "monochrome_all": {
                        "type": "boolean",
                        "default": False,
                        "description": "Recolor all text, atoms, bonds, arrows, and non-orbital graphics to pure black",
                    },
                    "font_name": {
                        "type": ["string", "null"],
                        "default": "Arial",
                        "description": "Target Latin font family (preserves Symbol and CJK fonts; null to skip)",
                    },
                    "label_size": {
                        "type": "number",
                        "description": "Optional atom label font size override in pt",
                    },
                    "caption_size": {
                        "type": "number",
                        "description": "Optional standalone caption/title font size override in pt",
                    },
                    "target_bond_length": {
                        "type": "number",
                        "description": "Optional target bond length in pt for proportional rescaling (e.g. 25.2)",
                    },
                    "tight_crop": {
                        "type": "boolean",
                        "default": True,
                        "description": "Tightly crop page coordinates and canvas bounds to surviving content",
                    },
                    "margin_pt": {
                        "type": "number",
                        "default": 12.0,
                        "description": "Tight-crop page margin in pt",
                    },
                    "write_cdx": {
                        "type": "boolean",
                        "default": False,
                        "description": "Also emit binary .cdx alongside output_path",
                    },
                    "write_svg": {
                        "type": "boolean",
                        "default": False,
                        "description": "Also emit clean-room .svg preview alongside output_path",
                    },
                    "write_png": {
                        "type": "boolean",
                        "default": False,
                        "description": "Also emit clean-room .png preview alongside output_path",
                    },
                },
                "required": ["input_path"],
            },
        ),
        Tool(
            name="chem_canvas",
            title="ChemSmith 画板",
            annotations=_ann_local_write_stateful,
            description=(
                "Live interactive ChemSmith chemistry canvas shared by human and Agent. "
                "Call with {} to open the live canvas in the side pane; OR draw step-by-step directly on the live canvas "
                "using 'action' (one gesture) or 'steps' (1-5 incremental gestures such as apply_stylesheet, reaction_row, "
                "add_mol, wrap_box, style_substructure, screening_table, match_width, clear_overlap, nudge, look) with real-time perception: "
                "mode='vision' (default) returns the live rendered PNG directly as an image plus concise alerts (no raw coordinate walls); "
                "mode='text' returns fixed-canvas tactile collision/orientation/boundary feedback plus a compact ASCII layout minimap."
            ),
            inputSchema={
                "type": "object",
                "properties": {
                    "doc": {
                        "type": "string",
                        "description": "Optional path to a .csmith.json project file (defaults to the most recent figure)",
                    },
                    "preset": {
                        "type": "string",
                        "enum": ["paper", "thesis_a4", "slide_16_9"],
                        "description": "Optional canvas preset when creating a fresh document",
                    },
                    "action": {
                        "type": "object",
                        "description": "Optional single live-canvas gesture dict (e.g. {'op': 'reaction_row', ...}, {'op': 'wrap_box', ...}, {'op': 'clear_overlap', ...}, {'op': 'look'}).",
                    },
                    "steps": {
                        "type": "array",
                        "items": {"type": "object"},
                        "description": "Optional small batch (1-5) of incremental live-canvas gestures to execute and perceive immediately.",
                    },
                    "look": {
                        "type": "boolean",
                        "description": "If true, inspect the current live canvas without editing (returns live image in vision mode or tactile minimap in text mode).",
                    },
                    "mode": {
                        "type": "string",
                        "enum": ["vision", "text", "auto"],
                        "default": "vision",
                        "description": "'vision' returns live canvas PNG image + concise alerts (no raw coordinates); 'text' returns fixed-canvas tactile alerts + ASCII spatial minimap for non-vision models.",
                    },
                },
            },
            _meta={
                "ui": {"resourceUri": _CANVAS_APP_URI},
                "com.google.antigravity/ui": {
                    "entrypoints": [
                        {
                            "type": "aux_pane",
                            "title": "ChemSmith 画板",
                            "hideFloatingComposer": True,
                        },
                        {
                            "type": "global",
                            "title": "ChemSmith 画板",
                        },
                    ]
                },
            },
        ),
        Tool(
            name="chem_app_rpc",
            annotations=_ann_local_write_stateful,
            description="App-only bridge for the ChemSmith Canvas UI (live sync, red-pen annotations, shell hub heartbeat/outbox, desktop handoff).",
            inputSchema={
                "type": "object",
                "properties": {
                    "action": {"type": "string"},
                    "doc": {"type": "string"},
                    "preset": {"type": "string"},
                    "shell_id": {"type": "string"},
                    "host_name": {"type": "string"},
                    "host_id": {"type": "string"},
                    "session_label": {"type": "string"},
                    "capabilities": {"type": "array", "items": {"type": "string"}},
                    "last_mtime_ns": {"type": "integer"},
                    "msg_id": {"type": "string"},
                    "status": {"type": "string"},
                    "error": {"type": "string"},
                    "instruction": {"type": "string"},
                    "target": {"type": "string"},
                    "targets": {"type": "array", "items": {"type": "string"}},
                    "locked": {"type": "boolean"},
                    "item_name": {"type": "string"},
                    "kind": {"type": "string"},
                    "strokes_bl": {"type": "array"},
                    "arrow_bl": {"type": "object"},
                    "bbox_bl": {"type": "array", "items": {"type": "number"}},
                    "point_bl": {"type": "array", "items": {"type": "number"}},
                    "note_id": {"type": "string"},
                    "resolution": {"type": "string"},
                    "learn": {"type": "boolean"},
                    "enforce_chair": {"type": "boolean"},
                },
                "required": ["action"],
            },
            _meta={"ui": {"visibility": ["app"]}},
        ),
    ]

    server = Server("chemsmith")

    @server.list_tools()
    async def list_tools() -> List[Tool]:
        return tool_defs

    @server.list_resources()
    async def list_resources() -> List[Resource]:
        return [
            Resource(
                uri=_CANVAS_APP_URI,
                name="ChemSmith 画板",
                description="Interactive lossless SVG chemistry canvas with red-pen feedback and desktop handoff.",
                mimeType=_CANVAS_APP_MIME,
                _meta={"ui": {"prefersBorder": False}},
            )
        ]

    @server.read_resource()
    async def read_resource(uri: Any) -> List[ReadResourceContents]:
        if str(uri) != _CANVAS_APP_URI:
            raise ValueError(f"Unknown ChemSmith UI resource: {uri}")
        return [
            ReadResourceContents(
                content=_load_canvas_app_html(),
                mime_type=_CANVAS_APP_MIME,
                meta={"ui": {"prefersBorder": False}},
            )
        ]

    @server.call_tool()
    async def call_tool(name: str, arguments: Dict[str, Any]):
        try:
            res = dispatch_tool(name, arguments)
        except (ValueError, TypeError) as exc:
            res = {"ok": False, "error": str(exc)}

        if name == "chem_canvas":
            if res.get("ok"):
                if res.get("perception_text"):
                    summary = str(res["perception_text"])
                else:
                    summary = (
                        f"Opened ChemSmith Canvas for {res.get('display_name', res.get('doc_name', 'canvas'))} "
                        f"(doc: {res.get('doc', '')}, items: {res.get('item_count', 0)}, "
                        f"open_review_notes: {res.get('open_review_count', 0)})."
                    )
            else:
                summary = f"Failed to run ChemSmith Canvas: {res.get('error', 'unknown error')}"

            blocks: List[Any] = [TextContent(type="text", text=summary)]
            png_path = res.get("preview_png")
            if png_path and str(res.get("view_mode") or "vision").lower() != "text":
                try:
                    import base64

                    p_img = Path(str(png_path))
                    if p_img.is_file():
                        b64_data = base64.b64encode(p_img.read_bytes()).decode("ascii")
                        blocks.append(ImageContent(type="image", data=b64_data, mimeType="image/png"))
                except Exception:
                    pass

            # Keep structuredContent clean for the side-pane UI without bloating raw preview bytes
            struct_res = {k: v for k, v in res.items() if k != "preview_png"}
            return CallToolResult(
                content=blocks,
                structuredContent=struct_res,
                isError=not bool(res.get("ok", True)),
            )

        if name == "chem_app_rpc":
            return CallToolResult(
                content=[TextContent(type="text", text=json.dumps({"ok": bool(res.get("ok", True))}, ensure_ascii=False))],
                structuredContent=res,
                isError=not bool(res.get("ok", True)),
            )

        return [TextContent(type="text", text=json.dumps(res, ensure_ascii=False))]

    return server


async def _mcp_liveness_heartbeat(shell_id: str) -> None:
    """Quietly announce MCP server liveness (without claiming chat.sendMessage) so desktop knows an MCP AI is active."""
    from .shell_hub import register_or_heartbeat_shell

    while True:
        try:
            register_or_heartbeat_shell(
                shell_id,
                "MCP AI 助手",
                host_id="mcp",
                session_label="MCP 已就绪",
                capabilities=["mcp.tools"],
                pid=os.getpid(),
            )
        except Exception:
            pass
        await asyncio.sleep(10.0)


async def _main_async() -> None:
    from mcp.server.stdio import stdio_server

    server = create_server()
    mcp_shell_id = f"mcp_{os.getpid()}"
    hb_task: Optional[asyncio.Task[Any]] = None
    try:
        hb_task = asyncio.create_task(_mcp_liveness_heartbeat(mcp_shell_id))
        async with stdio_server() as (read_stream, write_stream):
            await server.run(read_stream, write_stream, server.create_initialization_options())
    finally:
        if hb_task is not None:
            hb_task.cancel()
            try:
                await hb_task
            except BaseException:
                pass
        try:
            from .shell_hub import unregister_shell

            unregister_shell(mcp_shell_id)
        except Exception:
            pass


def main() -> None:
    asyncio.run(_main_async())


if __name__ == "__main__":
    main()
